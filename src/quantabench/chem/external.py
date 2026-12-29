"""External quantum chemistry programs (xtb, CREST, MOPAC, Psi4) run as subprocesses.

Why subprocesses: these programs are Fortran/C++ codes with their own OpenMP and BLAS runtimes. Run
in-process they fight PyTorch and NumPy over threads and libraries, and a crash (segfault, stack
overflow) would take the GUI down with it. As subprocesses they are isolated, they can live in their
own conda environment, they can be cancelled by killing the process tree, and on Windows a Linux-only
program (CREST) can run inside WSL.

This module is the shared contract every external engine uses:

``find_program(name)``      where is it? (settings path, ``QUANTABENCH_<NAME>`` env var, PATH, the
                            running environment, common conda/mamba environments; ``wsl:<cmd>`` paths)
``find_python_with(mod)``   a Python interpreter that can import ``mod`` (Psi4 lives in its own env)
``program_env(threads)``    OpenMP/BLAS thread caps, ``OMP_STACKSIZE``, ``PSI_SCRATCH`` for the child
``work_dir(prefix)``        a scratch job folder, removed on success unless ``keep_scratch`` is set; after a
                            failure only its inputs and logs stay (``prune_scratch``)
``sweep_scratch()``         remove what ended processes left in the scratch root: a lane killed at the time
                            limit, a crashed or killed run (each folder names its owner process)
``run_program(cmd, cwd)``   run, stream output to a log file, honour cancellation and timeouts,
                            raise ``ExternalProgramError`` with the log tail on failure; the program runs at the
                            run priority in force (``quantabench.priority``; ``popen_args`` builds the call),
                            cannot outlive this process on Windows (a kill-on-close job, ``quantabench.proctree``),
                            and a WSL program in a folder inside WSL can keep its output there (``program_log``)

Engines pass **file names relative to ``cwd``** in ``cmd``, so the same command works natively and
through WSL (where ``cwd`` is translated to ``/mnt/c/...``, or the program runs in a folder inside WSL:
``program_cwd``, ``chem.wsl_scratch``).
"""

from __future__ import annotations

import contextlib
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path, PureWindowsPath

from .. import priority, proctree
from .optimize import Cancelled

IS_WINDOWS = sys.platform == "win32"
WSL_PREFIX = "wsl:"
#: POSIX children run as ``sh -c STACK_WRAPPER prog args...``: raise the stack limit (ulimit -s; xtb and CREST
#: overflow the default 8 MB on larger molecules), then exec the program (same PID, same process group).
#: This replaces a Python ``preexec_fn``, which is unsafe in the forked child of a multi-threaded GUI.
STACK_WRAPPER = 'ulimit -s unlimited 2>/dev/null || ulimit -s "$(ulimit -Hs)" 2>/dev/null; exec "$0" "$@"'
#: inside WSL: when set (``run_program(program_log=...)``), the file of the folder the program runs in that takes its
#: stdout and stderr, instead of the pipe through wsl.exe to the Windows log (CREST-LOG-1)
WSL_LOG_VAR = "QUANTABENCH_WSL_LOG"
#: The same inside WSL, plus the Linux PID in .qb_pid (a cancel kills it through ``wsl.exe``: ``_kill_wsl_side``),
#: and the output into ``$QUANTABENCH_WSL_LOG`` when it is set.
WSL_WRAPPER = ('ulimit -s unlimited 2>/dev/null || ulimit -s "$(ulimit -Hs)" 2>/dev/null; echo $$ > .qb_pid; '
               f'[ -n "${WSL_LOG_VAR}" ] && exec >"${WSL_LOG_VAR}" 2>&1; exec "$0" "$@"')
#: The lifeline guard (ENG-3). ``run_program`` starts a program under it, with the program's stdin (wsl.exe's for a
#: ``wsl:`` program) a pipe that QuantaBench holds open and never writes: the lifeline.
#:   - a ``wsl:`` program: ``wsl.exe ... -e sh -c GUARD sh -c WSL_WRAPPER prog args`` (WSL makes the guard a session
#:     and group leader);
#:   - a native program on Linux and macOS: ``/bin/sh -c GUARD /bin/sh -c STACK_WRAPPER prog args`` in a session of its
#:     own (``start_new_session``), so the guard leads the program's process group there too.
#: The guard runs the program in the background in its process group and waits for it. A watchdog subshell kills the
#: whole group (SIGTERM, then SIGKILL 2 s later) when the lifeline reaches EOF (the QuantaBench process died, even of
#: SIGKILL: the kernel closes its end of the pipe) or on a hang-up (WSL hangs up the session when wsl.exe ends: its
#: kill-on-close job, a cancel, End task). When the program ends, the guard stops the watchdog, sends SIGTERM to what
#: the program left in the group (CREST's xtb after a cancel) and ends as the program did: its exit code, or the same
#: signal. ``kill -TERM -$g`` can only reach the guard's own group (a group's id is its leader's PID). ``wait``'s
#: stderr goes to /dev/null: sh reports a program ended by a signal ("Terminated"), and that line would land in the
#: run's log after a cancel or a time limit.
GUARD = ('exec 3<&0 </dev/null; g=$$; '
         'k() { trap "" TERM; kill -TERM -$g 2>/dev/null; sleep 2; kill -KILL -$g 2>/dev/null; exit 0; }; '
         '(trap "" INT TERM; trap k HUP; while read -r _ <&3; do :; done; k) >/dev/null 2>&1 & w=$!; '
         '"$0" "$@" 3<&- & p=$!; wait $p 2>/dev/null; rc=$?; kill -KILL $w 2>/dev/null; '
         'trap "" TERM; kill -TERM -$g 2>/dev/null; '
         'if [ $rc -gt 128 ]; then trap - $((rc - 128)) 2>/dev/null; kill -$((rc - 128)) $$ 2>/dev/null; fi; exit $rc')
#: the name ENG-3's first part gave it, when only ``wsl:`` programs ran under it
WSL_GUARD = GUARD
#: a program that writes more output than this inside WSL gets a warning in the run's log (CREST's own is far smaller)
LOUD_OUTPUT_BYTES = 16 * 2**20


class ExternalProgramError(RuntimeError):
    """An external program is missing, failed, or produced no usable output."""


@dataclass(frozen=True)
class ProgramSpec:
    name: str                          # key used in settings.engines.paths and QUANTABENCH_<NAME>
    executables: tuple[str, ...]       # names to look for, in order (".exe" is added on Windows)
    version_args: tuple[str, ...] = ("--version",)
    version_regex: str = r"(\d+\.\d+(?:\.\d+)?)"
    install_hint: str = ""
    engine: bool = True                # a compute engine (machine profiles list these); False for file tools
    conda_package: str = ""            # its conda package, when not ``name`` (the conda scan reads its version)
    #: where the program's own installer puts it (``~`` and ``%VAR%``/``$VAR`` expanded), looked at after PATH and
    #: the running environment: a desktop app whose command is not on PATH (LigParGen)
    app_paths: tuple[str, ...] = ()


PROGRAMS: dict[str, ProgramSpec] = {
    "xtb": ProgramSpec("xtb", ("xtb",), ("--version",), r"xtb version (\S+)",
                       "conda install -c conda-forge \"xtb>=6.7.1\", or the Windows zip from "
                       "https://github.com/grimme-lab/xtb/releases"),
    "crest": ProgramSpec("crest", ("crest",), ("--version",), r"Version (\d[\w.]*)",
                         "Linux/WSL/macOS: conda install -c conda-forge crest (no Windows build: use WSL)"),
    # g-xTB (chem.eng_gxtb): the official g-xtb build of xtb, also named xtb, so only a path in the settings, the
    # QUANTABENCH_GXTB variable or a program called gxtb finds it (never the regular xtb on PATH). GPL-3.0: run as
    # the user's own program, never bundled
    "gxtb": ProgramSpec("gxtb", ("gxtb",), ("--version",), r"xtb version (\S+(?: \(\w+\))?)",
                        "the official build from https://github.com/grimme-lab/g-xtb/releases (v2.0.1; the installers' "
                        "--with-engines fetch it), then: quantabench-cli settings --engine-path gxtb=/path/to/bin/xtb"),
    "mopac": ProgramSpec("mopac", ("mopac", "MOPAC2016"), ("--version",), r"MOPAC version (\S+)",
                         "conda install -c conda-forge mopac, or the installer from https://openmopac.net"),
    "psi4": ProgramSpec("psi4", ("psi4",), ("--version",), r"(\d+\.\d+(?:\.\d+)?)",
                        "conda install -c conda-forge psi4 \"libint=2.9\" \"pint<0.25\" (in its own environment; docs/ENGINES.md)"),
    # file conversion for formats QuantaBench does not read itself (chem.formats). GPL-2.0: run as the user's own
    # program, never imported or bundled
    "obabel": ProgramSpec("obabel", ("obabel",), ("-V",), r"Open Babel (\d+\.\d+(?:\.\d+)?)",
                          "conda install -c conda-forge openbabel (GPL-2.0: QuantaBench runs it as a separate program)",
                          engine=False, conda_package="openbabel"),
    # liquid MD setups (md.liquid, md.forcefield; MD-2). Packmol (MIT) packs the box; without it a lattice start is
    # used. antechamber marks the AmberTools environment whose Python runs md/ff_driver.py (GAFF2, OpenFF Sage)
    "packmol": ProgramSpec("packmol", ("packmol",), ("--version",), r"Version (\d+\.\d+(?:\.\d+)?)",
                           "conda install -c conda-forge packmol (or a build from https://github.com/m3g/packmol)",
                           engine=False),
    "antechamber": ProgramSpec("antechamber", ("antechamber",), ("-h",), r"antechamber (\d+(?:\.\d+)*)",
                               "conda create -n qbmd -c conda-forge python=3.12 ambertools packmol openff-toolkit-base "
                               "openff-interchange-base openff-forcefields (Linux, macOS, WSL)", engine=False,
                               conda_package="ambertools"),
    # LAMMPS (GPL-2.0) as the user's own program: md.liquid's and md.lammps' folders run with it, and the MD benchmark
    # (md.bench, `machines --bench md`) times it. `lmp -h` prints the version, the packages and the accelerators.
    # The Windows installer's lmp.exe has the GPU package (OpenCL); the PyPI wheel's lmp has OPENMP but no GPU
    "lammps": ProgramSpec("lammps", ("lmp", "lmp_serial", "lmp_mpi", "lmp_omp"), ("-h",),
                          r"Large-scale Atomic/Molecular Massively Parallel Simulator - (\d{1,2} \w{3} \d{4}"
                          r"(?: - Update \d+)?)",
                          "Windows: the installer from https://packages.lammps.org/windows.html (its lmp.exe has the "
                          "GPU package); Linux/macOS: conda install -c conda-forge lammps, or pip install lammps"),
    # LigParGen 3 (FF-2, md.ligpargen): the Jorgensen group's desktop app with BOSS inside. Its `ligpargen` command
    # sits in the app's resources folder, where QuantaBench finds it without the app's "Set up the ligpargen command"
    # (that puts it on PATH; a Linux AppImage needs it). Closed (BOSS), the group's terms: run as the user's own
    # program, never bundled. `ligpargen --version`: "LigParGen 3.0.1 (BOSS 5.1) - Jorgensen Research Group, ..."
    "ligpargen": ProgramSpec("ligpargen", ("ligpargen", "ligpargen.cmd"), ("--version",),
                             r"LigParGen (\d+\.\d+(?:\.\d+)?(?: \(BOSS [\d.]+\))?)",
                             "the installer from https://jorgensenresearch.com/ligpargen/ (Windows, macOS, a Linux "
                             "AppImage; on Linux also its About > Set up the ligpargen command)", engine=False,
                             app_paths=("%LOCALAPPDATA%/Programs/LigParGen/resources/bin/ligpargen.cmd",
                                        "%ProgramFiles%/LigParGen/resources/bin/ligpargen.cmd",
                                        "/Applications/LigParGen.app/Contents/Resources/bin/ligpargen",
                                        "~/Applications/LigParGen.app/Contents/Resources/bin/ligpargen")),
}


@dataclass(frozen=True)
class ProgramInfo:
    name: str
    path: str            # absolute path, or "wsl:<command>" for a program inside WSL
    source: str          # "settings" | "environment variable" | "PATH" | "this environment" | "conda env <x>"
    version: str = ""

    @property
    def via_wsl(self) -> bool:
        return self.path.startswith(WSL_PREFIX)

    def command(self) -> list[str]:
        """argv prefix that starts the program. Through WSL, a small ``sh`` wrapper raises the stack limit
        (xtb/CREST need it) and records the Linux PID in ``.qb_pid`` so a cancel can kill the Linux side."""
        if self.via_wsl:
            return ["wsl.exe", "-e", "sh", "-c", WSL_WRAPPER, self.path[len(WSL_PREFIX):]]
        return [self.path]


# ----------------------------------------------------------------------------------- settings access
def _engine_settings():
    """The ``engines`` section of the user's settings (or defaults if settings cannot be read)."""
    from .. import settings as settings_mod

    try:
        return settings_mod.load().engines
    except Exception:
        return settings_mod.EngineSettings()


# ----------------------------------------------------------------------------------- discovery
_CACHE: dict[str, tuple[ProgramInfo | None, str]] = {}   # name -> (info, how far its version was probed)


def clear_cache() -> None:
    _CACHE.clear()


def _exe_names(spec: ProgramSpec) -> list[str]:
    names = list(spec.executables)
    if IS_WINDOWS:
        names = [n if n.lower().endswith(".exe") else n + ".exe" for n in names] + names
    return names


def _env_bin_dirs(prefix: Path) -> list[Path]:
    """Folders holding executables in a venv/conda env rooted at ``prefix``."""
    if IS_WINDOWS:
        return [prefix / "Library" / "bin", prefix / "Scripts", prefix, prefix / "bin"]
    return [prefix / "bin"]


#: Homebrew's Miniforge cask (Apple Silicon, Intel). scripts/install_macos.sh uses that conda when it finds it, so
#: the qb-tools and qb-psi4 environments it creates can live under these folders.
HOMEBREW_MINIFORGE = ("/opt/homebrew/Caskroom/miniforge/base", "/usr/local/Caskroom/miniforge/base")


def _registered_envs(home: Path) -> list[Path]:
    """Environments listed in ``~/.conda/environments.txt``, where conda records every environment it creates
    (wherever its installation is)."""
    try:
        text = (home / ".conda" / "environments.txt").read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    return [Path(line.strip()) for line in text.splitlines() if line.strip()]


def conda_env_prefixes() -> list[Path]:
    """Conda/mamba environments in the usual places (the base env first, then ``envs/*``), then any other
    environment conda has registered."""
    home = Path.home()
    roots = []
    for var in ("CONDA_PREFIX", "MAMBA_ROOT_PREFIX", "CONDA_ROOT"):
        if os.environ.get(var):
            roots.append(Path(os.environ[var]))
    for name in ("miniforge3", "mambaforge", "miniconda3", "anaconda3", "micromamba", ".local/share/mamba",
                 "mamba", "AppData/Local/miniforge3", "AppData/Local/miniconda3"):
        roots.append(home / name)
    if IS_WINDOWS:
        for var in ("ProgramData", "LOCALAPPDATA"):
            if os.environ.get(var):
                roots += [Path(os.environ[var]) / "miniforge3", Path(os.environ[var]) / "miniconda3"]
    if sys.platform == "darwin":
        roots += [Path(p) for p in HOMEBREW_MINIFORGE]
    out: list[Path] = []
    for root in roots:
        for p in [root, *sorted((root / "envs").glob("*"))] if (root / "envs").is_dir() else [root]:
            if p.is_dir() and p not in out:
                out.append(p)
    for p in _registered_envs(home):
        if p.is_dir() and p not in out:
            out.append(p)
    return out


def _probe_version(info: ProgramInfo, spec: ProgramSpec, timeout: float = 15.0) -> str:
    """The version ``spec.version_args`` prints, "" when it prints none. Bounded by ``timeout`` whatever the program's
    children do with its output (``proctree.run_probe``: output to files, the whole tree killed at the end)."""
    if not spec.version_args:
        return ""
    # no wrapper here: the WSL one writes .qb_pid into the working directory, and a probe has no job folder
    cmd = ["wsl.exe", "-e", info.path[len(WSL_PREFIX):]] if info.via_wsl else [info.path]
    probe = proctree.run_probe([*cmd, *spec.version_args], timeout=timeout)
    m = re.search(spec.version_regex, probe.text)
    return m.group(1) if m else ""


def _configured_paths() -> dict[str, tuple[str, str]]:
    """Program -> (path, source) from the settings of this machine: its ``engines.machine_paths`` entry
    ("settings (this machine)"), else ``engines.paths`` ("settings"); see ``Settings.engine_paths_for``."""
    from .. import settings as settings_mod

    try:
        paths = settings_mod.load().engine_paths_for()
    except Exception:
        return {}
    return {k: (path, "settings (this machine)" if scope == "this machine" else "settings")
            for k, (path, scope) in paths.items()}


def _locate(spec: ProgramSpec) -> tuple[str, str] | None:
    """(path, source) of the first match, without running anything. A configured path that does not exist
    (or a ``wsl:`` path on a machine that is not Windows, e.g. settings synced from Windows to Linux) is
    skipped, and the search goes on; the source of what is found then says so."""
    skipped = []
    configured, where = _configured_paths().get(spec.name, ("", "settings"))
    for value, source in ((configured, where),
                          (os.environ.get(f"QUANTABENCH_{spec.name.upper()}", "").strip(), "environment variable")):
        if not value:
            continue
        note = f" ({'; '.join(skipped)})" if skipped else ""
        if value.startswith(WSL_PREFIX):
            if IS_WINDOWS:
                return value, source + note
            skipped.append(f"{source}: {value} is for Windows")
            continue
        p = Path(os.path.expanduser(value))
        if p.is_file():
            return str(p), source + note
        skipped.append(f"{source}: {value} not found")
    hit = _search(spec)
    if hit is not None and skipped:
        return hit[0], f"{hit[1]} ({'; '.join(skipped)})"
    return hit


def configured_problems(name: str) -> list[str]:
    """The explicit choices of ``name`` for this machine that point at nothing: its ``engines.machine_paths`` entry
    and ``QUANTABENCH_<NAME>``, when set to a file that does not exist (["QUANTABENCH_LAMMPS is set to '...', which
    does not exist"]). [] when they are unset or exist. ``find_program`` skips such a path and searches on (its
    ``source`` notes it); a caller that must not quietly use another copy (the MD benchmark) refuses instead. The
    shared ``engines.paths`` entry is not listed: synced from another computer, it may name that computer's file."""
    spec = PROGRAMS[name]
    out = []
    configured, where = _configured_paths().get(spec.name, ("", "settings"))
    env_name = f"QUANTABENCH_{spec.name.upper()}"
    for value, label, explicit in ((configured, f"this computer's {spec.name} path in the settings",
                                    where == "settings (this machine)"),
                                   (os.environ.get(env_name, "").strip(), env_name, True)):
        if not value or not explicit:
            continue
        if value.startswith(WSL_PREFIX):
            if not IS_WINDOWS:
                out.append(f"{label} is {value!r}, which only works on Windows")
            continue
        if not Path(os.path.expanduser(value)).is_file():
            out.append(f"{label} is set to {value!r}, which does not exist")
    return out


def _in_env(prefix: Path, names: Sequence[str]) -> str | None:
    for d in _env_bin_dirs(prefix):
        for n in names:
            if (d / n).is_file():
                return str(d / n)
    return None


def _version_key(version: str) -> tuple[int, ...]:
    """'6.7.1' -> (6, 7, 1), '2.0.1 (abc)' -> (2, 0, 1); '' -> () (below every known version)."""
    return tuple(int(x) for x in re.findall(r"\d+", version.split(" ")[0] if version else "")[:6])


def conda_package_version(prefix: str | Path, package: str) -> str:
    """The version of ``package`` installed in the conda/mamba environment at ``prefix``, from its
    ``conda-meta/<package>-<version>-<build>.json`` record (nothing runs); "" when it has none."""
    pattern = re.compile(rf"^{re.escape(package)}-([^-]+)-[^-]+\.json$")
    best = ""
    with contextlib.suppress(OSError):
        for f in (Path(prefix) / "conda-meta").glob(f"{package}-*.json"):
            m = pattern.match(f.name)
            if m and _version_key(m.group(1)) > _version_key(best):
                best = m.group(1)
    return best


def _disk_cached_version(path: str) -> str:
    """The version ``_cached_version`` stored for this executable (by path, size, mtime), "" if none (nothing runs)."""
    try:
        st = Path(path).stat()
        data = json.loads(_version_cache_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    value = data.get(f"{path}|{st.st_size}|{st.st_mtime_ns}") if isinstance(data, dict) else None
    return value if isinstance(value, str) else ""


def _app_paths(spec: ProgramSpec) -> list[Path]:
    """``spec.app_paths`` with ``~`` and environment variables expanded; a path whose variable is unset is left out."""
    out = []
    for t in spec.app_paths:
        p = os.path.expandvars(os.path.expanduser(t))
        if "%" in p or "$" in p or (t.startswith("/") and IS_WINDOWS):
            continue
        out.append(Path(p))
    return out


def _search(spec: ProgramSpec) -> tuple[str, str] | None:
    """PATH, then the running environment, then the app's own folder (``ProgramSpec.app_paths``), then the conda/mamba
    environments (``conda_env_prefixes``). Several
    environments with the program: the newest version wins (from the environment's conda-meta record, else the
    version cache; nothing runs), the first in the scan's order among equals or when no version is known."""
    names = _exe_names(spec)
    for n in names:
        found = shutil.which(n)
        if found:
            return found, "PATH"
    here = _in_env(Path(sys.prefix), names)
    if here:
        return here, "this environment"
    for app in _app_paths(spec):
        if app.is_file():
            return str(app), "its app's folder"
    hits = [(prefix, path) for prefix in conda_env_prefixes() if (path := _in_env(prefix, names))]
    if not hits:
        return None
    if len(hits) == 1:
        return hits[0][1], f"conda env {hits[0][0].name}"
    package = spec.conda_package or spec.name
    versions = [conda_package_version(prefix, package) or _disk_cached_version(path) for prefix, path in hits]
    best = max(range(len(hits)), key=lambda i: (_version_key(versions[i]), -i))
    prefix, path = hits[best]
    note = f" (newest of {len(hits)} environments: {versions[best]})" if versions[best] else ""
    return path, f"conda env {prefix.name}{note}"


def _version_cache_file() -> Path:
    """Per-machine cache (not in the synced settings folder); ``QUANTABENCH_CACHE_DIR`` overrides it."""
    from platformdirs import user_cache_dir

    root = os.environ.get("QUANTABENCH_CACHE_DIR", "").strip() or user_cache_dir("QuantaBench", appauthor=False)
    return Path(root) / "program_versions.json"


def _cached_version(info: ProgramInfo, spec: ProgramSpec, refresh: bool) -> str:
    """Version of a local program, cached on disk by (path, size, mtime): building the GUI's engine menus
    then never waits for ``--version`` runs after the first start."""
    import json

    try:
        st = Path(info.path).stat()
        key = f"{info.path}|{st.st_size}|{st.st_mtime_ns}"
    except OSError:
        return _probe_version(info, spec)
    path = _version_cache_file()
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            data = {}
    except (OSError, ValueError):
        data = {}
    if not refresh and isinstance(data.get(key), str) and data[key]:
        return data[key]
    version = _probe_version(info, spec)
    if version:
        data = {k: v for k, v in data.items() if not k.startswith(f"{info.path}|")}
        data[key] = version
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(data, indent=1), encoding="utf-8")
        except OSError:
            pass
    return version


class _Deferred(threading.local):
    on = False


_deferred = _Deferred()


def probes_deferred() -> bool:
    """Whether this thread is inside ``deferred_probes``."""
    return _deferred.on


@contextlib.contextmanager
def deferred_probes() -> Iterator[None]:
    """In this thread, inside the block, ``find_program`` runs no version probe: a local program whose version is
    not in the cache on disk comes back with version "" (and is not cached that way: a later call outside the block
    probes it). The GUI builds its window like this (ENG-3), then ``probe_versions`` fills the cache in a worker and
    the engine lists are relabelled. Engines whose availability needs a version treat an unknown one as available
    meanwhile (``eng_mopac.available``, ``eng_gxtb.starts``)."""
    before = _deferred.on
    _deferred.on = True
    try:
        yield
    finally:
        _deferred.on = before


def _probe_candidates(names: Sequence[str] | None) -> list[tuple[str, str]]:
    out = []
    for name in names or [n for n, sp in PROGRAMS.items() if sp.engine]:
        spec = PROGRAMS[name]
        hit = _locate(spec) if spec.version_args else None
        if hit is not None and not hit[0].startswith(WSL_PREFIX):
            out.append((name, hit[0]))
    return out


def uncached_versions(names: Sequence[str] | None = None) -> list[str]:
    """The local programs among ``names`` (default: the engines) that are installed but have no version in the cache
    on disk (the first start, a new or updated program). Runs nothing."""
    return [name for name, path in _probe_candidates(names) if not _disk_cached_version(path)]


def probe_versions(names: Sequence[str] | None = None) -> list[str]:
    """Probe and cache (on disk and in this process) the versions ``uncached_versions`` lists; returns those names.
    For a worker thread: each probe can take seconds."""
    todo = uncached_versions(names)
    for name in todo:
        _CACHE.pop(name, None)
        find_program(name)
    return todo


def find_program(name: str, *, version: bool = True, refresh: bool = False,
                 probe_wsl: bool = False) -> ProgramInfo | None:
    """Locate an external program. ``None`` if it is not installed anywhere QuantaBench looks.

    Order: this machine's path in the settings (``engines.machine_paths``, else ``engines.paths``; may be
    ``wsl:<command>``), ``QUANTABENCH_<NAME>``, PATH, the running Python environment, the folder of the program's
    own app (LigParGen's), conda/mamba environments in the usual places.
    Results are cached per process, and versions on disk by (path, size, mtime); ``refresh=True`` looks
    and probes again (e.g. after the user edits settings). A ``wsl:`` program's version is only probed
    with ``probe_wsl=True`` (starting WSL can take seconds; ``doctor`` and Settings > Detect now do it).
    """
    spec = PROGRAMS[name]
    if refresh:
        _CACHE.pop(name, None)
    want = "wsl" if probe_wsl else ("local" if version else "none")   # how much probing the caller needs
    rank = {"none": 0, "local": 1, "wsl": 2}
    if name in _CACHE:
        info, probed = _CACHE[name]
        if info is None or rank[probed] >= rank[want] or (want == "wsl" and not info.via_wsl and probed == "local"):
            return info
    hit = _locate(spec)
    info = None
    if hit is not None:
        info = ProgramInfo(name, hit[0], hit[1])
        if version and not info.via_wsl and _deferred.on:
            info = ProgramInfo(name, hit[0], hit[1], _disk_cached_version(hit[0]))   # no probe on this thread
            if not info.version and spec.version_args:
                want = "none"                    # probed by the next call outside deferred_probes
        elif version and not info.via_wsl:
            info = ProgramInfo(name, hit[0], hit[1], _cached_version(info, spec, refresh))
        elif version and probe_wsl:
            info = ProgramInfo(name, hit[0], hit[1], _probe_version(info, spec, timeout=60.0))
    _CACHE[name] = (info, want)
    return info


def inspect_path(name: str, path: str) -> ProgramInfo | None:
    """``ProgramInfo`` for an explicit path (or ``wsl:<command>``) the user typed, with its version;
    ``None`` if the file does not exist. Does not touch the cache."""
    spec = PROGRAMS[name]
    path = path.strip()
    if not path.startswith(WSL_PREFIX):
        p = Path(os.path.expanduser(path))
        if not p.is_file():
            return None
        path = str(p)
    info = ProgramInfo(name, path, "typed path")
    return ProgramInfo(name, path, "typed path", _probe_version(info, spec))


def python_module_version(python: str, module: str, timeout: float = 60.0) -> str | None:
    """``module.__version__`` as seen by interpreter ``python`` (None if it cannot import it, or not within
    ``timeout``: ``proctree.run_probe``)."""
    probe = proctree.run_probe([python, "-I", "-c", f"import {module}; print({module}.__version__)"], timeout=timeout)
    out = probe.stdout.strip().splitlines()
    return out[-1] if probe.returncode == 0 and out else None


def require_program(name: str) -> ProgramInfo:
    info = find_program(name)
    if info is None:
        spec = PROGRAMS[name]
        raise ExternalProgramError(f"{name} not found. Install it ({spec.install_hint}) or set its path in "
                                   f"Settings > Engines (or the QUANTABENCH_{name.upper()} environment variable).")
    return info


def version_tuple(version: str) -> tuple[int, ...]:
    """'6.7.1' -> (6, 7, 1); unknown parts become 0, so comparisons never raise."""
    return tuple(int(x) if x.isdigit() else 0 for x in re.split(r"[.\-+]", version or "0")[:3])


def find_python_with(module: str, setting_key: str = "") -> str | None:
    """A Python interpreter that can ``import module`` (checked without importing it here).

    Order: this machine's ``setting_key`` path in the settings (``engines.machine_paths``, else ``engines.paths``),
    ``QUANTABENCH_<SETTING_KEY>``, this interpreter, then the ``python`` next to the module's own console script
    (e.g. the ``psi4`` launcher of a conda env).
    """
    import importlib.util

    candidates: list[str] = []
    if setting_key:
        cfg = _configured_paths().get(setting_key, ("", ""))[0]
        if cfg:
            candidates.append(os.path.expanduser(cfg))
        env = os.environ.get(f"QUANTABENCH_{setting_key.upper()}", "").strip()
        if env:
            candidates.append(os.path.expanduser(env))
    for c in candidates:
        if Path(c).is_file():
            return c
    if importlib.util.find_spec(module) is not None:
        return sys.executable
    spec = PROGRAMS.get(module)
    if spec is not None:
        hit = _locate(spec)
        if hit is not None and not hit[0].startswith(WSL_PREFIX):
            exe = Path(hit[0])
            for d in (exe.parent, exe.parent.parent):
                for n in (("python.exe",) if IS_WINDOWS else ("python3", "python")):
                    if (d / n).is_file():
                        return str(d / n)
    return None


# ----------------------------------------------------------------------------------- WSL
def to_wsl_path(path: str | Path) -> str:
    """``C:\\Users\\me\\x`` -> ``/mnt/c/Users/me/x`` (paths already POSIX are returned as is)."""
    s = str(path)
    if s.startswith("/"):
        return s
    p = PureWindowsPath(s)
    if not p.drive or not p.drive.endswith(":"):
        return p.as_posix()
    rest = "/".join(p.parts[1:])
    return f"/mnt/{p.drive[0].lower()}/{rest}".rstrip("/")


def wsl_available() -> bool:
    return IS_WINDOWS and shutil.which("wsl.exe") is not None


# ----------------------------------------------------------------------------------- environment
THREAD_VARS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def program_env(threads: int, extra: dict[str, str] | None = None, *, via_wsl: bool = False,
                scratch: str | Path | None = None) -> dict[str, str]:
    """Environment for a child program: thread caps, stack size, scratch, plus ``extra``.

    ``OMP_STACKSIZE`` (default 4G, ``settings.engines.omp_stacksize``) avoids the stack overflows xtb and
    CREST hit on larger molecules; it reserves address space per thread, not RAM.
    ``OMP_MAX_ACTIVE_LEVELS=1`` stops nested OpenMP from oversubscribing the cores.
    """
    es = _engine_settings()
    env = dict(os.environ)
    n = str(max(1, int(threads)))
    for var in THREAD_VARS:
        env[var] = n
    env["OMP_MAX_ACTIVE_LEVELS"] = "1"
    env["OMP_STACKSIZE"] = str(getattr(es, "omp_stacksize", "") or "4G")
    scratch = Path(scratch) if scratch else scratch_root()
    env["PSI_SCRATCH"] = to_wsl_path(scratch) if via_wsl else str(scratch)
    env.update(extra or {})
    if via_wsl:  # WSLENV lists the variables forwarded into the Linux side (/u = Windows -> WSL only)
        names = [*THREAD_VARS, "OMP_MAX_ACTIVE_LEVELS", "OMP_STACKSIZE", "PSI_SCRATCH", *(extra or {})]
        existing = [x for x in env.get("WSLENV", "").split(":") if x]
        env["WSLENV"] = ":".join(dict.fromkeys(existing + [f"{v}/u" for v in names]))
    return env


# ----------------------------------------------------------------------------------- scratch
#: the owner record in every scratch folder QuantaBench makes (``work_dir``, ``make_scratch_dir``): the process
#: that made it (pid, start time, host). ``sweep_scratch`` treats a folder whose owner has ended as left behind.
OWNER_FILE = ".qb_owner.json"
#: what a failed job keeps for inspection: files up to this size (inputs, logs, outputs); bigger ones go
KEEP_FAILED_MAX_BYTES = 8 * 1024 * 1024
#: scratch files that go whatever their size: Psi4's ``psi.<pid>.<unit>`` (DF integrals, 10-20 GB for a large
#: molecule with too little memory), ``psi.<pid>.clean`` and its ``timer.dat``
SCRATCH_FILE_RE = re.compile(r"^psi\.\d+\.\w+$|^timer\.dat$")
#: a left-behind folder's logs stay this many days (``quantabench-cli scratch --clean --older-than``)
SCRATCH_KEEP_DAYS = 3.0
#: a folder without an owner record (made before 2026-11-13, SCRATCH-1) counts as left behind after this long unchanged
UNOWNED_GRACE_H = 12.0
#: in a job folder whose program runs in a folder inside WSL (``chem.wsl_scratch``): that folder ({"dir", "kind"}), so
#: ``sweep_scratch`` removes it too when the job's process was killed
WSL_TWIN_FILE = ".qb_wsl_dir"


#: a scratch root for when the settings name none, before the system's temp folder (the test suite sets it, so a
#: test's run never sweeps the real scratch folder)
SCRATCH_ENV = "QUANTABENCH_SCRATCH_DIR"


def scratch_root() -> Path:
    """Settings > Engines > scratch folder, else ``$QUANTABENCH_SCRATCH_DIR``, else <system temp>/QuantaBench."""
    es = _engine_settings()
    root = str(getattr(es, "scratch_dir", "") or "").strip() or os.environ.get(SCRATCH_ENV, "").strip()
    p = Path(os.path.expanduser(root)) if root else Path(tempfile.gettempdir()) / "QuantaBench"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _this_process_started() -> float:
    import psutil

    try:
        return psutil.Process(os.getpid()).create_time()
    except psutil.Error:
        return 0.0


def owner_record() -> dict:
    """This process as the owner of a scratch folder (``OWNER_FILE``): pid, start time, host, now."""
    import socket

    return {"pid": os.getpid(), "started": _this_process_started(), "host": socket.gethostname(),
            "created": time.time()}


def make_scratch_dir(prefix: str) -> Path:
    """A new folder in the scratch root with this process's owner record (``OWNER_FILE``)."""
    d = Path(tempfile.mkdtemp(prefix=f"{ascii_name(prefix)}_", dir=scratch_root()))
    with contextlib.suppress(OSError):
        (d / OWNER_FILE).write_text(json.dumps(owner_record()), encoding="utf-8")
    return d


def wsl_twin(folder: str | Path) -> str:
    """The folder inside WSL that a job folder's program ran in (``WSL_TWIN_FILE``), '' if none."""
    try:
        info = json.loads((Path(folder) / WSL_TWIN_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return ""
    return str(info.get("dir") or "") if isinstance(info, dict) else ""


def remove_if_empty(folder: str | Path) -> bool:
    """Remove a scratch folder whose files have all been moved out (only the owner record left)."""
    d = Path(folder)
    with contextlib.suppress(OSError):
        if {p.name for p in d.iterdir()} <= {OWNER_FILE}:
            (d / OWNER_FILE).unlink(missing_ok=True)
            d.rmdir()
            return True
    return False


def _folder_bytes(d: Path) -> int:
    total = 0
    for p in d.rglob("*"):
        with contextlib.suppress(OSError):
            if p.is_file():
                total += p.stat().st_size
    return total


def prune_scratch(folder: str | Path) -> int:
    """Delete the bulky files of a job folder that is kept for inspection: Psi4's scratch files and anything
    over ``KEEP_FAILED_MAX_BYTES``; the inputs and logs stay. Returns the bytes freed (files still open, on
    Windows, are left)."""
    freed = 0
    for p in sorted(Path(folder).rglob("*"), reverse=True):
        try:
            if not p.is_file() or p.name == OWNER_FILE:
                continue
            size = p.stat().st_size
            if SCRATCH_FILE_RE.match(p.name) or size > KEEP_FAILED_MAX_BYTES:
                p.unlink()
                freed += size
        except OSError:
            continue
    return freed


def _prunable_bytes(folder: Path) -> int:
    """What ``prune_scratch`` would free (``sweep_scratch(dry_run=True)``)."""
    total = 0
    for p in folder.rglob("*"):
        with contextlib.suppress(OSError):
            if p.is_file() and p.name != OWNER_FILE:
                size = p.stat().st_size
                if SCRATCH_FILE_RE.match(p.name) or size > KEEP_FAILED_MAX_BYTES:
                    total += size
    return total


def _owner(d: Path) -> dict | None:
    try:
        info = json.loads((d / OWNER_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return info if isinstance(info, dict) else None


def _owner_running(info: dict) -> bool:
    """Is the process that made the folder still running here? (Another host's folder counts as running:
    a scratch root on a shared drive is never swept from the wrong machine.)"""
    import socket

    import psutil

    if info.get("host") and info.get("host") != socket.gethostname():
        return True
    try:
        pid = int(info.get("pid") or 0)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        return False
    try:
        started = psutil.Process(pid).create_time()
    except (psutil.NoSuchProcess, psutil.ZombieProcess):
        return False
    except psutil.AccessDenied:
        return True
    return not info.get("started") or abs(started - float(info["started"])) < 1.0


def _newest_change(d: Path) -> float:
    newest = 0.0
    with contextlib.suppress(OSError):
        newest = d.stat().st_mtime
    for p in d.rglob("*"):
        with contextlib.suppress(OSError):
            newest = max(newest, p.stat().st_mtime)
    return newest


@dataclass
class SweepResult:
    """What ``sweep_scratch`` found and did."""
    folders: int = 0              # left-behind folders found
    pruned: int = 0               # of them, folders whose bulky files were removed (logs kept)
    removed: int = 0              # of them, folders removed whole (older than the keep time)
    freed_bytes: int = 0
    running: int = 0              # folders of processes still running (left alone)
    wsl_removed: int = 0          # of them, folders whose job folder inside WSL was removed (``WSL_TWIN_FILE``)

    def summary(self) -> str:
        return (f"{self.freed_bytes / 1e9:.1f} GB freed in {self.folders} left-behind scratch folder(s) "
                f"({self.removed} removed, {self.pruned} kept with their logs)"
                + (f"; {self.wsl_removed} job folder(s) inside WSL removed" if self.wsl_removed else ""))


def _remove_wsl_twins(folders: list[Path]) -> int:
    """Remove the folders inside WSL these left-behind job folders' programs ran in (``WSL_TWIN_FILE``; one
    ``wsl.exe`` call for all), then their records. Returns how many; 0 when WSL cannot be reached (the records stay
    for the next sweep)."""
    from . import wsl_scratch

    twins = {d: wsl_twin(d) for d in folders}
    twins = {d: t for d, t in twins.items() if t}
    if not twins:
        return 0
    try:
        wsl_scratch.remove(list(twins.values()))
    except wsl_scratch.WslScratchError:
        return 0
    for d in twins:
        with contextlib.suppress(OSError):
            (d / WSL_TWIN_FILE).unlink()
    return len(twins)


def sweep_scratch(owners: set[int] | None = None, keep_days: float = SCRATCH_KEEP_DAYS,
                  dry_run: bool = False) -> SweepResult:
    """Clean what ended processes left in the scratch root (a lane killed at the time limit leaves its Psi4
    integrals behind; so does a crashed or killed run): the bulky files of such a folder go at once
    (``prune_scratch``), the folder itself, with its logs, once it is ``keep_days`` old. A folder of a process
    that is still running is never touched, nor one of another host. ``owners``: only folders made by these
    pids (the lanes just killed). Without an owner record (older versions) a folder counts as left behind after
    ``UNOWNED_GRACE_H`` hours unchanged. A left-behind folder whose program ran inside WSL (``WSL_TWIN_FILE``,
    ``chem.wsl_scratch``) also gets that folder removed. ``settings.engines.keep_scratch`` turns the sweep off."""
    res = SweepResult()
    if bool(getattr(_engine_settings(), "keep_scratch", False)):
        return res
    root = scratch_root()
    now = time.time()
    try:
        folders = [d for d in root.iterdir() if d.is_dir()]
    except OSError:
        return res
    left: list[tuple[Path, float]] = []           # (folder, seconds since its last change)
    for d in folders:
        info = _owner(d)
        if info is not None:
            if owners is not None and info.get("pid") not in owners:
                continue
            if _owner_running(info):
                res.running += 1
                continue
        elif owners is not None or now - _newest_change(d) < UNOWNED_GRACE_H * 3600:
            continue
        left.append((d, now - _newest_change(d)))
    if left and not dry_run:   # before the folders change: a folder removed whole takes its twin's record with it
        res.wsl_removed = _remove_wsl_twins([d for d, _age in left])
    for d, age in left:
        res.folders += 1
        if age >= keep_days * 86400:
            size = _folder_bytes(d)
            if not dry_run:
                shutil.rmtree(d, ignore_errors=True)
                if d.exists():
                    size -= _folder_bytes(d)
            res.freed_bytes += max(0, size)
            res.removed += 1
        else:
            res.freed_bytes += _prunable_bytes(d) if dry_run else prune_scratch(d)
            res.pruned += 1
    return res


def sweep_scratch_quietly(owners: set[int] | None = None, log: Callable[[str], None] | None = None,
                          what: str = "") -> SweepResult | None:
    """``sweep_scratch`` for a run: never raises; logs a line when it freed something."""
    try:
        res = sweep_scratch(owners=owners)
    except Exception:  # noqa: BLE001 - best effort, must not end a run
        return None
    if log is not None and res.freed_bytes >= 1e6:
        log(f"Scratch{(' ' + what) if what else ''}: {res.summary()}")
    return res


def ascii_name(text: str, limit: int = 60) -> str:
    """A file-name-safe ASCII version of ``text`` (molecule ids like "α-pinene" -> "pinene"): some programs
    (Psi4 on Windows) open files through narrow ANSI paths."""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text).strip("_.-")[:limit] or "job"


@contextlib.contextmanager
def work_dir(prefix: str, keep: bool | None = None) -> Iterator[Path]:
    """A fresh scratch folder for one job (with an owner record, ``make_scratch_dir``). Removed when the block
    succeeds (unless ``keep`` or ``settings.engines.keep_scratch``) or is cancelled; after a failure its inputs
    and logs are kept for inspection but its bulky files go (``prune_scratch``: Psi4's integral files, anything
    over ``KEEP_FAILED_MAX_BYTES``), and an ``ExternalProgramError`` gets the folder appended. A process killed
    inside the block cannot clean up: ``sweep_scratch`` does it later."""
    if keep is None:
        keep = bool(getattr(_engine_settings(), "keep_scratch", False))
    d = make_scratch_dir(prefix)
    try:
        yield d
    except Cancelled:
        shutil.rmtree(d, ignore_errors=True)
        raise
    except ExternalProgramError as exc:
        freed = 0 if keep else prune_scratch(d)
        raise ExternalProgramError(f"{exc}\n(job files kept in {d}"
                                   + (f"; {freed / 1e9:.1f} GB of scratch removed" if freed >= 1e8 else "")
                                   + ")") from exc
    except BaseException:
        if not keep:
            prune_scratch(d)
        raise
    else:
        if not keep:
            shutil.rmtree(d, ignore_errors=True)


# ----------------------------------------------------------------------------------- running
_NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0) if IS_WINDOWS else 0
CREATE_NO_WINDOW = 0x08000000           # subprocess has the constant only on Windows


def popen_args(cmd: Sequence[str], *, via_wsl: bool = False, prio: priority.ChildPriority | None = None,
               system: str | None = None, guard: bool = False) -> tuple[list[str], dict]:
    """(argv, Popen keywords besides cwd/env/stdio) with which ``run_program`` starts ``cmd`` on ``system`` (default
    this one) at the run priority ``prio`` (``priority.options_here``; None = unchanged). ``guard``: the program runs
    under the lifeline ``GUARD`` (a ``wsl:`` program after ``-e``; a native one on POSIX before ``STACK_WRAPPER``), whose
    lifeline is its stdin. A native Windows program needs none: its kill-on-close job ends it (``proctree``).

    Windows: no console window, and the priority class as a creation flag (``BELOW_NORMAL_PRIORITY_CLASS`` /
    ``IDLE_PRIORITY_CLASS``; whatever the program starts inherits it); a ``wsl:`` program's wrapper gets ``nice`` and
    ``ionice`` for the Linux side, which Windows priorities do not reach. POSIX: the program's own session (so a
    cancel kills its process group) under ``sh -c STACK_WRAPPER``, with ``ionice``/``nice`` (Linux) or
    ``taskpolicy -d``/``nice`` (macOS) before the exec. The I/O priority of a Windows program is set once it has
    started (``priority.after_start``)."""
    system = system or sys.platform
    prio = prio or priority.ChildPriority()
    argv = [str(c) for c in cmd]
    if via_wsl:
        argv = [prio.wrap(a) if a == WSL_WRAPPER else a for a in argv]
        if guard and "-e" in argv[1:]:
            at = argv.index("-e", 1) + 1
            argv = [*argv[:at], "sh", "-c", GUARD, *argv[at:]]
    if system == "win32":
        return argv, {"creationflags": CREATE_NO_WINDOW | prio.creationflags}
    if not via_wsl:
        argv = ["/bin/sh", "-c", prio.wrap(STACK_WRAPPER), *argv]
        if guard:
            argv = ["/bin/sh", "-c", GUARD, *argv]
    return argv, {"start_new_session": True}      # own process group, so cancellation kills children


@dataclass
class ProgramRun:
    returncode: int
    seconds: float
    log_file: Path
    cpu_s: float | None = None          # the program's CPU time (user + system), None when it cannot be known
    peak_rss_mb: float | None = None    # its peak resident memory, None when unknown

    def text(self) -> str:
        try:
            return self.log_file.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return ""

    def tail(self, n: int = 40) -> str:
        return "\n".join(self.text().splitlines()[-n:])


def _kill_wsl_side(cwd: Path, linux_cwd: str | None = None) -> None:
    """Kill the Linux process a ``wsl:`` program started (its PID is in ``.qb_pid`` of the folder it ran in:
    ``linux_cwd`` inside WSL, else ``cwd`` through ``/mnt``)."""
    if not linux_cwd:
        if not (cwd / ".qb_pid").is_file():
            return
        linux_cwd = to_wsl_path(cwd.resolve())
    script = ('p=$(cat .qb_pid 2>/dev/null); [ -n "$p" ] || exit 0; kill -TERM "$p" 2>/dev/null; '
              'for i in 1 2 3 4 5 6 7 8 9 10; do kill -0 "$p" 2>/dev/null || exit 0; sleep 0.5; done; '
              'kill -KILL "$p" 2>/dev/null; true')
    # run_probe, not subprocess.run(capture_output=...): wsl.exe's own helpers (a second wsl.exe, wslhost.exe) inherit
    # its pipes, and a timed-out run would wait for them
    proctree.run_probe(["wsl.exe", "--cd", linux_cwd, "-e", "sh", "-c", script], timeout=30)


def _kill_tree(proc: subprocess.Popen, cwd: Path | None = None, via_wsl: bool = False,
               linux_cwd: str | None = None) -> None:
    """Stop ``proc`` and everything it started: the process group on POSIX (SIGTERM, then SIGKILL for
    whatever is left), its kill-on-close job on Windows (``proctree``; ``taskkill /T`` without one), and the Linux
    side of a WSL program (which ran in ``linux_cwd`` inside WSL, or in ``cwd``)."""
    if via_wsl and cwd is not None:
        _kill_wsl_side(cwd, linux_cwd)
    job = proctree.job_of(proc)
    if IS_WINDOWS and job is not None and job.terminate():     # everything in the job, also what outlived its parent
        with contextlib.suppress(subprocess.TimeoutExpired):
            proc.wait(10)
    if proc.poll() is not None:
        return
    try:
        if IS_WINDOWS:
            cp = subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)], capture_output=True,
                                creationflags=_NO_WINDOW, timeout=20)
            if cp.returncode != 0 and proc.poll() is None:
                proc.kill()
        else:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(5)
            except subprocess.TimeoutExpired:
                pass
            with contextlib.suppress(ProcessLookupError, PermissionError):
                os.killpg(proc.pid, signal.SIGKILL)   # members that ignored SIGTERM, or a stuck leader
    except (OSError, subprocess.SubprocessError):
        with contextlib.suppress(OSError):
            proc.kill()
    with contextlib.suppress(subprocess.TimeoutExpired):
        proc.wait(10)


# ------------------------------------------------------------------------- programs a dead process left
#: Folder where ``run_program`` records each program it starts (``<pid>.json``, removed when the program
#: ends), set by a supervised process (a ``dist.lanes`` lane). A program runs in its own session/process
#: group, so it outlives a process that is killed or dies while waiting on it; the supervisor then kills
#: what is recorded (``kill_recorded_programs``). None (the default): nothing is recorded.
_program_registry: Path | None = None


def set_program_registry(folder: str | Path | None) -> None:
    global _program_registry
    _program_registry = Path(folder) if folder else None


def _record_program(proc: subprocess.Popen, cwd: Path, via_wsl: bool, shown: Sequence[str],
                    linux_cwd: str | None = None) -> Path | None:
    if _program_registry is None:
        return None
    try:
        import psutil

        started = psutil.Process(proc.pid).create_time()
    except Exception:  # noqa: BLE001 - already gone, or no access: the pid alone is still worth recording
        started = 0.0
    path = _program_registry / f"{proc.pid}.json"
    tmp = _program_registry / f".{proc.pid}.tmp"
    try:
        _program_registry.mkdir(parents=True, exist_ok=True)
        tmp.write_text(json.dumps({"pid": proc.pid, "started": started, "cwd": str(cwd), "via_wsl": via_wsl,
                                   "wsl_cwd": linux_cwd or "", "cmd": [str(c) for c in shown[:3]]}),
                       encoding="utf-8")
        os.replace(tmp, path)            # never a half-written record
    except OSError:
        return None
    return path


def _kill_recorded(info: dict) -> bool:
    """Kill one recorded program and its children. Returns whether something was (still) running."""
    import psutil

    pid = int(info.get("pid", 0))
    if pid <= 0:
        return False
    cwd = Path(str(info.get("cwd", "")))
    if info.get("via_wsl") and IS_WINDOWS:
        _kill_wsl_side(cwd, str(info.get("wsl_cwd") or "") or None)   # wsl.exe going away does not stop Linux's side
    try:
        same = abs(psutil.Process(pid).create_time() - float(info.get("started") or 0.0)) < 1.0
        alive = True
    except (psutil.NoSuchProcess, psutil.ZombieProcess):
        alive, same = False, False
    except psutil.AccessDenied:
        alive, same = True, False
    if alive and not same:
        return False                     # the pid now belongs to an unrelated process
    if IS_WINDOWS:
        if not alive:
            return False
        with contextlib.suppress(OSError, subprocess.SubprocessError):
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(pid)], capture_output=True,
                           creationflags=_NO_WINDOW, timeout=20)
        return True
    # POSIX: the program leads its own process group (start_new_session); the group can outlive its leader
    hit = False
    for sig, wait in ((signal.SIGTERM, 2.0), (signal.SIGKILL, 0.0)):
        try:
            os.killpg(pid, sig)
            hit = True
        except (ProcessLookupError, PermissionError):
            break
        t0 = time.monotonic()
        while time.monotonic() - t0 < wait:
            try:
                os.killpg(pid, 0)
            except (ProcessLookupError, PermissionError):
                return hit
            time.sleep(0.05)
    return hit


def kill_recorded_programs(folder: str | Path) -> int:
    """Kill every program recorded in ``folder`` (by a process that can no longer clean up after itself)
    and remove the records. Returns the number of programs that were still running."""
    folder = Path(folder)
    if not folder.is_dir():
        return 0
    n = 0
    for path in sorted(folder.glob("*.json")):
        try:
            info = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            info = None
        if isinstance(info, dict):
            with contextlib.suppress(Exception):
                n += bool(_kill_recorded(info))
        with contextlib.suppress(OSError):
            path.unlink()
    return n


# ------------------------------------------------------------------- CPU time and memory of the programs
#: The programs ``run_program`` ran in this thread, for the stage timings of a molecule (``chem.telemetry``): a
#: molecule runs in one thread, so the programs of one of its stages are the records between two snapshots.
class _ProgramUsage(threading.local):
    def __init__(self) -> None:
        self.n = 0                      # programs run so far (the index of the next record)
        self.records: list[dict] = []   # the last RECORDS_KEPT: {name, threads, wall_s, cpu_s, peak_rss_mb}


_usage = _ProgramUsage()
RECORDS_KEPT = 256
_active_lock = threading.Lock()
_active: dict[int, bool] = {}          # running run_program calls -> "another one overlapped it"


def program_count() -> int:
    """How many programs ``run_program`` has run in this thread (``programs_since`` takes it)."""
    return _usage.n


def programs_since(n: int) -> list[dict]:
    """The programs run in this thread since ``program_count()`` returned ``n`` (the last ``RECORDS_KEPT``)."""
    first = _usage.n - len(_usage.records)
    return [dict(r) for r in _usage.records[max(0, n - first):]]


def _note_program(name: str, threads: int, wall: float, cpu: float | None, peak: float | None) -> None:
    _usage.records.append({"name": name, "threads": int(threads), "wall_s": float(wall), "cpu_s": cpu,
                           "peak_rss_mb": peak})
    _usage.n += 1
    if len(_usage.records) > RECORDS_KEPT:
        del _usage.records[:len(_usage.records) - RECORDS_KEPT]


def _children_rusage() -> tuple[float, float] | None:
    """(CPU s, max RSS MB) of this process's waited-for children (POSIX), None on Windows."""
    try:
        import resource
    except ImportError:
        return None
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    rss = ru.ru_maxrss / (2**20 if sys.platform == "darwin" else 1024.0)     # macOS: bytes, Linux: KiB
    return ru.ru_utime + ru.ru_stime, rss


def _k32():
    import ctypes
    from ctypes import wintypes

    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4
    k32.GetProcessTimes.restype = wintypes.BOOL
    return k32


def _windows_usage(proc: subprocess.Popen, job: proctree.Job | None = None) -> tuple[float | None, float | None]:
    """(CPU s, peak memory MB) of a finished program (Windows). With its job object (``proctree.start``): the CPU time
    of every process in the job (a venv's python.exe launcher, a conda wrapper and what they start, as
    getrusage(RUSAGE_CHILDREN) counts them on POSIX), and when it started others, the largest one's peak private
    memory; otherwise the process handle's own times and peak working set (Popen keeps the handle open, so they are
    there after the end)."""
    import ctypes
    from ctypes import wintypes

    k32 = _k32()
    handle = wintypes.HANDLE(int(proc._handle))           # noqa: SLF001 - Popen's process handle on Windows
    cpu = peak = None
    if job:
        cpu, n_processes, job_peak = job.usage()
        if n_processes > 1:
            peak = job_peak
    if cpu is None:
        times = [wintypes.FILETIME() for _ in range(4)]
        if k32.GetProcessTimes(handle, *(ctypes.byref(t) for t in times)):
            def secs(ft) -> float:
                return ((ft.dwHighDateTime << 32) | ft.dwLowDateTime) * 1e-7
            cpu = secs(times[2]) + secs(times[3])         # kernel + user

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

    if peak is None:
        k32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        k32.K32GetProcessMemoryInfo.restype = wintypes.BOOL
        counters = Counters()
        counters.cb = ctypes.sizeof(Counters)
        if k32.K32GetProcessMemoryInfo(handle, ctypes.byref(counters), counters.cb):
            peak = counters.PeakWorkingSetSize / 2**20
    return cpu, peak


class _UsageMeter:
    """CPU time and peak memory of one program run by ``run_program``. Never raises: what cannot be measured is
    None. POSIX: the change of ``getrusage(RUSAGE_CHILDREN)`` across the run, exact for the program and the
    children it waited for, unless another ``run_program`` ran in this process at the same time (then None; the
    lifeline guard waits for the program, so its time counts); the peak memory is the largest resident set among the
    started process and its descendants (the program under the guard, and what it starts: ``ru_maxrss``'s meaning),
    sampled about once a second, and taken from ``ru_maxrss`` when this program set a new maximum. Windows: the times (the program and the processes it starts) and peak memory of its kill-on-close job
    (``proctree.start``; ``run_program`` closes it); nothing for ``wsl.exe`` (the work runs in the Linux VM) or a
    batch-file launcher."""

    SAMPLE_EVERY_S = 1.0

    def __init__(self, via_wsl: bool, launcher: bool) -> None:
        self.ok = not via_wsl and not launcher
        self.before = None
        self.proc = None
        self.ps = None
        self.job = None
        self.peak = None
        self.next_sample = 0.0
        self.key = id(self)
        try:
            with _active_lock:
                if _active:
                    for k in _active:
                        _active[k] = True
                _active[self.key] = bool(_active)
            self.before = _children_rusage() if not IS_WINDOWS else None
        except Exception:  # noqa: BLE001 - measuring must never stop a program
            self.ok = False

    def started(self, proc: subprocess.Popen) -> None:
        self.proc = proc
        if not self.ok:
            return
        if IS_WINDOWS:
            self.job = proctree.job_of(proc)
            return
        try:
            import psutil

            self.ps = psutil.Process(proc.pid)
        except Exception:  # noqa: BLE001
            self.ps = None

    def poll(self) -> None:
        if self.ps is None:
            return
        now = time.monotonic()
        if now < self.next_sample:
            return
        self.next_sample = now + self.SAMPLE_EVERY_S
        try:
            rss = self.ps.memory_info().rss
        except Exception:  # noqa: BLE001 - gone between polls
            self.ps = None
            return
        try:      # the program itself runs under the lifeline guard (GUARD): its largest descendant, as ru_maxrss counts
            kids = self.ps.children(recursive=True)
        except Exception:  # noqa: BLE001
            kids = []
        for kid in kids:
            with contextlib.suppress(Exception):
                rss = max(rss, kid.memory_info().rss)
        rss /= 2**20
        self.peak = rss if self.peak is None else max(self.peak, rss)

    def finish(self) -> tuple[float | None, float | None]:
        try:
            with _active_lock:
                overlapped = _active.pop(self.key, False)
            if not self.ok or self.proc is None or self.proc.returncode is None:
                return None, None
            if IS_WINDOWS:
                return _windows_usage(self.proc, self.job)
            after = _children_rusage()
            if after is None or self.before is None:
                return None, self.peak
            cpu = None if overlapped else max(0.0, after[0] - self.before[0])
            peak = self.peak
            if after[1] > self.before[1]:             # this program set a new maximum: its own peak
                peak = max(peak or 0.0, after[1])
            return cpu, peak
        except Exception:  # noqa: BLE001
            return None, None
        finally:
            self.job = None                   # the job is the program's (run_program releases it)


def program_name(cmd: Sequence[str]) -> str:
    """'crest' for a command line (the program after the WSL launcher and its wrapper, without .exe)."""
    parts = [str(c) for c in cmd]
    if WSL_WRAPPER in parts and parts.index(WSL_WRAPPER) + 1 < len(parts):
        prog = parts[parts.index(WSL_WRAPPER) + 1]
    else:
        prog = parts[0] if parts else ""
    name = re.split(r"[\\/]", prog)[-1]
    return name[:-4] if name.lower().endswith((".exe", ".bat", ".cmd")) else name


def _add_wsl_output(out, linux_dir: str, name: str, program: str, log: Callable[[str], None] | None) -> None:
    """Append the bounded copy of a WSL program's output file (``wsl_scratch.output_tail``) to its open log ``out``;
    a line saying why when it cannot be read. Never raises."""
    from . import wsl_scratch

    try:
        text, size = wsl_scratch.output_tail(linux_dir, name)
    except Exception as exc:  # noqa: BLE001 - the program's result matters more than its log
        text, size = f"[QuantaBench: could not read {name} inside WSL ({exc})]\n", 0
    with contextlib.suppress(OSError, ValueError):
        out.seek(0, os.SEEK_END)                  # after whatever wsl.exe itself wrote
        out.write(text.encode("utf-8", errors="replace"))
        out.flush()
    if log and size > LOUD_OUTPUT_BYTES:
        log(f"  WARNING: {program} wrote {size / 2**20:.0f} MB of output inside WSL; the log has its first and last "
            "lines, repeated lines collapsed")


def run_program(cmd: Sequence[str], cwd: str | Path, *, threads: int = 1, env: dict[str, str] | None = None,
                stdin_text: str | None = None, timeout: float | None = None, log_name: str = "program.log",
                should_stop: Callable[[], bool] | None = None, log: Callable[[str], None] | None = None,
                check: bool = True, poll_s: float = 0.2, program_cwd: str | None = None,
                program_log: str | None = None) -> ProgramRun:
    """Run ``cmd`` in ``cwd``; stdout+stderr go to ``cwd/log_name``.

    ``cmd[0]`` may be a ``ProgramInfo.command()`` prefix, including the WSL launcher; file arguments
    must be relative to ``cwd``. ``env`` is a full environment (use ``program_env``); ``None`` means
    ``program_env(threads)``. ``should_stop`` is polled every ``poll_s`` seconds: when it returns True the
    whole process tree is killed and ``Cancelled`` is raised. A timeout raises ``ExternalProgramError``,
    so does a non-zero exit when ``check`` (with the last lines of the log).

    ``program_cwd``: the folder the program runs in when it is not ``cwd`` (which then holds only the log): for a
    WSL program a Linux path inside WSL (``chem.wsl_scratch``), so its files never cross to the Windows disk.

    ``program_log``: with such a ``program_cwd``, the file there that takes the program's stdout and stderr (the WSL
    wrapper, ``WSL_LOG_VAR``), so they do not stream through wsl.exe into ``cwd/log_name`` as many small writes to
    NTFS. When it ends (or is killed at the time limit) a bounded copy of it is added to ``cwd/log_name``
    (``wsl_scratch.output_tail``: the first and last lines, repeated lines collapsed). Ignored for other programs.

    The program cannot outlive this process. On Windows it runs in a kill-on-close job of its own
    (``proctree.start``), closed when it ends (which also ends what it left running). A ``wsl:`` program, and every
    program on Linux and macOS, runs under the lifeline ``GUARD`` (unless ``stdin_text`` is given): its process group is
    killed when this process dies, however it dies. ``proc.pid`` is then the guard's, the leader of that group.
    """
    cwd = Path(cwd)
    cwd.mkdir(parents=True, exist_ok=True)
    cmd = [str(c) for c in cmd]
    via_wsl = bool(cmd) and Path(cmd[0]).name.lower() in ("wsl.exe", "wsl")
    linux_cwd = program_cwd if via_wsl and program_cwd else None
    if via_wsl:
        cmd = [cmd[0], "--cd", linux_cwd or to_wsl_path(cwd.resolve()), *cmd[1:]]
    if env is None:
        env = program_env(threads, via_wsl=via_wsl)
    inner_log = program_log if linux_cwd and program_log else None
    if inner_log:
        env = {**env, WSL_LOG_VAR: inner_log}
        names = [x for x in env.get("WSLENV", "").split(":") if x]
        env["WSLENV"] = ":".join(dict.fromkeys([*names, f"{WSL_LOG_VAR}/u"]))
    if timeout is None:
        limit = float(getattr(_engine_settings(), "timeout_s", 0) or 0)
        timeout = limit if limit > 0 else None
    shown = cmd
    prio = priority.options_here(via_wsl)          # the run priority in force in this thread (never raised)
    # the lifeline GUARD: its stdin (wsl.exe's) is a pipe held open and never written; a native Windows program has its job
    guard = stdin_text is None and (via_wsl or not IS_WINDOWS)
    cmd, start_kwargs = popen_args(cmd, via_wsl=via_wsl, prio=prio, guard=guard)
    log_file = cwd / log_name
    t0 = time.perf_counter()
    if log:
        log(f"  $ {' '.join(shown)}")
    name = program_name(shown)
    usage: tuple[float | None, float | None] = (None, None)
    with open(log_file, "wb") as out:
        # a native program's own folder (program_cwd), else cwd (also for wsl.exe, which takes its folder from --cd)
        kwargs: dict = {"cwd": str(program_cwd if program_cwd and not via_wsl else cwd), "env": env, "stdout": out,
                        "stderr": subprocess.STDOUT,
                        "stdin": subprocess.PIPE if stdin_text is not None or guard else subprocess.DEVNULL,
                        **start_kwargs}
        if not IS_WINDOWS and not Path(shown[0]).is_file() and shutil.which(shown[0]) is None:
            raise ExternalProgramError(f"could not start {shown[0]}: no such program")
        meter = _UsageMeter(via_wsl, launcher=IS_WINDOWS and Path(shown[0]).suffix.lower() in (".bat", ".cmd"))
        try:
            proc = proctree.start(cmd, **kwargs)  # Windows: in a kill-on-close job (proctree.job_of)
        except OSError as exc:
            meter.finish()
            raise ExternalProgramError(f"could not start {shown[0]}: {exc}") from exc
        priority.after_start(proc.pid, prio)     # Windows: the program's I/O priority
        meter.started(proc)
        record = _record_program(proc, cwd, via_wsl, shown, linux_cwd)
        try:
            if stdin_text is not None:
                try:
                    proc.stdin.write(stdin_text.encode())
                    proc.stdin.close()
                except OSError:
                    pass
            while True:
                try:
                    proc.wait(poll_s)
                    break
                except subprocess.TimeoutExpired:
                    pass
                meter.poll()
                if should_stop is not None and should_stop():
                    raise Cancelled()
                if timeout is not None and time.perf_counter() - t0 > timeout:
                    _kill_tree(proc, cwd, via_wsl, linux_cwd)
                    if inner_log:
                        _add_wsl_output(out, linux_cwd, inner_log, name, log)
                    run = ProgramRun(-1, time.perf_counter() - t0, log_file)
                    raise ExternalProgramError(f"{Path(shown[0]).name} timed out after {timeout:.0f} s\n"
                                               f"{run.tail()}")
            if inner_log:
                _add_wsl_output(out, linux_cwd, inner_log, name, log)
        except BaseException:
            # Cancel, Ctrl+C (the child has its own session, so SIGINT never reaches it), or any error in
            # should_stop/log: never leave the program running.
            _kill_tree(proc, cwd, via_wsl, linux_cwd)
            raise
        finally:
            if record is not None:
                with contextlib.suppress(OSError):
                    record.unlink()
            usage = meter.finish()            # also for a program that was stopped: the time it used counts
            if guard and proc.stdin is not None:
                with contextlib.suppress(OSError):
                    proc.stdin.close()
            proctree.release(proc)            # after the meter read the job's accounting
            with contextlib.suppress(Exception):
                _note_program(name, threads, time.perf_counter() - t0, *usage)
    run = ProgramRun(proc.returncode, time.perf_counter() - t0, log_file, *usage)
    if check and run.returncode != 0:
        raise ExternalProgramError(f"{' '.join(shown[:3])} exited with code {run.returncode}\n{run.tail()}")
    return run


# ----------------------------------------------------------------------------------- reporting
def report(names: Sequence[str] | None = None) -> list[tuple[str, ProgramInfo | None, str]]:
    """(name, info or None, install hint) for ``doctor`` and the Settings dialog."""
    out = []
    for name in names or PROGRAMS:
        out.append((name, find_program(name, probe_wsl=True), PROGRAMS[name].install_hint))
    return out
