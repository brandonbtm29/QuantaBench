"""Machine profiles: what this computer can run, and how fast.

CONTRACT (implemented by the profile builder; field names are fixed, more may be added):

    MachineProfile (JSON round trip with to_dict/from_dict; unknown keys ignored)
    local_profile(bench: bool = False, methods=None) -> MachineProfile
        hardware from resources.detect(), engines from engines.all_engines()/available(), external
        programs from external.report(); with bench=True, throughput["<method>@<device>"] in molecules per
        hour on a fixed small PFAS set (see benchmark()); "<method>+<solvent>@<device>" for a benchmark in
        implicit solvent (``bench_method``), so water and gas phase never share a key.
    save_profile(p) -> Path      settings_dir()/machines/<name>.json (atomic write)
    load_profiles() -> list[MachineProfile]    every machine in the registry, newest first
    machine_name() -> str         stable, lowercase hostname (Tailscale MagicDNS-style)
    throughput_for(p, method, device="auto") -> float | None
    md_throughput (MD-BENCH-1): ns/day of a LAMMPS liquid per accelerator and dispersion variant, measured only
        when asked for (``machines --bench md``, ``worker --bench-methods ...,md``; ``md.bench`` has the schema)

The registry folder is synced (SyncThing), so it may hold stale files, half-written ones, SyncThing
conflict copies (``name.sync-conflict-....json``) and files written by newer or older QuantaBench versions.
``load_profiles`` skips what it cannot read, coerces wrong types to defaults, and keeps the newest profile
per machine name.

Throughput is measured on ``BENCH_SET`` (five PFAS anions) with a short protocol (``BENCH_PROTOCOL``: 4
conformers, the 2 best refined, no files, no xTB properties). The numbers are molecules per hour *for that
protocol*: a production run with 50 conformers is much slower, but the ratio between machines, which is
all ``dist.plan`` needs, carries over roughly. ``machines --bench-set mixed`` adds neutral baseline organics
and one larger molecule (``BENCH_SETS``; the set is recorded in ``benchmarks[key]["set"]``), and
``machines --solvent water`` benchmarks in implicit water where the engine has a model for it, keyed
``<method>+water@<device>``. Readers (``throughput_for``, ``best_throughput``, ``dist.speed``,
``dist.plan.auto_weight``, ``client.resolve_weights``, ``dist.lanes.plan_auto``) are given
``bench_method(method, solvent)``, so a run in water only ever uses water benchmarks.

"md" in a benchmark list (``MD_METHOD``) is not an engine: it runs ``md.bench.run_md_benchmark`` (a few minutes of
LAMMPS on the CPU and the GPU package) into ``md_throughput``. It is never part of the default list, so a worker's
start-up benchmark stays as short as before unless "md" is asked for.
"""

from __future__ import annotations

import functools
import json
import math
import platform
import socket
import sys
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field, fields
from datetime import UTC, datetime
from pathlib import Path

BENCH_VERSION = 1
#: (id, SMILES) of the benchmark molecules: PFAS anions as they occur at pH 7 (no protonation step needed).
BENCH_SET: tuple[tuple[str, str], ...] = (
    ("TFA", "[O-]C(=O)C(F)(F)F"),
    ("PFBA", "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F"),
    ("PFHxA", "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("PFOA", "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("PFBS", "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
)
#: ``machines --bench-set``: "pfas" (the default, ``BENCH_SET``) or "mixed": the PFAS anions plus neutral
#: baseline organics of the QSAR cohorts' kind (a solvent, an aromatic, a heterocycle, a triazine pesticide)
#: and one larger, H-rich molecule (cholesterol, 74 atoms), for engines whose speed depends on size and charge
BENCH_SETS: dict[str, tuple[tuple[str, str], ...]] = {
    "pfas": BENCH_SET,
    "mixed": BENCH_SET + (
        ("ethanol", "CCO"),
        ("toluene", "Cc1ccccc1"),
        ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("atrazine", "CCNc1nc(Cl)nc(NC(C)C)n1"),
        ("cholesterol", "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"),
    ),
}
#: BuildConfig overrides for the benchmark (the rest are BuildConfig defaults, not the user's settings).
BENCH_PROTOCOL = {"max_conformers": 4, "refine_top": 2, "protonate": False, "xtb_properties": False,
                  "write_files": False, "frequencies": False, "conformer_search": "rdkit", "solvent": "",
                  "qm_method": "", "seed": 42}
DEFAULT_BENCH_METHODS = ("mmff", "gfn1-xtb", "gfn2-xtb", "aimnet2")
#: in a benchmark list (``machines --bench``, ``worker --bench-methods``): the LAMMPS MD benchmark (``md.bench``)
MD_METHOD = "md"
DXTB_METHODS = ("gfn1-xtb", "gfn2-xtb")    # run where torch_compat.dxtb_device puts them
DEFAULT_MAX_SECONDS = 60.0         # per method and device: two devices stay within ~2 minutes per method
MIN_SECONDS = 5.0                  # a fast engine repeats the set (up to MAX_PASSES times) until this long
MAX_PASSES = 20
STALE_DAYS = 30.0


@dataclass
class MachineProfile:
    name: str
    os: str = ""
    arch: str = ""
    python: str = ""
    quantabench_version: str = ""
    cpu: str = ""
    physical_cores: int = 0
    logical_cores: int = 0
    ram_gb: float = 0.0
    gpus: list[dict] = field(default_factory=list)       # {"index", "name", "memory_gb", "backend"}
    torch: str = ""                                       # torch version, "" if missing
    engines: dict[str, bool] = field(default_factory=dict)
    programs: dict[str, str] = field(default_factory=dict)   # program -> version ("" = missing)
    throughput: dict[str, float] = field(default_factory=dict)  # "<method>@<device>" -> molecules/hour
    address: str = ""                                     # worker URL, e.g. http://100.64.0.10:8765
    updated: str = ""                                     # ISO-8601 UTC
    # -- added by the profile builder
    commit: str = ""                                      # git commit of the checkout QuantaBench runs from
    wsl: bool = False                                     # this profile describes a WSL2 instance
    torch_backend: str = ""                               # "rocm" | "cuda" | "mps" | "cpu" | "none"
    wsl_programs: list[str] = field(default_factory=list)    # programs that run through WSL (``wsl:`` paths)
    benchmarks: dict[str, dict] = field(default_factory=dict)  # key -> {molecules, seconds, threads, date, ...}
    notes: list[str] = field(default_factory=list)
    # -- MD-BENCH-1: {"lammps", "packages", "system", "variants": {"cpu-ewald": {"ns_per_day", ...}}, ...}
    md_throughput: dict = field(default_factory=dict)
    # -- OPENMM-1: the OpenMM environment and its platforms ({"version", "python", "source", "platforms": [{"name",
    # "precisions", "devices"}]}, or {"error"}); {} when not probed
    openmm: dict = field(default_factory=dict)
    # -- GPU-LABEL-1: the checkout's Python environments and their PyTorch ({"name": ".venv-rocm", "label":
    # "QuantaBench (AMD GPU)", "torch", "build", "current"}; ``gpu_use.TorchEnv``), and the GPU's name as the OS lists
    # it (Windows: the registry), for the labels of what GPU each engine can use (``gpu_use.profile_uses``)
    torch_environments: list[dict] = field(default_factory=list)
    gpu_adapter: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> MachineProfile:
        """Profile from JSON. Unknown keys are ignored; a value of the wrong type (a partial or hand-edited
        file) falls back to the default, so one bad field never hides a machine."""
        if not isinstance(d, dict):
            raise TypeError("a machine profile must be a JSON object")
        name = d.get("name")
        if not isinstance(name, str) or not name.strip():
            raise ValueError("a machine profile needs a name")
        out = cls(name=name.strip())
        for f in fields(cls):
            if f.name == "name" or f.name not in d:
                continue
            ok, value = _coerce(getattr(out, f.name), d[f.name], f.name)
            if ok:
                setattr(out, f.name, value)
        return out


def _coerce(default, value, name: str) -> tuple[bool, object]:
    if isinstance(default, bool):
        return isinstance(value, bool), value
    if isinstance(default, float):
        ok = isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)
        return ok, float(value) if ok else value
    if isinstance(default, int):
        return isinstance(value, int) and not isinstance(value, bool), value
    if isinstance(default, str):
        return isinstance(value, str), value
    if isinstance(default, list):
        if not isinstance(value, list):
            return False, value
        if name in ("gpus", "torch_environments"):
            return True, [g for g in value if isinstance(g, dict)]
        return True, [x for x in value if isinstance(x, str)]
    if isinstance(default, dict):
        if not isinstance(value, dict):
            return False, value
        if name == "engines":
            return True, {str(k): v for k, v in value.items() if isinstance(v, bool)}
        if name == "programs":
            return True, {str(k): v for k, v in value.items() if isinstance(v, str)}
        if name == "throughput":
            return True, {str(k): float(v) for k, v in value.items()
                          if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) and v >= 0}
        if name == "benchmarks":
            return True, {str(k): v for k, v in value.items() if isinstance(v, dict)}
        if name == "md_throughput":
            from ..md.bench import clean_record

            return True, clean_record(value)
        return True, value
    return True, value


def _now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


def machine_name() -> str:
    """Lowercase short hostname, like a Tailscale MagicDNS name ("BENCH-PC" -> "bench-pc"). WSL2 takes the
    Windows computer name as its hostname, so a WSL instance gets "-wsl" appended: it has its own engines and
    programs, and must not overwrite the Windows profile of the same computer."""
    from .. import resources
    from .plan import norm_name

    host = (_macos_local_hostname() if sys.platform == "darwin" else "") or socket.gethostname()
    name = safe_machine_name(host.split(".")[0])
    return f"{name}-wsl" if resources.is_wsl() else name


@functools.lru_cache(maxsize=1)
def _macos_local_hostname() -> str:
    """macOS: the Bonjour name set in System Settings > General > Sharing ("Bench-Mac"), "" if unknown.
    ``socket.gethostname()`` on a Mac follows the network (reverse DNS: on Tailscale it became
    "Bench-MBP.tail....ts.net"), so one Mac showed up under two names in the registry."""
    import subprocess

    try:
        out = subprocess.run(["scutil", "--get", "LocalHostName"], capture_output=True, text=True, timeout=5)
    except (OSError, subprocess.SubprocessError):
        return ""
    return out.stdout.strip() if out.returncode == 0 else ""


MAX_MACHINE_NAME = 48     # room for "-wsl" and run-folder suffixes within the 60-character label limit


def safe_machine_name(hostname: str) -> str:
    """``norm_name`` of a hostname, reduced to the characters a folder name and a worker label accept and at
    most ``MAX_MACHINE_NAME`` long (a long name keeps its start plus a short hash, so it stays unique; cloud
    runners have names like "sjc22-bt149-7e2e954b-e1e6-...")."""
    import hashlib
    import re

    from .plan import norm_name

    name = re.sub(r"[^a-z0-9._+-]", "-", norm_name(hostname)).strip("-._+") or "localhost"
    if len(name) > MAX_MACHINE_NAME:
        digest = hashlib.sha256(name.encode("utf-8")).hexdigest()[:6]
        name = f"{name[:MAX_MACHINE_NAME - 7].rstrip('-._+')}-{digest}"
    return name


def resolve_lanes(explicit: str | None = None, cfg=None, log: Callable[[str], None] | None = None,
                  settings=None) -> tuple[list, str]:
    """(lanes, spec) for a batch on this machine: the one lookup that ``build``, the GUI, the worker and the
    local share of ``grid build`` use.

    ``explicit`` (``--lanes``, a job's own spec): parsed as given, and a spec this machine cannot use raises
    ``ValueError`` (a usage error). Otherwise this machine's spec from the settings (``Settings.lanes_for``:
    its ``dist.machine_lanes`` entry, else ``dist.lanes``); the settings file is shared by every machine, so a
    spec that does not fit here is logged and the batch runs in one lane instead.
    """
    from .. import settings as settings_mod
    from . import lanes as lanes_mod

    if explicit is not None and str(explicit).strip():
        spec = str(explicit).strip()
        return lanes_mod.parse_lanes(spec, cfg), spec
    s = settings if settings is not None else settings_mod.load()
    spec = s.lanes_for(machine_name())
    try:
        return lanes_mod.parse_lanes(spec, cfg), spec
    except ValueError as exc:
        if log is not None:
            log(f"Warning: lane spec {spec!r} from the settings does not fit {machine_name()} ({exc}); running "
                "in one lane. Set this machine's own spec in Settings > Compute > Parallel lanes.")
        return lanes_mod.parse_lanes("1", cfg), "1"


def registry_dir() -> Path:
    from .. import settings as settings_mod

    return settings_mod.settings_dir() / "machines"


def save_profile(p: MachineProfile) -> Path:
    d = registry_dir()
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"{p.name}.json"
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(p.to_dict(), indent=2) + "\n", encoding="utf-8")
    for attempt in range(5):  # on Windows, SyncThing or an editor may hold the file open for a moment
        try:
            tmp.replace(path)
            break
        except PermissionError:
            if attempt == 4:
                raise
            time.sleep(0.2 * (attempt + 1))
    return path


def _read_profile(path: Path) -> MachineProfile | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict) and not isinstance(data.get("name"), str):
            data = {**data, "name": path.stem.split(".")[0]}   # partial file: the file name is the machine
        return MachineProfile.from_dict(data)
    except (OSError, ValueError, TypeError):
        return None


def _updated_ts(p: MachineProfile) -> float:
    try:
        dt = datetime.fromisoformat(p.updated)
    except (TypeError, ValueError):
        return 0.0
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=UTC)
    return dt.timestamp()


def load_profiles() -> list[MachineProfile]:
    """Every machine in the registry, newest first, one entry per machine name. Unreadable files are skipped;
    of several files for one machine (e.g. a SyncThing conflict copy) the most recently updated wins."""
    d = registry_dir()
    if not d.is_dir():
        return []
    best: dict[str, MachineProfile] = {}
    for path in sorted(d.glob("*.json")):
        if path.name.startswith("."):
            continue
        p = _read_profile(path)
        if p is None:
            continue
        old = best.get(p.name)
        if old is None or _updated_ts(p) > _updated_ts(old):
            best[p.name] = p
    return sorted(best.values(), key=lambda p: (_updated_ts(p), p.name), reverse=True)


def load_profile(name: str) -> MachineProfile | None:
    for p in load_profiles():
        if p.name == name:
            return p
    return None


def profile_age_s(p: MachineProfile, now: float | None = None) -> float | None:
    ts = _updated_ts(p)
    if ts <= 0:
        return None
    return max(0.0, (time.time() if now is None else now) - ts)


def format_age(seconds: float | None) -> str:
    if seconds is None:
        return "unknown age"
    if seconds < 90:
        return "just now"
    for unit, size in (("d", 86400), ("h", 3600), ("min", 60)):
        if seconds >= size:
            return f"{seconds / size:.0f} {unit} ago"
    return "just now"


# --------------------------------------------------------------------------------- throughput
def bench_method(method: str, solvent: str = "") -> str:
    """The method part of a throughput key: ``method``, or ``method+<solvent>`` when the run is in implicit
    solvent and the engine models it (``engines.supports_solvent``; otherwise it runs in gas phase, and so
    does its key). "auto" stays as it is (the engine is chosen per molecule)."""
    from ..chem import engines, solvents

    base, _ = split_method(method)
    solvent = solvents.canonical(solvent) if solvent else ""
    if not solvent or base == "auto" or base not in engines.all_engines():
        return base
    return f"{base}+{solvent}" if engines.supports_solvent(base, solvent) else base


def split_method(method: str) -> tuple[str, str]:
    """("tblite-gfn2", "water") for "tblite-gfn2+water"; (method, "") for a gas-phase key."""
    base, _, solvent = method.partition("+")
    return base, solvent


def _split_key(key: str) -> tuple[str, str]:
    """(method part with any +solvent suffix, device) of a throughput key."""
    m, _, dev = key.partition("@")
    return m, dev


def best_throughput(p: MachineProfile, method: str) -> tuple[str, float] | None:
    """(key, molecules/hour) of the fastest measured device for ``method`` (a ``bench_method``: gas-phase
    keys for a bare method, ``+water`` keys for "method+water"), or None."""
    hits = [(k, float(v)) for k, v in p.throughput.items() if _split_key(k)[0] == method and v > 0]
    return max(hits, key=lambda kv: kv[1]) if hits else None


def device_keys(method: str, device: str) -> list[str]:
    """The throughput keys that measure ``method`` (a ``bench_method``) on ``device``, best first. A GPU lane in the
    GPU environment (ENV-1, "gpuenv:cuda:0") has two: ``<method>@gpuenv:cuda:0``, measured from this environment
    through the helper (``machines --bench`` in an environment whose PyTorch has no GPU), and ``<method>@cuda:0``,
    the GPU environment's own number (measured in it, from its own launcher)."""
    from .. import gpu_env

    keys = [f"{method}@{device}"]
    helper = gpu_env.split(device)[1]
    if helper:
        keys.append(f"{method}@{helper}")
    return keys


def throughput_key(p: MachineProfile, method: str, device: str = "auto") -> str:
    """The key ``throughput_for`` reads for ``method`` on ``device`` (``device_keys``; "auto": the fastest device's),
    "" when none is measured."""
    if device == "auto":
        hit = best_throughput(p, method)
        return hit[0] if hit else ""
    for key in device_keys(method, device):
        if p.throughput.get(key) is not None:
            return key
    return ""


def throughput_for(p: MachineProfile, method: str, device: str = "auto") -> float | None:
    """Measured molecules/hour for ``method`` (a ``bench_method``) on ``device``; "auto" = the machine's
    fastest device. A "gpuenv:" device reads the GPU environment's numbers (``device_keys``)."""
    key = throughput_key(p, method, device)
    return float(p.throughput[key]) if key else None


# --------------------------------------------------------------------------------- local machine
def git_commit(root: Path | None = None) -> str:
    """Short commit (12 hex digits) of the source checkout this package runs from, "" for an installed
    package. Reads ``.git`` directly (worktrees and packed refs included): no git program needed."""
    from .. import settings as settings_mod

    root = root or settings_mod.repo_root()
    if root is None:
        return ""
    try:
        git = root / ".git"
        if git.is_file():  # worktree or submodule: "gitdir: <path>"
            text = git.read_text(encoding="utf-8").strip()
            if not text.startswith("gitdir:"):
                return ""
            git = (root / text[len("gitdir:"):].strip()).resolve()
        if not git.is_dir():
            return ""
        head = (git / "HEAD").read_text(encoding="utf-8").strip()
        if not head.startswith("ref:"):
            return head[:12]
        ref = head[4:].strip()
        common = git
        if (git / "commondir").is_file():
            common = (git / (git / "commondir").read_text(encoding="utf-8").strip()).resolve()
        for base in (git, common):
            if (base / ref).is_file():
                return (base / ref).read_text(encoding="utf-8").strip()[:12]
        packed = common / "packed-refs"
        if packed.is_file():
            for line in packed.read_text(encoding="utf-8").splitlines():
                sha, _, name = line.partition(" ")
                if name.strip() == ref:
                    return sha[:12]
    except OSError:
        return ""
    return ""


def _programs(probe_wsl: bool) -> tuple[dict[str, str], list[str]]:
    from ..chem import external

    progs: dict[str, str] = {}
    via_wsl: list[str] = []
    for name in (n for n, spec in external.PROGRAMS.items() if spec.engine):   # not file tools (obabel)
        try:
            info = external.find_program(name, probe_wsl=probe_wsl)
        except Exception:  # a broken settings path must not break the profile
            info = None
        if info is None:
            progs[name] = ""
            continue
        progs[name] = info.version or "unknown"
        if info.via_wsl:
            via_wsl.append(name)
    return progs, via_wsl


def _configured_address(name: str) -> str:
    from .. import settings as settings_mod

    try:
        workers = settings_mod.load().dist.workers
    except Exception:
        return ""
    return str(workers.get(name, "") or "")


def split_md(methods) -> tuple[list[str] | None, bool]:
    """(engine methods, whether the MD benchmark is wanted) of a benchmark list: None = the default engines
    (no list, or only "default"); [] = no engines (the list was only "md"). "default" next to other names
    stays in the list (``expand_methods`` replaces it)."""
    if not methods:
        return None, False
    items = [str(m).strip() for m in methods if m and str(m).strip()]
    md = MD_METHOD in items
    rest = [m for m in items if m != MD_METHOD]
    if not rest:
        return ([] if md else None), md
    if rest == ["default"]:
        return None, md
    return rest, md


def expand_methods(methods: Sequence[str] | None, engines: dict) -> list[str]:
    """Engine methods to benchmark: ``methods`` with "default" replaced by the available ones of
    ``DEFAULT_BENCH_METHODS`` (``engines``: method -> available); None = those defaults."""
    defaults = [m for m in DEFAULT_BENCH_METHODS if engines.get(m)]
    if methods is None:
        return defaults
    out: list[str] = []
    for m in methods:
        for x in (defaults if m == "default" else [m]):
            if x not in out:
                out.append(x)
    return out


def local_profile(bench: bool = False, methods=None, *, devices: Sequence[str] | None = None,
                  probe_wsl: bool = False, keep_previous: bool = True, address: str | None = None,
                  max_seconds: float = DEFAULT_MAX_SECONDS, should_stop: Callable[[], bool] | None = None,
                  log: Callable[[str], None] | None = None, solvent: str = "",
                  bench_set: str = "pfas", md_options: dict | None = None) -> MachineProfile:
    """This machine's profile. ``bench``: also measure throughput for ``methods`` (default: the available
    ones of ``DEFAULT_BENCH_METHODS``) on ``devices`` (default: CPU, plus each GPU for GPU-capable engines).
    "md" in ``methods`` (``MD_METHOD``) also runs the MD benchmark (``md.bench.run_md_benchmark`` with
    ``md_options``: size, variants, threads, steps), into ``md_throughput``; ["md"] alone runs only that.

    ``keep_previous``: measurements and the worker address already in this machine's registry file are
    kept unless measured again (a failed re-measurement drops the old number; MD variants likewise, each on
    its own, ``md.bench.merge``). ``address``: the worker's URL (the worker passes it); otherwise
    ``settings.dist.workers[<name>]``, else the stored one.
    ``probe_wsl``: also ask programs that run through WSL for their version (starting WSL takes seconds).
    """
    from .. import __version__, resources
    from ..chem import engines as engines_mod

    log = log or (lambda _msg: None)
    rep = resources.detect()
    name = machine_name()
    progs, via_wsl = _programs(probe_wsl)
    p = MachineProfile(
        name=name,
        os=rep.os + (" (WSL2)" if rep.wsl else ""),
        arch=platform.machine(),
        python=rep.python,
        quantabench_version=__version__,
        cpu=rep.cpu_name,
        physical_cores=rep.physical_cores,
        logical_cores=rep.logical_cores,
        ram_gb=round(rep.ram_gb, 1),
        gpus=[{"index": g.index, "name": g.name, "memory_gb": round(g.total_memory_gb, 1), "backend": g.backend,
               "arch": g.arch} for g in rep.gpus],
        torch=rep.torch_version if not rep.torch_version.startswith("import failed") else "",
        engines={k: bool(engines_mod.available(k)[0]) for k in engines_mod.all_engines()},
        programs=progs,
        address=address or _configured_address(name),
        updated=_now(),
        commit=git_commit(),
        wsl=rep.wsl,
        torch_backend=rep.torch_backend,
        wsl_programs=via_wsl,
        notes=list(rep.notes),
    )
    try:                                        # OPENMM-1: which OpenMM platforms this machine has
        from ..md import openmm_engine as OE

        desc = OE.probe_platforms()
        p.openmm = ({"error": desc["error"]} if desc.get("error") else
                    {"version": desc.get("version", ""), "source": desc.get("source", ""),
                     "platforms": [{k: q.get(k) for k in ("name", "precisions", "devices", "fp64") if k in q}
                                   for q in desc.get("platforms", []) if q.get("name") != "Reference"]})
    except Exception as exc:  # noqa: BLE001 - a profile never fails on it
        p.openmm = {"error": f"{type(exc).__name__}: {exc}"}
    try:                                        # GPU-LABEL-1: the other environments' PyTorch, the GPU's name
        from .. import gpu_use

        p.torch_environments = [e.to_dict() for e in gpu_use.torch_environments()]
        p.gpu_adapter = gpu_use.display_gpu()
    except Exception:  # noqa: BLE001, S110 - only labels
        pass
    measured: dict[str, dict] = {}
    if bench:
        engine_methods, want_md = split_md(methods)
        wanted = expand_methods(engine_methods, p.engines)
        if wanted or not want_md:
            p.throughput = benchmark(wanted, devices, max_seconds=max_seconds, should_stop=should_stop, log=log,
                                     details=measured, gpus=rep.gpus, solvent=solvent, bench_set=bench_set)
        p.benchmarks = measured
        if want_md and not (should_stop and should_stop()):
            from ..md import bench as md_bench

            opts = dict(md_options or {})
            log("MD benchmark (LAMMPS; md.bench): ns/day of liquid C6F14 per accelerator and dispersion variant")
            p.md_throughput = md_bench.run_md_benchmark(opts.pop("variants", None), max_seconds=max_seconds,
                                                        should_stop=should_stop, log=log, **opts)
    if keep_previous:
        prev = load_profile(name)
        if prev is not None:
            for key, value in prev.throughput.items():
                if key not in measured:
                    p.throughput.setdefault(key, value)
            for key, info in prev.benchmarks.items():
                p.benchmarks.setdefault(key, info)
            if prev.md_throughput:
                from ..md import bench as md_bench

                p.md_throughput = md_bench.merge(prev.md_throughput, p.md_throughput)
            if not p.address:
                p.address = prev.address
    return p


# --------------------------------------------------------------------------------- benchmark
def bench_molecules(bench_set: str = "pfas"):
    from ..chem.inputs import from_smiles

    if bench_set not in BENCH_SETS:
        raise ValueError(f"unknown benchmark set {bench_set!r} (known: {', '.join(BENCH_SETS)})")
    return [from_smiles(smi, id=ident) for ident, smi in BENCH_SETS[bench_set]]


def set_label(mols) -> str:
    """'pfas-5', 'mixed-10' or 'custom-N': which molecules a benchmark ran (``benchmarks[key]["set"]``)."""
    ids = [m.id for m in mols]
    for name, items in BENCH_SETS.items():
        if ids == [i for i, _ in items]:
            return f"{name}-{len(ids)}"
    return f"custom-{len(ids)}"


def set_of_key(p: MachineProfile, key: str) -> str:
    """The benchmark set (a ``BENCH_SETS`` name) a throughput key was measured on; "pfas" when unknown."""
    label = str((p.benchmarks.get(key) or {}).get("set", ""))
    name = label.rpartition("-")[0]
    return name if name in BENCH_SETS else "pfas"


def bench_devices(method: str, gpus=None, resources_settings=None) -> list[str]:
    """CPU, plus every GPU torch sees when the engine can use one. Without one here, the GPU environment's GPU
    ("gpuenv:cuda:N", ENV-1) when ``method``'s refinement would go to its helper (``gpu_env.wants_helper``: AIMNet2;
    dxtb only with dxtb GPU = on) and the GPU and the GPU environment are not off (``resources_settings``: default
    this computer's)."""
    from .. import gpu_env, resources
    from ..chem import engines as engines_mod

    info = engines_mod.all_engines().get(method)
    if info is None or not info.gpu_capable:
        return ["cpu"]
    if gpus is None:
        _, _, gpus = resources.torch_gpus()
    if not gpus:
        res = resources_settings if resources_settings is not None else _resources_settings()
        helper = gpu_env.lane_device(res) if gpu_env.wants_helper(method, res) else ""
        return ["cpu"] + ([helper] if helper else [])
    return ["cpu"] + ["mps" if g.backend == "mps" else f"cuda:{g.index}" for g in gpus]


def _resources_settings():
    """This computer's ``settings.resources`` (None when the settings cannot be read: the defaults then)."""
    try:
        from .. import settings as settings_mod

        return settings_mod.load().resources
    except Exception:  # noqa: BLE001
        return None


def _device_policy(device: str) -> dict:
    from .. import gpu_env

    if device == "cpu":
        return {"gpu": "off"}
    device = gpu_env.split(device)[1] or device          # the GPU environment's GPU (ENV-1): the same policy
    if device.startswith("cuda"):
        _, _, idx = device.partition(":")
        return {"gpu": "on", "gpu_index": int(idx or 0)}
    return {"gpu": "on"}   # mps


def _lanes_key(lanes) -> str:
    groups: dict[tuple[str, int], int] = {}
    for lane in lanes:
        key = (getattr(lane, "device", "cpu"), int(getattr(lane, "threads", 1)))
        groups[key] = groups.get(key, 0) + 1
    return "lanes:" + ",".join(f"{dev}:{n}x{t}" for (dev, t), n in groups.items())


def benchmark(methods: Sequence[str], devices: Sequence[str] | None = None, molecules=None, lanes=None, *,
              max_seconds: float = DEFAULT_MAX_SECONDS, threads: int = 0,
              should_stop: Callable[[], bool] | None = None, log: Callable[[str], None] | None = None,
              details: dict | None = None, gpus=None, solvent: str = "",
              bench_set: str = "pfas") -> dict[str, float]:
    """Molecules per hour for each method and device, keyed "<method>@<device>" (gas phase) or
    "<method>+<solvent>@<device>" (``solvent``, e.g. "water"; ``bench_method``). A method without a model
    for ``solvent`` gives no number (it would run in gas phase).

    Runs ``molecules`` (default ``BENCH_SET``) through ``pipeline.run_molecule`` with ``BENCH_PROTOCOL``,
    after one untimed warm-up molecule (imports, model loading, kernel compilation). A fast engine repeats the
    set until ``MIN_SECONDS`` have been timed. Each method/device stops after ``max_seconds`` (rate from the
    molecules finished by then); a first molecule that takes more than
    1.5 x ``max_seconds`` is cancelled and gives no number. A device the engine fell back from (e.g. a GPU
    error), a failed molecule, or an unavailable engine give no number either; ``details[key]["error"]``
    says why. ``should_stop`` cancels between and within molecules (keys already measured are returned).

    ``devices``: torch devices, default per method from ``bench_devices``. ``lanes`` (more than one
    ``dist.lanes.Lane``): time the whole set through ``jobs.run_resumable`` with those lanes instead, keyed
    "<method>@lanes:<device>:<count>x<threads>,...". ``bench_set``: a ``BENCH_SETS`` name (when
    ``molecules`` is not given).
    """
    from .. import resources

    log = log or (lambda _msg: None)
    user_stop = should_stop or (lambda: False)
    details = details if details is not None else {}
    mols = list(molecules) if molecules is not None else bench_molecules(bench_set)
    from ..chem import solvents

    solvent = solvents.canonical(solvent) if solvent else ""
    if not mols:
        raise ValueError("benchmark needs at least one molecule")
    n_threads = resources.apply_thread_limits(threads)
    out: dict[str, float] = {}
    t_all = time.perf_counter()
    from .. import job_progress as JP

    # the progress record (JOBS-PROGRESS-1): in this computer's log folder (a benchmark has no run folder)
    methods = list(methods)
    writer = JP.loose_writer("bench", name="engine benchmark" + (f" ({solvent})" if solvent else ""),
                             unit="engines", total=len(methods)).start()
    counter = JP.CountProgress(writer, len(methods), 0, rate_scale=0, min_s=1.0)
    try:
        _benchmark_methods(methods, devices, mols, lanes, max_seconds, n_threads, user_stop, log, details, gpus,
                           solvent, out, counter)
    except BaseException as exc:
        writer.finish("stopped" if isinstance(exc, KeyboardInterrupt) else "failed",
                      error=f"{type(exc).__name__}: {exc}")
        raise
    writer.finish("cancelled" if user_stop() else "done", done=len(methods),
                  message=f"{len(out)} rate(s) in {time.perf_counter() - t_all:.0f} s")
    log(f"  benchmark took {time.perf_counter() - t_all:.0f} s in total")
    return out


def _benchmark_methods(methods, devices, mols, lanes, max_seconds, n_threads, user_stop, log, details, gpus, solvent,
                       out: dict, counter) -> None:
    """``benchmark``'s loop over the methods and devices (``counter``: its progress record)."""
    from .. import gpu_env
    from ..chem import engines as engines_mod
    from ..chem import pipeline

    for k, method in enumerate(methods):
        counter.step(k, stage=method)
        if user_stop():
            break
        if method not in engines_mod.all_engines():
            log(f"  {method}: unknown method, skipped")
            details[f"{method}@?"] = {"error": "unknown method", "date": _now()}
            continue
        ok, why = engines_mod.available(method)
        if not ok:
            log(f"  {method}: unavailable ({why}), skipped")
            continue
        name = bench_method(method, solvent)
        if solvent and name == method:
            log(f"  {method}: no implicit {solvent} model, skipped (it would run in gas phase)")
            details[f"{method}+{solvent}@?"] = {"error": f"no implicit {solvent} model", "date": _now()}
            continue
        if lanes and len(lanes) > 1:
            key = f"{name}@{_lanes_key(lanes)}"
            rate = _bench_lanes(method, mols, lanes, key, details, user_stop, log, solvent)
            if rate:
                out[key] = rate
            continue
        for device in (list(devices) if devices else bench_devices(method, gpus)):
            if user_stop():
                break
            if device != "cpu" and not engines_mod.all_engines()[method].gpu_capable:
                continue
            key = f"{name}@{device}"
            in_helper = gpu_env.is_helper(device)     # ENV-1: the refinements in the GPU environment's helper
            if device != "cpu" and method in DXTB_METHODS and not in_helper:   # the helper decides for itself
                from ..chem import torch_compat

                run_on, why = torch_compat.dxtb_device(device)
                if run_on == "cpu":         # a run on this GPU would be a CPU run: nothing to time
                    log(f"  {key}: not timed, {why}")
                    details[key] = {"device": device, "date": _now(), "error": "", "skipped": why,
                                    "env": measured_in(device)}
                    continue
            cfg = pipeline.BuildConfig(method=method, threads=n_threads,
                                       **{**BENCH_PROTOCOL, "solvent": solvent}, **_device_policy(device))
            try:
                rate = _bench_one(pipeline, cfg, mols, device, n_threads, key, max_seconds, details, user_stop, log)
            finally:
                if in_helper:               # its GPU context ends with the measurement
                    from ..chem import gpu_worker

                    gpu_worker.close_all()
            if rate:
                out[key] = rate


def measured_in(device: str) -> str:
    """Which Python environment measures a benchmark on ``device`` (``benchmarks[key]["env"]``; Brandon,
    2026-12-02): the GPU environment's name for a "gpuenv:" device (its helper runs the refinements), else this
    interpreter's environment folder (``.venv``, ``.venv-rocm``, a conda environment's name). A CPU number measured
    in the GPU environment, whose CPU math can be many times slower, then shows as such."""
    from .. import gpu_env

    if gpu_env.is_helper(device):
        env = gpu_env.find()
        return env.name if env is not None else "the GPU environment"
    return Path(sys.prefix).name


def _bench_one(pipeline, cfg, mols, device: str, threads: int, key: str, max_seconds: float, details: dict,
               user_stop: Callable[[], bool], log: Callable[[str], None]) -> float | None:
    info = {"molecules": 0, "seconds": 0.0, "threads": threads, "device": device, "date": _now(),
            "set": set_label(mols), "solvent": cfg.solvent, "bench_version": BENCH_VERSION, "warmup_s": 0.0,
            "env": measured_in(device), "error": ""}
    details[key] = info
    quiet = lambda _msg: None  # noqa: E731

    def run(inp, stop):
        try:
            return pipeline.run_molecule(inp, cfg, device, threads, stop, quiet)
        except Exception as exc:  # run_molecule records most errors itself; this is the rest
            return pipeline.MoleculeResult(input=inp, status="failed", error=f"{type(exc).__name__}: {exc}")

    from .. import gpu_env

    # a "gpuenv:" device (ENV-1): the result records the helper's device, "cuda:0"; the CPU when the helper was not used
    expected = gpu_env.split(device)[1] or device

    def problem(res) -> str:
        if res.status != "ok":
            return res.error or res.status
        if res.method != cfg.method:
            return f"ran {res.method} instead of {cfg.method}"
        if (res.solvent or "") != (cfg.solvent or ""):
            return f"ran in {res.solvent or 'gas phase'} instead of {cfg.solvent or 'gas phase'}"
        if res.device != expected:
            why = next((n for n in reversed(res.notes) if "fell back" in n or "GPU environment" in n), "")
            return f"fell back to {res.device}" + (f": {why}" if why else "")
        return ""

    t = time.perf_counter()
    warm = run(mols[0], lambda: user_stop() or time.perf_counter() - t > 1.5 * max_seconds)
    info["warmup_s"] = round(time.perf_counter() - t, 2)
    if user_stop():
        info["error"] = "cancelled"
        return None
    if problem(warm):
        info["error"] = problem(warm)
        log(f"  {key:22s} FAILED: {info['error']}")
        return None
    done, busy = 0, 0.0
    t0 = time.perf_counter()
    for k in range(len(mols) * MAX_PASSES):   # fast engines go round the set again, for a stable time
        inp = mols[k % len(mols)]
        if user_stop() or (done and busy >= max_seconds) or (done >= len(mols) and busy >= MIN_SECONDS):
            break

        def stop(done=done):
            elapsed = time.perf_counter() - t0
            return user_stop() or (done > 0 and elapsed > max_seconds) or elapsed > 1.5 * max_seconds

        t1 = time.perf_counter()
        res = run(inp, stop)
        if res.status == "cancelled":
            break
        if problem(res):
            info["error"] = f"{inp.id}: {problem(res)}"
            log(f"  {key:22s} FAILED: {info['error']}")
            return None
        busy += time.perf_counter() - t1
        done += 1
    info["molecules"], info["seconds"] = done, round(busy, 2)
    if user_stop():
        info["error"] = "cancelled"
        return None
    if not done:
        info["error"] = f"no molecule finished within {1.5 * max_seconds:.0f} s"
        log(f"  {key:22s} FAILED: {info['error']}")
        return None
    rate = round(done / busy * 3600.0, 1)
    info["per_hour"] = round(rate, 1)
    log(f"  {key:22s} {done} molecule(s) in {busy:6.1f} s (warm-up {info['warmup_s']:.1f} s): "
        f"{rate:,.0f} molecules/hour")
    return rate


def _bench_lanes(method: str, mols, lanes, key: str, details: dict, user_stop, log,
                 solvent: str = "") -> float | None:
    import tempfile

    from ..chem import jobs, pipeline

    cfg = pipeline.BuildConfig(method=method, gpu="auto", **{**BENCH_PROTOCOL, "solvent": solvent})
    info = {"molecules": 0, "seconds": 0.0, "lanes": [lane.to_dict() for lane in lanes], "date": _now(),
            "set": set_label(mols), "solvent": solvent, "bench_version": BENCH_VERSION, "error": "",
            "env": measured_in("cpu")}
    details[key] = info
    with tempfile.TemporaryDirectory(prefix="qb_bench_") as tmp:
        t = time.perf_counter()
        results, _ = jobs.run_resumable(mols, cfg, Path(tmp) / "run", should_stop=user_stop, lanes=list(lanes))
        dt = time.perf_counter() - t
    ok = sum(r.status == "ok" and r.method == method for r in results)
    info["molecules"], info["seconds"] = ok, round(dt, 2)
    if user_stop() or not ok:
        info["error"] = "cancelled" if user_stop() else "no molecule finished"
        return None
    rate = round(ok / dt * 3600.0, 1)
    info["per_hour"] = round(rate, 1)
    log(f"  {key}: {ok} molecule(s) in {dt:.1f} s: {rate:,.0f} molecules/hour")
    return rate


# --------------------------------------------------------------------------------- display
def _fmt_rate(x: float) -> str:
    return f"{x:,.0f}" if x >= 10 else f"{x:.1f}"


def describe(p: MachineProfile, this: bool = False, now: float | None = None,
             version: str | None = None) -> list[str]:
    """Lines for ``quantabench-cli machines``."""
    age = profile_age_s(p, now)
    head = f"{p.name}{' (this machine)' if this else ''}"
    lines = [f"{head:40s} updated {p.updated or '?'} ({format_age(age)})"]
    sysline = ", ".join(x for x in (p.os, p.arch, f"Python {p.python}" if p.python else "",
                                    f"QuantaBench {p.quantabench_version}" if p.quantabench_version else "") if x)
    if p.commit:
        sysline += f" ({p.commit})"
    if sysline:
        lines.append(f"  {sysline}")
    if p.cpu or p.physical_cores:
        lines.append(f"  {p.cpu or 'CPU'}: {p.physical_cores} cores / {p.logical_cores} threads, {p.ram_gb:.0f} GB RAM")
    for g in p.gpus:
        mem = g.get("memory_gb")
        lines.append(f"  GPU {g.get('index', '?')}: {g.get('name', '?')}"
                     + (f", {float(mem):.0f} GB" if isinstance(mem, (int, float)) else "")
                     + (f" ({g.get('backend')})" if g.get("backend") else ""))
    if p.torch or p.torch_backend:
        lines.append(f"  PyTorch {p.torch or 'not installed'}" + (f" ({p.torch_backend})" if p.torch_backend else ""))
    from .. import gpu_use                      # GPU-LABEL-1: what GPU each engine can use there

    uses = gpu_use.profile_uses(p)
    lines.append(f"  GPU use:    {gpu_use.status_text(uses, p.gpu_adapter)}")
    lines += [f"              {u.line()}" for u in uses]
    if p.engines:
        have = [k for k, v in p.engines.items() if v]
        missing = [k for k, v in p.engines.items() if not v]
        lines.append(f"  engines:    {', '.join(have) or 'none'}" + (f"  (not: {', '.join(missing)})" if missing else ""))
    if p.programs:
        have = [f"{k} {v}" + (" (WSL)" if k in p.wsl_programs else "") for k, v in p.programs.items() if v]
        missing = [k for k, v in p.programs.items() if not v]
        lines.append(f"  programs:   {', '.join(have) or 'none'}" + (f"  (not: {', '.join(missing)})" if missing else ""))
    if p.throughput:
        rates = ", ".join(f"{k} {_fmt_rate(v)}" for k, v in sorted(p.throughput.items()))
        lines.append(f"  throughput: {rates} molecules/hour (benchmark set)")
    else:
        lines.append("  throughput: not measured (`quantabench-cli machines --refresh --bench mmff,gfn1-xtb` there)")
    failed = {k: v.get("error") for k, v in p.benchmarks.items() if v.get("error") and k not in p.throughput}
    for k, err in failed.items():
        lines.append(f"  benchmark {k} failed: {err}")
    if p.openmm and not p.openmm.get("error"):
        plats = ", ".join(f"{q['name']} ({'/'.join(q.get('precisions') or [])})" for q in p.openmm.get("platforms", [])
                          if q.get("precisions"))
        lines.append(f"  OpenMM:     {p.openmm.get('version')}: {plats}")
    if p.md_throughput:
        from ..md.bench import describe_lines, rerun_note

        lines += describe_lines(p.md_throughput)
        note = rerun_note(p.md_throughput, p.name, here=this)     # a release changed the benchmark: ask (MD-BENCH-3)
        if note:
            lines.append(f"  note: {note}")
    if p.address:
        lines.append(f"  worker:     {p.address}")
    if age is not None and age > STALE_DAYS * 86400:
        lines.append(f"  note: profile is {age / 86400:.0f} days old; run `quantabench-cli machines --refresh` on {p.name}")
    if version and p.quantabench_version and p.quantabench_version != version:
        lines.append(f"  note: runs QuantaBench {p.quantabench_version}, this machine {version}")
    return lines


def _parse_methods(text: str, engines: dict) -> list[str]:
    """``--bench`` text -> methods: "default" = the available default engines, "md" = the MD benchmark (kept as
    "md" in the list), anything else must be an engine."""
    items = [x.strip() for x in text.split(",") if x.strip()]
    if not items or items == ["default"]:
        return [m for m in DEFAULT_BENCH_METHODS if engines.get(m)]
    unknown = [m for m in items if m not in engines and m not in ("default", MD_METHOD)]
    if unknown:
        raise ValueError(f"unknown method(s): {', '.join(unknown)} (known: {', '.join(engines)}, "
                         f"default, {MD_METHOD})")
    engine_methods, want_md = split_md(items)
    out = expand_methods(engine_methods, engines) if engine_methods is not None else (
        [m for m in DEFAULT_BENCH_METHODS if engines.get(m)])
    return out + ([MD_METHOD] if want_md else [])


def refresh_from_cli(bench: bool, methods=None, devices=None, max_seconds: float = DEFAULT_MAX_SECONDS,
                     probe_wsl: bool = False, out=None, solvent: str = "",
                     bench_set: str = "pfas", md_options: dict | None = None
                     ) -> tuple[MachineProfile | None, Path | None]:
    """Build (and benchmark) this machine's profile and save it, for ``doctor --bench`` and ``machines``.
    Ctrl+C stops the benchmark after the current molecule and saves nothing; returns (None, None) then."""
    import signal
    import threading

    out = out or sys.stdout
    stop = {"now": False}

    def on_sigint(*_a):
        if stop["now"]:
            raise KeyboardInterrupt
        stop["now"] = True
        print("\nStopping the benchmark (Ctrl+C again to abort)...", file=sys.stderr)

    main = threading.current_thread() is threading.main_thread()
    old = signal.signal(signal.SIGINT, on_sigint) if bench and main else None
    try:
        if bench:
            engine_methods, want_md = split_md(methods)
            if engine_methods != []:
                names = ", ".join(engine_methods) if engine_methods else "the available default engines"
                what = (f"{len(BENCH_SET)} PFAS anions" if bench_set == "pfas"
                        else f"the {bench_set} set of {len(BENCH_SETS[bench_set])} molecules")
                print(f"Benchmarking {names} on {machine_name()} ({what}{', in ' + solvent if solvent else ''}, "
                      f"up to {max_seconds:.0f} s per method and device)", file=out)
            if want_md:
                from ..md import bench as md_bench

                size = (md_options or {}).get("size") or md_bench.DEFAULT_SIZE
                print(f"MD benchmark on {machine_name()} (LAMMPS, liquid C6F14, {size} box; up to {max_seconds:.0f} s "
                      "per variant, plus a one-time box set-up)", file=out)
        kw = {"md_options": md_options} if md_options else {}
        prof = local_profile(bench=bench, methods=methods, devices=devices, probe_wsl=probe_wsl,
                             max_seconds=max_seconds, should_stop=lambda: stop["now"],
                             log=lambda m: print(m, file=out, flush=True), solvent=solvent, bench_set=bench_set,
                             **kw)
    finally:
        if old is not None:
            signal.signal(signal.SIGINT, old)
    if stop["now"]:
        print("Cancelled; the machine registry was not changed.", file=sys.stderr)
        return None, None
    path = save_profile(prof)
    print(f"Saved this machine's profile to {path}", file=out)
    return prof, path


def _machines_cli(args) -> int:
    from .. import __version__
    from ..chem import engines as engines_mod

    this = machine_name()
    if args.refresh or args.bench:
        methods = None
        if args.bench:
            avail = {k: engines_mod.available(k)[0] for k in engines_mod.all_engines()}
            try:
                methods = _parse_methods(args.bench, avail)
            except ValueError as exc:
                print(exc, file=sys.stderr)
                return 2
            if not methods:
                print("No benchmark method is available on this machine.", file=sys.stderr)
                return 2
        devices = [d.strip() for d in args.devices.split(",") if d.strip()] if args.devices else None
        extra = {}
        if methods and MD_METHOD in methods:
            from ..md import bench as md_bench

            try:
                variants = md_bench.parse_variants(getattr(args, "md_variants", None))
            except ValueError as exc:
                print(exc, file=sys.stderr)
                return 2
            extra["md_options"] = {"size": getattr(args, "md_size", None) or md_bench.DEFAULT_SIZE,
                                   "variants": variants, "threads": int(getattr(args, "md_threads", 0) or 0)}
            if getattr(args, "md_lammps", None):
                extra["md_options"]["lammps_path"] = args.md_lammps
        prof, _ = refresh_from_cli(bool(methods), methods, devices, args.max_seconds, args.wsl,
                                   out=sys.stderr if args.json else sys.stdout,
                                   solvent=getattr(args, "solvent", "") or "",
                                   bench_set=getattr(args, "bench_set", "pfas") or "pfas", **extra)
        if prof is None:
            return 130
    profiles = load_profiles()
    if args.json:
        now = time.time()
        from ..md.bench import rerun_note

        print(json.dumps({"registry": str(registry_dir()), "this_machine": this,
                          "machines": [{**p.to_dict(), "age_s": profile_age_s(p, now),
                                        "md_bench_rerun": rerun_note(p.md_throughput, p.name, here=p.name == this)}
                                       for p in profiles]}, indent=2))
        return 0
    print(f"Machine registry: {registry_dir()} ({len(profiles)} machine{'s' if len(profiles) != 1 else ''})")
    if not profiles:
        print("  empty: run `quantabench-cli machines --refresh` on each machine "
              "(add --bench mmff,gfn1-xtb to measure throughput)")
        return 0
    for p in profiles:
        print()
        print("\n".join(describe(p, this=p.name == this, version=__version__)))
    if this not in {p.name for p in profiles}:
        print(f"\nThis machine ({this}) is not in the registry: `quantabench-cli machines --refresh`.")
    return 0


def register_cli(subparsers) -> None:
    m = subparsers.add_parser("machines", help="machine registry: what each machine can run and how fast",
                              description="Lists the machine profiles in the synced settings folder "
                                          "(settings/machines/<name>.json). --refresh writes this machine's.")
    m.add_argument("--refresh", action="store_true", help="write this machine's profile to the registry")
    m.add_argument("--bench", metavar="METHODS",
                   help="measure throughput (molecules/hour on a fixed PFAS set) for these methods, e.g. "
                        "mmff,gfn1-xtb, or 'default'; 'md' adds the LAMMPS MD benchmark (ns/day; "
                        "--md-* options), e.g. --bench md or --bench default,md; implies --refresh")
    m.add_argument("--devices", help="with --bench: devices to time, e.g. cpu,cuda:0 (default: CPU, plus each "
                                     "GPU for GPU-capable engines)")
    m.add_argument("--max-seconds", type=float, default=DEFAULT_MAX_SECONDS,
                   help=f"with --bench: time budget per method and device (default {DEFAULT_MAX_SECONDS:.0f})")
    m.add_argument("--bench-set", choices=tuple(BENCH_SETS), default="pfas",
                   help="with --bench: 'pfas' (5 PFAS anions, the default) or 'mixed' (those plus neutral baseline "
                        "organics and one larger molecule)")
    m.add_argument("--solvent", default="",
                   help="with --bench: benchmark in this implicit solvent (e.g. water), keyed <method>+water@<device> "
                        "so it never mixes with gas phase; methods without a model for it are skipped")
    m.add_argument("--md-size", choices=("slab", "small", "pilot-slab", "pilot"), default="slab",
                   help="with --bench md: the liquid C6F14 box. slab (the default): 3,800 atoms as a slab with "
                        "vacuum, what surface-tension runs do; pilot-slab: MD-2's 9,780-atom pilot slab; small: a "
                        "3,000-atom bulk cube; pilot: the pilot's atoms as a bulk box")
    m.add_argument("--md-variants", metavar="LIST",
                   help="with --bench md: <cpu|gpu|kokkos|openmm-gpu|openmm-cpu>-<ewald|cutoff12|cutoff16|cutoff18>, "
                        "comma list (default: cpu-ewald, cpu-cutoff12, cpu-cutoff16 and, with the GPU package, "
                        "gpu-cutoff12, gpu-cutoff16); 'openmm' adds openmm-gpu-ewald and openmm-gpu-cutoff16, e.g. "
                        "default,openmm")
    m.add_argument("--md-lammps", metavar="PATH",
                   help="with --bench md: time this LAMMPS executable (default: the one QuantaBench finds: this "
                        "computer's path in the settings, QUANTABENCH_LAMMPS, PATH, this environment, conda)")
    m.add_argument("--md-threads", type=int, default=0,
                   help="with --bench md: OpenMP threads of the CPU variants (default: this machine's one-lane thread "
                        "budget, at most its physical cores)")
    m.add_argument("--wsl", action="store_true", help="also probe versions of programs run through WSL (slow)")
    m.add_argument("--json", action="store_true")
    m.set_defaults(func=_machines_cli)
    from . import control

    control.add_machines_set(m)          # machines set NAME --priority ... (DIST-7)
