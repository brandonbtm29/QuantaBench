"""What GPU each engine can use on a computer (GPU-LABEL-1): the words of Settings > Compute, the status bar, the job
dialog, the Machines dock, ``doctor`` and ``machines``.

QuantaBench's engines reach a GPU in three separate ways, so "is there a GPU?" has three answers:

* **ML potentials** (AIMNet2, MACE) **and dxtb** use the PyTorch of the Python environment the app was started from.
  On Windows the "QuantaBench" launcher's ``.venv`` has PyPI's CPU build (faster for CPU work, PERF-1) and the GPU
  environment ``.venv-rocm`` AMD's ROCm build (no launcher of its own since ENV-1 PR 2b, ``launchers.app_variants``).
  With Settings > Compute > GPU environment on Auto (ENV-1, ``gpu_env``), the ML refinements, the rank step's AIMNet2
  single points and the frequencies of a CPU environment run in a helper process with the GPU environment's PyTorch;
  the line says so (``ml_use(gpu_env="auto")``).
* **OpenMM** (MD) runs in its own conda environment and reaches the GPU through its CUDA, HIP, Metal or OpenCL
  platform, whichever launcher started the app. FP64 is ``md.openmm_engine.fp64_check``'s verdict.
* **LAMMPS** (MD) reaches it through its GPU package (OpenCL or CUDA) or KOKKOS, as ``lmp -h`` lists them.

Nothing here opens a GPU context or starts a program (the GUI defers its probes: ``external.deferred_probes``). The
PyTorch line comes from the hardware report (``resources.detect``, which the GUI runs in a child process), the other
environments' PyTorch from their ``torch/version.py``, the MD lines from this machine's profile (``dist.profile``:
``machines --refresh`` and ``doctor`` record OpenMM's platforms, ``machines --bench md`` LAMMPS's packages), and the
GPU's name on Windows from the registry (``sensors.windows_gpu_registry``).
"""

from __future__ import annotations

import functools
import re
import sys
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

ML, MD = "ML potentials", "MD"
ML_TITLE, OPENMM_TITLE, LAMMPS_TITLE = "ML potentials (PyTorch)", "MD (OpenMM)", "MD (LAMMPS)"
#: PyTorch builds that can use a GPU, and how a label names each build
GPU_BUILDS = ("rocm", "cuda", "mps")
BUILD_WORDS = {"cpu": "a CPU build", "rocm": "AMD's ROCm build", "cuda": "a CUDA build", "mps": "with Apple's MPS",
               "other": "a build for another device"}
BACKEND_API = {"rocm": "ROCm", "cuda": "CUDA", "mps": "MPS"}
#: OpenMM's GPU platforms, in the order a run prefers them (``openmm_engine.best_platform``; Metal: the openmm-metal
#: plugin)
GPU_PLATFORMS = ("CUDA", "HIP", "Metal", "OpenCL")
#: the tooltip of every ML line: why the launcher decides, and the backlog item that changes it
ENV_1_TIP = ("ML potentials (AIMNet2, MACE) and dxtb run on the PyTorch of the Python environment QuantaBench was "
             "started from. When that one has no GPU build and Settings > Compute > GPU environment is Auto, the ML "
             "refinements run in a helper process with the checkout's GPU environment (.venv-rocm, .venv-cuda) "
             "instead (ENV-1); the other steps stay on the CPU, and the helper is not used while an MD run is on "
             "the GPU. The MD engines (OpenMM, LAMMPS) reach the GPU in their own processes, whichever launcher "
             "started the app.")
_ARCH = re.compile(r"^(gfx[0-9a-f]+|sm_\d+)$", re.IGNORECASE)
_GENERIC = ("apple gpu", "a gpu", "the gpu", "")


@dataclass(frozen=True)
class TorchEnv:
    """One Python environment of the checkout and the PyTorch installed in it."""
    name: str                    # its folder: ".venv", ".venv-rocm" (no path: profiles are synced and public-safe)
    label: str                   # its launcher: "QuantaBench (AMD GPU)"
    torch: str = ""              # "2.9.1+rocm7.2.1"; "" = no PyTorch there
    build: str = ""              # "rocm" | "cuda" | "mps" | "cpu" | "other" | "" (no PyTorch)
    current: bool = False        # the environment of the process that looked

    @property
    def gpu_build(self) -> bool:
        return self.build in GPU_BUILDS

    def to_dict(self) -> dict:
        return {"name": self.name, "label": self.label, "torch": self.torch, "build": self.build,
                "current": self.current}

    @classmethod
    def from_dict(cls, d: Mapping) -> TorchEnv | None:
        if not isinstance(d, Mapping) or not isinstance(d.get("name"), str):
            return None
        return cls(str(d.get("name")), str(d.get("label") or d.get("name")), str(d.get("torch") or ""),
                   str(d.get("build") or ""), bool(d.get("current")))


@dataclass(frozen=True)
class EngineUse:
    """What one engine can use: ``state`` "gpu" | "cpu" | "off" (a GPU it could use, turned off in Settings) |
    "none" (the engine is not installed) | "unknown" (not checked yet)."""
    key: str                     # "ml" | "openmm" | "lammps"
    title: str                   # ML_TITLE, OPENMM_TITLE, LAMMPS_TITLE
    state: str
    text: str                    # the line after the title
    gpu: str = ""                # the GPU's name, when state is "gpu" or "off"
    api: str = ""                # "ROCm", "CUDA", "MPS", "OpenCL", "HIP", "Metal"
    fp64: bool | None = None     # double precision on that GPU (MD; None: not known or not applicable)
    tip: str = ""                # a tooltip: where it comes from, what to do

    @property
    def group(self) -> str:
        return ML if self.key == "ml" else MD

    def line(self) -> str:
        return f"{self.title}: {self.text}"


# ------------------------------------------------------------------------------------------ PyTorch builds
def torch_build(version: str, platform: str | None = None, *, cuda: str | None = None,
                hip: str | None = None) -> str:
    """Which PyTorch build ``version`` is: "cpu", "rocm", "cuda", "mps" (macOS: PyPI's build runs on the CPU and the
    Apple GPU), "other" or "" (none installed). ``cuda`` / ``hip``: ``torch.version.cuda`` / ``.hip`` when known
    ("" = read, none; None = not known): PyPI's Windows wheels are CPU builds whose metadata has no "+cpu"."""
    v = (version or "").strip().lower()
    if not v or v.startswith("import failed"):
        return ""
    if hip or "rocm" in v:
        return "rocm"
    if cuda or re.search(r"\+cu\d", v):
        return "cuda"
    if "+cpu" in v:
        return "cpu"
    platform = platform or sys.platform
    if platform == "darwin":
        return "mps"
    if cuda is not None or hip is not None:          # torch/version.py was read: neither CUDA nor ROCm
        return "cpu"
    if "+" in v:
        return "other"
    return "cpu" if platform == "win32" else "cuda"   # PyPI: CPU wheels on Windows, CUDA wheels on Linux


def _site_packages(prefix: Path) -> list[Path]:
    out = [prefix / "Lib" / "site-packages"]
    lib = prefix / "lib"
    if lib.is_dir():
        out += sorted(lib.glob("python3*/site-packages"))
    return [p for p in out if p.is_dir()]


_VERSION_LINE = re.compile(r"^__version__\s*(?::[^=]*)?=\s*['\"]([^'\"]+)['\"]", re.MULTILINE)
_DEVICE_LINE = re.compile(r"^(cuda|hip)\s*(?::[^=]*)?=\s*(None|['\"]([^'\"]*)['\"])", re.MULTILINE)


def installed_torch(prefix: str | Path, platform: str | None = None) -> tuple[str, str]:
    """(version, build) of the PyTorch installed in the environment at ``prefix``, read from its ``torch/version.py``
    (nothing is imported or run); ("", "") when it has none."""
    for sp in _site_packages(Path(prefix)):
        f = sp / "torch" / "version.py"
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        m = _VERSION_LINE.search(text)
        if not m:
            continue
        dev = {g.group(1): "" if g.group(2) == "None" else (g.group(3) or "") for g in _DEVICE_LINE.finditer(text)}
        return m.group(1), torch_build(m.group(1), platform, cuda=dev.get("cuda", ""), hip=dev.get("hip", ""))
    return "", ""


@functools.lru_cache(maxsize=8)
def _environments(repo: str, prefix: str, platform: str) -> tuple[TorchEnv, ...]:
    from . import launchers

    here = Path(prefix).resolve()
    out = []
    for v in launchers.find_variants(Path(repo) if repo else None, platform):
        version, build = installed_torch(v.prefix, platform)
        try:
            current = Path(v.prefix).resolve() == here
        except OSError:
            current = False
        out.append(TorchEnv(Path(v.prefix).name if repo else "this environment", v.label, version, build, current))
    return tuple(out)


def torch_environments(repo: str | Path | None = None, *, platform: str | None = None,
                       prefix: str | Path | None = None) -> list[TorchEnv]:
    """The checkout's Python environments (``launchers.find_variants``: ``.venv`` first, then ``.venv-*``) with their
    PyTorch; the one running this process (``prefix``, default ``sys.prefix``) has ``current``. Without a checkout:
    the running environment only. Cached per process (a new environment shows after a restart)."""
    try:
        if repo is None:
            from . import settings as settings_mod

            repo = settings_mod.repo_root()
        return list(_environments(str(repo or ""), str(prefix or sys.prefix), platform or sys.platform))
    except Exception:  # noqa: BLE001 - only labels: an unreadable folder must not break a window
        return []


def clear_cache() -> None:
    _environments.cache_clear()
    display_gpu.cache_clear()


@functools.lru_cache(maxsize=1)
def display_gpu(platform: str | None = None) -> str:
    """The name of this computer's main display adapter (the one with the most memory) as the OS lists it, without a
    GPU context: the registry on Windows ("AMD Radeon RX 9060 XT"); "" elsewhere or when it cannot be read."""
    if (platform or sys.platform) != "win32":
        return ""
    try:
        from . import sensors

        return sensors.windows_gpu_registry()[0] or ""
    except Exception:  # noqa: BLE001 - only a label
        return ""


def _fits(adapter: str, hint: str) -> bool:
    """Does the display adapter's name fit a device or a build ("gfx1200", "rocm": AMD; "sm_89", "cuda": NVIDIA)?"""
    a = adapter.lower()
    h = hint.lower()
    if h.startswith("gfx") or h in ("rocm", "hip"):
        return "amd" in a or "radeon" in a
    if h.startswith("sm_") or h == "cuda":
        return "nvidia" in a or "geforce" in a or "quadro" in a or "rtx" in a
    return bool(a)


def gpu_display_name(device: str, adapter: str = "") -> str:
    """A GPU's name for a label: OpenMM's "gfx1200" (AMD's OpenCL names the architecture) becomes "AMD Radeon RX 9060
    XT (gfx1200)" when the display adapter's name fits it, else "AMD GPU (gfx1200)"; a real name stays as it is."""
    d = (device or "").strip()
    if d and _ARCH.match(d):
        if adapter and _fits(adapter, d):
            return f"{adapter} ({d})"
        return f"{'AMD' if d.lower().startswith('gfx') else 'NVIDIA'} GPU ({d})"
    return d or adapter


# ------------------------------------------------------------------------------------------ the three engines
def _launchers(envs: Sequence[TorchEnv]) -> str:
    names = [f'"{e.label}"' for e in envs]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def _gpu_hint(envs: Iterable[TorchEnv], adapter: str = "") -> tuple[str, str]:
    """(";"-clause for the ML line, tooltip lines) naming the other environments with a GPU build of PyTorch. A ROCm or
    CUDA one beside this environment is the GPU environment (ENV-1 PR 2b): it has no launcher, the app uses its GPU
    through a helper with Settings > Compute > GPU environment on Auto, so the clause names that setting; any other
    (an MPS build) still has its own launcher."""
    others = [e for e in envs if not e.current and e.gpu_build]
    if not others:
        return "", ""
    gpu = f"the {adapter}" if adapter and all(_fits(adapter, e.build) for e in others) else "the GPU"
    helper = _helper_env(others)
    if helper is not None:
        tip = "\n".join((f"{e.name} (the GPU environment, no launcher)" if e is helper else f'"{e.label}" ({e.name})')
                        + f": PyTorch {e.torch}, {BUILD_WORDS.get(e.build, e.build)}." for e in others)
        return (f"; the GPU environment ({helper.name}) can use {gpu} through a helper (Settings > Compute > GPU "
                "environment: Auto)"), tip
    verb = "launcher can" if len(others) == 1 else "launchers can"
    tip = "\n".join(f'"{e.label}" ({e.name}): PyTorch {e.torch}, {BUILD_WORDS.get(e.build, e.build)}.' for e in others)
    return f"; the {_launchers(others)} {verb} use {gpu}", tip


def _helper_env(envs: Iterable[TorchEnv]) -> TorchEnv | None:
    """The environment ``gpu_env.find`` would use: the first other one with a ROCm or CUDA build."""
    return next((e for e in envs if not e.current and e.build in ("rocm", "cuda")), None)


def ml_use(torch_version: str, backend: str, gpus: Sequence = (), envs: Sequence[TorchEnv] = (), *,
           adapter: str = "", gpu_setting: str = "auto", platform: str | None = None,
           where: str = "in this environment", gpu_env: str = "off") -> EngineUse:
    """The ML line from what PyTorch reported (``backend``: "rocm" | "cuda" | "mps" | "cpu" | "none" | "unknown";
    ``gpus``: ``resources.GPUInfo`` or profile dicts) and the checkout's other environments. ``gpu_env``: the GPU
    environment setting (ENV-1); with "auto", PyTorch here without a GPU and another environment with one, the line
    names that one: the ML refinements run there."""
    helper = _helper_env(envs) if gpu_env == "auto" and gpu_setting != "off" and backend not in ("unknown",) \
        and not gpus else None
    if helper is not None:
        name = adapter if adapter and _fits(adapter, helper.build) else "the GPU"
        here = (f"PyTorch {torch_version} ({BUILD_WORDS.get(torch_build(torch_version, platform), 'a CPU build')})"
                if torch_version and backend != "none" else "no PyTorch")
        return EngineUse("ml", ML_TITLE, "gpu",
                         f"{name} through the GPU environment ({helper.name}, PyTorch {helper.torch}): ML refinements "
                         f"run there in a helper process; {here}{(' ' + where) if where else ''} for the rest",
                         gpu=adapter if name == adapter else "", api=BACKEND_API.get(helper.build, ""),
                         tip=ENV_1_TIP)
    hint, hint_tip = _gpu_hint(envs, adapter)
    tip = ENV_1_TIP + (f"\n\nOther environments of this checkout with a GPU build:\n{hint_tip}" if hint_tip else "")
    sp = f" {where}" if where else ""
    if backend == "unknown":
        return EngineUse("ml", ML_TITLE, "unknown", "not detected yet" + hint, tip=tip)
    if gpus:
        g = gpus[0]
        get = g.get if isinstance(g, Mapping) else (lambda k, d=None: getattr(g, k, d))
        name = str(get("name", "") or "GPU")
        gb = get("total_memory_gb", None) or get("memory_gb", None)
        api = BACKEND_API.get(str(get("backend", "") or backend), "")
        more = f" and {len(gpus) - 1} more" if len(gpus) > 1 else ""
        detail = ", ".join(x for x in (api, f"{float(gb):.0f} GB" if isinstance(gb, (int, float)) and gb else "") if x)
        if gpu_setting == "off":
            return EngineUse("ml", ML_TITLE, "off", f"CPU: the GPU is off in Settings (PyTorch sees the {name})",
                             gpu=name, api=api, tip=tip)
        return EngineUse("ml", ML_TITLE, "gpu", f"{name}{more}" + (f" ({detail})" if detail else ""), gpu=name,
                         api=api, tip=tip)
    if backend == "none" or not torch_version:
        return EngineUse("ml", ML_TITLE, "none", f"PyTorch is not installed{sp} (no ML potentials)" + hint, tip=tip)
    build = torch_build(torch_version, platform)
    if build == "cpu":
        text = f"CPU{sp} (PyTorch {torch_version}, a CPU build)"
    else:
        text = (f"CPU: PyTorch {torch_version} ({BUILD_WORDS.get(build, build)}) found no GPU{sp}; check the GPU "
                "driver")
    if not hint and build == "cpu" and where:
        hint = "; no environment here has a GPU build of PyTorch (docs/INSTALL.md)"
    return EngineUse("ml", ML_TITLE, "cpu", text + hint, tip=tip)


def ml_use_report(report, envs: Sequence[TorchEnv] = (), **kw) -> EngineUse:  # kw: ml_use's
    """``ml_use`` from a ``resources.HardwareReport`` (None: still being detected)."""
    if report is None:
        return ml_use("", "unknown", (), envs, **kw)
    return ml_use(report.torch_version, report.torch_backend, report.gpus, envs, **kw)


def require_gpu_problem(report, envs: Sequence[TorchEnv] = (), *, adapter: str = "", gpu_env: str = "off") -> str:
    """Why a job whose GPU setting is "On (require it)" cannot run in this environment (the job dialog refuses it;
    Brandon, 2026-11-30): the hardware report says this environment's PyTorch sees no GPU, so ``resources.
    select_device`` would stop the run at its start. "" when it sees one, or while the report is not known (None, or
    "unknown": the run's own check decides then). Names the other environments with a GPU build, if any. With the GPU
    environment on Auto (ENV-1) and one found, "" too: its helper runs the ML refinements on its GPU."""
    if report is None or getattr(report, "torch_backend", "unknown") == "unknown" or getattr(report, "gpus", None):
        return ""
    if gpu_env == "auto" and _helper_env(envs) is not None:
        return ""
    version = getattr(report, "torch_version", "") or ""
    if report.torch_backend == "none" or not version:
        what = "PyTorch is not installed in this environment"
    else:
        what = f"this environment's PyTorch {version} sees no GPU"
    hint, _tip = _gpu_hint(envs, adapter)
    return f'GPU "On (require it)": {what}; choose Auto or Off{hint}'


def _openmm_fp64(p: Mapping) -> tuple[bool, bool]:
    """(FP64, verified) of an OpenMM platform record: ``fp64_check``'s verdict, or for a record from before it
    (GPU-SCREEN-2) whether a double-precision context opened (``openmm_engine.has_fp64``)."""
    if "fp64" in p:
        return bool(p.get("fp64")), True
    return "double" in (p.get("precisions") or []), False


def openmm_use(desc: Mapping | None, *, adapter: str = "", since: str = "") -> EngineUse:
    """The OpenMM line from ``describe_platforms``' record as a machine profile keeps it (``MachineProfile.openmm``)
    or ``probe_platforms`` returns it. ``since``: when it was recorded (the tooltip)."""
    when = f" (recorded {since[:10]})" if since else ""
    redo = ("quantabench-cli machines --refresh records OpenMM's platforms again (it opens a GPU context: not during "
            "an MD run).")
    if not desc:
        return EngineUse("openmm", OPENMM_TITLE, "unknown", "not checked yet (quantabench-cli machines --refresh)",
                         tip=redo)
    if desc.get("error"):
        return EngineUse("openmm", OPENMM_TITLE, "none", f"not available: {str(desc['error'])[:160]}",
                         tip="Settings > Engines > OpenMM Python, or conda env create -f envs/openmm.yml.\n" + redo)
    plats = {str(p.get("name")): p for p in desc.get("platforms", []) or [] if isinstance(p, Mapping)}
    for name in GPU_PLATFORMS:
        p = plats.get(name)
        if p is None or not p.get("precisions"):
            continue
        devices = [str(d) for d in p.get("devices") or [] if d]
        gpu = gpu_display_name(devices[0] if devices else "", adapter) or "a GPU"
        fp64, verified = _openmm_fp64(p)
        precs = "/".join(p.get("precisions") or [])
        fp = "FP64 yes" if fp64 else "FP64 no"
        if fp64 and not verified:
            fp += " (not verified yet)"
        if fp64 and verified:
            why = ("FP64: a double-precision context computes in double (fp64_check), so surface-tension samples are "
                   "taken in double precision on the GPU.")
        elif fp64:
            why = f"FP64: a double-precision context opens, but this record is older than the FP64 check. {redo}"
        else:
            why = "FP64: none on this GPU (Apple GPUs have none): σ samples are taken at the run's precision."
        tip = (f"OpenMM {desc.get('version', '')} ({desc.get('source') or 'its own environment'}){when}: {name} on "
               f"{', '.join(devices) or 'a GPU'}, precisions {precs}.\n{why}")
        return EngineUse("openmm", OPENMM_TITLE, "gpu", f"{gpu} via {name}, {fp}", gpu=gpu, api=name, fp64=fp64,
                         tip=tip)
    broken = [f"{n}: {p.get('error')}" for n, p in plats.items() if n in GPU_PLATFORMS and p.get("error")]
    text = "CPU only: OpenMM sees no GPU platform" + (f" ({broken[0][:120]})" if broken else "")
    return EngineUse("openmm", OPENMM_TITLE, "cpu", text,
                     tip=f"OpenMM {desc.get('version', '')}{when}: " + (", ".join(plats) or "no platforms") + ".\n" + redo)


def lammps_use(md: Mapping | None, *, gpu_name: str = "") -> EngineUse:
    """The LAMMPS line from what ``lmp -h`` said when the MD benchmark ran (``MachineProfile.md_throughput``:
    "packages", "accelerators", "gpu_present"). ``gpu_name``: the GPU's name from elsewhere (``lmp -h`` names none)."""
    redo = ("quantabench-cli machines --bench md reads its packages again (lmp -h) and measures ns/day (a few minutes "
            "on the CPU and the GPU: not during an MD run).")
    md = md or {}
    packages = [str(x) for x in md.get("packages") or []]
    accel = {str(k): v for k, v in (md.get("accelerators") or {}).items() if isinstance(v, Mapping)}
    if not packages and not accel:
        return EngineUse("lammps", LAMMPS_TITLE, "unknown", "not checked yet (quantabench-cli machines --bench md)",
                         tip=redo)
    build = f"LAMMPS {md.get('lammps', '')}".strip() + (f" ({md['lammps_source']})" if md.get("lammps_source") else "")
    when = f", recorded {str(md.get('date'))[:10]}" if md.get("date") else ""
    name = gpu_name or "the GPU"
    gpu = accel.get("GPU")
    if gpu is not None or "GPU" in packages:
        api = str((gpu or {}).get("api", "") or "GPU")
        prec = str((gpu or {}).get("precision", "") or "")
        if md.get("gpu_present") is False:
            return EngineUse("lammps", LAMMPS_TITLE, "cpu", "CPU: its GPU package found no compatible GPU (lmp -h)",
                             tip=f"{build}{when}.\n{redo}")
        prec_text = f", {prec} precision" if prec else ""
        tip = (f"{build}{when}: the GPU package through {api}{prec_text}"
               + (" (single-precision forces, double-precision sums)" if prec == "mixed" else "")
               + ". It runs the cutoff dispersion variants; full long-range dispersion (ewald) has no GPU styles.\n"
               + redo)
        return EngineUse("lammps", LAMMPS_TITLE, "gpu", f"{name} via the GPU package ({api}{prec_text})", gpu=name,
                         api=api, fp64=prec == "double" if prec else None, tip=tip)
    kokkos = accel.get("KOKKOS") or {}
    k_api = str(kokkos.get("api", ""))
    if any(x in k_api.upper() for x in ("CUDA", "HIP", "SYCL")):
        return EngineUse("lammps", LAMMPS_TITLE, "gpu", f"{name} via KOKKOS ({k_api})", gpu=name, api=k_api,
                         fp64=str(kokkos.get("precision", "")) == "double", tip=f"{build}{when}.\n{redo}")
    return EngineUse("lammps", LAMMPS_TITLE, "cpu", "CPU only: this LAMMPS has no GPU package",
                     tip=f"{build}{when}. On Windows the LAMMPS installer's lmp.exe has the GPU package (OpenCL); "
                         f"PyPI's wheel has none.\n{redo}")


# ------------------------------------------------------------------------------------------ together
def md_uses(prof, adapter: str = "") -> list[EngineUse]:
    """The OpenMM and LAMMPS lines of a machine profile (None: no profile yet)."""
    openmm = openmm_use(getattr(prof, "openmm", None) or {}, adapter=adapter, since=getattr(prof, "updated", "") or "")
    gpu_name = adapter or (openmm.gpu if openmm.state == "gpu" and openmm.gpu != "a GPU" else "")
    return [openmm, lammps_use(getattr(prof, "md_throughput", None) or {}, gpu_name=gpu_name)]


def profile_envs(prof) -> list[TorchEnv]:
    out = []
    for d in getattr(prof, "torch_environments", None) or []:
        e = TorchEnv.from_dict(d)
        if e is not None:
            out.append(e)
    return out


def profile_uses(prof, *, envs: Sequence[TorchEnv] | None = None, adapter: str | None = None) -> list[EngineUse]:
    """The three lines of a machine profile (another computer's, from the registry): PyTorch as the process that wrote
    the profile saw it, and the environments and GPU name it recorded (``envs`` / ``adapter`` replace them)."""
    adapter = (getattr(prof, "gpu_adapter", "") or "") if adapter is None else adapter
    envs = profile_envs(prof) if envs is None else envs
    backend = getattr(prof, "torch_backend", "") or ("cpu" if getattr(prof, "torch", "") else "none")
    ml = ml_use(getattr(prof, "torch", "") or "", backend, getattr(prof, "gpus", None) or [], envs, adapter=adapter,
                where="")
    return [ml, *md_uses(prof, adapter)]


def this_profile():
    """This machine's profile from the registry (None when there is none or it cannot be read)."""
    try:
        from .dist import profile

        return profile.load_profile(profile.machine_name())
    except Exception:  # noqa: BLE001 - only labels
        return None


_UNSET = object()


def local_uses(report, *, prof=_UNSET, envs: Sequence[TorchEnv] | None = None, adapter: str | None = None,
               gpu_setting: str = "auto", gpu_env: str = "off") -> list[EngineUse]:
    """The three lines for this computer: PyTorch from ``report`` (this process's environment; None while it is
    detected), the checkout's other environments, the MD engines from this machine's profile (``prof``: default
    ``this_profile()``), the GPU's name from the OS."""
    adapter = display_gpu() if adapter is None else adapter
    envs = torch_environments() if envs is None else envs
    prof = this_profile() if prof is _UNSET else prof
    return [ml_use_report(report, envs, adapter=adapter, gpu_setting=gpu_setting, gpu_env=gpu_env),
            *md_uses(prof, adapter)]


def best_name(uses: Sequence[EngineUse], adapter: str = "") -> str:
    """The GPU's name for a one-line summary: the OS's name for it, else the most specific name an engine gave."""
    if adapter:
        return adapter
    names = [u.gpu for u in uses if u.state in ("gpu", "off") and u.gpu]
    for n in names:
        if n.lower() not in _GENERIC and not _ARCH.match(n):
            return n
    return names[0] if names else "the GPU"


def _group_state(members: Sequence[EngineUse]) -> str:
    states = {u.state for u in members}
    for s in ("gpu", "off", "cpu", "none"):
        if s in states:
            return s
    return "unknown"


def status_text(uses: Sequence[EngineUse], adapter: str = "") -> str:
    """One line (the status bar, the Machines dock, folded summaries): "AMD Radeon RX 9060 XT for MD · ML potentials
    on the CPU", "Apple M3 Max for ML potentials and MD", "none (CPU only)"."""
    groups = [g for g in (ML, MD) if any(u.group == g for u in uses)]
    state = {g: _group_state([u for u in uses if u.group == g]) for g in groups}
    on = [g for g in groups if state[g] == "gpu"]
    parts = [f"{best_name(uses, adapter)} for {' and '.join(on)}"] if on else []
    for g in groups:
        s = state[g]
        if s == "gpu":
            continue
        if s == "off":
            parts.append(f"{g} on the CPU (GPU off in Settings)")
        elif s == "cpu":
            parts.append(f"{g} on the CPU")
        elif s == "none":
            parts.append("no ML potentials (no PyTorch)" if g == ML else "no MD engine found")
        else:
            parts.append("ML potentials: detecting..." if g == ML else f"{g} not checked yet")
    if groups and all(state[g] == "cpu" for g in groups):
        return "none (CPU only)"
    return " · ".join(parts)


def tooltip(uses: Sequence[EngineUse]) -> str:
    """Every line, for a tooltip under the one-line summary."""
    return "\n".join(u.line() for u in uses)


def placeholder(report) -> str:
    """The text of an empty PyTorch device list (Settings > Compute): why there is no device to choose."""
    if report is None or report.torch_backend == "unknown":
        return "GPU not detected yet"
    if report.torch_backend == "none" or not report.torch_version:
        return "None: PyTorch is not installed in this environment"
    if torch_build(report.torch_version) == "cpu":
        return "None: this environment's PyTorch is a CPU build"
    return "None: PyTorch found no GPU"
