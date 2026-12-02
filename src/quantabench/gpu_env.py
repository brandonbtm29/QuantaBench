"""The GPU environment (ENV-1): GPU machine-learning stages run in the checkout's GPU environment by themselves.

On the Windows workstation the "QuantaBench" launcher's ``.venv`` holds PyPI's CPU build of PyTorch (faster for the
CPU work: MMFF, xTB, dxtb; PERF-1) and ``.venv-rocm`` AMD's ROCm build. Before ENV-1 a job used the PyTorch of the
process it ran in, so the launcher decided whether the ML potentials could use the GPU. Now, when this environment's
PyTorch sees no GPU, the refinement with an ML potential (AIMNet2; dxtb only with dxtb GPU = on, since on the
cards whose linear algebra needs routing dxtb is faster on the CPU) runs in a helper process started with the GPU
environment's interpreter (``chem.gpu_worker``): the same inputs and results, one helper per process, kept alive
across molecules (importing PyTorch and the model per molecule would cost more than the work). Every other step of
the molecule stays here, on the CPU. Without a GPU environment, or with Settings > Compute > GPU environment off, the
run is as before.

    find(repo=None) -> GpuEnv | None      the checkout's environment with a GPU build of PyTorch that is not this
                                          one (``launchers.find_variants``, PyTorch read from ``torch/version.py``:
                                          nothing is imported or run), or the interpreter QUANTABENCH_GPU_ENV_PYTHON
                                          names (a conda environment, tests; "off": none, which the test suite sets
                                          so that no test starts a helper on a real GPU)
    device_for(cfg) -> str                the run's device: ``resources.select_device``'s, or "gpuenv:cuda:N" when
                                          that is the CPU only because this environment's PyTorch has no GPU, the
                                          GPU is not off, ``cfg.gpu_env`` is "auto" and a GPU environment exists
    lane_device(cfg, index) -> str        a GPU lane's device when this environment's PyTorch has no GPU (PR 2a): a
                                          "gpu" item of a lane spec and ``plan_auto``'s GPU lane, "gpuenv:cuda:N"
                                          or "" (no GPU environment, or the GPU or the GPU environment off)
    split(device) -> (local, helper)      "gpuenv:cuda:0" -> ("cpu", "cuda:0"); any other -> (device, "")
    wants_helper(method, cfg) -> bool     whether the refinement with ``method`` goes to the helper
    md_on_gpu() -> str                    an MD engine running on this computer ("" if none): the helper is not used
                                          beside one (sharing the GPU is the device ledger's, SCHED-3 PR 2)
    describe(device) -> str               the device for a log line
    label(device) -> str                  "cuda:0 in the GPU environment" for a "gpuenv:" device, else the device

GPU lanes (PR 2a): a lane spec's "gpu" items and ``plan_auto``'s GPU lane get a "gpuenv:cuda:N" device when this
environment's PyTorch has no GPU; the lane computes on the CPU and sends its ML refinements to a helper of its own.
``plan_auto`` decides whether that lane pays from the GPU environment's benchmark (``machines --bench``: the key
``<method>@gpuenv:cuda:N``, measured through the helper, else ``<method>@cuda:N``, measured in that environment
itself, from its own launcher).
The rank step and the frequencies (PR 2b): on a "gpuenv:" run the rank step's AIMNet2 single points
(``rank.compute``'s ``remote_energies``) and the vibrational analysis of an engine without a plugin (AIMNet2; dxtb
with dxtb GPU = on) go to the same helper (``pipeline._in_gpu_env``), here on the CPU when it cannot take them. One
app (PR 2b): the GPU environment has no launcher of its own (``launchers.app_variants``).
Not yet: the device planner's GPU option from the GPU environment's benchmark (SCHED-3).
No torch import here.
"""

from __future__ import annotations

import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path

PREFIX = "gpuenv:"
#: an interpreter to use as the GPU environment (wins over the checkout's ``.venv-*``)
PYTHON_ENV = "QUANTABENCH_GPU_ENV_PYTHON"
MODES = ("auto", "off")
#: PyTorch builds that reach a GPU from another environment (MPS is in the standard macOS build: no second one)
HELPER_BUILDS = ("rocm", "cuda")
MD_CHECK_S = 30.0               # md_on_gpu's answer is kept this long


@dataclass(frozen=True)
class GpuEnv:
    """The environment the helper runs in."""
    name: str                   # ".venv-rocm" (no path: it goes into notes and logs)
    label: str                  # its variant's name, "QuantaBench (AMD GPU)" (no launcher of its own since PR 2b)
    python: str                 # its console interpreter (python.exe on Windows, not pythonw.exe)
    torch: str = ""             # "2.9.1+rocm7.2.1"; "" = not read (QUANTABENCH_GPU_ENV_PYTHON)
    build: str = ""             # "rocm" | "cuda" | ""

    def text(self) -> str:
        """'.venv-rocm (PyTorch 2.9.1+rocm7.2.1)'."""
        return self.name + (f" (PyTorch {self.torch})" if self.torch else "")


def mode(cfg) -> str:
    m = str(getattr(cfg, "gpu_env", "auto") or "auto").strip().lower()
    return m if m in MODES else "auto"


def find(repo: str | Path | None = None, *, prefix: str | Path | None = None,
         platform: str | None = None) -> GpuEnv | None:
    """The GPU environment for this process, or None. ``repo``: the checkout (default ``settings.repo_root()``);
    ``prefix``: this process's environment (default ``sys.prefix``)."""
    override = os.environ.get(PYTHON_ENV, "").strip()
    if override.lower() == "off":                    # the test suite: never a helper on a real GPU
        return None
    if override:
        p = Path(override).expanduser()
        if not p.is_file():
            return None
        env_dir = p.parent.parent if p.parent.name.lower() in ("scripts", "bin") else p.parent
        return GpuEnv(env_dir.name or str(p), env_dir.name or "GPU environment", str(p))
    try:
        from . import gpu_use, launchers

        if repo is None:
            from . import settings as settings_mod

            repo = settings_mod.repo_root()
        if not repo:
            return None
        here = Path(prefix or sys.prefix).resolve()
        for v in launchers.find_variants(Path(repo), platform):
            try:
                if Path(v.prefix).resolve() == here:
                    continue
            except OSError:
                continue
            version, build = gpu_use.installed_torch(v.prefix, platform)
            if build in HELPER_BUILDS:
                python = v.python(platform, windowed=False)
                if python.is_file():
                    return GpuEnv(Path(v.prefix).name, v.label, str(python), version, build)
    except Exception:  # noqa: BLE001 - a folder that cannot be read: no GPU environment
        return None
    return None


def device_for(cfg, *, select=None, find_env=None) -> str:
    """The device a run starts with (``pipeline.run``, ``jobs.run_resumable``'s one-process loop, a lane whose device
    is "auto"): ``resources.select_device(cfg.gpu, ...)``, or "gpuenv:cuda:N" when this environment's PyTorch has no
    GPU and the GPU environment can give one (GPU "auto" or "on", GPU environment "auto"). ``select``/``find_env``:
    stand-ins for tests."""
    from . import resources

    select = select or resources.select_device
    find_env = find_env or find
    policy = str(getattr(cfg, "gpu", "auto") or "auto")
    index = int(getattr(cfg, "gpu_index", 0) or 0)
    try:
        dev = select(policy, index, getattr(cfg, "gpu_memory_fraction", None))
    except RuntimeError:
        # "on" and no GPU here: the GPU environment's, if there is one (its helper stops the molecule if it has none)
        if policy == "on" and mode(cfg) == "auto" and find_env() is not None:
            return f"{PREFIX}cuda:{index}"
        raise
    if dev != "cpu" or policy == "off" or mode(cfg) != "auto":
        return dev
    return f"{PREFIX}cuda:{index}" if find_env() is not None else dev


def lane_device(cfg, index: int | None = None, *, find_env=None) -> str:
    """The device of a GPU lane (a lane spec's "gpu"/"gpuK" item, ``plan_auto``'s GPU lane) when this environment's
    PyTorch has no GPU: "gpuenv:cuda:N" (N: ``index``, else ``cfg.gpu_index``) when the GPU is not off, the GPU
    environment is on Auto and one exists; "" otherwise. The lane computes on the CPU and sends its ML refinements
    to its own helper; which GPUs the GPU environment has is not known without starting one, so N is not checked
    here (a GPU that is not there: the helper takes GPU 0, ``resources.select_device``)."""
    if str(getattr(cfg, "gpu", "auto") or "auto") == "off" or mode(cfg) != "auto":
        return ""
    if (find_env or find)() is None:
        return ""
    n = int(getattr(cfg, "gpu_index", 0) or 0) if index is None else int(index)
    return f"{PREFIX}cuda:{n}"


def label(device: str) -> str:
    """'cuda:0 in the GPU environment' for "gpuenv:cuda:0"; any other device as it is (lane descriptions, plans)."""
    _, helper = split(device)
    return f"{helper} in the GPU environment" if helper else str(device)


def split(device: str) -> tuple[str, str]:
    """(the device for this process, the helper's device): ("cpu", "cuda:0") for "gpuenv:cuda:0", else (device, "")."""
    d = str(device or "cpu")
    if d.startswith(PREFIX):
        return "cpu", d[len(PREFIX):] or "cuda:0"
    return d, ""


def is_helper(device: str) -> bool:
    return str(device or "").startswith(PREFIX)


def describe(device: str) -> str:
    """'cpu', or 'cpu here, ML refinements on cuda:0 in the GPU environment (.venv-rocm)' for a log line."""
    local, helper = split(device)
    if not helper:
        return local
    env = find()
    return f"{local} here, ML refinements on {helper} in the GPU environment" + (f" ({env.name})" if env else "")


def wants_helper(method: str, cfg) -> bool:
    """Whether the refinement with ``method`` goes to the GPU environment's helper: an engine that can use a GPU
    through PyTorch (AIMNet2), and dxtb's GFN1/GFN2-xTB only with dxtb GPU = on (``torch_compat.dxtb_device``:
    on a GPU whose linear algebra needs routing dxtb is 5-8x slower than on the CPU, and the CPU build here is the
    faster one)."""
    try:
        from .chem import engines

        info = engines.ENGINES.get(method)
    except Exception:  # noqa: BLE001
        return False
    if info is None or not info.gpu_capable:
        return False
    if method in ("gfn1-xtb", "gfn2-xtb"):
        from .chem.torch_compat import DXTB_GPU_ENV

        return (os.environ.get(DXTB_GPU_ENV, "").strip().lower() or str(getattr(cfg, "dxtb_gpu", "auto"))) == "on"
    return True


_md_seen: tuple[float, str] = (0.0, "")


def md_on_gpu(now: float | None = None) -> str:
    """The first MD engine process running on this computer, as "OpenMM (pid 1234)" or "LAMMPS (pid 99)"; "" when
    there is none or it cannot be told (no psutil). The helper is not used beside one: an ML refinement next to an MD
    run on one GPU slows both, and the device ledger that would share it (SCHED-3 PR 2) does not exist yet."""
    global _md_seen
    now = time.time() if now is None else now
    if now - _md_seen[0] < MD_CHECK_S:
        return _md_seen[1]
    found = ""
    try:
        import psutil

        for p in psutil.process_iter(["pid", "name", "cmdline"]):
            cmd = p.info.get("cmdline") or []
            name = str(p.info.get("name") or "").lower()
            joined = " ".join(str(c) for c in cmd)
            if "quantabench.md.openmm_run" in joined:
                found = f"OpenMM (pid {p.info['pid']})"
                break
            if name.startswith("lmp") and any(c in ("gpu", "kk") for c in cmd):
                found = f"LAMMPS (pid {p.info['pid']})"
                break
    except Exception:  # noqa: BLE001 - psutil missing or a process gone: not known
        found = ""
    _md_seen = (now, found)
    return found
