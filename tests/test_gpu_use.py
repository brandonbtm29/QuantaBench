"""GPU-LABEL-1: what GPU each engine can use (``quantabench.gpu_use``), and where the labels appear: Settings >
Compute, the status bar, the job dialog, the Machines dock, ``doctor`` and ``machines``.

Five computers, all stand-ins (no GPU is probed here): the Windows workstation in its CPU environment (PyPI's CPU
PyTorch, a ROCm environment beside it; OpenMM and LAMMPS on the Radeon through OpenCL, OpenMM with verified FP64),
the same in its ROCm environment, an NVIDIA machine (CUDA everywhere), a Mac (MPS, OpenMM's OpenCL without FP64,
LAMMPS without a GPU package) and a computer with no GPU at all.
"""

from types import SimpleNamespace

import pytest
from conftest import HAS_DISPLAY

from quantabench import gpu_use, resources
from quantabench.dist import profile
from quantabench.gpu_use import TorchEnv

RADEON = "AMD Radeon RX 9060 XT"
CPU_ENV = TorchEnv(".venv", "QuantaBench", "2.15.0+cpu", "cpu", current=True)
ROCM_ENV = TorchEnv(".venv-rocm", "QuantaBench (AMD GPU)", "2.9.1+rocm7.2.1", "rocm")
TOWER_OPENMM = {"version": "8.6.1", "source": "conda env qb-openmm", "platforms": [
    {"name": "CPU", "precisions": ["mixed"], "devices": []},
    {"name": "OpenCL", "precisions": ["single", "mixed", "double"], "devices": ["gfx1200"], "fp64": True}]}
TOWER_LAMMPS = {"lammps": "4 Jul 2026", "lammps_source": "PATH", "date": "2026-11-28T08:43:55+00:00",
               "packages": ["GPU", "KOKKOS", "KSPACE", "MOLECULE", "OPENMP"], "gpu_present": True,
               "accelerators": {"GPU": {"api": "OpenCL", "precision": "mixed"},
                                "KOKKOS": {"api": "OpenMP Serial", "precision": "double"},
                                "OPENMP": {"api": "OpenMP", "precision": "double"}}}
MAC_OPENMM = {"version": "8.6.1", "source": "conda env qb-openmm", "platforms": [
    {"name": "CPU", "precisions": ["mixed"], "devices": []},
    {"name": "OpenCL", "precisions": ["single"], "devices": ["Apple M3 Max"], "fp64": False}]}
MAC_LAMMPS = {"lammps": "22 Jul 2025 - Update 6", "packages": ["KSPACE", "MOLECULE", "OPENMP"],
              "accelerators": {"OPENMP": {"api": "OpenMP", "precision": "double"}}, "gpu_present": None}
CUDA_OPENMM = {"version": "8.6.1", "platforms": [
    {"name": "CUDA", "precisions": ["single", "mixed", "double"], "devices": ["NVIDIA GeForce RTX 4090"], "fp64": True},
    {"name": "OpenCL", "precisions": ["single", "mixed", "double"], "devices": ["NVIDIA GeForce RTX 4090"]}]}
CUDA_LAMMPS = {"lammps": "4 Jul 2026", "packages": ["GPU", "KSPACE"], "gpu_present": True,
               "accelerators": {"GPU": {"api": "CUDA", "precision": "double"}}}


def report(backend="cpu", version="2.15.0+cpu", gpus=()) -> resources.HardwareReport:
    return resources.HardwareReport(os="Windows 11", python="3.12.10", cpu_name="AMD Ryzen 9 7900X",
                                    physical_cores=12, logical_cores=24, ram_gb=64.0, wsl=False,
                                    torch_version=version, torch_backend=backend, gpus=list(gpus))


def prof(openmm=None, md=None, **kw) -> profile.MachineProfile:
    return profile.MachineProfile(name=kw.pop("name", "bench-pc"), openmm=openmm or {}, md_throughput=md or {}, **kw)


RADEON_GPU = resources.GPUInfo(0, RADEON, "rocm", 15.9, "gfx1200")
RTX_GPU = resources.GPUInfo(0, "NVIDIA GeForce RTX 4090", "cuda", 24.0, "sm_89")
APPLE_GPU = resources.GPUInfo(0, "Apple GPU", "mps", 36.0)


def texts(uses):
    return {u.key: u.text for u in uses}


# ------------------------------------------------------------------------------------------ the five computers
def test_workstation_cpu_environment_says_md_uses_the_radeon_and_ml_the_cpu():
    uses = gpu_use.local_uses(report(), prof=prof(TOWER_OPENMM, TOWER_LAMMPS), envs=[CPU_ENV, ROCM_ENV], adapter=RADEON)
    t = texts(uses)
    # ENV-1 PR 2b: the GPU environment has no launcher; the setting that uses it is named instead
    assert t["ml"] == (f"CPU in this environment (PyTorch 2.15.0+cpu, a CPU build); the GPU environment (.venv-rocm) "
                       f"can use the {RADEON} through a helper (Settings > Compute > GPU environment: Auto)")
    assert t["openmm"] == f"{RADEON} (gfx1200) via OpenCL, FP64 yes"
    assert t["lammps"] == f"{RADEON} via the GPU package (OpenCL, mixed precision)"
    assert [u.state for u in uses] == ["cpu", "gpu", "gpu"]
    assert gpu_use.status_text(uses, RADEON) == f"{RADEON} for MD · ML potentials on the CPU"
    ml = uses[0]
    assert "ENV-1" in ml.tip and ".venv-rocm (the GPU environment, no launcher): PyTorch 2.9.1+rocm7.2.1" in ml.tip
    assert uses[1].fp64 is True and "double precision on the GPU" in uses[1].tip
    assert uses[2].fp64 is False and "single-precision forces" in uses[2].tip
    assert gpu_use.tooltip(uses).splitlines()[0].startswith("ML potentials (PyTorch): CPU in this environment")


def test_workstation_rocm_environment():
    rep = report("rocm", "2.9.1+rocm7.2.1", [RADEON_GPU])
    envs = [TorchEnv(".venv", "QuantaBench", "2.15.0+cpu", "cpu"),
            TorchEnv(".venv-rocm", "QuantaBench (AMD GPU)", "2.9.1+rocm7.2.1", "rocm", current=True)]
    uses = gpu_use.local_uses(rep, prof=prof(TOWER_OPENMM, TOWER_LAMMPS), envs=envs, adapter=RADEON)
    assert texts(uses)["ml"] == f"{RADEON} (ROCm, 16 GB)"
    assert gpu_use.status_text(uses, RADEON) == f"{RADEON} for ML potentials and MD"
    off = gpu_use.local_uses(rep, prof=prof(TOWER_OPENMM, TOWER_LAMMPS), envs=envs, adapter=RADEON, gpu_setting="off")
    assert off[0].state == "off" and off[0].text == f"CPU: the GPU is off in Settings (PyTorch sees the {RADEON})"
    assert gpu_use.status_text(off, RADEON) == f"{RADEON} for MD · ML potentials on the CPU (GPU off in Settings)"


def test_nvidia_cuda_everywhere():
    rep = report("cuda", "2.15.0+cu128", [RTX_GPU])
    uses = gpu_use.local_uses(rep, prof=prof(CUDA_OPENMM, CUDA_LAMMPS), envs=[], adapter="")
    t = texts(uses)
    assert t["ml"] == "NVIDIA GeForce RTX 4090 (CUDA, 24 GB)"
    assert t["openmm"] == "NVIDIA GeForce RTX 4090 via CUDA, FP64 yes"
    assert t["lammps"] == "NVIDIA GeForce RTX 4090 via the GPU package (CUDA, double precision)"
    assert uses[2].fp64 is True
    assert gpu_use.status_text(uses) == "NVIDIA GeForce RTX 4090 for ML potentials and MD"


def test_mac_mps_and_openmm_without_fp64():
    rep = report("mps", "2.15.0", [APPLE_GPU])
    uses = gpu_use.local_uses(rep, prof=prof(MAC_OPENMM, MAC_LAMMPS), envs=[], adapter="")
    t = texts(uses)
    assert t["ml"] == "Apple GPU (MPS, 36 GB)"
    assert t["openmm"] == "Apple M3 Max via OpenCL, FP64 no"
    assert t["lammps"] == "CPU only: this LAMMPS has no GPU package"
    assert "Apple GPUs have none" in uses[1].tip and uses[1].fp64 is False
    assert gpu_use.status_text(uses) == "Apple M3 Max for ML potentials and MD"   # the specific name, not "Apple GPU"
    metal = {"version": "8.6.1", "platforms": [{"name": "Metal", "precisions": ["single", "mixed"],
                                                "devices": ["Apple M3 Max"], "fp64": False}]}
    assert gpu_use.openmm_use(metal).text == "Apple M3 Max via Metal, FP64 no"


def test_no_gpu_at_all():
    rep = report("cpu", "2.15.0+cpu")
    cpu_openmm = {"version": "8.6.1", "platforms": [{"name": "CPU", "precisions": ["mixed"], "devices": []},
                                                    {"name": "OpenCL", "precisions": [], "devices": [],
                                                     "error": "No compatible OpenCL platform is available"}]}
    uses = gpu_use.local_uses(rep, prof=prof(cpu_openmm, MAC_LAMMPS), envs=[CPU_ENV], adapter="")
    t = texts(uses)
    assert t["ml"] == ("CPU in this environment (PyTorch 2.15.0+cpu, a CPU build); no environment here has a GPU build "
                       "of PyTorch (docs/INSTALL.md)")
    assert t["openmm"].startswith("CPU only: OpenMM sees no GPU platform (OpenCL: No compatible OpenCL")
    assert gpu_use.status_text(uses) == "none (CPU only)"
    assert gpu_use.placeholder(rep) == "None: this environment's PyTorch is a CPU build"


def test_unknown_and_missing_states():
    """Nothing recorded yet (a new machine), PyTorch still being detected, no PyTorch, no OpenMM environment."""
    uses = gpu_use.local_uses(None, prof=None, envs=[CPU_ENV, ROCM_ENV], adapter=RADEON)
    assert [u.state for u in uses] == ["unknown", "unknown", "unknown"]
    assert uses[0].text.startswith("not detected yet; the GPU environment (.venv-rocm) can use")
    assert uses[1].text == "not checked yet (quantabench-cli machines --refresh)"
    assert uses[2].text == "not checked yet (quantabench-cli machines --bench md)"
    assert gpu_use.status_text(uses) == "ML potentials: detecting... · MD not checked yet"
    assert gpu_use.placeholder(None) == "GPU not detected yet"
    rep = report("none", "")
    nothing = gpu_use.local_uses(rep, prof=prof({"error": "no Python with OpenMM"}, {}), envs=[], adapter="")
    assert nothing[0].state == "none" and nothing[0].text.startswith("PyTorch is not installed in this environment")
    assert nothing[1].state == "none" and nothing[1].text == "not available: no Python with OpenMM"
    assert gpu_use.placeholder(rep) == "None: PyTorch is not installed in this environment"
    # a ROCm build that finds no GPU (the driver) is not called a CPU build
    rocm = gpu_use.ml_use("2.9.1+rocm7.2.1", "cpu", [], [])
    assert rocm.text.startswith("CPU: PyTorch 2.9.1+rocm7.2.1 (AMD's ROCm build) found no GPU in this environment")
    assert gpu_use.placeholder(report("cpu", "2.9.1+rocm7.2.1")) == "None: PyTorch found no GPU"
    # LAMMPS's GPU package without a GPU, and an OpenMM record from before the FP64 check
    lmp = gpu_use.lammps_use({**TOWER_LAMMPS, "gpu_present": False})
    assert lmp.state == "cpu" and "found no compatible GPU" in lmp.text
    old = {"version": "8.6.1", "platforms": [{"name": "OpenCL", "precisions": ["single", "mixed", "double"],
                                              "devices": ["gfx1200"]}]}
    assert gpu_use.openmm_use(old, adapter=RADEON).text == f"{RADEON} (gfx1200) via OpenCL, FP64 yes (not verified yet)"
    assert gpu_use.openmm_use(old, adapter="NVIDIA GeForce RTX 4090").gpu == "AMD GPU (gfx1200)"   # must fit
    assert gpu_use.status_text(gpu_use.md_uses(prof(old, TOWER_LAMMPS))) == "AMD GPU (gfx1200) for MD"


# ------------------------------------------------------------------------------------------ environments
@pytest.mark.parametrize(("version", "platform", "kw", "build"), [
    ("2.15.0+cpu", "win32", {}, "cpu"),
    ("2.15.0", "win32", {}, "cpu"),                       # PyPI's Windows wheel: a CPU build without "+cpu"
    ("2.15.0", "linux", {}, "cuda"),                      # PyPI's Linux wheel
    ("2.15.0", "linux", {"cuda": "", "hip": ""}, "cpu"),  # torch/version.py read: neither
    ("2.9.1+rocm7.2.1", "win32", {}, "rocm"),
    ("2.9.0", "linux", {"hip": "6.4.1"}, "rocm"),
    ("2.15.0+cu128", "win32", {}, "cuda"),
    ("2.15.0", "darwin", {}, "mps"),
    ("2.15.0+xpu", "linux", {}, "other"),
    ("", "win32", {}, ""),
])
def test_torch_build(version, platform, kw, build):
    assert gpu_use.torch_build(version, platform, **kw) == build


def _venv(repo, name, version, cuda="None", hip="None", platform="win32"):
    from quantabench import launchers

    venv = repo / name
    py = launchers.Variant(venv).python(platform)
    py.parent.mkdir(parents=True)
    py.write_text("", encoding="utf-8")
    (venv / "pyvenv.cfg").write_text("home = /usr/bin\n", encoding="utf-8")
    if version:
        sp = venv / ("Lib/site-packages" if platform == "win32" else "lib/python3.12/site-packages") / "torch"
        sp.mkdir(parents=True)
        (sp / "version.py").write_text(
            "from typing import Optional\n\n__all__ = ['__version__', 'debug', 'cuda', 'git_version', 'hip']\n"
            f"__version__ = '{version}'\ndebug = False\ncuda: Optional[str] = {cuda}\n"
            f"git_version = 'abc'\nhip: Optional[str] = {hip}\n", encoding="utf-8")
    return venv


@pytest.mark.parametrize("platform", ["win32", "linux"])
def test_torch_environments_read_version_py(tmp_path, platform):
    gpu_use.clear_cache()
    cpu = _venv(tmp_path, ".venv", "2.15.0+cpu", platform=platform)
    _venv(tmp_path, ".venv-rocm", "2.9.1+rocm7.2.1", hip="'7.2.53211'", platform=platform)
    _venv(tmp_path, ".venv-cuda", "2.15.0", cuda="'12.8'", platform=platform)
    _venv(tmp_path, ".venv-empty", "", platform=platform)
    envs = gpu_use.torch_environments(tmp_path, platform=platform, prefix=cpu)
    assert [(e.name, e.label, e.torch, e.build, e.current) for e in envs] == [
        (".venv", "QuantaBench", "2.15.0+cpu", "cpu", True),
        (".venv-cuda", "QuantaBench (NVIDIA GPU)", "2.15.0", "cuda", False),
        (".venv-empty", "QuantaBench (empty)", "", "", False),
        (".venv-rocm", "QuantaBench (AMD GPU)", "2.9.1+rocm7.2.1", "rocm", False)]
    use = gpu_use.ml_use("2.15.0+cpu", "cpu", [], envs, adapter=RADEON, platform=platform)
    # the first GPU environment is the one gpu_env.find uses (ENV-1)
    assert use.text.endswith("the GPU environment (.venv-cuda) can use the GPU through a helper (Settings > Compute "
                             "> GPU environment: Auto)")
    mac = [TorchEnv(".venv", "QuantaBench", "2.15.0+cpu", "cpu", current=True),
           TorchEnv(".venv-mps", "QuantaBench (mps)", "2.15.0", "mps")]              # not a GPU environment
    assert gpu_use.ml_use("2.15.0+cpu", "cpu", [], mac).text.endswith('the "QuantaBench (mps)" launcher can use the GPU')
    assert TorchEnv.from_dict(envs[3].to_dict()) == envs[3] and TorchEnv.from_dict({"label": "x"}) is None
    gpu_use.clear_cache()


def test_the_cpu_build_note_names_the_gpu_environment(monkeypatch):
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *a, **k: [CPU_ENV, ROCM_ENV])
    note = resources.cpu_build_note("2.15.0+cpu")
    assert "the MD engines (OpenMM, LAMMPS) reach the GPU on their own" in note
    # ENV-1 PR 2b: no launcher to start; the app uses the GPU environment by itself
    assert "The GPU environment (.venv-rocm: PyTorch 2.9.1+rocm7.2.1) runs the ML refinements" in note
    assert "launcher" not in note and "install AMD's ROCm wheels over it" not in note
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *a, **k: [CPU_ENV])
    assert "-Gpu rocm adds the GPU environment" in resources.cpu_build_note("2.15.0+cpu")
    assert report(gpus=[RADEON_GPU]).summary().endswith(f"| PyTorch GPU: {RADEON} (16 GB, ROCM)")
    assert report().summary().endswith("| PyTorch GPU: none")


# ------------------------------------------------------------------------------------------ profiles
def test_profile_records_environments_and_the_adapter():
    p = prof(TOWER_OPENMM, TOWER_LAMMPS, name="tower-test", torch="2.15.0+cpu", torch_backend="cpu",
             torch_environments=[CPU_ENV.to_dict(), ROCM_ENV.to_dict(), "junk"], gpu_adapter=RADEON)
    q = profile.MachineProfile.from_dict(p.to_dict())
    assert q.gpu_adapter == RADEON and len(q.torch_environments) == 2       # a non-dict entry is dropped
    old = q.to_dict()
    del old["torch_environments"], old["gpu_adapter"]
    assert profile.MachineProfile.from_dict(old).torch_environments == []  # a registry file from before
    uses = gpu_use.profile_uses(q)
    assert texts(uses)["ml"] == (f"CPU (PyTorch 2.15.0+cpu, a CPU build); the GPU environment (.venv-rocm) can use "
                                 f"the {RADEON} through a helper (Settings > Compute > GPU environment: Auto)")
    text = "\n".join(profile.describe(q))
    assert f"  GPU use:    {RADEON} for MD · ML potentials on the CPU" in text
    assert f"MD (OpenMM): {RADEON} (gfx1200) via OpenCL, FP64 yes" in text


def test_local_profile_records_them(monkeypatch):
    """No probe runs: PyTorch, OpenMM, the engines and the programs are stand-ins."""
    from quantabench.chem import engines
    from quantabench.md import openmm_engine as OE

    monkeypatch.setattr(OE, "probe_platforms", lambda *a, **k: dict(TOWER_OPENMM))
    monkeypatch.setattr(resources, "detect", lambda: report())
    monkeypatch.setattr(engines, "available", lambda *a, **k: (True, ""))
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *a, **k: [CPU_ENV, ROCM_ENV])
    monkeypatch.setattr(gpu_use, "display_gpu", lambda *a, **k: RADEON)
    monkeypatch.setattr(profile, "_programs", lambda probe_wsl: ({}, []))
    p = profile.local_profile(bench=False, keep_previous=False)
    assert p.gpu_adapter == RADEON and [e["name"] for e in p.torch_environments] == [".venv", ".venv-rocm"]


def test_doctor_gpu_uses(monkeypatch):
    from quantabench import cli
    from quantabench.md import openmm_engine as OE

    monkeypatch.setattr(OE, "probe_platforms", lambda *a, **k: dict(TOWER_OPENMM))
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *a, **k: [CPU_ENV, ROCM_ENV])
    monkeypatch.setattr(gpu_use, "display_gpu", lambda *a, **k: RADEON)
    monkeypatch.setattr(gpu_use, "this_profile", lambda: prof(md=TOWER_LAMMPS))
    uses = cli.doctor_gpu_uses(report())
    assert [u.key for u in uses] == ["ml", "openmm", "lammps"]
    assert gpu_use.status_text(uses, RADEON) == f"{RADEON} for ML potentials and MD"     # ENV-1: Auto
    from quantabench import settings as sm

    s = sm.load()
    s.resources.gpu_env = "off"
    sm.save(s)
    uses = cli.doctor_gpu_uses(report())
    assert gpu_use.status_text(uses, RADEON) == f"{RADEON} for MD · ML potentials on the CPU"
    monkeypatch.setattr(gpu_use, "this_profile", lambda: None)
    assert cli.doctor_gpu_uses(report())[2].state == "unknown"


# ------------------------------------------------------------------------------------------ the GUI
@pytest.fixture
def workstation(monkeypatch):
    """This computer is the workstation in its CPU environment (stand-ins: no registry, no GPU)."""
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *a, **k: [CPU_ENV, ROCM_ENV])
    monkeypatch.setattr(gpu_use, "display_gpu", lambda *a, **k: RADEON)
    monkeypatch.setattr(gpu_use, "this_profile", lambda: prof(TOWER_OPENMM, TOWER_LAMMPS))


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_settings_compute_gpu_section(workstation):
    pytest.importorskip("PySide6")
    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = _app()
    s = sm.Settings()
    s.resources.gpu_env = "off"                     # the ML line without the GPU environment (ENV-1: below)
    d = SettingsDialog(s, report())
    try:
        labels = d.gpu_use_labels
        assert labels["ml"].text().startswith("CPU in this environment (PyTorch 2.15.0+cpu, a CPU build)")
        assert labels["openmm"].text() == f"{RADEON} (gfx1200) via OpenCL, FP64 yes"
        assert labels["lammps"].text() == f"{RADEON} via the GPU package (OpenCL, mixed precision)"
        assert "ENV-1" in labels["ml"].toolTip()
        assert d.gpu_index.itemText(0) == "None: this environment's PyTorch is a CPU build"
        gpu = d.sections["compute_gpu"]
        assert gpu.summary.text() == f"{RADEON} for MD · ML potentials on the CPU · PyTorch GPU auto, cap 0.90"
        assert "dxtb" not in gpu.summary.text()
        form = gpu.body.layout()
        rows = [form.itemAt(i, form.ItemRole.LabelRole).widget().text() for i in range(form.rowCount())
                if form.itemAt(i, form.ItemRole.LabelRole) is not None]
        assert rows[:6] == ["ML potentials (PyTorch)", "MD (OpenMM)", "MD (LAMMPS)", "PyTorch GPU", "PyTorch device",
                            "GPU environment"]
        # ENV-1: GPU environment Auto names the GPU environment, and the summary says the ML potentials use the GPU
        d.gpu_env.setCurrentIndex(d.gpu_env.findData("auto"))
        assert labels["ml"].text().startswith(f"{RADEON} through the GPU environment (.venv-rocm, PyTorch 2.9.1")
        assert gpu.summary.text() == f"{RADEON} for ML potentials and MD · PyTorch GPU auto, cap 0.90"
        assert d.result_settings().resources.gpu_env == "auto"
        d.gpu.setCurrentText("off")
        assert gpu.summary.text().startswith(f"{RADEON} for MD · ML potentials on the CPU · PyTorch GPU off")
    finally:
        d.reject()
        d.deleteLater()
        app.processEvents()
    rocm = SettingsDialog(sm.Settings(), report("rocm", "2.9.1+rocm7.2.1", [RADEON_GPU]))
    try:
        assert rocm.gpu_index.itemText(0) == f"0: {RADEON} (16 GB, ROCM)"
        assert rocm.sections["compute_gpu"].summary.text().startswith(f"{RADEON} for ML potentials and MD · ")
        rocm.gpu.setCurrentText("off")
        assert rocm.sections["compute_gpu"].summary.text().startswith(
            f"{RADEON} for MD · ML potentials on the CPU (GPU off in Settings) · PyTorch GPU off")
    finally:
        rocm.reject()
        rocm.deleteLater()
        app.processEvents()


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_status_bar_text(workstation):
    """``MainWindow._on_hardware`` on a stand-in window: the status bar's GPU part and its tooltip."""
    pytest.importorskip("PySide6")
    from quantabench import settings as sm
    from quantabench.gui.elided_label import ElidedLabel
    from quantabench.gui.main_window import MainWindow

    _app()
    win = SimpleNamespace(s=sm.Settings(), hw_label=ElidedLabel(), report=None, log=lambda _m: None,
                          _gpu_memory_text=lambda: "")
    win.gpu_uses = lambda rep=None: MainWindow.gpu_uses(win, rep)
    win._refresh_hw_label = lambda: MainWindow._refresh_hw_label(win)
    MainWindow._on_hardware(win, report())                      # ENV-1: the GPU environment on Auto (the default)
    threads = win.s.thread_budget_for()
    assert win.hw_label.text() == f"CPU {threads}/24 threads | GPU: {RADEON} for ML potentials and MD"
    win.s.resources.gpu_env = "off"
    MainWindow._on_hardware(win, report())
    assert win.hw_label.text() == f"CPU {threads}/24 threads | GPU: {RADEON} for MD · ML potentials on the CPU"
    whole, _, tip = win.hw_label.toolTip().partition("\n\n")         # first the whole text, which a narrow window cuts
    assert whole == win.hw_label.text()
    assert tip.startswith("ML potentials (PyTorch): CPU in this environment") and "MD (LAMMPS): " in tip
    assert "| PyTorch GPU: none" in tip
    # the figure that changes stays longest where the window is narrow
    win._gpu_memory_text = lambda: " | VRAM 3.1 / 16 GB"
    MainWindow._refresh_hw_label(win)
    assert win.hw_label.text().endswith("on the CPU | VRAM 3.1 / 16 GB") and win.hw_label.toolTip().startswith(win.hw_label.text())
    assert win.hw_label.shorter[-2:] == (f"GPU: {RADEON} | VRAM 3.1 / 16 GB", "VRAM 3.1 / 16 GB")


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_job_dialog_note_and_machines_dock_cell(workstation):
    pytest.importorskip("PySide6")
    from quantabench import settings as sm
    from quantabench.gui import machines_panel
    from quantabench.gui.job_dialog import JobDialog

    _app()
    off = sm.Settings()
    off.resources.gpu_env = "off"
    stub = SimpleNamespace(win=SimpleNamespace(report=report(), s=off))
    text = JobDialog._gpu_note_text(stub)
    assert text.startswith("ML potentials (PyTorch) here: CPU in this environment") and "ENV-1" in stub._gpu_note_tip
    stub.win.report = None
    assert JobDialog._gpu_note_text(stub).startswith("ML potentials (PyTorch) here: not detected yet")
    tower = prof(TOWER_OPENMM, TOWER_LAMMPS, name="tower-test", os="Windows 11", cpu="Ryzen 9 7900X",
                 physical_cores=12, logical_cores=24, ram_gb=64, torch="2.15.0+cpu", torch_backend="cpu",
                 gpu_adapter=RADEON)
    cell, tip = machines_panel._hardware(tower)
    assert cell == f"Windows 11; Ryzen 9 7900X 12C/24T; 64 GB; GPU: {RADEON} for MD · ML potentials on the CPU"
    assert tip.startswith("ML potentials (PyTorch): CPU (PyTorch 2.15.0+cpu, a CPU build)")
    mac = prof(MAC_OPENMM, MAC_LAMMPS, name="mac-test", torch="2.15.0", torch_backend="mps",
               gpus=[{"index": 0, "name": "Apple GPU", "memory_gb": 36.0, "backend": "mps"}])
    assert machines_panel._hardware(mac)[0].endswith("GPU: Apple M3 Max for ML potentials and MD")
    bare = prof(name="old-pc", gpus=[{"name": "RX 9060 XT"}])         # an old profile: a name, nothing else
    assert gpu_use.profile_uses(bare)[0].text == "RX 9060 XT"


# ------------------------------------------------------------------------------------------ "On (require it)"
def test_require_gpu_problem_from_the_report():
    """The job dialog refuses "On (require it)" where this environment's PyTorch sees no GPU (Brandon, 2026-11-30)."""
    msg = gpu_use.require_gpu_problem(report(), [CPU_ENV, ROCM_ENV], adapter=RADEON)
    assert msg == ('GPU "On (require it)": this environment\'s PyTorch 2.15.0+cpu sees no GPU; choose Auto or Off; '
                   f"the GPU environment (.venv-rocm) can use the {RADEON} through a helper (Settings > Compute > GPU "
                   "environment: Auto)")
    assert gpu_use.require_gpu_problem(report(), [CPU_ENV]).endswith("choose Auto or Off")
    assert gpu_use.require_gpu_problem(report("none", ""), []).startswith(
        'GPU "On (require it)": PyTorch is not installed in this environment')
    assert gpu_use.require_gpu_problem(report("rocm", "2.9.1+rocm7.2.1", [RADEON_GPU]), [ROCM_ENV]) == ""
    assert gpu_use.require_gpu_problem(None) == ""                      # still being detected: the run decides
    assert gpu_use.require_gpu_problem(report("unknown", "")) == ""


def test_job_dialog_refuses_on_without_a_gpu_only_for_this_computer(workstation):
    pytest.importorskip("PySide6")
    from quantabench import settings as sm
    from quantabench.chem import recipes
    from quantabench.gui.job_dialog import JobDialog

    def stub(gpu, run_on, rep, gpu_env="off"):
        s = sm.Settings()
        s.resources.gpu_env = gpu_env
        return SimpleNamespace(w_gpu=SimpleNamespace(currentData=lambda: gpu),
                               w_run_on=SimpleNamespace(currentData=lambda: run_on),
                               win=SimpleNamespace(report=rep, s=s))

    # ENV-1: with the GPU environment on Auto its helper runs the ML refinements on the GPU: not refused
    assert JobDialog.gpu_problem(stub("on", recipes.LOCAL, report(), gpu_env="auto")) == ""

    assert JobDialog.gpu_problem(stub("on", recipes.LOCAL, report())).startswith('GPU "On (require it)": this')
    assert JobDialog.gpu_problem(stub("on", None, report())) != ""             # no choice yet: this computer
    assert JobDialog.gpu_problem(stub("auto", recipes.LOCAL, report())) == ""
    assert JobDialog.gpu_problem(stub("off", recipes.LOCAL, report())) == ""
    assert JobDialog.gpu_problem(stub("on", "tower-test", report())) == ""     # a worker: its own GPU decides
    assert JobDialog.gpu_problem(stub("on", recipes.LOCAL, None)) == ""        # the report is not in yet
    rocm = report("rocm", "2.9.1+rocm7.2.1", [RADEON_GPU])
    assert JobDialog.gpu_problem(stub("on", recipes.LOCAL, rocm)) == ""
