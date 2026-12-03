"""ENV-1: finding the checkout's GPU environment and the device a run starts with (``quantabench.gpu_env``); no
process is started here (``test_gpu_worker`` starts the helper)."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from quantabench import gpu_env, gpu_use


def _venv(root: Path, name: str, torch_version: str | None, hip: str | None = None) -> Path:
    """A stand-in environment for platform "linux": pyvenv.cfg, bin/python and torch/version.py."""
    env = root / name
    (env / "bin").mkdir(parents=True)
    (env / "pyvenv.cfg").write_text("version = 3.12.10\n", encoding="utf-8")
    (env / "bin" / "python").write_text("", encoding="utf-8")
    if torch_version is not None:
        tv = env / "lib" / "python3.12" / "site-packages" / "torch"
        tv.mkdir(parents=True)
        tv.joinpath("version.py").write_text(f"__version__ = '{torch_version}'\ncuda = None\nhip = "
                                             + (f"'{hip}'" if hip else "None") + "\n", encoding="utf-8")
    return env


@pytest.fixture
def checkout(tmp_path, monkeypatch):
    monkeypatch.delenv(gpu_env.PYTHON_ENV, raising=False)
    cpu = _venv(tmp_path, ".venv", "2.15.0+cpu")
    _venv(tmp_path, ".venv-rocm", "2.9.1+rocm7.2.1", hip="7.2.1")
    return tmp_path, cpu


def test_find_the_rocm_environment_from_the_cpu_one(checkout):
    root, cpu = checkout
    env = gpu_env.find(root, prefix=cpu, platform="linux")
    assert env is not None and (env.name, env.torch, env.build) == (".venv-rocm", "2.9.1+rocm7.2.1", "rocm")
    assert Path(env.python) == root / ".venv-rocm" / "bin" / "python"
    assert env.label == "QuantaBench (AMD GPU)" and env.text() == ".venv-rocm (PyTorch 2.9.1+rocm7.2.1)"
    # started from the GPU environment itself: no other one to hand ML to
    assert gpu_env.find(root, prefix=root / ".venv-rocm", platform="linux") is None


def test_no_gpu_environment(tmp_path, monkeypatch):
    monkeypatch.delenv(gpu_env.PYTHON_ENV, raising=False)
    cpu = _venv(tmp_path, ".venv", "2.15.0+cpu")
    _venv(tmp_path, ".venv-old", "2.15.0+cpu")
    _venv(tmp_path, ".venv-empty", None)
    assert gpu_env.find(tmp_path, prefix=cpu, platform="linux") is None


def test_the_interpreter_named_in_the_environment_wins(checkout, monkeypatch, tmp_path):
    root, cpu = checkout
    py = _venv(tmp_path / "conda", "qb-gpu", None) / "bin" / "python"
    monkeypatch.setenv(gpu_env.PYTHON_ENV, str(py))
    env = gpu_env.find(root, prefix=cpu, platform="linux")
    assert env is not None and env.python == str(py) and env.name == "qb-gpu" and env.torch == ""
    monkeypatch.setenv(gpu_env.PYTHON_ENV, str(tmp_path / "missing" / "python"))
    assert gpu_env.find(root, prefix=cpu, platform="linux") is None


def cfg(**kw):
    base = {"gpu": "auto", "gpu_index": 0, "gpu_memory_fraction": 0.9, "gpu_env": "auto", "dxtb_gpu": "auto"}
    return SimpleNamespace(**{**base, **kw})


ENV = gpu_env.GpuEnv(".venv-rocm", "QuantaBench (AMD GPU)", "python", "2.9.1+rocm7.2.1", "rocm")


def test_device_for():
    cpu = lambda *a: "cpu"                                    # noqa: E731 - stand-ins for select_device
    cuda = lambda *a: "cuda:0"                                # noqa: E731

    def none(policy, *a):
        if policy == "on":
            raise RuntimeError("GPU requested but PyTorch sees no usable GPU")
        return "cpu"

    has, no = (lambda: ENV), (lambda: None)
    assert gpu_env.device_for(cfg(), select=cpu, find_env=has) == "gpuenv:cuda:0"
    assert gpu_env.device_for(cfg(gpu_index=1), select=cpu, find_env=has) == "gpuenv:cuda:1"
    assert gpu_env.device_for(cfg(), select=cpu, find_env=no) == "cpu"
    assert gpu_env.device_for(cfg(gpu="off"), select=cpu, find_env=has) == "cpu"
    assert gpu_env.device_for(cfg(gpu_env="off"), select=cpu, find_env=has) == "cpu"
    assert gpu_env.device_for(cfg(), select=cuda, find_env=has) == "cuda:0"        # this PyTorch has the GPU
    assert gpu_env.device_for(cfg(gpu="on"), select=none, find_env=has) == "gpuenv:cuda:0"
    with pytest.raises(RuntimeError, match="no usable GPU"):
        gpu_env.device_for(cfg(gpu="on"), select=none, find_env=no)
    with pytest.raises(RuntimeError):
        gpu_env.device_for(cfg(gpu="on", gpu_env="off"), select=none, find_env=has)


def test_a_gpu_lane_s_device_and_its_label():
    """PR 2a: a lane spec's "gpu" items and plan_auto's GPU lane, when this environment's PyTorch has no GPU."""
    has, no = (lambda: ENV), (lambda: None)
    assert gpu_env.lane_device(cfg(), find_env=has) == "gpuenv:cuda:0"
    assert gpu_env.lane_device(cfg(gpu_index=1), find_env=has) == "gpuenv:cuda:1"
    assert gpu_env.lane_device(cfg(gpu_index=1), 2, find_env=has) == "gpuenv:cuda:2"          # "gpu2" in a spec
    assert gpu_env.lane_device(cfg(gpu="on"), find_env=has) == "gpuenv:cuda:0"
    assert gpu_env.lane_device(cfg(), find_env=no) == ""
    assert gpu_env.lane_device(cfg(gpu="off"), find_env=has) == ""
    assert gpu_env.lane_device(cfg(gpu_env="off"), find_env=has) == ""
    assert gpu_env.lane_device(None, find_env=has) == "gpuenv:cuda:0"                         # the defaults
    assert gpu_env.label("gpuenv:cuda:1") == "cuda:1 in the GPU environment"
    assert gpu_env.label("cuda:0") == "cuda:0" and gpu_env.label("cpu") == "cpu"


def test_off_means_no_gpu_environment(checkout, monkeypatch):
    """The test suite sets QUANTABENCH_GPU_ENV_PYTHON=off (conftest): no test starts a helper on a real GPU."""
    root, cpu = checkout
    monkeypatch.setenv(gpu_env.PYTHON_ENV, "off")
    assert gpu_env.find(root, prefix=cpu, platform="linux") is None
    monkeypatch.setenv(gpu_env.PYTHON_ENV, "")
    assert gpu_env.find(root, prefix=cpu, platform="linux") is not None


def test_split_describe_and_the_methods_that_go_there(monkeypatch):
    assert gpu_env.split("gpuenv:cuda:0") == ("cpu", "cuda:0") and gpu_env.split("cuda:0") == ("cuda:0", "")
    assert gpu_env.split("gpuenv:") == ("cpu", "cuda:0") and gpu_env.split("") == ("cpu", "")
    assert gpu_env.is_helper("gpuenv:cuda:0") and not gpu_env.is_helper("cpu")
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: ENV)
    assert gpu_env.describe("gpuenv:cuda:0") == "cpu here, ML refinements on cuda:0 in the GPU environment (.venv-rocm)"
    assert gpu_env.describe("cpu") == "cpu"
    assert gpu_env.wants_helper("aimnet2", cfg())
    assert not gpu_env.wants_helper("mmff", cfg()) and not gpu_env.wants_helper("tblite-gfn2", cfg())
    from quantabench.chem.torch_compat import DXTB_GPU_ENV

    monkeypatch.delenv(DXTB_GPU_ENV, raising=False)
    assert not gpu_env.wants_helper("gfn2-xtb", cfg())                # dxtb: faster on the CPU on such cards
    assert gpu_env.wants_helper("gfn2-xtb", cfg(dxtb_gpu="on"))
    assert not gpu_env.wants_helper("no-such-engine", cfg())


def test_md_on_gpu(monkeypatch):
    psutil = pytest.importorskip("psutil")
    procs = [SimpleNamespace(info={"pid": 7, "name": "python.exe", "cmdline": ["python", "-m", "quantabench.md.openmm_run",
                                                                                ".", "--part", "slab"]})]
    monkeypatch.setattr(psutil, "process_iter", lambda attrs=None: iter(procs))
    monkeypatch.setattr(gpu_env, "_md_seen", (0.0, ""))
    assert gpu_env.md_on_gpu(now=1000.0) == "OpenMM (pid 7)"
    procs[:] = [SimpleNamespace(info={"pid": 9, "name": "lmp.exe", "cmdline": ["lmp", "-sf", "gpu", "-in", "in.run"]})]
    assert gpu_env.md_on_gpu(now=1010.0) == "OpenMM (pid 7)"                       # kept for MD_CHECK_S
    assert gpu_env.md_on_gpu(now=1100.0) == "LAMMPS (pid 9)"
    procs[:] = [SimpleNamespace(info={"pid": 3, "name": "lmp.exe", "cmdline": ["lmp", "-in", "in.run"]})]
    assert gpu_env.md_on_gpu(now=1200.0) == ""                                    # LAMMPS on the CPU


def test_the_ml_line_says_the_gpu_environment_runs_them():
    from quantabench import resources

    rep = resources.HardwareReport(os="Windows 11", python="3.12.10", cpu_name="Ryzen", physical_cores=12,
                                   logical_cores=24, ram_gb=64.0, wsl=False, torch_version="2.15.0+cpu",
                                   torch_backend="cpu")
    envs = [gpu_use.TorchEnv(".venv", "QuantaBench", "2.15.0+cpu", "cpu", current=True),
            gpu_use.TorchEnv(".venv-rocm", "QuantaBench (AMD GPU)", "2.9.1+rocm7.2.1", "rocm")]
    radeon = "AMD Radeon RX 9060 XT"
    ml = gpu_use.ml_use_report(rep, envs, adapter=radeon, gpu_env="auto")
    assert ml.state == "gpu" and ml.api == "ROCm" and ml.gpu == radeon
    assert ml.text == (f"{radeon} through the GPU environment (.venv-rocm, PyTorch 2.9.1+rocm7.2.1): ML refinements "
                       "run there in a helper process; PyTorch 2.15.0+cpu (a CPU build) in this environment for the "
                       "rest")
    assert "ENV-1" in ml.tip
    assert gpu_use.ml_use_report(rep, envs, adapter=radeon, gpu_env="off").state == "cpu"            # as before
    assert gpu_use.ml_use_report(rep, envs, adapter=radeon, gpu_env="auto", gpu_setting="off").state == "cpu"
    assert gpu_use.ml_use_report(rep, envs[:1], adapter=radeon, gpu_env="auto").state == "cpu"
    assert gpu_use.status_text([ml], radeon) == f"{radeon} for ML potentials"
    # the job dialog's "On (require it)": allowed when the GPU environment will run it
    assert gpu_use.require_gpu_problem(rep, envs, adapter=radeon, gpu_env="auto") == ""
    assert gpu_use.require_gpu_problem(rep, envs, adapter=radeon, gpu_env="off").startswith('GPU "On (require it)"')


def test_a_benchmark_records_the_environment_that_measured_it(monkeypatch, tmp_path):
    """Brandon (2026-12-02, #94 question 26): benchmarks[key]["env"] names the Python environment that measured
    it: the GPU environment for a "gpuenv:" device, else this interpreter's."""
    import sys
    from pathlib import Path

    from quantabench.dist import profile

    assert profile.measured_in("cpu") == Path(sys.prefix).name
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: gpu_env.GpuEnv("rocm", "rocm", str(tmp_path / "python.exe")))
    assert profile.measured_in("gpuenv:cuda:0") == "rocm"
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: None)
    assert profile.measured_in("gpuenv:cuda:0") == "the GPU environment"
