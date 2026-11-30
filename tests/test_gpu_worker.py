"""ENV-1: the GPU environment's helper process (``chem.gpu_worker``) and the pipeline's use of it. The helper here runs
with this test's own interpreter and device "cpu" (a stand-in for the GPU environment): the protocol, the pickles
both ways, the fallbacks; with PyTorch and AIMNet2 installed, a refinement there equals the in-process one."""

import io
import sys

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from quantabench import gpu_env
from quantabench.chem import gpu_worker, pipeline
from quantabench.chem.conformers import ConformerSet
from quantabench.chem.inputs import from_smiles

HERE = gpu_env.GpuEnv("test-env", "test", sys.executable)


@pytest.fixture(autouse=True)
def _no_helpers_left():
    yield
    gpu_worker.close_all()
    assert gpu_worker.running() == []


def _ethanol(n=3):
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    params = AllChem.ETKDGv3()
    params.randomSeed = 11
    params.pruneRmsThresh = -1
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params))
    AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=200)
    cs = ConformerSet(mol=mol, conf_ids=ids, energies_kcal=[0.0, 0.1, 0.2][:n], forcefield="MMFF94s", n_embedded=n)
    return cs


def _copy(cs):
    return ConformerSet(Chem.Mol(cs.mol), list(cs.conf_ids), list(cs.energies_kcal), cs.forcefield, cs.n_embedded)


def test_frames_round_trip():
    buf = io.BytesIO()
    gpu_worker.write_frame(buf, {"op": "ping", "x": np.arange(3)})
    gpu_worker.write_frame(buf, [1, 2])
    buf.seek(0)
    first = gpu_worker.read_frame(buf)
    assert first["op"] == "ping" and list(first["x"]) == [0, 1, 2]
    assert gpu_worker.read_frame(buf) == [1, 2] and gpu_worker.read_frame(buf) is None
    half = io.BytesIO(gpu_worker.HEADER.pack(10) + b"abc")                       # cut short: the end
    assert gpu_worker.read_frame(half) is None


def test_a_helper_starts_answers_and_ends():
    h = gpu_worker.helper(HERE, "cpu")
    assert gpu_worker.helper(HERE, "cpu") is h                                    # one per environment and device
    assert h.ping()["ok"]
    assert h.hello["device"] == "cpu" and h.hello["python"] == f"{sys.version_info[0]}.{sys.version_info[1]}"
    pid = h.proc.pid                     # on Windows a venv's python.exe starts the real interpreter as its child
    assert gpu_worker.running() == [pid]
    assert h.ping()["pid"] == h.hello["pid"]                                      # kept alive between requests
    assert h.proc.pid == pid
    gpu_worker.close_all()
    assert gpu_worker.running() == []


def test_a_refinement_in_the_helper_crosses_both_ways():
    """MMFF (no PyTorch needed): the result, the conformer set and the settings go there, the conformers, positions,
    notes and device come back."""
    cs = _ethanol()
    res = pipeline.MoleculeResult(input=from_smiles("CCO", id="eth"), method="mmff", notes=["before"])
    cfg = pipeline.BuildConfig(method="mmff", refine_top=3, write_files=False, xtb_properties=False)
    lines = []
    refined = gpu_worker.helper(HERE, "cpu").refine(res, cs, cfg, lambda: False, lines.append)
    assert [c.conf_id for c in refined] == cs.conf_ids and refined[0].energy_ev == pytest.approx(0.0)
    assert res.device == "cpu" and res.notes == ["before"]
    here = pipeline._refine(pipeline.MoleculeResult(input=res.input, method="mmff"), _copy(cs), cfg, "cpu",
                            lambda: False, lambda s: None)
    assert [(c.conf_id, c.energy_ev) for c in here] == [(c.conf_id, c.energy_ev) for c in refined]


def test_unavailable_and_busy_fall_back_to_the_cpu(monkeypatch, tmp_path):
    cs = _ethanol(2)
    cfg = pipeline.BuildConfig(method="mmff", refine_top=2, write_files=False)
    res = pipeline.MoleculeResult(input=from_smiles("CCO", id="eth"), method="mmff")
    missing = gpu_env.GpuEnv("gone", "gone", str(tmp_path / "no-python.exe"))
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: missing)
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    assert pipeline._refine_in_gpu_env(res, cs, cfg, "cuda:0", 1, lambda: False, lambda s: None) is None
    assert "the GPU environment could not be used (gone's Python could not be started" in res.notes[-1]
    with pytest.raises(RuntimeError, match='GPU "On'):
        pipeline._refine_in_gpu_env(res, cs, pipeline.BuildConfig(method="mmff", gpu="on"), "cuda:0", 1,
                                    lambda: False, lambda s: None)
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    assert gpu_worker.helper(HERE, "cpu").ping()["ok"] and len(gpu_worker.running()) == 1   # left from a molecule
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "OpenMM (pid 7)")
    assert pipeline._refine_in_gpu_env(res, cs, cfg, "cpu", 1, lambda: False, lambda s: None) is None
    # an MD run on the GPU: the helper ends too, so its GPU memory goes back
    assert res.notes[-1].endswith("an MD run (OpenMM (pid 7)) is using the GPU") and gpu_worker.running() == []
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: None)
    assert pipeline._refine_in_gpu_env(res, cs, cfg, "cpu", 1, lambda: False, lambda s: None) is None


def test_a_cancel_stops_the_helper(monkeypatch):
    from quantabench.chem.optimize import Cancelled

    h = gpu_worker.helper(HERE, "cpu")
    h.ping()
    pid = h.proc.pid
    with pytest.raises(Cancelled):
        h._request({"op": "ping"}, should_stop=lambda: True)
    assert h.proc is None and pid not in gpu_worker.running()
    assert h.ping()["ok"] and h.proc.pid != pid                                   # started again on demand


def test_a_molecule_on_gpuenv_without_an_ml_method_stays_here(monkeypatch):
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    cfg = pipeline.BuildConfig(method="mmff", max_conformers=4, refine_top=2, write_files=False, xtb_properties=False)
    res = pipeline.run_molecule(from_smiles("CCO", id="eth"), cfg, "gpuenv:cpu", 1)
    assert res.status == "ok" and res.device == "cpu" and not any("GPU environment" in n for n in res.notes)
    assert gpu_worker.running() == []


def test_aimnet2_in_the_helper_equals_in_process(monkeypatch):
    pytest.importorskip("torch")
    from quantabench.chem import engines

    if not engines.available("aimnet2")[0]:
        pytest.skip("AIMNet2 is not installed")
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    cfg = pipeline.BuildConfig(method="aimnet2", max_conformers=4, refine_top=2, write_files=False,
                               xtb_properties=False, gpu="auto", batched="off")
    inp = from_smiles("CCO", id="eth")
    there = pipeline.run_molecule(inp, cfg, "gpuenv:cpu", 1)
    here = pipeline.run_molecule(inp, cfg, "cpu", 1)
    assert there.status == here.status == "ok"
    assert any("in the GPU environment test-env" in n for n in there.notes) and there.device == "cpu"
    assert [c.energy_ev for c in there.conformers] == pytest.approx([c.energy_ev for c in here.conformers], abs=1e-6)
