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
    # rank_method refine: with AIMNet2 installed, "auto" would rank the gas phase with it, in the helper (PR 2b, below)
    cfg = pipeline.BuildConfig(method="mmff", max_conformers=4, refine_top=2, write_files=False, xtb_properties=False,
                               rank_method="refine")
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



# ------------------------------------------------------------------- PR 2b: the rank step and the frequencies there
def _atoms_and_mol():
    from quantabench.chem import export

    cs = _ethanol(1)
    return export.mol_to_atoms(cs.mol, cs.conf_ids[0]), cs.mol


FREQ_OPTIONS = {"temperature": 298.15, "symmetry_number": 0, "hessian": "auto", "qrrho": True,
                "preoptimize_fmax": 0.01, "imag_retries": 0}


def test_frequencies_in_the_helper_equal_here():
    """ENV-1 PR 2b: the vibrational analysis crosses to the helper and back (MMFF: no PyTorch needed)."""
    from quantabench.chem import vibrations

    atoms, mol = _atoms_and_mol()
    options = {**FREQ_OPTIONS, "mol": mol}
    lines = []
    there = gpu_worker.helper(HERE, "cpu").frequencies(atoms, "mmff", 0, 1, options, pipeline.BuildConfig(method="mmff"),
                                                       lambda: False, lines.append)
    here = vibrations.analyze(atoms, "mmff", 0, 1, device="cpu", **options)
    assert there.n_modes == here.n_modes > 0
    assert there.frequencies_cm1 == pytest.approx(here.frequencies_cm1, abs=1e-6)
    assert there.thermo.zpe_kcal == pytest.approx(here.thermo.zpe_kcal, abs=1e-9)


def test_single_points_in_the_helper_and_their_errors():
    """The rank step's request: an engine the helper cannot make is an error for the caller (which then runs the
    single points here), and the helper stays up for the next molecule."""
    h = gpu_worker.helper(HERE, "cpu")
    with pytest.raises(RuntimeError, match="KeyError"):
        h.energies("no-such-engine", [8, 1, 1], 0, 1, [np.zeros((3, 3))], None, lambda: False, lambda s: None)
    assert h.ping()["ok"] and gpu_worker.running() == [h.proc.pid]


def test_rank_compute_takes_the_helper_s_single_points():
    """``rank.compute``'s ``remote_energies``: the helper's energies in conformer order, a failed one noted and left out,
    the helper's AIMNet2 package in the engine record; no calculator is made here."""
    from types import SimpleNamespace

    from quantabench.chem import rank

    cs = _ethanol(3)
    pool = [SimpleNamespace(conf_id=c, energy_ev=0.0) for c in cs.conf_ids]
    seen = []

    def remote(positions):
        seen.append([p.shape for p in positions])
        return {"energies": [-1.0, None, -1.5], "errors": {1: "ValueError: boom"}, "device": "cuda:0",
                "version": "aimnet 9.9"}

    out = rank.compute("aimnet2", cs.mol, pool, refine_method="mmff", remote_energies=remote)
    a, b, c = cs.conf_ids
    assert seen == [[(9, 3)] * 3] and out.energies_ev == {a: -1.0, b: None, c: -1.5}
    assert out.engines["aimnet2"] == "aimnet 9.9" and "RemoteSinglePointError: ValueError: boom" in out.notes[-1]
    # the refinement's own AIMNet2 energies are the ranks: nothing is asked
    reused = rank.compute("aimnet2", cs.mol, pool, refine_method="aimnet2", remote_energies=remote)
    assert len(seen) == 1 and reused.reused_refinement


def test_the_steps_there_fall_back_to_the_cpu(monkeypatch, tmp_path):
    """``pipeline._in_gpu_env`` (the rank step's single points, the frequencies): no GPU environment, an MD run on the
    GPU (the helper ends too), a helper that cannot start, a step that fails there: None and a note, so the caller runs
    the step here."""
    atoms, mol = _atoms_and_mol()
    cfg = pipeline.BuildConfig(method="mmff")
    options = {**FREQ_OPTIONS, "mol": mol}
    res = pipeline.MoleculeResult(input=from_smiles("CCO", id="eth"), method="mmff")

    def there(r=res):
        return pipeline._frequencies_in_gpu_env(r, atoms, cfg, options, "cpu", 1, lambda: False, lambda s: None)

    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    vr = there()
    assert vr is not None and vr.n_modes > 0
    assert res.notes[-1] == "frequencies on cpu in the GPU environment test-env (ENV-1)"
    bad = pipeline.MoleculeResult(input=res.input, method="no-such-engine")
    assert there(bad) is None and bad.notes[-1].startswith("frequencies failed in the GPU environment (")
    assert bad.notes[-1].endswith("); on the CPU here instead") and len(gpu_worker.running()) == 1
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "OpenMM (pid 7)")
    assert there() is None and gpu_worker.running() == []
    assert res.notes[-1] == ("frequencies on the CPU here, not in the GPU environment (test-env): an MD run "
                             "(OpenMM (pid 7)) is using the GPU")
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: gpu_env.GpuEnv("gone", "gone", str(tmp_path / "no.exe")))
    assert there() is None and "the GPU environment could not be used (gone's Python could not be started" in \
        res.notes[-1]
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: None)
    n = len(res.notes)
    assert there() is None and len(res.notes) == n                               # no GPU environment: nothing to say


def test_require_it_fails_the_steps_there_when_the_gpu_environment_cannot_be_used(monkeypatch, tmp_path):
    """Brandon (2026-12-02, #99 question 28): with GPU "On (require it)" the rank step's single points and the
    frequencies raise GpuRequired, as the refinement does, when the GPU environment cannot be used; an MD run on
    the GPU still falls back."""
    atoms, mol = _atoms_and_mol()
    on = pipeline.BuildConfig(method="mmff", gpu="on")
    options = {**FREQ_OPTIONS, "mol": mol}
    res = pipeline.MoleculeResult(input=from_smiles("CCO", id="eth"), method="mmff")
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: gpu_env.GpuEnv("gone", "gone", str(tmp_path / "no.exe")))
    with pytest.raises(pipeline.GpuRequired, match='GPU "On \\(require it\\)": the GPU environment cannot be used for '
                                              'frequencies'):
        pipeline._frequencies_in_gpu_env(res, atoms, on, options, "cpu", 1, lambda: False, lambda s: None)
    energies = pipeline._rank_energies_in_gpu_env(res, [6, 6, 8], on, "cpu", 1, lambda: False, lambda s: None)
    with pytest.raises(pipeline.GpuRequired, match="rank: AIMNet2 single points"):
        energies([[[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.2, 1.2, 0.0]]])
    assert issubclass(pipeline.GpuRequired, RuntimeError)
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "OpenMM (pid 7)")       # MD on the GPU: CPU here
    assert pipeline._frequencies_in_gpu_env(res, atoms, on, options, "cpu", 1, lambda: False, lambda s: None) is None


def _aimnet2_or_skip():
    pytest.importorskip("torch")
    from quantabench.chem import engines

    if not engines.available("aimnet2")[0]:
        pytest.skip("AIMNet2 is not installed")


def test_the_rank_step_s_aimnet2_single_points_in_the_helper_equal_here(monkeypatch):
    """A run on "gpuenv:cpu" (this interpreter as the GPU environment) ranks MMFF conformers with AIMNet2 single points
    in the helper; the energies equal the in-process ones."""
    _aimnet2_or_skip()
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    cfg = pipeline.BuildConfig(method="mmff", rank_method="aimnet2", max_conformers=6, refine_top=4,
                               write_files=False, xtb_properties=False)
    inp = from_smiles("OCC(F)(F)F", id="tfe")
    there = pipeline.run_molecule(inp, cfg, "gpuenv:cpu", 1)
    here = pipeline.run_molecule(inp, cfg, "cpu", 1)
    assert there.status == here.status == "ok", (there.error, here.error)
    assert "rank: AIMNet2 single points on cpu in the GPU environment test-env (ENV-1)" in there.notes
    assert not any("GPU environment" in n for n in here.notes)
    assert there.rank["level"] == here.rank["level"] == "aimnet2"
    # another process: the same model to float noise (~1e-6 eV of ~1e4 eV)
    assert [c.rank_energy_ev for c in there.conformers] == pytest.approx([c.rank_energy_ev for c in here.conformers],
                                                                         abs=1e-4)


def test_aimnet2_frequencies_in_the_helper_equal_here(monkeypatch):
    """A run on "gpuenv:cpu" refines with AIMNet2 and analyzes the vibrations in the helper; both equal in-process."""
    _aimnet2_or_skip()
    monkeypatch.setattr(gpu_env, "find", lambda *a, **k: HERE)
    monkeypatch.setattr(gpu_env, "md_on_gpu", lambda *a, **k: "")
    cfg = pipeline.BuildConfig(method="aimnet2", rank_method="refine", max_conformers=3, refine_top=1,
                               write_files=False, xtb_properties=False, frequencies=True, batched="off")
    inp = from_smiles("CCO", id="eth")
    there = pipeline.run_molecule(inp, cfg, "gpuenv:cpu", 1)
    here = pipeline.run_molecule(inp, cfg, "cpu", 1)
    assert there.status == here.status == "ok", (there.error, here.error)
    assert "frequencies on cpu in the GPU environment test-env (ENV-1)" in there.notes
    # the tight re-optimization before the Hessian ends a hair apart in another process: ~0.01 cm-1
    assert there.vibrations["frequencies_cm1"] == pytest.approx(here.vibrations["frequencies_cm1"], abs=0.1)
    assert there.descriptors["vib_zpe_kcal"] == pytest.approx(here.descriptors["vib_zpe_kcal"], abs=1e-3)
