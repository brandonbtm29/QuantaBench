"""md.liquid_structure (MD-STRUCT-1) on made-up frames whose structure is known, and its command and window."""

import json
import math

import numpy as np
import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench.md import dcd, forcefield
from quantabench.md import liquid_structure as L

BOX = np.array([40.0, 40.0, 160.0])
HALF = 30.0


def turn(rng):
    q = rng.normal(size=4)
    w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def conformer(tm, degrees):
    """The molecule of ``tm`` with its one backbone torsion at ``degrees``."""
    from rdkit.Chem import rdMolTransforms as T

    mol = forcefield.prepare_molecule(tm.smiles, seed=1)
    c = mol.GetConformer()
    T.SetDihedralDeg(c, 0, 1, 2, 3, float(degrees))
    return np.array(c.GetPositions())


@pytest.fixture(scope="module")
def butane():
    return forcefield.type_molecule("CCCC", "butane", "oplsaa")


def write(folder, tm, frames, n_mol, **config):
    folder.mkdir(parents=True, exist_ok=True)
    cfg = {"temperature": 298.15, "timestep": 1.0, "settle_ns": 0.0, **config}
    (folder / "liquid_setup.json").write_text(json.dumps({"molecule": tm.to_dict(), "n_molecules": n_mol, "config": cfg}))
    w = dcd.DCDWriter(folder / "slab.dcd", n_mol * len(tm.elements), 1000, 0.001)
    for i, x in enumerate(frames):
        w.write(1000 * (i + 1), x.reshape(-1, 3), BOX)
    return folder


def gas_slab(tm, n_mol, n_frames, bent, seed=3):
    """Molecules at random places and angles between ±HALF, the first ``bent`` of them gauche."""
    rng = np.random.default_rng(seed)
    shapes = [conformer(tm, 60.0), conformer(tm, 180.0)]
    shapes = [s - s.mean(0) for s in shapes]
    for _f in range(n_frames):
        at = rng.uniform([0, 0, -HALF], [BOX[0], BOX[1], HALF], (n_mol, 3)) + [0, 0, 100.0]      # the slab need not be in the middle
        yield np.array([shapes[0 if i < bent else 1] @ turn(rng).T + at[i] for i in range(n_mol)])


@pytest.fixture(scope="module")
def gas(tmp_path_factory, butane):
    return write(tmp_path_factory.mktemp("gas") / "butane", butane, gas_slab(butane, 400, 12, 120), 400)


def test_molecules_at_random_have_no_structure(gas):
    r = L.analyze(gas, r_max=8.0)
    c = r["curves"]
    at = np.array(c["r_A"])
    for name, g in c["g"].items():
        g = np.array(g)
        n = 4 * math.pi * at**2 * g
        assert n[(at > 1.0)].sum() / (4 * math.pi * at**2)[at > 1.0].sum() == pytest.approx(1.0, abs=0.06), name
        assert g[at > 4.0].std() < 0.35 and g.min() >= 0.0, name                                 # an atom does not count itself or its own molecule
    want = 400 * 58.12 * L.AMU_A3 / (2 * HALF * 1600.0)
    assert r["density_g_cm3"][0] == pytest.approx(want, rel=0.1)
    assert r["shape"]["gauche"][0] == pytest.approx(0.30, abs=0.03) and r["shape"]["all_trans"][0] == pytest.approx(0.70, abs=0.03)
    (t,) = r["torsions"]
    assert t["torsion"] == "C1-C2-C3-C4" and t["trans_at_deg"] == pytest.approx(180, abs=5) and t["gauche_at_deg"] == pytest.approx(60, abs=5)
    assert abs(r["surface"]["p2_inside"][0]) < 0.06
    seen = {g["group"]: g for g in r["surface"]["groups"]}
    assert set(seen) == {"CH3", "CH2"} and seen["CH3"]["enrichment"] == pytest.approx(1.0, abs=0.12)
    assert sum(g["share"] for g in seen.values()) == pytest.approx(1.0)


def test_touching_counts_molecules_once():
    side, n = 4.0, 5
    at = np.array([(i, j, k) for i in range(n) for j in range(n) for k in range(n)], float) * side
    x = np.stack([at, at + [0.1, 0, 0]], axis=1)                                                 # two atoms per molecule: one contact all the same
    box = np.array([n * side, n * side, 200.0])
    inner = (at[:, 2] > 3.0) & (at[:, 2] < 13.0)
    assert L._touching(x, np.array([1.75, 1.75]), box, inner) == pytest.approx(6.0)
    assert L._touching(x, np.array([1.2, 1.2]), box, inner) == 0.0


def test_the_vapour_sees_what_lies_on_top():
    box = np.array([20.0, 20.0, 100.0])
    at = np.array([(i, j) for i in range(0, 20, 2) for j in range(0, 20, 2)], float)
    x = np.r_[at, at]
    z = np.r_[np.zeros(len(at)), np.full(len(at), 2.0)]
    kind = np.r_[np.zeros(len(at), int), np.ones(len(at), int)]
    assert L._seen(x, z, np.full(len(x), 1.7), kind, box, 2).tolist() == [0.0, 1.0]
    half = at[:, 0] < 10.0                                                                       # the cover lies over one half only
    keep = np.r_[np.ones(len(at), bool), half]
    assert L._seen(x[keep], z[keep], np.full(keep.sum(), 1.7), kind[keep], box, 2)[1] == pytest.approx(0.55, abs=0.08)


def test_the_first_shell_of_a_known_curve():
    r = np.arange(0.05, 15.0, 0.1)
    g = np.where(r < 4.0, 0.0, 1.0 + 1.5 * np.exp(-((r - 5.0) / 0.5) ** 2) - 0.4 * np.exp(-((r - 7.0) / 0.6) ** 2))
    s = L.first_shell(r, g, 0.01)
    assert s["peak_A"] == pytest.approx(5.0, abs=0.15) and s["minimum_A"] == pytest.approx(7.0, abs=0.2)
    assert s["neighbours"] == pytest.approx(0.01 * (4 * math.pi * r**2 * g * 0.1)[r < 7.0].sum(), rel=0.08)
    assert L.first_shell(r, np.where(r < 4.0, 0.0, 0.9), 0.01) is None


@pytest.mark.parametrize(("smiles", "want"), [("CCCCO", ["CH3", "CH2", "CH2", "CH2", "OH"]), ("CCCCF", ["CH3", "CH2", "CH2", "CH2F"])])
def test_groups_are_named(smiles, want):
    tm = forcefield.type_molecule(smiles, "x")
    assert set(L.groups(tm)) == set(want)


def test_a_folder_without_frames_says_so(tmp_path, butane):
    folder = write(tmp_path / "x", butane, [], 4)
    with pytest.raises(L.StructureError, match="no frames"):
        L.analyze(folder)
    with pytest.raises(L.StructureError, match="not a liquid slab"):
        L.analyze(tmp_path)


def test_the_settling_time_is_left_out_and_the_result_is_saved(tmp_path, butane):
    folder = write(tmp_path / "x", butane, gas_slab(butane, 200, 6, 20), 200, settle_ns=0.0035)
    r = L.analyze(folder)
    assert r["frames"] == 3 and r["from_ns"] == pytest.approx(0.004)
    assert L.has_frames(folder) and L.saved(folder) is None
    names = {p.name for p in L.write_report(folder, r)}
    assert names == {"liquid_structure.md", "liquid_structure.json", "liquid_structure_rdf.csv", "liquid_structure_torsions.csv", "liquid_structure_profile.csv"}
    assert L.saved(folder)["torsions"] == r["torsions"]
    assert (folder / "liquid_structure_rdf.csv").read_text().splitlines()[0] == "r_A,centre,C-C"


def test_the_command(tmp_path, butane, capsys):
    from quantabench.cli import main

    folders = [str(write(tmp_path / f"r{i}", butane, gas_slab(butane, 150, 5, 30 * i, seed=i), 150)) for i in (1, 2)]
    assert main(["md", "structure", folders[0], "-q"]) == 0
    out = capsys.readouterr().out
    assert "# Structure of butane at 298.15 K" in out and "| CH3 |" in out
    assert main(["md", "structure", *folders, str(tmp_path / "none"), "-q", "--frames", "5"]) == 1
    got = capsys.readouterr()
    assert got.out.count("| butane |") == 2 and "not a liquid slab" in got.err


@needs_display
def test_the_window(gas):
    from quantabench.gui.liquid_structure_dialog import LiquidStructureDialog

    app = _app()
    d = LiquidStructureDialog()
    try:
        d.frames.setValue(5)
        d.open_folder(gas)
        assert d.running and d.go_btn.text() == "Stop"
        assert _wait(app, lambda: not d.running)
        assert "butane at 298.15 K" in d.title.text() and "gauche" in d.report.toPlainText()
        assert len(d.plots["torsions"].getPlotItem().listDataItems()) == 1 and d.copy_btn.isEnabled()
        d.result = None
        d.open_folder(gas)                                                                       # now from its file
        assert not d.running and d.result["name"] == "butane"
        d.folder = gas / "nothing"
        assert d.run() and _wait(app, lambda: not d.running)
        assert "not a liquid slab" in d.title.text()
    finally:
        d.close()
