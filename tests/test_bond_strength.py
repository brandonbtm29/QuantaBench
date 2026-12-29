"""Bond strengths (chem.bond_strength, cli_bonds, gui.bond_dialog; BDE-1): which bonds, which fragments and charges, the
arithmetic, the list, the drawing and the dialog. The real engines run only where they are installed."""

import csv
import json

import pytest
from conftest import HAS_DISPLAY

from quantabench.chem import bond_strength as B

FTOH = "OCCC(F)(F)C(F)(F)F"
PFPRA = "O=C([O-])C(F)(F)C(F)(F)F"


def _labels(smiles, **kw):
    return {b.label: b for b in B.bonds(B.molecule(smiles), **kw)}


# ============================================================================================ the bonds
def test_which_bonds():
    b = _labels(FTOH)
    assert list(b) == ["O1-C2", "C2-C3", "C3-C4", "C4-F5", "C4-C7", "C7-F8", "O1-H", "C2-H", "C3-H"]
    assert [b[x].count for x in ("C4-F5", "C7-F8", "C2-H")] == [2, 3, 2]
    assert b["C3-C4"].fragments == ("[CH2]CO", "F[C](F)C(F)(F)F") and b["C7-F8"].fragments[1] == "[F]"
    assert {b[x].kind for x in ("C4-F5", "O1-C2", "O1-H")} == {"C-F", "C-O", "H-O"}
    assert list(_labels(FTOH, only=["f-c"])) == ["C4-F5", "C7-F8"] and list(_labels(FTOH, only=["C4-C3"])) == ["C3-C4"]
    assert "O1-H" not in _labels(FTOH, hydrogens=False)
    assert list(_labels("CC=CC", hydrogens=False)) == ["C1-C2"]                    # single bonds only, alike by symmetry
    assert list(_labels("C1CCCCC1C", hydrogens=False)) == ["C6-C7"]                # none of the ring's
    assert len(_labels("C")) == 1 and _labels("C")["C1-H"].count == 4
    with pytest.raises(B.BondStrengthError, match="no such bond: N-N"):
        _labels(FTOH, only=["N-N"])
    with pytest.raises(B.BondStrengthError, match="no single bond outside a ring"):
        _labels("C1CC1", hydrogens=False)


def test_what_is_refused():
    for bad, why in (("C(", "cannot read"), ("CC.O", "one molecule at a time"), ("[CH3]", "a radical already"),
                     ("C[N+](C)(C)C", "neutral molecules and singly charged anions"), ("[O-]C(=O)C(=O)[O-]", "singly charged")):
        with pytest.raises(B.BondStrengthError, match=why):
            B.molecule(bad)


def test_split_covers_the_molecule():
    m = B.molecule(FTOH)
    for b in B.bonds(m):
        left, right = B.split(m, b.i, b.j)
        assert b.i in left and b.j in right and sorted(left + right) == list(range(m.GetNumAtoms()))


# ============================================================================================ the arithmetic
@pytest.fixture
def fake(monkeypatch):
    """Every heavy atom -1 eV and every F -3 (as an energy), a molecule 5 eV lower still, an odd electron 0.5 up, an anion 1 eV down for
    every F it has; 0.1 eV of enthalpy per atom. Nothing is optimized."""
    seen = []

    def relax(sp, engine, should_stop=None):
        sp.correction_ev = 0.1 * len(sp.numbers)
        return 0.0

    def energy(sp, level, folder, threads, should_stop=None):
        seen.append((tuple(sorted(sp.numbers)), sp.charge, sp.multiplicity, level))
        e = sum(-3.0 if z == 9 else -1.0 if z > 1 else 0.0 for z in sp.numbers) + (0.5 if sp.multiplicity == 2 else 0.0)
        return e - (5.0 if len(seen) == 1 else 0.0) - (sp.numbers.count(9) if sp.charge < 0 else 0)

    monkeypatch.setattr(B, "geometry_engine", lambda: "fake")
    monkeypatch.setattr(B, "_level_available", lambda level: (True, ""))
    monkeypatch.setattr(B, "_relax", relax)
    monkeypatch.setattr(B, "_energy", energy)
    return seen


def test_compute(fake):
    ticks = []
    r = B.compute("CC(F)(F)F", "GXTB", name="HFC-143a", progress=lambda i, n, what: ticks.append((i, n, what)))
    assert r.level == B.GXTB and r.formula == "C2H3F3" and {s.bond.label for s in r.strengths} == {"C1-C2", "C2-F3", "C1-H"}
    for s in r.strengths:                                      # 5 eV and two odd electrons; the enthalpies cancel
        assert s.bde_kcal == pytest.approx(6.0 * B.KCAL_PER_EV) and s.electronic_kcal == pytest.approx(s.bde_kcal)
        assert s.charges == (0, 0) and s.bde_kj == pytest.approx(4.184 * s.bde_kcal)
    assert len(fake) == 1 + 6 and ticks[-1][:2] == (7, 7)      # CH3, CF3, CH3CF2, F, CH2CF3, H: each once
    assert all(m == 2 for _z, _q, m, _l in fake[1:])
    d = json.loads(B.to_json([r]))[0]
    assert d["bonds"][0]["bde_kJ_mol"] == pytest.approx(r.strengths[0].bde_kj) and d["temperature_K"] == 298.15
    assert "less than the method can tell apart" in "\n".join(B.report(r))


def test_an_anion_puts_its_charge_where_it_costs_least(fake):
    r = B.compute(PFPRA, "gxtb", only=["C-C"])
    by = {s.bond.label: s for s in r.strengths}
    assert by["C2-C4"].charges == (0, -1) and by["C2-C4"].products == ("O=[C][O-]", "F[C](F)C(F)(F)F")
    odd = {(z, q): m for z, q, m, _l in fake[1:]}
    assert odd[(6, 8, 8), 0] == 1 and odd[(6, 8, 8), -1] == 2                       # CO2 is closed shell, CO2.- is not
    assert odd[(6, 6, 9, 9, 9, 9, 9), -1] == 1 and odd[(6, 6, 9, 9, 9, 9, 9), 0] == 2
    assert "O=[C][O-] + F[C](F)C(F)(F)F (-)" in "\n".join(B.report(r))


def test_a_bare_halogen_atom_has_its_spin_orbit_energy():
    def h(z, q=0):
        sp = B._Species([z], [[0.0, 0.0, 0.0]], q, 2 if (z - q) % 2 else 1)
        B._relax(sp, "none")
        return sp.correction_ev * B.KCAL_PER_EV

    rt = 2.5 * 0.0019872043 * 298.15
    assert h(1) == pytest.approx(rt, abs=1e-3)
    assert [round(rt - h(z), 2) for z in (9, 17, 35, 53)] == [0.39, 0.84, 3.51, 7.25]
    assert h(9, -1) == pytest.approx(rt, abs=1e-3)                                  # fluoride: closed shell


def test_levels(monkeypatch):
    from quantabench.chem import eng_gxtb, qm

    assert B.choose_level("G-xTB") == B.GXTB and B.choose_level("M06-2X/def2-TZVP") == "m06-2x/def2-tzvp"
    monkeypatch.setattr(qm, "available", lambda *_a, **_k: (False, "Psi4 not found"))
    monkeypatch.setattr(eng_gxtb, "available", lambda *_a, **_k: (True, ""))
    assert B.choose_level("") == B.GXTB
    monkeypatch.setattr(qm, "available", lambda *_a, **_k: (True, ""))
    assert B.choose_level("") == B.DEFAULT_LEVEL
    monkeypatch.setattr(B, "geometry_engine", lambda: "")
    assert not B.available("gxtb")[0] and "tblite" in B.available("gxtb")[1]


def test_picture(fake):
    svg = B.picture(B.compute(FTOH, "gxtb"))
    assert svg.startswith("<?xml") and "</svg>" in svg and "CLASS" not in svg
    assert B.picture(B.compute("C", "gxtb")) and B.picture(B.compute(FTOH, "gxtb", only=["C2-C3"]), dark=True) != svg


@pytest.mark.skipif(B.geometry_engine() != "tblite-gfn2", reason="needs tblite")
def test_the_geometry_step_with_tblite(monkeypatch):
    """The real GFN2-xTB step for methane; the energies are GFN2-xTB's too, which are no good for bonds but come at once."""
    from ase import Atoms

    from quantabench.chem import engines

    def energy(sp, level, folder, threads, should_stop=None):
        a = Atoms(sp.numbers, sp.positions)
        a.calc = engines.make_calculator("tblite-gfn2", sp.numbers, charge=sp.charge, multiplicity=sp.multiplicity)
        return float(a.get_potential_energy())

    monkeypatch.setattr(B, "_energy", energy)
    monkeypatch.setattr(B, "_level_available", lambda level: (True, ""))
    s = B.compute("C", "gxtb").strengths[0]
    assert 5.5 < s.electronic_kcal - s.bde_kcal < 8.5                              # the zero point of a C-H bond, less 3/2 RT
    assert not s.notes


# ============================================================================================ the command line
def _cli(*args):
    from quantabench.cli import main

    return main(["bond-strengths", "-q", *args])


def test_cli(fake, monkeypatch, capsys, tmp_path):
    svg, out = tmp_path / "b.svg", tmp_path / "b.csv"
    assert _cli("ethane=CC", "--level", "gxtb", "--image", str(svg), "--out", str(out)) == 0
    text = capsys.readouterr().out
    assert text.startswith("ethane (C2H6): bond enthalpies at 298 K") and "g-xTB" in text and svg.is_file()
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert [r["bond"] for r in rows] == ["C1-C2", "C1-H"] or [r["bond"] for r in rows] == ["C1-H", "C1-C2"]
    assert _cli("CC", "--level", "gxtb", "--bond", "C-C", "--json") == 0
    assert [b["kind"] for b in json.loads(capsys.readouterr().out)[0]["bonds"]] == ["C-C"]
    assert _cli() == 2 and _cli("CC", "--list", "x.csv") == 2 and _cli("--list", "x.csv") == 2
    assert _cli("CC", "CCC", "--image", "x.svg") == 2 and _cli("CC.C", "--level", "gxtb") == 2
    monkeypatch.setattr(B, "_level_available", lambda level: (False, "Psi4 not found"))
    capsys.readouterr()
    assert _cli("CC", "--level", "m06-2x/def2-tzvp") == 2 and "Psi4 not found" in capsys.readouterr().err


def test_cli_list_goes_on_where_it_stopped(fake, capsys, tmp_path):
    src, out = tmp_path / "in.csv", tmp_path / "out.csv"
    src.write_text("id,name,smiles\na,ethane,CC\nb,salt,[Na+].[Cl-]\nc,propane,CCC\n")
    args = ("--list", str(src), "--out", str(out), "--level", "gxtb", "--no-hydrogens")
    assert _cli(*args) == 0 and "Wrote 2 molecules" in capsys.readouterr().out
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert [r["id"] for r in rows] == ["a", "b", "c"] and "one molecule at a time" in rows[1]["error"] and rows[2]["count"] == "2"
    n = len(fake)
    assert _cli(*args) == 0 and len(fake) == n                                      # nothing left to do
    assert _cli(*args[:-3], "--level", "m06-2x/def2-tzvp") == 2 and "another level" in capsys.readouterr().err


# ============================================================================================ the dialog
@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_dialog(fake):
    pytest.importorskip("PySide6")
    import time

    from PySide6.QtWidgets import QApplication

    from quantabench.gui.bond_dialog import BondDialog

    app = QApplication.instance() or QApplication([])
    dlg = BondDialog()
    dlg.smiles.setText(PFPRA)
    dlg.level.setCurrentIndex(dlg.level.findData("gxtb"))
    dlg.hydrogens.setChecked(False)
    assert dlg.go.isEnabled() and not dlg.save_btn.isEnabled()
    dlg.compute()
    assert dlg.go.text() == "Stop"
    end = time.time() + 20
    while dlg._stop is not None and time.time() < end:
        app.processEvents()
        time.sleep(0.01)
    assert dlg.result_ is not None and dlg.go.text() == "Compute" and dlg.save_btn.isEnabled()
    assert dlg.table.rowCount() == len(dlg.result_.strengths) == 5 and dlg.drawing.renderer().isValid()
    text = dlg.table_text().splitlines()
    assert text[0].split("\t")[0] == "Bond" and any("(−)" in x for x in text[1:])
    from PySide6.QtWidgets import QWidget

    from quantabench.gui.bond_dialog import show_for

    win = QWidget()
    win._bond_dialog = dlg
    show_for(win, PFPRA)
    assert dlg.result_ is not None                                       # the same molecule again keeps its numbers
    show_for(win, "CCO")
    assert dlg.result_ is None and dlg.table.rowCount() == 0 and not dlg.copy_btn.isEnabled()
    dlg.smiles.setText("C(")
    dlg.compute()
    end = time.time() + 20
    while dlg._stop is not None and time.time() < end:
        app.processEvents()
        time.sleep(0.01)
    assert "cannot read" in dlg.status.text()
    dlg.close()
    dlg.deleteLater()
    app.processEvents()


def test_the_benchmark_names_real_bonds():
    """scripts/benchmark_bonds.py: every bond exists and breaks into the fragments its reference is made of."""
    import importlib.util
    from pathlib import Path

    path = Path(__file__).parents[1] / "scripts" / "benchmark_bonds.py"
    spec = importlib.util.spec_from_file_location("benchmark_bonds", path)
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    from rdkit import Chem

    def key(s):
        return Chem.MolToSmiles(Chem.MolFromSmiles(s))

    for smiles, bond, a, b in bench.BONDS:
        got = _labels(smiles, only=[bond])[bond]
        assert sorted(map(key, got.fragments)) == sorted((key(a), key(b))), smiles
    assert bench.reference("CC", "[CH3]", "[CH3]") == pytest.approx(90.1, abs=0.05)
