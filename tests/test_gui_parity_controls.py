"""PARITY-1: the controls that give the windows what the command line already had. Each test checks that the value typed in the window
reaches the function the command calls, with the option's own name, and that the option stays out of sight until More options is
opened. Pictures of each window go to the test's folder."""

import threading

import pytest
from test_gui_table import _app, _wait, needs_display


def _shot(widget, path) -> None:
    widget.resize(widget.sizeHint().expandedTo(widget.size()))
    widget.show()
    _wait(_app(), lambda: False, 0.2)
    widget.grab().save(str(path))
    assert path.is_file() and path.stat().st_size > 0


def _tabs(*widgets) -> bool:
    """Tab reaches ``widgets`` in this order."""
    chain, w = [], widgets[0]
    for _ in range(400):
        chain.append(w)
        w = w.nextInFocusChain()
        if w is widgets[0]:
            break
    places = [chain.index(x) for x in widgets]
    return places == sorted(places)


def _closed(section) -> bool:
    return section.title() == "More options" and not section.is_open()


@needs_display
def test_bond_strengths_only_these_bonds(monkeypatch, tmp_path):
    from quantabench.chem import bond_strength as B
    from quantabench.gui.bond_dialog import BondDialog

    asked = {}

    def compute(smiles, level="", **kw):
        asked.update(kw, smiles=smiles)
        raise B.BondStrengthError("stop here")

    monkeypatch.setattr(B, "compute", compute)
    monkeypatch.setattr(B, "available", lambda level="": (True, ""))
    app = _app()
    d = BondDialog()
    try:
        assert _closed(d.more) and d.only_bonds() == [] and _tabs(d.hydrogens, d.more.toggle, d.only, d.go)
        d.smiles.setText("OCC(F)(F)F")
        d.more.set_open(True)
        d.only.setText("C-F, C2-C3")
        _shot(d, tmp_path / "bond.png")
        d.compute()
        assert _wait(app, lambda: d._stop is None)
        assert asked["only"] == ["C-F", "C2-C3"] and asked["smiles"] == "OCC(F)(F)F"            # --bond C-F --bond C2-C3
        d.only.setText("")
        d.compute()
        assert _wait(app, lambda: d._stop is None) and asked["only"] == []
    finally:
        d.close()


def test_bond_strengths_only_is_the_command_lines():
    """What the window passes is what ``--bond`` passes: the same check refuses a bond that is not there."""
    from quantabench.chem import bond_strength as B

    mol = B.molecule("OCC(F)(F)F")
    assert {b.label.split("-")[1][0] for b in B.bonds(mol, True, ["C-F"])} == {"F"}
    with pytest.raises(B.BondStrengthError, match="no such bond"):
        B.bonds(mol, True, ["C-Cl"])


@needs_display
def test_binding_energy_poses_refined(monkeypatch, tmp_path):
    from quantabench.chem import binding as X
    from quantabench.gui.binding_dialog import BindingDialog

    asked = []

    def screen(hosts, guests, setup, **_kw):
        asked.append(setup)
        return iter(())

    monkeypatch.setattr(X, "screen", screen)
    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    app = _app()
    d = BindingDialog()
    try:
        assert _closed(d.more) and d.refine.value() == X.REFINE and _tabs(d.poses, d.more.toggle, d.refine, d.go)
        d.smiles.setText("[O-]C(=O)C(F)(F)F")
        d.more.set_open(True)
        d.refine.setValue(7)
        _shot(d, tmp_path / "binding.png")
        d.compute()
        assert _wait(app, lambda: d._stop is None)
        assert asked[-1].refine == 7 and asked[-1].poses == X.POSES                             # --refine 7
    finally:
        d.close()


@needs_display
def test_pka_acids_or_bases_only(monkeypatch, tmp_path):
    from quantabench.chem import pka as X
    from quantabench.gui import pka_dialog as D

    asked = {}

    def compute(smiles, **kw):
        asked.update(kw)
        raise X.PkaError("stop here")

    monkeypatch.setattr(X, "compute", compute)
    app = _app()
    d = D.PkaDialog()
    try:
        assert _closed(d.more) and d.only.currentData() == "" and _tabs(d.measured, d.go, d.more.toggle, d.only)
        d.smiles.setText("NCC(=O)O")
        d.more.set_open(True)
        d.only.setCurrentIndex(d.only.findData("acid"))
        _shot(d, tmp_path / "pka.png")
        d.compute()
        assert _wait(app, lambda: d._stop is None) and asked["only"] == "acid"                  # --acids
        d.only.setCurrentIndex(d.only.findData("base"))
        d.compute()
        assert _wait(app, lambda: d._stop is None) and asked["only"] == "base"                  # --bases
    finally:
        d.close()
    with pytest.raises(X.PkaError):
        D.work("NCC(=O)O", [], False, threading.Event(), None, only="acid")
    assert asked["only"] == "acid"


@needs_display
def test_molecule_sheet_temperature_of_the_measured_values(monkeypatch, tmp_path):
    from quantabench.chem import sheet as S
    from quantabench.gui.sheet_dialog import SheetDialog

    asked = {}

    def make(text, names=(), **kw):
        asked.update(kw)
        raise ValueError("stop here")

    monkeypatch.setattr(S, "make", make)
    app = _app()
    d = SheetDialog()
    try:
        assert _closed(d.more) and d.kelvin.value() == pytest.approx(298.15) and _tabs(d.ph, d.go, d.more.toggle, d.kelvin)
        d.molecule.setText("CCO")
        d.more.set_open(True)
        d.kelvin.setValue(313.15)
        _shot(d, tmp_path / "sheet.png")
        d.compute()
        assert _wait(app, lambda: d._stop is None)
        assert asked["temperature_K"] == pytest.approx(313.15) and asked["ph"] == pytest.approx(7.4)     # --at 313.15
    finally:
        d.close()


@needs_display
def test_isotherm_surface_tension_without_surfactant(tmp_path):
    from quantabench.gui import isotherm_dialog as D

    table = "c (mM)\tsurface tension (mN/m)\n0.3\t69.4\n1\t63.0\n2.3\t56.0\n5.2\t46.2\n11.8\t35.2\n17.7\t28.0\n26.6\t21.6\n60\t21.5\n"   # no row at 0
    app = _app()
    d = D.IsothermDialog()
    try:
        assert _closed(d.more) and _tabs(d.guess, d.more.toggle, d.sigma0, d.films_btn)
        d.set_text(table)
        assert _wait(app, lambda: d.fit_ is not None)
        water = d.fit_.sigma0
        d.more.set_open(True)
        d.sigma0.setText("71,0")                                                                # a salt solution; a comma is read
        assert _wait(app, lambda: d.fit_ is not None and d.fit_.sigma0 == pytest.approx(71.0))  # --sigma0 71
        assert water != pytest.approx(71.0)
        _shot(d, tmp_path / "isotherm.png")
        d.sigma0.setText("high")
        assert _wait(app, lambda: d.fit_ is None) and "not a number" in d.status.text()
        d.sigma0.setText("")
        assert _wait(app, lambda: d.fit_ is not None and d.fit_.sigma0 == pytest.approx(water))
    finally:
        d.close()


@needs_display
def test_liquid_structure_how_far_g_of_r_goes(monkeypatch, tmp_path):
    from quantabench.gui import liquid_structure_dialog as D

    asked = {}

    def analyze(folder, **kw):
        asked.update(kw)
        raise ValueError("stop here")

    monkeypatch.setattr(D.L, "analyze", analyze)
    app = _app()
    d = D.LiquidStructureDialog()
    try:
        assert d.r_max.value() == pytest.approx(D.L.R_MAX) and (d.r_max.minimum(), d.r_max.maximum()) == (5.0, 30.0)   # the command's limits
        assert _tabs(d.frames, d.r_max, d.go_btn)
        d.folder = tmp_path
        d.r_max.setValue(20.0)
        d.frames.setValue(50)
        _shot(d, tmp_path / "structure.png")
        assert d.run() is not False and _wait(app, lambda: not d.running)
        assert asked["r_max"] == pytest.approx(20.0) and asked["max_frames"] == 50               # --r-max 20 --frames 50
    finally:
        d.close()
