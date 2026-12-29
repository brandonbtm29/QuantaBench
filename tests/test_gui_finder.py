"""Tools > Find a property... (``gui.finder_dialog``, FIND-1): the search, the cards and what their buttons open."""

import time

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

SMI = "OCCC(F)(F)C(F)(F)F"


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _spin(app, seconds=0.2):
    t0 = time.time()
    while time.time() - t0 < seconds:
        app.processEvents()
        time.sleep(0.01)


def test_search_cards_and_commands():
    from quantabench.gui.finder_dialog import FinderDialog

    app = _app()
    d = FinderDialog()
    n = d.list.count()
    assert n > 25 and d.cards
    d.use_smiles(SMI)
    d.field.setText("surface tension")
    assert d.list.item(0).text() == "Surface tension of a liquid" and [c.route.kind for c in d.cards] == ["measured", "md", "estimate"]
    assert SMI in d.cards[1].command.text() and "liquid-slab-validated" in d.cards[1].command.text()
    d.field.setText("nmr")
    assert "not in QuantaBench" in d.list.item(0).text() and not d.cards
    d.field.setText("qqqq")
    assert d.list.count() == 0 and not d.cards
    d.field.clear()
    assert d.list.count() == n
    d.close()
    _spin(app, 0.05)


def test_buttons_open_the_right_place(tmp_path, monkeypatch):
    from quantabench import finder
    from quantabench import settings as sm
    from quantabench.chem import inputs
    from quantabench.gui import finder_dialog
    from quantabench.gui.main_window import MainWindow

    app = _app()
    (tmp_path / "runs").mkdir()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    w.resize(1400, 900)
    w.show()
    try:
        w.add_inputs([inputs.MoleculeInput("ftoh", SMI)])
        _spin(app)
        w.show_property_finder(text="viscosity")
        d = w._finder_dialog
        shot = tmp_path / "finder.png"
        _spin(app)
        assert d.grab().save(str(shot)) and d.isVisible() and SMI in d.cards[1].command.text()
        d.cards[1].go_btn.click()
        assert w.workspaces.current == "simulate" and w.simulate_panel.kind.currentData() == "liquid-transport"
        assert w.simulate_panel.choices.smiles == SMI
        finder_dialog.go(w, "md:water-slab")
        assert w.simulate_panel.kind.currentData() == "water-slab"
        w.w_freq.setChecked(False)
        finder_dialog.go(w, "pipeline:freq")
        assert w.workspaces.current == "calculate" and w.w_freq.isChecked() and w.stage_accordion.open_key() == "properties"
        finder_dialog.go(w, "pipeline:qm")
        assert w.stage_accordion.open_key() == "qm" and w.w_qm_on.isChecked() == w.w_qm_on.isEnabled()
        finder_dialog.go(w, "dock:table")
        assert w.workspaces.current == "analyze"
        opened = []
        for name in ("show_monolayer_calculator", "show_measured_properties", "show_partition_coefficients", "show_bond_strengths",
                     "show_isotherm", "show_binding_energy", "open_surface_builder"):
            monkeypatch.setattr(w, name, lambda *a, n=name: opened.append(n))
        for action in {r.action for p in finder.PROPERTIES for r in p.routes}:
            assert finder_dialog.go(w, action), action
        assert len(opened) == 7
        assert w.show_property_finder() is None and w._finder_dialog is d and d.isVisible()
        seen = []
        monkeypatch.setattr(w, "show_user_guide", lambda *a: seen.append(a))
        d._link("guide:surface-tension")
        assert seen == [(finder.RECIPES, "surface-tension")]
    finally:
        w.close()
        _spin(app, 0.05)
