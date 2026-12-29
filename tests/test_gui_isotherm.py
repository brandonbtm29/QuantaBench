"""gui.isotherm_dialog (ISO-1)."""

import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench.analysis import isotherm as I

TABLE = "c (mM)\tsurface tension (mN/m)\n0\t72.0\n0.3\t69.4\n1\t63.0\n2.3\t56.0\n5.2\t46.2\n11.8\t35.2\n17.7\t28.0\n26.6\t21.6\n60\t21.5\n"


@needs_display
def test_the_fit_follows_the_table():
    from quantabench.gui import isotherm_dialog

    app = _app()
    d = isotherm_dialog.IsothermDialog()
    try:
        assert not d.save_btn.isEnabled() and d.status.text() == isotherm_dialog.WHAT
        d.set_text(TABLE)
        assert _wait(app, lambda: d.fit_ is not None)
        before = d.fit_.gamma_max
        assert d.table.item(0, 0).text() == "Maximum surface excess" and d.save_btn.isEnabled()
        d.kind.setCurrentIndex(1)                                     # n = 2: half as many molecules for the same slope
        assert _wait(app, lambda: d.fit_ is not None and d.fit_.ions == 2.0)
        assert d.fit_.gamma_max == pytest.approx(before / 2, rel=0.02)
        d.set_text("nothing here")
        assert _wait(app, lambda: d.fit_ is None)
        assert "no table" in d.status.text().lower() and d.table.rowCount() == 0
    finally:
        d.close()


@needs_display
def test_a_wrong_folder_does_not_stop_the_fit(tmp_path):
    import json

    from quantabench.gui import isotherm_dialog

    app = _app()
    d = isotherm_dialog.IsothermDialog()
    try:
        d.set_text(TABLE)
        assert _wait(app, lambda: d.fit_ is not None)
        d.add_folder(str(tmp_path))
        assert not d.folders and "water-slab-properties" in d.status.text() and d.fit_ is not None
        (tmp_path / "water_slab.json").write_text(json.dumps(
            {"name": "loose", "per_side": 12, "area_per_molecule_A2": 80.0, "pressure_mN_m": 24.0, "pressure_se": 0.6}))
        d.add_folder(str(tmp_path))
        assert d.no_films_btn.isEnabled() and _wait(app, lambda: d.films_)
        d.no_films_btn.click()
        assert not d.folders and _wait(app, lambda: d.fit_ is not None and not d.films_)
    finally:
        d.close()


@needs_display
def test_films_and_report():
    from quantabench.gui import isotherm_dialog

    _app()
    d = isotherm_dialog.IsothermDialog()
    fit = I.fit_isotherm(I.read_text(TABLE), ions=2.0)
    d.use_result(fit, I.compare_films(fit, [I.Film("loose", 60.0, 24.0, 0.6), I.Film("tight", 28.0, 40.0, 0.6)]))
    cells = [d.table.item(r, 0).text() for r in range(d.table.rowCount())]
    assert any("loose" in c for c in cells) and "denser" in d.table.item(d.table.rowCount() - 1, 1).text()
    assert "| loose | 60.0 |" in d.report()
    d.close()


@needs_display
def test_ticks():
    from quantabench.gui import isotherm_dialog

    named, small = isotherm_dialog.ticks(-1.0, 1.0)
    assert (0.0, "1") in named and any(t == "0.05" for _x, t in named) and all(not t for _x, t in small)
    assert {t.strip("0.") for _x, t in isotherm_dialog.ticks(-4.0, 1.0)[0]} == {"1"}


@needs_display
def test_the_estimate_alone_and_beside_the_points():
    from quantabench.gui import isotherm_dialog

    app = _app()
    d = isotherm_dialog.IsothermDialog()
    try:
        d.guess.setText("OC(=O)" + "C(F)(F)" * 6 + "C(F)(F)F")
        d.fit()
        assert d.fit_ is None and "log K_ia" in d.table.item(0, 0).text() and d.copy_btn.isEnabled() and not d.save_btn.isEnabled()
        assert "log K_ia" in d.report() and len(d.plot.getPlotItem().listDataItems()) == 1
        salt = d.guess_.log_kia                                       # the first line of "Surfactant" is with much salt
        d.kind.setCurrentIndex(1)
        d.fit()
        assert d.guess_.log_kia < salt
        d.set_text(TABLE)
        assert _wait(app, lambda: d.fit_ is not None)
        assert len(d.plot.getPlotItem().listDataItems()) == 3 and "Estimated from" in d.report()
        d.set_text("")
        d.guess.setText("nonsense((")
        d.fit()
        assert d.guess_ is None and "not a SMILES" in d.status.text() and not d.copy_btn.isEnabled()
    finally:
        d.close()
