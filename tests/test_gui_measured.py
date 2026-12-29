"""Tools > Measured properties (gui.measured_dialog, DATA-1): the table at a temperature, the articles behind the
selected property, the plot, the look-up off the GUI thread and the molecule list's menu entry."""

import time

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytest.importorskip("pyqtgraph")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

from test_thermoml import ARTICLES, KEY, SMI, FakeNist  # noqa: E402

from quantabench.chem import compiled as C  # noqa: E402
from quantabench.chem import measured as M  # noqa: E402
from quantabench.chem import thermoml as T  # noqa: E402


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _answer():
    recs = [m for a in ARTICLES.values() for m in T.parse_article(a, KEY)]
    return M.Answer("perfluorohexane", KEY, SMI, "PubChem CID 9639", T.Result(KEY, recs, {"density": 203}, {"density": 40}),
                    cas="355-42-0")


def _books(_key, keys, _t=298.15):
    """One handbook value, as chem.compiled gives it."""
    e = T.Estimate("surface_tension", "Surface tension", 11.67, "mN/m", 298.15, None, None,
                   [T.SourceValue(11.67, None, 0, "compiled", "NIST REFPROP", "")], of="source")
    return [e] if "surface_tension" in keys else []


def _select(dlg, label):
    for r in range(dlg.table.rowCount()):
        if dlg.table.item(r, 0).text() == label:
            dlg.table.selectRow(r)
            return r
    raise AssertionError(label)


def test_table_sources_and_temperature(monkeypatch, tmp_path):
    from quantabench.gui import lookup_menu
    from quantabench.gui.measured_dialog import MeasuredDialog

    app = _app()
    monkeypatch.setattr(C, "estimates", _books)
    dlg = MeasuredDialog()
    assert not dlg.export_btn.isEnabled()
    dlg.use_answer(_answer())
    assert "40 of 203 articles read" in dlg.status.text() and dlg.export_btn.isEnabled()
    r = _select(dlg, "Surface tension")
    assert [dlg.table.item(r, c).text() for c in range(8)] == ["Surface tension", "mN/m", "12.23", "0.07", "1", "11.67",
                                                               "", "1"]
    assert [dlg.sources.item(i, 0).text() for i in range(dlg.sources.rowCount())] == ["Freire and Carvalho 2006",
                                                                                      "NIST REFPROP"]
    opened = []
    monkeypatch.setattr(lookup_menu, "open_url", opened.append)
    dlg._open_article(dlg.sources.item(0, 0))
    dlg._open_article(dlg.sources.item(1, 0))                 # a handbook has no DOI to open
    assert opened == ["https://doi.org/10.1/b"]
    from PySide6.QtCore import Qt

    dlg.sources.item(0, 0).setData(Qt.ItemDataRole.UserRole, "10.1002/(SICI)1096-987X(199905)20:7<720::AID-JCC7>3.0.CO;2-X")
    dlg._open_article(dlg.sources.item(0, 0))                 # a DOI with brackets goes out encoded, or the browser gets half of it
    assert opened[-1] == "https://doi.org/10.1002/%28SICI%291096-987X%28199905%2920%3A7%3C720%3A%3AAID-JCC7%3E3.0.CO%3B2-X"
    _select(dlg, "Heat of vaporization")                      # derived: the plot shows the vapour pressures behind it
    assert "Vapour pressure" in dlg.plot.getPlotItem().getAxis("left").labelText
    _select(dlg, "Density")
    assert dlg.sources.rowCount() == 2
    dlg.temperature.setValue(350.0)                           # nothing was measured there: the range is shown instead
    r = _select(dlg, "Density")
    assert dlg.table.item(r, 2).text() == "" and "measured from 288.1 to 303.1 K" in dlg.table.item(r, 8).text()
    assert dlg.sources.rowCount() == 0
    dlg.copy_table()
    assert app.clipboard().text().startswith("Property\tUnit\tArticles")
    dlg.close()


def test_a_look_up_runs_off_the_gui_thread(monkeypatch, tmp_path):
    from quantabench.gui.measured_dialog import MeasuredDialog

    app = _app()
    monkeypatch.setattr(T, "urllib_transport", FakeNist())
    monkeypatch.setattr(T, "default_cache_path", lambda: tmp_path / "c.sqlite")
    monkeypatch.setattr(T, "RATE", 1000.0)
    dlg = MeasuredDialog()
    dlg.look_up(SMI)
    assert dlg.go.text() == "Stop"
    t0 = time.monotonic()
    while dlg._stop is not None and time.monotonic() - t0 < 20:
        app.processEvents()
        time.sleep(0.01)
    assert dlg.go.text() == "Look up" and dlg.table.rowCount() >= 4
    assert KEY in dlg.status.text()
    dlg.look_up("this is not a molecule at all ((")
    monkeypatch.setattr("quantabench.chem.pubchem.lookup", lambda *_a, **_k: (_ for _ in ()).throw(ValueError("no")))
    t0 = time.monotonic()
    while dlg._stop is not None and time.monotonic() - t0 < 20:
        app.processEvents()
        time.sleep(0.01)
    assert "Could not look up" in dlg.status.text()
    dlg.close()
