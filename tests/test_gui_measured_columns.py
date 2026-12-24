"""DATA-1c: Columns > Look up measured values... of the Analyze table, with a made-up archive."""

import csv
import threading

import pytest
from test_gui_table import _app, _close, _wait, _window, needs_display
from test_thermoml import SMI, FakeNist

from quantabench.chem import compiled as C
from quantabench.chem import measured as M
from quantabench.chem import thermoml as T
from quantabench.chem.pubchem_enrich import Query


def test_column_names_carry_their_unit():
    from quantabench.gui.measured_columns_dialog import column_names

    assert list(column_names("density")) == ["density_exp_g_cm3", "density_exp_error", "density_exp_source"]
    assert list(column_names("surface_tension"))[0] == "surface_tension_exp_mN_m"
    assert list(column_names("thermal_expansion"))[0] == "thermal_expansion_exp_1e-3_K"
    assert list(column_names("refractive_index"))[0] == "refractive_index_exp"


def test_a_table_stops_before_the_next_molecule(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "available", lambda: (False, "not here"))
    client = T.ThermoMLClient(tmp_path / "c.sqlite", transport=FakeNist(), sleep=lambda s: None)
    stop, seen = threading.Event(), []

    def progress(i, ident):
        seen.append(ident)

    try:
        q = [Query(id="a", smiles=SMI), Query(id="b", smiles="CCO"), Query(id="c", smiles="CCC")]
        rows, _cols = M.table(q[:1], ("density",), client=client, should_stop=stop.is_set)
        assert float(rows[0]["density"]) == pytest.approx(1.673, abs=1e-3)
        rows, _cols = M.table(q, ("density",), client=client, progress=progress, should_stop=lambda: len(seen) >= 2)
        assert [r["id"] for r in rows] == ["a"]                             # the one being read is left out, not half filled
        stop.set()
        assert M.table(q, ("density",), client=client, should_stop=stop.is_set)[0] == []
    finally:
        client.close()


@needs_display
def test_measured_values_become_columns_of_the_table(tmp_path, monkeypatch):
    from quantabench.chem.inputs import MoleculeInput

    monkeypatch.setattr(C, "available", lambda: (False, "not here"))
    monkeypatch.setattr(T, "urllib_transport", FakeNist())
    monkeypatch.setattr(T, "default_cache_path", lambda: tmp_path / "cache.sqlite")
    monkeypatch.setattr(T, "RATE", 1000.0)
    app = _app()
    w = _window(tmp_path)
    try:
        w.add_inputs([MoleculeInput(id="pfh", smiles=SMI, name="perfluorohexane"), MoleculeInput(id="etoh", smiles="CCO", name="ethanol")])
        p = w.table_panel
        assert _wait(app, lambda: p.model.total_rows() == 2)
        d = p.measured_dialog()
        assert d.keys() == ["density", "surface_tension"] and [q.id for q in d.queries()] == ["pfh", "etoh"]
        assert "2 molecules of the table" in d.what.text()
        p.model.set_filter("pfh")
        assert _wait(app, lambda: len(d.queries()) == 1) and _wait(app, lambda: "filter applies" in d.what.text())
        p.model.set_filter("")
        assert _wait(app, lambda: "2 molecules" in d.what.text())
        d.start()
        assert d.go.text() == "Stop"
        assert _wait(app, lambda: d.written is not None)
        assert d.written.parent == tmp_path / "runs" / "measured" and d.written.name == "measured_298.15K.csv"
        with open(d.written, encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.DictReader(fh))
        assert float(rows[0]["density_exp_g_cm3"]) == pytest.approx(1.673, abs=1e-3) and rows[0]["density_exp_source"] == "articles"
        assert float(rows[0]["surface_tension_exp_mN_m"]) == pytest.approx(12.23) and rows[1]["density_exp_g_cm3"] == ""
        col = p.model.column_by_alias("surface_tension_exp_mN_m")
        assert col is not None and p.model.values(col.key)[0] == pytest.approx(12.23)
        assert "density for 1, surface tension for 1 of 2" in d.status.text() and d.go.text() == "Look up"
        # nothing found is said, and adds nothing
        d.use_rows([{"id": "etoh", "note": ""}])
        assert "Nothing measured was found" in d.status.text()
    finally:
        _close(app, w)
