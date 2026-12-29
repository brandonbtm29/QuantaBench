"""chem.extra_columns, the columns command and the Table dock's Compute more columns... (COL-1), with made-up recipes and one real run."""

import csv
import threading
from dataclasses import replace

import pytest
from test_gui_table import _app, _close, _wait, _window, needs_display

from quantabench import cli
from quantabench.chem import extra_columns as X
from quantabench.chem import pka
from quantabench.chem.pubchem_enrich import Query

TFA = "[O-]C(=O)C(F)(F)F"


@pytest.fixture
def made_up(monkeypatch):
    """Two kinds that answer with the length of the SMILES; ``partition`` cannot do sulfur."""
    asked = []

    def kind(key, column):
        def compute(smiles, options, should_stop):
            asked.append((key, smiles, options["ph"]))
            if "S" in smiles and key == "partition":
                raise ValueError("no parameters for S")
            return {column: len(smiles)}

        return replace(X.KINDS[key], columns=(column,), available=lambda: (True, ""), compute=compute)

    monkeypatch.setattr(X, "KINDS", {"pka": kind("pka", "pka_acid"), "partition": kind("partition", "log_kaw_cpcmx"),
                                     "bonds": replace(X.KINDS["bonds"], available=lambda: (False, "no g-xTB here"))})
    return asked


def test_a_row_per_molecule_and_what_fails_is_a_note(made_up):
    q = [Query(id="a", smiles=TFA), Query(id="b", smiles="CS"), Query(id="c", smiles=""), Query(id="d", smiles="CC(=O)O.[Na+]")]
    seen = []
    rows = X.run(q, ["pka", "partition"], ph=6.0, jobs=2, progress=lambda i, who: seen.append(i))
    assert [r["id"] for r in rows] == ["a", "b", "d"] and seen == [1, 2, 3]
    a, b, d = rows
    assert a["pka_acid"] == a["log_kaw_cpcmx"] == len("O=C(O)C(F)(F)F") and a[X.NOTE] == "of the neutral form"
    assert b["pka_acid"] == 2 and "log_kaw_cpcmx" not in b and "partition: no parameters for S" in b[X.NOTE]
    assert "one molecule at a time" in d[X.NOTE] and "pka_acid" not in d and ("pka", "CS", 6.0) in made_up
    with pytest.raises(X.ExtraError, match="no g-xTB here"):
        X.run(q, ["bonds"])
    with pytest.raises(X.ExtraError, match="one of pka"):
        X.columns(["colour"])


def test_the_ionized_share_knows_a_strong_acid_and_admits_a_group_without_a_line(monkeypatch):
    def result(*sites):
        return pka.Result("x", "C", [pka.Site(0, "O", k, pka.BY_KEY[k].label, pka.BY_KEY[k].acid, "", 0.0, pka=v, error=None if v is None else 0.5)
                                     for k, v in sites], "xtb-gfn2")

    def columns(*sites):
        monkeypatch.setattr(pka, "compute", lambda smiles, **k: result(*sites))
        return X.one("x", "CO", X.kinds(["pka"]), {"ph": 7.0})

    got = columns(("sulfonic", None), ("carboxylic", 4.0))
    assert got["acid_group"] == "sulfonic acid" and got["ionized_fraction"] == 1.0 and "pka_acid" not in got and got[X.NOTE] == ""
    got = columns(("carboxylic", 7.0), ("phosphonic", None))
    assert got["pka_acid"] == 7.0 and "ionized_fraction" not in got and got[X.NOTE] == "pka: no line for its phosphonic or phosphinic acid"
    got = columns(("carboxylic", 7.0), ("primary-amine", 7.0))
    assert got["ionized_fraction"] == 0.75 and got["pkah_base"] == 7.0


def test_a_stopped_run_keeps_what_is_done(made_up):
    stop, q = threading.Event(), [Query(id=str(i), smiles="C" * (i + 1)) for i in range(6)]
    rows = X.run(q, ["pka"], jobs=1, progress=lambda i, who: stop.set() if i == 2 else None, should_stop=stop.is_set)
    assert [r["id"] for r in rows] == ["0", "1"]


def test_the_command_goes_on_where_it_stopped(made_up, tmp_path, capsys):
    table, out = tmp_path / "m.csv", tmp_path / "o.csv"
    table.write_text(f"id,smiles\nx,{TFA}\ny,CS\n")
    assert cli.main(["columns", str(table), "--add", "pka,partition", "--out", str(out)]) == 0
    text = capsys.readouterr()
    assert "Wrote 2 molecules and 2 columns" in text.out and "2 of 2" in text.err
    table.write_text(f"id,smiles\nz,CCO\nx,{TFA}\ny,CS\n")
    made_up.clear()
    assert cli.main(["columns", str(table), "--add", "pka", "--add", "partition", "--out", str(out), "-q"]) == 0
    rows = list(csv.DictReader(out.open(encoding="utf-8-sig")))
    assert [r["id"] for r in rows] == ["z", "x", "y"] and {s for _k, s, _p in made_up} == {"CCO"}
    assert cli.main(["columns", str(table), "--add", "pka", "--out", str(out)]) == 2 and "other columns" in capsys.readouterr().err
    assert cli.main(["columns", str(table), "--add", "bonds", "--out", str(tmp_path / "p.csv")]) == 2


@needs_display
def test_the_results_become_columns_of_the_table(made_up, tmp_path):
    from quantabench.chem.inputs import MoleculeInput

    app = _app()
    w = _window(tmp_path)
    try:
        w.add_inputs([MoleculeInput(id="tfa", smiles=TFA, name="trifluoroacetate"), MoleculeInput(id="ms", smiles="CS", name="methanethiol")])
        p = w.table_panel
        assert _wait(app, lambda: p.model.total_rows() == 2)
        d = p.computed_dialog()
        assert d.keys() == ["pka"] and "2 molecules" in d.what.text() and not (d.kinds.item(2).flags() & X_ENABLED())
        d.kinds.item(1).setCheckState(d.kinds.item(0).checkState())
        d.ph.setValue(5.0)
        d.start()
        assert _wait(app, lambda: d._stop is None and d.written is not None)
        assert d.written.parent.name == "computed" and "Added 2 columns for 2 molecules, 1 with a note" in d.status.text()
        names = [p.model.headerData(c, X_HORIZONTAL()) for c in range(p.model.columnCount())]
        assert "pka_acid" in " ".join(map(str, names)) and all(ph == 5.0 for _k, _s, ph in made_up)
        d.kinds.item(1).setCheckState(d.kinds.item(2).checkState())
        d.start()                                                           # a second file, not the first one again
        assert _wait(app, lambda: d._stop is None and d.written.stem == "computed_pka")
    finally:
        _close(app, w)


def X_ENABLED():
    from PySide6.QtCore import Qt

    return Qt.ItemFlag.ItemIsEnabled


def X_HORIZONTAL():
    from PySide6.QtCore import Qt

    return Qt.Orientation.Horizontal


@pytest.mark.skipif(not pka.available()[0], reason="needs GFN2-xTB")
def test_real_pka_columns():
    rows = X.run([Query(id="gly", smiles="[NH3+]CC(=O)[O-]"), Query(id="pfbs", smiles="[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
                  Query(id="hexane", smiles="CCCCCC")], ["pka"], jobs=2)
    gly, pfbs, hexane = rows
    assert gly["acid_group"] == "carboxylic acid" and gly["base_group"] == "primary amine" and gly["ionized_fraction"] > 0.99
    assert "pka_acid" not in pfbs and pfbs["acid_group"] == "sulfonic acid" and pfbs["ionized_fraction"] == 1.0
    assert hexane["ionized_fraction"] == 0.0 and not hexane[X.NOTE]
