"""gui.pka_dialog (PKA-1), with made-up results."""

from test_gui_table import _app, _wait, needs_display

from quantabench.chem import pka as X


def made():
    a = X.Site(4, "O", "carboxylic", "carboxylic acid", True, "NCCC(=O)[O-]", 118.0, 3.6, 0.5, relative=3.4, relative_error=0.3)
    b = X.Site(0, "N", "primary-amine", "primary amine", False, "[NH3+]CCC(=O)O", 120.0, 9.9, 0.9)
    c = X.Site(5, "O", "sulfonic", "sulfonic acid", True, "", 90.0, note="a strong acid: its pKa lies below 0")
    return X.Result("beta-alanine", "NCCC(=O)O", [a, b, c][:2], "xtb-gfn2", notes=["each on its own"], order=[0, 1, 2, 3, 5, 4]), c


@needs_display
def test_a_run_fills_the_table_and_the_ph_changes_the_share(monkeypatch, tmp_path):
    from quantabench.gui import pka_dialog as D

    asked = []

    def compute(smiles, *, relatives, should_stop, progress):
        asked.append((smiles, relatives))
        progress(1, 3)
        return made()[0]

    monkeypatch.setattr(X, "compute", compute)
    monkeypatch.setattr(X, "available", lambda: (True, ""))
    monkeypatch.setattr(X, "compare", lambda r: ["the table cannot be reached"])
    app = _app()
    d = D.PkaDialog()
    try:
        d.compute()
        assert not asked and not d.copy_btn.isEnabled()
        d.smiles.setText("NCCC(=O)O")
        d.rel_smiles.setText("CC(=O)O")
        d.measured.setChecked(True)
        d.compute()
        assert _wait(app, lambda: d._stop is None and d.table.rowCount() == 2)
        assert asked == [("NCCC(=O)O", [("CC(=O)O", 4.76)])]
        cells = [[d.table.item(r, c).text() for c in range(7)] for r in range(2)]
        assert cells[0] == ["O5", "carboxylic acid", "acid", "3.4 ± 0.3", "3.6 ± 0.5", "", "100 % anion"]
        assert cells[1][:4] == ["N1", "primary amine", "base", "9.9 ± 0.9"] and cells[1][6].endswith("% cation")
        assert "the table cannot be reached" in d.status.text() and "each on its own" in d.status.text()
        d.ph.setValue(3.4)
        assert d.table.item(0, 6).text() == "50 % anion"
        assert d.table_text().splitlines()[0].split("\t")[3] == "pKa"
        path = tmp_path / "p.svg"
        monkeypatch.setattr(D.QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
        d._save()
        assert path.read_text(encoding="utf-8").startswith("<?xml")
        from PySide6.QtWidgets import QWidget

        win = QWidget()
        win._pka_dialog = d
        D.show_for(win, "NCCC(=O)O")
        assert d.table.rowCount() == 2                                   # the same molecule again
        D.show_for(win, "CC(=O)O")
        assert d.table.rowCount() == 0 and d.result_ is None and not d.save_btn.isEnabled() and d.status.text() == D.WHAT
    finally:
        d.close()


@needs_display
def test_the_relatives_value_is_looked_up(monkeypatch):
    from quantabench.chem import thermoml as T
    from quantabench.gui import pka_dialog as D

    monkeypatch.setattr(X, "available", lambda: (True, ""))
    est = T.Estimate("pka", "pKa", 2.59, "", 298.15, None, None, [T.SourceValue(2.59, 0.01, 1, "measured", "Ives 1934", "", "", "")])
    monkeypatch.setattr(X, "measured", lambda smiles, acid=True: est if smiles == "OC(=O)CF" else None)
    app = _app()
    d = D.PkaDialog()
    try:
        d.rel_smiles.setText("OC(=O)CF")
        d._find_relative()
        assert _wait(app, d.find_btn.isEnabled)
        assert d.rel_value.value() == 2.59 and "Ives 1934" in d.status.text()
        d.rel_smiles.setText("OC(=O)CC(F)(F)F")
        d._find_relative()
        assert _wait(app, d.find_btn.isEnabled) and "give the value" in d.status.text()
    finally:
        d.close()


@needs_display
def test_the_partition_window_takes_the_group_that_is_charged_most(monkeypatch):
    from quantabench.gui import partition_dialog as D

    monkeypatch.setattr(X, "compute", lambda smiles: made()[0])
    app = _app()
    d = D.PartitionDialog()
    try:
        d.smiles.setText("NCCC(=O)O")
        d.ph.setValue(12.0)
        d._find_pka()
        assert _wait(app, d.pka_btn.isEnabled)
        assert d.ionizes.isChecked() and d.pka.value() == 3.4 and not d.kind.currentData()
        d.ph.setValue(2.0)
        d._find_pka()
        assert _wait(app, d.pka_btn.isEnabled)
        assert d.pka.value() == 9.9 and d.kind.currentData() and "primary amine" in d.status.text()
    finally:
        d.close()
