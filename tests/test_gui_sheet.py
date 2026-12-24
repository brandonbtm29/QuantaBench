"""Tools > Molecule sheet... (SHEET-1): the page in the window, its files, and what cannot run here."""

import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench.chem import sheet as S

pytest.importorskip("PySide6")


def made(smiles="OC(=O)C(F)(F)F") -> S.Sheet:
    s, _smi = S._identity(smiles, "TFA", 7.4, 298.15, None)
    s.rows = [S.Row(S.WATER, "pka:1", "pKa: carboxylic acid (O3)", "", 0.6, 0.4, measured=0.5, measured_text="0.50", sources="King 1951")]
    s.methods = ["pKa: made up"]
    return s


@needs_display
def test_the_page_and_its_files(monkeypatch, tmp_path):
    from quantabench.gui import sheet_dialog as D

    asked = []

    def make(text, parts, **k):
        asked.append((text, tuple(parts), k["name"], k["ph"]))
        k["progress"](0, 2, "pKa")
        return made()

    monkeypatch.setattr(S, "make", make)
    monkeypatch.setattr(S, "available", lambda part: (part != "partition", "no CPCM-X here"))
    app = _app()
    d = D.SheetDialog(smiles="OC(=O)C(F)(F)F", name="TFA")
    try:
        assert not d.boxes["partition"].isEnabled() and d.boxes["partition"].toolTip() == "no CPCM-X here" and d.parts() == ["pka", "surface", "runs", "measured"]
        d.boxes["measured"].setChecked(False)
        d.boxes["runs"].setChecked(False)
        d.ph.setValue(8.0)
        d._go()
        assert _wait(app, lambda: d.sheet is not None) and asked == [("OC(=O)C(F)(F)F", ("pka", "surface"), "TFA", 8.0)]
        text = d.page.toPlainText()
        assert "0.6 ± 0.4" in text and "King 1951" in text and d.save_btn.isEnabled() and d.go.text() == "Compute"
        for name in ("a.html", "a.pdf", "a.md"):
            d.save(str(tmp_path / name))
            assert (tmp_path / name).stat().st_size > 300 and d.status.text().startswith("Saved")
        assert (tmp_path / "a.pdf").read_bytes()[:4] == b"%PDF"
        d.save(str(tmp_path / "a.docx"))
        assert ".html, .md or .json" in d.status.text()
        d.copy_btn.click()
        assert app.clipboard().text().startswith("# TFA")
        from PySide6.QtWidgets import QWidget

        win = QWidget()
        win._sheet_dialog = d
        D.show_for(win, "OC(=O)C(F)(F)F", "TFA")
        assert d.sheet is not None                                       # the same molecule again
        D.show_for(win, "CCO", "ethanol")
        assert d.sheet is None and not d.page.toPlainText() and not d.save_btn.isEnabled()
    finally:
        d.close()


@needs_display
def test_the_menus_open_it_with_the_selected_molecule(tmp_path):
    from test_gui_table import _close, _window

    from quantabench.chem.inputs import MoleculeInput
    from quantabench.gui import lookup_menu

    app = _app()
    win = _window(tmp_path)
    try:
        win.add_inputs([MoleculeInput(id="tfa", smiles="OC(=O)C(F)(F)F", name="TFA")])
        app.processEvents()
        ident = "tfa"
        act = next(a for a in lookup_menu.molecule_menu(win, ident).actions() if a.text() == "Molecule sheet...")
        act.trigger()
        d = win._sheet_dialog
        assert d.isVisible() and d.molecule.text() == "OC(=O)C(F)(F)F" and d.title.text() == "TFA"
        d.close()
    finally:
        _close(app, win)
