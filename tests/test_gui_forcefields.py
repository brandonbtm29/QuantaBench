"""The Force fields workspace (FF-PIPE): the Force field dock and the Parameters dock's tables, linked to the views. The numbers themselves are
tested without a window (test_md_ff_compare, test_md_ff_catalog, test_md_torsion_profile, test_md_ff_fits)."""

import csv
import json
import os
import sys
import time

import pytest
from conftest import HAS_DISPLAY
from rdkit import Chem

from quantabench.md import ff_compare as FC

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

ETHER = "FC(F)(F)C(F)(F)OC(F)(F)C(F)(F)F"
MOLECULES = (("hexane", "CCCCCC"), ("ether", ETHER), ("nitrile", "CC#N"), ("amide", "CC(=O)N(C)C"))


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(cond, timeout=30.0):
    from PySide6.QtCore import QEvent

    app, t = _app(), time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        time.sleep(0.01)
    return cond()


@pytest.fixture
def win(tmp_path, monkeypatch):
    from quantabench import settings as sm
    from quantabench.chem.inputs import MoleculeInput
    from quantabench.gui.main_window import MainWindow

    pytest.importorskip("pyqtgraph")
    _app()
    wrong = []                                 # what a slot raises never reaches the test by itself
    monkeypatch.setattr(sys, "excepthook", lambda kind, exc, tb: wrong.append(f"{kind.__name__}: {exc}"))
    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    w.resize(1400, 900)
    w.show()
    w.set_workspace("forcefields")
    w.add_inputs([MoleculeInput(id=n, smiles=s, name=n) for n, s in MOLECULES])
    yield w
    w.close()
    assert _wait(lambda: w.closed)
    # a closed window stays in memory with its 2,500 widgets, and on macOS each one slows the windows of the tests after it: free it here
    gone = []
    w.destroyed.connect(lambda: gone.append(True))
    w.deleteLater()
    assert _wait(lambda: gone)
    assert not wrong


def _select(w, ident, choice=None):
    """Select a molecule of the list and wait for its parameters."""
    p = w.forcefield_panel
    assert w.mol_list.select_id(ident)
    assert _wait(lambda: p.current is not None and p.current.ident == ident and (choice is None or p.current.choice == choice)), ident
    return p.current


def _choose(w, **change):
    """Change the form and wait until the current molecule has its parameters with it."""
    from dataclasses import replace

    p = w.forcefield_panel
    p.set_choice(replace(p.choice(), **change))
    assert _wait(lambda: p._glance is None and p.current is not None and p.current.choice == p.choice())
    return p.current


def _add_built(w, ident, smiles, n_conf=3, built=""):
    """A molecule with a built result of ``n_conf`` conformers in the list, selected. ``built``: the form it was built in, when another."""
    from rdkit.Chem import AllChem

    from quantabench.chem.inputs import from_smiles
    from quantabench.chem.pipeline import ConformerResult, MoleculeResult

    mol = Chem.AddHs(Chem.MolFromSmiles(built or smiles))
    ids = list(AllChem.EmbedMultipleConfs(mol, n_conf, randomSeed=11))
    confs = [ConformerResult(rank=k, conf_id=c, energy_ev=-100.0 - k) for k, c in enumerate(ids)]
    w.add_result(MoleculeResult(input=from_smiles(smiles, id=ident), status="ok", mol=mol, conformers=confs, method="mmff94"))
    return _select(w, ident)


def _click(view, index, key=None):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    QTest.mouseClick(view.viewport(), Qt.MouseButton.LeftButton, key or Qt.KeyboardModifier.NoModifier, view.visualRect(index).center())


def _row(table, name):
    """The index of the row of the molecule or the group ``name``."""
    shown = [ln.data if isinstance(ln.data, str) else getattr(ln.data, "ident", "") or ln.data.name for ln in table.shown()]
    return table.proxy.index(shown.index(name), 0)


def _in_list(w, ident):
    v = w.mol_list
    return v.proxy.index(next(i for i in range(v.count()) if v.row_at(i).id == ident), 1)


def _slow(monkeypatch, seconds):
    """Typing takes at least ``seconds`` a molecule, as it does for a large one."""
    real = FC.type_one

    def type_one(*a, **k):
        time.sleep(seconds)
        return real(*a, **k)

    monkeypatch.setattr(FC, "type_one", type_one)


def _all(w):
    p = w.forcefield_panel
    assert _wait(lambda: p._glance is None) and p.type_all()
    assert _wait(lambda: p.worker is None)
    return p.entries


# ------------------------------------------------------------------------------------------- without a window
def test_atoms_are_found_again_in_another_numbering():
    from quantabench.gui.forcefield_panel import entry_mol, graph_map

    tm = FC.type_one("CCO").tm
    same = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    assert graph_map(tm, same) == list(range(9))
    other = Chem.AddHs(Chem.MolFromSmiles("OCC"))
    m = graph_map(tm, other)
    assert m[2] == 0 and sorted(m) == list(range(9))
    assert all(other.GetBondBetweenAtoms(m[i], m[j]) is not None for i, j, _t in tm.bonds)
    assert graph_map(tm, Chem.AddHs(Chem.MolFromSmiles("COC"))) is None and graph_map(tm, Chem.AddHs(Chem.MolFromSmiles("CC=O"))) is None
    mol = entry_mol(tm)
    assert mol.GetNumConformers() == 1 and Chem.MolToSmiles(Chem.RemoveHs(mol)) == "CCO"
    assert abs(mol.GetConformer().GetAtomPosition(2).x - tm.positions[2][0]) < 1e-6


# --------------------------------------------------------------------------------------------- the page
def test_selecting_a_molecule_shows_where_its_parameters_come_from(win, monkeypatch):
    p, t = win.forcefield_panel, win.parameters_panel
    e = _select(win, "ether")
    assert e.tm.forcefield == "oplsaa-pf" and [x.ident for x in p.entries].count("ether") == 1
    assert "transferred" in p.counts.text() and "published" in p.counts.text()
    assert p.save_btn.isEnabled() and p.simulate_btn.isEnabled()
    # refused: the reason, the missing group, and a way on
    e = _select(win, "nitrile")
    assert e.tm is None and "Refused" in p.grade.text() and "nitrile" in p.grade.text() and "href='any'" in p.grade.text()
    assert not p.save_btn.isEnabled() and not p.simulate_btn.isEnabled()
    p.grade.linkActivated.emit("any")
    assert _wait(lambda: p.current.choice.ff == "oplsaa-any") and "Refused" not in p.grade.text() and p.simulate_btn.isEnabled()
    _choose(win, ff="")
    assert "Refused" in p.grade.text() and not p.simulate_btn.isEnabled()
    # a look follows the form: another option changes the molecule's row and does not add one
    _select(win, "ether")
    p.ether_box.setCurrentIndex(p.ether_box.findData("black2017"))
    assert _wait(lambda: p.current.choice.ether_torsions == "black2017")
    assert [x.ident for x in p.entries].count("ether") == 1 and "All published" in p.grade.text()
    assert "ether torsions" in p.sec_more.summary.text()
    # a force field that runs another program waits for its button, and one that is not installed has not refused the molecule
    from quantabench.md import forcefield as F

    monkeypatch.setattr(F, "backend_available", lambda key: (True, ""))
    p.ff_box.setCurrentIndex(p.ff_box.findData("gaff2"))
    assert p.current is None and "waits" in p.grade.text() and not p.ether_box.isEnabled()
    assert t.parameters.tree.topLevelItemCount() == 0
    monkeypatch.setattr(F, "backend_available", lambda key: (False, "no such program"))
    p._show_summary()
    assert "Not available on this computer" in p.grade.text() and not p.type_selected() and "no such program" in p.message.text()
    # LigParGen starts all the same, because its cache may have the molecule: what is missing here is still not called a refusal
    p.ff_box.setCurrentIndex(p.ff_box.findData("ligpargen-cm1a-lbcc"))
    if p.type_selected():
        assert _wait(lambda: p.worker is None)
        assert "1 of 1 not available on this computer" in p.message.text() and "refused" not in p.message.text()


def test_all_molecules_and_what_is_missing(win, tmp_path):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    p, t = win.forcefield_panel, win.parameters_panel.molecules
    entries = _all(win)
    assert [e.ident for e in entries] == [n for n, _s in MOLECULES]                      # the list's order
    assert "4 rows" in t.count.text() and "2 refused" in t.count.text()
    lines = t.table.shown()
    assert lines[2].cells[2] == "refused" and "nitrile" in lines[2].cells[3] and t.table.isColumnHidden(7)
    assert not t.side.isHidden()
    names = [ln.data.name for ln in t.groups.shown()]
    assert any("nitrile" in n for n in names) and any("amide" in n for n in names)
    t.groups.select_lines(lambda g: "amide" in g.name)
    assert [e.ident for e in t.selected()] == ["amide"]
    assert t.group_note.text()
    # done again: the same rows
    _all(win)
    assert len(p.entries) == 4
    assert p.save_coverage(str(tmp_path / "coverage.csv"))
    rows = list(csv.reader((tmp_path / "coverage.csv").read_text(encoding="utf-8-sig").splitlines()))
    assert len(rows) == 5 and any("nitrile" in c for c in rows[3])
    # the Table dock's keys copy here too
    t.table.select_lines(lambda e: e.ident == "hexane")
    QTest.keyClick(t.table, Qt.Key.Key_C, Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.ShiftModifier)
    copied = _app().clipboard().text().splitlines()
    assert len(copied) == 2 and copied[0].startswith("Molecule\t") and copied[1].startswith("hexane\t")
    t.remove_btn.click()
    assert [e.ident for e in p.entries] == ["ether", "nitrile", "amide"] and win.model.row("hexane") is not None


def test_a_parameter_marks_its_atoms(win):
    from quantabench.gui.forcefield_tables import ATOMS

    p, t = win.forcefield_panel, win.parameters_panel
    tab = t.parameters
    t.setCurrentWidget(tab)
    e = _select(win, "ether")
    heads = [tab.tree.topLevelItem(i) for i in range(tab.tree.topLevelItemCount())]
    assert [h.text(0) for h in heads] == ["Lennard-Jones", "Charge", "Bond", "Angle", "Torsion"]
    torsion = next(it for i in range(heads[-1].childCount()) if (it := heads[-1].child(i)).childCount())
    one = torsion.child(0)
    tab.tree.setCurrentItem(one)
    atoms = one.data(0, ATOMS)[0]
    assert win.selection.atoms == atoms and "dihedral" in win.measure_label.text()       # numbered as the views number them
    # kJ/mol unless the settings say otherwise
    assert "kJ/mol" in heads[0].child(0).text(2)
    # only what is not published
    tab.odd.setChecked(True)
    assert [tab.tree.topLevelItem(i).text(0) for i in range(tab.tree.topLevelItemCount())] == ["Torsion"]
    tab.odd.setChecked(False)
    # only what the atoms picked in a view take part in: the C-O bond
    o = e.tm.elements.index("O")
    c = next(j if i == o else i for i, j, _t in e.tm.bonds if o in (i, j))
    tab.near.setChecked(True)
    win.selection.select([o, c])
    heads = {it.text(0): it for i in range(tab.tree.topLevelItemCount()) if (it := tab.tree.topLevelItem(i))}
    assert heads["Bond"].text(1) == "1" and heads["Lennard-Jones"].text(1) == "2"
    want = sum({o, c} <= {i, j, k, m} for i, j, k, m, _t in e.tm.dihedrals)
    assert heads["Torsion"].text(1) == str(want)
    tab.near.setChecked(False)
    # a molecule picked in the table comes into the views
    _all(win)
    t.molecules.table.setCurrentIndex(t.molecules.table.proxy.index(0, 0))
    assert p.current.ident == "hexane" and win.mol_list.current_id() == "hexane" and p.mapping() is not None


def test_two_force_fields_side_by_side(win, tmp_path):
    from dataclasses import replace

    p, t = win.forcefield_panel, win.parameters_panel
    _select(win, "ether")
    base = p.choice()
    for ether in ("black2017", "refit2026"):
        p.set_choice(replace(base, ff="oplsaa-pf", ether_torsions=ether))
        _wait(lambda: p._glance is None)
        assert p.type_selected() and _wait(lambda: p.worker is None)
    assert [e.choice.ether_torsions for e in p.entries if e.ident == "ether"] == ["black2017", "refit2026"]
    t.molecules.table.select_lines(lambda e: e.ident == "ether")
    t.setCurrentWidget(t.compare)
    c = t.compare
    assert c.comparison.by == "atoms" and len(c.comparison.headings) == 2 and "2 selected rows" in c.count.text()
    c.show_box.setCurrentIndex(c.show_box.findData("differ"))
    assert c.rows and {r.kind for r in c.rows} == {"dihedral"}
    # a click on a value marks its atoms
    win.selection.clear()
    c._on_cell(c.table.proxy.index(1, 2))                          # below the row of grades
    assert len(win.selection.atoms) >= 4 and p.current is c.entries[0]
    assert p.save_comparison(c, str(tmp_path / "ff.csv")) and p.save_comparison(c, str(tmp_path / "ff.md"))
    assert (tmp_path / "ff.csv").read_text(encoding="utf-8").count("\n") == len(c.rows) + 1
    assert "|---" in (tmp_path / "ff.md").read_text(encoding="utf-8")


def test_folders_reports_and_the_way_to_simulate(win, tmp_path):
    p = win.forcefield_panel
    _select(win, "ether")
    files = p.save_report(str(tmp_path / "ether_report"))
    assert "ff_report.md" in [f.name for f in files]
    assert p.save_template(str(tmp_path / "t.json")) and "dihedrals" in json.loads((tmp_path / "t.json").read_text(encoding="utf-8"))
    p.clear()
    assert not p.entries and p.current is None
    # the folder holds its own molecule, shown in its own geometry and not as the list's
    _select(win, "hexane")
    assert p.add_folders([str(tmp_path / "ether_report")]) == 1 and p.add_folders([str(tmp_path / "ether_report")]) == 0
    assert p.current.origin and win.shown_mol.GetNumAtoms() == 15 and win._shown_key is None
    assert p.add_folders([str(tmp_path / "nothing")]) == 0 and "nothing" in p.message.text()
    assert p.use_in_simulate()
    ch = win.simulate_panel.read_form()
    assert win.workspaces.current == "simulate" and ch.smiles == ETHER
    assert _wait(lambda: win.shown_mol.GetNumAtoms() == 20)                               # the list's molecule is back in the views


def test_settings_before_the_page_was_ever_looked_at(win):
    """OK in Settings fills every table again, also one that was never open."""
    win.apply_display()
    win.parameters_panel.refresh_units()


def test_clicks_in_the_molecules_table(win):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    p, t = win.forcefield_panel, win.parameters_panel.molecules
    _all(win)

    def click(name, key=Qt.KeyboardModifier.NoModifier):
        r = [ln.data.ident for ln in t.table.shown()].index(name)
        QTest.mouseClick(t.table.viewport(), Qt.MouseButton.LeftButton, key, t.table.visualRect(t.table.proxy.index(r, 0)).center())

    click("ether")
    assert p.current.ident == "ether" and win.mol_list.current_id() == "ether"
    _select(win, "hexane")
    assert [e.ident for e in t.selected()] == ["hexane"]                   # the row of what the dock and the views show
    click("ether")                                                         # the row that was clicked last, again
    assert p.current.ident == "ether" and win.mol_list.current_id() == "ether"
    click("hexane", Qt.KeyboardModifier.ControlModifier)
    assert {e.ident for e in t.selected()} == {"ether", "hexane"} and p.current.ident == "hexane"


def test_shift_and_the_arrow_keys_start_at_the_highlighted_row(win):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    t = win.parameters_panel.molecules
    _all(win)
    _click(t.table, _row(t.table, "hexane"))
    _select(win, "ether")
    _click(t.table, _row(t.table, "amide"), Qt.KeyboardModifier.ShiftModifier)
    assert [e.ident for e in t.selected()] == ["ether", "nitrile", "amide"]
    _click(t.table, _row(t.table, "hexane"))
    _select(win, "nitrile")
    QTest.keyClick(t.table, Qt.Key.Key_Down)
    assert [e.ident for e in t.selected()] == ["amide"] and win.mol_list.current_id() == "amide"


def test_a_group_keeps_its_molecule_selected_while_others_come(win, monkeypatch):
    from quantabench.chem.inputs import MoleculeInput

    p, t = win.forcefield_panel, win.parameters_panel.molecules
    _select(win, "hexane")
    _all(win)
    p.clear()
    win.add_inputs([MoleculeInput(id=f"alkane_{n}", smiles="C" * n, name=f"alkane_{n}") for n in range(4, 9)])
    _select(win, "hexane")
    _slow(monkeypatch, 0.1)
    assert p.type_all() and _wait(lambda: any(e.ident == "alkane_4" for e in p.entries))
    _click(t.groups, _row(t.groups, "nitrile"))
    assert [e.ident for e in t.selected()] == ["nitrile"]
    assert _wait(lambda: p.worker is None) and p.current.ident == "hexane"
    assert [e.ident for e in t.selected()] == ["nitrile"]                 # Remove would take this one, not the current molecule


def test_a_molecule_that_was_built_in_another_form(win):
    """An acid is built as its anion and typed as it is written: the views change only when a parameter is marked, and go back."""
    t = win.parameters_panel
    _add_built(win, "acid", "OC(=O)CCC", built="[O-]C(=O)CCC")
    _choose(win, ff="oplsaa-any")
    built, drawn = win.shown_mol, []
    show = win.viewer.show_rdkit
    win.viewer.show_rdkit = lambda mol, *a, **k: (drawn.append(mol.GetNumAtoms()), show(mol, *a, **k))[1]
    # a tab is no reason to change the views
    win.playback.set_index(1, emit=True)
    drawn.clear()
    win.selection.select([0, 1])
    for tab in (t.compare, t.published, t.parameters):
        t.setCurrentWidget(tab)
    assert win.shown_mol is built and not drawn and list(win.selection.atoms) == [0, 1] and win.playback.count() == 3
    # one line after the other: each stays the selected one, and the typed form is drawn once
    tree = t.parameters.tree
    kinds = [tree.topLevelItem(i) for i in range(tree.topLevelItemCount())]
    torsions = next(k for k in kinds if "orsion" in k.text(0))
    for i in (2, 0, 3):
        item = torsions.child(i)
        want = item.text(0), item.text(1)
        tree.scrollToItem(item)
        _click(tree, tree.indexFromItem(item))
        now = tree.currentItem()
        assert now is not None and (now.text(0), now.text(1)) == want and now.isSelected()
    assert drawn == [14] and win.shown_mol is not built and win.playback.count() == 0
    t.setCurrentWidget(t.compare)
    assert drawn == [14]
    # a click on it in the list brings the conformers back
    _click(win.mol_list, win.mol_list.currentIndex())
    assert win.shown_mol is built and win.playback.count() == 3


def test_a_refused_row_is_the_lists_molecule_too(win):
    p, t = win.forcefield_panel, win.parameters_panel
    _all(win)
    _select(win, "hexane")
    _click(t.molecules.table, _row(t.molecules.table, "nitrile"))
    assert p.current.ident == "nitrile" and win.mol_list.current_id() == "nitrile"
    win.parameters_dock.setFloating(True)
    win.parameters_dock.setFloating(False)
    assert p.current.ident == "nitrile"


def test_what_was_picked_stays_when_the_docks_come_back(win):
    p = win.forcefield_panel
    _select(win, "ether")
    for ether in ("black2017", "refit2026"):
        _choose(win, ff="oplsaa-pf", ether_torsions=ether)
        assert p.type_selected() and _wait(lambda: p.worker is None)
    first = p.entries[0]
    p.set_current(first, show=True)
    for d in (win.parameters_dock, win.forcefield_dock):
        d.setFloating(True)
        d.setFloating(False)
        d.hide()
        d.show()
    assert p.current is first
    # the list moved on meanwhile
    win.set_workspace("build")
    win.mol_list.select_id("hexane")
    win.set_workspace("forcefields")
    assert _wait(lambda: p.current.ident == "hexane")


def test_an_edited_overrides_file_is_read_again(win, tmp_path):
    p = win.forcefield_panel
    _select(win, "ether")
    path = tmp_path / "o.json"

    def write(epsilon, t):
        path.write_text(json.dumps({"lj": {"pfpe_965": {"epsilon": epsilon, "sigma": 2.95}}, "source": "made up"}), encoding="utf-8")
        os.utime(path, (t, t))

    write(0.066, 1_000_000)
    e = _choose(win, overrides_file=str(path))
    assert e.tm.lj_types["pfpe_965"].epsilon == 0.066
    write(0.099, 2_000_000)
    p.overrides_edit.editingFinished.emit()
    assert _wait(lambda: p.current.tm.lj_types["pfpe_965"].epsilon == 0.099)
    assert [x.ident for x in p.entries].count("ether") == 1


def test_a_list_that_moved_on(win):
    """The list, the form and the project may change while molecules get their parameters."""
    p = win.forcefield_panel
    _select(win, "amide")
    assert p.type_ids(["hexane", "ether"])
    _select(win, "nitrile")
    assert _wait(lambda: p.worker is None and p._glance is None) and p.current.ident == "nitrile"
    # another structure under the same name: the rows of the old one go, whatever their force field
    _select(win, "hexane")
    _choose(win, ff="oplsaa-any")
    assert p.type_selected() and _wait(lambda: p.worker is None) and [e.ident for e in p.entries].count("hexane") == 2
    win.model.row("hexane").smiles = "CCCCCCC"
    p._look_at_selected()
    assert _wait(lambda: p.current is not None and p.current.smiles == "CCCCCCC") and [e.smiles for e in p.entries if e.ident == "hexane"] == ["CCCCCCC"]
    # another project
    assert p.type_all()
    win.project._reset()
    assert _wait(lambda: p.worker is None) and not p.entries and p.current is None and win.shown_mol is None


def test_a_molecule_that_was_replaced_while_it_was_typed(win, monkeypatch):
    from quantabench.chem.inputs import MoleculeInput

    p = win.forcefield_panel
    _slow(monkeypatch, 0.3)
    _select(win, "hexane")
    assert p.type_ids(["ether", "hexane"])
    win.model.row("hexane").smiles = "CCCCCCC"                              # as the Model Kit's Replace does
    p._look_at_selected()
    assert _wait(lambda: p.current is not None and p.current.smiles == "CCCCCCC")
    assert _wait(lambda: p.worker is None) and p.current.smiles == "CCCCCCC"
    assert [e.smiles for e in p.entries if e.ident == "hexane"] == ["CCCCCCC"]
    # the same name in another project
    assert p.type_ids(["hexane"])
    win.project._reset()
    win.add_inputs([MoleculeInput(id="hexane", smiles="c1ccccc1", name="hexane")])
    _select(win, "hexane")
    assert _wait(lambda: p.worker is None and p._glance is None) and [e.smiles for e in p.entries] == ["c1ccccc1"] and p.current.smiles == "c1ccccc1"


def test_a_folders_molecule_that_was_picked_stays(win, tmp_path, monkeypatch):
    from quantabench.md import ff_any as A

    p, t = win.forcefield_panel, win.parameters_panel
    A.write_folder(FC.type_one("CC(=O)N(C)C", choice=FC.Choice(ff="oplsaa-any", charges="published")).tm, tmp_path / "dma")
    _slow(monkeypatch, 0.1)
    _select(win, "hexane")
    # molecules that are done meanwhile do not take its place
    assert p.type_all() and p.add_folders([str(tmp_path / "dma")]) == 1
    e = p.current
    assert e.origin and win.shown_mol.GetNumAtoms() == 15
    assert _wait(lambda: p.worker is None and p._glance is None) and p.current is e and win.shown_mol.GetNumAtoms() == 15
    # nor does a dock that is popped out over a scan's geometry
    t.setCurrentWidget(t.fits)
    assert _wait(lambda: t.fits.scan is not None) and t.fits.show_geometry(0)
    win.parameters_dock.setFloating(True)
    win.parameters_dock.setFloating(False)
    assert p.current is e
    t.setCurrentWidget(t.parameters)
    assert win.shown_mol.GetNumAtoms() == 15 and p.mapping() is not None
    # an empty list: it is in the views again after another workspace
    win.project._reset()
    assert p.add_folders([str(tmp_path / "dma")]) == 1
    win.set_workspace("build")
    assert _wait(lambda: win.shown_mol is None)
    win.set_workspace("forcefields")
    assert _wait(lambda: win.shown_mol is not None) and win.shown_mol.GetNumAtoms() == 15 and p.current.origin


def _folder(tmp_path, name="dma"):
    """A folder with dimethylacetamide as ``ff build`` leaves it: 15 atoms."""
    from quantabench.md import ff_any as A

    A.write_folder(FC.type_one("CC(=O)N(C)C", name, choice=FC.Choice(ff="oplsaa-any", charges="published")).tm, tmp_path / name)
    return str(tmp_path / name)


def _agree(w):
    """The dock, the highlighted row, the list, the views and the status bar are about one molecule, which Simulate would get. Returns it."""
    p, t = w.forcefield_panel, w.parameters_panel.molecules
    e = p.current
    assert e is not None and e.name in p.title.text() and [x is e for x in t.selected()] == [True]
    assert t.table.line_at(t.table.currentIndex()).data is e
    if w.model.row(e.ident) is not None and not e.origin:
        assert w.mol_list.current_id() == e.ident
    else:
        assert w.structure_shown() and p._own[0] is e
    assert e.tm is None or p.mapping() is not None
    assert (e.ident if e.ident and not w.structure_shown() else e.name) in w.mol_status.text()
    return e


def test_a_row_picked_right_after_a_click_in_the_list_stays(win, tmp_path, monkeypatch):
    """Typing the molecule that was clicked in the list ends after the pick: it must not come back, above all not in Simulate."""
    p, t = win.forcefield_panel, win.parameters_panel
    assert p.add_folders([_folder(tmp_path)]) == 1
    e = p.current
    _slow(monkeypatch, 0.3)
    for ident in ("ether", "hexane"):
        win.mol_list.scrollTo(_in_list(win, ident))
        _click(win.mol_list, _in_list(win, ident))
        assert p._glance is not None and win.mol_list.current_id() == ident
        _click(t.molecules.table, _row(t.molecules.table, "dma"))
        assert _wait(lambda: p._glance is None) and not _wait(lambda: p._glance is not None, 0.2)
        assert _agree(win) is e
    assert p.use_in_simulate() and win.simulate_panel.read_form().ff == "oplsaa-any"


def test_the_list_and_the_form_take_the_page_back(win, tmp_path):
    """After a folder's molecule: another force field, the buttons, and Clear."""
    p = win.forcefield_panel
    folder = _folder(tmp_path)
    _select(win, "hexane")
    for step in (lambda: _choose(win, ff="oplsaa-any"), p.type_all, p.type_selected):
        p.remove([e for e in p.entries if e.origin])
        assert p.add_folders([folder]) == 1 and _agree(win).origin
        step()
        assert _wait(lambda: p.worker is None and p._glance is None) and _agree(win).ident == "hexane"
    p.remove([e for e in p.entries if e.origin])
    assert p.add_folders([folder]) == 1
    p.clear()
    assert p.current is None and win.shown_mol.GetNumAtoms() == 20 and "hexane" in win.mol_status.text()


def test_a_value_clicked_in_compare_stays_and_so_do_its_rows(win, tmp_path, monkeypatch):
    from PySide6.QtCore import Qt

    p, t = win.forcefield_panel, win.parameters_panel
    _all(win)
    assert p.add_folders([_folder(tmp_path)]) == 1
    _select(win, "nitrile")
    table = t.molecules.table
    _click(table, _row(table, "hexane"))
    _click(table, _row(table, "dma"), Qt.KeyboardModifier.ControlModifier)
    _select(win, "nitrile")
    _slow(monkeypatch, 0.1)
    assert p.type_all()
    t.setCurrentWidget(t.compare)
    assert _wait(lambda: len(t.compare.entries) == 2)
    row = next(i for i, ln in enumerate(t.compare.table.shown()) if ln.data is not None and ln.data.cells[1] is not None)
    ix = t.compare.table.proxy.index(row, 3)
    t.compare.table.scrollTo(ix)
    _click(t.compare.table, ix)
    marked = list(win.selection.atoms)
    assert p.current.origin and marked and win.shown_mol.GetNumAtoms() == 15
    assert _wait(lambda: p.worker is None) and p.current.origin and list(win.selection.atoms) == marked
    # both rows are still the ones compared, though hexane has new parameters
    assert [e.name for e in t.molecules.selected()] == ["hexane", "dma"] and all(any(x is e for x in p.entries) for e in t.molecules.selected())


def test_the_arrow_keys_after_the_table_was_filled_again(win):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    t = win.parameters_panel.molecules
    _all(win)
    _click(t.table, _row(t.table, "nitrile"))
    _all(win)
    assert _agree(win).ident == "nitrile"
    QTest.keyClick(t.table, Qt.Key.Key_Down)
    assert _agree(win).ident == "amide"
    _all(win)
    _click(t.table, _row(t.table, "nitrile"), Qt.KeyboardModifier.ShiftModifier)
    assert [e.ident for e in t.selected()] == ["nitrile", "amide"]


def test_a_picked_molecule_comes_back_after_others_had_the_views(win, tmp_path):
    """A run that ends, a Model Kit edit and the Surface Builder show the list's molecule for a moment."""
    p, t = win.forcefield_panel, win.parameters_panel
    _add_built(win, "built", "CCCCCC")
    assert p.add_folders([_folder(tmp_path)]) == 1
    e = _agree(win)
    win._shown_key = None                                       # as when a run gives this molecule its result
    win._on_molecule_selected()
    assert _agree(win) is e
    assert win.model_kit.edit_selected() and win.model_kit.active
    win.model_kit.close_edit()
    assert _agree(win) is e
    win._surface_preview, win._shown_key, win.shown_mol = True, None, None
    win._surface_dialog_closed()
    assert _wait(lambda: win.structure_shown()) and _agree(win) is e
    # picked while an edit has the views: the list follows at once, the views when it ends
    assert win.model_kit.edit_selected() and win.mol_list.current_id() == "built"
    other = FC.type_one("CCO", "ethanol", ident="hexane")
    win.model.row("hexane").smiles = "CCO"
    p.add([other])
    _click(t.molecules.table, _row(t.molecules.table, "hexane"))
    assert p.current is other and win.mol_list.current_id() == "hexane"
    win.model_kit.close_edit()
    assert p.current is other and win.mol_list.current_id() == "hexane" and p.mapping() is not None


def test_an_acid_read_from_its_folder(win, tmp_path):
    """The views wait for a result that is being read, then show the form that was typed."""
    from quantabench.chem import export

    p, t = win.forcefield_panel, win.parameters_panel
    _add_built(win, "acid", "OC(=O)CCC", built="[O-]C(=O)CCC")
    _choose(win, ff="oplsaa-any")
    export.write_molecule(win.results.pinned["acid"], tmp_path / "acid", export.DEFAULT_FORMATS)
    _select(win, "hexane")
    win.results.discard("acid")
    win.model.update("acid", folder=str(tmp_path / "acid"))
    _click(t.molecules.table, _row(t.molecules.table, "acid"))
    assert win._loading == "acid" and p.current.ident == "acid"
    p.mark([0, 1])
    assert _wait(lambda: win._loading is None and win.shown_mol.GetNumAtoms() == 14)
    assert _agree(win).ident == "acid" and len(win.selection.atoms) == 2


def test_rows_of_a_structure_that_is_gone(win):
    """Replace while a program's force field waits for its button: no row with the old structure is left to pick."""
    p = win.forcefield_panel
    _select(win, "hexane")
    _all(win)
    p.ff_box.setCurrentIndex(p.ff_box.findData("gaff2"))
    win.model.row("hexane").smiles = "CCCCCCC"
    win.mol_list.currentIdChanged.emit("hexane")
    assert "hexane" not in [e.ident for e in p.entries] and len(p.entries) == 3


def test_an_emptied_list(win):
    p = win.forcefield_panel
    _select(win, "ether")
    win.clear_all()
    assert _wait(lambda: win.structure_shown()) and _agree(win).ident == "ether" and "0 molecules" in win.mol_status.text()
    p.clear()
    assert win.shown_mol is None and win.mol_status.text() == "0 molecules"


def test_the_selected_line_stays_when_the_table_is_filled_again(win):
    t = win.parameters_panel
    _select(win, "hexane")
    t.setCurrentWidget(t.parameters)
    tree = t.parameters.tree
    line = tree.topLevelItem(tree.topLevelItemCount() - 1).child(1)
    tree.setCurrentItem(line)
    want = line.text(0), line.text(1)
    t.refresh_units()
    assert (tree.currentItem().text(0), tree.currentItem().text(1)) == want and tree.currentItem().isSelected()
    _select(win, "ether")
    assert tree.currentItem() is None or tree.currentItem().text(0) != want[0]


def test_back_from_the_geometry_of_a_scan_of_the_same_molecule(win):
    p, t = win.forcefield_panel, win.parameters_panel
    t.setCurrentWidget(t.fits)
    assert _wait(lambda: t.fits.scan is not None)
    _add_built(win, "scanned", t.fits.scan.smiles)
    built = win.shown_mol
    for back in (lambda: _click(win.mol_list, win.mol_list.currentIndex()), lambda: t.setCurrentWidget(t.parameters)):
        assert t.fits.show_geometry(0) and win.shown_mol is not built and p.mapping() is not None
        back()
        assert win.shown_mol is built and win.playback.count() == 3


def test_a_run_folder_beside_the_list(win, tmp_path):
    """What the views, the playback bar and Simulate have while a folder's molecule is shown, and the way back."""
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    from quantabench.md import ff_any as A
    from quantabench.md import water as W

    p, t = win.forcefield_panel, win.parameters_panel
    _add_built(win, "built", "CCCCCC")
    assert win.playback.count() == 3 and win.shown_mol.GetNumConformers() == 3
    tm = FC.type_one("CC(=O)N(C)C", choice=FC.Choice(ff="oplsaa-any", charges="published")).tm
    A.write_folder(tm, tmp_path / "runs" / "dma")
    (tmp_path / "runs" / "cut_off").mkdir()
    (tmp_path / "runs" / "cut_off" / "molecule.json").write_text("{", encoding="utf-8")
    assert p.add_folders([str(tmp_path / "runs")]) == 1 and "cut_off" in p.message.text()
    assert win.shown_mol.GetNumAtoms() == 15 and win.playback.count() == 0 and win._shown_res is None
    assert "dma" in win.mol_status.text() and "conformer" not in win.mol_status.text()
    assert "from dma" in p.title.text() and p.title.toolTip().endswith("dma") and not t.molecules.table.isColumnHidden(7)
    # charge labels are this molecule's own
    seen = []
    win.viewer2d.set_options, keep = lambda **k: seen.append(k["charges"]), win.viewer2d.set_options
    win._on_label_mode()
    win.viewer2d.set_options = keep
    assert win._structure[1] is tm.charges or list(win._structure[1]) == pytest.approx(list(tm.charges))
    # a click on the molecule that is selected already
    ix = win.mol_list.currentIndex()
    QTest.mouseClick(win.mol_list.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, win.mol_list.visualRect(ix).center())
    assert _wait(lambda: p.current is not None and p.current.ident == "built") and win.playback.count() == 3 and win.shown_mol.GetNumAtoms() == 20
    # Simulate gets the force field the folder was made with
    p.set_current(next(e for e in p.entries if e.origin), show=True)
    assert p.simulate_btn.isEnabled() and p.use_in_simulate()
    ch = win.simulate_panel.read_form()
    assert (ch.ff, ch.ff_charges) == ("oplsaa-any", "published")
    win.set_workspace("forcefields")
    # charges Simulate has no choice for are not swapped for others
    from dataclasses import replace

    e = p.current
    p._forget(e)
    p.add([replace(e, choice=replace(e.choice, charges="cm5x1.2"))])
    p.set_current(p.entries[-1])
    assert not p.use_in_simulate() and "cm5x1.2" in p.message.text() and win.workspaces.current == "forcefields"
    # water with a charge site: no element, and nothing Simulate takes as a molecule
    w = W.model("tip4p2005").typed()
    e = FC.Entry("water", w.smiles, w, origin=str(tmp_path / "slab"))
    p.add([e])
    p.set_current(e, show=True)
    assert p.mapping() == [0, 1, 2, 3] and not p.simulate_btn.isEnabled() and "water" in p.simulate_btn.toolTip()
    # Remove gives the views back
    p.clear()
    assert win.shown_mol.GetNumAtoms() == 20 and win.playback.count() == 3


def test_published_values(win):
    t = win.parameters_panel
    tab = t.published
    t.setCurrentWidget(tab)
    assert _wait(lambda: tab.values) and tab.table.proxy.rowCount() == len(tab.values)
    tab.find.setText("watkins")
    assert _wait(lambda: 0 < tab.table.proxy.rowCount() < len(tab.values))
    tab.kind.setCurrentIndex(tab.kind.findData("lj"))
    assert {ln.cells[0] for ln in tab.table.shown()} == {"Lennard-Jones"}


def test_a_scan_with_its_curves(win, tmp_path):
    t = win.parameters_panel
    tab = t.fits
    t.setCurrentWidget(tab)
    assert _wait(lambda: tab._running is None and len(tab.shown()) == 2, 60)
    rms = {s.ether_torsions: prof.rms for s, prof in tab.shown()}
    assert rms["refit2026"] < 0.3 < 1.0 < rms["black2017"]
    assert tab.sets.shown()[0].cells[1] == f"{4.184 * rms['black2017']:.2f}"                 # kJ/mol
    assert "+φ and -φ differ" in tab.status.text() and "published (black2017): " in tab.status.text()       # what TP.remarks has to say
    # one more, with an option that only the curve can tell; asked for again it is there already
    p = win.forcefield_panel
    p.set_choice(FC.Choice(ff="oplsaa-pf", ether_torsions="refit2026", fccf_torsion="wj2001"))
    assert tab.add_chosen() and _wait(lambda: tab._running is None, 60) and len(tab.shown()) == 3
    assert tab.shown()[2][0].fccf_torsion == "wj2001" and not tab.add_chosen() and "already" in tab.status.text()
    tab.reset_curves()
    assert len(tab.shown()) == 2
    # a point shows its geometry with the torsion marked
    assert tab.show_geometry(0) and win.selection.atoms == list(tab.scan.torsion)
    assert win.shown_mol.GetNumAtoms() == len(tab.scan.elements)
    bad = tmp_path / "bad.json"
    bad.write_text("{}", encoding="utf-8")
    assert not tab.open_scan(str(bad)) and tab.status.text()
    # leaving the page brings the list's molecule back
    win.set_workspace("build")
    assert win._shown_key is None and _wait(lambda: win._shown_key is not None and win._shown_key[0] == "amide", 5)


def test_curves_follow_the_files(win, tmp_path, monkeypatch):
    """A scan file and an overrides file that were edited, two files of one name, and a unit too large for a torsion."""
    from types import SimpleNamespace

    from quantabench.md import torsion_profile as TP

    calls = []

    def quick(scan, s, step=10.0, stop=None):
        """A flat curve as high as the overrides file says; the real ones take seconds and have their own tests."""
        import numpy as np

        v = json.loads(open(s.overrides_file, encoding="utf-8").read())["v"] if s.overrides_file else 1.0
        calls.append(s.label)
        phi, there = list(range(-180, 181, 60)), len(scan.phi)
        return SimpleNamespace(label=s.label, phi=phi, energy=np.full(len(phi), v), at_reference=np.full(there, v), rms=v, worst=v, highest=v, terms=[])

    monkeypatch.setattr(TP, "profile", quick)
    monkeypatch.setattr(TP, "remarks", lambda scan, p, unit: [])
    p, t = win.forcefield_panel, win.parameters_panel
    monkeypatch.setattr(p, "_check_overrides", lambda: True)
    tab = t.fits
    t.setCurrentWidget(tab)

    def done():
        return _wait(lambda: tab._running is None)

    assert done() and len(calls) == 2
    # the scan file, edited and opened again: with fewer points
    s = tab.files[0].scans["A"]
    path = tmp_path / "mine.json"

    def write(n):
        path.write_text(json.dumps({"level": "made up", "scans": {"mine": {
            "smiles": s.smiles, "torsion": list(s.torsion), "phi": list(s.phi)[:n], "energy_kcal": [float(x) for x in s.energy][:n],
            "elements": list(s.elements), "xyz": [[[float(c) for c in a] for a in g] for g in s.xyz][:n]}}}), encoding="utf-8")

    write(len(s.phi))
    assert tab.open_scan(str(path)) and done() and len(calls) == 4 and tab.files[0].scans.get("A") is s
    write(len(s.phi) - 2)
    assert tab.open_scan(str(path)) and done() and len(calls) == 6 and len(tab.shown()) == 2
    assert "gives the same curve as" in tab.status.text()
    # an overrides file, edited and added again; another one of the same name
    files = [tmp_path / d / "298K.overrides.json" for d in ("round1", "round2")]
    for i, f in enumerate(files):
        f.parent.mkdir()
        f.write_text(json.dumps({"v": 2.0 + i}), encoding="utf-8")
        os.utime(f, (1_000_000, 1_000_000))
    p.set_choice(FC.Choice(overrides_file=str(files[0])))
    assert tab.add_chosen() and done() and not tab.add_chosen() and "already" in tab.status.text()
    files[0].write_text(json.dumps({"v": 5.0}), encoding="utf-8")
    os.utime(files[0], (2_000_000, 2_000_000))
    assert tab.add_chosen() and done() and [prof.rms for _s, prof in tab.shown()] == [1.0, 1.0, 5.0]
    p.set_choice(FC.Choice(overrides_file=str(files[1])))
    assert tab.add_chosen() and done() and "round2" in tab.shown()[3][0].label and len({x.label for x, _p in tab.shown()}) == 4
    # edited once more: a change of theme computes that curve again, and a figure is not saved without it
    files[0].write_text(json.dumps({"v": 7.0}), encoding="utf-8")
    os.utime(files[0], (3_000_000, 3_000_000))
    assert not tab.save_figure(str(tmp_path / "early.png")) and "still being computed" in tab.status.text() and done()
    assert not (tmp_path / "early.png").exists() and [prof.rms for _s, prof in tab.shown()] == [1.0, 1.0, 7.0, 3.0]
    files[0].write_text(json.dumps({"v": 8.0}), encoding="utf-8")
    os.utime(files[0], (4_000_000, 4_000_000))
    from PySide6.QtCore import QEvent
    from PySide6.QtWidgets import QApplication

    QApplication.sendEvent(tab, QEvent(QEvent.Type.PaletteChange))
    assert done() and [prof.rms for _s, prof in tab.shown()] == [1.0, 1.0, 8.0, 3.0]
    # hartree: a torsion stays in kJ/mol
    monkeypatch.setattr(p, "unit", lambda: "hartree")
    win.apply_display()
    assert tab.sets.shown()[0].cells[1] == "4.18" and tab.save_figure is not None and "Computing" not in tab.status.text()
    # a folder that is no fit: the reason, and the page stays what it was
    assert not tab.open_fit(str(tmp_path)) and tab.pages.currentIndex() == 0 and tab.status.text() and not tab.status.isHidden()
    tab.reset_curves()
    assert len(tab.shown()) == 2 and "298K" not in tab.status.text()


def test_fits_to_liquids(win, tmp_path, monkeypatch):
    """What a fit found, two side by side, and its overrides file handed over. Made-up numbers; the files themselves: test_md_ff_fits."""
    from quantabench.md import ff_fits as FIT

    files = []
    for name in ("set1-a", "set1-b"):
        files.append(tmp_path / f"{name}.overrides.json")
        files[-1].write_text(json.dumps({"lj": {"opls_956": {"epsilon": 0.066, "sigma": 2.95}}, "source": "made up"}), encoding="utf-8")

    def made_up(path):
        n = 1 if "one" in str(path) else 2
        return FIT.Fit("surrogate", f"fit {n}", str(tmp_path / f"fit{n}" / FIT.SURROGATE), "Made up.", True,
                       [FIT.FitParameter("epsilon:opls_956", "kcal/mol", 0.061, 0.06 + 0.006 * n, 0.002, None, None)],
                       [FIT.FitResult("a", "density", "g/cm³", 0.8175, 0.79, 0.81 + 0.001 * n, 0.004)], [str(f) for f in files[:n]])

    monkeypatch.setattr(FIT, "read_fit", made_up)
    t, p = win.parameters_panel, win.forcefield_panel
    tab = t.fits
    t.setCurrentWidget(tab)
    assert tab.open_fit("one") and "Made up." in tab.fit_head.text()
    row, result = tab.params.shown()[0].cells, tab.results.shown()[0].cells
    assert row[:4] == ["epsilon:opls_956", "kcal/mol", "0.061", "0.066 ± 0.002"] and result[3:6] == ["0.8175", "0.7900", "0.8110 ± 0.0040"]
    tab.use_btn.click()
    assert p.choice().overrides_file == str(files[0]) and p.sec_more.is_open()
    assert tab.open_fit("two")
    tab.use_overrides(str(files[1]))                                                     # of several, the menu's choice
    assert p.choice().overrides_file == str(files[1])
    tab._show_fits([made_up("one"), made_up("two")])
    assert [c.title for c in tab.params.grid.columns][2:] == ["Before", "fit1", "fit2"] and tab.params.shown()[0].cells[4] == "0.072 ± 0.002"
    assert tab.results.shown()[0].cells[2] == "0.8175" and tab.use_btn.isHidden()
    assert tab.save_fit_table(str(tmp_path / "fits.csv")) and "fit1" in (tmp_path / "fits.csv").read_text(encoding="utf-8-sig")
