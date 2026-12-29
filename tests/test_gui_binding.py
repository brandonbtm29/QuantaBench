"""gui.binding_dialog and gui.pose_view (BIND-1), with made-up results."""

import numpy as np
import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench.chem import binding as X


def made(host: str, free: float) -> X.Binding:
    numbers = [8, 1, 1, 8, 1, 1]
    pos = np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0], [2.8, 0, 0], [3.2, 0.8, 0], [3.2, -0.8, 0]], float)
    return X.Binding(host, "water", "O", "O", (0, 0), "gfn2", "water", "alpb", numbers,
                     [X.Pose(free - 10.0, 9.0, 1.0, pos, *X.contacts(numbers, pos, 3))], [(0, 1), (0, 2), (3, 4), (3, 5)], 3)


@needs_display
def test_a_run_fills_the_table_strongest_first(monkeypatch, tmp_path):
    from quantabench.gui import binding_dialog as D

    asked, revise = [], []

    def screen(hosts, guests, setup, *, progress, should_stop, on_error, on_revised):
        asked.append((hosts, guests, setup))
        out = []
        for i, (h, f) in enumerate((("amide", 3.0), ("quaternary ammonium", -2.0))):
            progress(i + 1, 3, h)
            out.append(made(h, f))
            yield out[-1]
        on_error("mine", guests[0], ValueError("not a SMILES"))
        if revise:                                                                # a later pair found a lower shape of the molecule alone
            out[0].poses[0].energy_kcal -= 9.0
            out[0].notes.append("water alone: a lower shape turned up in the pair with X; ΔG is set against it")
            on_revised(out[0])

    monkeypatch.setattr(X, "screen", screen)
    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    app = _app()
    d = D.BindingDialog()
    try:
        assert "quaternary-ammonium" in d.hosts() and not d.copy_btn.isEnabled()
        d.compute()
        assert "Give a molecule" in d.status.text()
        d.smiles.setText("[O-]C(=O)C(F)(F)F")
        d.own.setText("mine=C[Q]; CCN")
        d.compute()
        assert _wait(app, lambda: d._stop is None and d.table.rowCount() == 2)
        assert [d.table.item(r, 0).text() for r in range(2)] == ["quaternary ammonium", "amide"]
        assert asked[0][0][-2:] == ["mine=C[Q]", "CCN"] and asked[0][2].solvent == "water"
        assert "Failed: mine: not a SMILES" in d.status.text() and "ALPB" in d.status.text()
        assert d.current().host in ("amide", "quaternary ammonium") and d.view._n_host == 3 and d.view._pairs == [(1, 3)]
        assert d.table_text().splitlines()[1].split("\t")[1] == "-2.0"
        path = tmp_path / "t.csv"
        monkeypatch.setattr(D.QFileDialog, "getSaveFileName", lambda *a, **k: (str(path), ""))
        d._save_table()
        assert path.read_text().splitlines()[1].startswith("water,quaternary ammonium,-2.0")
        revise.append(True)                                                       # numbers that change after they were shown
        d.compute()
        assert _wait(app, lambda: d._stop is None and d.table.rowCount() == 2 and d.table.item(0, 0).text() == "amide")
        assert [d.table.item(r, 1).text() for r in range(2)] == ["-6.0", "-2.0"] and len(d.results) == 2
        assert "a lower shape turned up" in d.table.item(0, 0).toolTip()
        assert d.host_note.isHidden()                                             # no cyclodextrin is ticked
        item = next(d.groups.item(i) for i in range(d.groups.count()) if d.groups.item(i).text() == "β-cyclodextrin")
        item.setCheckState(D.Qt.CheckState.Checked)
        assert not d.host_note.isHidden() and "not validated" in d.host_note.text()
        item.setCheckState(D.Qt.CheckState.Unchecked)
        assert d.host_note.isHidden()
    finally:
        d.close()


@needs_display
def test_a_failed_pose_search_is_marked(monkeypatch):
    """BIND-1i: the warning comes after the row was shown, and the results of the window's earlier runs serve for the check."""
    from quantabench.gui import binding_dialog as D

    setups = []

    def screen(hosts, guests, setup, *, progress, should_stop, on_error, on_revised):
        setups.append(setup)
        rows = [made("amide", 3.0), made("urea", -2.0)]
        yield from rows
        if len(setups) == 1:
            rows[0].missed = X.Missed("butanol", "water", 4.2, made("amide", -1.2).best)
            on_revised(rows[0])

    monkeypatch.setattr(X, "screen", screen)
    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    app = _app()
    d = D.BindingDialog()
    try:
        d.smiles.setText("O")
        d.compute()
        assert _wait(app, lambda: d._stop is None and d.table.rowCount() == 2 and "⚠" in d.table.item(1, 0).text())
        assert [d.table.item(r, 0).text() for r in range(2)] == ["urea", "⚠ amide"] and d.table.item(1, 1).text() == "3.0"      # marked, not moved
        assert "4.2 kcal/mol lower" in d.table.item(1, 0).toolTip() and not d.table.item(0, 0).toolTip()
        assert "missed a better pose for amide" in d.status.text() and "⚠ amide" in d.table_text()
        assert setups[0].pose_check and setups[0].known == ()
        first = list(d.results)
        d.pose_check.setChecked(False)
        d.compute()
        assert _wait(app, lambda: d._stop is None and len(setups) == 2 and d.table.rowCount() == 2)
        assert not setups[1].pose_check and [any(b is k for b in first) for k in setups[1].known] == [True, True]
        assert "⚠" not in d.table_text() + d.status.text()
    finally:
        d.close()


@needs_display
def test_the_drawn_pose_is_the_chosen_row(monkeypatch):
    """A stronger pair that comes in above the chosen one moves it down. The picture stays with it."""
    from quantabench.gui import binding_dialog as D

    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    _app()
    d = D.BindingDialog()
    drawn = []
    monkeypatch.setattr(d.view, "show_pose", lambda numbers, positions, *rest: drawn.append(positions))
    try:
        weak, strong = made("amide", 3.0), made("urea", -2.0)
        d.add_result(weak)
        d.add_result(strong)
        assert [b.host for b in d.results] == ["urea", "amide"]
        assert d.current() is weak and drawn[-1] is weak.best.positions
        d.table.selectRow(0)
        assert d.current() is strong and drawn[-1] is strong.best.positions
    finally:
        d.close()


@needs_display
def test_the_view_turns():
    from quantabench.gui.pose_view import PoseView

    app = _app()
    v = PoseView()
    v.resize(300, 200)
    b = made("x", 0.0)
    v.show_pose(b.numbers, b.best.positions, b.bonds, b.n_host, b.best.pairs)
    v.show()
    app.processEvents()
    first = v.grab().toImage()
    v.turn(0.8, 0.3)
    assert v._turn @ v._turn.T == pytest.approx(np.eye(3)) and v.grab().toImage() != first
    v.clear()
    v.grab()
    v.close()
