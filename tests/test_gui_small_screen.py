"""UI-14: the window fits a small screen. The bars wrap, shorten and scroll (``gui.fit``, ``gui.playback``), so that the window can be made
small enough for a 13-inch screen in every workspace, also with molecules, several computers and a running job in it."""

import json
import sys
import time

import pytest
from conftest import HAS_DISPLAY, window_size

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

#: points: a laptop's 1280 x 720, and what a MacBook Air's 1440 x 900 leaves below the menu bar and above the Dock (macOS' widgets are larger)
WIDTH, HEIGHT = 1280, 780 if sys.platform == "darwin" else 720


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=10.0):
    from PySide6.QtCore import QEvent

    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        time.sleep(0.02)
    return cond()


def _pause(seconds=0.3):
    """That long in turns of the event loop, and not by the clock: on GitHub's Mac a single redraw of the 3D view can use up all of it, and the
    layouts and timers behind it have had no turn yet."""
    app, turns = _app(), max(2, round(seconds / 0.02))

    def turn():
        nonlocal turns
        turns -= 1
        return turns < 0

    assert _wait(app, turn, 60)


def _window(tmp_path, workspace="calculate", size=(1440, 860)):
    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    window_size(w, *size)
    w.show()
    w.set_workspace(workspace)
    _pause()
    return w


def _close(app, w):
    w.close()
    assert _wait(app, lambda: w.closed)


def _built(name, smiles, n=6):
    from quantabench.chem import pipeline
    from quantabench.chem.inputs import from_smiles

    res = pipeline.run_molecule(from_smiles(smiles, id=name), pipeline.BuildConfig(
        method="mmff", max_conformers=n, refine_top=n, rmsd_threshold=0.1, xtb_properties=False, protonate=False, write_files=False, threads=1))
    assert res.status == "ok"
    return res


def _buttons(*texts):
    from PySide6.QtWidgets import QPushButton

    return [QPushButton(t) for t in texts]


# ================================================================== the pieces
def test_a_row_of_buttons_goes_on_in_a_second_row():
    from PySide6.QtWidgets import QVBoxLayout, QWidget

    from quantabench.gui.fit import WrapRow

    app = _app()
    run, stop = _buttons("Run all", "Cancel")
    row = WrapRow([], [run, stop], fill=True)
    new, review = _buttons("New job...", "Review...")
    row.insert(new)                                          # a panel puts its buttons in later, before the ones there
    row.insert(review)
    assert row.widgets() == [new, review, run, stop]
    box = QWidget()
    lay = QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.addWidget(row)
    lay.addStretch(1)
    below = _buttons("Below")[0]
    lay.addWidget(below)
    box.resize(row.sizeHint().width() + 60, 200)
    box.show()
    _pause(0.1)
    one = row.height()
    assert len({b.y() for b in row.widgets()}) == 1 and new.x() < review.x() < run.x() < stop.x()
    assert stop.geometry().right() >= row.width() - 8        # filled: the row's buttons share its width
    box.resize(row.minimumSizeHint().width() * 2 + 30, 200)  # room for two
    assert _wait(app, lambda: row.height() > one)
    assert new.y() == review.y() < run.y() == stop.y() and new.x() == run.x()
    assert all(row.rect().contains(b.geometry()) for b in row.widgets()), (row.rect(), [b.geometry() for b in row.widgets()])
    run.setText("Run all, with a much longer text")           # and it follows its widgets
    assert _wait(app, lambda: stop.y() > run.y() > new.y() and row.rect().contains(stop.geometry()))
    review.hide()
    run.hide()
    assert _wait(app, lambda: new.y() == stop.y())
    chain, x = [], new                                         # Tab goes through them as they stand, and then on to what is below
    for _ in range(4):
        x = x.nextInFocusChain()
        chain.append(x)
    assert chain == [review, run, stop, below]
    box.close()


def test_a_part_scrolls_only_where_it_does_not_fit():
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QLabel, QListWidget, QVBoxLayout, QWidget

    from quantabench.gui.fit import ShortScroll

    app = _app()
    text = QLabel("\n".join(f"line {i}" for i in range(12)))
    part = ShortScroll(text, least=40)
    box = QWidget()
    lay = QVBoxLayout(box)
    items = QListWidget()
    lay.addWidget(items)
    lay.addWidget(part)
    full = text.sizeHint().height()
    box.resize(300, full + 400)
    box.show()
    assert _wait(app, lambda: part.height() == full)          # its full height, and the list has the rest
    assert not part.verticalScrollBar().isVisible() and items.height() > 300
    box.resize(300, box.minimumSizeHint().height())
    assert _wait(app, lambda: part.verticalScrollBar().isVisible())
    assert 40 <= part.height() < full
    assert part.focusPolicy() == Qt.FocusPolicy.TabFocus       # it can be read with the keyboard
    box.resize(300, full + 400)
    assert _wait(app, lambda: not part.verticalScrollBar().isVisible())
    assert part.focusPolicy() == Qt.FocusPolicy.NoFocus
    text.setText("one line")                                  # it follows its text, also without another resize
    assert _wait(app, lambda: part.height() == text.sizeHint().height())
    text.hide()                                                # nothing to show: no room for it
    assert _wait(app, lambda: not part.isVisible() and items.height() >= lay.contentsRect().height() - 2), (items.geometry(), lay.contentsRect())
    text.show()
    assert _wait(app, lambda: part.isVisible() and part.height() == text.sizeHint().height())
    box.close()


def test_a_panel_scrolls_only_below_the_least_height_of_its_lists():
    """A panel with a list and a text of several lines: the list gets smaller first (Qt alone would keep the height it likes best)."""
    from PySide6.QtWidgets import QLabel, QListWidget, QVBoxLayout, QWidget

    from quantabench.gui.fit import ShortScroll, least_height

    app = _app()
    panel = QWidget()
    lay = QVBoxLayout(panel)
    note = QLabel("a text that goes on in a second and a third line where the panel is narrow " * 2)
    note.setWordWrap(True)
    items = QListWidget()
    items.setMinimumHeight(48)
    lay.addWidget(note)
    lay.addWidget(items)
    part = ShortScroll(panel, least=60, grows=True)
    part.resize(260, 600)
    part.show()
    _pause(0.1)
    least = least_height(panel, 260)
    assert panel.height() == 600 and items.height() > 300 and part.verticalScrollBar().maximum() == 0
    assert least >= note.heightForWidth(items.width()) + 48 and least < panel.heightForWidth(260)
    part.resize(260, least + 2)                                # lower than Qt's preferred height, and nothing scrolls yet
    assert _wait(app, lambda: panel.height() == least + 2 and items.height() <= 60)
    assert part.verticalScrollBar().maximum() == 0
    part.resize(260, least - 30)
    assert _wait(app, lambda: part.verticalScrollBar().maximum() > 0) and items.height() >= 48
    part.close()


def test_the_status_bar_keeps_room_for_messages():
    """The permanent texts are whole where there is room; where there is not, the first one gets shorter, and a message still has its part."""
    from PySide6.QtWidgets import QStatusBar

    from quantabench.gui.fit import StatusText, StatusTexts

    app = _app()
    bar = QStatusBar()
    hw, mol = StatusText(bar), StatusText(bar)
    bar.addPermanentWidget(mol)
    bar.addPermanentWidget(hw)
    StatusTexts(bar, hw, mol)
    whole = "CPU 22/24 threads | GPU: AMD Radeon for ML potentials and MD | VRAM 3.1 / 16 GB"
    hw.set_text(whole, "GPU: AMD Radeon | VRAM 3.1 / 16 GB", "VRAM 3.1 / 16 GB")
    mol.set_text("6 molecules | hexanol, conformer 1 of 6")
    bar.resize(2000, 24)
    bar.show()
    assert _wait(app, lambda: hw.shown() == whole and mol.shown() == mol.text())
    need = hw.whole() + mol.whole()
    for width in (int(need * 1.5), need, int(need * 0.8)):
        bar.resize(width, 24)
        _pause(0.1)
        assert hw.shown().endswith("VRAM 3.1 / 16 GB"), (width, hw.shown())      # the figure that changes is the last to go
        assert min(hw.x(), mol.x()) >= 0.26 * width, (width, hw.x(), mol.x())     # 30 % less the bar's margins, which are wider on macOS
    assert hw.shown() != whole
    bar.close()


def test_an_empty_list_of_jobs_gives_way_to_a_run_outside():
    """Its column names first, then its line, and all of it comes back with more room, with a job, and where the user drags the line."""
    from PySide6.QtWidgets import QLabel, QTreeWidget, QVBoxLayout, QWidget

    from quantabench.gui.fit import ShortScroll
    from quantabench.gui.job_monitor import Lists

    app = _app()
    jobs, tree, empty, outside = QWidget(), QTreeWidget(), QLabel("No jobs yet."), QWidget()
    lay = QVBoxLayout(jobs)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(4)
    lay.addWidget(tree, 1)
    lay.addWidget(empty)
    tree.setMinimumHeight(24)
    lists = Lists(jobs, ShortScroll(outside, least=24, grows=True), tree, empty)
    line, handle = empty.sizeHint().height(), lists.handleWidth()
    names = 24 + lay.spacing() + line

    def look(first, height, rows=True):
        lists.want(first, first + 40, rows)
        lists.resize(400, height)
        _pause(0.1)
        return tree.isVisible(), empty.isVisible(), lists.outside.height() >= first

    lists.show()
    assert look(80, 80 + names + handle + 2) == (True, True, True)
    assert look(80, 80 + line + handle + 2) == (False, True, True)
    assert look(80, 80 + handle + 2) == (False, False, True)
    assert look(80, 80 + names + handle + 2) == (True, True, True)
    assert look(80, 80 + handle + 2, rows=False)[:2] == (True, True)      # nothing runs outside
    assert look(80, 80 + handle + 2) == (False, False, True)
    lists.none = False                                                     # a job: its list has room for it
    lists.share()
    assert _wait(app, lambda: tree.isVisible() and tree.height() >= 24) and not empty.isVisible()
    lists.none = True
    lists.share()
    assert _wait(app, lambda: not tree.isVisible() and not empty.isVisible())
    lists.moveSplitter(40, 1)                                              # what the mouse does with the line between the two
    assert _wait(app, lambda: tree.isVisible() and empty.isVisible())
    lists.resize(400, 80 + handle + 1)                                     # and it stays the user's
    _pause(0.1)
    assert tree.isVisible() and empty.isVisible()
    lists.close()


def test_run_folder_names_and_stage_summaries_stay_readable():
    """In a narrow dock: a folder's name keeps its width and the table scrolls, a stage's summary ends in "..."."""
    app = _app()
    from PySide6.QtWidgets import QTableWidgetItem, QWidget

    from quantabench.gui.collapsible import Section
    from quantabench.gui.library_panel import _Table

    t = _Table(1, 4)
    for c, text in enumerate(("2026-12-30_183813_batch_6", "2026-12-30 18:39", "6 molecules", "tblite-gfn2")):
        t.setItem(0, c, QTableWidgetItem(text))
    need = t.sizeHintForColumn(0)
    t.resize(300, 200)
    t.show()
    _pause(0.1)
    assert t.columnWidth(0) >= need and t.horizontalScrollBar().maximum() > 0
    t.resize(900, 200)
    _pause(0.1)
    assert sum(t.columnWidth(c) for c in range(4)) == t.viewport().width()      # wide: the name takes what is left
    t.close()

    sec = Section("Standardize & protonate", QWidget())
    sec.set_summary("pH 7, Built-in rules (PFAS-aware) · largest fragment")
    sec.resize(300, 40)
    sec.show()
    _pause(0.1)
    assert sec.summary.shown().endswith("…") and "largest fragment" in sec.summary.toolTip()
    sec.close()
    app.processEvents()


def test_the_first_size_fits_the_screen():
    from PySide6.QtCore import QRect, QSize

    from quantabench.gui.fit import first_size

    assert first_size(QRect(0, 0, 2560, 1400)) == QSize(1500, 920)
    assert first_size(QRect(0, 25, 1440, 800)) == QSize(1440, 768)
    assert first_size(None) == QSize(1500, 920)


def test_the_playback_bar_shrinks_into_a_menu():
    from quantabench.gui.playback import PlaybackBar

    _app()
    bar = PlaybackBar()
    seen = []
    bar.indexChanged.connect(seen.append)
    bar.set_count(20, lambda i: f"ΔE {i:.2f} kJ/mol, weight 5.0 %")
    bar.set_index(2)
    bar.resize(900, bar.sizeHint().height())
    bar.show()
    _pause(0.1)
    movable = [bar.rate_box, bar.first_btn, bar.last_btn, bar.mode_box]
    assert bar.level() == 0 and all(x.isVisible() for x in movable) and not bar.more_btn.isVisible()
    assert bar.label.shown() == bar.label.text() == "Conformer 3 of 20, ΔE 2.00 kJ/mol, weight 5.0 %"
    levels = []
    for width in range(900, bar.minimumSizeHint().width() - 1, -10):
        bar.resize(width, bar.height())
        levels.append(bar.level())
        assert bar.prev_btn.isVisible() and bar.play_btn.isVisible() and bar.next_btn.isVisible() and bar.slider.isVisible()
        assert "3 of 20" in bar.label.shown(), (width, bar.label.shown())
        assert bar.layout().minimumSize().width() <= width, (width, levels[-1])
    assert levels == sorted(levels) and set(levels) == {0, 1, 2, 3}
    assert not any(x.isVisible() for x in movable) and bar.more_btn.isVisible()
    assert bar.label.text() == "Conformer 3 of 20, ΔE 2.00 kJ/mol, weight 5.0 %"       # the whole text, whatever is shown

    def entries():
        bar.more_menu.aboutToShow.emit()
        return {a.text(): a for a in bar.more_menu.actions() if a.text()}

    assert list(entries()) == ["Conformers", "Molecules", "First", "Last", "Play at"]
    entries()["Last"].trigger()
    assert bar.index() == 19 and seen == [19] and not entries()["Last"].isEnabled()
    rate = {a.text(): a for a in entries()["Play at"].menu().actions()}
    assert rate["2/s"].isChecked()
    rate["8/s"].trigger()
    assert bar.timer.interval() == 125
    modes = []
    bar.modeChanged.connect(modes.append)
    assert entries()["Conformers"].isChecked()
    entries()["Molecules"].trigger()
    assert modes == ["Molecule"] and entries()["Molecules"].isChecked()
    bar.resize(900, bar.height())
    assert all(x.isVisible() for x in movable) and not bar.more_btn.isVisible()
    fm = bar.label.fontMetrics()

    def shown(text):
        """What the label shows where it is just wide enough for ``text``."""
        bar.label.setFixedWidth(fm.horizontalAdvance(text) + 1)
        return bar.label.shown()

    bar.set_mode("Conformer")
    bar.set_count(20, lambda i: f"ΔE {i:.2f} kJ/mol, weight 5.0 %")
    bar.set_index(2)
    for text in ("3 of 20, ΔE 2.00 kJ/mol, weight 5.0 %", "3 of 20, ΔE 2.00 kJ/mol", "Conformer 3 of 20", "3 of 20"):      # the weight goes before the ΔE
        assert shown(text) == text
    bar.set_mode("Molecule")
    bar.set_count(20, lambda i: "perfluorooctanesulfonic_acid")
    assert shown("3 of 20, perfluorooctane").startswith("1 of 20, perfluoroo") and bar.label.shown().endswith("…")          # a name is cut
    assert shown("1 of 20") == "1 of 20"
    bar.close()


# ================================================================== the window
class _TwoComputers:
    """The machine monitor's poller, with two other computers that answer."""

    running = True

    def start(self):
        pass

    def stop(self):
        pass

    def snapshot(self):
        from quantabench import sensors
        from quantabench.gui import machine_monitor as mm

        out = {}
        for name in ("bench-mac", "tower"):
            st = out[name] = mm.RemoteState(name, status="")
            st.sample = sensors.Sample.from_dict({"machine": name, "t": time.time(), "cpu_percent": 37.0, "cpu_temp_c": 61, "gpu_percent": 96,
                                                  "gpu_temp_c": 66, "gpu_mem_used_mb": 2048, "gpu_mem_total_mb": 16300, "ram_used_mb": 17000,
                                                  "ram_total_mb": 32000, "ram_percent": 54})
        return out


def test_the_window_fits_a_13_inch_screen_in_every_workspace(tmp_path):
    """The window's smallest size, empty and in use: long names, conformers, two more computers, a job, a long status line."""
    from PySide6.QtWidgets import QDockWidget

    from quantabench.gui.workspaces import WORKSPACES

    app = _app()
    w = _window(tmp_path)
    docks = {}
    try:
        def smallest():
            out = {}
            docks.clear()
            for ws in WORKSPACES:
                w.set_workspace(ws.key)
                _pause(0.1)
                m = w.minimumSizeHint()
                out[ws.key] = (m.width(), m.height())
                docks[ws.key] = {d.objectName(): (d.minimumSizeHint().width(), d.minimumSizeHint().height())
                                 for d in w.findChildren(QDockWidget) if d.isVisible()}
            return out

        empty = smallest()
        w.machine_monitor.poller = _TwoComputers()
        w.machine_monitor.refresh()
        long = _built("perfluorooctanesulfonamidoethanol_isomer_with_a_long_name_and_no_space", "CCCCCCO")
        w.add_inputs([long.input], built=[long])
        w.mol_list.setCurrentRow(0)
        w._hw_text = "CPU 22/24 threads | GPU: a graphics card with quite a long name for ML potentials, MD and docking"
        w._gpu_memory_text = lambda: " | VRAM 3.1 / 16 GB"
        w._refresh_hw_label()
        w.jobs_status.show_jobs([("1 Run all: 6 molecules", 0.42, "3 of 6 · ETA 12 min")])
        w.measure_label.setText("C1-C2-C3-C4  dihedral 178.32°")
        for key in w.stage_items:
            w.stage_items[key].set_open(True)
            _pause(0.05)
            assert w.pipeline_dock.width() >= w.stage_items[key].body.minimumSizeHint().width(), key       # nothing is cut
        used = smallest()
        print("smallest window, empty:", empty, "in use:", used)
        for state in (empty, used):
            for key, (wide, high) in state.items():
                assert wide <= WIDTH - 80 and high <= HEIGHT, f"{key}: {wide} x {high}; empty {empty}; in use {used}; docks {docks[key]}"
        # and the default arrangement at that size: every button of the bars is there to click
        window_size(w, WIDTH, HEIGHT)
        w.set_workspace("calculate")
        w.workspaces.reset()
        _pause()
        for b in (*w.run_row.widgets(), w.playback.play_btn, w.playback.next_btn):
            assert not b.visibleRegion().isEmpty() and b.visibleRegion().boundingRect() == b.rect(), b.text()
        assert w.splitter.width() >= 450
        w.jobs_dock.raise_()
        _pause()
        for b in (w.job_monitor.new_btn, w.job_monitor.cancel_btn, w.job_monitor.clear_btn):
            assert b.visibleRegion().boundingRect() == b.rect(), b.text()
    finally:
        _close(app, w)


def test_the_docks_give_way_before_the_view(tmp_path):
    """A narrow window's default arrangement: narrower docks. A wide one's stays as it was."""
    app = _app()
    w = _window(tmp_path, size=(1500, 900))
    try:
        w.workspaces.reset()
        _pause()
        assert abs(w.mol_dock.width() - 270) <= 2 and abs(w.pipeline_dock.width() - 440) <= 2, (w.size(), w.mol_dock.width(), w.pipeline_dock.width())
        window_size(w, 1150, 760)
        w.workspaces.reset()
        _pause()
        assert w.mol_dock.width() <= 232 and w.pipeline_dock.width() < 440, (w.size(), w.mol_dock.width(), w.pipeline_dock.width())
        assert w.splitter.width() >= 400
        window_size(w, w.minimumSizeHint().width(), w.minimumSizeHint().height())
        _pause()
        assert w.splitter.width() >= 320
    finally:
        _close(app, w)


def test_names_under_the_workspace_icons_is_a_choice(tmp_path):
    from PySide6.QtCore import Qt

    app = _app()
    w = _window(tmp_path)
    try:
        ws = w.workspaces
        view = next(a.menu() for a in w.menuBar().actions() if a.text().replace("&", "") == "View")
        assert ws.names_action in view.actions() and ws.names_action.isChecked()
        named = ws.bar.sizeHint().width()
        ws.names_action.trigger()
        assert ws.bar.toolButtonStyle() == Qt.ToolButtonStyle.ToolButtonIconOnly
        assert _wait(app, lambda: ws.bar.width() <= named - 25), (
            ws.bar.width(), ws.bar.sizeHint(), named, [ws.bar.widgetForAction(a).geometry() for a in ws.actions.values()])
        assert "Calculate" in ws.actions["calculate"].toolTip()                   # the icon still says what it is
    finally:
        _close(app, w)
    w = _window(tmp_path)                                                         # remembered on this computer
    try:
        assert not w.workspaces.names_action.isChecked()
        assert w.workspaces.bar.toolButtonStyle() == Qt.ToolButtonStyle.ToolButtonIconOnly
        w.workspaces.names_action.trigger()
        assert w.workspaces.bar.sizeHint().width() == named
    finally:
        _close(app, w)


def test_another_tab_gets_the_height_that_results_folded(tmp_path):
    """The docks of a tab group have one height: Results folds to one row, Jobs in front of it gets the height back."""
    app = _app()
    w = _window(tmp_path, size=(1500, 1000))
    try:
        f, dock = w.results_folder, w.results_dock
        f.action.setChecked(False)
        w.workspaces.reset()
        _pause()
        tall = dock.height()
        f.action.setChecked(True)
        assert _wait(app, lambda: dock.height() < tall - 20), (w.size(), dock.height(), tall)
        folded = dock.height()
        w.jobs_dock.raise_()
        assert _wait(app, lambda: abs(w.jobs_dock.height() - tall) <= 2), (w.jobs_dock.height(), folded, tall)
        dock.raise_()
        assert _wait(app, lambda: abs(dock.height() - folded) <= 2), (dock.height(), folded, tall)
        w.bottom_tabs.setCurrentWidget(w.log_view)
        assert _wait(app, lambda: abs(dock.height() - tall) <= 2), (dock.height(), folded, tall)
    finally:
        _close(app, w)


def test_the_fold_of_results_is_not_stored(tmp_path):
    """Another workspace, a reset or the next start: a molecule with several conformers finds Results as high as before the fold."""
    app = _app()
    w = _window(tmp_path, size=(1500, 1000))
    one, six = _built("water", "O"), _built("hexanol", "CCCCCCO")
    assert len(six.conformers) > 1

    def select(row, w):
        w.mol_list.setCurrentRow(row)
        _pause(0.4)
        return w.results_dock.height()

    try:
        w.add_inputs([one.input, six.input], built=[one, six])
        w.workspaces.reset()
        tall = select(1, w)
        folded = select(0, w)
        assert folded < tall - 20, (w.size(), folded, tall)
        w.set_workspace("analyze")
        w.set_workspace("calculate")
        _pause()
        assert _wait(app, lambda: abs(w.results_dock.height() - folded) <= 2), (w.results_dock.height(), folded, tall)    # it folds again by itself
        assert abs(select(1, w) - tall) <= 4
        select(0, w)
        w.workspaces.reset()
        _pause()
        assert abs(select(1, w) - tall) <= 4
        select(0, w)
    finally:
        _close(app, w)
    w = _window(tmp_path, size=(1500, 1000))
    try:
        w.add_inputs([one.input, six.input], built=[one, six])
        assert abs(select(1, w) - tall) <= 4
    finally:
        _close(app, w)


def test_a_small_window_keeps_its_size_and_the_docks_get_their_widths_back(tmp_path):
    from PySide6.QtCore import Qt

    from quantabench.gui.workspaces import WORKSPACES

    app = _app()
    size = (1180, 780)
    w = _window(tmp_path, size=size)
    try:
        for _ in range(2):
            for ws in WORKSPACES:
                w.set_workspace(ws.key)
                _pause(0.05)
                assert (w.width(), w.height()) == size, ws.key

        def widths():
            return w.mol_dock.width(), w.pipeline_dock.width()

        window_size(w, 1500, 900)
        w.set_workspace("calculate")
        w.workspaces.reset()
        _pause(0.6)
        wide = widths()
        window_size(w, w.minimumSizeHint().width(), 900)                         # beside another window, and back
        _pause(0.6)
        assert widths()[0] < wide[0] and widths()[1] < wide[1]
        window_size(w, 1500, 900)
        assert _wait(app, lambda: all(abs(a - b) <= 2 for a, b in zip(widths(), wide, strict=True))), (widths(), wide)
        _pause(1.1)
        w.resizeDocks([w.mol_dock], [320], Qt.Orientation.Horizontal)             # dragged: that is the width it comes back to
        _pause(0.6)
        assert abs(w.mol_dock.width() - 320) <= 2
        window_size(w, w.minimumSizeHint().width(), 900)
        _pause(0.6)
        window_size(w, 1500, 900)
        assert _wait(app, lambda: abs(w.mol_dock.width() - 320) <= 2), w.mol_dock.width()
    finally:
        _close(app, w)


@pytest.mark.parametrize("size", [(1440, 800), (WIDTH, HEIGHT)])
def test_the_jobs_have_the_room_of_an_empty_list_of_runs(tmp_path, size):
    """Runs started outside the window: no list while there are none, its header and first row in sight when there is one, and no empty box
    where they are switched off."""
    from quantabench.gui.job_monitor import O_PROGRESS, _least_list
    from quantabench.job_progress import Found

    app = _app()
    w = _window(tmp_path, size=size)
    try:
        jm = w.job_monitor

        def state():
            return {"window": w.size().toTuple(), "dock": w.jobs_dock.height(), "least": w.jobs_dock.minimumSizeHint().height(),
                    "lists": jm.lists.sizes(), "wanted": jm.lists.wanted, "jobs": (jm.tree.isVisible(), jm.tree.height(), jm.tree.minimumHeight()),
                    "empty": (jm.empty.isVisible(), jm.empty.height()), "outside": (jm.lists.outside.isVisible(), jm.outside_tree.isVisible())}

        w.workspaces.reset()
        w.jobs_dock.raise_()
        assert _wait(app, lambda: not jm._scanning, 30)
        jm.scan_outside(wait=True)
        _pause()
        assert not jm.outside_tree.isVisible() and jm.outside_title.text().endswith("nothing running")
        assert jm.tree.isVisible() and jm.empty.isVisible()
        jobs, before = jm.tree.height(), state()
        folder = tmp_path / "runs" / "2026-12-30_120000_slab"
        folder.mkdir(parents=True)
        (folder / "progress.json").write_text(json.dumps({
            "schema": 1, "kind": "md", "name": "slab", "state": "running", "done": 3.0, "total": 13.0, "unit": "ns", "heartbeat": time.time(),
            "host": "bench-pc", "pid": 99}), encoding="utf-8")
        jm.scan_outside(wait=True)
        _pause()
        tree = jm.outside_tree
        assert tree.topLevelItemCount() == 1 and tree.isVisible() and jm.outside_title.text().endswith("1 running")

        def row_in_sight():
            row = tree.visualItemRect(tree.topLevelItem(0))
            seen = tree.viewport().visibleRegion().boundingRect().intersected(row)
            assert row.height() > 0 and seen.height() >= 0.8 * row.height(), (seen, row, state(), [tree.columnWidth(c) for c in range(6)])

        row_in_sight()
        for kind, machine in (("test-area", "bench-mac"), ("md-bench", "bench-pc-2"), ("chain", "bench-pc-2")):     # wider columns: no scroll bar over it
            jm._on_scanned(([Found(key="k", folder=str(folder), kind=kind, name="slab", state="running", machine=machine, done=3.0, total=13.0,
                                   unit="ns", text="3.0 / 13.0 ns", updated=time.time() - 400)], None, {}))
            _pause()
            row_in_sight()
        assert _least_list(tree) == tree.minimumHeight()
        at_first = tree.minimumHeight()
        tree.setColumnWidth(O_PROGRESS, 2 * tree.width())                          # the user made one wider: its scroll bar gets room below the row
        _pause()
        bar = tree.horizontalScrollBar()
        assert bar.maximum() > 0 and tree.viewport().height() >= at_first - tree.header().height() - 2 * tree.frameWidth(), (tree.size(), at_first)
        tree.setColumnWidth(O_PROGRESS, 160)
        _pause()
        assert bar.maximum() == 0 and tree.minimumHeight() == at_first
        assert jm.tree.isHidden() or (jm.empty.isVisible() and jm.tree.height() >= jm.tree.minimumHeight()), state()
        items, jm.items = jm.items, {"a job": None}
        jm._jobs_room()
        _pause()
        assert jm.tree.isVisible() and jm.tree.height() >= jm.tree.minimumHeight() > 24 and not jm.empty.isVisible(), state()
        jm.items = items
        jm._jobs_room()
        jm.set_option("outside_runs", False)
        _pause()
        assert not jm.lists.outside.isVisible() and jm.tree.isVisible() and jm.tree.height() > jobs, (before, state())
    finally:
        _close(app, w)
