"""UI-14: the window fits a small screen. The bars wrap, shorten and scroll (``gui.fit``, ``gui.playback``), so that the window can be made
small enough for a 13-inch screen in every workspace, also with molecules, several computers and a running job in it."""

import sys
import time

import pytest
from conftest import HAS_DISPLAY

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
    _wait(_app(), lambda: False, seconds)


def _window(tmp_path, workspace="calculate", size=(1440, 860)):
    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    w.resize(*size)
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
    box.resize(row.sizeHint().width() + 60, 200)
    box.show()
    _pause(0.1)
    one = row.height()
    assert len({b.y() for b in row.widgets()}) == 1 and new.x() < review.x() < run.x() < stop.x()
    assert stop.geometry().right() >= row.width() - 8        # filled: the row's buttons share its width
    box.resize(row.minimumSizeHint().width() * 2 + 30, 200)  # room for two
    assert _wait(app, lambda: row.height() > one)
    assert new.y() == review.y() < run.y() == stop.y() and new.x() == run.x()
    assert all(row.rect().contains(b.geometry()) for b in row.widgets())
    run.setText("Run all, with a much longer text")           # and it follows its widgets
    assert _wait(app, lambda: stop.y() > run.y() > new.y() and row.rect().contains(stop.geometry()))
    review.hide()
    run.hide()
    assert _wait(app, lambda: new.y() == stop.y())
    assert new.nextInFocusChain() in (review, run, stop)      # Tab goes through them as they stand
    box.close()


def test_a_part_scrolls_only_where_it_does_not_fit():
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
    box.resize(300, full + 400)
    text.setText("one line")                                  # it follows its text
    assert _wait(app, lambda: part.height() == text.sizeHint().height())
    box.close()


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
    from quantabench.gui.workspaces import WORKSPACES

    app = _app()
    w = _window(tmp_path)
    try:
        def smallest():
            out = {}
            for ws in WORKSPACES:
                w.set_workspace(ws.key)
                _pause(0.1)
                m = w.minimumSizeHint()
                out[ws.key] = (m.width(), m.height())
            return out

        empty = smallest()
        w.machine_monitor.poller = _TwoComputers()
        w.machine_monitor.refresh()
        long = _built("perfluorooctanesulfonamidoethanol_isomer_with_a_long_name_and_no_space", "CCCCCCO")
        w.add_inputs([long.input], built=[long])
        w.mol_list.setCurrentRow(0)
        w._hw_text = "CPU 22/24 threads | GPU: ML potentials on a graphics card with a long name (16 GB) · xTB on the CPU"
        w.hw_label.setText(w._hw_text + " | VRAM 3.1 / 16 GB")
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
                assert wide <= WIDTH - 80 and high <= HEIGHT, f"{key}: {wide} x {high}; empty {empty}; in use {used}"
        # and the default arrangement at that size: every button of the bars is there to click
        w.resize(WIDTH, HEIGHT)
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
        assert abs(w.mol_dock.width() - 270) <= 2 and abs(w.pipeline_dock.width() - 440) <= 2
        w.resize(1150, 760)
        w.workspaces.reset()
        _pause()
        assert w.mol_dock.width() <= 232 and w.pipeline_dock.width() < 440
        assert w.splitter.width() >= 400
        w.resize(w.minimumSizeHint())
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
        _pause(0.1)
        assert ws.bar.toolButtonStyle() == Qt.ToolButtonStyle.ToolButtonIconOnly and ws.bar.width() <= named - 25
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
        assert _wait(app, lambda: dock.height() < tall - 20)
        folded = dock.height()
        w.jobs_dock.raise_()
        assert _wait(app, lambda: abs(w.jobs_dock.height() - tall) <= 2), (w.jobs_dock.height(), folded, tall)
        dock.raise_()
        assert _wait(app, lambda: abs(dock.height() - folded) <= 2), (dock.height(), folded, tall)
        w.bottom_tabs.setCurrentWidget(w.log_view)
        assert _wait(app, lambda: abs(dock.height() - tall) <= 2), (dock.height(), folded, tall)
    finally:
        _close(app, w)
