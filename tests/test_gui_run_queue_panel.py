"""The Run queue dock (RUN-QUEUE-1): what it shows of a queue, and that its buttons change the list as the command does."""

import json
import time
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

from test_md_run_queue import end, pentane, runs, settings_dir, worker  # noqa: E402, F401 - the fixtures

from quantabench.md import run_queue as Q  # noqa: E402
from quantabench.md import sim  # noqa: E402


class FakeWin:
    def __init__(self, out: Path):
        self.s = self
        self.out, self.lines, self.output_dir = out, [], str(out)

    def output_path(self):
        return self.out

    def log(self, text):
        self.lines.append(text)


@pytest.fixture
def panel(tmp_path):
    from PySide6.QtWidgets import QApplication

    from quantabench.gui.run_queue_panel import RunQueuePanel

    QApplication.instance() or QApplication([])
    p = RunQueuePanel(FakeWin(tmp_path / "runs"))
    p.refresh(wait=True)
    yield p
    p.timer.stop()


def cells(p, col):
    return [p.table.topLevelItem(i).text(col) for i in range(p.table.topLevelItemCount())]


def pick(p, *names):
    p.table.clearSelection()
    for i in range(p.table.topLevelItemCount()):
        it = p.table.topLevelItem(i)
        it.setSelected(it.text(1) in names)


def test_add_move_remove_and_the_buttons(panel, runs):  # noqa: F811
    assert panel.head.text() == "No run in the queue." and not panel.start_btn.isEnabled() and not panel.remove_btn.isEnabled()
    panel.add([str(f) for f in runs], wait=True, analyze=False)
    assert cells(panel, 1) == ["r1", "r2", "r3"] and "3 runs wait" in panel.head.text() and panel.start_btn.isEnabled()
    assert panel.said.text() == "3 runs added: r1, r2, r3." and "Run queue: 3 runs added" in panel.win.lines[0]
    pick(panel, "r3")
    assert panel.up_btn.isEnabled() and not panel.down_btn.isEnabled()
    panel.move_selected(-1, wait=True)
    assert cells(panel, 1) == ["r1", "r3", "r2"] and len(panel.selected()) == 1          # the selection stays on r3
    panel.move_selected(-1, wait=True)
    assert cells(panel, 1)[0] == "r3" and not panel.up_btn.isEnabled()
    pick(panel, "r1", "r2")
    assert not panel.up_btn.isEnabled() and panel.remove_btn.isEnabled()
    panel.remove(wait=True)
    assert cells(panel, 1) == ["r3"] and Q.load().runs[0].analyze is False
    panel.add([str(runs[2])], wait=True)
    assert "in the queue already" in panel.said.text()


def test_a_queue_at_work(panel, runs):  # noqa: F811
    Q.add(runs)
    w = worker({"r1": ["done"], "r2": [("failed", "blow-up guard: T = 900 K")]})
    q = Q.load()
    w.do(q.runs[0], q)
    w.do(q.runs[1], q)
    w.note(q.runs[2], state="running", started=sim.now_iso())
    here = w.state
    with w._lock():
        panel.refresh(wait=True)
        assert cells(panel, 2) == ["done", "failed", "running"] and cells(panel, 6)[:2] == ["σ of r1", "blow-up guard: T = 900 K"]
        assert "r3 is running" in panel.head.text() and "1 failed" in panel.head.text()
        assert panel.pause_btn.isEnabled() and panel.now_btn.isEnabled() and not panel.start_btn.isEnabled()
        pick(panel, "r3")
        assert not panel.remove_btn.isEnabled() and not panel.up_btn.isEnabled()
        panel.pause(False, wait=True)
        assert Q.load().paused and panel.start_btn.text() == "Resume" and panel.start_btn.isEnabled() and not panel.pause_btn.isEnabled()
        panel.start(wait=True)
        assert not Q.load().paused and panel.start_btn.text() == "Start"
    assert here["worker"]["ended"] and "r1: md run" in panel.log.toPlainText()
    failed = next(r for r in panel.ov["rows"] if r["name"] == "r2")
    menu = panel.menu_for(failed["id"])
    assert next(a for a in menu.actions() if a.text() == "Try again").isEnabled()
    panel.retry(failed["id"], wait=True)
    assert "blew up" in panel.said.text()
    panel.clear_finished(wait=True)
    assert cells(panel, 1) == ["r3"]


def test_after_a_failed_run(panel, runs):  # noqa: F811
    from PySide6.QtWidgets import QApplication

    panel.failure.setCurrentIndex(panel.failure.findData("stop"))
    panel.failure.activated.emit(panel.failure.currentIndex())
    t0 = time.time()
    while Q.load().on_failure != "stop" and time.time() - t0 < 10:
        QApplication.processEvents()
        time.sleep(0.02)
    assert Q.load().on_failure == "stop"
    while panel._acting or panel._loading:
        QApplication.processEvents()


def test_another_computers_queue(panel, runs):  # noqa: F811
    Q.add(runs[:2], machine="other-pc")
    panel.refresh(wait=True)
    i = panel.machine_box.findData("other-pc")
    assert i == 1
    panel.machine_box.blockSignals(True)
    panel.machine_box.setCurrentIndex(i)
    panel.machine_box.blockSignals(False)
    panel.refresh(wait=True)
    assert cells(panel, 1) == ["r1", "r2"] and not panel.start_btn.isEnabled() and "own computer" in panel.start_btn.toolTip()
    pick(panel, "r2")
    panel.move_selected(-1, wait=True)
    assert [e.name for e in Q.load("other-pc").runs] == ["r2", "r1"] and Q.load().runs == []


def test_the_add_window(panel, runs):  # noqa: F811
    from quantabench.gui.run_queue_panel import AddRunsDialog
    from quantabench.md import simulate as SIM

    end(runs[0])                                                   # finished: not offered
    dlg = AddRunsDialog(SIM.find_runs(runs[0].parent), [str(runs[1])], panel)
    ok = dlg.box.buttons()[0]
    assert [dlg.list.item(i).text() for i in range(dlg.list.count())] == ["r3"] and dlg.ticked() == [] and not ok.isEnabled()
    dlg.tick_all()
    assert dlg.ticked() == [str(runs[2])] and "Add 1 to queue" in [b.text() for b in dlg.box.buttons()]
    dlg.pick_folder(str(runs[2]))
    assert dlg.list.count() == 1                                   # there already
    assert dlg.options() == {"first": False, "analyze": True, "variant": "", "priority": "", "code": None}
    dlg.variant.setText("opencl-single")
    dlg.priority.setCurrentIndex(dlg.priority.findData("normal"))
    dlg.code.setCurrentIndex(1)
    dlg.first.setChecked(True)
    dlg.analysis.setChecked(False)
    panel.add(dlg.ticked(), wait=True, **dlg.options())
    e = json.loads((Q.queue_dir() / Q.QUEUE_FILE).read_text())["runs"][0]
    assert (e["variant"], e["priority"], e["analyze"], e["code"]) == ("opencl-single", "normal", False, "")


def test_the_times_window(panel, runs):  # noqa: F811
    from PySide6.QtCore import QDateTime, QTime

    from quantabench import settings
    from quantabench.gui.run_queue_panel import TimesDialog

    settings.update_machine(Q.machine_name(), window="02:00-08:00")
    Q.add(runs[:1])
    panel.refresh(wait=True)
    dlg = TimesDialog(panel.ov, panel)
    ok = dlg.box.buttons()[0]
    assert dlg.hours.currentData() == "machine" and "02:00-08:00" in dlg.hours.currentText() and not dlg.own.isEnabled() and ok.isEnabled()
    assert dlg.values() == {"hours": "machine", "pause_at": None, "resume_at": None, "finish_first": False}
    dlg.hours.setCurrentIndex(dlg.hours.findData("own"))
    dlg.end.setTime(QTime(22, 0))
    assert dlg.own.isEnabled() and not ok.isEnabled() and "same time" in dlg.note.text()
    dlg.end.setTime(QTime(6, 30))
    later = int(time.time()) // 60 * 60 + 7200
    dlg.pause_on.setChecked(True)
    dlg.resume_on.setChecked(True)
    dlg.pause_at.setDateTime(QDateTime.fromSecsSinceEpoch(later))
    dlg.resume_at.setDateTime(QDateTime.fromSecsSinceEpoch(later - 3600))
    assert not ok.isEnabled() and "before it pauses" in dlg.note.text()
    dlg.resume_at.setDateTime(QDateTime.fromSecsSinceEpoch(later + 3600))
    dlg.finish.setChecked(True)
    assert ok.isEnabled() and not dlg.note.isVisibleTo(dlg)
    panel.set_times(wait=True, **dlg.values())
    q = Q.load()
    assert (q.hours, q.pause_at, q.resume_at, q.finish_first) == ("22:00-06:30", later, later + 3600, True)
    assert "from 22:00 to 06:30" in panel.said.text() and "finishes first" in panel.head.toolTip()
    again = TimesDialog(panel.ov, panel)
    assert again.values() == {"hours": "22:00-06:30", "pause_at": later, "resume_at": later + 3600, "finish_first": True}


def test_simulate_puts_a_run_into_the_queue(tmp_path, runs):  # noqa: F811
    """The window has the dock, Simulate's Runs step the button, and a row leads back to the run."""
    from PySide6.QtWidgets import QApplication

    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    win = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    try:
        win.simulate_panel.show_run(str(runs[0]))
        assert win.simulate_panel.selected_run() == str(runs[0]) and win.simulate_panel.queue_btn.isEnabled()
        assert win.simulate_panel.queue_selected()
        t0 = time.time()
        while not Q.load().runs and time.time() - t0 < 10:
            QApplication.processEvents()
            time.sleep(0.02)
        assert [e.name for e in Q.load().runs] == ["r1"]
        while win.run_queue_panel._acting or win.run_queue_panel._loading:
            QApplication.processEvents()
        win.run_queue_panel.refresh(wait=True)
        win.simulate_panel.runs = []
        win.run_queue_panel.show_run(win.run_queue_panel.ov["rows"][0]["id"])
        assert win.simulate_panel.selected_run() == str(runs[0])
    finally:
        win.close()
        t0 = time.time()
        while not win.closed and time.time() - t0 < 30:
            app.processEvents()
            time.sleep(0.02)
