"""JOBS-PROGRESS-1 in the window: progress bars and ETAs in the Jobs dock (an MD job's stages, a build's running
molecules), the status bar's jobs bar, the runs started outside the window (read-only), the notifications when a job
ends, and the per-machine bars in the Machines dock."""

import json
import os
import time
from datetime import datetime, timedelta
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=30.0):
    from PySide6.QtCore import QEvent

    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        time.sleep(0.02)
    return cond()


def _window(tmp_path):
    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    w.resize(1500, 920)
    w.show()
    w.set_workspace("calculate")
    w.jobs_dock.show()
    _wait(_app(), lambda: False, 0.3)
    return w


def _close(app, w):
    w.close()
    assert _wait(app, lambda: w.closed, 30)


class FakeProc:
    code = None

    def poll(self):
        return self.code


MD_STAGES = [{"name": "bulk", "done": 1.06, "total": 1.06, "unit": "ns", "state": "done"},
             {"name": "slab: settle", "done": 2.0, "total": 2.0, "unit": "ns", "state": "done"},
             {"name": "slab: production", "done": 4.34, "total": 10.0, "unit": "ns", "state": "running"}]


def _md_status(**kw):
    st = {"state": "running", "alive": True, "ns_total": 13.06, "ns_done": 7.4, "segments": [],
          "parts": [{"name": "bulk", "done": True, "ns": 1.06}, {"name": "slab", "done": False, "ns": 12.0}],
          "progress": {"part": "slab", "stage": "nvt", "step": 6_340_000, "part_end": 12_000_000,
                       "ns_per_day": 21.0, "eta_text": "6 h 27 min", "machine": "here", "variant": "opencl-mixed",
                       "threads": 1, "stages": MD_STAGES}}
    st.update(kw)
    return st


def test_an_md_job_shows_a_bar_its_stages_and_the_status_bar(tmp_path):
    from quantabench.gui import job_queue as JQ
    from quantabench.gui.job_monitor import FRACTION_ROLE

    app = _app()
    w = _window(tmp_path)
    try:
        q, mon = w.job_queue, w.job_monitor
        sent = []
        mon.notify_fn = lambda title, text, failed=False: sent.append((title, text, failed)) or True
        q.md_timer.setInterval(50)
        status = {"a": _md_status()}
        proc = FakeProc()
        q.md_start = lambda job: proc
        q.md_status = lambda folder: dict(status[Path(folder).name])
        a = q.submit(JQ.md_job(tmp_path / "a", name="MD: a", resume=False))
        assert _wait(app, lambda: a.md.get("ns_done") == 7.4, 5)
        it = mon.items[a.number]
        assert it.data(4, FRACTION_ROLE) == pytest.approx(7.4 / 13.06)
        assert it.text(4).startswith("7.4 / 13.1 ns · 21 ns/day · ETA 6 h 27 min")
        assert [it.child(k).text(1) for k in range(it.childCount())] == ["bulk", "slab: settle", "slab: production"]
        assert it.child(2).text(4) == "4.34 / 10 ns" and it.child(2).data(4, FRACTION_ROLE) == pytest.approx(0.434)
        assert it.child(0).text(3) == "done" and it.isExpanded()
        mon.tree.setCurrentItem(it.child(1))                       # a stage row selects its job
        assert mon.selected() is a and mon.cancel_btn.text() == "Pause"
        bar = w.jobs_status
        assert bar.isVisible() and bar.bar.text() == "1 job · 57 % · ETA 6 h 27 min"
        assert "MD: a" in bar.bar.toolTip()
        bar.eventFilter(bar.bar, _release())                       # a click shows the Jobs dock
        assert w.jobs_dock.isVisible()
        # the Machines dock's bar per machine (an option, off by default)
        panel = w.machines_panel
        col = panel.table.columnCount() - 1
        assert panel.table.isColumnHidden(col)
        mon.set_option("machine_bars", True)
        assert not panel.table.isColumnHidden(col)
        cell = panel.table.cellWidget(0, col)
        assert cell is not None and cell.text() == "MD: a: 57 %" and panel.table.item(0, col).toolTip() == cell.text()
        panel.refresh()                                            # the bars outlive a refresh of the table
        assert panel.table.cellWidget(0, col).text() == "MD: a: 57 %"
        from quantabench import settings as sm

        assert sm.load().jobs.machine_bars
        mon.set_option("machine_bars", False)
        # an older supervisor's record without stages: the parts from run.json
        status["a"] = _md_status(progress={k: v for k, v in _md_status()["progress"].items() if k != "stages"})
        assert _wait(app, lambda: it.childCount() == 2, 5)
        assert it.child(1).text(4) == "6.34 / 12 ns" and it.child(1).text(3) == "running"
        png = tmp_path / "jobs_dock.png"
        assert w.jobs_dock.grab().save(str(png)) and png.stat().st_size > 0   # the bars are drawn
        # it ends: a notification (when the option is on), and the status bar's bar goes away
        status["a"] = _md_status(state="done", alive=False, ns_done=13.06, progress={})
        proc.code = 0
        assert _wait(app, lambda: a.status == "done", 5)
        assert sent and sent[-1][0] == f"QuantaBench: job {a.number} done" and not sent[-1][2]
        assert _wait(app, lambda: not bar.isVisible(), 5)
    finally:
        _close(app, w)


def _release():
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    return QMouseEvent(QEvent.Type.MouseButtonRelease, QPointF(1, 1), QPointF(1, 1), Qt.MouseButton.LeftButton,
                       Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier)


def test_a_build_shows_its_eta_and_the_molecules_running_now(tmp_path):
    from quantabench import job_progress as JP
    from quantabench.gui import job_queue as JQ
    from quantabench.gui.job_monitor import FRACTION_ROLE, job_progress_text

    app = _app()
    w = _window(tmp_path)
    try:
        q, mon = w.job_queue, w.job_monitor
        sent = []
        mon.notify_fn = lambda title, text, failed=False: sent.append((title, text, failed)) or True
        started = []
        q._start = started.append                              # the window's build is not started here
        run_dir = tmp_path / "runs" / "batch_40"
        run_dir.mkdir(parents=True)
        job = q.submit(JQ.Job(name="Standard: 40 molecules", ids=[f"m{i}" for i in range(40)], cfg=None,
                              run_dir=run_dir))
        assert started == [job] and job.status == "running"
        it = mon.items[job.number]
        assert job_progress_text(job) == "0 / 40 · estimating..."
        q.on_progress(0, 40, "start", "PFOS")
        q.on_progress(0, 40, "conformers", "PFOS")
        assert it.childCount() == 1 and it.child(0).text(1) == "PFOS" and it.child(0).text(3) == "conformers"
        # the run folder's record (written by jobs.run_resumable in this process): its ETA and the CREST estimate
        rec = {"schema": 1, "kind": "batch", "state": "running", "done": 12, "total": 40, "unit": "molecules",
               "rate": 9.5, "rate_unit": "molecules/h", "eta_s": 7800.0, "eta_text": "~2 h 10 min",
               "eta_note": "from 12 molecules, weighted by the CREST cost model", "pid": os.getpid(),
               "heartbeat": time.time(), "items": {"PFOS": {"stage": "conformers", "since": time.time() - 600,
                                                            "expected_s": 2400.0}}}
        (run_dir / JP.FILE).write_text(json.dumps(rec), encoding="utf-8")
        for _k in range(12):
            q.on_molecule(type("R", (), {"status": "ok"})())
        mon.tick()
        assert it.text(4).startswith("12 / 40 · 9.5 molecules/h · ETA ~2 h 10 min")
        assert it.data(4, FRACTION_ROLE) == pytest.approx(0.3)
        assert "CREST ~40 min expected by the cost model" in it.child(0).text(4)
        assert it.child(0).text(4).startswith("conformers for 10 min")
        # another process's record in the same folder is not this job's
        (run_dir / JP.FILE).write_text(json.dumps({**rec, "pid": os.getpid() + 1, "eta_text": "9 h"}), "utf-8")
        job.record = {}
        mon.tick()
        assert "ETA 9 h" not in it.text(4)
        q.ended(False, "RuntimeError: boom")
        assert _wait(app, lambda: job.status == "failed", 5)
        assert sent[-1][2] and "boom" in sent[-1][1] and it.childCount() == 0
        mon.set_option("notify", False)
        n = len(sent)
        job2 = q.submit(JQ.Job(name="second", ids=["x"], cfg=None))
        q.ended(True)
        assert _wait(app, lambda: job2.status == "done", 5) and len(sent) == n
    finally:
        _close(app, w)


def _record(folder: Path, name: str = "progress.json", **kw) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    rec = {"schema": 1, "kind": "md", "name": folder.name, "state": "running", "done": 3.0, "total": 13.0,
           "unit": "ns", "rate": 20.0, "rate_unit": "ns/day", "eta_text": "12 h", "heartbeat": time.time(),
           "host": "machine-b", "pid": 99, "stages": MD_STAGES, **kw}
    (folder / name).write_text(json.dumps(rec), encoding="utf-8")
    return folder / name


def test_runs_started_outside_are_listed_read_only_and_notified(tmp_path, monkeypatch):
    from PySide6.QtGui import QDesktopServices

    from quantabench import settings as sm
    from quantabench.gui import job_queue as JQ
    from quantabench.gui.job_monitor import FRACTION_ROLE

    app = _app()
    w = _window(tmp_path)
    try:
        mon, q = w.job_monitor, w.job_queue
        sent = []
        mon.notify_fn = lambda title, text, failed=False: sent.append((title, text, failed)) or True
        runs = tmp_path / "runs"
        chain = runs / "ff-chain"
        _record(chain / "l4x")
        _record(chain / "l4x", name="progress.rerun.json", kind="rerun", unit="frames", done=40, total=200,
                rate=None, eta_text="", eta_note="estimating...", stages=[])
        (chain / "r1").mkdir()
        ended = datetime.now() - timedelta(hours=1)          # recent: ended runs stay listed for 24 h
        (chain / "r1" / "run_status.txt").write_text(f"start {ended - timedelta(hours=6):%Y-%m-%dT%H:%M:%S}\n"
                                                     f"exit 1 {ended:%Y-%m-%dT%H:%M:%S}\n", encoding="utf-8")
        own = runs / "own"                                      # this window's own MD job: not listed twice
        _record(own)
        q.md_start = lambda job: FakeProc()
        q.md_status = lambda folder: _md_status()
        q.submit(JQ.md_job(own, name="MD: own", resume=False))
        mon.scan_outside(wait=True)
        rows = {(mon.outside_tree.topLevelItem(k).text(0), mon.outside_tree.topLevelItem(k).text(2)):
                mon.outside_tree.topLevelItem(k) for k in range(mon.outside_tree.topLevelItemCount())}
        assert set(rows) == {("l4x", "MD run"), ("l4x", "frame rerun"), ("r1", "command chain")}
        top = rows[("l4x", "MD run")]
        assert (top.text(1), top.text(3)) == ("machine-b", "running")
        assert top.text(4).startswith("3 / 13 ns · 20 ns/day · ETA 12 h")
        assert top.data(4, FRACTION_ROLE) == pytest.approx(3 / 13) and top.childCount() == 3
        assert rows[("r1", "command chain")].text(3) == "failed" and "exit code 1" in rows[("r1", "command chain")].toolTip(3)
        assert "2 running" in mon.outside_note.text() or "1 running" in mon.outside_note.text()
        rerun = [f for f in mon.found if f.kind == "rerun"]
        assert rerun and rerun[0].text == "40 / 200 frames · estimating..."
        # Open folder only: nothing here controls them
        opened = []
        monkeypatch.setattr(QDesktopServices, "openUrl", lambda url: opened.append(url.toLocalFile()) or True)
        mon.outside_tree.setCurrentItem(top)
        assert mon.outside_open_btn.isEnabled() and mon.open_outside()
        assert Path(opened[-1]) == chain / "l4x"
        # the status bar counts the runs found outside too
        assert w.jobs_status.isVisible() and w.jobs_status.bar.format().startswith("3 jobs")
        # the run ends: one notification; a run that was never seen running gives none
        _record(chain / "l4x", state="done", done=13.0, eta_text="")
        mon.scan_outside(wait=True)
        ended = [s for s in sent if "l4x" in s[0]]
        assert len(ended) == 1 and ended[0][0] == "QuantaBench: l4x done" and not ended[0][2]
        assert not any("r1" in s[0] for s in sent)
        # the option off: the list goes, and the choice is saved
        mon.set_option("outside_runs", False)
        assert not mon.outside_box.isVisible() and mon.found == [] and not sm.load().jobs.outside_runs
        assert mon.scan_outside(wait=True) is None and mon.found == []
    finally:
        _close(app, w)


def test_scan_runs_off_the_gui_thread_and_merges_the_workers_jobs(tmp_path, monkeypatch):
    from quantabench import job_progress as JP

    app = _app()
    w = _window(tmp_path)
    try:
        mon = w.job_monitor
        _record(tmp_path / "runs" / "batch_40", kind="batch", unit="molecules", done=12, total=40, stages=[],
                eta_text="~1 h")
        job = {"id": "j7", "label": "Standard: 40 molecules", "state": "running", "run_folder": "batch_40",
               "counts": {"ok": 12, "pending": 28}, "progress": {"stage": "refine", "molecule": "PFOS"}}
        polls = []

        def poll(token=None, timeout=2.5, recent_s=0.0, now=None):
            polls.append(token)
            return [JP.found_from_worker_job("machine-b", job)], {"machine-c": "timed out"}

        monkeypatch.setattr(JP, "poll_workers", poll)
        w.s.dist.worker_token = "token-for-the-test"  # noqa: S105 - a stand-in
        thread = mon.scan_outside(workers=True)
        assert thread is not None and mon._scanning and mon.scan_outside() is None   # one scan at a time
        assert _wait(app, lambda: not mon._scanning, 20)
        assert polls == ["token-for-the-test"] and len(mon.found) == 1
        f = mon.found[0]
        assert f.source == "worker" and f.folder == str(tmp_path / "runs" / "batch_40") and f.eta_text == "~1 h"
        assert "no answer from machine-c" in mon.outside_note.text()
        assert "token-for-the-test" not in mon.outside_note.text()
        # the next scan without the workers keeps their last answer
        mon.scan_outside(wait=True)
        assert [x.source for x in mon.found] == ["worker"]
    finally:
        _close(app, w)


def test_notifications_need_a_system_tray(tmp_path, monkeypatch):
    from PySide6.QtWidgets import QSystemTrayIcon

    from quantabench.gui.job_monitor import Notifier

    app = _app()
    w = _window(tmp_path)
    try:
        mon = w.job_monitor
        monkeypatch.setattr(QSystemTrayIcon, "isSystemTrayAvailable", staticmethod(lambda: False))
        n = Notifier(w)
        assert not n.supported() and not n.notify("t", "x")
        mon.notifier = n
        mon._apply_options()
        assert not mon.a_notify.isEnabled() and not mon.a_notify.isChecked()
        monkeypatch.setattr(QSystemTrayIcon, "isSystemTrayAvailable", staticmethod(lambda: True))
        monkeypatch.setattr(QSystemTrayIcon, "supportsMessages", staticmethod(lambda: True))
        shown = []
        monkeypatch.setattr(QSystemTrayIcon, "showMessage", lambda self, *a: shown.append(a))
        monkeypatch.setattr(QSystemTrayIcon, "show", lambda self: None)
        assert n.notify("QuantaBench: job 1 failed", "boom", failed=True)
        assert shown and shown[0][0] == "QuantaBench: job 1 failed" and n.sent == [("QuantaBench: job 1 failed",
                                                                                    "boom")]
        mon._apply_options()
        assert mon.a_notify.isEnabled() and mon.a_notify.isChecked()
    finally:
        _close(app, w)


def test_a_run_that_stalls_is_notified_and_so_is_its_end(tmp_path):
    """JOBS-PROGRESS-2 (Brandon, 2026-11-30): a run started outside that turns stalled gives a notification, and so
    does its end after the stall; a run first seen stalled (as at the app's start) gives none, and Notify off none."""
    app = _app()
    w = _window(tmp_path)
    try:
        mon = w.job_monitor
        sent = []
        mon.notify_fn = lambda title, text, failed=False: sent.append((title, text, failed)) or True
        runs = tmp_path / "runs"
        _record(runs / "old", heartbeat=time.time() - 3600)
        _record(runs / "l4x")
        mon.scan_outside(wait=True)
        assert {f.name: f.state for f in mon.found} == {"old": "stalled", "l4x": "running"} and sent == []
        _record(runs / "l4x", heartbeat=time.time() - 900)
        mon.scan_outside(wait=True)
        assert [s[0] for s in sent] == ["QuantaBench: l4x stalled"]
        assert sent[0][1].startswith("MD run on machine-b: no update for 15 min") and "nothing was stopped" in sent[0][1]
        assert not sent[0][2]
        mon.scan_outside(wait=True)                                  # still stalled: no second notification
        assert len(sent) == 1
        _record(runs / "l4x", state="done", done=13.0, eta_text="")
        mon.scan_outside(wait=True)
        assert [s[0] for s in sent] == ["QuantaBench: l4x stalled", "QuantaBench: l4x done"]
        mon.set_option("notify", False)
        _record(runs / "r2")
        mon.scan_outside(wait=True)
        _record(runs / "r2", heartbeat=time.time() - 900)
        mon.scan_outside(wait=True)
        assert len(sent) == 2
    finally:
        _close(app, w)


def test_the_settings_jobs_page_and_apply_settings(tmp_path, monkeypatch):
    """Tools > Settings > Jobs (JOBS-PROGRESS-2): the Options menu's choices with the same words, and how long an
    ended outside run stays listed; after OK the dock shows the change at once (``JobMonitor.apply_settings``)."""
    from quantabench import job_progress as JP
    from quantabench.gui.settings_dialog import SettingsDialog

    monkeypatch.setattr(JP, "poll_workers", lambda *a, **k: ([], {}))
    app = _app()
    w = _window(tmp_path)
    d = None
    try:
        mon = w.job_monitor
        _record(tmp_path / "runs" / "l4x")
        mon.scan_outside(wait=True)
        assert len(mon.found) == 1
        d = SettingsDialog(w.s, None)
        assert [d.tabs.tabText(i) for i in range(d.tabs.count())][:3] == ["Compute", "Jobs", "Build defaults"]
        assert d.jobs_notify.isChecked() and d.jobs_outside.isChecked() and not d.jobs_machine_bars.isChecked()
        assert d.jobs_outside_hours.value() == 24.0 and d.jobs_outside_hours.isEnabled()
        assert [d.jobs_notify.text(), d.jobs_outside.text(), d.jobs_machine_bars.text()] == \
            [mon.a_notify.text(), mon.a_outside.text(), mon.a_machine_bars.text()]
        d.jobs_outside.setChecked(False)
        assert not d.jobs_outside_hours.isEnabled()
        d.jobs_machine_bars.setChecked(True)
        d.jobs_notify.setChecked(False)
        d.jobs_outside_hours.setValue(48)
        s = d.result_settings()
        assert (s.jobs.notify, s.jobs.outside_runs, s.jobs.machine_bars, s.jobs.outside_hours) == \
            (False, False, True, 48.0)
        mon.apply_settings()
        assert mon.found == [] and not mon.outside_box.isVisible() and not mon.a_outside.isChecked()
        assert mon.a_machine_bars.isChecked() and not mon.a_notify.isChecked()
        s.jobs.outside_runs = True
        mon.apply_settings()
        assert _wait(app, lambda: len(mon.found) == 1 and not mon._scanning, 20) and mon.outside_box.isVisible()
    finally:
        if d is not None:
            d.deleteLater()
        _close(app, w)


def test_a_submitted_job_brings_the_jobs_dock_into_view(tmp_path):
    """Brandon (2026-11-30): "if someone submits a job, have the jobs page stay open". Every job added to the queue
    shows the Jobs dock, in a workspace without it too, and it stays shown after the job ends."""
    from quantabench.gui import job_queue as JQ

    app = _app()
    w = _window(tmp_path)
    try:
        q = w.job_queue
        q._start = lambda job: None                            # the window's build is not started here
        w.set_workspace("build")
        _wait(app, lambda: False, 0.3)
        assert not w.jobs_dock.isVisible()
        job = q.submit(JQ.Job(name="Run all: 2 molecules", ids=["a", "b"], cfg=None))
        assert _wait(app, lambda: w.jobs_dock.isVisible(), 5)
        q.ended(True)
        assert _wait(app, lambda: job.status == "done", 5) and w.jobs_dock.isVisible()
        w.set_workspace("calculate")
        _wait(app, lambda: False, 0.3)
        w.jobs_dock.hide()                                     # closed by hand: the next job opens it again
        q.submit(JQ.Job(name="second", ids=["c"], cfg=None))
        assert _wait(app, lambda: w.jobs_dock.isVisible(), 5)
    finally:
        _close(app, w)
