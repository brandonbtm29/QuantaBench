"""PAUSE-1 in the window: Tools > Pause work, the status bar's button, the Machines dock's rows, the notices in the Run queue and Campaigns
docks, and the Jobs dock's own MD runs."""

from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

from quantabench.dist import control  # noqa: E402
from quantabench.dist import pause as P  # noqa: E402


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=30.0):
    import time

    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        time.sleep(0.02)
    return cond()


@pytest.fixture
def win(tmp_path, monkeypatch):
    from quantabench import settings as sm
    from quantabench.dist import client, profile
    from quantabench.gui.main_window import MainWindow

    monkeypatch.setattr(P, "_last", {})
    here = profile.machine_name()
    profs = [profile.MachineProfile(name=here, logical_cores=8), profile.MachineProfile(name="mac-test", logical_cores=8)]
    monkeypatch.setattr(profile, "load_profiles", lambda *a, **k: list(profs))
    monkeypatch.setattr(client, "discover", lambda *a, **k: {})
    app = _app()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "Runs")))
    w.computer_pause.timer.stop()                     # the tests look themselves
    yield w
    w.close()
    assert _wait(app, lambda: w.closed)


def _row(panel, name):
    return next(r for r, n in enumerate(panel._names) if n == name)


def _cell(panel, name, column):
    from quantabench.gui.machines_panel import COL

    r = _row(panel, name)
    return panel.table.cellWidget(r, COL[column]) if column == "Run" else panel.table.item(r, COL[column]).text()


def test_the_menu_and_the_status_bar(win):
    ctl = win.computer_pause
    tools = next(a.menu() for a in win.menuBar().actions() if a.text().replace("&", "") == "Tools")
    assert ctl.menu.menuAction() in tools.actions() and ctl.button.isHidden()
    assert win.keymap.actions("tools.pause_computer") == [ctl.a_computer]
    ctl.a_computer.trigger()
    st = P.state()
    assert st["scope"] == "computer" and st["mode"] == "drain" and not control.read_pause()["paused"]
    assert not ctl.button.isHidden() and ctl.button.text() == "This computer is paused" and ctl.a_computer.text() == "Resume this computer"
    ctl.a_every_now.trigger()
    assert P.state()["scope"] == "every" and P.state()["mode"] == "now" and ctl.button.text() == "Every computer is paused"
    ctl._fill_button_menu()
    assert [a.text() for a in ctl.button.menu().actions() if a.text()] == ["Resume every computer", "Resume this computer", "Show the computers"]
    ctl.button.menu().actions()[0].trigger()
    assert P.state()["scope"] == "computer" and _wait(_app(), lambda: "stays paused by itself" in win.statusBar().currentMessage())
    ctl.a_computer.trigger()
    assert not P.state()["paused"] and ctl.button.isHidden()


def test_a_pause_from_elsewhere_shows_at_the_next_look(win):
    seen = []
    win.computer_pause.changed.connect(lambda st: seen.append(st["scope"]))
    P.set_every(True)                                  # a terminal, or another computer through the synced folder
    win.computer_pause.check()
    win.computer_pause.check()
    assert seen == ["every"] and not win.computer_pause.button.isHidden()
    assert "paused (drain), every computer" in _cell(win.machines_panel, P.key(), "Status")


def test_the_machines_dock_pauses_one_or_every_computer(win):
    panel, app = win.machines_panel, _app()
    panel.refresh()
    assert panel.every_btn.text() == "Pause every computer" and panel.every_text.text() == ""
    # a computer that does not answer can be paused as well: the pause waits for it in the synced folder
    btn = _cell(panel, "mac-test", "Run")
    assert btn.isEnabled() and btn.text() == "Pause"
    offered = {a.text(): a.isEnabled() for a in btn.menu().actions() if a.text()}
    assert offered == {"Pause now (what runs stops at its next checkpoint)": True, "Pause its molecule jobs only": False,
                       "Pause its molecule jobs only, now": False}
    btn.click()
    assert P.state("mac-test")["scope"] == "computer" and not P.state()["paused"]
    assert _cell(panel, "mac-test", "Status") == "paused (drain), all its work, not confirmed" and _cell(panel, "mac-test", "Run").text() == "Resume"
    assert _wait(app, lambda: "when it is back" in panel.note.text())
    panel.every_btn.click()
    assert P.state()["scope"] == "every" and panel.every_btn.text() == "Resume every computer" and "Every computer is paused" in panel.every_text.text()
    assert _cell(panel, P.key(), "Run").text() == "Pause" and _cell(panel, "mac-test", "Run").text() == "Resume"
    panel.every_btn.click()
    assert not P.state()["paused"] and P.state("mac-test")["paused"]     # paused by itself: it stays so
    _cell(panel, "mac-test", "Run").click()
    assert not P.state("mac-test")["paused"] and _cell(panel, "mac-test", "Run").text() == "Pause"


def test_a_worker_that_has_read_the_pause_confirms_it(win, monkeypatch):
    panel = win.machines_panel
    P.set_computer("mac-test", True)
    monkeypatch.setattr(control, "load_statuses", lambda: {"mac-test": {"paused": True, P.SEEN: P.seen(P.state("mac-test"))}})
    panel.refresh()
    assert _cell(panel, "mac-test", "Status") == "paused (drain), all its work"


def test_the_notices_in_the_docks_lift_the_pause(win):
    app = _app()
    rq, camp = win.run_queue_panel, win.campaigns_panel
    rq.refresh(wait=True)
    assert rq.notice.isHidden() and camp.notice.isHidden()
    P.set_every(True)
    rq.refresh(wait=True)
    assert not rq.notice.isHidden() and "Every computer is paused with all its work" in rq.notice.text()
    assert not win.computer_pause.button.isHidden()                     # the dock's look tells the window too
    rq.notice.lift()
    assert _wait(app, lambda: not P.state()["paused"]) and _wait(app, lambda: rq.notice.isHidden())
    P.set_computer(None, True)
    camp.notice.show_pause(None, P.state())
    assert "This computer is paused" in camp.notice.text()
    camp.notice.lift()
    assert _wait(app, lambda: not P.state()["paused"])


def test_the_jobs_docks_md_runs_follow(win, tmp_path, monkeypatch):
    from quantabench.gui.job_queue import md_job
    from quantabench.md import supervisor as SV

    q, ctl = win.job_queue, win.computer_pause
    started, asked, status = [], [], {}
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: asked.append(Path(folder).name) or "asked")

    class Sup:
        def poll(self):
            return None if status.get(started[-1], {}).get("alive") else 0

    q.md_start = lambda job: started.append(job.output_dir.name) or Sup()
    q.md_status = lambda folder: dict(status.get(Path(folder).name, {"state": "written", "segments": []}))
    a, b = tmp_path / "a", tmp_path / "b"
    status["a"] = {"state": "running", "segments": [{}], "alive": True}
    P.set_every(True)
    ctl.check()
    ja = q.submit(md_job(a))
    jb = q.submit(md_job(b))
    assert started == [] and ja.status == "queued" and "every computer is paused" in ja.log[-1]
    P.set_every(False)
    ctl.check()
    assert started == ["a"] and ja.status == "running" and jb.status == "queued"
    P.set_computer(None, True)                         # drain: it runs on
    ctl.check()
    assert asked == [] and ja.status == "running"
    P.set_computer(None, True, "now")
    ctl.check()
    ctl.check()
    assert asked == ["a"] and ja.status == "cancelling"
    status["a"] = {"state": "paused", "segments": [{}, {}], "alive": False}
    q.md_poll()
    ctl.check()
    assert ja.status == "paused" and started == ["a"]
    P.set_computer(None, False)
    status["a"] = {"state": "running", "segments": [{}, {}], "alive": True}
    ctl.check()
    assert started == ["a", "a"] or started == ["a", "b"]                # it goes on, or takes its turn after the one that waited
    assert any(j.is_md and j.md_resume and j.output_dir == a for j in q.jobs)
    for j in list(q.jobs):                              # nothing runs when the window closes
        j.status = "done"
    q.md_running = None


def test_a_run_of_the_queue_or_a_campaign_is_left_to_them(win, tmp_path, monkeypatch):
    from quantabench.gui import computer_pause as G
    from quantabench.gui.job_queue import md_job

    camp = tmp_path / "camp"
    (camp / "runs" / "r1").mkdir(parents=True)
    job = md_job(camp / "runs" / "r1")
    assert not G._others_run(job)
    (camp / "campaign.json").write_text("{}")
    assert G._others_run(job)
    job.md_proc = object()                             # the window started it itself
    assert not G._others_run(job)
