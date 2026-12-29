"""PAUSE-1 in the window: Tools > Pause work, the status bar's button, the Machines dock's rows, the notices in the Run queue and Campaigns
docks, and the Jobs dock's own MD runs."""

import time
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
    assert _cell(panel, "mac-test", "Status") == "paused (drain), all its work" and _cell(panel, "mac-test", "Run").text() == "Resume"
    assert _wait(app, lambda: "when it is back" in panel.note.text())
    panel.every_btn.click()
    assert P.state()["scope"] == "every" and panel.every_btn.text() == "Resume every computer" and "Every computer is paused" in panel.every_text.text()
    assert _cell(panel, P.key(), "Run").text() == "Pause" and _cell(panel, "mac-test", "Run").text() == "Resume"
    panel.every_btn.click()
    assert not P.state()["paused"] and P.state("mac-test")["paused"]     # paused by itself: it stays so
    _cell(panel, "mac-test", "Run").click()
    assert not P.state("mac-test")["paused"] and _cell(panel, "mac-test", "Run").text() == "Pause"


def test_the_status_column_follows_the_newest_word(win, monkeypatch):
    """What the worker writes into its synced status file counts as soon as it is newer than its answer to the last Check workers; and under the
    computer's pause ``paused`` there is not the worker's own."""
    from datetime import UTC, datetime, timedelta
    from types import SimpleNamespace

    panel, said = win.machines_panel, {}
    monkeypatch.setattr(control, "load_statuses", lambda: {"mac-test": dict(said)} if said else {})

    def says(st, minutes=0, **kw):
        said.update({"updated": (datetime.now(UTC) + timedelta(minutes=minutes)).isoformat(), "paused": st["paused"], "own_paused": False,
                     P.SEEN: P.seen(st), "running": [], **kw})

    def status():
        panel.refresh()
        return _cell(panel, "mac-test", "Status")

    says(P.state("mac-test"))
    P.set_computer("mac-test", True)
    assert status() == "paused (drain), all its work, not confirmed"
    says(P.state("mac-test"))
    assert status() == "paused (drain), all its work"
    P.set_computer("mac-test", False)                                    # it has not read that yet
    assert status() == "resumed, not confirmed" and _cell(panel, "mac-test", "Run").text() == "Pause"
    says(P.state("mac-test"))
    assert status() == "no worker"
    # with an answer of its worker from before the pause
    panel._refs = {"mac-test": SimpleNamespace(url="http://100.1.1.1:1", error="", info={"queue": {"running": [], "queued": [], "paused": False,
                                                                                                 "own_paused": False}})}
    panel._checked_at = datetime.now().timestamp()
    P.set_computer("mac-test", True)
    assert "not confirmed" in status()
    says(P.state("mac-test"), minutes=1)
    assert status() == "paused (drain), all its work"
    P.set_computer("mac-test", False)
    assert status().startswith("resumed, not confirmed")
    says(P.state("mac-test"), minutes=2)
    assert status().startswith("idle")
    says(P.state("mac-test"), minutes=3, event="stop")                   # a worker that has ended has nothing to confirm
    panel._refs = {}
    P.set_computer("mac-test", True)
    assert status() == "paused (drain), all its work"


def test_a_computer_whose_worker_is_paused_by_itself_can_be_paused_too(win):
    panel = win.machines_panel
    control.write_pause(None, True, by="me", reason="battery")
    panel.refresh()
    btn = _cell(panel, P.key(), "Run")
    assert btn.text() == "Resume" and [a.text() for a in btn.menu().actions()][0] == "Pause all its work"
    btn.menu().actions()[0].trigger()
    assert P.state()["scope"] == "computer" and control.read_pause()["paused"]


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


def test_a_look_that_began_before_the_change_is_repeated(win, monkeypatch):
    from quantabench.gui import run_queue_panel as R

    app, panel, looks, gate = _app(), win.run_queue_panel, [], []
    real = R.load

    def slow(machine):
        ov = real(machine)
        looks.append(ov["computer"]["paused"])
        while not gate:
            time.sleep(0.01)
        return ov

    monkeypatch.setattr(R, "load", slow)
    P.set_computer(None, True)
    panel.refresh()
    assert _wait(app, lambda: looks)
    P.set_computer(None, False)
    win.computer_pause.state = {**win.computer_pause.state, "at": {}}
    win.computer_pause.check()
    gate.append(1)
    assert _wait(app, lambda: not panel._loading and len(looks) >= 2) and looks[:2] == [True, False] and panel.notice.isHidden()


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
    assert q.clear_finished() == 0 and q.job(ja.number) is ja            # it waits for the computer, so it stays on the list
    P.set_computer(None, False)
    status["a"] = {"state": "running", "segments": [{}, {}], "alive": True}
    win._closing = True                                                   # a window that closes starts nothing
    ctl.check()
    assert started == ["a"]
    win._closing = False
    ctl.check()
    assert started == ["a", "a"] and jb.status == "queued"               # first, before the one that waited
    assert any(j.is_md and j.md_resume and j.output_dir == a for j in q.jobs) and q.clear_finished() == 1
    _none_runs(q)


def _none_runs(q):                                                        # when the window closes
    for j in list(q.jobs):
        j.status = "done"
    q.md_running = None


@pytest.mark.parametrize("what", ["resumed and cancelled", "paused by hand"])
def test_a_run_that_somebody_has_taken_up_himself_is_left_alone(win, tmp_path, monkeypatch, what):
    from quantabench.gui.job_queue import md_job
    from quantabench.md import supervisor as SV

    q, ctl, started = win.job_queue, win.computer_pause, []
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: "asked")
    st = {"state": "running", "segments": [{}], "alive": True}
    q.md_start = lambda job: started.append(job.number) or type("Sup", (), {"poll": lambda self: None if st["alive"] else 0})()
    q.md_status = lambda folder: dict(st)
    job = q.submit(md_job(tmp_path / "a"))
    P.set_computer(None, True, "now")
    ctl.check()
    assert job.md_waits
    if what == "paused by hand":
        assert q.pause_md(job.number)                                     # the user's own pause, before the run has stopped for the computer
    st.update(state="paused", segments=[{}, {}], alive=False)
    q.md_poll()
    if what == "resumed and cancelled":
        new = q.resume_md(job.number)                                     # Resume in the Jobs dock: it waits for the computer
        assert new.status == "queued" and q.cancel(new.number)            # and then it is cancelled after all
    P.set_computer(None, False)
    ctl.check()
    assert started == [job.number] and not any(j.status in ("queued", "running") for j in q.jobs)


def test_a_followed_run_is_not_started_by_the_window(win, tmp_path):
    """The window found a run at work when it opened, whose turn to be followed came after it had stopped: that of the paused MD queue, say."""
    q, started = win.job_queue, []
    q.md_start = lambda job: started.append(job)
    q.md_status = lambda folder: {"state": "paused", "segments": [{}], "alive": False}
    P.set_computer(None, True)
    job = q.attach_md(tmp_path / "c")
    assert _wait(_app(), lambda: job.status == "paused") and started == [] and q.md_running is None


def test_a_run_that_stops_after_the_resume_still_goes_first(win, tmp_path, monkeypatch):
    """The pause is lifted while the run is on its way to its next pause point."""
    from quantabench.gui.job_queue import md_job
    from quantabench.md import supervisor as SV

    q, ctl, started, status = win.job_queue, win.computer_pause, [], {}
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: "asked")
    q.md_start = lambda job: started.append(job.output_dir.name) or type("Sup", (), {"poll": lambda self: None if status["a"]["alive"] else 0})()
    q.md_status = lambda folder: dict(status.get(Path(folder).name, {"state": "written", "segments": []}))
    status["a"] = {"state": "running", "segments": [{}], "alive": True}
    job, other = q.submit(md_job(tmp_path / "a")), q.submit(md_job(tmp_path / "b"))
    P.set_computer(None, True, "now")
    ctl.check()
    assert job.status == "cancelling" and job.md_waits
    P.set_computer(None, False)
    ctl.check()
    assert started == ["a"]
    status["a"] = {"state": "paused", "segments": [{}, {}], "alive": False}
    q.md_poll()
    status["a"] = {"state": "running", "segments": [{}, {}, {}], "alive": True}
    assert _wait(_app(), lambda: len(started) > 1) and started == ["a", "a"] and other.status == "queued" and not job.md_waits
    _none_runs(q)


def test_a_wsl_instance_resumes_what_holds_it(win, monkeypatch):
    from quantabench import settings as sm

    ctl = win.computer_pause
    monkeypatch.setattr(sm, "this_machine", lambda: "bench-pc-wsl")
    P.set_computer("bench-pc", True)
    ctl.check()
    assert ctl.a_computer.text() == "Resume bench-pc"
    ctl.set(True, mode="now")                                             # "Stop what is still running, too"
    assert P.state("bench-pc")["mode"] == "now" and not P.path_of("bench-pc-wsl").exists()
    ctl.a_computer.trigger()
    assert not P.state()["paused"] and not P.state("bench-pc")["paused"] and ctl.a_computer.text() == "Pause this computer"
    P.set_computer("bench-pc", True)                                      # both by themselves: one press, one pause
    P.set_computer("bench-pc-wsl", True)
    ctl.check()
    assert ctl.a_computer.text() == "Resume this computer"
    ctl.set(True, mode="now")
    assert P.state()["mode"] == "now" and P.state("bench-pc")["mode"] == "drain"
    ctl.a_computer.trigger()
    assert P.state("bench-pc")["paused"] and not P._read("bench-pc-wsl")["paused"] and ctl.a_computer.text() == "Resume bench-pc"


def test_the_row_of_a_worker_with_a_name_of_its_own(win, monkeypatch):
    from quantabench import settings as sm
    from quantabench.dist import profile
    from quantabench.gui.settings_machines import known_computers

    panel, here = win.machines_panel, profile.machine_name()
    monkeypatch.setattr(profile, "load_profiles", lambda *a, **k: [profile.MachineProfile(name=n, logical_cores=8) for n in (here, "bench-pc", "second")])
    rec = {"computer": "bench-pc", "own_paused": False, "running": []}
    monkeypatch.setattr(control, "load_statuses", lambda: {"second": dict(rec)})
    P.set_computer("bench-pc", True)
    st = P.state("bench-pc", "second")
    rec.update({"paused": True, P.SEEN: P.seen(st)})
    panel.refresh()
    assert _cell(panel, "second", "Status") == "paused (drain), all its work"
    row = next(r for r in known_computers(sm.Settings(), P.key()) if r["key"] == "second")
    assert row["Paused"].startswith("yes (drain)")
    btn = _cell(panel, "second", "Run")
    assert btn.text() == "Resume" and "bench-pc" in btn.toolTip()
    btn.click()
    assert not P.state("bench-pc")["paused"]
    _cell(panel, "second", "Run").click()                                 # Pause: the computer it runs on, with all its work
    assert P.state("bench-pc")["paused"] and not P.path_of("second").exists()


def test_the_word_of_the_worker_does_not_speak_for_the_md_queue(win, monkeypatch):
    from quantabench.md import run_queue as Q

    panel = win.machines_panel
    P.set_computer("mac-test", True, "now")
    P.set_computer(None, True)
    said = {k: {"paused": True, "own_paused": False, P.SEEN: P.seen(P.state(k))} for k in ("mac-test", P.key())}
    monkeypatch.setattr(control, "load_statuses", lambda: {k: dict(v) for k, v in said.items()})
    queue = {"runs": {}}
    monkeypatch.setattr(Q, "load_state", lambda machine=None: dict(queue))
    monkeypatch.setattr(Q, "worker_alive", lambda machine=None, state=None: True)
    panel.refresh()
    assert _cell(panel, "mac-test", "Status") == "paused (now), all its work, not confirmed"      # a queue from before the update
    assert _cell(panel, P.key(), "Status") == "paused (drain), all its work, not confirmed"
    assert panel._look_timer.isActive()
    queue[P.SEEN] = P.seen(P.state("mac-test"))
    panel._look_again()                                                   # looked at again by itself
    assert _cell(panel, "mac-test", "Status") == "paused (now), all its work" and "Not confirmed" not in panel.table.item(
        _row(panel, "mac-test"), 1).toolTip()


def test_a_worker_that_has_ended_has_nothing_to_confirm(win, monkeypatch):
    from datetime import UTC, datetime, timedelta
    from types import SimpleNamespace

    panel, here = win.machines_panel, P.key()
    rec = {"paused": False, "own_paused": False, "pid": 1, "pid_started": 1.0, P.SEEN: P.seen(P.state()), "updated": datetime.now(UTC).isoformat()}
    monkeypatch.setattr(control, "load_statuses", lambda: {here: dict(rec), "mac-test": dict(rec)})
    P.set_computer(None, True)
    P.set_computer("mac-test", True)
    panel.refresh()
    assert _cell(panel, here, "Status") == "paused (drain), all its work"        # killed, or lost to a reboot: this computer can tell
    assert _cell(panel, "mac-test", "Status").endswith("not confirmed")
    answer = {"running": [], "queued": [], "paused": False, "own_paused": False}
    panel._refs = {n: SimpleNamespace(url="http://100.1.1.1:1", error="", info={"queue": dict(answer)}) for n in (here, "mac-test")}
    panel._checked_at = datetime.now().timestamp()
    rec.update(event="stop", updated=(datetime.now(UTC) + timedelta(minutes=1)).isoformat())       # it ended after that answer
    panel.refresh()
    assert _cell(panel, here, "Status") == _cell(panel, "mac-test", "Status") == "paused (drain), all its work"
    P.set_every(True)                                                      # it ended while every computer was paused, and nobody has asked since
    rec.update(paused=True)
    panel._refs["mac-test"].info["queue"]["paused"] = panel._refs[here].info["queue"]["paused"] = True
    P.set_every(False)
    P.set_computer(None, False)
    P.set_computer("mac-test", False)
    panel.refresh()
    assert _cell(panel, here, "Status") == "this computer" and "resumed" not in _cell(panel, "mac-test", "Status")
    rec.update(own_paused=True)                                            # its last word, and this computer's own file says that it is over
    panel.refresh()
    assert _cell(panel, here, "Status") == "this computer" and _cell(panel, "mac-test", "Status") == "paused (last said)"
    rec.update(paused=True, own_paused=False, event="")
    panel._refs = {}
    panel.refresh()
    assert "not confirmed" not in _cell(panel, here, "Status")


def test_the_window_follows_a_run_in_the_default_output_folder(win, tmp_path, monkeypatch):
    from quantabench.gui import simulate_panel as SP

    monkeypatch.setattr(type(win.s), "output_path", lambda self: tmp_path)
    monkeypatch.setattr(win.s, "output_dir", "")
    monkeypatch.setattr(SP.SIM, "attachable", lambda root, depth=2: [Path(root) / "a"])
    win.job_queue.md_status = lambda folder: {"state": "paused", "segments": [{}], "alive": False}
    assert SP.reattach(win, wait=True) == [tmp_path / "a"]


def test_a_computer_whose_worker_does_not_answer_can_be_paused_too(win, monkeypatch):
    panel = win.machines_panel
    monkeypatch.setattr(control, "load_statuses", lambda: {"mac-test": {"paused": True, "own_paused": True}})
    panel.refresh()
    btn = _cell(panel, "mac-test", "Run")
    assert _cell(panel, "mac-test", "Status") == "paused (last said)" and btn.text() == "Pause" and btn.isEnabled()
    assert {a.text(): a.isEnabled() for a in btn.menu().actions() if a.text()} == {
        "Pause now (what runs stops at its next checkpoint)": True, "Resume its molecule jobs": False}
    btn.click()
    assert P.state("mac-test")["scope"] == "computer"


def test_a_single_molecule_follows_only_the_computers_pause(win, tmp_path):
    from test_machine_control import CONFIG, inputs

    from quantabench.chem import pipeline
    from quantabench.gui.workers import BuildWorker

    control.write_pause(None, True, by="me", reason="battery")            # the worker's own, which it sets by itself
    got = []
    for folder in (None, tmp_path / "in_a_project"):
        w = BuildWorker(inputs(1), pipeline.BuildConfig(**{**CONFIG, "write_files": folder is not None, "output_dir": str(tmp_path)}), run_dir=folder)
        w.finished.connect(lambda results, _folder: got.append([r.status for r in results]))
        w.run()
    assert got == [["ok"], ["ok"]]


def test_a_pause_that_changes_while_the_workers_are_asked(win, monkeypatch):
    """One computer that is off keeps the answers of the others waiting: what a worker wrote meanwhile is newer than what it answered."""
    from datetime import UTC, datetime
    from types import SimpleNamespace

    from quantabench.dist import client

    panel, app = win.machines_panel, _app()
    said = {"paused": True, "own_paused": False, "updated": "2026-01-01T00:00:00+00:00"}
    monkeypatch.setattr(control, "load_statuses", lambda: {"mac-test": dict(said)})

    def discover(timeout=3.0):
        said.update(paused=False, updated=datetime.now(UTC).replace(microsecond=0).isoformat())       # it answers, and then hears of the resume
        time.sleep(1.5)
        return {"mac-test": SimpleNamespace(url="http://100.1.1.1:1", error="", info={"queue": {"paused": True, "own_paused": False}})}

    monkeypatch.setattr(client, "discover", discover)
    panel.check_workers()
    assert _wait(app, lambda: not panel._busy)
    assert _cell(panel, "mac-test", "Status").startswith("idle")


def test_the_windows_computer_is_named_where_its_pause_holds(win, monkeypatch):
    from quantabench.gui.computer_pause import PauseNotice

    notice = PauseNotice(lambda fn: fn())
    P.set_computer("bench-pc", True)
    notice.show_pause("bench-pc-wsl", P.state("bench-pc-wsl"))
    assert "bench-pc is paused with all its work, which holds bench-pc-wsl too" in notice.text() and "Resume bench-pc<" in notice.text()
    P.set_computer("bench-pc-wsl", True)
    notice.show_pause("bench-pc-wsl", P.state("bench-pc-wsl"))
    assert "bench-pc-wsl is paused with all its work: " in notice.text() and "Resume it<" in notice.text()
    assert P.after_lift("bench-pc-wsl", P.state("bench-pc-wsl")) == " once bench-pc may as well" and P.after_lift("bench-pc", P.state("bench-pc")) == ""
    P.set_every(True)
    assert P.after_lift("bench-pc-wsl", P.state("bench-pc-wsl")) == " once every computer may"


def test_a_windows_own_run_is_followed_first(win, tmp_path, monkeypatch):
    """Only one is followed at a time, and this one the window can stop and resume."""
    from quantabench.gui import simulate_panel as SP
    from quantabench.md import supervisor as SV

    monkeypatch.setattr(type(win.s), "output_path", lambda self: tmp_path)
    monkeypatch.setattr(SP.SIM, "attachable", lambda root, depth=2: [tmp_path / "typed", tmp_path / "mine"])
    monkeypatch.setattr(SV, "run_by", lambda folder: "window" if Path(folder).name == "mine" else "hand")
    monkeypatch.setattr(win.job_queue, "attach_md", lambda f: None)
    assert SP.reattach(win, wait=True) == [tmp_path / "mine", tmp_path / "typed"]


def test_a_run_of_the_queue_or_a_campaign_is_left_to_them(win, tmp_path, monkeypatch):
    from quantabench.gui import computer_pause as G
    from quantabench.gui.job_queue import md_job
    from quantabench.md import supervisor as SV

    job, lock = md_job(tmp_path / "r1"), {"pid": 1, "machine": SV.machine_name(), "by": "window"}
    monkeypatch.setattr(SV, "lock_holder", lambda folder: lock)
    assert not G._others_run(job)                                         # started by a window that was closed since
    for by in ("queue", "campaign", "hand", None):                        # None: by an older QuantaBench, which does not say
        lock["by"] = by
        assert G._others_run(job)
    lock.update(by="window", machine="bench-mac")
    assert G._others_run(job)                                             # it goes on on another computer
    job.md_proc = object()                                                # this window has just started it
    assert not G._others_run(job)
