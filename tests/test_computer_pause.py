"""PAUSE-1: the pause of one computer with all its work, and of every computer (``dist.pause``): its files, and what the worker, the MD
queue, a campaign, a grid and a batch do while it holds. Their own pauses stay as they are under it."""

from __future__ import annotations

import json
import os
import threading
import time
from pathlib import Path

import pytest
from test_campaign import Fake, agent, fake_inspect
from test_campaign import make_campaign as campaign_of
from test_machine_control import CONFIG, TOKEN, VERSION, inputs, make_worker, qb_settings, stoppable, wait_for  # noqa: F401 - fixtures
from test_md_run_queue import Proc, end, pentane, runs, states, worker  # noqa: F401 - fixtures

from quantabench import cli
from quantabench import settings as settings_mod
from quantabench.chem import jobs
from quantabench.dist import batch, control
from quantabench.dist import campaign as C
from quantabench.dist import client as client_mod
from quantabench.dist import pause as P
from quantabench.dist import worker as worker_mod
from quantabench.dist.client import MachineWatch, Share, WorkerClient
from quantabench.md import run_queue as Q
from quantabench.md import supervisor as SV


@pytest.fixture(autouse=True)
def fresh(isolated_settings, monkeypatch):
    monkeypatch.setattr(P, "_last", {})
    return isolated_settings


def make_campaign(folder):
    return campaign_of(folder, machines={"lab-pc": {"max_area": 1.5}, "mac": {"order": "reverse"}})


# ------------------------------------------------------------------------------------------------ the files
def test_one_computer_and_every_computer_are_two_pauses():
    assert not P.state()["paused"] and P.state()["at"] == {} and not P.root().exists()          # nothing is written by looking
    P.set_computer("bench-mac", True)
    assert not P.state()["paused"] and P.state("bench-mac")["scope"] == "computer" and P.state("Bench-Mac")["mode"] == "drain"
    P.set_every(True, "now", by="bench-pc")
    here, mac = P.state(), P.state("bench-mac")
    assert (here["scope"], here["mode"], here["by"], here["computer"]) == ("every", "now", "bench-pc", None)
    assert mac["scope"] == "every" and mac["computer"]["paused"] and mac["mode"] == "now"
    assert here["why"].startswith("every computer is paused since ") and here["why"].endswith(", from bench-pc")
    P.set_every(False)                                                   # the one that is paused by itself stays paused
    assert not P.state()["paused"] and P.state("bench-mac")["scope"] == "computer" and P.state("bench-mac")["mode"] == "drain"
    P.set_every(True)
    P.set_computer("bench-mac", False)                                   # and the other way round
    assert P.state("bench-mac")["scope"] == "every" and P.state("bench-mac")["computer"] is None
    assert P.resume_command(P.state()) == "quantabench-cli machines resume --all"
    P.set_every(False)
    P.set_computer("bench-mac", True)
    assert P.resume_command(P.state("bench-mac"), "bench-mac") == "quantabench-cli machines resume bench-mac"
    P.set_computer(None, True)
    assert P.resume_command(P.state()) == "quantabench-cli machines resume" and P.path_of(P.key()).is_file()


def test_the_since_of_a_pause_stays_when_it_becomes_now():
    P.set_computer(None, True)
    d = json.loads(P.path_of(P.key()).read_text())
    P.path_of(P.key()).write_text(json.dumps({**d, "since": "2026-12-01T08:00:00+00:00"}))
    P.set_computer(None, True, "now")
    st = P.state()
    assert st["mode"] == "now" and st["since"] == "2026-12-01T08:00:00+00:00" and st["at"][P.key()] > d["at"]


def test_the_newest_of_two_changes_at_once_counts():
    """SyncThing keeps the loser of two changes as a conflict copy; the newer one counts wherever it ended up."""
    P.set_every(True)
    path = P.path_of(None)
    d = json.loads(path.read_text())
    other = path.with_name(path.stem + ".sync-conflict-20261229-101500-ABCDEFG.json")
    other.write_text(json.dumps({**d, "paused": False, "at": d["at"] - 5}))
    assert P.state()["paused"]
    other.write_text(json.dumps({**d, "paused": False, "at": d["at"] + 5}))
    assert not P.state()["paused"]
    P.set_every(True)                                                    # a new change is newer than both, also by a clock that runs behind
    assert P.state()["paused"] and json.loads(path.read_text())["at"] > d["at"] + 5


def test_a_file_that_cannot_be_read_holds_what_it_held(monkeypatch):
    monkeypatch.setattr(P.time, "sleep", lambda s: None)
    P.set_every(False)
    P.path_of(None).write_text('{"paused": tr')
    assert not P.state()["paused"]                                       # this process knows that it was no pause
    monkeypatch.setattr(P, "_last", {})
    st = P.state()                                                       # one that has just started does not
    assert st["paused"] and st["every"]["broken"].endswith("every_computer.json")
    P.set_every(False)
    assert not P.state()["paused"]


def test_a_file_that_cannot_be_read_beside_a_copy_that_can():
    """Half a file, and SyncThing's conflict copy of a computer whose clock runs ahead: the first press on Resume or Pause counts."""
    for paused in (True, False):
        P.set_every(paused)
        path = P.path_of(None)
        ahead = {**json.loads(path.read_text()), "at": time.time() + 3600.0}
        path.with_name(path.stem + ".sync-conflict-20261229-101500-ABCDEFG.json").write_text(json.dumps(ahead))
        path.write_text('{"paused": tr')
        P._last.clear()
        assert P.state()["paused"]                                        # nobody knows what it said last: safer
        P.set_every(not paused)
        assert P.state()["paused"] is not paused
    path.write_text('{"paused": tr')
    t0 = time.monotonic()
    for _ in range(20):
        assert P.state()["paused"]                                        # as it was, and without trying the same half file again and again
    assert time.monotonic() - t0 < 1.0


def test_the_settings_folder_away_for_a_moment(tmp_path, monkeypatch):
    P.set_computer(None, True)
    assert P.state()["paused"]
    at = settings_mod.settings_dir()
    at.rename(at.with_name("away"))                                      # a network drive that is gone
    assert P.state()["paused"]
    at.with_name("away").rename(at)
    P.path_of(P.key()).unlink()                                          # deleted by hand: no pause
    assert not P.state()["paused"]


def test_names_and_a_wsl_instance():
    for bad in ("../x", "a/b", "", " "):
        if bad.strip():
            with pytest.raises(P.PauseError):
                P.set_computer(bad, True)
    P.set_computer("bench-pc", True)
    assert P.state("bench-pc-wsl")["paused"] and P.state("other", "bench-pc")["paused"]           # its processor; worker --name bench-pc
    assert not P.state("bench-pcx")["paused"]
    P.set_computer("bench-pc-wsl", True)
    P.set_computer("bench-pc-wsl", False)                                # its own pause alone: the Windows computer stays paused, and holds it
    st = P.state("bench-pc-wsl")
    assert st["paused"] and P.state("bench-pc")["paused"] and st["name"] == "bench-pc" and st["why"].startswith("bench-pc is paused since")
    assert P.resume_command(st, "bench-pc-wsl") == "quantabench-cli machines resume bench-pc"
    assert P.lift("bench-pc-wsl", st).startswith("Resumed bench-pc, ") and not P.state("bench-pc-wsl")["paused"]
    P.set_computer("bench-pc-wsl", True)
    assert not P.state("bench-pc")["paused"]                             # the other way round Windows works on


def test_what_a_process_confirms():
    P.set_every(True)
    st = P.state()
    rec = {P.SEEN: P.seen(st)}
    assert P.confirmed(rec, st) is True and P.confirmed({}, st) is None and P.confirmed(None, st) is None
    P.set_every(True, "now")
    assert P.confirmed(rec, P.state()) is False                          # it has not read the newer one


def test_lift_lifts_what_is_shown():
    P.set_computer(None, True)
    P.set_every(True)
    assert P.lift(None, P.state()) == f"Resumed every computer. {P.key()} stays paused by itself."
    assert P.lift(None, P.state()).startswith(f"Resumed {P.key()}") and not P.state()["paused"]
    P.set_computer("bench-pc", True)                                     # a process named after another computer: the file that holds it
    P.lift("bench-mac", P.state("bench-mac", "bench-pc"))
    assert not P.state("bench-pc")["paused"]


def test_lifting_the_pause_of_a_wsl_instance_that_has_one_of_its_own():
    P.set_computer("bench-pc", True)
    P.set_computer("bench-pc-wsl", True)
    text = P.lift("bench-pc-wsl", P.state("bench-pc-wsl"))
    assert "Resumed bench-pc-wsl" in text and "bench-pc is paused" in text and P.state("bench-pc")["paused"]
    assert "Resumed bench-pc," in P.lift("bench-pc-wsl", P.state("bench-pc-wsl")) and not P.state("bench-pc-wsl")["paused"]


def test_a_worker_that_was_killed_is_not_at_work(monkeypatch):
    """It has not written that it ended; its status file names its process."""
    _status(P.key(), pid=os.getpid(), pid_started=None, running=[])
    assert worker_mod.lives_here(control.load_statuses()[P.key()])
    P.set_computer(None, True)
    assert not P.overview([None], [])["computers"][0]["parts"][0]["text"].startswith("not running")
    _status(P.key(), pid=os.getpid(), pid_started=1.0, running=["j1"])    # another process has that number now
    rec = control.load_statuses()[P.key()]
    assert worker_mod.lives_here(rec) is False and worker_mod.lives_here({"event": "stop"}) is False and worker_mod.lives_here({}) is None
    part = P.overview([None], [])["computers"][0]["parts"][0]
    assert part["text"].startswith("not running") and part["running"] == 0 and not part["old"]
    import psutil  # or it is the worker, and the clock was set since it started

    monkeypatch.setattr(psutil.Process, "cmdline", lambda self: ["python", "-m", "quantabench", "worker", "--port", "8765"])
    assert worker_mod.lives_here(rec) is True

    def denied(self):
        raise psutil.AccessDenied(self.pid)

    monkeypatch.setattr(psutil.Process, "cmdline", denied)                # macOS and Windows: another account's process has that number now
    assert worker_mod.lives_here(rec) is False
    worker_mod.default_state_dir().mkdir(parents=True, exist_ok=True)     # a worker from before the update: another worker's old lock tells nothing
    (worker_mod.default_state_dir() / worker_mod.STATE_LOCK).write_text(json.dumps({"pid": 999999, "host": "elsewhere"}))
    assert worker_mod.lives_here({"paused": False}) is None


def test_the_command(capsys, monkeypatch):
    monkeypatch.setattr(control, "load_statuses", lambda: {"bench-mac": {"updated": "2026-12-01T08:00:00+00:00", "running": ["j1"], "paused": False}})
    assert cli.main(["machines", "pause"]) == 0 and P.state()["scope"] == "computer"
    assert "with all its work (worker, MD queue, campaigns)" in capsys.readouterr().out
    assert cli.main(["machines", "pause", "--all", "--now"]) == 0
    out = capsys.readouterr().out
    assert "Every computer is paused: work in progress stops at its next checkpoint" in out and "one that is off or offline, when it is back" in out
    assert "from a QuantaBench that does not know this pause: quantabench-cli worker pause bench-mac" in out
    assert cli.main(["machines", "resume"]) == 0
    assert "its pause is lifted, but every computer is paused since" in capsys.readouterr().out and P.state()["scope"] == "every"
    assert cli.main(["machines", "paused"]) == 0 and capsys.readouterr().out.startswith("Every computer is paused since")
    assert cli.main(["machines", "resume", "--all"]) == 0 and not P.state()["paused"]
    capsys.readouterr()
    assert cli.main(["machines", "pause", "bench-mac"]) == 0 and P.state("bench-mac")["paused"] and not P.state()["paused"]
    assert cli.main(["machines", "pause", "nobody"]) == 2 and "known: " in capsys.readouterr().err
    assert cli.main(["machines", "pause", "bench-mac", "--all"]) == 2
    capsys.readouterr()
    assert cli.main(["machines", "paused", "--json"]) == 0
    got = {r["machine"]: r["state"]["paused"] for r in json.loads(capsys.readouterr().out)["computers"]}
    assert got == {P.key(): False, "bench-mac": True}


def test_the_older_commands_keep_their_meaning(capsys):
    """``worker pause`` / ``resume`` still write ``pause.json`` alone, whatever the computer's pause says."""
    P.set_computer(None, True)
    assert cli.main(["worker", "pause"]) == 0 and control.read_pause()["paused"]
    assert cli.main(["worker", "resume"]) == 0 and not control.read_pause()["paused"]
    assert "quantabench-cli machines resume" in capsys.readouterr().out and P.state()["paused"]
    P.set_computer(None, False)
    assert cli.main(["worker", "pause", "--now"]) == 0
    assert not P.state()["paused"] and control.read_pause()["mode"] == "now"


def _status(name, **kw):
    control.publish_status(name, {"url": "", "event": "", "paused": False, "own_paused": False, "running": [], "queued": 0, **kw})


def test_a_worker_with_its_own_name_belongs_to_its_computer(capsys):
    P.set_computer(None, True)
    _status("second", computer=P.key(), paused=True, running=["j1"], **{P.SEEN: P.seen(P.state(None, "second"))})
    assert P.computers() == [P.key()]
    part = P.overview()["computers"][0]["parts"][0]
    assert (part["part"], part["running"], part["confirmed"]) == ("worker second", 1, True)
    P.set_computer(None, False)
    assert cli.main(["machines", "pause", "second"]) == 2 and f"second is a worker on {P.key()}" in capsys.readouterr().err
    P.set_computer("second", True)                                       # a file under that name (an older command, or a renamed computer)
    row = P.overview()["computers"][0]
    assert not row["state"]["paused"] and "machines resume second" in row["parts"][0]["text"] and row["parts"][0]["own"]
    assert P.resume_command(P.state(None, "second")) == "quantabench-cli machines resume second"
    assert cli.main(["machines", "resume", "second"]) == 0 and not P.state(None, "second")["paused"]


def test_the_pauses_of_their_own_are_named(runs, capsys):  # noqa: F811
    """``machines paused`` is where one looks when work stands still: also for a worker's pause without a worker, and a queue on hold."""
    control.write_pause(None, True, by="me")
    assert cli.main(["machines", "paused"]) == 0 and "worker: is paused by itself" in capsys.readouterr().out
    _status(P.key(), event="stop", own_paused=True)
    assert "not running" in (t := P.overview()["computers"][0]["parts"][0]["text"]) and "quantabench-cli worker resume" in t
    Q.add(runs[:1])
    d = Q.load_state()
    d["hold"] = {"why": "r1 was paused by itself. Resume continues it", "resumes": Q.load().resumes, "at": time.time()}
    Q.queue_dir().mkdir(parents=True, exist_ok=True)
    (Q.queue_dir() / Q.STATE_FILE).write_text(json.dumps(d))
    part = P.overview()["computers"][0]["parts"][1]
    assert part["own"] and "because r1 was paused by itself" in part["text"] and "quantabench-cli md queue resume" in part["text"]


def test_a_computer_known_from_a_campaign_alone(tmp_path):
    folder = make_campaign(tmp_path / "my camp")
    (folder / "log").mkdir()
    C.write_json(folder / "log" / "lab-pc.agent.json", {"pid": 4242, "create_time": None})
    (folder / "log" / "lab-pc.log").write_text("agent started\n")
    assert "lab-pc" in P.computers([folder]) and P.key() in P.computers([folder])
    P.set_every(True)
    part = P.overview(["lab-pc"], [folder])["computers"][0]["parts"][0]
    assert part["old"] and P.quoted(folder) in part["text"] and P.quoted(folder) != str(folder)          # pasted as it is, with its space
    os.utime(folder / "log" / "lab-pc.log", (time.time() - 5 * 86400,) * 2)                               # it was switched off days ago
    ov = P.overview(["lab-pc"], [folder])
    part = ov["computers"][0]["parts"][0]
    assert "its agent was last heard from" in part["text"] and not part["old"] and P.notes_of(ov) == []
    v = next(v for v in C.machine_views(folder, C.Spec.load(folder), C.observe(folder)) if v.machine == "lab-pc")
    assert v.state == "paused" and "last heard from" in v.detail and "not running" not in v.detail
    P.set_every(False)
    assert P.overview(["lab-pc"], [folder])["computers"][0]["parts"] == []


# ------------------------------------------------------------------------------------------------ the worker
@pytest.fixture
def manager(tmp_path):
    m = worker_mod.JobManager(tmp_path / "runs", P.key(), state_dir=tmp_path / "state", awake=False, watch=False)
    m.start()
    yield m
    m.stop(5)


def test_the_worker_follows_and_keeps_its_own_pause(manager):
    P.set_computer(None, True)
    manager.check_computer_pause()
    q = manager.queue_state()
    assert (q["paused"], q["own_paused"], q["pause"]["reason"]) == (True, False, "computer") and P.confirmed(q, P.state())
    assert not manager.paused and not control.read_pause(manager.pause_dir)["paused"]
    manager.set_paused(True, by="me")                                    # its own pause under it
    P.set_computer(None, False)
    manager.check_computer_pause()
    q = manager.queue_state()
    assert (q["paused"], q["own_paused"], q["pause"]["by"]) == (True, True, "me")
    manager.set_paused(False)
    assert not manager.queue_state()["paused"] and manager.queue_state()["pause"] is None


def test_a_worker_with_a_name_of_its_own_follows_its_computer(tmp_path):
    m = worker_mod.JobManager(tmp_path / "runs", "second", state_dir=tmp_path / "state", awake=False, watch=False)
    P.set_computer(None, True)
    m.check_computer_pause()
    assert m.at_rest
    P.set_computer(None, False)
    P.set_computer("second", True, "now")
    m.check_computer_pause()
    assert m.at_rest and m.stops_now


@pytest.mark.parametrize("mode", ["drain", "now"])
def test_a_job_that_runs_stops_and_goes_on(make_worker, monkeypatch, mode):  # noqa: F811
    monkeypatch.setattr(worker_mod.JobManager, "WATCH_S", 0.1)
    started = stoppable(monkeypatch, 0.5)
    w = make_worker(P.key())
    c = WorkerClient(w.url, TOKEN)
    job = c.submit(inputs(4), dict(CONFIG), "x")
    wait_for(lambda: started, what="the first molecule")
    P.set_every(True, mode)
    wait_for(lambda: c.status(job)["state"] == "paused", what="the pause")
    st = c.status(job)
    assert st["machine_paused"] and st["counts"].get("ok", 0) == len(started) - (mode == "now") < 4       # the last one finished, or stopped
    n = len(started)
    time.sleep(0.6)
    assert len(started) == n                                              # nothing new starts
    P.set_every(False)
    assert c.wait(job, poll=0.1, timeout=120)["state"] == "done"
    assert w.manager.queue_state()["paused"] is False


def test_a_restarted_worker_starts_no_job_under_the_pause(tmp_path):
    P.set_every(True)
    m = worker_mod.JobManager(tmp_path / "runs", "w1", state_dir=tmp_path / "state", awake=False, watch=False)
    m.start()
    try:
        job = m.submit(worker_mod.validate_job(client_mod.job_body(inputs(1), dict(CONFIG), "x"), VERSION))
        time.sleep(0.5)
        assert job.state == "queued" and m.queue_state()["paused"]
    finally:
        m.stop(5)


def test_a_windows_batch_follows_the_pause():
    def gate(**kw):
        got = control.pause_gate(**kw)
        return got["mode"], got.get("interrupt"), got.get("why", "")

    assert gate() == ("run", None, "")
    P.set_computer(None, True)
    assert gate()[:2] == ("hold", False) and "(quantabench-cli machines resume)" in gate()[2] and gate(own=False) == gate()
    P.set_every(True, "now")
    assert gate()[:2] == ("hold", True) and "machines resume --all" in gate()[2]
    P.set_every(False)
    P.set_computer(None, False)
    control.write_pause(None, True, by="me")                                    # its own pause alone
    assert gate()[:2] == ("hold", False) and "quantabench-cli worker resume" in gate()[2]
    control.write_pause(None, True, by="me", reason="battery")
    assert "since it ran on battery" in gate()[2] and "quantabench-cli worker resume" in gate()[2]
    assert gate(own=False) == ("run", None, "")                                 # which does not hold a single molecule


def test_a_hold_that_becomes_now_interrupts_too():
    ctl = jobs.BatchControl(source=control.pause_gate, interval=0.0)
    P.set_computer(None, True)
    assert ctl.poll() == "hold" and not ctl.stopping_running
    P.set_computer(None, True, "now")
    assert ctl.poll() == "hold" and ctl.stopping_running
    ctl.interrupt = False                                                 # the batch has stopped what ran
    assert ctl.poll() == "hold" and not ctl.stopping_running              # and is asked once
    P.set_computer(None, False)
    assert ctl.poll() == "run"


def test_now_stops_the_molecule_of_a_windows_batch_and_of_a_single_molecule(tmp_path, monkeypatch):
    """One lane works in the process itself: the pause that comes while a molecule runs is read at its checkpoints."""
    from quantabench.chem import pipeline

    started = stoppable(monkeypatch, 1.0)
    cfg = pipeline.BuildConfig(**{**CONFIG, "write_files": False, "output_dir": str(tmp_path)})
    for n in (2, 1):
        ctl = jobs.BatchControl(source=control.pause_gate, interval=0.05)
        got: list = []
        stages: list = []

        def go(n=n, ctl=ctl, got=got, stages=stages):
            kw = {"control": ctl, "progress": lambda i, total, stage, mol_id: stages.append(stage)}
            if n > 1:
                got.append(jobs.run_resumable(inputs(n), cfg, tmp_path / "batch", **kw)[0])
            else:
                got.append(pipeline.run(inputs(1), cfg, **kw)[0])

        started.clear()
        t = threading.Thread(target=go)
        t.start()
        wait_for(lambda: started, what="the first molecule")
        P.set_computer(None, True, "now")
        time.sleep(1.5)
        assert len(started) == 1 and not got                              # stopped, and held: it would have ended by itself by now
        assert stages[-1] == "queued"                                     # and not shown as at work
        P.set_computer(None, False)
        t.join(60)
        assert [r.status for r in got[0]] == ["ok"] * n and len(started) == n + 1      # the one that stopped ran again


def test_now_stays_now_when_the_grids_client_calls(tmp_path):
    manager = worker_mod.JobManager(tmp_path / "runs", P.key(), state_dir=tmp_path / "state", awake=False, watch=False)      # not started
    job = manager.submit(worker_mod.validate_job(client_mod.job_body(inputs(1), dict(CONFIG), "x"), VERSION))
    job.state, job.control = "running", jobs.BatchControl()
    P.set_every(True, "now")
    manager.check_computer_pause()
    assert job.control.mode == "drain" and job.control.stopping_running
    manager.sync(job.id)
    assert job.control.stopping_running
    P.set_every(False)
    manager.check_computer_pause()
    assert job.control.mode == "run" and not job.control.interrupt


def test_now_stops_the_benchmark_and_it_runs_again(make_worker, monkeypatch):  # noqa: F811
    from quantabench.dist import profile

    monkeypatch.setattr(worker_mod.JobManager, "WATCH_S", 0.1)
    real, runs_ = profile.local_profile, []

    def fake(bench=False, methods=None, should_stop=None, **kw):
        prof = real(**{k: v for k, v in kw.items() if k in ("address", "keep_previous")})
        if bench:
            runs_.append("begun")
            end = time.monotonic() + (30 if len(runs_) == 1 else 0)
            while time.monotonic() < end and not should_stop():
                time.sleep(0.02)
            prof.throughput = {"mmff@cpu": float(len(runs_))}
        return prof

    monkeypatch.setattr(profile, "local_profile", fake)
    w = make_worker("joiner", bench="always")
    wait_for(lambda: runs_, what="the benchmark")
    P.set_every(True, "now")
    wait_for(lambda: w.manager.at_rest, what="the pause")
    time.sleep(0.5)
    assert len(runs_) == 1 and not (w.profile and w.profile.throughput)
    P.set_every(False)
    wait_for(lambda: w.manager.hold == "", what="the second benchmark")
    assert w.profile.throughput == {"mmff@cpu": 2.0}


# ------------------------------------------------------------------------------------------------ a grid and a batch
def _grid(tmp_path, shares):
    return client_mod.GridRun(id="g", folder=str(tmp_path), label="t", created="", client="me", quantabench_version="x", method="mmff", config={},
                              weights={}, ids=[], shares=shares)


def test_a_grid_moves_no_molecule_while_every_computer_is_paused(tmp_path):
    a = Share(machine="mac", url="http://100.1.1.1:1", n=3, job_id="a" * 12, state="running", ids=["x", "y", "z"], counts={"pending": 3})
    b = Share(machine="tower", url="http://100.1.1.2:1", n=3, job_id="b" * 12, state="running", ids=["u", "v", "w"], counts={"pending": 3})
    moved, clock, every = [], [0.0], [True]
    w = MachineWatch(_grid(tmp_path, [a, b]), lambda s, n, d: moved.append(s.machine) or [], lambda *x, **k: None, lambda s: None, lambda s, r: {},
                     log=lambda t: None, clock=lambda: clock[0], away_after_s=60, away_running_after_s=120, all_paused=lambda: every[0])
    for _ in range(2):
        w.ok(a, {"state": "running", "machine_paused": True})
        w.ok(b, {"state": "running"})                                     # it has not read the pause yet
        w.step()
    assert moved == []
    every[0] = False                                                      # only the Mac is paused: the tower takes over
    w.step()
    assert moved == ["mac"]


def test_a_grid_waits_for_the_file_to_reach_the_others(tmp_path):
    """The pause of every computer is lifted here and has not reached the others yet: nothing is taken from them, and a computer that is
    away is still waited for, because one of them can take its molecules in a moment."""
    a = Share(machine="mac", url="http://100.1.1.1:1", n=3, job_id="a" * 12, state="running", ids=["x", "y", "z"], counts={"pending": 3})
    b = Share(machine="tower", url="http://100.1.1.2:1", n=3, job_id="b" * 12, state="done", ids=["u", "v", "w"], counts={"ok": 3})
    c = Share(machine="pc", url="http://100.1.1.3:1", n=3, job_id="c" * 12, state="running", ids=["r", "s", "t"], counts={"pending": 3})
    moved, clock = [], [0.0]
    w = MachineWatch(_grid(tmp_path, [a, b, c]), lambda s, n, d: moved.append(s.machine) or [], lambda *x, **k: None, lambda s: None,
                     lambda s, r: {}, log=lambda t: None, clock=lambda: clock[0], away_after_s=60, away_running_after_s=120,
                     all_paused=lambda: False)
    held = {"machine_paused": True, "every_only": True}
    for clock[0] in (0.0, 100.0, 200.0):
        w.ok(b, {"state": "done", **held})
        w.ok(c, {"state": "running", **held})
        if not clock[0]:
            w.ok(a, {"state": "running", **held})
        w.step()
    assert moved == [] and "mac" in w.away and not w.settled(a)
    for s in (b, c):
        w.ok(s, {"state": s.state, "machine_paused": True, "every_only": False})     # these two are paused by themselves
    w.step()
    assert "pc" in moved or w.settled(a)
    assert w.settled(a)


def test_a_grid_does_not_wait_for_ever_for_a_file_that_does_not_come(tmp_path):
    """The other computer answers, but its settings folder no longer syncs: it never hears that the pause of every computer is lifted."""
    a = Share(machine="mac", url="http://100.1.1.1:1", n=3, job_id="a" * 12, state="running", ids=["x", "y", "z"], counts={"pending": 3})
    b = Share(machine="tower", url="http://100.1.1.2:1", n=3, job_id="b" * 12, state="done", ids=["u", "v", "w"], counts={"ok": 3})
    moved, said, clock, every = [], [], [0.0], [True]
    w = MachineWatch(_grid(tmp_path, [a, b]), lambda s, n, d: moved.append(s.machine) or [], lambda *x, **k: None, lambda s: None, lambda s, r: {},
                     log=said.append, clock=lambda: clock[0], away_after_s=60, away_running_after_s=120, all_paused=lambda: every[0])
    for t in range(0, 2 * 86400, 30):
        clock[0] = float(t)
        every[0] = t < 86400
        w.ok(a, {"state": "running", "machine_paused": True, "every_only": True})
        w.ok(b, {"state": "done"})
        w.step()
        if moved:
            break
    assert moved == ["mac"] and P.LIFT_REACHES_S - 60 <= t - 86400 <= P.LIFT_REACHES_S + 60
    assert sum("has not heard that the pause of every computer is lifted" in s for s in said) == 1


def test_a_batch_waits_for_the_computers_when_all_are_paused():
    from types import SimpleNamespace

    from quantabench import __version__

    def ref(**queue):
        return SimpleNamespace(name="x", reachable=True, info={"quantabench_version": __version__, "queue": queue}, error="")

    refs = {"w1": ref(paused=True, own_paused=False, every_only=True), "w2": ref(paused=True, own_paused=True, every_only=False),
            "w3": ref(paused=True, own_paused=False, every_only=False)}           # its computer is paused by itself as well
    for paused in (True, False):                                          # also in the minutes that the end of it takes to reach the others
        P.set_every(paused)
        machines, note = batch.ready_machines("auto", discover=lambda *a, **k: refs)
        assert machines == ["w1", "local"] and "w2 not used: paused" in note and "w3 not used: paused" in note
    path = P.path_of(None)
    path.write_text(json.dumps({**json.loads(path.read_text()), "at": time.time() - 2 * P.LIFT_REACHES_S}))
    machines, note = batch.ready_machines("auto", discover=lambda *a, **k: refs)
    assert machines == ["local"] and "w1 not used: paused (it has not heard" in note


def test_a_cancel_during_the_pause_leaves_no_folder_behind_that_does_not_exist(tmp_path):
    from quantabench.chem import pipeline

    P.set_computer(None, True)
    stop, said = threading.Event(), []
    threading.Timer(0.5, stop.set).start()
    cfg = pipeline.BuildConfig(**{**CONFIG, "write_files": True, "output_dir": str(tmp_path)})
    ctl = jobs.BatchControl(source=control.pause_gate, interval=0.05)
    results, folder = pipeline.run(inputs(1), cfg, control=ctl, should_stop=stop.is_set, log=said.append)
    assert results == [] and folder is None and any("Paused" in s and "machines resume" in s for s in said)


# ------------------------------------------------------------------------------------------------ the MD queue
def test_the_md_queue_waits_and_goes_on(runs):  # noqa: F811
    Q.add(runs[:2])

    def first(_e):
        P.set_computer(None, True)                                        # paused while r1 runs: it finishes
        return "done"

    naps = []

    def sleep(s):
        naps.append(Q.load_state().get(P.SEEN))
        if len(naps) == 3:
            assert states() == ["done", "waiting"] and "the computer is paused" in Q.headline(Q.overview())
            P.set_computer(None, False)

    w = worker({"r1": [first]})
    w.sleep = sleep
    w.work()
    assert w.seen == [("r1", False), ("r2", False)] and states() == ["done", "done"]
    assert naps[1]["paused"] is True                                      # state.json says that the queue has seen it
    q = Q.load()
    assert not q.paused and q.changed == ""                              # the queue's own pause was never touched


def test_the_queues_own_pause_outlasts_the_computers(runs):  # noqa: F811
    Q.add(runs[:1])
    Q.pause()
    P.set_every(True)
    ov = Q.overview()
    assert ov["paused"] and ov["computer"]["paused"]
    P.set_every(False)
    ov = Q.overview()
    assert ov["paused"] and not ov["computer"]["paused"]


@pytest.mark.parametrize("mode", ["drain", "now"])
def test_an_md_run_stops_at_its_checkpoint_only_with_now(runs, monkeypatch, mode):  # noqa: F811
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: asked.append(folder.name) or "")
    Q.add(runs[:1])

    class Run:
        def __init__(self, e, resuming):
            self.e, self.first, self.polls = e, not resuming, 0

        def poll(self):
            self.polls += 1
            if self.first and self.polls == 2:
                P.set_computer(None, True, mode)
            if self.first and not asked and self.polls < 6:
                return None
            end(self.e.path, "paused" if asked and self.first else "done")
            return 0

    seen, naps = [], [0]

    def sleep(_s):
        naps[0] += 1
        if states() == ["paused"] or naps[0] > 50:
            P.set_computer(None, False)

    w = Q.Worker(launch=lambda e, resuming: seen.append(resuming) or Run(e, resuming), busy=lambda: False, analysis=lambda f: "", echo=None, sleep=sleep)
    w.work()
    assert states() == ["done"]
    if mode == "now":
        assert asked == ["r1"] and seen == [False, True]
        assert Q.load_state()["runs"][Q.load().runs[0].id]["starts"] == 1       # the start that a pause ended does not count against it
    else:
        assert asked == [] and seen == [False]


def _going_on(e, monkeypatch):
    """``e`` is recorded as running and its supervisor lives, while this process has not started it."""
    d = Q.load_state()
    d.setdefault("runs", {})[e.id] = {"name": e.name, "state": "running", "starts": 1}
    Q.queue_dir().mkdir(parents=True, exist_ok=True)
    (Q.queue_dir() / Q.STATE_FILE).write_text(json.dumps(d))
    live = [True]
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1} if live[0] and Path(folder) == e.path else None)
    return live


@pytest.mark.parametrize("mode", ["drain", "now"])
def test_a_restarted_md_queue_asks_the_run_that_went_on(runs, monkeypatch, mode):  # noqa: F811
    """The queue's process was started anew (an update) while its run went on: "now" reaches that run too."""
    Q.add(runs[:1])
    e = Q.load().runs[0]
    live, naps = _going_on(e, monkeypatch), [0]
    P.set_computer(None, True, mode)

    def sleep(_s):
        naps[0] += 1
        if naps[0] == 5:
            assert SV.read_stop(e.path) == ("pause" if mode == "now" else None)
            live[0] = False                                               # it has stopped, or it is done
            end(e.path, "paused" if mode == "now" else "done")
            P.set_computer(None, False)

    w = worker({"r1": ["done"]}, busy=lambda: live[0])
    w.sleep = sleep
    w.work()
    assert states() == ["done"] and w.seen == ([("r1", True)] if mode == "now" else [])
    assert Q.load_state()["runs"][e.id]["starts"] == 1


def test_a_restarted_md_queue_knows_when_that_run_has_stopped(runs, monkeypatch):  # noqa: F811
    Q.add(runs[:2])
    e = Q.load().runs[0]
    live, naps = _going_on(e, monkeypatch), [0]
    P.set_computer(None, True, "now")

    def sleep(_s):
        naps[0] += 1
        if naps[0] == 2:
            assert Q.is_running(e, Q.load_state())
            live[0] = False
            end(e.path, "paused")
        if naps[0] == 4:
            assert Q.entry_state(e, Q.load_state())["state"] == "paused" and not Q.is_running(e, Q.load_state())
            assert "2 runs wait" in Q.headline(Q.overview()) and "running" not in Q.headline(Q.overview())
            P.set_computer(None, False)

    w = worker({}, busy=lambda: live[0])
    w.sleep = sleep
    w.work()
    assert naps[0] >= 4 and w.seen == [("r1", True), ("r2", False)] and states() == ["done", "done"]


@pytest.mark.parametrize("by, asked", [("queue", True), (None, True), ("hand", False), ("window", False), ("elsewhere", False)])
def test_the_md_queue_asks_only_its_own_run(runs, monkeypatch, by, asked):  # noqa: F811
    """Somebody else has taken up a run of the list, in a terminal, in the window or on another computer: it is not the queue's to stop.
    ``None``: the lock of an older QuantaBench, which does not say."""
    Q.add(runs[:1])
    e, naps = Q.load().runs[0], [0]
    _going_on(e, monkeypatch)
    lock = {"pid": 1, "machine": "bench-mac"} if by == "elsewhere" else {"pid": 1, "machine": SV.machine_name(), **({"by": by} if by else {})}
    monkeypatch.setattr(SV, "lock_holder", lambda folder: lock if Path(folder) == e.path else None)
    P.set_computer(None, True, "now")

    class Enough(Exception):
        pass

    def sleep(_s):
        naps[0] += 1
        if naps[0] == 3:
            raise Enough

    w = worker({}, busy=lambda: True)
    w.sleep = sleep
    with pytest.raises(Enough):
        w.work()
    assert (SV.read_stop(e.path) == "pause") is asked and Q.load_state()["runs"][e.id]["starts"] == (0 if asked else 1)
    assert Q.is_running(e, Q.load_state()) is asked and ("stops at its next checkpoint" in Q.headline(Q.overview())) is asked


def test_the_md_queue_starts_no_run_that_goes_on_already(runs, monkeypatch):  # noqa: F811
    """Somebody continues a run of the list in a terminal, which ``busy`` need not see: starting it again would be refused and count as failed."""
    Q.add(runs[:1])
    live, naps = [True], [0]
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1, "machine": SV.machine_name(), "by": "hand"} if live[0] else None)
    w = worker({}, busy=lambda: False)

    def sleep(_s):
        naps[0] += 1
        if naps[0] == 5:
            assert w.seen == [] and "r1 is running already" in Q.load_state()["doing"]
            live[0] = False

    w.sleep = sleep
    w.work()
    assert [n for n, _ in w.seen] == ["r1"] and states() == ["done"]


@pytest.mark.parametrize("by, how, holds", [("hand", "paused", True), ("hand", "stopped", True), ("hand", "done", False), ("window", "paused", True),
                                            ("window", "for the computer", False)])
def test_the_md_queue_leaves_a_run_that_somebody_has_stopped_himself(runs, monkeypatch, by, how, holds):  # noqa: F811
    """`md run` in a terminal, then `md pause` or Ctrl+C: the queue has waited, and does not undo that. It holds until Resume."""
    Q.add(runs[:2])
    live, naps = [True], [0]
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1, "machine": SV.machine_name(), "by": by} if live[0] and Path(folder) == runs[0] else None)
    w = worker({}, busy=lambda: naps[0] % 2 == 0)                          # whether it sees that run or not

    def sleep(_s):
        naps[0] += 1
        if naps[0] == 4:
            assert w.seen == []
            live[0] = False
            if how == "for the computer":
                P.set_computer(None, True, "now")
            end(runs[0], how if how in ("done", "stopped") else "paused")
        if naps[0] == 12:
            assert (Q._hold(Q.load(), Q.load_state()) == "r1 was paused by itself. Resume continues it") is holds
            assert how == "done" or w.seen == []
            P.set_computer(None, False)
            Q.resume()

    w.busy, w.sleep = (lambda: live[0] and naps[0] % 2 == 0), sleep
    w.work()
    assert w.seen == ([] if how == "done" else [("r1", True)]) + [("r2", False)] and states() == ["done", "done"]


def test_the_md_queue_does_not_wait_for_another_computer(runs, monkeypatch):  # noqa: F811
    """A run folder is one computer's: a run of the list that goes on elsewhere counts as failed here, and the next one starts."""
    Q.add(runs[:2])
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1, "machine": "bench-mac", "by": "hand"} if Path(folder) == runs[0] else None)
    w = worker({"r1": ["nothing"]})
    w.work()
    assert states() == ["failed", "done"] and "is running already" not in (Q.queue_dir() / Q.LOG_FILE).read_text()


def test_an_md_run_typed_in_a_terminal_counts_as_busy(monkeypatch):
    import psutil

    cmd = []
    monkeypatch.setattr(psutil, "process_iter", lambda attrs=None: [type("Pr", (), {"info": {"pid": -1, "cmdline": cmd}})()])
    for words, busy in (("python -m quantabench md run r1", True), ("/usr/bin/python3 /opt/bin/quantabench-cli md resume r1", True),
                        ("C:\\Scripts\\quantabench-cli.exe md run r1", True), ("quantabench-cli md status r1", False), ("quantabench-cli worker", False)):
        cmd[:] = words.split(" ")
        assert C.gpu_busy() is busy, words


def test_nothing_promises_a_stop_that_nobody_asks_for(runs, monkeypatch, capsys):  # noqa: F811
    """The queue's process has ended and its run goes on: a "now" reaches it when the queue is started again, and not before."""
    Q.add(runs[:2])
    e = Q.load().runs[0]
    _going_on(e, monkeypatch)
    part = lambda: P.overview([None], [])["computers"][0]["parts"][0]  # noqa: E731
    assert cli.main(["machines", "pause"]) == 0
    out = capsys.readouterr().out
    assert "r1 is running until it is done" in out and "the same command with --now" not in out
    assert cli.main(["machines", "pause", "--now"]) == 0
    assert "the queue is not at work, so it does not stop it: quantabench-cli md pause" in part()["text"]
    assert "goes on, because the queue is not at work and does not stop it" in Q.headline(Q.overview())
    SV.request_pause(e.path)
    assert part()["text"].startswith("r1 is running, and stops at its next checkpoint")
    assert "the run stops at its next checkpoint" in Q.headline(Q.overview())
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1, "machine": SV.machine_name(), "by": "hand"} if Path(folder) == e.path else None)
    assert not Q.is_running(e, Q.load_state()) and Q.overview()["rows"][0]["state"] == "waiting"      # somebody has taken it up


def test_the_lock_says_who_started_the_run(runs, monkeypatch):  # noqa: F811
    folder = runs[0]
    assert SV.run_by(folder) == ""
    with SV.held_lock(folder):
        assert SV.run_by(folder) == "hand"
    seen = []
    monkeypatch.setattr(SV.subprocess, "Popen", lambda cmd, **kw: seen.append(kw["env"][SV.STARTED_BY_ENV]))
    SV.start_detached(folder, by="window")
    SV.start_detached(folder)                                             # `md run --detach`
    assert seen == ["window", "hand"]
    monkeypatch.setenv(SV.DETACHED_ENV, "1")                              # a queue's process from before the update starts the new code
    with SV.held_lock(folder):
        assert SV.run_by(folder) == "?"
    monkeypatch.setenv(SV.STARTED_BY_ENV, "queue")
    with SV.held_lock(folder):
        assert SV.run_by(folder) == "queue"
        monkeypatch.setattr(SV, "machine_name", lambda: "bench-mac")
        monkeypatch.setattr(SV, "lock_holder", lambda f: {"pid": 1, "machine": "bench-pc", "by": "queue"})
        assert SV.run_by(folder) == "elsewhere"


def test_the_headline_names_the_run_only_with_its_own_end(runs, monkeypatch):  # noqa: F811
    Q.add(runs[:2])
    _going_on(Q.load().runs[0], monkeypatch)
    real = SV.read_status
    monkeypatch.setattr(SV, "read_status", lambda f: {**real(f), **({"alive": True, "progress": {"eta_s": 3600.0}} if Path(f) == runs[0] else {})})
    d = Q.load_state()
    d["speeds"] = [Q._work(runs[1])[0] / 10.0]                            # the second one takes ten hours
    (Q.queue_dir() / Q.STATE_FILE).write_text(json.dumps(d))
    Q.pause()
    assert "r1 is done about" in Q.headline(Q.overview())                 # nobody knows when the second one starts
    Q.plan(resume_at=time.time() + 2 * 3600.0)
    ov = Q.overview()
    assert ov["end_at"] > time.time() + 11 * 3600.0 and "all done about" in Q.headline(ov)


def test_md_runs_that_belong_to_nobody_are_named(runs, monkeypatch, capsys):  # noqa: F811
    """A run of a window that is closed, and one typed in a terminal, go on under the pause: ``machines paused`` says so, with the command."""
    from quantabench.md import simulate

    lock = {"pid": 1, "machine": SV.machine_name(), "by": "window"}
    monkeypatch.setattr(simulate, "attachable", lambda root, depth=2: [runs[0]])
    monkeypatch.setattr(SV, "lock_holder", lambda folder: lock)
    text = lambda: next((p["text"] for p in P.overview([None], [])["computers"][0]["parts"] if p["part"] == "MD run r1"), "")  # noqa: E731
    assert text() == "is running"
    P.set_computer(None, True)
    assert text().startswith("is running until it is done (") and "quantabench-cli md pause" in text()
    assert cli.main(["machines", "pause", "--now"]) == 0
    assert "MD run r1: is running; the window stops it if one is open here, else: quantabench-cli md pause" in capsys.readouterr().out
    assert cli.main(["machines", "pause"]) == 0 and "the same command with --now" in capsys.readouterr().out
    lock["by"] = "hand"
    assert "does not hold a run that was started in a terminal: quantabench-cli md pause" in text()
    assert cli.main(["machines", "pause"]) == 0 and "the same command with --now" not in capsys.readouterr().out      # it would not stop
    lock["by"] = "?"
    assert "was started before this pause was known" in text()
    SV.request_pause(runs[0])
    assert text() == "is running, and stops at its next checkpoint"
    lock["by"] = "queue"                                                  # the MD queue's own line tells of that one
    assert text() == ""
    monkeypatch.setattr(simulate, "attachable", lambda root, depth=2: [])
    lock["by"] = "hand"
    assert text() == ""                                                   # in a folder that nobody looks in
    Q.add(runs[:1])                                                       # resumed by hand while the queue waits, wherever it is
    assert text() == "is running, and stops at its next checkpoint"
    monkeypatch.setattr(simulate, "attachable", lambda root, depth=2: [runs[0]])
    assert [p["part"] for p in P.overview([None], [])["computers"][0]["parts"]].count("MD run r1") == 1


def test_a_run_paused_by_itself_stays_so_after_the_computers_pause(runs, monkeypatch):  # noqa: F811
    """`md pause` and then `machines pause --now` before the run has reached its pause point: the first outlasts the second."""
    Q.add(runs[:1])
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1})

    class Run:
        polls = 0

        def __init__(self, e):
            self.e = e

        def poll(self):
            self.polls += 1
            if self.polls == 1:
                SV.request_pause(self.e.path, now=True)
                P.set_computer(None, True, "now")
            if self.polls < 6:
                return None
            assert SV.read_stop(self.e.path) == "now"                    # what was asked first is not weakened
            end(self.e.path, "paused")
            P.set_computer(None, False)
            return 0

    w = Q.Worker(launch=lambda e, resuming: Run(e), busy=lambda: False, analysis=lambda f: "", echo=None, sleep=lambda s: None)
    w.do(Q.load().runs[0], Q.load())
    assert states() == ["paused"] and "was paused by itself" in Q.overview()["hold"]


def test_the_queue_says_what_it_has_read_while_a_run_stops(runs, monkeypatch):  # noqa: F811
    Q.add(runs[:1])
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1})
    P.set_computer(None, True, "now")

    class Run:
        polls = 0

        def poll(self):
            self.polls += 1
            if self.polls == 4:
                P.set_every(True)
            if self.polls == 6:
                assert P.confirmed(Q.load_state(), P.state())
            return None if self.polls < 7 else end(runs[0], "paused") or 0

    w = Q.Worker(launch=lambda e, resuming: Run(), busy=lambda: False, analysis=lambda f: "", echo=None, sleep=lambda s: None)
    w.do(Q.load().runs[0], Q.load())
    assert states() == ["paused"] and Q.overview()["hold"] == ""


def test_the_queues_own_times_stop_a_run_under_a_drain(runs, monkeypatch):  # noqa: F811
    Q.add(runs[:2])
    _going_on(Q.load().runs[0], monkeypatch)
    real = SV.read_status
    monkeypatch.setattr(SV, "read_status", lambda f: {**real(f), "alive": True, "progress": {"eta_s": 5 * 3600.0}})
    monkeypatch.setattr(Q, "worker_alive", lambda machine=None, state=None: True)
    P.set_computer(None, True)
    text = Q.headline(Q.overview())
    assert "the run finishes, and no other starts" in text and "r1 is done about" in text
    Q.plan(pause_at=time.time() + 3600.0)
    ov = Q.overview()
    assert "no other run starts" in Q.headline(ov) and "it pauses at" in Q.headline(ov) and "done about" not in Q.headline(ov)
    Q.plan(finish_first=True)
    assert "the run finishes, and no other starts" in Q.headline(Q.overview())
    Q.plan(finish_first=False)
    q = Q.load()
    q.pause_at = time.time() - 60.0                                       # that time has come
    Q.save(q)
    text = Q.headline(Q.overview())
    assert "the run stops at its next checkpoint" in text and "done about" not in text


def test_resuming_the_queue_of_a_paused_computer_says_that_its_process_is_off(runs):  # noqa: F811
    P.set_every(True)
    out = " ".join(Q.resume("bench-mac"))
    assert "it waits: every computer is paused" in out and "The queue of bench-mac is not at work: start it there" in out


def test_an_older_md_queue_is_named(runs, monkeypatch):  # noqa: F811
    """A queue that was started before the update writes no word about this pause: the command says how to stop it."""
    Q.add(runs[:1])
    monkeypatch.setattr(Q, "worker_alive", lambda machine=None, state=None: True)
    P.set_every(True)
    part = P.overview([None], [])["computers"][0]["parts"][0]
    assert part["old"] and "quantabench-cli md queue pause" in part["text"]
    assert any("does not follow it" in n for n in P.notes_of(P.overview([None], [])))


# ------------------------------------------------------------------------------------------------ campaigns
def test_a_campaigns_agent_waits_and_goes_on(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path / "camp")
    fake, naps = Fake({}), []
    P.set_computer("lab-pc", True)

    def sleep(_s):
        naps.append(json.loads((folder / "log" / "lab-pc.agent.json").read_text())[P.SEEN]["paused"])
        if len(naps) == 2:
            assert fake.built == []
            P.set_computer("lab-pc", False)

    a = C.Agent(folder, "lab-pc", builder=fake.build, runner=fake.run, busy=lambda: False, sleep=sleep, claim_wait_s=0, echo=None)
    assert a.work() == 0 and len(fake.ran) == 4 and naps[:2] == [True, True]
    log = (folder / "log" / "lab-pc.log").read_text(encoding="utf-8")
    assert "no new run until it goes on" in log and "the computer goes on" in log
    assert not list(folder.glob("STOP*"))                                 # its own switch, the stop file, is not used


def test_a_campaign_under_the_pause_is_shown_so(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path / "camp")
    agent(folder, "lab-pc", Fake({}), once=True).work()
    spec = C.Spec.load(folder)
    P.set_every(True)
    views = {v.machine: v for v in C.machine_views(folder, spec, C.observe(folder))}
    assert views["lab-pc"].state == "paused" and "every computer is paused" in views["lab-pc"].detail and "not running" in views["lab-pc"].detail
    # an agent that runs the campaign's own frozen code from before this pause: it goes on, and that is said
    C.write_json(folder / "log" / "lab-pc.agent.json", {"pid": os.getpid(), "create_time": None})
    v = next(v for v in C.machine_views(folder, spec, C.observe(folder)) if v.machine == "lab-pc")
    assert v.state != "paused" and "older code, which does not know that pause" in v.detail
    part = P.overview(["lab-pc"], [folder])["computers"][0]["parts"][0]
    assert part["old"] and "quantabench-cli campaign pause" in part["text"] and "--machine lab-pc" in part["text"]


def test_an_agent_under_another_name_is_shown_with_its_computer(tmp_path, monkeypatch):
    """``campaign work --machine lab-pc`` on this computer, whose name is another one."""
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path / "camp")
    a = agent(folder, "lab-pc", Fake({}))
    assert a.lock() == ""
    P.set_computer(None, True)
    a.computer()
    v = next(v for v in C.machine_views(folder, C.Spec.load(folder), C.observe(folder)) if v.machine == "lab-pc")
    assert v.state == "paused" and v.this_computer and "it goes on with the computer" in v.detail
    row = P.overview(None, [folder])["computers"][0]
    assert row["here"] and [(p["part"], p["confirmed"]) for p in row["parts"]] == [("campaign " + C.Spec.load(folder).name + ", as lab-pc", True)]
    assert "lab-pc" not in P.computers([folder])
    a.unlock()


def _run_of(folder, name, state="paused", age_h=0.0):
    d = folder / "runs" / name
    d.mkdir(parents=True)
    (d / "fake.json").write_text(json.dumps({"state": state}))
    C.write_json(d / C.RUN_NOTE, {"starts": 1})
    for p in (*d.iterdir(), d):
        os.utime(p, (time.time() - age_h * 3600.0,) * 2)
    return d


def _inspect_with_age(folder, now=None):
    return {**fake_inspect(folder), "changed": C._changed(folder)}


@pytest.mark.parametrize("state", ["paused", "needs-rerun"])
def test_a_long_pause_makes_no_run_look_abandoned(tmp_path, monkeypatch, state):
    """After 48 h without a change a run counts as abandoned and its slot opens. When every computer was paused for that long, its owner and
    another computer would both work on it; so the resting agent says that its runs are still its own."""
    monkeypatch.setattr(C, "inspect_folder", _inspect_with_age)
    folder = make_campaign(tmp_path / "camp")
    _run_of(folder, "pfa_1x_r1__mac", state, age_h=47.0)
    spec, naps = C.Spec.load(folder), []
    P.set_every(True)

    def sleep(_s):
        naps.append(1)
        (folder / "STOP").write_text("enough")

    C.Agent(folder, "mac", builder=None, runner=None, busy=lambda: False, sleep=sleep, claim_wait_s=0, echo=None).work()
    assert naps
    later = time.time() + 5 * 3600.0                                      # 52 h after the last change of the run itself
    p = next(p for p in C.plan(spec, C.observe(folder), C.read_claims(folder), later) if p.slot == "pfa_1x_r1")
    assert p.state == "active" and p.machine == "mac"


def test_an_agent_that_was_paused_for_days_starts_no_second_attempt_of_its_own(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", _inspect_with_age)
    folder = make_campaign(tmp_path / "camp")
    _run_of(folder, "pfa_1x_r1__mac", "needs-rerun", age_h=60.0)
    _run_of(folder, "pfa_1x_r2__mac", "paused", age_h=60.0)
    _run_of(folder, "pfa_1x_r2_t2__lab-pc", "running")                      # this one was taken over meanwhile
    a = agent(folder, "mac", Fake({}))
    a._keep_mine()
    plans = {p.slot: p for p in C.plan(C.Spec.load(folder), C.observe(folder), [])}
    assert (plans["pfa_1x_r1"].state, plans["pfa_1x_r1"].machine) == ("active", "mac")
    assert plans["pfa_1x_r2"].machine == "lab-pc" and "abandoned: pfa_1x_r2__mac" in plans["pfa_1x_r2"].note


@pytest.mark.parametrize("mode", ["drain", "now"])
def test_a_restarted_agent_asks_the_run_that_went_on(tmp_path, monkeypatch, mode):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    monkeypatch.setattr(SV, "lock_holder", lambda folder: {"pid": 1})
    folder, naps = make_campaign(tmp_path / "camp"), []
    d = _run_of(folder, "pfa_1x_r1__lab-pc", "running")
    P.set_computer("lab-pc", True, mode)

    def sleep(_s):
        naps.append(SV.read_stop(d))
        if len(naps) == 3:
            (folder / "STOP").write_text("enough")

    C.Agent(folder, "lab-pc", builder=None, runner=None, busy=lambda: False, sleep=sleep, claim_wait_s=0, echo=None).work()
    assert naps == ["pause" if mode == "now" else None] * 3
    assert json.loads((d / C.RUN_NOTE).read_text())["starts"] == (0 if mode == "now" else 1)


def test_an_agent_leaves_a_run_typed_in_a_terminal_alone(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    lock = {"pid": 1, "machine": SV.machine_name(), "by": "hand"}
    monkeypatch.setattr(SV, "lock_holder", lambda folder: lock)
    folder = make_campaign(tmp_path / "camp")
    d = _run_of(folder, "pfa_1x_r1__lab-pc", "running")
    P.set_computer("lab-pc", True, "now")
    a, asked = agent(folder, "lab-pc", Fake({})), set()
    a._stop_earlier(a.computer(), asked)
    assert SV.read_stop(d) is None and asked == set() and json.loads((d / C.RUN_NOTE).read_text())["starts"] == 1
    assert a.lock() == ""                                                 # and the dock and `machines paused` do not promise that it stops
    v = next(v for v in C.machine_views(folder, C.Spec.load(folder), C.observe(folder)) if v.machine == "lab-pc")
    assert "started in a terminal, and goes on" in v.detail
    part = P.overview(None, [folder])["computers"][0]["parts"][-1]
    assert "started in a terminal: quantabench-cli md pause" in part["text"]
    assert "has not confirmed it" not in part["text"] and part["held"] is False
    P.set_computer("lab-pc", False)
    P.set_computer("lab-pc", True, "now")
    part = P.overview(None, [folder])["computers"][0]["parts"][-1]        # and before the agent has read the pause
    assert "has not confirmed it" in part["text"] and "started in a terminal: quantabench-cli md pause" in part["text"]
    lock["machine"] = "bench-mac"                                         # seen from another computer
    assert [r.name for r in C.by_hand(C.observe(folder))] == ["pfa_1x_r1__lab-pc"]
    lock["machine"] = SV.machine_name()
    a.unlock()
    part = P.overview(None, [folder])["computers"][0]["parts"][-1]        # its agent has ended
    assert "pfa_1x_r1__lab-pc under way; its agent is not running; this pause does not hold a run" in part["text"] and part["held"] is False
    lock["by"] = "campaign"
    part = P.overview(None, [folder])["computers"][0]["parts"][-1]
    assert "its agent is not running and does not stop it: quantabench-cli md pause" in part["text"]
    v = next(v for v in C.machine_views(folder, C.Spec.load(folder), C.observe(folder)) if v.machine == "lab-pc")
    assert "goes on, because its agent is not running" in v.detail
    a._stop_earlier(a.computer(), asked)
    assert SV.read_stop(d) == "pause" and asked == {"pfa_1x_r1__lab-pc"} and a.env[SV.STARTED_BY_ENV] == "campaign"


def test_an_agent_that_rests_for_days_is_known_to_live(tmp_path, monkeypatch):
    """It logs nothing while it waits, so another computer reads the hourly ``beat`` in its record."""
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder, clock = make_campaign(tmp_path / "camp"), [time.time()]
    a = C.Agent(folder, "lab-pc", builder=None, runner=None, busy=lambda: False, sleep=lambda s: None, claim_wait_s=0, echo=None, clock=lambda: clock[0])
    assert a.lock() == ""
    P.set_every(True)
    a.computer()
    path = folder / "log" / "lab-pc.agent.json"
    first = json.loads(path.read_text())
    C.write_json(path, {**first, "beat": "2026-01-01T00:00:00Z"})
    a.computer()
    assert json.loads(path.read_text())["beat"] == "2026-01-01T00:00:00Z"       # not at every look
    clock[0] += 1.5 * C.AGENT_BEAT_S
    a.computer()
    rec = {**json.loads(path.read_text()), "alive": None}                       # as another computer sees it
    (folder / "log" / "lab-pc.log").write_text("agent started\n")
    os.utime(folder / "log" / "lab-pc.log", (time.time() - 5 * 86400,) * 2)
    assert rec["beat"] > "2026-06" and C.agent_works(folder, "lab-pc", rec, False)
    rec["beat"] = "2026-01-01T00:00:00Z"
    assert not C.agent_works(folder, "lab-pc", rec, False) and "last heard from" in C.agent_silent(folder, "lab-pc", rec)
    assert C.agent_silent(folder, "lab-pc", {**rec, "pid": None}) == "its agent is not running"
    a.unlock()


def test_resume_starts_this_computers_agent_with_another_name(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder, begun = make_campaign(tmp_path / "camp"), []
    monkeypatch.setattr(C, "start_agent", lambda f, m: begun.append(m) or type("P", (), {"pid": 1})())
    assert "lab-pc is another computer" in " ".join(C.resume_machine(folder, "lab-pc")) and begun == []
    a = agent(folder, "lab-pc", Fake({}))                                   # `campaign work --machine lab-pc` ran here once
    assert a.lock() == ""
    a.unlock()
    P.set_computer(None, True)
    text = " ".join(C.resume_machine(folder, "lab-pc"))
    assert begun == ["lab-pc"] and "agent started" in text and "(quantabench-cli machines resume)" in text


def test_work_once_waits_for_the_computer_to_finish_its_job(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder, fake, naps = make_campaign(tmp_path / "camp"), Fake({}), []

    def sleep(_s):
        naps.append(len(fake.built))
        P.set_computer("lab-pc", len(naps) == 1)                            # paused in the first wait: the one after the claim

    a = C.Agent(folder, "lab-pc", once=True, builder=fake.build, runner=fake.run, busy=lambda: False, sleep=sleep, claim_wait_s=0, echo=None)
    assert a.work() == 0 and fake.ran == ["pfa_1x_r1__lab-pc"] and naps[1] == 0


def test_resume_starts_no_agent_whose_code_ignores_the_pause(tmp_path, monkeypatch):
    folder, begun = make_campaign(tmp_path / "camp"), []
    monkeypatch.setattr(SV, "machine_name", lambda: "lab-pc")
    monkeypatch.setattr(C, "start_agent", lambda f, m: begun.append(m) or type("P", (), {"pid": 1})())
    code = folder / "code" / "quantabench"
    (code / "dist").mkdir(parents=True)
    (code / "__init__.py").write_text("")
    P.set_every(True)
    text = " ".join(C.resume_machine(folder, "lab-pc"))
    assert begun == [] and "older code" in text and "starts no run yet" not in text and "machines resume --all" in text
    (code / "dist" / "pause.py").write_text("")
    text = " ".join(C.resume_machine(folder, "lab-pc"))
    assert begun == ["lab-pc"] and "it starts no run yet" in text
    P.set_every(False)
    (code / "dist" / "pause.py").unlink()
    C.resume_machine(folder, "lab-pc")
    assert begun == ["lab-pc", "lab-pc"]


def test_a_campaign_run_is_asked_to_stop_with_now(tmp_path, monkeypatch):
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: asked.append(folder.name) or "")
    folder = make_campaign(tmp_path / "camp")
    a = agent(folder, "lab-pc", Fake({}))
    P.set_computer("lab-pc", True)
    a._stop_for_pause(folder / "runs" / "r1")
    assert asked == []                                                    # drain: it finishes
    P.set_computer("lab-pc", True, "now")
    a._stop_for_pause(folder / "runs" / "r1")
    a._stop_for_pause(folder / "runs" / "r1")
    assert asked == ["r1"]                                                # once


def test_both_at_once(runs, tmp_path, monkeypatch):  # noqa: F811
    """The worker, the queue and an agent on one computer all hold under one file, and all go on when it says so."""
    P.set_computer(None, True)
    m = worker_mod.JobManager(tmp_path / "wruns", P.key(), state_dir=tmp_path / "state", awake=False, watch=False)
    m.check_computer_pause()
    Q.add(runs[:1])
    a = agent(make_campaign(tmp_path / "camp"), "lab-pc", Fake({}))
    assert m.at_rest and Q.computer_pause()["paused"] and a.computer()["paused"]
    P.set_computer(None, False)
    m.check_computer_pause()
    assert not m.at_rest and not Q.computer_pause()["paused"] and not a.computer()["paused"]


def test_threads_that_write_and_read_at_once():
    """Many readers see one of the two states, never an error or a half file."""
    P.set_every(False)
    bad, stop = [], threading.Event()

    def read():
        while not stop.is_set():
            st = P.state()
            if st["every"] and st["every"].get("broken"):
                bad.append(st)

    ts = [threading.Thread(target=read) for _ in range(3)]
    for t in ts:
        t.start()
    for k in range(60):
        P.set_every(bool(k % 2))
    stop.set()
    for t in ts:
        t.join(10)
    assert not bad and P.state()["paused"] and not list(Path(P.root()).glob("*.tmp"))
