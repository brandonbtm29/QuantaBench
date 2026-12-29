"""PAUSE-1: the pause of one computer with all its work, and of every computer (``dist.pause``): its files, and what the worker, the MD
queue, a campaign, a grid and a batch do while it holds. Their own pauses stay as they are under it."""

from __future__ import annotations

import json
import os
import threading
import time
from pathlib import Path

import pytest
from test_campaign import Fake, agent, fake_inspect, make_campaign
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
    P.set_computer("bench-pc-wsl", False)                                # it goes on only with its Windows computer
    assert not P.state("bench-pc-wsl")["paused"] and not P.state("bench-pc")["paused"]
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
    assert cli.main(["machines", "paused"]) == 0 and capsys.readouterr().out.startswith("Every computer is paused: every computer is paused since")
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
    assert control.pause_gate() == {"mode": "run"}
    P.set_computer(None, True)
    assert control.pause_gate() == {"mode": "hold", "interrupt": False}
    P.set_every(True, "now")
    assert control.pause_gate() == {"mode": "hold", "interrupt": True}
    P.set_every(False)
    P.set_computer(None, False)
    control.write_pause(None, True, by="me")                                    # its own pause alone
    assert control.pause_gate() == {"mode": "hold", "interrupt": False}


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


def test_a_batch_waits_for_the_computers_when_all_are_paused():
    from types import SimpleNamespace

    from quantabench import __version__

    def ref(**queue):
        return SimpleNamespace(name="x", reachable=True, info={"quantabench_version": __version__, "queue": queue}, error="")

    refs = {"w1": ref(paused=True, own_paused=False), "w2": ref(paused=True, own_paused=True)}
    assert batch.ready_machines("auto", discover=lambda *a, **k: refs)[0] == ["local"]
    P.set_every(True)
    machines, note = batch.ready_machines("auto", discover=lambda *a, **k: refs)
    assert machines == ["w1", "local"] and "w2 not used: paused" in note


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
    P.set_computer("nova", True)

    def sleep(_s):
        naps.append(json.loads((folder / "log" / "nova.agent.json").read_text())[P.SEEN]["paused"])
        if len(naps) == 2:
            assert fake.built == []
            P.set_computer("nova", False)

    a = C.Agent(folder, "nova", builder=fake.build, runner=fake.run, busy=lambda: False, sleep=sleep, claim_wait_s=0, echo=None)
    assert a.work() == 0 and len(fake.ran) == 4 and naps[:2] == [True, True]
    log = (folder / "log" / "nova.log").read_text(encoding="utf-8")
    assert "no new run until it goes on" in log and "the computer goes on" in log
    assert not list(folder.glob("STOP*"))                                 # its own switch, the stop file, is not used


def test_a_campaign_under_the_pause_is_shown_so(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path / "camp")
    agent(folder, "nova", Fake({}), once=True).work()
    spec = C.Spec.load(folder)
    P.set_every(True)
    views = {v.machine: v for v in C.machine_views(folder, spec, C.observe(folder))}
    assert views["nova"].state == "paused" and "every computer is paused" in views["nova"].detail and "not running" in views["nova"].detail
    # an agent that runs the campaign's own frozen code from before this pause: it goes on, and that is said
    C.write_json(folder / "log" / "nova.agent.json", {"pid": os.getpid(), "create_time": None})
    v = next(v for v in C.machine_views(folder, spec, C.observe(folder)) if v.machine == "nova")
    assert v.state != "paused" and "older code, which does not know that pause" in v.detail
    part = P.overview(["nova"], [folder])["computers"][0]["parts"][0]
    assert part["old"] and "quantabench-cli campaign pause" in part["text"] and "--machine nova" in part["text"]


def test_a_campaign_run_is_asked_to_stop_with_now(tmp_path, monkeypatch):
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: asked.append(folder.name) or "")
    folder = make_campaign(tmp_path / "camp")
    a = agent(folder, "nova", Fake({}))
    P.set_computer("nova", True)
    a._stop_for_pause(folder / "runs" / "r1")
    assert asked == []                                                    # drain: it finishes
    P.set_computer("nova", True, "now")
    a._stop_for_pause(folder / "runs" / "r1")
    a._stop_for_pause(folder / "runs" / "r1")
    assert asked == ["r1"]                                                # once


def test_both_at_once(runs, tmp_path, monkeypatch):  # noqa: F811
    """The worker, the queue and an agent on one computer all hold under one file, and all go on when it says so."""
    P.set_computer(None, True)
    m = worker_mod.JobManager(tmp_path / "wruns", P.key(), state_dir=tmp_path / "state", awake=False, watch=False)
    m.check_computer_pause()
    Q.add(runs[:1])
    a = agent(make_campaign(tmp_path / "camp"), "nova", Fake({}))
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
