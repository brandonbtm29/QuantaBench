"""RUN-QUEUE-1: the run queue: its two files, the changes the window and the command make, and the process that works it off."""

import json
import os
import time

import pytest

from quantabench import cli
from quantabench.md import liquid as L
from quantabench.md import run_queue as Q
from quantabench.md import sim
from quantabench.md import supervisor as SV


@pytest.fixture(autouse=True)
def settings_dir(tmp_path, monkeypatch):
    monkeypatch.setenv("QUANTABENCH_SETTINGS_DIR", str(tmp_path / "settings"))
    return tmp_path / "settings"


@pytest.fixture(scope="module")
def pentane():
    from quantabench.md import forcefield as F

    return F.type_molecule("CCCCC", "pentane", "oplsaa")


@pytest.fixture
def runs(pentane, tmp_path):
    """Three written bulk folders."""
    out = []
    for i in range(3):
        f = tmp_path / "runs" / f"r{i + 1}"
        L.write_liquid_slab(pentane, f, L.LiquidSlabConfig(packing="lattice", engine="openmm", seed=i + 1, n_molecules=48), density_estimate=0.62,
                            force=True)
        out.append(f)
    return out


def end(folder, status="done", error="", ns_day=100.0):
    """What ``md run`` leaves behind: every part with a segment, or one failed or paused segment."""
    run = SV.load_run(folder)
    parts = run.protocol.parts if status == "done" else run.protocol.parts[:1]
    for p in parts:
        seg = sim.Segment(n=len(run.segments) + 1, part=p.name, status=status, error=error, ns_per_day=ns_day)
        if status == "paused":
            seg.end = {"kind": "pause", "step": 10}
        run.segments.append(seg)
    run.state = {"done": "done", "paused": "paused", "failed": "failed", "stopped": "stopped"}[status]
    run.save(folder)


class Proc:
    def __init__(self, rc=0):
        self.rc = rc

    def poll(self):
        return self.rc


def worker(outcomes, seen=None, **kw):
    """A Worker whose runs end at once: ``outcomes`` maps a folder's name to a list of what each start does."""
    now = [1000.0]
    seen = [] if seen is None else seen

    def launch(e, resuming):
        seen.append((e.name, resuming))
        what = outcomes.get(e.name, ["done"])
        what = what.pop(0) if len(what) > 1 else what[0]
        now[0] += 3600.0
        if callable(what):
            what = what(e)
        if what == "nothing":
            return Proc(1)
        end(e.path, *what) if isinstance(what, tuple) else end(e.path, what)
        return Proc(0 if what == "done" else 1)

    kw = {"busy": lambda: False, "analysis": lambda f: f"σ of {f.name}", "echo": None, **kw}
    w = Q.Worker(launch=launch, clock=lambda: now[0], sleep=lambda s: now.__setitem__(0, now[0] + s), **kw)
    w.seen = seen
    return w


def states():
    q, st = Q.load(), Q.load_state()
    return [Q.entry_state(e, st)["state"] for e in q.runs]


# ------------------------------------------------------------------------------------------------ the list
def test_add_move_remove(runs):
    Q.add(runs[:2])
    Q.add([runs[2]], first=True)
    assert [e.name for e in Q.load().runs] == ["r3", "r1", "r2"]
    with pytest.raises(Q.QueueError, match="already"):
        Q.add([runs[0]])
    with pytest.raises(Q.QueueError, match="no run folder"):
        Q.add([runs[0].parent])
    assert Q.move("r3", 9) == 3 and Q.move("3", 2) == 2                    # by name, by number
    assert [e.name for e in Q.load().runs] == ["r1", "r3", "r2"]
    e = Q.load().runs[0]
    assert Q.remove([e.id])[0].name == "r1" and [x.name for x in Q.load().runs] == ["r3", "r2"]
    with pytest.raises(Q.QueueError, match="no run r1"):
        Q.remove(["r1"])
    assert (runs[0] / "run.json").is_file()                                # the folder stays


def test_paths_under_the_home_folder_are_kept_for_every_computer(runs, tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    Q.add([runs[0]])
    raw = json.loads((Q.queue_dir() / Q.QUEUE_FILE).read_text())
    assert raw["runs"][0]["folder"] == "~/runs/r1" and Q.load().runs[0].path == runs[0]


def test_a_frozen_copy_beside_the_runs_is_used(runs):
    code = runs[0].parent / "code" / "quantabench"
    code.mkdir(parents=True)
    (code / "__init__.py").write_text("")
    a, = Q.add([runs[0]])
    b, = Q.add([runs[1]], code="")
    assert a.code and not b.code
    assert Q._child_env(a)["PYTHONPATH"] == str(code.parent) and "PYTHONPATH" not in {k for k in Q._child_env(b) if k not in os.environ}


# ------------------------------------------------------------------------------------------------ working it off
def test_the_runs_go_one_after_another_and_are_analysed(runs):
    Q.add(runs)
    w = worker({})
    w.work()
    assert w.seen == [("r1", False), ("r2", False), ("r3", False)] and states() == ["done"] * 3
    ov = Q.overview()
    assert [r["result"] for r in ov["rows"]] == ["σ of r1", "σ of r2", "σ of r3"]
    assert ov["what"] == "finished" and Q.headline(ov) == "All runs are done." and not ov["alive"]
    assert "r2: md run" in "\n".join(Q.log_tail()) and Q.clear_finished() == 3 and Q.overview()["what"] == "empty"


def test_a_failed_run_does_not_stop_the_queue_unless_asked(runs):
    Q.add(runs)
    w = worker({"r1": [("failed", "blow-up guard: T = 900 K")], "r2": [("failed", "the disk is full")]})
    w.work()
    assert states() == ["failed", "failed", "done"] and [n for n, _ in w.seen] == ["r1", "r2", "r3"]
    rows = Q.overview()["rows"]
    assert "blow-up" in rows[0]["error"] and rows[1]["error"] == "the disk is full"
    with pytest.raises(Q.QueueError, match="blew up"):
        Q.retry("r1")
    Q.retry("r2")
    assert states() == ["failed", "waiting", "done"]


def test_hold_after_a_failure_until_resume(runs):
    Q.add(runs[:2])
    Q.set_on_failure("stop")
    looks = []

    def sleep_then_resume(s):
        looks.append(Q.overview()["what"])
        if len(looks) == 6:
            assert "r1 failed" in Q.overview()["hold"] and states() == ["failed", "waiting"]
            Q.resume(start_here=False)

    w = worker({"r1": [("failed", "x")]})
    w.sleep = sleep_then_resume
    w.work()
    assert states() == ["failed", "done"] and "paused" in looks


def test_a_run_that_was_cut_off_is_resumed_and_given_up_in_the_end(runs):
    Q.add(runs[:2])
    w = worker({"r1": ["stopped", "stopped", "done"], "r2": ["stopped"]})
    w.work()
    assert w.seen[:3] == [("r1", False), ("r1", True), ("r1", True)]
    assert states() == ["done", "failed"] and len(w.seen) == 3 + Q.MAX_STARTS
    assert "6 times without finishing" in Q.overview()["rows"][1]["error"]


def test_a_run_that_never_starts_says_why(runs):
    Q.add(runs[:1])
    (runs[0] / sim.SUPERVISOR_LOG).write_text("md run: no OpenMM here\n")
    worker({"r1": ["nothing"]}).work()
    assert Q.overview()["rows"][0]["error"] == "md run: no OpenMM here"


def test_a_paused_run_that_cannot_go_on_has_failed_and_was_not_paused_by_somebody(runs):
    """FIX-16: the check for OpenMM failed, and the queue held for 7 h because the run "was paused by itself"."""
    end(runs[0], "paused")
    Q.add(runs[:2])
    (runs[0] / sim.SUPERVISOR_LOG).write_text("OpenMM: OpenMM probe failed: no module\n")
    w = worker({"r1": ["nothing"]})
    w.work()
    assert w.seen == [("r1", True), ("r2", False)] and states() == ["failed", "done"]
    assert Q.overview()["rows"][0]["error"] == "OpenMM: OpenMM probe failed: no module" and not Q.overview()["hold"]
    Q.retry("r1")
    worker({}).work()
    assert states() == ["done", "done"]


def test_a_run_paused_by_itself_holds_the_queue(runs):
    Q.add(runs[:2])
    n = [0]

    def sleep(s):
        n[0] += 1
        if n[0] == 8:
            ov = Q.overview()
            assert ov["what"] == "paused" and "r1 was paused by itself" in ov["hold"] and states() == ["paused", "waiting"]
            Q.resume(start_here=False)

    w = worker({"r1": ["paused", "done"]})
    w.sleep = sleep
    w.work()
    assert w.seen == [("r1", False), ("r1", True), ("r2", False)] and states() == ["done", "done"]


def test_pause_and_resume(runs):
    Q.add(runs[:2])
    Q.pause()
    n = [0]

    def sleep(s):
        n[0] += 1
        if n[0] == 5:
            assert states() == ["waiting", "waiting"] and Q.overview()["what"] == "paused" and Q.overview()["alive"]
            assert "at work already" in Q.start()
            Q.resume()                              # the process is there: no second one

    w = worker({})
    w.sleep = sleep
    w.work()
    assert states() == ["done", "done"]


def test_it_waits_for_another_md_run(runs):
    Q.add(runs[:1])
    busy = [True, True, True, False, True, False, False]
    w = worker({}, busy=lambda: busy.pop(0) if busy else False)
    said = []
    w.echo = said.append
    w.work()
    assert not busy and states() == ["done"]    # two free looks in a row
    assert sum("another MD run" in s for s in said) == 1                   # said once


def test_a_done_folder_is_only_analysed_and_a_missing_one_waits(runs, tmp_path):
    end(runs[0])
    Q.add(runs[:2])
    runs[1].rename(tmp_path / "elsewhere")
    w = worker({})
    w.work()
    ov = Q.overview()
    assert w.seen == [] and [r["state"] for r in ov["rows"]] == ["done", "missing"] and ov["rows"][0]["result"] == "σ of r1"


def test_an_analysis_that_fails_is_not_the_runs_fault(runs):
    def broken(folder):
        raise ValueError("no samples")

    Q.add(runs[:2])
    q = Q.load()
    q.runs[1].analyze = False
    Q.save(q)
    worker({}, analysis=broken).work()
    rows = Q.overview()["rows"]
    assert [r["state"] for r in rows] == ["done", "done"]
    assert "no samples" in rows[0]["analysis"] and rows[1]["analysis"] == ""


# ------------------------------------------------------------------------------------------------ what is shown
def test_the_expected_times_come_from_the_finished_runs(runs):
    Q.add(runs)
    w = worker({}, analysis=lambda f: "")
    q = Q.load()
    w.do(q.runs[0], q)                              # one hour, as the fake clock has it
    ov = Q.overview()
    assert ov["what"] == "not started" and ov["end_at"] is None
    a, b = ov["rows"][1], ov["rows"][2]
    assert a["end_at"] - a["start_at"] == pytest.approx(3600.0, rel=1e-6) and b["start_at"] == pytest.approx(a["end_at"])
    Q.clear_finished()
    w._forget(Q.load())                             # its speed is kept
    assert Q.overview()["rows"][0]["end_at"] is not None


def test_a_dead_process_leaves_no_run_running(runs):
    Q.add(runs[:1])
    e = Q.load().runs[0]
    folder = Q.queue_dir()
    sim.write_json_atomic(folder / Q.STATE_FILE, {"worker": {"pid": 2 ** 22 + 1}, "beat": time.time(), "runs": {e.id: {"state": "running"}}})
    ov = Q.overview()
    assert not ov["alive"] and ov["rows"][0]["state"] == "waiting" and ov["what"] == "not started"
    assert Q.remove(["1"])


def test_another_computers_queue(runs):
    e, = Q.add([runs[0]], machine="other-pc")
    assert Q.machines()[1:] == ["other-pc"] and Q.load().runs == []
    assert "not at work" in Q.resume("other-pc")[0]
    sim.write_json_atomic(Q.queue_dir("other-pc") / Q.STATE_FILE, {"worker": {"pid": 1}, "beat": time.time(), "runs": {e.id: {"state": "running"}}})
    assert Q.overview("other-pc")["alive"] and "as soon as" in Q.resume("other-pc")[0]
    sim.write_json_atomic(Q.queue_dir("other-pc") / Q.STATE_FILE, {"worker": {"pid": 1}, "beat": time.time() - 9999, "runs": {}})
    assert not Q.overview("other-pc")["alive"]
    (Q.queue_dir("other-pc") / "queue.sync-conflict-1.json").write_text("{}")
    assert Q.overview("other-pc")["conflicts"]


def test_a_second_process_is_refused(runs):
    Q.add(runs[:1])
    a, b = worker({}), worker({})
    with a._lock(), pytest.raises(Q.QueueError, match="at work already"):
        b.work()


# ------------------------------------------------------------------------------------------------ the command
def test_the_command(runs, capsys):
    assert cli.main(["md", "queue"]) == 0 and "No run in the queue" in capsys.readouterr().out
    assert cli.main(["md", "queue", "add", *map(str, runs), "--no-analysis"]) == 0
    assert cli.main(["md", "queue", "move", "r3", "1"]) == 0 and cli.main(["md", "queue", "remove", "r2"]) == 0
    assert cli.main(["md", "queue", "on-failure", "stop"]) == 0 and cli.main(["md", "queue", "pause"]) == 0
    capsys.readouterr()
    assert cli.main(["md", "queue", "list", "--json"]) == 0
    ov = json.loads(capsys.readouterr().out)
    assert [r["name"] for r in ov["rows"]] == ["r3", "r1"] and ov["on_failure"] == "stop" and ov["paused"]
    assert not any(r["analyze"] for r in ov["rows"])
    assert cli.main(["md", "queue", "list", "--log"]) == 0 and "Paused, 2 runs wait." in capsys.readouterr().out
    assert cli.main(["md", "queue", "remove", "r9"]) == 2 and "no run r9" in capsys.readouterr().err
    assert cli.main(["md", "queue", "clear"]) == 0


def test_a_real_process_works_an_empty_queue(settings_dir):
    assert Q.start() in ("The queue had nothing to do.", "The queue is at work.")     # the second when it is seen before it ends
    t = time.time()
    while Q.worker_alive() and time.time() - t < 60:
        time.sleep(0.1)
    assert not Q.worker_alive() and Q.load_state()["worker"]["ended"]


# ------------------------------------------------------------------------------------------------ by the clock (RUN-QUEUE-2)
def clock(text):
    return time.mktime(time.strptime(text, "%Y-%m-%d %H:%M"))


NIGHT = Q.Hours(22 * 60, 7 * 60)


def test_times_and_hours_as_typed():
    now = clock("2027-01-01 10:00")
    assert Q.parse_time("11:00", now) == clock("2027-01-01 11:00") and Q.parse_time("9:30", now) == clock("2027-01-02 09:30")
    assert Q.parse_time("2027-01-03 08:00", now) == clock("2027-01-03 08:00") and Q.parse_time("+90m", now) == now + 5400
    for bad in ("", "25:00", "noon", "2027-01-03", "2026-12-31 08:00", "+0h"):
        with pytest.raises(Q.QueueError):
            Q.parse_time(bad, now)
    assert [Q.check_hours(x) for x in ("22:00-7:00", "ANY", "machine", "none")] == ["22:00-07:00", "any", "machine", "any"]
    with pytest.raises(Q.QueueError, match="time window"):
        Q.check_hours("at night")


def test_the_queue_rests_outside_its_hours_unless_somebody_pressed_resume():
    q = Q.Queue("here", hours="22:00-07:00")
    b = Q.blocked(q, clock("2027-01-01 10:00"), NIGHT)
    assert (b["paused"], b["by"], b["until"]) == (True, "hours", clock("2027-01-01 22:00")) and "22:00-07:00" in b["why"]
    assert not Q.blocked(q, clock("2027-01-01 23:30"), NIGHT)["paused"] and not Q.blocked(q, clock("2027-01-01 06:59"), NIGHT)["paused"]
    q.set_at = clock("2027-01-01 09:00")                                # Resume in the morning holds until the hours end the next time
    assert not Q.blocked(q, clock("2027-01-01 10:00"), NIGHT)["paused"] and not Q.blocked(q, clock("2027-01-02 06:00"), NIGHT)["paused"]
    assert Q.blocked(q, clock("2027-01-02 07:00"), NIGHT)["by"] == "hours"
    q.paused = True                                                     # Pause by hand is not lifted when the hours begin
    b = Q.blocked(q, clock("2027-01-01 23:00"), NIGHT)
    assert (b["by"], b["until"]) == ("user", None)


def test_a_pause_and_a_resume_at_a_time_happen_once():
    q = Q.Queue("here", set_at=clock("2027-01-01 08:00"), pause_at=clock("2027-01-01 11:00"), resume_at=clock("2027-01-01 23:00"))
    at = [Q.blocked(q, clock(f"2027-01-01 {h}"), None) for h in ("10:59", "11:00", "22:59", "23:00")]
    assert [b["paused"] for b in at] == [False, True, True, False] and at[1]["by"] == "time" and at[1]["until"] == q.resume_at
    assert not Q.blocked(q, clock("2027-01-02 12:00"), None)["paused"]
    q.set_at = clock("2027-01-01 11:30")                                # Resume by hand after it: the pause is over
    assert not Q.blocked(q, clock("2027-01-01 12:00"), None)["paused"]


def test_the_end_of_the_work_counts_the_rests():
    q = Q.Queue("here")
    start = clock("2027-01-01 23:00")
    assert Q.when_done(q, start, 3600.0, None) == start + 3600
    assert Q.when_done(q, start, 10 * 3600.0, NIGHT) == clock("2027-01-03 00:00")          # 8 h until 07:00, the last 2 from 22:00
    q.pause_at = clock("2027-01-02 00:00")
    assert Q.when_done(q, start, 2 * 3600.0, None) is None                                  # it waits for Resume
    q.resume_at = clock("2027-01-02 12:00")
    assert Q.when_done(q, start, 2 * 3600.0, None) == clock("2027-01-02 13:00")


def test_another_computers_hours_are_in_its_own_time_zone():
    there = Q.Hours(2 * 60, 8 * 60, offset=Q.utc_offset(clock("2027-01-01 12:00")) - 7200.0)             # two hours behind this one
    assert not there.open(clock("2027-01-01 03:00")) and there.open(clock("2027-01-01 04:00")) and there.open(clock("2027-01-01 09:59"))
    assert there.next_start(clock("2027-01-01 12:00")) == clock("2027-01-02 04:00") and there.text == "02:00-08:00 there"


def test_the_machines_time_window_is_the_default(runs):
    from quantabench import settings

    assert Q.hours_of(Q.load()) is None
    settings.update_machine(Q.machine_name(), window="02:00-08:00")
    q = Q.load()
    assert Q.hours_of(q) == Q.Hours(120, 480) and "from 02:00 to 08:00 (this computer's time window)" in Q.plan_text(q)
    assert Q.plan(hours="any") == ["It works at any hour."] and Q.hours_of(Q.load()) is None


def test_the_run_stops_with_a_checkpoint_when_it_is_time_and_goes_on_later(runs, monkeypatch):
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: asked.append(folder.name) or "")
    Q.add(runs[:1])
    t = [clock("2027-01-01 10:00")]
    q = Q.load()
    q.pause_at, q.resume_at, q.set_at = clock("2027-01-01 11:00"), clock("2027-01-01 23:00"), t[0]
    Q.save(q)

    class Run:                                                          # ends once it is asked to, and is done at the second start
        def __init__(self, e, resuming):
            self.e, self.first = e, not resuming

        def poll(self):
            if self.first and not asked:
                return None
            end(self.e.path, "paused" if self.first else "done")
            return 0

    seen = []
    w = Q.Worker(launch=lambda e, resuming: seen.append((resuming, t[0])) or Run(e, resuming), busy=lambda: False, analysis=lambda f: "", echo=None,
                 poll_s=600.0, clock=lambda: t[0], now=lambda: t[0], sleep=lambda s: t.__setitem__(0, t[0] + s))
    w.work()
    assert asked == ["r1"] and [r for r, _t in seen] == [False, True] and seen[1][1] >= clock("2027-01-01 23:00")
    rec = Q.load_state()["runs"][Q.load().runs[0].id]
    assert rec["state"] == "done" and rec["starts"] == 1                  # the start that a pause ended does not count against it
    log = "\n".join(Q.log_tail())
    assert "asked to stop with a checkpoint: paused at" in log and "was paused by itself" not in json.dumps(Q.load_state())


def test_finish_first_lets_the_run_end(runs, monkeypatch):
    monkeypatch.setattr(SV, "request_pause", lambda *a, **k: pytest.fail("not to be asked"))
    Q.add(runs[:1])
    q = Q.load()
    q.pause_at, q.set_at, q.finish_first = time.time() - 60, time.time() - 3600, True
    Q.save(q)
    assert Q.Worker(echo=None)._time_is_up(q.runs[0]) is False
    assert "finishes first" in Q.plan(hours="22:00-07:00", pause_at=None)[0]


def test_md_queue_pause_and_resume_at_a_time(runs, capsys):
    Q.add(runs[:1])
    assert cli.main(["md", "queue", "pause", "--at", "+2h"]) == 0
    assert "pauses at" in (out := capsys.readouterr().out) and "stops with a checkpoint" in out
    assert cli.main(["md", "queue", "resume", "--at", "+1h"]) == 2 and "later" in capsys.readouterr().err
    assert cli.main(["md", "queue", "resume", "--at", "+9h"]) == 0 and "and goes on at" in capsys.readouterr().out
    assert cli.main(["md", "queue", "hours", "00:00-23:59", "--finish-first"]) == 0 and "finishes first" in capsys.readouterr().out
    q = Q.load()
    assert not q.paused and q.pause_at and q.resume_at and q.hours == "00:00-23:59" and q.finish_first
    assert cli.main(["md", "queue", "pause", "--at", "never"]) == 0 and Q.load().pause_at is None
    assert cli.main(["md", "queue", "pause", "--at", "soon"]) == 2 and "is no time" in capsys.readouterr().err


def test_what_a_time_did_stays_when_the_times_change(runs):
    Q.add(runs[:1])
    q = Q.load()
    q.set_at, q.pause_at = time.time() - 7200, time.time() - 60
    Q.save(q)
    assert Q.overview()["what"] == "paused" and "as set" in Q.headline(Q.overview())
    Q.plan(resume_at=time.time() + 3600)
    ov = Q.overview()
    assert ov["paused"] and ov["pause_at"] is None and "it goes on at" in Q.headline(ov)
    Q.resume(start_here=False)
    assert not Q.overview()["paused"] and Q.load().set_at > time.time() - 60


def test_a_time_to_go_on_lifts_a_hold_as_resume_does(runs):
    """FIX-17: a run that was paused by itself kept the queue waiting past the time somebody had set to go on."""
    Q.add(runs[:1])
    q = Q.load()
    q.paused, q.set_at, q.resume_at = True, clock("2027-01-01 12:00"), clock("2027-01-01 23:00")
    state = {"hold": {"why": "r1 was paused by itself", "resumes": q.resumes, "at": clock("2027-01-01 10:00")}}
    assert Q._hold(q, state, clock("2027-01-01 22:59")) and not Q._hold(q, state, clock("2027-01-01 23:00"))
    state["hold"]["at"] = clock("2027-01-01 23:30")                      # paused by itself after that: it holds again
    assert Q._hold(q, state, clock("2027-01-02 01:00"))


def test_a_lifted_hold_stays_lifted_when_the_times_change(runs):
    Q.add(runs[:1])
    now = time.time()
    q = Q.load()
    q.paused, q.set_at, q.resume_at = True, now - 200.0, now - 100.0
    Q.save(q)
    state = {"hold": {"why": "r1 was paused by itself", "resumes": q.resumes, "at": now - 300.0}}
    assert not Q._hold(q, state)
    Q.plan(pause_at=now + 3600.0)
    assert not Q._hold(Q.load(), state) and not Q.blocked(Q.load())["paused"]
