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
