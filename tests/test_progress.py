"""JOBS-PROGRESS-1: the shared progress record (``job_progress``): its writer, the ETA estimators, the reader that
finds runs started outside the app, and the jobs that write it (batches, the MD supervisor's stages, benchmarks)."""

import json
import os
import time
from datetime import datetime, timedelta
from pathlib import Path

import pytest

from quantabench import job_progress as JP

FIXTURES = Path(__file__).parent / "data" / "progress"


# ------------------------------------------------------------------------------------------ formatting
def test_eta_text_never_shows_more_precision_than_it_has():
    assert JP.format_eta(None) == "" and JP.format_eta(float("nan")) == "" and JP.format_eta(-5) == ""
    assert JP.format_eta(42) == "< 1 min"
    assert JP.format_eta(7 * 60 + 20) == "7 min"
    assert JP.format_eta(7 * 60 + 20, rough=True) == "~7 min"
    assert JP.format_eta(47 * 60) == "45 min"                  # 5-min steps from 20 min on
    assert JP.format_eta(2 * 3600 + 7 * 60) == "2 h 05 min"
    assert JP.format_eta(3 * 3600 + 44 * 60) == "3 h 40 min"   # 10-min steps from 3 h on
    assert JP.format_eta(2 * 3600 + 7 * 60, rough=True) == "~2 h 10 min"
    assert JP.format_eta(5 * 3600 + 58 * 60) == "6 h"
    assert JP.format_eta(3.3 * 86400) == "3.3 days"
    assert JP.format_rate(21.04, "ns/day") == "21 ns/day" and JP.format_rate(None, "x") == ""
    assert JP.format_rate(0.0, "x") == ""


def test_progress_text_and_fraction():
    rec = {"kind": "batch", "state": "running", "done": 12, "total": 40, "unit": "molecules", "rate": 38.2,
           "rate_unit": "molecules/h", "eta_text": "~45 min"}
    assert JP.progress_text(rec) == "12 / 40 molecules · 38.2 molecules/h · ETA ~45 min"
    assert JP.fraction(rec) == pytest.approx(0.3)
    rec.update(eta_text="", eta_note=JP.ESTIMATING, rate=None)
    assert JP.progress_text(rec) == "12 / 40 molecules · estimating..."
    rec["state"] = "done"
    assert JP.progress_text(rec) == "12 / 40 molecules"
    assert JP.fraction({"done": 3, "total": 0}) is None and JP.fraction({"done": 9, "total": 4}) == 1.0
    assert JP.progress_text({"kind": "md", "state": "running"}) == "MD run"


# ------------------------------------------------------------------------------------------ ETA estimators
def test_rate_eta_waits_for_enough_data_then_estimates():
    m = JP.RateEta(min_s=20.0, min_done=2, sure_done=10, now=0.0, start=0)
    assert m.eta(0, 100, now=0.0) == (None, JP.ESTIMATING, False)
    m.add(1, now=10.0)
    assert m.eta(1, 100)[0] is None                       # one unit in 10 s: not enough
    m.add(4, now=40.0)
    eta, note, rough = m.eta(4, 100)
    assert eta == pytest.approx(96 / 0.1) and rough and note
    m.add(20, now=200.0)
    assert m.eta(20, 100)[2] is False                     # 20 units: no longer rough
    m.add(3, now=210.0)                                   # the counter went back (a new segment): start again
    assert m.eta(3, 100)[0] is None
    assert m.eta(3, None) == (None, "", False)


def test_batch_eta_weighs_the_molecules_left_by_their_cost():
    # the lanes start the largest molecules first: by count, the rest would look slow
    weights = {"big1": 8.0, "big2": 8.0, "big3": 8.0, "s1": 1.0, "s2": 1.0, "s3": 1.0, "s4": 1.0}
    eta = JP.BatchEta(list(weights), weights, min_items=3, min_s=60.0, now=0.0)
    assert eta.estimate(now=10.0) == (None, JP.ESTIMATING, False)
    for k, mol in enumerate(("big1", "big2", "big3")):
        eta.finished(mol, now=100.0 * (k + 1))
    left, note, rough = eta.estimate(now=300.0)
    assert left == pytest.approx(4 * 300.0 / 24.0) and "cost model" in note and rough
    by_count = JP.BatchEta(list(weights), None, now=0.0)
    for mol in ("big1", "big2", "big3"):
        by_count.finished(mol)
    assert by_count.estimate(now=300.0)[0] == pytest.approx(4 * 100.0)   # 4 times longer, the honest worst case
    assert eta.rate(now=300.0) == pytest.approx(0.01)
    eta.forget(["s1", "s2"])                              # handed to another machine
    assert eta.estimate(now=300.0)[0] == pytest.approx(2 * 300.0 / 24.0)


def test_batch_eta_uses_the_earlier_calls_of_the_run_until_it_has_its_own():
    eta = JP.BatchEta(["a", "b", "c", "d"], prior_rate=1 / 120.0, prior_note="earlier parts", now=0.0)
    left, note, rough = eta.estimate(now=5.0)
    assert left == pytest.approx(4 * 120.0) and note == "earlier parts" and rough
    for m in ("a", "b", "c", "d"):
        eta.finished(m)
    assert eta.estimate(now=50.0) == (0.0, "", False)


# ------------------------------------------------------------------------------------------ the writer
def test_writer_throttles_writes_state_changes_at_once_and_fails_with_the_reason(tmp_path):
    path = JP.path_for(tmp_path, "rerun")
    assert path.name == "progress.rerun.json" and JP.path_for(tmp_path, "batch").name == "progress.json"
    w = JP.Writer(path, "rerun", unit="frames", total=100, every_s=60.0, heartbeat_s=0).start()
    first = JP.read(path)
    assert first["state"] == "running" and first["done"] == 0 and first["eta_note"] == JP.ESTIMATING
    assert first["schema"] == JP.SCHEMA and first["pid"] == os.getpid() and first["host"]
    w.update(done=10)
    assert JP.read(path)["done"] == 0                       # throttled
    w.update(state="pausing")
    assert JP.read(path)["done"] == 10 and JP.read(path)["state"] == "pausing"
    w.set_eta(3 * 3600 + 44 * 60, "rate over the last minutes")
    w.update(force=True)
    assert JP.read(path)["eta_text"] == "3 h 40 min"
    w.finish("done", done=100)
    rec = JP.read(path)
    assert rec["state"] == "done" and rec["done"] == 100 and rec["eta_text"] == ""
    w.update(done=5, force=True)                            # after the end nothing changes
    assert JP.read(path)["done"] == 100
    assert not list(tmp_path.glob("*.tmp"))
    with pytest.raises(RuntimeError), JP.Writer(tmp_path / "x.json", "bench", heartbeat_s=0):
        raise RuntimeError("no LAMMPS")
    rec = JP.read(tmp_path / "x.json")
    assert rec["state"] == "failed" and rec["error"] == "RuntimeError: no LAMMPS"


def test_writer_heartbeat_and_held_back_updates(tmp_path):
    path = tmp_path / "progress.json"
    w = JP.Writer(path, "batch", every_s=0.3, heartbeat_s=0.6).start()
    try:
        beat = JP.read(path)["heartbeat"]
        w.update(done=1)
        w.update(done=2)                                    # held back by the throttle ...
        deadline = time.time() + 5
        while JP.read(path)["done"] != 2 and time.time() < deadline:
            time.sleep(0.05)
        assert JP.read(path)["done"] == 2                   # ... then written by the heartbeat thread
        while JP.read(path)["heartbeat"] <= beat + 0.5 and time.time() < deadline:
            time.sleep(0.05)
        assert JP.read(path)["heartbeat"] > beat + 0.5      # rewritten while nothing changes
    finally:
        w.finish("done")


# ------------------------------------------------------------------------------------------ reading
def test_a_file_that_is_being_replaced_is_read_again(tmp_path, monkeypatch):
    path = tmp_path / "progress.json"
    path.write_text('{"kind": "batch", "done": 3}', encoding="utf-8")
    real, refused = Path.read_text, []

    def busy(self, *a, **k):
        if len(refused) < 2:                                # what Windows says while the writer swaps the file
            refused.append(1)
            raise PermissionError(13, "Permission denied")
        return real(self, *a, **k)

    def closed(self, *a, **k):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(Path, "read_text", busy)
    assert JP.read(path)["done"] == 3 and len(refused) == 2
    monkeypatch.setattr(Path, "read_text", closed)
    assert JP.read(path) is None                            # a file that stays closed is still no record


def test_an_md_record_from_before_the_shared_fields_is_understood():
    rec = JP.read(FIXTURES / "md_running_old" / "progress.json")
    assert rec["kind"] == "md" and rec["unit"] == "ns" and rec["done"] == pytest.approx(7.4)
    assert rec["total"] == pytest.approx(13.06) and rec["rate"] == pytest.approx(21.0) and rec["rate_unit"] == "ns/day"
    assert rec["host"] == "machine-a" and rec["pid"] == 4242 and rec["stage"] == "slab: nvt"
    assert JP.progress_text(rec) == "7.4 / 13.1 ns · 21 ns/day · ETA 6 h 27 min"


def test_judge_tells_running_stalled_and_stopped():
    now = 1_000_000.0
    rec = {"state": "running", "heartbeat": now - 30, "host": "other", "pid": 1}
    assert JP.judge(rec, now, here="me") == ("running", "")
    state, why = JP.judge({**rec, "heartbeat": now - 3600}, now, here="me")
    assert state == "stalled" and "no update for" in why
    assert JP.judge({**rec, "heartbeat_s": 600, "heartbeat": now - 2000}, now, here="me")[0] == "running"
    # on this computer: a process that is gone stops the run, whatever its heartbeat says
    state, why = JP.judge({**rec, "host": "me"}, now, here="me", alive=lambda pid: False)
    assert state == "stopped" and "no longer running" in why
    assert JP.judge({**rec, "host": "me"}, now, here="me", alive=lambda pid: None)[0] == "running"
    assert JP.judge({"state": "failed", "error": "LAMMPS ERROR"}, now) == ("failed", "LAMMPS ERROR")


def test_run_status_lines_of_both_chain_scripts(tmp_path):
    p = tmp_path / JP.RUN_STATUS
    p.write_text("﻿start 2026-11-29T14:37:27-0500\nexit 0 2026-11-29T19:58:50-0500\n", encoding="utf-8")
    st = JP.read_run_status(p)
    assert st.has_exit and st.code == 0 and st.started.startswith("2026-11-29T14:37")
    p.write_text("start sig 2026-11-25T00:10:14 commit abc, --lanes cpu:2x4\nexit sig 2026-11-25T09:21:36 1\n",
                 encoding="utf-8")
    assert JP.read_run_status(p).code == 1
    p.write_text("start 2026-11-29T14:01:01\nexit  2026-11-29T18:36:01\n", encoding="utf-8")
    st = JP.read_run_status(p)
    assert st.has_exit and st.code is None
    p.write_text("start 2026-11-29T14:01:01\nexit 1 2026-11-29T15:00:00\nstart 2026-11-29T16:00:00\n",
                 encoding="utf-8")
    st = JP.read_run_status(p)
    assert not st.has_exit and st.starts == 2 and st.started.startswith("2026-11-29T16")
    p.write_text("nothing here\n", encoding="utf-8")
    assert JP.read_run_status(p) is None
    assert JP._iso_epoch("2026-11-29T14:37:27-0500") == JP._iso_epoch("2026-11-29T14:37:27-05:00")


def _record(folder: Path, name: str = JP.FILE, **kw) -> Path:
    folder.mkdir(parents=True, exist_ok=True)
    rec = {"schema": 1, "kind": "batch", "state": "running", "done": 3, "total": 10, "unit": "molecules",
           "heartbeat": time.time(), "host": "machine-b", "pid": 99, **kw}
    (folder / name).write_text(json.dumps(rec), encoding="utf-8")
    return folder / name


def test_scan_finds_runs_started_outside_and_judges_them(tmp_path, monkeypatch):
    monkeypatch.setenv("QUANTABENCH_LOG_DIR", str(tmp_path / "logs"))
    runs = tmp_path / "Runs"
    now = time.time()
    _record(runs / "chain-2026" / "a", kind="md", unit="ns", done=1.0, total=13.0, eta_text="9 h",
            stages=[{"name": "bulk", "done": 1.0, "total": 1.0, "unit": "ns", "state": "done"}])
    (runs / "chain-2026" / "a" / "run.json").write_text("{}", encoding="utf-8")
    _record(runs / "chain-2026" / "b", kind="md", heartbeat=now - 7200)                      # stalled
    _record(runs / "chain-2026" / "c", state="done", heartbeat=now - 3 * 86400)              # too old: hidden
    _record(runs / "chain-2026" / "a", name="progress.rerun.json", kind="rerun", unit="frames", done=40,
            total=200)
    d = runs / "chain-2026" / "d"                                    # a chain's run_status.txt, nothing else
    d.mkdir()
    ended = datetime.fromtimestamp(now - 3600)                      # recent: ended runs stay listed for 24 h
    (d / JP.RUN_STATUS).write_text(f"start {ended - timedelta(hours=1):%Y-%m-%dT%H:%M:%S}\n"
                                   f"exit 1 {ended:%Y-%m-%dT%H:%M:%S}\n", encoding="utf-8")
    os.utime(d / JP.RUN_STATUS, (now - 60, now - 60))
    e = runs / "chain-2026" / "e"                                    # started, still writing its log
    e.mkdir()
    (e / JP.RUN_STATUS).write_text("start 2026-11-30T01:00:00\n", encoding="utf-8")
    (e / "build.log").write_text("working\n", encoding="utf-8")
    f = runs / "chain-2026" / "f"                                    # started 10 days ago, never ended: hidden
    f.mkdir()
    (f / JP.RUN_STATUS).write_text("start 2026-11-20T03:11:00\n", encoding="utf-8")
    for p in f.iterdir():
        os.utime(p, (now - 10 * 86400, now - 10 * 86400))
    batch = runs / "batch_40"                                        # a run folder: not walked into
    _record(batch, done=12, total=40)
    (batch / "jobs.sqlite").write_bytes(b"")
    _record(batch / "PFOS", kind="md")
    _record(runs / "mine")                                           # the caller's own job
    _record(runs / ".hidden" / "x")
    _record(runs / "_old" / "x")
    loose = JP.local_dir() / "md-bench-machine-b-7.json"             # a benchmark's record (no run folder)
    _record(loose.parent, name=loose.name, kind="md-bench", unit="variants", done=1, total=4, host="machine-b")
    found = JP.scan([runs], skip=[runs / "mine"], here="machine-a", now=now)
    by = {Path(f.key).parent.name + "/" + Path(f.key).name: f for f in found}
    assert set(by) == {"a/progress.json", "a/progress.rerun.json", "b/progress.json", "d/run_status.txt",
                       "e/run_status.txt", "batch_40/progress.json", "progress/md-bench-machine-b-7.json"}
    a = by["a/progress.json"]
    assert a.state == "running" and a.kind == "md" and a.machine == "machine-b" and a.stages[0]["name"] == "bulk"
    assert a.text == "1 / 13 ns · ETA 9 h" and a.fraction == pytest.approx(1 / 13)
    assert by["b/progress.json"].state == "stalled" and "no update for 2 h" in by["b/progress.json"].reason
    assert by["d/run_status.txt"].state == "failed" and by["d/run_status.txt"].reason == "exit code 1"
    assert by["e/run_status.txt"].state == "running" and by["e/run_status.txt"].kind == "chain"
    assert by["progress/md-bench-machine-b-7.json"].folder == ""
    assert found[0].live and not found[-1].live                      # running first
    assert JP.scan([runs], max_depth=0, loose=False, here="machine-a", now=now) == []
    # a dead supervisor here: its run.json says how the run ended
    (runs / "chain-2026" / "a" / "run.json").write_text(json.dumps(
        {"state": "failed", "segments": [{"n": 1, "status": "failed", "error": "LAMMPS: lost atoms"}]}),
        encoding="utf-8")
    _record(runs / "chain-2026" / "a", kind="md", host="machine-a", pid=12345)
    monkeypatch.setattr(JP, "pid_alive", lambda pid: False)
    a = next(f for f in JP.scan([runs], here="machine-a", now=now, loose=False)
             if f.key.endswith(os.path.join("a", "progress.json")))
    assert a.state == "failed" and a.reason == "LAMMPS: lost atoms"


def test_workers_jobs_merge_with_their_synced_folders(tmp_path):
    job = {"id": "j7", "label": "Standard: 40 molecules", "state": "running", "run_folder": "batch_40",
           "counts": {"ok": 10, "failed": 2, "pending": 27, "running": 1, "moved": 5},
           "progress": {"done": 12, "total": 40, "stage": "refine", "molecule": "PFOS"}, "started": "x"}
    w = JP.found_from_worker_job("machine-b", job, now=100.0)
    assert (w.state, w.done, w.total, w.stage, w.updated) == ("running", 12, 40, "PFOS: refine", 100.0)
    assert w.key == "worker:machine-b:j7" and w.text == "12 / 40 molecules · estimating..."
    folder = JP.Found(key=str(tmp_path / "batch_40" / JP.FILE), folder=str(tmp_path / "batch_40"), kind="batch",
                      name="batch_40", state="running", text="12 / 40 molecules · ETA ~1 h", eta_text="~1 h")
    other = JP.Found(key="x", folder=str(tmp_path / "other"), state="done", updated=5.0)
    merged = JP.merge_found([folder, other], [w])
    assert [f.key for f in merged] == ["worker:machine-b:j7", "x"]
    assert merged[0].folder == str(tmp_path / "batch_40") and merged[0].eta_text == "~1 h"
    live = JP.found_from_worker_job("machine-b", {**job, "progress_record": {
        "rate": 9.5, "rate_unit": "molecules/h", "eta_text": "~3 h", "stage": "2 molecules running",
        "items": {"PFOS": {"stage": "conformers"}}}})
    assert live.text == "12 / 40 molecules · 9.5 molecules/h · ETA ~3 h" and live.stage == "2 molecules running"
    assert live.eta_text == "~3 h" and live.record["items"] == {"PFOS": {"stage": "conformers"}}
    done = JP.found_from_worker_job("machine-b", {**job, "state": "done", "finished": "2026-11-30T01:00:00"})
    assert done.state == "done" and done.updated == JP._iso_epoch("2026-11-30T01:00:00")


def test_job_progress_is_pure_python():
    import subprocess
    import sys

    code = ("import sys; import quantabench.job_progress; "
            "print(sorted(m for m in ('numpy', 'rdkit', 'PySide6', 'scipy') if m in sys.modules))")
    src = str(Path(JP.__file__).resolve().parents[1])
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                         env={**os.environ, "PYTHONPATH": src})
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "[]"


def test_the_command_line_lists_what_it_finds(tmp_path, capsys):
    _record(tmp_path / "Runs" / "a", state="done", heartbeat=time.time())
    assert JP._main([str(tmp_path / "Runs")]) == 0
    assert "a [batch] done" in capsys.readouterr().out


# ------------------------------------------------------------------------------------------ the writers
def test_a_batch_writes_its_progress_record(tmp_path):
    from quantabench.chem import jobs, pipeline
    from quantabench.chem.inputs import from_smiles

    cfg = pipeline.BuildConfig(method="mmff", max_conformers=2, refine_top=1, xtb_properties=False, threads=1,
                               gpu="off", output_dir=str(tmp_path / "runs"), formats=("xyz",))
    seen = []
    run_dir = tmp_path / "runs" / "b"
    mols = [from_smiles(s, id=i) for i, s in (("ethanol", "CCO"), ("TFE", "OCC(F)(F)F"), ("acetone", "CC(C)=O"))]
    jobs.run_resumable(mols, cfg, run_dir, progress=lambda *a: seen.append(a))
    rec = JP.read(run_dir / JP.FILE)
    assert rec["kind"] == "batch" and rec["state"] == "done" and (rec["done"], rec["total"]) == (3, 3)
    assert rec["unit"] == "molecules" and rec["items"] == {} and rec["message"].startswith("3 ok")
    assert rec["method"] == "mmff" and rec["name"] == "b"
    assert seen and seen[-1][:3] == (3, 3, "ok")                   # the caller's callback still gets every call
    # a resume with nothing left: done at once, 3 of 3
    jobs.run_resumable(None, cfg, run_dir)
    assert JP.read(run_dir / JP.FILE)["done"] == 3


def test_batch_progress_tracks_the_running_molecules(tmp_path):
    w = JP.Writer(tmp_path / JP.FILE, "batch", total=3, every_s=0.0, heartbeat_s=0).start()
    eta = JP.BatchEta(["a", "b", "c"], now=time.time() - 120)
    bp = JP.BatchProgress(w, eta, 3, 0, expected=lambda mol, stage: 600.0 if stage == "conformers" else None)
    bp(0, 3, "start", "a")
    bp(0, 3, "conformers", "a")
    bp(1, 3, "start", "b")
    rec = JP.read(tmp_path / JP.FILE)
    assert set(rec["items"]) == {"a", "b"} and rec["items"]["a"]["expected_s"] == 600.0
    assert rec["stage"] == "2 molecules running" and rec["eta_note"] == JP.ESTIMATING
    bp(1, 3, "ok", "a")
    rec = JP.read(tmp_path / JP.FILE)
    assert rec["done"] == 1 and set(rec["items"]) == {"b"} and rec["stage"] == "b: start"
    assert rec["rate"] == pytest.approx(30.0, rel=0.05)            # 1 molecule in 2 min
    bp(1, 3, "queued", "b")                                        # a lane died: back in the queue
    assert JP.read(tmp_path / JP.FILE)["items"] == {}
    bp.finish("stopped")
    assert JP.read(tmp_path / JP.FILE)["state"] == "stopped"


def test_md_stages_split_the_slab_into_settle_and_production(tmp_path):
    from quantabench.md import forcefield as F
    from quantabench.md import liquid as L
    from quantabench.md import sim
    from quantabench.md import supervisor as SV

    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    cfg = L.LiquidSlabConfig(lateral=18.0, slab_thickness=18.0, packing="lattice", dispersion="cutoff8",
                             thermo_every=100, warmup_ps=0.5, compress_ps=1.0, bulk_ns=0.003, settle_ns=0.001,
                             production_ns=0.008, pressure_every=10, profile_every=10, profile_repeat=10,
                             profile_freq=100, restart_every=1000, dump_every=500, vacuum=20.0)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=0.66)
    run = sim.Run.load(tmp_path)
    st = SV.md_stages(run, "bulk", 2000, 0.001)
    assert [s["name"] for s in st] == ["bulk", "slab: settle", "slab: production"]
    assert st[0]["state"] == "running" and st[1]["state"] == "to do" and st[2]["state"] == "to do"
    run.segments.append(sim.Segment(1, "bulk", status="done", first_step=0, last_step=5000))
    st = SV.md_stages(run, "slab", 3000, 0.001)
    assert st[0]["state"] == "done" and st[0]["done"] == pytest.approx(st[0]["total"])
    assert (st[1]["state"], st[1]["done"]) == ("done", pytest.approx(0.001))
    assert (st[2]["state"], st[2]["done"], st[2]["total"]) == ("running", pytest.approx(0.002), pytest.approx(0.008))
    assert [s["name"] for s in SV.md_stages(run, "slab", 3000)] == ["bulk", "slab"]
    # the supervisor's record carries the shared fields beside its own
    sup = SV.Supervisor(tmp_path, echo=None)
    sup._progress(run, run.protocol.parts[1], None, state="running")
    rec = json.loads((tmp_path / "progress.json").read_text(encoding="utf-8"))
    assert rec["kind"] == "md" and rec["unit"] == "ns" and rec["done"] == rec["ns_done"]
    assert rec["total"] == pytest.approx(run.ns_total) and rec["host"] == rec["machine"]
    assert rec["pid"] == rec["supervisor_pid"] == os.getpid() and rec["heartbeat_s"] == SV.PROGRESS_EVERY_S
    assert [s["name"] for s in rec["stages"]] == ["bulk", "slab: settle", "slab: production"]
    assert rec["eta_note"] == JP.ESTIMATING and rec["stage"] is None


def test_count_progress_for_frames(tmp_path):
    w = JP.Writer(JP.path_for(tmp_path, "test-area"), "test-area", unit="frames", total=100, every_s=0.0,
                  heartbeat_s=0).start()
    c = JP.CountProgress(w, 100, 20, min_s=0.0)
    c.meter.samples[0] = (time.time() - 60, 20.0)          # 60 s ago: 20 frames done before
    c.meter.first = c.meter.samples[0]
    c.step(50, stage="ΔU")
    rec = JP.read(JP.path_for(tmp_path, "test-area"))
    assert rec["done"] == 50 and rec["rate"] == pytest.approx(30.0, rel=0.05) and rec["unit"] == "frames"
    assert rec["eta_s"] == pytest.approx(100.0, rel=0.05) and rec["eta_text"] and rec["stage"] == "ΔU"


def test_benchmark_writes_a_loose_record(tmp_path, monkeypatch):
    from quantabench.dist import profile

    monkeypatch.setenv("QUANTABENCH_LOG_DIR", str(tmp_path / "logs"))
    monkeypatch.setattr(profile, "_benchmark_methods",
                        lambda methods, *a, **k: a[-1].step(len(methods), stage="done"))
    profile.benchmark(["mmff", "gfn1-xtb"], molecules=["x"], threads=1)
    found = list(JP.local_dir().glob("bench-*.json"))
    assert len(found) == 1 and found[0].name.endswith(f"-{os.getpid()}.json")
    rec = JP.read(found[0])
    assert rec["kind"] == "bench" and rec["state"] == "done" and (rec["done"], rec["total"]) == (2, 2)
    old = time.time() - 8 * 86400
    os.utime(found[0], (old, old))
    assert JP.prune_loose() == 1 and not list(JP.local_dir().glob("*.json"))


def test_a_staged_batch_keeps_a_record_with_its_phases(tmp_path):
    from types import SimpleNamespace

    from test_batch import FakeGrids, items

    from quantabench.chem.pipeline import BuildConfig
    from quantabench.dist import batch

    clock = SimpleNamespace(t=0.0)
    synced = tmp_path / "synced"
    run_dir = tmp_path / "b1"
    kw = dict(synced_root=synced, echo=lambda _m: None, ready=lambda: (["local"], "ready"),
              cancel=lambda _g, _h: [], clock=lambda: clock.t)
    opts = batch.BatchOptions(phases=["", "water"], deadline=5_000.0)
    code = batch.run_batch(items(), BuildConfig(method="mmff"), run_dir, opts,
                           grid_build=FakeGrids(synced, clock, deadline_on_call=1), **kw)
    assert code == batch.EXIT_STOPPED
    rec = JP.read(run_dir / JP.FILE)
    assert rec["kind"] == "batch-run" and rec["state"] == "stopped" and "resumes it" in rec["message"]
    assert [(s["name"], s["done"], s["total"], s["state"]) for s in rec["stages"]] == [("gas", 2, 4, "stopped"),
                                                                                      ("water", 0, 4, "to do")]
    assert rec["total"] == 8 and rec["done"] == 2 and rec["stage"] == "gas"
    opts.deadline = None
    assert batch.run_batch(items(), BuildConfig(method="mmff"), run_dir, opts, grid_build=FakeGrids(synced, clock),
                           **kw) == batch.EXIT_OK
    rec = JP.read(run_dir / JP.FILE)
    assert rec["state"] == "done" and rec["done"] == 8
    assert [(s["name"], s["done"], s["state"]) for s in rec["stages"]] == [("gas", 4, "done"), ("water", 4, "done")]
