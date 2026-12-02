"""SIM-1: MD runs as jobs in the window. An MD job runs in its own supervisor process beside the window's builds, one MD
job at a time; the Jobs dock shows its ns, ns/day and ETA; Cancel pauses it; Resume continues it; Simulate > Run MD
folder... submits one (a real tiny run where LAMMPS is found)."""

import time
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=60.0):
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
    w.set_workspace("simulate")
    _wait(_app(), lambda: False, 0.3)
    return w


def _close(app, w):
    w.close()
    assert _wait(app, lambda: w.closed, 30)


class FakeProc:
    def __init__(self):
        self.code = None

    def poll(self):
        return self.code


def test_md_jobs_run_beside_builds_pause_and_resume(tmp_path, monkeypatch):
    from quantabench.gui import job_queue as JQ
    from quantabench.md import supervisor as SV

    app = _app()
    w = _window(tmp_path)
    try:
        q, mon = w.job_queue, w.job_monitor
        q.md_timer.setInterval(50)
        status: dict[str, dict] = {}
        procs: dict[str, FakeProc] = {}
        started = []

        def fake_start(job):
            started.append((job.output_dir.name, job.md_resume))
            procs[job.output_dir.name] = FakeProc()
            return procs[job.output_dir.name]

        q.md_start = fake_start
        q.md_status = lambda folder: dict(status.get(Path(folder).name, {"state": "written", "segments": []}))
        pauses = []
        monkeypatch.setattr(SV, "request_pause", lambda folder, now=False: pauses.append(folder) or "Pausing")
        a = q.submit(JQ.md_job(tmp_path / "a", name="MD: a", resume=False))
        b = q.submit(JQ.md_job(tmp_path / "b", name="MD: b", resume=False))
        assert a.status == "running" and b.status == "queued" and q.md_running is a and started == [("a", False)]
        assert q.running is None and q.local_load() == 0          # builds are not held up by an MD job
        status["a"] = {"state": "running", "alive": True, "ns_total": 13.06, "ns_done": 7.4,
                       "segments": [{"n": 1, "part": "bulk", "status": "done", "ns_per_day": 13.4}],
                       "progress": {"part": "slab", "stage": "nvt", "step": 6_340_000, "part_end": 12_000_000,
                                    "ns_per_day": 21.0, "eta_text": "6 h 27 min", "machine": "here",
                                    "variant": "gpu-cutoff16", "threads": 6, "alerts": ["temperature off target"]}}
        assert _wait(app, lambda: a.md.get("ns_done") == 7.4, 5)
        assert a.progress_text() == "7.4 / 13.1 ns · 21 ns/day · ETA 6 h 27 min"
        mon.select(a.number)
        _wait(app, lambda: False, 0.2)
        it = mon.items[a.number]
        assert it.text(4).startswith("7.4 / 13.1 ns") and mon.cancel_btn.text() == "Pause"
        detail = mon.detail.text()
        assert "step 6,340,000 of 12,000,000" in detail and "temperature off target" in detail
        assert not mon.resume_btn.isEnabled() and mon.resume_btn.isVisible()
        from quantabench.gui.job_monitor import usage_html

        assert f"MD job {a.number}</b>: gpu-cutoff16 x 6 threads, beside the builds" in usage_html(w, None)
        # Pause: the STOP file (request_pause); the job shows "pausing" until the supervisor ends
        assert mon.cancel_selected() and pauses and a.status == "cancelling"
        assert it.text(3) == "pausing" and "(pausing)" in mon.detail.text()
        status["a"] = {**status["a"], "state": "paused", "alive": False,
                       "segments": status["a"]["segments"] + [{"n": 2, "part": "slab", "status": "paused"}]}
        procs["a"].code = 0
        assert _wait(app, lambda: a.status == "paused", 5)
        assert _wait(app, lambda: b.status == "running", 5) and started[-1] == ("b", False)
        assert "Resume continues it" in "\n".join(a.log)
        mon.select(a.number)
        _wait(app, lambda: False, 0.1)
        assert mon.resume_btn.isEnabled() and mon.cancel_btn.text() == "Cancel"
        c = mon.resume_selected()
        assert c is not None and c.md_resume and c.status == "queued" and c.output_dir == a.output_dir
        # b fails to start (no segment appeared): the supervisor log says why
        (tmp_path / "b").mkdir()
        (tmp_path / "b" / "supervisor.log").write_text("LAMMPS: LAMMPS not found (test)\n", encoding="utf-8")
        status["b"] = {"state": "written", "alive": False, "segments": []}
        procs["b"].code = 2
        assert _wait(app, lambda: b.status == "failed", 5) and "LAMMPS not found" in b.error
        assert _wait(app, lambda: c.status == "running", 5) and started[-1] == ("a", True)
        # closing the window stops following: the run goes on in its own process
        q.cancel_queued()
        q.stop_remote()
        assert not q.md_timer.isActive() and c.status == "running"
    finally:
        _close(app, w)


def test_run_md_folder_runs_a_real_tiny_slab(tmp_path, monkeypatch):
    from PySide6.QtWidgets import QInputDialog

    from quantabench.md import bench
    from quantabench.md import forcefield as F
    from quantabench.md import liquid as L

    info, why = bench.find_lammps()
    if info is None:
        pytest.skip(why)
    folder = tmp_path / "hexane"
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    cfg = L.LiquidSlabConfig(lateral=18.0, slab_thickness=18.0, packing="lattice", dispersion="cutoff8",
                             thermo_every=100, warmup_ps=0.5, compress_ps=1.0, bulk_ns=0.002, settle_ns=0.001,
                             production_ns=0.002, pressure_every=10, profile_every=10, profile_repeat=10,
                             profile_freq=100, restart_every=1000, dump_every=0, vacuum=20.0,
                             orientation="aligned")      # SLAB-START-1: a tiny box's 1 ps compression, as before
    L.write_liquid_slab(tm, folder, cfg, density_estimate=0.66)
    asked = []
    monkeypatch.setattr(QInputDialog, "getItem", staticmethod(lambda *a, **k: (asked.append(a[3]) or a[3][0], True)))
    from quantabench.gui import job_monitor as JM

    checked = []                         # SIM-3: a tiny box has pre-flight warnings; the dialog's Run anyway
    monkeypatch.setattr(JM, "confirm_preflight", lambda win, f, found: checked.append(found) or True)
    app = _app()
    w = _window(tmp_path)
    try:
        assert w.run_md_btn.isVisible() and w.jobs_dock.isVisible()        # the Simulate workspace shows the Jobs
        from quantabench.gui import job_queue as JQ

        def one_thread(job):                  # a tiny run on a shared machine: 1 thread (the default is the budget)
            job.md_threads, job.md_variant = 1, "cpu"
            return JQ._start_md_supervisor(job)

        w.job_queue.md_start = one_thread
        job = w.run_md_folder(str(folder))
        assert job is not None and job.is_md and job.status == "running"
        assert asked and asked[0][0].startswith("LAMMPS")          # OPENMM-1: the engine asked, the folder's first
        assert checked and not [f for f in checked[0] if f.severity == "error"]
        assert w.run_md_folder(str(folder)) is None                       # the same folder is not submitted twice
        assert _wait(app, lambda: job.status in ("done", "failed"), 240), (job.status, list(job.log))
        assert job.status == "done", (job.error, list(job.log))
        assert job.progress_text().startswith("0.0065 / 0.0065 ns")
        assert job.md.get("state") == "done" and len(job.md.get("segments")) == 2
        assert (folder / "pressure_tensor.txt").is_file() and (folder / "supervisor.log").is_file()
    finally:
        _close(app, w)


def test_run_md_folder_asks_the_engine_and_switches_to_openmm(tmp_path, monkeypatch):
    """OPENMM-1: an unstarted liquid-slab folder is run on the engine chosen in the dialog (with the note on what
    OpenMM gives); Cancel submits nothing; a started run is not asked again."""
    from PySide6.QtWidgets import QInputDialog

    from quantabench.gui import job_monitor as JM
    from quantabench.md import forcefield as F
    from quantabench.md import liquid as L
    from quantabench.md import sim

    folder = tmp_path / "hexane"
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    L.write_liquid_slab(tm, folder, L.LiquidSlabConfig(lateral=18.0, slab_thickness=18.0, packing="lattice",
                                                       dispersion="cutoff8", dump_every=0), density_estimate=0.66)
    seen = {}

    def pick(answer, ok=True):
        def get_item(parent, title, label, items, current=0, editable=False):
            seen.update(label=label, items=list(items))
            return next(i for i in items if i.startswith(answer)), ok
        return staticmethod(get_item)

    app = _app()
    w = _window(tmp_path)
    try:
        monkeypatch.setattr(QInputDialog, "getItem", pick("OpenMM", ok=False))
        assert w.run_md_folder(str(folder)) is None and sim.Run.load(folder).engine == "lammps"
        assert " ".join(seen["label"].split()).endswith(L.ENGINE_NOTE) and seen["items"][0].startswith("LAMMPS")
        monkeypatch.setattr(QInputDialog, "getItem", pick("OpenMM"))
        assert JM.choose_md_engine(w, folder) == "openmm"
        run = sim.Run.load(folder)
        assert run.engine == "openmm" and run.protocol.parts[1].restart_files == ["slab.state.a.xml",
                                                                                  "slab.state.b.xml"]
        assert L.load_folder(folder)[1].engine == "openmm"
        run.segments.append(sim.Segment(n=1, part="bulk", status="paused"))
        run.save(folder)
        monkeypatch.setattr(QInputDialog, "getItem", pick("LAMMPS"))
        seen.clear()
        assert JM.choose_md_engine(w, folder) == "openmm" and not seen      # started: not asked, not switched
    finally:
        _close(app, w)


def test_run_md_folder_runs_the_preflight_checks_first(tmp_path, monkeypatch):
    """SIM-3: Run MD folder... checks an unstarted folder first. An error: the dialog lists it with its fix and only
    Close, nothing is submitted. Warnings: Run anyway submits, Cancel (the default) does not. A clean folder or a
    started run: no dialog."""
    from PySide6.QtWidgets import QInputDialog, QMessageBox, QPushButton

    from quantabench.gui import job_monitor as JM
    from quantabench.md import forcefield as F
    from quantabench.md import liquid as L
    from quantabench.md import preflight as PF
    from quantabench.md import sim

    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    small = dict(packing="lattice", dispersion="cutoff8", dump_every=0, vacuum=20.0)
    warn = tmp_path / "warn"                       # an 18 Å box, 20 Å of vacuum: warnings only
    L.write_liquid_slab(tm, warn, L.LiquidSlabConfig(lateral=18.0, slab_thickness=18.0, **small),
                        density_estimate=0.66)
    bad = tmp_path / "bad"                         # 12 Å thick with an 8 Å cutoff: an error, written with force
    L.write_liquid_slab(tm, bad, L.LiquidSlabConfig(lateral=18.0, slab_thickness=12.0, **small),
                        density_estimate=0.66, force=True)
    monkeypatch.setattr(QInputDialog, "getItem", staticmethod(lambda *a, **k: (a[3][0], True)))
    shown = []

    def answer(click):
        def fake_exec(box):
            shown.append((box.objectName(), box.text(), [b.text() for b in box.buttons()      # (macOS: no title)
                                                          if box.buttonRole(b) != QMessageBox.ButtonRole.ActionRole]))
            btn = box.findChild(QPushButton, "preflight_run_anyway")
            if click and btn is not None:
                btn.click()
            return 0
        return fake_exec

    app = _app()
    w = _window(tmp_path)
    try:
        q = w.job_queue
        started = []
        q.md_start = lambda job: started.append(job.output_dir.name) or None     # "already running": just follow
        q.md_status = lambda folder: {"state": "written", "segments": []}
        monkeypatch.setattr(QMessageBox, "exec", answer(click=True))
        assert w.run_md_folder(str(bad)) is None and not started
        title, text, buttons = shown[-1]
        assert title == "preflight_box" and "cannot run: 1 pre-flight error" in text
        assert "Cutoff against half the box" in text and "<i>Fix:</i>" in text and "--ignore-preflight" in text
        assert buttons == ["Close"]
        monkeypatch.setattr(QMessageBox, "exec", answer(click=False))            # Cancel
        assert w.run_md_folder(str(warn)) is None and not started
        assert "pre-flight warning" in shown[-1][1] and "Run anyway" in shown[-1][2]
        monkeypatch.setattr(QMessageBox, "exec", answer(click=True))             # Run anyway
        job = w.run_md_folder(str(warn))
        assert job is not None and job.is_md and started == ["warn"]
        found = JM.preflight_findings(warn)
        box = JM.preflight_box(w, warn, found)
        assert box.defaultButton().text() == "Cancel" and "Units" in box.detailedText()
        assert not PF.errors(found) and PF.warnings(found)
        assert JM.confirm_preflight(w, warn, [f for f in found if f.severity == "ok"])     # nothing to ask
        run = sim.Run.load(bad)                                                  # a started run: no checks
        run.segments.append(sim.Segment(n=1, part="bulk", status="paused"))
        run.state = "paused"
        run.save(bad)
        assert JM.preflight_findings(bad) is None
    finally:
        _close(app, w)


def test_resume_after_a_blowup_asks_first_and_passes_the_override(tmp_path, monkeypatch):
    """Brandon (2026-12-02, #97 question 11): the Jobs dock's Resume on a run that blew up says to start it over,
    Cancel the default; Resume anyway queues it with md resume --after-blowup."""
    from PySide6.QtWidgets import QMessageBox, QPushButton

    from quantabench.gui import job_monitor as JM
    from quantabench.gui import job_queue as JQ
    from quantabench.md import sim
    from quantabench.md import supervisor as SV

    _app()
    err = "QB_ERROR: blow-up guard: potential energy jumped (the run supervisor, from the log)"
    shown = []

    def answer(click):
        def fake_exec(box):
            shown.append((box.objectName(), box.defaultButton() is box.button(QMessageBox.StandardButton.Cancel),
                          box.text()))
            if click:
                box.findChild(QPushButton, "blowup_resume_anyway").click()
            return 0
        return fake_exec

    monkeypatch.setattr(QMessageBox, "exec", answer(click=False))
    assert JM.confirm_resume_after_blowup(None, err) is False
    assert shown[-1][0] == "blowup_box" and shown[-1][1] and "start it over" in shown[-1][2]
    monkeypatch.setattr(QMessageBox, "exec", answer(click=True))
    assert JM.confirm_resume_after_blowup(None, err) is True
    monkeypatch.setattr(SV, "read_status", lambda folder: {"state": "failed",
                                                         "segments": [{"status": "failed", "error": err}]})
    assert JM.blowup_error(tmp_path) == err and JM.blowup_error(None) == ""
    job = JQ.md_job(tmp_path, name="x", resume=True, after_blowup=True)
    assert job.md_after_blowup and not JQ.md_job(tmp_path, name="x", resume=True).md_after_blowup
    seen = {}
    monkeypatch.setattr(sim, "is_run_folder", lambda folder: True)
    monkeypatch.setattr(SV, "lock_holder", lambda folder: None)
    monkeypatch.setattr(SV, "start_detached", lambda folder, **kw: seen.update(kw) or "proc")
    assert JQ._start_md_supervisor(job) == "proc" and seen["after_blowup"] is True and seen["resume"] is True
