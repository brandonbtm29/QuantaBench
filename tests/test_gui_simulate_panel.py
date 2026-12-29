"""SIM-1 PR 2: the Simulate panel. The stepper's sections and summaries, Check (the pre-flight review) with Apply,
an error that blocks the folder, Write and run as an MD job, the Runs step (state, plot, pause), the surface kind, and
the re-attach to runs a supervisor on this computer runs. Screenshots of each step go to the test's folder."""

import json
import os
import time
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=120.0):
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

    (tmp_path / "runs").mkdir(exist_ok=True)
    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    w.resize(1500, 950)
    w.show()
    w.set_workspace("simulate")
    _wait(_app(), lambda: False, 0.3)
    return w


def _close(app, w):
    w.close()
    assert _wait(app, lambda: w.closed, 30)


def _shot(widget, path: Path) -> None:
    widget.grab().save(str(path))
    assert path.is_file() and path.stat().st_size > 0


def _cpu_machine(monkeypatch):
    """The long-range recommendation for a CPU-only machine, whatever this computer has: with a LAMMPS that has the
    GPU package and a GPU (the workstation) it is 16 Å + tail, so the vacuum to Apply is 48 Å instead of 40 Å. Also
    keeps the test from probing a GPU that an MD run may be using (BACKLOG TEST-WIN-1)."""
    from quantabench.md import long_range as LR

    monkeypatch.setattr(LR, "detect_machine", lambda refresh=False: LR.MachineInfo(False, "test: CPU only"))
    monkeypatch.setattr(LR, "detect_openmm_machine",
                        lambda *a, **k: LR.MachineInfo(False, "test: CPU only", engine="openmm"))


def test_stepper_check_apply_and_write_and_run(tmp_path, monkeypatch):
    _cpu_machine(monkeypatch)
    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        assert w.simulate_dock.isVisible() and p.isVisible() and w.run_md_btn.isVisible()
        assert set(p.steps.sections) == {"system", "forcefield", "protocol", "engine", "review", "runs"}
        p.set_molecule(C6F14, "C6F14")
        assert "C6F14" in p.sec_system.summary.text() and "40 Å lateral" in p.sec_system.summary.text()
        # the protocol's stages follow the form without typing
        stages = [p.stage_tree.topLevelItem(i).text(1) for i in range(p.stage_tree.topLevelItemCount())]
        assert stages[0] == "minimize" and stages[-1] == "nvt"
        p.production_ns.setValue(5.0)
        assert "2 + 5 ns" in p.sec_protocol.summary.text()
        p.steps.open("protocol")
        _shot(p, tmp_path / "03_protocol.png")
        # Check typing (a worker thread)
        p.steps.open("forcefield")
        p.check_typing()
        assert _wait(app, lambda: not p.busy)
        assert "✓" in p.type_status.text() and "geometric mixing" in p.mixing.text()
        _shot(p, tmp_path / "02_forcefield.png")
        # Check with too little vacuum: a warning with an Apply
        _select(p.engine_box, "lammps")
        p.vacuum.setValue(20.0)
        p.steps.open("review")
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert p.review.warnings and not p.review.errors and "warning" in p.review_status.text()
        assert "Recommended for this setup" in p.lr_text.text()
        item = next(p.findings.topLevelItem(i) for i in range(p.findings.topLevelItemCount())
                    if "vacuum" in p.findings.topLevelItem(i).text(1))
        p.findings.setCurrentItem(item)
        assert p.apply_btn.isEnabled() and "Vacuum 40" in p.apply_btn.text()
        _shot(p, tmp_path / "05_review.png")
        assert p.apply_fix()
        assert p.vacuum.value() == 40.0
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.warnings and p.write_btn.isEnabled()
        # Write and run: the folder is written on a worker thread and submitted as an MD job
        started = []
        w.job_queue.md_start = lambda job: started.append(job.output_dir) or None
        w.job_queue.md_status = lambda folder: {"state": "written", "segments": [], "alive": True}
        _select(p.packing, "lattice")
        p.write_folder(run=True)
        assert _wait(app, lambda: not p.busy and bool(started), 300)
        folder = Path(started[0])
        assert (folder / "run.json").is_file() and folder.parent == tmp_path / "runs"
        meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
        assert meta["config"]["vacuum"] == 40.0 and meta["config"]["production_ns"] == 5.0
        assert meta["config"]["engine"] == "lammps" and meta["packing"] == "lattice"
        job = next(j for j in w.job_queue.jobs if j.is_md)
        assert job.output_dir == folder and p.selected_run() == str(folder) and p.sec_runs.is_open()
        assert w.jobs_dock.isVisible()
        _shot(p, tmp_path / "06_runs.png")
        _shot(w, tmp_path / "07_window.png")
    finally:
        _close(app, w)


def _select(box, data):
    i = box.findData(data)
    assert i >= 0, data
    box.setCurrentIndex(i)


def test_an_error_blocks_the_folder_and_apply_fixes_it(tmp_path):
    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("CCCCCC", "hexane")
        _select(p.engine_box, "lammps")
        _select(p.size_box, "custom")
        p.lateral.setValue(24.0)
        _select(p.lr_box, "ewald")
        p.cutoff_on.setChecked(True)
        p.cutoff.setValue(12.0)
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert p.review.errors and not p.write_btn.isEnabled() and not p.write_run_btn.isEnabled()
        assert "cannot be written" in p.review_status.text() and p.sec_review.status.text() == "✗"
        item = next(p.findings.topLevelItem(i) for i in range(p.findings.topLevelItemCount())
                    if "lateral edge" in p.findings.topLevelItem(i).text(1))
        p.findings.setCurrentItem(item)
        assert p.apply_fix()
        assert p.lateral.value() >= 26.0
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and p.write_btn.isEnabled()
        # a change after the check: the review is dropped until the next Check
        p.temperature.setValue(300.0)
        assert p.review is None and "Changed" in p.review_status.text()
    finally:
        _close(app, w)


def test_runs_step_lists_plots_and_pauses(tmp_path, monkeypatch):
    from quantabench.md import sim
    from quantabench.md import supervisor as SV

    app = _app()
    folder = tmp_path / "runs" / "study" / "r1"
    folder.mkdir(parents=True)
    run = sim.Run("liquid-slab", name="r1", state="paused")
    run.protocol = sim.Protocol("liquid-slab", "Liquid slab", [
        sim.Part("bulk", "in.bulk", "log.bulk", stages=[sim.Stage("npt", "npt", 0, 2000, 1.0)])])
    run.segments = [sim.Segment(1, "bulk", log="log.bulk", status="paused")]
    run.save(folder)
    (folder / "log.bulk").write_text("Step Time Temp Press PotEng KinEng TotEng Density Lx Ly Lz\n"
                                     "0 0 280 1 -10 5 -5 1.60 40 40 100\n1000 1000 296 1 -10 5 -5 1.65 40 40 99\n",
                                     encoding="utf-8")
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.steps.open("runs")
        assert _wait(app, lambda: p.run_box.count() == 1, 30)
        assert p.selected_run() == str(folder) and "paused" in p.run_status.text()
        assert p.plot is None or p.plot_points == 2
        _select(p.plot_box, "Density")
        assert p.run_btn.text() == "Resume" and p.run_btn.isEnabled() and not p.pause_btn.isEnabled()
        assert not p.sigma_btn.isEnabled()                       # no slab outputs yet
        pauses = []
        monkeypatch.setattr(SV, "request_pause", lambda f, now=False: pauses.append((str(f), now)) or "Pausing")
        assert p.pause_selected(now=True) and pauses == [(str(folder), True)]   # no job: straight to the folder
        submitted = []
        w.job_queue.md_start = lambda job: submitted.append((job.output_dir, job.md_resume)) or None
        w.job_queue.md_status = lambda f: {"state": "paused", "segments": [{}], "alive": True}
        monkeypatch.setattr("quantabench.gui.job_monitor.preflight_findings", lambda f: None)
        job = p.run_selected()
        assert job is not None and submitted and submitted[0][1] is True        # a resume
        assert p.run_selected() is None                                          # already a job
    finally:
        _close(app, w)


def test_surface_kind_and_reattach(tmp_path):
    import psutil

    from quantabench.gui import simulate_panel as SP
    from quantabench.md import sim
    from quantabench.md import supervisor as SV

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        _select(p.kind, "surface")
        assert p.surface_box.isVisible() and not p.sec_system.isVisible() and p.sec_runs.isVisible()
        _select(p.kind, "liquid-slab")
        assert not p.surface_box.isVisible() and p.sec_system.isVisible()
        # a run whose supervisor runs on this computer (this process holds its lock): the window follows it
        folder = tmp_path / "runs" / "live"
        folder.mkdir()
        sim.Run("liquid-slab", name="live", state="running").save(folder)
        (folder / sim.LOCK_FILE).write_text(json.dumps({"pid": os.getpid(), "machine": SV.machine_name(),
                                                        "create_time": psutil.Process().create_time()}),
                                            encoding="utf-8")
        w.job_queue.md_status = lambda f: {"state": "running", "segments": [], "alive": True}
        got = SP.reattach(w, wait=True)
        assert got == [folder]
        job = next(j for j in w.job_queue.jobs if j.is_md)
        assert job.output_dir == folder and job.md_resume and job.md_proc is None      # followed, not started
        assert SP.reattach(w, wait=True) == []                                          # once
        (folder / sim.LOCK_FILE).unlink()
    finally:
        _close(app, w)


def test_the_perfluoroether_torsions_are_a_choice_of_the_form(tmp_path):
    """FF-1g: the torsion set of ``--ether-torsions`` is read, restored, typed again on a change, and off for a force field without it."""
    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        assert [p.ether_box.itemData(i) for i in range(p.ether_box.count())] == ["", "black2017", "refit2026"]
        p.set_molecule("FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F", "ether")
        assert p.read_form().ether_torsions == "" and "refit for perfluoroethers" in p.ether_box.currentText()
        before = p._key(p.read_form())
        for name, want in (("", "refit2026"), ("black2017", "black2017"), ("refit2026", "refit2026")):
            _select(p.ether_box, name)
            ch = p.read_form()
            assert ch.ether_torsions == name and (p._key(ch) != before) == bool(name)
            p.check_typing()
            assert _wait(app, lambda: not p.busy)
            assert "✓" in p.type_status.text() and p.typed.tm.options["ether_torsions"] == want
        _select(p.ff_box, "gaff2")
        assert not p.ether_box.isEnabled() and p.read_form().torsion_options()["ether_torsions"] is None
        for ff in ("oplsaa-pf", "oplsaa-any"):
            _select(p.ff_box, ff)
            assert p.ether_box.isEnabled(), ff
    finally:
        _close(app, w)


def test_setup_templates_fill_the_form(tmp_path):
    """SIM-2: the Protocol step's templates: planned ones listed but not selectable, the validated recipe fills the
    force field, engine, long range and packing, the 2 fs one is refused for a molecule with hydrogen, the rigid pull
    opens the surface kind."""
    from quantabench.md import templates as T

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        box = p.template_box
        assert box.count() == len(T.TEMPLATES)
        model = box.model()
        for i, t in enumerate(T.TEMPLATES):
            assert box.itemData(i) == t.key and model.item(i).isEnabled() == t.ready
        assert "Box size" in p.template_info.text()                       # the default template's help
        p.set_molecule("CCCCCC", "hexane")
        _select(box, "liquid-slab-2fs")
        assert box.currentData() == "liquid-slab" and "hydrogen" in p.template_help.text()   # refused, reverted
        p.set_molecule(C6F14, "C6F14")
        _select(box, "liquid-slab-validated")
        ch = p.read_form()
        assert (ch.ff, ch.engine, ch.long_range, ch.cutoff, ch.packing) == ("oplsaa-pf", "openmm", "ewald", 12.0,
                                                                          "lattice")
        assert p.cutoff_on.isChecked() and "validated" in p.sec_protocol.summary.text()
        _select(box, "liquid-slab-2fs")
        assert p.read_form().timestep == 2.0 and p.timestep_box.currentData() == 2.0
        stages = [p.stage_tree.topLevelItem(i).text(2) for i in range(p.stage_tree.topLevelItemCount())]
        assert any("at 1 fs" in s for s in stages)                         # the warm-up at half the time step
        p.steps.open("protocol")
        _shot(p, tmp_path / "templates.png")
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and p.review.config.timestep == 2.0
        # MTS-2: 4/2 fs by default without hydrogen at 2 fs, said in the review; the Protocol step turns it off
        assert p.review.config.mts_every == 2 and p.review.config.mts_source == "default"
        assert any(line.startswith("multiple time stepping: 4/2 fs") for line in p.review.lines())
        assert p.mts_box.isVisibleTo(p) or p.protocol_form.isRowVisible(p.mts_box)
        _select(p.mts_box, "off")
        ch = p.read_form()
        assert (ch.mts_every, ch.mts_source) == (1, "set")
        p.set_form(ch)
        assert p.mts_box.currentData() == "off"
        _select(p.mts_box, "")
        assert p.read_form().mts_source == ""
        # a 2 fs time step chosen by hand with hydrogen: said at once, and the review refuses it
        p.set_molecule("CCCCCC", "hexane")
        assert "hydrogen" in p.template_help.text()
        _select(box, "rigid-pull")
        assert p.kind.currentData() == "surface" and box.currentData() == "liquid-slab-2fs"
    finally:
        _close(app, w)


def test_bulk_liquid_kind_sets_up_checks_writes_and_reports(tmp_path):
    """SIM-2: Set up > Bulk liquid (or its template) shows the bulk's rows only, reviews and writes an md.bulk folder,
    and the Runs step's button gives its properties."""
    from test_md_bulk import _fake_run

    from quantabench.md import sim

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("CCCCCC", "hexane")
        _select(p.engine_box, "lammps")
        _select(p.kind, "bulk-liquid")
        ch = p.read_form()
        assert ch.kind == "bulk-liquid" and p.template_box.currentData() == "bulk-liquid"
        assert (ch.bulk_ns, ch.production_ns, ch.gas, ch.gas_ns) == (0.5, 5.0, True, 1.0)
        assert not p.system_form.isRowVisible(p.vacuum) and not p.protocol_form.isRowVisible(p.settle_ns)
        assert p.protocol_form.isRowVisible(p.gas_row)
        assert p.protocol_form.labelForField(p.bulk_ns).text() == "Equilibration"
        parts = [p.stage_tree.topLevelItem(i).text(0) for i in range(p.stage_tree.topLevelItemCount())]
        assert parts[0] == "bulk" and parts[-1] == "gas"
        assert "gas 1 ns" in p.sec_protocol.summary.text() and "vacuum" not in p.sec_system.summary.text()
        p.steps.open("protocol")
        _shot(p, tmp_path / "bulk_protocol.png")
        p.engine_box.setCurrentIndex(p.engine_box.findData("lammps"))
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and "Å cube" in p.review_text.text()
        folder = tmp_path / "bulk"
        p.folder_edit.setText(str(folder))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (folder / "run.json").is_file())
        assert sim.Run.load(folder).template == "bulk-liquid"
        assert p.selected_run() == str(folder) and p.sigma_btn.text() == "Bulk properties"
        assert not p.sigma_btn.isEnabled()                                   # nothing has run yet
        _fake_run(folder)
        p.refresh_run()
        assert p.sigma_btn.isEnabled()
        p.compute_sigma()
        assert _wait(app, lambda: not p.busy)
        assert "ΔHvap" in p.sigma_label.text() and (folder / "bulk_properties.md").is_file()
        # back to the slab: its rows, its default stage lengths
        _select(p.kind, "liquid-slab")
        ch = p.read_form()
        assert ch.kind == "liquid-slab" and (ch.bulk_ns, ch.settle_ns, ch.production_ns) == (1.0, 2.0, 10.0)
        assert p.system_form.isRowVisible(p.vacuum) and not p.protocol_form.isRowVisible(p.gas_row)
        assert p.template_box.currentData() == "liquid-slab"
    finally:
        _close(app, w)


def test_measured_values_are_looked_up_on_request(tmp_path):
    """The box in the Protocol step (DATA-1b): in the choices, back into the form, and not for a film on water."""
    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        assert p.read_form().refs == "" and not p.refs_on.isChecked()
        p.refs_on.setChecked(True)
        ch = p.read_form()
        assert ch.refs == "measured"
        p.refs_on.setChecked(False)
        p.set_form(ch)
        assert p.refs_on.isChecked()
        _select(p.kind, "water-slab")
        app.processEvents()
        assert not p.protocol_form.isRowVisible(p.refs_on)
        _select(p.kind, "bulk-liquid")
        assert p.protocol_form.isRowVisible(p.refs_on)
    finally:
        _close(app, w)


def test_water_beside_another_liquid_kind(tmp_path):
    """SIM-6: the molecule becomes the liquid beside the water: no film rows, its thickness and density instead of a vacuum."""
    from quantabench.md import sim
    from quantabench.md.liquid import read_setup

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("CCCCCC", "hexane")
        _select(p.kind, "water-liquid")
        ch = p.read_form()
        assert ch.beside_water and p.template_box.currentData() == "water-liquid" and (ch.thickness, ch.vacuum) == (50.0, 40.0)
        form = p.system_form
        assert all(form.isRowVisible(r) for r in (p.water_box, p.vacuum, p.density_row)) and p.protocol_form.isRowVisible(p.refs_on)
        assert not any(form.isRowVisible(r) for r in (p.film_row, p.cation_box, p.packing, p.orientation))
        assert form.labelForField(p.vacuum).text() == "The liquid" and p.vacuum.suffix() == " Å"
        assert "40 Å beside it" in p.sec_system.summary.text() and "Å²" not in p.sec_system.summary.text()
        assert "Water and another liquid" in p.sec_protocol.summary.text()
        _select(p.size_box, "custom")
        p.lateral.setValue(26.0)
        p.thickness.setValue(20.0)
        p.vacuum.setValue(20.0)
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and "20 Å of it beyond the water" in p.review_text.text()
        p.steps.open("system")
        _shot(p, tmp_path / "pair_system.png")
        folder = tmp_path / "pair"
        p.folder_edit.setText(str(folder))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (folder / "run.json").is_file())
        assert read_setup(folder)["oil"]["name"] == "hexane" and sim.Run.load(folder).template == "water-slab"
        _select(p.kind, "water-slab")                                        # back to a film: a vacuum again
        assert form.labelForField(p.vacuum).text() == "Vacuum" and p.vacuum.suffix() == " Å per side" and form.isRowVisible(p.film_row)
    finally:
        _close(app, w)


def test_film_on_water_kind_sets_up_checks_writes_and_reports(tmp_path):
    """MD-WATER-1: Set up > Film on water shows its own rows, takes clean water without a molecule, reviews and writes an
    md.water_slab folder, and the Runs step's button gives the surface tension."""
    from test_md_water_slab import _fake_run

    from quantabench.md import sim

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "PFBS")
        _select(p.kind, "water-slab")
        ch = p.read_form()
        assert ch.on_water and p.template_box.currentData() == "water-slab"
        assert (ch.film, ch.film_area, ch.water, ch.cation) == (True, 60.0, "tip4p2005", "Na")
        assert (ch.settle_ns, ch.production_ns, ch.timestep, ch.thickness, ch.vacuum) == (2.0, 8.0, 2.0, 50.0, 40.0)
        form = p.system_form
        assert all(form.isRowVisible(r) for r in (p.film_row, p.water_box, p.cation_box, p.vacuum))
        assert not any(form.isRowVisible(r) for r in (p.density_row, p.packing, p.orientation))
        assert not p.protocol_form.isRowVisible(p.bulk_ns) and not p.engine_box.isEnabled()
        assert p.protocol_form.labelForField(p.production_ns).text() == "Production"
        assert "60 Å² each" in p.sec_system.summary.text() and "50 Å of water" in p.sec_system.summary.text()
        assert "Film on water" in p.sec_protocol.summary.text() and "OpenMM" in p.sec_engine.summary.text()
        p.steps.open("system")
        _shot(p, tmp_path / "water_system.png")
        # a small one, so that the test is quick
        _select(p.size_box, "custom")
        p.lateral.setValue(26.0)
        p.thickness.setValue(20.0)
        p.film_area.setValue(170.0)
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        text = p.review_text.text()
        assert not p.review.errors and "4 molecules on each surface, 169.0 Å² each" in text and "TIP4P/2005" in text
        folder = tmp_path / "film"
        p.folder_edit.setText(str(folder))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (folder / "run.json").is_file())
        assert sim.Run.load(folder).template == "water-slab" and p.sigma_btn.text() == "Film on water"
        # clean water needs no molecule
        p.film_on.setChecked(False)
        p.choices.smiles = ""
        p._changed()
        assert p.write_btn.isEnabled() and "clean water" in p.sec_system.summary.text() and not p.cation_box.isEnabled()
        clean = tmp_path / "clean"
        p.folder_edit.setText(str(clean))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (clean / "run.json").is_file())
        _fake_run(folder, 50.0)
        _fake_run(clean, 69.0, seed=2)
        _select(p.run_box, str(folder))
        p.refresh_run()
        assert p.sigma_btn.isEnabled()
        p.compute_sigma()
        assert _wait(app, lambda: not p.busy)
        text = p.sigma_label.text()                                          # the clean slab lies beside it
        assert "σ 50." in text or "σ 49." in text
        assert "surface pressure" in text and "Å² per molecule" in text
        _select(p.kind, "liquid-slab")
        ch = p.read_form()
        assert ch.kind == "liquid-slab" and ch.timestep == 1.0 and p.engine_box.isEnabled() and ch.vacuum == 50.0
        assert form.isRowVisible(p.packing) and not form.isRowVisible(p.film_row)
    finally:
        _close(app, w)


def test_one_molecule_through_the_surface_kind(tmp_path):
    """MD-PMF-1: the water's thickness and its model, the counter-ion, the time of a window, and OpenMM alone."""
    from quantabench.md import sim
    from quantabench.md.liquid import read_setup

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("CCO", "ethanol")
        _select(p.kind, "water-surface")
        ch = p.read_form()
        assert ch.crossing and p.template_box.currentData() == "water-surface" and ch.thickness == 40.0 and ch.molecules is None
        form = p.system_form
        assert all(form.isRowVisible(r) for r in (p.water_box, p.cation_box, p.thick_row)) and form.labelForField(p.thick_row).text() == "Water"
        assert not any(form.isRowVisible(r) for r in (p.film_row, p.solvent, p.packing, p.orientation, p.vacuum, p.size_row, p.density_row))
        assert not p.engine_box.isEnabled() and p.protocol_form.labelForField(p.production_ns).text() == "Each window"
        assert "through the surface of 40 Å of TIP4P/2005 water" in p.sec_system.summary.text() and p.stage_tree.topLevelItemCount() == 3 + 19
        assert form.isRowVisible(p.copies_box) and ch.copies == 1
        _select(p.copies_box, 4)
        assert p.read_form().copies == 4 and p.stage_tree.topLevelItemCount() == 3 + 5       # four copies share the depths
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and "5 windows of 2 ns" in p.review_text.text()
        _select(p.copies_box, 1)
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None and "19 windows of 2 ns" in p.review_text.text())
        assert not p.review.errors
        p.steps.open("system")
        _shot(p, tmp_path / "water_surface_system.png")
        folder = tmp_path / "surf"
        p.folder_edit.setText(str(folder))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (folder / "run.json").is_file())
        assert read_setup(folder)["kind"] == "water-surface" and sim.Run.load(folder).template == "water-surface"
        _select(p.kind, "liquid-slab")
        assert form.isRowVisible(p.size_row) and p.engine_box.isEnabled() and not form.isRowVisible(p.cation_box)
        assert not form.isRowVisible(p.copies_box)
    finally:
        _close(app, w)


def test_one_molecule_in_a_liquid_kind(tmp_path):
    """MD-FEP-1: the liquid around the molecule, the time of a window, and OpenMM alone."""
    from quantabench.md import sim
    from quantabench.md.liquid import read_setup

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.set_molecule("CCO", "ethanol")
        _select(p.kind, "solvation")
        ch = p.read_form()
        assert ch.solvated and p.template_box.currentData() == "solvation" and ch.solvent == "" and ch.timestep == 2.0
        form = p.system_form
        assert form.isRowVisible(p.solvent) and form.isRowVisible(p.water_box) and p.protocol_form.isRowVisible(p.refs_on)
        assert not any(form.isRowVisible(r) for r in (p.film_row, p.cation_box, p.packing, p.orientation, p.vacuum, p.size_row, p.thick_row))
        assert not p.engine_box.isEnabled() and p.protocol_form.labelForField(p.production_ns).text() == "Each window"
        assert "in TIP4P/2005 water" in p.sec_system.summary.text() and "ns in all" in p.sec_protocol.summary.text()
        assert p.stage_tree.topLevelItemCount() == 3 + 18 and "⚠" not in p.template_help.text()
        p.run_review()
        assert _wait(app, lambda: not p.busy and p.review is not None)
        assert not p.review.errors and "18 windows of 1 ns" in p.review_text.text()
        p.steps.open("system")
        _shot(p, tmp_path / "solvation_system.png")
        folder = tmp_path / "solv"
        p.folder_edit.setText(str(folder))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (folder / "run.json").is_file())
        assert read_setup(folder)["solvent"]["water"] == "tip4p2005" and sim.Run.load(folder).template == "solvation"
        p.solvent.setText("CCO")
        p.solvent.editingFinished.emit()
        assert "in CCO" in p.sec_system.summary.text() and not p.water_box.isEnabled()
        _select(p.kind, "bulk-liquid")
        assert not form.isRowVisible(p.solvent) and p.engine_box.isEnabled()
    finally:
        _close(app, w)


def test_the_force_field_for_any_molecule_with_a_choice_of_charges(tmp_path, monkeypatch, opls_table):
    """``--ff oplsaa-any --ff-charges`` in the Force field step: a molecule that ``oplsaa-pf`` refuses is typed, with its grade in the label."""
    _cpu_machine(monkeypatch)
    from quantabench.md import forcefield as F
    from quantabench.md import simulate as SIM

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        _select(p.kind, "bulk-liquid")
        p.set_molecule("CC(F)(Cl)Cl", "r141b")
        assert not p.charges_box.isEnabled() and p.read_form().ff_charges == "auto"
        _select(p.ff_box, "oplsaa-any")
        assert p.charges_box.isEnabled()
        _select(p.charges_box, "mmff")
        ch = p.read_form()
        assert (ch.ff, ch.ff_charges) == ("oplsaa-any", "mmff")
        p.check_typing()
        assert _wait(app, lambda: not p.busy and p.typed is not None, 60)
        tm = p.typed.tm
        assert tm.forcefield == "oplsaa-any" and "fallbacks" in tm.label
        cli = F.type_molecule("CC(F)(Cl)Cl", "r141b", "oplsaa-any", mol=p.typed.mol, charges="mmff")
        assert list(cli.charges) == list(tm.charges)
        _select(p.ff_box, "oplsaa-pf")
        assert not p.charges_box.isEnabled()
        from dataclasses import replace

        with pytest.raises(F.ForceFieldError):                       # the others have their own charges, whatever the box says
            SIM.type_choices(replace(ch, ff="oplsaa-pf"))
    finally:
        _close(app, w)


def test_parameter_overrides_file_is_checked_typed_and_recorded(tmp_path, monkeypatch):
    """PARITY-1: ``--overrides`` in the Force field step. The file is read as the command line reads it, a wrong one says why under
    the field, and the folder records each replaced parameter as ``md bulk-liquid --overrides`` does."""
    _cpu_machine(monkeypatch)
    from quantabench.cli_md import _read_overrides
    from quantabench.md import forcefield as F

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        _select(p.kind, "bulk-liquid")
        p.set_molecule("CCCCCC", "hexane")
        assert not p.sec_ff_more.is_open() and p.read_form().overrides_file == ""        # simple use stays simple
        chain, x = [], p.type_btn
        while x not in chain:
            chain.append(x)
            x = x.nextInFocusChain()
        order = [chain.index(x) for x in (p.type_btn, p.sec_ff_more.toggle, p.overrides_edit, p.overrides_browse, p.lr_box)]
        assert order == sorted(order)                                                    # Tab goes down the step
        p.steps.open("forcefield")
        good = tmp_path / "arm.overrides.json"
        good.write_text(json.dumps({"source": "test arm", "lj": {"opls_140": {"epsilon": 0.02}}}), encoding="utf-8")
        bad = tmp_path / "bad.json"
        bad.write_text("[1, 2]", encoding="utf-8")
        assert not p.set_overrides(str(bad))                                             # the CLI's own words
        with pytest.raises(ValueError) as cli_err:
            _read_overrides(str(bad))
        assert str(cli_err.value) in p.overrides_status.text().replace("&quot;", '"') and p.sec_ff_more.is_open()
        assert not p.set_overrides(str(tmp_path / "nope.json")) and "✗" in p.overrides_status.text()
        wrong = tmp_path / "wrong.json"
        wrong.write_text(json.dumps({"lj": {"nope": {"epsilon": 1}}}), encoding="utf-8")
        assert p.set_overrides(str(wrong))                                               # reads; the molecule has no such type
        assert _wait(app, lambda: not p.busy) and "✗" in p.type_status.text() and "nope" in p.type_status.text()
        assert p.set_overrides(str(good)) and "Lennard-Jones: opls_140" in p.overrides_status.text()
        assert "test arm" in p.overrides_status.text() and p.read_form().overrides_file == str(good)
        assert _wait(app, lambda: not p.busy and p.typed is not None)
        tm = p.typed.tm
        assert tm.overrides["opls_140"]["source"] == "test arm" and tm.lj_types["opls_140"].epsilon == pytest.approx(0.02)
        cli = F.type_molecule("CCCCCC", "hexane", None, overrides=_read_overrides(str(good)))   # what the command line types
        assert cli.overrides == tm.overrides and "with overrides" in p.sec_ff.summary.text()
        _shot(p, tmp_path / "simulate_overrides.png")
        out = tmp_path / "hexane-arm"
        _select(p.engine_box, "lammps")
        p.folder_edit.setText(str(out))
        p.write_folder(run=False)
        assert _wait(app, lambda: not p.busy and (out / "run.json").is_file())
        readme = (out / "README.txt").read_text(encoding="utf-8")
        assert "Overridden parameters" in readme and "opls_140" in readme and "test arm" in readme
        rec = json.loads((out / "liquid_setup.json").read_text(encoding="utf-8"))["molecule"]["overrides"]
        assert rec["opls_140"]["epsilon"] == pytest.approx(0.02) and rec["opls_140"]["source"] == "test arm"
        good.write_text(json.dumps({"source": "second arm", "lj": {"opls_140": {"epsilon": 0.03}}}), encoding="utf-8")
        os.utime(good, ns=(time.time_ns() + 10**9, time.time_ns() + 10**9))               # the same path, edited: read again
        assert p.set_overrides(str(good)) and "second arm" in p.overrides_status.text()
        assert _wait(app, lambda: not p.busy and p.typed is not None)
        assert p.typed.tm.lj_types["opls_140"].epsilon == pytest.approx(0.03)
        p.set_overrides("")
        assert p.read_form().overrides_file == "" and p.overrides_status.text() == "" and "with overrides" not in p.sec_ff.summary.text()
    finally:
        _close(app, w)


def test_starting_shapes_and_open_stereo_reach_the_folder(tmp_path, monkeypatch):
    """PARITY-1: ``--conformers`` and ``--stereo`` in the System step, for the set-ups that pack a liquid only."""
    _cpu_machine(monkeypatch)
    from quantabench.md import simulate as SIM

    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        for kind, shown in (("liquid-slab", True), ("bulk-liquid", True), ("liquid-transport", True), ("water-slab", False), ("solvation", False)):
            _select(p.kind, kind)
            assert p.system_form.isRowVisible(p.conformers_box) is shown and p.system_form.isRowVisible(p.stereo_box) is shown, kind
        _select(p.kind, "liquid-slab")
        ch = p.read_form()
        assert (ch.conformers, ch.stereo) == ("auto", "warn")                 # the command line's own defaults
        _select(p.conformers_box, 1)
        _select(p.stereo_box, "error")
        ch = p.read_form()
        cfg = SIM.base_config(ch, "openmm")
        assert (cfg.conformers, cfg.stereo) == (1, "error")
        p.set_form(SIM.replace(ch, conformers=12, stereo="warn"))             # a number the list does not have
        assert (p.read_form().conformers, p.read_form().stereo) == (12, "warn")
    finally:
        w.close()
        app.processEvents()
