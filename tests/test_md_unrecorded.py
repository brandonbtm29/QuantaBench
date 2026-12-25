"""A run folder that has results but no segment in run.json (the engine was started by hand, or run.json was replaced): ``md run`` and
``md resume`` must never start it again over its results. Every MD template goes through the same code of the supervisor; the folders here
are real ones with made-up outputs and checkpoints, and the last test stops a real OpenMM run and resumes it."""

import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from test_md_sim import restart_bytes, tiny_config

from quantabench import cli
from quantabench.md import dcd, sim
from quantabench.md import openmm_run as OR
from quantabench.md import supervisor as SV


def _hexane():
    from quantabench.md import forcefield as F

    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


def slab(out, engine="lammps"):
    from quantabench.md import liquid as L

    L.write_liquid_slab(_hexane(), out, tiny_config(engine=engine), density_estimate=0.66)


def bulk(out):
    from quantabench.md import bulk as B

    B.write_bulk_liquid(_hexane(), out, B.BulkLiquidConfig(packing="lattice", engine="lammps"), density_estimate=0.66)


def viscosity(out):
    from quantabench.md import transport as TR

    TR.write_transport(_hexane(), out, TR.TransportConfig(packing="lattice", engine="lammps"), density_estimate=0.66)


def solvation(out, **kw):
    from quantabench.md import solvation as S

    choices = {"cutoff": 8.0, "edge": 21.0, "window_ns": 0.01, "settle_ps": 2.0, "equil_ns": 0.002, "sample_ps": 0.1, "elec_steps": 2,
               "vdw_steps": 4, "water": "tip3p", **kw}
    return S.write_solvation(S.type_solute("C"), S.water_solvent("tip3p"), out, S.SolvationConfig(**choices))


def to_the_surface(out):
    from quantabench.md import water_surface as WS
    from quantabench.md.water_slab import type_film

    WS.write_water_surface(type_film("CCO"), out, WS.SurfaceConfig(cutoff=8.0, lateral=18.0, thickness=24.0, depth=9.0, height=8.0, vacuum=8.0,
                                                                   window_ns=0.2, settle_ps=2.0, equil_ns=0.002, warmup_ps=0.4, water="tip3p"))


def film_on_water(out):
    from quantabench.md import water_slab as WS

    WS.write_water_slab(WS.type_film("CCCCO"), out, WS.WaterSlabConfig(lateral=26, thickness=20, per_side=4), force=True)


def liquid_on_water(out):
    from quantabench.md import water_slab as WS

    WS.write_water_slab(None, out, WS.WaterSlabConfig(lateral=26, thickness=20, oil_thickness=20), oil=WS.type_oil("CCCCCC", density=0.66), force=True)


TEMPLATES = {"slab": slab, "slab with OpenMM": lambda out: slab(out, "openmm"), "bulk": bulk, "viscosity": viscosity, "solvation": solvation,
             "to the surface": to_the_surface, "film on water": film_on_water, "liquid-liquid": liquid_on_water}


def state_xml(step: int) -> str:
    return f'<?xml version="1.0" ?>\n<State openmmVersion="8.6" stepCount="{step}" time="1" type="State" version="1">\n</State>\n'


def make_rows(path: Path, kind: str, steps) -> None:
    """An output file of ``kind`` with a row (block, frame) at each of ``steps``."""
    if kind == "dcd":
        steps = list(steps)
        w = dcd.DCDWriter(path, 2, steps[1] - steps[0], 0.001)
        for s in steps:
            w.write(s, np.zeros((2, 3)), (10.0, 10.0, 10.0))
        return
    block = {"ave/time": "{s} 1.0\n", "ave/chunk": "{s} 2 10\n 1 0.5 1.0\n 2 1.5 1.0\n",
             "dump": "ITEM: TIMESTEP\n{s}\nITEM: NUMBER OF ATOMS\n1\nITEM: ATOMS id x\n1 0.0\n"}[kind]
    path.write_text("# made up\n" + "".join(block.format(s=s) for s in steps), encoding="utf-8")


def fake_results(folder: Path, part: sim.Part, engine: str, reach: int, checkpoint: int) -> list[Path]:
    """Outputs of ``part`` up to step ``reach`` and a checkpoint at ``checkpoint``, as a run leaves them that was started by hand."""
    made = []
    for o in part.outputs:
        if o.kind == "print":
            continue
        every = max(int(o.every or 0), 1)
        first = part.first_step + every
        if first > reach:
            continue
        make_rows(folder / o.name, o.kind, range(first, reach + 1, every))
        made.append(folder / o.name)
    if engine == "openmm":
        made.append(folder / OR.state_files(part.name)[0])
        made[-1].write_text(state_xml(checkpoint), encoding="utf-8")
    else:
        made.append(folder / part.restart_files[0])
        made[-1].write_bytes(restart_bytes(checkpoint))
    return made


def test_how_far_an_output_goes(tmp_path):
    for kind in ("ave/time", "ave/chunk", "dump", "dcd"):
        p = tmp_path / kind.replace("/", "_")
        make_rows(p, kind, range(100, 1001, 100))
        assert sim.output_reach(p, kind) == (10, 1000, 100), kind
        assert sim.cut_at(p, kind, 600, keep_step=True) == 4 and sim.output_reach(p, kind) == (6, 600, 100)
    make_rows(tmp_path / "one", "ave/time", [50])
    assert sim.output_reach(tmp_path / "one", "ave/time") == (1, 50, 0)
    assert sim.output_reach(tmp_path / "none", "ave/time") == (0, None, 0) and sim.output_reach(tmp_path / "one", "print") == (0, None, 0)
    (tmp_path / "broken.dcd").write_bytes(b"no")
    assert sim.output_reach(tmp_path / "broken.dcd", "dcd") == (0, None, 0)


@pytest.mark.parametrize("template", list(TEMPLATES))
def test_no_template_starts_again_over_results_it_has_no_record_of(template, tmp_path):
    folder = tmp_path / "run"
    TEMPLATES[template](folder)
    run = sim.Run.load(folder)
    part = run.next_part()
    assert part.resume != "rerun" and not run.segments
    sv = SV.Supervisor(folder, echo=None)
    assert sv._unrecorded_start(run, part, {}) is None                              # a folder that has not run starts as ever
    assert SV.unrecorded_results(folder, run, part) == {"outputs": {}, "checkpoints": {}} and "unrecorded" not in SV.read_status(folder)

    every = max([int(o.every or 0) for o in part.outputs if o.kind != "print"] + [1])
    span = part.last_step - part.first_step
    reach, ckpt = part.first_step + 6 * span // 10, part.first_step + span // 2
    reach -= (reach - part.first_step) % every
    made = fake_results(folder, part, run.engine, reach, ckpt)
    assert len(made) >= 2, "the template has no output that can be counted"
    before = {p: p.read_bytes() for p in made}
    st = SV.read_status(folder)
    assert st["unrecorded"]["part"] == part.name and "md resume continues" in SV.format_status(st)

    with pytest.raises(sim.RunError, match="does not record.*md resume"):           # md run: refused before anything is touched
        SV.Supervisor(folder, echo=None).run()
    assert {p: p.read_bytes() for p in made} == before and not sim.Run.load(folder).segments

    got = SV.Supervisor(folder, echo=None, resume=True)._unrecorded_start(run, part, {})       # md resume: the checkpoint that fits
    assert got.step == ckpt and got.kind == ("xml" if run.engine == "openmm" else "restart") and got.file == made[-1].name
    assert "Continuing from" in (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")

    beyond = min(part.last_step, reach + 3 * every + 1)                             # a checkpoint the outputs do not reach: not theirs
    if run.engine == "openmm":
        made[-1].write_text(state_xml(beyond), encoding="utf-8")
    else:
        made[-1].write_bytes(restart_bytes(beyond))
    before = {p: p.read_bytes() for p in made}
    with pytest.raises(sim.RunError, match="no checkpoint that fits"):
        SV.Supervisor(folder, echo=None, resume=True).run()
    assert {p: p.read_bytes() for p in made} == before and not sim.Run.load(folder).segments

    made[-1].unlink()                                                               # outputs and no checkpoint at all
    with pytest.raises(sim.RunError, match="no checkpoint that fits"):
        SV.Supervisor(folder, echo=None, resume=True).run()
    assert all(p.read_bytes() == before[p] for p in made[:-1])


def test_a_part_that_always_starts_again_is_left_alone(tmp_path):
    from ase.build import molecule

    from quantabench.build import surfaces
    from quantabench.md import lammps as M

    system = surfaces.place_on_surface(surfaces.graphite_slab(4, 3, layers=1, vacuum=15), molecule("CH4"), height=3.5)
    M.write_smd_setup(system, tmp_path, soft_steps=100, equil_steps=200, smd_steps=300, charges=np.zeros(len(system)))
    run = sim.Run.load(tmp_path)
    part = run.protocol.part("smd")
    make_rows(tmp_path / "smd.lammpstrj", "dump", range(100, 501, 100))
    assert part.resume == "rerun" and SV.Supervisor(tmp_path, echo=None)._unrecorded_start(run, part, {}) is None
    assert "unrecorded" not in SV.read_status(tmp_path)


def test_the_engine_does_not_change_under_such_results(tmp_path):
    from quantabench.md import liquid as L

    slab(tmp_path / "new")
    assert L.set_engine(tmp_path / "new", "openmm").engine == "openmm"              # a folder that has not run may still switch
    folder = tmp_path / "run"
    slab(folder)
    run = sim.Run.load(folder)
    part = run.next_part()
    fake_results(folder, part, "lammps", part.last_step // 2 // 1000 * 1000, part.last_step // 2 // 1000 * 1000)
    before = (folder / sim.RUN_FILE).read_bytes(), (folder / "liquid_setup.json").read_bytes()
    with pytest.raises(sim.RunError, match="engine can only change before the run has started"):
        L.set_engine(folder, "openmm")
    assert ((folder / sim.RUN_FILE).read_bytes(), (folder / "liquid_setup.json").read_bytes()) == before


def test_the_commands_say_it(tmp_path, capsys):
    folder = tmp_path / "run"
    solvation(folder)
    run = sim.Run.load(folder)
    part = run.next_part()
    fake_results(folder, part, "openmm", part.last_step // 2, part.last_step)       # the checkpoint is far beyond the samples
    assert cli.main(["md", "run", str(folder)]) != 0
    assert "does not record" in capsys.readouterr().err
    assert cli.main(["md", "resume", str(folder)]) != 0
    assert "no checkpoint that fits" in capsys.readouterr().err
    assert cli.main(["md", "status", str(folder)]) == 0
    assert "does not record" in capsys.readouterr().out


def test_the_queue_resumes_such_a_folder(tmp_path):
    pytest.importorskip("PySide6")
    from quantabench.gui import job_queue as Q

    folder = tmp_path / "run"
    solvation(folder)
    assert not Q.md_job(folder).md_resume
    run = sim.Run.load(folder)
    part = run.next_part()
    fake_results(folder, part, "openmm", part.last_step // 2, part.last_step // 2)
    assert Q.md_job(folder).md_resume


def test_a_real_run_that_was_started_by_hand_and_killed_goes_on(tmp_path):
    """What happened to a solvation run on 2026-12-24: the engine was started without ``md run``, the machine restarted, and ``md resume``
    would have begun at step 0 over 4,300 samples."""
    pytest.importorskip("openmm")
    from quantabench.md import solvation as S
    from quantabench.md import solvation_analysis as A

    s = solvation(tmp_path / "run", window_ns=0.002, settle_ps=0.2, equil_ns=0.0004, warmup_ps=0.4, elec_steps=1, ewald_tolerance=5e-4)
    folder = Path(s.out_dir)
    record = sim.read_json(folder / sim.RUN_FILE)
    record["protocol"]["restart_every"] = 500
    sim.write_json_atomic(folder / sim.RUN_FILE, record)
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([str(Path(SV.__file__).parents[2]), os.environ.get("PYTHONPATH", "")])}
    proc = subprocess.Popen([sys.executable, "-m", "quantabench.md.openmm_run", str(folder), "--part", "solvation", "--log", "log.solvation",
                             "--platform", "CPU", "--threads", "1"], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        end = time.time() + 600
        while time.time() < end and proc.poll() is None:
            states = [OR.xml_step(folder / n) for n in OR.state_files("solvation")]
            rows, last, _every = sim.output_reach(folder / S.SAMPLES, "ave/time")
            if any(x for x in states) and rows >= 3 and last > max(x or 0 for x in states):
                break
            time.sleep(0.2)
        assert proc.poll() is None, "the run ended before it could be killed"
        proc.kill()                                                                 # no time to write a last checkpoint
    finally:
        proc.wait()
    run = sim.Run.load(folder)
    part = run.next_part()
    assert not run.segments and part.name == "solvation"
    ckpt = max(x for x in (OR.xml_step(folder / n) for n in OR.state_files("solvation")) if x)
    rows, last, _every = sim.output_reach(folder / S.SAMPLES, "ave/time")
    assert last > ckpt and part.first_step < ckpt < part.last_step
    with pytest.raises(sim.RunError, match="does not record"):
        SV.Supervisor(folder, echo=None, threads=1).run()
    assert sim.output_reach(folder / S.SAMPLES, "ave/time")[:2] == (rows, last)

    done = SV.Supervisor(folder, echo=None, resume=True, threads=1, variant="cpu").run()
    assert done.state == "done" and len(done.segments) == 1
    seg = done.segments[0]
    assert seg.start == {"kind": "xml", "file": seg.start["file"], "step": ckpt, "unrecorded": True} and seg.status == "done"
    step, window, _volume, du = A.read_samples(folder / S.SAMPLES)
    assert (np.diff(step) > 0).all() and len(set(np.diff(step))) == 1               # one series, nothing twice, no gap
    assert step[-1] == part.last_step and len(set(window)) == du.shape[1] and A.analyze(folder).done == du.shape[1]
    assert "run.json records no segment" in (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
