"""Viscosity and self-diffusion from a driven flow (SIM-5: ``md.transport``, ``md.transport_analysis``, ``md transport``):
the folder, the step between its parts, the analysis on synthetic series with known answers, and OpenMM's integrator."""

import json
import math
import shutil

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import live as LV
from quantabench.md import preflight as PF
from quantabench.md import sim
from quantabench.md import simulate as SIM
from quantabench.md import supervisor as SV
from quantabench.md import transport as TR
from quantabench.md import transport_analysis as A


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


def _write(tm, out, **kw):
    kw = {"packing": "lattice", "engine": "lammps", **kw}
    return TR.write_transport(tm, out, TR.TransportConfig(**kw), density_estimate=0.66)


# ------------------------------------------------------------------------------------------------- the folder
def test_folder_has_both_parts_and_their_records(hexane, tmp_path):
    s = _write(hexane, tmp_path / "h")
    assert s.box[0] == s.box[1] == 30.0 and s.box[2] / s.box[0] == pytest.approx(TR.ASPECT, rel=0.01)
    run = sim.Run.load(s.out_dir)
    assert run.template == "liquid-transport" and [p.name for p in run.protocol.parts] == ["bulk", "flow"]
    flow = run.protocol.part("flow")
    assert [x.name for x in flow.stages] == ["settle1", "flow1", "settle2", "flow2", "settle3", "flow3"]
    assert flow.last_step == 3 * 2_100_000 and flow.needs == ["flow_start.data", "ff.params"]
    text = (s.out_dir / "in.flow").read_text(encoding="utf-8")
    assert "read_data       flow_start.data" in text and text.count("accelerate/cos") == 3 and "jump SELF" not in text
    assert "variable a2             index 1.5e-07" in text and "fix_modify      nvt temp qb_cos" in text
    assert text.isascii() or "Å" in text                                       # as the slab's own inputs
    assert not PF.errors(s.findings)
    found = PF.check_engine(run, type("I", (), {"packages": ["KSPACE", "MOLECULE"], "version": "x", "path": ""})(),
                            PF.folder_inputs(s.out_dir, run))
    assert "MISC" in found[0].message and found[0].severity == "warning"


def test_a_resumed_segment_skips_what_is_done(hexane, tmp_path):
    s = _write(hexane, tmp_path / "h", accelerations=(0.01, 0.02), flow_ns=0.5)
    name = L.write_segment_input(s.out_dir, "flow", sim.Checkpoint("data", "flow.pause.data", 700_000), 3)
    text = (s.out_dir / name).read_text(encoding="utf-8")
    assert name == "in.flow.seg3" and "reset_timestep  700000" in text and "append flow.txt" in text
    for i in (1, 2):
        assert f'then "jump SELF qb_after_{i}"' in text and f"label           qb_after_{i}" in text
        assert f'then "jump SELF qb_settled_{i}"' in text and f"label           qb_settled_{i}" in text


@pytest.mark.parametrize("bad", [{"accelerations": ()}, {"accelerations": (0.01, 0.01)}, {"accelerations": (0.5,)},
                                 {"width": 20.0}, {"length": 20.0}, {"flow_ns": 0.0}, {"engine": "gromacs"}])
def test_bad_choices_are_refused(hexane, tmp_path, bad):
    with pytest.raises(ValueError):
        _write(hexane, tmp_path / "x", **bad)


def test_two_fs_keeps_the_times(hexane, tmp_path):
    tm = F.type_molecule("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "c6f14", "oplsaa")
    s = TR.write_transport(tm, tmp_path / "f", TR.TransportConfig(packing="lattice", engine="openmm", timestep=2.0),
                           density_estimate=1.67)
    st = s.flow["stages"][0]
    assert (st["settled"], st["end"], s.flow["com_every"]) == (50_000, 1_050_000, 1000) and s.flow["ns"] == 2.0
    assert sim.Run.load(s.out_dir).protocol.part("flow").ns == pytest.approx(6.3)


# ------------------------------------------------------------------------------------------------- between the parts
def _bulk_done(folder, scale=0.98):
    """The bulk part's outputs: the packed box as its last configuration, and volumes around ``scale``³ times it."""
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    run = sim.Run.load(folder)
    npt = run.protocol.part("bulk").stages[-1]
    shutil.copy(folder / "system.data", folder / "bulk_final.data")
    box = np.array(meta["box_packed_A"])
    rng = np.random.default_rng(1)
    v = float(np.prod(box)) * scale**3 * (1 + 0.002 * rng.normal(size=1500))
    v[:500] *= 1.05                                                             # the equilibration, to be dropped
    steps = npt.start + 1000 * np.arange(1, 1501)
    (folder / "bulk_density.txt").write_text("# a\n# b\n" + "".join(
        f"{s} 0.6 {x:.8g} 1 1 1 -100\n" for s, x in zip(steps, v)), encoding="utf-8")
    return box, float(v[500:].mean())


def test_the_flow_starts_at_the_mean_volume(hexane, tmp_path):
    from quantabench.md import openmm_engine as OE

    s = _write(hexane, tmp_path / "h")
    with pytest.raises(TR.TransportError, match="has not finished"):
        TR.write_flow_start(s.out_dir)
    box, mean = _bulk_done(s.out_dir)
    assert "starts at the bulk's mean volume" in TR.prepare(s.out_dir, "flow")
    assert TR.prepare(s.out_dir, "flow") == "" and TR.prepare(s.out_dir, "bulk") == ""
    rec = json.loads((s.out_dir / "flow_box.json").read_text(encoding="utf-8"))
    assert np.prod(rec["box_A"]) == pytest.approx(mean, rel=1e-6) and rec["rows"] == 1000
    a, b = (OE.load_model(s.out_dir / n, s.out_dir / "ff.params") for n in ("bulk_final.data", "flow_start.data"))
    assert np.allclose(b.box_len, rec["box_A"], atol=1e-5)
    i, j, _t = a.bonds[0]                                                       # molecules moved as wholes
    d = [np.linalg.norm(m.positions[i] - m.positions[j]) for m in (a, b)]
    assert d[0] == pytest.approx(d[1], abs=1e-4)


def test_the_supervisor_prepares_the_part(hexane, tmp_path):
    s = _write(hexane, tmp_path / "h")
    sup = SV.Supervisor(s.out_dir)
    run = sim.Run.load(s.out_dir)
    with pytest.raises(sim.RunError, match="has not finished"):
        sup._prepare(run, run.protocol.part("flow"))
    _bulk_done(s.out_dir)
    sup._prepare(run, run.protocol.part("flow"))
    assert (s.out_dir / "flow_start.data").is_file()


# ------------------------------------------------------------------------------------------------- the box's effect
def test_image_correction():
    assert np.allclose(TR.image_correction((1, 1, 1)), 2.837297, atol=2e-6)     # Yeh and Hummer's constant
    assert np.allclose(TR.image_correction((25.0, 25.0, 25.0)) * 25.0, 2.837297, atol=2e-6)
    x, y, z = TR.image_correction((1, 1, TR.ASPECT))                            # Vögele and Hummer's magic ratio
    assert abs(x) < 1e-6 and abs(y) < 1e-6 and z == pytest.approx(2.925196, abs=1e-5)
    assert TR.image_correction((1, 1, 4))[0] < 0                                # beyond it the images speed x and y up


# ------------------------------------------------------------------------------------------------- the analysis
def _fake_flow(folder, eta=0.30, d=4.0, thinning=0.0, seed=2, noise=0.05, t=298.15):
    """``flow.txt`` and ``molecule_yz.txt`` of a liquid with a set viscosity (mPa·s) and diffusion coefficient
    (1e-9 m²/s) in the box; ``thinning``: the relative drop of the viscosity at 0.02 nm/ps²."""
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    box = json.loads((folder / "flow_box.json").read_text(encoding="utf-8"))
    rng = np.random.default_rng(seed)
    flow, n = meta["flow"], meta["n_molecules"]
    k = 2 * math.pi / (box["box_A"][2] * 1e-10)
    rows, frames, at = [], [], rng.uniform(0, 30, size=(n, 2))
    var = 2 * d * 0.1 * flow["com_every"] * 1e-3                                # Å² per frame and direction
    for s in flow["stages"]:
        a = s["acceleration_nm_ps2"]
        e = eta * (1 - thinning * (a / 0.02) ** 2) * 1e-3
        v = a * 1e15 * box["density_g_cm3"] * 1e3 / (e * k * k) * 1e-5          # Å/fs
        steps = np.arange(s["start"] + 100, s["end"] + 1, 100)
        ramp = 1 - np.exp(-(steps - s["start"]) / 4000.0)
        rows += [f"{i} {x:.8g} {t + rng.normal():.5g}\n" for i, x in zip(
            steps, v * ramp * (1 + noise * rng.normal(size=len(steps))))]
        for step in range(s["start"] + flow["com_every"], s["end"] + 1, flow["com_every"]):
            at = at + rng.normal(size=(n, 2)) * math.sqrt(var)
            frames.append(f"{step} {n}\n" + "".join(f"{i} {y:.4f} {z:.4f}\n" for i, (y, z) in enumerate(at, 1)))
    (folder / "flow.txt").write_text("# a\n# b\n" + "".join(rows), encoding="utf-8")
    (folder / "molecule_yz.txt").write_text("# a\n# b\n# c\n" + "".join(frames) + "99999999 5\n1 2.0", encoding="utf-8")


@pytest.fixture
def done(hexane, tmp_path):
    s = _write(hexane, tmp_path / "h", flow_ns=0.6, reference_viscosity=0.297, reference_diffusion=4.2,
               reference_note="handbook")
    _bulk_done(s.out_dir)
    TR.write_flow_start(s.out_dir)
    return s.out_dir


def test_properties_come_back_from_a_synthetic_run(done, capsys):
    with pytest.raises(A.TransportAnalysisError, match="has not run yet"):
        A.analyze(done)
    _fake_flow(done)
    r = A.analyze(done)
    e, d = r["viscosity"], r["diffusion"]
    assert e["how"] == "mean" and e["eta_mPa_s"] == pytest.approx(0.30, abs=0.002) and 0 < e["eta_se"] < 0.002
    assert d["box_y"] == pytest.approx(4.0, abs=0.25) and d["box_z"] == pytest.approx(4.0, abs=0.25)
    assert abs(d["correction_y"]) < 1e-3                                        # the magic ratio
    want = A.KB * 298.15 / (6 * math.pi * e["eta_mPa_s"] * 1e-3) * 2.925196 / (r["box_A"][0] * 1e-10) * 1e9
    assert d["correction_z"] == pytest.approx(want, rel=1e-3)
    assert d["D_1e9_m2_s"] == pytest.approx(0.5 * (d["box_y"] + d["box_z"] + want), rel=1e-3) and not r["notes"]
    assert r["reference"]["viscosity"]["percent"] == pytest.approx(100 * (e["eta_mPa_s"] / 0.297 - 1))
    assert cli.main(["md", "transport-properties", str(done)]) == 0
    out = capsys.readouterr().out
    assert "| Viscosity (mPa·s) | 0.3" in out and "agree within their errors" in out
    assert "given 0.297" in out and "are reference values given at set-up, not looked up: handbook." in out
    assert json.loads((done / "transport_properties.json").read_text(encoding="utf-8"))["viscosity"]["how"] == "mean"
    assert SIM.folder_kind(done) == "liquid-transport" and SIM.ANALYSES["liquid-transport"].has_outputs(done)
    assert "viscosity 0.3" in SIM.transport_line(r) and "self-diffusion" in SIM.transport_line(r)


def test_a_flow_that_thins_the_liquid_is_extrapolated(done):
    _fake_flow(done, thinning=0.2)
    r = A.analyze(done)
    e = r["viscosity"]
    assert e["how"] == "extrapolated" and e["eta_mPa_s"] == pytest.approx(0.30, abs=0.004) and e["mean_mPa_s"] < 0.28
    assert any("zero acceleration" in n for n in r["notes"]) and "the extrapolated one counts" in A.format_report(r)


def test_molecules_that_stay_put_and_a_hot_liquid_are_said(done):
    _fake_flow(done, d=0.01, t=310.0)
    r = A.analyze(done)
    assert any("own diameter" in n for n in r["notes"]) and any("heated the liquid" in n for n in r["notes"])


def test_combine_and_msd():
    c = A.combine([0.01], [0.3], [0.01])
    assert c["how"] == "one acceleration" and c["eta_mPa_s"] == 0.3
    c = A.combine([0.01, 0.02], [0.30, 0.33], [0.01, 0.01])                     # 2.1 sigma apart: widened, or the line
    assert c["how"] == "extrapolated" or c["eta_se"] > 0.0099
    x = np.random.default_rng(0).normal(size=(40, 3)).cumsum(axis=0)
    direct = np.array([((x[lag:] - x[:40 - lag]) ** 2).mean(axis=0) for lag in range(40)])
    assert np.allclose(A.msd(x), direct, atol=1e-9)
    assert A.viscosity(0.01, 7.0e-4, 0.655, 84.0) == pytest.approx(0.01e15 * 655 / (70.0 * (2 * math.pi / 84e-10) ** 2) * 1e3)


def test_the_write_up_covers_it(done):
    from quantabench.md import write_up as W

    _fake_flow(done)
    A.write_report(done, A.analyze(done))
    w = W.write_up([done])
    text = w.text()
    for part in ("A = 0.01, 0.015 and 0.02 nm/ps^2 one after the other, 100 ps to settle and 0.6 ns of production each",
                 "0.5 ns to equilibrate and 1 ns for its mean volume", "η = Aρ/(Vk^2)", "so the mean over the accelerations",
                 "corrected for the periodic images", "the thermostat saw the velocities without the flow"):
        assert part in text, part
    assert w.rows[0]["viscosity"] == pytest.approx(0.30, abs=0.003) and "Viscosity (mPa·s)" in W.table_markdown(w.rows)
    assert {"10.1063/1.1421362", "10.1021/jp0477147"} <= {r.key for r in w.references}
    tex = W.write_up([done], cite="latex").text()
    assert "$\\eta = A\\rho/(Vk^2)$" in tex and "$A\\cos(2\\pi z/L_z)$" in tex


def test_live_viscosity(done):
    assert "viscosity" not in LV.Reader(done).read()
    _fake_flow(done)
    r = LV.Reader(done).read()
    v = r["viscosity"]
    assert next(iter(r)) == "viscosity" and len(v.x) == 18 and v.reference == 0.297
    assert v.mean[-1] == pytest.approx(0.30, abs=0.003) and v.text.startswith("viscosity so far 0.3")


# ------------------------------------------------------------------------------------------------- the panel's choices
def test_the_template_writes_a_folder(hexane, tmp_path):
    from quantabench.md import templates as T

    ch = T.apply("liquid-transport", SIM.SlabChoices(smiles="CCCCCC", name="hexane", engine="lammps", packing="lattice"))
    ch = SIM.replace(ch, engine="lammps", viscosity_ref=0.297)
    assert ch.transport and ch.uniform and not ch.bulk and ch.total_ns == pytest.approx(7.8)
    rows = SIM.bulk_stage_rows(ch)
    assert [r["stage"] for r in rows if r["part"] == "flow"][:2] == ["settle1", "flow1"]
    rv = SIM.review(ch, estimate=False)
    assert not rv.errors and "a flow at 0.01, 0.015, 0.02 nm/ps²" in "\n".join(rv.lines())
    s = SIM.write(ch, tmp_path / "t", rv.typed)
    meta = json.loads((s.out_dir / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["kind"] == "liquid-transport" and meta["references"]["viscosity_mPa_s"] == 0.297
    with pytest.raises(ValueError, match="numbers separated by commas"):
        SIM.replace(ch, accelerations="fast").acceleration_values()


def test_cli_writes_a_folder(tmp_path, capsys):
    out = tmp_path / "e"
    assert cli.main(["md", "transport", "--smiles", "CC", "--name", "ethane", "--temperature", "184", "--engine", "lammps",
                     "--packing", "lattice", "--accelerations", "0.02,0.04", "--flow-ns", "1", "-o", str(out)]) == 0
    text = capsys.readouterr().out
    assert "Flow: 0.02, 0.04 nm/ps2, 100 ps + 1 ns each" in text and "md transport-properties" in text
    assert "Not by hand" in (out / "README.txt").read_text(encoding="utf-8")
    assert cli.main(["md", "transport-properties", str(out)]) == 1
    assert cli.main(["md", "transport", "--smiles", "CC", "--accelerations", "3", "-o", str(tmp_path / "x")]) == 2


# ------------------------------------------------------------------------------------------------- OpenMM
def test_openmm_flow_integrator_drives_and_thermostats():
    mm = pytest.importorskip("openmm")
    from quantabench.md import openmm_engine as OE

    n, m, lz, t = 3000, 40.0, 5.0, 300.0
    s = mm.System()                                       # an ideal gas: nothing brakes the flow, so V = A t
    s.setDefaultPeriodicBoxVectors((3, 0, 0), (0, 3, 0), (0, 0, lz))
    nb = mm.NonbondedForce()
    nb.setNonbondedMethod(nb.CutoffPeriodic)
    nb.setCutoffDistance(1.0)
    for _ in range(n):
        s.addParticle(m)
        nb.addParticle(0.0, 0.1, 0.0)
    s.addForce(nb)
    it = OE.flow_integrator(t, 0.05, 0.002, lz, 3 * n, n * m)
    it.setRandomNumberSeed(3)
    c = mm.Context(s, it, mm.Platform.getPlatformByName("CPU"))
    rng = np.random.default_rng(4)
    c.setPositions(rng.uniform(0, 3, size=(n, 3)) * [1, 1, lz / 3])
    c.setVelocities(rng.normal(size=(n, 3)) * math.sqrt(0.00831446 * 150.0 / m))                  # half as warm as asked
    it.step(200)
    v0, _ = it.take()
    it.step(OE.FLOW_EVERY)
    v0, warm = it.take()
    assert warm == pytest.approx(t, rel=0.05)
    it.setAcceleration(5.0)                               # nm/ps², strong enough to stand out of the noise
    it.step(100)
    it.take()
    it.step(OE.FLOW_EVERY)
    v, temp = it.take()
    # the free flow is carried off along z meanwhile: exp(-(k v_z t)²/2) at most, small over 0.2 ps
    assert v - v0 == pytest.approx(5.0 * 0.002 * (100 + OE.FLOW_EVERY), rel=0.1)
    assert temp == pytest.approx(t, rel=0.05) and math.isnan(it.take()[0])
    assert it.getTemperature() == t
