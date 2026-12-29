"""md.water_surface and md.water_surface_analysis (MD-PMF-1): the folder, the analysis of samples made up from a known profile, the springs against the positions,
and a very short run."""

import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import simulate as SIM
from quantabench.md import water_surface as WS
from quantabench.md import water_surface_analysis as A
from quantabench.md.forcefield import ForceFieldError
from quantabench.md.water_slab import type_film

PFBS = "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
KT = A.KB * 298.15


def folder(tmp_path, smiles="CCO", **kw):
    choices = {"cutoff": 8.0, "lateral": 18.0, "thickness": 24.0, "depth": 9.0, "height": 8.0, "vacuum": 8.0, "window_ns": 0.2, "settle_ps": 2.0,
               "equil_ns": 0.002, "warmup_ps": 0.4, "water": "tip3p", **kw}
    return WS.write_water_surface(type_film(smiles), tmp_path / "run", WS.SurfaceConfig(**choices))


# ------------------------------------------------------------------------------------------------ the folder
def test_the_folder(tmp_path):
    s = folder(tmp_path)
    meta = json.loads((s.out_dir / "liquid_setup.json").read_text())
    w = meta["windows"]
    assert meta["kind"] == WS.KIND and [c.role for c in s.components] == ["film", "water"] and s.components[0].count == 2
    assert w["heights"] == sorted(w["heights"]) and [x["z"] for x in w["stages"]] == [[a, b] for a, b in zip(w["heights"][::-1], w["heights"], strict=True)]
    # the surface lies where the water at its density in the bulk would end, and the windows reach from 9 Å under it to 8 Å over it
    assert w["surface_A"] == pytest.approx(12.0, abs=0.7)
    assert (w["heights"][0] - w["surface_A"], w["heights"][-1] - w["surface_A"]) == pytest.approx((-9.0, 8.0), abs=1e-3)
    assert w["water_first"] == 18 and w["water_atoms"] == 3 and w["atoms"] == 9 and w["per_side"] == 1
    assert w["stages"][0]["settled"] - w["stages"][0]["start"] == 1000 and w["stages"][1]["start"] == w["stages"][0]["end"]
    run = json.loads((s.out_dir / "run.json").read_text())
    assert [p["name"] for p in run["protocol"]["parts"]] == ["surface"]
    text = (s.out_dir / "README.txt").read_text()
    assert "K_ia" in text and "log Kaw" in text and "10.1021/acs.est.3c00267" in text


def test_an_ion_stays_close_to_the_water_and_brings_its_counter_ion(tmp_path):
    s = folder(tmp_path, PFBS, cation="K")
    assert [(c.role, c.count) for c in s.components[:2]] == [("film", 2), ("ion", 2)]
    assert s.windows["heights"][-1] - s.windows["surface_A"] == pytest.approx(6.0, abs=1e-3)
    assert s.windows["water_first"] == 2 * s.components[0].tm.n_atoms + 2


@pytest.mark.parametrize("per_side", [2, 4])
def test_more_copies_share_the_heights(tmp_path, per_side):
    one, more = WS.plan(type_film(PFBS), WS.SurfaceConfig()), WS.plan(type_film(PFBS), WS.SurfaceConfig(per_side=per_side))
    w = more.meta["windows"]
    assert more.box[0] == pytest.approx(one.box[0] * math.sqrt(per_side), abs=0.1) and [c.count for c in more.components[:2]] == [2 * per_side] * 2
    assert len(w["stages"]) == math.ceil(len(one.meta["windows"]["stages"]) / per_side) and len(w["heights"]) == per_side * len(w["stages"])
    # every height once on the way down and once on the way up
    seen = np.array([s["z"] for s in w["stages"]])
    for way, sign in ((seen[:, :per_side], -1), (seen[:, per_side:], 1)):
        assert sorted(way.ravel()) == w["heights"] and (np.sign(np.diff(way, axis=0)) == sign).all()
    # the copies stand where the first window has them, and no two of them within reach of each other
    n, m = w["atoms"], WS.masses(more.components[0].tm)
    p = more.positions - (0, 0, more.box[2] / 2)
    com = np.array([np.average(p[i * n:(i + 1) * n], axis=0, weights=m) for i in range(2 * per_side)])
    z = com[:, 2] * np.repeat([1, -1], per_side)
    assert z == pytest.approx(w["stages"][0]["z"], abs=0.8)                    # the surface's place is known better once the water is there
    d = com[:, None] - com[None]
    d -= more.box * np.round(d / more.box) * (1, 1, 0)
    assert np.sort(np.sqrt((d**2).sum(-1)), axis=1)[:, 1].min() > 20


def test_the_two_copies_start_far_apart(tmp_path):
    p = WS.plan(type_film("CCO"), WS.SurfaceConfig())
    m = WS.masses(p.components[0].tm)
    z = [np.average(p.positions[i * 9:(i + 1) * 9, 2], weights=m) - p.box[2] / 2 for i in (0, 1)]
    assert z[0] == pytest.approx(20 + 14, abs=0.01) and -z[1] == pytest.approx(20 - 13, abs=0.01)
    water = p.positions[p.components[-1].first:]
    d = np.sqrt(((p.positions[9:18, None] - water[None]) ** 2).sum(-1)).min()
    assert d > 1.4 and p.box[2] / 2 - p.positions[:9, 2].max() + p.box[2] / 2 > 19


@pytest.mark.parametrize("kw, words", [({"lateral": 15.0}, "too narrow"), ({"depth": 14.0}, "too thin"), ({"spacing": 4.0}, "gaps"),
                                       ({"timestep": 4.0}, "too long"), ({"spring": -1.0}, "spring"), ({"window_ns": 0.0}, "window_ns"), ({"per_side": 3}, "per_side"),
                                       ({"per_side": 4, "lateral": 22.0}, "too narrow for 4 copies")])
def test_what_it_refuses(tmp_path, kw, words):
    with pytest.raises(ValueError, match=words):
        folder(tmp_path, **kw)


def test_a_cation_is_refused(tmp_path):
    with pytest.raises(ForceFieldError):
        folder(tmp_path, "C[N+](C)(C)C")


# ------------------------------------------------------------------------------------------------ the analysis
def profile(z, gas):
    """A made-up profile over the surface (kcal/mol): a well of 3 just over it, and ``gas`` (None: a wall for an ion) beyond."""
    well = -3.0 * np.exp(-((z - 0.5) / 2.0) ** 2)
    return well + (gas / (1 + np.exp(-(z - 3.5) / 0.5)) if gas is not None else np.where(z > 2, 2.0 * (z - 2) ** 2, 0.0))


def made_up(s, gas=1.5, windows=None, drift=0.0, seed=5):
    """``surface.txt`` as a run would write it: each sample drawn from the profile and the window's spring."""
    w = s.windows
    rng = np.random.default_rng(seed)
    z = np.arange(-14.0, 14.0, 0.01)
    rows = ["# x", "# y"]
    for i, st in enumerate(w["stages"][:windows]):
        steps = np.arange(st["start"] + w["sample_every"], st["end"] + 1, w["sample_every"])
        got = []
        for c, more in zip(st["z"], np.repeat([drift, 0.0], w["per_side"]), strict=True):
            u = profile(z, gas) - more * np.exp(-((z - 0.5) / 2.0) ** 2) + 0.5 * w["spring_kcal_A2"] * (z + w["surface_A"] - c) ** 2
            p = np.exp(-(u - u.min()) / KT)
            got.append(rng.choice(z, len(steps), p=p / p.sum()) + rng.uniform(-0.005, 0.005, len(steps)) + w["surface_A"])
        rows += [f"{n} {i} " + " ".join(f"{x:.4f}" for x in z_) for n, *z_ in zip(steps, *got, strict=True)]
    (s.out_dir / WS.SAMPLES).write_text("\n".join(rows) + "\n")
    return s.out_dir


def exact(gas, high):
    z = np.arange(-9.0, high, 0.001)
    c = np.exp(-profile(z, gas) / KT)
    top = math.exp(-gas / KT) if gas is not None else 0.0
    return 0.001 * ((c[z < 0] - 1).sum() + (c[z >= 0] - top).sum()) * 1e-8


def test_the_known_profile_comes_back(tmp_path):
    r = A.analyze(made_up(folder(tmp_path)))
    assert r.done == r.total and r.warnings == [] and min(r.overlaps) > 0.05
    assert r.log_kia == pytest.approx(math.log10(exact(1.5, 8.0)), abs=0.06) and r.log_kia_error < 0.06
    assert r.well_kcal == pytest.approx(profile(np.arange(-3, 3, 0.01), 1.5).min(), abs=0.12) and r.well_at == pytest.approx(0.5, abs=0.5)
    assert r.gas_kcal == pytest.approx(1.5, abs=0.12) and r.log_kaw == pytest.approx(-1.5 / (KT * math.log(10)), abs=0.1)
    assert r.directions[0] == pytest.approx(r.directions[1], abs=0.2)
    z, w, _e = np.array(r.profile).T
    inside = (z > -8) & (z < 7)
    assert np.abs(w - profile(z, 1.5))[inside].max() < 0.25


def test_four_copies_at_each_surface_give_the_same(tmp_path):
    s = folder(tmp_path, per_side=4, lateral=36.0)
    r = A.analyze(made_up(s))
    assert r.copies == 8 and r.done == r.total == 4 and r.warnings == [] and r.log_kia == pytest.approx(math.log10(exact(1.5, 8.0)), abs=0.06)
    made_up(s, windows=2)
    assert A.analyze(s.out_dir).done == 2


def test_the_plot_of_a_run_that_goes_on(tmp_path):
    from quantabench.md.live import Reader

    s = folder(tmp_path)
    reader, n = Reader(s.out_dir), len(s.windows["stages"])
    assert "profile" not in reader.read()
    made_up(s, windows=3)
    live = reader.read()["profile"]
    assert not len(live.x) and f"3 of {n} windows done" in live.text
    made_up(s)
    live = reader.read()["profile"]
    assert live.y.min() == pytest.approx(-3.0, abs=0.3) and f"{n} of {n} windows" in live.text and live.x_label.startswith("height")


def test_an_ion_has_no_gas(tmp_path):
    s = folder(tmp_path, PFBS, reference_log_kia=-6.0, reference_note="made up")
    r = A.analyze(made_up(s, gas=None))
    assert r.gas_kcal is None and r.log_kaw is None and r.charge == -1
    assert r.log_kia == pytest.approx(math.log10(exact(None, 6.0)), abs=0.06)
    text = "\n".join(A.lines(r))
    assert "reference value given at set-up, log K_ia -6.00" in text and ": made up" in text and "measured" not in text and "estimated from its size and charge" in text


def test_what_the_report_warns_of(tmp_path):
    s = folder(tmp_path)
    with pytest.raises(A.SurfaceError, match="no surface.txt"):
        A.analyze(s.out_dir)
    n = len(s.windows["stages"])
    made_up(s, windows=n // 2 - 1)
    with pytest.raises(A.SurfaceError, match="every height needs a copy"):
        A.analyze(s.out_dir)
    made_up(s, windows=n - 2)
    r = A.analyze(s.out_dir)
    assert r.done == n - 2 and r.directions is None and f"only {n - 2} of {n}" in r.warnings[0]
    made_up(s, drift=1.5)
    assert any("not settled" in w for w in A.analyze(s.out_dir).warnings)


def test_a_step_written_twice_counts_once(tmp_path):
    out = made_up(folder(tmp_path))
    text = (out / WS.SAMPLES).read_text()
    n = len(A.read_samples(out / WS.SAMPLES))
    (out / WS.SAMPLES).write_text(text + "\n".join(text.splitlines()[-5:]) + "\n12 3 4.")
    assert len(A.read_samples(out / WS.SAMPLES)) == n


def test_the_report(tmp_path):
    out = made_up(folder(tmp_path))
    r = A.analyze(out)
    files = A.write_report(out, r)
    assert [f.name for f in files] == ["surface_energy.md", "surface_energy.json", "surface_profile.csv"]
    text = files[0].read_text(encoding="utf-8")
    assert "log K_ia" in text and "log Kaw" in text and "surface_profile.svg" in text and "nan" not in text
    assert A.Result(**json.loads(files[1].read_text(encoding="utf-8"))).log_kia == r.log_kia
    svg = (out / "surface_profile.svg").read_text(encoding="utf-8")
    assert svg.startswith("<svg") and "nan" not in svg and "Free energy" in svg


# ------------------------------------------------------------------------------------------------ the command and the panel's choices
def test_the_command(tmp_path, capsys):
    out = tmp_path / "x"
    assert cli.main(["md", "water-surface", "--smiles", PFBS, "-o", str(out), "--cutoff", "8", "--lateral", "18", "--thickness", "20", "--depth", "8",
                     "--window-ns", "0.2", "--settle-ps", "2", "--water", "tip3p", "--refs", "measured"]) == 0
    text = capsys.readouterr().out
    assert "11 windows of 0.2 ns" in text and "Measured value to compare with: log K_ia -4.75, C4 perfluorosulfonate" in text
    made_up(type("S", (), {"out_dir": out, "windows": json.loads((out / "liquid_setup.json").read_text())["windows"]})(), gas=None)
    assert cli.main(["md", "surface-energy", str(out), "--json"]) == 0
    got = json.loads(capsys.readouterr().out)[0]
    assert got["total"] == 11 and got["reference"] == pytest.approx(-4.75, abs=0.01)
    assert cli.main(["md", "surface-energy", str(tmp_path / "none")]) == 1
    assert cli.main(["md", "water-surface", "--smiles", "[Na+]", "-o", str(tmp_path / "y")]) == 2


def test_the_panels_choices(tmp_path):
    from quantabench.md import templates as TPL

    ch = TPL.apply("water-surface", SIM.SlabChoices(smiles="CCO", name="ethanol"))
    assert ch.crossing and ch.openmm_only and ch.thickness == 40.0 and ch.total_ns == pytest.approx(0.32 + 19 * 2.2)
    rows = SIM.bulk_stage_rows(ch)
    assert [r["stage"] for r in rows[:4]] == ["minimize", "warmup", "equilibrate", "window1"] and len(rows) == 3 + 19
    small = SIM.replace(ch, cutoff=8.0, lateral=18.0, thickness=26.0, water="tip3p", production_ns=0.2, refs="measured")
    rv = SIM.review(small, estimate=False)
    assert rv.errors == [] and "one copy goes down" in "\n".join(rv.lines())
    s = SIM.write(small, tmp_path / "f")
    assert SIM.folder_kind(s.out_dir) == "water-surface" and "ethanol_surface" in SIM.folder_name(small)
    assert "nothing measured" in s.choices.reference_note or s.choices.reference_log_kia is None
    an = SIM.ANALYSES["water-surface"]
    assert not an.has_outputs(s.out_dir)
    made_up(s, windows=2)
    assert not an.has_outputs(s.out_dir)
    made_up(s)
    assert an.has_outputs(s.out_dir) and "log K_ia" in an.line(an.analyze(s.out_dir))


# ------------------------------------------------------------------------------------------------ OpenMM
def test_a_short_run(tmp_path):
    pytest.importorskip("openmm")
    from quantabench.md import openmm_run

    s = folder(tmp_path, "C", lateral=17.2, thickness=14.0, depth=6.0, height=5.0, vacuum=6.0, spacing=3.0, spring=3.0, window_ns=0.0008, settle_ps=0.2,
               equil_ns=0.0004, sample_ps=0.1)
    assert openmm_run.main([str(s.out_dir), "--part", "surface", "--log", "log.surface", "--platform", "CPU", "--threads", "2"]) == 0
    d = A.read_samples(s.out_dir / WS.SAMPLES)
    n = len(s.windows["stages"])
    assert sorted(set(d[:, 1])) == list(range(n)) and (np.diff(d[:, 0]) > 0).all()
    for i, w in enumerate(s.windows["stages"]):
        z = d[d[:, 1] == i]
        assert np.abs(z[-3:, 2:].mean(0) - w["z"]).max() < 1.8


def test_the_heights_are_those_of_the_positions(tmp_path):
    mm = pytest.importorskip("openmm")
    from quantabench.md import openmm_engine as OE

    p = WS.plan(type_film("CCO"), WS.SurfaceConfig(cutoff=8.0, lateral=18.0, thickness=26.0, water="tip4p"))
    w, m = p.meta["windows"], WS.masses(p.components[0].tm)
    system = mm.System()
    for x in np.concatenate([np.tile(m, 2), np.tile([15.999, 1.008, 1.008, 0.0], p.components[-1].count)]):
        system.addParticle(float(x))
    force = WS.add_pull(system, w, len(p.positions))
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(p.positions / 10.0)
    middle = p.positions[w["water_first"]::4, 2].mean()
    a = np.average(p.positions[:9, 2], weights=m) - middle
    b = middle - np.average(p.positions[9:18, 2], weights=m)
    assert WS.heights_of(p.positions, m, w) == pytest.approx([a, b], abs=1e-9)
    for z in (w["stages"][0]["z"], [30.0, 5.0]):
        WS.hold(force, ctx, z)
        pull = ctx.getState(getEnergy=True).getPotentialEnergy()._value / OE.KCAL
        assert pull == pytest.approx(0.5 * w["spring_kcal_A2"] * ((a - z[0]) ** 2 + (b - z[1]) ** 2), rel=1e-4, abs=1e-6)
