"""Water with a film on both surfaces (MD-WATER-1: ``md.water``, ``md.water_slab``, ``md.water_slab_analysis``, ``md
water-slab``): the models, the folder, rigid water in OpenMM, and the analysis on series with known answers."""

import copy
import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import dcd, sim
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE
from quantabench.md import preflight as PF
from quantabench.md import supervisor as SV
from quantabench.md import water as W
from quantabench.md import water_slab as WS
from quantabench.md import water_slab_analysis as A

PFBS = "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
SMALL = {"lateral": 26.0, "thickness": 20.0, "vacuum": 25.0}


@pytest.fixture(scope="module")
def pfbs():
    return WS.type_film(PFBS, "PFBS")


@pytest.fixture(scope="module")
def setup(pfbs, tmp_path_factory):
    return WS.write_water_slab(pfbs, tmp_path_factory.mktemp("w") / "pfbs", WS.WaterSlabConfig(per_side=4, **SMALL),
                               force=True)


# ------------------------------------------------------------------------------------------------- the models
def test_water_models_have_their_published_shape():
    assert W.MODELS["tip4p2005"].w_H == pytest.approx(0.13193828, abs=1e-6)
    assert W.MODELS["opc"].w_H == pytest.approx(0.1477206, abs=2e-5)                # OpenMM's opc.xml
    for m in W.MODELS.values():
        tm = m.typed()
        tm.check()
        p = m.positions()
        assert np.linalg.norm(p[1]) == pytest.approx(m.r_OH) and len(p) == m.sites == tm.n_atoms
        cos = p[1] @ p[2] / m.r_OH**2
        assert math.degrees(math.acos(cos)) == pytest.approx(m.angle)
        if m.sites == 4:
            assert p[3] == pytest.approx((1 - 2 * m.w_H) * p[0] + m.w_H * (p[1] + p[2]))
    mu = {k: 4.80320 * np.linalg.norm((m.typed().charges[:, None] * m.positions()).sum(axis=0)) for k, m in W.MODELS.items()}
    assert mu == pytest.approx({"tip4p2005": 2.305, "opc": 2.48, "spce": 2.351, "tip4p": 2.177, "tip3p": 2.347}, abs=0.006)
    assert W.surface_tension(298.15) == pytest.approx(71.97, abs=0.03)
    with pytest.raises(F.ForceFieldError, match="unknown water model"):
        W.model("tip5p")


def test_ions_type_only_where_counter_ions_are_added(pfbs):
    assert pfbs.net_charge == pytest.approx(-1.0) and pfbs.tier == "published"
    with pytest.raises(F.ForceFieldError, match="pure liquid of ions"):
        F.type_molecule(PFBS, "PFBS", "oplsaa-pf")
    assert W.cation("K").net_charge == 1.0
    with pytest.raises(F.ForceFieldError, match="counter-ion"):
        W.cation("Cs")


# ------------------------------------------------------------------------------------------------- the start
def test_heads_and_tails(pfbs):
    assert [pfbs.elements[i] for i in WS.head_atoms(pfbs)] == ["O", "S", "O", "O"]
    assert pfbs.elements[WS.tail_end(pfbs, WS.head_atoms(pfbs))] == "C"
    ftoh = WS.type_film("OCCC(F)(F)C(F)(F)C(F)(F)F", "4:2-ish")
    assert sorted(ftoh.elements[i] for i in WS.head_atoms(ftoh)) == ["C", "H", "O"]
    up = WS._upright(ftoh)
    assert up[WS.head_atoms(ftoh)].mean(axis=0) == pytest.approx([0, 0, 0], abs=1e-9)
    end = up[WS.tail_end(ftoh, WS.head_atoms(ftoh))]
    assert end[:2] == pytest.approx([0, 0], abs=1e-9) and end[2] > 3
    for n in (1, 2, 7, 23, 55):
        s = WS._sites(n, 40.0)
        assert len(s) == n and s.min() >= 0 and s.max() <= 40.0


def test_the_folder_holds_a_neutral_film_on_both_surfaces(setup):
    s = setup
    count = {c.role: c.count for c in s.components}
    assert count["film"] == 8 and count["ion"] == 8 and count["water"] > 250 and s.area == pytest.approx(26.0**2 / 4)
    m = OE.load_model(s.out_dir / WS.START_DATA, s.out_dir / "ff.params")
    assert abs(m.charges.sum()) < 1e-6 and len(m.molecules()) == sum(count.values())
    x = m.positions - m.box_lo - m.box_len / 2.0
    film = s.components[0]
    p = x[:film.count * film.tm.n_atoms].reshape(film.count, -1, 3)
    head, end = WS.head_atoms(film.tm), WS.tail_end(film.tm, WS.head_atoms(film.tm))
    hz, ez = p[:, head, 2].mean(axis=1), p[:, end, 2]
    assert (hz > 0).sum() == 4 and np.all(np.abs(ez) > np.abs(hz) + 3)              # heads in, tails out, on both sides
    assert np.abs(hz) == pytest.approx(np.full(8, 9.0), abs=1e-6)
    ions = x[s.components[1].first:s.components[2].first]
    assert np.all(np.abs(ions[:, 2]) < 7) and (ions[:, 2] > 0).sum() == 4
    run = sim.Run.load(s.out_dir)
    assert run.template == "water-slab" and run.template in SV.LIQUIDS and run.engine == "openmm"
    part, = run.protocol.parts
    assert [(x.name, x.kind) for x in part.stages] == [("minimize", "minimize"), ("warmup", "nvt"), ("nvt", "production")]
    assert part.last_step == 5_000_000 and [o.name for o in part.outputs] == ["test_area.txt", "density_profile.txt", "slab.dcd"]
    text = (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert "TIP4P/2005" in text and "4 PFBS" in text and "169.0 A2 per molecule" in text
    with pytest.raises(sim.RunError, match="OpenMM only"):
        L.set_engine(s.out_dir, "lammps")
    assert not PF.errors(PF.check_folder(s.out_dir))


def test_what_does_not_fit_is_refused(pfbs, tmp_path):
    def write(film, **kw):
        return WS.write_water_slab(film, tmp_path / "x", WS.WaterSlabConfig(**{**SMALL, **kw}))

    with pytest.raises(ValueError, match="how many molecules"):
        write(pfbs)
    with pytest.raises(ValueError, match="too narrow"):
        write(pfbs, per_side=2, lateral=24.0)
    with pytest.raises(ValueError, match="over 2 fs"):
        write(pfbs, per_side=2, timestep=3.0)
    with pytest.raises(ValueError, match="no molecule"):
        write(None, per_side=2)
    with pytest.raises(F.ForceFieldError, match="cation would need"):
        WS.type_film("[Na+]", "Na")
    assert not (tmp_path / "x").exists()


# ------------------------------------------------------------------------------------------------- rigid water
def test_rigid_water_keeps_its_shape_and_its_charge_site(setup):
    mm = pytest.importorskip("openmm")
    meta = OE.read_setup(setup.out_dir)
    m = OE.rigid_model(OE.load_model(setup.out_dir / WS.START_DATA, setup.out_dir / "ff.params"), meta["rigid"])
    water = setup.components[2]
    n = water.count
    assert len(m.constraints) == 3 * n and len(m.sites) == n
    phys = OE.physics_from_setup(meta, "slab")
    assert phys.lj == "pme" and phys.mixing == "geometric" and phys.styles["dihedral"] == "opls"
    system = OE.build_system(m, phys)
    assert system.getNumConstraints() == 3 * n and system.isVirtualSite(m.sites[0][0])
    integ = mm.LangevinMiddleIntegrator(298.15, 1.0, 0.002)
    ctx = OE.make_context(system, integ, "CPU")
    ctx.setPositions((m.positions - m.box_lo) / 10.0)
    mm.LocalEnergyMinimizer.minimize(ctx, 100.0, 60)
    ctx.setVelocitiesToTemperature(298.15, 1)
    integ.step(20)
    x = ctx.getState(getPositions=True).getPositions(asNumpy=True)._value * 10.0
    w = x[water.first:].reshape(n, 4, 3)
    mod = W.model("tip4p2005")
    assert np.linalg.norm(w[:, 1] - w[:, 0], axis=1) == pytest.approx(np.full(n, mod.r_OH), abs=1e-4)
    assert np.linalg.norm(w[:, 1] - w[:, 2], axis=1) == pytest.approx(np.full(n, 1.51390), abs=1e-4)
    assert w[:, 3] == pytest.approx((1 - 2 * mod.w_H) * w[:, 0] + mod.w_H * (w[:, 1] + w[:, 2]), abs=1e-5)


def test_degrees_of_freedom_leave_out_what_is_held(setup):
    pytest.importorskip("openmm")
    from quantabench.md.openmm_run import Engine

    meta = OE.read_setup(setup.out_dir)
    m = OE.rigid_model(OE.load_model(setup.out_dir / WS.START_DATA, setup.out_dir / "ff.params"), meta["rigid"])
    eng = Engine(m, OE.physics_from_setup(meta, "slab"), meta["config"], platform="CPU", precision="mixed", device=None,
                 threads=2, box_A=m.box_len, barostat=False)
    n = {c.role: c.count for c in setup.components}
    assert eng.dof == 3 * (n["film"] * 17 + n["ion"]) + 6 * n["water"] - 3
    eng.set_positions(m.positions - m.box_lo)
    eng.context.setVelocitiesToTemperature(300.0, 3)
    t = eng.thermo(eng.state(energy=True))["temp"]
    assert t == pytest.approx(300.0, rel=0.08)


def test_the_rigid_record_refuses_half_a_water(setup):
    meta = OE.read_setup(setup.out_dir)
    m = OE.load_model(setup.out_dir / WS.START_DATA, setup.out_dir / "ff.params")
    bad = copy.deepcopy(meta["rigid"])
    bad["bonds"] = []
    with pytest.raises(OE.OpenMMModelError, match="not both of its bonds"):
        OE.rigid_model(m, bad)
    assert OE.rigid_model(m, None).constraints == []


# ------------------------------------------------------------------------------------------------- the analysis
def _fake_run(folder, sigma, seed=0, drop=0, n=400):
    """Test-area samples with the surface tension ``sigma`` and frames that jitter around the start; ``drop`` molecules of the
    film moved into the water."""
    from quantabench.md.test_area import KCAL_MOL_A2_TO_MN_M, area_change

    meta = OE.read_setup(folder)
    cfg = meta["config"]
    rng = np.random.default_rng(seed)
    first = int(cfg["settle_ns"] * 1e6 / cfg["timestep"])
    area, eps, kt = cfg["lateral"] ** 2, 2e-4, 0.0019872042586408 * cfg["temperature"]
    rows = ["# Test-area samples: eps = +-0.0002; area"]
    sd = 0.05
    noise = sd * rng.normal(size=n)
    noise -= noise.mean()
    for k in range(-20, n):
        dg = [sigma / KCAL_MOL_A2_TO_MN_M * area_change(area, s * eps) + sd**2 / (2 * kt) for s in (1, -1)]
        z = noise[k] if k >= 0 else 40.0                                     # the settling time is nothing like the rest
        rows.append(f"{first + 1000 * k} {dg[0] + z:.8g} {dg[1] - z:.8g} {area:.6f}")
    (folder / "test_area.txt").write_text("\n".join(rows) + "\n", encoding="utf-8")
    m = OE.load_model(folder / WS.START_DATA)
    x = m.positions - m.box_lo
    if drop:
        per = meta["components"][0]["atoms_per_molecule"]
        x = x.copy()
        for k in range(drop):
            a = slice(k * per, (k + 1) * per)
            x[a, 2] += m.box_len[2] / 2.0 - x[a, 2][:4].mean()                 # the head to the middle of the water
    w = dcd.DCDWriter(folder / "slab.dcd", m.n_atoms, int(cfg["frame_every"]), 10.0)
    for k in range(1, 7):
        shift = np.array([0.0, 0.0, 9.0 * k])                                # the slab may drift through the boundary
        w.write(first + k * int(cfg["frame_every"]), x + shift + 0.1 * rng.normal(size=x.shape), m.box_len)


@pytest.fixture
def ran(setup, tmp_path):
    import shutil

    shutil.copytree(setup.out_dir, tmp_path / "film")
    WS.write_water_slab(None, tmp_path / "clean", WS.WaterSlabConfig(**SMALL), force=True)
    return tmp_path


def test_surface_tension_film_and_tilt_come_back(ran):
    _fake_run(ran / "film", 55.0)
    r = A.analyze(ran / "film")
    assert r["sigma_mN_m"] == pytest.approx(55.0, abs=max(0.3, 4 * r["sigma_se"])) and not r["finished"]
    s = r["structure"]
    f = s["film"]
    assert s["frames"] == 6 and f["share_in_film"] == 1.0 and f["in_film_per_side"] == 4.0
    assert f["area_per_molecule_A2"] == pytest.approx(26.0**2 / 4)
    assert f["surface_excess_umol_m2"] == pytest.approx(4 / 26.0**2 * 1e20 / 6.02214076e23 * 1e6)
    assert f["tilt_deg"] < 15 and f["order_S"] > 0.9                         # they were put there upright
    n = next(c["count"] for c in OE.read_setup(ran / "film")["components"] if c["role"] == "water")
    held = 2 * 26.0**2 * s["dividing_surface_A"] * s["water_density_g_cm3"] / A.AMU_A3
    assert held == pytest.approx(n * 18.0154, rel=1e-3) and s["dividing_surface_A"] == pytest.approx(9.0, abs=2.0)
    z, prof = np.array(s["z_A"]), {k: np.array(v) for k, v in s["profile_g_cm3"].items()}
    assert (z * prof["head"]).sum() / prof["head"].sum() < (z * prof["tail"]).sum() / prof["tail"].sum()
    mass = 2 * 26.0**2 * A.BIN * prof["tail"].sum() / A.AMU_A3 / 8
    assert mass == pytest.approx(4 * 12.011 + 9 * 18.998, rel=0.01)          # C4F9: all of the tails are counted
    md, js = A.write_report(ran / "film", r)
    assert "Surface excess" in md.read_text(encoding="utf-8") and "Give the folder of a clean slab" in md.read_text(encoding="utf-8")
    assert json.loads(js.read_text(encoding="utf-8"))["per_side"] == 4 and (ran / "film" / A.PROFILE_NAME).is_file()


def test_molecules_in_the_water_are_counted_out(ran):
    _fake_run(ran / "film", 60.0, drop=2)
    r = A.analyze(ran / "film")
    f = r["structure"]["film"]
    assert f["share_in_film"] == pytest.approx(0.75) and f["in_film_per_side"] == 3.0
    assert any("25 % of the molecules are in the water" in n for n in r["notes"])


def test_a_pfoa_film_is_written_and_reported_beside_the_measured_one(ran):
    """The carboxylate head is this project's own transfer (``oplsaa_pf.PFCA_RULE``); its measured film is the check."""
    pfoa = "[O-]C(=O)" + "C(F)(F)" * 6 + "C(F)(F)F"
    assert A.measured_film(pfoa)["area_A2"] == 41.0 and A.measured_film("OC(=O)" + "C(F)(F)" * 6 + "C(F)(F)F")
    assert A.measured_film(PFBS) is None and A.measured_film("") is None
    r = {"name": "PFOA on TIP4P/2005 water", "temperature_K": 298.15, "production_ns": 4.0, "finished": True, "per_side": 41, "smiles": pfoa,
         "forcefield": "OPLS-AA/PF", "sigma_mN_m": 25.0, "sigma_se": 1.0, "area_per_molecule_A2": 41.0, "notes": [],
         "water": {"surface_tension": "69 mN/m"}}
    text = A.format_report(r)
    assert "41 ± 2 Å² per molecule and a surface tension of 22.6 mN/m, so a surface pressure of about 49 mN/m" in text and "Hill et al." in text
    d = ran / "pfoa"
    WS.write_water_slab(F.type_molecule(pfoa, "PFOA", "oplsaa-pf", ions=True), d, WS.WaterSlabConfig(lateral=26, thickness=20, per_side=4), force=True)
    meta = json.loads((d / "liquid_setup.json").read_text(encoding="utf-8"))
    m = next(c["molecule"] for c in meta["components"] if c["role"] == "film")
    assert m["tier"] == "transferred" and any("fitted to quantum chemistry" in n for n in m["notes"])


def test_the_isotherm_needs_the_clean_slab(ran, capsys):
    _fake_run(ran / "film", 50.0, seed=1)
    _fake_run(ran / "clean", 69.0, seed=2)
    out = ran / "iso.csv"
    assert cli.main(["md", "water-slab-properties", str(ran / "film"), str(ran / "clean"), "--csv", str(out)]) == 0
    text = capsys.readouterr().out
    assert "clean TIP4P/2005" in text and "Π (mN/m)" in text
    rows = [line.split(",") for line in out.read_text(encoding="utf-8").splitlines()]
    k = rows[0].index("pressure_mN_m")
    assert rows[1][1] == "" and float(rows[2][k]) == pytest.approx(19.0, abs=0.6)
    assert "measured, clean water: 71.9" in (ran / "clean" / A.REPORT_NAME).read_text(encoding="utf-8")
    assert "against `clean`" in (ran / "film" / A.REPORT_NAME).read_text(encoding="utf-8")


def test_the_live_surface_tension_reads_the_test_area(ran):
    from quantabench.md import live

    _fake_run(ran / "film", 48.0, seed=3)                                    # 0.8 ns: three whole blocks of 0.25 ns
    settle = int(OE.read_setup(ran / "film")["config"]["settle_ns"] * 1e6 / 2.0)
    (ran / "film" / "slab_box.txt").write_text(f"QB_SLAB lx 26.0 ly 26.0 lz 70.0 zlo 0.0 zhi 70.0 dt 2 p_every 5000 settle_steps "
                                               f"{settle} production_steps 1000000 T 298.15 rc 12 bulk_lz 20.0 engine openmm\n",
                                               encoding="utf-8")
    r = live.Reader(ran / "film").read()["sigma"]
    rows = np.loadtxt(ran / "film" / "test_area.txt")
    rows = rows[(rows[:, 0] > settle) & (rows[:, 0] <= settle + 375_000)]
    sigma = (rows[:, 1] - rows[:, 2]) / (4 * 2e-4 * 26.0**2) * 694.77
    assert len(rows) == 375 and r.mean[-1] == pytest.approx(sigma.mean(), rel=1e-4) and "σ so far" in r.text


def test_the_write_up_describes_films(ran):
    from quantabench.md import write_up

    _fake_run(ran / "film", 50.0, seed=1)
    _fake_run(ran / "clean", 69.0, seed=2)
    clean, film = A.analyze(ran / "clean"), A.analyze(ran / "film")
    A.add_pressure([film, clean])
    for d, r in (("clean", clean), ("film", film)):
        A.write_report(ran / d, r)
    w = write_up.write_up([ran / "clean", ran / "film"])
    text = w.text()
    assert "The water was rigid TIP4P/2005" in text and "PFBS was described with the all-atom force field OPLS-AA/PF" in text
    assert "Na+ as the counter-ion" in text and "4 molecules were placed on each of its two surfaces" in text
    assert "169 Å^2 per molecule" in text and "test-area method" in text and "Monte Carlo barostat" not in text
    assert "surface pressure is the difference from the clean water" in text
    assert [r["liquid"] for r in w.rows] == ["clean TIP4P/2005 water", "PFBS"]
    assert w.rows[1]["pressure"] == pytest.approx(19.0, abs=0.6) and "pressure" not in w.rows[0]
    assert "Π (mN/m)" in w.markdown()
    assert any(i.topic == "Film" and "coverage was set" in i.text for i in w.items)
    assert not any(i.topic in ("Measured values", "Clean water") for i in w.items)


def test_a_run_without_samples_says_so(ran, capsys):
    assert cli.main(["md", "water-slab-properties", str(ran / "film")]) == 1
    assert "0 surface-tension samples" in capsys.readouterr().err
    with pytest.raises(A.WaterSlabAnalysisError, match="not a water slab"):
        A.analyze(ran)


# ------------------------------------------------------------------------------------------------- the CLI
def test_cli_writes_a_film_and_clean_water(tmp_path, capsys):
    a = ["--lateral", "26", "--thickness", "20", "--force"]
    assert cli.main(["md", "water-slab", "--smiles", PFBS, "--name", "PFBS", "-o", str(tmp_path / "f"), "--area", "100", *a]) == 0
    text = capsys.readouterr().out
    assert "Film: 7 PFBS on each surface, 96.6 A2 per molecule" in text and "Counter-ions: 14 Na+" in text
    assert cli.main(["md", "water-slab", "--water", "spce", "-o", str(tmp_path / "c"), *a]) == 0
    meta = json.loads((tmp_path / "c" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["water"]["sites"] == 3 and meta["rigid"]["site"] is None and meta["per_side"] == 0
    capsys.readouterr()
    assert cli.main(["md", "water-slab", "--smiles", "CC(=O)[O-]", "-o", str(tmp_path / "n"), "--per-side", "4", *a]) == 2
    assert "Refused: OPLS-AA/PF" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------ another liquid (SIM-6)
@pytest.fixture(scope="module")
def hexane():
    return WS.type_oil("CCCCCC", "hexane")


@pytest.fixture(scope="module")
def pair(hexane, tmp_path_factory):
    cfg = WS.WaterSlabConfig(**SMALL, oil_thickness=16, reference_tension=50.0, reference_note="made up")
    return WS.write_water_slab(None, tmp_path_factory.mktemp("pair") / "pair", cfg, oil=hexane, force=True)


def test_another_liquid_fills_the_box_beyond_the_water(pair, hexane):
    oil = pair.components[-1]
    assert [c.role for c in pair.components] == ["water", "oil"] and oil.first == pair.components[0].count * 4
    rho = oil.count * 86.177 / 0.602214076 / (SMALL["lateral"] ** 2 * 16)
    assert rho == pytest.approx(hexane.density, rel=0.02) and hexane.density == pytest.approx(0.66, abs=0.04)
    meta = OE.read_setup(pair.out_dir)
    assert meta["oil"]["count"] == oil.count and meta["per_side"] == 0 and meta["molecule"]["mixing"] == "geometric"
    m = OE.load_model(pair.out_dir / WS.START_DATA)
    x, box = m.positions - m.box_lo, m.box_len
    wet, dry = x[:oil.first], x[oil.first:].copy()
    middle = box[2] / 2
    assert np.abs(wet[:, 2] - middle).max() < SMALL["thickness"] / 2 + 2.5
    from scipy.spatial import cKDTree

    mol = np.arange(len(dry)) // oil.tm.n_atoms
    tree = cKDTree(dry % box, boxsize=box)
    near = tree.query_pairs(1.9, output_type="ndarray")
    assert not np.any(mol[near[:, 0]] != mol[near[:, 1]])                     # no two of its molecules touch
    assert cKDTree(wet % box, boxsize=box).query(dry % box)[0].min() > 1.4    # nor the water's
    warm, run = pair_stages(pair)
    assert "500 atm" in warm.description and "1 atm along z" in run.description
    assert "hexane instead of a vacuum" in (pair.out_dir / "README.txt").read_text(encoding="utf-8")


def pair_stages(s):
    from quantabench.md import sim

    part = sim.Run.load(s.out_dir).protocol.parts[0]
    return [x for x in part.stages if x.steps]


def test_the_interfacial_tension_and_both_densities_come_back(pair, tmp_path, capsys):
    import shutil

    d = tmp_path / "pair"
    shutil.copytree(pair.out_dir, d)
    _fake_run(d, 48.5)
    r = A.analyze(d)
    assert r["sigma_mN_m"] == pytest.approx(48.5, abs=0.2) and r["oil"]["name"] == "hexane" and r["measured_mN_m"] == 50.0
    s = r["structure"]
    assert s["oil"]["order_P2"] > 0.9 and any("point one way" in n for n in r["notes"])       # they still stand as they were stacked
    assert s["film"] is None and 0.9 < s["water_density_g_cm3"] < 1.2 and s["oil"]["water_in_it_g_cm3"] < 0.01
    lz = pair.box[2]                                                          # the start is loose: its density is what it was packed at
    loose = r["oil"]["count"] * 86.177 / 0.602214076 / (SMALL["lateral"] ** 2 * (lz - SMALL["thickness"]))
    assert s["oil"]["density_g_cm3"] == pytest.approx(loose, rel=0.35)
    assert cli.main(["md", "water-slab-properties", str(d)]) == 0
    out = capsys.readouterr().out
    assert "Interfacial tension (mN/m)" in out and "measured: 50.00" in out and "hexane density away from the water" in out
    from quantabench.md import write_up as WU

    with pytest.raises(WU.WriteUpError, match="another liquid"):
        WU.read(d)


def test_a_film_is_compared_with_the_same_liquid_beside_it():
    base = {"water": {"key": "tip4p2005"}, "temperature_K": 298.15, "sigma_se": 0.3}
    clean = {**base, "per_side": 0, "oil": None, "sigma_mN_m": 69.0, "folder": "clean"}
    oil = {**base, "per_side": 0, "oil": {"smiles": "CCCCCC"}, "sigma_mN_m": 50.0, "folder": "oil"}
    film = {**base, "per_side": 9, "oil": {"smiles": "CCCCCC"}, "sigma_mN_m": 30.0, "folder": "film"}
    A.add_pressure([clean, oil, film])
    assert film["pressure_mN_m"] == pytest.approx(20.0) and film["clean"] == "oil" and "pressure_mN_m" not in oil


def test_liquids_that_mix_with_water_are_refused():
    from quantabench.md.forcefield import ForceFieldError

    with pytest.raises(ForceFieldError, match="O-H groups"):
        WS.type_oil("CCCCCCCCO", "octanol")


def test_cli_and_template_write_water_beside_a_liquid(tmp_path, capsys):
    from quantabench.md import simulate as SIM
    from quantabench.md import templates as TPL

    assert cli.main(["md", "water-slab", "--oil", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "--oil-name", "C6F14", "--oil-density", "1.68",
                 "--lateral", "26", "--thickness", "20", "--oil-thickness", "20", "--force", "-o", str(tmp_path / "a")]) == 0
    assert "Beyond the water: " in capsys.readouterr().out
    ch = SIM.replace(TPL.apply("water-liquid", SIM.SlabChoices(smiles="CCCCCC", name="hexane")), lateral=26.0, thickness=20.0, vacuum=20.0)
    assert ch.on_water and ch.beside_water and ch.needs_molecule and SIM.folder_name(ch).startswith("md-hexane_water-")
    rv = SIM.review(ch, estimate=False)
    assert "20 Å of it beyond the water" in "\n".join(rv.lines()) and not rv.errors
    s = SIM.write(ch, tmp_path / "b", force=True)
    assert OE.read_setup(s.out_dir)["oil"]["name"] == "hexane" and SIM.folder_kind(s.out_dir) == "water-slab"
    assert [r["ns"] for r in SIM.bulk_stage_rows(ch)][-1] == pytest.approx(9.94)


def test_the_box_breathes_across_the_layers_only(pair):
    pytest.importorskip("openmm")
    from quantabench.md import openmm_run as R

    meta = OE.read_setup(pair.out_dir)
    m = OE.rigid_model(OE.load_model(pair.out_dir / WS.START_DATA, pair.out_dir / "ff.params"), meta["rigid"])
    e = R.Engine(m, OE.physics_from_setup(meta, "slab"), {**meta["config"], "barostat_every": 1}, platform="CPU",
                 precision="mixed", device=None, threads=1, box_A=m.box_len, barostat=True, z_only=True)
    OE.set_state(e.context, m, velocities=False)
    e.context.setVelocitiesToTemperature(300.0, 1)
    assert e.z_pressure == pytest.approx(1.01325)
    e.context.setParameter(e.barostat.PressureZ(), 500.0)
    e.timestep(0.05)
    e.step(20)
    box = e.box_A(e.state(positions=True))
    assert box[:2] == pytest.approx(m.box_len[:2]) and box[2] != pytest.approx(m.box_len[2])
