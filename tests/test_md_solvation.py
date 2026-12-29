"""md.alchemy, md.solvation and md.solvation_analysis (MD-FEP-1): the stages, MBAR against known answers, the switched system against the plain
one, the folder, the analysis of made-up samples, and a very short run."""

import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import alchemy as AL
from quantabench.md import openmm_engine as OE
from quantabench.md import simulate as SIM
from quantabench.md import solvation as SV
from quantabench.md import solvation_analysis as A


def test_the_stages_take_the_charges_first():
    s = AL.schedule(2)
    assert s[0] == (1.0, 1.0) and s[-1] == (0.0, 0.0) and len(s) == 5 + 1 + 11
    charges = [e for e, _v in s]
    assert charges == sorted(charges, reverse=True) and all(v == 1.0 for e, v in s if e > 0)
    vdw = [v for e, v in s if e == 0]
    assert vdw == sorted(vdw, reverse=True) and vdw[-2] < vdw[0] - vdw[1]                 # closer where the cavity closes
    assert AL.schedule(1, polar=False)[0] == (0.0, 1.0) and len(AL.schedule(30)) == 5 + 25 and len(AL.schedule(5, 2, 4)) == 7


def test_mbar_finds_the_free_energy_of_harmonic_wells():
    rng = np.random.default_rng(7)
    k, x0 = np.array([1.0, 2.0, 4.0, 8.0]), np.array([0.0, 0.5, 1.0, 1.5])
    exact = 0.5 * np.log(k / k[0])                                                     # -ln Z of ½k(x - x0)²
    pulls = []
    for _ in range(40):
        n = [150, 200, 120, 180]
        x = np.concatenate([x0[i] + rng.normal(size=n[i]) / math.sqrt(k[i]) for i in range(4)])
        u = 0.5 * k[:, None] * (x[None] - x0[:, None]) ** 2
        f, cov = AL.mbar(u, n)
        pulls.append([(f[j] - exact[j]) / AL.difference(cov, 0, j) for j in (1, 2, 3)])
    pulls = np.array(pulls)
    assert np.abs(pulls.mean(0)).max() < 0.6 and 0.7 < pulls.std() < 1.3               # unbiased, and the error is the scatter
    o = AL.overlap(u, n, f)
    assert o.sum(1) == pytest.approx(np.ones(4)) and o[0, 1] > o[0, 3]
    with pytest.raises(AL.AlchemyError):
        AL.mbar(u, [0, 350, 120, 180])
    # samples that come more than once can be given once with their number
    x = np.round(x, 2)
    at, times = np.unique(x, return_counts=True)
    one, c1 = AL.mbar(0.5 * k[:, None] * (x[None] - x0[:, None]) ** 2, n)
    two, c2 = AL.mbar(0.5 * k[:, None] * (at[None] - x0[:, None]) ** 2, n, times)
    assert two == pytest.approx(one, abs=1e-6) and AL.difference(c2, 0, 3) == pytest.approx(AL.difference(c1, 0, 3), rel=1e-4)


def test_samples_in_a_row_that_count_as_one():
    rng = np.random.default_rng(1)
    a = np.zeros(20000)
    for i in range(1, len(a)):
        a[i] = 0.8 * a[i - 1] + rng.normal()
    assert AL.inefficiency(a) == pytest.approx(9.0, rel=0.15) and AL.inefficiency(rng.normal(size=5000)) < 1.3 and AL.inefficiency([1.0] * 9) == 1.0


def folder(tmp_path, smiles="CCO", solvent=None, **kw):
    choices = {"cutoff": 8.0, "edge": 21.0, "window_ns": 0.01, "settle_ps": 2.0, "equil_ns": 0.002, "sample_ps": 0.1, "elec_steps": 2, "vdw_steps": 4,
               "water": "tip3p", **kw}
    s = SV.type_solvent(solvent, density=1.7) if solvent else SV.water_solvent(choices["water"])
    return SV.write_solvation(SV.type_solute(smiles), s, tmp_path / "run", SV.SolvationConfig(**choices))


def test_the_folder(tmp_path):
    s = folder(tmp_path)
    meta = OE.read_setup(s.out_dir)
    solute, water = s.components
    assert solute.count == 1 and solute.first == 0 and water.count == meta["solvent"]["count"] == SV.count(SV.water_solvent("tip3p"), 21.0)
    w = meta["windows"]
    assert len(w["stages"]) == 2 + 5 and w["solute_atoms"] == 9 and w["stages"][0]["start"] == w["warmup"] + 1000
    assert all(b["start"] == a["end"] and a["settled"] - a["start"] == 1000 for a, b in zip(w["stages"], w["stages"][1:], strict=False))
    part = s_part(s)
    assert [x.name for x in part.stages[:3]] == ["minimize", "warmup", "equilibrate"] and part.stages[-1].end == w["stages"][-1]["end"]
    model = OE.load_model(s.out_dir / SV.START_DATA, s.out_dir / "ff.params")
    d = model.positions[9:][:, None] - model.positions[None, :9]
    d[..., :2] -= np.round(d[..., :2] / 21.0) * 21.0
    assert np.sqrt((d**2).sum(-1)).min() > 1.5 and model.n_atoms == s.n_atoms and s.total_ns == pytest.approx(0.06 + 0.002 + 7 * 0.012)
    text = (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert "One CCO" in text or "One ethanol" in text
    assert "7 windows" in text and "TIP3P" in text


def s_part(s):
    from quantabench.md import sim

    return sim.Run.load(s.out_dir).protocol.part("solvation")


def test_what_it_refuses(tmp_path):
    from quantabench.md.forcefield import ForceFieldError

    with pytest.raises(ForceFieldError, match="ion"):
        SV.type_solute("[O-]C(=O)C(F)(F)F", ions=True)
    for bad in ({"edge": 20.0, "cutoff": 9.0}, {"timestep": 4.0}, {"window_ns": 0.0}, {"vdw_steps": 2}):
        with pytest.raises(ValueError):
            SV.SolvationConfig(**bad).check()


def test_a_liquid_of_other_molecules(tmp_path):
    s = folder(tmp_path, "CCO", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", edge=26.0)
    assert s.components[1].count == round(1.7 * 0.602214076 * 26.0**3 / 338.04) and s.box[2] > 26.0
    assert OE.read_setup(s.out_dir)["solvent"]["water"] == ""


def test_the_torsion_set_of_an_overrides_file(tmp_path, capsys):
    """FF-1g: a perfluoroether in itself has the set of the file for the one molecule and for the liquid around it, on the command line
    and in the panel's choices, and two runs with different sets give no partition coefficient."""
    ether = "FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F"
    file = tmp_path / "o.json"
    file.write_text(json.dumps({"lj": {"pfpe_180": {"epsilon": 0.2}}, "ether_torsions": "black2017"}), encoding="utf-8")
    base = ["md", "solvation", "--smiles", ether, "--cutoff", "8", "--edge", "21", "--window-ns", "0.01", "--vdw-steps", "4", "--settle-ps", "2"]
    around = ["--solvent", ether, "--solvent-density", "1.6"]
    for name, more in (("itself", [*around, "--overrides", str(file)]), ("default", around), ("water", ["--water", "tip4p"])):
        assert cli.main([*base, "-o", str(tmp_path / name), *more]) == 0, capsys.readouterr().err
    sets = {n: [c["molecule"]["options"].get("ether_torsions") for c in OE.read_setup(tmp_path / n)["components"]] for n in ("itself", "default", "water")}
    assert sets["itself"] == ["black2017"] * 2 and sets["default"] == ["refit2026"] * 2 and sets["water"][0] == "refit2026"
    ch = SIM.SlabChoices(smiles=ether, kind="solvation", solvent=ether, density=1.6, overrides_file=str(file))
    assert SIM.solvent_of(ch).tm.options["ether_torsions"] == "black2017"
    assert SIM.solvent_of(SIM.replace(ch, overrides_file="")).tm.options["ether_torsions"] == "refit2026"
    legs = {n: A.analyze(made_up(type("S", (), {"out_dir": tmp_path / n})())) for n in sets}
    assert [legs[n].ether_torsions for n in sets] == ["black2017", "refit2026", "refit2026"]
    assert A.partition(legs["water"], legs["default"])[1] > 0
    with pytest.raises(A.SolvationError, match="torsions refit2026 and .* has black2017: one force field for both"):
        A.partition(legs["water"], legs["itself"])


# ------------------------------------------------------------------------------------------------ the switched system
@pytest.fixture
def system(tmp_path):
    pytest.importorskip("openmm")
    s = folder(tmp_path, "CCO")
    meta = OE.read_setup(s.out_dir)
    model = OE.rigid_model(OE.load_model(s.out_dir / SV.START_DATA, s.out_dir / "ff.params"), meta["rigid"])
    return model, OE.physics_from_setup(meta, "bulk"), 9


def context(model, phys, n=0, fast=True):
    import openmm as mm

    built = AL.liquid_physics(model, phys, n) if n and fast else phys
    sys_ = OE.build_system(model, built)
    if n:
        AL.decouple(sys_, model, phys, n)
    c = mm.Context(sys_, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("CPU"))
    c.setPositions(model.positions / 10.0)
    return c


def test_fully_there_it_is_the_plain_system_and_switched_off_it_is_alone(system):
    import openmm as mm

    model, phys, n = system
    phys.tail = False                                                          # the tail of the solute is added in the analysis
    plain = context(model, phys)
    mm.LocalEnergyMinimizer.minimize(plain, 100.0, 60)
    a = plain.getState(getEnergy=True, getForces=True, getPositions=True)
    for fast in (True, False):                                                 # water: with OpenMM's quick force, and with the table
        c = context(model, phys, n, fast)
        c.setPositions(a.getPositions())
        b = c.getState(getEnergy=True, getForces=True)
        assert b.getPotentialEnergy()._value == pytest.approx(a.getPotentialEnergy()._value, abs=0.05)
        assert np.abs(a.getForces(asNumpy=True)._value - b.getForces(asNumpy=True)._value).max() < 1.0
        c.setParameter(AL.ELEC, 0.0)
        c.setParameter(AL.VDW, 0.0)
        e0 = c.getState(getEnergy=True).getPotentialEnergy()._value
        x = a.getPositions(asNumpy=True)._value.copy()
        x[:n] += (0.4, 0.3, 0.5)
        c.setPositions(x)
        assert c.getState(getEnergy=True).getPotentialEnergy()._value == pytest.approx(e0, abs=0.02)
    phys.lj = "pme"
    with pytest.raises(AL.AlchemyError):
        AL.decouple(OE.build_system(model, phys), model, phys, n)


def test_the_tail_is_the_integral_beyond_the_cutoff(system):
    model, phys, n = system
    r = np.linspace(8.0, 400.0, 400001)
    want = 0.0
    for i in range(n):
        for t, count in zip(*np.unique(model.types[n:], return_counts=True), strict=True):
            e, s = OE._mixed(model, int(model.types[i]), int(t), phys.mixing)
            want += count * np.trapezoid(4 * math.pi * r**2 * 4 * e * ((s / r) ** 12 - (s / r) ** 6), r)
    v = float(np.prod(model.box_len))
    assert AL.tail_kcal(model, phys, n, v) == pytest.approx(want / v, rel=1e-3) and want < 0


# ------------------------------------------------------------------------------------------------ the analysis
def made_up(s, cost=3.0, *, windows=None, seed=5, drift=0.0):
    """Samples of harmonic wells whose free energies rise evenly to ``cost`` kcal/mol: dU[j] of a sample x of window k is u_j(x) − u_k(x)."""
    meta = OE.read_setup(s.out_dir)
    st = meta["windows"]["stages"]
    kt = SV.OE.BOLTZ_KCAL * 298.15
    rng = np.random.default_rng(seed)
    centre = np.linspace(0.0, 1.0, len(st)) * 0.8 * len(st)
    shift = np.linspace(0.0, cost, len(st))
    rows = ["# TimeStep window volume_A3 dU_kcal"]
    for k, w in enumerate(st[:windows]):
        n = 400
        for i, step in enumerate(np.linspace(w["settled"] + 1, w["end"], n).astype(int)):
            x = centre[k] + rng.normal() + drift * (i > n // 2)
            u = 0.5 * kt * (x - centre) ** 2 + shift
            rows.append(f"{step} {k} 9261.0 " + " ".join(f"{v:.6g}" for v in u - u[k]))
        rows.append(f"{w['start'] + 1} {k} 9261.0 " + " ".join(["50"] * len(st)))                    # settling: left out
    (s.out_dir / SV.SAMPLES).write_text("\n".join(rows) + "\n123 4", encoding="utf-8")
    return s.out_dir


def test_the_free_energy_and_what_follows_in_water(tmp_path):
    d = made_up(folder(tmp_path, reference_kcal=-3.2, reference_note="a book"))
    r = A.analyze(d)
    assert r.done == r.total == 7 and r.dG_kcal == pytest.approx(-3.0 + r.tail, abs=4 * r.error) and 0 < r.error < 0.2
    assert r.electrostatic + r.vdw + r.tail == pytest.approx(r.dG_kcal) and r.tail < 0
    assert r.log_kaw == pytest.approx(r.dG_kcal / SV.kcal_per_log(298.15)) and r.vapour_pressure_Pa is None
    assert not r.warnings and all(w.overlap > 0.1 for w in r.windows[:-1]) and r.halves[0] == pytest.approx(r.halves[1], abs=0.5)
    A.write_report(d, r)
    text = (d / A.REPORT).read_text(encoding="utf-8")
    assert "log Kaw" in text and "reference value given at set-up (a book)" in text and text.count("\n| ") > 10
    assert "| measured" not in text and any("given at set-up -3.20 kcal/mol" in x and x.endswith(": a book") for x in A.lines(r))
    line = SIM.solvation_line(json.loads((d / A.RESULT).read_text(encoding="utf-8")))
    assert line.startswith("ΔG(solv)") and SIM.folder_kind(d) == "solvation" and "solvation" in SIM.ANALYSES


def test_an_unfinished_or_unsettled_run_says_so(tmp_path):
    s = folder(tmp_path)
    with pytest.raises(A.SolvationError, match="no solvation.txt"):
        A.analyze(s.out_dir)
    made_up(s, windows=4)
    r = A.analyze(s.out_dir)
    assert r.done == 4 and r.log_kaw is None and "only 4 of 7 windows" in r.warnings[0]
    made_up(s, drift=1.0)
    assert any("halves" in w for w in A.analyze(s.out_dir).warnings)


def test_partition_and_vapour_pressure(tmp_path):
    a = A.analyze(made_up(folder(tmp_path / "a", "CCO")))
    b = A.analyze(made_up(folder(tmp_path / "b", "CCO", "CCO", edge=22.0), cost=5.0))
    k, err = A.partition(a, b)
    assert k == pytest.approx((a.dG_kcal - b.dG_kcal) / SV.kcal_per_log(298.15)) and k > 0 and err > 0
    molar = b.density * 1e6 / 46.069
    assert b.vapour_pressure_Pa == pytest.approx(molar * 8.314462618 * 298.15 * math.exp(b.dG_kcal / (A.KB * 298.15)), rel=1e-3)
    assert b.log_kaw is None and "vapour pressure" in A.headline(b)
    with pytest.raises(A.SolvationError, match="two different molecules"):
        A.partition(a, A.analyze(made_up(folder(tmp_path / "c", "CCCO"))))


# ------------------------------------------------------------------------------------------------ the command and the panel's choices
def test_the_command(tmp_path, capsys):
    out = tmp_path / "x"
    assert cli.main(["md", "solvation", "--smiles", "CCO", "-o", str(out), "--cutoff", "8", "--edge", "21", "--window-ns", "0.01", "--vdw-steps", "4",
                     "--settle-ps", "2", "--water", "tip4p"]) == 0
    assert "10 windows" in capsys.readouterr().out
    made_up(type("S", (), {"out_dir": out})())
    assert cli.main(["md", "solvation-energy", str(out), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["results"][0]["total"] == 10
    assert cli.main(["md", "solvation-energy", str(tmp_path / "none")]) == 1
    assert cli.main(["md", "solvation", "--smiles", "[Na+]", "-o", str(tmp_path / "y")]) == 2


def test_the_panels_choices(tmp_path, monkeypatch):
    from quantabench.md import templates as TPL

    ch = TPL.apply("solvation", SIM.SlabChoices(smiles="CCO", name="ethanol"))
    assert ch.solvated and ch.openmm_only and ch.total_ns == pytest.approx(0.06 + 0.5 + 18 * 1.1)
    rows = SIM.bulk_stage_rows(ch)
    assert len(rows) == 3 + 18 and "window 1 of 18" in rows[3]["what"]
    rv = SIM.review(ch, estimate=False)
    assert rv.engine == "openmm" and not [f for f in rv.findings if f.severity == "error"] and rv.n_molecules > 800
    monkeypatch.setattr("quantabench.chem.measured.references", lambda *a, **k: ({"logkaw_ref": -3.7}, "looked up"))
    s = SIM.write(SIM.replace(ch, refs="measured"), tmp_path / "r")
    assert s.choices.reference_kcal == pytest.approx(-3.7 * 1.3643, rel=1e-3) and "ethanol_in_water" in SIM.folder_name(ch)
    own = SIM.replace(ch, solvent="CCO", refs="measured")
    assert SIM.with_references(own).logkaw_ref is None and SIM.solvent_of(own).water == ""


def test_a_short_run(tmp_path):
    pytest.importorskip("openmm")
    from quantabench.md import openmm_run

    s = folder(tmp_path, "C", window_ns=0.0015, settle_ps=0.2, equil_ns=0.0004, warmup_ps=0.4, elec_steps=1, ewald_tolerance=5e-4)
    assert openmm_run.main([str(s.out_dir), "--part", "solvation", "--log", "log.solvation", "--platform", "CPU", "--threads", "2"]) == 0
    step, window, volume, du = A.read_samples(s.out_dir / SV.SAMPLES)
    assert sorted(set(window)) == list(range(6)) and du.shape[1] == 6 and (np.abs(du[np.arange(len(du)), window]) < 1e-6).all()
    assert (np.diff(step) > 0).all() and volume.min() > 5000 and A.analyze(s.out_dir).done == 6
