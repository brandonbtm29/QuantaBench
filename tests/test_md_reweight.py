"""Gradients, reweighting and fit steps from one bulk-liquid run (FF-3: ``md.basis_sums``, ``md.reweight``, ``md ff-*``):
the energies taken apart against OpenMM's own, and the statistics on ensembles whose answers are known."""

import copy
import importlib.util
import json
import math
import shutil

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import basis_sums as B
from quantabench.md import bulk as BK
from quantabench.md import bulk_analysis as A
from quantabench.md import dcd, sim
from quantabench.md import forcefield as F
from quantabench.md import openmm_engine as OE
from quantabench.md import reweight as R

KCAL = 4.184
OPENMM = importlib.util.find_spec("openmm") is not None


@pytest.fixture(scope="module")
def etf():
    return F.type_molecule("CCF", "fluoroethane", "oplsaa-pf")


def _write(tm, out, **kw):
    kw = {"packing": "lattice", "engine": "openmm", "molecules": 90, "cutoff": 8.0, "temperature": 235.0, "gas_copies": 6,
          "long_range": "cutoff", "equil_ns": 0.02, "production_ns": 0.4, "gas_ns": 0.1, "frames_ps": 1.0, **kw}
    return BK.write_bulk_liquid(tm, out, BK.BulkLiquidConfig(**kw), density_estimate=0.8)


@pytest.fixture(scope="module")
def folder(etf, tmp_path_factory):
    """A folder as if it had run: frames that jitter around the lattice, with the energies in its logs that OpenMM gives
    (without OpenMM: the sums' own, off by a constant, as an LJ-PME run's are)."""
    return _as_if_it_had_run(etf, tmp_path_factory.mktemp("rw") / "etf", reference_density=0.80, reference_dhvap=20.1)


def _as_if_it_had_run(tm, to, **kw):
    s = _write(tm, to, **kw)
    out, rng = s.out_dir, np.random.default_rng(3)
    meta = json.loads((out / "liquid_setup.json").read_text(encoding="utf-8"))
    run = sim.Run.load(out)
    for part, data, name in (("bulk", "system.data", "bulk.dcd"), ("gas", "gas.data", "gas.dcd")):
        stage = run.protocol.part(part).stages[-1]
        every = meta["config"]["frame_every"]
        m = OE.load_model(out / data, out / "ff.params")
        phys = OE.physics_from_setup(meta, part)
        first = stage.start + (20_000 if part == "bulk" else every)
        w = dcd.DCDWriter(out / name, m.n_atoms, every, 1.0)
        mols = m.molecules()
        x0, box0 = m.positions - m.box_lo, m.box_len
        rows, density = [], []
        for i in range(60):
            # the box breathes, the molecules turn a little: small moves keep the energies where a force field means them
            f = 1.0 + (0.01 * rng.normal() if part == "bulk" else 0.0)
            x = x0.copy()
            for a in mols:
                c = x0[a].mean(axis=0)
                x[a] += c * (f - 1.0) + 0.05 * rng.normal(size=3)
            x += 0.01 * rng.normal(size=x.shape)
            step = first + i * every
            w.write(step, x, box0 * f)
            m2 = copy.copy(m)
            m2.positions = x + m.box_lo
            m2.box_len, m2.box_lo = box0 * f, m.box_lo
            if i % 6:
                e = math.nan
            elif OPENMM:
                e = OE.energies(m2, phys, "CPU")["pe"]
            elif part == "bulk":
                e = float(B.energy(B.liquid_frame(x, box0 * f, tm, B.layout(tm), 8.0), tm, B.layout(tm), len(mols))) + 0.3
            else:
                e = float(B.energy(B.gas_frame(x.reshape(len(mols), -1, 3), tm, B.layout(tm)), tm, B.layout(tm)).sum())
            rows.append((step, e))
            density.append(tm.mass * len(mols) / 0.602214076 / float(np.prod(box0 * f)))
        head = "Step Time Temp PotEng KinEng TotEng Density Lx Ly Lz\n"
        body = "".join(f"{s_} {s_} 235 {e:.6f} 0 0 {r:.8f} 1 1 1\n" for (s_, e), r in zip(rows, density) if not math.isnan(e))
        (out / f"log.{part}").write_text(head + body + "Loop time of 1 on 1 procs for 1 steps with 1 atoms\n", encoding="utf-8")
        if part == "bulk":
            with open(out / "bulk_density.txt", "w", encoding="utf-8") as fh:
                fh.write("# TimeStep v_rho v_vol v_lxv v_lyv v_lzv v_pev\n")
                for i in range(1, 421):
                    r = density[0] * (1.0 + 0.01 * rng.normal())
                    fh.write(f"{stage.start + 1000 * i} {r:.8f} 1 1 1 1 {-4.0 * len(mols) + rng.normal():.6f}\n")
        else:
            with open(out / "gas_energy.txt", "w", encoding="utf-8") as fh:
                fh.writelines(f"{s_} 235 {6 * 3.0 + 0.1 * rng.normal():.6f}\n" for s_, _e in rows)
    return out


# ------------------------------------------------------------------------------------------------- the energies
@pytest.mark.skipif(not OPENMM, reason="needs OpenMM")
def test_the_sums_give_openmms_energy_with_any_parameters(etf, folder):
    """The frame's energy from its sums, for the run's force field and for one with every kind of parameter changed: the
    difference between the two must be OpenMM's, and so must each energy but for the mesh's error."""
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    lay = B.layout(etf)
    par = {p.name: p for p in R.parameters(etf)}
    new = R.changed(etf, {par["epsilon:opls_956"]: 0.09, par["sigma:opls_957"]: 3.4, par["charge:opls_956/opls_957"]: -0.05,
                          par["V3:F-CT-CT-HC"]: 0.9, par["V1:F-CT-CT-HC"]: 0.3})
    for part, data in (("bulk", "system.data"), ("gas", "gas.data")):
        m = OE.load_model(folder / data, folder / "ff.params")
        x, n = m.positions - m.box_lo, len(m.molecules())
        s = (B.liquid_frame(x, m.box_len, etf, lay, 8.0) if part == "bulk"
             else B.gas_frame(x.reshape(n, -1, 3), etf, lay))
        got = [float(np.sum(B.energy(s, t, lay, n if part == "bulk" else 1))) for t in (etf, new)]
        want = []
        for i, t in enumerate((etf, new)):
            d = folder.parent / f"{part}{i}"
            d.mkdir(exist_ok=True)
            BK.L.write_ff_params(d / "ff.params", t)
            text = (folder / data).read_text(encoding="utf-8")
            old = {k: q for k, q in enumerate(etf.charges)}
            if i:                                                  # the charges are in the data file
                head, atoms = text.split("Atoms # full\n\n")
                lines = atoms.split("\n")
                for k in range(m.n_atoms):
                    c = lines[k].split()
                    assert float(c[3]) == pytest.approx(old[(int(c[0]) - 1) % etf.n_atoms])
                    c[3] = f"{t.charges[(int(c[0]) - 1) % etf.n_atoms]:.10f}"
                    lines[k] = " ".join(c)
                text = head + "Atoms # full\n\n" + "\n".join(lines)
            (d / data).write_text(text, encoding="utf-8")
            want.append(OE.energies(OE.load_model(d / data, d / "ff.params"), OE.physics_from_setup(meta, part), "CPU")["pe"])
        tol = 0.05 if part == "bulk" else 1e-3
        assert got[0] == pytest.approx(want[0], abs=tol) and got[1] == pytest.approx(want[1], abs=tol)
        assert abs(want[1] - want[0]) > 10 * tol                   # the change is one that would show


def test_charge_classes_keep_what_a_moved_charge_tells_apart():
    hexane = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    lay = B.layout(hexane)
    assert len(lay.classes) == 5                                   # CH3, CH2 beside it, CH2, and the H of each kind of carbon
    assert lay.lj_weight[0, 1] == 0.0 and np.isclose(lay.lj_weight, 0.5).any()
    moved = R.changed(hexane, {p: 0.01 for p in R.parameters(hexane) if p.kind == "charge"})
    assert abs(moved.net_charge) < 1e-9 and not np.allclose(moved.charges, hexane.charges)
    B.charge_products(moved, lay)
    split = copy.deepcopy(hexane)
    split.charges[0] += 0.01
    with pytest.raises(B.BasisError, match="tell atoms"):
        B.charge_products(split, lay)


def test_fourier_torsions_and_the_small_box(etf):
    tm = copy.deepcopy(etf)
    tm.styles["dihedral"] = "fourier"
    for k, t in tm.dihedral_types.items():
        tm.dihedral_types[k] = F.TermType("fourier", [0.5 * t.coeffs[2], 3, 0.0, 0.4, 2, 180.0], "x")
    lay = B.layout(tm)
    x = np.random.default_rng(0).normal(size=(3, tm.n_atoms, 3)) + etf.positions
    s = B.gas_frame(x, tm, lay)
    opls = copy.deepcopy(etf)
    for t in opls.dihedral_types.values():
        t.coeffs = [0.0, 0.8, t.coeffs[2], 0.0]
    assert B.energy(s, tm, lay) == pytest.approx(B.energy(s, opls, lay))
    names = [p.name for p in R.parameters(tm)]
    assert "K2:F-CT-CT-HC" in names and "K3:F-CT-CT-HC" in names and not any(n.startswith("V") for n in names)
    with pytest.raises(B.BasisError, match="twice the cutoff"):
        B.liquid_frame(np.zeros((8, 3)), np.array([15.0, 20.0, 20.0]), etf, B.layout(etf), 8.0)


# ------------------------------------------------------------------------------------------------- the statistics
def _ensemble(tm, run_of, n_mol=50, frames=40_000, seed=1, shift_to=None):
    """A ``RunData`` of ``run_of`` whose sums are Gaussian: with a reference measure N(m, S) and the energy c·x, the
    ensemble at β is N(m − βSc, S), so the ensemble of any other c is known exactly. The same random numbers for every
    ``shift_to``, so two ensembles differ by the force field alone."""
    beta = 1.0 / (A.KT_KCAL * 300.0)
    lay = B.layout(tm)
    rng = np.random.default_rng(seed)
    a0, b0 = B.lj_coefficients(tm, lay.types)
    a1, b1 = B.lj_coefficients(shift_to or tm, lay.types)
    k = len(a0)

    def draw(scale, n):
        """(r12, r6, extra) with r12, r6 and the volume tied together."""
        size = np.concatenate([1.0 / np.maximum(a0, 1.0), 1.0 / np.maximum(b0, 1.0)]) * scale
        mix = rng.normal(size=(2 * k + 1, 2 * k + 1)) * 0.5
        chol = np.diag(np.append(size, 30.0)) @ mix
        z = rng.normal(size=(n, 2 * k + 1))
        mean = np.append(size * 20.0, 6000.0)
        c = np.append(np.append(a1 - a0, -(b1 - b0)), 0.0)          # the run's own energy sits in the mean already
        return mean + z @ chol.T - beta * (chol @ (chol.T @ c))

    x = draw(1.0, frames)
    g = draw(0.4, frames)
    nc = len(lay.classes) * (len(lay.classes) + 1) // 2
    nq = len(lay.quad_names)

    def sums(v, vol):
        return B.Sums(v[:, :k], v[:, k:2 * k], np.zeros((len(v), nc)), np.zeros((len(v), nq, B.N_COS)),
                      np.zeros(len(v)), vol)

    liquid, gas = sums(x, x[:, -1]), sums(g, np.zeros(frames))
    gas = B.Sums(*(np.asarray(getattr(gas, f)).reshape((-1, 4) + np.asarray(getattr(gas, f)).shape[1:])
                   for f in ("r12", "r6", "p", "cos", "bonded", "volume")))
    t = shift_to or tm
    run = R.RunData(run_of, t, n_mol, 300.0, liquid, gas, {}, {}, layout=lay)
    u, ug = run.energies(t)
    run.values = {"density": float(run.density.mean()),
                  "dHvap": float(ug.mean() - u.mean() / n_mol) * KCAL + A.R_KJ * 300.0}
    run.errors = {"density": 1e-4, "dHvap": 0.01}
    return run


def test_gradients_and_reweighting_match_the_other_ensemble(etf):
    run = _ensemble(etf, "a")
    p = {x.name: x for x in R.parameters(etf)}
    eps, sig = p["epsilon:opls_957"], p["sigma:opls_957"]
    e0, s0 = eps.value(etf), sig.value(etf)
    ch = {eps: e0 * 1.02, sig: s0 * 1.002}
    truth = _ensemble(etf, "b", shift_to=R.changed(etf, ch))
    r = R.reweight(run, ch)
    for k in ("density", "dHvap"):
        move = truth.values[k] - run.values[k]
        assert abs(move) > 5 * r["shift_errors"][k]                 # a change that shows ...
        assert r["shift"][k] == pytest.approx(move, abs=4 * r["shift_errors"][k] + 1e-3 * abs(move))    # ... and is right
    assert r["trusted"] and r["effective"]["liquid"] < r["frames"]["liquid"]
    for g in R.gradients(run, [eps, sig]):
        d = 0.002 * g.value
        up, dn = (_ensemble(etf, "c", shift_to=R.changed(etf, {g.parameter: g.value + s * d})) for s in (1, -1))
        for k in ("density", "dHvap"):
            want = (up.values[k] - dn.values[k]) / (2 * d)
            assert g.slope[k] == pytest.approx(want, abs=4 * g.error[k] + 0.01 * abs(want)), (g.parameter.name, k)
    far = R.reweight(run, {sig: s0 * 1.2})
    assert not far["trusted"] and "read the straight line" in R.reweight_report(run, {sig: s0 * 1.2}, far)


def test_a_moved_torsion_shows_in_the_gas_only_through_its_own_energy(etf):
    """V3 of one torsion against the Boltzmann average done by quadrature."""
    beta, v3 = 1.0 / (A.KT_KCAL * 300.0), 1.4
    phi = np.linspace(0, 2 * np.pi, 20001)[:-1]

    def mean(v):
        w = np.exp(-beta * 0.5 * v * (1 + np.cos(3 * phi)))
        return float((w * 0.5 * v * (1 + np.cos(3 * phi))).sum() / w.sum())

    rng = np.random.default_rng(5)
    cdf = np.cumsum(np.exp(-beta * 0.5 * v3 * (1 + np.cos(3 * phi))))
    x = np.interp(rng.random(80_000), cdf / cdf[-1], phi)
    cos3 = np.cos(3 * x)
    u = 0.5 * v3 * (1 + cos3)
    got = R._slope(u, 0.5 * (1 + cos3), beta, 0.5 * (1 + cos3))
    assert got == pytest.approx((mean(v3 + 0.01) - mean(v3 - 0.01)) / 0.02, rel=0.03)
    w = R._weights(0.5 * 0.4 * (1 + cos3), beta)
    assert w @ (0.5 * (v3 + 0.4) * (1 + cos3)) == pytest.approx(mean(v3 + 0.4), rel=0.02)


# ------------------------------------------------------------------------------------------------- the fit
def test_a_step_finds_the_parameters_that_made_the_targets(etf):
    run = _ensemble(etf, "a")
    p = {x.name: x for x in R.parameters(etf)}
    eps, sig = p["epsilon:opls_957"], p["sigma:opls_957"]
    want = {eps: eps.value(etf) * 1.01, sig: sig.value(etf) * 0.999}
    truth = _ensemble(etf, "b", shift_to=R.changed(etf, want))
    run.measured = dict(truth.values)
    run.errors = {"density": 1e-9, "dHvap": 1e-9}
    s = R.fit_step([run], [eps, sig], priors={"epsilon": 1.0, "sigma": 1.0}, tolerance={"density": 1e-6, "dHvap": 1e-4})
    moved = s.new - s.old
    assert moved == pytest.approx([want[x] - x.value(etf) for x in (eps, sig)], rel=0.12)
    assert s.chi2[1] < 1e-3 * s.chi2[0] and np.all(s.decided > 0.99) and not s.limited
    tight = R.fit_step([run], [eps, sig], priors={"epsilon": 1e-3, "sigma": 1e-4},
                       tolerance={"density": 1e-4, "dHvap": 1e-2})
    assert tight.limited and np.abs((tight.new - tight.old) / tight.prior).max() == pytest.approx(1.0, abs=1e-6)
    text = R.step_report(tight, [run])
    assert "held back" in text and "`epsilon:opls_957`" in text and json.loads(R.step_json(s))["limited"] is False


def test_a_step_says_what_is_missing(etf):
    run, other = _ensemble(etf, "a", frames=400), _ensemble(etf, "b", frames=400)
    p = {x.name: x for x in R.parameters(etf)}
    eps = p["epsilon:opls_957"]
    with pytest.raises(R.ReweightError, match="no run has a measured"):
        R.fit_step([run], [eps])
    run.measured = {"density": 0.8}
    other.measured = {"density": 0.8}
    other.tm = R.changed(etf, {eps: 0.08})
    with pytest.raises(R.ReweightError, match="needs one value"):
        R.fit_step([run, other], [eps])
    with pytest.raises(R.ReweightError, match="none of the runs"):
        R.fit_step([run], [eps, R.Parameter("epsilon", "opls_1")])
    with pytest.raises(R.ReweightError, match="no parameter"):
        R.select(R.parameters(etf), ["epsilon:opls_1"])
    s = R.fit_step([run], [eps, p["sigma:opls_957"]])
    assert "fewer measured values than parameters" in R.step_report(s, [run])


def test_the_next_runs_overrides_hold_all_that_changed(etf):
    first = copy.deepcopy(etf)
    first.apply_overrides({"source": "arm", "lj": {"opls_956": {"epsilon": 0.07}},
                           "charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}})
    run = R.RunData("x", first, 10, 300.0, None, None, {}, {})
    p = {x.name: x for x in R.parameters(first)}
    ch = {p["sigma:opls_957"]: 3.45, p["charge:opls_956/opls_957"]: -0.01, p["V3:F-CT-CT-HC"]: 0.5}
    o = json.loads(json.dumps(R.next_overrides(run, ch, "step 1")))
    nxt = copy.deepcopy(etf)
    nxt.apply_overrides(o)
    want = R.changed(first, ch)
    assert nxt.charges == pytest.approx(want.charges, abs=1e-7) and nxt.charges.min() == pytest.approx(-0.274)
    for t in want.lj_types:
        assert (nxt.lj_types[t].epsilon, nxt.lj_types[t].sigma) == pytest.approx((want.lj_types[t].epsilon,
                                                                                want.lj_types[t].sigma))
    k = next(k for k in want.dihedral_types if k.startswith("F-CT"))
    assert nxt.dihedral_types[k].coeffs == pytest.approx(want.dihedral_types[k].coeffs) and o["source"] == "step 1"


# ------------------------------------------------------------------------------------------------- the folder and the CLI
def test_frames_are_asked_for_and_fit_the_run(etf, tmp_path):
    s = _write(etf, tmp_path / "a", frames_ps=5.0, equil_ns=0.1, production_ns=0.4)
    run = sim.Run.load(s.out_dir)
    assert s.config.frame_every == 5000
    assert [(o.name, o.every) for p in run.protocol.parts for o in p.outputs if o.kind == "dcd"] == [("bulk.dcd", 5000),
                                                                                                    ("gas.dcd", 5000)]
    assert "Frames every 5 ps" in (s.out_dir / "README.txt").read_text(encoding="utf-8")
    none = _write(etf, tmp_path / "b", frames_ps=0.0)
    assert not [o for p in sim.Run.load(none.out_dir).protocol.parts for o in p.outputs if o.kind == "dcd"]
    with pytest.raises(ValueError, match="do not fit the run's restart files: 1, 2, 4, 5"):
        _write(etf, tmp_path / "c", frames_ps=3.0)
    with pytest.raises(ValueError, match="OpenMM engine only"):
        _write(etf, tmp_path / "d", engine="lammps")


def test_cli_on_a_folder(folder, tmp_path, capsys):
    assert cli.main(["md", "ff-gradients", str(folder), "--jobs", "1", "--best", "3"]) == 0
    got = capsys.readouterr()
    assert got.out.count("| `") == 3 and "how its density and heat of vaporization change" in got.out
    assert "of 120 frames" in got.err and (folder / B.FILE).is_file()
    chk = B.check(folder, B.compute(folder))
    assert chk["liquid"]["rms"] < 1e-3 and chk["gas"]["rms"] < 1e-4 and chk["liquid"]["n"] == 10
    assert cli.main(["md", "ff-reweight", str(folder), "--set", "epsilon:opls_956=+0.1%", "V3:F-CT-CT-HC=0.41", "--json"]) == 0
    r = json.loads(capsys.readouterr().out)
    assert r["changes"]["epsilon:opls_956"] == pytest.approx(0.061 * 1.001) and set(r["values"]) == {"density", "dHvap"}
    out = tmp_path / "next"
    assert cli.main(["md", "ff-step", str(folder), "--params", "epsilon:*", "charge:opls_956/*", "--prior", "epsilon=0.02",
                     "-o", str(out)]) == 0
    text = capsys.readouterr().out
    assert "The next force field to try" in text and "Decided by the data" in text
    o = json.loads((out / "etf.overrides.json").read_text(encoding="utf-8"))
    assert set(o["lj"]) and len(o["charges"]["atoms"]) == 8 and "ff-step" in o["source"]
    assert cli.main(["md", "bulk-liquid", "--smiles", "CCF", "-o", str(tmp_path / "n"), "--packing", "lattice", "--engine",
                     "openmm", "--ff", "oplsaa-pf", "--overrides", str(out / "etf.overrides.json")]) == 0
    capsys.readouterr()
    for bad, why in ((["--set", "epsilon:opls_956"], "NAME=VALUE"), (["--set", "charge:opls_956/*=+2%"], "no percentage"),
                     (["--set", "epsilon:nothing=1"], "no parameter")):
        assert cli.main(["md", "ff-reweight", str(folder), *bad]) == 2
        assert why in capsys.readouterr().err
    assert cli.main(["md", "ff-step", str(folder), "--params", "epsilon:*", "--prior", "mass=1"]) == 2


def test_energies_that_do_not_follow_the_engine_stop_it(folder, tmp_path):
    d = tmp_path / "bad"
    shutil.copytree(folder, d)
    meta = json.loads((d / "liquid_setup.json").read_text(encoding="utf-8"))
    meta["molecule"]["lj_types"]["opls_957"]["sigma"] = 3.9
    (d / "liquid_setup.json").write_text(json.dumps(meta), encoding="utf-8")
    with pytest.raises(R.ReweightError, match="do not follow the engine's own"):
        R.load(d)
    c = R.load(d, force=True).check["liquid"]
    assert c["rms"] > R.CHECK_SHARE * c["fluctuation"]


# ------------------------------------------------------------------------------------------------- perfluorinated rings
@pytest.fixture(scope="module")
def ring_folder(tmp_path_factory):
    """A finished run of a perfluorinated ring from before the ring had types of its own."""
    tm = F.type_molecule("FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "mch")
    return _as_if_it_had_run(tm, tmp_path_factory.mktemp("ring") / "mch", density=1.7, temperature=298.15, reference_density=1.787,
                             reference_dhvap=34.0)


def test_a_finished_run_can_be_asked_about_its_ring(ring_folder, tmp_path, capsys):
    """``epsilon:ring6_C`` on a run made without the type: the same energies, the ring's own slope, and overrides with the new name."""
    plain, rings = R.load(ring_folder), R.load(ring_folder, ring_types=True)
    assert (ring_folder / B.FILE).is_file() and (ring_folder / B.FILE_RINGS).is_file()
    for a, b in zip(plain.energies(plain.tm), rings.energies(rings.tm)):
        assert b == pytest.approx(a, abs=1e-7 * np.abs(a).max())
    assert rings.check["liquid"]["rms"] < 2e-3 and rings.check["gas"]["rms"] < 1e-4
    # a change of the one F type is the same change of both of its halves
    p, r = ({x.name: x for x in R.parameters(run.tm)} for run in (plain, rings))
    one, two = {p["sigma:opls_965"]: 2.951}, {r["sigma:opls_965"]: 2.951, r["sigma:ring6_F"]: 2.951}
    assert R.reweight(rings, two)["values"] == pytest.approx(R.reweight(plain, one)["values"], rel=1e-9)
    g = {x.parameter.name: x.slope["density"] for x in R.gradients(rings, [r["sigma:opls_965"], r["sigma:ring6_F"]])}
    assert sum(g.values()) == pytest.approx(R.gradients(plain, [p["sigma:opls_965"]])[0].slope["density"], rel=1e-6)

    assert cli.main(["md", "ff-gradients", str(ring_folder), "--jobs", "1"]) == 0
    assert "ring6_C" not in capsys.readouterr().out
    assert cli.main(["md", "ff-gradients", str(ring_folder), "--jobs", "1", "--ring-types"]) == 0
    assert "`epsilon:ring6_C`" in capsys.readouterr().out
    out = tmp_path / "next"
    assert cli.main(["md", "ff-step", str(ring_folder), "--jobs", "1", "--params", "epsilon:ring*_C", "sigma:ring6_F", "-o", str(out)]) == 0
    capsys.readouterr()
    o = json.loads((out / "mch.overrides.json").read_text(encoding="utf-8"))
    assert set(o["lj"]) == {"ring6_C", "ring6_F"}
    nxt = F.type_molecule(plain.tm.smiles, "mch", overrides=o)
    assert nxt.lj_types["opls_965"].sigma == pytest.approx(2.95) and nxt.lj_types["ring6_F"].sigma == o["lj"]["ring6_F"]["sigma"]


def test_runs_with_and_without_ring_types_go_together(ring_folder, tmp_path, capsys):
    """The first round of a refit was run without the types, the next with them: one surrogate from both."""
    from quantabench.md import ff_surrogate as S

    o = {"source": "step 1", "lj": {"ring6_C": {"epsilon": 0.060}}}
    tm = F.type_molecule("FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "mch", overrides=o)
    second = _as_if_it_had_run(tm, tmp_path / "mch-2", density=1.7, temperature=298.15, reference_density=1.787, reference_dhvap=34.0)
    assert B.has_ring_types(second) and not B.has_ring_types(ring_folder) and not B.has_ring_types(tmp_path)
    a, b = S.read(ring_folder, ring_types=True), S.read(second, ring_types=True)
    assert {p.name: v for p, v in S.differences(a.tm, b.tm).items()} == {"epsilon:ring6_C": 0.060}
    assert not (second / B.FILE_RINGS).exists()                                       # its own types are the ring's already
    assert S.plain([b]).lj_types["ring6_C"].epsilon == pytest.approx(0.066)
    with pytest.raises(S.SurrogateError, match="different types"):
        S.differences(S.read(ring_folder).tm, b.tm)
    assert cli.main(["md", "ff-surrogate", str(ring_folder), str(second), "--jobs", "1"]) in (0, 1)
    assert "epsilon:ring6_C" in capsys.readouterr().out


def test_a_run_that_cannot_have_ring_types_is_named_and_stops_no_other(ring_folder, tmp_path, capsys):
    """Its CF got another value than its CF2, which one type cannot stand for. ff-gradients reads each run by itself."""
    odd, own = tmp_path / "mch-cf", tmp_path / "mch-ring"
    for d, lj in ((odd, {"opls_963": {"epsilon": 0.060}}), (own, {"ring6_C": {"epsilon": 0.060}})):
        _as_if_it_had_run(F.type_molecule("FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "mch", overrides={"lj": lj}), d, density=1.7,
                          temperature=298.15, reference_density=1.787, reference_dhvap=34.0)
    assert cli.main(["md", "ff-gradients", str(odd), str(own), "--jobs", "1"]) == 0
    text = capsys.readouterr().out
    assert "`epsilon:opls_963`" in text and "`epsilon:ring6_C`" in text
    assert cli.main(["md", "ff-step", str(odd), str(own), "--jobs", "1", "--params", "epsilon:ring6_C"]) == 2
    assert "mch-cf: this run cannot be read with ring types" in capsys.readouterr().err


def test_a_step_for_the_side_group_alone_does_not_move_the_ring(ring_folder, tmp_path, capsys):
    out = tmp_path / "next"
    assert cli.main(["md", "ff-step", str(ring_folder), "--jobs", "1", "--ring-types", "--params", "sigma:opls_965", "-o", str(out)]) == 0
    capsys.readouterr()
    o = json.loads((out / "mch.overrides.json").read_text(encoding="utf-8"))
    nxt = F.type_molecule("FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "mch", overrides=o)
    assert abs(nxt.lj_types["opls_965"].sigma - 2.95) > 1e-4 and nxt.lj_types["ring6_F"].sigma == pytest.approx(2.95)
    assert nxt.atom_types.count("opls_965") == 3 and set(nxt.overrides) == {"opls_965"}
