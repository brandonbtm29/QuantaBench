"""OPENMM-1: the LAMMPS model QuantaBench writes, rebuilt in OpenMM (``md.openmm_engine``), term by term against
LAMMPS ``run 0`` on the same minimized configuration.

Each case writes a small liquid box with ``md.liquid`` (lattice packing), minimizes it in LAMMPS, and compares the
bonded energies per style and the nonbonded total (Coulomb, Lennard-Jones, 1-4 pairs, the tail where the stage has
it) with OpenMM's CPU platform: OPLS-AA (geometric mixing, ``opls`` dihedrals, ``cvff`` impropers) and a GAFF2-like
model (``fourier`` dihedrals, Lorentz-Berthelot, Coulomb 1-4 × 1/1.2), each with a plain LJ cutoff (with and without
the tail) and with full long-range dispersion (LAMMPS ``pppm/disp``, OpenMM LJ-PME). Needs an ``lmp`` QuantaBench
finds and a Python with OpenMM (``envs/openmm.yml``); skipped otherwise (CI has neither)."""

import json
import math
import os
import subprocess
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
C6F6 = "Fc1c(F)c(F)c(F)c(F)c1F"


@pytest.fixture(scope="module")
def lmp():
    from quantabench.md import bench

    info, why = bench.find_lammps()
    if info is None:
        pytest.skip(why)
    if not info.has("KSPACE") or not info.has("MOLECULE"):
        pytest.skip(f"LAMMPS {info.version} lacks KSPACE or MOLECULE")
    return info


@pytest.fixture(scope="module")
def omm_python():
    py, why = OE.find_openmm_python()
    if py is None:
        pytest.skip(why)
    return py


def gaff_like(tm: F.TypedMolecule) -> F.TypedMolecule:
    """The OPLS-AA molecule as GAFF2 writes its terms: each OPLS dihedral term a ``fourier`` term of its own,
    Lorentz-Berthelot mixing, Coulomb 1-4 scaled by 1/1.2 (the impropers stay ``cvff``)."""
    d = tm.to_dict()
    types, rows = {}, []
    for i, j, k, l_, name in tm.dihedrals:
        for n, kn in enumerate(tm.dihedral_types[name].coeffs[:4], start=1):
            if kn == 0.0:
                continue
            key = f"{name}:n{n}"
            types[key] = {"style": "fourier", "coeffs": [0.5 * kn, n, 0.0 if n % 2 else 180.0], "source": "test"}
            rows.append([i, j, k, l_, key])
    d.update(dihedral_types=types, dihedrals=rows, mixing="arithmetic", special_coul=[0.0, 0.0, 1 / 1.2],
             styles={**tm.styles, "dihedral": "fourier"}, forcefield="gaff2-like")
    return F.TypedMolecule.from_dict(d)


@pytest.fixture(scope="module")
def molecules():
    c6f14 = F.type_molecule(C6F14, "C6F14", "oplsaa")
    c6f6 = F.type_molecule(C6F6, "C6F6", "oplsaa")
    return {"c6f14": c6f14, "c6f6": c6f6, "c6f6-gaff": gaff_like(c6f6), "c6f14-gaff": gaff_like(c6f14)}


def _run0_input(tm, cfg, stage: str) -> str:
    lines = ["log none", *L._variables(cfg), *L._styles(tm, cfg, stage), "read_data system.data",
             "include ff.params", *L._kspace(tm, cfg), "neighbor 2.0 bin", "neigh_modify delay 0 every 1 check yes",
             "thermo_style custom step pe ebond eangle edihed eimp evdwl ecoul elong",
             "min_style cg", "minimize 1.0e-4 1.0e-6 300 3000", "reset_timestep 0",
             "write_data min.data nocoeff",
             "run 0",
             'print "QB_E $(pe:%.10f) $(ebond:%.10f) $(eangle:%.10f) $(edihed:%.10f) $(eimp:%.10f) $(evdwl:%.10f) '
             '$(ecoul:%.10f) $(elong:%.10f)"']
    return "\n".join(lines) + "\n"


def _lammps_energies(lmp, folder: Path, tm, cfg, stage: str) -> dict:
    (folder / "in.run0").write_text(_run0_input(tm, cfg, stage), encoding="utf-8")
    out = subprocess.run([lmp.path, "-nocite", "-in", "in.run0"], cwd=folder, capture_output=True, text=True,
                         timeout=600)
    line = [x for x in out.stdout.splitlines() if x.startswith("QB_E ")]
    assert out.returncode == 0 and line, out.stdout[-3000:] + out.stderr[-2000:]
    v = [float(x) for x in line[-1].split()[1:]]
    return {"pe": v[0], "bond": v[1], "angle": v[2], "dihedral": v[3], "improper": v[4], "nonbonded": sum(v[5:8]),
            "scale": sum(abs(x) for x in v[1:])}


def _openmm_energies(python: str, folder: Path, stage: str, **override) -> dict:
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    phys = replace(OE.physics_from_setup(meta, stage), **override)
    cmd = [python, "-m", "quantabench.md.openmm_engine", "energies", str(folder / "min.data"),
           str(folder / "ff.params"), "--physics", json.dumps(phys.to_dict())]
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=600, env=OE.openmm_env(python, 2))
    assert out.returncode == 0, out.stderr[-3000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


CASES = [  # (molecule, dispersion, stage)
    ("c6f14", "cutoff12", "slab"),        # OPLS-AA, geometric table, no tail
    ("c6f14", "cutoff12", "bulk"),        # ... with the homogeneous tail
    ("c6f14", "ewald", "slab"),           # LJ-PME, geometric (LB + the geometric-minus-LB table)
    ("c6f6", "cutoff12", "slab"),         # aromatic: cvff impropers
    ("c6f6-gaff", "cutoff12", "bulk"),    # fourier dihedrals, LB natively, 1-4 Coulomb 1/1.2, tail
    ("c6f14-gaff", "ewald", "slab"),      # LB + LJ-PME (LAMMPS mix/disp geom)
]


@pytest.mark.parametrize(("mol", "dispersion", "stage"), CASES)
def test_energy_parity_with_lammps(lmp, omm_python, molecules, tmp_path, mol, dispersion, stage):
    tm = molecules[mol]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion=dispersion,
                             kspace_accuracy=1e-6, dump_every=0)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6 if "c6f14" in mol else 1.5)
    ref = _lammps_energies(lmp, tmp_path, tm, L.load_folder(tmp_path)[1], stage)
    got = _openmm_energies(omm_python, tmp_path, stage, ewald_tolerance=1e-6)
    for term in ("bond", "angle", "dihedral", "improper"):
        assert got[term] == pytest.approx(ref[term], rel=1e-6, abs=1e-4), (term, got, ref)
    tol = 2e-4 * ref["scale"] + 0.05
    assert abs(got["nonbonded"] - ref["nonbonded"]) < tol, (got, ref)
    assert abs(got["pe"] - ref["pe"]) < tol + 1e-3, (got, ref)


def test_explicit_pair_coeff_goes_through_the_table(lmp, omm_python, molecules, tmp_path):
    """An off-diagonal ``pair_coeff i j`` (a refit's cross term) overrides the mixing rule in both engines."""
    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             kspace_accuracy=1e-6, dump_every=0)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    with open(tmp_path / "ff.params", "a", encoding="utf-8") as fh:
        fh.write("pair_coeff 1 2 0.08 3.10  # test cross term\n")
    ref = _lammps_energies(lmp, tmp_path, tm, L.load_folder(tmp_path)[1], "slab")
    got = _openmm_energies(omm_python, tmp_path, "slab", ewald_tolerance=1e-6)
    assert abs(got["nonbonded"] - ref["nonbonded"]) < 2e-4 * ref["scale"] + 0.05, (got, ref)


# --------------------------------------------------------------------------------------- without LAMMPS or OpenMM
def test_readers_and_torsion_terms(molecules, tmp_path):
    tm = molecules["c6f6"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             dump_every=0)
    s = L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.5)
    m = OE.load_model(tmp_path / "system.data", tmp_path / "ff.params")
    assert m.n_atoms == s.n_atoms and len(m.molecules()) == s.n_molecules
    assert len(m.impropers) == 6 * s.n_molecules and m.velocities is None
    assert np.allclose(m.box_len, s.box) and math.isclose(m.charges.sum(), 0.0, abs_tol=1e-6)
    phys = OE.physics_from_setup(OE.read_setup(tmp_path), "bulk")
    assert phys.mixing == "geometric" and phys.lj == "cutoff" and phys.tail and phys.cutoff_A == 12.0
    assert not OE.physics_from_setup(OE.read_setup(tmp_path), "slab").tail
    # opls: K_n / 2 with phase 0 (odd n) or pi (even n); cvff K d n: phase 0 for d = +1, pi for d = -1
    terms = OE._torsions("opls", [1.0, -2.0, 3.0, 0.0])
    assert [(n, round(p, 6)) for n, p, _k in terms] == [(1, 0.0), (2, round(math.pi, 6)), (3, 0.0)]
    assert terms[1][2] == pytest.approx(-1.0 * OE.KCAL)
    assert OE._torsions("cvff", [2.5, -1, 2]) == [(2, math.pi, 2.5 * OE.KCAL)]
    assert OE._torsions("fourier", [2, 1.0, 1, 0.0, 0.5, 3, 180.0]) == [(1, 0.0, OE.KCAL), (3, math.pi, 0.5 * OE.KCAL)]
    with pytest.raises(OE.OpenMMModelError):
        OE._torsions("cvff", [1.0, 0.5, 2])


def test_refuses_what_it_cannot_translate(molecules, tmp_path):
    pytest.importorskip("openmm")
    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             dump_every=0)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    m = OE.load_model(tmp_path / "system.data", tmp_path / "ff.params")
    phys = OE.physics_from_setup(OE.read_setup(tmp_path), "slab")
    with pytest.raises(OE.OpenMMModelError, match="dihedral_style charmm"):
        OE.build_system(m, replace(phys, styles={**phys.styles, "dihedral": "charmm"}))
    with pytest.raises(OE.OpenMMModelError, match="special_bonds"):
        OE.build_system(m, replace(phys, special_lj=(0.0, 0.5, 0.5)))
    with pytest.raises(OE.OpenMMModelError, match="twice the cutoff"):
        OE.build_system(m, replace(phys, cutoff_A=float(m.box_len.min()) / 2 + 0.5))


def test_sigma_context_samples_in_double_without_touching_the_run(molecules, tmp_path):
    """GPU-SCREEN-2: σ samples in a second double-precision context (here OpenMM's Reference platform beside a CPU
    run; on a GPU with FP64 the same GPU) leave the run's own context exactly as it was, agree with the run's own
    single-precision samples within their noise, and say where they were evaluated in the file's header."""
    pytest.importorskip("openmm")
    from quantabench.md import openmm_run as OR
    from quantabench.md import openmm_sigma as OS

    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             dump_every=0, engine="openmm")
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    model = OE.load_model(tmp_path / "system.data", tmp_path / "ff.params")
    meta = OE.read_setup(tmp_path)
    phys = OE.physics_from_setup(meta, "slab")
    eng = OR.Engine(model, phys, meta["config"], platform="CPU", precision="mixed", device=None, threads=1,
                    box_A=model.box_len, barostat=False, shift=True)
    OE.set_state(eng.context, model, velocities=False)
    ev = OR.SigmaContext(eng, model, phys, model.box_len)
    assert ev.platform == "Reference" and ev.separate and not eng.separate and "double precision" in ev.sigma_label
    assert ev.groups == set(eng.dyn_groups) | {OE.SHIFT_GROUP}           # the same System, with the cutoff shift
    before = eng.state(positions=True).getPositions(asNumpy=True)._value.copy()
    kb_d = OR.KBSampler(tmp_path / "kb_double.txt", eng, 40, 1e-4, fresh=True, evaluator=ev)
    kb_r = OR.KBSampler(tmp_path / "kb_run.txt", eng, 20, 1e-4, fresh=True)
    ta = OR.TestArea(tmp_path / "ta.txt", eng, model, model.molecules(), 50, 5e-4, fresh=True, evaluator=ev)
    for out in (kb_d, ta):
        out.sample(eng, 0)
        out.close()
        assert np.array_equal(eng.state(positions=True).getPositions(asNumpy=True)._value, before)
    kb_r.sample(eng, 0)
    kb_r.close()
    d, r = (np.loadtxt(tmp_path / f, comments="#", ndmin=2)[0] for f in ("kb_double.txt", "kb_run.txt"))
    assert np.isfinite(d[1]) and abs(d[1] - r[1]) < 0.05 * max(50.0, abs(d[1]))
    # the run's own (mixed-precision) samples take the float32-matched strain (SIGMA-F32-1), the double ones 1e-4
    assert "# strain " in (tmp_path / "kb_run.txt").read_text(encoding="utf-8")
    assert "# strain " not in (tmp_path / "kb_double.txt").read_text(encoding="utf-8")
    assert OS.read_kb_precision(tmp_path, "kb_double.txt")["segments"][0]["every"] == 40
    assert OS.read_kb_precision(tmp_path, "kb_double.txt")["precision"] == "double"
    assert OS.read_kb_precision(tmp_path, "kb_run.txt")["precision"] == "mixed"
    assert "# sigma_precision double" in (tmp_path / "ta.txt").read_text(encoding="utf-8")
    # a resumed segment says how it samples
    OR.KBSampler(tmp_path / "kb_double.txt", eng, 40, 1e-4, fresh=False, evaluator=eng, step=400).close()
    assert OS.read_kb_precision(tmp_path, "kb_double.txt")["segments"][1] == {
        "from_step": 400, "precision": "mixed", "where": eng.sigma_label, "every": 40}
    # ... and keeps the run's interval when it moves to a machine without FP64 (or with it)
    r = OR.Runner.__new__(OR.Runner)
    r.folder, r.cfg = tmp_path, {"kb_every": 20, "kb_every_double": 40}
    assert r.kb_interval(ev, fresh=True) == 40 and r.kb_interval(eng, fresh=True) == 20
    assert r.kb_interval(eng, fresh=False) == 20                          # no sigma_kb.txt yet: as a new run
    (tmp_path / "sigma_kb.txt").write_bytes((tmp_path / "kb_double.txt").read_bytes())
    assert r.kb_interval(eng, fresh=False) == 40
    (tmp_path / "sigma_kb.txt").write_text("# TimeStep sigma_mN_m dU_kcal\n0 1.0 0.0\n", encoding="utf-8")
    assert r.kb_interval(ev, fresh=False) == 20                           # a run from before GPU-SCREEN-2
    r.cfg = {"kb_every": 0, "kb_every_double": 40}
    assert r.kb_interval(ev) == 0


# --------------------------------------------------------------------------------------- multiple time stepping (MTS-1)
#: run by the OpenMM environment's Python (CPU and Reference platforms only): a plain and an MTS slab engine on the
#: same configuration, then three outer steps of the MTS integrator without friction against velocity-Verlet RESPA
#: written out in numpy on the Reference platform (and three more after an exact restore, which keeps its forces)
_MTS_SCRIPT = r'''
import json, sys
import numpy as np
import openmm as mm
from pathlib import Path
from quantabench.md import openmm_engine as OE
from quantabench.md import openmm_run as OR

folder, split = Path(sys.argv[1]), sys.argv[2]
model = OE.load_model(folder / "system.data", folder / "ff.params")
meta = OE.read_setup(folder)
phys = OE.physics_from_setup(meta, "slab")
cfg = {**meta["config"], "mts_every": 2, "mts_split": split}
kw = dict(platform="CPU", precision="mixed", device=None, threads=1, box_A=model.box_len, barostat=False, shift=True)
plain, mts = OR.Engine(model, phys, cfg, **kw), OR.Engine(model, phys, cfg, mts=True, **kw)
v = np.random.default_rng(3).normal(0.0, 0.3, (model.n_atoms, 3))
v -= (model.masses[:, None] * v).sum(axis=0) / model.masses.sum()          # no net momentum (CMMotionRemover)
for e in (plain, mts):
    OE.set_state(e.context, model, velocities=False)
    e.context.setVelocities(v)
    e.forces_changed()
out = {"mts_every": mts.mts_every, "plain_every": plain.mts_every, "dyn": sorted(mts.dyn_groups)}
masses = model.masses[:, None]
out["ke_synced"] = [mts.context.getState(getEnergy=True).getKineticEnergy()._value,
                    float(0.5 * (masses * v**2).sum())]                 # reported = on-step after a set
st_p, st_m = plain.state(energy=True), mts.state(energy=True)
out["pe"] = [st_p.getPotentialEnergy()._value, st_m.getPotentialEnergy()._value]
fp = plain.context.getState(getForces=True, groups=plain.dyn_groups).getForces(asNumpy=True)._value
fm = mts.context.getState(getForces=True, groups=mts.dyn_groups).getForces(asNumpy=True)._value
out["max_dF_rel"] = float(np.abs(fm - fp).max() / np.abs(fp).max())
for name, e in (("plain", plain), ("mts", mts)):
    kb = OR.KBSampler(folder / f"kb_{name}.txt", e, 20, 1e-4, fresh=True)
    kb.sample(e, 0)
    kb.close()
    ta = OR.TestArea(folder / f"ta_{name}.txt", e, model, model.molecules(), 50, 2e-4, fresh=True)
    out[f"ta_groups_{name}"] = sorted(ta.groups)
    ta.sample(e, 0)
    ta.close()
    out[f"kb_{name}"] = float(np.loadtxt(folder / f"kb_{name}.txt", comments="#", ndmin=2)[0, 1])
    out[f"ta_{name}"] = [float(x) for x in np.loadtxt(folder / f"ta_{name}.txt", comments="#", ndmin=2)[0, 1:3]]

# RESPA: three outer steps (2 x 1 fs inner), friction 0
mts.integrator.setFriction(0.0)
st = mts.context.getState(getPositions=True, getVelocities=True)
x0, v0 = st.getPositions(asNumpy=True)._value, st.getVelocities(asNumpy=True)._value
mts.step(6)
mid = mts.context.getState(getPositions=True, getVelocities=True)
mts.restore(mid)                                         # exact: the kept forces stay valid
mts.step(6)
xm = mts.context.getState(getPositions=True).getPositions(asNumpy=True)._value
vm = np.array([[c for c in r] for r in mts.integrator.getPerDofVariableByName("vm")])
out["ke_reported"] = [mts.context.getState(getEnergy=True).getKineticEnergy()._value,
                      float(0.5 * (masses * vm**2).sum())]              # the velocities after the last O step
ref = OE.build_system(model, phys)
slow, fast, _ = OE.mts_split(ref, split, plain.dyn_groups)
ctx = mm.Context(ref, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
x, vel, m, dt, k = x0.copy(), v0.copy(), model.masses[:, None], 0.002, 2

def force(groups):
    ctx.setPositions(x)
    return ctx.getState(getForces=True, groups=set(groups)).getForces(asNumpy=True)._value

for _ in range(6):
    vel = vel + 0.5 * dt * force(slow) / m
    for _ in range(k):
        vel = vel + 0.5 * (dt / k) * force(fast) / m
        x = x + (dt / k) * vel
        vel = vel + 0.5 * (dt / k) * force(fast) / m
    vel = vel + 0.5 * dt * force(slow) / m
out["respa_max_dx_nm"] = float(np.abs(xm - x).max())
out["moved_nm"] = float(np.abs(xm - x0).max())
print(json.dumps(out))
'''


@pytest.mark.parametrize("split", ["nonbonded", "reciprocal"])
def test_mts_engine_sees_the_whole_energy_and_steps_as_respa(omm_python, molecules, tmp_path, split):
    """MTS-1 on OpenMM's CPU platform: the MTS engine's energy and forces are the plain engine's (the reciprocal
    group included), its σ and test-area samples in the run's own context agree with the plain engine's within
    single-precision noise, and its integrator (forces kept between steps) takes the steps of velocity-Verlet RESPA
    without friction, computed independently in double precision, also after an exact restore."""
    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="ewald",
                             dump_every=0, engine="openmm")
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    (tmp_path / "mts_check.py").write_text(_MTS_SCRIPT, encoding="utf-8")
    out = subprocess.run([omm_python, str(tmp_path / "mts_check.py"), str(tmp_path), split], capture_output=True,
                         text=True, timeout=900, env=OE.openmm_env(omm_python, 1))
    assert out.returncode == 0, out.stderr[-3000:]
    r = json.loads(out.stdout.strip().splitlines()[-1])
    assert r["mts_every"] == 2 and r["plain_every"] == 1
    assert (OE.RECIP_GROUP in r["dyn"]) == (split == "reciprocal")
    assert OE.RECIP_GROUP in r["ta_groups_mts"] or split == "nonbonded"
    assert r["pe"][1] == pytest.approx(r["pe"][0], rel=1e-5, abs=1e-3) and r["max_dF_rel"] < 1e-4
    assert abs(r["kb_mts"] - r["kb_plain"]) < 0.05 * max(50.0, abs(r["kb_plain"]))
    assert np.allclose(r["ta_mts"], r["ta_plain"], rtol=0.05, atol=0.02)
    assert r["moved_nm"] > 1e-3 and r["respa_max_dx_nm"] < 1e-5, r
    for reported, expected in (r["ke_synced"], r["ke_reported"]):            # kJ/mol
        assert reported == pytest.approx(expected, rel=1e-5)


def test_mts_is_opt_in_checked_and_recorded(molecules, tmp_path):
    """MTS-1: off by default; only with OpenMM; every interval of the slab counted in steps a multiple of mts_every;
    --mts OUTER/INNER with INNER the time step; recorded in liquid_setup.json, run.json and README.txt; the
    pre-flight check puts the outer step against the fastest bond's period."""
    import argparse
    from dataclasses import asdict

    from quantabench import cli_md
    from quantabench.md import preflight as PF

    base = dict(size="pilot", dispersion="ewald", engine="openmm")
    assert L.LiquidSlabConfig(**base).resolved().mts_every == 1
    assert "2/1 fs" in L.LiquidSlabConfig(**base, mts_every=2).resolved().mts_text()
    with pytest.raises(ValueError, match="multiples of 3"):
        L.LiquidSlabConfig(**base, mts_every=3).resolved()                    # kb_every 20, profile_every 100, ...
    with pytest.raises(ValueError, match="OpenMM option"):
        L.LiquidSlabConfig(size="pilot", dispersion="ewald", engine="lammps", mts_every=2).resolved()
    with pytest.raises(ValueError, match="mts_split"):
        L.LiquidSlabConfig(**base, mts_every=2, mts_split="bonded").resolved()
    assert cli_md._mts_arg("4/2") == (4.0, 2.0) and cli_md._mts_arg("off") == "off"
    with pytest.raises(argparse.ArgumentTypeError):
        cli_md._mts_arg("3/2")
    ns = argparse.Namespace(mts=(2.0, 1.0), mts_split="reciprocal")
    assert cli_md._mts_kwargs(ns) == {"mts_every": 2, "mts_split": "reciprocal", "mts_source": "set",
                                      "mts_why": "--mts 2/1"}                      # MTS-2: a set choice, recorded
    with pytest.raises(SystemExit, match="INNER must be the time step"):
        cli_md._mts_kwargs(argparse.Namespace(mts=(4.0, 2.0), mts_split=None))
    with pytest.raises(SystemExit, match="needs --mts"):
        cli_md._mts_kwargs(argparse.Namespace(mts=None, mts_split="reciprocal"))

    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="ewald",
                             dump_every=0, engine="openmm", mts_every=2)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    meta = json.loads((tmp_path / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["config"]["mts_every"] == 2 and meta["config"]["mts_split"] == "nonbonded"
    run = json.loads((tmp_path / "run.json").read_text(encoding="utf-8"))
    eng = run["parameterization"]["physics"]["engine"]
    assert eng["mts_every"] == 2 and "BAOAB-RESPA" in eng["mts"]
    assert "Multiple time stepping: 2/1 fs" in (tmp_path / "README.txt").read_text(encoding="utf-8")
    ok = [c for c in run["parameterization"]["checks"] if c["id"] == "mts"]
    assert ok and ok[0]["severity"] == "ok" and ok[0]["values"]["outer_fs"] == 2.0
    resolved = L.LiquidSlabConfig(**{**asdict(cfg), "mts_every": 1}).resolved()
    every16 = dict(kb_every=80, kb_every_double=80, profile_every=400, ta_every=400, thermo_every=2000,
                   frame_every=2000, momentum_every=2000)                     # multiples of 8 and 16 steps
    for k, severity in ((8, "warning"), (16, "error")):                       # C-F: a period of ~30.7 fs
        d = {**asdict(resolved), **every16, "mts_every": k}
        found = [f for f in PF.check_liquid(tm, d, meta, inputs={}, disk_free=10**12) if f.id == "mts"]
        assert [f.severity for f in found] == [severity], [f.message for f in found]


# --------------------------------------------------------------------------------------- the run's pieces (no OpenMM)
def test_sigma_strain_is_matched_to_float32_rounding():
    """SIGMA-F32-1: below double precision a σ sample's strain moves (at most 5 %) to where the boxes strained by +e
    and −e round to float32 alike in x and y (the direct space's float(L) and PME's float(1/L)); the strain stays
    symmetric at constant volume; in double precision it stays as set."""
    import io

    from quantabench.md import openmm_run as OR

    box = np.array([3.9787522315399997, 3.9787522315399997, 20.13213923597])  # a single-precision run 0.50 low
    zero = np.zeros((1, 3))

    def lateral_differences(e):
        lp, rp = OR.float32_rounding(OR.strained(zero, box, e, None)[1])
        lm, rm = OR.float32_rounding(OR.strained(zero, box, -e, None)[1])
        return np.abs(lp[:2] - lm[:2]).max(), np.abs(rp[:2] - rm[:2]).max()

    _dl0, dr0 = lateral_differences(1e-4)
    assert dr0 > 3e-8                                       # the runs' own strain: the reciprocal boxes differ
    e = OR.float32_matched_strain(box, 1e-4)
    assert e != 1e-4 and abs(e / 1e-4 - 1.0) <= OR.F32_STRAIN_TOLERANCE + 1e-12
    dl, dr = lateral_differences(e)
    assert dl < 2e-9 and dr < 2e-9
    bp, bm = OR.strained(zero, box, e, None)[1], OR.strained(zero, box, -e, None)[1]
    assert math.isclose(np.prod(bp), np.prod(box), rel_tol=1e-14) and math.isclose(np.prod(bm), np.prod(box),
                                                                                   rel_tol=1e-14)
    kb = OR.KBSampler.__new__(OR.KBSampler)
    kb.eps, kb._strains, kb.fh = 1e-4, {}, io.StringIO()
    kb.ev = type("Ev", (), {"precision": "single"})()
    assert kb.strain_for(box) == e and kb.strain_for(box) == e
    assert kb.fh.getvalue().count("# strain ") == 1 and "SIGMA-F32-1" in kb.fh.getvalue()
    kb.ev.precision = "double"
    assert kb.strain_for(box * 1.01) == 1e-4


def test_dcd_append_read_truncate(tmp_path):
    from quantabench.md import dcd, sim

    rng = np.random.default_rng(1)
    frames = [rng.normal(size=(7, 3)) * 10 for _ in range(5)]
    w = dcd.DCDWriter(tmp_path / "t.dcd", 7, 10, 0.01)
    for k, x in enumerate(frames[:3]):
        w.write(k * 10, x, (11.0, 12.0, 13.0))
    w2 = dcd.DCDWriter(tmp_path / "t.dcd", 7, 10, 0.01)           # a later segment continues the file
    assert w2.next_step() == 30
    with pytest.raises(ValueError):
        w2.write(40, frames[3], (11.0, 12.0, 13.0))
    w2.write(30, frames[3], (11.0, 12.0, 13.0))
    w2.write(40, frames[4], (11.0, 12.0, 14.0))
    got = list(dcd.read_frames(tmp_path / "t.dcd"))
    assert [s for s, _x, _b in got] == [0, 10, 20, 30, 40]
    assert np.abs(got[4][1] - frames[4]).max() < 1e-5 and list(got[4][2]) == [11.0, 12.0, 14.0]
    assert [s for s, _x, _b in dcd.read_frames(tmp_path / "t.dcd", after=20)] == [30, 40]
    assert sim.cut_at(tmp_path / "t.dcd", "dcd", 20, keep_step=False) == 3      # a resume at step 20 rewrites it
    assert dcd.frame_steps(tmp_path / "t.dcd") == [0, 10]
    with open(tmp_path / "t.dcd", "ab") as fh:                                  # half a frame left by a crash
        fh.write(b"\0" * 100)
    assert dcd.DCDWriter(tmp_path / "t.dcd", 7, 10, 0.01).next_step() == 20


def test_frames_start_with_the_production(tmp_path, monkeypatch):
    """OPENMM-2: md.openmm_run's Frames writes slab.dcd from ``first`` on (the production's first step): the settle
    part's frames were rerun in double precision for nothing (the σ check and the frame analyses skip them). A resumed
    segment continues the one series, from the production or from a checkpoint still in the settle part."""
    from types import SimpleNamespace

    from quantabench.md import dcd, sim
    from quantabench.md import openmm_run as OR

    monkeypatch.setattr(OR, "wrap_molecules", lambda x, box, masses, mols: x)

    class Eng:                                  # what Frames asks of the run's engine
        step = 0

        def state(self, positions=False):
            return self.step

        def box_A(self, st):
            return np.array([10.0, 11.0, 30.0])

        def pos_A(self, st):
            return np.full((3, 3), float(st))

    model, eng, path = SimpleNamespace(n_atoms=3, masses=np.ones(3)), Eng(), tmp_path / "slab.dcd"

    def run(first: int, start: int, end: int) -> None:
        fr = OR.Frames(path, model, None, 100, 1.0, first=first)
        eng.step = start
        fr.start(eng, start)
        for s in range(start + 1, end + 1):
            eng.step = s
            fr.after(eng, s)

    run(first=550, start=0, end=1000)
    assert dcd.frame_steps(path) == [600, 700, 800, 900, 1000]            # the first multiple of 100 from 550
    sim.cut_at(path, "dcd", 800, keep_step=False)                          # a resume at step 800 rewrites it
    run(first=550, start=800, end=1200)
    assert dcd.frame_steps(path) == list(range(600, 1201, 100))
    got = list(dcd.read_frames(path))
    assert got[0][0] == 600 and np.all(got[0][1] == 600.0) and list(got[0][2]) == [10.0, 11.0, 30.0]
    assert sim.cut_at(path, "dcd", 300, keep_step=False) == 7               # back into the settle part
    run(first=550, start=300, end=700)
    assert dcd.frame_steps(path) == [600, 700]
    path.unlink()
    run(first=0, start=0, end=300)                                         # frames_in_settle, or a folder from before
    assert dcd.frame_steps(path) == [0, 100, 200, 300]
    assert OR.settle_steps({"settle_ns": 2.0, "timestep": 2.0}) == 1_000_000
    assert OR.first_frame_step({"settle_ns": 2.0, "timestep": 1.0, "frames_in_settle": False}) == 2_000_000
    assert OR.first_frame_step({"settle_ns": 2.0, "timestep": 1.0, "frames_in_settle": True}) == 0
    assert OR.first_frame_step({"settle_ns": 2.0, "timestep": 1.0}) == 0    # liquid_setup.json from before OPENMM-2


def test_new_folders_save_frames_from_the_production(molecules, tmp_path):
    """OPENMM-2: a new OpenMM folder records frames_in_settle false (its README says the frames start with the
    production); md liquid-slab --frames-in-settle sets it; a folder written before has no such key and keeps its
    frames from step 0, in load_folder as in md.openmm_run."""
    import json
    from types import SimpleNamespace

    from quantabench import cli_md
    from quantabench.md import openmm_run as OR

    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             dump_every=0, engine="openmm")
    assert cfg.frames_in_settle is False
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    setup = json.loads((tmp_path / "liquid_setup.json").read_text(encoding="utf-8"))
    assert setup["config"]["frames_in_settle"] is False
    assert OR.first_frame_step(setup["config"]) == 2_000_000
    readme = (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert "slab.dcd: frames every 1000 steps (1 ps), from the production (after the 2 ns settle" in readme
    assert L.load_folder(tmp_path)[1].frames_in_settle is False
    del setup["config"]["frames_in_settle"]                                # a folder written before OPENMM-2
    (tmp_path / "liquid_setup.json").write_text(json.dumps(setup), encoding="utf-8")
    assert L.load_folder(tmp_path)[1].frames_in_settle is True and OR.first_frame_step(setup["config"]) == 0
    assert "from the start of the slab" in "\n".join(L.openmm_section(L.load_folder(tmp_path)[1]))
    ns = SimpleNamespace(engine="openmm", frames_in_settle=True)
    assert cli_md._engine_kwargs(ns)["frames_in_settle"] is True
    assert "frames_in_settle" not in cli_md._engine_kwargs(SimpleNamespace(engine="openmm"))


def test_set_engine_rewrites_an_unstarted_folder(molecules, tmp_path):
    from quantabench.md import sim

    tm = molecules["c6f14"]
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion="cutoff12",
                             dump_every=0)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.6)
    assert sim.Run.load(tmp_path).engine == "lammps"
    run = L.set_engine(tmp_path, "openmm", kb_every=50, frame_every=500)
    assert run.engine == "openmm" and run.variant == "" and any("OpenMM" in n for n in run.notes)
    bulk, slab = run.protocol.parts
    assert bulk.input == slab.input == "liquid_setup.json" and slab.restart_files == ["slab.state.a.xml",
                                                                                      "slab.state.b.xml"]
    kinds = {o.name: (o.kind, o.every, o.rewrites_start) for o in slab.outputs}
    assert kinds["slab.dcd"] == ("dcd", 500, True) and kinds["sigma_kb.txt"] == ("ave/time", 50, True)
    assert "pressure_tensor.txt" not in kinds
    assert kinds["test_area.txt"] == ("ave/time", 200, True)   # TA-DEFAULT: auto, decided per segment, may be written
    assert run.protocol.pause_every % 500 == 0 and run.protocol.pause_every % 50 == 0
    _tm, cfg2, _meta = L.load_folder(tmp_path)
    assert cfg2.engine == "openmm" and cfg2.kb_every == 50
    assert "ENGINE: OpenMM" in (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert run.parameterization.physics["engine"]["name"] == "openmm"
    run.segments.append(sim.Segment(n=1, part="bulk", status="paused"))
    run.save(tmp_path)
    with pytest.raises(sim.RunError, match="has started"):
        L.set_engine(tmp_path, "lammps")
    with pytest.raises(ValueError):
        L.LiquidSlabConfig(engine="gromacs").resolved()


def test_benchmark_variants_and_recommendation_know_openmm():
    from quantabench.md import bench
    from quantabench.md import long_range as LR

    assert bench.parse_variant("openmm-gpu").name == "openmm-gpu-cutoff16"
    assert bench.parse_variants("default,openmm")[-2:] == ["openmm-gpu-ewald", "openmm-gpu-cutoff16"]
    assert bench.parse_variant("OpenMM-CPU-ewald").name == "openmm-cpu-ewald"
    with pytest.raises(ValueError):
        bench.parse_variant("openmm-tpu-cutoff16")
    recs = {"variants": {"openmm-gpu-cutoff16@slab": {"ns_per_day": 90.0, "atoms": 9780, "accelerator": "openmm",
                                                       "platform": "OpenCL", "precision": "single", "check": "ok"},
                         "cpu-ewald@slab": {"ns_per_day": 7.0, "atoms": 9780, "threads": 8}}}
    est = bench.estimate_hours(recs, 9780, 12.0, dispersion="cutoff16")
    assert est[0].variant == "openmm-gpu-cutoff16" and est[0].hours == pytest.approx(12.0 / 90.0 * 24.0)
    assert "OpenMM OpenCL single" in " ".join(bench.describe_lines(recs))
    ok, detail = bench.check_energy({"pe": 497.40, "evdwl": -2234.4, "ecoul": 5000.0, "elong": 1400.0},
                                    {"pe": 497.80})
    assert ok == "ok" and "497.800" in detail
    m = LR.MachineInfo(True, "test", engine="openmm", benchmark=recs)
    rec = LR.recommend_long_range("slab", (40.3, 40.3, 200.9), n_atoms=9780, machine=m)
    assert (rec.method, rec.cutoff, rec.accelerator) == ("cutoff", 16.0, "gpu") and "OpenMM" in rec.reason
    # pilot B's σ as MD-LR-2 corrected it (11.71 as run), and what A-fine shows, as in LAMMPS' reason
    assert "11.41 ± 0.30 vs 11.25" in rec.reason and "11.71" not in rec.reason
    assert "9.6 % below" in rec.reason and "12.62" in rec.reason
    assert rec.ns_per_day == pytest.approx(90.0) and rec.speed_source == "benchmark"
    ref = LR.recommend_long_range("slab", (40.3, 40.3, 200.9), n_atoms=9780, machine=m, purpose="reference")
    assert (ref.method, ref.accelerator) == ("ewald", "gpu") and "LJ-PME" in ref.reason
    # GPU-SCREEN-1: the model is checked against A-fine; on a GPU without FP64 the samples at the run's precision
    # are not usable as they are with LJ-PME
    assert any("0.3 mN/m high with LJ-PME" in n and "no FP64" in n for n in ref.notes)
    assert not any("has not yet been checked" in n for n in ref.notes)
    assert not any("GPU stays idle" in n for n in ref.notes)
    assert any("σ screen on a GPU with FP64" in n for n in rec.notes)


def test_a_gpu_with_fp64_makes_ljpme_the_sigma_screen():
    """GPU-SCREEN-2 (Brandon, 2026-11-27): on OpenMM with a GPU that has FP64 a slab's recommendation is LJ-PME on the
    GPU with double-precision σ samples, its speed this machine's benchmark of that (never a LAMMPS row's), else the
    pilot table's OpenMM row; without FP64 (Apple) the OpenMM screen stays 16 Å + tail; LAMMPS with its GPU package
    keeps 16 Å + tail and points at OpenMM's LJ-PME."""
    from quantabench.md import long_range as LR

    row = LR.PILOT_TABLE["openmm-ljpme-fp64"]
    assert row.engine == "openmm" and row.method == "ewald" and row.accelerator == "gpu" and row.threads == 1
    box = (40.3, 40.3, 200.9)
    fp64 = LR.MachineInfo(True, "test", engine="openmm", fp64=True)
    rec = LR.recommend_long_range("slab", box, n_atoms=9780, machine=fp64)
    assert (rec.method, rec.cutoff, rec.accelerator, rec.dispersion) == ("ewald", 12.0, "gpu", "ewald")
    assert "LJ-PME" in rec.reason and "double precision" in rec.reason and "A-fine" in rec.reason
    assert "9.6 % low" in rec.reason and f"{row.sigma_raw:.2f} ± {row.sigma_err:.2f}" in rec.reason
    assert rec.speed_source == "pilot table" and rec.ns_per_day == pytest.approx(row.ns_per_day)
    assert "OpenMM on the GPU, 1 CPU thread" in rec.speed_basis
    assert any("double precision" in n and "40 fs" in n for n in rec.notes)
    assert any("quick option" in n and "16 Å" in n for n in rec.notes) and not rec.warnings
    assert not any("GPU stays idle" in n or "0.3 mN/m high" in n for n in rec.notes)
    recs = {"variants": {"openmm-gpu-ewald@slab": {"ns_per_day": 50.0, "atoms": 9780, "accelerator": "openmm",
                                                   "platform": "OpenCL", "precision": "mixed", "check": "ok",
                                                   "long_range": LR.describe(LR.settings("ewald")),
                                                   "sigma_samples": {"precision": "double", "every": 40}}}}
    bm = LR.MachineInfo(True, "test", engine="openmm", fp64=True, benchmark=recs)
    b = LR.recommend_long_range("slab", box, n_atoms=9780, machine=bm)
    assert b.ns_per_day == pytest.approx(50.0) and b.speed_source == "benchmark"
    ref = LR.recommend_long_range("slab", box, n_atoms=9780, machine=fp64, purpose="reference")
    assert (ref.method, ref.accelerator) == ("ewald", "gpu") and any("reference protocol stays" in n for n in ref.notes)
    narrow = LR.recommend_long_range("slab", (30.0, 30.0, 180.0), machine=fp64)            # 16 Å would not fit
    assert (narrow.method, narrow.cutoff, narrow.accelerator) == ("ewald", 12.0, "gpu")
    assert not any("quick option" in n for n in narrow.notes)
    apple = LR.recommend_long_range("slab", box, n_atoms=9780, machine=LR.MachineInfo(True, "test", engine="openmm",
                                                                                         fp64=False))
    assert (apple.method, apple.cutoff) == ("cutoff", 16.0) and apple.ns_per_day is None   # no LAMMPS speed quoted
    cpu = LR.recommend_long_range("slab", box, n_atoms=9780, machine=LR.MachineInfo(False, "test", engine="openmm"))
    assert (cpu.method, cpu.accelerator) == ("ewald", "cpu") and cpu.ns_per_day is None
    assert any("σ screen is full long-range dispersion" in n
               for n in LR.notes_for(LR.settings("cutoff", 16), "slab", fp64))
    assert not any("σ screen is full long-range dispersion" in n
                   for n in LR.notes_for(LR.settings("cutoff", 16), "slab",
                                         LR.MachineInfo(True, "t", engine="openmm", fp64=False)))
    lmp_gpu = LR.recommend_long_range("slab", box, n_atoms=9780, machine=True)
    assert (lmp_gpu.method, lmp_gpu.cutoff) == ("cutoff", 16.0) and "9.6 % below" in lmp_gpu.reason
    assert any("GPU σ screen (--engine openmm" in n for n in lmp_gpu.notes)
    assert LR.MachineInfo(True, "t", engine="openmm", fp64=True).to_dict()["fp64"] is True


def test_fp64_is_verified_and_decides_where_sigma_samples_go(monkeypatch):
    """GPU-SCREEN-2: a GPU platform has FP64 only when describe_platforms' double-precision context really computes in
    double (``fp64_check``); ``sigma_precision`` then puts the σ samples in a second double-precision context (auto),
    refuses "double" on a GPU without it (Apple), and leaves a run that is already double, or the CPU, to its own
    context."""
    tower = {"platforms": [{"name": "CPU", "precisions": ["mixed"]},
                          {"name": "OpenCL", "precisions": ["single", "mixed", "double"], "devices": ["gfx1200"],
                           "fp64": True, "fp64_note": "double precision verified (test energies within 3.0e-03)"}]}
    mac = {"platforms": [{"name": "OpenCL", "precisions": ["single"], "devices": ["Apple M3 Max"], "fp64": False,
                          "fp64_note": "no double-precision context (no FP64 on this device)"}]}
    emulated = {"platforms": [{"name": "OpenCL", "precisions": ["single", "mixed", "double"], "fp64": False,
                               "fp64_note": "the double-precision context does not compute in double"}]}
    old = {"platforms": [{"name": "CUDA", "precisions": ["single", "mixed", "double"]}]}      # before GPU-SCREEN-2
    assert OE.has_fp64(tower) and OE.has_fp64(tower, "OpenCL") and not OE.has_fp64(tower, "CUDA")
    assert not OE.has_fp64(mac) and not OE.has_fp64(emulated) and OE.has_fp64(old) and not OE.has_fp64({})
    assert any("FP64 verified: σ samples in double precision" in x for x in OE.platform_lines(tower))
    assert any("no mixed or double" in x and "the run's precision" in x for x in OE.platform_lines(mac))
    assert any("no usable FP64" in x for x in OE.platform_lines(emulated))
    sp = OE.sigma_precision
    assert sp("auto", "OpenCL", "mixed", True) == "double" and sp("auto", "CUDA", "single", True) == "double"
    assert sp("auto", "OpenCL", "single", False) == "run" and sp("run", "OpenCL", "mixed", True) == "run"
    assert sp("auto", "OpenCL", "double", True) == "run" and sp("double", "HIP", "double", True) == "run"
    assert sp("auto", "CPU", "mixed", False) == "run" and sp("double", "CPU", "mixed", False) == "double"
    assert sp("auto", "Reference", "double", False) == "run" and OE.sigma_platform("CPU") == "Reference"
    assert OE.sigma_platform("OpenCL") == "OpenCL"
    with pytest.raises(ValueError, match="Apple"):
        sp("double", "OpenCL", "single", False)
    with pytest.raises(ValueError):
        sp("quad", "OpenCL", "mixed", True)
    # the run's defaults and the benchmark's agree
    cfg = L.LiquidSlabConfig()
    assert (cfg.kb_every, cfg.kb_every_double, cfg.sigma_precision) == (OE.KB_EVERY, OE.KB_EVERY_DOUBLE, "auto")
    with pytest.raises(ValueError, match="sigma_precision"):
        L.LiquidSlabConfig(engine="openmm", sigma_precision="quad").resolved()
    # the supervisor: where the samples go, in the segment's build record and on the command line
    from quantabench.md import supervisor as SV

    info = SV.OpenMMInfo("python", "test", {"version": "8.6.1", **tower})
    assert SV.choose_sigma_precision(Path("nowhere"), info, "OpenCL:mixed") == "double"
    assert SV.choose_sigma_precision(Path("nowhere"), SV.OpenMMInfo("p", "t", mac), "OpenCL:single") == "run"
    rec = SV.openmm_build_record(info, "OpenCL:mixed", "double")
    assert rec["sigma_precision"] == "double" and rec["sigma_context"] == "separate (double)"
    assert SV.openmm_build_record(info, "OpenCL:mixed", "run")["sigma_precision"] == "mixed"
    cmd, _n, _env = SV.openmm_command(info, "slab", "log.slab", "OpenCL:mixed", 1, None, "double")
    assert cmd[-2:] == ["--sigma-precision", "double"]
    if __import__("importlib.util").util.find_spec("openmm") is not None:
        ok, why = OE.fp64_check("Reference")
        assert ok and "verified" in why


def test_ljpme_mesh_is_always_given():
    """GPU-SCREEN-1: LJ-PME gets a mesh even when the folder names none (``disp_grid`` "accuracy", or a folder written
    before MD-LR): OpenMM given a G and a zero mesh computes −inf on its CPU platform and crashes on Reference. The
    rule (G 2.77 / rc, h ≤ 0.52 / G) gives A-fine's own 18 x 18 x 90 for its slab box."""
    g, n = OE.ljpme_parameters(OE.Physics(lj="pme", cutoff_A=12.0), (40.4457, 40.4457, 201.187))
    assert g == pytest.approx(2.77 / 12.0) and n == (18, 18, 90)
    assert OE.ljpme_parameters(OE.Physics(lj="pme", disp_gewald=0.2717, disp_spacing=1.0), (40.0, 40.0, 200.0)) == (
        0.2717, (40, 40, 200))
    meta = {"molecule": {}, "config": {"dispersion": "ewald", "cutoff": 12.0, "disp_grid": "accuracy",
                                       "kspace_accuracy": 1e-6}}
    phys = OE.physics_from_setup(meta, "slab")
    assert phys.lj == "pme" and phys.disp_spacing is None and phys.ewald_tolerance == 1e-5
    assert OE.ljpme_parameters(phys, (40.0, 40.0, 200.0))[1] == (18, 18, 89)


def _openmm_like_folder(folder: Path, kb_bias: float = 0.0, n: int = 40_000, every: int = 20, frame_every: int = 1000,
                        seed: int = 2) -> None:
    """A slab folder as an OpenMM run leaves it: slab_box.txt, sigma_kb.txt (σ samples every ``every`` steps),
    pressure_tensor.txt at the frames (the rerun: the same σ, ``kb_bias`` below the on-the-fly samples), run.json."""
    import json

    rng = np.random.default_rng(seed)
    lz = 200.0
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "slab_box.txt").write_text(f"QB_SLAB lx 40 ly 40 lz {lz} zlo 0 zhi {lz} dt 1 p_every {every} "
                                         f"settle_steps 0 production_steps {n * every} T 298.15 rc 16 bulk_lz 100 "
                                         "engine openmm\n", encoding="utf-8")
    steps = np.arange(0, n * every, every)
    sig = 12.0 + 300.0 * rng.normal(size=len(steps))
    np.savetxt(folder / "sigma_kb.txt", np.column_stack([steps, sig, np.zeros_like(sig)]),
               header="TimeStep sigma_mN_m dU_kcal", fmt="%.8g")
    fs = steps[steps % frame_every == 0]
    s_frames = sig[steps % frame_every == 0] - kb_bias + 0.05 * rng.normal(size=len(fs))
    pzz = s_frames / (lz / 2 * 0.0101325)                     # Pxx = Pyy = 0: σ = (Lz/2) Pzz
    np.savetxt(folder / "pressure_tensor.txt", np.column_stack([fs, 0 * fs, 0 * fs, pzz]), fmt="%.10g",
               header="TimeStep c_thermo_press[1] c_thermo_press[2] c_thermo_press[3]")
    (folder / "run.json").write_text(json.dumps({"engine": "openmm", "segments": []}), encoding="utf-8")


def test_analyze_takes_the_checked_on_the_fly_samples(tmp_path):
    from quantabench.md import openmm_sigma as OS
    from quantabench.md import surface_tension as S

    _openmm_like_folder(tmp_path / "ok")
    r = S.analyze(tmp_path / "ok", skip_ns=0.0, block_ns=0.1)
    s = r["sigma"]
    assert r["engine"] == "openmm" and s["source"].startswith("on the fly") and s["check"]["ok"]
    assert OS.read_kb_precision(tmp_path / "ok") is None and "sigma_precision" not in s   # a file from before
    # GPU-SCREEN-2: sigma_kb.txt says where its samples were evaluated, per segment
    kb = tmp_path / "ok" / "sigma_kb.txt"
    body = kb.read_text(encoding="utf-8").splitlines()
    tag = "# sigma_precision double (double precision, a second OpenCL context on the run's device); every 20 steps"
    kb.write_text("\n".join([body[0], tag, *body[1:]]) + "\n", encoding="utf-8")
    prec = OS.read_kb_precision(tmp_path / "ok")
    assert prec["precision"] == "double" and prec["segments"] == [
        {"from_step": 0, "precision": "double", "where": tag[len("# sigma_precision double ("):-len("); every 20 steps")],
         "every": 20}]
    r = S.analyze(tmp_path / "ok", skip_ns=0.0, block_ns=0.1)
    assert r["sigma"]["sigma_precision"] == "double" and r["sigma"]["source"].startswith("on the fly in double")
    assert "on the fly in double precision" in S.format_report(r)
    with open(kb, "a", encoding="utf-8") as fh:               # a segment resumed on a GPU without FP64
        fh.write("# segment from step 800000\n# sigma_precision single (single precision, the run's own OpenCL "
                 "context); every 20 steps\n")
    prec = OS.read_kb_precision(tmp_path / "ok")
    assert prec["precision"] == "mixed segments: double, single" and prec["segments"][1]["from_step"] == 800_000
    assert any("different precisions" in n for n in S.analyze(tmp_path / "ok", skip_ns=0.0, block_ns=0.1)["notes"])
    assert s["n_samples"] == 40_000 and s["sample_every_fs"] == 20 and abs(s["mean_mN_m"] - 12.0) < 5 * s["sem_mN_m"]
    assert r["sigma_rerun"]["n_samples"] == 800 and r["sigma_rerun"]["sem_mN_m"] > 2 * s["sem_mN_m"]
    assert "on the fly − rerun" in S.format_report(r)
    assert r["sigma_estimator"] == "on-the-fly"


def test_the_frame_check_offset_is_reported_beside_sigma(tmp_path, capsys):
    """Brandon (2026-11-29): "I don't want to be flippantly adding a constant to the surface tension." σ is the
    on-the-fly mean with its statistical error; the frame check's offset (on the fly − rerun on the same frames) is a
    systematic term beside it, ok when small next to the statistical error (or 1 % of σ), warn otherwise. The
    corrected value is stored, and leads only with --sigma-estimator corrected; the rerun's σ with rerun."""
    from quantabench import cli
    from quantabench.md import surface_tension as S

    _openmm_like_folder(tmp_path / "biased", kb_bias=1.0)
    r = S.analyze(tmp_path / "biased", skip_ns=0.0, block_ns=0.1)
    s, fc = r["sigma"], r["sigma_frame_check"]
    assert r["sigma_estimator"] == s["estimator"] == "on-the-fly" and "offset_mN_m" not in s
    assert fc["offset_mN_m"] == pytest.approx(1.0, abs=0.01) and fc["n"] == 800 and not fc["strict_ok"]
    assert fc["relative"] == pytest.approx(fc["offset_mN_m"] / s["mean_mN_m"])
    assert fc["of_stat_error"] == pytest.approx(fc["offset_mN_m"] / s["sem_mN_m"])
    assert not fc["ok"] and "not recorded" in fc["meaning"]                  # a sigma_kb.txt without its tag
    line = next(c for c in r["checks"] if "on-the-fly" in c["check"])
    assert not line["ok"] and line["warn"] and "--sigma-estimator corrected" in line["detail"]
    corr = r["sigma_corrected"]
    assert corr["mean_mN_m"] == pytest.approx(s["mean_mN_m"] - fc["offset_mN_m"])
    assert corr["sem_mN_m"] == pytest.approx(math.hypot(s["sem_mN_m"], fc["offset_sem_mN_m"]))
    assert r["sigma_rerun"]["n_samples"] == 800 and s["n_samples"] == 40_000 and "sigma_on_the_fly" not in r
    md = S.format_report(r)
    assert f"- σ = {s['mean_mN_m']:.2f} ± {s['sem_mN_m']:.2f} mN/m (stat; on-the-fly); frame check: on the fly − rerun = +1.0" in md
    assert "frame check, a systematic term (not in σ)" in md and "σ corrected by the frame check (not the headline" in md
    assert "**warn**: on-the-fly sigma vs the double-precision rerun" in md
    # the corrected value, or the rerun, lead only when asked for
    rc = S.analyze(tmp_path / "biased", skip_ns=0.0, block_ns=0.1, estimator="corrected")
    assert rc["sigma_estimator"] == "corrected" and rc["sigma"]["mean_mN_m"] == pytest.approx(corr["mean_mN_m"])
    assert rc["sigma_on_the_fly"]["mean_mN_m"] == pytest.approx(s["mean_mN_m"]) and "σ on the fly before" in \
        S.format_report(rc)
    rr = S.analyze(tmp_path / "biased", skip_ns=0.0, block_ns=0.1, estimator="rerun")
    assert rr["sigma_estimator"] == "rerun" and rr["sigma"]["n_samples"] == 800 and "sigma_rerun" not in rr
    with pytest.raises(ValueError, match="estimator"):
        S.analyze(tmp_path / "biased", estimator="best")
    assert cli.main(["md", "surface-tension", str(tmp_path / "biased"), "--skip-ns", "0", "--block-ns", "0.1",
                     "--rerun", "none", "--sigma-estimator", "corrected", "--json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["sigma_estimator"] == "corrected" and out["sigma_frame_check"]["offset_mN_m"] == pytest.approx(1.0, abs=0.01)
    js = json.loads((tmp_path / "biased" / "surface_tension.json").read_text(encoding="utf-8"))
    assert js["sigma_estimator"] == "corrected" and "sigma_corrected" in js
    # a small offset (C6F6's +0.117 against 1.06, C9F20's +0.29 against 0.97) is ok beside σ
    _openmm_like_folder(tmp_path / "small", kb_bias=0.3)
    r = S.analyze(tmp_path / "small", skip_ns=0.0, block_ns=0.1)
    fc = r["sigma_frame_check"]
    assert fc["ok"] and fc["of_stat_error"] < S.FRAME_CHECK_STAT and not fc["strict_ok"]
    assert r["sigma_estimator"] == "on-the-fly" and next(c for c in r["checks"] if "on-the-fly" in c["check"])["ok"]
    kb = tmp_path / "small" / "sigma_kb.txt"
    body = kb.read_text(encoding="utf-8").splitlines()
    kb.write_text("\n".join([body[0], "# sigma_precision double (double precision, a second OpenCL context on the "
                              "run's device); every 20 steps", *body[1:]]) + "\n", encoding="utf-8")
    fc = S.analyze(tmp_path / "small", skip_ns=0.0, block_ns=0.1)["sigma_frame_check"]
    assert fc["precision"] == "double" and "OpenMM-vs-LAMMPS" in fc["meaning"]
    # an offset under 1 % of σ is ok whatever the statistical error
    assert S.frame_check({"mean_diff_mN_m": 0.05, "sem_diff_mN_m": 0.001, "n": 500, "ok": False},
                         {"mean_mN_m": 12.0, "sem_mN_m": 0.01})["ok"]
    assert not S.frame_check({"mean_diff_mN_m": 0.3, "sem_diff_mN_m": 0.01, "n": 500, "ok": False},
                             {"mean_mN_m": 12.0, "sem_mN_m": 0.2})["ok"]


def _with_frames(folder: Path, frame_every: int = 1000, n_frames: int = 800, keep: int | None = None) -> None:
    """slab.dcd (3 atoms) at the steps of ``_openmm_like_folder``'s rerun rows, and liquid_setup.json."""
    import json

    from quantabench.md import dcd

    w = dcd.DCDWriter(folder / "slab.dcd", 3, frame_every, frame_every / 1000.0)
    for k in range(n_frames):
        w.write(k * frame_every, np.full((3, 3), float(k)), (40.0, 40.0, 200.0))
    cfg = {"frame_every": frame_every, **({} if keep is None else {"frame_keep_every": keep})}
    (folder / "liquid_setup.json").write_text(json.dumps({"config": cfg}), encoding="utf-8")


def test_frames_are_thinned_only_after_the_check_passes(tmp_path, monkeypatch, capsys):
    """Brandon, 2026-11-24: once the frames are rerun and the on-the-fly σ has passed its check, every 10th frame
    is kept (frame_keep_every) and the rest deleted; never before (slab part running, frames not rerun, check
    failed), and pressure_tensor.txt keeps every row, so the analysis is unchanged."""
    from types import SimpleNamespace

    from quantabench import cli
    from quantabench.md import dcd, sim
    from quantabench.md import openmm_sigma as OS
    from quantabench.md import surface_tension as S

    state = {"done": False}
    monkeypatch.setattr(sim.Run, "load", staticmethod(lambda f: SimpleNamespace(part_done=lambda p: state["done"])))
    ok = tmp_path / "ok"
    _openmm_like_folder(ok)
    _with_frames(ok)
    r = S.analyze(ok, skip_ns=0.0, block_ns=0.1)
    chk = r["sigma"]["check"]
    assert chk["ok"] and L.LiquidSlabConfig().frame_keep_every == 10
    size = (ok / "slab.dcd").stat().st_size
    out = OS.thin_frames(ok, chk)                                       # the slab part is still running
    assert not out["thinned"] and "not finished" in out["why"] and (ok / "slab.dcd").stat().st_size == size
    state["done"] = True
    assert "not passed" in OS.thin_frames(ok, None)["why"]
    assert "not passed" in OS.thin_frames(ok, {**chk, "ok": False})["why"]
    assert "every frame stays" in OS.thin_frames(ok, chk, keep_every=0)["why"]
    w = dcd.DCDWriter(ok / "slab.dcd", 3, 1000, 1.0)                    # a frame without its rerun row
    w.write(800_000, np.zeros((3, 3)), (40.0, 40.0, 200.0))
    assert "1 frames are not in" in OS.thin_frames(ok, chk)["why"]
    dcd.truncate(ok / "slab.dcd", 799_000, keep_step=True)
    assert dcd.frame_steps(ok / "slab.dcd")[-1] == 799_000 and not (ok / OS.THINNED_FILE).exists()

    args = ["md", "surface-tension", str(ok), "--skip-ns", "0", "--block-ns", "0.1", "--rerun", "none"]
    assert cli.main([*args, "--keep-frames"]) == 0
    assert len(dcd.frame_steps(ok / "slab.dcd")) == 800
    assert cli.main(args) == 0
    assert "Kept every 10th frame of slab.dcd (800 -> 80 frames" in capsys.readouterr().err
    steps = dcd.frame_steps(ok / "slab.dcd")
    assert steps == list(range(0, 800_000, 10_000)) and dcd.read_header(ok / "slab.dcd").every == 10_000
    got = list(dcd.read_frames(ok / "slab.dcd"))
    assert got[3][0] == 30_000 and np.all(got[3][1] == 30.0)          # the frames kept are the ones at those steps
    rec = OS.thinned(ok)
    assert (rec["frames_before"], rec["frames_after"], rec["last_step"]) == (800, 80, 799_000)
    assert rec["bytes_after"] < rec["bytes_before"] / 9 and rec["check"]["ok"]
    assert "every 10th kept after the check passed: 800 → 80" in (ok / "surface_tension.md").read_text(encoding="utf-8")
    assert len(OS.done_steps(ok)) == 800 and OS.pending_frames(ok) == 0
    assert OS.rerun(ok, "openmm")["method"] == "none" and len(OS.done_steps(ok)) == 800   # its rows stay
    again = S.analyze(ok, skip_ns=0.0, block_ns=0.1)
    assert again["sigma"]["mean_mN_m"] == r["sigma"]["mean_mN_m"] and again["sigma_rerun"]["n_samples"] == 800
    assert OS.thin_frames(ok, chk)["why"] == "thinned earlier" and dcd.frame_steps(ok / "slab.dcd") == steps
    with pytest.raises(ValueError, match="in the file"):
        dcd.DCDWriter(ok / "slab.dcd", 3, 1000, 1.0)                    # a thinned file is not continued

    biased = tmp_path / "biased"                                        # the check fails: every frame stays
    _openmm_like_folder(biased, kb_bias=1.0)
    _with_frames(biased)
    assert cli.main(["md", "surface-tension", str(biased), "--skip-ns", "0", "--block-ns", "0.1", "--rerun",
                     "none"]) == 0
    assert len(dcd.frame_steps(biased / "slab.dcd")) == 800 and not (biased / OS.THINNED_FILE).exists()
    off = tmp_path / "off"
    _openmm_like_folder(off)
    _with_frames(off, keep=0)
    assert cli.main(["md", "surface-tension", str(off), "--skip-ns", "0", "--block-ns", "0.1", "--rerun",
                     "none"]) == 0
    assert len(dcd.frame_steps(off / "slab.dcd")) == 800


# --------------------------------------------------------------------------------------- a real OpenMM run
def _tiny(**kw):
    base = dict(lateral=18.0, slab_thickness=18.0, packing="lattice", dispersion="cutoff8", thermo_every=100,
                warmup_ps=0.2, compress_ps=0.5, bulk_ns=0.0013, settle_ns=0.0005, production_ns=0.0025,
                pressure_every=10, profile_every=10, profile_repeat=10, profile_freq=100, restart_every=1000,
                dump_every=0, vacuum=20.0, engine="openmm", frame_every=100, kb_every=20, ta_every=50,
                # aligned (SLAB-START-1): a random-orientation lattice starts at about a fifth of the density, and a
                # 0.5 ps compression of it to the liquid's is too violent for this tiny protocol (50 ps is fine)
                orientation="aligned")
    base.update(kw)
    return L.LiquidSlabConfig(**base)


def test_openmm_run_pauses_resumes_and_gives_sigma(omm_python, tmp_path):
    """A tiny hexane slab through the run supervisor on OpenMM's CPU platform: a pause in the slab and a resume give
    one series of frames, on-the-fly σ samples and density profiles; md surface-tension reruns the frames (LAMMPS
    where it is found, else OpenMM's CPU platform) and checks the on-the-fly samples against them."""
    from quantabench import cli
    from quantabench.md import dcd, sim
    from quantabench.md import supervisor as SV
    from quantabench.md import surface_tension as S

    folder = tmp_path / "hexane"
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    L.write_liquid_slab(tm, folder, _tiny(), density_estimate=0.66)

    def pause_once():
        p = sim.read_json(folder / sim.PROGRESS_FILE) or {}
        if p.get("part") == "slab" and (p.get("step") or 0) >= 500 and not (folder / "paused.flag").exists():
            (folder / "STOP").write_text("pause", encoding="utf-8")
            (folder / "paused.flag").write_text("", encoding="utf-8")
        return False

    run = SV.Supervisor(folder, variant="cpu", threads=1, priority="low", echo=None, progress_every_s=0.1,
                        should_stop=pause_once).run()
    assert run.state == "paused", [s.__dict__ for s in run.segments]
    seg = run.segments[-1]
    assert seg.part == "slab" and seg.end["kind"] == "xml" and seg.end["step"] % run.protocol.pause_every == 0
    assert seg.variant == "openmm-cpu-mixed" and seg.build["engine"] == "openmm" and seg.ns_per_day > 0
    run = SV.Supervisor(folder, threads=1, priority="low", echo=None, resume=True).run()
    assert run.state == "done" and run.segments[-1].start["kind"] == "xml"
    end = run.protocol.parts[1].last_step
    kb = np.loadtxt(folder / "sigma_kb.txt", comments="#")
    assert kb[0, 0] == 0 and kb[-1, 0] == end and np.all(np.diff(kb[:, 0]) == 20)
    settle = 500                                    # settle_ns 0.0005 at 1 fs: frames from the production (OPENMM-2)
    assert dcd.frame_steps(folder / "slab.dcd") == list(range(settle, end + 1, 100))
    steps, _z, _rho = S.read_profiles(folder / "density_profile.txt")
    assert list(steps) == list(range(100, end + 1, 100))
    b = S.read_bulk_density(folder / "bulk_density.txt")
    assert len(b) >= 1 and 0.3 < b[-1, 1] < 1.2
    for name in ("bulk_final.data", "slab_start.data", "slab_final.data", "slab_final.xml", "slab_box.txt"):
        assert (folder / name).is_file(), name
    assert cli.main(["md", "surface-tension", str(folder), "--skip-ns", "0.0002", "--threads", "1"]) == 0
    r = S.analyze(folder, skip_ns=0.0002)
    assert r["engine"] == "openmm" and np.isfinite(r["sigma"]["mean_mN_m"])
    chk = r["sigma"].get("check") or (r.get("sigma_on_the_fly") or {}).get("check")
    assert chk and chk["n"] >= 20
    # LAMMPS' virial (Coulomb k-space at 1e-6) and OpenMM's strain derivative of the same frames agree closely
    assert abs(chk["mean_diff_mN_m"]) <= 0.1 + 3 * chk["sem_diff_mN_m"], chk     # per-frame noise: the CPU platform
    assert "sigma_test_area" in r
    from quantabench.md import openmm_sigma as OS

    if chk["ok"]:                     # every 10th frame kept once the check passed; the analysis is unchanged
        assert dcd.frame_steps(folder / "slab.dcd") == list(range(1000, end + 1, 1000)) and OS.thinned(folder)
        assert OS.pending_frames(folder) == 0 and S.analyze(folder, skip_ns=0.0002)["sigma"] == r["sigma"]
    else:
        assert dcd.frame_steps(folder / "slab.dcd") == list(range(settle, end + 1, 100))


def test_openmm_run_slab_with_mts(omm_python, tmp_path):
    """MTS-1 through md.openmm_run on OpenMM's CPU platform (named, so no platform probe): a tiny hexane bulk without
    MTS, then its slab with the nonbonded forces every 2 steps: the log says so, the σ samples keep their steps, the
    temperature stays at the thermostat's, and a segment resumed from a periodic state file runs to the end."""
    import re

    folder = tmp_path / "hexane"
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    L.write_liquid_slab(tm, folder, _tiny(mts_every=2), density_estimate=0.66)
    env = OE.openmm_env(omm_python, 1)
    base = [omm_python, "-m", "quantabench.md.openmm_run", str(folder), "--platform", "CPU", "--precision", "mixed",
            "--threads", "1", "--sigma-precision", "run"]
    for part, log, extra in (("bulk", "log.bulk", []), ("slab", "log.slab", []),
                             ("slab", "log.slab.seg2", ["--checkpoint", "slab.state.a.xml"])):
        out = subprocess.run([*base, "--part", part, "--log", log, *extra], capture_output=True, text=True,
                             timeout=900, env=env)
        assert out.returncode == 0, (folder / log).read_text(encoding="utf-8")[-3000:] + out.stderr[-2000:]
    slab = (folder / "log.slab").read_text(encoding="utf-8")
    assert "QB_MTS multiple time stepping (nonbonded)" in slab and "QB_SLAB done" in slab
    assert "QB_MTS" not in (folder / "log.bulk").read_text(encoding="utf-8")
    seg2 = (folder / "log.slab.seg2").read_text(encoding="utf-8")
    assert "QB_RESUME slab from slab.state.a.xml at step 1000" in seg2 and "QB_SLAB done" in seg2
    temps = [float(x.split()[2]) for x in slab.splitlines() if re.match(r"^\d+ \d+\.\d+ \d+\.\d+ ", x)]
    assert len(temps) >= 10 and 250.0 < float(np.mean(temps[2:])) < 350.0, temps
    kb = (folder / "sigma_kb.txt").read_text(encoding="utf-8").split("# segment from step 1000")
    first = np.loadtxt(kb[0].splitlines(), comments="#", ndmin=2)
    assert len(kb) == 2 and list(first[:, 0].astype(int)) == list(range(0, 3001, 20))
    assert np.all(np.isfinite(first[:, 1]))


def test_settings_engines_tab_has_the_md_engine_and_its_note(tmp_path):
    """Settings > Engines > Molecular dynamics: the MD engine (Automatic by default) with the note on what OpenMM
    gives, saved for this computer only (Brandon, 2026-11-24), and the OpenMM Python path among the programs."""
    from conftest import HAS_DISPLAY

    if not HAS_DISPLAY:
        pytest.skip("needs a display")
    from PySide6.QtWidgets import QApplication, QLabel

    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = QApplication.instance() or QApplication([])
    s = sm.Settings(output_dir=str(tmp_path))
    s.engines.machine_md_engine = {"other-pc": "lammps"}
    d = SettingsDialog(s, None)
    try:
        assert d.md_engine.currentData() == "auto" and "openmm_python" in d.program_paths
        note = d.findChild(QLabel, "md_engine_note")
        assert note is not None and note.text() == L.ENGINE_NOTE and "single precision on Apple GPUs" in note.text()
        d.md_engine.setCurrentIndex(d.md_engine.findData("openmm"))
        out = d.result_settings()
        assert out.engines.md_engine == "auto"                         # the shared default is not changed
        assert out.md_engine_for() == "openmm" and out.md_engine_for("other-pc") == "lammps"
        assert "engines.machine_md_engine" in sm._machine_entry(out.dist.machine_updated, None)
    finally:
        d.reject()
        d.deleteLater()
        app.processEvents()


def test_md_engine_is_set_per_computer_and_automatic_by_default(tmp_path, monkeypatch):
    """engines.machine_md_engine: one entry per computer, which wins over engines.md_engine ("auto" by default:
    OpenMM where OpenMM sees a usable GPU, else LAMMPS); settings.save keeps the other computers' entries."""
    import quantabench.settings as settings_mod
    from quantabench import cli_md
    from quantabench.md import openmm_engine as OE

    s = settings_mod.Settings(output_dir=str(tmp_path))
    assert s.engines.md_engine == "auto" and s.md_engine_for(scope=True) == ("auto", "all machines")
    s.set_md_engine_for("LAMMPS", "Lab PC")
    assert s.engines.machine_md_engine == {"lab-pc": "lammps"}
    assert s.md_engine_for("lab_pc", scope=True) == ("lammps", "this machine") and s.md_engine_for("mac") == "auto"
    s.engines.md_engine = "openmm"
    assert s.md_engine_for("mac", scope=True) == ("openmm", "all machines") and s.md_engine_for("lab-pc") == "lammps"
    s.engines.machine_md_engine["mac"] = "fast"                       # not an engine: the shared one
    assert s.md_engine_for("mac") == "openmm"
    s.set_md_engine_for("", "lab-pc")
    assert "lab-pc" not in s.engines.machine_md_engine
    with pytest.raises(ValueError, match="MD engine"):
        s.set_md_engine_for("gromacs")
    assert ("engines", "machine_md_engine") in settings_mod.PER_MACHINE_TABLES      # merged entry by entry on save
    back = settings_mod.Settings.from_dict(s.to_dict())
    assert back.engines.machine_md_engine == s.engines.machine_md_engine

    gpu = {"platforms": [{"name": "CPU", "precisions": ["mixed"], "devices": []},
                         {"name": "OpenCL", "precisions": ["single"], "devices": ["Apple M3 Max"]}]}
    cpu = {"platforms": [{"name": "Reference", "precisions": ["double"]}, {"name": "CPU", "precisions": ["mixed"]}]}
    assert OE.usable_gpu(gpu) == "OpenCL on Apple M3 Max (single)" and OE.usable_gpu(cpu) == "" == OE.usable_gpu({})
    s = settings_mod.Settings(output_dir=str(tmp_path))
    monkeypatch.setattr(settings_mod, "load", lambda *a, **k: s)
    for desc, engine in ((gpu, "openmm"), (cpu, "lammps")):
        monkeypatch.setattr(OE, "probe_platforms", lambda *a, _d=desc, **k: _d)
        got, why = cli_md.default_engine(with_reason=True)
        assert got == engine and why.startswith("automatic") and cli_md.default_engine() == engine
    s.set_md_engine_for("lammps")                                     # this computer's own choice wins
    assert cli_md.default_engine(with_reason=True) == ("lammps", "set for this machine")


def test_openmm_does_not_import_from_the_run_folder():
    """FIX-16: ``python -m`` puts the working directory first on the path; the OpenMM Python is told not to."""
    env = OE.openmm_env("python3", 2)
    assert env["PYTHONSAFEPATH"] == "1" and Path(env["PYTHONPATH"].split(os.pathsep)[0]) == Path(OE.__file__).resolve().parents[2]
