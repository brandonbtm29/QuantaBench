"""SLAB-START-1: the start of a liquid slab (random orientations on the lattice, a conformer ensemble, a melt-and-cool
in both engines' protocols) and the isotropy checks (md.isotropy: the bulk's order after its NPT and the slab's per
production block, against the isotropic baseline for the same number of molecules)."""

import json
import math
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import dcd, sim
from quantabench.md import forcefield as F
from quantabench.md import isotropy as I
from quantabench.md import liquid as L
from quantabench.md import surface_tension as S

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
C4F10 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
C6F6 = "Fc1c(F)c(F)c(F)c(F)c1F"


@pytest.fixture(scope="module")
def c6f14():
    return F.type_molecule(C6F14, "C6F14", "oplsaa")


@pytest.fixture(scope="module")
def c4f10():
    return F.type_molecule(C4F10, "C4F10", "oplsaa")


def _masses(tm):
    return np.array([tm.lj_types[t].mass for t in tm.atom_types])


def _old_pack_lattice(tm, n, box, tolerance, seed):
    """md.liquid.pack_lattice as it was before SLAB-START-1 (main e87079c), for the aligned start's regression."""
    ref = L._aligned(tm.positions)
    ext = ref.max(axis=0) - ref.min(axis=0) + tolerance
    b = np.asarray(box, dtype=float)
    s = 1.0
    while True:
        counts = np.maximum(1, np.floor(s * b / ext)).astype(int)
        if int(np.prod(counts)) >= n:
            break
        s *= 1.01
    big = s * b
    spacing = big / counts
    rng = np.random.default_rng(seed)
    sites = np.sort(rng.choice(int(np.prod(counts)), size=n, replace=False))
    flip = ref * np.array([-1.0, -1.0, 1.0])
    out = np.empty((n, len(ref), 3))
    for m, site in enumerate(sites):
        ix, iy, iz = np.unravel_index(site, counts)
        centre = (np.array([ix, iy, iz]) + 0.5) * spacing
        out[m] = (flip if (ix + iy + iz) % 2 else ref) + centre
    return out.reshape(-1, 3), (float(big[0]), float(big[1]), float(big[2]))


def _pair_distances(x):
    d = x[:, None, :] - x[None, :, :]
    return np.sqrt((d * d).sum(axis=2))


# ------------------------------------------------------------------------------------------- orientations
def test_aligned_lattice_is_the_start_before_slab_start(c6f14):
    """--orientation aligned reproduces today's builds: the same positions and box, number for number."""
    for n, box, seed in ((50, (30.0, 30.0, 40.0), 1), (120, (34.0, 34.0, 60.0), 20261120)):
        old = _old_pack_lattice(c6f14, n, box, 2.0, seed)
        for new in (L.pack_lattice(c6f14, n, box, 2.0, seed), L.pack_lattice(c6f14, n, box, 2.0, seed, "aligned")):
            assert new[1] == old[1] and np.array_equal(new[0], old[0])
    u, _c = I.molecule_axes(old[0], 120, "long", np.tile(_masses(c6f14), 120))
    assert I.nematic(u)[0] == pytest.approx(1.0) and I.axis_p2(u)[0] == pytest.approx(1.0, abs=1e-3)   # mass-weighted


def test_random_lattice_turns_every_molecule(c6f14):
    n, tol = 200, 2.0
    pos, box = L.pack_lattice(c6f14, n, (34.0, 34.0, 60.0), tol, 5, orientation="random")
    assert pos.shape == (n * 20, 3) and np.all(pos > -1e-6) and np.all(pos < np.array(box) + 1e-6)
    assert L.min_contact(pos, 20, box) >= tol - 1e-6                 # cells clear any turn
    ref = _pair_distances(c6f14.positions)
    mols = pos.reshape(n, 20, 3)
    for m in (0, 77, n - 1):                                         # rigid rotations: the shape is kept
        assert np.allclose(_pair_distances(mols[m]), ref, atol=1e-9)
    o = I.box_order(pos, n, "long", np.tile(_masses(c6f14), n))
    assert o["ok"] and o["S"] < o["baseline"]["p99"]                  # isotropic, as random vectors
    again, box2 = L.pack_lattice(c6f14, n, (34.0, 34.0, 60.0), tol, 5, orientation="random")
    assert box2 == box and np.array_equal(again, pos)                 # seeded
    aligned = L.pack_lattice(c6f14, n, (34.0, 34.0, 60.0), tol, 5)[1]
    assert np.prod(box) > np.prod(aligned)                            # a lower start density
    R = L.random_rotations(np.random.default_rng(0), 500)
    assert np.allclose(np.einsum("nij,nkj->nik", R, R), np.eye(3), atol=1e-12) and np.allclose(np.linalg.det(R), 1.0)
    assert abs(R[:, :, 0].mean(axis=0)).max() < 0.1                   # no preferred direction
    with pytest.raises(ValueError, match="orientation"):
        L.pack_lattice(c6f14, 10, (30.0, 30.0, 30.0), 2.0, 1, orientation="sideways")


def test_folder_records_the_start(c6f14, tmp_path):
    assert L.LiquidSlabConfig().conformers == "auto"                   # CONF-START-1; 1 is the start before it
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=24.0, packing="lattice", conformers=1)
    assert cfg.orientation == "random" and cfg.anneal_temperature is None
    s = L.write_liquid_slab(c6f14, tmp_path / "r", cfg, density_estimate=1.67)
    meta = json.loads((tmp_path / "r" / "liquid_setup.json").read_text(encoding="utf-8"))
    st = meta["start"]
    assert st["orientation"] == "random" and st["conformers"]["n"] == 1 and st["anneal"] is None
    assert st["isotropy"]["S"] < st["isotropy"]["baseline"]["p99"] and st["isotropy"]["axis"] == "long"
    assert meta["config"]["orientation"] == "random" and "random orientations" in meta["notes"][0]
    run = json.loads((tmp_path / "r" / "run.json").read_text(encoding="utf-8"))
    assert run["system"]["packing"]["orientation"] == "random" and run["system"]["packing"]["conformers"] == 1
    readme = (tmp_path / "r" / "README.txt").read_text(encoding="utf-8")
    assert "THE START (SLAB-START-1)" in readme and "random orientations" in readme and "Melt-and-cool: none" in readme
    assert s.start == st
    a = L.write_liquid_slab(c6f14, tmp_path / "a", L.LiquidSlabConfig(lateral=34.0, slab_thickness=24.0, conformers=1,
                                                                     packing="lattice", orientation="aligned"),
                            density_estimate=1.67)
    assert a.start["isotropy"]["S"] == pytest.approx(1.0) and not a.start["isotropy"]["ok"]
    # a folder written before SLAB-START-1 (no orientation in its config) was aligned
    p = tmp_path / "a" / "liquid_setup.json"
    m = json.loads(p.read_text(encoding="utf-8"))
    del m["config"]["orientation"]
    p.write_text(json.dumps(m), encoding="utf-8")
    assert L.load_folder(tmp_path / "a")[1].orientation == "aligned"
    with pytest.raises(ValueError, match="orientation"):
        L.LiquidSlabConfig(orientation="tilted").resolved()


# ------------------------------------------------------------------------------------------- conformers
def test_conformer_ensemble_seeds_the_box(c4f10, tmp_path):
    ens = L.conformer_ensemble(c4f10, 4, temperature=298.15, window_kcal=3.0, seed=11)
    k = len(ens.positions)
    assert 1 <= k <= 4 and len(ens.energies_kcal) == k and ens.energies_kcal[0] == 0.0
    assert sum(ens.weights) == pytest.approx(1.0) and all(e <= 3.0 + 1e-9 for e in ens.energies_kcal)
    assert np.allclose(ens.positions[0], F.prepare_molecule(C4F10, seed=11).GetConformer().GetPositions())
    for n in (7, 100, 333):
        c = ens.counts(n)
        assert sum(c) == n and all(abs(ci - n * w) < 1.0 for ci, w in zip(c, ens.weights))
        a = ens.assignment(n, 11)
        assert np.bincount(a, minlength=k).tolist() == c and np.array_equal(a, ens.assignment(n, 11))
    # a hand-made ensemble of two distinct conformers: each molecule gets one, in the counts of the weights
    flat = np.array(c4f10.positions, dtype=float)
    other = flat.copy()
    other[:, 2] *= 1.05                                               # a different shape (stretched along z)
    two = L.ConformerEnsemble([flat, other], [0.0, 0.4], [0.75, 0.25], "test")
    cfg = L.LiquidSlabConfig(lateral=30.0, n_molecules=40, packing="lattice", seed=3)
    s = L.write_liquid_slab(c4f10, tmp_path / "two", cfg, density_estimate=1.6, ensemble=two, force=True)
    meta = json.loads((tmp_path / "two" / "liquid_setup.json").read_text(encoding="utf-8"))
    conf = meta["start"]["conformers"]
    assert conf["n"] == 2 and conf["molecules"] == [30, 10] and conf["method"] == "test"
    from quantabench.md import openmm_engine as OE

    model = OE.load_model(tmp_path / "two" / "system.data")
    x = model.positions.reshape(40, c4f10.n_atoms, 3)
    d_flat, d_other = _pair_distances(flat), _pair_distances(other)
    kinds = [0 if np.allclose(_pair_distances(m), d_flat, atol=1e-4) else
             1 if np.allclose(_pair_distances(m), d_other, atol=1e-4) else -1 for m in x]
    assert kinds.count(0) == 30 and kinds.count(1) == 10
    assert kinds == two.assignment(40, 3).tolist()
    assert "Conformers: 2" in (tmp_path / "two" / "README.txt").read_text(encoding="utf-8") and s.n_molecules == 40
    with pytest.raises(ValueError, match="conformers"):
        L.LiquidSlabConfig(conformers=0).resolved()


def _fake_run_folder(root: Path, tm, rows: list[tuple[float, np.ndarray]], shuffle: list[int]) -> None:
    """A QuantaBench run folder with one molecule: <id>/<id>_summary.json and <id>_conformers.sdf whose atoms are in
    another order (``shuffle``), with QB_RelEnergy_kcal and QB_Method."""
    from rdkit import Chem

    mol = Chem.AddHs(Chem.MolFromSmiles(tm.smiles))
    new = Chem.RenumberAtoms(mol, shuffle)
    d = root / "x1"
    d.mkdir(parents=True)
    (d / "x1_summary.json").write_text(json.dumps({"status": "ok", "smiles": tm.smiles, "method": "tblite-gfn2"}),
                                       encoding="utf-8")
    w = Chem.SDWriter(str(d / "x1_conformers.sdf"))
    for rank, (e, pos) in enumerate(rows):
        m = Chem.Mol(new)
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, j in enumerate(shuffle):                               # new atom i is old atom j
            conf.SetAtomPosition(i, [float(v) for v in pos[j]])
        m.RemoveAllConformers()
        m.AddConformer(conf, assignId=True)
        m.SetProp("QB_Rank", str(rank))
        m.SetProp("QB_Method", "tblite-gfn2")
        m.SetProp("QB_RelEnergy_kcal", f"{e:.6f}")
        w.write(m)
    w.close()


def test_conformers_from_a_run_folder(c4f10, tmp_path):
    base = np.array(c4f10.positions, dtype=float)
    rows = [(0.9, base * 1.01), (0.0, base), (5.0, base * 1.02), (0.4, base * 0.99)]
    shuffle = list(range(c4f10.n_atoms))[::-1]
    _fake_run_folder(tmp_path / "run", c4f10, rows, shuffle)
    ens = L.conformer_ensemble(c4f10, 3, temperature=298.15, window_kcal=3.0, source=tmp_path / "run")
    assert ens.energies_kcal == pytest.approx([0.0, 0.4, 0.9]) and ens.source == str(tmp_path / "run")
    # matched by the bonds: the conformer's atoms in the typed molecule's order up to a symmetry of the molecule
    # (equivalent atoms, here the chain read from its other end, may come back relabelled: the same geometry), so the
    # bonds have the conformer's bond lengths and every distance is there (SDF coordinates: 4 decimals)
    for got, want in ((ens.positions[0], base), (ens.positions[1], base * 0.99), (ens.positions[2], base * 1.01)):
        bl = lambda x: sorted(float(np.linalg.norm(x[i] - x[j])) for i, j, _t in c4f10.bonds)   # noqa: E731
        assert np.allclose(bl(got), bl(want), atol=1e-3)
        assert np.allclose(np.sort(_pair_distances(got).ravel()), np.sort(_pair_distances(want).ravel()), atol=1e-3)
    assert "tblite-gfn2" in ens.method and ens.weights[0] > ens.weights[1] > ens.weights[2]
    cfg = L.LiquidSlabConfig(lateral=30.0, n_molecules=30, packing="lattice", conformers=3,
                             conformers_from=str(tmp_path / "run"))
    s = L.write_liquid_slab(c4f10, tmp_path / "slab", cfg, density_estimate=1.6, force=True)
    assert s.start["conformers"]["n"] == 3 and sum(s.start["conformers"]["molecules"]) == 30
    with pytest.raises(ValueError, match="no molecule"):
        L.conformer_ensemble(F.type_molecule(C6F14, "C6F14", "oplsaa"), 2, source=tmp_path / "run")
    with pytest.raises(ValueError, match="no such folder"):
        L.conformer_ensemble(c4f10, 2, source=tmp_path / "nowhere")


# ------------------------------------------------------------------------------------------- melt-and-cool
def test_melt_and_cool_in_the_lammps_inputs_and_the_protocol(c6f14, tmp_path):
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", anneal_temperature=400.0,
                             anneal_ps=100.0, cool_ps=150.0)
    L.write_liquid_slab(c6f14, tmp_path, cfg, density_estimate=1.67, force=True)
    bulk = (tmp_path / "in.bulk").read_text(encoding="utf-8")
    for line in ("variable T_anneal       index 400", "variable anneal_ps      index 100",
                 "variable cool_ps        index 150", "variable anneal_end     equal v_compress_end+v_anneal_steps",
                 "variable cool_end       equal v_anneal_end+v_cool_steps",
                 "variable npt_end        equal v_cool_end+v_bulk_steps",
                 "fix             hot all nvt temp ${T_anneal} ${T_anneal} ${tdamp}",
                 "fix             cool all nvt temp ${T_anneal} ${T} ${tdamp}",
                 "run             ${cool_end} upto start ${anneal_end} stop ${cool_end}"):
        assert line in bulk, line
    order = [bulk.index(x) for x in ("fix             squeeze", "fix             hot", "fix             cool",
                                     "fix             npt")]
    assert order == sorted(order)
    proto = sim.Run.load(tmp_path).protocol.part("bulk")
    names = [s.name for s in proto.stages]
    assert names == ["minimize", "warmup", "compress", "anneal", "cool", "npt"]
    st = {s.name: s for s in proto.stages}
    assert (st["anneal"].start, st["anneal"].end) == (70_000, 170_000) and st["cool"].end == 320_000
    assert st["npt"].start == 320_000 and st["npt"].end == 1_320_000 and st["anneal"].kind == st["cool"].kind == "nvt"
    assert "400 K" in st["anneal"].description and "→ 298.15 K" in st["cool"].description
    run = sim.Run.load(tmp_path)
    assert any("melt-and-cool" in n for n in run.notes)
    readme = (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert "melt-and-cool (100 ps NVT at 400 K" in readme and "Melt-and-cool: after the warm-up/compression" in readme
    # a resumed bulk segment skips the stages already done and continues the ramp
    meta = json.loads((tmp_path / "liquid_setup.json").read_text())
    seg = L.resume_input(c6f14, L.load_folder(tmp_path)[1], "bulk", "bulk.pause.restart", seg=2,
                         compress_to=meta["box_target_A"], compress_from=meta["box_packed_A"])
    for label in ("qb_after_anneal", "qb_after_cool"):
        assert f'"jump SELF {label}"' in seg and f"label           {label}" in seg
    assert "upto start ${anneal_end} stop ${cool_end}" in seg and "variable T_anneal       index 400" in seg
    # without it nothing changes; a Packmol-free start without compression anneals after the warm-up
    plain = L.bulk_input(c6f14, L.LiquidSlabConfig().resolved(), None)
    assert "T_anneal" not in plain and "variable npt_end        equal v_warmup_end+v_bulk_steps" in plain
    nc = L.bulk_input(c6f14, L.LiquidSlabConfig(anneal_temperature=380.0).resolved(), None)
    assert "variable anneal_end     equal v_warmup_end+v_anneal_steps" in nc
    for bad in (dict(anneal_temperature=290.0), dict(anneal_temperature=400.0, cool_ps=0.0),
                dict(anneal_temperature=400.0, anneal_ps=-1.0)):
        with pytest.raises(ValueError, match="anneal"):
            L.LiquidSlabConfig(**bad).resolved()
    assert L.LiquidSlabConfig(anneal_temperature=400.0).resolved().anneal_ns == pytest.approx(0.4)


def test_melt_and_cool_in_the_openmm_runner():
    """md.openmm_run: the anneal holds the thermostat at anneal_temperature; the cool's ramp is set from the step,
    so a resumed segment continues it where it stopped."""
    from quantabench.md import openmm_run as OR

    class Integrator:
        def __init__(self):
            self.t = []

        def setTemperature(self, t):
            self.t.append(t)

    eng = SimpleNamespace(integrator=Integrator())
    stage = sim.Stage("cool", "nvt", 1000, 3000, 1.0)
    cool = OR.Cool(400.0, 300.0, stage)
    assert cool.temperature(1000) == 400.0 and cool.temperature(2000) == 350.0 and cool.temperature(3000) == 300.0
    assert cool.temperature(5000) == 300.0 and cool.temperature(0) == 400.0
    cool.start(eng, 2500)                                             # a segment resumed inside the cool
    cool.after(eng, 2550)                                             # not on a 100-step boundary: unchanged
    cool.after(eng, 2600)
    assert eng.integrator.t == [325.0, 320.0]
    r = SimpleNamespace(cfg={"temperature": 298.15, "anneal_temperature": 420.0})
    assert OR.Runner.stage_temperature(r, sim.Stage("anneal", "nvt", 0, 10)) == 420.0
    assert OR.Runner.stage_temperature(r, sim.Stage("npt", "npt", 0, 10)) == 298.15
    r = SimpleNamespace(cfg={"temperature": 298.15})
    assert OR.Runner.stage_temperature(r, sim.Stage("anneal", "nvt", 0, 10)) == 298.15


def test_openmm_blow_up_guard(tmp_path):
    """md.openmm_run stops a run whose thermo row leaves a sane band (l4x, 2026-11-29: T 2.8e14 K and PE 4.8e20
    kcal/mol in one ps, with finite energies, ran 6.5 GPU-hours), after logging the row, and refuses to hand a bulk
    with a far-off temperature or density to the slab."""
    from quantabench.md import openmm_run as OR

    n = 10_000
    assert OR.thermo_problem(301.0, -5000.0, 298.15, -5100.0, n) is None
    assert OR.thermo_problem(2.78e14, 4.8e20, 298.15, 6394.0, n).startswith("temperature 2.78e+14 K")
    assert "outside 0.5-2" in OR.thermo_problem(120.0, -5000.0, 298.15, None, n)
    assert OR.thermo_problem(390.0, 0.0, 400.0, None, n) is None             # the anneal's thermostat: 400 K
    jump = OR.thermo_problem(300.0, 1.0e7, 298.15, 6394.0, n)
    assert jump and "kT per atom" in jump
    assert OR.thermo_problem(300.0, 6394.0 + 0.9 * OR.PE_JUMP_KT * n * 0.0019872043 * 298.15, 298.15, 6394.0, n) is None
    assert "not finite" in OR.thermo_problem(float("nan"), 0.0, 298.15, None, n)
    assert OR.thermo_problem(1e6, 0.0, None, None, n) is None               # no thermostat temperature: no band
    assert OR.bulk_end_problem(297.0, 1.76, 298.15, 1.739) is None
    assert "temperature" in OR.bulk_end_problem(2.6e14, 1.98, 298.15, 1.739)
    assert "density" in OR.bulk_end_problem(300.0, 2.5, 298.15, 1.739)
    assert OR.bulk_end_problem(300.0, 2.5, 298.15, None) is None

    class Log:
        def __init__(self):
            self.lines = []

        def line(self, text=""):
            self.lines.append(text)

    class Eng:
        n = 1000

        def __init__(self, rows):
            self.rows = list(rows)
            self.integrator = SimpleNamespace(getTemperature=lambda: SimpleNamespace(_value=298.15))

        def state(self, **_kw):
            return None

        def thermo(self, _state):
            t, pe = self.rows.pop(0)
            return {"temp": t, "pe": pe, "ke": 1.0, "box": np.array([40.0, 40.0, 100.0]), "density": 1.7}

    guard = OR.guard_settings({})                                          # a folder from before: the defaults
    assert guard == {"t_band": OR.T_BAND, "pe_kt": OR.PE_JUMP_KT, "bulk_t_band": OR.BULK_END_T,
                     "bulk_rho_band": OR.BULK_END_RHO}
    assert OR.guard_settings({"guard": False}) is None
    custom = OR.guard_settings({"guard_t_band": [0.7, 1.5], "guard_pe_kt": 20, "guard_bulk_rho_band": [0.9, 1.1]})
    assert custom["t_band"] == (0.7, 1.5) and custom["pe_kt"] == 20.0 and custom["bulk_rho_band"] == (0.9, 1.1)
    assert OR.thermo_problem(250.0, 0.0, 298.15, None, n, t_band=(0.9, 1.1)).startswith("temperature 250 K")
    assert OR.bulk_end_problem(300.0, 1.6, 298.15, 1.739, rho_band=(0.95, 1.05)).startswith("its density")
    r = SimpleNamespace(log=Log(), prev_pe=None, thermostat_T=OR.Runner.thermostat_T, guard=guard, stage_name="npt")
    eng = Eng([(299.0, -900.0), (301.0, -905.0), (2.8e14, 4.8e20)])
    for k in range(2):
        OR.Runner.thermo_row(r, eng, 1000 * k, float(k), False)
    with pytest.raises(OR.RunFailed, match="blow-up guard"):
        OR.Runner.thermo_row(r, eng, 2000, 2.0, False)
    assert r.log.lines[-1].startswith("2000 2000.0 280000000000000")         # the bad row is in the log first
    # the warm-up has no lower bound (a minimized box takes up kinetic energy); the guard off checks nothing
    r = SimpleNamespace(log=Log(), prev_pe=None, thermostat_T=OR.Runner.thermostat_T, guard=guard, stage_name="warmup")
    OR.Runner.thermo_row(r, Eng([(120.0, -900.0)]), 100, 0.1, False)
    r.stage_name = "compress"
    with pytest.raises(OR.RunFailed, match="outside 0.5-2"):
        OR.Runner.thermo_row(r, Eng([(120.0, -900.0)]), 200, 0.2, False)
    r = SimpleNamespace(log=Log(), prev_pe=None, thermostat_T=OR.Runner.thermostat_T, guard=None, stage_name="npt")
    OR.Runner.thermo_row(r, Eng([(2.8e14, 4.8e20)]), 100, 0.1, False)


def test_the_guard_in_the_lammps_inputs_and_the_record(c6f14, tmp_path):
    """The blow-up guard in LAMMPS' inputs (fix halt on T, QB_ERROR before the pause check, the bulk's end; the
    energy's jump is the supervisor's, GUARD-2), its options, and its record in run.json and README.txt; --no-guard
    writes none of it."""
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", anneal_temperature=400.0,
                             guard_t_band=(0.6, 1.8), guard_pe_kt=50.0)
    L.write_liquid_slab(c6f14, tmp_path / "g", cfg, density_estimate=1.67, force=True)
    bulk = (tmp_path / "g" / "in.bulk").read_text(encoding="utf-8")
    slab = (tmp_path / "g" / "in.slab").read_text(encoding="utf-8")
    for text in (bulk, slab):
        assert "fix             qb_guard all halt ${thermo_every} v_qb_bad > 0.5 error soft" in text
        assert "variable qb_g_tlo        index 0.6" in text and "variable qb_g_thi        index 1.8" in text
        # GUARD-2: the jump is the supervisor's, from the log; the input keeps only a loose backstop on the energy's
        # size, 1e4 kT per atom at the highest temperature, not guard_pe_kt (Brandon, 2026-12-02)
        assert "variable qb_g_pe_max     index 10000 " in text and "variable qb_g_tmax       index 400 " in text
        assert "qb_g_pe " not in text
        assert ("variable        qb_bad equal (temp<v_qb_lo*v_qb_target)||(temp>v_qb_g_thi*v_qb_target)||"
                "(abs(pe)>v_qb_g_pe_max*atoms*0.0019872043*v_qb_g_tmax)\n") in text
        assert "potential energy's jump between thermo rows (at most 50 kT per atom)" in text
        for run in re.finditer(r"^run\s+\$\{\w+_end\} upto.*$", text, re.M):     # every run: the guard, then the pause
            after = text[run.end():].lstrip("\n").splitlines()
            assert after[0].startswith('if "${qb_bad} > 0.5" then "print \'QB_ERROR: blow-up guard') and \
                after[1].startswith('if "$(step) <')
    assert bulk.index("minimize") < bulk.index("fix             qb_guard")         # never during the minimization
    assert "variable        qb_lo equal 0" in bulk and bulk.count("variable        qb_lo equal ${qb_g_tlo}") == 1
    assert bulk.index("variable        qb_lo equal ${qb_g_tlo}") > bulk.index("unfix           warm")
    assert "variable        qb_target equal 400" not in bulk and "variable        qb_target equal ${T_anneal}" in bulk
    assert "variable        qb_target equal ${T_anneal}+(${T}-${T_anneal})*(step-${anneal_end})/" in bulk
    assert "$(density) < 1.2525 || $(density) > 2.0875" in bulk                     # 0.75 / 1.25 x 1.67
    assert bulk.index("QB_ERROR: blow-up guard: the bulk end") < bulk.index("write_data      bulk_final.data")
    assert "variable        qb_lo equal ${qb_g_tlo}" in slab and "qb_lo equal 0" not in slab
    run = json.loads((tmp_path / "g" / "run.json").read_text(encoding="utf-8"))
    g = run["protocol"]["guard"]
    assert g == {"on": True, "temperature_band": [0.6, 1.8], "energy_kt_per_atom": 50.0, "energy_check": "jump",
                 "lammps_energy_backstop_kt_per_atom": 10000.0,
                 "bulk_end_temperature_band": [0.8, 1.2], "bulk_end_density_band": [0.75, 1.25],
                 "bulk_end_plateau_tolerance": 0.05, "every_steps": 1000}
    readme = (tmp_path / "g" / "README.txt").read_text(encoding="utf-8")
    assert "Blow-up guard: on: every 1000 steps T within 0.6-1.8" in readme
    assert ("50 kT per atom of the row before (LAMMPS: checked by the run supervisor, and its input stops at |pe| "
            "over 10000 kT per atom)") in readme
    assert "5% of the NPT's own density plateau" in readme
    seg = L.resume_input(c6f14, L.load_folder(tmp_path / "g")[1], "bulk", "bulk.pause.restart", seg=2,
                         compress_to=[34.0, 34.0, 20.0], compress_from=[40.0, 40.0, 23.5], rho_ref=1.67)
    assert "fix             qb_guard all halt" in seg and seg.index("label           qb_after_warmup") < seg.index(
        "variable        qb_lo equal ${qb_g_tlo}") and "QB_ERROR: blow-up guard: the bulk end" in seg
    off = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", guard=False)
    L.write_liquid_slab(c6f14, tmp_path / "off", off, density_estimate=1.67, force=True)
    for name in ("in.bulk", "in.slab"):
        assert "qb_guard" not in (tmp_path / "off" / name).read_text(encoding="utf-8")
    assert json.loads((tmp_path / "off" / "run.json").read_text(encoding="utf-8"))["protocol"]["guard"] == {"on": False}
    assert "Blow-up guard: off" in (tmp_path / "off" / "README.txt").read_text(encoding="utf-8")
    for bad in (dict(guard_t_band=(1.2, 2.0)), dict(guard_bulk_rho_band=(0.5,)), dict(guard_pe_kt=0.0),
                dict(guard_bulk_plateau=0.0), dict(guard_bulk_plateau=1.5)):
        with pytest.raises(ValueError, match="guard"):
            L.LiquidSlabConfig(**bad).resolved()


def test_the_guard_stops_a_lammps_run(tmp_path):
    """A tiny hexane bulk in LAMMPS (the lmp QuantaBench finds; skipped without one): the default guard lets it through
    the warm-up, compression, a melt-and-cool and the NPT; a tight temperature band stops it with QB_ERROR and exit 3;
    a tight density band at the bulk's end leaves no bulk_final.data. The energy's jump is not the input's (GUARD-2):
    a tiny energy bound runs to the end in lmp, and the supervisor's check of its log (md.guard.ThermoGuard) trips."""
    import os
    import subprocess

    from quantabench.md import bench
    from quantabench.md import guard as G
    from quantabench.md import telemetry as T

    info, why = bench.find_lammps()
    if info is None:
        pytest.skip(why)
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    base = dict(lateral=26.0, slab_thickness=16.0, packing="lattice", dispersion="cutoff12", thermo_every=100,
                warmup_ps=0.2, compress_ps=1.0, bulk_ns=0.001, pressure_every=10, profile_every=10, profile_repeat=10,
                profile_freq=100, restart_every=1000, dump_every=0, vacuum=20.0, engine="lammps",
                anneal_temperature=360.0, anneal_ps=0.3, cool_ps=0.3, orientation="aligned")
    out = {}
    for name, kw in (("ok", {}), ("temperature", {"guard_t_band": (0.999, 1.001)}), ("energy", {"guard_pe_kt": 1e-6}),
                     ("density", {"guard_bulk_rho_band": (0.999, 1.001)})):
        f = tmp_path / name
        L.write_liquid_slab(tm, f, L.LiquidSlabConfig(**base, **kw), density_estimate=0.66,
                            force=True)   # a toy box: its cutoff is over half the bulk box (SIM-3)
        cp = subprocess.run([info.path, "-nocite", "-in", "in.bulk"], cwd=f, capture_output=True, text=True,
                            timeout=900, env={**os.environ, "OMP_NUM_THREADS": "1"})
        log = (f / "log.bulk").read_text(encoding="utf-8", errors="replace")
        out[name] = (cp.returncode, [x for x in log.splitlines() if x.startswith("QB_")], (f / "bulk_final.data").is_file())
    assert out["ok"][0] == 0 and out["ok"][2] and any(x.startswith("QB_BULK done") for x in out["ok"][1])
    assert out["temperature"][0] == 3 and not out["temperature"][2]
    assert any(x.startswith("QB_ERROR: blow-up guard: T") for x in out["temperature"][1])
    assert out["energy"][0] == 0 and out["energy"][2]                      # no energy bound in the input any more
    assert out["density"][0] == 3 and not out["density"][2]
    assert any("the bulk end" in x for x in out["density"][1])
    st = T.summarize_log(tmp_path / "temperature" / "log.bulk")
    assert any("blow-up guard" in e for e in st.errors)                   # what the supervisor reports
    for name, kt, trips in (("ok", G.PE_JUMP_KT, False), ("energy", 1e-6, True)):
        run = sim.Run.load(tmp_path / name)
        part = run.protocol.part("bulk")
        cfg = json.loads((tmp_path / name / "liquid_setup.json").read_text(encoding="utf-8"))["config"]
        g = G.ThermoGuard(run.system.n_atoms, kt, lambda s, p=part, c=cfg: G.thermostat_T(p.stage_at(s), s, c))
        T.LogTail(tmp_path / name / "log.bulk", on_row=g.row).poll()
        assert g.rows > 10 and bool(g.problem) is trips, g.problem


def test_cli_start_options(tmp_path, capsys):
    base = ["md", "liquid-slab", "--smiles", C4F10, "--name", "c4f10", "--lateral", "30", "--molecules", "40",
            "--packing", "lattice", "--engine", "lammps", "--long-range", "ewald", "--gpu", "no"]
    base.append("--force")          # toy boxes: the cutoff reaches half the bulk box (SIM-3)
    assert cli.main([*base, "-o", str(tmp_path / "a"), "--orientation", "aligned", "--anneal-temperature", "380",
                     "--anneal-ps", "50", "--cool-ps", "60", "--conformers", "3", "--conformer-window", "2"]) == 0
    out = capsys.readouterr().out
    assert "start: lattice, aligned orientations; order S = 1.000" in out
    assert "melt-and-cool: 50 ps NVT at 380 K, then a 60 ps linear cool to 298.15 K" in out
    c = json.loads((tmp_path / "a" / "liquid_setup.json").read_text(encoding="utf-8"))["config"]
    assert (c["orientation"], c["anneal_temperature"], c["anneal_ps"], c["cool_ps"], c["conformers"],
            c["conformer_window"]) == ("aligned", 380.0, 50.0, 60.0, 3, 2.0)
    assert (c["guard"], c["guard_t_band"], c["guard_pe_kt"]) == (True, [0.5, 2.0], 100.0)       # the defaults
    assert "blow-up guard: on: every 1000 steps T within 0.5-2 x the thermostat's" in out
    assert cli.main([*base, "-o", str(tmp_path / "b"), "--guard-temperature", "0.6", "1.8", "--guard-energy", "50",
                     "--guard-bulk-temperature", "0.9", "1.1", "--guard-bulk-density", "0.8", "1.2",
                     "--guard-bulk-plateau", "0.1"]) == 0
    out = capsys.readouterr().out
    assert "start: lattice, random orientations" in out and "T within 0.6-1.8" in out
    assert "10% of the NPT's own density plateau" in out
    c = json.loads((tmp_path / "b" / "liquid_setup.json").read_text(encoding="utf-8"))["config"]
    assert (c["guard_t_band"], c["guard_pe_kt"], c["guard_bulk_t_band"], c["guard_bulk_rho_band"],
            c["guard_bulk_plateau"]) == ([0.6, 1.8], 50.0, [0.9, 1.1], [0.8, 1.2], 0.1)
    assert json.loads((tmp_path / "b" / "run.json").read_text(encoding="utf-8"))["protocol"]["guard"][
        "bulk_end_plateau_tolerance"] == 0.1
    assert cli.main([*base, "-o", str(tmp_path / "g"), "--guard-bulk-plateau", "2"]) == 2
    assert cli.main([*base, "-o", str(tmp_path / "e"), "--no-guard"]) == 0
    assert "blow-up guard: off" in capsys.readouterr().out
    assert json.loads((tmp_path / "e" / "liquid_setup.json").read_text(encoding="utf-8"))["config"]["guard"] is False
    assert cli.main([*base, "-o", str(tmp_path / "f"), "--guard-temperature", "1.2", "2"]) == 2
    assert cli.main([*base, "-o", str(tmp_path / "c"), "--anneal-temperature", "250"]) == 2
    assert cli.main([*base, "-o", str(tmp_path / "d"), "--conformers-from", str(tmp_path / "nowhere")]) == 2


# ------------------------------------------------------------------------------------------- isotropy
def test_isotropic_baseline_and_order_parameter():
    b = [I.isotropic_baseline(n) for n in (10, 100, 1000)]
    assert b[0]["mean"] > b[1]["mean"] > b[2]["mean"] > 0 and all(x["p99"] > x["p95"] > x["mean"] for x in b)
    assert b[1]["mean"] == pytest.approx(0.081, abs=0.006)            # ≈ 0.8/√N for random vectors
    assert I.isotropic_baseline(100) == b[1]                          # seeded and cached
    rng = np.random.default_rng(1)
    v = rng.normal(size=(1000, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    s, _d = I.nematic(v)
    assert s < b[2]["p99"] and abs(I.axis_p2(v)).max() < 3 * b[2]["p2_std"]
    z = np.tile([0.0, 0.0, 1.0], (50, 1))
    s, d = I.nematic(z)
    assert s == pytest.approx(1.0) and abs(d[2]) == pytest.approx(1.0) and I.axis_p2(z)[2] == pytest.approx(1.0)
    assert I.axis_kind(F.prepare_molecule(C6F6).GetConformer().GetPositions()) == "normal"
    assert I.axis_kind(F.prepare_molecule(C6F14).GetConformer().GetPositions()) == "long"
    assert I.axis_kind(F.prepare_molecule("FC(F)(F)F").GetConformer().GetPositions()) == "none"
    # neighbour alignment: G2 ~ 1 for independent orientations, > 1 when neighbours align
    c = rng.uniform(0, 30, size=(400, 3))
    assert I.local_g2(v[:400], c, (30, 30, 30), 6.0) == pytest.approx(1.0, abs=0.15)
    pairs = np.repeat(v[:200], 2, axis=0)                             # molecules in parallel pairs, 1 Å apart
    cp = np.repeat(c[:200], 2, axis=0) + np.tile([[0, 0, 0], [1.0, 0, 0]], (200, 1))
    g2 = I.local_g2(pairs, cp, (30, 30, 30), 1.5)
    assert g2 == pytest.approx(2.0, abs=0.05)
    lb = I.liquid_baseline(400, g2)
    assert lb["n_effective"] == round(400 / g2) and lb["mean"] == I.isotropic_baseline(round(400 / g2))["mean"]


def _slab_folder(folder: Path, tm, n: int, ordered=lambda k: False, frames: int = 40, every: int = 50_000,
                 lz: float = 160.0):
    """A slab folder with slab_start.data (``n`` molecules of ``tm``) and slab.dcd: molecules at random places in a
    slab |z - lz/2| < 30 Å of a 40 x 40 x lz box, turned at random, or all along x in the frames ``ordered(k)``."""
    rng = np.random.default_rng(4)
    folder.mkdir(parents=True, exist_ok=True)
    ref = np.asarray(tm.positions, dtype=float) - np.asarray(tm.positions).mean(axis=0)
    ref = L._aligned(tm.positions)
    centres = np.column_stack([rng.uniform(0, 40, n), rng.uniform(0, 40, n), rng.uniform(lz / 2 - 30, lz / 2 + 30, n)])
    pos0 = (ref[None] + centres[:, None]).reshape(-1, 3)
    L.write_data(folder / "slab_start.data", tm, pos0, n, (40.0, 40.0, lz), "test")
    w = dcd.DCDWriter(folder / "slab.dcd", n * tm.n_atoms, every, every / 1000.0)
    for k in range(frames):
        if ordered(k):
            x = ref[None] + centres[:, None]
        else:
            R = L.random_rotations(rng, n)
            x = np.einsum("aj,nij->nai", ref, R) + centres[:, None]
        w.write(k * every, x.reshape(-1, 3), (40.0, 40.0, lz))
    (folder / "run.json").write_text(json.dumps({"engine": "openmm", "segments": []}), encoding="utf-8")


def test_slab_isotropy_per_block(c4f10, tmp_path):
    kw = dict(skip_steps=0, block_steps=500_000, n_blocks=4, z0=30.0, d=3.0, sigma_blocks=[1.0, 2.0, 3.0, 4.0])
    _slab_folder(tmp_path / "iso", c4f10, 150)
    r = I.slab_isotropy(tmp_path / "iso", **kw)
    assert r["source"] == "slab.dcd" and r["axis"] == "long" and len(r["blocks"]) == 4
    assert 0.0 <= r["blocks"][0]["gauche"] <= 1.0                     # C4F10 has a backbone of four carbons
    assert [b["frames"] for b in r["blocks"]] == [10, 10, 10, 10] and r["blocks"][2]["sigma_mN_m"] == 3.0
    c = r["blocks"][0]["centre"]
    assert c["n"] > 50 and c["S"] < r["baselines"]["centre"]["p99"] and abs(c["p2z"]) < 0.2
    assert r["regions_A"]["centre"] == [0.0, 24.0] and r["regions_A"]["interface"] == [24.0, 36.0]
    assert all(x["ok"] for x in r["checks"]) and {x["check"] for x in r["checks"]} == {
        "slab centre isotropic in every block", "slab centre S has no trend"}
    small = I.slab_isotropy(tmp_path / "iso", **{**kw, "max_frames_per_block": 3})
    assert [b["frames"] for b in small["blocks"]] == [3, 3, 3, 3]
    table = "\n".join(I.format_slab_table(r))
    assert "| 0-0.5 | 1.00 |" in table and "isotropic liquid baseline" in table
    # an ordered centre warns
    _slab_folder(tmp_path / "ord", c4f10, 150, ordered=lambda k: k >= 20)
    r = I.slab_isotropy(tmp_path / "ord", **kw)
    first = {x["check"]: x for x in r["checks"]}
    assert first["slab centre isotropic in every block"]["warn"] and r["blocks"][3]["centre"]["S"] > 0.9
    # a centre whose order grows block by block: a trend
    _slab_folder(tmp_path / "trend", c4f10, 150, ordered=lambda k: (k % 10) < (k // 10) * 2)
    r = I.slab_isotropy(tmp_path / "trend", **kw)
    t = {x["check"]: x for x in r["checks"]}["slab centre S has no trend"]
    assert t["warn"] and "+" in t["detail"]
    assert I.slab_isotropy(tmp_path / "nothing", **kw) is None


def test_backbone_gauche_fraction():
    """The carbon backbone of a chain molecule and the share of its C-C-C-C dihedrals that are gauche."""
    def chain_at(phi_deg):                                           # four carbons with a given dihedral
        p = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 1.5]])
        t = math.radians(phi_deg)
        return np.vstack([p, [math.cos(t), math.sin(t), 1.5]])

    x = np.vstack([chain_at(60.0), chain_at(180.0), chain_at(-70.0), chain_at(170.0)])
    assert I.gauche_fraction(x, 4, np.arange(4)) == pytest.approx(0.5)
    model = SimpleNamespace(masses=np.array([12.011, 18.998, 12.011, 12.011, 12.011]),
                            bonds=[(0, 1, 1), (0, 2, 1), (2, 3, 1), (3, 4, 1)])
    assert I.carbon_backbone(model, 5).tolist() == [0, 2, 3, 4]
    ring = SimpleNamespace(masses=np.full(6, 12.011), bonds=[(i, (i + 1) % 6, 1) for i in range(6)])
    assert I.carbon_backbone(ring, 6) is None


def test_bulk_isotropy_and_the_report(c4f10, tmp_path):
    """The bulk check reads system.data and bulk_final.data; md surface-tension shows it and the slab's table."""
    folder = tmp_path / "f"
    cfg = L.LiquidSlabConfig(lateral=30.0, n_molecules=120, packing="lattice", orientation="aligned")
    L.write_liquid_slab(c4f10, folder, cfg, density_estimate=1.6)
    assert I.bulk_isotropy(folder) is None                            # no bulk yet
    (folder / "bulk_final.data").write_text((folder / "system.data").read_text(encoding="utf-8"), encoding="utf-8")
    r = I.write_bulk_isotropy(folder)
    assert r["axis"] == "long" and r["start"]["S"] == pytest.approx(1.0, abs=1e-4) and not r["ok"]
    c = I.bulk_check(r)
    assert c["warn"] and not c["ok"] and "keeps order" in c["detail"] and "(aligned lattice)" in c["detail"]
    assert "backbone gauche" in c["detail"] and 0.0 <= r["after_bulk"]["gauche"] <= 1.0
    assert json.loads((folder / I.ISOTROPY_FILE).read_text(encoding="utf-8"))["bulk"]["ok"] is False
    rnd = tmp_path / "g"
    L.write_liquid_slab(c4f10, rnd, L.LiquidSlabConfig(lateral=30.0, n_molecules=120, packing="lattice"),
                        density_estimate=1.6)
    (rnd / "bulk_final.data").write_text((rnd / "system.data").read_text(encoding="utf-8"), encoding="utf-8")
    ok = I.read_bulk_isotropy(rnd)
    assert ok["ok"] and I.bulk_check(ok)["ok"] and ok["after_bulk"]["liquid_baseline"]["g2"] >= 1.0
    assert (rnd / I.ISOTROPY_FILE).is_file()

    # md surface-tension: an OpenMM-like folder with frames gets both checks and the per-block table
    from test_md_openmm import _openmm_like_folder

    slab = tmp_path / "slab"
    _openmm_like_folder(slab, n=100_000, every=20)
    _slab_folder(slab, c4f10, 150, frames=40, every=50_000, lz=200.0)
    (slab / "bulk_final.data").write_text((rnd / "system.data").read_text(encoding="utf-8"), encoding="utf-8")
    (slab / "system.data").write_text((rnd / "system.data").read_text(encoding="utf-8"), encoding="utf-8")
    rep = S.analyze(slab, skip_ns=0.0, block_ns=0.5)
    names = {c["check"] for c in rep["checks"]}
    assert {"bulk isotropy after the NPT", "slab centre isotropic in every block"} <= names
    assert rep["isotropy_slab"]["blocks"][0]["sigma_mN_m"] == pytest.approx(rep["sigma"]["block_means_mN_m"][0])
    md = S.format_report(rep)
    assert "## Isotropy (SLAB-START-1)" in md and "S centre (n)" in md
    assert "isotropy_slab" not in S.analyze(slab, skip_ns=0.0, block_ns=0.5, isotropy=False)
    assert math.isfinite(rep["sigma"]["mean_mN_m"])
