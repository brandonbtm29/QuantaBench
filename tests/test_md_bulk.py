"""The bulk liquid with its gas phase (SIM-2: ``md.bulk``, ``md.bulk_analysis``, ``md bulk-liquid`` / ``bulk-properties``):
the folder, the analysis on synthetic series with known answers, and the engines' gas-phase energy."""

import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import bulk as B
from quantabench.md import bulk_analysis as A
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE
from quantabench.md import preflight as PF
from quantabench.md import sim
from quantabench.md import supervisor as SV


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


def _write(tm, out, **kw):
    kw = {"packing": "lattice", "engine": "lammps", **kw}
    return B.write_bulk_liquid(tm, out, B.BulkLiquidConfig(**kw), density_estimate=0.66)


# ------------------------------------------------------------------------------------------------- the folder
def test_box_size_and_long_range_follow_the_engine(hexane):
    c = B.BulkLiquidConfig()
    assert c.method == "cutoff" and c.dispersion == "cutoff12"
    assert B.BulkLiquidConfig(engine="openmm").dispersion == "ewald"
    assert B.BulkLiquidConfig(engine="openmm", long_range="cutoff", cutoff=10).dispersion == "cutoff10"
    n = B.n_molecules(hexane, 0.66, c)
    assert n == B.MIN_MOLECULES                                    # 300 hexanes already make a 40 Å cube
    small = F.type_molecule("C", "methane", "oplsaa")
    n = B.n_molecules(small, 0.42, c)
    assert n > B.MIN_MOLECULES and B.liquid_config(small, 0.42, c).lateral >= 2 * 12 + B.BOX_MARGIN_A - 0.01
    with pytest.raises(ValueError, match="too small for a 12 Å cutoff"):
        B.liquid_config(hexane, 0.66, B.BulkLiquidConfig(molecules=50))
    with pytest.raises(ValueError, match="long range"):
        B.BulkLiquidConfig(long_range="tail").check()
    with pytest.raises(ValueError, match="production_ns"):
        B.BulkLiquidConfig(production_ns=0).check()


def test_folder_has_both_parts_and_their_records(hexane, tmp_path):
    s = _write(hexane, tmp_path / "hx", equil_ns=0.2, production_ns=1.0, gas_ns=0.5, reference_density=0.6548,
               reference_dhvap=31.56, reference_note="NIST WebBook")
    names = {f.name for f in s.files}
    assert names == {"system.data", "ff.params", "in.bulk", "in.gas", "gas.data", "README.txt", "liquid_setup.json",
                     "run.json"}
    assert not (tmp_path / "hx" / "in.slab").exists()
    run = sim.Run.load(s.out_dir)
    assert run.template == "bulk-liquid" and run.template in SV.LIQUIDS and run.system.kind == "bulk"
    bulk, gas = run.protocol.part("bulk"), run.protocol.part("gas")
    assert bulk.stages[-1].ns == pytest.approx(1.2) and gas.stages[-1].ns == pytest.approx(0.5)
    assert gas.resume == "rerun" and gas.done_tag == "QB_GAS done" and gas.needs == ["gas.data", "ff.params"]
    assert run.ns_total == pytest.approx(bulk.ns + gas.ns)
    text = (s.out_dir / "in.gas").read_text(encoding="utf-8")
    assert "neigh_modify    exclude molecule/inter all" in text and "suffix          off" in text
    assert "kspace" not in text and "dispersion variant" not in text
    assert "tail yes" in (s.out_dir / "in.bulk").read_text(encoding="utf-8")
    meta = json.loads((s.out_dir / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["kind"] == "bulk-liquid" and meta["references"]["dHvap_kJ_mol"] == 31.56 and meta["equil_ns"] == 0.2
    assert not PF.errors(s.findings)
    found = {f.id: f for f in PF.check_folder(s.out_dir)}
    assert "slab-geometry" not in found and found["kspace"].severity == "ok"


def test_gas_copies_stand_apart_and_reach_no_cutoff(hexane, tmp_path):
    s = _write(hexane, tmp_path / "hx", gas_copies=9)
    model = OE.load_model(s.out_dir / "gas.data", s.out_dir / "ff.params")
    mols = model.molecules()
    assert len(mols) == 9
    centres = np.array([model.positions[m].mean(axis=0) for m in mols])
    d = np.linalg.norm(centres[:, None] - centres[None], axis=-1)[~np.eye(9, dtype=bool)]
    assert d.min() >= 60 - 1e-6 and np.all(model.positions < model.box_len) and np.all(model.positions > 0)
    long = F.type_molecule("C" * 24, "tetracosane", "oplsaa")
    g = B.gas_record(long, B.BulkLiquidConfig())
    extent = 1.27 * 23
    assert g["cutoff_A"] > extent and g["spacing_A"] > 2 * g["cutoff_A"]


def test_no_gas_and_openmm_folders(hexane, tmp_path):
    s = _write(hexane, tmp_path / "a", gas=False)
    run = sim.Run.load(s.out_dir)
    assert [p.name for p in run.protocol.parts] == ["bulk"] and not (s.out_dir / "in.gas").exists()
    s = _write(hexane, tmp_path / "b", engine="openmm", timestep=0.5)
    run = sim.Run.load(s.out_dir)
    gas = run.protocol.part("gas")
    assert run.engine == "openmm" and gas.input == "liquid_setup.json" and gas.resume == "restart"
    assert gas.stages[-1].steps == 2_000_000 and run.protocol.part("bulk").restart_files == ["bulk.state.a.xml",
                                                                                              "bulk.state.b.xml"]
    assert "sigma" not in run.parameterization.physics["engine"]
    with pytest.raises(sim.RunError, match="write it again"):
        L.set_engine(s.out_dir, "lammps")


def test_preflight_refuses_and_warns_as_for_a_slab(hexane, tmp_path):
    with pytest.raises(PF.PreflightError, match="X-H bonds"):
        _write(hexane, tmp_path / "x", timestep=2.0)
    s = _write(hexane, tmp_path / "y", molecules=90)
    warn = [f for f in s.findings if f.id == "cutoff-box"]
    assert warn and all("--molecules" in f.fix and "slab" not in f.fix for f in warn)


# ------------------------------------------------------------------------------------------------- the analysis
def _fake_run(folder, *, n_rows=4000, seed=3, u_gas=30.0, t=298.15, kappa=1.5, alpha=1.4e-3):
    """The outputs of a run whose volume and energy have a set compressibility and thermal expansion."""
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    run = sim.Run.load(folder)
    npt = run.protocol.part("bulk").stages[-1]
    n = meta["n_molecules"]
    mass = sum(meta["molecule"]["lj_types"][x]["mass"] for x in meta["molecule"]["atom_types"])
    v0 = mass * n / 0.602214076 / 0.65
    kt = A.KT_KCAL * t
    rng = np.random.default_rng(seed)
    dv = rng.normal(size=n_rows) * math.sqrt(kappa * A.KCAL_MOL_A3_TO_GPA * kt * v0)
    cov = alpha * kt * t * v0                                  # <dV dW>
    w = cov / dv.var() * dv + rng.normal(size=n_rows) * 20.0
    v = v0 + dv
    u = -5.0 * n + w - A.ATM_A3_TO_KCAL * v
    rho = mass * n / 0.602214076 / v
    steps = npt.start + 1000 * np.arange(1, n_rows + 1)
    edge = np.cbrt(v)
    with open(folder / "bulk_density.txt", "w", encoding="utf-8") as fh:
        fh.write("# x\n# TimeStep v_rho v_vol v_lxv v_lyv v_lzv v_pev\n")
        for a in zip(steps, rho, v, edge, edge, edge, u):
            fh.write(" ".join(f"{x:.10g}" for x in a) + "\n")
    with open(folder / "log.bulk", "w", encoding="utf-8") as fh:
        fh.write("Step Time Temp PotEng KinEng TotEng Density Lx Ly Lz\n")
        for s, r, e, l_ in zip(steps, rho, u, edge):
            fh.write(f"{s} {s} {t:.4f} {e:.6f} 0 0 {r:.10f} {l_:.6f} {l_:.6f} {l_:.6f}\n")
        fh.write("Loop time of 1 on 1 procs for 1 steps with 1 atoms\n")
    g = run.protocol.part("gas").stages[-1]
    k = meta["gas"]["copies"]
    with open(folder / "gas_energy.txt", "w", encoding="utf-8") as fh:
        for i in range(1, 501):
            fh.write(f"{g.start + 1000 * i} {t + rng.normal():.5f} {k * (u_gas + 0.2 * rng.normal()):.8g}\n")
    return {"rho": mass * n / 0.602214076 / v0, "dh": (u_gas + 5.0) * 4.184 + A.R_KJ * t, "mass": mass}


def test_properties_come_back_from_a_synthetic_run(hexane, tmp_path):
    s = _write(hexane, tmp_path / "hx", equil_ns=0.5, production_ns=3.5, reference_density=0.6548, reference_dhvap=31.56)
    want = _fake_run(s.out_dir)
    r = A.analyze(s.out_dir)
    assert r["dropped_ns"] >= 0.5 and r["npt_ns"] == pytest.approx(4.0)
    assert r["density_g_cm3"] == pytest.approx(want["rho"], rel=2e-3)
    # U_liquid carries W's fluctuations and -PV: the synthetic mean is -5 kcal/mol per molecule within its error
    assert r["dHvap_kJ_mol"] == pytest.approx(want["dh"], abs=0.1)
    f = r["fluctuations"]
    assert f["kappa_T_per_GPa"] == pytest.approx(1.5, abs=5 * f["kappa_T_se"]) and f["kappa_T_se"] < 0.1
    assert f["alpha_P_per_K"] == pytest.approx(1.4e-3, abs=5 * f["alpha_P_se"]) and f["alpha_P_se"] < 2e-4
    vm = want["mass"] / r["density_g_cm3"]
    assert r["solubility_parameter_MPa05"] == pytest.approx(
        math.sqrt((r["dHvap_kJ_mol"] - A.R_KJ * 298.15) / vm * 1000.0))
    assert r["reference"]["density"]["percent"] == pytest.approx(100 * (r["density_g_cm3"] / 0.6548 - 1))
    md, js = A.write_report(s.out_dir, r)
    assert "Heat of vaporization" in md.read_text(encoding="utf-8")
    assert json.loads(js.read_text(encoding="utf-8"))["molecules"] == 300


def test_fluctuations_of_an_ideal_gas_like_volume():
    """A known case with both properties: V and W perfectly correlated give kappa and alpha exactly."""
    v = np.array([99.0, 101.0] * 200)
    r = A.fluctuation_properties(v, 10.0 * v, 300.0, 0.0)
    kt = A.KT_KCAL * 300.0
    assert r["kappa_T_per_GPa"] == pytest.approx(1.0 / (kt * 100.0) / A.KCAL_MOL_A3_TO_GPA)
    assert r["alpha_P_per_K"] == pytest.approx(10.0 / (kt * 300.0 * 100.0))


def test_a_late_equilibration_is_dropped_and_said(hexane, tmp_path):
    s = _write(hexane, tmp_path / "hx", equil_ns=0.1, production_ns=3.9)
    _fake_run(s.out_dir)
    rows = np.loadtxt(s.out_dir / "bulk_density.txt")
    rows[:1000, 1] -= 0.05 * np.linspace(1, 0, 1000)              # the density climbs for the first ns
    np.savetxt(s.out_dir / "bulk_density.txt", rows, fmt="%.10g")
    r = A.analyze(s.out_dir)
    assert r["dropped_ns"] > 0.5 and any("settled only after" in n for n in r["notes"])
    assert A.analyze(s.out_dir, skip_ns=0.1)["dropped_ns"] == 0.1


def test_unfinished_runs_say_so(hexane, tmp_path, capsys):
    s = _write(hexane, tmp_path / "hx", equil_ns=0.1, production_ns=3.9)
    with pytest.raises(A.BulkAnalysisError, match="only 0 density rows"):
        A.analyze(s.out_dir)
    _fake_run(s.out_dir)
    (s.out_dir / "gas_energy.txt").unlink()
    r = A.analyze(s.out_dir)
    assert "dHvap_kJ_mol" not in r and any("no heat of vaporization" in n for n in r["notes"])
    assert "The run is not finished" in A.format_report(r)
    assert cli.main(["md", "bulk-properties", str(s.out_dir), str(tmp_path / "none")]) == 1
    assert "Density" in capsys.readouterr().out


# ------------------------------------------------------------------------------------------------- the CLI
def test_cli_writes_a_folder_with_overrides(tmp_path, capsys):
    f = tmp_path / "arm.json"
    f.write_text(json.dumps({"source": "arm", "charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}}))
    out = tmp_path / "fb"
    assert cli.main(["md", "bulk-liquid", "--smiles", "FCCCC", "--name", "1-fluorobutane", "-o", str(out), "--packing",
                     "lattice", "--engine", "openmm", "--overrides", str(f), "--equil-ns", "0.1", "--production-ns", "1",
                     "--density-ref", "0.7701"]) == 0
    text = capsys.readouterr().out
    assert "Gas: 64 copies" in text and "md bulk-properties" in text and "charges overridden (arm)" in text
    q = [float(x.split()[3]) for x in (out / "gas.data").read_text().split("Atoms # full")[1].split("Bonds")[0].splitlines()
         if x.strip()]
    assert q[0] == -0.264 and abs(sum(q)) < 1e-6
    assert cli.main(["md", "bulk-liquid", "--smiles", "FCCCC", "-o", str(tmp_path / "n"), "--molecules", "20", "--packing",
                     "lattice", "--engine", "lammps"]) == 2
    assert "too small" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------- the engines
def test_molecule_pairs_count_rings_by_the_shortest_path():
    ring = F.type_molecule("C1CCCCC1", "cyclohexane", "oplsaa")

    class M:
        n_atoms = ring.n_atoms
        bonds = ring.bonds

        @staticmethod
        def molecules():
            return [np.arange(ring.n_atoms)]

    heavy = [(i, j, f) for i, j, f in OE.molecule_pairs(M) if i < 6 and j < 6]
    assert len(heavy) == 3 and all(f for _i, _j, f in heavy)       # 1-3 pairs excluded; the 1,4 pairs are 1-4


def test_openmm_gas_energy_is_the_pair_sum(tmp_path):
    mm = pytest.importorskip("openmm")
    tm = F.type_molecule("FCCCC", "1-fluorobutane")
    s = _write(tm, tmp_path / "fb", gas_copies=2, engine="openmm")
    model = OE.load_model(s.out_dir / "gas.data", s.out_dir / "ff.params")
    phys = OE.physics_from_setup(OE.read_setup(s.out_dir), "gas")
    assert phys.gas and not OE.physics_from_setup(OE.read_setup(s.out_dir), "bulk").gas
    system = OE.build_system(model, phys)
    ctx = OE.make_context(system, mm.VerletIntegrator(0.001), "Reference")
    OE.set_state(ctx, model, velocities=False)
    got = OE.group_energies(ctx)["nonbonded"]
    want = 0.0
    for i, j, one_four in OE.molecule_pairs(model):
        r = float(np.linalg.norm(model.positions[i] - model.positions[j]))
        e, sig = OE._mixed(model, int(model.types[i]), int(model.types[j]), "geometric")
        f = 0.5 if one_four else 1.0
        want += f * (4 * e * ((sig / r) ** 12 - (sig / r) ** 6) + 332.06371 * model.charges[i] * model.charges[j] / r)
    assert got == pytest.approx(want, abs=2e-4)
    mol = [set(map(int, m)) for m in model.molecules()]
    assert all(any({i, j} <= m for m in mol) for i, j, _f in OE.molecule_pairs(model))
