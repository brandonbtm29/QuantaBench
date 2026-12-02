"""SIM-3: pre-flight checks for MD setups (md.preflight). One deliberately broken setup per check; the C6F14 pilots'
setups pass; the writers refuse an error (--force writes it, recorded as overridden); md check; md run refuses to
start a folder with an error (--ignore-preflight); the after-the-fact checks (bulk drift, LAMMPS' k-space meshes,
the σ analysis) and the supervisor's record of them."""

import copy
import json
import math
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import preflight as PF
from quantabench.md import sim
from quantabench.md import supervisor as SV

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
TB = 10**12                        # "free disk space" for the checks that are not about it


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


@pytest.fixture(scope="module")
def c6f14():
    return F.type_molecule(C6F14, "c6f14", "oplsaa")


def setup_of(tm, rho, contact=2.06, **kw):
    """A liquid slab as write_liquid_slab would check it after packing: (config, liquid_setup.json, inputs)."""
    cfg = L.LiquidSlabConfig(**{"size": "pilot", "dispersion": "ewald", **kw}).resolved()
    n, target = L.plan_box(tm, rho, cfg, check=False)
    meta = {"n_molecules": n, "n_atoms": n * tm.n_atoms, "box_target_A": list(target), "packing": "packmol",
            "density_pack_g_cm3": rho, "min_intermolecular_contact_A": contact}
    inputs = {"in.bulk": L.bulk_input(tm, cfg, None, rho_ref=rho),
              "in.slab": L.slab_input(tm, cfg, [t.element for t in tm.lj_types.values()])}
    return cfg, meta, inputs


def checks(tm, cfg, meta, inputs=None, mol=None, disk_free=TB, **kw):
    """md.preflight.check for the liquid slab of ``tm``, with ``mol`` (a changed TypedMolecule dict) in its place."""
    run = L.run_record(tm, cfg, meta)
    for k, v in kw.items():
        setattr(run, k, v)
    return PF.check(run.system, run.parameterization, run.protocol, molecules=[mol if mol is not None else tm],
                    config=asdict(cfg), setup=meta, engine=run.engine, inputs=inputs, template="liquid-slab",
                    disk_free=disk_free)


def of(findings, fid, severity=None):
    return [f for f in findings if f.id == fid and (severity is None or f.severity == severity)]


def tiny_config(**kw) -> L.LiquidSlabConfig:
    base = dict(lateral=18.0, slab_thickness=18.0, packing="lattice", dispersion="cutoff8", thermo_every=100,
                warmup_ps=0.5, compress_ps=1.0, bulk_ns=0.003, settle_ns=0.001, production_ns=0.008,
                pressure_every=10, profile_every=10, profile_repeat=10, profile_freq=100, restart_every=1000,
                dump_every=500, vacuum=20.0)
    base.update(kw)
    return L.LiquidSlabConfig(**base)


# ------------------------------------------------------------------------------------------- the pilots pass
@pytest.mark.parametrize("disp,engine", [("ewald", "lammps"), ("cutoff16", "lammps"), ("ewald", "openmm")])
def test_the_c6f14_pilot_setups_pass(c6f14, disp, engine):
    """Pilot A-fine (pppm/disp), pilot B (16 Å + tail) and the GPU σ screen (LJ-PME on OpenMM): no error, no warning,
    and every setup check ran."""
    cfg, meta, inputs = setup_of(c6f14, 1.67, dispersion=disp, engine=engine)
    found = PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB)
    assert not PF.errors(found) and not PF.warnings(found), PF.format_findings(found)
    ids = {f.id for f in found}
    assert ids >= {"forcefield-coverage", "guessed-parameters", "net-charge", "charge-symmetry", "cutoff-box", "overlap",
                   "kspace", "timestep", "slab-geometry", "thermostat", "combining-rules", "units", "cutoff-tail",
                   "disk-space"}
    t = of(found, "timestep")[0]
    assert t.severity == "ok" and t.values["steps_per_period"] > 25           # no C-H: C-F and C-C bonds only
    assert "pilot C" not in " ".join(f.message for f in found)


def test_pilot_c_twelve_angstrom_cutoff_is_a_warning(c6f14):
    cfg, meta, inputs = setup_of(c6f14, 1.67, dispersion="cutoff12")
    found = PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB)
    assert not PF.errors(found) and [f.id for f in PF.warnings(found)] == ["kspace"]
    assert "pilot C" in PF.warnings(found)[0].message


# ------------------------------------------------------------------------------------------- one broken setup each
def test_missing_parameters_are_an_error(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655)
    mol = copy.deepcopy(hexane.to_dict())
    del mol["lj_types"]["opls_140"]                                   # the hydrogens' type
    gone = next(iter(mol["dihedral_types"]))
    del mol["dihedral_types"][gone]
    e = of(checks(hexane, cfg, meta, inputs, mol=mol), "forcefield-coverage", "error")
    assert len(e) == 1 and "opls_140" in e[0].message and gone in e[0].message and "dihedrals" in e[0].message
    mol = copy.deepcopy(hexane.to_dict())
    mol["lj_types"]["opls_135"]["sigma"] = -1.0
    assert of(checks(hexane, cfg, meta, inputs, mol=mol), "forcefield-coverage", "error")


def test_guessed_parameters_are_a_warning(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655)
    mol = copy.deepcopy(hexane.to_dict())
    label = next(iter(mol["dihedral_types"]))
    mol["dihedral_types"][label]["source"] += "; TRANSFER: CT_4 read as a plain CT"
    mol["notes"].append("parmchk2 marked 2 parameter(s) as guessed (ATTN): c3-f ...")
    mol["angle_types"][next(iter(mol["angle_types"]))]["source"] = "OpenFF openff-2.3.0.offxml a1 ([*:1]~[*:2]~[*:3])"
    mol["tier"], mol["recipe"] = "composed", "combines alkane, ether groups"
    found = checks(hexane, cfg, meta, inputs, mol=mol)
    w = of(found, "guessed-parameters", "warning")
    assert len(w) == 1 and "3 parameters" in w[0].message and "CT_4 read as a plain CT" in w[0].message
    assert "parmchk2" in w[0].message and "a1" in w[0].message
    assert of(found, "guessed-parameters", "note")                    # the composed recipe
    assert not PF.errors(found)
    # the force field's own sources are not guesses (GAFF2's "(gaff2.dat or parmchk2)", OPLS' line comments)
    mol = copy.deepcopy(hexane.to_dict())
    mol["bond_types"][next(iter(mol["bond_types"]))]["source"] = "GAFF2 bond c3-c3 (gaff2.dat or parmchk2)"
    assert of(checks(hexane, cfg, meta, inputs, mol=mol), "guessed-parameters", "ok")


def test_charges_and_symmetry(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655)
    mol = copy.deepcopy(hexane.to_dict())
    mol["charges"][0] += 0.001                                         # sums to +0.001, its formal charge is 0
    found = checks(hexane, cfg, meta, inputs, mol=mol)
    e = of(found, "net-charge", "error")
    assert e and "formal charge is +0" in e[0].message and "net charge is +" in " ".join(f.message for f in e)
    mol = copy.deepcopy(hexane.to_dict())
    hs = [i for i, el in enumerate(mol["elements"]) if el == "H"]
    mol["charges"][hs[0]] += 0.02                                     # two equivalent methyl H, the sum kept
    mol["charges"][hs[1]] -= 0.02
    found = checks(hexane, cfg, meta, inputs, mol=mol)
    assert of(found, "net-charge", "ok") and of(found, "charge-symmetry", "warning")
    assert "differ by 0.040 e" in of(found, "charge-symmetry")[0].message
    assert PF.symmetry_classes(["C", "C", "O"], [(0, 1), (1, 2)])[0] != PF.symmetry_classes(
        ["C", "C", "O"], [(0, 1), (1, 2)])[1]                        # ethanol's two carbons differ


def test_cutoff_against_the_box(c6f14, hexane):
    cfg, meta, inputs = setup_of(c6f14, 1.67, slab_thickness=22.0)         # 22 Å thick: half is 11 < 12
    e = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "cutoff-box", "error")
    assert len(e) == 1 and "two images" in e[0].message and e[0].values["half_width_A"] < 12
    cfg, meta, inputs = setup_of(c6f14, 1.67, lateral=24.5)               # 2 x 12 + 1 = 25 Å
    e = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "cutoff-box", "error")
    assert any("lateral edge 24.5" in f.message for f in e)
    cfg, meta, inputs = setup_of(c6f14, 1.67, slab_thickness=25.5)        # 12.75: the skin, a 25 % denser box
    w = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "cutoff-box", "warning")
    assert any("neighbour skin" in f.message for f in w) and any("may shrink" in f.message for f in w)
    cfg, meta, inputs = setup_of(hexane, 0.655, dispersion="cutoff16")
    mol = copy.deepcopy(hexane.to_dict())
    mol["positions"] = (np.asarray(mol["positions"]) * 5.0).tolist()       # a molecule ~30 Å long in a 40 Å box
    w = of(checks(hexane, cfg, meta, inputs, mol=mol), "cutoff-box", "warning")
    assert any("own periodic image" in f.message for f in w)


def test_overlaps_after_packing(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655, contact=0.5)
    assert of(checks(hexane, cfg, meta, inputs), "overlap", "error")
    meta["min_intermolecular_contact_A"] = 1.2                         # below 0.75 x the 2 Å tolerance
    assert of(checks(hexane, cfg, meta, inputs), "overlap", "warning")
    meta["min_intermolecular_contact_A"] = 1.88                        # what a lattice start left for C7F14: fine
    assert of(checks(hexane, cfg, meta, inputs), "overlap", "ok")
    del meta["min_intermolecular_contact_A"]                           # before packing: not checked yet
    assert not of(checks(hexane, cfg, meta, inputs), "overlap")


def test_kspace_settings(c6f14):
    cfg, meta, inputs = setup_of(c6f14, 1.67, disp_gewald=0.171)            # pilot A's G: G·rc 2.05
    w = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "kspace", "warning")
    assert any("G·rc = 2.05" in f.message for f in w)
    cfg, meta, inputs = setup_of(c6f14, 1.67, dispersion="cutoff16", kspace_accuracy=1e-4)
    w = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "kspace", "warning")
    assert any("Coulomb PPPM 0.0001" in f.message for f in w)
    # a folder written before MD-LR (no disp_grid in its config): LAMMPS Howto_dispersion's accuracies, as pilot A
    s = PF.liquid_lr_settings({"dispersion": "ewald", "cutoff": 12.0, "kspace_accuracy": 1e-5})
    assert s["disp_grid"] == "accuracy" and s["disp_kspace_accuracy"] == 2e-3


def test_time_step_against_bond_vibrations(hexane):
    assert PF.bond_period_fs(340.0, 12.011, 1.008) == pytest.approx(11.3, abs=0.1)     # C-H, OPLS-AA
    cfg, meta, inputs = setup_of(hexane, 0.655, timestep=2.0)
    e = of(checks(hexane, cfg, meta, inputs), "timestep", "error")
    assert e and "X-H bonds need constraints" in e[0].message and e[0].values["steps_per_period"] < 6
    cfg, meta, inputs = setup_of(hexane, 0.655, timestep=1.5)
    assert of(checks(hexane, cfg, meta, inputs), "timestep", "warning")              # 7.6 steps
    period = of(checks(hexane, cfg, meta, inputs), "timestep")[0].values["period_fs"]
    cfg, meta, inputs = setup_of(hexane, 0.655, timestep=round(period / 9.5, 3))        # 9.5 steps: a note
    n = of(checks(hexane, cfg, meta, inputs), "timestep")[0]
    assert n.severity == "note" and 9.0 <= n.values["steps_per_period"] < 10.0 and "usual 10" in n.message
    cfg, meta, inputs = setup_of(hexane, 0.655, timestep=round(period / 8.5, 3))        # 8.5 steps: a warning
    assert of(checks(hexane, cfg, meta, inputs), "timestep", "warning")
    cfg, meta, inputs = setup_of(hexane, 0.655, timestep=2.0)
    inputs["in.bulk"] += "fix             hbonds all shake 1e-4 20 0 m 1.008\n"      # X-H constrained: C-C limits
    t = of(checks(hexane, cfg, meta, inputs), "timestep")[0]
    assert t.severity == "ok" and t.values["constraints"] and "CT-CT" in t.values["fastest_bond"]


def test_vacuum_and_slab_thickness(c6f14):
    cfg, meta, inputs = setup_of(c6f14, 1.67, vacuum=20.0, slab_thickness=40.0, lateral=32.0)
    w = of(PF.check_liquid(c6f14, cfg, meta, inputs=inputs, disk_free=TB), "slab-geometry", "warning")
    text = " ".join(f.message for f in w)
    assert len(w) == 3 and "20 Å of vacuum" in text and "40.0 Å thick" in text and "lateral edge is 32.0" in text


def test_thermostat_and_barostat(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655, tdamp=5.0, pdamp=50000.0)
    w = of(checks(hexane, cfg, meta, inputs), "thermostat", "warning")
    assert len(w) == 2 and "Tdamp 5 fs" in w[0].message and "Pdamp 50000" in w[1].message
    cfg, meta, inputs = setup_of(hexane, 0.655)
    run = L.run_record(hexane, cfg, meta)
    run.protocol.part("slab").stages[1].kind = "npt"                         # a barostat on the slab
    inputs["in.slab"] += "fix             tb all temp/berendsen 298 298 100\n"
    found = PF.check(run.system, run.parameterization, run.protocol, molecules=[hexane], config=asdict(cfg),
                     setup=meta, inputs=inputs, template="liquid-slab", disk_free=TB)
    assert of(found, "thermostat", "error") and any("temp/berendsen" in f.message
                                                    for f in of(found, "thermostat", "warning"))
    cfg, meta, inputs = setup_of(hexane, 0.655, engine="openmm", friction=50.0)
    assert any("friction 50/ps" in f.message for f in of(checks(hexane, cfg, meta, inputs), "thermostat", "warning"))


def test_one_combining_rule_and_one_14_scaling(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655)
    run = L.run_record(hexane, cfg, meta)
    other = copy.deepcopy(hexane.to_dict())
    other.update(name="gaff-like", mixing="arithmetic", special_coul=[0.0, 0.0, 0.8333])
    run.system.components.append({"name": "gaff-like", "count": 10, "role": "liquid"})
    found = PF.check(run.system, run.parameterization, run.protocol, molecules=[hexane, other], config=asdict(cfg),
                     setup=meta, inputs=inputs, template="liquid-slab", disk_free=TB)
    e = of(found, "combining-rules", "error")
    assert len(e) == 2 and "arithmetic" in e[0].message and "special_bonds" in e[1].message


def test_units_and_the_tail_correction(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655, dispersion="cutoff16")
    assert of(checks(hexane, cfg, meta, inputs), "cutoff-tail", "ok")
    inputs["in.slab"] = inputs["in.slab"].replace("pair_modify     mix geometric ",
                                                  "pair_modify     mix geometric tail yes ")
    inputs["in.bulk"] = inputs["in.bulk"].replace(" tail yes", "").replace("units           real", "units metal")
    found = checks(hexane, cfg, meta, inputs)
    assert of(found, "cutoff-tail", "error") and of(found, "cutoff-tail", "warning")
    assert "in.bulk" in of(found, "units", "error")[0].message


def test_disk_space(hexane):
    cfg, meta, inputs = setup_of(hexane, 0.655)
    need = of(checks(hexane, cfg, meta, inputs), "disk-space")[0].values["estimate_bytes"]
    assert 1e8 < need < 1e9                                         # the pilot slab: ~0.2 GB of text, frames, restarts
    assert of(checks(hexane, cfg, meta, inputs, disk_free=need // 2), "disk-space", "error")
    assert of(checks(hexane, cfg, meta, inputs, disk_free=int(need * 1.5)), "disk-space", "warning")


def test_engine_review(hexane, tmp_path):
    L.write_liquid_slab(hexane, tmp_path, tiny_config(), density_estimate=0.66)
    run = sim.Run.load(tmp_path)

    class Info:
        version, path = "22 Jul 2025", "/opt/lmp"
        packages = ["KSPACE", "OPENMP"]

    inputs = PF.folder_inputs(tmp_path, run)
    w = PF.check_engine(run, Info(), inputs)
    assert w[0].severity == "warning" and "MOLECULE" in w[0].message and w[0].when == "engine"
    Info.packages = ["KSPACE", "MOLECULE"]
    assert PF.check_engine(run, Info(), inputs)[0].severity == "ok"
    Info.packages = []                                              # unknown: nothing said
    assert PF.check_engine(run, Info(), inputs) == []


def test_smd_setups(tmp_path):
    from ase.build import molecule

    from quantabench.build import surfaces
    from quantabench.md import lammps as M

    slab = surfaces.graphite_slab(16, 9, layers=2, vacuum=20)
    mol = molecule("CH3COOH")
    system = surfaces.place_on_surface(slab, mol, height=3.5)
    q = np.zeros(len(system))
    q[len(slab):] = 0.05                                        # 8 atoms x 0.05 = +0.4 e: not an integral charge
    with pytest.raises(PF.PreflightError, match="not an integral charge"):
        M.write_smd_setup(system, tmp_path / "a", charges=q)
    assert not (tmp_path / "a" / "system.data").exists()
    s = M.write_smd_setup(system, tmp_path / "b", charges=q, force=True)
    run = sim.Run.load(s.out_dir)
    assert any(c.get("id") == "net-charge" and c.get("overridden") for c in run.parameterization.checks)
    q[len(slab)] = 0.05 + 0.6                                   # +1 e: a warning (PPPM's neutralizing background)
    s = M.write_smd_setup(system, tmp_path / "c", charges=q)
    assert [f.id for f in PF.warnings(s.findings)] == ["net-charge"]
    assert "PRE-FLIGHT CHECKS" in s.readme.read_text(encoding="utf-8")
    found = PF.check_folder(s.out_dir)
    assert of(found, "kspace", "ok") and of(found, "overlap", "ok") and of(found, "timestep", "ok")
    small = surfaces.place_on_surface(surfaces.graphite_slab(6, 4, layers=2, vacuum=20), mol, height=3.5)
    s = M.write_smd_setup(small, tmp_path / "d", charges=np.zeros(len(small)))    # a 14.8 Å cell: its own images
    assert of(s.findings, "cutoff-box", "warning")
    text = (tmp_path / "c" / "in.smd").read_text(encoding="utf-8")
    broken = "\n".join(ln for ln in text.splitlines() if "kspace_modify" not in ln)
    found = PF.check_smd(run, {}, {}, inputs={"in.smd": broken})
    assert of(found, "kspace", "error")


# ------------------------------------------------------------------------------------------- writers and commands
def test_the_writer_refuses_an_error_and_force_records_it(c6f14, tmp_path):
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", dispersion="cutoff16")
    with pytest.raises(PF.PreflightError) as err:
        L.write_liquid_slab(c6f14, tmp_path / "x", cfg, density_estimate=1.67)
    assert "Cutoff against half the box" in str(err.value) and "--force" in str(err.value)
    assert not (tmp_path / "x").exists()                          # refused before anything was written
    s = L.write_liquid_slab(c6f14, tmp_path / "y", cfg, density_estimate=1.67, force=True)
    found = PF.stored(sim.Run.load(s.out_dir))
    e = [f for f in found if f.severity == "error"]
    assert e and all(f.overridden for f in e) and not PF.errors(found)
    assert "overridden" in PF.summary(found)
    readme = (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert "PRE-FLIGHT CHECKS" in readme and "ERROR (overridden): Cutoff against half the box" in readme
    checks_in_run = sim.Run.load(s.out_dir).parameterization.checks
    assert all("when" in c for c in checks_in_run)                # the plain checks before SIM-3 are replaced


def test_md_check_and_md_run_refuse_an_error(c6f14, hexane, tmp_path, capsys, monkeypatch):
    good = tmp_path / "good"
    L.write_liquid_slab(hexane, good, tiny_config(), density_estimate=0.66)
    assert cli.main(["md", "check", str(good)]) == 0                 # warnings only (a tiny box)
    out = capsys.readouterr().out
    assert "0 errors" in out and "warning: Vacuum and slab thickness" in out
    assert cli.main(["md", "check", str(good), "--json"]) == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["errors"] == 0 and any(f["id"] == "timestep" for f in rep["findings"])
    bad = tmp_path / "bad"
    L.write_liquid_slab(c6f14, bad, L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice",
                                                       dispersion="cutoff16"), density_estimate=1.67, force=True)
    assert cli.main(["md", "check", str(bad), "--all"]) == 1
    out = capsys.readouterr().out
    assert "ERROR: Cutoff against half the box" in out and "ok: Units" in out
    assert cli.main(["md", "check", str(tmp_path / "nothing")]) == 2
    # md run: refused before the engine is looked for; the record says why; the folder stays "written"
    looked = []
    monkeypatch.setattr(SV, "find_engine", lambda path=None: looked.append(1) or (None, "LAMMPS not found (test)"))
    assert cli.main(["md", "run", str(bad)]) == 2
    err = capsys.readouterr().err
    assert "pre-flight check: Cutoff against half the box" in err and "--ignore-preflight" in err and not looked
    assert sim.Run.load(bad).state == "written"
    assert "Pre-flight: refused to start" in (bad / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    # --ignore-preflight goes on (here to the missing engine), the errors marked overridden
    assert cli.main(["md", "run", str(bad), "--ignore-preflight"]) == 2
    assert "LAMMPS not found" in capsys.readouterr().err and looked
    found = PF.stored(sim.Run.load(bad))
    assert [f.overridden for f in found if f.severity == "error"] == [True]
    # md status shows the summary
    assert cli.main(["md", "status", str(bad)]) == 0
    assert "pre-flight: 1 error (1 overridden)" in capsys.readouterr().out
    assert SV.supervisor_command(bad, ignore_preflight=True)[-1] == "--ignore-preflight"


def test_md_liquid_slab_force_and_its_printout(tmp_path, capsys):
    base = ["md", "liquid-slab", "--smiles", "CCCCCC", "--name", "hexane", "--lateral", "26", "--thickness", "20",
            "--packing", "lattice", "--dispersion", "cutoff12", "--engine", "lammps"]
    assert cli.main([*base, "-o", str(tmp_path / "a")]) == 2
    err = capsys.readouterr().err
    assert "Refused: pre-flight check: 1 error" in err and "--force writes it anyway" in err
    assert cli.main([*base, "-o", str(tmp_path / "b"), "--force"]) == 0
    out = capsys.readouterr().out
    assert "Pre-flight checks: 1 error (1 overridden)" in out and "ERROR (overridden): Cutoff against half" in out


# ------------------------------------------------------------------------------------------- after the fact
def _bulk_rows(rho, dt_steps=1000):
    return "".join(f"{(i + 1) * dt_steps} {r:.6f} 160000.0 40.0 40.0 100.0 -5000.0\n" for i, r in enumerate(rho))


def test_bulk_equilibration_from_the_density(hexane, tmp_path):
    L.write_liquid_slab(hexane, tmp_path, tiny_config(), density_estimate=0.66)
    run = sim.Run.load(tmp_path)
    rng = np.random.default_rng(7)
    head = "# Time-averaged data for fix rhoavg\n# TimeStep v_rho v_vol v_lxv v_lyv v_lzv v_pev\n"
    (tmp_path / "bulk_density.txt").write_text(head + _bulk_rows(0.655 + 0.002 * rng.standard_normal(400)),
                                               encoding="utf-8")
    ok = PF.after_part(tmp_path, run, run.protocol.part("bulk"))
    assert [f.severity for f in ok] == ["ok"] and ok[0].when == "bulk"
    drift = np.linspace(0.60, 0.655, 400) + 0.002 * rng.standard_normal(400)          # still compressing
    (tmp_path / "bulk_density.txt").write_text(head + _bulk_rows(drift), encoding="utf-8")
    w = PF.after_part(tmp_path, run, run.protocol.part("bulk"))
    assert [f.severity for f in w] == ["warning", "warning"]
    assert "still drifting" in w[0].message and "settled only after" in w[1].message
    t0, g, neff = PF.equilibration_start(np.r_[np.linspace(0.6, 0.655, 100), np.full(300, 0.655)
                                               + 0.002 * rng.standard_normal(300)])
    assert 60 <= t0 <= 140 and g >= 1.0 and neff > 100
    (tmp_path / "bulk_density.txt").write_text(head + _bulk_rows([0.655] * 5), encoding="utf-8")
    assert PF.after_part(tmp_path, run, run.protocol.part("bulk"))[0].severity == "note"


LOG_PILOT_A = """LAMMPS (22 Jul 2025 - Update 4)
Reading data file ...
  orthogonal box = (0.18 0.18 0.46) to (40.51 40.51 101.33)
PPPMDisp initialization ...
  Coulomb G vector (1/distance)= 0.2447
  Coulomb grid = 25 25 64
  Dispersion G vector (1/distance)= 0.2375
  Dispersion grid = 18 18 48
Changing box ...
  orthogonal box = (0.18 0.18 -49.54) to (40.51 40.51 151.33)
PPPMDisp initialization ...
  Coulomb G vector (1/distance)= 0.2413
  Coulomb grid = 24 24 120
  Coulomb stencil order = 5
  3d grid and FFT values/proc = 122047 69120
  Dispersion G vector (1/distance)= {g}
  Dispersion grid = {grid}
  Dispersion stencil order = 5
"""

LOG_PILOT_B = """  1 by 1 by 1 MPI processor grid
Changing box ...
  orthogonal box = (0.1854975 0.1854975 -49.535923) to (40.504293 40.504293 151.33357)
PPPM initialization ...
  using 12-bit tables for long-range coulomb
  G vector (1/distance) = {g}
  grid = {grid}
  stencil order = 5
"""


def test_kspace_meshes_read_back_from_the_lammps_log(hexane, tmp_path):
    """Pilot A: LAMMPS chose a 2 x 2 x 8 dispersion mesh for its slab (σ 1.36 mN/m low); A-fine's 18 x 18 x 90 is
    converged. Pilot B's plain pppm: 12 x 12 x 45 at G 0.155 (2.37 mN/m high along z for C); the rule's isotropic
    mesh is fine."""
    L.write_liquid_slab(hexane, tmp_path, tiny_config(), density_estimate=0.66)
    run = sim.Run.load(tmp_path)
    slab = run.protocol.part("slab")
    (tmp_path / "log.slab").write_text(LOG_PILOT_A.format(g="0.171", grid="2 2 8"), encoding="utf-8")
    blocks = PF.read_kspace_log(tmp_path / "log.slab")
    assert len(blocks) == 2 and blocks[1]["box"][2] == pytest.approx(200.87) and blocks[1]["dispersion"]["grid"] == (2, 2, 8)
    e = PF.kspace_log(tmp_path, run, slab)
    assert len(e) == 1 and e[0].severity == "error" and "2 x 2 x 8 dispersion mesh" in e[0].message
    (tmp_path / "log.slab").write_text(LOG_PILOT_A.format(g="0.2305", grid="18 18 90"), encoding="utf-8")
    ok = PF.kspace_log(tmp_path, run, slab)
    assert [f.severity for f in ok] == ["ok"] and ok[0].values["dispersion"]["max_hG"] == pytest.approx(0.517, abs=0.002)
    (tmp_path / "log.slab").write_text(LOG_PILOT_B.format(g="0.15489056", grid="12 12 45"), encoding="utf-8")
    e = PF.kspace_log(tmp_path, run, slab)
    assert e[0].severity == "error" and "coulomb mesh" in e[0].message and e[0].values["coulomb"]["max_hG"] > 0.6
    (tmp_path / "log.slab").write_text(LOG_PILOT_B.format(g="0.2014", grid="18 18 90"), encoding="utf-8")
    assert PF.kspace_log(tmp_path, run, slab)[0].severity == "ok"
    # a later segment's log is the one read
    run.segments = [sim.Segment(n=1, part="slab", log="log.slab", status="stopped"),
                    sim.Segment(n=2, part="slab", log="log.slab.seg2", status="done")]
    (tmp_path / "log.slab.seg2").write_text(LOG_PILOT_B.format(g="0.15489056", grid="12 12 45"), encoding="utf-8")
    assert PF.kspace_log(tmp_path, run, slab)[0].values["log"] == "log.slab.seg2"
    run.engine = "openmm"                                        # OpenMM prints no PPPM set-up: not checked
    assert PF.after_part(tmp_path, run, slab) == []


def test_the_sigma_analysis_after_the_run(tmp_path):
    rep = {"checks": [{"check": "production length", "ok": False, "detail": "0.008 ns"},
                      {"check": "slab drift", "ok": True, "detail": "fine"}],
           "sigma": {"mean_mN_m": 12.6, "sem_mN_m": 0.4, "n_samples": 1_000_000, "sample_every_fs": 10.0,
                     "blocking_curve": [{"block_ps": 0.01 * 2 ** k, "sem_mN_m": 0.05 * (1.4 ** k), "sem_err": 0.002}
                                        for k in range(12)]}}
    (tmp_path / "surface_tension.json").write_text(json.dumps(rep), encoding="utf-8")
    w = PF.check_analysis(tmp_path)
    assert [f.severity for f in w] == ["warning", "warning"]
    assert "production length" in w[0].message and "has not levelled off" in w[1].message
    rep["checks"] = []
    rep["sigma"]["blocking_curve"] = [{"block_ps": 0.01 * 2 ** k, "sem_mN_m": 0.4, "sem_err": 0.02} for k in range(12)]
    (tmp_path / "surface_tension.json").write_text(json.dumps(rep), encoding="utf-8")
    assert [f.severity for f in PF.check_analysis(tmp_path)] == ["ok"]


def test_the_supervisor_records_the_checks_of_a_part(hexane, tmp_path):
    L.write_liquid_slab(hexane, tmp_path, tiny_config(), density_estimate=0.66)
    run = sim.Run.load(tmp_path)
    drift = np.linspace(0.60, 0.655, 400)
    (tmp_path / "bulk_density.txt").write_text(_bulk_rows(drift), encoding="utf-8")
    sv = SV.Supervisor(tmp_path, echo=None)
    sv._after_part(run, run.protocol.part("bulk"))
    assert sv.check_alerts and sv.check_alerts[0].startswith("[bulk] pre-flight warning: Equilibration and drift")
    stored = PF.stored(sim.Run.load(tmp_path))
    assert any(f.when == "bulk" and f.severity == "warning" for f in stored)
    assert any(f.when == "before" for f in stored)               # the writer's checks are kept beside them
    sv._progress(run, run.protocol.part("slab"), None, state="running")
    prog = sim.read_json(tmp_path / sim.PROGRESS_FILE)
    assert any("Equilibration and drift" in a for a in prog["alerts"])
    (tmp_path / "log.slab").write_text(LOG_PILOT_B.format(g="0.15489056", grid="12 12 45"), encoding="utf-8")
    sv._live_kspace_check(run, run.protocol.part("slab"), "log.slab")
    assert any(a.startswith("[slab] pre-flight error: k-space meshes LAMMPS used") for a in sv.check_alerts)
    st = SV.read_status(tmp_path)
    assert "warning" in st["preflight"]["summary"]
    assert "pre-flight:" in SV.format_status(st)


def test_findings_round_trip_and_older_records():
    f = PF.Finding("timestep", "warning", "8.9 steps", "0.5 fs", values={"steps_per_period": 8.9})
    d = f.to_dict()
    assert d["check"] == "Time step against bond vibrations" and d["ok"] is False
    assert PF.Finding.from_dict(json.loads(json.dumps(d))) == f
    run = sim.Run("liquid-slab")
    run.parameterization.checks = [{"check": "neutral", "ok": True}, {"check": "lateral box > 2 x cutoff + 1 Å",
                                                                      "ok": True}]
    assert PF.stored(run) == []                                  # records written before SIM-3: not findings
    PF.store(run, [f])
    assert [c.get("id") for c in run.parameterization.checks] == ["timestep"]
    PF.store(run, [PF.Finding("bulk-equilibration", "ok", "fine", when="bulk")])
    assert {c["when"] for c in run.parameterization.checks} == {"before", "bulk"}
    with pytest.raises(ValueError):
        PF.Finding("x", "fatal", "?")
    assert PF.summary([f, PF.Finding("units", "ok", "real")]) == "0 errors, 1 warning, 1 passed"
    assert not math.isnan(PF.AKMA_FS)


def test_a_check_that_breaks_is_a_note_not_a_stop(hexane, monkeypatch):
    cfg, meta, inputs = setup_of(hexane, 0.655)

    def broken(ctx):
        raise RuntimeError("boom")

    monkeypatch.setattr(PF, "_timestep", broken)
    found = PF.check_liquid(hexane, cfg, meta, inputs=inputs, disk_free=TB)
    n = [f for f in found if f.severity == "note" and "boom" in f.message]
    assert n and n[0].id == "timestep" and not PF.errors(found)


def test_preflight_imports_no_numpy():
    import os
    import subprocess
    import sys

    code = ("import sys; import quantabench.md.preflight; "
            "print(sorted(m for m in ('numpy', 'rdkit', 'lammps', 'PySide6') if m in sys.modules))")
    src = str(Path(sim.__file__).resolve().parents[2])
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                         env={**os.environ, "PYTHONPATH": src})
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "[]"
