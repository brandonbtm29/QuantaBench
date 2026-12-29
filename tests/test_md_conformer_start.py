"""STEREO-1, CONF-START-1 and CONF-CHECK-1: stereo that a SMILES leaves open is named and built the same for every
seed; a flexible molecule's liquid starts from several conformers by default; and the report says when a backbone
torsion never left the state it started in."""

import json
import shutil

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import preflight as PF
from quantabench.md import torsion_states as TS

pytest.importorskip("rdkit")

PFIPMCH = "FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(C(F)(C(F)(F)F)C(F)(F)F)C(F)(F)C1(F)F"     # ring cis/trans left open
PFDMCH_SET = "FC(F)(F)[C@]1(F)C(F)(F)C(F)(F)[C@](F)(C(F)(F)F)C(F)(F)C1(F)F"           # written out
DMCH = "CC1CCC(C)CC1"                     # 1,4-dimethylcyclohexane: the same case, small
PFDBE = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
SMALL = {"lateral": 26.0, "slab_thickness": 26.0, "packing": "lattice", "dispersion": "cutoff12", "dump_every": 0}


def _mol(smiles):
    from rdkit import Chem

    return Chem.MolFromSmiles(smiles)


# ------------------------------------------------------------------------------------------------ stereo
def test_open_stereo_is_found_ring_cis_trans_included():
    found = F.open_stereo(_mol(PFIPMCH))
    assert [f["label"] for f in found] == ["C5", "C13"] and all(f["ring"] and f["kind"] == "atom" for f in found)
    assert F.open_stereo(_mol(PFDMCH_SET)) == []
    assert F.open_stereo(_mol(PFDBE)) == [] and F.open_stereo(_mol("CCCCCC")) == []
    assert [f["label"] for f in F.open_stereo(_mol(DMCH))] == ["C2", "C5"]
    assert [(f["kind"], f["label"]) for f in F.open_stereo(_mol("FC=CF"))] == [("bond", "C2=C3")]
    assert F.open_stereo(_mol("F/C=C/F")) == [] and F.open_stereo(_mol("C[C@H](F)CC")) == []
    one = F.open_stereo(_mol("CC(F)CC"))
    assert [f["label"] for f in one] == ["C2"] and not one[0]["ring"]


def test_the_isomer_does_not_depend_on_the_seed():
    built = set()
    for seed in (1, 2, 3):
        mol = F.prepare_molecule(DMCH, seed=seed)
        rec = F.stereo_record(DMCH, mol)
        built.add(rec["built_smiles"])
        assert rec["isomers"] == 2 and rec["distinct"] == 2 and "seed 42" in rec["rule"]
        assert sorted(c["mmff94s_kcal"] for c in rec["candidates"])[0] == 0.0
        assert rec["built_smiles"] == min(rec["candidates"], key=lambda c: c["mmff94s_kcal"])["smiles"]
    assert len(built) == 1 and "@" in built.pop()
    # only mirror images open: no energies needed, the same hand every time, and said as that
    hands = {F.stereo_record("CC(F)CC", F.prepare_molecule("CC(F)CC", seed=s))["built_smiles"] for s in (1, 2, 3)}
    assert len(hands) == 1
    rec = F.stereo_record("CC(F)CC", F.prepare_molecule("CC(F)CC", seed=5))
    assert rec["distinct"] == 1 and "mirror images" in F.stereo_text(rec) and "candidates" not in rec
    # written out: nothing open, and the isomer built is the one written
    rec = F.stereo_record("C[C@H]1CC[C@@H](C)CC1", F.prepare_molecule("C[C@H]1CC[C@@H](C)CC1", seed=4))
    assert rec["open"] == [] and rec["built_smiles"] == "C[C@H]1CC[C@@H](C)CC1" and F.stereo_text(rec) == ""


def test_a_build_warns_names_the_centres_and_records_the_isomer(tmp_path, capsys):
    tm = F.type_molecule(DMCH, "dmch", "oplsaa", seed=7)
    assert tm.stereo["open"] and "@" in tm.stereo["built_smiles"]
    s = L.write_liquid_slab(tm, tmp_path / "a", L.LiquidSlabConfig(**SMALL), density_estimate=0.77)
    meta = L.read_setup(tmp_path / "a")
    assert meta["start"]["stereo"]["built_smiles"] == tm.stereo["built_smiles"] == meta["molecule"]["stereo"]["built_smiles"]
    note = next(n for n in meta["notes"] if n.startswith("WARNING, stereo"))
    assert "C2, C5" in note and "cis or trans" in note and tm.stereo["built_smiles"] in note
    readme = (tmp_path / "a" / "README.txt").read_text(encoding="utf-8")
    assert "WARNING, stereo: the SMILES leaves 2 stereocentres open (C2, C5" in readme
    found = [f for f in s.findings if f.id == "stereo"]
    assert [f.severity for f in found] == ["warning"] and tm.stereo["built_smiles"] in found[0].fix
    run = json.loads((tmp_path / "a" / "run.json").read_text(encoding="utf-8"))
    assert run["system"]["packing"]["built_smiles"] == tm.stereo["built_smiles"]
    assert run["system"]["packing"]["stereo_open"] == ["C2", "C5"]
    # --stereo error: refused before anything is written
    with pytest.raises(PF.PreflightError, match="stereo"):
        L.write_liquid_slab(tm, tmp_path / "b", L.LiquidSlabConfig(stereo="error", **SMALL), density_estimate=0.77)
    assert not (tmp_path / "b" / "liquid_setup.json").exists()
    with pytest.raises(ValueError, match="stereo"):
        L.LiquidSlabConfig(stereo="maybe").resolved()
    # only mirror images: a note, not a warning
    tm1 = F.type_molecule("CCC(C)CCC", "3-methylhexane", "oplsaa")
    meta1 = {"n_molecules": 100, "n_atoms": 100 * tm1.n_atoms, "box_target_A": [26.0, 26.0, 26.0], "density_pack_g_cm3": 0.77}
    sev = [f.severity for f in PF.check_liquid(tm1, L.LiquidSlabConfig(**SMALL).resolved(), meta1) if f.id == "stereo"]
    assert sev == ["note"]
    # the command says it on stdout and stderr
    assert cli.main(["md", "liquid-slab", "--smiles", DMCH, "--name", "dmch", "-o", str(tmp_path / "c"), "--lateral",
                     "26", "--thickness", "26", "--packing", "lattice", "--long-range", "cutoff", "--cutoff", "12",
                     "--engine", "lammps", "--conformers", "1"]) == 0
    got = capsys.readouterr()
    assert "WARNING: the SMILES leaves 2 stereocentres open" in got.out and "WARNING: the SMILES leaves" in got.err
    assert L.read_setup(tmp_path / "c")["start"]["conformers"]["requested"] == 1
    assert cli.main(["md", "liquid-slab", "--smiles", DMCH, "-o", str(tmp_path / "d"), "--lateral", "26",
                     "--thickness", "26", "--packing", "lattice", "--long-range", "cutoff", "--cutoff", "12",
                     "--engine", "lammps", "--stereo", "error"]) == 2
    assert "stereo" in capsys.readouterr().err.lower()


# ------------------------------------------------------------------------------------------------ conformers
def test_conformers_auto_follows_the_backbone():
    assert L.conformers_requested("auto") is None and L.conformers_requested("Auto") is None
    assert L.conformers_requested(1) == 1 and L.conformers_requested("3") == 3
    for bad in (0, -1, "many"):
        with pytest.raises(ValueError, match="conformers"):
            L.conformers_requested(bad)
    assert L.LiquidSlabConfig().conformers == "auto"
    butane, propane = F.type_molecule("CCCC", "butane", "oplsaa"), F.type_molecule("CCC", "propane", "oplsaa")
    n, why = L.conformers_auto(butane)
    assert n == L.CONFORMERS_AUTO == 8 and "1 backbone torsion" in why and "hedge" in why
    assert L.conformers_auto(propane) == (1, "auto: no backbone torsion, so one conformer")
    assert L.conformers_auto(F.type_molecule("CC1CCCCC1", "mch", "oplsaa"))[0] == 1          # ring bonds do not count


def test_a_flexible_liquid_starts_from_several_conformers(tmp_path):
    tm = F.type_molecule("CCCC", "butane", "oplsaa", seed=11)
    L.write_liquid_slab(tm, tmp_path / "auto", L.LiquidSlabConfig(seed=11, **SMALL), density_estimate=0.57)
    conf = L.read_setup(tmp_path / "auto")["start"]["conformers"]
    assert conf["requested"] == "auto" and conf["n"] >= 2 and "backbone torsion" in conf["why"]
    assert sum(conf["molecules"]) == L.read_setup(tmp_path / "auto")["n_molecules"] and len(conf["molecules"]) == conf["n"]
    readme = (tmp_path / "auto" / "README.txt").read_text(encoding="utf-8")
    assert "Asked for: auto" in readme and "not the run's force field's" in readme
    run = json.loads((tmp_path / "auto" / "run.json").read_text(encoding="utf-8"))
    assert run["system"]["packing"]["conformers"] == conf["n"] and run["system"]["packing"]["conformers_requested"] == "auto"
    # the molecules are in more than one state of the C-C-C-C torsion
    r = TS.folder_check(_ended(tmp_path / "auto"))
    assert sum(v > 0 for v in r["torsions"][0]["start"].values()) >= 2
    # --conformers 1: the start as before
    L.write_liquid_slab(tm, tmp_path / "one", L.LiquidSlabConfig(seed=11, conformers=1, **SMALL), density_estimate=0.57)
    one = L.read_setup(tmp_path / "one")["start"]["conformers"]
    assert one["n"] == 1 and one["requested"] == 1 and "lowest conformer" in one["method"]
    assert "Conformers: one in every molecule" in (tmp_path / "one" / "README.txt").read_text(encoding="utf-8")
    # no backbone torsion: one conformer, and it says why
    L.write_liquid_slab(F.type_molecule("CCC", "propane", "oplsaa"), tmp_path / "rigid", L.LiquidSlabConfig(**SMALL),
                        density_estimate=0.5)
    rigid = L.read_setup(tmp_path / "rigid")["start"]["conformers"]
    assert rigid["n"] == 1 and rigid["requested"] == "auto" and "no backbone torsion" in rigid["why"]


def test_the_automatic_ensemble_is_the_same_for_every_seed_and_of_the_built_isomer():
    tm = F.type_molecule("CCCCC", "pentane", "oplsaa", seed=3)
    a = L.conformer_ensemble(tm, 8, seed=L.CONFORMERS_AUTO_SEED, by_torsions=True)
    b = L.conformer_ensemble(F.type_molecule("CCCCC", "pentane", "oplsaa", seed=99), 8, seed=L.CONFORMERS_AUTO_SEED,
                             by_torsions=True)
    assert len(a.positions) == len(b.positions) >= 2 and np.allclose(a.energies_kcal, b.energies_kcal, atol=1e-6)
    # no two of them share their backbone torsions and their energy (a turned methyl group is not a conformer)
    assert L._distinct_by_torsions(tm, a.positions, a.energies_kcal) == list(range(len(a.positions)))
    # an open ring cis/trans: every conformer is the isomer that was built
    ring = F.type_molecule("CCC1CCC(C)CC1", "emch", "oplsaa", seed=5)
    ens = L.conformer_ensemble(ring, 6, seed=42, by_torsions=True)
    ref = L._reference_mol(ring)
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    for pos in ens.positions:
        m = Chem.Mol(ref)
        conf = Chem.Conformer(m.GetNumAtoms())
        for i, xyz in enumerate(pos):
            conf.SetAtomPosition(i, Point3D(*map(float, xyz)))
        m.AddConformer(conf, assignId=True)
        assert F.smiles_from_3d(m) == ring.stereo["built_smiles"]


def test_folders_written_before_keep_their_single_conformer(tmp_path):
    tm = F.type_molecule("CCCC", "butane", "oplsaa")
    L.write_liquid_slab(tm, tmp_path, L.LiquidSlabConfig(conformers=1, **SMALL), density_estimate=0.57)
    path = tmp_path / "liquid_setup.json"
    meta = json.loads(path.read_text(encoding="utf-8"))
    for key in ("conformers", "stereo"):
        meta["config"].pop(key)                                            # as a folder written before SLAB-START-1
    meta["molecule"].pop("stereo")
    meta["start"].pop("stereo")
    path.write_text(json.dumps(meta), encoding="utf-8")
    tm2, cfg, _meta = L.load_folder(tmp_path)
    assert cfg.conformers == 1 and cfg.stereo == "warn" and tm2.stereo == {}
    assert [f for f in PF.check_liquid(tm2, cfg, meta) if f.id == "stereo"] == []
    assert L.run_record(tm2, cfg, meta).system.packing["conformers"] == 1


# ------------------------------------------------------------------------------------------------ torsion states
def _ended(folder):
    """The folder with its start copied as the slab's end: a run in which nothing moved."""
    shutil.copy(folder / "system.data", folder / "slab_final.data")
    return folder


def test_backbone_torsions_one_per_central_bond_without_rings():
    ether = F.type_molecule(PFDBE, "pfdbe", "oplsaa-pf")
    tors = TS.backbone_torsions(ether)
    labels = [t[4] for t in tors]
    assert len(tors) == 6 and labels.count("pfe-refit OS-CF-CF-CF") == 2 and labels.count("pfe-refit CF-CF-OS-CF") == 2
    assert all(len(t[5]) == 1 for t in tors)
    assert TS.backbone_torsions(F.type_molecule("CCC", "propane", "oplsaa")) == []          # hydrogens are chain ends
    assert TS.backbone_torsions(F.type_molecule("FC(F)(F)C(F)(F)C(F)(F)F", "c3f8", "oplsaa")) == []   # fluorines too
    assert TS.backbone_torsions(F.type_molecule("CC1CCCCC1", "mch", "oplsaa")) == []        # ring bonds left out
    branch = TS.backbone_torsions(F.type_molecule("CC(C)C1CCCCC1", "ipch", "oplsaa"))
    assert len(branch) == 1 and len(branch[0][5]) == 4                                     # 2 ring atoms x 2 methyls


def test_states_from_angles_and_through_the_box():
    assert TS.state_of([0, 29, -29, 31, 60, -119, 121, 180, -170]).tolist() == [0, 0, 0, 1, 1, 1, 2, 2, 2]
    x = np.array([[1.0, 1.0, 0.0], [0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.5, -1.0, 0.0]])       # planar zigzag: trans
    q = np.array([[0, 1, 2, 3]])
    assert abs(abs(TS.dihedral_angles(x, None, q)[0]) - 180.0) < 1e-6
    x[3] = [2.5, 1.0, 0.0]                                                                  # the same side: cis
    assert abs(TS.dihedral_angles(x, None, q)[0]) < 1e-6
    x[3] = [2.5, 0.0, 1.0]
    assert abs(abs(TS.dihedral_angles(x, None, q)[0]) - 90.0) < 1e-6
    wrapped = x.copy()
    wrapped[3] += [20.0, 0.0, -20.0]                                                        # an atom in another image
    assert np.allclose(TS.dihedral_angles(wrapped, [20.0, 20.0, 20.0], q), TS.dihedral_angles(x, None, q))


def test_the_rule_of_the_warning():
    t = [(0, 1, 2, 3, "A-B-C-D", ((0, 3),))]
    n = 400

    def row(start, end):
        return TS.compare(np.array([start]), np.array([end]), t)[0]

    g, tr = np.full(n, TS.GAUCHE), np.full(n, TS.TRANS)
    # every molecule started gauche and stays: stuck
    r = row(g, g)
    assert r["stuck"] and "started gauche" in r["why"] and r["changed"] == 0.0
    # a stiff torsion that sits in trans from start to end: fine
    assert not row(tr, tr)["stuck"]
    # started gauche, 1 % or less left: still stuck; half left: moved
    few = g.copy()
    few[:4] = TS.TRANS
    assert row(g, few)["stuck"]
    half = g.copy()
    half[: n // 2] = TS.TRANS
    assert not row(g, half)["stuck"]
    # a mixed start: stuck when fewer than 1 % changed state, moved otherwise
    mix = g.copy()
    mix[: n // 2] = TS.TRANS
    r = row(mix, mix)
    assert r["stuck"] and "mix (50% gauche, 50% trans)" in r["why"]
    moved = mix.copy()
    moved[:20] = TS.GAUCHE
    assert not row(mix, moved)["stuck"]
    # a trans start that spreads out is what equilibration looks like
    assert not row(tr, half)["stuck"]


def test_the_check_on_a_folder(tmp_path):
    tm = F.type_molecule("CCCC", "butane", "oplsaa", seed=11)
    L.write_liquid_slab(tm, tmp_path / "mix", L.LiquidSlabConfig(seed=11, **SMALL), density_estimate=0.57)
    assert TS.folder_check(tmp_path / "mix") is None                       # no end structure yet
    r = TS.folder_check(_ended(tmp_path / "mix"))
    assert r["start"] == "system.data" and r["end"] == "slab_final.data" and r["stuck"] == ["CT-CT-CT-CT"]
    line = TS.check_lines(r)[0]
    assert not line["ok"] and line["warn"] and "CT-CT-CT-CT (atoms 1-2-3-4)" in line["detail"]
    assert "may not be at conformational equilibrium" in line["detail"]
    # one conformer, all trans, nothing moved: no warning (it cannot be told from a stiff torsion)
    L.write_liquid_slab(tm, tmp_path / "one", L.LiquidSlabConfig(seed=11, conformers=1, **SMALL), density_estimate=0.57)
    r1 = TS.folder_check(_ended(tmp_path / "one"))
    assert r1["torsions"][0]["start"]["trans"] == 1.0 and r1["stuck"] == []
    assert TS.check_lines(r1)[0]["ok"]
    # a bulk liquid's end counts when there is no slab
    (tmp_path / "one" / "slab_final.data").rename(tmp_path / "one" / "bulk_final.data")
    assert TS.folder_check(tmp_path / "one")["end"] == "bulk_final.data"
    # no backbone torsion: nothing to check
    L.write_liquid_slab(F.type_molecule("CCC", "propane", "oplsaa"), tmp_path / "rigid", L.LiquidSlabConfig(**SMALL),
                        density_estimate=0.5)
    assert TS.folder_check(_ended(tmp_path / "rigid")) is None
