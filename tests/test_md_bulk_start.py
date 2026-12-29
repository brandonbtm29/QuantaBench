"""``md bulk-liquid --conformers-from`` (BULK-START-1): the liquid and its gas start from a run folder's conformers, in the
same shares, and never from another stereoisomer."""

import dataclasses
import json
import shutil

import numpy as np
import pytest
from test_md_slab_start import _fake_run_folder, _pair_distances

from quantabench import cli
from quantabench.md import bulk as B
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE
from quantabench.md import write_up as W

RING = "C1CCCCC1"
TRANS, CIS = "C[C@H]1CC[C@H](C)CC1", "C[C@H]1CC[C@@H](C)CC1"        # 1,4-dimethylcyclohexane, atoms in the same order


@pytest.fixture(scope="module")
def ring():
    return F.type_molecule(RING, "cyclohexane", "oplsaa")


@pytest.fixture(scope="module")
def shapes(ring):
    """(chair, twist-boat) of cyclohexane."""
    from quantabench.chem import conformers as C

    mol = F.prepare_molecule(RING)
    ids, e = C.twist_boats(mol, [mol.GetConformer().GetId()], [0.0], "MMFF94s", n_seeds=1)
    chair, twist = np.array(ring.positions, dtype=float), mol.GetConformer(ids[int(np.argmax(e))]).GetPositions()
    assert not np.allclose(np.sort(_pair_distances(chair).ravel()), np.sort(_pair_distances(twist).ravel()), atol=0.1)
    return chair, twist


@pytest.fixture(scope="module")
def run_folder(ring, shapes, tmp_path_factory):
    """A run whose method puts the twist-boat below the chair, which MMFF94s does not."""
    chair, twist = shapes
    root = tmp_path_factory.mktemp("run") / "xtb"
    _fake_run_folder(root, ring, [(0.5, chair), (0.0, twist)], list(range(ring.n_atoms))[::-1])
    return root


def _write(tm, out, **kw):
    return B.write_bulk_liquid(tm, out, B.BulkLiquidConfig(**{"packing": "lattice", "engine": "openmm", **kw}),
                               density_estimate=0.77)


def _kinds(folder, name, known):
    """Which of the ``known`` shapes each molecule of a data file has (-1: none of them)."""
    model = OE.load_model(folder / name, folder / "ff.params")
    want = [np.sort(_pair_distances(p).ravel()) for p in known]
    out = []
    for idx in model.molecules():
        got = np.sort(_pair_distances(model.positions[idx]).ravel())
        out.append(next((k for k, w in enumerate(want) if np.allclose(got, w, atol=2e-3)), -1))
    return out


def _mol(tm, positions):
    from rdkit import Chem

    mol = Chem.AddHs(Chem.MolFromSmiles(tm.smiles))
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, xyz in enumerate(positions):
        conf.SetAtomPosition(i, [float(v) for v in xyz])
    mol.AddConformer(conf, assignId=True)
    return mol


def test_every_molecule_and_every_gas_copy_starts_in_the_given_shape(ring, shapes, run_folder, tmp_path):
    s = _write(ring, tmp_path / "one", conformers=1, conformers_from=str(run_folder), gas_copies=20)
    assert set(_kinds(s.out_dir, "system.data", shapes)) == {1} and _kinds(s.out_dir, "gas.data", shapes) == [1] * 20
    meta = L.read_setup(s.out_dir)
    conf = meta["start"]["conformers"]
    assert (conf["n"], conf["molecules"], conf["gas_copies"], conf["source"]) == (1, [s.n_molecules], [20], str(run_folder))
    assert meta["config"]["conformers_from"] == meta["choices"]["conformers_from"] == str(run_folder)
    readme = (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert f"one conformer in all {s.n_molecules} molecules (tblite-gfn2 energies (QuantaBench run xtb, molecule x1))" in readme
    assert "the gas copies start from the same conformer\n" in readme


def test_several_shapes_have_the_same_shares_in_the_liquid_and_the_gas(ring, shapes, run_folder, tmp_path):
    s = _write(ring, tmp_path / "two", conformers_from=str(run_folder), gas_copies=50)
    ens = L.conformer_ensemble(ring, 8, source=run_folder)             # the twist-boat first: the run's lowest
    liquid, gas = _kinds(s.out_dir, "system.data", shapes), _kinds(s.out_dir, "gas.data", shapes)
    assert [liquid.count(1), liquid.count(0)] == ens.counts(s.n_molecules) and -1 not in liquid
    assert [gas.count(1), gas.count(0)] == ens.counts(50) == L.read_setup(s.out_dir)["start"]["conformers"]["gas_copies"]
    assert 0 < gas.count(0) < gas.count(1)
    assert any(n.startswith("the gas copies start from the same conformers, ") for n in s.notes)
    # a window that leaves the chair out, and a liquid without a gas
    s = _write(ring, tmp_path / "narrow", conformers_from=str(run_folder), conformer_window=0.3, gas=False)
    assert set(_kinds(s.out_dir, "system.data", shapes)) == {1} and not (s.out_dir / "gas.data").exists()
    assert not any("gas copies" in n for n in s.notes) and "gas_copies" not in L.read_setup(s.out_dir)["start"]["conformers"]


def test_without_a_run_folder_nothing_changes(ring, shapes, tmp_path):
    s = _write(ring, tmp_path / "plain", gas_copies=8)
    assert set(_kinds(s.out_dir, "system.data", shapes)) == {0} and _kinds(s.out_dir, "gas.data", shapes) == [0] * 8
    assert "gas_copies" not in L.read_setup(s.out_dir)["start"]["conformers"]
    # a flexible liquid starts from several conformers, its gas from the lowest one, as before
    butane = F.type_molecule("CCCC", "butane", "oplsaa")
    s = _write(butane, tmp_path / "butane", gas_copies=8)
    assert L.read_setup(s.out_dir)["start"]["conformers"]["n"] >= 2
    assert _kinds(s.out_dir, "gas.data", [butane.positions]) == [0] * 8


def test_a_conformer_of_another_isomer_is_left_out(tmp_path):
    trans, cis = F.type_molecule(TRANS, "trans", "oplsaa"), F.type_molecule(CIS, "cis", "oplsaa")
    assert trans.elements == cis.elements
    good, wrong = np.array(trans.positions, dtype=float), np.array(cis.positions, dtype=float)
    order = list(range(trans.n_atoms))[::-1]
    _fake_run_folder(tmp_path / "mixed", trans, [(0.0, wrong), (0.7, good)], order)
    ens = L.conformer_ensemble(trans, 8, source=tmp_path / "mixed")
    assert len(ens.positions) == 1 and ens.energies_kcal == [0.0]       # the right isomer, now the lowest
    assert np.allclose(np.sort(_pair_distances(ens.positions[0]).ravel()), np.sort(_pair_distances(good).ravel()), atol=1e-3)
    left = "1 more in that file is another stereoisomer, left out"
    assert left in ens.notes
    s = _write(trans, tmp_path / "liquid", conformers_from=str(tmp_path / "mixed"), gas_copies=8)
    assert left in s.notes and left in (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert set(_kinds(s.out_dir, "system.data", [good])) == {0} and _kinds(s.out_dir, "gas.data", [good]) == [0] * 8
    _fake_run_folder(tmp_path / "wrong", trans, [(0.0, wrong)], order)
    with pytest.raises(ValueError, match="1 of another stereoisomer"):
        L.conformer_ensemble(trans, 8, source=tmp_path / "wrong")


def test_a_run_whose_smiles_leaves_stereo_open_gives_its_conformers_of_the_built_isomer(tmp_path):
    open_smiles = "CC1CCC(C)CC1"
    tm = F.type_molecule(open_smiles, "dmch", "oplsaa")                 # built as one isomer, the trans one or the cis one
    other = F.type_molecule(CIS if F.type_molecule(TRANS, "t", "oplsaa").stereo["built_smiles"] == tm.stereo["built_smiles"]
                            else TRANS, "other", "oplsaa")
    _fake_run_folder(tmp_path / "open", tm, [(0.0, np.array(other.positions)), (0.7, np.array(tm.positions))],
                     list(range(tm.n_atoms)))
    ens = L.conformer_ensemble(tm, 8, source=tmp_path / "open")
    assert len(ens.positions) == 1 and "1 more in that file is another stereoisomer, left out" in ens.notes
    # a run of the other isomer, written out, is not that molecule; a run that is written out wins over an open one
    _fake_run_folder(tmp_path / "other", other, [(0.0, np.array(other.positions))], list(range(tm.n_atoms)))
    with pytest.raises(ValueError, match="no molecule"):
        L.conformer_ensemble(tm, 8, source=tmp_path / "other")
    marked = F.type_molecule(tm.stereo["built_smiles"], "marked", "oplsaa")
    _fake_run_folder(tmp_path / "both" / "b", marked, [(0.0, np.array(marked.positions))], list(range(tm.n_atoms)))
    (tmp_path / "open" / "x1").rename(tmp_path / "both" / "a")
    (tmp_path / "both" / "b" / "x1").rename(tmp_path / "both" / "c")
    assert L.conformer_ensemble(tm, 8, source=tmp_path / "both").notes == [
        "1 of the 1 conformers in x1_conformers.sdf (within 3 kcal/mol, at most 8)"]


def test_the_lowest_conformer_is_used_when_the_run_has_its_mirror_image(tmp_path):
    """1,2-dimethylcyclohexane with its stereo open: the search makes both mirror images of the trans isomer, and its
    lowest conformer (both methyls equatorial) can be of the one that is not built."""
    from quantabench.chem import conformers as C

    tm = F.type_molecule("CC1CCCCC1C", "dmch", "oplsaa")
    assert F.smiles_from_3d(_mol(tm, tm.positions)) == tm.stereo["built_smiles"]
    low = np.array(tm.positions, dtype=float)
    cs = C.generate(F.prepare_molecule(tm.stereo["built_smiles"]), max_conformers=30, window_kcal=10.0, seed=42)
    every = [cs.mol.GetConformer(i).GetPositions() for i in cs.conf_ids]
    high = next(p for p, e in zip(every, cs.energies_kcal) if e > 1.0)
    flip = [-1.0, 1.0, 1.0]
    order = list(range(tm.n_atoms))
    _fake_run_folder(tmp_path / "run", tm, [(0.0, low * flip), (1.8, high), (1.8, high * flip)], order)
    ens = L.conformer_ensemble(tm, 8, source=tmp_path / "run")
    # the lowest one is there, the right way round, and the pair of mirror images counts once
    assert ens.energies_kcal == pytest.approx([0.0, 1.8]) and np.allclose(ens.positions[0], low, atol=1e-3)
    assert all(F.smiles_from_3d(_mol(tm, p)) == tm.stereo["built_smiles"] for p in ens.positions)
    assert ens.notes == ["2 of the 2 conformers in x1_conformers.sdf (within 3 kcal/mol, at most 8)",
                         "1 of them was reflected: the file has its mirror image, with the same energy"]


@pytest.mark.parametrize("smiles, built", [("CC(=N)N", r"[H]/N=C(\C)N"), ("CC=N", "[H]/N=C/C")])
def test_a_run_of_a_molecule_with_an_open_imine_is_found(tmp_path, smiles, built):
    """RDKit writes the hydrogen of a marked C=N-H as an atom of the SMILES, and not that of an open one."""
    (tmp_path / "x1_summary.json").write_text(json.dumps({"id": "x1", "smiles": smiles, "status": "ok"}), encoding="utf-8")
    assert L._run_molecule(tmp_path, built)[1]["id"] == "x1"


def test_the_energies_are_named_after_the_level_that_ranked(ring, shapes, tmp_path):
    def method(name, level, **summary):
        _fake_run_folder(tmp_path / name, ring, [(0.0, shapes[1])], list(range(ring.n_atoms)))
        d = tmp_path / name / "x1"
        sdf = d / "x1_conformers.sdf"
        sdf.write_text(sdf.read_text(encoding="utf-8").replace("$$$$", f">  <QB_RankLevel>\n{level}\n\n$$$$"), encoding="utf-8")
        s = json.loads((d / "x1_summary.json").read_text(encoding="utf-8"))
        (d / "x1_summary.json").write_text(json.dumps({**s, **summary}), encoding="utf-8")
        return L.conformer_ensemble(ring, 1, source=tmp_path / name).method.split(" (QuantaBench run ")[0]

    assert method("a", "aimnet2", rank={"level": "aimnet2", "label": "AIMNet2 (gas)"}) == \
        "AIMNet2 (gas) energies on tblite-gfn2 geometries"
    assert method("b", "gxtb") == "gxtb energies on tblite-gfn2 geometries"       # a summary without the label
    qm = {"level": "qm", "label": "b3lyp-d3bj/def2-tzvp (QM stage)"}
    assert method("c", "qm", rank=qm, qm={"task": "energy"}) == \
        "b3lyp-d3bj/def2-tzvp (QM stage) energies on tblite-gfn2 geometries"
    assert method("d", "qm", rank=qm, qm={"task": "optimize"}) == \
        "b3lyp-d3bj/def2-tzvp (QM stage) energies at geometries of its own, tblite-gfn2 coordinates"


def test_the_slab_readme_does_not_call_a_runs_energies_mmff94s(ring, run_folder, tmp_path):
    cfg = L.LiquidSlabConfig(lateral=26.0, slab_thickness=26.0, packing="lattice", dispersion="cutoff12", dump_every=0,
                             conformers_from=str(run_folder))
    L.write_liquid_slab(ring, tmp_path / "slab", cfg, density_estimate=0.77)
    text = (tmp_path / "slab" / "README.txt").read_text(encoding="utf-8")
    assert "tblite-gfn2 energies" in text
    assert "These energies come from the QuantaBench build that made the conformers, not from this simulation's" in text
    assert "MMFF94s" not in text.split("THE START")[1].split("Isomer built")[0]
    _fake_run_folder(tmp_path / "single", ring, [(0.0, np.array(ring.positions))], list(range(ring.n_atoms)))
    L.write_liquid_slab(ring, tmp_path / "slab1", dataclasses.replace(cfg, conformers_from=str(tmp_path / "single")),
                        density_estimate=0.77)
    assert "the mix" not in (tmp_path / "slab1" / "README.txt").read_text(encoding="utf-8")


def test_the_methods_paragraph_names_the_run_not_the_mmff_search(ring, run_folder, tmp_path):
    a = _write(ring, tmp_path / "a", conformers=1, conformers_from=str(run_folder), gas_copies=4).out_dir
    b = _write(ring, tmp_path / "b", conformers_from=str(run_folder), gas_copies=4).out_dir
    c = _write(ring, tmp_path / "c", gas_copies=4).out_dir

    def text(*folders):
        return " ".join(W.paragraphs([W.read(f) for f in folders]))

    assert "in the lowest-energy conformer of a separate conformer search (tblite-gfn2 energies). " in text(a)
    assert "MMFF94s" not in text(a)
    assert ("in 2 low-energy conformers of a separate conformer search (tblite-gfn2 energies), assigned at random with the "
            "weights of their Boltzmann factors. ") in text(b)
    both = text(a, c)
    assert "in the lowest-energy conformer of an MMFF94s conformer search" in both
    assert ", or, in one run, in the lowest-energy conformer of a separate conformer search (tblite-gfn2 energies). " in both


def test_the_command(run_folder, tmp_path, capsys):
    base = ["md", "bulk-liquid", "--smiles", RING, "--name", "cyclohexane", "--packing", "lattice", "--engine", "openmm",
            "--gas-copies", "8", "--density", "0.77"]
    assert cli.main([*base, "-o", str(tmp_path / "a"), "--conformers", "1", "--conformers-from", str(run_folder)]) == 0
    out = capsys.readouterr().out
    assert "note: one conformer in all " in out and "note: the gas copies start from the same conformer" in out
    assert cli.main([*base, "-o", str(tmp_path / "b"), "--conformers-from", str(run_folder), "--conformer-window", "0.3"]) == 0
    c = json.loads((tmp_path / "b" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert c["config"]["conformer_window"] == 0.3 and c["start"]["conformers"]["n"] == 1
    capsys.readouterr()
    assert cli.main([*base, "-o", str(tmp_path / "c"), "--conformers-from", str(tmp_path / "nowhere")]) == 2
    assert "Refused: conformers from" in capsys.readouterr().err
    for k, bad in enumerate(("0", "nan")):
        assert cli.main([*base, "-o", str(tmp_path / f"d{k}"), "--conformer-window", bad]) == 2
        assert "conformer_window" in capsys.readouterr().err
    # a run folder whose conformer file was cut to nothing on its way
    shutil.copytree(run_folder, tmp_path / "cut")
    (tmp_path / "cut" / "x1" / "x1_conformers.sdf").write_bytes(b"")
    assert cli.main([*base, "-o", str(tmp_path / "e"), "--conformers-from", str(tmp_path / "cut")]) == 2
    assert "x1_conformers.sdf cannot be read" in capsys.readouterr().err
