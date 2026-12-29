"""FF-2 (``md.ligpargen``, ``--ff ligpargen-cm1a-lbcc``): LigParGen's files read, mapped onto QuantaBench's molecules
by graph isomorphism (never by index), cached by InChIKey with LigParGen's version and the charge model, and written
for both engines with their provenance. The fixtures (tests/data/ligpargen/) are LigParGen 3.0.1's own output for eight
small molecules (four of them used here, the others in test_md_ligpargen_wjlj.py), so every test but the last runs without LigParGen; a stand-in program covers the run path. The
LAMMPS test (energies equal to LigParGen's own LAMMPS file) needs the ``lammps`` module."""

import dataclasses
import io
import json
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from quantabench.chem import external
from quantabench.md import forcefield as F
from quantabench.md import ligpargen as LPG
from quantabench.md import liquid as L

DATA = Path(__file__).parent / "data" / "ligpargen"
C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
FTOH = "OCC(F)(F)C(F)(F)C(F)(F)F"
MTFA = "COC(=O)C(F)(F)F"
TFA = "[O-]C(=O)C(F)(F)F"
SMILES = {"c6f14": C6F14, "ftoh31": FTOH, "mtfa": MTFA, "tfa_anion_cm1a": TFA}
CGEN = {"tfa_anion_cm1a": "CM1A"}
SMALL = dict(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion="cutoff12", dump_every=0)


@pytest.fixture
def cache(monkeypatch, tmp_path):
    """An empty LigParGen cache in tmp_path, and no LigParGen on this computer."""
    root = tmp_path / "lpg-cache"
    monkeypatch.setenv("QUANTABENCH_LIGPARGEN_CACHE", str(root))
    monkeypatch.setattr(LPG, "find_program", lambda refresh=False: None)
    return root


def _seed(root: Path, key: str, version: str = "3.0.1", boss: str = "5.1") -> tuple[Chem.Mol, Path]:
    """A fixture put into the cache as a LigParGen run would leave it (its files and record.json)."""
    mol = F.prepare_molecule(SMILES[key])
    out = LPG.read_output(DATA / key)
    ik, smi = LPG.molecule_key(mol)
    cgen = CGEN.get(key, "CM1A-LBCC")
    prov = {"program": "LigParGen", "version": version, "boss": boss, "cgen": cgen,
            "charges": LPG.CHARGE_MODELS[cgen], "boss_charge_model": out.charge_scale, "net_charge": out.net_charge,
            "optimizations": out.optimizations, "generated": out.generated, "inchikey": ik, "smiles_sent": smi}
    return mol, LPG._store(root / ik, LPG.entry_name(version, boss, cgen, out.net_charge), DATA / key, out, prov)


# ------------------------------------------------------------------------------------------- reading its files
def test_read_output_c6f14():
    out = LPG.read_output(DATA / "c6f14")
    assert out.n_atoms == 20 and sorted(set(out.elements)) == ["C", "F"] and out.elements.count("C") == 6
    assert (len(out.bonds), len(out.angles), len(out.dihedrals), len(out.impropers)) == (19, 36, 45, 0)
    assert (out.version, out.cgen, out.charge_scale, out.net_charge, out.optimizations) == \
        ("3.0.1", "CM1A-LBCC", "CM1L x1.14", 0, 0)
    assert abs(sum(out.charges)) < 1e-5 and set(out.symbols) == {"CF", "F"}
    assert set(out.lj) == {(0.066, 3.5), (0.06, 2.9)}
    assert {tuple(c) for _i, _j, c in out.bonds} == {(268.0, 1.529), (367.0, 1.332)}
    assert [6.622, 0.948, -1.388, -2.118] in [c for *_a, c in out.dihedrals]       # W&J's perfluoroalkane C-C-C-C
    assert out.lpg_types[0] == "opls_800" and re.match(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d", out.generated)


def test_read_output_improper_and_ion():
    mtfa = LPG.read_output(DATA / "mtfa")
    assert len(mtfa.impropers) == 1
    i, j, k, m, c = mtfa.impropers[0]
    assert c[1:] == [-1.0, 2.0]                                             # cvff: K [1 - cos 2φ]
    carbonyl = next(a for a in range(mtfa.n_atoms) if mtfa.symbols[a] == "C")
    assert carbonyl in (i, j, k, m) and sum(mtfa.elements[x] == "O" for x in (i, j, k, m)) == 2
    tfa = LPG.read_output(DATA / "tfa_anion_cm1a")
    assert (tfa.cgen, tfa.net_charge, tfa.charge_scale) == ("CM1A", -1, "CM1A x1.00")
    assert abs(sum(tfa.charges) + 1) < 1e-5


def test_read_output_refuses_inconsistent_files(tmp_path):
    for name in ("lammps.lmp", "openmm.pdb"):
        (tmp_path / f"MOL.{name}").write_text((DATA / "ftoh31" / f"MOL.{name}").read_text(encoding="utf-8"),
                                              encoding="utf-8")
    LPG.read_output(tmp_path)                                               # the two required files are enough
    lmp = (tmp_path / "MOL.lammps.lmp").read_text(encoding="utf-8")
    (tmp_path / "MOL.lammps.lmp").write_text(lmp.replace("      14 bonds", "      13 bonds"), encoding="utf-8")
    with pytest.raises(LPG.LigParGenError, match="bonds in the header"):
        LPG.read_output(tmp_path)
    (tmp_path / "MOL.lammps.lmp").write_text(lmp, encoding="utf-8")
    pdb = (tmp_path / "MOL.openmm.pdb").read_text(encoding="utf-8").splitlines()
    atoms = [x for x in pdb if x.startswith("ATOM")]
    (tmp_path / "MOL.openmm.pdb").write_text("\n".join([atoms[1], atoms[0], *pdb[2:]]) + "\n", encoding="utf-8")
    with pytest.raises(LPG.LigParGenError, match="different orders|says"):
        LPG.read_output(tmp_path)
    with pytest.raises(LPG.LigParGenError, match="are needed"):
        LPG.read_output(tmp_path / "nothing")


def test_versions_and_program_spec(tmp_path, monkeypatch):
    spec = external.PROGRAMS["ligpargen"]
    line = "LigParGen 3.0.1 (BOSS 5.1) \u00b7 Jorgensen Research Group, Yale University"
    assert re.search(spec.version_regex, line).group(1) == "3.0.1 (BOSS 5.1)"
    assert LPG.split_version("3.0.1 (BOSS 5.1)") == ("3.0.1", "5.1") == LPG.split_version(line)
    assert not spec.engine
    exe = tmp_path / "App" / "resources" / "bin" / "ligpargen.cmd"         # an app install that is not on PATH
    exe.parent.mkdir(parents=True)
    exe.write_text("stand-in", encoding="utf-8")
    monkeypatch.setenv("PATH", "")
    monkeypatch.setenv("QB_TEST_APPS", str(tmp_path / "App"))
    var = "%QB_TEST_APPS%" if sys.platform == "win32" else "$QB_TEST_APPS"
    found = external._search(dataclasses.replace(spec, app_paths=(f"{var}/resources/bin/ligpargen.cmd",
                                                                  "%QB_UNSET_VAR%/x", "$QB_UNSET_VAR/x")))
    assert found == (str(exe), "its app's folder")


# ------------------------------------------------------------------------------------------------ the mapping
def test_map_atoms_by_graph_whatever_the_order():
    out = LPG.read_output(DATA / "ftoh31")
    mol = F.prepare_molecule(FTOH)
    perm = LPG.map_atoms(mol, out)
    assert [out.elements[p] for p in perm] == [a.GetSymbol() for a in mol.GetAtoms()]
    lpg_bonds = {frozenset((i, j)) for i, j, _c in out.bonds}
    assert {frozenset((perm[b.GetBeginAtomIdx()], perm[b.GetEndAtomIdx()])) for b in mol.GetBonds()} == lpg_bonds
    o = next(a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O")
    assert out.symbols[perm[o]] == "OH" and out.charges[perm[o]] < -0.6
    order = list(np.random.default_rng(7).permutation(mol.GetNumAtoms()))
    shuffled = Chem.RenumberAtoms(mol, [int(x) for x in order])            # atom i of shuffled = atom order[i]
    perm2 = LPG.map_atoms(shuffled, out)
    assert [out.charges[perm2[i]] for i in range(len(order))] == \
        pytest.approx([out.charges[perm[order[i]]] for i in range(len(order))], abs=1e-4)   # symmetric atoms may swap


def test_map_atoms_refuses_another_molecule():
    out = LPG.read_output(DATA / "ftoh31")
    with pytest.raises(LPG.LigParGenError, match="atoms"):
        LPG.map_atoms(F.prepare_molecule(C6F14), out)
    isomer = F.prepare_molecule("OC(F)(F)C(F)(F)C(F)(F)CF")                 # same atoms and bond count, other graph
    with pytest.raises(LPG.LigParGenError, match="not this one"):
        LPG.map_atoms(isomer, out)


# --------------------------------------------------------------------------------------- the typed molecule
def test_typed_from_the_cache_without_ligpargen(cache):
    mol, entry = _seed(cache, "c6f14")
    assert entry.name == "lpg3.0.1-boss5.1_CM1A-LBCC_q+0" and (entry / "record.json").is_file()
    tm = F.type_molecule(C6F14, "C6F14", F.LIGPARGEN_FF, mol=mol)
    assert tm.forcefield == F.LIGPARGEN_FF and "LigParGen 3.0.1 (BOSS 5.1)" in tm.label and "1.14*CM1A-LBCC" in tm.label
    assert set(tm.lj_types) == {"lpg_CF", "lpg_F"} and tm.lj_types["lpg_F"].sigma == 2.9
    assert tm.styles == {"bond": "harmonic", "angle": "harmonic", "dihedral": "opls", "improper": "cvff"}
    assert (tm.mixing, tm.special_lj, tm.special_coul) == ("geometric", (0.0, 0.0, 0.5), (0.0, 0.0, 0.5))
    assert abs(tm.net_charge) < 1e-12 and (len(tm.bonds), len(tm.angles), len(tm.dihedrals)) == (19, 36, 45)
    out = LPG.read_output(DATA / "c6f14")
    perm = LPG.map_atoms(mol, out)
    assert list(tm.charges) == pytest.approx([out.charges[p] for p in perm], abs=1e-6)
    cf3 = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "C"
           and sum(n.GetSymbol() == "F" for n in a.GetNeighbors()) == 3]
    assert len(cf3) == 2 and all(tm.charges[i] > 0.4 for i in cf3)
    p = tm.options["ligpargen"]
    assert (p["version"], p["boss"], p["charges"], p["cgen"]) == ("3.0.1", "5.1", "1.14*CM1A-LBCC", "CM1A-LBCC")
    assert p["cache"].startswith("cached (LigParGen is not installed") and p["cache_entry"].endswith(entry.name)
    assert tm.versions == {"ligpargen": "3.0.1", "boss": "5.1"} and any("Dodda" in r for r in tm.references)
    lines = F.choice_lines(tm)
    assert lines[0] == f"Force field: {F.LIGPARGEN_FF} (chosen explicitly)."
    assert lines[1].startswith("Parameters: LigParGen 3.0.1 (BOSS 5.1), charges 1.14*CM1A-LBCC, made 2026-12-06")
    assert any("graph isomorphism" in n for n in tm.notes) and any("merged into 2 LAMMPS atom types" in n
                                                                   for n in tm.notes)
    back = F.TypedMolecule.from_dict(json.loads(json.dumps(tm.to_dict())))
    assert back.options == tm.options and back.bond_types == tm.bond_types


def test_typed_ftoh_and_mtfa_terms(cache):
    mol, _e = _seed(cache, "ftoh31")
    tm = F.type_molecule(FTOH, "ftoh", F.LIGPARGEN_FF, mol=mol)
    assert set(tm.lj_types) == {"lpg_OH", "lpg_HO", "lpg_CT", "lpg_CF", "lpg_F", "lpg_HC"}
    assert (tm.lj_types["lpg_HO"].epsilon, tm.lj_types["lpg_HO"].sigma) == (0.0, 0.0)
    assert "CF-F" in tm.bond_types and tm.bond_types["CF-F"].coeffs == [367.0, 1.332]
    mol, _e = _seed(cache, "mtfa")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol)
    assert len(tm.impropers) == 1 and list(tm.improper_types.values())[0].style == "cvff"
    a, b, c, d, _k = tm.impropers[0]
    carbonyl = next(x.GetIdx() for x in mol.GetAtoms() if x.GetSymbol() == "C" and x.GetHybridization().name == "SP2")
    assert carbonyl in (a, b, c, d)
    assert any("all four coefficients 0" in n for n in tm.notes)


def test_not_installed_and_nothing_cached(cache):
    with pytest.raises(F.ForceFieldError) as e:
        F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF)
    msg = str(e.value)
    assert "LigParGen not found" in msg and "Set up the ligpargen command" in msg and LPG.SITE in msg
    assert "--engine-path ligpargen=" in msg and "No cached parameters" in msg
    ok, why = F.backend_available(F.LIGPARGEN_FF)
    assert not ok and "cache" in why


def test_ions_refused_for_liquids_typed_with_cm1a(cache):
    with pytest.raises(F.ForceFieldError, match="neutral molecules only"):
        F.type_molecule(TFA, "tfa", F.LIGPARGEN_FF)
    mol, _e = _seed(cache, "tfa_anion_cm1a")
    with pytest.raises(LPG.LigParGenError, match="neutral molecules only.*cgen='CM1A'"):
        LPG.typed_molecule(mol)
    tm = LPG.typed_molecule(mol, "tfa", cgen="CM1A")
    assert tm.formal_charge == -1 and abs(tm.net_charge + 1) < 1e-12 and "CM1A (x1.00)" in tm.label
    tm.check()


def test_symmetric_charges_option(cache):
    """--ligpargen-charges symmetric: one charge per symmetry class (its LigParGen mean), the net charge kept."""
    mol, _e = _seed(cache, "c6f14")
    raw = F.type_molecule(C6F14, "C6F14", F.LIGPARGEN_FF, mol=mol)
    sym = F.type_molecule(C6F14, "C6F14", F.LIGPARGEN_FF, mol=mol, ligpargen_charges="symmetric")
    ranks = np.array(list(Chem.CanonicalRankAtoms(mol, breakTies=False)))
    spreads = []
    for r in set(ranks.tolist()):
        idx = np.flatnonzero(ranks == r)
        spreads.append(np.ptp(raw.charges[idx]))
        assert np.ptp(sym.charges[idx]) < 1e-12
        assert sym.charges[idx].mean() == pytest.approx(raw.charges[idx].mean(), abs=1e-12)
    assert max(spreads) > 0.005 and abs(sym.net_charge) < 1e-12 and len(set(ranks.tolist())) == 6
    p, q = sym.options["ligpargen"], raw.options["ligpargen"]
    assert p["charges_averaged"] and p["averaged_classes"] == 6 and p["raw_spread_e"] == pytest.approx(max(spreads))
    assert q["charges_averaged"] is False and "averaged" not in raw.label
    assert "averaged over symmetry-equivalent atoms" in sym.label and "--ligpargen-charges symmetric" in \
        F.choice_lines(sym)[1]
    assert any(n.startswith("charges averaged over symmetry-equivalent atoms (6 classes") for n in sym.notes)
    assert sym.lj_types == raw.lj_types and sym.dihedral_types == raw.dihedral_types
    with pytest.raises(F.ForceFieldError, match="LigParGen charge option"):
        F.type_molecule(C6F14, "m", "oplsaa", ligpargen_charges="symmetric")
    with pytest.raises(F.ForceFieldError, match="raw or symmetric"):
        F.type_molecule(C6F14, "m", F.LIGPARGEN_FF, mol=mol, ligpargen_charges="mean")


def test_cli_ligpargen_charges(cache, tmp_path, capsys):
    from quantabench import cli

    _seed(cache, "mtfa")
    base = ["md", "liquid-slab", "--smiles", MTFA, "--name", "mtfa", "--lateral", "25.5", "--thickness", "18",
            "--packing", "lattice", "--dispersion", "cutoff12", "--engine", "lammps", "--gpu", "no", "--force",
            "--ff", F.LIGPARGEN_FF]
    assert cli.main([*base, "-o", str(tmp_path / "sym"), "--ligpargen-charges", "symmetric"]) == 0
    out = capsys.readouterr().out
    assert "Parameters: LigParGen 3.0.1 (BOSS 5.1), charges 1.14*CM1A-LBCC, averaged over symmetry-equivalent" in out
    meta = json.loads((tmp_path / "sym" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["forcefield"]["options"]["ligpargen"]["charges_averaged"] is True
    assert cli.main([*base[:-2], "-o", str(tmp_path / "x"), "--ligpargen-charges", "symmetric"]) == 2
    assert "LigParGen charge option" in capsys.readouterr().err
    bulk = ["md", "bulk-liquid", "--smiles", MTFA, "--name", "mtfa", "--packing", "lattice", "--molecules", "300",
            "--engine", "lammps", "--force", "--ff", F.LIGPARGEN_FF, "--ligpargen-charges", "symmetric"]
    assert cli.main([*bulk, "-o", str(tmp_path / "bulk")]) == 0               # the check to run first
    out = capsys.readouterr().out
    assert "charges averaged over symmetry-equivalent atoms), for comparison. They are no longer LigParGen's output" in out
    assert LPG.COMPARISON not in out and "compare this run's density and heat of vaporization with" in out      # not told to run what this is
    assert cli.main([*bulk, "--no-gas", "-o", str(tmp_path / "dense")]) == 0
    assert "compare this run's density with measured values" in capsys.readouterr().out
    flow = ["md", "transport", *bulk[2:8], "--engine", "lammps", "--force", "--ff", F.LIGPARGEN_FF]
    assert cli.main([*flow, "--ligpargen-charges", "symmetric", "-o", str(tmp_path / "flow")]) == 0
    assert "averaged over symmetry-equivalent atoms" in capsys.readouterr().out


def test_backend_listed_and_options():
    assert F.LIGPARGEN_FF == LPG.FF_KEY and F.LIGPARGEN_FF in F.BACKENDS and F.BACKENDS[F.LIGPARGEN_FF].external
    text = io.StringIO()
    F.describe_backends(file=text)
    assert F.LIGPARGEN_FF in text.getvalue() and "used only when asked for" in text.getvalue()
    assert "for comparison" in F.BACKENDS[F.LIGPARGEN_FF].description and F.LIGPARGEN_FF not in (F.DEFAULT_FF, F.FALLBACK_FF)
    with pytest.raises(F.ForceFieldError, match="OPLS-AA force fields"):
        F.type_molecule(C6F14, "m", F.LIGPARGEN_FF, fccf_torsion="wj2001")
    with pytest.raises(F.ForceFieldError, match=rf"Try --ff oplsaa-any .*to compare .*{F.LIGPARGEN_FF}"):     # named, never picked
        F.type_molecule("FC(F)(Cl)C(F)(Cl)Cl", "cfc")


# ------------------------------------------------------------- LigParGen's header, the papers, "for comparison"
PAPERS = ("10.1093/nar/gkx312", "10.1021/acs.jpcb.7b00272", "10.1002/jcc.20297", "10.1021/ja9621760")


@pytest.mark.parametrize("key", sorted(p.name for p in DATA.iterdir() if p.is_dir()))
def test_the_test_files_keep_ligpargens_header(key):
    """The test files are LigParGen's output as it wrote it, its own header line first."""
    lmp = (DATA / key / "MOL.lammps.lmp").read_text(encoding="utf-8")
    itp = (DATA / key / "MOL.gmx.itp").read_text(encoding="utf-8")
    assert lmp.splitlines()[0].strip() == "LAMMPS data file generated with LigParGen 3.0.1 - Jorgensen Lab"
    assert "Generated with LigParGen 3.0.1" in itp and "William L. Jorgensen Lab" in itp
    assert LPG.read_output(DATA / key).header == lmp.splitlines()[0].strip()


def test_the_test_files_readme_names_the_papers_and_the_permission():
    text = (DATA / "README.md").read_text(encoding="utf-8")
    assert all(doi in text for doi in PAPERS) and "with the authors' permission" in text
    assert "for comparison" in text and "not QuantaBench's license" in text
    assert len(LPG.REFERENCES) == 4 and all(any(doi in r for r in LPG.REFERENCES) for doi in PAPERS)


def test_the_cache_keeps_the_files_as_ligpargen_wrote_them(cache):
    mol, entry = _seed(cache, "mtfa")
    for ext in LPG.FILES:
        assert (entry / f"MOL.{ext}").read_bytes() == (DATA / "mtfa" / f"MOL.{ext}").read_bytes()
    rec = json.loads((entry / "record.json").read_text(encoding="utf-8"))      # a record from before the header was kept
    del rec["output"]["header"]
    (entry / "record.json").write_text(json.dumps(rec), encoding="utf-8")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol)
    assert tm.options["ligpargen"]["header"].endswith("generated with LigParGen 3.0.1 - Jorgensen Lab")


def _averaged(run: Path, out: Path):
    """The run folder's twin with the symmetry-averaged charges, as ``md.write_up`` reads it."""
    from quantabench.md import write_up as W

    meta = json.loads((run / "liquid_setup.json").read_text(encoding="utf-8"))
    mol = F.prepare_molecule(meta["molecule"]["smiles"])
    tm = F.type_molecule(meta["molecule"]["smiles"], "mtfa", F.LIGPARGEN_FF, mol=mol, ligpargen_charges="symmetric")
    L.write_liquid_slab(tm, out, L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    return W.read(out)


def test_the_variants_are_not_repeats_of_each_other(cache, tmp_path):
    """``md compare`` pools runs of one force field; LigParGen's charges as they are and averaged ones are two models. Where a
    result was kept (this computer's cache or a new run) is no difference."""
    from quantabench.md import repeats as R

    mol, _e = _seed(cache, "mtfa")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol)
    L.write_liquid_slab(tm, tmp_path / "raw", L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    tm.options["ligpargen"]["cache"] = "new"
    L.write_liquid_slab(tm, tmp_path / "raw2", L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    _averaged(tmp_path / "raw", tmp_path / "sym")
    raw, raw2, sym = (R.read(tmp_path / x, structure=False) for x in ("raw", "raw2", "sym"))
    assert raw.group == raw2.group != sym.group and sym.forcefield.endswith("with averaged charges")
    key = "Force field options"
    assert raw.settings[key] == raw2.settings[key] != sym.settings[key] and "3.0.1" in raw.settings[key]


def test_said_on_water_too(cache, tmp_path, capsys):
    """Films on water, a molecule dissolved in it or crossing its surface: the parameter file has LigParGen's header line and
    says what the values are, and so does the film's methods paragraph."""
    from quantabench import cli
    from quantabench.md import write_up as W

    _seed(cache, "mtfa")
    mol = ["--smiles", MTFA, "--name", "mtfa", "--ff", F.LIGPARGEN_FF, "--force"]
    for cmd, more in (("water-slab", ["--per-side", "5"]), ("solvation", [])):
        out = tmp_path / cmd
        assert cli.main(["md", cmd, *mol, *more, "-o", str(out)]) == 0, capsys.readouterr().err
        text = " ".join((out / "ff.params").read_text(encoding="utf-8").replace("#", " ").split())
        assert "generated with LigParGen 3.0.1 - Jorgensen Lab" in text and LPG.COMPARISON in text, cmd
        assert text.count(LPG.COMPARISON) == 1                                      # the molecule's, not the water's
        said = capsys.readouterr().out                   # its density is the water's: the liquid has to be run by itself
        assert f"md bulk-liquid --ff {F.LIGPARGEN_FF}" in said and "compare this run's density" not in said, cmd
    film = W.read(tmp_path / "water-slab")
    assert "output of LigParGen 3.0.1, used for comparison" in " ".join(W.paragraphs([film]))


def test_said_wherever_the_parameters_are_used(cache, tmp_path):
    """The run folder, the check before a run and the methods paragraph: LigParGen's values, for comparison."""
    from quantabench.md import preflight as PF
    from quantabench.md import write_up as W
    from quantabench.md.simulate import FF_LABELS

    mol, _e = _seed(cache, "mtfa")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol)
    assert tm.label.endswith(": LigParGen's values, for comparison")
    assert F.choice_lines(tm)[1:] == LPG.comparison_lines(tm) and LPG.comparison_lines(tm)[-1] == LPG.COMPARISON
    run = tmp_path / "run"
    s = L.write_liquid_slab(tm, run, L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    for name in ("README.txt", "ff.params"):
        text = " ".join((run / name).read_text(encoding="utf-8").replace("#", " ").split())
        assert "generated with LigParGen 3.0.1 - Jorgensen Lab" in text and LPG.COMPARISON in text, name
    readme = (run / "README.txt").read_text(encoding="utf-8")
    assert all(doi in readme for doi in PAPERS)
    (found,) = [f for f in s.findings if f.id == "comparison-set"]
    assert found.severity == "warning" and LPG.COMPARISON in found.message and "md bulk-liquid" in found.fix, PF.format_findings(s.findings)
    text = W._fallback_sentence([W.read(run)])
    assert "output of LigParGen 3.0.1, used for comparison" in text and "not been validated" in text
    said = [i.text for i in W.checklist([W.read(run)]) if i.topic == "Force field"]          # neither "by analogy" nor "published"
    assert len(said) == 1 and said[0].startswith("LigParGen's values are a comparison set: say so, cite LigParGen's four papers")
    assert "1.14\\*CM1A-LBCC" in W.write_up([run]).markdown() and "1.14*CM1A" not in W.write_up([run]).markdown()
    assert "for comparison" in FF_LABELS[F.LIGPARGEN_FF]
    sentences = W._fallback_sentence([W.read(run), _averaged(run, tmp_path / "sym")])       # two models of one molecule: one each
    assert sentences.count("the output of LigParGen 3.0.1") == sentences.count("used for comparison") == 2
    assert "3.0.1 (the charges averaged over symmetry-equivalent atoms), used" in sentences
    assert "In the runs of mtfa with OPLS-AA from LigParGen 3.0.1, the parameters" in sentences
    assert "In the runs of mtfa with OPLS-AA from LigParGen 3.0.1 with averaged charges, the parameters" in sentences
    plain = F.type_molecule(C6F14, "C6F14", "oplsaa")                  # nothing of this for another force field
    assert LPG.comparison_lines(plain) == [] and "LigParGen" not in " ".join([*plain.notes, *F.choice_lines(plain)])


def test_changed_values_are_no_longer_called_ligpargens_output(cache, tmp_path):
    """With --overrides or averaged charges the texts say that QuantaBench changed something."""
    from quantabench.md import write_up as W

    mol, _e = _seed(cache, "mtfa")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol, ligpargen_charges="symmetric")
    assert LPG.changes_here(tm) == ["charges averaged over symmetry-equivalent atoms"]
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol, overrides={"source": "a test", "lj": {"lpg_F": {"sigma": 2.95}}})
    assert LPG.changes_here(tm) == ["parameters replaced with --overrides"] == LPG.changes_here(tm.to_dict())
    note = LPG.comparison_note(tm)
    assert "no longer LigParGen's output as it stands" in note and note == F.choice_lines(tm)[-1] == LPG.comparison_note(tm.to_dict())
    s = L.write_liquid_slab(tm, tmp_path / "run", L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    assert any(f.id == "comparison-set" and note in f.message for f in s.findings)
    for name in ("README.txt", "ff.params"):
        text = " ".join((tmp_path / "run" / name).read_text(encoding="utf-8").replace("#", " ").split())
        assert note in text and LPG.COMPARISON not in text, name
    text = W._fallback_sentence([W.read(tmp_path / "run")])
    assert "are, apart from the changed ones, the output of LigParGen 3.0.1, used for comparison" in text
    said = [i.text for i in W.checklist([W.read(tmp_path / "run")]) if i.topic == "Force field"]
    assert any(x.startswith("LigParGen's values with changes made in QuantaBench (parameters replaced with --overrides) are a") for x in said)
    assert LPG.changes_here(F.type_molecule(C6F14, "C6F14", "oplsaa")) == []


def test_short_label_without_boss_version(cache):
    """The name of the model in ``md compare`` does not depend on whether LigParGen told BOSS's version."""
    mol, _e = _seed(cache, "mtfa")
    d = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol).to_dict()
    assert F.short_label(d) == "OPLS-AA from LigParGen 3.0.1"
    assert F.short_label(dict(d, label=d["label"].replace(" (BOSS 5.1)", ""))) == "OPLS-AA from LigParGen 3.0.1"


# ------------------------------------------------------------------------------- the run path (a stand-in)
def _stand_in(tmp_path: Path, smiles_to_fixture: dict[str, str]) -> Path:
    """A fake ``ligpargen`` that answers ``batch in.csv -o out ...`` from the fixtures and counts its runs."""
    script = tmp_path / "fake_ligpargen.py"
    script.write_text(f"""
import csv, json, shutil, sys
from pathlib import Path
DATA, COUNT, MAP = Path({str(DATA)!r}), Path({str(tmp_path / 'runs.txt')!r}), {json.dumps(smiles_to_fixture)}
args = sys.argv[1:]
assert args[0] == "batch" and "-f" in args, args
rows = list(csv.DictReader(open(args[1], encoding="ascii")))
Path("seen.csv").write_text(open(args[1], encoding="ascii").read())
out = Path(args[args.index("-o") + 1]); out.mkdir()
summary = []
for r in rows:
    key = MAP.get(r["smiles"])
    if key is None:
        summary.append({{"name": r["name"], "ok": False, "why": "RDKit, which LigParGen uses to read SMILES, "
                        "cannot read this one.", "files": 0}})
        continue
    (out / r["name"]).mkdir()
    for f in (DATA / key).iterdir():
        shutil.copy(f, out / r["name"] / f.name)
    summary.append({{"name": r["name"], "ok": True, "why": "", "files": 5}})
(out / "summary.json").write_text(json.dumps(summary))
COUNT.write_text(str(int(COUNT.read_text()) + 1) if COUNT.exists() else "1")
print("LigParGen finished succesfully!")
""", encoding="utf-8")
    return script


class _Fake(LPG.Program):
    def command(self) -> list[str]:
        return [sys.executable, self.path]


def test_runs_ligpargen_then_uses_its_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("QUANTABENCH_LIGPARGEN_CACHE", str(tmp_path / "cache"))
    canon = {LPG.molecule_key(F.prepare_molecule(SMILES[k]))[1]: k for k in ("ftoh31", "mtfa")}
    fake = _Fake(str(_stand_in(tmp_path, canon)), "3.0.1", "5.1", "test")
    monkeypatch.setattr(LPG, "find_program", lambda refresh=False: fake)
    runs = tmp_path / "runs.txt"
    tm = F.type_molecule(FTOH, "ftoh", F.LIGPARGEN_FF)
    p = tm.options["ligpargen"]
    assert runs.read_text() == "1" and p["cache"] == "new" and p["smiles_sent"] in canon
    entry = tmp_path / "cache" / p["cache_entry"]
    assert entry.name == "lpg3.0.1-boss5.1_CM1A-LBCC_q+0"
    assert sorted(x.name for x in entry.iterdir()) == sorted([*(f"MOL.{e}" for e in LPG.FILES), "record.json"])
    rec = json.loads((entry / "record.json").read_text(encoding="utf-8"))
    assert rec["provenance"]["inchikey"] == entry.parent.name and rec["output"]["version"] == "3.0.1"
    again = F.type_molecule(FTOH, "ftoh", F.LIGPARGEN_FF)
    assert runs.read_text() == "1" and again.options["ligpargen"]["cache"] == "cached"
    np.testing.assert_allclose(sorted(again.charges), sorted(tm.charges))
    mol = F.prepare_molecule(FTOH)
    fresh = LPG.typed_molecule(mol, refresh=True)
    assert runs.read_text() == "2" and fresh.options["ligpargen"]["cache"] == "new (refreshed)"
    assert sorted(x.name for x in entry.parent.iterdir()) == [entry.name]          # replaced, not duplicated
    newer = _Fake(fake.path, "3.0.2", "5.1", "test")                               # a new LigParGen: a new entry
    monkeypatch.setattr(LPG, "find_program", lambda refresh=False: newer)
    F.type_molecule(FTOH, "ftoh", F.LIGPARGEN_FF)
    assert runs.read_text() == "3" and (entry.parent / "lpg3.0.2-boss5.1_CM1A-LBCC_q+0").is_dir()
    monkeypatch.setattr(LPG, "find_program", lambda refresh=False: None)          # gone: the newest cached one
    assert F.type_molecule(FTOH, "ftoh", F.LIGPARGEN_FF).options["ligpargen"]["version"] == "3.0.2"
    with pytest.raises(F.ForceFieldError, match="LigParGen refused the molecule: RDKit"):
        LPG.parameters(F.prepare_molecule("CCOC(=O)C(F)(F)F"), program=fake)


def test_a_run_that_broke_off_is_not_kept(tmp_path):
    """A LAMMPS file beside a failed exit code and no summary may be half written: it is refused."""
    script = tmp_path / "breaks.py"
    script.write_text("import sys\nfrom pathlib import Path\nout = Path('out/MOL')\nout.mkdir(parents=True)\n"
                      "(out / 'MOL.lammps.lmp').write_text('half')\nprint('no space left')\nsys.exit(3)\n", encoding="utf-8")
    with pytest.raises(LPG.LigParGenError, match=r"broke off \(exit 3\):\nno space left"):
        LPG.run(MTFA, 0, "CM1A-LBCC", tmp_path / "work", _Fake(str(script), "3.0.1", "5.1", "test"))


@pytest.mark.skipif(sys.platform == "win32", reason="looks for the child with ps")
def test_a_run_out_of_time_ends_boss_too(tmp_path):
    """The command starts BOSS as a child: when the time is up both end."""
    script = tmp_path / "slow.py"
    script.write_text("import subprocess, sys\nfrom pathlib import Path\n"
                      "p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(120)'])\n"
                      f"Path({str(tmp_path / 'child')!r}).write_text(str(p.pid))\np.wait()\n", encoding="utf-8")
    with pytest.raises(LPG.LigParGenError, match="did not finish within 3 s"):
        LPG.run(MTFA, 0, "CM1A-LBCC", tmp_path / "work", _Fake(str(script), "3.0.1", "5.1", "test"), timeout=3)
    pid = (tmp_path / "child").read_text()
    for _ in range(50):
        state = subprocess.run(["ps", "-o", "stat=", "-p", pid], capture_output=True, text=True).stdout.strip()
        if not state or state.startswith("Z"):
            break
        time.sleep(0.1)
    assert not state or state.startswith("Z")
    with pytest.raises(LPG.LigParGenError, match="could not be started"):
        LPG.run(MTFA, 0, "CM1A-LBCC", tmp_path / "work2", LPG.Program(str(tmp_path / "none"), "3.0.1", "5.1", "test"))


def test_a_cached_entry_for_another_graph_is_skipped(cache):
    mol, entry = _seed(cache, "ftoh31")
    other = F.prepare_molecule(C6F14)
    assert LPG._cached(other, entry.parent, "lpg*") is None                        # e.g. a tautomer's entry
    assert LPG._cached(mol, entry.parent, "lpg*")[3] == entry


# ------------------------------------------------------------------------------- both engines' inputs
def test_liquid_folder_records_where_the_parameters_came_from(cache, tmp_path):
    from quantabench.md import openmm_engine as OE

    mol, _e = _seed(cache, "mtfa")
    tm = F.type_molecule(MTFA, "mtfa", F.LIGPARGEN_FF, mol=mol)
    run = tmp_path / "run"
    L.write_liquid_slab(tm, run, L.LiquidSlabConfig(**SMALL), density_estimate=1.27, force=True)
    params = (run / "ff.params").read_text(encoding="utf-8")
    readme = (run / "README.txt").read_text(encoding="utf-8")
    meta = json.loads((run / "liquid_setup.json").read_text(encoding="utf-8"))
    comp = json.loads((run / "run.json").read_text(encoding="utf-8"))["parameterization"]["components"][0]
    assert "# Parameters: LigParGen 3.0.1 (BOSS 5.1), charges 1.14*CM1A-LBCC, made 2026-12-06" in params
    assert "improper_coeff 1 " in params and f"Force field used: {F.LIGPARGEN_FF} (requested: {F.LIGPARGEN_FF})" \
        in params
    assert "Parameters: LigParGen 3.0.1 (BOSS 5.1)" in readme and "Dodda" in readme
    assert meta["forcefield"]["key"] == F.LIGPARGEN_FF
    assert meta["forcefield"]["options"]["ligpargen"]["charges"] == "1.14*CM1A-LBCC"
    assert meta["molecule"]["versions"] == {"ligpargen": "3.0.1", "boss": "5.1"}
    assert comp["forcefield"] == F.LIGPARGEN_FF and comp["options"]["ligpargen"]["version"] == "3.0.1"
    model = OE.load_model(run / "system.data", run / "ff.params")          # what the OpenMM engine reads
    phys = OE.physics_from_setup(meta, "bulk")
    phys.cutoff_A = min(phys.cutoff_A, float(min(model.box_len)) / 2 - 0.5)   # this small box: the styles are checked
    OE._check(model, phys)
    assert len(model.impropers) == meta["n_molecules"] and OE._torsions("cvff", model.coeffs["improper"][1])[0][0] == 2


@pytest.mark.parametrize("key", ["c6f14", "ftoh31", "mtfa"])
def test_lammps_energy_equals_ligpargens_own(key, cache, tmp_path, monkeypatch):
    """QuantaBench's files for one molecule at LigParGen's geometry give the energy of LigParGen's own LAMMPS file,
    term by term: the parameters, the atom map and the writers agree."""
    lammps = pytest.importorskip("lammps")
    mol, entry = _seed(cache, key)
    tm = F.type_molecule(SMILES[key], key, F.LIGPARGEN_FF, mol=mol)
    out = LPG.read_output(DATA / key)
    perm = LPG.map_atoms(mol, out)
    xyz = np.array(out.coords)[perm]
    xyz = xyz - xyz.min(axis=0) + 5.0
    monkeypatch.chdir(tmp_path)
    L.write_data(tmp_path / "qb.data", tm, xyz, 1, tuple(xyz.max(axis=0) + 5.0), key)
    L.write_ff_params(tmp_path / "qb.params", tm)
    (tmp_path / "lpg.data").write_text((DATA / key / "MOL.lammps.lmp").read_text(encoding="utf-8"), encoding="utf-8")

    def energies(data: str, params: str | None) -> dict[str, float]:
        lmp = lammps.lammps(cmdargs=["-nocite", "-log", "none", "-screen", "none"])
        try:
            for c in ("units real", "atom_style full", "boundary m m m", "pair_style lj/cut/coul/cut 40.0",
                      "pair_modify mix geometric", "bond_style harmonic", "angle_style harmonic",
                      "dihedral_style opls", "improper_style cvff", "special_bonds lj/coul 0.0 0.0 0.5",
                      f"read_data {data}", *([f"include {params}"] if params else []),
                      "thermo_style custom pe evdwl ecoul ebond eangle edihed eimp", "run 0"):
                lmp.command(c)
            return {k: lmp.get_thermo(k) for k in ("pe", "evdwl", "ecoul", "ebond", "eangle", "edihed", "eimp")}
        finally:
            lmp.close()

    ours, theirs = energies("qb.data", "qb.params"), energies("lpg.data", None)
    for k in theirs:
        assert ours[k] == pytest.approx(theirs[k], abs=2e-3), (k, ours, theirs)


# ---------------------------------------------------------------------------------- the real program
@pytest.mark.external
def test_real_ligpargen_types_c6f14(tmp_path, monkeypatch):
    prog = LPG.find_program()
    if prog is None:
        pytest.skip("LigParGen is not installed")
    monkeypatch.setenv("QUANTABENCH_LIGPARGEN_CACHE", str(tmp_path / "cache"))
    mol = F.prepare_molecule(C6F14)
    tm = F.type_molecule(C6F14, "C6F14", F.LIGPARGEN_FF, mol=mol)
    assert tm.options["ligpargen"]["cache"] == "new" and tm.options["ligpargen"]["version"] == prog.version
    assert set(tm.lj_types) == {"lpg_CF", "lpg_F"} and abs(tm.net_charge) < 1e-12
    if prog.version == "3.0.1":                                  # the fixture's version: the same charges
        out = LPG.read_output(DATA / "c6f14")
        perm = LPG.map_atoms(mol, out)
        np.testing.assert_allclose(sorted(tm.charges), sorted(out.charges[p] for p in perm), atol=1e-5)
