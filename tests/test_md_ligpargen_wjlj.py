"""``--ff ligpargen-cm1a-lbcc-wjlj``: LigParGen's types, charges and bonded terms with the Watkins & Jorgensen
2001 Lennard-Jones OPLS-AA/PF (FF-1) gives perfluoroalkyl carbons and their fluorines, for comparison. Which atoms count is checked
against FF-1's own typing; the LigParGen fixtures (tests/data/ligpargen/) let it run without LigParGen."""

import json
import re
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem

from quantabench.md import forcefield as F
from quantabench.md import ligpargen as LPG
from quantabench.md import oplsaa_pf as PF
from quantabench.md import simulate as SIM

DATA = Path(__file__).parent / "data" / "ligpargen"
SMILES = {
    "c6f14": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "c8f18": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "ftoh31": "OCC(F)(F)C(F)(F)C(F)(F)F",
    "pfdiglyme": "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F",
    "ofpol": "OCC(F)(F)C(F)(F)C(F)(F)C(F)F",           # 1H,1H,5H-octafluoropentan-1-ol: CHF2 end, CF2CH2OH end
    "mpfpe": "COC(F)(F)C(F)(F)C(F)(F)F",                # methyl perfluoropropyl ether: a hydrofluoroether
    "mtfa": "COC(=O)C(F)(F)F",                           # methyl trifluoroacetate: its CF3 is beside a C=O
}
#: the FF-1 types whose Lennard-Jones are W&J's numbers (opls_961-965; Black et al.'s perfluoroether types repeat them)
WJ_TYPES = {"opls_961", "opls_962", "opls_963", "opls_964", "opls_965", "pfpe_181", "pfpe_189", "pfpe_139",
            "pfpe_141", "pfpe_965"}


@pytest.fixture
def cache(monkeypatch, tmp_path):
    """An empty LigParGen cache in tmp_path, and no LigParGen on this computer."""
    root = tmp_path / "lpg-cache"
    monkeypatch.setenv("QUANTABENCH_LIGPARGEN_CACHE", str(root))
    monkeypatch.setattr(LPG, "find_program", lambda refresh=False: None)
    return root


def _seed(root: Path, key: str) -> Chem.Mol:
    """A fixture put into the cache as a LigParGen run would leave it."""
    mol = F.prepare_molecule(SMILES[key])
    out = LPG.read_output(DATA / key)
    ik, smi = LPG.molecule_key(mol)
    prov = {"program": "LigParGen", "version": "3.0.1", "boss": "5.1", "cgen": "CM1A-LBCC",
            "charges": LPG.CHARGE_MODELS["CM1A-LBCC"], "boss_charge_model": out.charge_scale, "net_charge": 0,
            "optimizations": out.optimizations, "generated": out.generated, "inchikey": ik, "smiles_sent": smi}
    LPG._store(root / ik, LPG.entry_name("3.0.1", "5.1", "CM1A-LBCC", 0), DATA / key, out, prov)
    return mol


# ------------------------------------------------------------------------------- which atoms count (no LigParGen)
@pytest.mark.parametrize("smiles", [
    *(SMILES[k] for k in ("c6f14", "c8f18", "ftoh31", "pfdiglyme")),
    "FC(F)(F)F",                                         # CF4: opls_964
    "OCC(F)(F)F",                                        # TFE: CF3 next to CH2OH is opls_161, not W&J
    "OCC1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F",        # a CF next to CH2OH: W&J's opls_963 in FF-1
    "CCCCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",   # semifluorinated: the CF2 at the junction is W&J
    "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",   # 6:2 FTOH
    "FC(F)(F)OC(F)(C(F)(F)F)C(F)(F)F",                  # a CF3 on a perfluoroether CF: W&J
    SMILES["mpfpe"],                                     # a hydrofluoroether: Black et al.'s CF2 beside its O
    "CCOC(F)(C(F)(F)C(F)(F)C(F)(F)F)C(F)(C(F)(F)F)C(F)(F)F",   # HFE-7500: a CF beside the O
    "COC(F)(F)F",
    "FC(F)(F)OC(F)(F)OC(F)(F)F",                         # a CF2 between two ether O: no perfluorinated carbon beside it
    "FC(F)(F)c1ccccc1",                                  # ring CF3: Caleman's opls_725
    "CC(C)(F)C",                                         # alkyl fluoride: opls_960
    "FC1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F",         # perfluorocyclohexane
    "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",        # PFBS: the CF2 on S is CL&P's, the rest W&J
    "[O-]C(=O)C(F)(F)F",                                 # trifluoroacetate: CL&P's
])
def test_atoms_are_ff1s_wj_atoms(smiles):
    """On molecules FF-1 types, the atoms that take W&J's LJ are exactly FF-1's W&J (and Black et al.) atoms, with
    FF-1's type for each."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ff1 = {i: t for i, t in enumerate(PF.assign(mol).types) if t in WJ_TYPES}
    assert LPG.wj_lj_atoms(mol) == ff1


@pytest.mark.parametrize("smiles, n", [
    ("OCC(F)(F)C(F)(F)C(F)(F)C(F)F", 6),                # CHF2 and the CF2 next to CH2OH keep LigParGen's LJ
    ("CC(=O)OC(F)(F)C(F)(F)C(F)(F)F", 7),               # the CF2 on an ester's O keeps LigParGen's LJ
    ("FC(F)(F)COC(F)(F)C(F)(F)F", 4),                   # an ether whose other side is CH2CF3
    ("CC(C)OC(F)(F)C(F)(F)F", 4),                       # ... isopropyl
    ("C=CCOC(F)(F)C(F)(F)F", 4),                        # ... allyl
    ("OCCOC(F)(F)C(F)(F)F", 4),                         # ... CH2CH2OH
    ("COC(F)(F)CC", 0),                                 # the fluorinated side goes on as a hydrocarbon
    ("COC(F)(F)C(F)(F)OC", 0),                          # ... or carries a second alkoxy group
    ("COC(F)(F)C(F)F", 0),                              # ... or a CHF2
    ("FC(F)C(F)(F)OC(F)(F)F", 7),                       # a CF2 between a CHF2 and a perfluoroether O
    ("FC(F)(F)OC(F)(OC(F)(F)F)C(F)(F)F", 12),           # a CF between two ether O keeps LigParGen's LJ
    ("FC1(F)OC(F)(F)C(F)(F)C1(F)F", 6),                 # a ring ether: the two CF2 away from its O
    ("CCCCCCCCCCCCCCCCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F", 7),  # the CF2 on C(=O) keeps LigParGen's LJ
    ("FC(F)(F)C(F)(F)C(F)(F)N(C(F)(F)C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)C(F)(F)F", 3 * 7),   # the CF2 on N keep theirs
    ("CC(F)(F)CC", 0),                                  # a gem-difluoride in a hydrocarbon
    ("OCC(F)(F)C(F)F", 0),                              # a CF2 whose only fluorinated neighbour is a CHF2
    ("FC(F)C(F)(F)C(F)(F)F", 7),                        # a CF2 between a CHF2 and a CF3
    ("FC(F)(Cl)C(F)(Cl)Cl", 0),                         # chlorofluorocarbons
])
def test_atoms_in_molecules_ff1_refuses(smiles, n):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    with pytest.raises(PF.PFTypingError):
        PF.assign(mol)
    picks = LPG.wj_lj_atoms(mol)
    assert len(picks) == n
    for i, t in picks.items():                          # every picked C is perfluorinated, every F sits on one
        a = mol.GetAtomWithIdx(i)
        host = a if a.GetSymbol() == "C" else a.GetNeighbors()[0]
        assert host.GetIdx() in picks and not any(x.GetSymbol() == "H" for x in host.GetNeighbors())
        assert t in WJ_TYPES


# ------------------------------------------------------------------------- the typed molecule (LigParGen fixtures)
def _per_atom_types_listed(tm):
    """Every type's source names as many of LigParGen's per-atom types as it has atoms, each in one place only."""
    seen = []
    for key, t in tm.lj_types.items():
        names, _, more = t.source.split("LigParGen's per-atom types ")[1].partition(" and ")
        assert len(names.split(", ")) + int((more or "0").split()[0]) == tm.atom_types.count(key), t.source
        seen += names.split(", ")
    assert len(seen) == len(set(seen))


@pytest.mark.parametrize("key, n_c", [("c6f14", 6), ("c8f18", 8)])
def test_perfluoroalkanes_take_ff1s_lj(cache, key, n_c):
    mol = _seed(cache, key)
    ff2 = F.type_molecule(SMILES[key], key, F.LIGPARGEN_FF, mol=mol)
    wj = F.type_molecule(SMILES[key], key, F.LIGPARGEN_WJ_FF, mol=mol)
    ff1 = F.type_molecule(SMILES[key], key, "oplsaa-pf", mol=mol)
    assert wj.forcefield == F.LIGPARGEN_WJ_FF and "Watkins & Jorgensen 2001's Lennard-Jones" in wj.label
    assert wj.options["wj_lj"] == wj.n_atoms == 3 * n_c + 2
    assert set(wj.lj_types) == {"wj_opls_961", "wj_opls_962", "wj_opls_965"}       # no LigParGen type left unused
    for i in range(wj.n_atoms):                         # every atom: FF-1's LJ, LigParGen's mass
        a, b, c = wj.lj_types[wj.atom_types[i]], ff1.lj_types[ff1.atom_types[i]], ff2.lj_types[ff2.atom_types[i]]
        assert (a.epsilon, a.sigma) == pytest.approx((b.epsilon, b.sigma), abs=1e-12) and a.mass == c.mass
    f = wj.lj_types["wj_opls_965"]
    assert (f.epsilon, f.sigma) == pytest.approx((0.053, 2.95), abs=1e-9) and ff2.lj_types["lpg_F"].sigma == 2.9
    assert "Watkins" in f.source and "was lpg_F" in f.source
    _per_atom_types_listed(wj)
    assert np.array_equal(wj.charges, ff2.charges)       # LigParGen's charges and bonded terms stay
    assert (wj.bonds, wj.angles, wj.dihedrals) == (ff2.bonds, ff2.angles, ff2.dihedrals)
    assert (wj.bond_types, wj.angle_types, wj.dihedral_types) == (ff2.bond_types, ff2.angle_types, ff2.dihedral_types)
    assert any(r.startswith("Watkins, Jorgensen") for r in wj.references)
    assert any(n.startswith(f"Lennard-Jones: {wj.n_atoms} perfluoroalkyl C and F atoms") for n in wj.notes)
    assert "Watkins & Jorgensen 2001's Lennard-Jones on" in F.choice_lines(wj)[1]
    wj.check()


def test_ftoh_and_mixed_molecules(cache):
    mol = _seed(cache, "ftoh31")                         # FF-1 types it: the same atoms, the same LJ
    wj = F.type_molecule(SMILES["ftoh31"], "ftoh", F.LIGPARGEN_WJ_FF, mol=mol)
    ff1 = F.type_molecule(SMILES["ftoh31"], "ftoh", "oplsaa-pf", mol=mol)
    picked = [i for i, t in enumerate(wj.atom_types) if t.startswith("wj_")]
    assert picked == [i for i, t in enumerate(ff1.atom_types) if t in WJ_TYPES] and len(picked) == 7
    for i in picked:
        a, b = wj.lj_types[wj.atom_types[i]], ff1.lj_types[ff1.atom_types[i]]
        assert (a.epsilon, a.sigma) == pytest.approx((b.epsilon, b.sigma), abs=1e-12)
    assert {"lpg_CF", "lpg_F"} <= set(wj.lj_types)       # the CF2 next to CH2OH and its F keep LigParGen's
    _per_atom_types_listed(wj)
    mol = _seed(cache, "ofpol")                          # FF-1 refuses it (CHF2)
    wj = F.type_molecule(SMILES["ofpol"], "ofpol", F.LIGPARGEN_WJ_FF, mol=mol)
    chf2 = next(a for a in mol.GetAtoms() if a.GetSymbol() == "C" and
                {x.GetSymbol() for x in a.GetNeighbors()} == {"C", "F", "H"})
    assert wj.atom_types[chf2.GetIdx()] == "lpg_CF"
    assert all(wj.atom_types[x.GetIdx()] == "lpg_F" for x in chf2.GetNeighbors() if x.GetSymbol() == "F")
    assert wj.options["wj_lj"] == 6 and sum(t == "wj_opls_965" for t in wj.atom_types) == 4
    mol = _seed(cache, "mpfpe")
    wj = F.type_molecule(SMILES["mpfpe"], "mpfpe", F.LIGPARGEN_WJ_FF, mol=mol)
    ff1 = F.type_molecule(SMILES["mpfpe"], "mpfpe", "oplsaa-pf", mol=mol)      # its O keeps LigParGen's LJ
    assert wj.options["wj_lj"] == 10 and set(wj.lj_types) >= {"lpg_OS", "wj_pfpe_139", "wj_pfpe_965"}
    for i in (i for i, t in enumerate(wj.atom_types) if t.startswith("wj_")):
        a, b = wj.lj_types[wj.atom_types[i]], ff1.lj_types[ff1.atom_types[i]]
        assert (a.epsilon, a.sigma) == pytest.approx((b.epsilon, b.sigma), abs=1e-12)


def test_perfluoroether_takes_black_et_al_types(cache):
    mol = _seed(cache, "pfdiglyme")
    wj = F.type_molecule(SMILES["pfdiglyme"], "pfdiglyme", F.LIGPARGEN_WJ_FF, mol=mol)
    ff1 = F.type_molecule(SMILES["pfdiglyme"], "pfdiglyme", "oplsaa-pf", mol=mol)
    assert wj.options["wj_lj"] == 20 and set(wj.lj_types) == {"wj_pfpe_181", "wj_pfpe_139", "wj_pfpe_965", "lpg_OS"}
    for i in range(wj.n_atoms):
        if wj.elements[i] != "O":
            a, b = wj.lj_types[wj.atom_types[i]], ff1.lj_types[ff1.atom_types[i]]
            assert (a.epsilon, a.sigma) == pytest.approx((b.epsilon, b.sigma), abs=1e-12)
    assert any("Black" in r for r in wj.references)


def test_options_cli_and_gui_lists(cache, tmp_path, capsys):
    from quantabench import cli

    assert F.LIGPARGEN_WJ_FF == LPG.WJ_FF_KEY and F.BACKENDS[F.LIGPARGEN_WJ_FF].external
    assert {F.LIGPARGEN_FF, F.LIGPARGEN_WJ_FF} <= set(SIM.FF_LABELS) and set(SIM.FF_LABELS) - {""} <= set(F.BACKENDS)
    with pytest.raises(F.ForceFieldError, match="OPLS-AA force fields"):
        F.type_molecule(SMILES["c6f14"], "m", F.LIGPARGEN_WJ_FF, fccf_torsion="wj2001")
    with pytest.raises(LPG.LigParGenError, match="boss or wj2001"):
        LPG.typed_molecule(F.prepare_molecule(SMILES["c6f14"]), lj="w&j")
    _seed(cache, "c6f14")
    assert cli.main(["md", "liquid-slab", "--smiles", SMILES["c6f14"], "--name", "c6f14", "--lateral", "25.5",
                     "--thickness", "18", "--packing", "lattice", "--dispersion", "cutoff12", "--engine", "lammps",
                     "--gpu", "no", "--force", "--ff", F.LIGPARGEN_WJ_FF, "--ligpargen-charges", "symmetric",
                     "-o", str(tmp_path / "run")]) == 0
    assert "Watkins & Jorgensen 2001's Lennard-Jones on 20 perfluoroalkyl C and F" in capsys.readouterr().out
    meta = json.loads((tmp_path / "run" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["forcefield"]["key"] == F.LIGPARGEN_WJ_FF and meta["forcefield"]["options"]["wj_lj"] == 20
    assert meta["forcefield"]["options"]["ligpargen"]["charges_averaged"] is True
    params = (tmp_path / "run" / "ff.params").read_text(encoding="utf-8")
    assert "wj_opls_965" in params and "lpg_F" not in params


def test_said_to_be_a_mix_for_comparison(cache, tmp_path):
    """It is not LigParGen's output as it stands, and the run folder, the check before a run and the methods paragraph say so."""
    from quantabench.md import liquid as L
    from quantabench.md import write_up as W

    mol = _seed(cache, "c6f14")
    tm = F.type_molecule(SMILES["c6f14"], "c6f14", F.LIGPARGEN_WJ_FF, mol=mol)
    assert tm.label.endswith(": LigParGen's values changed by QuantaBench, for comparison")
    assert F.choice_lines(tm)[-1] == LPG.comparison_note(tm) != LPG.COMPARISON
    note = LPG.comparison_note(tm)
    assert "(Watkins & Jorgensen's Lennard-Jones on the perfluoroalkyl C and F)" in note and "no longer LigParGen's output" in note
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion="cutoff12", dump_every=0)
    s = L.write_liquid_slab(tm, tmp_path / "run", cfg, density_estimate=1.67, force=True)
    for name in ("README.txt", "ff.params"):
        text = " ".join((tmp_path / "run" / name).read_text(encoding="utf-8").replace("#", " ").split())
        assert note in text and "generated with LigParGen 3.0.1 - Jorgensen Lab" in text, name
        assert LPG.COMPARISON not in text
    assert any(note in f.message for f in s.findings if f.id == "comparison-set" and f.severity == "warning")
    assert "20 LAMMPS atom types" not in " ".join(tm.notes) and f"leaves {len(tm.lj_types)} LAMMPS atom types" in " ".join(tm.notes)
    assert "(except the Lennard-Jones named below)" in tm.notes[0]
    (line,) = [i.text for i in W.checklist([W.read(tmp_path / "run")]) if i.topic == "Force field"]
    assert "with changes made in QuantaBench (Watkins & Jorgensen's Lennard-Jones" in line
    assert "cite LigParGen's four papers and Watkins and Jorgensen 2001, and" in line
    said = W._fallback_sentence([W.read(tmp_path / "run")])
    assert "were replaced by Watkins and Jorgensen's" in said and "made with QuantaBench" in said and "not LigParGen's output as it stands" in said


def test_the_three_models_are_three_groups(cache, tmp_path):
    """``md compare`` pools what it takes for repeats: LigParGen's values, the averaged charges and the mix are three models, and
    the methods paragraph has a sentence for each, whatever run comes first."""
    from quantabench.md import liquid as L
    from quantabench.md import repeats as R
    from quantabench.md import write_up as W

    mol = _seed(cache, "c6f14")
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion="cutoff12", dump_every=0)
    kinds = {"plain": (F.LIGPARGEN_FF, "raw"), "averaged": (F.LIGPARGEN_FF, "symmetric"), "mix": (F.LIGPARGEN_WJ_FF, "raw"),
             "both": (F.LIGPARGEN_WJ_FF, "symmetric")}
    for name, (ff, q) in kinds.items():
        tm = F.type_molecule(SMILES["c6f14"], "c6f14", ff, mol=mol, ligpargen_charges=q)
        L.write_liquid_slab(tm, tmp_path / name, cfg, density_estimate=1.67, force=True)
    runs = [R.read(tmp_path / name, structure=False) for name in kinds]
    assert len({r.group for r in runs}) == 4 and all(r.forcefield.startswith("OPLS-AA from LigParGen 3.0.1") for r in runs)
    assert runs[3].forcefield.endswith(" with W&J's Lennard-Jones and averaged charges")
    for order in (list(kinds), list(kinds)[::-1]):
        said = W._fallback_sentence([W.read(tmp_path / name) for name in order])
        assert said.count("In the runs of c6f14 with") == 4 and said.count("were replaced by Watkins and Jorgensen's") == 2
    latex = W.write_up([tmp_path / name for name in kinds], cite="latex").text()
    assert "W\\&J's Lennard-Jones" in latex and not re.search(r"(?<!\\)&", latex)         # a bare & stops LaTeX


def test_nothing_to_change_is_ligpargens_model(cache):
    """No perfluoroalkyl C or F that counts: LigParGen's values as they are, and nothing says otherwise."""
    from quantabench.md import repeats as R

    mol = _seed(cache, "mtfa")
    plain = F.type_molecule(SMILES["mtfa"], "mtfa", F.LIGPARGEN_FF, mol=mol)
    tm = F.type_molecule(SMILES["mtfa"], "mtfa", F.LIGPARGEN_WJ_FF, mol=mol)
    assert tm.options["wj_lj"] == 0 and tm.lj_types == plain.lj_types and tm.atom_types == plain.atom_types
    assert tm.label == plain.label and tm.references == plain.references
    assert F.short_label({"label": tm.label, "options": tm.options}) == F.short_label({"label": plain.label, "options": plain.options})
    assert LPG.comparison_lines(tm) == LPG.comparison_lines(plain) and any("the same model as --ff" in n for n in tm.notes)
    assert R._ff_options({"forcefield": {"options": tm.options}}) == R._ff_options({"forcefield": {"options": plain.options}})
