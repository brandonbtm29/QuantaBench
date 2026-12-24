"""FF-1: OPLS-AA/PF (md.oplsaa_pf, the ``oplsaa-pf`` backend of md.forcefield). Typing of representative molecules,
total charges, the source of every parameter, the C6F14 model of the validated pilots unchanged, refusals, and a
LAMMPS smoke run (skipped without the ``lammps`` module). FF-1b: the F-C-C-F torsion option, the ring C-F types in
``oplsaa`` too, and the default force field's switch to ``oplsaa-pf``."""

import json
import math

import numpy as np
import pytest
from rdkit import Chem

from quantabench import cli
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import oplsaa as O
from quantabench.md import oplsaa_pf as PF

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"


def typed(smiles: str) -> F.TypedMolecule:
    return F.type_oplsaa_pf(Chem.AddHs(Chem.MolFromSmiles(smiles)), smiles, smiles)


def _same_model(a: F.TypedMolecule, b: F.TypedMolecule) -> None:
    assert a.atom_types == b.atom_types
    assert np.array_equal(a.charges, b.charges)
    assert list(a.lj_types) == list(b.lj_types)
    for k in a.lj_types:
        assert (a.lj_types[k].epsilon, a.lj_types[k].sigma, a.lj_types[k].mass) == \
               (b.lj_types[k].epsilon, b.lj_types[k].sigma, b.lj_types[k].mass), k
    for attr in ("bond_types", "angle_types", "dihedral_types", "improper_types"):
        da, db = getattr(a, attr), getattr(b, attr)
        assert list(da) == list(db), attr
        for k in da:
            assert (da[k].style, da[k].coeffs) == (db[k].style, db[k].coeffs), (attr, k)
    for attr in ("bonds", "angles", "dihedrals", "impropers", "styles", "mixing", "special_lj", "special_coul"):
        assert getattr(a, attr) == getattr(b, attr), attr


# ---------------------------------------------------------------------------------- the validated C6F14 model
@pytest.mark.parametrize("smiles", [C6F14, "CCCCCC", "Fc1ccccc1", "FC1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F",
                                    "FC(F)(F)C(F)(C(F)(F)F)C(F)(F)F", "Fc1c(F)c(F)c(F)c(F)c1F", "Fc1ccccc1F",
                                    "Fc1cc(F)c(F)c(F)c1F", "Fc1ccc(F)cc1"])
@pytest.mark.parametrize("fccf", ["gromacs", "wj2001"])
def test_same_model_as_oplsaa_where_oplsaa_types(smiles, fccf):
    """The pilots' C6F14, and every other molecule md.oplsaa types (since FF-1b the fluorinated benzenes too: both
    give a ring C-F GROMACS' 718/727/720 type), gets exactly the same types, charges, Lennard-Jones and bonded terms
    from both backends, and so the same ff.params numbers, with either F-C-C-F torsion."""
    mol = F.prepare_molecule(smiles)
    a = F.type_molecule(smiles, "m", "oplsaa", mol=mol, fccf_torsion=fccf)
    b = F.type_molecule(smiles, "m", "oplsaa-pf", mol=mol, fccf_torsion=fccf)
    _same_model(a, b)
    assert b.forcefield == "oplsaa-pf" and b.tier == "published"
    assert a.options == b.options and a.options["fccf_torsion"] == fccf


def test_c6f14_ff_params_numbers_unchanged(tmp_path):
    mol = F.prepare_molecule(C6F14)
    a = F.type_molecule(C6F14, "C6F14", "oplsaa", mol=mol)
    b = F.type_molecule(C6F14, "C6F14", "oplsaa-pf", mol=mol)
    L.write_ff_params(tmp_path / "a.params", a)
    L.write_ff_params(tmp_path / "b.params", b)
    body = [[ln for ln in (tmp_path / f).read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
            for f in ("a.params", "b.params")]
    assert body[0] == body[1]
    assert any("dihedral_coeff" in ln for ln in body[1])


def test_hexafluorobenzene_takes_its_own_types():
    """GROMACS' oplsaa.ff (and foyer, which cites Caleman et al. 2012) has hexafluorobenzene's own opls_720/721 (q
    0.13 instead of fluorobenzene's 0.22) and 1,2-difluorobenzene's opls_727/728. OPLS-AA/PF uses them, and since
    FF-1b md.oplsaa does too (it typed every aromatic C-F as fluorobenzene's opls_718/719 before; FF-1's bulk check:
    720/721 -1.9 % in density, 718/719 +7.6 %)."""
    for tm in (typed("Fc1c(F)c(F)c(F)c(F)c1F"), F.type_molecule("Fc1c(F)c(F)c(F)c(F)c1F", "C6F6", "oplsaa")):
        assert set(tm.atom_types) == {"opls_720", "opls_721"}
        assert set(np.round(tm.charges, 6)) == {0.13, -0.13}
        assert len(tm.impropers) == 6
        assert any("Caleman" in r for r in tm.references)
    assert set(typed("Fc1ccccc1F").atom_types) == {"opls_727", "opls_728", "opls_145", "opls_146"}
    assert "opls_718" in typed("Fc1ccc(F)cc1").atom_types          # para: no C(F) neighbour, fluorobenzene's type
    assert set(O.assign_types(Chem.AddHs(Chem.MolFromSmiles("Fc1cc(F)c(F)c(F)c1F")))) == {
        "opls_145", "opls_146", "opls_720", "opls_721", "opls_727", "opls_728"}


# ------------------------------------------------------------------------------------------------- typing
CASES = {
    # smiles: (expected types present, formal charge, tier)
    "CCCCF": ({"opls_957", "opls_956", "opls_958"}, 0, "published"),
    "CCCCC(C)F": ({"opls_959", "opls_956"}, 0, "published"),
    "CC(C)(C)F": ({"opls_960", "opls_956"}, 0, "published"),
    "Cc1ccc(F)cc1": ({"opls_148", "opls_718", "opls_719", "opls_145"}, 0, "published"),
    "FC(F)(F)c1ccccc1": ({"opls_724", "opls_725", "opls_726"}, 0, "published"),
    "Fc1ccc(Br)cc1": ({"opls_729", "opls_730", "opls_718"}, 0, "published"),
    "CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F": ({"opls_136", "opls_962", "opls_961"}, 0, "published"),
    "OCC(F)(F)F": ({"opls_160", "opls_161", "opls_162", "opls_163", "opls_164", "opls_165"}, 0, "published"),
    "OCC(F)(F)C(F)(F)C(F)(F)F": ({PF.SILVA_CF2, "opls_164", "opls_965", "opls_160"}, 0, "transferred"),
    "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F": ({"opls_157", "opls_154", "opls_155", "opls_962"}, 0, "composed"),
    "CCCO": ({"opls_157", "opls_154", "opls_155"}, 0, "published"),
    "[O-]S(=O)(=O)C(F)(F)F": ({"clp_CBT", "clp_F1", "clp_SBT", "clp_OTF"}, -1, "published"),
    "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F": ({"clp_C1F", "clp_F1", "clp_SBT", "opls_962", "opls_965"}, -1,
                                                   "published"),
    "[O-]C(=O)C(F)(F)F": ({"clp_CFA", "clp_FFA", "clp_CO2", "clp_O2F"}, -1, "published"),
    "[O-]C(=O)C(F)(F)C(F)(F)F": ({PF.PFCA_CF2, "clp_FFA", "clp_CO2", "clp_O2F", "opls_961"}, -1, "transferred"),
    "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F": ({PF.PFCA_CF2, "clp_CO2", "opls_962", "opls_961"}, -1,
                                                                   "transferred"),
    "[Na+]": ({"opls_407"}, 1, "published"),
    "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F": ({"pfpe_180", "pfpe_139", "pfpe_965", "opls_962",
                                                                    "opls_961"}, 0, "published"),
    "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F": ({"pfpe_180", "pfpe_181", "pfpe_139"}, 0, "published"),
    "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)OC(F)(F)CO": ({"pfpe_161", "pfpe_189", "opls_160", "opls_164"}, 0, "published"),
    "CCOCC": ({"opls_180", "opls_182", "opls_185", "opls_135"}, 0, "published"),
    "COCCOC": ({"opls_180", "opls_181", "opls_182", "opls_185"}, 0, "published"),
    # hydrofluoroethers: HFE-7000, one of HFE-7200's two isomers, HFE-7300, HFE-7500
    "COC(F)(F)C(F)(F)C(F)(F)F": ({PF.HFE_O, "opls_181", "opls_185", "pfpe_139", "pfpe_965"}, 0, "transferred"),
    "CCOC(F)(F)C(F)(C(F)(F)F)C(F)(F)F": ({PF.HFE_O, "opls_182", "opls_135", "pfpe_139", "opls_963"}, 0, "transferred"),
    "COC(F)(C(F)(F)C(F)(F)F)C(F)(C(F)(F)F)C(F)(F)F": ({PF.HFE_O, "opls_181", "pfpe_141"}, 0, "transferred"),
    "CCOC(F)(C(F)(F)C(F)(F)C(F)(F)F)C(F)(C(F)(F)F)C(F)(F)F": ({PF.HFE_O, "opls_182", "pfpe_141"}, 0, "transferred"),
}


@pytest.mark.parametrize("smiles", list(CASES))
def test_types_charges_and_tier(smiles):
    want, q, tier = CASES[smiles]
    tm = typed(smiles)
    assert want <= set(tm.atom_types), set(tm.atom_types)
    assert tm.net_charge == pytest.approx(q, abs=1e-9)        # no redistribution: the published charges add up
    assert tm.tier == tier, tm.notes
    tm.check()


def test_a_hydrofluoroether_is_two_published_halves():
    """Each side of the O carries half of its charge: OPLS-AA's CH3 or CH2 with its H, Black et al.'s CFn with its F."""
    for carbon, h in (("opls_181", 3), ("opls_182", 2)):
        assert PF.TYPES[carbon].charge + h * PF.TYPES["opls_185"].charge == pytest.approx(0.20)
    for carbon, f in (("pfpe_181", 3), ("pfpe_139", 2), ("pfpe_141", 1)):
        assert PF.TYPES[carbon].charge + f * PF.TYPES["pfpe_965"].charge == pytest.approx(0.20)
    own, a, b = (PF.TYPES[t] for t in (PF.HFE_O, "opls_180", "pfpe_180"))
    assert own.charge == a.charge == b.charge == -0.40
    assert own.sigma_A == pytest.approx((a.sigma_A + b.sigma_A) / 2) and own.epsilon_kj == pytest.approx((a.epsilon_kj + b.epsilon_kj) / 2, abs=1e-4)
    tm = typed("COC(F)(F)C(F)(F)C(F)(F)F")
    assert 109.5 < tm.angle_types["hfe CT-OS-CF"].coeffs[1] < math.degrees(PF.PFE_ANGLES[("CF", "OS", "CF")][0])
    assert any("no published OPLS-AA parameters of its own" in n for n in tm.notes)
    ends = {t for t in tm.dihedral_types if "OS" in t}
    assert ends == {"hfe HC-CT-OS-CF", "hfe CT-OS-CF2-CF", "hfe CT-OS-CF2-F", "pfe OS-CF-CF-CF", "pfe OS-CF-CF-F"}
    assert {t for t in typed("COC(F)(C(F)(F)F)C(F)(F)F").dihedral_types if t.startswith("hfe")} == {"hfe HC-CT-OS-CF", "hfe CT-OS-CF1-CF", "hfe CT-OS-CF1-F"}
    assert {t for t in typed("COC(F)(F)F").dihedral_types if t.startswith("hfe")} == {"hfe HC-CT-OS-CF", "hfe CT-OS-CF3-F"}
    assert "hfe CT-CT-OS-CF" in typed("CCOC(F)(F)C(F)(F)F").dihedral_types and "CT-CT-OS-CT" in typed("CCOCC").dihedral_types


def test_silva_charge_is_derived_by_the_published_rule():
    """Silva et al. 2016: TFE's parameters for -CF2CH2OH, the fluorinated carbon's charge set for neutrality."""
    tm = typed("OCC(F)(F)C(F)(F)C(F)(F)F")
    i = tm.atom_types.index(PF.SILVA_CF2)
    want = -(2 * -0.206 + 0.126 + 2 * 0.083 - 0.635 + 0.429)
    assert tm.charges[i] == pytest.approx(want, abs=1e-9) and want == pytest.approx(0.326)
    assert any("Silva" in n and "charge" in n for n in tm.notes)
    assert any(n.startswith("transfer:") and "CT_4" in n for n in tm.notes)      # the one labelled transfer
    src = [t.source for t in tm.dihedral_types.values() if "TRANSFER" in t.source]
    assert len(src) == 1 and "CT-CT-CT-OH" in src[0]


def test_semifluorinated_junction_uses_padua_torsions():
    tm = typed("CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F")
    padua = {k: t for k, t in tm.dihedral_types.items() if k.startswith("padua")}
    assert {"padua F-CF-CT-HC", "padua F-CF-CT-CT", "padua F-CF-CF-CT", "padua CF-CF-CT-CT"} <= set(padua) or \
        len(padua) >= 4
    assert all("Pádua 2002" in t.source and "il.ff line" in t.source for t in padua.values())
    assert "perfluoro CT-CT-CT-CT" in tm.dihedral_types              # the W&J torsion inside the perfluoro block
    assert "Pierce" in tm.recipe and "NOT applied" in tm.recipe


@pytest.mark.parametrize("smiles, why", [
    ("OCC(F)(F)C(F)F", "CHF2"),
    ("COC(F)C(F)(F)F", "partly fluorinated"),
    ("COCC(F)(F)F", "O outside"),
    ("COC(F)(F)CC", "O outside"),
    ("C1CCOC1", "O outside"),
    ("COc1ccccc1", "O outside"),
    ("CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F", "O outside"),
    ("FC(F)(Cl)C(F)(Cl)Cl", "not C, H, F, O, S or Br"),
    ("[O-]C(=O)C(F)(F)C(F)F", "CHF2"),
    ("[O-]C(=O)C(F)(F)CCC", "something other than CF3 or a perfluoroalkyl chain"),
    ("[O-]C(=O)C(F)(C(F)(F)F)C(F)(F)F", "something other than CF3 or a perfluoroalkyl chain"),
    ("CCC(C)(F)F", "no perfluorinated carbon neighbour"),
    ("Fc1c(F)c(F)c(C(F)(F)F)c(F)c1F", r"ring C\(F\) next to"),
    ("FC(F)(F)C(F)(F)N(C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)F", "not C, H, F, O, S or Br"),
    ("O=S(=O)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "S outside a sulfonate"),
    ("FC(F)=C(F)C(F)(F)F", "sp2/sp carbon"),
    ("Fc1cccc2ccccc12", "single benzene ring"),
    ("FC(F)(F)[C@]1(F)OC1(F)F", "ring ether O"),
    ("FC(F)(F)OC(F)(Cl)F", "not C, H, F, O, S or Br"),
])
def test_refuses_what_no_source_covers(smiles, why):
    with pytest.raises(F.ForceFieldError, match=why):
        typed(smiles)


PFBA = "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F"


def test_perfluoroalkanoate_head_is_a_labelled_transfer():
    """PFCA_RULE: CL&P's trifluoroacetate with one F replaced by the neutral chain; the torsions from this project's fit."""
    tm = typed(PFBA)
    i = tm.atom_types.index(PF.PFCA_CF2)
    tfa = PF.TYPES["clp_CFA"].charge + PF.TYPES["clp_FFA"].charge
    assert tm.charges[i] == pytest.approx(tfa) == pytest.approx(0.20)
    head = [k for k, t in enumerate(tm.atom_types) if t.startswith("clp_") or t == PF.PFCA_CF2]
    assert sum(tm.charges[k] for k in head) == pytest.approx(-1.0) and len(head) == 6      # the chain is neutral
    fitted = {k: t for k, t in tm.dihedral_types.items() if k.startswith("pfca")}
    assert set(fitted) == {"pfca " + "-".join(k) for k in PF.PFCA_DIHEDRALS}
    assert all("fitted by QuantaBench" in t.source and "TRANSFER" in t.source for t in fitted.values())
    angle = tm.angle_types["pfca CF-CF-CO"]
    assert angle.coeffs[1] == 112.7 and "TRANSFER" in angle.source
    assert "this module's transfer" in tm.recipe and any("no published OPLS-AA parameters" in n for n in tm.notes)
    # the chain itself is W&J's, as in every other perfluoroalkyl molecule
    assert "perfluoro CT-CT-CT-CT" in typed("[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F").dihedral_types


def test_liquid_slab_refuses_ions_but_typing_allows_them():
    with pytest.raises(F.ForceFieldError, match="net charge"):
        F.type_molecule("[O-]S(=O)(=O)C(F)(F)F", ff="oplsaa-pf")
    assert typed("[O-]S(=O)(=O)C(F)(F)F").net_charge == pytest.approx(-1.0)


# -------------------------------------------------------------------------------------------- provenance
ETHERS = "c4sm02275k"                                              # the parameter file with OPLS-AA's ethers
PROVENANCE = ["FC(F)(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)OC(F)(F)CO",
              "CCCCF", "Cc1ccc(F)cc1", "FC(F)(F)c1ccccc1", "Fc1ccc(Br)cc1", "Fc1c(F)c(F)c(F)c(F)c1F",
              "CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "OCC(F)(F)C(F)(F)C(F)(F)F", "OCCC(F)(F)C(F)(F)C(F)(F)F",
              "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "[O-]C(=O)C(F)(F)F", "CCCCOC", "CCOC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", C6F14]


@pytest.mark.parametrize("smiles", PROVENANCE)
def test_every_term_names_its_source_line(smiles):
    tm = typed(smiles)
    for t in tm.lj_types.values():
        assert ("line" in t.source or ETHERS in t.source) and "[" in t.source, t.source
    for table in (tm.bond_types, tm.angle_types, tm.dihedral_types, tm.improper_types):
        for k, t in table.items():
            assert any(x in t.source for x in ("ffbonded.itp line", "il.ff line", "PFE.xml line", ETHERS, "fitted to relaxed scans")), (k, t.source)
    assert tm.references and all(r for r in tm.references)
    assert tm.recipe and tm.tier in ("published", "composed", "transferred")


def test_every_table_entry_has_a_source():
    for t in PF.TYPES.values():
        assert ("line" in t.source or ETHERS in t.source) and t.reference in PF.REFERENCES, t.name
        assert t.charge is not None or t.name == PF.SILVA_CF2
    for table in (PF.GMX_BONDS, PF.GMX_ANGLES, PF.GMX_DIHEDRALS, PF.CLP_BONDS, PF.CLP_ANGLES, PF.CLP_DIHEDRALS,
                  PF.CLP_IMPROPERS, PF.PFE_BONDS, PF.PFE_ANGLES, PF.PFE_DIHEDRALS):
        for k, v in table.items():
            line = v[-2] if table in (PF.GMX_BONDS, PF.GMX_ANGLES, PF.GMX_DIHEDRALS) else v[-1]
            assert isinstance(line, int) and line > 0, k
    # the md.oplsaa entries are carried over with the same lines
    for name, t in O.ATOM_TYPES.items():
        assert PF.TYPES[name].source.endswith(f"line {t.line}") and PF.TYPES[name].charge == t.charge


def test_unit_conversions():
    """GROMACS ½kb(b - b0)² and CL&P's k/2 form both give LAMMPS K = k / 2 (kcal/mol, Å); OPLS V's /4.184."""
    t = PF.bond_parameters("clp_C1F", "clp_F1")
    assert t.coeffs == pytest.approx((3698.0 / 2 / 4.184, 1.323))
    t = PF.bond_parameters("opls_962", "opls_965")
    assert t.coeffs == pytest.approx(O.lammps_bond(("CT", "F")))
    t = PF.dihedral_parameters("opls_965", "opls_962", "opls_136", "opls_140")
    assert t.label == "padua F-CF-CT-HC" and t.coeffs == pytest.approx((0, 0, 1.2134 / 4.184, 0))
    # CL&P's perfluoroalkyl C-C-C-C is W&J's torsion: the same V's as GROMACS' #define
    v, _line = PF.CLP_DIHEDRALS[("CF", "CF", "CF", "CF")]
    assert np.allclose(np.array(v) / 4.184, O.rb_to_opls(O.PERFLUORO_CCCC_RB), atol=1e-5)


def _opls_energy(v, phi):
    return (0.5 * v[0] * (1 + math.cos(phi)) + 0.5 * v[1] * (1 - math.cos(2 * phi)) + 0.5 * v[2] * (1 + math.cos(3 * phi))
            + 0.5 * v[3] * (1 - math.cos(4 * phi)))


def _fourier_energy(c, phi):
    return sum(c[i] * (1 + math.cos(c[i + 1] * phi - math.radians(c[i + 2]))) for i in range(0, len(c), 3))


def test_perfluoroethers_switch_to_an_exact_fourier_series():
    """Black et al.'s CFn-O torsions have phase angles: the molecule is written with dihedral_style fourier, every
    OPLS torsion converted exactly (same energy at every angle), the PFE terms as PFE.xml gives them."""
    tm = typed("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F")
    assert tm.styles["dihedral"] == "fourier"
    assert all(t.style == "fourier" and len(t.coeffs) % 3 == 0 for t in tm.dihedral_types.values())
    v = O.rb_to_opls(O.PERFLUORO_CCCC_RB)
    c = tm.dihedral_types["perfluoro CT-CT-CT-CT"].coeffs
    for phi in np.linspace(-math.pi, math.pi, 37):
        assert _fourier_energy(c, phi) == pytest.approx(_opls_energy(v, phi), abs=1e-9)
    t = tm.dihedral_types["pfe F-CF-OS-CF"]
    terms, _line = PF.PFE_DIHEDRALS[("F", "CF", "OS", "CF")]
    want = sum(k * (1 + math.cos(n * 0.7 - ph)) for n, ph, k in terms if n > 0) / 4.184
    assert _fourier_energy(t.coeffs, 0.7) == pytest.approx(want, abs=1e-9)
    assert any("fourier" in n for n in tm.notes)
    back = F.TypedMolecule.from_dict(tm.to_dict())
    assert back.styles == tm.styles and back.tier == tm.tier and back.recipe == tm.recipe


def test_perfluoroether_ff_params_line():
    import tempfile
    from pathlib import Path

    tm = typed("FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F")
    with tempfile.TemporaryDirectory() as d:
        L.write_ff_params(Path(d) / "ff.params", tm)
        lines = [ln for ln in (Path(d) / "ff.params").read_text(encoding="utf-8").splitlines()
                 if ln.startswith("dihedral_coeff")]
    for ln in lines:
        f = ln.split("#")[0].split()
        m = int(f[2])
        assert len(f) == 3 + 3 * m and all(float(x) == int(float(x)) for x in f[4::3])     # m (K n d) x m


# ------------------------------------------------------------------------------- FF-1b: the F-C-C-F torsion
def test_fccf_torsion_option():
    """GROMACS' 1,2-difluoride term (V3 = 0, the pilots') stays the default; ``wj2001`` gives every F-CT-CT-F
    Watkins & Jorgensen's own term (V3 = 0.25 kcal/mol), the numbers CL&P's il.ff line 463 carries; nothing else
    changes, and the choice is recorded."""
    v, line = PF.CLP_DIHEDRALS[("F", "CF", "CF", "F")]
    assert line == 463 and np.allclose(np.array(v) / 4.184, O.WJ2001_FCCF_V, atol=1e-12)
    mol = F.prepare_molecule(C6F14)
    for ff in ("oplsaa", "oplsaa-pf"):
        g = F.type_molecule(C6F14, "m", ff, mol=mol)
        w = F.type_molecule(C6F14, "m", ff, mol=mol, fccf_torsion="wj2001")
        assert g.options == {"fccf_torsion": "gromacs", "fccf_dihedrals": 24}
        assert w.options == {"fccf_torsion": "wj2001", "fccf_dihedrals": 24}
        assert g.dihedral_types["F-CT-CT-F"].coeffs == pytest.approx([-2.5, 0, 0, 0])
        t = w.dihedral_types["F-CT-CT-F W&J 2001"]
        assert "F-CT-CT-F" not in w.dihedral_types and t.coeffs == pytest.approx([-2.5, 0, 0.25, 0])
        assert "Table 5" in t.source and "line 463" in t.source
        assert {k: x.coeffs for k, x in g.dihedral_types.items() if k != "F-CT-CT-F"} == \
            {k: x.coeffs for k, x in w.dihedral_types.items() if k != "F-CT-CT-F W&J 2001"}
        assert [d[:4] for d in g.dihedrals] == [d[:4] for d in w.dihedrals]
        assert "wj2001" in w.label and "wj2001" not in g.label
    # oplsaa-pf's other F-CT-CT-F (a semifluorinated chain, Silva's alcohol) take it too
    for smi in ("CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "OCC(F)(F)C(F)(F)C(F)(F)F"):
        w = F.type_oplsaa_pf(Chem.AddHs(Chem.MolFromSmiles(smi)), smi, smi, fccf="wj2001")
        assert "F-CT-CT-F W&J 2001" in w.dihedral_types and "F-CT-CT-F" not in w.dihedral_types
    with pytest.raises(F.ForceFieldError, match="F-C-C-F torsion"):
        F.type_molecule(C6F14, "m", "oplsaa", mol=mol, fccf_torsion="v3")
    with pytest.raises(F.ForceFieldError, match="OPLS-AA force fields"):
        F.type_molecule(C6F14, "m", "gaff2", mol=mol, fccf_torsion="wj2001")


SMALL = dict(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion="cutoff12", dump_every=0)


def _folder(path):
    meta = json.loads((path / "liquid_setup.json").read_text(encoding="utf-8"))
    comp = json.loads((path / "run.json").read_text(encoding="utf-8"))["parameterization"]["components"][0]
    return meta, comp, (path / "README.txt").read_text(encoding="utf-8"), (path / "ff.params").read_text(encoding="utf-8")


def test_fccf_option_is_written_down(tmp_path):
    tm = F.type_molecule(C6F14, "c6f14", fccf_torsion="wj2001")        # the default force field types C6F14
    assert tm.forcefield == "oplsaa" and tm.ff_choice["requested"] == "default" and not tm.ff_choice["automatic"]
    L.write_liquid_slab(tm, tmp_path, L.LiquidSlabConfig(**SMALL), density_estimate=1.6, force=True)
    meta, comp, readme, params = _folder(tmp_path)
    assert "# Option fccf_torsion = wj2001 (F-C-C-F torsion; 24 per molecule)." in params
    assert "-2.5 0 0.25 0  # F-CT-CT-F W&J 2001" in params
    assert meta["forcefield"]["options"]["fccf_torsion"] == "wj2001" == meta["molecule"]["options"]["fccf_torsion"]
    assert comp["options"]["fccf_torsion"] == "wj2001" and comp["forcefield_requested"] == "default"
    assert "F-C-C-F torsion: wj2001" in readme
    back, _cfg, _meta = L.load_folder(tmp_path)
    assert back.options == tm.options and back.ff_choice == tm.ff_choice


# ----------------------------------------------------------------- FF-1b: the default force field's switch
def test_default_switches_to_oplsaa_pf_with_a_note(tmp_path):
    """Without ``ff`` a molecule ``oplsaa`` refuses but ``oplsaa-pf`` types gets ``oplsaa-pf`` (the same model as
    asking for it), with a note, and the choice is in README.txt, liquid_setup.json, run.json and ff.params; an
    explicit ``oplsaa`` still refuses."""
    smi = "OCC(F)(F)C(F)(F)C(F)(F)F"                                       # 3:1 FTOH: oplsaa refuses the O
    mol = F.prepare_molecule(smi)
    with pytest.raises(F.ForceFieldError, match="not C, H or F"):
        F.type_molecule(smi, "ftoh", "oplsaa", mol=mol)
    tm = F.type_molecule(smi, "ftoh", mol=mol)
    c = tm.ff_choice
    assert tm.forcefield == "oplsaa-pf" and c["automatic"] and (c["requested"], c["default"], c["used"]) == (
        "default", "oplsaa", "oplsaa-pf")
    assert c["reason"].startswith("oplsaa refused it: ") and "not C, H or F" in c["reason"] and "Try" not in c["reason"]
    assert "--ff oplsaa keeps the strict behaviour" in c["strict"]
    assert tm.notes[0].startswith("force field: oplsaa-pf chosen automatically")
    explicit = F.type_molecule(smi, "ftoh", "oplsaa-pf", mol=mol)
    _same_model(tm, explicit)
    assert explicit.ff_choice == {"requested": "oplsaa-pf", "used": "oplsaa-pf", "automatic": False,
                                  "reason": "chosen explicitly"}
    L.write_liquid_slab(tm, tmp_path, L.LiquidSlabConfig(**SMALL), density_estimate=1.6, force=True)
    meta, comp, readme, params = _folder(tmp_path)
    assert "Force field: oplsaa-pf, chosen automatically. Requested: the default (oplsaa). Why: oplsaa refused it" \
        in readme and "--ff oplsaa keeps the strict behaviour" in readme
    f = meta["forcefield"]
    assert (f["key"], f["requested"], f["used"], f["automatic"]) == ("oplsaa-pf", "default", "oplsaa-pf", True)
    assert comp["forcefield"] == "oplsaa-pf" and comp["forcefield_requested"] == "default"
    assert comp["forcefield_automatic"] and comp["forcefield_reason"].startswith("oplsaa refused it")
    assert "# Force field used: oplsaa-pf (requested: default (oplsaa); chosen automatically: oplsaa refused" in params


def test_default_keeps_oplsaa_where_it_types_and_refuses_what_neither_types():
    tm = F.type_molecule("Fc1c(F)c(F)c(F)c(F)c1F", "C6F6")
    assert tm.forcefield == "oplsaa" and not tm.ff_choice["automatic"] and set(tm.atom_types) == {"opls_720",
                                                                                                   "opls_721"}
    with pytest.raises(F.ForceFieldError, match="the default force field refuses this molecule.*oplsaa-pf, tried next"):
        F.type_molecule("FC(F)(Cl)C(F)(Cl)Cl", "cfc")


def test_cli_default_ff_switch_is_printed_and_recorded(tmp_path, capsys):
    base = ["md", "liquid-slab", "--name", "toluene", "--lateral", "25.5", "--thickness", "18", "--packing", "lattice",
            "--dispersion", "cutoff12", "--engine", "lammps", "--gpu", "no"]
    base.append("--force")          # toy boxes: the cutoff reaches half the bulk box (SIM-3)
    assert cli.main([*base, "--smiles", "Cc1ccccc1", "-o", str(tmp_path / "auto")]) == 0
    io = capsys.readouterr()
    assert "NOTE: force field oplsaa-pf, not the default oplsaa: oplsaa refused it" in io.out
    assert "--ff oplsaa keeps the strict behaviour" in io.out and "NOTE: force field oplsaa-pf" in io.err
    _meta, comp, _readme, _params = _folder(tmp_path / "auto")
    assert comp["forcefield"] == "oplsaa-pf" and comp["forcefield_automatic"]
    assert cli.main([*base, "--smiles", "Cc1ccccc1", "-o", str(tmp_path / "strict"), "--ff", "oplsaa"]) == 2
    assert "Refused:" in capsys.readouterr().err and not (tmp_path / "strict").exists()
    assert cli.main([*base, "--smiles", C6F14, "-o", str(tmp_path / "wj"), "--fccf-torsion", "wj2001"]) == 0
    out = capsys.readouterr().out
    assert "NOTE:" not in out and "F-C-C-F torsion: wj2001" in out
    assert "F-CT-CT-F W&J 2001" in (tmp_path / "wj" / "ff.params").read_text(encoding="utf-8")


# -------------------------------------------------------------------------------------------- LAMMPS smoke
@pytest.mark.parametrize("smiles", ["OCC(F)(F)C(F)(F)C(F)(F)F", "Cc1ccc(F)cc1", "FC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F"])
def test_lammps_smoke_run(smiles, tmp_path):
    """A few hundred steps of the bulk and slab stages of an OPLS-AA/PF liquid: every coefficient is written in a
    form LAMMPS reads, and the energies stay finite (not a result: far too short)."""
    pytest.importorskip("lammps")
    from quantabench.md import surface_tension as S

    tm = F.type_molecule(smiles, "m", "oplsaa-pf")
    # aligned and no blow-up guard (SLAB-START-1): the 0.2 ps compression below heats 4-fluorotoluene's box to ~670 K,
    # which the guard rightly stops; with the LAMMPS Python module its "quit 3" would end this process
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion="ewald",
                             thermo_every=100, dump_every=0, orientation="aligned", guard=False)
    L.write_liquid_slab(tm, tmp_path, cfg, density_estimate=1.2, force=True)    # a toy box (SIM-3)
    L.run_liquid_slab(tmp_path, variables=dict(warmup_ps=0.1, compress_ps=0.2, bulk_ns=0.0003, settle_ns=0.0001,
                                               production_ns=0.0003, prof_every=10, prof_repeat=10, prof_freq=100))
    r = S.analyze(tmp_path, skip_ns=0.0)
    assert math.isfinite(r["sigma"]["mean_mN_m"])
