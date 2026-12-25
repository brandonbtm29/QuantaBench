"""Perfluoroether torsions of oplsaa-pf (FF-1g): the published set stays as the paper prints it and selectable by name, the
refit is a labelled variant, and its profiles stay on the stored quantum chemistry scans."""

import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import bulk as B
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import oplsaa_pf as PF
from quantabench.md import simulate as SIM

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "ether_torsions_qm.json"
PROPYL = "FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F"            # CF3CF2CF2OCF3
HFE7000 = "COC(F)(F)C(F)(F)C(F)(F)F"

#: Black et al. 2017, Supporting Information, Tables S3 and S4 (read from the PDF, 2026-12-25): V0..V4 in kcal/mol and
#: f1..f4 in degrees of E = V0/2 + V1/2 [1 + cos(phi - f1)] + V2/2 [1 - cos(2 phi - f2)] + V3/2 [1 + cos(3 phi - f3)]
#: + V4/2 [1 - cos(4 phi - f4)] (their Eq. S4). The rows the paper marks as fitted (footnote e).
SI_TABLE = {
    ("F", "CF", "OS", "CF"): ((-5.81272, 0.0, 0.0, 1.73768, 6.03512), (0, -180, 62, -97)),
    ("OS", "CF", "OS", "CF"): ((-16.50868, 7.73514, 3.26170, 3.57166, 7.46862), (15, -144, 66, -93)),
    ("CF", "CF", "OS", "CF"): ((0.0, 44.18576, 0.0, 8.48230, -9.74844), (-14, -180, -93, -265)),
    ("OS", "CF", "CF", "F"): ((0.0, 0.0, 0.0, 1.79164, 0.0), (0, -180, 0, -180)),
    ("OS", "CF", "CF", "OS"): ((4.96924, 0.0, -1.91956, -0.72470, 0.0), (0, -180, 0, -180)),
    ("OS", "CF", "CF", "CF"): ((3.81496, 0.0, -1.73164, 1.73184, 0.0), (0, -193, 33, -180)),
    ("CT", "CF", "OS", "CF"): ((4.44188, 15.61918, 0.0, 4.42638, -7.33734), (13, -180, 62, -276)),
    ("OS", "CF", "CT", "H"): ((0.0, 0.0, 1.20316, 1.71708, 0.0), (0, -166, 11, -180)),
    ("OS", "CF", "CT", "OH"): ((4.52328, 0.0, -1.92241, 0.0, 0.0), (0, -180, 0, -180)),
}


def _si_energy(v, f, phi):
    return (v[0] / 2 + v[1] / 2 * (1 + math.cos(phi - math.radians(f[0]))) + v[2] / 2 * (1 - math.cos(2 * phi - math.radians(f[1])))
            + v[3] / 2 * (1 + math.cos(3 * phi - math.radians(f[2]))) + v[4] / 2 * (1 - math.cos(4 * phi - math.radians(f[3]))))


def test_the_stored_published_torsions_are_the_papers_table():
    for key, (v, f) in SI_TABLE.items():
        terms, _line = PF.PFE_DIHEDRALS[key]
        for deg in range(-180, 180, 7):
            phi = math.radians(deg)
            ours = sum(k / PF.KJ_PER_KCAL * (1 + math.cos(n * phi - phase)) for n, phase, k in terms)
            assert ours == pytest.approx(_si_energy(v, f, phi), abs=2e-4), (key, deg)


def test_one_published_term_alone_is_the_whole_profile_of_its_figure():
    """What the refit rests on: the paper's Figure S2 (bottom) shows 5.4 kcal/mol for turning the CF3 of CF3CF2OCF3, and
    the three O-C-C-F terms alone give that, before the F-C-C-F terms and the 1-4 pairs are added."""
    v, f = SI_TABLE[("OS", "CF", "CF", "F")]
    three = [sum(_si_energy(v, f, math.radians(p + s)) for s in (0, 120, -120)) for p in range(0, 121, 5)]
    assert max(three) - min(three) == pytest.approx(5.37, abs=0.01)


def test_the_default_is_the_published_set_and_it_is_selectable_by_name():
    assert PF.PFE_TORSIONS_DEFAULT in PF.PFE_TORSION_SETS and set(PF.PFE_TORSION_SETS) == {"black2017", "refit2026"}
    named = F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="black2017")
    assert named.tier == "published" and named.styles["dihedral"] == "fourier"
    assert named.options["ether_torsions"] == "black2017" and named.options["ether_dihedrals"] == 9
    for key in PF.PFE_REFIT:
        label = "pfe " + "-".join(key)
        if label in named.dihedral_types:
            t = PF.pfe_torsion(*PF.PFE_DIHEDRALS[key][:1], label, PF.PFE_DIHEDRALS[key][1])
            want = t.coeffs if t.style == "fourier" else PF.opls_to_fourier(t.coeffs)       # the molecule is written as fourier
            assert named.dihedral_types[label].coeffs == pytest.approx(list(want))
            assert "PFE.xml" in named.dihedral_types[label].source
    assert any("black2017" in n and "--ether-torsions refit2026" in n for n in named.notes)
    if PF.PFE_TORSIONS_DEFAULT == "black2017":          # the default is one line in md/oplsaa_pf.py
        default = F.type_molecule(PROPYL, ff="oplsaa-pf")
        assert default.dihedral_types == named.dihedral_types and default.options == named.options


def test_the_refit_is_a_labelled_variant():
    tm = F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="refit2026")
    pub = F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="black2017")
    assert tm.tier == "transferred" and tm.options["ether_torsions"] == "refit2026" and "refit2026" in tm.label
    assert {k for k in tm.dihedral_types if k.startswith("pfe-refit")} == {
        "pfe-refit OS-CF-CF-CF", "pfe-refit OS-CF-CF-F", "pfe-refit CF-CF-OS-CF", "pfe-refit F-CF-OS-CF"}
    for label, t in tm.dihedral_types.items():
        if label.startswith("pfe-refit"):
            assert "fitted to" in t.source and "replaces PFE.xml line" in t.source and "TRANSFER" in t.source
        else:
            assert pub.dihedral_types[label].source.split(";")[0] == t.source.split(";")[0]      # the others are untouched
    assert tm.styles["dihedral"] == "opls"                # no phase angles left in this molecule
    # nothing but torsions changes
    assert tm.atom_types == pub.atom_types and np.allclose(tm.charges, pub.charges) and tm.bonds == pub.bonds and tm.angles == pub.angles
    assert tm.bond_types == pub.bond_types and tm.angle_types == pub.angle_types and tm.lj_types == pub.lj_types
    assert [d[:4] for d in tm.dihedrals] == [d[:4] for d in pub.dihedrals]
    assert any("refit2026" in n for n in tm.notes) and any(n.startswith("transfer:") for n in tm.notes)
    assert any("Black" in r for r in tm.references)
    glyme = F.type_molecule("FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F", ff="oplsaa-pf", ether_torsions="refit2026")
    assert "pfe-refit OS-CF-CF-OS" in glyme.dihedral_types


def test_a_published_term_beside_the_refit_is_said():
    mixed = F.type_molecule("FC(F)(F)OC(F)(F)OC(F)(F)F", ff="oplsaa-pf", ether_torsions="refit2026")          # O-CF2-O was not refitted
    assert "pfe OS-CF-OS-CF" in mixed.dihedral_types and any("not refitted" in n and "OS-CF-OS-CF" in n for n in mixed.notes)
    assert not any("not refitted" in n for n in F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="refit2026").notes)
    assert not any("not refitted" in n for n in F.type_molecule("FC(F)(F)OC(F)(F)OC(F)(F)F", ff="oplsaa-pf", ether_torsions="black2017").notes)


def test_the_refit_has_no_phase_angles_and_real_numbers():
    assert set(PF.PFE_REFIT) <= set(PF.PFE_DIHEDRALS)
    for key, v in PF.PFE_REFIT.items():
        assert len(v) == 4 and v[3] == 0.0 and any(v), key      # OPLS V1..V3: the same energy at +phi and -phi
        t = PF.dihedral_parameters("pfpe_180" if key[0] == "OS" else "pfpe_965" if key[0] == "F" else "pfpe_139", "pfpe_139",
                                   "pfpe_180" if key[2] == "OS" else "pfpe_139",
                                   {"OS": "pfpe_180", "F": "pfpe_965", "CF": "pfpe_139"}[key[3]], ether="refit2026")
        assert t.style == "opls" and t.label == "pfe-refit " + "-".join(key)
        assert t.coeffs == pytest.approx([x / PF.KJ_PER_KCAL for x in v])


def test_hydrofluoroethers_take_it_on_the_perfluoroalkyl_side_only():
    pub, new = (F.type_molecule(HFE7000, ether_torsions=e) for e in ("black2017", "refit2026"))
    assert new.options["ether_torsions"] == "refit2026" and new.options["ether_dihedrals"] == 3
    assert {k for k in new.dihedral_types if k.startswith("pfe-refit")} == {"pfe-refit OS-CF-CF-CF", "pfe-refit OS-CF-CF-F"}
    for label in pub.dihedral_types:
        if label.startswith("hfe"):
            assert new.dihedral_types[label].coeffs[:1] and label in new.dihedral_types
    assert sorted(k for k in pub.dihedral_types if k.startswith("hfe")) == sorted(k for k in new.dihedral_types if k.startswith("hfe"))


def test_refusals_and_molecules_without_such_torsions():
    with pytest.raises(F.ForceFieldError, match="choose black2017 or refit2026"):
        F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="mine")
    with pytest.raises(F.ForceFieldError, match="for oplsaa-pf"):
        F.type_molecule("CCCCCC", ff="oplsaa", ether_torsions="refit2026")
    with pytest.raises(ValueError):
        PF.check_pfe_torsions("x")
    for smiles in ("CCCCCC", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "CCOCC"):
        tm = F.type_molecule(smiles, ether_torsions="refit2026")
        assert "ether_torsions" not in tm.options and not any("perfluoroether torsions" in n for n in tm.notes)
        assert tm.dihedral_types == F.type_molecule(smiles).dihedral_types


def test_the_choice_reaches_the_files_and_the_panel(tmp_path):
    tm = F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="refit2026")
    assert any("Option ether_torsions = refit2026" in ln for ln in L._ff_choice_comments(tm))
    assert any(ln.startswith("Perfluoroether torsions: refit2026") for ln in F.choice_lines(tm))
    assert not any("ether" in ln.lower() for ln in F.choice_lines(F.type_molecule("CCCCCC")))
    B.write_bulk_liquid(tm, tmp_path / "b", B.BulkLiquidConfig(packing="lattice", engine="lammps", molecules=125, gas=False), density_estimate=1.6)
    params = (tmp_path / "b" / "ff.params").read_text()
    assert "ether_torsions = refit2026" in params and "pfe-refit OS-CF-CF-CF" in params
    assert "Perfluoroether torsions: refit2026" in (tmp_path / "b" / "README.txt").read_text()
    meta = json.loads((tmp_path / "b" / "liquid_setup.json").read_text())
    assert "refit2026" in json.dumps(meta)
    assert SIM.SlabChoices().ether_torsions == ""
    typed = SIM.type_choices(SIM.SlabChoices(smiles=PROPYL, ether_torsions="refit2026"))
    assert typed.tm.options["ether_torsions"] == "refit2026"
    assert SIM.type_choices(SIM.SlabChoices(smiles=PROPYL)).tm.options["ether_torsions"] == PF.PFE_TORSIONS_DEFAULT
    for kind in ("solvation", "water-slab", "water-surface", "water-liquid"):          # every kind of set-up takes it
        assert SIM.type_choices(SIM.SlabChoices(smiles=PROPYL, kind=kind, ether_torsions="refit2026")).tm.options["ether_torsions"] == "refit2026", kind
    # a force field that has no such torsions gets no such option
    assert SIM.SlabChoices(ff="gaff2", ether_torsions="refit2026").torsion_options()["ether_torsions"] is None


def test_the_cli_takes_the_option(tmp_path, capsys):
    out = tmp_path / "x"
    rc = cli.main(["md", "bulk-liquid", "--smiles", PROPYL, "-o", str(out), "--ff", "oplsaa-pf", "--ether-torsions", "refit2026", "--packing", "lattice",
                   "--molecules", "125", "--no-gas", "--engine", "lammps", "--force"])
    assert rc == 0, capsys.readouterr()
    assert "pfe-refit OS-CF-CF-F" in (out / "ff.params").read_text()
    with pytest.raises(SystemExit):
        cli.main(["md", "bulk-liquid", "--smiles", PROPYL, "-o", str(out), "--ether-torsions", "other"])


def test_every_command_with_the_other_torsion_option_has_this_one(capsys):
    for command in ("liquid-slab", "bulk-liquid", "transport", "solvation", "water-slab", "water-surface"):
        with pytest.raises(SystemExit):
            cli.main(["md", command, "--help"])
        text = capsys.readouterr().out
        assert "--fccf-torsion" in text and "--ether-torsions" in text, command


# ------------------------------------------------------------------------------------------- against the stored scans
def _script():
    spec = importlib.util.spec_from_file_location("ether_torsions", ROOT / "scripts" / "ether_torsions.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_the_reference_data_is_whole():
    data = json.loads(DATA.read_text())
    assert "wB97X-D3(BJ)/def2-TZVPP" in data["level"] and "GFN2-xTB" in data["level"]
    assert {"A", "B", "C", "E", "G"} <= set(data["scans"]) and data["scans"]["D"]["use"] == "test"
    check = data["geometry_check"]
    assert abs(check["GFN2-xTB"] - check["r2SCAN-D3(BJ)/def2-SVP"]) < 0.3
    for name, sc in data["scans"].items():
        tm = F.type_molecule(sc["smiles"], ff="oplsaa-pf")
        assert tm.elements == sc["elements"], name
        n = len(sc["phi"])
        assert n >= 3 and len(sc["energy_kcal"]) == n == len(sc["xyz"]) == len(sc["in_fit"]) and min(sc["energy_kcal"]) == 0.0
        assert all(0 <= p <= 180 for p in sc["phi"])                       # the half circle: the molecules are not handed
        assert any(sc["in_fit"]) == (sc["use"] == "fit")
        types = [PF.pfe_class(tm.atom_types[i]) for i in sc["torsion"]]
        assert "".join(t[0] for t in types) in (sc["what"].replace("-", ""), sc["what"].replace("-", "")[::-1]), (name, types)


#: kcal/mol: how far the refit may be off the scans it was fitted to (rms), a little above what it is (0.14, 0.08, 0.33, 0.05, 0.14)
REFIT_RMS = {"A": 0.17, "B": 0.11, "C": 0.38, "E": 0.08, "G": 0.17}
#: kcal/mol: the highest point of the published set's own profile, as found
PUBLISHED_HIGHEST = {"A": (10.3, 10.7), "B": (12.5, 13.0), "C": (52.0, 54.0), "E": (8.6, 9.0), "G": (4.3, 4.7)}


@pytest.mark.parametrize("name", list(REFIT_RMS))
def test_the_refit_stays_on_the_scans_and_the_published_set_is_as_stiff_as_found(name):
    pytest.importorskip("openmm")
    et = _script()
    sc = et.load()["scans"][name]
    qm = np.array(sc["energy_kcal"])
    new = et.profile(sc, "refit2026")
    rms, _worst = et.shape_error(qm, new["at_qm"])
    assert rms < REFIT_RMS[name], (name, rms)
    assert max(abs(a - b) for a, b in zip(new["energy"][1:], new["energy"][:0:-1])) < 0.05      # the same at +phi and -phi
    assert max(new["at_qm"]) == pytest.approx(qm.max(), abs=1.0)
    old = et.profile(sc, "black2017")
    lo, hi = PUBLISHED_HIGHEST[name]
    assert lo < max(old["energy"]) < hi, (name, max(old["energy"]))


def test_a_longer_ether_that_was_not_fitted():
    """CF3CF2CF2CF2OCF3 in the conformer of the QM scan. The force field's own lowest conformer has a gauche C-C-C-C (Watkins
    and Jorgensen's torsion, not refitted), where the barrier is higher: docs/FORCEFIELDS.md."""
    pytest.importorskip("openmm")
    et = _script()
    sc = et.load()["scans"]["D"]
    qm = np.array(sc["energy_kcal"])
    assert et.shape_error(qm, et.same_conformer(sc, "refit2026"))[0] < 0.45
    assert et.shape_error(qm, et.same_conformer(sc, "black2017"))[0] > 2.0


def test_the_stored_numbers_are_the_fits():
    pytest.importorskip("openmm")
    et = _script()
    for label, v in et.fit(et.load(), verbose=False).items():
        stored = PF.PFE_REFIT[tuple(label.removeprefix("pfe ").split("-"))]
        assert [x * PF.KJ_PER_KCAL for x in v] == pytest.approx(stored[:3], abs=0.05), label
