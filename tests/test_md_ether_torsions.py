"""Perfluoroether torsions of oplsaa-pf (FF-1g): the published set stays as the paper prints it and selectable by name, the
refit is a labelled variant and the default for a perfluoroether only, a run keeps the set it was built with, and the refit's
profiles stay on the stored quantum chemistry scans."""

import importlib.util
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from quantabench import cli
from quantabench.dist import campaign as C
from quantabench.md import bulk as B
from quantabench.md import ff_any as A
from quantabench.md import ff_surrogate as FS
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import oplsaa_pf as PF
from quantabench.md import own_runs as OR
from quantabench.md import repeats as RP
from quantabench.md import reweight as RW
from quantabench.md import simulate as SIM
from quantabench.md import solvation_analysis as SA
from quantabench.md import write_up as WU

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "src" / "quantabench" / "md" / "data" / "ether_torsions_qm.json"
PROPYL = "FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F"            # CF3CF2CF2OCF3
HFE7000 = "COC(F)(F)C(F)(F)C(F)(F)F"

#: carbon, fluorine and open-chain ether O and nothing else: the refit is the default
PERFLUOROETHERS = {
    "propyl": PROPYL,
    "diethyl": "FC(F)(F)C(F)(F)OC(F)(F)C(F)(F)F",
    "dibutyl": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "glyme": "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F",
    "O-CF2-O": "FC(F)(F)OC(F)(F)OC(F)(F)F",
    "branched": "FC(F)(F)C(F)(F)C(F)(F)OC(F)(C(F)(F)F)C(F)(F)OC(F)(F)C(F)(F)F",
    "a carbon with four carbons": "FC(F)(F)OC(F)(F)C(F)(F)C(C(F)(F)F)(C(F)(F)F)C(F)(F)F",          # OPLS-AA's own alkane C, without H
}
#: the same torsions in a molecule with anything else: one C-H bond is enough for the published set
NOT_PERFLUOROETHERS = {
    "HFE-7000": HFE7000,
    "HFE-7100": "COC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "HFE-7200": "CCOC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "HFE-7500": "CCOC(F)(C(F)(F)C(F)(F)C(F)(F)F)C(F)(C(F)(F)F)C(F)(F)F",
    "one -CF2CH2OH end": "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F",
    "two -CF2CH2OH ends": "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)CO",
    "sulfonate": "FC(F)(F)C(F)(F)OC(F)(F)C(F)(F)C(F)(F)C(F)(F)S(=O)(=O)[O-]",
}
#: what only oplsaa-any types, with the published torsions by analogy
ANY_ONLY = {
    "CHF2 end": "FC(F)C(F)(F)C(F)(F)C(F)(F)OC(F)(F)C(F)(F)F",
    "deuterium": "[2H]C(F)(F)C(F)(F)OC(F)(F)C(F)(F)F",
    "O-CH3 on a perfluoroether": "COC(F)(F)C(F)(F)OC(F)(F)F",
    "acid": "FC(F)(F)C(F)(F)C(F)(F)OC(F)(C(F)(F)F)C(=O)O",
    "chlorine": "ClC(F)(F)C(F)(F)OC(F)(F)C(F)(F)F",
    "ring": "FC(F)(F)C(F)(F)C1(F)OC(F)(F)C(F)(F)C1(F)F",
    "two O on a CF": "FC(F)(F)C(F)(OC(F)(F)F)OC(F)(F)F",
}


def _sets(tm):
    """Which sets the molecule's refittable torsions are from, by their labels."""
    return {k.split(" ")[0] for k in tm.dihedral_types if k.removesuffix(" ~").split(" ")[-1] in F.PFE_REFIT_LABELS and k.startswith("pfe")}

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


def test_the_published_set_is_selectable_by_name():
    assert {PF.PFE_TORSIONS_DEFAULT, PF.PFE_TORSIONS_PUBLISHED} == set(PF.PFE_TORSION_SETS) == {"black2017", "refit2026"}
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
    assert any("black2017 (given by name)" in n and "--ether-torsions refit2026" in n for n in named.notes)


# -------------------------------------------------------------------------------------------------- the default
@pytest.mark.parametrize("name", list(PERFLUOROETHERS))
def test_a_perfluoroether_gets_the_refit(name):
    smiles = PERFLUOROETHERS[name]
    refit = F.type_molecule(smiles, ff="oplsaa-pf", ether_torsions="refit2026")
    for ff in (None, "oplsaa-pf", "oplsaa-any"):
        tm = F.type_molecule(smiles, ff=ff)
        assert _sets(tm) == {"pfe-refit"} and tm.options["ether_torsions"] == "refit2026", ff
        assert tm.dihedrals == refit.dihedrals and {k: t.coeffs for k, t in tm.dihedral_types.items()} == {
            k: t.coeffs for k, t in refit.dihedral_types.items()}, ff
        assert any("refit2026 (the default for a perfluoroether)" in n and "--ether-torsions black2017" in n for n in tm.notes), ff
        old = F.type_molecule(smiles, ff=ff, ether_torsions="black2017")                       # the published set is one option away
        assert _sets(old) == {"pfe"} and old.options["ether_torsions"] == "black2017", ff


@pytest.mark.parametrize("name", list(NOT_PERFLUOROETHERS))
def test_any_other_molecule_keeps_the_published_set(name):
    smiles = NOT_PERFLUOROETHERS[name]
    ions = name == "sulfonate"
    want = F.type_molecule(smiles, ff="oplsaa-pf", ions=ions, ether_torsions="black2017")
    for ff in (None, "oplsaa-pf", "oplsaa-any"):
        tm = F.type_molecule(smiles, ff=ff, ions=ions)
        assert _sets(tm) == {"pfe"} and tm.options["ether_torsions"] == "black2017", ff
        assert tm.dihedral_types == want.dihedral_types and tm.dihedrals == want.dihedrals, ff
        assert any("black2017 (the default for this molecule" in n for n in tm.notes), ff
        by_name = F.type_molecule(smiles, ff=ff, ions=ions, ether_torsions="refit2026")          # still a choice, and said to be one
        assert _sets(by_name) == {"pfe-refit"} and any("refit2026 (given by name)" in n for n in by_name.notes), ff


@pytest.mark.parametrize("name", list(ANY_ONLY))
def test_what_only_oplsaa_any_types_keeps_the_published_set(name):
    """A C-H (or C-D) bond, another element, an O in a ring, or a group without published types: the refit's scans say nothing about them."""
    with pytest.raises(F.ForceFieldError):
        F.type_molecule(ANY_ONLY[name], ff="oplsaa-pf")
    tm = F.type_molecule(ANY_ONLY[name], ff="oplsaa-any", charges="mmff")
    assert _sets(tm) == {"pfe"} and tm.options["ether_torsions"] == "black2017" and tm.options["ether_dihedrals"] > 0
    assert any("the default only where OPLS-AA/PF types a molecule of carbon, fluorine and ether O alone" in n for n in tm.notes)
    got = F.type_molecule(ANY_ONLY[name], ff="oplsaa-any", charges="mmff", ether_torsions="refit2026")
    assert _sets(got) == {"pfe-refit"} and got.options["ether_dihedrals"] == tm.options["ether_dihedrals"]


def test_computed_charges_do_not_change_the_set():
    for smiles, want in ((PROPYL, "refit2026"), (PERFLUOROETHERS["glyme"], "refit2026"), (NOT_PERFLUOROETHERS["one -CF2CH2OH end"], "black2017")):
        for charges in ("auto", "mmff"):
            assert F.type_molecule(smiles, ff="oplsaa-any", charges=charges).options["ether_torsions"] == want, (smiles, charges)
    with pytest.raises(F.ForceFieldError, match="choose black2017 or refit2026"):
        A.type_any(F.prepare_molecule(PROPYL), ether="mine")


def test_no_type_of_a_perfluoroether_carries_hydrogen():
    """The rule is by the atoms' types: no type but those of the two families and the bare alkane carbon leaves it a perfluoroether."""
    mine = [k for k, t in PF.TYPES.items() if t.family in PF.PFE_FAMILIES]
    assert {PF.TYPES[k].element for k in mine} == {"C", "F", "O"} and PF.TYPES[PF.BARE_CARBON].element == "C"
    ether = [k for k in mine if PF.TYPES[k].family == "pfpe"]
    assert PF.default_pfe_torsions(ether) == PF.default_pfe_torsions(mine) == PF.default_pfe_torsions([*mine, PF.BARE_CARBON]) == "refit2026"
    for other in [k for k in PF.TYPES if k not in (*mine, PF.BARE_CARBON)] + ["c3", ""]:
        assert PF.default_pfe_torsions([*mine, other]) == "black2017", other
    for no_ether in ([], ["opls_962", "opls_965"], ["opls_135", "opls_140"], [PF.BARE_CARBON]):
        assert PF.default_pfe_torsions(no_ether) == "black2017"
    # a torsion on its own does not say what molecule it is in
    assert PF.dihedral_parameters("pfpe_180", "pfpe_139", "pfpe_139", "pfpe_965").label == "pfe OS-CF-CF-F"


# ------------------------------------------------------------------------------ what exists keeps the set it has
def _stored(smiles=PROPYL, ether="black2017", options=True):
    d = json.loads(json.dumps(F.type_molecule(smiles, "liq", "oplsaa-pf", ether_torsions=ether).to_dict()))
    if not options:                                   # typed before the refit existed
        for key in ("ether_torsions", "ether_dihedrals"):
            d["options"].pop(key, None)
    return d


def test_the_set_a_stored_molecule_has():
    assert F.recorded_ether_torsions(_stored()) == F.recorded_ether_torsions(_stored(options=False)) == "black2017"
    assert F.recorded_ether_torsions(_stored(ether="refit2026")) == "refit2026"
    assert F.recorded_ether_torsions(_stored(HFE7000, options=False)) == "black2017"
    old_any = json.loads(json.dumps(F.type_molecule(ANY_ONLY["ring"], ff="oplsaa-any", charges="mmff").to_dict()))
    old_any["options"].pop("ether_torsions")
    assert F.recorded_ether_torsions(old_any) == "black2017"
    for smiles in ("CCCCCC", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "CCOCC"):
        assert F.recorded_ether_torsions(F.type_molecule(smiles).to_dict()) == ""
    assert F.recorded_ether_torsions({}) == ""
    assert F.recorded_ether_torsions(F.type_molecule(PROPYL)) == "refit2026"                   # a typed molecule as well as a stored one


@pytest.mark.parametrize("options", [True, False])
def test_a_folder_that_exists_keeps_its_torsions(tmp_path, options):
    """A run built with the published set reads its own files: loading it, or changing its engine, types nothing again."""
    tm = F.type_molecule(PROPYL, "liq", "oplsaa-pf", ether_torsions="black2017")
    L.write_liquid_slab(tm, tmp_path, L.LiquidSlabConfig(engine="openmm", packing="lattice", lateral=25.5, slab_thickness=25.5,
                                                         dispersion="cutoff12", dump_every=0), density_estimate=1.6)
    path = tmp_path / "liquid_setup.json"
    if not options:
        meta = json.loads(path.read_text(encoding="utf-8"))
        meta["molecule"]["options"] = {k: v for k, v in meta["molecule"]["options"].items() if not k.startswith("ether")}
        path.write_text(json.dumps(meta), encoding="utf-8")
    before = (tmp_path / "ff.params").read_text(encoding="utf-8")
    assert "pfe OS-CF-CF-CF" in before and "pfe-refit" not in before
    for step in (lambda: None, lambda: L.set_engine(tmp_path, "lammps"), lambda: L.set_engine(tmp_path, "openmm")):
        step()
        loaded, _cfg, meta = L.load_folder(tmp_path)
        assert _sets(loaded) == {"pfe"} and loaded.dihedral_types == tm.dihedral_types
        assert F.recorded_ether_torsions(meta["molecule"]) == "black2017"
        after = (tmp_path / "ff.params").read_text(encoding="utf-8")
        assert "pfe OS-CF-CF-CF" in after and "pfe-refit" not in after


@pytest.mark.parametrize("ff", ["oplsaa-pf", "oplsaa-any"])
def test_the_fit_to_measurements_retypes_with_the_runs_own_set(ff):
    def again(ether, options=True):
        """The molecule of a run with a changed Lennard-Jones type, typed again without the change."""
        tm = F.type_molecule(PROPYL, "liq", ff, ether_torsions=ether, overrides={"lj": {"pfpe_180": {"epsilon": 0.2}}})
        assert tm.overrides
        if not options:
            tm.options = {k: v for k, v in tm.options.items() if not k.startswith("ether")}
        return FS.plain([_run("r", tm)])

    for ether in ("black2017", "refit2026"):
        assert again(ether).dihedral_types == F.type_molecule(PROPYL, "liq", ff, ether_torsions=ether).dihedral_types, ether
    assert _sets(again("black2017", options=False)) == {"pfe"}


def _run(name, tm):
    return SimpleNamespace(name=name, tm=tm, key=tm.smiles, protocol="p")


def test_a_fit_keeps_its_set_and_takes_no_other(tmp_path):
    """The overrides that md ff-step and md ff-surrogate write carry the set: the next run has it without being told, and not the other one."""
    old = F.type_molecule(PROPYL, "liq", "oplsaa-pf", ether_torsions="black2017")
    new = F.type_molecule(PROPYL, "liq", "oplsaa-pf")
    p = RW.Parameter("epsilon", "pfpe_180")
    o = json.loads(json.dumps(RW.next_overrides(_run("r", old), {p: 0.2}, "a step")))
    assert o["ether_torsions"] == "black2017" and o["lj"]["pfpe_180"]["epsilon"] == 0.2
    path = tmp_path / "o.json"
    path.write_text(json.dumps(o), encoding="utf-8")
    for tm in (F.type_molecule(PROPYL, "liq", overrides=o), F.type_molecule(PROPYL, "liq", "oplsaa-any", overrides=o),
               SIM.type_choices(SIM.SlabChoices(smiles=PROPYL, overrides_file=str(path))).tm):
        assert _sets(tm) == {"pfe"} and tm.lj_types["pfpe_180"].epsilon == 0.2
    with pytest.raises(F.ForceFieldError, match="belong to the perfluoroether torsions black2017, and this molecule has refit2026"):
        F.type_molecule(PROPYL, "liq", ether_torsions="refit2026", overrides=o)
    for smiles, kw in (("CCCCCC", {}), (HFE7000, {"ff": "oplsaa-any", "charges": "mmff"})):                 # general torsions there: no option helps
        with pytest.raises(F.ForceFieldError, match='has none of them in this force field. Take "ether_torsions" out of the file'):
            F.type_molecule(smiles, overrides={"ether_torsions": "black2017"}, **kw)
    # the Force field step says what the file holds before anything is typed, and refuses what the typing would refuse
    assert SIM.overrides_summary(path) == "Lennard-Jones: pfpe_180; perfluoroether torsions: black2017 (source: a step)"
    for bad, why in (({**o, "ether_torsions": "mine"}, "choose black2017 or refit2026"), ({**o, "ethers": 1}, "unknown section")):
        path.write_text(json.dumps(bad), encoding="utf-8")
        for refuse in (lambda: SIM.overrides_summary(path), lambda bad=bad: F.type_molecule(PROPYL, overrides=bad)):
            with pytest.raises(F.ForceFieldError, match=why):
                refuse()
    assert "ether_torsions" not in RW.next_overrides(_run("r", F.type_molecule("CCCCF", "x", "oplsaa-pf")), {RW.Parameter("epsilon", "opls_956"): 0.06}, "s")
    # runs of one liquid with both sets are two force fields
    for fit in (lambda runs: RW.fit_step(runs, [p]), lambda runs: FS.build(runs)):
        with pytest.raises(ValueError, match="a has the perfluoroether torsions black2017 and b has refit2026"):
            fit([_run("a", old), _run("b", new)])
    turned = F.type_molecule("C(F)(F)(F)OC(F)(F)C(F)(F)C(F)(F)F", "liq", "oplsaa-pf")                # the same liquid, written from the other end
    assert "a has the perfluoroether torsions black2017 and b has refit2026" in RW.mixed_ether_torsions([_run("a", old), _run("b", turned)])
    assert RW.mixed_ether_torsions([_run("a", old), _run("b", old), _run("c", F.type_molecule(HFE7000)), _run("d", F.type_molecule("CCCCCC"))]) == ""


def test_torsions_made_for_the_published_set_are_refused_with_the_way_out():
    glyme = PERFLUOROETHERS["glyme"]
    for spec in ({"pfe OS-CF-CF-CF": [1, 0, 0, 0]}, {"pfe OS-CF-CF-CF": [[1, 1, 0]]}, {"F-CF-CF-F": [[1, 1, 0]]}):
        with pytest.raises(F.ForceFieldError, match="has the refitted perfluoroether torsions.*--ether-torsions black2017"):
            F.type_molecule(PROPYL, overrides={"dihedrals": spec})
    assert F.type_molecule(PROPYL, ether_torsions="black2017", overrides={"dihedrals": {"pfe OS-CF-CF-CF": [[1, 1, 0]]}}).overrides
    assert F.type_molecule(glyme, overrides={"dihedrals": {"pfe-refit OS-CF-CF-OS": [1, 0, 0, 0]}}).overrides
    with pytest.raises(F.ForceFieldError, match="unknown dihedral 'pfe OS-CF-CF-F'") as err:
        F.type_molecule("CCCCCC", overrides={"dihedrals": {"pfe OS-CF-CF-F": [1, 0, 0, 0]}})
    assert "refitted" not in str(err.value)


def test_one_molecule_has_one_set_in_a_box():
    """A solvent or an oil that is the molecule of the overrides file takes the file's set; any other liquid keeps its own default."""
    o = {"ether_torsions": "black2017", "lj": {"pfpe_180": {"epsilon": 0.2}}}
    assert F.ether_beside(o, PROPYL, "C(F)(F)(F)OC(F)(F)C(F)(F)C(F)(F)F") == "black2017"
    for overrides, other in ((o, PERFLUOROETHERS["glyme"]), (o, HFE7000), ({"lj": {}}, PROPYL), (None, PROPYL), (o, "not a molecule")):
        assert F.ether_beside(overrides, PROPYL, other) is None


def test_a_campaign_keeps_one_set(tmp_path):
    spec = C.Spec.from_dict({"name": "t", "liquids": [{"key": "pfe", "smiles": PROPYL}, {"key": "hfe", "smiles": HFE7000}], "machines": {"m": {}}})
    liq, runs = spec.liquid("pfe"), tmp_path / "runs"
    new = runs / C.run_name("pfe_1x_r2", 1, "m")
    assert spec.ether_torsions == "auto" and C.ether_for(spec, liq, new) == C.ether_for(spec, liq) == {}
    assert SIM.type_choices(C.choices_for(spec, liq, "1x", 2, 1, new)).tm.options["ether_torsions"] == "refit2026"

    def built(slot, molecule):
        folder = runs / C.run_name(slot, 1, "m")
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "liquid_setup.json").write_text(json.dumps({"config": {"timestep": 2.0}, "molecule": molecule}), encoding="utf-8")

    # a hydrofluoroether's published set is its default and says nothing about this one, and neither does a folder that cannot be read
    built("hfe_1x_r1", _stored(HFE7000))
    (runs / C.run_name("pfe_0.5x_r1", 1, "m")).mkdir()
    assert C.ether_for(spec, liq, new) == {}
    # another perfluoroether with the published set does: the campaign began with it
    for options in (True, False):
        built("other_1x_r1", _stored(PERFLUOROETHERS["glyme"], options=options))
        assert C.ether_for(spec, liq, new) == {"ether_torsions": "black2017"}
        assert _sets(SIM.type_choices(C.choices_for(spec, liq, "1x", 1, 1, runs / C.run_name("pfe_1x_r1", 1, "m"))).tm) == {"pfe"}
    built("other_1x_r1", _stored(PERFLUOROETHERS["glyme"], ether="refit2026"))
    assert C.ether_for(spec, liq, new) == {} and C.ether_for(spec, spec.liquid("hfe"), runs / C.run_name("hfe_1x_r2", 1, "m")) == {"ether_torsions": "black2017"}
    # the liquid's first run has the published set, recorded or from before there was a choice: the second takes it too
    for options in (True, False):
        built("pfe_1x_r1", _stored(options=options))
        assert C.ether_for(spec, liq, new) == {"ether_torsions": "black2017"}
        ch = C.choices_for(spec, liq, "1x", 2, 1, new)
        assert ch.ether_torsions == "black2017" and _sets(SIM.type_choices(ch).tm) == {"pfe"}
    built("pfe_1x_r1", _stored(ether="refit2026"))
    assert C.ether_for(spec, liq, new) == {"ether_torsions": "refit2026"}
    # a set named in campaign.json is every run's
    named = C.Spec.from_dict({**spec.to_dict(), "ether_torsions": "black2017"})
    assert C.choices_for(named, named.liquid("pfe"), "1x", 2, 1, new).ether_torsions == "black2017"
    with pytest.raises(C.CampaignError, match="ether_torsions 'mine'"):
        C.Spec.from_dict({**spec.to_dict(), "ether_torsions": "mine"})
    assert set(C.ETHER_TORSIONS) == {"auto", *PF.PFE_TORSION_SETS}


def test_runs_with_the_two_sets_are_not_repeats(tmp_path):
    runs = {}
    for name, ether in (("new", "refit2026"), ("old", "black2017"), ("before", "black2017")):
        L.write_liquid_slab(F.type_molecule(PROPYL, "liq", "oplsaa-pf", ether_torsions=ether), tmp_path / name, L.LiquidSlabConfig(
            engine="openmm", packing="lattice", lateral=25.5, slab_thickness=25.5, dispersion="cutoff12", dump_every=0), density_estimate=1.6)
        if name == "before":                          # set up before there was a choice
            path = tmp_path / name / "liquid_setup.json"
            meta = json.loads(path.read_text(encoding="utf-8"))
            meta["molecule"]["options"] = {k: v for k, v in meta["molecule"]["options"].items() if not k.startswith("ether")}
            path.write_text(json.dumps(meta), encoding="utf-8")
        runs[name] = RP.read(tmp_path / name, structure=False)
    assert runs["old"].group == runs["before"].group != runs["new"].group
    assert runs["old"].forcefield == "OPLS-AA/PF with black2017 ether torsions" and runs["new"].forcefield == "OPLS-AA/PF with refit2026 ether torsions"
    # where the published set is the usual one it is not said, as before; the refit always is
    assert F.short_label(_stored(HFE7000)) == F.short_label({"label": "OPLS-AA/PF: x (y)"}) == "OPLS-AA/PF"
    assert F.short_label(_stored(HFE7000, ether="refit2026")) == "OPLS-AA/PF with refit2026 ether torsions"
    # and so in the results table of a write-up, which has one row for each
    rows = WU.write_up([tmp_path / n for n in runs]).rows
    assert sorted((r["force_field"], r["runs"]) for r in rows) == [
        ("OPLS-AA/PF with black2017 ether torsions", 2), ("OPLS-AA/PF with refit2026 ether torsions", 1)]


def test_the_molecule_sheet_names_the_set_of_a_mean_from_both(tmp_path):
    for name, molecule, rho in (("old", _stored(options=False), 1.70), ("new", _stored(ether="refit2026"), 1.66)):
        (tmp_path / name).mkdir()
        (tmp_path / name / "liquid_setup.json").write_text(json.dumps({"kind": "bulk-liquid", "config": {"temperature": 298.15}, "molecule": molecule}))
        (tmp_path / name / "run.json").write_text(json.dumps({"state": "done"}))
        (tmp_path / name / "bulk_properties.json").write_text(json.dumps({"density_g_cm3": rho, "density_se": 0.002}))
    got = OR.find(tmp_path, PROPYL)["density"]
    assert got.value == pytest.approx(1.68) and got.text == "OPLS-AA/PF with refit2026 ether torsions, OPLS-AA/PF with black2017 ether torsions, 2 runs"


def test_a_partition_coefficient_needs_one_set():
    def leg(name, ether):
        return SA.Result(name, PROPYL, "water", "O", "", 298.15, -1.0, 0.1, 0.0, 0.0, 0.0, None, [], 1, 1, 1.0, 1.0, ether_torsions=ether)

    assert SA.partition(leg("a", "refit2026"), leg("b", "refit2026"))[0] == 0.0 == SA.partition(leg("a", ""), leg("b", ""))[0]
    with pytest.raises(SA.SolvationError, match="one force field for both"):
        SA.partition(leg("a", "black2017"), leg("b", "refit2026"))


# ------------------------------------------------------------------------------------------------- the refit itself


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
    with pytest.raises(F.ForceFieldError, match="for oplsaa-pf and oplsaa-any, not gaff2"):
        F.type_molecule(PROPYL, ff="gaff2", ether_torsions="black2017")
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
    for kind in ("liquid-slab", "bulk-liquid", "transport", "solvation", "water-slab", "water-surface", "water-liquid"):   # every kind of set-up takes it
        for ether, want in (("", "refit2026"), ("black2017", "black2017"), ("refit2026", "refit2026")):
            assert SIM.type_choices(SIM.SlabChoices(smiles=PROPYL, kind=kind, ether_torsions=ether)).tm.options["ether_torsions"] == want, (kind, ether)
        assert SIM.type_choices(SIM.SlabChoices(smiles=HFE7000, kind=kind)).tm.options["ether_torsions"] == "black2017", kind
    assert SIM.SlabChoices(ff="oplsaa-any", ether_torsions="black2017").torsion_options()["ether_torsions"] == "black2017"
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


def test_the_command_line_has_the_same_default(tmp_path, capsys):
    base = ["md", "bulk-liquid", "--packing", "lattice", "--molecules", "125", "--no-gas", "--engine", "lammps", "--force"]
    for name, smiles, more, refit in (("pfe", PROPYL, [], True), ("published", PROPYL, ["--ether-torsions", "black2017"], False), ("hfe", HFE7000, [], False)):
        out = tmp_path / name
        assert cli.main([*base, "--smiles", smiles, "-o", str(out), *more]) == 0, capsys.readouterr()
        text = (out / "ff.params").read_text()
        assert ("pfe-refit OS-CF-CF-F" in text) == refit and f"ether_torsions = {'refit2026' if refit else 'black2017'}" in text, name
    capsys.readouterr()
    for more, want in (([], "refit2026"), (["--ether-torsions", "black2017"], "black2017")):
        assert cli.main(["ff", "build", PROPYL, *more]) == 0
        text = capsys.readouterr().out
        assert f"Perfluoroether torsions: {want}" in text and ("--ff oplsaa-any --ether-torsions black2017" in text) == bool(more)
    # a hydrofluoroether with computed charges gets general torsions: the option has nothing to act on, and that is said
    assert cli.main(["ff", "build", HFE7000, "--charges", "mmff", "--ether-torsions", "refit2026"]) == 0
    text = capsys.readouterr().out
    assert "--ether-torsions refit2026 changes nothing" in text and "--ff oplsaa-any;" in text
    setup = ["md", "setup", "--template", "liquid-slab-2fs", "--smiles", PROPYL, "--check"]
    for more, want in (([], "refit2026"), (["--ether-torsions", "black2017"], "")):
        assert cli.main([*setup, *more]) == 0
        assert ("refit2026" in capsys.readouterr().out) == bool(want)


def test_every_command_with_the_other_torsion_option_has_this_one(capsys):
    for command in ("setup", "liquid-slab", "bulk-liquid", "transport", "solvation", "water-slab", "water-surface"):
        with pytest.raises(SystemExit):
            cli.main(["md", command, "--help"])
        text = capsys.readouterr().out
        assert ("--fccf-torsion" in text or command == "setup") and "--ether-torsions" in text, command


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
