"""``md.ff_compare`` and ``md.ff_census``, and ``quantabench-cli ff list``, ``ff coverage`` and ``ff compare``.

The parameters of several molecules in one table: matched by atoms or by name, equal or not, read from folders, refused, written as text.
The one GAFF2 molecule here is made up (an ethanol with OPLS-AA's numbers in GAFF2's form), so no test needs AmberTools."""

import copy
import csv
import dataclasses
import importlib.util
import io
import json
import sys

import numpy as np
import pytest
from rdkit import rdBase

from quantabench import cli
from quantabench.md import ff_any as A
from quantabench.md import ff_census as CENSUS
from quantabench.md import ff_compare as C
from quantabench.md import forcefield as F
from quantabench.md import oplsaa_pf as PF

GLYME = "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F"             # perfluoromonoglyme
FTOH = "OCC(F)(F)C(F)(F)C(F)(F)F"
SILANE = "C[Si](C)(C)C(F)(F)F"


def typed(smiles, name="", **choice):
    e = C.type_one(smiles, name, C.Choice(**choice), quick=True)
    assert e.tm is not None, e.error
    return e


def as_gaff2(tm, name="", shift=0.0):
    """``tm`` in GAFF2's form: its own type names, charges for every atom, and one dihedral entry for each Fourier term, named by its numbers."""
    t = copy.deepcopy(tm)
    kinds = {"C": "c3", "O": "oh", "F": "f"}
    new = [kinds.get(el) or ("ho" if any("O" in (t.elements[i], t.elements[j]) and k in (i, j) for i, j, _x in t.bonds) else "h1") for k, el in enumerate(t.elements)]
    rename = {}
    for old, n in sorted(zip(t.atom_types, new)):
        rename.setdefault(n, dataclasses.replace(t.lj_types[old], name=n, source="made up"))
    t.lj_types, t.atom_types, t.forcefield, t.label, t.overrides, t.options = rename, new, "gaff2", "made up", {}, {}
    t.charges = np.array(t.charges) + shift * np.resize([1.0, -1.0], t.n_atoms)
    terms, types = [], {}
    for i, j, k, m, label in t.dihedrals:
        c = PF.opls_to_fourier(tuple(t.dihedral_types[label].coeffs))
        for x in range(0, len(c), 3):
            key = f"{new[i]}-{new[j]}-{new[k]}-{new[m]}:{c[x]:g}:{c[x + 1]:g}:{c[x + 2]:g}"
            types[key] = F.TermType("fourier", list(c[x:x + 3]), "made up")
            terms.append((i, j, k, m, key))
    t.dihedrals, t.dihedral_types, t.styles = terms, types, {**t.styles, "dihedral": "fourier"}
    return C.Entry(name or tm.name, tm.smiles, t, choice=C.Choice(ff="gaff2"))


def row(c, kind, name):
    hit = [r for r in c.rows if r.kind == kind and r.name.startswith(name)]
    assert len(hit) == 1, (kind, name, [r.name for r in c.rows if r.kind == kind])
    return hit[0]


# ------------------------------------------------------------------------------------------------- typing
def test_a_refusal_is_an_entry_with_the_reason_and_the_missing_groups():
    e = C.type_one(SILANE, "a silane")
    assert e.tm is None and "Si" in e.error and "\n" not in e.error and e.groups == ["silane or siloxane Si"]
    assert (e.grade, e.not_published, e.scored, e.charges) == ("", 0, 0, "") and C.parameters(e) == []
    broken, salt, empty = C.type_one("CCC("), C.type_one("CC.CC", quick=True), C.type_one("")
    assert broken.error and "several fragments" in salt.error and empty.error == "no SMILES"
    assert "nofile.json" in C.type_one("CCCCCC", choice=C.Choice(overrides_file="nofile.json")).error
    ion = typed("[O-]S(=O)(=O)C(F)(F)F", "triflate")
    assert ion.tm.formal_charge == -1 and ion.grade == "all published" and ion.forcefield == "oplsaa-pf" and ion.groups == []
    c = C.compare([e, ion, typed("[Na+]", "Na+")])
    assert c.headings == ["triflate", "Na+"] and row(c, "charge", "opls_407").cells[1].values == (1.0,)
    assert C.compare([e]).rows == [] and "nothing to compare" in C.compare([e]).note


def test_missing_groups_count_only_where_a_value_is_missing(opls_table):
    done, gap = (typed(s, ff="oplsaa-any", charges=q) for s, q in (("CC#N", "auto"), ("N#CC(F)(F)C(F)(F)C(F)(F)F", "mmff")))
    assert done.grade == "all published" and done.groups == ["nitrile"] and done.missing == []      # what oplsaa-pf lacks, oplsaa-any has
    assert gap.not_published and gap.missing == gap.groups == ["nitrile"] and C.type_one(SILANE).missing == ["silane or siloxane Si"]
    assert [x["missing_groups"] for x in csv.DictReader(io.StringIO(C.coverage_csv([done, gap])))] == ["", "nitrile"]
    assert C.entry_json(done)["missing_groups"] == []


def test_type_many_reports_progress_and_stops():
    items = [(f"id{i}", f"m{i}", s) for i, s in enumerate(["CCCCCC", SILANE, "CCO", "CCCO"])]
    got, seen = [], []
    out = C.type_many(items, progress=lambda n, m: seen.append((n, m)), on_entry=got.append, quick=True)
    assert [e.ident for e in out] == ["id0", "id1", "id2", "id3"] == [e.ident for e in got] and seen == [(1, 4), (2, 4), (3, 4), (4, 4)]
    assert [e.tm is None for e in out] == [False, True, False, False]
    assert len(C.type_many(items, stop=lambda: len(got) >= 6, on_entry=got.append, quick=True)) == 2


def test_grades_count_what_the_force_field_does_not_record(tmp_path):
    f = tmp_path / "fit.json"
    f.write_text(json.dumps({"dihedrals": {"CT-CT-CT-CT": [1.0, 0.1, 0.2, 0.0]}, "charges": {"types": {"opls_140": 0.061}, "balance": "opls_136"}, "source": "made up"}),
                 encoding="utf-8")
    e = typed("CCCCCC", "hexane", overrides_file=str(f))
    assert (e.grade, e.not_published, e.scored, e.charges) == ("some fallbacks", 3, typed("CCCCCC").scored, "overridden")
    assert "fit.json" in e.choice.label() and C.Choice().label() == "default" and C.Choice(ff="oplsaa-pf", ether_torsions="refit2026").label() == "oplsaa-pf, refit2026"
    status = {r.name: r.cells[0].status for r in C.parameters(e) if r.kind == "dihedral"}
    assert status == {"CT-CT-CT-CT": A.OVERRIDDEN, "CT-CT-CT-HC": A.PUBLISHED, "HC-CT-CT-HC": A.PUBLISHED}
    g = as_gaff2(typed("CCO").tm)
    assert g.charges == "AM1-BCC" and g.grade == "some fallbacks" and {r.cells[0].status for r in C.parameters(g) if r.kind == "charge"} == {A.COMPUTED}
    hfe = typed("COC(F)(F)C(F)(F)C(F)(F)F")                                # the fitted O, C-O-C angle and torsions of a hydrofluoroether
    assert {r.kind for r in C.parameters(hfe) if r.cells[0].status == A.TRANSFERRED} >= {"lj", "angle", "dihedral"} and hfe.grade != "all published"


# --------------------------------------------------------------------------------------------- one molecule
def test_two_torsion_sets_of_a_perfluoroether_differ_in_four_torsions():
    old, new = (typed(GLYME, "glyme", ff="oplsaa-pf", ether_torsions=x) for x in ("black2017", "refit2026"))
    assert {t.style for t in old.tm.dihedral_types.values()} == {"fourier"} and {t.style for t in new.tm.dihedral_types.values()} == {"opls"}
    c = C.compare([old, new])
    assert c.by == "atoms" and c.headings == ["glyme (black2017)", "glyme (refit2026)"] and C.same_molecule([old, new])
    differ = C.select(c, "differ")
    assert [r.name for r in differ] == ["F-C-O-C (0-1-4-5 and 9 more)", "C-O-C-C (1-4-5-8 and 1 more)", "O-C-C-F (4-5-8-9 and 3 more)", "O-C-C-O (4-5-8-11)"]
    same = row(c, "dihedral", "F-C-C-F")                                  # one is written as a Fourier series, the other as V1 to V4
    assert not same.differs and C.value_text(same.cells[0]) == C.value_text(same.cells[1]) == "V1 -10.46, V2 0, V3 1.05, V4 0 kJ/mol"
    assert "n 1, -14°" in C.value_text(row(c, "dihedral", "C-O-C-C").cells[0])
    assert row(c, "charge", "O (").cells[0].atoms == ((4,), (11,)) and [r.status for r in differ[0].cells] == [A.PUBLISHED, A.TRANSFERRED]
    assert sum(r.cells[0].count for r in c.rows if r.kind == "dihedral") == len({x[:4] for x in old.tm.dihedrals})
    names = C.compare([old, new], "name")
    assert names.by == "name" and row(names, "dihedral", "pfe OS-CF-CF-OS").cells[1] is None and row(names, "dihedral", "pfe OS-CF-CF-OS").differs


def test_one_dihedral_entry_per_fourier_term_is_one_torsion():
    e = typed("CCO", "ethanol", ff="oplsaa-pf")
    g = as_gaff2(e.tm, shift=0.0005)
    assert len(g.tm.dihedrals) > len(e.tm.dihedrals) and any(":" in x for x in g.tm.dihedral_types)
    c = C.compare([e, g])
    assert c.by == "atoms" and c.headings == ["ethanol (oplsaa-pf)", "ethanol (gaff2)"]
    torsions = [r for r in c.rows if r.kind == "dihedral"]
    assert torsions and not any(r.differs for r in torsions) and {x.text_kind for r in torsions for x in r.cells} == {"opls", "fourier"}
    assert all(r.differs for r in c.rows if r.kind == "charge") and not any(r.differs for r in c.rows if r.kind in ("lj", "bond", "angle"))
    shown = [r for r in C.parameters(g) if r.kind == "dihedral"]
    assert {r.name for r in shown} == {"h1-c3-c3-h1", "h1-c3-c3-oh", "c3-c3-oh-ho", "h1-c3-oh-ho"}
    chain = next(r.cells[0] for r in shown if r.name == "c3-c3-oh-ho")
    assert chain.count == 1 and chain.values[1::3] == (1.0, 2.0, 3.0) and C.value_text(chain).count("K ") == 3
    key = next(k for k in g.tm.dihedral_types if k.startswith("c3-c3-oh-ho"))
    g.tm.dihedral_types[key].coeffs[0] += 0.002                           # one of its three terms moves
    assert [r.name for r in C.select(C.compare([e, g]), "differ", ["dihedral"])] == ["C-C-O-H (0-1-2-8)"]


def test_a_torsion_that_a_force_field_leaves_out_is_zero():
    e = typed("CCO", "ethanol", ff="oplsaa-pf")
    b = C.Entry("ethanol", "CCO", copy.deepcopy(e.tm), choice=C.Choice(seed=7))
    b.tm.dihedrals = [t for t in b.tm.dihedrals if t[4] != "HC-CT-OH-HO"]
    r = row(C.compare([e, b]), "dihedral", "H-C-O-H")
    assert r.differs and not r.missing and C.row_texts(r)[1] == "0" and r.cells[1].status == "" and r.cells[1].atoms == r.cells[0].atoms


def test_other_atom_order_is_matched_by_the_bonds():
    a, b = typed(FTOH, "a"), typed("C(F)(F)(F)C(F)(F)C(F)(F)CO", "b")
    assert a.tm.elements != b.tm.elements
    c = C.compare([a, b])
    assert c.by == "atoms" and "different order" in c.note and not C.select(c, "differ")
    back = C.match_atoms(a.tm, b.tm)
    assert sorted(back) == list(range(a.tm.n_atoms)) and [a.tm.elements[i] for i in back] == b.tm.elements
    pairs = {frozenset(t[:2]) for t in a.tm.bonds}
    assert {frozenset((back[i], back[j])) for i, j, _x in b.tm.bonds} == pairs
    o = row(c, "lj", "O (0)")
    assert o.cells[0].atoms == ((0,),) and b.tm.elements[o.cells[1].atoms[0][0]] == "O"       # each cell in its own entry's numbers
    # the atoms next to each other get their own charges, not those of an equivalent atom
    g, h = as_gaff2(a.tm), as_gaff2(b.tm)
    for t, order in ((g.tm, range(a.tm.n_atoms)), (h.tm, back)):
        t.charges = np.array([0.01 * i for i in order])
    assert not C.select(C.compare([g, h]), "differ")
    other = typed("CCCCCC", "hexane")
    assert C.match_atoms(a.tm, other.tm) is None and not C.same_molecule([a, other]) and not C.same_molecule([])
    assert C.compare([a, other], "atoms").by == "name" and "different molecules" in C.compare([a, other], "atoms").note
    assert C.bond_graph(b.tm).GetNumBonds() == len(b.tm.bonds)


# ------------------------------------------------------------------------------------------- several molecules
def test_by_name_a_type_with_several_charges_is_one_row():
    e, g = typed("CCO", "ethanol", ff="oplsaa-pf"), as_gaff2(typed("CCCO", ff="oplsaa-pf").tm, "propanol", shift=0.0005)
    c = C.compare([as_gaff2(e.tm, "ethanol"), g])
    r = row(c, "charge", "h1")
    assert c.by == "name" and len([x for x in c.rows if x.kind == "charge"]) == 4 and list(r.cells[1].values) == sorted(r.cells[1].values)
    assert r.differs and len(r.cells[1].values) == 2 and C.value_text(r.cells[1]) == "0.0595 to 0.0605 e (2 values)" and r.cells[1].count == 7
    assert len([x for x in C.parameters(g) if x.name == "h1" and x.kind == "charge"]) == 2                 # one by one in the list of one molecule
    assert C.value_text(C.Cell((-0.121, -0.11, -0.105, -0.098), "charge", "computed", "", 9, "c3")) == "-0.121 to -0.098 e (4 values)"


def test_names_that_read_the_same_backwards_are_one_row():
    a, b = typed("COCCOC", "monoglyme", ff="oplsaa-pf"), typed("COCCOC", "copy", ff="oplsaa-pf")
    for i, (x, y, label) in enumerate(b.tm.bonds):
        b.tm.bonds[i] = (y, x, "-".join(reversed(label.split("-"))))
    b.tm.bond_types = {"-".join(reversed(k.split("-"))): v for k, v in b.tm.bond_types.items()}
    c = C.compare([a, b], "name")
    assert not any(r.missing or r.differs for r in c.rows) and row(c, "bond", "CT-OS" if "CT-OS" in a.tm.bond_types else "OS-CT").cells[1].count == 4


def test_a_term_by_analogy_is_the_same_parameter(opls_table):
    c = C.compare([typed("c1ccccc1", "benzene", ff="oplsaa-any"), typed("c1ccncc1", "pyridine", ff="oplsaa-any", charges="mmff")])
    r = row(c, "bond", "CA-CA")                                          # "CA-CA" in one, "CA-CA ~" in the other
    assert not r.differs and [x.status for x in r.cells] == [A.PUBLISHED, A.ANALOGY] and r.name == "CA-CA"
    assert [x.name for x in C.select(c, "differ", ["bond"])] == ["CA-NC"] and not row(c, "improper", "Z-CA-X-Y").differs


def test_headings_say_no_more_than_they_have_to(tmp_path):
    f = tmp_path / "fit.json"
    f.write_text(json.dumps({"dihedrals": {"CT-CT-CT-CT": [1.0, 0.1, 0.2, 0.0]}}), encoding="utf-8")
    hexane = [typed("CCCCCC", "hexane"), typed("CCCCCC", "hexane", ff="oplsaa-pf"), typed("CCO", "ethanol"), typed("CCCCCC", "hexane", overrides_file=str(f))]
    assert C.headings(hexane) == ["hexane (oplsaa, no overrides)", "hexane (oplsaa-pf, no overrides)", "ethanol", "hexane (oplsaa, overrides fit.json)"]
    assert C.headings([hexane[0], hexane[3]]) == ["hexane (no overrides)", "hexane (overrides fit.json)"] and C.headings(hexane[:1]) == ["hexane"]
    twice = C.headings([hexane[0], typed("CCCCCC", "hexane"), typed("CCO", "hexane (no. 2)")])
    assert len(set(twice)) == 3 and twice[:2] == ["hexane", "hexane (no. 2)"]


# ---------------------------------------------------------------------------------------------------- folders
@pytest.fixture(scope="module")
def folders(tmp_path_factory):
    """Folders as runs write them: a mixture (its components, and the first one again), and two single molecules of one name."""
    from quantabench.md import water

    root = tmp_path_factory.mktemp("runs")
    glyme = typed(GLYME, "glyme").tm
    other = typed("O(C(F)(F)C(F)(F)OC(F)(F)F)C(F)(F)F", "glyme").tm
    parts = [typed("CCCCCC", "hexane").tm, water.model("tip4p2005").typed()]
    for name, record in (("mix", {"components": [{"molecule": t.to_dict(), "count": 9} for t in parts], "molecule": parts[0].to_dict()}),
                         ("run_a", {"molecule": glyme.to_dict()}), ("run_b", {"molecule": other.to_dict()})):
        (root / name).mkdir()
        (root / name / "bulk_setup.json").write_text(json.dumps(record), encoding="utf-8")
    (root / "empty").mkdir()
    return root


def test_a_folder_gives_every_typed_molecule_once(folders):
    mix = C.read_entries(folders / "mix")
    assert len(mix) == 2 and mix[0].name == "hexane" and all(e.origin == str(folders / "mix") for e in mix) and len({e.name for e in mix}) == 2
    c = C.compare(mix)
    assert c.by == "name" and any(r.missing for r in c.rows)
    runs = C.read_entries(folders)                                       # the folder that holds the run folders
    assert [e.name for e in runs].count("glyme") == 2 and C.headings([e for e in runs if e.name == "glyme"]) == ["glyme (run_a)", "glyme (run_b)"]
    a, b = (C.read_entries(folders / x)[0] for x in ("run_a", "run_b"))
    c = C.compare([a, b, typed(GLYME, "fresh", ether_torsions="black2017")])
    assert c.by == "atoms" and "different order" in c.note and {r.kind for r in C.select(c, "differ")} == {"dihedral"}
    assert all(not C.same_value(r.kind, r.cells[0], r.cells[2]) and C.same_value(r.kind, r.cells[0], r.cells[1]) for r in C.select(c, "differ"))
    for bad in (folders / "empty", folders / "nothing"):
        with pytest.raises(ValueError):
            C.read_entries(bad)


def test_one_broken_run_does_not_hide_the_others(tmp_path, capsys):
    for name, text in (("a_cut", "{"), ("good", json.dumps({"molecule": typed("CCCCCC", "hexane").tm.to_dict()}))):
        (tmp_path / name).mkdir()
        (tmp_path / name / "liquid_setup.json").write_text(text, encoding="utf-8")
    good, bad = C.read_entries(tmp_path)
    assert good.name == "hexane" and good.tm is not None
    assert (bad.name, bad.tm, bad.origin) == ("a_cut", None, str(tmp_path / "a_cut")) and "cannot be read" in bad.error
    code, out, _err = run(capsys, "coverage", tmp_path)
    assert code == 0 and "1 all published, 1 refused." in out and "cannot be read" in " ".join(out.split())
    (tmp_path / "good" / "liquid_setup.json").unlink()
    with pytest.raises(ValueError, match="a_cut: cannot be read"):       # nothing at all could be read
        C.read_entries(tmp_path)


def test_an_entry_from_a_folder_has_the_choice_it_was_made_with(tmp_path, opls_table):
    def back(e):
        (tmp_path / "molecule.json").write_text(json.dumps(e.tm.to_dict()), encoding="utf-8")
        return C.read_entries(tmp_path)[0].choice

    for smiles, choice in ((GLYME, C.Choice(ff="oplsaa-pf", ether_torsions="black2017", fccf_torsion="wj2001")),
                           ("CCO", C.Choice(ff="oplsaa-any", charges="mmff")), ("CC(=O)N(C)C", C.Choice(ff="oplsaa-any", charges="published"))):
        assert back(C.type_one(smiles, "x", choice, quick=True)) == choice
    e = typed("CCO")                                                     # the default is recorded as the force field that was used
    assert back(e) == C.Choice(ff="oplsaa-pf")
    e.tm.forcefield, e.tm.options["charges"] = "oplsaa-any", {"scheme": "cm5", "requested": "cm5x1.2", "status": A.COMPUTED, "label": "1.2 x CM5"}
    assert back(e).charges == "cm5x1.2"
    e.tm.forcefield = "tip4p2005"
    assert C.recorded_choice(e.tm) == C.Choice()


# ------------------------------------------------------------------------------------------------------- text
def test_value_text():
    def cell(kind, *v):
        return C.Cell(tuple(float(x) for x in v), kind, A.PUBLISHED, "", 1, "")

    assert C.value_text(cell("lj", 2.95, 0.053)) == "σ 2.950 Å, ε 0.222 kJ/mol" and C.value_text(cell("lj", 2.95, 0.053), "kcal/mol") == "σ 2.950 Å, ε 0.0530 kcal/mol"
    assert C.value_text(cell("charge", -0.12)) == "-0.1200 e" and C.value_text(cell("charge", -1e-9)) == "0.0000 e"
    assert C.value_text(cell("bond", 268, 1.529)) == "K 1121 kJ/mol/Å², r0 1.529 Å"
    assert C.value_text(cell("angle", 58.35, 112.7)) == "K 244 kJ/mol/rad², θ0 112.7°" and C.value_text(cell("angle", 58.35, 112.7), unit=False) == "K 244, θ0 112.7°"
    assert C.value_text(cell("opls", 1.6682, 0.0717, -0.9106, 0)) == "V1 6.98, V2 0.30, V3 -3.81, V4 0 kJ/mol" and C.value_text(cell("opls", 0, 0, 0, 0)) == "0"
    assert C.value_text(cell("fourier", 0.3, 1, 0, -0.25, 3, 62.0)) == "K 1.26 (n 1, 0°), K -1.05 (n 3, 62°) kJ/mol"
    assert C.value_text(cell("cvff", 1.1, -1, 2)) == "K 4.60 kJ/mol, d -1, n 2" and C.value_text(None) == ""
    # a constant in the energy exerts no force, and the sign of a term can sit in its phase
    assert C.same_value("dihedral", cell("fourier", 0.5, 3, 0), cell("fourier", -0.5, 3, 180)) and C.same_value("dihedral", cell("opls", 0, 0, 1, 0), cell("fourier", 0.5, 3, 0))
    assert not C.same_value("dihedral", cell("opls", 0, 0, 1, 0), cell("fourier", 0.501, 3, 0))
    # two values that differ never read the same
    r = C.Row("bond", "x", (cell("bond", 268, 1.529), cell("bond", 268, 1.5293)), True)
    assert C.row_texts(r) == ["K 1121.3 kJ/mol/Å², r0 1.5290 Å", "K 1121.3 kJ/mol/Å², r0 1.5293 Å"]
    assert C.kind_of("Torsion") == "dihedral" and C.kind_of("lennard-jones") == "lj"
    with pytest.raises(ValueError, match="choose lj, charge"):
        C.kind_of("mass")


def test_select_and_the_files(folders):
    a, b = typed("CCCCCC", "hexane"), typed("CCO", "ethanol")
    c = C.compare([a, b])
    shared = C.select(c, "shared")
    assert {r.name for r in shared} == {"opls_135", "opls_140", "CT-CT", "CT-HC", "CT-CT-HC", "HC-CT-HC", "HC-CT-CT-HC"} and not any(r.missing for r in shared)
    assert [r.name for r in C.select(c, "all", ["lj"], "Alkane ch2")] == ["opls_136"] and C.what(C.select(c, "all", ["lj"], "Alkane ch2")[0]) == "alkane CH2"
    with pytest.raises(ValueError, match="show"):
        C.select(c, "some")
    table = list(csv.reader(io.StringIO(C.rows_to_csv(c, c.rows, "kcal/mol"))))
    assert table[0][:5] == ["kind", "parameter", "differs", "hexane", "ethanol"] and len(table) == len(c.rows) + 1 and {len(x) for x in table} == {len(table[0])}
    line = next(x for x in table if x[1] == "CT-CT-CT-CT")
    assert line[2:5] == ["yes", "V1 1.300, V2 -0.050, V3 0.200, V4 0 kcal/mol", ""] and "published" in line
    text = C.rows_to_markdown(c, shared)
    assert text.startswith(c.note) and text.count("\n| ") == len(shared) + 1 and "| Bond | CT-CT | K 1121 kJ/mol/Å², r0 1.529 Å | K 1121 kJ/mol/Å², r0 1.529 Å | no |" in text
    data = json.loads(json.dumps(C.to_json(c, c.rows)))
    assert data["by"] == "name" and data["columns"] == c.headings and "kcal/mol" in data["units"]["bond"] and len(data["rows"]) == len(c.rows)
    bond = next(r for r in data["rows"] if r["name"] == "CT-CT")
    assert bond["cells"][0]["values"] == pytest.approx([268.0, 1.529], abs=1e-3) and bond["cells"][1]["atoms"] == [[0, 1]]
    lines = list(csv.DictReader(io.StringIO(C.coverage_csv([a, C.type_one(SILANE, "a silane", ident="7")]))))
    assert [x["grade"] for x in lines] == ["all published", "refused"] and lines[1]["id"] == "7" and lines[1]["missing_groups"] == "silane or siloxane Si"
    assert C.entry_json(a)["typed"] and C.entry_json(a)["not_published"] == 0


# --------------------------------------------------------------------------------------------------- the census
def test_census_coverage():
    smiles = ["CCCCCC", "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F", "FC(F)(Cl)C(F)(F)Cl", SILANE, "C[Si](C)(C)C", "", "CC.CC"]
    seen = []
    got = CENSUS.coverage(smiles, progress=lambda n, m: seen.append((n, m)))
    assert (got.total, got.typed) == (7, 1) and seen[-1] == (7, 7) and [i for i, _g, _w in got.refused] == [1, 2, 3, 4, 5, 6]
    top = got.groups[0]
    assert (top.name, top.needed_by, top.alone, top.molecules) == ("silane or siloxane Si", 2, 2, (3, 4)) and got.order[0] == ("silane or siloxane Si", 2, 2)
    assert got.refused[4][1][0] in CENSUS.NOT_GROUPS and got.refused[5][1][0] in CENSUS.NOT_GROUPS
    assert CENSUS.coverage(smiles, stop=lambda: len(seen) >= 9, progress=lambda n, m: seen.append((n, m))).total <= 7
    assert CENSUS.missing("CCO") == ([], "") and CENSUS.coverage([]).total == 0


def test_an_oxygen_without_two_carbons_is_no_ether():
    ether = "ether O on a CH or quaternary carbon, or other uncovered ether"
    assert all(CENSUS.missing(s)[0] == [CENSUS.UNKNOWN] and "is O outside" in CENSUS.missing(s)[1] for s in ("O", "O=C=O", "C=C=O"))
    assert CENSUS.missing("CCOC(C)(C)C")[0] == [ether] and CENSUS.missing("C=COC")[0][-1] == ether


def test_the_census_leaves_rdkits_messages_as_they_were(monkeypatch):
    before = rdBase.LogStatus()
    spec = importlib.util.spec_from_file_location("quantabench.md.census_copy", CENSUS.__file__)
    copy_ = importlib.util.module_from_spec(spec)
    monkeypatch.setitem(sys.modules, spec.name, copy_)
    spec.loader.exec_module(copy_)                                        # what its import does
    copy_.coverage(["CCC(", SILANE])
    C.type_one("CCC(")
    assert rdBase.LogStatus() == before


# ---------------------------------------------------------------------------------------------- the commands
def run(capsys, *args):
    code = cli.main(["ff", *map(str, args)])
    got = capsys.readouterr()
    return code, got.out, got.err


def test_cli_list(capsys):
    code, out, _err = run(capsys, "list")
    assert code == 0 and all(f"{k}: " in out for k in F.BACKENDS) and "the default" in out
    code, out, _err = run(capsys, "list", "oplsaa", "--find", "alkane", "--kind", "lj", "torsion")
    assert code == 0 and "opls_135" in out and "3.500" in out and "Bond" not in out
    code, out, _err = run(capsys, "list", "oplsaa-pf", "--find", "refit", "--json")
    data = json.loads(out)
    assert code == 0 and {v["status"] for v in data["values"]} == {A.TRANSFERRED} and "kcal/mol" in data["units"]["opls"]
    assert run(capsys, "list", "gaff2")[0] == 2 and run(capsys, "list", "--find", "x")[0] == 2
    with pytest.raises(SystemExit):
        run(capsys, "list", "oplsaa", "--kind", "mass")


def test_cli_coverage(capsys, tmp_path, folders):
    f = tmp_path / "list.csv"
    f.write_text(f"id,SMILES,name\n1,CCCCCC,hexane\n2,{SILANE},a silane\n3,{FTOH},3:1 FTOH\n", encoding="utf-8")
    out_file = tmp_path / "table.csv"
    code, out, _err = run(capsys, "coverage", "[Na+]", folders / "run_a", "CC.CC", "--file", f, "--groups", "-o", out_file)
    assert code == 0 and "6 molecules: " in out and "2 refused." in out
    assert "silane or siloxane Si" in out and "+1" in out and "5 of 6" in out      # a salt lacks no group
    rows = list(csv.DictReader(io.StringIO(out_file.read_text(encoding="utf-8-sig"))))
    assert len(rows) == 6 and {r["name"]: r["grade"] for r in rows}["a silane"] == "refused"
    code, out, _err = run(capsys, "coverage", SILANE, "CCO", "no/such/folder", "--json")
    data = json.loads(out)
    assert code == 0 and [m["typed"] for m in data["molecules"]].count(True) == 1 and data["missing_groups"][0]["group"] == "silane or siloxane Si"
    assert any("no such file or folder" in m["error"] for m in data["molecules"])        # a path is never looked up as a name
    assert run(capsys, "coverage")[0] == 2 and run(capsys, "coverage", "--file", tmp_path / "none.csv")[0] == 2


def test_cli_coverage_says_why_this_force_field_refuses(capsys, monkeypatch):
    code, out, _err = run(capsys, "coverage", "O", SILANE)               # water: no group to name, so the reason itself
    assert code == 0 and "is O outside an alcohol" in " ".join(out.split()) and "silane or siloxane Si" in out and "ether O on" not in out

    def no_program(*_args, **_kw):
        raise F.ForceFieldError("AmberTools not found")

    monkeypatch.setattr(F, "type_molecule", no_program)
    code, out, _err = run(capsys, "coverage", "CCO", "CC(=O)OCC", "--ff", "gaff2")
    assert code == 0 and out.count("AmberTools not found") == 2 and "carboxylic ester" not in out


def test_cli_coverage_groups_are_of_oplsaa_pf(capsys, opls_table):
    code, out, _err = run(capsys, "coverage", "CCO", "CC#N", "--ff", "oplsaa-any", "--groups")
    assert code == 0 and "2 all published." in out and "nitrile" not in out
    code, out, _err = run(capsys, "coverage", "CCO", "CC(=O)OCC", SILANE, "--ff", "oplsaa-any", "--groups")
    assert code == 0 and "Groups that oplsaa-pf has no parameters for, in the 1 molecule with a gap" in out and "Covered by oplsaa-pf then" in out
    assert "1 of 1" in out and "carboxylic ester" not in out              # published in the table that was asked for


def test_cli_a_long_smiles_is_not_a_file_name(capsys):
    long = "C" * 300 + "[Si](C)(C)C"
    code, out, err = run(capsys, "coverage", "CCO", long)
    assert code == 0 and "1 all published, 1 refused." in out and "silane or siloxane Si" in out and not err
    code, _out, err = run(capsys, "compare", "CCO", long)
    assert code == 0 and "(Si)" in err and "File name" not in err


def test_cli_tables_fit_the_terminal(capsys, monkeypatch, opls_table):
    for columns in (80, 100, 140):
        monkeypatch.setenv("COLUMNS", str(columns))
        _code, out, _err = run(capsys, "list", "oplsaa-pf")
        assert all(len(line) <= columns for line in out.splitlines()) and "K 1121, r0 1.529" in out and "K 244, θ0 112.7°" in out
        _code, out, _err = run(capsys, "coverage", GLYME, "CC(C)(C)OCC", "N#CC(F)(F)C(F)(F)C(F)(F)F", "--ff", "oplsaa-any", "--charges", "mmff", "--groups")
        assert all(len(line) <= columns for line in out.splitlines()) and "oplsaa-any  " in out and "mostly fallbacks" in out and GLYME[:20] in out


def test_cli_compare_refuses_an_option_no_column_takes(capsys):
    code, out, err = run(capsys, "compare", "CCO", "--charges", "mmff", "cm5x1.2")
    assert code == 2 and "--charges is for --ff oplsaa-any" in err and not out
    code, out, err = run(capsys, "compare", "CCCCCC", "--ff", "oplsaa", "--ether-torsions", "refit2026")
    assert code == 2 and "--ether-torsions is for --ff oplsaa-pf and oplsaa-any" in err and not out
    assert run(capsys, "compare", "CCCCCC", "--ff", "oplsaa", "oplsaa-pf", "--ether-torsions", "refit2026")[0] == 0     # one of them takes it


def test_cli_compare(capsys, tmp_path, folders, monkeypatch):
    monkeypatch.setenv("COLUMNS", "150")
    code, out, _err = run(capsys, "compare", GLYME, "--ff", "oplsaa-pf", "--ether-torsions", "black2017", "refit2026", "--show", "differ")
    assert code == 0 and "4 parameters, 4 differ; 21 without the filter." in out and "black2017" in out and "†" in out
    assert all(len(line) <= 150 for line in out.splitlines())
    code, out, err = run(capsys, "compare", "CCCCCC", SILANE, "CCO", "--kind", "lj", "bond", "-o", tmp_path / "t.md")
    assert code == 0 and "silane" not in out and SILANE in err and "opls_135, alkane CH3" in out and "Wrote" in out and "by the parameters' names" in out
    assert "| Bond | CT-HC |" in (tmp_path / "t.md").read_text(encoding="utf-8")
    code, out, _err = run(capsys, "compare", folders / "run_a", folders / "mix", "--json")
    data = json.loads(out)
    assert code == 0 and data["by"] == "name" and len(data["entries"]) == 3 and data["entries"][0]["read_from"] == str(folders / "run_a")
    f = tmp_path / "fit.json"
    f.write_text(json.dumps({"dihedrals": {"CT-CT-CT-CT": [1.0, 0.1, 0.2, 0.0]}}), encoding="utf-8")
    code, out, _err = run(capsys, "compare", "CCCCCC", "--overrides", f, "none")
    assert code == 0 and "overrides fit.json" in out and "no overrides" in out and "14 parameters, 1 differs (marked *)." in out
    assert run(capsys, "compare", SILANE)[0] == 2 and run(capsys, "compare", "CCO", "-o", tmp_path / "t.txt")[0] == 2
    assert run(capsys, "compare", "CCO", "--overrides", tmp_path / "none.json")[0] == 2
