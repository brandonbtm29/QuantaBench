"""``md.ff_catalog``: a text for every force field, and tables of published values that are the ones a typed molecule gets."""

import functools
from pathlib import Path

import pytest

from quantabench.md import ff_any as A
from quantabench.md import ff_catalog as K
from quantabench.md import ff_compare as C
from quantabench.md import ff_table
from quantabench.md import forcefield as F
from quantabench.md import oplsaa_pf as PF

#: molecules that use every source of oplsaa-pf's tables, ions included
PF_MOLECULES = {
    "isohexane": "CCCC(C)C", "perfluoroisohexane": "FC(F)(F)C(F)(F)C(F)(F)C(F)(C(F)(F)F)C(F)(F)F", "perfluoroneopentane": "FC(F)(F)C(C(F)(F)F)(C(F)(F)F)C(F)(F)F",
    "hexafluorobenzene": "Fc1c(F)c(F)c(F)c(F)c1F", "benzotrifluoride": "FC(F)(F)c1ccccc1", "4-bromotoluene": "Cc1ccc(Br)cc1", "butylbenzene": "CCCCc1ccccc1",
    "2-phenylethanol": "OCCc1ccccc1", "1-fluoropentane": "CCCCCF", "2-fluoro-2-methylbutane": "CCC(C)(C)F", "2-butanol": "CCC(C)O",
    "2-methyl-2-butanol": "CCC(C)(C)O", "trifluoroethanol": "OCC(F)(F)F", "3:1 FTOH": "OCC(F)(F)C(F)(F)C(F)(F)F", "4:2 FTOH": "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "F4H4": "CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "monoglyme": "COCCOC", "dipropyl ether": "CCCOCCC", "HFE-7200": "CCOC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
    "HFE of a branched CF": "COC(F)(C(F)(F)F)C(F)(F)F", "trifluoromethyl methyl ether": "COC(F)(F)F", "perfluorotriglyme": "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)OC(F)(F)F",
    "branched perfluoroether": "FC(F)(F)C(F)(F)C(F)(F)OC(F)(C(F)(F)F)C(F)(F)OC(F)(F)F", "a perfluoroether alcohol": "OCC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F",
    "perfluorobutanesulfonate": "O=S(=O)([O-])C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "triflate": "O=S(=O)([O-])C(F)(F)F", "trifluoroacetate": "O=C([O-])C(F)(F)F",
    "sodium": "[Na+]",
}


def where(source: str) -> str:
    """A source without what a molecule adds: the direction a torsion was read in, and the form LAMMPS gets it in."""
    return source.split("; TRANSFER: ")[0].split("; written as")[0]


def rows_of(tm) -> list[tuple]:
    """(kind, name, numbers, source, status) of every value of a typed molecule."""
    out = []
    for r in C.parameters(C.Entry(tm.name, tm.smiles, tm)):
        c = r.cells[0]
        out.append((r.kind, r.name, c.values, where(c.source), c.status))
    return out


def lookup(values):
    out = {}
    for v in values:
        out.setdefault((v.kind, v.name), []).append(v.cell)
    return out


def check(tm, table, free=()):
    for kind, name, numbers, source, status in rows_of(tm):
        cells = table.get((kind, name))
        assert cells, f"{tm.name}: {kind} {name} is not in the table"
        if (kind, name) in free:
            continue
        hit = [c for c in cells if len(c.values) == len(numbers) and where(c.source) == source]
        assert hit, f"{tm.name}: {kind} {name} has another source: {source} / {[c.source for c in cells]}"
        assert any(c.values == pytest.approx(numbers, abs=2e-5) and c.status == status for c in hit), (tm.name, kind, name, numbers, status, hit)


def test_every_force_field_has_a_text():
    ffs = K.force_fields()
    assert [f.key for f in ffs] == list(F.BACKENDS) == list(K._TEXTS)
    assert all(f.label and f.covers and f.charges and f.checked and f.references for f in ffs)
    assert len({f.label for f in ffs}) == len(ffs)
    role = {f.key: f.role for f in ffs}
    assert role[F.DEFAULT_FF] == "default" and role[F.FALLBACK_FF] == "automatic fallback"
    assert {k for k, r in role.items() if r == "comparison"} == set(F.LIGPARGEN_FFS) and set(role.values()) <= {"default", "automatic fallback", "choice", "comparison"}
    assert {f.key for f in ffs if f.has_table} == {"oplsaa", "oplsaa-pf", "oplsaa-any"}
    assert all("not validated" in f.checked for f in ffs if f.role == "comparison")
    assert {f.key for f in ffs if f.needs} == {"oplsaa-any", *(k for k, b in F.BACKENDS.items() if b.external)}
    assert K.available("oplsaa") == (True, "") and K.available("nothing")[0] is False


def test_the_texts_say_what_docs_methods_says_of_the_liquids():
    text = {f.key: f for f in K.force_fields()}
    pf = text["oplsaa-pf"].checked
    assert "six perfluorinated liquids came out 2 to 14 % above" in pf and "only tested for" not in pf
    assert "Perfluorodiglyme came out 5 % too dense with the published ether torsions" in pf and "refitted ones have not been compared" in pf
    assert "4 to 14 % high in surface tension" in text["oplsaa"].checked        # the same values, so the same liquids
    methods = (Path(__file__).resolve().parents[1] / "docs" / "METHODS.md").read_text(encoding="utf-8")
    assert all(x in methods for x in ("(+2.4 %)", "(+4.6 %)", "(+11.6 %)", "(+4.1 %)", "(+13.5 %)", "(+8.3 %)"))
    assert all("neutral molecules only" in text[k].charges and "ions" not in text[k].charges for k in F.LIGPARGEN_FFS)     # ions are refused with it


def test_the_oplsaa_table_is_what_molecules_get():
    table = lookup(K.table("oplsaa"))
    for smiles in ("CCCC(C)C", "CC(C)(C)C", "C", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "FC(F)(F)F", "Fc1ccccc1", "Fc1ccc(F)c(F)c1", "Fc1c(F)c(F)c(F)c(F)c1F"):
        for fccf in ("gromacs", "wj2001"):
            e = C.type_one(smiles, choice=C.Choice(ff="oplsaa", fccf_torsion=fccf), quick=True)
            assert e.tm is not None, e.error
            check(e.tm, table)


def test_the_oplsaa_pf_table_is_what_molecules_get():
    values = K.table("oplsaa-pf")
    table = lookup(values)
    used = set()
    for name, smiles in PF_MOLECULES.items():
        for ether in ("black2017", "refit2026"):
            e = C.type_one(smiles, name, C.Choice(ff="oplsaa-pf", ether_torsions=ether), quick=True)
            assert e.tm is not None, (name, e.error)
            check(e.tm, table, free={("charge", PF.SILVA_CF2)})
            used |= {(k, n) for k, n, *_ in rows_of(e.tm)}
    assert len(used) > 0.7 * len(table)                                      # most of the table is seen in these molecules
    silva = table["charge", PF.SILVA_CF2]
    assert [c.values for c in silva] == [()] and C.value_text(silva[0]) == "set per molecule"
    own = {v.name for v in values if v.cell.status == A.TRANSFERRED}
    assert "hfe_180" in own and "hfe CT-OS-CF" in own and "CT-CT-CT-OH (CT_4 as CT)" in own and sum(n.startswith("pfe-refit ") for n in own) == len(PF.PFE_REFIT)
    assert all(n.startswith(("hfe", "pfe-refit ")) or "as CT" in n for n in own) and {v.cell.status for v in values} == {A.PUBLISHED, A.TRANSFERRED}


def test_the_general_table_is_what_molecules_get(opls_table):
    values = K.table("oplsaa-any")
    table = lookup(values)
    assert len(values) > 2500 and {v.kind for v in values} == set(C.KINDS)
    for smiles in ("CCOC(C)=O", "CC(C)=O", "CCN(CC)CC", "CC#N", "CCCCOS(=O)(=O)[O-]", "CCCCS(=O)(=O)[O-]", "CCCC"):
        e = C.type_one(smiles, choice=C.Choice(ff="oplsaa-any", charges="published"), quick=True)
        assert e.tm is not None and e.grade == A.GRADE_PUBLISHED, (smiles, e.error, e.grade_why)
        check(e.tm, table)
    names = [(v.kind, v.name) for v in values if v.kind in ("lj", "charge")]
    assert len(names) == len(set(names))                                     # one row per type, whichever of the tables has it
    said = {v.what for v in K.find(values, kinds=["bond"]) if v.name == "CM-HC"}
    assert said == {"alkene carbon - H on a carbon"}                         # foyer's HC is any H on a carbon, not only on an sp3 one


def test_a_table_that_is_not_here(monkeypatch, tmp_path):
    monkeypatch.setenv("QUANTABENCH_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(A, "general", functools.lru_cache(maxsize=1)(A.general.__wrapped__))      # not read yet
    with pytest.raises(ff_table.TableError, match="ff table"):               # nothing is fetched
        K.table("oplsaa-any")
    assert len(K.table("oplsaa-pf")) > 250                                   # needs no file
    with pytest.raises(ValueError, match="no table of the values of gaff2"):
        K.table("gaff2")
    with pytest.raises(ValueError, match="unknown force field"):
        K.table("charmm")


def test_find_takes_a_chemists_words():
    values = K.table("oplsaa-pf")
    assert len(K.find(values)) == len(values)
    ether = K.find(values, "ether O pfe", ["bond"])
    assert [v.name for v in ether] == ["pfe CF-OS"] and ether[0].cell.values == pytest.approx((320.0, 1.36))
    assert {v.name for v in K.find(values, "TRIFLATE", ["lj"])} >= {"clp_CBT", "clp_OTF", "clp_SBT"}
    refit = K.find(values, "transferred refit")
    assert refit and all(v.kind == "dihedral" for v in refit)
    assert K.find(values, "ether banana") == [] and all(v.kind == "charge" for v in K.find(values, kinds=["charge"]))
    assert all(v.what for v in values)
