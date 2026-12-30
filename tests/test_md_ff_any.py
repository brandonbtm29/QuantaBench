"""FF-PIPE: ``--ff oplsaa-any`` (``md.ff_any``, ``md.ff_charges``) and ``quantabench-cli ff``.

Typing of molecules ``oplsaa-pf`` refuses, with every fallback labelled; charges that are neutral and symmetric; a provenance
row with a source for every parameter; identical parameters for what ``oplsaa-pf`` types; the two SDS head groups from CL&P;
and a gas-phase OpenMM minimization. Charges come from MMFF94 here so that the tests need no xtb; the CM5 tests are skipped
without it, the OpenMM one without OpenMM (CI has neither). foyer's table is fetched once (``opls_table``); without internet all but its own tests are
skipped."""

import functools
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from rdkit import Chem

from quantabench import cli
from quantabench.md import bulk as B
from quantabench.md import ff_any as A
from quantabench.md import ff_charges as Q
from quantabench.md import ff_table as T
from quantabench.md import forcefield as F
from quantabench.md import oplsaa as O
from quantabench.md import oplsaa_pf as PF

ROOT = Path(__file__).resolve().parents[1]

#: molecules oplsaa-pf refuses, one or more per class of the census (docs/FORCEFIELDS.md)
REFUSED = {
    "butyl heptafluorobutyrate": "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F",                # ester + CF2 beside the carbonyl
    "1H,1H,5H-octafluoropentyl acetate": "CC(=O)OCC(F)(F)C(F)(F)C(F)(F)C(F)F",      # ester + O-CH2-CF + CHF2 end
    "perfluorotriethylamine": "FC(F)(F)C(F)(F)N(C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)F",
    "1,2-dichlorotetrafluoroethane": "FC(F)(Cl)C(F)(F)Cl",
    "1,1-dichloro-1-fluoropropane": "CCC(F)(Cl)Cl",
    "perfluoro-3-pentanone": "O=C(C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)F",
    "pentafluoropropionic acid": "O=C(O)C(F)(F)C(F)(F)F",
    "tris(2,2,2-trifluoroethyl) phosphate": "O=P(OCC(F)(F)F)(OCC(F)(F)F)OCC(F)(F)F",
    "2-fluoronitrobenzene": "O=[N+]([O-])c1ccccc1F",
    "4-toluenesulfonyl fluoride": "Cc1ccc(S(=O)(=O)F)cc1",
    "1-bromoperfluorobutane": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)Br",
    "3,3-difluoropentane": "CCC(F)(F)CC",
    "2-fluoronaphthalene": "Fc1ccc2ccccc2c1",
    "1H,1H,4H-hexafluoro-1-butanol": "OCC(F)(F)C(F)(F)C(F)F",
    "3,3,3-trifluoropropene": "C=CC(F)(F)F",
    "perfluorobutanenitrile": "N#CC(F)(F)C(F)(F)C(F)(F)F",
}
#: molecules oplsaa-pf types (each family of its recipes)
COVERED = {"hexane": "CCCCCC", "C6F14": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "C6F6": "Fc1c(F)c(F)c(F)c(F)c1F",
           "4-fluorotoluene": "Cc1ccc(F)cc1", "1-fluoroheptane": "CCCCCCCF", "3:1 FTOH": "OCC(F)(F)C(F)(F)C(F)(F)F",
           "F6H4": "CCCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "HFE-7100": "COC(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
           "diethyl ether": "CCOCC", "perfluorodiglyme": "FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F"}
SDS = "CCCCCCCCCCCCOS(=O)(=O)[O-]"
SULFONATE = "CCCCCCCCCCCCS(=O)(=O)[O-]"


def build(smiles: str, name: str = "", **kw):
    kw.setdefault("charges", "mmff")
    return F.type_molecule(smiles, name, A.KEY, ions=True, **kw)


#: the tests that work without foyer's table
NO_TABLE = {"test_the_table_is_fetched_once_checked_and_kept", "test_a_computer_without_internet_takes_the_table_from_a_file",
            "test_the_table_does_not_ship_with_quantabench"}


@pytest.fixture(autouse=True)
def _table(request):
    if request.node.name not in NO_TABLE:
        request.getfixturevalue("opls_table")


@pytest.fixture(scope="module")
def refused(opls_table):
    return {name: build(smi, name) for name, smi in REFUSED.items()}


# --------------------------------------------------------------------------------------------------- the tables
class Transport:
    """Answers with one response, or raises it, and counts the requests."""

    def __init__(self, status=200, body=b"", error=None):
        self.status, self.body, self.error, self.urls = status, body, error, []

    def __call__(self, _method, url, _data, _headers, _timeout):
        self.urls.append(url)
        if self.error:
            raise self.error
        return SimpleNamespace(status=self.status, body=self.body)


def test_the_table_is_fetched_once_checked_and_kept(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("QUANTABENCH_CACHE_DIR", str(tmp_path / "cache"))
    body = b"<ForceField/>"
    monkeypatch.setattr(O, "FOYER_SHA256", hashlib.sha256(body).hexdigest())
    with pytest.raises(T.TableError, match="has not been fetched"):
        T.load(offline=True)
    for bad, said in ((Transport(error=OSError("no route")), "cannot be reached"), (Transport(404), "HTTP 404"), (Transport(body=b"<html>"), "is not foyer's")):
        with pytest.raises(T.TableError, match=said):
            T.load(transport=bad)
        assert not T.path().exists()                                   # nothing half or wrong stays behind
    good, said = Transport(body=body), []
    assert T.load(transport=good, log=said.append) == body and T.load(transport=good) == body
    assert good.urls == [T.URL] and O.FOYER_COMMIT in T.URL and "MIT" in said[0]        # one request, the pinned commit
    T.path().write_bytes(b"damaged")
    assert T.load(transport=good) == body and len(good.urls) == 2       # fetched again


def test_a_computer_without_internet_takes_the_table_from_a_file(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("QUANTABENCH_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(T, "urllib_transport", Transport(error=OSError("no route")))
    monkeypatch.setattr(A, "general", functools.lru_cache(maxsize=1)(A.general.__wrapped__))      # not read yet
    with pytest.raises(F.ForceFieldError, match="ff table --file"):              # typing says what to do
        build("CCC(F)(F)CC")
    wrong = tmp_path / "oplsaa.xml"
    wrong.write_text("<ForceField/>", encoding="utf-8")
    assert cli.main(["ff", "table", "--file", str(wrong)]) == 2 and "is not foyer's" in capsys.readouterr().err


def test_the_table_does_not_ship_with_quantabench():
    pkg = ROOT / "src" / "quantabench"
    assert not [p for p in pkg.rglob("*") if p.is_file() and p.suffix in (".json", ".xml") and "opls_135" in p.read_text(encoding="utf-8", errors="ignore")]


def test_general_table_is_foyers_file_and_every_rule_names_a_known_type():
    raw = T.read(T.load())
    assert O.FOYER_COMMIT in raw["source"]
    g = A.general()
    assert (len(raw["types"]), len(raw["bonds"]), len(raw["angles"]), len(raw["propers"])) == (228, 307, 964, 1089)
    assert len(g["types"]) == 228 and len(g["bonds"]) == 307 and g["dropped"] <= 1
    names = [n for _s, n, _e in A.RULES] + [*A.H_ON.values(), *A.F_ON.values(), *A.H_ON_ELEMENT.values()]
    for n in names:
        assert A.type_record(n).name == n
    assert len(A._compiled()) == len(A.RULES)
    # the shared types say the same in both tables (the general table is not a second opinion on oplsaa-pf's numbers)
    for n, t in g["types"].items():
        if n in PF.TYPES and PF.TYPES[n].charge is not None:
            p = PF.TYPES[n]
            assert (p.epsilon_kcal, p.charge) == pytest.approx((t.epsilon_kcal, t.charge), abs=2e-4), n
            assert p.epsilon_kcal == 0.0 or p.sigma_A == pytest.approx(t.sigma_A, abs=2e-4), n       # no σ matters where ε is 0


def test_sulfate_table_is_neutral_by_groups():
    q = {k: v[3] for k, v in A.SULF_TYPES.items()}
    assert q["clp_SO"] + 3 * q["clp_OS4"] + q["clp_OC4"] + q["clp_CS4"] + 2 * q["clp_HS4"] == pytest.approx(-1.0)
    assert q["clp_SO"] + 3 * q["clp_OS3"] + q["clp_CS3"] + 2 * q["clp_HS3"] == pytest.approx(-1.0)


# --------------------------------------------------------------------------------------------------- typing
def test_types_what_oplsaa_pf_refuses_and_says_what_is_a_fallback(refused):
    for name, tm in refused.items():
        with pytest.raises(F.ForceFieldError):
            F.type_molecule(REFUSED[name], name, "oplsaa-pf")
        tm.check()
        assert tm.forcefield == A.KEY and tm.tier in (A.GRADE_SOME, A.GRADE_MOSTLY), name
        assert tm.options["grade"] == tm.tier and tm.notes[0].startswith("parameter grade: " + tm.tier.upper())
        assert all(math.isfinite(c) for t in (*tm.bond_types.values(), *tm.angle_types.values(), *tm.dihedral_types.values())
                   for c in t.coeffs), name
        assert all(t.coeffs[1] > 0.8 for t in tm.bond_types.values()) and all(60 < t.coeffs[1] <= 180 for t in tm.angle_types.values())
    ester = refused["butyl heptafluorobutyrate"]
    by = dict(zip(range(ester.n_atoms), ester.atom_types))
    assert [by[i] for i in (3, 4, 5, 6, 7)] == ["opls_490", "opls_467", "opls_465", "opls_466", "opls_962"]
    status = ester.options["atom_status"]
    assert status[3] == A.PUBLISHED and status[5] == A.ANALOGY and status[7] == A.ANALOGY and status[13] == A.PUBLISHED
    assert refused["1,1-dichloro-1-fluoropropane"].atom_types[:6] == [
        "opls_135", "opls_136", "opls_960", "opls_956", "opls_151c", "opls_151c"]
    assert refused["perfluorotriethylamine"].tier == A.GRADE_MOSTLY


def test_refuses_what_no_table_can_hold():
    for smi, word in (("C[Si](C)(C)C", "Si"), ("CCO.CCO", "fragments"), ("[CH3]", "radical")):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        with pytest.raises(A.AnyTypingError, match=word):
            A.assign(m)
    with pytest.raises(F.ForceFieldError, match="Si"):
        build("C[Si](C)(C)C")
    with pytest.raises(F.ForceFieldError, match="isocyanide"):
        build("[C-]#[N+]CC")


def test_exact_means_the_environment_the_type_was_published_for():
    def exact(smi: str) -> dict[int, tuple[str, bool]]:
        asg = A.assign(Chem.AddHs(Chem.MolFromSmiles(smi)))
        return {i: (t, e) for i, (t, e) in enumerate(zip(asg.types, asg.exact))}

    assert exact("Cc1ccccc1")[0] == ("opls_148", True) and exact("Cc1ccncc1")[0] == ("opls_148", False)     # a methyl on pyridine
    assert exact("CCCCl")[3] == ("opls_151", True) and exact("CC(Cl)C")[2] == ("opls_151", False)
    assert exact("CCC#N")[2] == ("opls_754", True) and exact("FC(F)(F)C#N")[4] == ("opls_754", False)
    assert exact("C1CC1CO")[0] == ("opls_711", True) and exact("C1CO1")[0][1] is False                      # rings under strain
    assert exact("FC(F)C(F)(F)F")[1] == ("opls_962", False)                                                 # CHF2: no published type


def test_generic_terms_need_a_geometry():
    m = Chem.AddHs(Chem.MolFromSmiles("FC(F)(F)C(F)(F)N(C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)F"))
    m.AddConformer(Chem.Conformer(m.GetNumAtoms()), assignId=True)                       # every atom at the origin
    with pytest.raises(F.ForceFieldError, match="3D conformer"):
        A.type_any(m, charges="mmff")


def test_never_automatic_and_listed():
    assert A.KEY in F.BACKENDS and not F.BACKENDS[A.KEY].external and F.DEFAULT_FF == "oplsaa" and F.FALLBACK_FF == "oplsaa-pf"
    with pytest.raises(F.ForceFieldError, match="default force field refuses"):
        F.type_molecule(REFUSED["1,2-dichlorotetrafluoroethane"])                                   # the default still refuses
    with pytest.raises(F.ForceFieldError, match="oplsaa-any"):
        F.type_molecule("CCCCCC", ff="oplsaa", charges="mmff")             # the charges option belongs to oplsaa-any
    with pytest.raises(F.ForceFieldError, match="choose from"):
        F.type_molecule("CCCCCC", ff=A.KEY, charges="resp")


# --------------------------------------------------------------------------------------------------- charges
def test_charges_are_neutral_and_symmetric(refused):
    for name, tm in refused.items():
        assert float(np.sum(tm.charges)) == pytest.approx(0.0, abs=1e-9), name
        assert tm.options["charges"]["status"] == A.COMPUTED
        mol = Chem.AddHs(Chem.MolFromSmiles(REFUSED[name]))
        cls = np.array(Q.symmetry_classes(mol))
        assert [a.GetSymbol() for a in mol.GetAtoms()] == tm.elements
        for c in np.unique(cls):
            assert np.ptp(tm.charges[cls == c]) < 1e-12, name
    q = refused["perfluorotriethylamine"].charges
    el = refused["perfluorotriethylamine"].elements
    assert len({round(x, 9) for x, e in zip(q, el) if e == "C"}) == 2      # the three CF3 alike, and the three CF2
    assert len({round(x, 9) for x, e in zip(q, el) if e == "F"}) <= 2


def test_symmetry_ignores_how_resonance_is_written():
    m = Chem.AddHs(Chem.MolFromSmiles(SDS))
    cls = Q.symmetry_classes(m)
    o = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O" and a.GetDegree() == 1]
    assert len(o) == 3 and len({cls[i] for i in o}) == 1
    q = Q.symmetrize([0.3, -0.1, -0.25, 0.0], [0, 1, 1, 2], -1)
    assert q.sum() == pytest.approx(-1.0) and q[1] == q[2]
    got = Q.compute(m, "mmff")
    assert got.charges.sum() == pytest.approx(-1.0, abs=1e-9) and np.ptp(got.charges[o]) < 1e-12
    with pytest.raises(Q.ChargeError, match="unknown"):
        Q.compute(m, "am1bcc")
    assert Q.parse_scheme("cm5") == ("cm5", None) and Q.parse_scheme("cm5x1.2") == ("cm5", 1.2) and Q.parse_scheme("gfn2") == ("gfn2", None)
    with pytest.raises(Q.ChargeError, match="between"):
        Q.parse_scheme("cm5x9")
    assert A.charge_choice("auto") == "auto" and A.charge_choice("cm5x0.8") == "cm5x0.8"


def test_published_charges_when_every_atom_has_one():
    tm = build("CCOC(C)=O", "ethyl acetate", charges="auto")               # OPLS-AA's own ester model: nothing to compute
    assert tm.tier == A.GRADE_PUBLISHED and tm.options["charges"]["status"] == A.PUBLISHED
    assert dict(zip(tm.atom_types, tm.charges))["opls_465"] == 0.51 and tm.net_charge == pytest.approx(0.0, abs=1e-9)
    assert any("doi:10.1002/jcc.1092" in r for r in tm.references)
    with pytest.raises(F.ForceFieldError, match="typed by analogy"):
        build(REFUSED["butyl heptafluorobutyrate"], charges="published")
    forced = build("CCOC(C)=O", charges="mmff")                            # on request: computed, and graded down for it
    assert forced.tier == A.GRADE_SOME and forced.options["charges"]["why"] == "asked for"
    assert forced.atom_types == tm.atom_types and forced.dihedral_types.keys() == tm.dihedral_types.keys()


def test_cm5_table_is_read_from_xtbs_log():
    log = ("\n  Mulliken/CM5 charges         n(s)   n(p)   n(d)\n     1C     0.17539  0.05584   0.977  2.848  0.000\n"
           "     2O    -0.38815 -0.46872   1.696  4.692  0.000\n    10Cl    0.05510  0.11637   0.945  0.000  0.000\n\nWiberg/Mayer\n")
    assert Q.parse_cm5(log, 3).tolist() == [0.05584, -0.46872, 0.11637]
    with pytest.raises(Q.ChargeError, match="3 rows"):
        Q.parse_cm5(log, 4)
    with pytest.raises(Q.ChargeError, match="GFN1"):
        Q.parse_cm5("no table", 3)


def test_cm5_charges_from_xtb():
    if not Q.xtb_available()[0]:
        pytest.skip("xtb not installed")
    tm = build(REFUSED["1,1-dichloro-1-fluoropropane"], "DCFP", charges="cm5")
    assert tm.options["charges"]["scheme"] == "cm5" and f"{Q.CM5_XTB_SCALE:g} x CM5 (GFN1-xTB" in tm.options["charges"]["label"]
    assert Q.CM5_XTB_SCALE == 0.65 and Q.CM5_PAPER_SCALE == 1.2            # the scale is a calibration: scripts/check_charge_scale.py
    assert tm.options["geometry"] == "GFN1-xTB" and tm.net_charge == pytest.approx(0.0, abs=1e-9)
    q = dict(zip(tm.elements, tm.charges))
    assert q["F"] < -0.1 and q["Cl"] < 0 and tm.charges[4] == tm.charges[5] and len({round(x, 9) for x in tm.charges[6:9]}) == 1
    assert any("doi:10.1021/ct200866d" in r for r in tm.references) and any("not validated" in n for n in tm.notes)
    assert any("not the published 1.2" in n for n in tm.notes)
    auto = build(REFUSED["1,1-dichloro-1-fluoropropane"], charges="auto")                      # auto picks CM5 when xtb is there
    assert auto.charges == pytest.approx(tm.charges, abs=1e-6)
    paper = build(REFUSED["1,1-dichloro-1-fluoropropane"], charges="cm5x1.2")                  # another scale on request, and said in the label
    assert paper.options["charges"]["label"].startswith("1.2 x CM5") and paper.charges == pytest.approx(tm.charges * 1.2 / 0.65, abs=1e-6)
    gfn2 = build(REFUSED["1,1-dichloro-1-fluoropropane"], charges="gfn2")
    assert gfn2.options["geometry"] == "GFN2-xTB" and gfn2.options["charges"]["scheme"] == "gfn2" and "GFN2-xTB Mulliken" in gfn2.options["charges"]["label"]
    ion = Q.compute(F.prepare_molecule("CCS(=O)(=O)[O-]"), "cm5")
    assert ion.label.startswith("1 x CM5") and ion.charges.sum() == pytest.approx(-1.0, abs=1e-9)


# ------------------------------------------------------------------------------------------------ provenance
def test_every_parameter_has_a_source_and_a_status(refused):
    statuses = {A.PUBLISHED, A.TRANSFERRED, A.ANALOGY, A.GENERIC, A.COMPUTED}
    for name, tm in refused.items():
        rows = A.provenance(tm)
        assert all(r["source"].strip() and r["status"] in statuses and r["count"] > 0 for r in rows), name
        for r in rows:
            if r["status"] == A.ANALOGY:
                assert A.MARK_ANALOGY in r["source"], (name, r)
            if r["status"] == A.GENERIC:
                assert A.MARK_GENERIC in r["source"], (name, r)
            if r["status"] == A.COMPUTED:
                assert r["kind"] == "charge" and "MMFF94" in r["source"]
        s = A.summary(tm)
        assert sum(s["lj"].values()) == tm.n_atoms == sum(s["charge"].values())
        assert sum(s["bond"].values()) == len(tm.bonds) and sum(s["angle"].values()) == len(tm.angles)
        assert sum(s["dihedral"].values()) == len(tm.dihedrals)
        assert sum(s.get("improper", {}).values()) == len(tm.impropers)
        named = {r["name"] for r in rows if r["kind"] == "dihedral"}
        assert named == set(tm.dihedral_types) == {d[4] for d in tm.dihedrals}
        text = A.report(tm)
        assert f"Parameter grade: {tm.tier.upper()}" in text and "## Every parameter" in text
    counts = A.summary(refused["butyl heptafluorobutyrate"])
    assert counts["dihedral"][A.GENERIC] > 0 and counts["lj"] == {A.PUBLISHED: 22, A.ANALOGY: 4}


def test_grade_follows_the_share_of_fallbacks():
    tm = build("CCOC(C)=O", charges="auto")
    assert A.grade(tm)[0] == A.GRADE_PUBLISHED
    lbl = next(iter(tm.dihedral_types))
    assert tm.label.startswith("OPLS-AA/any with published parameters only: ") and "not that they were checked" in A.grade_lines(tm)[1]
    tm.dihedral_types[lbl].source = f"{A.MARK_GENERIC} torsion (test)"
    assert A.grade(tm)[0] == A.GRADE_SOME and A.status_of(tm.dihedral_types[lbl].source) == A.GENERIC
    for t in (*tm.bond_types.values(), *tm.angle_types.values(), *tm.dihedral_types.values()):
        t.source = f"{A.MARK_ANALOGY} (test)"
    assert A.grade(tm)[0] == A.GRADE_MOSTLY
    assert A.grade_lines(F.type_molecule("CCCCCC", ff="oplsaa")) == []            # other force fields: no grade line


# ------------------------------------------------------------------------------------------------ regression
@pytest.mark.parametrize("name", list(COVERED))
def test_identical_to_oplsaa_pf_where_it_types(name):
    smi = COVERED[name]
    mol = F.prepare_molecule(smi)
    pf = F.type_molecule(smi, name, "oplsaa-pf", mol=mol)
    new = F.type_molecule(smi, name, A.KEY, mol=mol)
    # the 1H,1H-alcohols' borrowed torsion, the hydrofluoroethers' fitted ones and the perfluoroethers' refitted ones (the default,
    # FF-1g) are not published values, and the grade says so
    want = A.GRADE_SOME if pf.tier == "transferred" else A.GRADE_PUBLISHED
    assert new.forcefield == A.KEY and new.tier == want and new.options["oplsaa_pf_tier"] == pf.tier
    assert (name in ("3:1 FTOH", "HFE-7100", "perfluorodiglyme")) == (want == A.GRADE_SOME) and new.label.startswith(A.HEADS[want] + ": ")
    assert (A.TRANSFERRED in {r["status"] for r in A.provenance(new)}) == (want == A.GRADE_SOME)
    assert new.atom_types == pf.atom_types and new.charges.tolist() == pf.charges.tolist()
    assert new.bonds == pf.bonds and new.angles == pf.angles and new.dihedrals == pf.dihedrals and new.impropers == pf.impropers
    for kind in ("lj_types", "bond_types", "angle_types", "dihedral_types", "improper_types"):
        a, b = getattr(new, kind), getattr(pf, kind)
        assert list(a) == list(b), (name, kind)
        for k in a:
            assert a[k] == b[k], (name, kind, k)
    assert new.styles == pf.styles and new.special_lj == pf.special_lj and new.mixing == pf.mixing
    assert A.summary(new)["charge"] == {A.PUBLISHED: new.n_atoms}


def test_fccf_option_reaches_the_new_route():
    a = build(COVERED["C6F14"], charges="auto", fccf_torsion="wj2001")
    assert a.options["fccf_torsion"] == "wj2001" and "F-CT-CT-F W&J 2001" in a.dihedral_types


# ---------------------------------------------------------------------------------------------- SDS head groups
@pytest.mark.parametrize(("smiles", "head"), [(SDS, ["clp_CS4", "clp_OC4", "clp_SO", "clp_OS4", "clp_OS4", "clp_OS4"]),
                                              (SULFONATE, ["clp_CS3", "clp_SO", "clp_OS3", "clp_OS3", "clp_OS3"])])
def test_alkyl_sulfate_and_sulfonate_anions_from_clp(smiles, head):
    for ff in ("oplsaa-pf", None):
        with pytest.raises(F.ForceFieldError):
            F.type_molecule(smiles, ff=ff, ions=True)
    tm = F.type_molecule(smiles, "anion", A.KEY, ions=True)
    tm.check()
    assert tm.formal_charge == -1 and tm.net_charge == pytest.approx(-1.0, abs=1e-9)
    assert tm.tier == A.GRADE_PUBLISHED and tm.options["charges"]["status"] == A.PUBLISHED
    assert tm.atom_types[11:11 + len(head)] == head and tm.atom_types[0] == "opls_135" and tm.atom_types[10] == "opls_136"
    rows = [r for r in A.provenance(tm) if r["name"].startswith("clp")]
    assert rows and all("CL&P il.ff line" in r["source"] and "10.1021/jp800281e" in r["source"] for r in rows)
    assert "clp OS-SO" in tm.bond_types and tm.bond_types["clp OS-SO"].coeffs == pytest.approx([5331.0 / 2 / 4.184, 1.455])
    assert any("jp800281e" in r for r in tm.references)
    assert any("jp410689m" in n and "Na-O" in n for n in tm.notes)                  # published numbers, and a known weakness
    with pytest.raises(F.ForceFieldError, match="pure liquid of ions"):
        F.type_molecule(smiles, ff=A.KEY)


def test_the_film_recipe_takes_the_sds_anion():
    from quantabench.md import water_slab as WS

    film = WS.type_film(SDS, "dodecyl sulfate", A.KEY)
    assert film.formal_charge == -1 and film.tier == A.GRADE_PUBLISHED
    with pytest.raises(F.ForceFieldError):
        WS.type_film(SDS, "dodecyl sulfate")                               # the film's default force field still refuses
    oil = build(REFUSED["1,1-dichloro-1-fluoropropane"], "oil")            # a second component's grade is not lost in a report
    meta = {"molecule": film.to_dict(), "components": [{"molecule": film.to_dict()}, {"molecule": oil.to_dict()}]}
    assert F.run_label(meta) == f"{film.label}; oil: {oil.label}"
    assert F.run_label({"molecule": {"label": "OPLS-AA"}, "components": [{"molecule": {"label": "OPLS-AA", "forcefield": "oplsaa"}}]}) == "OPLS-AA"


# -------------------------------------------------------------------------------------------- torsions to fit
def test_torsions_to_fit_are_ranked_and_come_back_through_overrides(refused, tmp_path):
    tm = refused["butyl heptafluorobutyrate"]
    fits = A.torsions_to_fit(tm)
    assert [r["rank"] for r in fits] == list(range(1, len(fits) + 1))
    first = fits[0]
    assert sorted(first["bond_types"]) == ["opls_465", "opls_962"] and first["status"] == A.GENERIC and not first["in_ring"]
    assert first["heavy_atoms_moved"] >= max(r["heavy_atoms_moved"] for r in fits if r["status"] == A.GENERIC)
    assert all(a["status"] == A.GENERIC or b["status"] != A.GENERIC for a, b in zip(fits, fits[1:]))    # generic ones first
    assert A.torsions_to_fit(build("CCCCCC", charges="auto")) == []
    ring = A.torsions_to_fit(refused["4-toluenesulfonyl fluoride"])
    assert any(r["in_ring"] for r in ring) and not ring[0]["in_ring"]                   # the S-C bond before the ring's own
    tpl = A.overrides_template(tm)
    assert set(tpl["dihedrals"]) == {lbl for r in fits for lbl in r["labels"]}
    same = build(REFUSED["butyl heptafluorobutyrate"], overrides=tpl)                      # the template changes nothing,
    assert all(same.dihedral_types[k].coeffs == pytest.approx(tm.dihedral_types[k].coeffs, abs=1e-4) for k in tm.dihedral_types)
    assert A.summary(same) == A.summary(tm) and A.grade(same) == A.grade(tm)                # the grade included
    label = next(lbl for lbl, st in first["labels"].items() if st == A.GENERIC)
    fitted = build(REFUSED["butyl heptafluorobutyrate"], overrides={"source": "scan (test)", "dihedrals": {label: [0.1, 0.2, 0.3, 0.0]}})
    assert fitted.dihedral_types[label].coeffs == [0.1, 0.2, 0.3, 0.0] and f"dihedral {label}" in fitted.overrides
    assert A.term_status(fitted, "dihedral", label) == A.OVERRIDDEN and "replaced by the user's overrides" in fitted.recipe
    assert label not in {lbl for r in A.torsions_to_fit(fitted) for lbl in r["labels"]}      # done, so no longer on the list
    assert fitted.tier == A.GRADE_SOME and fitted.label.startswith(A.HEADS[A.GRADE_SOME] + ": ") and "overridden (scan (test))" in fitted.label
    assert sum(n.startswith("parameter grade: ") for n in fitted.notes) == 1
    pub = build("CCOC(C)=O", charges="auto", overrides={"source": "test", "lj": {"opls_465": {"epsilon": 0.2}}})
    assert pub.tier == A.GRADE_SOME and A.summary(pub)["lj"][A.OVERRIDDEN] == 1               # published no longer
    files = A.write_folder(tm, tmp_path / "out")
    assert {f.name for f in files} == {"ff_report.md", "ff_provenance.json", "molecule.json", "torsions_to_fit.json", "overrides_template.json"}
    back = F.TypedMolecule.from_dict(json.loads((tmp_path / "out" / "molecule.json").read_text(encoding="utf-8")))
    assert back.tier == tm.tier and A.grade(back) == A.grade(tm) and back.options["atom_status"] == tm.options["atom_status"]
    prov = json.loads((tmp_path / "out" / "ff_provenance.json").read_text(encoding="utf-8"))
    assert prov["grade"] == tm.tier and all(p["source"] for p in prov["parameters"])


# ------------------------------------------------------------------------------------------------------- CLI
def test_cli_build_and_report(tmp_path, capsys):
    from quantabench.cli import main

    out = tmp_path / "cfc"
    assert main(["ff", "build", REFUSED["1,2-dichlorotetrafluoroethane"], "--name", "CFC-114", "--charges", "mmff", "-o", str(out)]) == 0
    text = capsys.readouterr().out
    assert "PARAMETER GRADE: " in text and "Wrote ff_report.md" in text and "--ff oplsaa-any" in text
    assert (out / "ff_report.md").read_text(encoding="utf-8").startswith("# Force field report: CFC-114")
    assert main(["ff", "build", "CCOC(C)=O", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["grade"] == A.GRADE_PUBLISHED and data["torsions_to_fit"] == [] and data["files"] == []
    assert main(["ff", "report", str(out)]) == 0
    assert "## Torsions to fit" in capsys.readouterr().out
    assert main(["ff", "build", "C[Si](C)(C)C", "--charges", "mmff"]) == 2
    assert "Refused: oplsaa-any" in capsys.readouterr().err
    assert main(["ff", "report", str(tmp_path)]) == 2


@pytest.mark.parametrize("ff", ["oplsaa-pf", A.KEY])
def test_overridden_charges_are_called_that_everywhere(tmp_path, capsys, ff):
    over = tmp_path / "q.json"
    over.write_text(json.dumps({"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}, "source": "made up"}), encoding="utf-8")
    tm = F.type_molecule("CCCF", "1-fluoropropane", ff, overrides=json.loads(over.read_text(encoding="utf-8")))
    assert "- Charges: the user's overrides (overridden)." in A.report(tm) and "the charges are the user's overrides" in A.grade(tm)[1]
    assert {r["status"] for r in A.provenance(tm) if r["kind"] == "charge"} == {A.OVERRIDDEN}
    assert "- Charges: the" in (plain := A.report(F.type_molecule("CCCF", "", ff))) and "(published). They sum to" in plain
    if ff == A.KEY:
        assert cli.main(["ff", "build", "CCCF", "--overrides", str(over)]) == 0
        assert "Charges: the user's overrides (overridden)" in capsys.readouterr().out


def test_cli_resolves_a_file(tmp_path):
    from quantabench import cli_ff

    f = tmp_path / "one.smi"
    f.write_text("CCC(F)(Cl)Cl DCFP\n", encoding="utf-8")
    smi, _name = cli_ff.resolve(str(f))
    assert Chem.CanonSmiles(smi) == Chem.CanonSmiles("CCC(F)(Cl)Cl") and cli_ff.resolve("CCO") == ("CCO", "")


# ------------------------------------------------------------------------------------- the grade travels on
def _bulk(tm, out, **kw):
    return B.write_bulk_liquid(tm, out, B.BulkLiquidConfig(packing="lattice", **kw), density_estimate=1.2)


def test_run_folder_readme_params_check_and_methods_repeat_the_grade(refused, tmp_path):
    from quantabench.md import preflight as P
    from quantabench.md import write_up as W

    tm = refused["1,1-dichloro-1-fluoropropane"]
    s = _bulk(tm, tmp_path / "b", engine="lammps")
    readme = (s.out_dir / "README.txt").read_text(encoding="utf-8")
    assert f"Parameter grade: {tm.tier.upper()}" in readme and "not" in readme and "validated force field" in readme
    assert tm.label in readme and tm.label.startswith(A.HEADS[tm.tier])        # every report of a result prints the label
    assert F.run_label(json.loads((s.out_dir / "liquid_setup.json").read_text(encoding="utf-8"))) == tm.label
    assert f"# Parameter grade: {tm.tier.upper()}" in (s.out_dir / "ff.params").read_text(encoding="utf-8")
    meta = json.loads((s.out_dir / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["molecule"]["tier"] == tm.tier and meta["molecule"]["options"]["grade"] == tm.tier
    found = P._guessed(SimpleNamespace(molecules=[(meta["molecule"], 1)]))
    assert any(f.severity == "warning" and "parameter grade" in f.message and "not a validated force field" in f.message for f in found)
    fine = P._guessed(SimpleNamespace(molecules=[(build("CCOC(C)=O", charges="auto").to_dict(), 1)]))
    assert not any("parameter grade" in f.message for f in fine)
    facts = [SimpleNamespace(molecule=meta["molecule"], smiles=tm.smiles, name="DCFP")]
    sentence = W._fallback_sentence(facts)
    assert "not every parameter is a published value" in sentence and "has not been validated" in sentence and "MMFF94" in sentence
    assert W._field_name(facts[0]) == A.HEADS[tm.tier]
    assert W._fallback_sentence([SimpleNamespace(molecule=F.type_molecule("CCCCCC").to_dict(), smiles="CCCCCC", name="hexane")]) == ""


@pytest.mark.parametrize("name", ["butyl heptafluorobutyrate", "perfluorotriethylamine", "1,2-dichlorotetrafluoroethane",
                                  "tris(2,2,2-trifluoroethyl) phosphate",
                                  "2-fluoronitrobenzene", "perfluoro-3-pentanone"])
def test_gas_phase_openmm_minimization(refused, tmp_path, name):
    mm = pytest.importorskip("openmm")
    from openmm import unit

    from quantabench.md import openmm_engine as OE

    s = _bulk(refused[name], tmp_path / "g", engine="openmm", gas_copies=1)
    model = OE.load_model(s.out_dir / "gas.data", s.out_dir / "ff.params")
    system = OE.build_system(model, OE.physics_from_setup(OE.read_setup(s.out_dir), "gas"))
    ctx = OE.make_context(system, mm.VerletIntegrator(0.001), "Reference")
    OE.set_state(ctx, model, velocities=False)
    e0 = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    mm.LocalEnergyMinimizer.minimize(ctx, 10.0, 500)
    st = ctx.getState(getEnergy=True, getForces=True, getPositions=True)
    e1 = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    forces = st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    assert math.isfinite(e0) and math.isfinite(e1) and e1 <= e0 + 1e-6
    assert np.all(np.isfinite(forces)) and float(np.abs(forces).max()) < 5e3
    pos = st.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    lengths = [float(np.linalg.norm(pos[i] - pos[j])) for i, j, _t in model.bonds]
    assert 0.9 < min(lengths) and max(lengths) < 2.2                  # the molecule held together


# ----------------------------------------------------------------------------------------------- the census
def test_census_groups_and_greedy_order():
    from quantabench.md import ff_census as C

    typed, refused = C.census(["CCCCCC", REFUSED["butyl heptafluorobutyrate"], REFUSED["1,2-dichlorotetrafluoroethane"], SDS, "C[Si](C)(C)C(F)(F)F"])
    assert typed == 1 and [i for i, _g, _w in refused] == [1, 2, 3, 4]
    groups = {i: g for i, g, _w in refused}
    assert groups[1] == ["carboxylic ester -C(=O)O-", "fluorinated carbon beside a carbonyl (CFn-C=O)"]
    assert groups[2] == ["C-Cl on an sp3 carbon (chlorofluoroalkane)"]
    assert groups[3] == ["sulfate ester anion R-O-SO3- (alkyl sulfate)"] and groups[4] == ["silane or siloxane Si"]
    order = C.greedy([frozenset("ab"), frozenset("ab"), frozenset("c"), frozenset("ad")])
    assert order[0] == ("c", 1, 1) and order[-1][2] == 4 and [n for _g, n, _t in order] == [1, 0, 2, 1]
