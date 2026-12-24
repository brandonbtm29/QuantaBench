"""chem.sheet (SHEET-1): one page about a molecule, with made-up recipes; the command line; and one real pKa."""

import json
import re

import pytest

from quantabench import cli
from quantabench.chem import bond_strength as B
from quantabench.chem import measured as M
from quantabench.chem import partition as X
from quantabench.chem import pka as P
from quantabench.chem import sheet as S
from quantabench.chem import thermoml as T

PFBA = "OC(=O)C(F)(F)C(F)(F)C(F)(F)F"
ALL = [p for p in S.PARTS if p != "runs"]


def estimate(key, value, spread, *who, derived=""):
    p = T.PROPERTIES[key]
    return T.Estimate(key, p.label, value, p.unit, 298.15, spread, None, [T.SourceValue(value, None, 1, "measured", w, "", "", "") for w in who], derived)


@pytest.fixture
def recipes(monkeypatch):
    """Every recipe answers at once; ``found`` is what was measured."""
    found = {"pka": estimate("pka", 0.4, 0.3, "Smith 2009", "Jones 2011"), "log_kow": estimate("log_kow", 2.31, None, "HSDB"),
             "density": estimate("density", 1.6451, 0.002, "A 2001", "B 2002", "C 2003", "D 2004", "E 2005")}
    asked = []

    def site(kind, atom, value):
        k = P.BY_KEY[kind]
        return P.Site(atom, "O" if k.acid else "N", kind, k.label, k.acid, "", 0.0, pka=value, error=None if value is None else 0.4, note=k.note if value is None else "")

    def pka(smiles, **k):
        asked.append(("pka", smiles))
        if smiles == "CCCC":
            raise P.PkaError("CCCC: no acid hydrogen and no basic nitrogen of a kind that is known here")
        sites = [site("sulfonic", 0, None)] if "S(=O)" in smiles else [site("carboxylic", 0, 1.4)]
        r = P.Result("x", smiles, sites, "xtb-gfn2")
        return r

    monkeypatch.setattr(P, "compute", pka)
    monkeypatch.setattr(P, "available", lambda: (True, ""))
    monkeypatch.setattr(X, "available", lambda: (True, ""))
    monkeypatch.setattr(X, "compute", lambda smiles, **k: X.Partition("x", smiles, {"water": -4.0, "octanol": -7.0}))
    monkeypatch.setattr(B, "available", lambda level="": (True, ""))
    monkeypatch.setattr(B, "compute", lambda smiles, level, **k: B.Result("x", smiles, level, [
        B.Strength(B.Bond(i, i + 1, f"C{i}-C{i + 1}", 1 + (i == 2), ("[CH3]", "[CH3]")), 80.0 + i, ("[CH3]", "[CH3]")) for i in range(1, 9)]))
    monkeypatch.setattr(B, "picture", lambda r, dark=False: "<svg xmlns='http://www.w3.org/2000/svg' width='10' height='5'></svg>")
    monkeypatch.setattr(M, "look_up", lambda text, keys, **k: M.Answer(text, "KEY", cas="375-22-4", notes=["no handbook values: not installed"]))
    monkeypatch.setattr(M, "rows", lambda ans, keys, kelvin: [M.Row(k, e, None) for k, e in found.items() if k in keys])
    return found, asked


def test_the_page_has_both_numbers_side_by_side(recipes):
    seen = []
    s = S.make(PFBA, ALL, name="PFBA", ph=7.4, progress=lambda i, n, what: seen.append((i, n)))
    assert seen[0] == (0, 5) and seen[-1] == (5, 5)
    facts = dict(s.facts)
    assert facts["Formula"] == "C4HF7O2" and facts["CAS RN"] == "375-22-4" and facts["Fluorine"] == "7 atoms, 62 % of the mass; 1 CF₃, 2 CF₂"
    assert facts["At pH 7.4"].startswith("mostly an anion (100 % ionized")
    pka, kow, dens = s.row("pka:1"), s.row("log_kow"), s.row("density")
    assert (pka.computed, pka.measured, pka.measured_text) == (1.4, 0.4, "0.40 ± 0.30") and "anion at pH 7.4" in pka.note
    assert kow.computed == pytest.approx(3.0 / X.RT_LN10) and kow.measured_text == "2.31" and kow.sources == "HSDB"
    assert dens.computed is None and dens.sources == "A 2001; B 2002; C 2003 and 2 more" and dens.unit == "g/cm³"
    assert s.row("log_d").computed == pytest.approx(kow.computed - 6.0, abs=0.01)
    assert len(s.section(S.BONDS)) == S.N_BONDS and s.section(S.BONDS)[1].label == "C2-C3 (and 1 alike)"
    assert [r.key for r in s.section(S.WATER)][:4] == ["pka:1", "log_kow", "log_d", "log_kaw"]
    kia, fall = s.row("log_kia"), s.row("fall")
    assert kia.computed == pytest.approx(-5.6, abs=0.3) and kia.measured == pytest.approx(-5.77, abs=0.01) and kia.sources.startswith("from surface tensions")
    assert "taken as the ion" in kia.note and fall.text.endswith("/L)") or "/L" in fall.text
    assert set(s.pictures) == {"structure", "pka", "bonds"} and s.notes == ["no handbook values: not installed"]


def test_an_ion_a_strong_acid_and_a_molecule_without_groups(recipes):
    s = S.make("[O-]S(=O)(=O)C(F)(F)F", ["pka", "partition", "measured"])
    assert s.smiles == "O=S(=O)(O)C(F)(F)F" and "about the neutral molecule" in s.notes[0]
    assert S.computed_text(s.row("pka:1")) == "strong acid" and s.row("pka:1").measured == 0.4 and s.row("log_d") is None
    s = S.make("CCCC", ["pka", "partition"])
    assert dict(s.facts)["At pH 7.4"].startswith("neutral") and "Fluorine" not in dict(s.facts) and s.row("log_kow") and "pka" not in s.pictures


def test_what_cannot_run_is_a_line_and_not_the_end(recipes, monkeypatch):
    monkeypatch.setattr(X, "available", lambda: (False, "the xtb at /home/x/bin/xtb was built without CPCM-X"))

    def lost(*a, **k):
        raise RuntimeError("no network\nand more")

    monkeypatch.setattr(M, "look_up", lost)
    s = S.make(PFBA, ["pka", "partition", "measured"])
    assert s.row("pka:1") and s.notes == ["Between air, water and octanol: the xtb was built without CPCM-X", "Measured values: no network"]
    for bad, why in (("", "no molecule"), ("CC.CC", "one molecule at a time")):
        with pytest.raises(ValueError, match=why):
            S.make(bad, ["pka"])
    with pytest.raises(S.SheetError, match="one of pka"):
        S.make(PFBA, ["colour"])


def test_a_name_is_looked_up(recipes):
    s = S.make("perfluorobutanoic acid", ["pka"], lookup=lambda text: {"smiles": PFBA, "cid": 9777})
    assert s.name == "perfluorobutanoic acid" and s.formula == "C4HF7O2"


def test_the_files(recipes, tmp_path):
    s = S.make(PFBA, ALL, name="PFBA <b>|x")
    page, md = S.to_html(s), S.to_markdown(s)
    assert "PFBA &lt;b&gt;|x" in page and page.count("data:image/svg+xml;base64,") == 2 and "<li><li>" not in page and "http" not in re.sub(r"base64,\S+", "", page)
    assert "| Density |  | 1.6451 ± 0.0020 | g/cm³ | measured: A 2001" in md and "\n- pKa: GFN2-xTB" in md
    for name in ("a.html", "a.md", "a.json"):
        S.write(tmp_path / "new" / name, s)
    d = json.loads((tmp_path / "new" / "a.json").read_text(encoding="utf-8"))
    assert d["facts"]["Formula"] == "C4HF7O2" and "pictures" not in d and d["rows"][0]["measured"] == 0.4 and "note" in d["rows"][0]
    with pytest.raises(S.SheetError, match=".html, .md or .json"):
        S.write(tmp_path / "a.docx", s)


def test_the_command(recipes, tmp_path, capsys):
    out = tmp_path / "p.html"
    assert cli.main(["sheet", PFBA, "--name", "PFBA", "--out", str(out), "--with", "pka,measured"]) == 0
    text = capsys.readouterr()
    assert out.is_file() and "PFBA" in text.out and "0.40 ± 0.30" in text.out and "Measured values" in text.err and f"Wrote {out}" in text.out
    assert cli.main(["sheet", PFBA, "--json", "-q", "--with", "all"]) == 0
    assert {r["section"] for r in json.loads(capsys.readouterr().out)["rows"]} == set(S.SECTIONS)
    assert cli.main(["sheet", PFBA, "--with", "colour"]) == 2 and cli.main(["sheet", PFBA, "-q", "--with", "pka", "--out", "x.docx"]) == 2


@pytest.mark.skipif(not P.available()[0], reason="needs GFN2-xTB")
def test_a_real_page():
    s = S.make("[O-]C(=O)C(F)(F)F", ["pka"], name="TFA")
    assert -1.5 < s.row("pka:3").computed < 2.0 and "GFN2-xTB" in s.methods[0]


def _run(folder, smiles, reports, state="done", kelvin=298.15, kind="", **more):
    folder.mkdir(parents=True)
    (folder / "run.json").write_text(json.dumps({"state": state}))
    meta = {"molecule": {"smiles": smiles, "label": "OPLS-AA/PF (FF-1): published"}, "config": {"temperature": kelvin}, **({"kind": kind} if kind else {}), **more}
    (folder / "liquid_setup.json").write_text(json.dumps(meta))
    for name, data in reports.items():
        (folder / name).write_text(json.dumps(data))


def test_finished_md_runs_of_the_molecule(tmp_path):
    from quantabench.md import own_runs as O

    sigma = {"sigma": {"mean_mN_m": 12.0, "sem_mN_m": 0.3}, "bulk": {"density_g_cm3": 1.67, "sem_g_cm3": 0.001}}
    _run(tmp_path / "a" / "r1", "CC(F)(F)F", {"surface_tension.json": sigma})
    _run(tmp_path / "a" / "r2", "FC(F)(F)C", {"surface_tension.json": {**sigma, "sigma": {"mean_mN_m": 13.0, "sem_mN_m": 0.3}},
                                              "transport_properties.json": {"viscosity": {"eta_mPa_s": 0.5, "eta_se": float("nan")}, "diffusion": None}})
    _run(tmp_path / "a" / "going", "CC(F)(F)F", {"surface_tension.json": sigma}, state="running")
    _run(tmp_path / "a" / "hot", "CC(F)(F)F", {"surface_tension.json": sigma}, kelvin=330.0)
    _run(tmp_path / "a" / "film", "CC(F)(F)F", {"surface_tension.json": sigma}, kind="water-slab")
    _run(tmp_path / "a" / "other", "CCC", {"surface_tension.json": sigma})
    _run(tmp_path / "s", "O", {"solvation_energy.json": {"log_kaw": 1.0, "error": 0.1364}}, kind="solvation", solute={"smiles": "CC(F)(F)F"},
         solvent={"water": "tip4p2005"})
    got = O.find(tmp_path, "CC(F)(F)F")
    st = got["surface_tension"]
    assert st.value == 12.5 and st.error == pytest.approx(0.5) and st.text == "OPLS-AA/PF, 2 runs" and got["density"].value == 1.67
    assert got["viscosity"].error is None and got["viscosity"].text == "OPLS-AA/PF, run r2" and got["log_kaw"].error == pytest.approx(0.1, abs=0.001)
    # the acid on the page and its ion in the run
    _run(tmp_path / "f", "O", {"surface_energy.json": {"log_kia": -5.5, "log_kia_error": 0.2, "log_kaw": None}}, kind="water-surface",
         solute={"smiles": "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F"})
    assert O.find(tmp_path, PFBA)["log_kia"].value == -5.5
    assert S.computed_text(S.make(PFBA, ["runs"], runs=tmp_path).row("log_kia_md")) == "-5.50 ± 0.20"
    assert O.find(tmp_path / "none", "CC") == {} == O.find(tmp_path, "not a smiles")
    s = S.make("CC(F)(F)F", ["runs"], runs=tmp_path)
    assert S.computed_text(s.row("surface_tension")) == "12.50 ± 0.50" and "simulated: OPLS-AA/PF, 2 runs" in s.row("density").note
    assert s.row("log_kaw_md").section == S.WATER and "finished MD runs" in s.methods[0]
    assert "no finished MD run" in S.make("CCO", ["runs"], runs=tmp_path).notes[0] and "no folder of runs" in S.make("CCO", ["runs"]).notes[0]
