"""chem.pka (PKA-1): the groups of a molecule, the lines, relatives, the share that is charged, and the command line. The energies are made
up except in the last test."""

import csv
import json

import pytest

from quantabench import cli
from quantabench.chem import pka as X


def kinds(smiles, only=""):
    mol, _c = X.molecule(smiles)
    return [(i, k.key) for i, k, _o in X.find_sites(mol, only)]


@pytest.mark.parametrize("smiles, want", [
    ("CC(=O)O", ["carboxylic"]), ("OC(=O)C(F)(F)F", ["carboxylic"]), ("Oc1ccccc1", ["phenol"]), ("OCC(F)(F)F", ["alcohol"]), ("CS", ["thiol"]),
    ("NS(=O)(=O)C(F)(F)C(F)(F)F", ["sulfonamide"]), ("OS(=O)(=O)C(F)(F)F", ["sulfonic"]), ("CP(=O)(O)O", ["phosphonic"]),
    ("FC(F)(F)S(=O)(=O)NS(=O)(=O)C(F)(F)F", ["sulfonimide"]), ("CC(C)=NO", ["oxime"]), ("CC(=O)NO", ["hydroxamic"]), ("OOC(C)(C)C", ["peroxy"]),
    ("CCN", ["primary-amine"]), ("CNC", ["secondary-amine"]), ("CN(C)C", ["tertiary-amine"]), ("Nc1ccccc1", ["aniline"]),
    ("c1ccncc1", ["pyridine"]), ("Cn1ccnc1", ["imidazole"]), ("CC(N)=O", []), ("CC#N", []), ("CN(C)C(C)=O", []), ("C[N+](C)(C)C", []),
    ("NCCS(=O)(=O)O", ["sulfonic", "primary-amine"]), ("FC(F)(F)C(F)(F)F", [])])
def test_the_kind_of_each_group(smiles, want):
    assert [k for _i, k in kinds(smiles)] == want


def test_an_ion_is_computed_from_its_neutral_form_and_alike_groups_count_once():
    mol, changed = X.molecule("[O-]C(=O)C(F)(F)F")
    assert changed and X.find_sites(mol)[0][1].key == "carboxylic"
    assert X.molecule("CC[NH3+]")[1] and [k for _i, k in kinds("CC[NH3+]")] == ["primary-amine"]
    assert len(kinds("OC(=O)CC(=O)O")) == 1 and len(kinds("NCCO")) == 2 and kinds("NCCO", "acid") == [(3, "alcohol")]
    for bad in ("not a smiles", "CC(=O)[O-].[Na+]", "C[CH2]"):
        with pytest.raises(X.PkaError):
            X.molecule(bad)


def test_the_other_form_of_each_group():
    from rdkit import Chem

    def other(smiles):
        mol, _c = X.molecule(smiles)
        return [Chem.MolToSmiles(o) for _i, _k, o in X.find_sites(mol)]

    assert other("CC(=O)O") == ["CC(=O)[O-]"] and other("CNC") == ["C[NH2+]C"] and other("c1ccncc1") == ["c1cc[nH+]cc1"]
    assert other("NS(=O)(=O)C") == ["CS([NH-])(=O)=O"] and other("Cn1ccnc1") == ["C[n+]1cc[nH]c1"] or other("Cn1ccnc1") == ["Cn1cc[nH+]c1"]


@pytest.fixture
def made_up(monkeypatch):
    """Energies such that every acid's D is 100 plus its fluorines' help, and every base's 120."""
    from rdkit import Chem

    asked = []

    def losses(mol, sites, name="", *, step=lambda: None, **k):
        asked.append(Chem.MolToSmiles(mol))
        fluor = sum(a.GetSymbol() == "F" for a in mol.GetAtoms())
        for _s in range(len(sites) + 1):
            step()
        return ["a C-F bond broke" if "I" in asked[-1] else 100.0 - 5.0 * fluor if k.acid else 120.0 - 2.0 * fluor for _i, k, _o in sites]

    monkeypatch.setattr(X, "losses", losses)
    monkeypatch.setattr(X, "engine", lambda: "xtb-gfn2")
    line = {"carboxylic": (0.2, -15.0, True), "alcohol": (0.3, -14.0, True), "primary-amine": (0.1, -1.0, False)}
    new = tuple(X.Kind(k.key, k.label, k.smarts, k.acid, *line[k.key][:2], 0.4, 50, 80.0, 105.0, 0.2) if k.key in line else
                X.Kind(k.key, k.label, k.smarts, k.acid, note=k.note) for k in X.KINDS)
    monkeypatch.setattr(X, "KINDS", new)
    monkeypatch.setattr(X, "BY_KEY", {k.key: k for k in new})
    return asked


def test_the_line_and_the_relative(made_up):
    r = X.compute("OC(=O)C(F)(F)F", name="TFA")
    s = r.sites[0]
    assert s.dE_kcal == 85.0 and s.pka == pytest.approx(2.0) and s.error == 0.4 and not s.outside and s.best == s.pka
    r = X.compute("OC(=O)C(F)(F)F", relatives=[("OC(=O)CF", 2.6)])
    s = r.sites[0]
    assert s.relative == pytest.approx(2.6 + 0.2 * (85.0 - 95.0)) and s.best == s.relative and s.best_error == 0.2
    r = X.compute("OC(=O)C(F)(F)F", relatives=[("OC(=O)CF", 2.6), ("CC(=O)O", 4.8)])
    assert r.sites[0].relative == pytest.approx(0.5 * (0.6 + 1.8)) and r.sites[0].relative_error == pytest.approx(0.6)
    with pytest.raises(X.PkaError, match="has none of the groups"):
        X.compute("OC(=O)C(F)(F)F", relatives=[("CCN", 10.6)])
    with pytest.raises(X.PkaError, match="is the pKa of its primary amine"):         # 9.6 of an amino acid is no acid's
        X.compute("CC(=O)O", relatives=[("NCC(=O)O", 9.6)])


def test_groups_sorted_strongest_first_and_kinds_without_a_line(made_up):
    r = X.compute("NCC(F)(F)CO")
    assert [(s.kind, s.acid) for s in r.sites] == [("alcohol", True), ("primary-amine", False)] and r.sites[1].pka == pytest.approx(10.6)
    r = X.compute("OS(=O)(=O)C(F)(F)F")
    assert r.sites[0].best is None and "below 0" in X.shown(r.sites[0]) and "below 0" in "\n".join(X.report(r))
    with pytest.raises(X.PkaError, match="no acid hydrogen and no basic nitrogen"):
        X.compute("CCCC")
    with pytest.raises(X.PkaError, match="no basic nitrogen"):
        X.compute("CC(=O)O", only="base")
    r = X.compute("[O-]C(=O)CC(=O)O")
    assert "computed from the neutral molecule" in r.notes and len(r.sites) == 1


def test_an_ion_that_falls_apart_gets_no_number(made_up):
    s = X.compute("OCCI").sites[0]
    assert s.best is None and "does not hold together: a C-F bond broke" in s.note and X.to_json([X.compute("OCCI")]).count("null") >= 3
    with pytest.raises(X.PkaError, match="bond broke"):
        X.compute("OCC", relatives=[("OCCI", 14.0)])


def test_charged():
    assert X.charged(4.0, 4.0, True) == 0.5 and X.charged(4.0, 7.0, True) == pytest.approx(0.999, abs=1e-4)
    assert X.charged(10.0, 7.0, False) == pytest.approx(0.999, abs=1e-4) and X.charged(-900.0, 7.0, True) == 1.0


def test_the_picture_names_each_group(made_up):
    svg = X.picture(X.compute("NCCC(=O)O"))
    assert svg.startswith("<?xml") and "note" in svg


def test_measured_values_beside_the_computed(made_up, monkeypatch):
    from quantabench.chem import thermoml as T

    asked = []

    def look(smiles, key, *a, **k):
        asked.append((smiles, key))
        return T.Estimate(key, "pKa", 2.35, "", 298.15, None, None, [T.SourceValue(2.35, 0.02, 1, "measured", "King 1951", "", "", "")]) if key == "pka" else None

    monkeypatch.setattr("quantabench.chem.iupac_pka.look_up", look)
    r = X.compute("NCC(=O)O")
    assert X.compare(r) == [] and asked == [("NCC(=O)O", "pka"), ("NCC(=O)O", "pkah")]
    assert X.measured_text(r.sites[0]) == "2.35" and r.sites[1].measured is None and "measured 2.35: King 1951" in "\n".join(X.report(r))
    assert X.rows(r)[0]["measured"] == 2.35


def test_a_measured_value_goes_to_the_group_it_is_for(made_up, monkeypatch):
    monkeypatch.setattr(X, "measured", lambda smiles, acid=True: type("E", (), {"value": -3.1, "sources": []})())
    r = X.compute("OC(=O)CS(=O)(=O)O")                                                  # the sulfonic acid's, though only the other has a line
    X.compare(r)
    assert [(s.kind, s.strong, s.measured is not None) for s in r.sites] == [("sulfonic", True, True), ("carboxylic", False, False)]
    assert r.sites[0].share(1.0) == 1.0 and X.rows(r)[0]["charged_at_pH_7.4"] == 1.0 and "measured -3.10" in "\n".join(X.report(r))
    r = X.compute("OC(=O)CP(=O)(O)O")                                                   # which of the two is the stronger, nobody knows here
    X.compare(r)
    assert [s.kind for s in r.sites] == ["carboxylic", "phosphonic"] and not any(s.measured for s in r.sites) and r.sites[1].share(7.0) is None
    r = X.compute("CP(=O)(O)O")
    X.compare(r)
    assert r.sites[0].best is None and r.sites[0].measured is not None


def test_the_command(made_up, tmp_path, capsys, monkeypatch):
    assert cli.main(["pka", "TFA=OC(=O)C(F)(F)F", "--ph", "2"]) == 0
    text = capsys.readouterr().out
    assert "TFA" in text and "pKa 2.0 ± 0.4" in text and "50 % an anion at pH 2" in text
    out = tmp_path / "t.csv"
    table = tmp_path / "in.csv"
    table.write_text("name,smiles\nacetic acid,CC(=O)O\nhexane,CCCCCC\nethylamine,CCN\n")
    assert cli.main(["pka", "--list", str(table), "--out", str(out)]) == 0
    err = capsys.readouterr().err
    assert "failed: hexane" in err and "Wrote 2 molecules" in err
    rows = list(csv.DictReader(out.open(encoding="utf-8-sig")))
    assert [(r["name"], r["type"], r["pka"]) for r in rows] == [("acetic acid", "acid", "5.0"), ("ethylamine", "base", "11.0")]
    monkeypatch.setattr(X, "measured", lambda smiles, acid=True: type("E", (), {"value": 2.59, "sources": []})())
    assert cli.main(["pka", "OC(=O)C(F)(F)F", "--like", "OC(=O)CF", "--json", "-q"]) == 0
    got = json.loads(capsys.readouterr().out)
    assert got[0]["relatives"][0]["measured"] == 2.59 and got[0]["sites"][0]["best"] == pytest.approx(0.59) and "GFN2" in got[0]["level"]
    assert cli.main(["pka"]) == 2 and cli.main(["pka", "CCCC"]) == 2 and cli.main(["pka", "CC(=O)O", "--like", "zz"]) == 2


@pytest.mark.skipif(not X.available()[0], reason="needs GFN2-xTB")
def test_real_molecules():
    acetic, tfa = X.compute("CC(=O)O").sites[0], X.compute("OC(=O)C(F)(F)F").sites[0]
    assert acetic.pka == pytest.approx(4.76, abs=0.7) and tfa.pka == pytest.approx(0.2, abs=0.8)
    alkoxide = X.compute("OCCC(F)(F)F").sites[0]                                    # from another start it loses HF
    assert alkoxide.pka == pytest.approx(14.5, abs=1.5)
    amine = X.compute("CCN").sites[0]
    assert amine.pka == pytest.approx(10.7, abs=1.5) and not amine.acid
