"""chem.pubchem_measured (DATA-3): what PubChem's experimental texts say as numbers, and how ``measured`` uses them. No network: the pages
are made here in PubChem's form."""

import csv
import json

import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench import cli
from quantabench.chem import measured as M
from quantabench.chem import pubchem_measured as D
from quantabench.chem import thermoml as T
from quantabench.chem.pubchem import HttpResponse, PubChemClient

HSDB, HMDB, CARDS, LAB = "Hazardous Substances Data Bank (HSDB)", "Human Metabolome Database (HMDB)", \
    "ILO-WHO International Chemical Safety Cards (ICSCs)", "Suuberg Lab, School of Engineering, Brown University"
TOLUENE = "YXFVVABEGXRONW-UHFFFAOYSA-N"


def page(texts, cid=1140, name="Toluene"):
    """PUG View's JSON with ``texts``: (heading, text, database, reference)."""
    refs = list(dict.fromkeys(t[2] for t in texts))
    by = {}
    for h, text, db, ref in texts:
        by.setdefault(h, []).append({"ReferenceNumber": refs.index(db) + 1, **({"Reference": [ref]} if ref else {}),
                                     "Value": {"StringWithMarkup": [{"String": text}]}})
    return {"Record": {"RecordNumber": cid, "RecordTitle": name,
                       "Section": [{"TOCHeading": "Chemical and Physical Properties", "Section": [
                           {"TOCHeading": "Experimental Properties", "Section": [{"TOCHeading": h, "Information": i} for h, i in by.items()]}]}],
                       "Reference": [{"ReferenceNumber": i + 1, "SourceName": n} for i, n in enumerate(refs)]}}


def one(key, text, database=HSDB, reference="Doe J et al; J Chem 1: 1-2 (1990)"):
    p = D.parse(page([(D.HEADINGS[key], text, database, reference)]))
    return D.values(p, key)


@pytest.mark.parametrize(("text", "want"), [
    ("log Kow = 2.73", [2.73]), ("-0.31", [-0.31]), ("Log Kow = 1.46", [1.46]), ("4.00/5.18", [4.00, 5.18]), ("6.14 (LogP)", [6.14]),
    ("log Kow = 4.81 (est)", []), ("log Kow = 2.1 at pH 7.4", []), ("log Kow = >5", []), ("The log Kow is not measurable since it foams 3 times", [])])
def test_log_kow(text, want):
    assert [v.value for v in one("log_kow", text)] == want


@pytest.mark.parametrize(("text", "database", "want", "kelvin"), [
    ("In water, 526 mg/L at 25 °C", HSDB, 526.0, 298.15), ("In water, 1,290 mg/L at 25 °C", HSDB, 1290.0, 298.15),
    ("In water, 2.16X10+4 mg/L at 25 °C", HSDB, 21600.0, 298.15), ("In water, 15,700 mg/L at ambient temperature", HSDB, 15700.0, None),
    ("0.526 mg/mL at 25 °C", HMDB, 526.0, 298.15), ("Solubility in water, g/100ml: 2.17", CARDS, 21700.0, None),
    ("Solubility in water, g/l at 20 °C: 84 (moderate)", CARDS, 84000.0, 293.15), ("In water, 3.7 ug/L at 25 °C", HSDB, 0.0037, 298.15),
    ("less than 1 mg/mL at 64 °F (NTP, 1992)", "CAMEO Chemicals", None, None), ("50 to 100 mg/mL at 66 °F", HMDB, None, None),
    ("In water, miscible /1X10+6 mg/L/ at 25 °C", HSDB, None, None), ("1000.0 mg/mL", HMDB, None, None), ("Soluble in 20 parts ether", HSDB, None, None),
    ("Water solubility of the potassium salt: 570 mg/L in pure water", HSDB, None, None), ("1 g/12 ml benzene", HSDB, None, None)])
def test_solubility_is_in_water_and_a_number(text, database, want, kelvin):
    got = one("water_solubility", text, database)
    assert ([v.value for v in got] == [pytest.approx(want)] and got[0].temperature_K == (kelvin and pytest.approx(kelvin))) if want else got == []


@pytest.mark.parametrize(("text", "want"), [
    ("pKa = 1.30", [1.30]), ("9.99 (at 25 °C)", [9.99]), ("pKa = 14.0 at 25 °C", [14.0]), ("pKa1 = 2.15; pKa2 = 7.20", [2.15]), ("pKa2 = 7.2", []),
    ("pKa = <1.0", []), ("pKa range = -0.5 to 4.2", []), ("pKa = 0.7 (caffeine cation)", []), ("pKa = -0.16", [-0.16])])
def test_pka_is_the_first_one(text, want):
    assert [v.value for v in one("pka", text)] == want


@pytest.mark.parametrize(("text", "kelvin", "kpa"), [
    ("28.4 mm Hg at 25 °C", 298.15, 3.7864), ("7.5 [mm Hg] @1.5 °C", 274.65, 0.99992), ("Vapor pressure, kPa at 25 °C: 3.8", 298.15, 3.8),
    ("3.16X10-2 mm Hg at 25 °C", 298.15, 4.213e-3), ("0.37 ± 0.01 [log Psd at 298.15 K (Pa)]", 298.15, 2.3442e-3),
    ("0.15 [mmHg]", None, None), ("21 mmHg", None, None), ("5 mm Hg at 25 °C (est)", None, None)])
def test_a_vapour_pressure_needs_its_temperature(text, kelvin, kpa):
    got = one("vapor_pressure", text)
    if kpa is None:
        assert got == []
    else:
        assert got[0].temperature_K == pytest.approx(kelvin) and got[0].value == pytest.approx(kpa, rel=1e-3)


def test_a_vapour_pressure_between_two_temperatures():
    p = D.parse(page([("Vapor Pressure", "10 mmHg at 43.5 °F ; 20 mmHg at 65.1 °F; 40 mmHg at 89.2 °F (NTP, 1992)", "CAMEO Chemicals", "NTP. 1992.")]))
    e = D.estimate(p, "vapor_pressure", 298.15)
    assert e.value == pytest.approx(3.78, abs=0.03) and e.sources[0].how == "line"
    assert D.estimate(p, "vapor_pressure", 330.0) is None                               # outside its range
    crc = one("vapor_pressure", "VP: -7 °C at 1 kPa; 29.2 °C at 10 kPa; 78.0 °C at 100 kPa")[0]
    assert len(crc.points) == 3 and crc.points[1] == (pytest.approx(302.35), pytest.approx(10.0))


@pytest.mark.parametrize(("key", "text", "want"), [
    ("boiling_point", "231.1 °F at 760 mmHg (NTP, 1992)", 383.76), ("boiling_point", "110.63 °C @760 [mm Hg]", 383.78),
    ("boiling_point", "192 °C at 736 mm Hg", None), ("boiling_point", "178 °C (sublimes)", None), ("boiling_point", "210-212 °C", 484.15),
    ("melting_point", "-94.9 °C", 178.25), ("melting_point", "171 to 174 °F (NTP, 1992)", 351.21), ("melting_point", "300 °C (decomposes)", None)])
def test_transitions(key, text, want):
    got = one(key, text)
    assert got == [] if want is None else got[0].value == pytest.approx(want, abs=0.02)


def test_copies_count_once_and_a_reference_goes_first():
    p = D.parse(page([("LogP", "log Kow = 2.73", HSDB, "Hansch, C., Leo, A. Exploring QSAR. Washington 1995., p. 29"), ("LogP", "2.73", HMDB, ""),
                      ("LogP", "2.69", CARDS, "")]))
    e = D.estimate(p, "log_kow")
    assert e.value == 2.73 and e.error is None and [s.source for s in e.sources] == ["Hansch 1995 (HSDB), HMDB"] and not e.derived
    bare = D.estimate(D.parse(page([("LogP", "6.3", CARDS, ""), ("LogP", "5.9", HMDB, "")])), "log_kow")
    assert bare.value == pytest.approx(6.1) and bare.error == pytest.approx(0.2) and bare.derived == "no literature reference given"
    assert "2 sources; no literature reference given" in bare.text()


@pytest.mark.parametrize(("text", "want"), [
    ("Sanemasa I et al; Bull Chem Soc Japan 55: 1054-62 (1982)", "Sanemasa 1982"), ("U.S. Coast Guard. 1999. Chemical Hazard", "US Coast Guard 1999"),
    ("PMID:18284146; Goss KU; Environ Sci Technol 42: 456-8 (2008)", "Goss 2008"), ("HANSCH,C ET AL. (1995)", "Hansch 1995"), ("", ""),
    ("J. Chem. Eng. Data 2020, 65, 2332-2342 DOI:10.1021/acs.jced.9b00922", "J. Chem. Eng. Data 2020"), ("https://example.org/page", "")])
def test_short_references(text, want):
    assert D.short_reference(text) == want


# ------------------------------------------------------------------------------------------------ in ``measured``
TEXTS = [("LogP", "log Kow = 2.73", HSDB, "Hansch, C. Exploring QSAR. 1995"), ("Solubility", "In water, 526 mg/L at 25 °C", HSDB, "Sanemasa I; Bull (1982)"),
         ("Vapor Pressure", "28.4 mm Hg at 25 °C", HSDB, "Daubert, T.E. Data. 1989"), ("Vapor Pressure", "0.37 ± 0.01 [log Psd at 310.0 K (Pa)]", LAB, "J Chem 2020"),
         ("Dissociation Constants", "pKa = 1.30", HSDB, "Kutsuna S; Atmos (2008)"), ("Dissociation Constants", "pKa = 2.80", HSDB, "Moody CA; Env (2000)")]


def pubchem(doc, cids=(1140,)):
    asked = []

    def answer(_method, url, _data, _headers, _timeout):
        asked.append(url)
        body = {"IdentifierList": {"CID": list(cids)}} if "/cids/" in url else doc
        return HttpResponse(200, json.dumps(body).encode(), {})

    c = PubChemClient(cache=False, transport=answer, sleep=lambda _s: None)
    c.asked = asked
    return c


class Nothing:
    offline = False

    def measurements(self, inchikey, keys, **_kw):
        return T.Result(inchikey)

    def close(self):
        pass


KEYS = ("vapor_pressure", "log_kow", "water_solubility", "pka")


def test_measured_asks_pubchem_for_what_the_others_lack(monkeypatch):
    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))
    ans = M.look_up("Cc1ccccc1", KEYS, client=Nothing(), pubchem=pubchem(page(TEXTS)))
    rows = {r.key: r for r in M.rows(ans, KEYS)}
    assert list(rows) == list(KEYS) and all(r.articles is None and r.best is r.databases for r in rows.values())
    assert rows["vapor_pressure"].best.value == pytest.approx(3.786, abs=0.001) and rows["water_solubility"].best.text() == "526 mg/L (1 source)"
    assert rows["pka"].best.value == pytest.approx(2.05) and any("lie between 1.3 and 2.8" in n for n in ans.notes)
    assert {m.property for m in ans.records} == set(KEYS) and next(m for m in ans.records if m.property == "log_kow").source == "Hansch 1995"

    class Archive(Nothing):
        def measurements(self, inchikey, keys, **_kw):
            r = T.Result(inchikey)
            r.records = [T.Measurement("vapor_pressure", 3.79, "kPa", 298.15, None, 0.01, "Liquid", "", "", "10.1/x", "2005", "J", "t", "Dias", "toluene")]
            return r

    c = pubchem(page(TEXTS))
    ans = M.look_up("Cc1ccccc1", ("vapor_pressure",), client=Archive(), pubchem=c)
    assert c.asked == [] and M.rows(ans, ("vapor_pressure",))[0].best.sources[0].source == "Dias 2005"      # measured in an article: not asked


def test_nobody_knows_it_or_pubchem_is_away(monkeypatch):
    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))
    ans = M.look_up("Cc1ccccc1", ("log_kow",), client=Nothing(), pubchem=pubchem({}, cids=(0,)))
    assert ans.page is None and M.rows(ans, ("log_kow",)) == []
    ans = M.look_up("Cc1ccccc1", ("log_kow",), client=Nothing())                          # conftest's client: no network
    assert any(n.startswith("no records from PubChem") for n in ans.notes)
    mixes = pubchem(page([("Solubility", "In water, miscible /1X10+6 mg/L/ at 25 °C", HSDB, "Riddick, J.A. 1985")], 702, "Ethanol"))
    ans = M.look_up("CCO", ("water_solubility",), client=Nothing(), pubchem=mixes)
    assert M.rows(ans, ("water_solubility",)) == [] and any("mixes with water" in n for n in ans.notes)


def test_the_command_and_the_table(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))
    monkeypatch.setattr(T, "ThermoMLClient", lambda *a, **k: Nothing())
    monkeypatch.setattr(M, "default_client", lambda: pubchem(page(TEXTS)))
    assert cli.main(["measured", "Cc1ccccc1", "--property", "logkow", "--property", "solubility", "--sources", "-q"]) == 0
    out = capsys.readouterr().out
    assert "databases   2.73 (1 source)" in out and "Sanemasa 1982 (HSDB)" in out and "pubchem.ncbi.nlm.nih.gov/compound/1140" in out
    assert cli.main(["measured", "Cc1ccccc1", "--property", "pka", "--json", "-q"]) == 0
    got = json.loads(capsys.readouterr().out)
    assert got["properties"][0]["databases"]["value"] == pytest.approx(2.05) and got["pubchem"].endswith("Experimental-Properties")
    lst = tmp_path / "in.csv"
    lst.write_text("id,smiles\ntoluene,Cc1ccccc1\n")
    assert cli.main(["measured", "--list", str(lst), "--out", str(tmp_path / "o.csv"), "--property", "log_kow", "--property", "water_solubility", "-q"]) == 0
    row = next(csv.DictReader(open(tmp_path / "o.csv", encoding="utf-8-sig")))
    assert float(row["log_kow"]) == 2.73 and row["log_kow_source"] == "databases" and float(row["water_solubility"]) == 526


@needs_display
def test_the_window_shows_them(monkeypatch):
    from quantabench.gui.measured_dialog import MeasuredDialog

    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))
    _app()
    d = MeasuredDialog()
    try:
        d._keys = list(KEYS)
        d.use_answer(M.look_up("Cc1ccccc1", KEYS, client=Nothing(), pubchem=pubchem(page(TEXTS))))
        got = {d.table.item(r, 0).text(): [d.table.item(r, c).text() for c in range(5, 9)] for r in range(d.table.rowCount())}
        assert got["Solubility in water"] == ["526", "", "1", "from PubChem's records"]
        assert got["First acid dissociation constant (pKa)"][:2] == ["2.05", "0.75"]
        assert "Hansch" in d.sources.item(0, 0).text() or d.sources.rowCount()
    finally:
        d.close()


# ------------------------------------------------------------------------------------------------ beside a computed partition coefficient
def _partition(monkeypatch):
    from quantabench.chem import henry as H
    from quantabench.chem import partition as P

    monkeypatch.setattr(P, "compute", lambda smiles, solvents=(), **kw: P.Partition(
        kw.get("name") or smiles, smiles, {"water": -1.0, "octanol": -5.0 if smiles == "Cc1ccccc1" else -4.5}, formula="C7H8", n_conformers=1))
    monkeypatch.setattr(P, "available", lambda: (True, ""))
    monkeypatch.setattr(H, "look_up", lambda smiles, **_kw: None)
    monkeypatch.setattr(D, "default_client", lambda: pubchem(page(TEXTS)))
    return P


def test_partition_shows_the_measured_log_kow(monkeypatch, capsys):
    P = _partition(monkeypatch)
    mine = P.compute("Cc1ccccc1").log_kow
    assert cli.main(["partition", "Cc1ccccc1", "--measured", "-q"]) == 0
    out = capsys.readouterr().out
    assert f"measured log Kow 2.73 (1 source); the computed one lies {abs(mine - 2.73):.2f}" in out and "Hansch 1995 (HSDB)" in out
    assert cli.main(["partition", "Cc1ccccc1", "--measured", "--json", "-q"]) == 0
    r = json.loads(capsys.readouterr().out)[0]
    assert (r["log_kow_measured"], r["log_kow_measured_n"], r["log_kaw_measured"]) == (2.73, 1, "")
    assert cli.main(["partition", "CCc1ccccc1", "--like", "Cc1ccccc1", "--of", "log_kow", "-q"]) == 0
    got = capsys.readouterr()
    assert "Toluene: measured log Kow 2.73" in got.err and "log Kow from a measured relative" in got.out
    monkeypatch.setattr(D, "default_client", lambda: pubchem({}, cids=(0,)))
    assert cli.main(["partition", "CCO", "--like", "CO", "--of", "log_kow", "-q"]) == 2 and "no measured log Kow" in capsys.readouterr().err


@needs_display
def test_the_partition_window_shows_the_measured_log_kow(monkeypatch):
    from quantabench.gui.partition_dialog import PartitionDialog

    _partition(monkeypatch)
    app = _app()
    d = PartitionDialog()
    try:
        d.smiles.setText("Cc1ccccc1")
        d.measured.setChecked(True)
        d.compute()
        assert _wait(app, lambda: d.result_ is not None and d._stop is None)
        row = next(r for r in range(d.table.rowCount()) if d.table.item(r, 0).text() == "log Kow")
        assert d.table.item(row, 5).text() == "2.73" and "Hansch 1995" in d.table.item(row, 5).toolTip()
        d.rel_smiles.setText("Cc1ccccc1")
        d.rel_key.setCurrentIndex(d.rel_key.findData("log_kow"))
        d.find_btn.click()
        assert _wait(app, lambda: d.find_btn.isEnabled() and d.rel_value.value() != 0)
        assert d.rel_value.value() == pytest.approx(2.73) and "Toluene" in d.status.text()
        d.rel_key.setCurrentIndex(d.rel_key.findData("log_koa"))
        d.find_btn.click()
        assert "log Koa" in d.status.text() and d.find_btn.isEnabled()
    finally:
        d.close()
