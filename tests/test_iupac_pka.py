"""chem.iupac_pka (DATA-4): IUPAC's digitized pKa table into values at a temperature, and in ``measured``. No network: a few rows made in the
table's form."""

import csv
import json

import pytest
from test_pubchem_measured import Nothing, page, pubchem

from quantabench import cli
from quantabench.chem import iupac_pka as I
from quantabench.chem import measured as M
from quantabench.chem import thermoml as T
from quantabench.chem.pubchem import HttpResponse

HEAD = ("unique_ID,SMILES,InChI,pka_type,pka_value,T,remarks,method,assessment,ref,ref_remarks,entry_remarks,original_IUPAC_names,name_contributors,"
        "num_name_contributors,original_IUPAC_nicknames,source,pressure,acidity_label,original_T,cosolvent")
ACETIC, AMINE = "InChI=1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)", "InChI=1S/CH5N/c1-2/h2H2,1H3"
TFE = "InChI=1S/C2H4F3N/c3-2(4,5)1-6/h1,6H2"
REFS = ("code,perrin_source,perrin_supp_source,serjeant_source\n"
        'K1,"D. H. Everett and W. F. K. Wynne-Jones, Proc. Roy. Soc. (London) A177, 499 (1941).",,"H.S. Harned and R.W. Ehlers, J. Am. Chem. Soc. 55, 652 (1933)."\n'
        'K2,"H. S. Harned and B. B. Owen, J. Am. Chem. Soc. 52, 5079 (1930)",,"R. P. Bell, Trans. 1 (1951)"\n')


def row(inchi, kind, value, t="25", grade="Reliable", ref="K1", book="serjeant", cosolvent="", pressure="", remarks=""):
    return f'x,{"CC(=O)O" if inchi == ACETIC else ""},"{inchi}",{kind},{value},{t},"{remarks}",E,{grade},{ref},,,,,,,{book},{pressure},AH,,{cosolvent}'


ROWS = [row(ACETIC, "pKa1", 4.756), row(ACETIC, "pKa1", 4.80, "50"), row(ACETIC, "pKa1", 4.76, "20"), row(ACETIC, "pKa1", 4.6, grade="Uncertain", ref="K2"),
        row(ACETIC, "pKa1", 5.5, ref="K2", cosolvent="50% ethanol"), row(ACETIC, "pKa1", 4.1, ref="K2", pressure="2000 (bar)"), row(ACETIC, "pKa1", "<9"),
        row(ACETIC, "pK(excited)", -11), row(AMINE, "pKaH1", 11.13, "10", book="perrin"), row(AMINE, "pKaH1", 10.61, "30", book="perrin"),
        row(AMINE, "pKaH1", 10.657, "25", book="perrin", ref="K2", remarks="I=0.03 to 1.5"), row(TFE, "pKb1", 8.3, "not_stated", "Uncertain", book="perrin")]


@pytest.fixture(scope="module")
def table():
    return I.Table("\n".join([HEAD, *ROWS]), REFS)


def test_values_and_what_is_left_out(table):
    e = I.look_up("CC(=O)O", "pka", table=table)
    assert e.value == pytest.approx(4.756) and e.uncertainty == 0.005 and [s.source for s in e.sources] == ["Harned 1933"]       # the best grade alone
    assert e.sources[0].method.startswith("Reliable") and "Serjeant and Dempsey 1979" in e.sources[0].method
    assert table.smiles["QTBSBXVTEAMEQO-UHFFFAOYSA-N"] == "CC(=O)O" and len(table) == 3
    assert len(table.rows("QTBSBXVTEAMEQO-UHFFFAOYSA-N")) == 4                               # no mixed solvent, pressure, bound or excited state
    assert I.look_up("CC(=O)O", "pkah", table=table) is None and I.look_up("CCCC", "pka", table=table) is None


def test_the_temperature(table):
    assert I.look_up("CC(=O)O", "pka", 310.65, table=table).value == pytest.approx(4.778) and \
        I.look_up("CC(=O)O", "pka", 310.65, table=table).sources[0].how == "line"
    assert I.look_up("CC(=O)O", "pka", 360.0, table=table) is None
    e = I.look_up("CN", "pkah", table=table)                                                 # one article at 25 °C, one between 10 and 30
    assert [round(s.value, 3) for s in e.sources] == [10.657, 10.74] and [s.how for s in e.sources] == ["measured", "line"]
    assert e.value == pytest.approx(10.698, abs=1e-3) and e.spread == pytest.approx(0.0415)


def test_a_base_constant_becomes_the_conjugate_acids(table):
    e = I.look_up("NCC(F)(F)F", "pkah", table=table)
    assert e.value == pytest.approx(5.695) and e.derived == "from pKb" and "from pKb" in e.text()


def test_the_files_are_fetched_once(tmp_path):
    asked = []

    def answer(_method, url, _data, _headers, _timeout):
        asked.append(url)
        return HttpResponse(200, (REFS if "reference" in url else "\n".join([HEAD, *ROWS])).encode(), {})

    with pytest.raises(I.IupacError, match="offline"):
        I.load(tmp_path / "x", offline=True, transport=answer)
    said = []
    assert len(I.load(tmp_path / "x", transport=answer, log=said.append)) == 3 and len(asked) == 2 and I.COMMIT in asked[0] and "CC BY-NC" in said[0]
    assert len(I.load(tmp_path / "x", offline=True, transport=answer)) == 3 and len(asked) == 2
    with pytest.raises(I.IupacError, match="HTTP 404"):
        I.load(tmp_path / "y", transport=lambda *a: HttpResponse(404, b"", {}))
    with pytest.raises(I.IupacError, match="does not look"):
        I.Table("a,b\n1,2\n")


def test_measured_asks_iupac_first(table, monkeypatch, capsys):
    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))
    texts = [("Dissociation Constants", "pKa = 1.30", "HSDB (HSDB)", "Kutsuna S; Atmos (2008)")]
    c = pubchem(page(texts))
    ans = M.look_up("CC(=O)O", ("pka", "pkah"), client=Nothing(), pubchem=c, pkas=table)
    (r,) = M.rows(ans, ("pka", "pkah"))
    assert r.best is r.articles and r.best.value == pytest.approx(4.756) and c.asked == []          # PubChem is not needed
    ans = M.look_up("OC(=O)C(F)(F)C(F)(F)F", ("pka",), client=Nothing(), pubchem=pubchem(page(texts)), pkas=table)
    (r,) = M.rows(ans, ("pka",))
    assert r.best is r.databases and r.best.value == 1.30
    monkeypatch.setattr(I, "load", lambda **k: table)
    monkeypatch.setattr(T, "ThermoMLClient", lambda *a, **k: Nothing())
    assert cli.main(["measured", "CN", "--property", "pkah", "--sources", "-q"]) == 0
    out = capsys.readouterr().out
    assert "compilation 10.70 ± 0.04 (2 sources)" in out and "Everett 1941" in out and "not for commercial use" in out
    assert cli.main(["measured", "CN", "--property", "base_strength", "--json", "-q"]) == 0
    assert "CC BY-NC" in json.loads(capsys.readouterr().out)["iupac_source"]


def test_every_value_for_a_table(table, tmp_path):
    rows = I.measurements(table.rows("BAVYZALUXZFZLV-UHFFFAOYSA-N"), ("pka", "pkah"), "methylamine")
    assert len(rows) == 3 and rows[-1].source == "Harned 1930" and rows[-1].year == "1930"
    T.write_csv(tmp_path / "v.csv", rows)
    assert len(list(csv.reader(open(tmp_path / "v.csv", encoding="utf-8-sig")))) == 4


def test_without_the_table_it_says_so(monkeypatch):
    monkeypatch.setattr(M.C, "available", lambda: (False, "not installed"))

    def away(**_kw):
        raise I.IupacError("IUPAC's pKa table cannot be reached (no network)")

    monkeypatch.setattr(I, "load", away)
    ans = M.look_up("CC(=O)O", ("pkah",), client=Nothing())
    assert M.rows(ans, ("pkah",)) == [] and any("no pKa from IUPAC's tables" in n for n in ans.notes)
