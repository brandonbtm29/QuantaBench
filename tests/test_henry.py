"""Henry's law constants of Sander's compilation (chem.henry, HENRY-1): a page into constants, log Kaw at a temperature, what counts as
measured, the client, and its use in ``measured``, ``partition`` and the Partition window. No network: the page is cut down from the one
of 4:2 FTOH (henrys-law.org, CC BY 4.0, read 2026-12-24)."""

import csv
import json
import math

import pytest
from test_gui_table import _app, _wait, needs_display

from quantabench import cli
from quantabench.chem import compiled as C
from quantabench.chem import henry as H
from quantabench.chem import measured as M
from quantabench.chem import partition as P
from quantabench.chem import thermoml as T
from quantabench.chem.pubchem import HttpResponse

FTOH = "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
KEY = "JCMNMOBHVPONLD-UHFFFAOYSA-N"
ROWS = (("1.3&times;10<sup>&#8722;3</sup>", "", "Abusallout et&nbsp;al. (2022)", "M", ""),
        ("6.6&times;10<sup>&#8722;3</sup>", "4500", "Wu &amp; Chang (2011)", "M", "11)"),
        ("1.3&times;10<sup>&#8722;2</sup>", "", "Goss et&nbsp;al. (2006)", "M", ""),
        ("6.1&times;10<sup>&#8722;5</sup>", "5400", "Lei et&nbsp;al. (2004)", "M", "329)"),
        ("5.6&times;10<sup>&#8722;1</sup>", "", "Wu &amp; Chang (2011)", "V", ""),
        ("1.8&times;10<sup>&#8722;3</sup>", "", "Abusallout et&nbsp;al. (2022)", "Q", "635)"),
        ("1.3&times;10<sup>&#8722;1</sup>", "", "Zhang et&nbsp;al. (2010)", "Q", "\n 288)\n\n 290)"))
NOTES = {"11": "Measured at high temperature and extrapolated to T<sup>&ominus;</sup>&nbsp;= 298.15&nbsp;K.", "14": "Value at T = 310 K.",
         "288": "Data taken from the supplement.", "290": "Calculated using the SPARC (v4.2) method.", "329": "Extrapolated from data above 298 K."}


def page(rows=ROWS, key=KEY, name="1H,1H,2H,2H-perfluorohexan-1-ol", trivial="4:2 FTOH") -> bytes:
    """A species page in the site's layout."""
    table = "".join('\n<tr style="background-color:#eee;">\n' + "".join(f"<td>{c}</td>\n" for c in r) + "</tr>" for r in rows)
    notes = "".join(f'<TR valign="top"><TD align="right">{n})</TD>\n<TD>{t}</TD></TR>' for n, t in NOTES.items())
    return f"""<!DOCTYPE html><HTML lang="en"><HEAD><meta http-equiv="Content-Type" content="text/html; charset=ISO-8859-1"></HEAD><BODY>
<TABLE><TR><TH><H1>Henry's Law Constants</H1></TH></TR></TABLE>
<H1><A href="/henry/browse/">Henry's Law Constants</A> &rarr; <a href="/henry/subcat/38">Organic fluorine</a> &rarr; {name}</H1>
<TABLE><TR valign="top"><TD>FORMULA:</TD><TD>C<sub>6</sub>H<sub>5</sub>F<sub>9</sub>O</TD></TR>
<TR><TD>\nTRIVIAL NAME:\n</TD><TD>\n{trivial}\n</TD></TR>
<TR><TD><a href="x">CAS RN</a>:</TD><TD>2043-47-2</TD></TR><TR valign="top"><TD><a href="x">\nInChIKey</a>:</TD><TD>{key}</TD></TR></TABLE><P>
<TABLE WIDTH=100%><TR><TH>H</TH><TH>d ln H / d (1/T)</TH><TH>References</TH><TH>Type</TH><TH>Notes</TH></TR>{table}</TABLE>
<H2>References</H2><UL>
<LI> <!-- 3939 --> <!-- Abusallout et&nbsp;al. (2022) --> Abusallout, I., &amp; Hanigan, D.: <span>Henry&#x2019;s </span><span>Law constants</span>,
 <a href="x">doi:10.1016/J.HAZL.2022.100070</a> (2022).
<LI> <!-- 2996 --> <!-- Lei et&nbsp;al. (2004) --> Lei, Y. D.: <span>Vapor pressures</span>, 49, 1013–1022, <a href="x">doi:10.1021/JE049949H</a> (2004).
</UL><H2>Type</H2>L) literature review, M) measured<H2>Notes</H2><TABLE>{notes}</TABLE></BODY></HTML>""".encode()


class FakeSite:
    def __init__(self, pages=None, fail=0):
        self.pages, self.fail, self.urls = pages if pages is not None else {KEY: page()}, fail, []

    def __call__(self, method, url, data, headers, timeout):
        self.urls.append(url)
        assert headers["User-Agent"].startswith("QuantaBench/")
        if self.fail:
            self.fail -= 1
            raise OSError("no route")
        body = self.pages.get(url.rsplit("/", 1)[1])
        return HttpResponse(200, body, {}) if body else HttpResponse(500, b"<h1>Server Error (500)</h1>", {})


@pytest.fixture
def site(monkeypatch, tmp_path):
    s = FakeSite()
    monkeypatch.setattr(H, "urllib_transport", s)
    monkeypatch.setattr(H, "default_cache_path", lambda: tmp_path / "henry.sqlite")
    return s


def test_a_page():
    s = H.parse(page().decode())
    assert (s.name, s.trivial, s.cas, s.inchikey) == ("1H,1H,2H,2H-perfluorohexan-1-ol", "4:2 FTOH", "2043-47-2", KEY)
    assert [c.kind for c in s.constants] == list("MMMMVQQ")
    wu = s.constants[1]
    assert (wu.hscp, wu.slope_K, wu.reference, wu.source) == (6.6e-3, 4500.0, "Wu & Chang (2011)", "Wu & Chang 2011")
    assert wu.notes == ["Measured at high temperature and extrapolated to T = 298.15 K."] and wu.temperature_K == H.T0
    lei = s.constants[3]
    assert lei.doi == "10.1021/je049949h" and "1013–1022" in lei.citation
    assert s.constants[-1].notes == ["Data taken from the supplement.", "Calculated using the SPARC (v4.2) method."]
    json.dumps(s.to_dict())
    with pytest.raises(H.HenryError, match="does not look"):
        H.parse("<html><body>Down for maintenance</body></html>")


def test_log_kaw():
    c = H.Constant(1.3e-3, None, "A (2022)", "M")
    assert c.log_kaw() == pytest.approx(-math.log10(1.3e-3 * 8.314462618 * 298.15)) == pytest.approx(-0.508, abs=1e-3)
    assert c.log_kaw(299.0) is not None and c.log_kaw(320.0) is None             # nobody measured how it changes
    warm = H.Constant(1.3e-3, 5000.0, "A (2022)", "M")
    assert warm.log_kaw(310.0) - warm.log_kaw() == pytest.approx(5000 / math.log(10) * (1 / 298.15 - 1 / 310) - math.log10(310 / 298.15))
    at = H.parse(page([("9.4&times;10<sup>&#8722;4</sup>", "", "Eger (1999)", "M", "14)")]).decode()).constants[0]
    assert at.temperature_K == 310.0 and at.log_kaw() is None and at.log_kaw(310.0) == pytest.approx(-math.log10(9.4e-4 * H.R * 310))


def test_only_measured_values_count():
    s = H.parse(page().decode())
    e = H.estimate(s)
    assert len(e.sources) == 4 and [x.method.split(";")[0] for x in e.sources] == ["measured"] * 4
    assert e.value == pytest.approx((s.constants[0].log_kaw() + s.constants[1].log_kaw()) / 2)
    assert e.spread == pytest.approx((s.constants[3].log_kaw() - s.constants[2].log_kaw()) / 2) and not e.derived
    s.constants = s.constants[4:]
    assert H.estimate(s).derived == "vapour pressure over solubility"
    s.constants = s.constants[1:]
    assert H.estimate(s) is None and len(s.predicted()) == 2 and H.estimate(None) is None
    odd = H.parse(page([("&lt; 3", "", "X (1999)", "M", ""), ("0.13", "", "Y (1999)", "L", ""), ("2.0&times;10<sup>3</sup>", "", "Z (1998)", "W", "")]).decode())
    assert [(c.hscp, c.kind) for c in odd.constants] == [(0.13, "L"), (2000.0, "W")] and len(H.estimate(odd).sources) == 1


def test_one_odd_value_does_not_set_the_spread():
    assert H.half_range([1.0]) is None and H.half_range([1.0, 3.0]) == 1.0
    many = sorted([0.2, 1.6, *[1.8 + 0.01 * i for i in range(9)]])
    assert H.half_range(many) < 0.1


def test_client(tmp_path):
    site = FakeSite(fail=1)
    c = H.HenryClient(tmp_path / "h.sqlite", transport=site, sleep=lambda s: None)
    assert c.species(KEY).trivial == "4:2 FTOH" and len(site.urls) == 2           # once more after a lost connection
    assert c.species(KEY) is not None and c.species("AAAAAAAAAAAAAA-UHFFFAOYSA-N") is None
    n = len(site.urls)
    assert c.species("AAAAAAAAAAAAAA-UHFFFAOYSA-N") is None and len(site.urls) == n   # remembered: no page
    c.close()
    off = H.HenryClient(tmp_path / "h.sqlite", offline=True, transport=site)
    assert off.species(KEY).cas == "2043-47-2"
    with pytest.raises(H.HenryError, match="offline"):
        off.species("BBBBBBBBBBBBBB-UHFFFAOYSA-N")
    off.close()
    down = H.HenryClient(False, transport=FakeSite(fail=9), sleep=lambda s: None)
    with pytest.raises(H.HenryError, match="cannot be reached"):
        down.species(KEY)
    odd = H.HenryClient(tmp_path / "o.sqlite", transport=FakeSite({KEY: b"<html>later</html>" * 20}), sleep=lambda s: None)
    for _ in range(2):                                                                # a page that is none is not kept
        with pytest.raises(H.HenryError, match="does not look"):
            odd.species(KEY)
    assert odd.requests == 2
    odd.close()


def test_measured_command(site, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(C, "available", lambda: (False, "not here"))
    monkeypatch.setattr(T, "urllib_transport", lambda *a: pytest.fail("the ThermoML Archive has no Henry's law constants"))
    monkeypatch.setattr(T, "default_cache_path", lambda: tmp_path / "t.sqlite")
    assert T.property_keys(["Henry", "kaw"]) == ["log_kaw"]
    assert cli.main(["measured", FTOH, "--property", "henry", "--sources", "-q", "--csv", str(tmp_path / "v.csv")]) == 0
    out = capsys.readouterr().out
    assert "log Kaw" in out and "4 sources" in out and "Lei et al. 2004, doi:10.1021/je049949h (measured; Extrapolated from" in out
    assert "between -1.5 and 0.8" in out and "Sander" in out and "handbook" not in out
    with open(tmp_path / "v.csv", encoding="utf-8-sig") as fh:
        assert len(list(csv.DictReader(fh))) == 4
    assert cli.main(["measured", FTOH, "--property", "henry", "--json", "-q"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["properties"][0]["articles"]["value"] == pytest.approx(-0.861, abs=1e-3) and len(d["henry"]["constants"]) == 7
    rows, _c = M.table([type("Q", (), {"id": "a", "name": "", "cas": "", "smiles": FTOH, "inchikey": ""})()], ("log_kaw",))
    assert rows[0]["log_kaw_source"] == "compilation" and rows[0]["log_kaw_n_articles"] == "4"


def fake_partition(monkeypatch):
    def compute(smiles, solvents=(), **kw):
        g = -4.0 if smiles == FTOH else -3.0
        return P.Partition(kw.get("name") or smiles, smiles, {"water": g, "octanol": -7.0}, formula="C6", n_conformers=1)

    monkeypatch.setattr(P, "compute", compute)
    monkeypatch.setattr(P, "available", lambda: (True, ""))


def test_partition_compares(site, monkeypatch, capsys):
    fake_partition(monkeypatch)
    assert cli.main(["partition", FTOH, "--measured", "-q"]) == 0
    out = capsys.readouterr().out
    assert "measured log Kaw -0.86 (median of 4, -1.51 to 0.82)" in out and "Goss et al. 2006" in out
    assert cli.main(["partition", FTOH, "CCO", "--measured", "--json", "-q"]) == 0
    a, b = json.loads(capsys.readouterr().out)
    assert a["log_kaw_measured_n"] == 4 and a["log_kaw_measured_low"] == pytest.approx(-1.508, abs=2e-3)
    assert (b["log_kaw_measured"], b["log_kaw_measured_n"]) == ("", 0)


def test_a_relative_without_its_value_is_looked_up(site, monkeypatch, capsys):
    from quantabench.cli_partition import split_like

    fake_partition(monkeypatch)
    assert split_like(FTOH) == ("", FTOH, None) and split_like("C=C") == ("", "C=C", None) and split_like("x=C=C") == ("x", "C=C", None)
    assert cli.main(["partition", "OCCC(F)(F)F", "--like", FTOH, "-q"]) == 0
    got = capsys.readouterr()
    assert "4:2 FTOH: measured -0.86" in got.out + got.err and "from a measured relative" in got.out
    assert cli.main(["partition", FTOH, "--like", "CCO", "-q"]) == 2 and "no measured Henry" in capsys.readouterr().err
    assert cli.main(["partition", FTOH, "--like", "CCO", "--of", "log_kow", "-q"]) == 2


@needs_display
def test_partition_window(site, monkeypatch):
    fake_partition(monkeypatch)
    app = _app()
    from quantabench.gui.partition_dialog import PartitionDialog

    d = PartitionDialog()
    try:
        d.smiles.setText(FTOH)
        d.measured.setChecked(True)
        d.compute()
        assert _wait(app, lambda: d.result_ is not None and d._stop is None)
        assert d.table.item(0, 5).text() == "-0.86 (4 values, -1.51 to 0.82)" and "Lei et al. 2004" in d.table.item(0, 5).toolTip()
        assert d.table.item(1, 0).text() == "H" and d.table.item(1, 5).text()
        d.rel_smiles.setText(FTOH)
        d.find_btn.click()
        assert _wait(app, lambda: d.find_btn.isEnabled() and d.rel_value.value() != 0)
        assert d.rel_value.value() == pytest.approx(-0.86) and "4:2 FTOH" in d.status.text()
        from PySide6.QtWidgets import QWidget

        from quantabench.gui.partition_dialog import show_for

        win = QWidget()
        win._partition_dialog = d
        show_for(win, FTOH)
        assert d.result_ is not None                                     # the same molecule again
        show_for(win, "CCO")
        assert d.result_ is None and d.table.rowCount() == 0 and not d.copy_btn.isEnabled()
    finally:
        d.close()
