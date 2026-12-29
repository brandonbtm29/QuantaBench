"""NIST's ThermoML Archive (chem.thermoml, DATA-1) and ``quantabench-cli measured``: the JSON of an article into
measurements in standard units, one value at a temperature from several articles, the derived heat of vaporization, the
client (search, cache, offline, retries) and the command. No network: the articles below are made up, in the archive's
layout (checked against real ones on 2026-12-23)."""

import csv as csvlib
import json
import math
import re
import urllib.parse

import pytest

from quantabench import cli
from quantabench.chem import compiled as C
from quantabench.chem import measured as M
from quantabench.chem import thermoml as T
from quantabench.chem.pubchem import HttpResponse

KEY = "ZJIJAJXFLBMLCK-UHFFFAOYSA-N"                    # perfluorohexane
SMI = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
MW = 338.038
DHV = 32.5                                              # kJ/mol behind the made-up vapour pressures


def dataset(prop, group, rows, *, comps=(1,), phase="Liquid", method="A method", pressure=101.325, presentation=None):
    """One PureOrMixtureData block: ``rows`` of (T, value, expanded uncertainty)."""
    p = {"nPropNumber": 1, "Property-MethodID": {"PropertyGroup": {group: {"ePropName": prop, "eMethodName": method}}},
         "PropPhaseID": {"ePropPhase": phase}, "ePresentation": presentation or "Direct value, X",
         "CombinedUncertainty": {"nCombUncertLevOfConfid": 95}}
    d = {"Component": [{"RegNum": {"nOrgNum": c}, "nSampleNm": 1} for c in comps], "Property": [p],
         "Variable": [{"nVarNumber": 1, "VariableID": {"VariableType": {"eTemperature": "Temperature, K"}}}],
         "NumValues": [{"VariableValue": [{"nVarNumber": 1, "nVarValue": t}],
                        "PropertyValue": [{"nPropNumber": 1, "nPropValue": v,
                                           "CombinedUncertainty": {"nCombUncertAssessNum": 1,
                                                                   "nCombExpandUncertValue": u}}]} for t, v, u in rows]}
    if pressure is not None:
        d["Constraint"] = [{"ConstraintID": {"ConstraintType": {"ePressure": "Pressure, kPa"}}, "nConstraintValue": pressure}]
    return d


def article(doi, year, authors, *data, purity=99.5):
    return {"Citation": {"sDOI": doi, "yrPubYr": str(year), "sPubName": "J. Test Data", "sTitle": f"Data of {doi}",
                         "sAuthor": list(authors), "tml_elements": ["sDOI"]},
            "Compound": [{"RegNum": {"nOrgNum": 1}, "sStandardInChIKey": KEY, "sCommonName": ["perfluorohexane"],
                          "sFormulaMolec": "C6F14", "Sample": [{"nSampleNm": 1, "purity": [
                              {"nStep": 0, "nPurityMol": 98.0}, {"nStep": 1, "nPurityMol": purity}]}]},
                         {"RegNum": {"nOrgNum": 2}, "sStandardInChIKey": "VLKZOEOYAKHREP-UHFFFAOYSA-N",
                          "sCommonName": ["hexane"], "sFormulaMolec": "C6H14"}],
            "PureOrMixtureData": list(data)}


def pvap(t):
    return 29.2 * math.exp(-DHV / T.R_KJ * (1 / t - 1 / 298.15))


ARTICLES = {
    "10.1/a": article("10.1/a", 2005, ["Dias, A. M. A.", "Goncalves, C. M. B.", "Legido, J. L."],
                      dataset("Mass density, kg/m3", "VolumetricProp",
                              [(t, 1676.0 - 3.0 * (t - 298.15), 1.5) for t in (288.15, 293.15, 298.15, 303.15)]),
                      dataset("Mass density, kg/m3", "VolumetricProp", [(298.15, 900.0, 1.0)], comps=(1, 2)),
                      dataset("Mass density, kg/m3", "VolumetricProp", [(298.15, 1900.0, 1.0)], pressure=60000.0),
                      dataset("Mass density, kg/m3", "VolumetricProp", [(298.15, 15.0, 1.0)], phase="Gas"),
                      dataset("Mass density, kg/m3", "VolumetricProp", [(298.15, 3.0, 1.0)],
                              presentation="Difference with the reference state, X-X(Ref)"),
                      dataset("Vapor or sublimation pressure, kPa", "PhaseEquil",
                              [(t, pvap(t), 0.3) for t in (288.0, 293.0, 296.0, 300.0, 305.0, 310.0)], pressure=None)),
    "10.1/b": article("10.1/b", 2006, ["Freire, M. G.", "Carvalho, P. J."],
                      dataset("Surface tension liquid-gas, N/m", "OtherProp",
                              [(293.15, 0.01270, 0.00014), (298.15, 0.01223, 0.00014), (303.15, 0.01180, 0.00014)])),
    "10.1/c": article("10.1/c", 2010, ["Matsuda, H."],
                      dataset("Molar volume, m3/mol", "VolumetricProp",
                              [(293.15, MW / 1.690e6, 1e-7), (303.15, MW / 1.650e6, 1e-7)]),
                      dataset("Normal boiling temperature, K", "PhaseTrans", [(None, 330.3, 0.2)], pressure=None)),
}


class FakeNist:
    """The archive's two routes over ``ARTICLES``."""

    def __init__(self, fail_first=0):
        self.urls, self.fail_first = [], fail_first

    def __call__(self, method, url, data, headers, timeout):
        self.urls.append(url)
        assert headers["User-Agent"].startswith("QuantaBench/")
        if self.fail_first:
            self.fail_first -= 1
            return HttpResponse(503, b"", {})
        if url.startswith(T.API):
            q = urllib.parse.parse_qs(urllib.parse.urlsplit(url).query, keep_blank_values=True)
            key, *phrase = re.findall(r'"([^"]+)"', q["query"][0])
            hits = [T.PREFIX + d for d, a in ARTICLES.items() if key in json.dumps(a)
                    and all(p in json.dumps(a) for p in phrase)]
            body = {"size": len(hits), "results": hits[:int(q["pageSize"][0])]}
            return HttpResponse(200, json.dumps(body).encode(), {})
        doi = url.removeprefix(T.ARTICLE + "/").removesuffix(".json")
        return HttpResponse(200, json.dumps(ARTICLES[doi]).encode(), {}) if doi in ARTICLES else HttpResponse(404, b"", {})


@pytest.fixture
def client(tmp_path):
    c = T.ThermoMLClient(tmp_path / "c.sqlite", transport=FakeNist(), sleep=lambda s: None)
    yield c
    c.close()


def test_an_article_becomes_measurements_in_standard_units():
    recs = [m for a in ARTICLES.values() for m in T.parse_article(a, KEY)]
    at = [m for m in recs if m.property == "density" and m.doi == "10.1/a" and m.temperature_K == 298.15]
    assert sorted(m.value for m in at) == pytest.approx([1.676, 1.9])       # no mixture, no gas, no difference
    m = next(m for m in at if m.pressure_kPa == 101.325)
    assert m.unit == "g/cm³" and m.uncertainty == pytest.approx(0.00075)     # the expanded one, halved
    assert m.source == "Dias et al. 2005" and m.purity == "99.5 mol %" and m.compound == "perfluorohexane"
    s = next(m for m in recs if m.property == "surface_tension" and m.temperature_K == 298.15)
    assert s.value == pytest.approx(12.23) and s.uncertainty == pytest.approx(0.07) and s.source == "Freire and Carvalho 2006"
    vol = [m for m in recs if m.doi == "10.1/c" and m.property == "density"]
    assert [m.value for m in vol] == pytest.approx([1.690, 1.650], rel=1e-5)  # a molar volume through the molar mass
    assert T.parse_article(ARTICLES["10.1/b"], "VLKZOEOYAKHREP-UHFFFAOYSA-N") == []
    assert T.parse_article(ARTICLES["10.1/b"], "not in it") == []


def test_the_interfacial_tension_against_water_is_of_the_two_liquids_alone():
    ift = "Interfacial tension, N/m"
    a = article("10.1/w", 2014, ["Ghatee, M. H."],
                dataset(ift, "RefractionSurfaceTensionSoundSpeed", [(298.15, 0.0551, 0.0006), (308.15, 0.0544, 0.0006)], comps=(1, 7)),
                dataset(ift, "RefractionSurfaceTensionSoundSpeed", [(298.15, 0.031, 0.0006)], comps=(1, 2)),       # another partner
                dataset(ift, "RefractionSurfaceTensionSoundSpeed", [(298.15, 0.012, 0.0006)], comps=(1, 7, 2)),    # something dissolved
                dataset("Mass density, kg/m3", "VolumetricProp", [(298.15, 1200.0, 1.0)], comps=(1, 7)))           # a mixture's density
    mixed = dataset(ift, "RefractionSurfaceTensionSoundSpeed", [(298.15, 0.02, 0.0006)], comps=(1, 7))
    mixed["Constraint"].append({"ConstraintID": {"ConstraintType": {"eComponentComposition": "Mole fraction"}}, "nConstraintValue": 0.1})
    a["PureOrMixtureData"].append(mixed)
    a["Compound"].append({"RegNum": {"nOrgNum": 7}, "sStandardInChIKey": T.WATER, "sCommonName": ["water"], "sFormulaMolec": "H2O"})
    got = T.parse_article(a, KEY)
    assert [(m.property, round(m.value, 2), m.unit) for m in got] == [("interfacial_tension_water", 55.1, "mN/m"),
                                                                     ("interfacial_tension_water", 54.4, "mN/m")]
    assert got[0].uncertainty == pytest.approx(0.3) and T.property_keys(["ift"]) == ["interfacial_tension_water"]


def test_a_pair_is_searched_with_its_partner(client):
    client.measurements(KEY, ["interfacial_tension_water"])
    q = urllib.parse.unquote(client.transport.urls[0])
    assert f'"{KEY}" AND "Interfacial tension" AND "{T.WATER}"' in q


def test_one_value_at_a_temperature_from_every_article():
    recs = [m for a in ARTICLES.values() for m in T.parse_article(a, KEY)]
    d = T.estimate(recs, "density", 298.15)
    assert [s.how for s in d.sources] == ["line", "measured"]                 # 1.670 between two points, 1.676 at T
    assert d.value == pytest.approx(1.673, abs=2e-4) and d.spread == pytest.approx(0.003, abs=2e-4)
    assert d.error == d.spread and not d.derived and "(2 articles)" in d.text()
    st = T.estimate(recs, "surface_tension", 298.15)
    assert st.value == pytest.approx(12.23) and st.spread is None and st.error == pytest.approx(0.07)
    assert T.estimate(recs, "surface_tension", 320.0) is None                 # never far outside what was measured
    p = T.estimate(recs, "vapor_pressure", 298.15)
    assert p.value == pytest.approx(29.2, rel=1e-4)
    bp = T.estimate(recs, "boiling_point", 298.15)
    assert bp.value == pytest.approx(330.3) and bp.temperature_K is None
    assert T.estimate(recs, "viscosity") is None


def test_heat_of_vaporization_and_expansion_from_slopes_say_so():
    recs = [m for a in ARTICLES.values() for m in T.parse_article(a, KEY)]
    h = T.estimate(recs, "heat_of_vaporization", 298.15)
    assert h.value == pytest.approx(DHV, rel=1e-3) and "Clausius-Clapeyron" in h.derived
    a = T.estimate(recs, "thermal_expansion", 298.15)
    assert a.value == pytest.approx(1e3 * 3.0 / 1676.0, rel=2e-3) and "densities" in a.derived


def test_the_client_searches_reads_and_remembers(client, tmp_path):
    res = client.measurements(KEY, ["density", "surface_tension"])
    assert res.articles == 3 and res.found == {"density": 2, "surface_tension": 1} and not res.failed and not res.notes()
    asked = len(client.transport.urls)
    query = urllib.parse.unquote(client.transport.urls[0])
    assert f'"{KEY}" AND "Mass density"' in query and "&ids&" in query
    again = client.measurements(KEY, ["density", "surface_tension"])
    assert len(client.transport.urls) == asked and len(again.records) == len(res.records)       # from the cache
    off = T.ThermoMLClient(client.cache, offline=True)
    assert len(off.measurements(KEY, ["density"]).records) > 0
    with pytest.raises(T.NotCached):
        off.measurements(KEY, ["viscosity"])


def test_limits_failures_and_stop(tmp_path, monkeypatch):
    fake = FakeNist(fail_first=2)
    waits = []
    c = T.ThermoMLClient(False, transport=fake, sleep=waits.append, log=lambda s: None)
    monkeypatch.setattr(T, "ENOUGH_ARTICLES", 1)
    res = c.measurements(KEY, ["density"], max_articles=1)
    assert sum(waits) >= 5.9                                                 # 2 s, then 4 s, after two 503 answers
    assert res.found["density"] == 1 and res.articles == 1
    assert c.measurements(KEY, ["density"], should_stop=lambda: True).records == []
    dead = T.ThermoMLClient(False, transport=FakeNist(fail_first=99), sleep=lambda s: None, log=lambda s: None)
    with pytest.raises(T.ThermoMLError, match="cannot be reached"):
        dead.measurements(KEY, ["density"])
    with pytest.raises(ValueError):
        T.ThermoMLClient(False, offline=True)


def test_notes_say_what_was_not_read():
    res = T.Result(KEY, [], {"density": 203}, {"density": 40}, ["10.1/z"])
    assert res.notes() == ["density: 40 of 203 articles read", "1 article(s) could not be read: 10.1/z"]


def test_identify_and_property_names():
    assert T.identify(KEY) == (KEY, "", "InChIKey")
    assert T.identify(SMI)[0] == KEY
    key, smi, how = T.identify("355-42-0", lookup=lambda t: {"cid": 9639, "smiles": SMI})
    assert key == KEY and how == "PubChem CID 9639" and smi

    def unknown(_t):
        raise RuntimeError("no compound with that name")

    with pytest.raises(ValueError, match="does not know it"):
        T.identify("no such thing", lookup=unknown)
    assert T.property_keys(["Surface tension", "sigma", "rho"]) == ["surface_tension", "density"]
    assert T.property_keys(["all"]) == list(T.PROPERTIES)
    with pytest.raises(ValueError, match="unknown property"):
        T.property_keys(["colour"])
    assert T.molar_mass("C6F14") == pytest.approx(MW, abs=1e-3) and T.molar_mass("?") is None


def test_the_command(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr(T, "urllib_transport", FakeNist())
    csv = tmp_path / "v.csv"
    monkeypatch.setattr(C, "available", lambda: (False, "thermo is not installed"))
    args = ["measured", SMI, "--cache", str(tmp_path / "c.sqlite"), "-q"]
    assert cli.main([*args, "--sources", "--csv", str(csv)]) == 0
    out = capsys.readouterr().out
    assert re.search(r"Surface tension at 298\.15 K +articles +12\.23 ± 0\.07 mN/m \(1 article\)", out)
    assert "Freire and Carvalho 2006, doi:10.1/b" in out and "ThermoML Archive" in out
    assert "Nothing at 298.15 K for: viscosity" in out and "no handbook values: thermo is not installed" in out
    assert csv.read_text(encoding="utf-8-sig").startswith("property,value,unit,temperature_K")
    assert cli.main([*args, "--json", "--property", "density", "--offline"]) == 0
    d = json.loads(capsys.readouterr().out)
    first = d["properties"][0]
    assert d["inchikey"] == KEY and first["property"] == "density" and len(first["articles"]["sources"]) == 2
    assert first["handbooks"] is None
    assert cli.main(["measured", SMI, "--property", "colour"]) == 2
    assert cli.main(["measured"]) == 2 and cli.main(["measured", "--list", str(csv)]) == 2
    assert cli.main([*args, "--property", "surface_tension", "--at", "350"]) == 0
    assert "measured: surface tension 293.1-303.1 K" in capsys.readouterr().out


def test_a_molecule_list_gets_one_row_each(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr(T, "urllib_transport", FakeNist())
    monkeypatch.setattr(C, "available", lambda: (False, "thermo is not installed"))
    monkeypatch.setattr("quantabench.chem.pubchem.lookup", lambda *_a, **_k: (_ for _ in ()).throw(ValueError("no")))
    src, out = tmp_path / "in.csv", tmp_path / "out.csv"
    src.write_text(f"name,smiles\nPFHx,{SMI}\nhexane,CCCCCC\nnobody,\n", encoding="utf-8")
    assert cli.main(["measured", "--list", str(src), "--out", str(out), "--cache", str(tmp_path / "c.sqlite"), "-q"]) == 0
    assert "Wrote 3 molecules" in capsys.readouterr().out
    rows = list(csvlib.DictReader(out.open(encoding="utf-8-sig")))
    assert rows[0]["surface_tension"] == "12.230" and rows[0]["surface_tension_source"] == "articles"
    assert rows[0]["heat_of_vaporization_source"] == "articles, derived" and rows[0]["inchikey"] == KEY
    assert rows[1]["density"] == "" and rows[1]["inchikey"].startswith("VLKZ")
    assert "does not know it" in rows[2]["note"]


def test_stereo_is_dropped_when_nobody_measured_the_isomer(monkeypatch):
    monkeypatch.setattr(C, "available", lambda: (False, "x"))
    flat = "FC1(F)C(F)(F)C(F)(F)C2(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C2(F)C1(F)F"
    cis = "FC1(F)C(F)(F)C(F)(F)[C@]2(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)[C@]2(F)C1(F)F"
    key = T.identify(flat)[0]
    asked = []

    class Client:
        def measurements(self, inchikey, keys, **_kw):
            asked.append(inchikey)
            m = T.Measurement("density", 1.93, "g/cm³", 298.15, None, None, "Liquid", "", "", "10.1/d", "2005", "", "", "X", "")
            return T.Result(inchikey, [m] if inchikey == key else [])

    ans = M.look_up(cis, ["density"], client=Client())
    assert asked == [T.identify(cis)[0], key] and asked[0] != key
    assert ans.inchikey == key and "without stereo" in ans.notes[0]
    assert M.rows(ans, ["density"])[0].best.value == 1.93


def test_handbooks_without_an_archive(monkeypatch):
    """The compiled tables (the ``data`` extra): estimates left out, one value per source, a network failure a note."""
    pytest.importorskip("thermo")
    hexane = "VLKZOEOYAKHREP-UHFFFAOYSA-N"
    assert C.cas_of(hexane) == "110-54-3" and C.cas_of("AAAAAAAAAAAAAA-UHFFFAOYSA-N") == ""
    got = {e.property: e for e in C.estimates(hexane, T.PROPERTIES)}
    assert got["surface_tension"].value == pytest.approx(17.9, abs=0.1)
    assert got["density"].value == pytest.approx(0.655, abs=0.002) and got["critical_temperature"].value == pytest.approx(507.6, abs=0.6)
    names = [s.source for s in got["surface_tension"].sources]
    assert len(names) == len(set(names)) >= 3 and "sources)" in got["surface_tension"].text()
    assert C.source_of("JOBACK") is None and C.source_of("VDI_PPDS") == C.source_of("VDI_TABULAR") == "VDI Heat Atlas"
    assert C.estimates(hexane, ["surface_tension"], 900.0) == []                # past the critical point

    class Dead:
        def measurements(self, *_a, **_k):
            raise T.ThermoMLError("the ThermoML Archive cannot be reached")

    ans = M.look_up("CCCCCC", ["density"], client=Dead())
    assert "cannot be reached" in ans.notes[0]
    row = M.rows(ans, ["density"])[0]
    assert row.articles is None and row.best is row.handbooks


# ============================================================================================ the values an MD report compares with
def test_references_for_a_run(monkeypatch, tmp_path):
    from quantabench.md import simulate as SIM

    monkeypatch.setattr(T, "urllib_transport", FakeNist())
    monkeypatch.setattr(C, "available", lambda: (False, "thermo is not installed"))
    client = T.ThermoMLClient(tmp_path / "c.sqlite", sleep=lambda s: None)
    got, note = M.references(SMI, "liquid-slab", 298.15, client=client)
    assert got["sigma_ref"] == pytest.approx(12.23) and got["density_ref"] == pytest.approx(1.68, abs=0.02)
    assert "surface tension 12.23 ± 0.07 mN/m (1 article), Freire" in note and "and 1 more" in note
    got, note = M.references(SMI, "liquid-transport", 298.15, given=["density_ref"], client=client)
    assert got == {} and "nothing measured was found for viscosity and self-diffusion coefficient" in note
    assert M.references(SMI, "water-slab") == ({}, "") and M.references("", "liquid-slab") == ({}, "")
    # the choices: a value given stays, the note keeps the user's, and an archive that is down is a note
    ch = SIM.SlabChoices(smiles=SMI, refs="measured", density_ref=1.7, ref_note="mine")
    out = SIM.with_references(ch, client=client)
    assert out.density_ref == 1.7 and out.sigma_ref == pytest.approx(12.23) and out.ref_note.startswith("mine; looked up: surface tension")
    assert SIM.with_references(SIM.SlabChoices(smiles=SMI)) == SIM.SlabChoices(smiles=SMI)

    def down(*_a, **_k):
        raise T.ThermoMLError("the archive cannot be reached")

    monkeypatch.setattr(M, "look_up", down)
    out = SIM.with_references(ch)
    assert out.sigma_ref is None and "could not be looked up: the archive cannot be reached" in out.ref_note
    client.close()


def test_the_md_commands_look_them_up(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr(M, "references", lambda smiles, kind, t, given=(), **_k: (
        {"density_ref": 1.68, "dhvap_ref": 32.3, "sigma_ref": 12.2, "viscosity_ref": 0.67} if not given else {}, f"looked up for {kind}"))
    monkeypatch.setattr(M, "MD_REFERENCES", {k: {f: p for f, p in v.items() if f != "diffusion_ref"} for k, v in M.MD_REFERENCES.items()})
    small = ["--molecules", "100", "--packing", "lattice", "--engine", "openmm", "--force"]
    bulk, setup = tmp_path / "bulk", tmp_path / "setup"
    assert cli.main(["md", "bulk-liquid", "--smiles", SMI, "-o", str(bulk), "--refs", "measured", *small]) == 0
    assert "Measured values to compare with: looked up for bulk-liquid" in capsys.readouterr().out
    refs = json.loads((bulk / "liquid_setup.json").read_text(encoding="utf-8"))["references"]
    assert refs["density_g_cm3"] == 1.68 and refs["dHvap_kJ_mol"] == 32.3 and refs["note"] == "looked up for bulk-liquid"
    assert cli.main(["md", "setup", "--template", "bulk-liquid", "--smiles", SMI, "-o", str(setup), "--refs", "measured", "--molecules", "100",
                     "--force"]) == 0
    assert json.loads((setup / "liquid_setup.json").read_text(encoding="utf-8"))["references"]["density_g_cm3"] == 1.68
