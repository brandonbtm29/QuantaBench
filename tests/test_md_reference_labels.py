"""A value that a run's report compares with is called "measured" only when it came from the measured-data look-up, which names its
source in the folder's note. A number typed in at set-up is a "reference value given at set-up", with its note. The methane run of
2026-12-24 printed "measured 2.40 (-0.00)" for a number somebody had typed in before the run."""

from dataclasses import replace

import pytest

from quantabench.chem import measured as MS
from quantabench.md import bulk_analysis as BA
from quantabench.md import live as LIVE
from quantabench.md import solvation_analysis as SA
from quantabench.md import surface_tension as ST
from quantabench.md import transport_analysis as TA
from quantabench.md import water_slab_analysis as WA
from quantabench.md import water_surface_analysis as WSA
from quantabench.md import write_up as W

LOOKED = "looked up: density 0.6548 ± 0.0002 g/cm³, Smith 2010 and 3 more; nothing measured was found for heat of vaporization"
BOTH = "my own guess; looked up: surface tension 17.9 ± 0.1 mN/m, Jasper 1972"


def test_the_note_says_where_a_value_is_from():
    assert MS.looked_up(LOOKED, "density") and not MS.looked_up(LOOKED, "heat_of_vaporization") and not MS.looked_up(LOOKED, "viscosity")
    assert MS.looked_up(BOTH, "surface_tension") and not MS.looked_up(BOTH, "density")
    for typed in ("", "NIST WebBook", "OPLS-AA in TIP4P", "measured by us"):
        assert not MS.looked_up(typed, "density") and MS.reference_label(typed, "density") == "reference value given at set-up"
    assert MS.reference_label(LOOKED, "density") == "measured" and MS.split_note(BOTH) == ("my own guess", ["surface tension 17.9 ± 0.1 mN/m, Jasper 1972"])
    note = MS.looked_up_note("log_kia", "-4.75", "PFOA, from surface tensions (Brusseau 2019, doi:10.1016/j.watres.2018.12.057)")
    assert MS.looked_up(note, "log_kia") and MS.looked_up("PFOA, from surface tensions (Brusseau 2019, doi:10.1016/j.watres.2018.12.057)", "log_kia")
    assert not MS.looked_up("made up", "log_kia")
    foot = MS.reference_foot(BOTH, ["surface_tension", "density"])
    assert foot[0].startswith("Measured, looked up: surface tension 17.9") and "density to compare with is a reference value given at set-up" in foot[1]
    assert foot[1].endswith("not looked up: my own guess.") and MS.reference_foot("", ["density"])[0].endswith("no source was noted.")
    assert MS.reference_foot(LOOKED, ["density"]) == ["Measured, looked up: density 0.6548 ± 0.0002 g/cm³, Smith 2010 and 3 more.",
                                                      "Nothing measured was found for heat of vaporization."]


def test_the_look_up_writes_notes_that_are_read_back(monkeypatch):
    from quantabench.md import simulate as SIM

    monkeypatch.setattr("quantabench.chem.surface_activity.measured", lambda smiles: (-4.75, "PFOA, from surface tensions (a paper)"))
    ch = SIM.with_references(SIM.SlabChoices(smiles="C", kind="water-surface", refs="measured"))
    if ch.logkia_ref is not None:                                                  # the choices of a molecule that crosses the surface
        assert MS.looked_up(ch.ref_note, "log_kia") and ch.ref_note.startswith("looked up: log K_ia -4.75, PFOA")


def _ref(value, measured):
    return {"measured": measured, "difference": value - measured, "percent": 100.0 * (value / measured - 1.0), "sigmas": 1.0}


def test_bulk_and_viscosity_reports():
    r = {"density_g_cm3": 0.66, "density_se": 0.001, "molar_volume_cm3": 130.0, "molar_volume_se": 0.2,
         "reference": {"density": _ref(0.66, 0.6548), "dHvap": None, "note": "NIST WebBook"}}
    assert BA.table_rows(r)[0][2] == "given 0.6548 (+0.8 %)"
    assert "reference value given at set-up, not looked up: NIST WebBook." in "\n".join(BA.reference_foot(r["reference"], {"density": "density"}))
    r["reference"]["note"] = LOOKED
    assert BA.table_rows(r)[0][2] == "measured 0.6548 (+0.8 %)"
    assert BA.reference_foot(r["reference"], {"density": "density"})[1].startswith("Measured, looked up: density")
    assert BA.reference_foot({"density": None, "note": "x"}, {"density": "density"}) == []
    t = {"viscosity": {"eta_mPa_s": 0.3, "eta_se": 0.01}, "density_g_cm3": 0.66, "density_se": 0.001,
         "reference": {"viscosity": _ref(0.3, 0.297), "density": None, "diffusion": None, "note": ""}}
    assert TA.table_rows(t)[0][2].startswith("given 0.297") and "no source was noted" in "\n".join(TA.reference_foot(t["reference"], TA.REFERENCE_KEYS))


def test_solvation_and_surface_reports():
    r = SA.Result("methane", "C", "water", "TIP4P", "tip4p", 298.15, 2.40, 0.1, 0.01, 2.6, -0.2, (2.35, 2.45), [], 12, 12, 0.99, 1.8,
                  reference=2.4, reference_note="OPLS-AA in TIP4P")
    line = next(x for x in SA.lines(r) if "2.40 kcal/mol (" in x)
    assert line.strip() == "reference value given at set-up 2.40 kcal/mol (+0.00): OPLS-AA in TIP4P" and "measured" not in line
    assert "no source noted" in next(x for x in SA.lines(replace(r, reference_note="")) if "given at set-up" in x)
    found = "looked up: air/water partition coefficient (log Kaw) 1.43 (median of 4), Sander 2023"
    assert next(x for x in SA.lines(replace(r, reference_note=found)) if "2.40 kcal/mol (" in x).strip().startswith("measured 2.40 kcal/mol")
    assert WSA.reference_label("made up") == "reference value given at set-up" and WSA.reference_label(MS.looked_up_note("log_kia", "-4.75", "PFOA")) == "measured"
    w = {"measured_mN_m": 50.0, "measured_note": "made up"}
    assert WA._label(w) == "reference value given at set-up"
    assert WA._label({"measured_note": "looked up: interfacial tension against water 50.1 ± 0.2 mN/m, Zeppieri 2001"}) == "measured"
    assert ST._origin({"note": "Jasper 1972"}, "surface_tension") == "reference value given at set-up" and ST._origin({"note": BOTH}, "surface_tension") == "measured"


def test_the_live_plot_and_the_write_up():
    class Folder(LIVE.Reader):
        def __init__(self, note):
            self.setup = {"config": {"reference_note": note}}

    assert Folder("Jasper 1972")._reference_word("sigma") == "given" and Folder(BOTH)._reference_word("sigma") == "measured"
    assert Folder(BOTH)._reference_word("density") == "given" and LIVE.Live("sigma", [], []).reference_word == "given"
    rows = [{"kind": W.SLAB, "liquid": n, "temperature_K": 298.15, "runs": 1, "molecules": 100, "edge_A": 40.0, "force_field": "x", "sigma": s,
             "sigma_se": 0.2, "sigma_measured": m, "given": g} for n, s, m, g in (("a", 18.0, 17.9, ""), ("b", 12.5, 12.2, "sigma"))]
    text = W.table_markdown(rows)
    assert "| Reference |" in text and "| 12.2 (given) |" in text and "| 17.9 |" in text and "(given): a reference value typed in" in text
    assert "from the reference value on average" in W.differences(rows)[0]
    for r in rows:
        r["given"] = ""
    assert "| Measured |" in W.table_markdown(rows) and "(given)" not in W.table_markdown(rows) and "from the measured value" in W.differences(rows)[0]
    assert pytest.approx(0.2) == abs(float(W.differences(rows)[0].split(" is ")[1].split(" ")[0]))
