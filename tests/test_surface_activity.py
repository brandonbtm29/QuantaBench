"""chem.surface_activity (SURF-1): the fit to the measured values, the estimate, the curve, and the command line."""

import csv
import json
import math

import pytest

from quantabench import cli
from quantabench.analysis import isotherm as I
from quantabench.chem import surface_activity as S

PFOA = "OC(=O)" + "C(F)(F)" * 6 + "C(F)(F)F"
PFOS = "[O-]S(=O)(=O)" + "C(F)(F)" * 7 + "C(F)(F)F"


def test_the_numbers_are_the_fit_to_the_measured_values():
    from rdkit import Chem

    x, errors = S.fit()
    assert x == pytest.approx(S.COEFFICIENTS, abs=6e-4)
    assert errors[0] == pytest.approx(S.ERRORS[0], abs=0.01) and errors[-1] == pytest.approx(S.ERRORS[-1], abs=0.01)
    signs = [Chem.GetFormalCharge(Chem.MolFromSmiles(s)) for _n, s, _k in S.TRAINING]
    assert (len(signs), signs.count(-1), signs.count(0), signs.count(1)) == (39, 25, 11, 3)
    assert len({n for n, _s, _k in S.TRAINING}) == 39


def test_known_surfactants():
    a, b = S.estimate(PFOA, "PFOA"), S.estimate(PFOS)
    assert a.charge == -1 and "ion" in a.notes[0]                       # the acid is taken as the ion it is in water
    assert a.log_kia == pytest.approx(-3.6, abs=0.1) and b.log_kia == pytest.approx(-2.7, abs=0.1)
    assert 5 < 1e3 * b.fall * b.molar_mass < 20                         # mg/L; the paper's line gives about 10 for PFOS
    assert S.estimate(PFOA, salt=True).kia_cm == pytest.approx(8.0 * a.kia_cm)
    assert S.estimate("CCO", salt=True).log_kia == S.estimate("CCO").log_kia          # salt is for ions


def test_the_curve_is_szyszkowskis_with_the_right_slope():
    e = S.estimate(PFOS)
    c = 1e-3 * e.a
    assert float(e.sigma_at(e.fall)) == pytest.approx(0.975 * e.sigma0, rel=1e-9)
    # Gibbs: the surface excess is the slope of the surface tension, at any concentration
    for c in (1e-3 * e.a, 0.5 * e.a, 3.0 * e.a):
        slope = 1e-3 * (float(e.sigma_at(c * 1.0001)) - float(e.sigma_at(c * 0.9999))) / (2e-4)                       # dσ/d ln c, N/m
        assert -slope / (e.ions * S.R * e.temperature) == pytest.approx(float(e.excess_at(c)), rel=1e-3)
    assert float(e.excess_at(1e-9)) / 1e-6 == pytest.approx(1e-2 * e.kia_cm, rel=1e-3)                                # m, in the dilute limit
    line = S.curve(e)
    assert line[0][1] > 0.99 * e.sigma0 and line[-1][1] < 0.7 * e.sigma0


def test_what_it_refuses_and_warns_about():
    with pytest.raises(S.SurfaceActivityError, match="not a SMILES"):
        S.estimate("nonsense((")
    with pytest.raises(S.SurfaceActivityError, match="counter-ion"):
        S.estimate("[Na+]." + PFOS)
    assert any("polar" in n for n in S.estimate("CCCCCCCC").notes)
    assert any("ammonium" in n for n in S.estimate("CCCCCCCCN").notes)
    assert not any("ammonium" in n for n in S.estimate("CCCCCCCC(=O)NC").notes)
    assert any("outside" in n for n in S.estimate("CO").notes)
    assert any("zwitterion" in n for n in S.estimate("CCCCCCCCCCCC[N+](C)(C)CC(=O)[O-]").notes)


def test_amounts_read_as_numbers():
    assert S.amount(1.4e-4, 413.0) == "0.14 mmol/L (58 mg/L)" or S.amount(1.4e-4, 413.0) == "140 µmol/L (58 mg/L)"
    assert S.amount(2e-2, 300.0) == "20 mmol/L (6 g/L)"
    assert S.amount(3e-9, 500.0) == "3 nmol/L (1.5 µg/L)"


def test_a_measured_isotherm_gives_the_same_quantity():
    e = S.estimate(PFOS)
    c = [0.0, *(e.a * x for x in (0.02, 0.05, 0.1, 0.3, 0.6, 1.0, 2.0, 4.0))]
    data = I.read_text("c (M)\tsigma (mN/m)\n" + "\n".join(f"{x:.8g}\t{float(e.sigma_at(x)):.6f}" for x in c))
    fit = I.fit_isotherm(data, ions=2, model="langmuir", cmc=None)
    assert fit.numbers()["log_kia_cm"] == pytest.approx(e.log_kia, abs=0.01)
    assert any("K_ia" in label for label, _v, _u in I.rows(fit))


def test_command_line(tmp_path, capsys):
    out, curve = tmp_path / "a.csv", tmp_path / "c.csv"
    assert cli.main(["surface-activity", f"PFOA={PFOA}", "--at", "1 mM", "--at", "10 mg/L", "--curve", str(curve), "--out", str(out)]) == 0
    text = capsys.readouterr().out
    assert "log K_ia -3.6 ± 0.3" in text and "mN/m" in text and "e+" not in text
    rows = list(csv.DictReader(out.open(encoding="utf-8")))
    assert rows[0]["name"] == "PFOA" and float(rows[0]["log_kia_cm"]) == pytest.approx(-3.57, abs=0.05)
    assert len(list(csv.DictReader(curve.open(encoding="utf-8")))) == 120
    assert cli.main(["surface-activity", PFOS, "--json", "--at", "0.1 mM"]) == 0
    got = json.loads(capsys.readouterr().out)[0]
    assert got["at"][0]["surface_tension_mN_m"] < 70 and math.isclose(got["at"][0]["mol_L"], 1e-4)
    assert cli.main(["surface-activity", PFOS, "--at", "a lot"]) == 1
    assert "a number and a unit" in capsys.readouterr().err


def test_as_columns_of_a_table():
    from quantabench.chem import extra_columns as X

    assert X.columns(["surface"]) == ["log_kia_estimate", "tension_falls_at_mg_L"]
    got = X.KINDS["surface"].compute(PFOA, {}, None) if hasattr(X.KINDS["surface"], "compute") else X._surface(PFOA, {}, None)
    assert got["log_kia_estimate"] == pytest.approx(-3.57, abs=0.05)


def test_a_table_takes_the_ion_as_the_run_has_it():
    from quantabench.chem import extra_columns as X

    ion = X.one("a", "CCCCCCCCCCCC[NH3+]", X.kinds(["surface"]), {})
    amine = X.one("b", "CCCCCCCCCCCCN", X.kinds(["surface"]), {})
    assert ion["log_kia_estimate"] < amine["log_kia_estimate"] - 1.0 and "neutral form" not in ion[X.NOTE]
    assert "draw it as the ammonium ion" in amine[X.NOTE]
