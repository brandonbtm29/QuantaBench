"""analysis.isotherm (ISO-1): surface tension against concentration, and the command line for it."""

import json
import math

import numpy as np
import pytest

from quantabench.analysis import isotherm as I
from quantabench.cli import main

RT = I.R * 298.15


def made(ions=1.0, gamma=3.5e-6, k=645.0, a=0.0, cmc=None, noise=0.0, lo=5e-5, hi=3e-2, n=14, s0=72.0) -> I.Data:
    c = np.geomspace(lo, hi, n)
    s = s0 - I.pressure(I.coverage(k * (np.minimum(c, cmc) if cmc else c), a), gamma, a, ions * RT)
    return I.Data(c, s + np.random.default_rng(3).normal(0, noise, n), s0)


def test_frumkin_without_interaction_is_langmuir():
    kc = np.array([1e-4, 0.1, 1.0, 50.0])
    assert I.coverage(kc) == pytest.approx(kc / (1 + kc))
    assert I.coverage(kc, 1e-12) == pytest.approx(kc / (1 + kc), rel=1e-6)
    theta = I.coverage(kc, 1.2)                                                       # and the inverse holds with one
    assert theta / (1 - theta) * np.exp(-2.4 * theta) == pytest.approx(kc, rel=1e-6)


def test_the_equation_of_state_obeys_gibbs():
    c, dc = 2e-3, 1e-7
    for a, m in ((0.0, "langmuir"), (0.8, "frumkin"), (-1.5, "frumkin"), (0.0, "volmer")):
        pi = [float(I.pressure(I.coverage(500 * x, a, m), 3e-6, a, 2 * RT, m)) for x in (c - dc, c + dc)]
        slope = (pi[1] - pi[0]) * 1e-3 / (2 * dc) * c                                 # dΠ/d ln c = n R T Γ
        assert slope / (2 * RT) == pytest.approx(3e-6 * float(I.coverage(500 * c, a, m)), rel=1e-4)
        assert float(I.concentration(I.coverage(500 * c, a, m), a, m)) == pytest.approx(500 * c, rel=1e-6)


@pytest.mark.parametrize("ions", [1.0, 2.0])
def test_exact_data_come_back(ions):
    f = I.fit_isotherm(made(ions), ions=ions, model="langmuir")
    assert (f.gamma_max, f.K) == (pytest.approx(3.5e-6, rel=1e-4), pytest.approx(645, rel=1e-3))
    assert f.cmc is None and f.rms < 1e-3
    assert f.numbers()["area_min_A2"] == pytest.approx(47.44, abs=0.01)
    assert (f.numbers()["dG_ads_kJ_mol"] is None) == (ions == 2.0)


def test_a_known_isotherm_of_pfoa_salts():
    """Wang & Niven 2021 fit PFOA salts with p = 17.52 mN/m and q = 644.88 L/mol: with n = 2, 3.53 µmol/m²."""
    c = np.geomspace(1e-4, 2e-2, 12)
    f = I.fit_isotherm(I.Data(c, 72.0 - 17.52 * np.log1p(644.88 * c), 72.0), ions=2.0)
    assert f.model == "langmuir" and 1e6 * f.gamma_max == pytest.approx(17.52 / (2 * RT) * 1e3, rel=1e-3)
    assert float(f.pressure_at_area(60.0)) == pytest.approx(-17.52 * math.log1p(-f.numbers()["area_min_A2"] / 60.0), rel=1e-3)


def test_the_plateau_is_found_only_when_it_is_there():
    f = I.fit_isotherm(made(2.0, cmc=0.008, noise=0.15), ions=2.0)
    assert f.cmc == pytest.approx(0.008, rel=0.08)
    assert abs(f.numbers()["cmc_mM"] - 8.0) < 3 * f.errors["cmc_mM"] + 0.2
    assert I.fit_isotherm(made(2.0, noise=0.15), ions=2.0).cmc is None
    given = I.fit_isotherm(made(2.0, cmc=0.008, noise=0.15), ions=2.0, cmc=0.007)     # the points above it are left out
    assert given.cmc == 0.007 and given.n_points == int((made().c <= 0.007).sum())


def test_the_area_from_the_slope_alone():
    exact = made(2.0, hi=0.026, n=20)
    area, err = I.slope_area(exact, 72.0, 2 * RT)
    true = 1e20 / (I.AVOGADRO * 3.5e-6) * (1 + 1 / (645 * 0.026))
    assert area == pytest.approx(true, rel=0.05) and 0 < err < 1
    d = made(2.0, cmc=0.012, noise=0.1, n=24)
    f = I.fit_isotherm(d, ions=2.0)
    area, err = I.slope_area(d, 72.0, 2 * RT, f.cmc)
    assert abs(area - float(f.area_at(f.cmc))) < 3 * err + 3
    assert f.numbers()["area_slope_A2"] == area and f.errors["area_slope_A2"] == err
    assert I.slope_area(made(n=5), 72.0, RT) is None                                   # too few points with a pressure


def test_the_same_pressure_can_have_another_area():
    """9 mM ammonium perfluorooctanoate: Wang and Niven's Langmuir curve has the pressure Ottewill and Ottewill (1998) measured,
    33.5 mN/m, and a larger area than their neutrons saw, 47 ± 2 Å²."""
    c = np.geomspace(1e-4, 2.6e-2, 12)
    f = I.fit_isotherm(I.Data(c, 72.0 - 17.52 * np.log1p(644.88 * c), 72.0), ions=2.0, cmc=None)
    assert 72.0 - float(f.sigma_at(9e-3)) == pytest.approx(33.5, abs=0.3)
    assert float(f.area_at(9e-3)) == pytest.approx(55, abs=0.5)


def test_frumkin_only_when_the_molecules_feel_each_other():
    f = I.fit_isotherm(made(a=1.4, noise=0.1, k=300))
    assert f.model == "frumkin" and f.a == pytest.approx(1.4, abs=0.25)
    assert "Langmuir's fits clearly worse" in " ".join(f.notes)
    assert I.fit_isotherm(made(noise=0.1)).model == "langmuir"


def test_volmer_when_the_data_say_so_and_named_when_they_do_not():
    c = np.geomspace(1e-4, 2.6e-2, 20)
    s = 72.0 - I.pressure(I.coverage(450 * c, 0.0, "volmer"), 5.5e-6, 0.0, 2 * RT, "volmer")
    rng = np.random.default_rng(1)
    f = I.fit_isotherm(I.Data(c, s + rng.normal(0, 0.02, 20), 72.0), ions=2.0)
    assert f.model == "volmer" and 1e6 * f.gamma_max == pytest.approx(5.5, abs=0.2)
    noisy = I.fit_isotherm(I.Data(c, s + rng.normal(0, 1.0, 20), 72.0), ions=2.0)               # too noisy to tell: Langmuir's, and a note
    assert noisy.model == "langmuir" and any(n.startswith("Volmer's isotherm fits these points as well") for n in noisy.notes)


@pytest.mark.parametrize("model", ["frumkin", "volmer"])
def test_there_and_back(model):
    f = I.fit_isotherm(made(a=0.9), model=model)
    area = float(f.area_at(1e-3))
    assert float(f.concentration_at_area(area)) == pytest.approx(1e-3, rel=1e-6)
    assert float(f.pressure_at_area(area)) == pytest.approx(f.sigma0 - float(f.sigma_at(1e-3)), rel=1e-6)
    assert float(f.sigma0 - f.sigma_at(f.concentration_at_pressure(20.0))) == pytest.approx(20.0, abs=1e-6)
    assert f.concentration_at_pressure(5000.0) is None or f.concentration_at_pressure(5000.0) > 1
    assert math.isnan(float(f.concentration_at_area(20.0)))


def test_what_the_reader_should_know():
    f = I.fit_isotherm(made(hi=6e-4, noise=0.02))
    assert any("extrapolation" in n for n in f.notes)
    with pytest.raises(I.IsothermError, match="falls by only"):
        I.fit_isotherm(made(hi=6e-5))
    with pytest.raises(I.IsothermError, match="Gibbs' n"):
        I.fit_isotherm(made(), ions=9)
    with pytest.raises(I.IsothermError, match="unknown model"):
        I.fit_isotherm(made(), model="hill")
    no_water = made()
    no_water.sigma0 = None
    assert any("water's, 71.97" in n for n in I.fit_isotherm(no_water).notes)


def test_tables():
    d = I.read_text("c (mM),surface tension (mN/m)\n0,72\n0,71.8\n1,65\n3,58\n10,48\n30,38\n")
    assert d.sigma0 == pytest.approx(71.9) and d.c == pytest.approx([1e-3, 3e-3, 1e-2, 3e-2]) and d.unit == "mM"
    d = I.read_text("gamma\tconc_mg/L\n60\t414.07\n50\t4140.7\n40\t8281.4\n30\t41407\n", molar_mass=414.07)      # any order, any separator
    assert d.c == pytest.approx([1e-3, 1e-2, 2e-2, 1e-1])
    d = I.read_text("c (µM);σ\n1,5;70\n15;60\n150;50\n1500;40\n")                                  # a decimal comma
    assert d.c[0] == pytest.approx(1.5e-6)
    assert I.read_text("1 70\n2 60\n3 50\n4 40\n", unit="mM").c[0] == pytest.approx(1e-3)            # no titles
    for text, why in (("c (mM),x\n1,2\n", "surface tension"), ("a,sigma\n1,2\n", "concentration"), ("c,sigma\n1,70\n2,60\n3,50\n4,40\n", "unit"),
                      ("c (mg/L),sigma\n1,70\n2,60\n3,50\n4,40\n", "molar mass"), ("c (mM),sigma\n1,70\n2,60\n", "2 points"),
                      ("c (mM),sigma\n1,.070\n2,.060\n3,.050\n4,.040\n", "N/m"), ("c (mM),sigma\n-1,70\n2,60\n3,50\n4,40\n", "below 0"),
                      ("", "no table")):
        with pytest.raises(I.IsothermError, match=why):
            I.read_text(text)


def film(folder, area, pressure, per_side=12):
    folder.mkdir()
    (folder / "water_slab.json").write_text(json.dumps(
        {"name": folder.name, "per_side": per_side, "area_per_molecule_A2": area, "pressure_mN_m": pressure, "pressure_se": 0.6,
         "structure": {"film": {"area_per_molecule_A2": area and area + 1.0}}}))
    return folder


def test_films_beside_the_curve(tmp_path):
    f = I.fit_isotherm(made(2.0), ions=2.0)
    films = I.read_films([film(tmp_path / "loose", 80, 12.0), film(tmp_path / "tight", 30, 45.0), film(tmp_path / "clean", None, None, 0)])
    assert [x.name for x in films] == ["loose", "tight"] and films[0].area == 81.0
    loose, tight = I.compare_films(f, films)
    assert loose["concentration_mM"] == pytest.approx(1e3 * float(f.concentration_at_area(81.0)))
    assert loose["measured_pressure_mN_m"] == pytest.approx(float(f.pressure_at_area(81.0)))
    assert tight["concentration_mM"] is None
    text = I.format_report(f, [loose, tight])
    assert "| loose | 81.0 |" in text and "denser than the fit allows" in text
    with pytest.raises(I.IsothermError, match="clean water"):
        I.read_films([film(tmp_path / "alone", 60, None)])
    with pytest.raises(I.IsothermError, match="water-slab-properties"):
        I.read_films([tmp_path])


def test_command_line(tmp_path, capsys):
    d = made(2.0, cmc=0.008, noise=0.1)
    path = tmp_path / "pfas.csv"
    path.write_text("c (mM),surface tension (mN/m)\n0,72\n" + "".join(f"{1e3 * c:.6g},{s:.3f}\n" for c, s in zip(d.c, d.sigma, strict=True)))
    assert main(["isotherm", str(path), "--ionic", "--out", str(tmp_path / "curve.csv")]) == 0
    out = capsys.readouterr().out
    assert "Critical micelle concentration" in out and "Gibbs' n = 2" in out
    assert (tmp_path / "curve.csv").read_text().startswith("c_mol_L,sigma_mN_m,area_per_molecule_A2")
    assert main(["isotherm", str(path), "--ionic", "--json", "--cmc", "8", "--films", str(film(tmp_path / "f", 70, 20.0))]) == 0
    got = json.loads(capsys.readouterr().out)
    assert got["cmc_mM"] == 8.0 and got["films"][0]["film"] == "f"
    assert main(["isotherm", str(path), "--cmc", "soon"]) == 2
    assert main(["isotherm", str(tmp_path / "none.csv")]) == 2


def test_lines_without_numbers_are_counted():
    text = "c (mM)\tsurface tension (mN/m)\n0\t72\n1\t70\n2\tn.d.\n3\t66\n5\t62\n8\t57\n\t\n"
    d = I.read_text(text)
    assert len(d.c) == 4 and d.sigma0 == 72.0 and d.notes == ["1 line without two numbers left out"]


def test_units_as_papers_write_them():
    for text in ("mmol/L", "mM", "mmol L-1", "mmol·L⁻¹", "mmol dm⁻³", "mmol/dm3", "mol m-3", "mol·m−3"):
        assert I.to_molar([2.0], text)[0] == pytest.approx(2e-3), text
    assert I.to_molar([414.0], "mg L-1", 414.07)[0] == pytest.approx(1e-3, rel=1e-3)
