"""The monolayer calculator (chem.monolayer) and ``quantabench-cli monolayer``: area per molecule, Γmax, amounts,
packing names, orientations from descriptors, SMILES and run-folder inputs."""

from __future__ import annotations

import csv
import json
import math

import pytest

from quantabench import cli
from quantabench.chem import monolayer as ML
from quantabench.chem import projected_area as P

PFOA = "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"


def test_area_per_molecule_and_surface_excess():
    layer = ML.Monolayer(30.0, 1.0, 414.07)
    assert layer.area_per_molecule_A2 == 30.0 and layer.molecules_per_nm2 == pytest.approx(100 / 30)
    assert layer.gamma_max_mol_m2 == pytest.approx(1 / (6.02214076e23 * 30e-20))
    assert layer.gamma_max_umol_m2 == pytest.approx(5.5353, rel=1e-4)
    assert layer.gamma_max_mg_m2 == pytest.approx(layer.gamma_max_mol_m2 * 414.07e3)
    hexed = ML.Monolayer(30.0)
    assert ML.HEXAGONAL == pytest.approx(0.9069, abs=1e-4)
    assert hexed.area_per_molecule_A2 == pytest.approx(30.0 / 0.9069, rel=1e-4)
    # an amount covers the area that holds it
    moles = 2e-6
    assert hexed.moles_on(hexed.area_covered_m2(moles)) == pytest.approx(moles)
    assert ML.Monolayer(30.0).mass_on_g(1.0) is None


def test_amounts_and_packings():
    assert ML.parse_amount("5 mg", 500.0) == pytest.approx(1e-5)
    assert ML.parse_amount("2 umol") == pytest.approx(2e-6)
    assert ML.parse_amount("2µmol") == pytest.approx(2e-6)
    assert ML.parse_amount("1e-3 mol") == pytest.approx(1e-3)
    with pytest.raises(ValueError, match="molar mass"):
        ML.parse_amount("5 mg")
    with pytest.raises(ValueError):
        ML.parse_amount("5 bananas")
    assert ML.packing_fraction("rsa") == 0.547
    assert ML.packing_fraction("hex") == ML.packing_fraction("hexagonal") == ML.HEXAGONAL
    assert ML.packing_fraction("0.8") == 0.8
    for bad in (0, 1.5, "dense"):
        with pytest.raises(ValueError):
            ML.packing_fraction(bad)
    with pytest.raises(ValueError):
        ML.Monolayer(0.0)


def test_orientations_pick_their_projected_area():
    desc = {"proj_area_min_A2_boltz": 30.0, "proj_area_max_A2_boltz": 60.0, "proj_area_mean_A2_boltz": 50.0,
            "proj_area_min_A2_best": 29.0, "mol_weight": "414.07"}
    assert ML.from_descriptors(desc).projected_area_A2 == 30.0                     # upright by default
    assert ML.from_descriptors(desc, "flat").projected_area_A2 == 60.0
    assert ML.from_descriptors(desc, "random").projected_area_A2 == 50.0
    assert ML.from_descriptors(desc, suffix="_best").projected_area_A2 == 29.0
    assert ML.from_descriptors(desc).molar_mass == pytest.approx(414.07)
    with pytest.raises(ValueError, match="proj_area_max_A2_best"):
        ML.from_descriptors(desc, "flat", suffix="_best")
    with pytest.raises(ValueError):
        ML.from_descriptors(desc, "sideways")


def test_cli_typed_area(capsys):
    assert cli.main(["monolayer", "--area", "30", "--packing", "1", "--molar-mass", "414.07",
                     "--surface-m2", "2", "--amount", "1 umol", "--json"]) == 0
    row = json.loads(capsys.readouterr().out)[0]
    assert row["gamma_max_umol_m2"] == pytest.approx(5.5353, rel=1e-4)
    assert row["fits_umol"] == pytest.approx(2 * 5.5353, rel=1e-4)
    assert row["area_covered_m2"] == pytest.approx(1 / 5.5353, rel=1e-4)
    assert cli.main(["monolayer", "--area", "30", PFOA]) == 2          # one source only


def test_cli_smiles_quick_estimate(capsys):
    assert cli.main(["monolayer", "PFOA:" + PFOA, "--conformers", "2", "--radii", "bondi",
                     "--orientation", "all"]) == 0
    out = capsys.readouterr().out
    lines = [ln for ln in out.splitlines() if ln.startswith("PFOA")]
    assert [ln.split()[1] for ln in lines] == ["upright", "flat", "random"]
    upright, flat = float(lines[0].split()[2]), float(lines[1].split()[2])
    assert 25 < upright < flat < 90


def test_cli_run_folder(tmp_path, capsys):
    assert cli.main(["build", f"{PFOA} PFOA", "--method", "mmff", "--max-confs", "2", "--gpu", "off",
                     "--out", str(tmp_path)]) == 0
    run = next(p for p in tmp_path.iterdir() if (p / "descriptors.csv").is_file())
    with (run / "descriptors.csv").open(encoding="utf-8") as fh:
        row = next(csv.DictReader(fh))
    for key in P.KEYS:
        assert float(row[f"{key}_boltz"]) > 0 and float(row[f"{key}_best"]) > 0
    capsys.readouterr()
    assert cli.main(["monolayer", "--run", str(run), "--orientation", "flat", "--json"]) == 0
    got = json.loads(capsys.readouterr().out)[0]
    assert got["id"] == "PFOA" and got["orientation"] == "flat"
    assert got["projected_area_A2"] == pytest.approx(float(row["proj_area_max_A2_boltz"]))
    assert got["molar_mass"] == pytest.approx(float(row["mol_weight"]))
    assert math.isclose(got["area_per_molecule_A2"], got["projected_area_A2"] / ML.HEXAGONAL)
