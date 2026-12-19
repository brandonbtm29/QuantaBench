"""Projected areas (chem.projected_area): the union-of-discs area against exact values (one disc, two crossing
discs, a row of discs, coincident discs, a fine raster), and the min / max / mean / principal-axis values of known
shapes (a sphere, a dumbbell, a rod, CF4, SF6, perfluoro-n-octane)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from quantabench.chem import descriptors as d
from quantabench.chem import projected_area as P
from quantabench.chem import radii as R


def _lens(dist: float, r: float) -> float:
    """Overlap area of two equal discs of radius r whose centres are ``dist`` apart."""
    if dist >= 2 * r:
        return 0.0
    return 2 * r * r * math.acos(dist / (2 * r)) - 0.5 * dist * math.sqrt(4 * r * r - dist * dist)


def test_one_sphere_casts_a_disc_every_way():
    out = P.projected_areas([[1.0, -2.0, 0.5]], [1.7])
    for key in P.KEYS:
        assert out[key] == pytest.approx(math.pi * 1.7 ** 2, rel=1e-12)


@pytest.mark.parametrize("dist", [0.3, 1.0, 2.0, 3.3, 5.0])
def test_two_discs_match_the_lens_formula(dist):
    r = 1.7
    got = P.areas([[0, 0, 0], [dist, 0, 0]], [r, r], [[0, 0, 1]])[0]
    assert got == pytest.approx(2 * math.pi * r * r - _lens(dist, r), rel=1e-10)


def test_coincident_and_nested_discs_count_once():
    # CO2 seen along its axis: the oxygens' discs lie inside carbon's
    co2 = P.areas([[0, 0, 0], [1.16, 0, 0], [-1.16, 0, 0]], [1.7, 1.52, 1.52], [[1, 0, 0]])[0]
    assert co2 == pytest.approx(math.pi * 1.7 ** 2, rel=1e-12)
    same = P.areas([[0, 0, 0], [0, 0, 1.0]], [1.5, 1.5], [[0, 0, 1]])[0]      # two identical discs
    assert same == pytest.approx(math.pi * 1.5 ** 2, rel=1e-12)


def test_union_area_matches_a_fine_raster():
    rng = np.random.default_rng(1)
    pos = rng.normal(size=(12, 3)) * 2.0
    rad = rng.uniform(1.2, 1.9, 12)
    direction = np.array([[0.3, 0.4, 0.87]])
    got = P.areas(pos, rad, direction)[0]
    u, v = P._bases(direction)
    xy = np.column_stack([pos @ u[0], pos @ v[0]])
    h = 0.01
    lo, hi = (xy - rad[:, None]).min(0), (xy + rad[:, None]).max(0)
    gx, gy = np.arange(lo[0], hi[0], h) + h / 2, np.arange(lo[1], hi[1], h) + h / 2
    covered = np.zeros((len(gx), len(gy)), bool)
    for (x, y), r in zip(xy, rad):
        covered |= (gx[:, None] - x) ** 2 + (gy[None, :] - y) ** 2 < r * r
    assert got == pytest.approx(covered.sum() * h * h, rel=1e-3)


def test_dumbbell_min_max_mean_and_axes():
    r, length = 1.7, 2.5
    out = P.projected_areas([[0, 0, 0], [length, 0, 0]], [r, r])
    side = 2 * math.pi * r * r - _lens(length, r)
    assert out["proj_area_min_A2"] == pytest.approx(math.pi * r * r, rel=1e-6)     # end-on
    assert out["proj_area_max_A2"] == pytest.approx(side, rel=1e-6)                # side-on
    assert out["proj_area_axis1_A2"] == pytest.approx(math.pi * r * r, rel=1e-9)   # axis 1 is the long one
    assert out["proj_area_axis2_A2"] == pytest.approx(side, rel=1e-9)
    # the mean over the hemisphere: A depends on cos θ = z only, and z is uniform on the hemisphere
    z = np.linspace(0.0, 1.0, 20001)
    a = np.array([2 * math.pi * r * r - _lens(length * math.sqrt(1 - zi * zi), r) for zi in z])
    exact = float(np.sum(0.5 * (a[1:] + a[:-1]) * np.diff(z)))
    assert out["proj_area_mean_A2"] == pytest.approx(exact, rel=2e-3)


def test_row_of_discs_is_a_rod():
    r, s, n = 1.5, 1.6, 8                       # neighbours overlap, next-nearest do not (2s > 2r)
    pos = [[k * s, 0.0, 0.0] for k in range(n)]
    out = P.projected_areas(pos, [r] * n)
    side = math.pi * r * r + (n - 1) * (math.pi * r * r - _lens(s, r))
    assert out["proj_area_min_A2"] == pytest.approx(math.pi * r * r, rel=1e-6)
    assert out["proj_area_max_A2"] == pytest.approx(side, rel=1e-6)
    assert out["proj_area_axis1_A2"] == pytest.approx(math.pi * r * r, rel=1e-9)


def _radii(mol: Chem.Mol) -> np.ndarray:
    return R.radii([a.GetAtomicNum() for a in mol.GetAtoms()], "bondi")


def test_cf4_and_sf6_are_nearly_round():
    # CF4 and SF6 at ideal geometries (C-F 1.32 Å, S-F 1.56 Å)
    t = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / math.sqrt(3)
    cf4 = P.projected_areas(np.vstack([[0, 0, 0], 1.32 * t]), [1.70] + [1.47] * 4)
    o = np.vstack([np.eye(3), -np.eye(3)])
    sf6 = P.projected_areas(np.vstack([[0, 0, 0], 1.56 * o]), [1.80] + [1.47] * 6)
    for out in (cf4, sf6):
        lo, hi, mean = out["proj_area_min_A2"], out["proj_area_max_A2"], out["proj_area_mean_A2"]
        assert lo <= mean <= hi
        assert hi / lo < 1.15                   # SF6: 1.13 between its 4-fold and 3-fold axes
    # SF6's largest shadow is down an S-F bond (a 4-fold axis: four F around S), its smallest down a 2-fold axis
    # (two pairs of F in line), a cusp the search reaches to about 0.01 %
    sf6_pos, sf6_r = np.vstack([[0, 0, 0], 1.56 * o]), [1.80] + [1.47] * 6
    assert sf6["proj_area_max_A2"] == pytest.approx(P.areas(sf6_pos, sf6_r, [[0, 0, 1]])[0], rel=1e-6)
    two_fold = P.areas(sf6_pos, sf6_r, [[1, 1, 0]])[0]
    assert two_fold - 1e-9 <= sf6["proj_area_min_A2"] <= two_fold * 1.0003


def test_perfluorooctane_is_a_rod_and_matches_dense_sampling():
    m = Chem.AddHs(Chem.MolFromSmiles("FC(F)(F)" + "C(F)(F)" * 6 + "C(F)(F)F"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    pos, rad = m.GetConformer().GetPositions(), _radii(m)
    out = P.projected_areas(pos, rad)
    dense = P.areas(pos, rad, P.hemisphere_directions(3000))     # about 2.6° apart: the search goes finer
    assert out["proj_area_max_A2"] / out["proj_area_min_A2"] > 1.5
    assert out["proj_area_min_A2"] <= dense.min() + 1e-9
    assert out["proj_area_min_A2"] == pytest.approx(dense.min(), rel=1e-2)
    assert out["proj_area_max_A2"] >= dense.max() - 1e-9
    assert out["proj_area_max_A2"] == pytest.approx(dense.max(), rel=1e-2)
    assert out["proj_area_mean_A2"] == pytest.approx(dense.mean(), rel=2e-3)
    assert out["proj_area_axis1_A2"] == pytest.approx(out["proj_area_min_A2"], rel=0.05)   # end-on
    assert out["proj_area_axis1_A2"] < out["proj_area_axis2_A2"] < out["proj_area_max_A2"] * 1.001


def test_descriptors_carry_the_projected_areas():
    m = Chem.AddHs(Chem.MolFromSmiles("FC(F)(F)C(F)(F)C(=O)O"))
    cids = list(AllChem.EmbedMultipleConfs(m, 2, randomSeed=3))
    ens = d.ensemble_descriptors(m, cids, np.array([0.75, 0.25]))
    for key in P.KEYS:
        assert ens[f"{key}_best"] > 0
        lo, hi = sorted(d.conformer_descriptors(m, c)[key] for c in cids)
        assert lo - 1e-9 <= ens[f"{key}_boltz"] <= hi + 1e-9
    spartan = d.conformer_descriptors(m, cids[0], d.SurfaceOptions.make("spartan"))
    assert spartan["proj_area_mean_A2"] > ens["proj_area_mean_A2_best"]       # carbon 1.92 Å instead of 1.70
