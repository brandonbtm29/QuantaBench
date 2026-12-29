"""Graphite slabs (build.surfaces) and molecular surfaces / GIPF descriptors (chem.surfaces)."""

import os
import subprocess
import time

import numpy as np
import pytest
from ase import Atoms

from quantabench.build import surfaces
from quantabench.chem import cube as cm
from quantabench.chem import surfaces as msurf

B = cm.BOHR_A
K = msurf.COULOMB_KCAL


def test_graphite_geometry():
    slab = surfaces.graphite_slab(4, 3, layers=2, vacuum=20)
    assert len(slab) == 4 * 4 * 3 * 2
    d = slab.get_all_distances(mic=True)
    np.fill_diagonal(d, 99)
    assert np.isclose(d.min(), surfaces.CC_BOND, atol=1e-3)
    # every atom has exactly three in-plane neighbours at 1.42 Å
    assert ((np.abs(d - surfaces.CC_BOND) < 0.01).sum(axis=1) == 3).all()
    z = sorted(set(np.round(slab.positions[:, 2], 3)))
    assert np.isclose(z[1] - z[0], surfaces.INTERLAYER)
    assert not surfaces.min_distance_report(slab, 1.0)


def test_place_molecule():
    slab = surfaces.graphite_slab(8, 5, layers=2)
    mol = Atoms("CO2", positions=[[0, 0, 0], [1.16, 0, 0], [-1.16, 0, 0]])
    system = surfaces.place_on_surface(slab, mol, height=3.0, orientation="flat")
    assert len(system) == len(slab) + 3
    tags = system.get_tags()
    vertical = system.positions[tags == 1, 2].min() - system.positions[tags == 0, 2].max()
    assert np.isclose(vertical, 3.0)
    assert surfaces.surface_adsorbate_gap(system) >= 3.0 - 1e-6
    assert (system.get_tags() == 1).sum() == 3


# ====================================================================== molecular surfaces (chem.surfaces)
def _sphere_cubes(r0_A=2.0, h=0.2, decay=0.6, iso=0.002, axes=None, pad=2.5, charges=((0.0, 0.0, 0.0, 1.0),)):
    """Density A·exp(-r/a) (bohr units) that equals ``iso`` at r0, and the ESP (hartree/e) of point charges
    (x, y, z in Å, q in e), on the same grid."""
    r0 = r0_A / B
    amp = iso * np.exp(r0 / decay)
    axes = np.eye(3) * h if axes is None else np.asarray(axes, float)
    n = int(np.ceil(2 * (r0 + pad) / h)) + 1
    origin = -0.5 * (n - 1) * axes.sum(axis=0) + np.array([0.013, -0.021, 0.007])  # break grid symmetry
    proto = cm.Cube(origin, axes, np.zeros((n, n, n)), [1], [[0.0, 0.0, 0.0]], "synthetic\nsphere")
    p = proto.points_A() / B
    dens = proto.with_data(amp * np.exp(-np.linalg.norm(p, axis=1) / decay))
    pot = np.zeros(len(p))
    for x, y, z, q in charges:
        pot += q / np.maximum(np.linalg.norm(p - np.array([x, y, z]) / B, axis=1), 1e-9)
    return dens, dens.with_data(pot)


def _outward(surf, center=(0.0, 0.0, 0.0)):
    radial = surf.points - np.asarray(center)
    radial /= np.linalg.norm(radial, axis=1)[:, None]
    return np.einsum("ij,ij->i", surf.point_normals, radial)


def test_density_sphere_area_and_volume():
    dens, _ = _sphere_cubes()
    assert dens.shape[0] < 100
    surf = msurf.density_surface(dens, 0.002)
    d = msurf.gipf_descriptors(surf)
    assert set(d) == {"surf_area_A2", "surf_volume_A3"}
    assert d["surf_area_A2"] == pytest.approx(4 * np.pi * 2.0**2, rel=0.01)
    assert d["surf_volume_A3"] == pytest.approx(4 / 3 * np.pi * 2.0**3, rel=0.01)
    assert surf.is_all_triangles
    dots = _outward(surf)
    assert dots.mean() > 0.99 and dots.min() > 0.5           # normals point outward (to lower density)
    np.testing.assert_allclose(msurf.vertex_areas(surf).sum(), d["surf_area_A2"])


def test_density_sphere_on_skewed_grid():
    """Non-orthogonal cube axes go through a StructuredGrid and the general contour filter."""
    h = 0.25
    axes = [[h, 0.0, 0.0], [0.06, h, 0.0], [0.03, -0.04, h]]
    dens, esp = _sphere_cubes(h=h, axes=axes, pad=3.0)
    assert not dens.is_orthogonal and dens.shape[0] < 100
    surf, v = msurf.qm_esp_surface(dens, esp, 0.002)
    d = msurf.gipf_descriptors(surf, v)
    assert d["surf_area_A2"] == pytest.approx(4 * np.pi * 2.0**2, rel=0.02)
    assert d["surf_volume_A3"] == pytest.approx(4 / 3 * np.pi * 2.0**3, rel=0.02)
    assert d["esp_mean_kcal"] == pytest.approx(K / 2.0, rel=0.01)
    assert _outward(surf).mean() > 0.99


def test_point_charge_esp_is_constant_on_the_sphere():
    """A +1 e point charge at the center: V = kq/r0 = 166.03 kcal/mol everywhere on the r0 = 2 Å sphere."""
    dens, esp = _sphere_cubes()
    d = msurf.surface_descriptors(dens, esp, iso=0.002)
    target = K * 1.0 / 2.0
    for key in ("esp_mean_kcal", "esp_min_kcal", "esp_max_kcal", "esp_mean_pos_kcal"):
        assert d[key] == pytest.approx(target, rel=0.005), key
    assert d["esp_sigma2_pos"] < 0.05 and d["esp_sigma2_neg"] == 0.0 and d["esp_nu"] == 0.0
    assert d["esp_pi"] < 0.2
    assert d["esp_area_neg_A2"] == 0.0 and d["esp_mean_neg_kcal"] == 0.0
    assert d["esp_area_pos_A2"] == pytest.approx(d["surf_area_A2"])
    assert set(d) == set(msurf.DESCRIPTOR_KEYS) and all(isinstance(x, float) for x in d.values())


def test_dipole_gives_balanced_potential():
    """±0.5 e at z = ±0.5 Å: mirror-symmetric ESP, so σ²+ = σ²-, ν = 0.25, V̄ = 0, A+ = A-."""
    dens, esp = _sphere_cubes(charges=((0, 0, 0.5, 0.5), (0, 0, -0.5, -0.5)))
    d = msurf.surface_descriptors(dens, esp)
    assert d["esp_nu"] == pytest.approx(0.25, abs=0.002)
    assert d["esp_sigma2_pos"] == pytest.approx(d["esp_sigma2_neg"], rel=0.03)
    assert d["esp_sigma2_tot"] == pytest.approx(d["esp_sigma2_pos"] + d["esp_sigma2_neg"])
    assert d["esp_max_kcal"] == pytest.approx(-d["esp_min_kcal"], rel=0.02)
    assert d["esp_mean_pos_kcal"] == pytest.approx(-d["esp_mean_neg_kcal"], rel=0.02)
    assert abs(d["esp_mean_kcal"]) < 0.02 * d["esp_max_kcal"]
    assert d["esp_area_pos_A2"] == pytest.approx(d["esp_area_neg_A2"], rel=0.02)
    # analytic extremes on the poles: k (q/(r0-d) - q/(r0+d)) with r0 = 2, d = 0.5
    assert d["esp_max_kcal"] == pytest.approx(K * 0.5 * (1 / 1.5 - 1 / 2.5), rel=0.02)
    assert d["esp_pi"] > 0


def test_gipf_formulas_on_a_hand_checked_mesh():
    """Irregular tetrahedron: vertex weights differ, so area weighting matters; compare with a direct sum."""
    import pyvista as pv

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    faces = np.array([[3, 0, 2, 1], [3, 0, 1, 3], [3, 0, 3, 2], [3, 1, 2, 3]]).ravel()
    mesh = pv.PolyData(pts, faces)
    v = np.array([3.0, -1.0, -2.0, 0.5])
    big = np.sqrt(3) / 2                                     # area of the slanted face
    w = np.array([1.5, 1.0 + big, 1.0 + big, 1.0 + big]) / 3  # 1/3 of each adjacent triangle's area
    np.testing.assert_allclose(msurf.vertex_areas(mesh), w)
    d = msurf.gipf_descriptors(mesh, v)
    assert d["surf_area_A2"] == pytest.approx(1.5 + big)
    assert d["surf_volume_A3"] == pytest.approx(1 / 6)
    mean = (w * v).sum() / w.sum()
    p, n = v > 0, v < 0
    mp, mn = (w[p] * v[p]).sum() / w[p].sum(), (w[n] * v[n]).sum() / w[n].sum()
    s2p = (w[p] * (v[p] - mp) ** 2).sum() / w[p].sum()
    s2n = (w[n] * (v[n] - mn) ** 2).sum() / w[n].sum()
    expect = {"esp_mean_kcal": mean, "esp_mean_pos_kcal": mp, "esp_mean_neg_kcal": mn, "esp_sigma2_pos": s2p,
              "esp_sigma2_neg": s2n, "esp_sigma2_tot": s2p + s2n, "esp_nu": s2p * s2n / (s2p + s2n) ** 2,
              "esp_pi": (w * np.abs(v - mean)).sum() / w.sum(), "esp_min_kcal": -2.0, "esp_max_kcal": 3.0}
    # A+ and A-: each face cut at its V = 0 line (V linear on a face), by hand: the corner alone on its side keeps
    # t_q t_r of the face, t = V_p / (V_p - V_q). Faces (0,2,1), (0,1,3), (0,3,2) of area 1/2 and the slanted one
    a_pos = (0.5 * ((3 / 5) * (3 / 4) + (1 - (1 / 4) * (1 / 1.5)) + (1 - (2 / 5) * (2 / 2.5)))
             + big * (1 / 3) * (0.5 / 2.5))
    expect.update({"esp_area_pos_A2": a_pos, "esp_area_neg_A2": 1.5 + big - a_pos})
    for key, val in expect.items():
        assert d[key] == pytest.approx(val), key
    assert d["esp_mean_kcal"] != pytest.approx(v.mean())     # not the plain vertex average
    # Spartan-style polar areas: |V| above 75/100/125 kJ/mol (17.9/23.9/29.9 kcal/mol)
    d = msurf.gipf_descriptors(mesh, np.array([30.0, -20.0, -25.0, 5.0]))
    assert d["esp_polar_area_75_A2"] == pytest.approx(w[:3].sum())        # 30, 20 and 25 kcal/mol
    assert d["esp_polar_area_100_A2"] == pytest.approx(w[0] + w[2])       # 30 and 25
    assert d["esp_polar_area_125_A2"] == pytest.approx(w[0])              # 30 only


def test_positive_and_negative_areas_are_split_at_the_zero_line():
    """ENG-3: A+ and A- cut the triangles at V = 0, so a linear V on a flat sheet gives the exact areas however
    coarse the mesh, where summing the vertices' areas by their sign does not."""
    import pyvista as pv

    sheet = pv.Plane(i_size=1.0, j_size=2.0, i_resolution=5, j_resolution=3).triangulate()   # float32 points
    x = np.asarray(sheet.points)[:, 0]                            # -0.5 ... 0.5
    for x0 in (0.13, -0.31, 0.0, 0.5):
        a_pos, a_neg = msurf.signed_areas(sheet, x - x0)
        assert a_pos == pytest.approx(2.0 * (0.5 - x0), abs=1e-6) and a_pos + a_neg == pytest.approx(2.0)
    w = msurf.vertex_areas(sheet)
    assert w[x > 0.13].sum() != pytest.approx(2.0 * 0.37, abs=1e-3)   # per vertex: off by a row of triangles
    d = msurf.gipf_descriptors(sheet, 10.0 * (x - 0.13))
    assert d["esp_area_pos_A2"] == pytest.approx(0.74) and d["esp_area_neg_A2"] == pytest.approx(1.26)
    assert msurf.signed_areas(sheet, np.full(len(x), 2.0)) == pytest.approx((2.0, 0.0))


def test_esp_distribution_descriptors_and_profile(tmp_path):
    """The ESP distribution: area per 25 kJ/mol interval (descriptors) and per 5 kJ/mol (the saved profile)."""
    import pyvista as pv

    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    faces = np.array([[3, 0, 2, 1], [3, 0, 1, 3], [3, 0, 3, 2], [3, 1, 2, 3]]).ravel()
    mesh = pv.PolyData(pts, faces)
    w = msurf.vertex_areas(mesh)
    kj = np.array([-300.0, -12.0, 3.0, 110.0])               # kJ/mol: low tail, [-25, 0), [0, 25), [100, 125)
    d = msurf.gipf_descriptors(mesh, kj / msurf.KJ_PER_KCAL)
    keys = msurf.esp_bin_keys()
    assert len(keys) == 22 and keys[0] == "esp_area_below_m250_A2" and keys[-1] == "esp_area_above_p250_A2"
    assert "esp_area_m025_p000_A2" in keys and "esp_area_p000_p025_A2" in keys
    assert set(keys) <= set(d) and set(keys) <= set(msurf.DESCRIPTOR_KEYS)
    assert sum(d[k] for k in keys) == pytest.approx(d["surf_area_A2"])
    assert d["esp_area_below_m250_A2"] == pytest.approx(w[0])
    assert d["esp_area_m025_p000_A2"] == pytest.approx(w[1])
    assert d["esp_area_p000_p025_A2"] == pytest.approx(w[2])
    assert d["esp_area_p100_p125_A2"] == pytest.approx(w[3])
    assert d["esp_area_m250_m225_A2"] == 0.0
    # the finer profile over the molecule's own range: -300 ... 110 kJ/mol in 5 kJ/mol intervals
    prof = msurf.esp_profile(mesh, kj / msurf.KJ_PER_KCAL)
    assert prof["unit"] == "kJ/mol" and prof["bin_kjmol"] == 5.0 and prof["lo_kjmol"] == -300.0
    edges = msurf.profile_edges(prof)
    assert edges[0] <= kj.min() and edges[-1] > kj.max() and len(prof["area_A2"]) == len(edges) - 1
    assert sum(prof["area_A2"]) == pytest.approx(prof["total_area_A2"]) == pytest.approx(d["surf_area_A2"])
    assert msurf.profile_area(prof, -15, -10) == pytest.approx(w[1])
    # polar areas from the profile agree with the descriptors (no vertex on a threshold)
    for t in msurf.POLAR_ESP_KJMOL:
        assert msurf.profile_polar_area(prof, t) == pytest.approx(d[f"esp_polar_area_{t}_A2"])
    assert msurf.profile_polar_area(prof, 50) == pytest.approx(w[0] + w[3])
    lines = msurf.profile_csv(prof).splitlines()
    assert lines[0] == "lo_kjmol,hi_kjmol,area_A2" and lines[1].startswith("-300,-295,")
    assert len(lines) == len(prof["area_A2"]) + 1
    with pytest.raises(ValueError, match="positive"):
        msurf.esp_profile(mesh, kj, bin_kjmol=0)


def test_qm_surface_profile_is_saved_but_not_a_descriptor(tmp_path):
    from quantabench.chem import export, qm

    prof = {"unit": "kJ/mol", "bin_kjmol": 5.0, "lo_kjmol": -10.0, "area_A2": [1.5, 2.0, 0.0, 3.25],
            "total_area_A2": 6.75}
    q = {"level": "wb97x-d/6-31g*", "surface": {"surf_area_A2": 6.75, "esp_area_m025_p000_A2": 3.5,
                                                 "esp_profile": prof, "iso_au": 0.002}}
    d = qm.qm_descriptors(q)
    assert d["qm_surf_area_A2"] == 6.75 and d["qm_surf_esp_area_m025_p000_A2"] == 3.5
    assert not any("profile" in k for k in d)
    paths = export.write_qm(q, tmp_path, "mol1")
    assert [p.name for p in paths] == ["mol1_esp_profile.csv"]
    rows = (tmp_path / "mol1_esp_profile.csv").read_text(encoding="utf-8").splitlines()
    assert rows == ["lo_kjmol,hi_kjmol,area_A2", "-10,-5,1.5", "-5,0,2", "0,5,0", "5,10,3.25"]


def test_gipf_at_the_literature_isovalue():
    """ENG-3: the GIPF quantities on the 0.001 au surface as well, as *_iso001 columns beside the 0.002 au ones."""
    from quantabench.chem import qm

    dens, esp = _sphere_cubes(charges=((0, 0, 0.5, 0.5), (0, 0, -0.5, -0.5)))
    d = msurf.surface_descriptors(dens, esp)                        # 0.002 au
    lit = msurf.gipf_at_literature_iso(dens, esp)
    assert msurf.LITERATURE_ISO_AU == 0.001 and msurf.LITERATURE_SUFFIX == "_iso001"
    assert set(lit) == {k + "_iso001" for k in msurf.GIPF_KEYS} | {"iso_au_iso001"}
    assert lit["iso_au_iso001"] == 0.001
    r1 = 2.0 + 0.6 * np.log(2.0) * B                                 # A exp(-r/a) = 0.001 au there
    assert lit["surf_area_A2_iso001"] == pytest.approx(4 * np.pi * r1 ** 2, rel=0.02)
    ref = msurf.surface_descriptors(dens, esp, iso=0.001)
    for k in msurf.GIPF_KEYS:
        assert lit[k + "_iso001"] == pytest.approx(ref[k]), k
    assert lit["esp_sigma2_tot_iso001"] < d["esp_sigma2_tot"]        # farther out, the ESP is softer
    # the QM stage's surface dict: the 0.002 au columns keep their names, the 0.001 au ones get the suffix
    dq = qm.qm_descriptors({"surface": {**d, "iso_au": 0.002, **lit}})
    assert dq["qm_surf_esp_sigma2_tot"] == d["esp_sigma2_tot"] and dq["qm_surf_iso_au"] == 0.002
    assert dq["qm_surf_esp_sigma2_tot_iso001"] == lit["esp_sigma2_tot_iso001"]
    assert dq["qm_surf_area_A2_iso001"] == lit["surf_area_A2_iso001"] and dq["qm_surf_iso_au_iso001"] == 0.001
    with pytest.raises(msurf.OpenSurfaceError):                     # 0.002 au closes in this box, 0.001 does not
        msurf.gipf_at_literature_iso(*_sphere_cubes(pad=0.2))
    msurf.surface_descriptors(*_sphere_cubes(pad=0.2))


def test_open_isosurface_is_reported():
    dens, _ = _sphere_cubes(pad=-0.3)                        # the box cuts through the 0.002 au sphere
    with pytest.raises(msurf.OpenSurfaceError, match="edge of the cube grid"):
        msurf.density_surface(dens, 0.002)


def test_surface_descriptors_from_cube_files(tmp_path):
    dens, esp = _sphere_cubes(h=0.3)
    pd_, pe = cm.write_cube(tmp_path / "Dt.cube", dens), cm.write_cube(tmp_path / "ESP.cube", esp)
    d = msurf.surface_descriptors(pd_, pe, iso=0.002)
    assert d["surf_area_A2"] == pytest.approx(4 * np.pi * 4.0, rel=0.02)
    assert d["esp_mean_kcal"] == pytest.approx(K / 2.0, rel=0.01)
    only = msurf.surface_descriptors(str(pd_))
    assert set(only) == {"surf_area_A2", "surf_volume_A3"}
    assert only["surf_volume_A3"] == pytest.approx(d["surf_volume_A3"])
    # a lower isovalue encloses more
    assert msurf.surface_descriptors(pd_, iso=0.001)["surf_volume_A3"] > d["surf_volume_A3"]


def test_charge_surface_single_atom_vdw_and_sas():
    r = 1.52                                                  # Bondi O
    for kind, radius in (("vdw", r), ("sas", r + 1.4)):
        surf, v = msurf.charge_esp_surface([8], [[0.3, -0.2, 0.1]], [-0.5], kind=kind, spacing=0.2)
        d = msurf.gipf_descriptors(surf, v)
        assert d["surf_area_A2"] == pytest.approx(4 * np.pi * radius**2, rel=0.015), kind
        assert d["surf_volume_A3"] == pytest.approx(4 / 3 * np.pi * radius**3, rel=0.015), kind
        np.testing.assert_allclose(v, -0.5 * K / radius, rtol=0.01)
        assert _outward(surf, [0.3, -0.2, 0.1]).mean() > 0.99
        np.testing.assert_allclose(surf.point_data["esp_kcal"], v)
    s1, _ = msurf.charge_esp_surface([8], [[0, 0, 0]], [0.0], scale=1.2, spacing=0.2)
    assert msurf.gipf_descriptors(s1)["surf_area_A2"] == pytest.approx(4 * np.pi * (1.2 * r) ** 2, rel=0.015)


def test_charge_surface_union_of_two_spheres():
    """Two overlapping spheres: the smooth union encloses at least the hard union, and only a little more."""
    r1, r2, dist = 1.70, 1.52, 1.25                           # Bondi C and O, a C=O bond
    surf, v = msurf.charge_esp_surface([6, 8], [[0, 0, 0], [dist, 0, 0]], [0.4, -0.4], spacing=0.15)
    vol = msurf.gipf_descriptors(surf, v)["surf_volume_A3"]
    lens = np.pi * (r1 + r2 - dist) ** 2 * (dist**2 + 2 * dist * (r1 + r2) - 3 * (r1 - r2) ** 2) / (12 * dist)
    hard = 4 / 3 * np.pi * (r1**3 + r2**3) - lens
    assert hard * 0.995 < vol < hard * 1.03
    assert v.min() < 0 < v.max()
    assert surf.n_open_edges == 0


def test_charge_surface_pfoa_is_fast():
    from rdkit import Chem
    from rdkit.Chem import AllChem

    pfoa = "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
    mol = Chem.AddHs(Chem.MolFromSmiles(pfoa))
    assert AllChem.EmbedMolecule(mol, randomSeed=7) == 0
    AllChem.ComputeGasteigerCharges(mol)
    q = [a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()]
    z = [a.GetAtomicNum() for a in mol.GetAtoms()]
    pos = mol.GetConformer().GetPositions()
    msurf.charge_esp_surface(z[:1], pos[:1], q[:1])           # imports and VTK start-up out of the timing
    t = time.perf_counter()
    surf, v = msurf.charge_esp_surface(z, pos, q)
    d = msurf.gipf_descriptors(surf, v)
    dt = time.perf_counter() - t
    assert dt < 1.0, f"{dt:.2f} s"
    assert surf.n_open_edges == 0 and surf.n_points > 2000
    assert 180 < d["surf_volume_A3"] < 280 and d["esp_min_kcal"] < 0 < d["esp_max_kcal"]
    sas, _ = msurf.charge_esp_surface(z, pos, q, kind="sas")
    assert msurf.gipf_descriptors(sas)["surf_area_A2"] > 1.4 * d["surf_area_A2"]


def test_charge_surface_rejects_bad_input():
    with pytest.raises(ValueError, match="kind"):
        msurf.charge_esp_surface([1], [[0, 0, 0]], [0.0], kind="ses")
    with pytest.raises(ValueError, match="charges"):
        msurf.charge_esp_surface([1, 1], [[0, 0, 0], [0.74, 0, 0]], [0.0])


_PSI4_WATER = """
import psi4
psi4.set_memory("1 GB")
psi4.set_num_threads(1)
psi4.core.set_output_file("psi4.out", False)
psi4.geometry('''0 1
O 0.000000 0.000000 0.000000
H 0.756950 0.000000 0.585882
H -0.756950 0.000000 0.585882
units angstrom
symmetry c1
no_com
no_reorient''')
e, wfn = psi4.energy("wb97x-d/def2-svp", return_wfn=True)
psi4.set_options({"cubeprop_tasks": ["density", "esp"], "cubic_grid_spacing": [0.2] * 3,
                  "cubic_grid_overage": [4.0] * 3})
psi4.cubeprop(wfn)
"""


@pytest.mark.external
def test_psi4_water_density_and_esp_surface(tmp_path):
    """Real data: wB97X-D/def2-SVP water (about 5 s). Set QUANTABENCH_PSI4_PYTHON to a Python with psi4."""
    from quantabench.chem import external

    py = external.find_python_with("psi4", "psi4_python")
    if py is None:
        pytest.skip("Psi4 not found (set QUANTABENCH_PSI4_PYTHON to a Python that can import psi4)")
    script = tmp_path / "water_cubes.py"
    script.write_text(_PSI4_WATER, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", PSI_SCRATCH=str(tmp_path))
    proc = subprocess.run([py, "-I", script.name], cwd=tmp_path, env=env, capture_output=True, text=True,
                          timeout=600, check=False)
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
    dens, esp = cm.read_cube(tmp_path / "Dt.cube"), cm.read_cube(tmp_path / "ESP.cube")
    assert list(dens.numbers) == [8, 1, 1]
    np.testing.assert_allclose(dens.positions_A[1], [0.75695, 0, 0.585882], atol=1e-4)   # input frame kept
    d = msurf.surface_descriptors(dens, esp, iso=0.002)
    assert 18.0 < d["surf_volume_A3"] < 23.0 and 33.0 < d["surf_area_A2"] < 40.0
    assert d["esp_min_kcal"] < -35 and d["esp_max_kcal"] > 40 and d["esp_nu"] > 0.2
    assert msurf.surface_descriptors(dens, esp, iso=0.001)["surf_volume_A3"] > d["surf_volume_A3"]
    # σ²tot is about 0.72 x at 0.001 au (HF/def2-SVP water from the QM tests' cubes: 437 -> 315 (kcal/mol)², the
    # BACKLOG's HF/6-31G* 478 -> 345)
    lit = msurf.gipf_at_literature_iso(dens, esp)
    assert 0.5 < lit["esp_sigma2_tot_iso001"] / d["esp_sigma2_tot"] < 0.9
    surf, v = msurf.qm_esp_surface(dens, esp, 0.002)
    o_dist = np.linalg.norm(surf.points[np.argmin(v)] - dens.positions_A[0])
    h_dist = np.linalg.norm(surf.points[np.argmax(v)] - dens.positions_A[1:], axis=1).min()
    assert o_dist < 2.0 and h_dist < 1.5                      # minimum at the O lone pairs, maximum on an H
