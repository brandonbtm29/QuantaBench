"""SIGMA-TA: σ by the test-area method on a liquid-slab run's saved frames (``md.test_area``, ``md test-area``).

numpy only (CI): the deformation keeps the volume and the molecules rigid and is the on-the-fly sampler's; molecules
are made whole across the boundary; the estimator recovers σ from energies whose distribution is known; for rigid
Lennard-Jones dimers the central difference of the energy is the molecular virial σ, and for atoms the atomic one
(the Kirkwood-Buff σ); a folder's report (ε window, checks, the pressure tensor beside it) and the on-the-fly samples
(``md.openmm_sigma.test_area_sigma``) through the same estimator; the LAMMPS dump reader.

With LAMMPS (skipped otherwise): on a small C6F14 box (OPLS-AA, a 12 Å cutoff and pppm/disp) the rerun's energies of
atom-strained copies give LAMMPS' own virial σ, rigid molecules leave the bonded energies unchanged, the model from
``in.slab`` and from ``liquid_setup.json`` give the same energies, and ``md test-area`` writes its report. With the
OpenMM environment too: OpenMM's Reference platform gives the same ΔU as LAMMPS.
"""

import json
import math
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from quantabench.md import dcd
from quantabench.md import openmm_run as OR
from quantabench.md import test_area as TA

T = 298.15
KT = TA.BOLTZ_KCAL * T
K = TA.KCAL_MOL_A2_TO_MN_M
C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"


# ------------------------------------------------------------------------------------------- numpy only
def _dimers(n_side: int = 4, box: float = 16.0, seed: int = 3):
    """Rigid dimers (bond 1.0 Å) on a jittered lattice in a cubic box, molecules whole, some across the boundary."""
    rng = np.random.default_rng(seed)
    g = (np.arange(n_side) + 0.5) * box / n_side
    centres = np.array([[a, b, c] for a in g for b in g for c in g]) + rng.normal(scale=0.3, size=(n_side ** 3, 3))
    u = rng.normal(size=(len(centres), 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    x = np.empty((2 * len(centres), 3))
    x[0::2] = centres - 0.5 * u
    x[1::2] = centres + 0.5 * u
    mol = np.repeat(np.arange(len(centres)), 2)
    return x, np.array([box, box, box * 1.5]), mol


def _lj(x, box, mol, rc=7.0, eps=0.2, sig=3.0, forces=False):
    """Shifted LJ energy over intermolecular pairs (minimum image); with ``forces`` also the pair list."""
    n = len(x)
    i, j = np.triu_indices(n, 1)
    keep = mol[i] != mol[j]
    i, j = i[keep], j[keep]
    d = x[i] - x[j]
    d -= box * np.round(d / box)
    r = np.linalg.norm(d, axis=1)
    m = r < rc
    sr6 = (sig / r[m]) ** 6
    src6 = (sig / rc) ** 6
    e = float((4 * eps * (sr6 * sr6 - sr6 - (src6 * src6 - src6))).sum())
    if not forces:
        return e
    fmag = 24 * eps * (2 * sr6 * sr6 - sr6) / r[m] ** 2          # f_ij = fmag * d (force on i from j)
    return e, i[m], j[m], d[m], fmag


def test_deformation_keeps_the_volume_and_the_molecules_rigid():
    x, box, mol = _dimers()
    mols = TA.Molecules(mol, np.ones(len(x)) * 19.0)
    x = mols.whole(x, box)
    com = mols.com(x)
    intra = np.linalg.norm(x[0::2] - x[1::2], axis=1)
    for eps in (5e-4, -5e-4, 2e-2):
        xs, bs = TA.strained(x, box, eps, com)
        assert np.prod(bs) == pytest.approx(np.prod(box), rel=1e-12)
        assert bs[0] * bs[1] == pytest.approx(box[0] * box[1] * (1 + eps), rel=1e-12)
        assert np.abs(np.linalg.norm(xs[0::2] - xs[1::2], axis=1) - intra).max() < 1e-12
        s = np.array([math.sqrt(1 + eps), math.sqrt(1 + eps), 1 / (1 + eps)])
        assert np.allclose(mols.com(xs), com * s, atol=1e-12)
        # the on-the-fly sampler's own deformation (md.openmm_run.TestArea), the same numbers
        xo, bo = OR.strained(x, box, eps, OR.molecule_com(x, mols.masses, mols.mols))
        assert np.array_equal(xo, xs) and np.array_equal(bo, bs)
    xa, _ba = TA.strained(x, box, 1e-3, None)                      # atomic strain: every atom with the box
    assert np.allclose(xa, x * np.array([math.sqrt(1.001), math.sqrt(1.001), 1 / 1.001]))
    assert TA.area_change(1000.0, 5e-4) == pytest.approx(1.0)


def test_molecules_are_made_whole_across_the_boundary():
    box = np.array([30.0, 30.0, 90.0])
    x = np.array([[29.6, 10.0, 10.0], [0.4, 10.0, 10.0], [5.0, 5.0, 89.8], [5.0, 5.0, 0.6]])
    mols = TA.Molecules([7, 7, 3, 3], [1.0, 1.0, 12.0, 4.0])
    w = mols.whole(x, box)
    assert np.allclose(w[1], [30.4, 10.0, 10.0]) and np.allclose(w[3], [5.0, 5.0, 90.6])
    assert np.allclose(mols.com(w)[0], [30.0, 10.0, 10.0]) and np.allclose(mols.com(w)[2], [5.0, 5.0, 90.0])
    confs = TA.configurations(x, box, mols, [1e-3, 2e-3])
    assert [round(e, 6) for e, _x, _b in confs] == [0.0, 1e-3, -1e-3, 2e-3, -2e-3]


def _gaussian_rows(n, sigma, area, eps, sd_kT, seed=5, every=1000, start=0):
    """Rows (step, A, ΔU(+), ΔU(−)) whose exponential averages give σ exactly: ΔU = ΔF + s²/2kT + noise (Gaussian),
    the two directions anticorrelated as for a real frame."""
    rng = np.random.default_rng(seed)
    s = sd_kT * KT
    z = rng.normal(size=n)
    df = sigma * TA.area_change(area, eps) / K
    up = df + s * s / (2 * KT) + s * z
    um = -df + s * s / (2 * KT) - s * z + 0.05 * s * rng.normal(size=n)
    return np.column_stack([start + every * np.arange(n), np.full(n, area), up, um])


def test_estimator_recovers_sigma_and_cancels_the_first_order_terms():
    rows = _gaussian_rows(2_000_000, 12.0, 1600.0, 5e-4, 0.3)
    est = TA.estimate(rows, 5e-4, T, 1.0, block_ns=200.0)
    assert abs(est["mean_mN_m"] - 12.0) < 0.1 and abs(est["sigma_plus_mN_m"] - 12.0) < 0.2
    assert abs(est["sigma_minus_mN_m"] - 12.0) < 0.2 and est["n_blocks"] == 10 and est["sem_mN_m"] > 0
    assert est["du_sd_kT"] == pytest.approx(0.3, rel=0.02)
    # the first-order estimate (⟨ΔU+ − ΔU−⟩ / 2ΔA, the molecular virial) has no variance term either
    assert abs(est["first_order_mN_m"] - 12.0) < 0.1
    # each direction alone, to first order, is off by the variance term; the exponential average removes it
    one_sided = rows[:, 2].mean() / TA.area_change(1600.0, 5e-4) * K
    assert one_sided - 12.0 > 5.0
    assert TA.free_energy(np.array([1.0, 1.0, 1.0]), KT) == pytest.approx(1.0)
    # equal parts for the on-the-fly samples (md.openmm_sigma.test_area_sigma asks for n_blocks)
    assert TA.estimate(rows[:1003], 5e-4, T, 1.0, n_blocks=4)["n_blocks"] == 4


def test_lj_dimers_central_difference_is_the_molecular_virial():
    x, box, mol = _dimers()
    mols = TA.Molecules(mol, np.ones(len(x)))
    x = mols.whole(x, box)
    eps = 1e-6
    for rigid in (True, False):
        m = mols if rigid else TA.Molecules.atoms(len(x))
        confs = TA.configurations(x, box, m, [eps], rigid=rigid)
        e = [_lj(xs, bs, mol) for _e, xs, bs in confs]
        sigma_ta = (e[1] - e[2]) / (2 * TA.area_change(box[0] * box[1], eps)) * K
        _e0, i, j, d, fmag = _lj(x, box, mol, forces=True)
        if rigid:          # the molecular virial: pair forces times the separation of the two molecules' centres
            com = m.com(x)
            sep = d - (x[i] - com[i]) + (x[j] - com[j])
        else:
            sep = d
        w = (fmag[:, None] * d * sep).sum(axis=0)                 # W_aa = Σ f_ij,a · R_ij,a
        sigma_vir = (w[2] - 0.5 * (w[0] + w[1])) / (box[0] * box[1]) / 2 * K   # (Lz/2)(Pzz − ½(Pxx+Pyy)), P = W/V
        assert sigma_ta == pytest.approx(sigma_vir, rel=1e-5, abs=1e-3), rigid


def _folder(tmp, eps_rows: dict, *, pt=None, settle=0, dt=1.0, otf=None):
    tmp.mkdir(parents=True, exist_ok=True)
    (tmp / "slab_box.txt").write_text(f"QB_SLAB lx 40 ly 40 lz 200 zlo 0 zhi 200 dt {dt:g} p_every 10 settle_steps "
                                      f"{settle} production_steps 1 T {T} rc 12 bulk_lz 100\n", encoding="utf-8")
    (tmp / "liquid_setup.json").write_text(json.dumps({"molecule": {"name": "x"}, "n_molecules": 10,
                                                       "config": {"dispersion": "ewald"}}), encoding="utf-8")
    path = TA.energies_path(tmp, "lammps")
    TA._start_file(path, {"engine": {"engine": "LAMMPS rerun", "precision": "double", "energy_terms": "pair kspace"}})
    with open(path, "a", encoding="utf-8") as fh:
        for e, rows in eps_rows.items():
            for s, a, up, um in rows:
                fh.write(f"{int(s)} {e:.6g} {a:.6f} {up:.10g} {um:.10g}\n")
    if pt is not None:
        (tmp / "surface_tension.json").write_text(json.dumps({"sigma": {"mean_mN_m": pt[0], "sem_mN_m": pt[1],
                                                                        "source": "on the fly"}}), encoding="utf-8")
    if otf is not None:
        e, rows = otf
        with open(tmp / "test_area.txt", "w", encoding="utf-8") as fh:
            fh.write(f"# Test-area samples (QuantaBench OpenMM engine, OpenCL mixed): ..., eps = +-{e:g}; area A = Lx*Ly "
                     "of one interface\n# sigma_precision mixed (mixed precision, the run's own OpenCL context); "
                     "every 200 steps\n# TimeStep dU_plus_kcal dU_minus_kcal area_A2\n")
            for s, a, up, um in rows:
                fh.write(f"{int(s)} {up:.8g} {um:.8g} {a:.6f}\n")
    return tmp


def test_analyze_reports_sigma_the_epsilon_window_and_the_checks(tmp_path):
    n, area = 4000, 1600.0
    rows = {e: _gaussian_rows(n, 12.0, area, e, 600 * e) for e in (1e-4, 2e-4, 5e-4, 1e-3)}   # spread ∝ ε, same frames
    f = _folder(tmp_path / "a", rows)
    s0 = TA.analyze(f)["sigma"]["mean_mN_m"]
    f = _folder(tmp_path / "a", rows, pt=(s0 + 0.2, 0.3))
    r = TA.analyze(f)
    s = r["sigma"]
    assert r["epsilon"] == TA.EPSILON == 2e-4 and s["n_frames"] == n and s["n_blocks"] == 4
    from quantabench.md import liquid as L

    assert L.LiquidSlabConfig().ta_strain == TA.EPSILON          # the on-the-fly sampler's ε (Brandon, 2026-11-30)
    assert abs(s["mean_mN_m"] - 12.0) < 4 * s["sem_mN_m"] + 0.05
    assert [w["epsilon"] for w in r["epsilon_window"]] == [1e-4, 2e-4, 5e-4, 1e-3]
    assert all(w.get("vs_main") for w in r["epsilon_window"] if w["epsilon"] != 2e-4)
    checks = {c["check"]: c for c in r["checks"]}
    assert checks["the +dA and -dA estimates agree"]["ok"] and checks["spread of dU below kT"]["ok"]
    assert checks["sigma independent of eps"]["ok"] and checks["test area vs the pressure tensor"]["ok"]
    js, md = TA.write_report(f, r)
    text = md.read_text(encoding="utf-8")
    assert "σ against ε" in text and "test area − pressure tensor" in text and json.loads(js.read_text())["sigma"]
    far = _folder(tmp_path / "pt", rows, pt=(s0 + 10 * s["sem_mN_m"] + 5.0, 0.3))
    assert not {c["check"]: c for c in TA.analyze(far)["checks"]}["test area vs the pressure tensor"]["ok"]
    # σ that still changes below the main ε: the window check fails (larger ε may differ: they do not decide)
    small = _gaussian_rows(n, 13.0, area, 1e-4, 0.06)          # σ 1 mN/m higher at the smaller ε
    off = _folder(tmp_path / "w", {**rows, 1e-4: small})
    win = {c["check"]: c for c in TA.analyze(off)["checks"]}["sigma independent of eps"]
    assert not win["ok"] and "eps too large" in win["detail"]
    # a strain far too large: the spread check fails
    big = _folder(tmp_path / "b", {5e-4: _gaussian_rows(n, 12.0, area, 5e-4, 2.5)})
    assert not {c["check"]: c for c in TA.analyze(big)["checks"]}["spread of dU below kT"]["ok"]
    # the settle time is skipped
    late = _folder(tmp_path / "c", {5e-4: rows[5e-4]}, settle=2_000_000)
    assert TA.analyze(late)["sigma"]["n_frames"] == 2000


def test_on_the_fly_samples_go_through_the_same_estimator(tmp_path):
    from quantabench.md import openmm_sigma as OS

    otf = _gaussian_rows(20_000, 12.0, 1600.0, 5e-4, 0.3, every=200)
    post = otf[otf[:, 0] % 1000 == 0].copy()
    post[:, 2:] -= 0.001                                          # the post-hoc energies, a little different
    f = _folder(tmp_path / "f", {5e-4: post}, otf=(5e-4, otf))
    got = OS.test_area_sigma(f, T, 0, block=5000)
    est = TA.estimate(otf, 5e-4, T, 1.0, n_blocks=4)
    assert got["n_samples"] == 20_000 and got["strain"] == 5e-4 and got["n_blocks"] == 4
    assert got["mean_mN_m"] == pytest.approx(est["mean_mN_m"]) and got["sem_mN_m"] == pytest.approx(est["sem_mN_m"])
    r = TA.analyze(f)
    sf = r["on_the_fly"]["same_frames"]
    assert r["on_the_fly"]["precision"] == "mixed" and sf["n_frames"] == 4000
    # the same shift in ΔU(+) and ΔU(−) cancels in the central difference
    assert abs(sf["diff_mN_m"]) < 1e-3 and sf["du_diff_mean_kcal"] == pytest.approx(0.001, rel=1e-3)
    assert {c["check"]: c for c in r["checks"]}["on-the-fly test area vs this one, same frames"]["ok"]
    assert "on-the-fly test-area samples" in TA.format_report(r)


def test_read_lammpstrj_unwraps_with_the_image_flags(tmp_path):
    p = tmp_path / "slab.lammpstrj"
    p.write_text("ITEM: TIMESTEP\n100\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n-1 9\n0 10\n-5 15\n"
                 "ITEM: ATOMS id mol type element x y z ix iy iz\n3 2 1 F 1.5 2 3 0 0 1\n1 1 1 F 8.5 1 1 0 0 0\n"
                 "2 1 2 C -0.5 1 1 1 0 0\nITEM: TIMESTEP\n200\nITEM: NUMBER OF ATOMS\n3\n", encoding="utf-8")
    got = list(TA.read_lammpstrj(p, np.array([1, 2, 3])))
    assert len(got) == 1                                          # the second snapshot is incomplete
    step, x, box = got[0]
    assert step == 100 and np.allclose(box, [10, 10, 20])
    assert np.allclose(x, [[9.5, 1, 6], [10.5, 1, 6], [2.5, 2, 28]])


# ------------------------------------------------------------------------------------------- with LAMMPS
@pytest.fixture(scope="module")
def lmp():
    from quantabench.md import bench

    info, why = bench.find_lammps()
    if info is None:
        pytest.skip(why)
    if not info.has("KSPACE") or not info.has("MOLECULE"):
        pytest.skip(f"LAMMPS {info.version} lacks KSPACE or MOLECULE")
    return info


def _small_slab(lmp, folder: Path, dispersion: str) -> np.ndarray:
    """A small C6F14 box written by md.liquid and minimized in LAMMPS; slab_start.data, slab_box.txt and slab.dcd
    (12 frames: the minimized box with small random displacements) as an OpenMM run leaves them."""
    from quantabench.md import forcefield as F
    from quantabench.md import liquid as L
    from quantabench.md import openmm_engine as OE

    tm = F.type_molecule(C6F14, "C6F14", "oplsaa")
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=25.5, packing="lattice", dispersion=dispersion,
                             kspace_accuracy=1e-6, dump_every=0)
    L.write_liquid_slab(tm, folder, cfg, density_estimate=1.6)
    cfg = L.load_folder(folder)[1]
    lines = ["log none", *L._variables(cfg), *L._styles(tm, cfg, "slab"), "read_data system.data",
             "include ff.params", *L._kspace(tm, cfg), "neighbor 2.0 bin", "neigh_modify delay 0 every 1 check yes",
             "min_style cg", "minimize 1.0e-4 1.0e-6 300 3000", "reset_timestep 0", "write_data min.data nocoeff"]
    (folder / "in.min").write_text("\n".join(lines) + "\n", encoding="utf-8")
    out = subprocess.run([lmp.path, "-nocite", "-in", "in.min"], cwd=folder, capture_output=True, text=True,
                         timeout=900)
    assert out.returncode == 0, out.stdout[-2000:]
    shutil.copy(folder / "min.data", folder / "slab_start.data")
    model = OE.load_model(folder / "min.data", folder / "ff.params")
    box = model.box_len
    (folder / "slab_box.txt").write_text(f"QB_SLAB lx {box[0]} ly {box[1]} lz {box[2]} zlo 0 zhi {box[2]} dt 1 "
                                         f"p_every 10 settle_steps 0 production_steps 12000 T {T} rc 12 "
                                         f"bulk_lz {box[2]}\n", encoding="utf-8")
    rng = np.random.default_rng(11)
    w = dcd.DCDWriter(folder / "slab.dcd", model.n_atoms, 1000, 1.0)
    x0 = model.positions - model.box_lo
    for k in range(12):
        w.write(k * 1000, x0 + rng.normal(scale=0.02, size=x0.shape), box)
    return box


@pytest.mark.parametrize("dispersion", ["cutoff12", "ewald"])
def test_lammps_energies_of_atom_strained_copies_give_its_virial(lmp, tmp_path, dispersion):
    box = _small_slab(lmp, tmp_path, dispersion)
    ids, mols, _data = TA.load_topology(tmp_path)
    step, x, b = next(TA.iter_frames(tmp_path, ids, {0}))
    eng = TA.LammpsEngine(tmp_path, ids, b, threads=2, terms="pair bond angle dihedral improper kspace", pressure=True)
    try:
        # ε not too small: the real-space Coulomb (and with ewald the r⁻⁶) terms jump at rc, unshifted, and at
        # ε = 1e-5 the few pairs that cross rc on this 940-atom box move σ by mN/m; at 1e-3 the jumps average out
        eps = 1e-3
        confs = TA.configurations(x, b, TA.Molecules.atoms(len(x)), [eps], rigid=False)
        rows = eng.energies([(xs, bs) for _e, xs, bs in confs])
        sigma_ta = (rows[1, 0] - rows[2, 0]) / (2 * TA.area_change(b[0] * b[1], eps)) * K
        pxx, pyy, pzz = rows[0, 1:]
        sigma_vir = b[2] / 2 * (pzz - 0.5 * (pxx + pyy)) * 0.0101325
        print(dispersion, sigma_ta, sigma_vir)
        assert abs(sigma_ta - sigma_vir) < 0.03 * abs(sigma_vir) + 0.3, (sigma_ta, sigma_vir)
        # molecules moved as rigid bodies: the bonded energies do not change
        rig = TA.LammpsEngine(tmp_path, ids, b, threads=2, terms="bond angle dihedral improper",
                              work=tmp_path / "rigid.tmp")
        try:
            confs = TA.configurations(x, b, mols, [5e-4])
            e = rig.energies([(xs, bs) for _e, xs, bs in confs])[:, 0]
            assert np.abs(e - e[0]).max() < 1e-6, e
        finally:
            rig.close()
    finally:
        eng.close()
    assert box[0] > 24


def test_md_test_area_on_a_small_folder(lmp, tmp_path):
    from quantabench import cli
    from quantabench.md import liquid as L

    _small_slab(lmp, tmp_path, "ewald")
    assert cli.main(["md", "test-area", str(tmp_path), "--epsilon", "5e-4", "1e-3", "--threads", "2"]) == 0
    r = json.loads((tmp_path / TA.REPORT_JSON).read_text(encoding="utf-8"))
    assert r["sigma"]["n_frames"] == 12 and [w["epsilon"] for w in r["epsilon_window"]] == [5e-4, 1e-3]
    assert r["energy"]["precision"] == "double" and r["energy"]["model_from"].startswith("in.slab")
    assert (tmp_path / TA.REPORT_MD).is_file() and not (tmp_path / TA.WORK).exists()
    rows = TA.read_energies(TA.energies_path(tmp_path, "lammps"))
    assert len(rows[5e-4]) == 12 and len(rows[1e-3]) == 12
    # again: nothing left to compute, the same rows
    assert cli.main(["md", "test-area", str(tmp_path), "--epsilon", "5e-4", "--threads", "2"]) == 0
    assert len(TA.read_energies(TA.energies_path(tmp_path, "lammps"))[5e-4]) == 12
    # the model from liquid_setup.json (an OpenMM run's) gives the same energies as the one from in.slab
    L.set_engine(tmp_path, "openmm")
    assert TA.model_lines(tmp_path)[2].startswith("liquid_setup.json")
    ids, mols, _data = TA.load_topology(tmp_path)
    step, x, b = next(TA.iter_frames(tmp_path, ids, {3000}))
    eng = TA.LammpsEngine(tmp_path, ids, b, threads=2)
    try:
        e = eng.energies([(xs, bs) for _e, xs, bs in TA.configurations(x, b, mols, [5e-4])])[:, 0]
    finally:
        eng.close()
    row = rows[5e-4][rows[5e-4][:, 0] == 3000][0]
    assert e[1] - e[0] == pytest.approx(row[2], abs=1e-6) and e[2] - e[0] == pytest.approx(row[3], abs=1e-6)


def test_openmm_reference_gives_the_same_energy_changes(lmp, tmp_path):
    from quantabench.md import openmm_engine as OE

    py, why = OE.find_openmm_python()
    if py is None:
        pytest.skip(why)
    _small_slab(lmp, tmp_path, "ewald")
    TA.compute(tmp_path, [5e-4], engine="lammps", threads=2, max_frames=3)
    TA.compute(tmp_path, [5e-4], engine="openmm", platform="Reference", threads=2, max_frames=3)
    a = TA.read_energies(TA.energies_path(tmp_path, "lammps"))[5e-4]
    b = TA.read_energies(TA.energies_path(tmp_path, "openmm-reference"))[5e-4]
    assert len(a) == len(b) == 3
    print("max |dU(LAMMPS) - dU(OpenMM Reference)| kcal/mol:", np.abs(a[:, 2:] - b[:, 2:]).max(),
          "of", np.abs(a[:, 2:]).max())
    assert np.abs(a[:, 2:] - b[:, 2:]).max() < 2e-3, (a, b)
