"""SIGMA-ERR-1: σ's error bar from 1-ns blocks, 0.5-ns blocks and the blocking curve's plateau. numpy only (CI): the
plateau rule on series whose standard error is known, the three error bars in each σ of ``md surface-tension``'s
report (on the fly, rerun, corrected, test area), the headline chosen by ``analyze(error=)``, ``--sigma-error`` or the
setting, the old keys kept, and the fallback when the curve has no plateau."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from quantabench.md import openmm_sigma as OS
from quantabench.md import surface_tension as S
from quantabench.md import test_area as TA


def _ar1(n: int, phi: float, seed: int = 3) -> np.ndarray:
    rng = np.random.default_rng(seed)
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def _sem_ar1(n: int, phi: float) -> float:
    """The exact standard error of the mean of n AR(1) samples of unit innovations (large n)."""
    return math.sqrt(1.0 / (1.0 - phi ** 2) * (1.0 + phi) / (1.0 - phi) / n)


def test_the_plateau_of_correlated_and_independent_series():
    n = 200_000
    for phi in (0.0, 0.5, 0.9):
        x = _ar1(n, phi, seed=11)
        p = S.blocking_plateau(S.blocking_curve(x), n)
        assert p is not None and p["n_blocks"] >= S.PLATEAU_MIN_BLOCKS, phi
        assert 0.8 < p["sem"] / _sem_ar1(n, phi) < 1.25, phi
        assert p["sem_err"] == pytest.approx(p["sem"] / math.sqrt(2 * (p["n_blocks"] - 1)), rel=1e-9)
    # φ = 0.9: correlated over ~10 samples, so the plateau needs blocks of tens of samples
    assert S.blocking_plateau(S.blocking_curve(_ar1(n, 0.9, seed=11)), n)["block_samples"] >= 16
    # the pressure's short-time anticorrelation makes the curve dip first: the rule starts where it stops falling
    rng = np.random.default_rng(4)
    e = rng.normal(size=n + 1)
    x = (e[1:] - 0.9 * e[:-1]) + 0.05 * _ar1(n, 0.95, seed=5)
    curve = S.blocking_curve(x)
    assert curve[1][1] < 0.8 * curve[0][1]                           # the dip
    p = S.blocking_plateau(curve, n)
    assert p is not None and p["sem"] > 1.2 * min(c[1] for c in curve) and p["block_samples"] >= 32
    true = math.sqrt(0.01 / n + 0.0025 * _sem_ar1(n, 0.95) ** 2)     # the MA part's mean variance is (1 - 0.9)² / n
    assert 0.75 < p["sem"] / true < 1.3
    # too short for its correlations: the curve still rises at its last levels with 16 blocks, no plateau
    x = _ar1(4_000, 0.999, seed=2)
    assert S.blocking_plateau(S.blocking_curve(x), len(x)) is None
    assert S.blocking_plateau([(1, 1.0, 0.01)], 10) is None


def _openmm_like_folder(folder: Path, kb_bias: float = 0.0, n: int = 40_000, every: int = 20,
                        frame_every: int = 1000, phi: float = 0.0, seed: int = 2) -> Path:
    """An OpenMM run's slab folder: slab_box.txt, sigma_kb.txt (σ every ``every`` steps of 1 fs, AR(1) noise of
    ``phi``), pressure_tensor.txt at the frames (the rerun, ``kb_bias`` below the samples), run.json."""
    rng = np.random.default_rng(seed)
    lz = 200.0
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "slab_box.txt").write_text(f"QB_SLAB lx 40 ly 40 lz {lz} zlo 0 zhi {lz} dt 1 p_every {every} "
                                         f"settle_steps 0 production_steps {n * every} T 298.15 rc 16 bulk_lz 100 "
                                         "engine openmm\n", encoding="utf-8")
    steps = np.arange(0, n * every, every)
    noise = _ar1(len(steps), phi, seed) * math.sqrt(1 - phi ** 2) if phi else rng.normal(size=len(steps))
    sig = 12.0 + 300.0 * noise
    np.savetxt(folder / "sigma_kb.txt", np.column_stack([steps, sig, np.zeros_like(sig)]),
               header="TimeStep sigma_mN_m dU_kcal", fmt="%.8g")
    at = steps % frame_every == 0
    pzz = (sig[at] - kb_bias + 0.05 * rng.normal(size=int(at.sum()))) / (lz / 2 * S.ATM_A_TO_MN_M)
    np.savetxt(folder / "pressure_tensor.txt", np.column_stack([steps[at], 0 * pzz, 0 * pzz, pzz]), fmt="%.10g",
               header="TimeStep c_thermo_press[1] c_thermo_press[2] c_thermo_press[3]")
    (folder / "run.json").write_text(json.dumps({"engine": "openmm", "segments": []}), encoding="utf-8")
    return folder


def test_each_sigma_carries_three_error_bars_and_the_headline_stays(tmp_path):
    f = _openmm_like_folder(tmp_path / "run", kb_bias=0.2)
    r = S.analyze(f, skip_ns=0.0, block_ns=0.1, isotropy=False)
    s = r["sigma"]
    assert r["sigma_error"] == "blocks" and s["error_bar"] == "blocks" and "error_bar_asked" not in s
    assert s["sem_mN_m"] == s["sem_blocks_mN_m"]                     # today's headline, as before
    assert s["n_blocks"] == 8 and s["n_half_blocks"] == 16 and s["half_block_ns"] == pytest.approx(0.05)
    assert s["sem_blocks_mN_m"] == pytest.approx(S.block_average(np.loadtxt(f / "sigma_kb.txt")[:, 1], 5000).sem)
    assert math.isfinite(s["sem_half_blocks_mN_m"]) and s["blocking_plateau"]["n_blocks"] >= S.PLATEAU_MIN_BLOCKS
    assert s["sem_plateau_mN_m"] == s["blocking_plateau"]["sem_mN_m"]
    # independent samples: all three estimate 300/√N
    for k in ("sem_blocks_mN_m", "sem_half_blocks_mN_m", "sem_plateau_mN_m"):
        assert 0.6 < s[k] / (300.0 / math.sqrt(40_000)) < 1.5, k
    rerun = r["sigma_rerun"]
    assert rerun["n_samples"] == 800 and rerun["error_bar"] == "blocks" and "sem_half_blocks_mN_m" in rerun
    corr = r["sigma_corrected"]                                       # each error bar combined with the offset's
    off = r["sigma_frame_check"]["offset_sem_mN_m"]
    for k in ("sem_mN_m", "sem_blocks_mN_m", "sem_half_blocks_mN_m", "sem_plateau_mN_m"):
        assert corr[k] == pytest.approx(math.hypot(s[k], off)), k
    # what older readers take (dist.campaign's summary, the Simulate panel, md test-area) is where it was
    js = json.loads(S.write_report(f, r)[0].read_text(encoding="utf-8"))
    assert js["sigma"]["mean_mN_m"] == s["mean_mN_m"] and js["sigma"]["sem_mN_m"] == s["sem_mN_m"]
    assert js["sigma_corrected"]["sem_mN_m"] == corr["sem_mN_m"] and "offset_mN_m" in js["sigma_frame_check"]
    assert js["sigma_error"] == "blocks" and js["sigma_estimator"] == "on-the-fly"
    md = (f / "surface_tension.md").read_text(encoding="utf-8")
    assert f"**{s['mean_mN_m']:.2f} ± {s['sem_mN_m']:.2f}** (8 blocks of 0.1 ns)" in md
    assert "| error bars of σ (the headline's first; --sigma-error) | " \
           f"**{s['sem_blocks_mN_m']:.2f}** (8 blocks of 0.1 ns); {s['sem_half_blocks_mN_m']:.2f} (16 blocks of " \
           "0.05 ns); " in md
    assert f"- σ = {s['mean_mN_m']:.2f} ± {s['sem_mN_m']:.2f} mN/m (stat; on-the-fly)" in md


def test_the_headline_error_is_chosen_and_recorded(tmp_path):
    f = _openmm_like_folder(tmp_path / "run")
    base = S.analyze(f, skip_ns=0.0, block_ns=0.1, isotropy=False)["sigma"]
    half = S.analyze(f, skip_ns=0.0, block_ns=0.1, isotropy=False, error="half-blocks")
    assert half["sigma_error"] == half["sigma"]["error_bar"] == "half-blocks"
    assert half["sigma"]["sem_mN_m"] == base["sem_half_blocks_mN_m"] and half["sigma"]["mean_mN_m"] == base["mean_mN_m"]
    assert half["sigma_rerun"]["error_bar"] == "half-blocks"
    md = S.format_report(half)
    assert f"± {base['sem_half_blocks_mN_m']:.2f}** (16 blocks of 0.05 ns)" in md and "(stat, 0.05-ns blocks; " in md
    plat = S.analyze(f, skip_ns=0.0, block_ns=0.1, isotropy=False, error="plateau", estimator="corrected")
    assert plat["sigma"]["error_bar"] == "plateau" and plat["sigma_estimator"] == "corrected"
    assert plat["sigma"]["sem_mN_m"] == pytest.approx(math.hypot(base["sem_plateau_mN_m"],
                                                                 plat["sigma_frame_check"]["offset_sem_mN_m"]))
    assert "(stat, blocking plateau; corrected)" in S.format_report(plat)
    with pytest.raises(ValueError, match="error bar"):
        S.analyze(f, error="longest")
    # a series correlated far beyond its blocks has no plateau: the blocks' error leads, and a note says why
    slow = _openmm_like_folder(tmp_path / "slow", phi=0.9995, n=20_000)
    r = S.analyze(slow, skip_ns=0.0, block_ns=0.1, isotropy=False, error="plateau")
    s = r["sigma"]
    assert s["blocking_plateau"] is None and math.isnan(s["sem_plateau_mN_m"])
    assert s["error_bar"] == "blocks" and s["error_bar_asked"] == "plateau" and s["sem_mN_m"] == s["sem_blocks_mN_m"]
    assert r["sigma_error"] == "plateau" and any("no plateau" in n for n in r["notes"])
    assert "no blocking plateau" in S.format_report(r)


def test_the_cli_option_and_the_setting_choose_the_headline(tmp_path, capsys):
    from quantabench import cli
    from quantabench import settings as settings_mod

    f = _openmm_like_folder(tmp_path / "run")
    args = ["md", "surface-tension", str(f), "--skip-ns", "0", "--block-ns", "0.1", "--rerun", "none",
            "--no-isotropy", "--json"]
    assert S.error_setting() == "blocks"
    assert cli.main([*args, "--sigma-error", "half-blocks"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["sigma_error"] == "half-blocks" and out["sigma"]["sem_mN_m"] == out["sigma"]["sem_half_blocks_mN_m"]
    assert cli.main(["settings", "--md-sigma-error", "plateau"]) == 0
    capsys.readouterr()
    assert settings_mod.load().engines.md_sigma_error == "plateau" and S.error_setting() == "plateau"
    assert cli.main(args) == 0                                       # no option: the setting
    out = json.loads(capsys.readouterr().out)
    assert out["sigma_error"] == "plateau" and out["sigma"]["sem_mN_m"] == out["sigma"]["sem_plateau_mN_m"]
    assert cli.main([*args, "--sigma-error", "blocks"]) == 0         # the option wins
    assert json.loads(capsys.readouterr().out)["sigma_error"] == "blocks"
    s = settings_mod.load()
    s.engines.md_sigma_error = "longest"                             # a hand-edited value falls back to the blocks
    settings_mod.save(s)
    assert S.error_setting() == "blocks"


def _ta_rows(n: int, sigma: float, area: float, eps: float, sd_kT: float, T: float = 298.15, seed: int = 5,
             every: int = 200) -> np.ndarray:
    """Rows (step, A, ΔU(+), ΔU(−)) with Gaussian ΔU whose exponential averages give σ (test_md_test_area's)."""
    kT = TA.BOLTZ_KCAL * T
    rng = np.random.default_rng(seed)
    s = sd_kT * kT
    z = rng.normal(size=n)
    df = sigma * TA.area_change(area, eps) / TA.KCAL_MOL_A2_TO_MN_M
    up = df + s * s / (2 * kT) + s * z
    um = -df + s * s / (2 * kT) - s * z + 0.05 * s * rng.normal(size=n)
    return np.column_stack([every * np.arange(n), np.full(n, area), up, um])


def test_the_test_area_gets_the_same_three_error_bars(tmp_path):
    T, eps = 298.15, 5e-4
    rows = _ta_rows(40_000, 12.0, 1600.0, eps, 0.3)
    # the linearized σ: its mean's standard error is the estimator's, to first order
    psi = TA.linearized(rows, eps, T)
    assert abs(psi.mean()) < 1e-9
    nb = 40
    blocks = TA.estimate(rows, eps, T, 1.0, n_blocks=nb)
    assert 0.7 < (psi.std(ddof=1) / math.sqrt(len(psi))) / blocks["sem_mN_m"] < 1.4
    f = tmp_path / "ta"
    f.mkdir()
    with open(f / "test_area.txt", "w", encoding="utf-8") as fh:           # as md.openmm_run.TestArea writes it
        fh.write(f"# Test-area samples (QuantaBench OpenMM engine, OpenCL mixed): ..., eps = +-{eps:g}; area A = "
                 "Lx*Ly of one interface\n# TimeStep dU_plus_kcal dU_minus_kcal area_A2\n")
        for s, a, up, um in rows:
            fh.write(f"{int(s)} {up:.10g} {um:.10g} {a:.6f}\n")
    got = OS.test_area_sigma(f, T, 0, block=1000, dt_fs=1.0)
    assert got["error_bar"] == "blocks" and got["n_blocks"] == nb and got["n_half_blocks"] == 2 * nb
    assert got["sem_mN_m"] == got["sem_blocks_mN_m"] == pytest.approx(blocks["sem_mN_m"])
    assert got["block_ns"] == pytest.approx(0.2) and got["half_block_ns"] == pytest.approx(0.1)
    assert got["blocking_plateau"]["series"].startswith("the samples' σ linearized")
    for k in ("sem_half_blocks_mN_m", "sem_plateau_mN_m"):
        assert 0.6 < got[k] / got["sem_blocks_mN_m"] < 1.6, k
    half = OS.test_area_sigma(f, T, 0, block=1000, error="half-blocks")
    assert half["sem_mN_m"] == half["sem_half_blocks_mN_m"] and half["mean_mN_m"] == got["mean_mN_m"]
