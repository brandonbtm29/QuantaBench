"""What a run has measured so far (md.live, SIM-4) and its plots in the Simulate dock's Runs step."""

import json

import numpy as np
import pytest
from conftest import HAS_DISPLAY

from quantabench.md import live as LV
from quantabench.md import sim


def _slab(folder, ns=6.0, sigma=12.0, ref=12.23, engine="openmm", seed=1):
    """A slab folder with samples every 0.01 ns: 2 ns of settling at 20 mN/m, then ``sigma`` ± 1."""
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "liquid_setup.json").write_text(json.dumps({"config": {"timestep": 1.0, "settle_ns": 2.0,
                                                                     "reference_sigma": ref}}))
    (folder / "slab_box.txt").write_text("QB_SLAB lx 40 ly 40 lz 200 zlo -100 dt 1 settle_steps 2000000 T 298.15\n")
    rng = np.random.default_rng(seed)
    n = round(ns * 100)
    steps = np.arange(1, n + 1) * 10000
    s = np.where(steps <= 2_000_000, 20.0, sigma) + rng.normal(0, 1.0, n)
    if engine == "openmm":
        lines = ["# sigma_precision double every 40", "# step sigma"] + [f"{a} {b:.4f}" for a, b in zip(steps, s)]
        (folder / "sigma_kb.txt").write_text("\n".join(lines) + "\n")
    else:
        from quantabench.md.surface_tension import ATM_A_TO_MN_M

        pzz = s / (0.5 * 200 * ATM_A_TO_MN_M)
        (folder / "pressure_tensor.txt").write_text("# step pxx pyy pzz\n" + "".join(
            f"{a} 0 0 {b:.6f}\n" for a, b in zip(steps, pzz)))
    return folder


@pytest.mark.parametrize("engine", ["openmm", "lammps"])
def test_sigma_so_far(tmp_path, engine):
    r = LV.Reader(_slab(tmp_path / "s", engine=engine)).read()
    live = r["sigma"]
    assert set(r) == {"sigma"} and len(live.x) == 24 and live.start == 2.0 and live.reference == 12.23
    assert live.x[0] == pytest.approx(0.125) and live.y[:8].mean() == pytest.approx(20.0, abs=0.3)
    assert live.mean_x[0] > 2.0 and live.mean[-1] == pytest.approx(12.0, abs=0.2)          # the settling time is left out
    assert np.isnan(live.error[:3]).all() and 0.01 < live.error[-1] < 0.15                  # 1.0 / sqrt(400) = 0.05
    assert live.text.startswith("σ so far 1") and live.text.endswith("mN/m from 4 ns")


def test_the_reader_takes_new_rows_only_and_no_half_line(tmp_path, monkeypatch):
    f = _slab(tmp_path / "s", ns=3.0)
    r = LV.Reader(f)
    assert len(r.read()["sigma"].x) == 12
    parsed = []
    real = LV.Table._parse
    monkeypatch.setattr(LV.Table, "_parse", lambda self, data: parsed.append(len(data)) or real(self, data))
    with (f / "sigma_kb.txt").open("a") as fh:
        fh.write("".join(f"{s} 12.0\n" for s in range(3_010_000, 3_250_001, 10_000)) + "3260000 1")
    live = r.read()["sigma"]
    assert len(live.x) == 13 and live.y[-1] == pytest.approx(12.0) and len(parsed) == 1 and parsed[0] < 400
    r.read()
    assert len(parsed) == 1 or parsed[1:] == [0]                                            # nothing new
    _slab(tmp_path / "s", ns=1.0)                                                           # cut back by a resume
    live = r.read()["sigma"]
    assert len(live.x) == 4 and live.text == "settling until 2 ns: no σ yet" and not len(live.mean)


def test_density_and_pull(tmp_path):
    f = tmp_path / "b"
    f.mkdir()
    (f / "liquid_setup.json").write_text(json.dumps({"kind": "bulk-liquid", "equil_ns": 0.5, "config": {"timestep": 1.0},
                                                     "references": {"density_g_cm3": 0.655}}))
    run = sim.Run("bulk-liquid", name="b")
    run.protocol = sim.Protocol("bulk-liquid", "Bulk", [sim.Part("bulk", "in.bulk", "log.bulk", stages=[
        sim.Stage("min", "minimize", 0, 0, 1.0), sim.Stage("npt", "npt", 20000, 5_000_000, 1.0)])])
    run.save(f)
    start = run.protocol.parts[0].stages[1].start
    rng = np.random.default_rng(2)
    t = np.arange(1, 2001)
    rho = 0.66 - 0.1 * np.exp(-t / 50) + rng.normal(0, 0.004, len(t))
    (f / "bulk_density.txt").write_text("# step density\n1000 0.4 1 1 1 1 1\n" + "".join(
        f"{start + 1000 * a} {b:.5f} 1 1 1 1 1\n" for a, b in zip(t, rho)))
    live = LV.Reader(f).read()["density"]
    assert live.start == 0.5 and live.reference == 0.655 and live.mean[-1] == pytest.approx(0.66, abs=0.001)
    assert live.x[0] > 0 and len(live.x) <= LV.MAX_POINTS and "density so far 0.6" in live.text and len(live.mean) == 20

    p = tmp_path / "p"
    p.mkdir()
    x = np.linspace(0, 12, 3000)
    force = 8 * x * np.exp(1 - x / 2) / 2
    (p / "pull_force.txt").write_text("# time_fs com_z_A displacement_A force_z_kcal_mol_A work_kcal_mol\n" + "".join(
        f"{i} 0 {a:.4f} {b:.4f} {c:.3f}\n" for i, (a, b, c) in enumerate(zip(x, force, np.cumsum(force) * 0.004))))
    live = LV.Reader(p).read()["pull"]
    assert "peak force 7.9" in live.text or "peak force 8.0" in live.text
    assert " at 2.0 Å" in live.text and "over 12.0 Å" in live.text and len(live.x) == 600


def test_nothing_to_show(tmp_path):
    assert LV.Reader(tmp_path).read() == {} and LV.Reader(tmp_path / "gone").read() == {}
    (tmp_path / "bulk_density.txt").write_text("# step density\n")
    assert LV.Reader(tmp_path).read() == {}


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_the_runs_step_shows_sigma_as_it_converges(tmp_path):
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    from test_gui_simulate_panel import _app, _close, _select, _wait, _window

    app = _app()
    f = _slab(tmp_path / "runs" / "r1")
    run = sim.Run("liquid-slab", name="r1", state="paused")
    run.protocol = sim.Protocol("liquid-slab", "Liquid slab", [sim.Part("bulk", "in.bulk", "log.bulk"),
                                                               sim.Part("slab", "in.slab", "log.slab")])
    run.save(f)
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        p.steps.open("runs")
        assert _wait(app, lambda: p.run_box.count() == 1, 30)
        assert p.plot_box.currentData() == "sigma" and p.plot_points == 24                  # chosen by itself
        assert p.live_label.text().startswith("σ so far") and "(measured 12.23)" in p.live_label.text()
        assert p.ref_line.isVisible() and p.ref_line.value() == 12.23 and p.start_line.value() == 2.0
        assert len(p.curve.getData()[0]) == 16 and len(p.band[0].getData()[0]) == 13
        _select(p.plot_box, "Temp")
        p.refresh_run()
        assert p.plot_box.currentData() == "Temp" and p.plot_points == 0 and not p.ref_line.isVisible()
        assert p.live_label.text().startswith("σ so far")
        p.plot_box.setCurrentIndex(p.plot_box.findData("sigma"))
        w.resize(1500, 1000)
        _wait(app, lambda: False, 0.5)
        import os

        if os.environ.get("QB_SHOT"):
            p.plot.grab().save(os.environ["QB_SHOT"])
    finally:
        _close(app, w)
