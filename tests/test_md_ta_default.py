"""TA-DEFAULT (Brandon, 2026-12-01): an OpenMM slab samples the test area on the fly every 200 fs by default where its
σ samples go to the double-precision context of a GPU with FP64 (GPU-SCREEN-2); off on GPUs without FP64 (Apple) and
on the CPU platform; an explicit ``ta_every`` (0 included) always wins; the interval used, and whether it was the
default, is recorded in run.json (each slab segment's build), test_area.txt and the surface-tension report.

No GPU is touched: the capability (``openmm_engine.fp64_check`` and the platform probe the supervisor reads) is
mocked, and the supervisor runs a stand-in for the OpenMM process."""

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE
from quantabench.md import sim

#: what the platform probe (describe_platforms) reports: a GPU with verified FP64, and an Apple GPU without it
FP64_GPU = {"version": "8.3.1", "platforms": [
    {"name": "Reference", "precisions": ["double"]},
    {"name": "CPU", "precisions": ["mixed"]},
    {"name": "OpenCL", "precisions": ["single", "mixed", "double"], "devices": ["gfx1200"], "fp64": True,
     "fp64_note": "double precision verified (test energies within 3.0e-03)"}]}
APPLE_GPU = {"version": "8.3.1", "platforms": [
    {"name": "CPU", "precisions": ["mixed"]},
    {"name": "OpenCL", "precisions": ["single"], "devices": ["Apple M3 Max"], "fp64": False,
     "fp64_note": "no double-precision context (no FP64 on this device)"}]}


def _folder(folder: Path, **cfg_kw) -> Path:
    """An OpenMM liquid-slab folder reduced to what the supervisor and md.openmm_run read before a slab segment:
    liquid_setup.json's config and a run.json with the slab part."""
    cfg = L.LiquidSlabConfig(engine="openmm", **cfg_kw).resolved()
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "liquid_setup.json").write_text(json.dumps({"config": asdict(cfg)}), encoding="utf-8")
    slab = sim.Part("slab", "liquid_setup.json", "log.slab", stages=[sim.Stage("nvt", "production", 0, 400, 1.0)],
                    done_tag="QB_SLAB done")
    sim.Run("liquid-slab", name="ta", engine="openmm",
            protocol=sim.Protocol("liquid-slab", parts=[slab], pause_every=200, restart_every=400)).save(folder)
    return folder


def test_the_default_is_every_200_fs_only_where_sigma_samples_are_double():
    r = OE.resolve_ta_every
    on = r(None, "OpenCL", "double")
    assert (on["every"], on["every_fs"], on["source"]) == (200, 200.0, "default") and "FP64" in on["why"]
    assert OE.TA_DEFAULT_FS == 200.0 and r("auto", "CUDA", "double") == r(None, "CUDA", "double")
    assert r(None, "HIP", "double", 2.0)["every"] == 100 and r(None, "HIP", "double", 2.0)["every_fs"] == 200.0
    apple = r(None, "OpenCL", "run")                      # no FP64 (Apple), or sigma_precision run: off
    assert (apple["every"], apple["source"]) == (0, "default") and "Apple" in apple["why"]
    for plat in ("CPU", "Reference"):                     # not measured: off, even with double σ samples (Reference)
        off = r(None, plat, "double")
        assert (off["every"], off["source"]) == (0, "default") and "not measured" in off["why"]
    # an explicit value always wins, on any platform, 0 included
    zero = r(0, "OpenCL", "double")
    assert (zero["every"], zero["source"]) == (0, "set") and "as set" in zero["why"]
    for plat, mode in (("OpenCL", "run"), ("CPU", "run"), ("CUDA", "double")):
        s = r(50, plat, mode)
        assert (s["every"], s["every_fs"], s["source"]) == (50, 50.0, "set")
    assert r("100", "CPU", "run")["every"] == 100
    with pytest.raises(ValueError):
        r(-1, "OpenCL", "double")
    with pytest.raises(ValueError):
        r("often", "OpenCL", "double")
    # a resumed segment: the default goes on where the slab started with samples, never starts them mid-run, and
    # stops on a machine without the double-precision context
    assert r(None, "OpenCL", "double", started=True)["every"] == 200
    mid = r(None, "OpenCL", "double", started=False)
    assert mid["every"] == 0 and "mid-run" in mid["why"]
    assert r(None, "OpenCL", "run", started=True)["every"] == 0
    assert r(50, "OpenCL", "run", started=False)["every"] == 50


def test_the_default_is_on_for_a_gpu_run_already_in_double_precision():
    """Brandon (2026-12-02): a GPU run that is itself in double precision samples the test area by default too
    (its own σ samples are double); mixed and single precision runs without the second context stay off, and the
    CPU and Reference platforms stay off (not measured)."""
    r = OE.resolve_ta_every
    for plat in ("OpenCL", "CUDA", "HIP"):
        d = r(None, plat, "run", precision="double")
        assert (d["every"], d["source"]) == (200, "default") and "runs this slab in double precision" in d["why"]
    for prec in ("mixed", "single", ""):
        assert r(None, "OpenCL", "run", precision=prec)["every"] == 0
    for plat in ("CPU", "Reference"):
        assert r(None, plat, "run", precision="double")["every"] == 0
    assert r(None, "OpenCL", "run", precision="double", started=False)["every"] == 0     # never mid-run
    assert r(0, "OpenCL", "run", precision="double")["every"] == 0                     # an explicit 0 wins
    assert r(None, "OpenCL", "double", precision="mixed")["why"] == r(None, "OpenCL", "double")["why"]


def test_the_supervisor_passes_the_run_precision(tmp_path):
    from quantabench.md import supervisor as SV

    auto = _folder(tmp_path / "auto")
    sigma = SV.choose_sigma_precision(auto, SV.OpenMMInfo("python", "test", FP64_GPU), "OpenCL:double")
    t = SV.choose_ta_every(auto, "OpenCL:double", sigma)
    assert (t["every"], t["source"]) == (200, "default")
    assert SV.choose_ta_every(auto, "OpenCL:single", "run")["every"] == 0


def test_the_config_keeps_auto_and_the_explicit_values():
    cfg = L.LiquidSlabConfig(engine="openmm")
    assert cfg.ta_every is None and cfg.resolved().ta_every is None and cfg.ta_steps == 200
    assert L.LiquidSlabConfig(engine="openmm", ta_every="auto").resolved().ta_every is None
    assert L.LiquidSlabConfig(engine="openmm", ta_every=0).resolved().ta_every == 0
    assert L.LiquidSlabConfig(engine="openmm", ta_every=0).ta_steps == 0
    assert L.LiquidSlabConfig(engine="openmm", timestep=2.0).ta_steps == 100
    with pytest.raises(ValueError, match="ta_every"):
        L.LiquidSlabConfig(engine="openmm", ta_every=-5).resolved()

    def outputs(**kw):
        return {o.name: o.every for o in L.protocol_for(L.LiquidSlabConfig(engine="openmm", **kw), False)
                .part("slab").outputs}

    # a resume cuts test_area.txt whenever the run may write it (auto: decided per segment)
    assert outputs()["test_area.txt"] == 200 and outputs(ta_every=50)["test_area.txt"] == 50
    assert "test_area.txt" not in outputs(ta_every=0)
    # README.txt and the build's printout say what the default is and when it applies
    auto = "\n".join(L.openmm_section(cfg.resolved()))
    assert "auto (the default, TA-DEFAULT): every 200 steps (200 fs) where the run's GPU has FP64" in auto
    assert "Apple" in auto and "CPU platform" in auto
    assert "--ta-every 0" in "\n".join(L.openmm_section(L.LiquidSlabConfig(engine="openmm", ta_every=0).resolved()))
    assert L.LiquidSlabConfig(ta_every=50).ta_text() == "every 50 steps (50 fs), as set (--ta-every 50)"
    assert "test-area σ is sampled there too, every 200 fs by default" in L.ENGINE_NOTE


def test_liquid_slab_help_says_the_default_and_an_explicit_value_wins(capsys):
    from quantabench import cli, cli_md

    with pytest.raises(SystemExit):
        cli.main(["md", "liquid-slab", "--help"])
    text = " ".join(capsys.readouterr().out.split())
    assert "--ta-every auto|STEPS" in text and "Default auto: every 200 fs" in text
    for words in ("has FP64 and evaluates the σ samples in double precision", "+14 % wall time",
                  "off on GPUs without FP64 (Apple) and on the CPU platform", "recorded in run.json", "0 = off"):
        assert words in text, words
    assert cli_md._ta_every_arg("auto") == "auto" and cli_md._ta_every_arg(" 0 ") == 0
    assert cli_md._ta_every_arg("150") == 150
    for bad in ("-1", "often"):
        with pytest.raises(argparse.ArgumentTypeError):
            cli_md._ta_every_arg(bad)
    kw = cli_md._engine_kwargs
    assert "ta_every" not in kw(argparse.Namespace(engine="openmm"))                       # the default: auto
    assert kw(argparse.Namespace(engine="openmm", ta_every="auto"))["ta_every"] is None
    assert kw(argparse.Namespace(engine="openmm", ta_every=0))["ta_every"] == 0
    assert kw(argparse.Namespace(engine="openmm", ta_every=400))["ta_every"] == 400


def test_the_supervisor_decides_from_the_probe(tmp_path):
    from quantabench.md import supervisor as SV

    auto = _folder(tmp_path / "auto")
    fp64_gpu, apple = SV.OpenMMInfo("python", "test", FP64_GPU), SV.OpenMMInfo("python", "test", APPLE_GPU)
    sigma = SV.choose_sigma_precision(auto, fp64_gpu, "OpenCL:mixed")
    ta = SV.choose_ta_every(auto, "OpenCL:mixed", sigma)
    assert sigma == "double" and (ta["every"], ta["source"]) == (200, "default")
    assert SV.ta_build_record(ta) == {"ta_every": 200, "ta_every_fs": 200.0, "ta_source": "default",
                                      "ta_why": ta["why"]}
    sigma = SV.choose_sigma_precision(auto, apple, "OpenCL:single")
    assert sigma == "run" and SV.choose_ta_every(auto, "OpenCL:single", sigma)["every"] == 0
    assert SV.choose_ta_every(auto, "CPU:mixed", SV.choose_sigma_precision(auto, fp64_gpu, "CPU:mixed"))["every"] == 0
    # resumed: not started mid-run, continued where the slab started with them
    assert SV.choose_ta_every(auto, "OpenCL:mixed", "double", fresh=False)["every"] == 0
    (auto / "test_area.txt").write_text("# samples so far\n", encoding="utf-8")
    assert SV.choose_ta_every(auto, "OpenCL:mixed", "double", fresh=False)["every"] == 200
    # explicit values win: 0 on a GPU with FP64, 50 on an Apple GPU and on the CPU
    zero = _folder(tmp_path / "zero", ta_every=0)
    t = SV.choose_ta_every(zero, "OpenCL:mixed", "double")
    assert (t["every"], t["source"]) == (0, "set")
    fifty = _folder(tmp_path / "fifty", ta_every=50)
    assert SV.choose_ta_every(fifty, "OpenCL:single", "run")["every"] == 50
    assert SV.choose_ta_every(fifty, "CPU:mixed", "run")["every"] == 50
    # a folder written before TA-DEFAULT keeps its 0
    old = _folder(tmp_path / "old")
    meta = json.loads((old / "liquid_setup.json").read_text(encoding="utf-8"))
    meta["config"]["ta_every"] = 0
    (old / "liquid_setup.json").write_text(json.dumps(meta), encoding="utf-8")
    assert SV.choose_ta_every(old, "OpenCL:mixed", "double")["every"] == 0


def test_the_openmm_process_decides_the_same(tmp_path, monkeypatch):
    from quantabench.md import openmm_run as OR

    state = {"fp64": True}
    calls: list = []

    def fp64_check(platform, device=None):                # the GPU capability, mocked
        calls.append((platform, device))
        return state["fp64"], "mocked"

    monkeypatch.setattr(OE, "fp64_check", fp64_check)

    def runner(folder, platform="OpenCL", precision="mixed"):
        r = OR.Runner(folder, "slab", "log.test", checkpoint=None, platform=platform, precision=precision,
                      device="0", threads=1)
        r.log.close()
        return r

    auto = _folder(tmp_path / "auto")
    r = runner(auto)
    t = r.ta_setting(True)
    assert (t["every"], t["source"]) == (200, "default") and r.sigma_mode() == "double"
    assert calls == [("OpenCL", "0")]                     # checked once, kept
    assert r.ta_setting(False)["every"] == 0              # resumed, no test_area.txt: not started mid-run
    (auto / "test_area.txt").write_text("# samples so far\n", encoding="utf-8")
    assert r.ta_setting(False)["every"] == 200
    state["fp64"] = False                                 # a GPU without FP64
    r = runner(auto, precision="single")
    assert r.ta_setting(True)["every"] == 0 and r.sigma_mode() == "run"
    calls.clear()
    assert runner(auto, platform="CPU").ta_setting(True)["every"] == 0 and not calls     # CPU: no check needed
    state["fp64"] = True
    t = runner(_folder(tmp_path / "zero", ta_every=0)).ta_setting(True)
    assert (t["every"], t["source"]) == (0, "set") and not calls                         # as set: no check either
    assert runner(_folder(tmp_path / "fifty", ta_every=50), platform="CPU").ta_setting(True)["every"] == 50


FAKE_OPENMM = ("import pathlib, sys; pathlib.Path(sys.argv[1]).write_text('stand-in for md.openmm_run\\n"
               "QB_STAGE slab nvt steps 0-400 dt 1 fs\\nQB_SLAB done\\n', encoding='utf-8')")


@pytest.mark.parametrize(("desc", "variant", "cfg", "every", "source"), [
    (FP64_GPU, None, {}, 200, "default"),                # a GPU with FP64: on by default
    (APPLE_GPU, None, {}, 0, "default"),                 # an Apple GPU: off
    (FP64_GPU, "cpu", {}, 0, "default"),                 # the CPU platform: off
    (FP64_GPU, None, {"ta_every": 0}, 0, "set"),         # explicit 0 wins
    (APPLE_GPU, None, {"ta_every": 50}, 50, "set"),      # explicit N wins
])
def test_run_json_records_the_interval_each_slab_segment_used(tmp_path, monkeypatch, desc, variant, cfg, every,
                                                              source):
    from quantabench.md import supervisor as SV

    folder = _folder(tmp_path / "run", **cfg)
    monkeypatch.setattr(SV, "find_openmm", lambda: (SV.OpenMMInfo(sys.executable, "test", desc), ""))
    monkeypatch.setattr(SV, "openmm_command", lambda info, part, log_name, accel, threads, checkpoint, sigma=None: (
        [sys.executable, "-c", FAKE_OPENMM, log_name], 1, None))
    run = SV.Supervisor(folder, variant=variant, threads=1, priority="low", echo=None, progress_every_s=0.1).run()
    assert run.state == "done", [s.__dict__ for s in run.segments]
    seg = sim.Run.load(folder).segments[-1]
    assert seg.part == "slab" and seg.status == "done"
    b = seg.build
    assert (b["ta_every"], b["ta_every_fs"], b["ta_source"]) == (every, float(every), source) and b["ta_why"]
    assert b["sigma_precision"] == ("double" if desc is FP64_GPU and variant is None else b["precision"])
    log = (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    assert f"Test-area samples ({source}): {b['ta_why']}" in log


def test_the_build_records_auto_in_run_json():
    tm = SimpleNamespace(name="c6f14", smiles="C", n_atoms=20, forcefield="oplsaa", label="OPLS-AA", overrides=[],
                         ff_choice={}, options={}, mixing="geometric", special_lj=(0.0, 0.0, 0.5),
                         special_coul=(0.0, 0.0, 0.5), net_charge=0.0)
    run = L.run_record(tm, L.LiquidSlabConfig(engine="openmm", lateral=30.0, slab_thickness=30.0).resolved(),
                       {"n_molecules": 10})
    e = run.parameterization.physics["engine"]
    assert e["ta_every"] == "auto" and e["test_area"].startswith("auto (the default, TA-DEFAULT): every 200 steps")
    run = L.run_record(tm, L.LiquidSlabConfig(engine="openmm", lateral=30.0, slab_thickness=30.0,
                                              ta_every=0).resolved(), {"n_molecules": 10})
    assert run.parameterization.physics["engine"]["ta_every"] == 0


def _slab_outputs(folder: Path, n: int = 8000, every: int = 20, seed: int = 3) -> None:
    """What an OpenMM slab leaves for md surface-tension: slab_box.txt, sigma_kb.txt (every ``every`` steps),
    pressure_tensor.txt at the frames (the rerun), run.json."""
    rng = np.random.default_rng(seed)
    lz = 200.0
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "slab_box.txt").write_text(f"QB_SLAB lx 40 ly 40 lz {lz} zlo 0 zhi {lz} dt 1 p_every {every} "
                                         f"settle_steps 0 production_steps {n * every} T 298.15 rc 12 bulk_lz 100 "
                                         "engine openmm\n", encoding="utf-8")
    steps = np.arange(0, n * every, every)
    sig = 14.0 + 300.0 * rng.normal(size=len(steps))
    np.savetxt(folder / "sigma_kb.txt", np.column_stack([steps, sig, np.zeros_like(sig)]),
               header="TimeStep sigma_mN_m dU_kcal", fmt="%.8g")
    fs = steps[steps % 1000 == 0]
    pzz = (sig[steps % 1000 == 0] + 0.05 * rng.normal(size=len(fs))) / (lz / 2 * 0.0101325)
    np.savetxt(folder / "pressure_tensor.txt", np.column_stack([fs, 0 * fs, 0 * fs, pzz]), fmt="%.10g",
               header="TimeStep c_thermo_press[1] c_thermo_press[2] c_thermo_press[3]")
    (folder / "run.json").write_text(json.dumps({"engine": "openmm", "segments": []}), encoding="utf-8")


def test_test_area_txt_and_the_report_say_how_often_and_whether_it_was_the_default(tmp_path):
    from quantabench.md import openmm_run as OR
    from quantabench.md import openmm_sigma as OS
    from quantabench.md import surface_tension as S
    from quantabench.md import test_area as TA

    folder = tmp_path / "slab"
    _slab_outputs(folder)
    eng = SimpleNamespace(platform="OpenCL", precision="mixed", dyn_groups={0, 1, 2, 3, 4, 5},
                          strain_groups=lambda groups=None: set(groups or ()))
    ev = SimpleNamespace(precision="double", separate=True,
                         sigma_label="double precision, a second OpenCL context on the run's device")
    model = SimpleNamespace(masses=np.ones(3))
    ta = OE.resolve_ta_every(None, "OpenCL", "double")
    out = OR.TestArea(folder / "test_area.txt", eng, model, [np.arange(3)], ta["every"], 2e-4, fresh=True,
                      evaluator=ev, setting=ta, step=0)
    rng = np.random.default_rng(5)
    du = 14.0 / OR.KCAL_MOL_A2_TO_MN_M * 2e-4 * 2 * 1600.0            # ΔF of σ = 14 mN/m at ε = 2e-4, A = 1600 Å²
    for k in range(0, 8000 * 20, ta["every"]):
        out.fh.write(f"{k} {du + 0.004 * rng.normal():.8g} {-du + 0.004 * rng.normal():.8g} 1600.000000\n")
    out.close()
    out.fh.close()
    head = (folder / "test_area.txt").read_text(encoding="utf-8").splitlines()[:4]
    assert head[2].startswith("# ta_every 200 steps (200 fs); default; every 200 steps (200 fs) by default: OpenCL")
    assert head[2].isascii() and "sigma samples" in head[2]
    setting = OS.read_ta_setting(folder)
    assert {k: setting[k] for k in ("every", "every_fs", "source")} == {"every": 200, "every_fs": 200.0,
                                                                        "source": "default"}
    assert "segments" not in setting
    assert TA.read_on_the_fly(folder)[0] == pytest.approx(2e-4)        # ε is still read from the header
    assert OS.read_kb_precision(folder, "test_area.txt")["precision"] == "double"
    assert S._ta_every_fs(folder, 1.0) == 200.0
    r = S.analyze(folder, skip_ns=0.0, block_ns=0.02)
    t = r["sigma_test_area"]
    assert t["setting"]["source"] == "default" and t["n_samples"] == 800 and abs(t["mean_mN_m"] - 14.0) < 1.0
    assert "σ by test-area (second estimate; every 200 fs, the default on a GPU with FP64)" in S.format_report(r)
    assert S.ta_setting_text({"every": 50, "every_fs": 50.0, "source": "set"}) == "every 50 fs, as set (--ta-every 50)"
    assert S.ta_setting_text(None) == ""
    # a resumed segment adds its own lines
    again = OR.TestArea(folder / "test_area.txt", eng, model, [np.arange(3)], ta["every"], 2e-4, fresh=False,
                        evaluator=ev, setting=ta, step=80_000)
    again.close()
    again.fh.close()
    setting = OS.read_ta_setting(folder)
    assert [s["from_step"] for s in setting["segments"]] == [0, 80_000] and setting["every"] == 200
    # a file from before TA-DEFAULT (no ta_every line): the folder's own value
    old = tmp_path / "old"
    _slab_outputs(old)
    (old / "liquid_setup.json").write_text(json.dumps({"config": {"ta_every": 100}}), encoding="utf-8")
    lines = (folder / "test_area.txt").read_text(encoding="utf-8").splitlines()
    (old / "test_area.txt").write_text("\n".join(x for x in lines if not x.startswith("# ta_every")) + "\n",
                                       encoding="utf-8")
    assert OS.read_ta_setting(old) is None and S._ta_every_fs(old, 1.0) == 100.0
    r = S.analyze(old, skip_ns=0.0, block_ns=0.02)
    assert "setting" not in r["sigma_test_area"] and "σ by test-area (second estimate) |" in S.format_report(r)
