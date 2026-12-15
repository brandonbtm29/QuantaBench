"""SIM-1 PR 2: the Simulate panel's model (md.simulate, no Qt). The choices keep `md liquid-slab`'s defaults and write
the folder the CLI writes for the same choices; the review runs the pre-flight checks without writing; Apply's fixes;
the time step helper; the run scan, the re-attach list and the plots' thermo series."""

import argparse
import json
import os

import pytest

from quantabench import cli
from quantabench.md import liquid as L
from quantabench.md import preflight as PF
from quantabench.md import sim
from quantabench.md import simulate as SIM
from quantabench.md import supervisor as SV

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
HEXANE = "CCCCCC"


def _cli_defaults() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers()
    from quantabench import cli_md

    cli_md.register(sub)
    return parser.parse_args(["liquid-slab", "--smiles", "C", "-o", "x"])


def test_the_choices_keep_the_cli_defaults():
    a, ch = _cli_defaults(), SIM.SlabChoices()
    for field, arg in (("size", "size"), ("vacuum", "vacuum"), ("temperature", "temperature"), ("packing", "packing"),
                       ("orientation", "orientation"), ("bulk_ns", "bulk_ns"), ("settle_ns", "settle_ns"),
                       ("production_ns", "production_ns"), ("seed", "seed"), ("purpose", "purpose"),
                       ("fccf_torsion", "fccf_torsion"), ("gpu", "gpu"), ("long_range", "long_range")):
        assert getattr(ch, field) == getattr(a, arg), field
    assert ch.ff == "" and a.ff is None and ch.engine == "" and a.engine is None
    assert ch.timestep == L.LiquidSlabConfig().timestep == 1.0          # the writer's default time step stays 1 fs
    assert ch.explicit_long_range() == {}
    assert SIM.SlabChoices(long_range="cutoff", cutoff=16).explicit_long_range() == {"method": "cutoff", "cutoff": 16.0}
    with pytest.raises(ValueError):
        SIM.SlabChoices(cutoff=40).explicit_long_range()
    assert SIM.SlabChoices.from_dict({"smiles": "C", "unknown": 1}).smiles == "C"


def test_review_types_configures_and_checks_without_writing(tmp_path):
    ch = SIM.SlabChoices(smiles=C6F14, name="C6F14", engine="lammps", gpu="no", packing="lattice")
    rv = SIM.review(ch, folder=tmp_path)
    assert rv.n_molecules == 489 and rv.n_atoms == 9780 and rv.engine == "lammps"
    assert not rv.errors and rv.summary.startswith("0 errors")
    assert rv.config.dispersion == "ewald" and rv.long_range["chosen_by"] == "recommendation"   # CPU: pppm/disp
    assert [r["stage"] for r in rv.stages] == ["minimize", "warmup", "compress", "npt", "open-box", "nvt"]
    text = "\n".join(rv.lines())
    assert "489 molecules (9,780 atoms)" in text and "Recommended for this setup" in text and "Using it:" in text
    assert rv.estimate                                               # a run time, or why there is none
    assert not list(tmp_path.iterdir())                              # nothing written
    # the user's choice on top of the recommendation, with the differences
    rv2 = SIM.review(SIM.SlabChoices(smiles=C6F14, name="C6F14", engine="lammps", gpu="no", long_range="cutoff",
                                     cutoff=16), rv.typed)
    assert rv2.config.dispersion == "cutoff16" and rv2.long_range["chosen_by"] == "user"
    assert rv2.long_range["differences"] and any("differs" in x for x in rv2.lines())


def test_the_panel_writes_the_folder_the_cli_writes(tmp_path):
    common = ["--smiles", C6F14, "--name", "C6F14", "--packing", "lattice", "--engine", "lammps", "--gpu", "no",
              "--vacuum", "45", "--production-ns", "5"]
    assert cli.main(["md", "liquid-slab", *common, "-o", str(tmp_path / "cli")]) == 0
    ch = SIM.SlabChoices(smiles=C6F14, name="C6F14", packing="lattice", engine="lammps", gpu="no", vacuum=45.0,
                         production_ns=5.0)
    setup = SIM.write(ch, tmp_path / "panel")
    assert setup.n_molecules == 489 and not PF.errors(setup.findings)

    def meta(name):
        m = json.loads((tmp_path / name / "liquid_setup.json").read_text(encoding="utf-8"))
        m.pop("created")
        return m

    a, b = meta("cli"), meta("panel")
    assert a["config"] == b["config"] and a["long_range"] == b["long_range"] and a["box_packed_A"] == b["box_packed_A"]

    def text(name, f):
        return [ln for ln in (tmp_path / name / f).read_text(encoding="utf-8").splitlines()
                if not ln.startswith("# Generated")]

    for f in ("in.bulk", "in.slab", "ff.params"):
        assert text("cli", f) == text("panel", f), f
    assert sim.Run.load(tmp_path / "panel").template == "liquid-slab"


def test_write_refuses_a_preflight_error(tmp_path):
    ch = SIM.SlabChoices(smiles=HEXANE, name="hexane", engine="lammps", gpu="no", lateral=20.0, packing="lattice",
                         long_range="ewald", cutoff=12.0)          # the recommendation would shorten the cutoff
    rv = SIM.review(ch)
    assert any(f.id == "cutoff-box" for f in rv.errors)               # 20 Å is not over 2 x 12 + 1
    with pytest.raises(ValueError):                 # the writer's own box check, or PF.PreflightError (a ValueError)
        SIM.write(ch, tmp_path / "x", rv.typed)
    assert not (tmp_path / "x" / "run.json").exists()
    fix = SIM.fix_for(next(f for f in rv.errors if f.id == "cutoff-box" and "lateral" in f.message), ch)
    assert fix is not None and fix[1].lateral >= 26
    assert not SIM.review(fix[1], rv.typed).errors


def test_apply_fixes_name_values_of_the_form():
    ch = SIM.SlabChoices(smiles=HEXANE, vacuum=20.0, timestep=2.0, lateral=30.0)
    vac = PF.Finding("slab-geometry", "warning", "20 Å of vacuum on each side, less than max(3 x the cutoff, 40 Å) "
                     "= 40 Å: the slab can interact", values={"vacuum_A": 20.0})
    label, new = SIM.fix_for(vac, ch)
    assert new.vacuum == 40.0 and "Vacuum 40" in label
    thick = PF.Finding("slab-geometry", "warning", "the slab is 30.0 Å thick, less than two interfaces")
    assert SIM.fix_for(thick, SIM.SlabChoices(thickness=30.0))[1].thickness is None
    lat = PF.Finding("slab-geometry", "warning", "the lateral edge is 30.0 Å, less than the pilots' 40 Å")
    assert SIM.fix_for(lat, ch)[1].lateral is None and SIM.fix_for(lat, ch)[1].size == "pilot"
    dt = PF.Finding("timestep", "error", "the fastest free bond (c-h) gets 5.4 steps at 2 fs")
    assert SIM.fix_for(dt, ch)[1].timestep == 1.0
    assert SIM.fix_for(PF.Finding("timestep", "note", "9.5 steps"), ch) is None
    assert SIM.fix_for(PF.Finding("units", "error", "metal units"), ch) is None


def test_at_timestep_keeps_every_interval_in_fs():
    cfg = L.LiquidSlabConfig()
    two = L.at_timestep(cfg, 2.0)
    assert two.timestep == 2.0 and two.pressure_every == 5 and two.profile_freq == 5000 and two.kb_every == 10
    assert two.kb_every_double == 20 and two.restart_every == 50_000 and two.frame_every == 500
    assert two.barostat_every == cfg.barostat_every and two.ta_every is None        # the TA default follows dt
    for name in L.STEP_INTERVALS:
        assert getattr(two, name) * 2.0 == getattr(cfg, name) * 1.0, name
    proto = L.protocol_for(two, compress=True)
    assert proto.parts[1].ns == pytest.approx(12.0) and proto.parts[0].stages[1].timestep_fs == 1.0   # warm-up dt/2
    assert L.at_timestep(two, 1.0).pressure_every == cfg.pressure_every
    with pytest.raises(ValueError):
        L.at_timestep(L.LiquidSlabConfig(pressure_every=5), 2.0)          # 2.5 steps
    with pytest.raises(ValueError):
        L.at_timestep(cfg, 0.0)
    assert SIM.base_config(SIM.SlabChoices(timestep=2.0), "lammps").pressure_every == 5


def _run_folder(folder, state="written"):
    folder.mkdir(parents=True)
    run = sim.Run("liquid-slab", name=folder.name, state=state)
    run.protocol = sim.Protocol("liquid-slab", "Liquid slab", [
        sim.Part("bulk", "in.bulk", "log.bulk", stages=[sim.Stage("npt", "npt", 0, 1000, 1.0)]),
        sim.Part("slab", "in.slab", "log.slab", stages=[sim.Stage("nvt", "production", 0, 2000, 1.0)])])
    run.save(folder)
    return run


def test_find_runs_attachable_and_the_thermo_series(tmp_path):
    a = tmp_path / "study" / "a"
    _run_folder(a, "running")
    _run_folder(tmp_path / "b")
    (tmp_path / "c").mkdir()                                            # not a run folder
    _run_folder(tmp_path / "batch" / "x")                               # under a batch run folder: not looked at
    (tmp_path / "batch" / "jobs.sqlite").write_bytes(b"")
    found = SIM.find_runs(tmp_path)
    assert {r["name"] for r in found} == {"a", "b"}
    assert next(r for r in found if r["name"] == "a")["state"] == "stopped"      # running with no supervisor
    assert SIM.attachable(tmp_path) == []
    import psutil

    (a / sim.LOCK_FILE).write_text(json.dumps({"pid": os.getpid(), "machine": SV.machine_name(),
                                               "create_time": psutil.Process().create_time()}), encoding="utf-8")
    assert SIM.attachable(tmp_path) == [a]
    head = "Step Time Temp Press PotEng KinEng TotEng Density Lx Ly Lz"
    (a / "log.bulk").write_text("\n".join([head, "0 0 290 1 -10 5 -5 1.6 40 40 100",
                                           "1000 1000 298 2 -11 5 -6 1.7 40 40 99", "Loop time of 1 on 1 procs"]),
                                encoding="utf-8")
    (a / "log.slab").write_text("\n".join(["Step Time Temp Press PotEng KinEng TotEng Pxx Pyy Pzz v_comz cpuremain",
                                           "0 0 297 3 -12 5 -7 1 1 1 0 0", "2000 2000 299 4 -13 5 -8 1 1 1 0 0"]),
                                encoding="utf-8")
    series = SIM.thermo_series(a)
    xs, ys = series["Temp"]
    assert ys == [290, 298, 297, 299] and xs == pytest.approx([0.0, 0.001, 0.001, 0.003])   # the slab after the bulk
    assert series["Density"][1] == [1.6, 1.7] and "Press" in series
    st = SV.read_status(a)
    assert "ns" in SIM.status_line(st)
    assert not SIM.has_sigma_outputs(a)
    assert SIM.sigma_line({"sigma": {"mean_mN_m": 12.5, "sem_mN_m": 0.4}, "bulk": {"density_g_cm3": 1.67}}) == \
        "σ = 12.50 ± 0.40 mN/m; bulk density 1.6700 g/cm³"


def test_folder_names(tmp_path):
    from datetime import datetime

    when = datetime(2026, 12, 5, 19, 30)
    ch = SIM.SlabChoices(smiles=C6F14, name="C6F14 (pilot)")
    assert SIM.folder_name(ch, when) == "md-C6F14_pilot-2026-12-05_1930"
    first = SIM.default_folder(tmp_path, ch, when)
    first.mkdir()
    assert SIM.default_folder(tmp_path, ch, when).name == "md-C6F14_pilot-2026-12-05_1930-2"
