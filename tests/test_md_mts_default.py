"""MTS-2: multiple time stepping 4/2 fs as the default of an OpenMM liquid slab without hydrogen at 2 fs
(``md.liquid.default_mts``): when it applies, that a set choice wins, how it is recorded, and that a folder that
exists is not decided again."""

import argparse
import json
from dataclasses import replace

import pytest

from quantabench import cli, cli_md
from quantabench.dist import campaign as C
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_run as OR
from quantabench.md import simulate as SIM
from quantabench.md import templates as T

pytest.importorskip("rdkit")

C5F12 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
SMALL = {"lateral": 25.5, "slab_thickness": 25.5, "packing": "lattice", "dispersion": "cutoff12", "dump_every": 0}


@pytest.fixture(scope="module")
def pf():
    return F.type_molecule(C5F12, "pf-pentane", "oplsaa")


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


def _cfg(**kw):
    return L.LiquidSlabConfig(**{"engine": "openmm", "timestep": 2.0, **SMALL, **kw}).resolved()


def test_default_is_4_2_without_hydrogen_at_2_fs_on_openmm(pf, hexane):
    on = L.default_mts(pf, _cfg())
    assert (on.mts_every, on.mts_split, on.mts_source) == (2, "nonbonded", "default")
    assert "no hydrogen" in on.mts_why and "4/2 fs (the default" in on.mts_text() and "--mts off" in on.mts_text()
    rec = on.mts_record()
    assert rec["mts_outer_fs"] == 4.0 and rec["mts_inner_fs"] == 2.0 and rec["mts_source"] == "default"
    # hydrogen: 1 fs, every force every step, as before
    h = L.default_mts(hexane, _cfg(timestep=1.0))
    assert (h.mts_every, h.mts_source) == (1, "default") and "hydrogen" in h.mts_why
    assert L.default_mts(hexane, _cfg()).mts_every == 1                  # also at a 2 fs it should not have
    # no hydrogen, but 1 fs (md liquid-slab's folders), or LAMMPS
    one = L.default_mts(pf, _cfg(timestep=1.0))
    assert one.mts_every == 1 and "1 fs" in one.mts_why and one.mts_text().startswith("off")
    lmp = L.default_mts(pf, _cfg(engine="lammps"))
    assert lmp.mts_every == 1 and "OpenMM" in lmp.mts_why
    # an interval of the slab that is not a multiple of the outer step: off, with the interval named
    odd = L.default_mts(pf, _cfg(kb_every=25, kb_every_double=25))
    assert odd.mts_every == 1 and "kb_every 25" in odd.mts_why
    # deciding twice changes nothing
    assert L.default_mts(pf, on) == on and L.default_mts(pf, one) == one


def test_a_set_choice_wins(pf):
    off = L.default_mts(pf, _cfg(mts_every=1, mts_source="set", mts_why="--mts off"))
    assert (off.mts_every, off.mts_source, off.mts_why) == (1, "set", "--mts off")
    assert "--mts off" in off.mts_text()
    two_one = L.default_mts(pf, _cfg(timestep=1.0, mts_every=2))         # given without a source: counts as set
    assert (two_one.mts_every, two_one.mts_source) == (2, "set") and "MTS-1" in two_one.mts_text()
    recip = L.default_mts(pf, _cfg(mts_every=2, mts_split="reciprocal", mts_source="set"))
    assert recip.mts_split == "reciprocal"
    with pytest.raises(ValueError, match="mts_source"):
        _cfg(mts_source="maybe")


def test_the_flag_values():
    assert cli_md._mts_arg("4/2") == (4.0, 2.0)
    for word in ("off", "OFF", "none", "0"):
        assert cli_md._mts_arg(word) == cli_md.MTS_OFF
    ns = argparse.Namespace
    assert cli_md._mts_kwargs(ns(mts=None, mts_split=None)) == {}                         # the writer decides
    assert cli_md._mts_kwargs(ns(mts="off", mts_split=None)) == {"mts_every": 1, "mts_source": "set",
                                                                 "mts_why": "--mts off"}
    got = cli_md._mts_kwargs(ns(mts=(4.0, 2.0), mts_split=None), 2.0)
    assert got == {"mts_every": 2, "mts_source": "set", "mts_why": "--mts 4/2"}
    with pytest.raises(SystemExit, match="not --mts off"):
        cli_md._mts_kwargs(ns(mts="off", mts_split="reciprocal"))


def test_the_writer_decides_and_records_it(pf, hexane, tmp_path):
    s = L.write_liquid_slab(pf, tmp_path / "pf", L.LiquidSlabConfig(engine="openmm", timestep=2.0, **SMALL),
                            density_estimate=1.6)
    assert s.config.mts_every == 2 and s.config.mts_source == "default"
    meta = L.read_setup(tmp_path / "pf")
    cfg = meta["config"]
    assert (cfg["mts_every"], cfg["mts_split"], cfg["mts_source"]) == (2, "nonbonded", "default")
    assert "no hydrogen" in cfg["mts_why"]
    eng = json.loads((tmp_path / "pf" / "run.json").read_text(encoding="utf-8"))["parameterization"]["physics"]["engine"]
    assert eng["mts_every"] == 2 and eng["mts_source"] == "default" and eng["mts_why"] == cfg["mts_why"]
    assert "Multiple time stepping: 4/2 fs (the default" in (tmp_path / "pf" / "README.txt").read_text(encoding="utf-8")
    assert OR.mts_steps(cfg) == 2                                                 # what the run reads
    # with hydrogen: off, and the reason is recorded too
    L.write_liquid_slab(hexane, tmp_path / "h", L.LiquidSlabConfig(engine="openmm", **SMALL), density_estimate=0.66)
    cfg = L.read_setup(tmp_path / "h")["config"]
    assert (cfg["mts_every"], cfg["mts_source"]) == (1, "default") and "hydrogen" in cfg["mts_why"]
    assert OR.mts_steps(cfg) == 1
    # turned off by hand
    L.write_liquid_slab(pf, tmp_path / "off", L.LiquidSlabConfig(engine="openmm", timestep=2.0, mts_source="set",
                                                                 mts_why="--mts off", **SMALL), density_estimate=1.6)
    cfg = L.read_setup(tmp_path / "off")["config"]
    assert (cfg["mts_every"], cfg["mts_source"], cfg["mts_why"]) == (1, "set", "--mts off")


def test_a_folder_that_exists_is_not_decided_again(pf, tmp_path):
    """A 2 fs folder of a molecule without hydrogen written before MTS-2 (no ``mts_source``, with or without the
    MTS-1 keys) loads, and runs, without MTS; switching its engine before it starts does not turn MTS on either."""
    L.write_liquid_slab(pf, tmp_path, L.LiquidSlabConfig(engine="openmm", timestep=2.0, mts_source="set", **SMALL),
                        density_estimate=1.6)
    path = tmp_path / "liquid_setup.json"
    for drop in (("mts_source", "mts_why"), ("mts_source", "mts_why", "mts_every", "mts_split")):
        meta = json.loads(path.read_text(encoding="utf-8"))
        for key in drop:
            meta["config"].pop(key, None)
        path.write_text(json.dumps(meta), encoding="utf-8")
        _tm, cfg, _meta = L.load_folder(tmp_path)
        assert (cfg.mts_every, cfg.mts_source) == (1, "")
        assert OR.mts_steps(json.loads(path.read_text(encoding="utf-8"))["config"]) == 1
    L.set_engine(tmp_path, "lammps")
    run = L.set_engine(tmp_path, "openmm")
    cfg = L.read_setup(tmp_path)["config"]
    assert (cfg["mts_every"], cfg["mts_source"]) == (1, "") and run.engine == "openmm"
    assert "mts_every" not in run.parameterization.physics["engine"]


def test_set_engine_decides_again_only_where_the_writer_decided(pf, tmp_path):
    L.write_liquid_slab(pf, tmp_path, L.LiquidSlabConfig(engine="lammps", timestep=2.0, **SMALL), density_estimate=1.6)
    cfg = L.read_setup(tmp_path)["config"]
    assert (cfg["mts_every"], cfg["mts_source"]) == (1, "default") and "OpenMM" in cfg["mts_why"]
    L.set_engine(tmp_path, "openmm")
    cfg = L.read_setup(tmp_path)["config"]
    assert (cfg["mts_every"], cfg["mts_source"]) == (2, "default")
    L.set_engine(tmp_path, "lammps")                                      # and back: no MTS with LAMMPS
    assert L.read_setup(tmp_path)["config"]["mts_every"] == 1


def test_md_setup_and_the_review(tmp_path, capsys):
    """md setup with the 2 fs template: 4/2 by default, said in the review; --mts off turns it off."""
    base = ["md", "setup", "--template", "liquid-slab-2fs", "--smiles", C5F12, "--name", "pf", "--lateral", "30",
            "--thickness", "30", "--production-ns", "4"]
    assert cli.main([*base, "-o", str(tmp_path / "a")]) == 0
    assert "multiple time stepping: 4/2 fs (the default" in capsys.readouterr().out
    cfg = L.read_setup(tmp_path / "a")["config"]
    assert (cfg["timestep"], cfg["mts_every"], cfg["mts_source"]) == (2.0, 2, "default")
    assert cli.main([*base, "-o", str(tmp_path / "b"), "--mts", "off"]) == 0
    assert "multiple time stepping: off" in capsys.readouterr().out
    cfg = L.read_setup(tmp_path / "b")["config"]
    assert (cfg["mts_every"], cfg["mts_source"], cfg["mts_why"]) == (1, "set", "--mts off")
    # the 1 fs template: off by the default's own rule
    ch = T.apply("liquid-slab-validated", SIM.SlabChoices(smiles=C5F12, name="pf", lateral=30.0, thickness=30.0))
    rv = SIM.review(ch, estimate=False)
    assert rv.config.mts_every == 1 and rv.config.mts_source == "default"
    rv2 = SIM.review(replace(ch, timestep=2.0), estimate=False)
    assert rv2.config.mts_every == 2 and any(line.startswith("multiple time stepping: 4/2") for line in rv2.lines())
    assert [f.severity for f in rv2.findings if f.id == "mts"] == ["ok"]


def test_campaign_follows_the_default_and_keeps_a_liquid_alike(pf, tmp_path):
    spec = C.Spec.from_dict({"name": "t", "liquids": [{"key": "pfa", "smiles": C5F12}],
                             "machines": {"tower": {}}})
    liq = spec.liquid("pfa")
    runs = tmp_path / "runs"
    new = runs / C.run_name("pfa_1x_r2", 1, "tower")
    assert spec.mts == "auto" and C.mts_for(spec, liq, new) == {}
    assert C.choices_for(spec, liq, "1x", 2, 1, new).mts_source == ""
    # the liquid's first run was built before MTS-2: the second follows it
    old = runs / C.run_name("pfa_1x_r1", 1, "tower")
    old.mkdir(parents=True)
    (old / "liquid_setup.json").write_text(json.dumps({"config": {"timestep": 2.0, "mts_every": 1}}), encoding="utf-8")
    got = C.mts_for(spec, liq, new)
    assert got["mts_every"] == 1 and got["mts_source"] == "set" and old.name in got["mts_why"]
    ch = C.choices_for(spec, liq, "1x", 2, 1, new)
    assert (ch.mts_every, ch.mts_source) == (1, "set")
    # ... but a run built with it, or another liquid's run, changes nothing
    (old / "liquid_setup.json").write_text(json.dumps({"config": {"timestep": 2.0, "mts_every": 2,
                                                                  "mts_source": "default"}}), encoding="utf-8")
    assert C.mts_for(spec, liq, new) == {}
    off = C.Spec.from_dict({**spec.to_dict(), "mts": "off"})
    assert C.mts_for(off, off.liquid("pfa"), new)["mts_why"] == "the campaign's mts is off"
    with pytest.raises(C.CampaignError, match="mts"):
        C.Spec.from_dict({**spec.to_dict(), "mts": "4/2"})
