"""SIM-2: setup templates (md.templates, md setup / md templates). Each ready liquid-slab template fills the panel's
choices and writes an ordinary md liquid-slab folder; the 2 fs one is for molecules without hydrogen and keeps every
sample at the same fs; planned ones are listed but refused; no template changes a default."""

import json
from dataclasses import fields

import pytest

from quantabench import cli
from quantabench.md import liquid as L
from quantabench.md import simulate as SIM
from quantabench.md import templates as T

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
HEXANE = "CCCCCC"


def test_the_templates_are_well_formed():
    names = {f.name for f in fields(SIM.SlabChoices)}
    assert len({t.key for t in T.TEMPLATES}) == len(T.TEMPLATES) and T.DEFAULT == T.TEMPLATES[0].key
    for t in T.TEMPLATES:
        assert t.status in T.STATUSES and t.title and t.summary and t.measures and t.help
        assert set(t.values) <= names, t.key
        assert "Brand" not in t.help and "SyncThing" not in t.help and "C:\\" not in t.help
        if t.kind == "liquid-slab" and t.ready:
            assert T.BOX_SIZE_HELP in t.help                 # the box-size trade-off, not decided: described
            assert T.apply(t, SIM.SlabChoices(smiles=C6F14)).smiles == C6F14
        if not t.ready:
            assert not T.applies(t, C6F14)[0]
            with pytest.raises(ValueError):
                T.apply(t)
    assert [t.key for t in T.TEMPLATES if t.ready] == ["liquid-slab", "liquid-slab-validated", "liquid-slab-2fs",
                                                       "liquid-slab-reference", "rigid-pull", "bulk-liquid",
                                                       "liquid-transport", "water-slab", "water-liquid", "solvation", "water-surface"]
    with pytest.raises(ValueError):
        T.apply("rigid-pull")                                 # the Surface builder's
    with pytest.raises(KeyError):
        T.get("nope")
    assert "Measures:" in T.describe("liquid-slab-2fs")


def test_no_template_changes_a_default():
    assert SIM.SlabChoices().timestep == 1.0 and L.LiquidSlabConfig().timestep == 1.0
    assert T.apply("liquid-slab", SIM.SlabChoices()) == SIM.SlabChoices(template="liquid-slab")   # the CLI's own
    v = T.apply("liquid-slab-validated", SIM.SlabChoices(smiles=C6F14, name="C6F14", temperature=310.0, seed=7))
    assert (v.ff, v.engine, v.long_range, v.cutoff, v.packing, v.orientation, v.vacuum) == \
        ("oplsaa-pf", "openmm", "ewald", 12.0, "lattice", "random", 50.0, )
    assert (v.bulk_ns, v.settle_ns, v.production_ns, v.timestep, v.lateral, v.size) == (1.0, 2.0, 10.0, 1.0, None,
                                                                                         "pilot")
    assert (v.smiles, v.name, v.temperature, v.seed, v.template) == (C6F14, "C6F14", 310.0, 7, "liquid-slab-validated")


def test_two_fs_is_for_molecules_without_hydrogen():
    assert T.has_hydrogen(HEXANE) and not T.has_hydrogen(C6F14) and T.has_hydrogen("C(F)(F)F")
    assert T.has_hydrogen("not a smiles") is None
    assert T.applies("liquid-slab-2fs", C6F14) == (True, "")
    ok, why = T.applies("liquid-slab-2fs", HEXANE)
    assert not ok and "hydrogen" in why
    assert T.applies("liquid-slab-validated", HEXANE)[0]
    ch = T.apply("liquid-slab-2fs", SIM.SlabChoices(smiles=C6F14, name="C6F14", gpu="no"))
    rv = SIM.review(ch)
    cfg = rv.config
    assert cfg.timestep == 2.0 and cfg.pressure_every == 5 and cfg.profile_freq == 5000 and cfg.kb_every_double == 20
    ts = next(f for f in rv.findings if f.id == "timestep")
    assert ts.severity == "ok" and ts.values["steps_per_period"] >= 10
    # the panel lets a 2 fs time step through for a molecule with hydrogen only as far as the pre-flight error
    bad = SIM.review(SIM.SlabChoices(smiles=HEXANE, name="hexane", timestep=2.0, gpu="no", engine="lammps"))
    assert any(f.id == "timestep" for f in bad.errors)


def test_switching_between_slab_and_bulk_resets_the_stage_lengths():
    ch = SIM.SlabChoices(smiles=C6F14, name="C6F14", production_ns=20.0, thickness=80.0, temperature=310.0)
    b = T.apply("bulk-liquid", ch)
    assert b.bulk and (b.bulk_ns, b.production_ns, b.total_ns) == (0.5, 5.0, 6.5) and b.temperature == 310.0
    back = T.apply("liquid-slab", b)
    d = SIM.SlabChoices()
    assert not back.bulk and (back.bulk_ns, back.settle_ns, back.production_ns) == (d.bulk_ns, d.settle_ns, d.production_ns)
    assert T.apply("liquid-slab-validated", SIM.SlabChoices(thickness=80.0)).thickness == 80.0      # slab to slab: kept
    rows = SIM.bulk_stage_rows(b)
    assert [r["part"] for r in rows if r["ns"] >= 0.5] == ["bulk", "gas"] and rows[-1]["ns"] == 1.0


def test_cli_templates_and_setup(tmp_path, capsys):
    assert cli.main(["md", "templates"]) == 0
    out = capsys.readouterr().out
    assert "liquid-slab-validated" in out and "bulk-liquid" in out
    assert cli.main(["md", "templates", "liquid-slab-2fs", "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["values"]["timestep"] == 2.0 and d["hydrogen_free"]
    assert cli.main(["md", "templates", "nope"]) == 2
    out_dir = tmp_path / "c6f14"
    assert cli.main(["md", "setup", "--template", "liquid-slab-validated", "--smiles", C6F14, "--name", "C6F14",
                     "-o", str(out_dir), "--production-ns", "4"]) == 0
    meta = json.loads((out_dir / "liquid_setup.json").read_text(encoding="utf-8"))
    cfg = meta["config"]
    assert cfg["engine"] == "openmm" and cfg["dispersion"] == "ewald" and cfg["cutoff"] == 12.0
    assert meta["forcefield"]["key"] == "oplsaa-pf" and meta["packing"] == "lattice" and cfg["production_ns"] == 4.0
    # the same folder as md liquid-slab with the recipe's options
    assert cli.main(["md", "liquid-slab", "--smiles", C6F14, "--name", "C6F14", "-o", str(tmp_path / "ls"),
                     "--ff", "oplsaa-pf", "--engine", "openmm", "--long-range", "ewald", "--cutoff", "12",
                     "--packing", "lattice", "--production-ns", "4"]) == 0
    ls = json.loads((tmp_path / "ls" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert ls["config"] == cfg
    capsys.readouterr()
    assert cli.main(["md", "setup", "--template", "liquid-slab-2fs", "--smiles", HEXANE, "-o",
                     str(tmp_path / "h")]) == 2
    assert "hydrogen" in capsys.readouterr().err and not (tmp_path / "h").exists()
    assert cli.main(["md", "setup", "--template", "rigid-pull", "--smiles", C6F14, "-o", str(tmp_path / "r")]) == 2
    assert cli.main(["md", "setup", "--template", "solvation-box", "--smiles", C6F14, "-o", str(tmp_path / "b")]) == 2
    capsys.readouterr()
    assert cli.main(["md", "setup", "--template", "bulk-liquid", "--smiles", C6F14, "--name", "C6F14", "--engine",
                     "openmm", "-o", str(tmp_path / "bulk")]) == 0
    out = capsys.readouterr().out
    assert "md bulk-properties" in out and "64 copies" in out
    meta = json.loads((tmp_path / "bulk" / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["kind"] == "bulk-liquid" and meta["config"]["dispersion"] == "ewald" and meta["equil_ns"] == 0.5
    assert cli.main(["md", "setup", "--template", "liquid-slab-2fs", "--smiles", C6F14, "--check", "-o",
                     str(tmp_path / "chk")]) == 0
    assert "time step 2 fs" in capsys.readouterr().out and not (tmp_path / "chk").exists()


def test_md_setup_takes_mts(tmp_path, capsys):
    """MTS-1: md setup --mts OUTER/INNER, INNER the template's time step: 4/2 with the 2 fs template writes a 2 fs
    folder whose slab takes the nonbonded forces every 2 steps; an INNER that is not the time step is refused."""
    out_dir = tmp_path / "mts"
    assert cli.main(["md", "setup", "--template", "liquid-slab-2fs", "--smiles", C6F14, "-o", str(out_dir),
                     "--mts", "4/2", "--production-ns", "4"]) == 0
    cfg = json.loads((out_dir / "liquid_setup.json").read_text(encoding="utf-8"))["config"]
    assert cfg["timestep"] == 2.0 and cfg["mts_every"] == 2 and cfg["mts_split"] == "nonbonded"
    assert "Multiple time stepping: 4/2 fs" in (out_dir / "README.txt").read_text(encoding="utf-8")
    with pytest.raises(SystemExit, match="INNER must be the time step"):
        cli.main(["md", "setup", "--template", "liquid-slab-2fs", "--smiles", C6F14, "-o", str(tmp_path / "x"),
                  "--mts", "2/1"])
    assert not (tmp_path / "x").exists()
