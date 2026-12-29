"""The methods guide (chem.method_guide): coverage of every choice the GUI and the pipeline offer, name matching,
rendering, the CLI and docs/METHODS.md."""

import re
import subprocess
import sys
from pathlib import Path

import pytest

from quantabench.chem import engines, solvents
from quantabench.chem import method_guide as guide

ROOT = Path(__file__).resolve().parents[1]


def _gui_lists():
    pytest.importorskip("PySide6")
    from quantabench.gui import main_window

    return main_window


# ------------------------------------------------------------------ coverage
def test_every_engine_has_an_entry_and_an_implementation_line():
    """A new engine without an explanation fails here: add its entry (or map it in ENGINE_ENTRIES) and its line."""
    for key in engines.method_keys():                  # "auto" and every registered engine, plugins included
        e = guide.for_engine(key)
        assert e is not None, f"engine {key!r} has no methods-guide entry (method_guide.ENGINE_ENTRIES)"
        if key != "auto":
            assert guide.engine_note(key), f"engine {key!r} has no line in {e.key}.implementations"
    assert set(guide.ENGINE_ENTRIES) >= set(engines.method_keys())


def test_every_gui_choice_has_an_entry():
    mw = _gui_lists()
    for k, _label in mw.CREST_METHODS:
        assert k in guide.CREST_LEVEL_ENTRIES and guide.CREST_LEVEL_ENTRIES[k] in guide.ENTRIES, k
    for k, _label in mw.OPTIMIZERS:
        assert guide.OPTIMIZER_ENTRIES.get(k) in guide.ENTRIES, k
    for k, _label in mw.CONFORMER_SEARCHES:
        assert guide.CONFORMER_SEARCH_ENTRIES.get(k) in guide.ENTRIES, k
    for name in (*mw.QM_FUNCTIONALS, *mw.QM_BASES):
        e = guide.lookup(name)
        assert e is not None, f"QM choice {name!r} has no methods-guide entry"
        assert e.family in ("DFT functionals and HF", "Basis sets"), (name, e.family)
    # the pipeline's own option values too, not only what the GUI lists
    from quantabench.chem import crest

    for k in crest.METHOD_FLAGS:
        assert k in guide.CREST_LEVEL_ENTRIES, k


def test_every_solvation_model_has_an_entry():
    models = {m for info in engines.all_engines().values() for m in info.solvation} | {"pcm", ""}
    for m in models:
        assert guide.SOLVATION_MODEL_ENTRIES.get(m) in guide.ENTRIES, m
    # what the Solvent box shows: the engine's default model, gas phase when it has none, the overview for auto
    assert guide.solvation_entry("tblite-gfn2", "water", ("alpb", "gbsa", "cpcm")).key == "alpb"
    assert guide.solvation_entry("mopac-pm7", "water", ("cosmo",)).key == "cosmo"
    assert guide.solvation_entry("aimnet2", "water", ()).key == "gas-phase"
    assert guide.solvation_entry("auto", "water").key == "solvation"
    assert guide.solvation_entry("xtb-gfn2", "", ("alpb",)).key == "gas-phase"
    assert set(solvents.SOLVENTS)          # every solvent maps through the same models (no per-solvent entries)


def test_spartan_levels_and_concepts_are_there():
    for key in ("spartan-b3lyp", "spartan-wb97x-d", "spartan-pm6", "dispersion", "basis-sets", "solvation",
                "single-point", "boltzmann", "homo-lumo", "b3lyp", "crest"):
        assert key in guide.ENTRIES


# ------------------------------------------------------------------ data quality
def test_entries_are_complete_and_links_resolve():
    anchors = [e.anchor for e in guide.ENTRIES.values()]
    assert len(anchors) == len(set(anchors))
    assert all(re.fullmatch(r"[a-z0-9-]+", a) for a in anchors)
    for e in guide.ENTRIES.values():
        assert e.family in guide.FAMILIES
        for field in ("name", "summary", "what", "good_for", "watch_out", "cost", "dispersion", "solvation"):
            assert getattr(e, field).strip(), (e.key, field)
        summary = guide.plain(e.summary)
        assert len(summary) <= 120 and "\n" not in summary, (e.key, len(summary))    # one line in the GUI
        assert len(e.references) <= (4 if e.key == "ligpargen" else 3), e.key    # the server, the charges, BOSS, OPLS-AA
        for r in e.references:
            assert r.doi.startswith("10.") and r.year > 1900 and r.journal and r.authors, (e.key, r)
            assert r.url.startswith("https://doi.org/10.")
        texts = (e.summary, e.what, e.good_for, e.watch_out, e.cost, e.dispersion, e.solvation,
                 *(t for _k, t in e.implementations))
        for t in texts:
            for m in re.finditer(r"\[\[([^\]|]+)", t):
                assert m.group(1) in guide.ENTRIES, (e.key, m.group(1))
            assert t.count("`") % 2 == 0, (e.key, t)
        for k in e.see_also:
            assert k in guide.ENTRIES and k != e.key, (e.key, k)
        for k, _note in e.implementations:
            assert guide.ENGINE_ENTRIES.get(k) == e.key, (e.key, k)


def test_names_do_not_collide():
    """Every spelling (key, anchor, name, alias) of an entry finds that entry, not another one."""
    for e in guide.ENTRIES.values():
        for name in (e.key, e.anchor, e.name, *e.aliases):
            assert guide.lookup(name) is e, (name, e.key, getattr(guide.lookup(name), "key", None))


# ------------------------------------------------------------------ matching
@pytest.mark.parametrize("name, key", [
    ("wb97x-d", "wb97x-d"), ("ωB97X-D", "wb97x-d"), ("WB97XD", "wb97x-d"), ("wB97X-D", "wb97x-d"),
    ("gfn2", "gfn2-xtb"), ("GFN2-xTB", "gfn2-xtb"), ("tblite-gfn2", "gfn2-xtb"), ("xtb-gfn1", "gfn1-xtb"),
    ("mopac-pm6", "pm6-d3h4x"), ("PM7", "pm7"), ("mmff", "mmff94s"), ("gfnff", "gfn-ff"), ("GFN-FF", "gfn-ff"),
    ("B3LYP-D3(BJ)", "b3lyp-d3bj"), ("b3lyp", "b3lyp"), ("PBE0", "pbe0-d3bj"), ("M06-2X", "m06-2x"),
    ("6-31G(d)", "6-31g*"), ("6-31g*", "6-31g*"), ("6-31+G*", "6-31+g*"), ("6-311+G(d,p)", "6-311+g**"),
    ("def2svp", "def2-svp"), ("DEF2-TZVP", "def2-tzvp"), ("aug-cc-pVDZ", "aug-cc-pvdz"),
    ("gfn2//gfnff", "crest-gfn2//gfnff"), ("crest", "crest"), ("rdkit", "rdkit-etkdg"), ("ETKDGv3", "rdkit-etkdg"),
    ("D3(BJ)", "dispersion"), ("D4", "dispersion"), ("ALPB", "alpb"), ("C-PCM", "pcm"), ("cpcm", "pcm"),
    ("IEF-PCM", "pcm"), ("smd", "smd"), ("native", "native-optimizer"), ("L-BFGS", "lbfgs"),
    ("Boltzmann", "boltzmann"), ("HOMO", "homo-lumo"), ("spartan pm6", "spartan-pm6"), ("6-311pgss", "6-311+g**"),
    ("ωB97M-V", "wb97m"), ("auto", "auto"),
])
def test_loose_name_matching(name, key):
    e = guide.lookup(name)
    assert e is not None and e.key == key, (name, getattr(e, "key", None))


def test_unknown_names_levels_and_search():
    assert guide.lookup("not-a-method") is None
    assert guide.lookup("6-31g") is None                       # 6-31G is not 6-31G*: '*' is not loose
    assert [e.key for e in guide.lookup_level("wB97X-D/def2-SVP")] == ["wb97x-d", "def2-svp"]
    assert [e.key for e in guide.lookup_level("b3lyp-d3bj/6-311+G**")] == ["b3lyp-d3bj", "6-311+g**"]
    assert "anion" in guide.plain(guide.get("def2-svpd").good_for).lower()
    hits = [e.key for e in guide.search("anion")]
    assert "def2-svpd" in hits and "basis-sets" in hits
    assert [e.key for e in guide.search("wb97x-d")] == ["wb97x-d"]
    assert guide.search("") == list(guide.ENTRIES.values())
    assert "wb97x-d" in guide.suggestions("wb97x")


# ------------------------------------------------------------------ rendering
def test_rendering_links_code_and_escapes():
    e = guide.get("gfn2-xtb")
    html = guide.html_entry(e)
    assert '<a href="guide:dispersion">' in html and "https://doi.org/10.1021/acs.jctc.8b01176" in html
    assert "[[" not in html and "`" not in html
    text = guide.text_entry(e)
    assert "[[" not in text and "tblite-gfn2:" in text and "xtb-gfn2:" in text and "gfn2-xtb:" in text
    assert max(len(line) for line in text.splitlines()) <= 100
    md = guide.markdown_entry(guide.get("6-31g*"))
    assert "### 6-31G\\*" in md and '<a id="6-31gs"></a>' in md
    mmff = guide.markdown_entry(guide.get("mmff94s"))      # a DOI with < > ( ): percent-encoded in the link
    assert "https://doi.org/10.1002/%28SICI%291096-987X%28199604%2917%3A5/6%3C490" in mmff
    s = guide.summary_html(guide.get("b3lyp"))
    assert s.startswith("<b>B3LYP (no dispersion)</b>: ") and s.endswith('<a href="guide:b3lyp">More…</a>')


def test_methods_doc_is_up_to_date():
    doc = (ROOT / "docs" / "METHODS.md").read_text(encoding="utf-8")
    assert doc == guide.markdown_document(), "docs/METHODS.md is out of date: run python scripts/write_methods_doc.py"
    for e in guide.ENTRIES.values():
        assert f'<a id="{e.anchor}"></a>' in doc
    for anchor in set(re.findall(r"\]\(#([a-z0-9-]+)\)", doc)):
        assert guide.by_anchor(anchor) is not None, anchor


def test_write_methods_doc_check_mode():
    cp = subprocess.run([sys.executable, str(ROOT / "scripts" / "write_methods_doc.py"), "--check"],
                        capture_output=True, text=True, timeout=120)
    assert cp.returncode == 0, cp.stderr
    assert "up to date" in cp.stdout


def test_readme_and_engines_link_the_guide():
    assert "docs/METHODS.md" in (ROOT / "README.md").read_text(encoding="utf-8")
    assert "METHODS.md" in (ROOT / "docs" / "ENGINES.md").read_text(encoding="utf-8")


# ------------------------------------------------------------------ CLI
def test_cli_methods_list_and_entries(capsys):
    from quantabench import cli

    assert cli.main(["methods"]) == 0
    out = capsys.readouterr().out
    for family in guide.FAMILIES:
        assert family in out
    assert "wb97x-d" in out and "crest-gfn2//gfnff" in out

    assert cli.main(["methods", "wb97x-d"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("ωB97X-D  [DFT functionals and HF]") and "Chai, Head-Gordon" in out
    assert "https://doi.org/10.1039/B810189B" in out

    assert cli.main(["methods", "GFN2"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("GFN2-xTB") and "tblite-gfn2:" in out and "dxtb" in out

    assert cli.main(["methods", "ωB97X-D/def2-SVP"]) == 0
    out = capsys.readouterr().out
    assert "ωB97X-D  [" in out and "def2-SVP  [" in out

    assert cli.main(["methods", "--search", "anion"]) == 0
    assert "def2-svpd" in capsys.readouterr().out


def test_cli_methods_unknown_name(capsys):
    from quantabench import cli

    assert cli.main(["methods", "wb97"]) in (0, 1)            # several entries mention it: listed, not guessed
    captured = capsys.readouterr()
    assert "wb97x-d" in captured.out + captured.err
    assert cli.main(["methods", "zzz-not-a-method"]) == 1
    assert "No entry named" in capsys.readouterr().err


# ------------------------------------------------------------------ what each method corrects (ADV-1)
def test_decision_lines_render_everywhere():
    assert set(guide.DECISIONS) <= set(guide.ENTRIES)
    for key in ("dispersion", "gcp", "def2-svpd", "pcm", "alpb", "smd", "r2scan-3c", "pm6-d3h4x", "gfn2-xtb"):
        e = guide.get(key)
        assert e.corrects, key
        assert f"Corrects: {guide.plain(e.corrects)[:30]}" in guide.text_entry(e, width=400), key
        assert "<b>Corrects:</b>" in guide.html_entry(e) and "- **Corrects:**" in guide.markdown_entry(e)
    assert "cavity or dispersion" in guide.get("pcm").corrects and "non-polar" in guide.get("alpb").corrects
    assert "superposition" in guide.get("gcp").corrects
    assert guide.get("aimnet2").avoid_for.startswith("Open shells")
    assert [e.key for e in guide.search("superposition")][:1] == ["gcp"]


def test_new_entries_and_moved_aliases():
    for name, key in (("r2SCAN-3c", "r2scan-3c"), ("HF-3c", "r2scan-3c"), ("g-xTB", "g-xtb"), ("gxtb", "g-xtb"),
                      ("BSSE", "gcp"), ("counterpoise", "gcp"), ("pKa", "protonation"), ("rank step", "conformer-ranking"),
                      ("r2scan", "r2scan"), ("hf", "hf")):
        assert guide.lookup(name).key == key, name
    assert guide.R_GXTB.citation().endswith("ChemRxiv (preprint) (2025).")      # no volume or pages: no stray commas
    assert "Chem. Sci. 16, 10228-10244 (2025)." in guide.R_AIMNET2.citation()
    assert guide.R_OPENMM8.citation().startswith("Eastman et al. OpenMM 8")          # one period after "et al."


# ------------------------------------------------------------------ surface tension from MD (DOCS-ST-1)
ST_KEYS = ("st-overview", "st-slab-build", "st-slab-size", "st-pressure-tensor", "st-long-range",
           "st-slab-vs-droplet", "st-other-routes", "st-error-bars", "st-vs-experiment")


def test_surface_tension_chapter():
    """The chapter's entries, in order, all linked from the overview and found together by a search."""
    chapter = dict(guide.by_family())["Surface tension from MD"]
    assert [e.key for e in chapter] == list(ST_KEYS)
    overview = guide.get("st-overview")
    for key in ST_KEYS[1:]:
        assert f"[[{key}|" in overview.what, key
    assert set(ST_KEYS) <= {e.key for e in guide.search("surface tension")}       # the family's name matches too
    for name, key in (("Kirkwood-Buff", "st-pressure-tensor"), ("LJ-PME", "st-long-range"),
                      ("pppm/disp", "st-long-range"), ("test-area", "st-other-routes"),
                      ("steered pull", "st-other-routes"), ("Tolman length", "st-slab-vs-droplet"),
                      ("blocking curve", "st-error-bars"), ("ThermoML", "st-vs-experiment"),
                      ("liquid slab", "st-overview"), ("capillary waves", "st-slab-size"), ("Packmol", "st-slab-build")):
        assert guide.lookup(name).key == key, name
    assert "st-overview" in guide.get("parachor-sugden").see_also
    for key in ST_KEYS:                                    # the CLI's text fits 100 columns (a long DOI may not)
        lines = [x for x in guide.text_entry(guide.get(key)).splitlines() if not x.strip().startswith("https://")]
        assert max(len(line) for line in lines) <= 100, key


def test_surface_tension_chapter_matches_the_defaults():
    """The numbers the chapter states are md.liquid's defaults: when one changes, update the chapter's text."""
    from quantabench.md import liquid as L

    cfg = L.LiquidSlabConfig()
    assert L.SIZES["pilot"] == (40.0, 100.0) and L.SIZES["full"][0] == 50.0 and cfg.size == "pilot"
    assert (cfg.vacuum, cfg.warmup_ps, cfg.compress_ps, cfg.bulk_ns, cfg.settle_ns, cfg.production_ns) == \
        (50.0, 10.0, 50.0, 1.0, 2.0, 10.0)
    assert (cfg.temperature, cfg.pressure_atm, cfg.timestep, cfg.packmol_density_factor) == (298.15, 1.0, 1.0, 0.95)
    assert (cfg.pressure_every, cfg.kb_every, cfg.kb_every_double, cfg.frame_every, cfg.ta_every) == \
        (10, 20, 40, 1000, None)
    # TA-DEFAULT: the test area every 200 fs on a GPU with FP64 by default, as the chapter says
    from quantabench.md import openmm_engine as OE

    assert cfg.ta_steps == 200 and OE.TA_DEFAULT_FS == 200.0
    assert "by default every 200 fs" in " ".join(guide.text_entry(guide.get("st-other-routes")).split())
    # the start and the guard (SLAB-START-1), and the frame check's rule (md.surface_tension)
    assert (cfg.orientation, cfg.conformers, cfg.conformer_window) == ("random", "auto", 3.0)
    assert L.CONFORMERS_AUTO == 8 and "starts from up to 8 distinct conformers" in " ".join(
        guide.text_entry(guide.get("st-slab-build")).split())                  # CONF-START-1
    assert (cfg.anneal_temperature, cfg.anneal_ps, cfg.cool_ps) == (None, 200.0, 200.0)
    assert (cfg.guard, cfg.guard_t_band, cfg.guard_pe_kt, cfg.guard_bulk_t_band, cfg.guard_bulk_rho_band) == \
        (True, (0.5, 2.0), 100.0, (0.8, 1.2), (0.75, 1.25))
    from quantabench.md import surface_tension as ST

    assert (ST.FRAME_CHECK_STAT, ST.FRAME_CHECK_REL, ST.ESTIMATORS[0]) == (0.5, 0.01, "on-the-fly")
    text = " ".join(guide.text_entry(guide.get(k)) for k in ("st-slab-build", "st-pressure-tensor"))
    for word in ("--orientation", "--conformers", "--anneal-temperature", "--no-guard", "--sigma-estimator"):
        assert word in text, word
    # the reruns' numbers are in (2026-12-05): nothing says they are still to come, and the box fit reads the same
    texts = {k: " ".join(guide.text_entry(guide.get(k)).split()) for k in (*ST_KEYS, "oplsaa", "oplsaa-pf")}
    assert not any("not quoted here yet" in t or "results to come" in t for t in texts.values())
    for key in ("st-slab-size", "st-vs-experiment"):
        assert "15.07 ± 0.33" in texts[key], key


def test_entry_figures_render_everywhere():
    e = guide.get("st-slab-size")
    first = e.figure.splitlines()[0]
    assert "vacuum" in e.figure and "interface" in e.figure
    html = guide.html_entry(e)
    assert "<pre>" in html and "+----------+" in html
    assert f"```text\n{first}\n" in guide.markdown_entry(e)
    assert f"\n  {first}\n" in guide.text_entry(e)
    assert "<pre>" not in guide.html_entry(guide.get("wb97x-d"))          # entries without a figure: none


# ------------------------------------------------------------------ MD force fields and MD basics (DOCS-MD-1)
MDFF_KEYS = ("mdff-overview", "oplsaa", "oplsaa-pf", "oplsaa-any", "ligpargen", "openff-sage", "gaff2", "md-ff-fit", "md-ff-surrogate", "md-rigid-uff",
             "md-water-ions")
MDB_KEYS = ("md-ensembles", "md-thermostats", "md-timestep", "md-equilibration", "md-long-range", "md-transport", "md-solvation", "md-water-surface", "md-water-film",
            "md-water-oil", "md-structure", "md-precision",
            "md-block-averaging")


def test_md_chapters():
    """The two MD families, in order, before the surface-tension chapter; the overview links every force field."""
    fams = dict(guide.by_family())
    assert [e.key for e in fams["MD force fields"]] == list(MDFF_KEYS)
    assert [e.key for e in fams["MD basics"]] == list(MDB_KEYS)
    assert guide.FAMILIES.index("MD force fields") < guide.FAMILIES.index("MD basics") < \
        guide.FAMILIES.index("Surface tension from MD")
    overview = guide.get("mdff-overview")
    for key in MDFF_KEYS[1:]:
        assert f"[[{key}" in overview.what, key
    assert set(MDB_KEYS) <= {e.key for e in guide.search("MD basics")}
    for name, key in (("OPLS-AA", "oplsaa"), ("OPLS-AA/PF", "oplsaa-pf"), ("ff build", "oplsaa-any"), ("--fccf-torsion", "oplsaa-pf"),
                      ("LigParGen", "ligpargen"), ("ligpargen-cm1a-lbcc", "ligpargen"), ("FF-2", "ligpargen"),
                      ("OpenFF", "openff-sage"), ("Sage", "openff-sage"), ("AM1-BCC", "openff-sage"),
                      ("NAGL", "openff-sage"), ("GAFF", "gaff2"), ("rigid UFF", "md-rigid-uff"),
                      ("TIP4P/2005", "md-water-ions"), ("Joung-Cheatham", "md-water-ions"), ("NPT", "md-ensembles"),
                      ("Nosé-Hoover", "md-thermostats"), ("nose-hoover", "md-thermostats"),
                      ("Monte Carlo barostat", "md-thermostats"), ("SHAKE", "md-timestep"),
                      ("time step", "md-timestep"), ("equilibration", "md-equilibration"), ("PME", "md-long-range"),
                      ("slab correction", "md-long-range"), ("FP64", "md-precision"),
                      ("mixed precision", "md-precision"), ("block averaging", "md-block-averaging"),
                      # the surface-tension chapter keeps its own names
                      ("LJ-PME", "st-long-range"), ("pppm/disp", "st-long-range"), ("blocking curve", "st-error-bars"),
                      ("UFF", "uff")):
        assert guide.lookup(name).key == key, name
    for a, b in (("st-long-range", "md-long-range"), ("st-error-bars", "md-block-averaging"),
                 ("st-overview", "mdff-overview"), ("uff", "md-rigid-uff")):
        assert b in guide.get(a).see_also, (a, b)
    for key in (*MDFF_KEYS, *MDB_KEYS):                    # the CLI's text fits 100 columns (a long DOI may not)
        lines = [x for x in guide.text_entry(guide.get(key)).splitlines() if not x.strip().startswith("https://")]
        assert max(len(line) for line in lines) <= 100, key
    for key in ("oplsaa", "oplsaa-pf", "oplsaa-any", "ligpargen", "openff-sage", "gaff2", "md-rigid-uff"):
        assert guide.get(key).use_for and guide.get(key).avoid_for, key


def test_md_chapters_match_the_code():
    """The defaults the MD chapters state are the code's: when one changes, update the entry's text."""
    from quantabench.md import forcefield as F
    from quantabench.md import lammps as SMD
    from quantabench.md import liquid as L
    from quantabench.md import long_range as LR
    from quantabench.md import openmm_engine as OE
    from quantabench.md import openmm_run as OR
    from quantabench.md import oplsaa as O

    assert (F.DEFAULT_FF, F.FALLBACK_FF, F.DEFAULT_OPENFF) == ("oplsaa", "oplsaa-pf", "openff-2.3.0.offxml")
    assert F.LIGPARGEN_FF == "ligpargen-cm1a-lbcc" and F.LIGPARGEN_FF in guide.get("ligpargen").what
    from quantabench.md import ff_charges

    assert f"{ff_charges.CM5_XTB_SCALE:g} times the CM5 charges" in " ".join(guide.get("oplsaa-any").what.split())
    assert set(F.FCCF_TORSIONS) == {"gromacs", "wj2001"}
    assert (O.MIXING, O.SPECIAL_LJ, O.SPECIAL_COUL) == ("geometric", (0.0, 0.0, 0.5), (0.0, 0.0, 0.5))
    cfg = L.LiquidSlabConfig()
    assert (cfg.timestep, cfg.tdamp, cfg.pdamp, cfg.friction, cfg.barostat_every, cfg.momentum_every) == \
        (1.0, 100.0, 1000.0, 1.0, 25, 1000)
    assert (cfg.warmup_ps, cfg.bulk_ns, cfg.settle_ns, cfg.production_ns, cfg.kb_every_double) == (10.0, 1.0, 2.0, 10.0, 40)
    assert (cfg.anneal_temperature, cfg.anneal_ps, cfg.cool_ps, cfg.orientation, cfg.guard) == \
        (None, 200.0, 200.0, "random", True)                        # md-equilibration's stages (SLAB-START-1)
    assert OR.WARMUP_FRICTION == 20.0 and OE.OPENMM_EWALD_TOLERANCE == 1e-5
    from quantabench.md import preflight as PF

    # md-timestep's steps per period of the fastest free bond: refused below 7, a warning below 9, a note below 10
    assert (PF.STEPS_PER_PERIOD_ERROR, PF.STEPS_PER_PERIOD_NOTE, PF.STEPS_PER_PERIOD_WARN) == (7.0, 9.0, 10.0)
    assert LR.DEFAULT_CUTOFF == {"ewald": 12.0, "cutoff": 16.0} and LR.COULOMB_ACCURACY["ewald"] == 1e-6
    assert (LR.DISP_G_RC, LR.DISP_H_G, LR.COUL_H_G) == (2.77, 0.52, 0.47)
    smd = SMD.SMDConfig()
    assert (smd.soft_timestep, smd.timestep, smd.soft_damp, smd.equil_damp, smd.pull_damp) == (0.5, 1.0, 10.0, 100.0, 1000.0)
    assert (smd.spring_k, smd.pull_velocity, smd.pull_distance, smd.cutoff, smd.slab_factor) == (10.0, 1e-4, 15.0, 12.0, 3.0)
