"""The methods paragraph, references, results table and checklist from finished MD runs (``md.write_up``, WRITE-UP-1)."""

import csv
import io
import json

import pytest
from conftest import HAS_DISPLAY

from quantabench import cli
from quantabench.md import bulk as B
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import sim
from quantabench.md import write_up as W


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


@pytest.fixture(scope="module")
def perfluoropentane():
    return F.type_molecule("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", "pf-pentane", "oplsaa")


def _finish(folder, engine):
    """Every part done, by one process of a known build."""
    run = sim.Run.load(folder)
    build = ({"engine": "openmm", "version": "8.6.1", "platform": "OpenCL", "precision": "mixed", "device": "gfx1200"}
             if engine == "openmm" else {"version": "22 Jul 2025"})
    run.segments = [sim.Segment(i, p.name, machine="nova", build=build, status="done", returncode=0,
                                first_step=p.stages[0].start, last_step=p.stages[-1].end)
                    for i, p in enumerate(run.protocol.parts, 1)]
    run.state = "done"
    run.save(folder)


def _slab(tm, folder, *, seed=1, sigma=17.0, sem=0.5, ref=17.89, engine="openmm", done=True, halves=(17.1, 16.9), **kw):
    kw = {"packing": "lattice", "engine": engine, "timestep": 1.0, "seed": seed, "reference_sigma": ref,
          "reference_note": "Jasper 1972", **kw}
    L.write_liquid_slab(tm, folder, L.LiquidSlabConfig(**kw), density_estimate=0.66)
    if done:
        _finish(folder, engine)
        (folder / "surface_tension.json").write_text(json.dumps({
            "sigma": {"mean_mN_m": sigma, "sem_mN_m": sem, "n_blocks": 10, "block_ns": 1.0, "production_ns": 10.0,
                      "sample_every_fs": 40.0, "sigma_precision": "double", "first_half_mN_m": halves[0],
                      "second_half_mN_m": halves[1]},
            "sigma_estimator": "on-the-fly", "sigma_frame_check": {"n": 10001, "offset_mN_m": -0.006, "ok": True},
            "sigma_test_area": {"strain": 2e-4, "mean_mN_m": 17.1}, "bulk": {"density_g_cm3": 0.652, "sem_g_cm3": 0.0005},
            "box_A": [39.6, 39.6, 200.0], "checks": [{"check": "slab drift", "ok": True, "detail": ""}]}), encoding="utf-8")
    return folder


# ------------------------------------------------------------------------------------------------ the text
def test_one_slab_in_words(perfluoropentane, tmp_path):
    f = _slab(perfluoropentane, tmp_path / "r1", timestep=2.0, sigma=20.42, sem=0.68, ref=9.35)
    w = W.write_up([f])
    text = w.text()
    assert len(w.groups) == 1 and len(w.groups[0][1]) == 4
    n = W.read(f).meta["n_molecules"]
    for part in ("pf-pentane was described", f"The box held {n} molecules", "a cross section of 39.6 x 39.6 Å",
                 "298.15 K and 1 atm", "50 Å of vacuum on each side", "2 ns to settle and 10 ns of production",
                 "OpenMM 8.6.1 [", "OpenCL platform, mixed precision", "a time step of 2 fs", "Langevin", "Monte Carlo barostat",
                 "summed without a cutoff", "real-space range of 12 Å", "every 40 fs of production, in double precision",
                 "ten blocks of 1 ns", "10,001 saved configurations", "within 0.01 mN/m", "test-area method",
                 "No bond or angle was constrained.",
                 "In the film the nonbonded forces were evaluated every 4 fs and the others every step"):   # MTS-2
        assert part in text, part
    assert "\N{EM DASH}" not in w.markdown() and "\N{EN DASH}" not in text and "⟦" not in w.markdown() and "None" not in text
    # numbered in the order of the text, each entry once, every number in the list
    keys = [r.key for r in w.references]
    assert keys[0] == "10.1021/ja9621760" and len(set(keys)) == len(keys) and "10.1063/1.1747248" in keys
    assert "[1" in text and f"\n{len(keys)}. " in w.reference_list() and f"[{len(keys)}]" in text


def test_replicas_are_pooled_and_time_steps_told_apart(hexane, perfluoropentane, tmp_path):
    a = _slab(hexane, tmp_path / "hexane_r1", seed=1, sigma=17.0, sem=0.5)
    b = _slab(hexane, tmp_path / "hexane_r2", seed=2, sigma=18.0, sem=0.5)
    c = _slab(perfluoropentane, tmp_path / "pf", seed=3, timestep=2.0, sigma=10.0, sem=0.3, ref=9.35)
    w = W.write_up([a, b, c])
    text = w.text()
    assert "The 2 liquids were described" in text
    assert "1 fs for the molecules with hydrogen and 2 fs for those without" in text
    # MTS-2: the film without hydrogen ran at 4/2 fs by default; one paragraph still, and it says which films
    assert len(w.groups) == 1 and "multiple time steps" not in w.groups[0][0]
    assert "In the films of the molecules without hydrogen the nonbonded forces were evaluated every 4 fs" in text
    # CONF-START-1: both chains have backbone torsions, so the boxes started from several conformers, and it says so
    assert "low-energy conformers of an MMFF94s conformer search" in text and "MMFF94s Boltzmann factors" in text
    assert "in the lowest-energy conformer" not in text
    assert "simulated one to two times from independent starts" in text and "Each box held" in text
    rows = {r["liquid"]: r for r in w.rows}
    assert rows["hexane"]["runs"] == 2 and rows["hexane"]["sigma"] == pytest.approx(17.5)
    assert rows["hexane"]["sigma_se"] == pytest.approx(0.5, rel=1e-6)          # 0.35 x the Birge ratio of √2
    assert "17.5 ± 0.5" in W.table_markdown(w.rows) and "17.89" in W.table_markdown(w.rows)
    got = list(csv.DictReader(io.StringIO(W.table_csv(w.rows))))
    assert len(got) == 2 and float(got[0]["sigma_measured"]) == 17.89
    assert W.differences(w.rows)[0].startswith("σ is 0.52 mN/m from the measured value on average")


def test_engines_and_kinds_get_paragraphs_of_their_own(hexane, tmp_path):
    a = _slab(hexane, tmp_path / "omm")
    b = _slab(hexane, tmp_path / "lmp", engine="lammps", dispersion="cutoff12", cutoff=None)
    c = tmp_path / "bulk"
    B.write_bulk_liquid(hexane, c, B.BulkLiquidConfig(packing="lattice", engine="lammps", reference_density=0.655,
                                                      reference_dhvap=31.55, reference_note="CRC"), density_estimate=0.66)
    _finish(c, "lammps")
    (c / "bulk_properties.json").write_text(json.dumps({
        "density_g_cm3": 0.6512, "density_se": 0.0006, "dHvap_kJ_mol": 31.9, "dHvap_se": 0.12,
        "solubility_parameter_MPa05": 14.8, "solubility_parameter_se": 0.03, "dropped_ns": 0.5}))
    w = W.write_up([a, b, c])
    heads = [h for h, _ in w.groups]
    assert heads == ["Liquid films in OpenMM", "Liquid films in LAMMPS with a Lennard-Jones cutoff",
                     "Bulk liquids in LAMMPS with a Lennard-Jones cutoff"]
    lmp, bulk = " ".join(w.groups[1][1]), " ".join(w.groups[2][1])
    assert "Nosé-Hoover chains" in lmp and "LAMMPS (22 Jul 2025)" in lmp and "none in the film" in lmp
    assert "0.5 ns to equilibrate and 5 ns of production" in bulk and "64 copies" in bulk and "without corrections" in bulk
    assert "0.6512 ± 0.0006" in w.markdown() and "31.90 ± 0.12" in w.markdown()
    assert any(i.topic == "Dispersion" and i.status == "say" for i in w.items)


def test_changed_parameters_are_said_with_both_values(tmp_path):
    tm = F.type_molecule("CCF", "fluoroethane", "oplsaa-pf", overrides={
        "charges": {"types": {"opls_956": -0.308}, "balance": "opls_957"}, "source": "test"})
    f = _slab(tm, tmp_path / "etf", ref=None)
    w = W.write_up([f])
    assert "In this run parameters differ from the published force field: the charge of opls_956 (-0.22 to -0.308)" in w.text()
    topics = {(i.status, i.topic) for i in w.items}
    assert ("say", "Force field") in topics and ("say", "Measured values") in topics


# ------------------------------------------------------------------------------------------------ the checklist
def _status(w, topic):
    return [i.status for i in w.items if i.topic == topic]


def test_checklist_names_what_is_missing(hexane, tmp_path):
    good = [_slab(hexane, tmp_path / f"r{k}", seed=k) for k in (1, 2, 3)]
    w = W.write_up(good)
    assert not [i for i in w.items if i.status == "fix"], w.items
    assert _status(w, "Replicas") == ["ok"] and _status(w, "Box size") == ["say"] and _status(w, "Input files") == ["say"]
    # the same seed twice, an unfinished run without an analysis, halves that disagree, a lost input file
    same = _slab(hexane, tmp_path / "again", seed=1)
    assert "fix" in _status(W.write_up([good[0], same]), "Replicas")
    late = _slab(hexane, tmp_path / "late", seed=5, done=False)
    w = W.write_up([*good, late])
    assert _status(w, "Finished") == ["fix"] and _status(w, "Analysed") == ["fix"]
    drift = _slab(hexane, tmp_path / "drift", seed=6, halves=(20.0, 14.0))
    (drift / "ff.params").unlink()
    w = W.write_up([*good, drift])
    assert _status(w, "Settled") == ["fix"] and _status(w, "Input files") == ["fix"]
    assert "ff.params missing in drift" in w.markdown()
    assert [i.status for i in w.items] == sorted((i.status for i in w.items), key=["fix", "say", "ok"].index)


def test_other_folders_are_left_out_and_named(hexane, tmp_path):
    good = _slab(hexane, tmp_path / "runs" / "r1")
    other = tmp_path / "runs" / "pull"
    other.mkdir()
    (other / "liquid_setup.json").write_text(json.dumps({"kind": "smd"}))
    (other / "run.json").write_text("{}")
    assert W.find_runs(tmp_path) == [other, good] and W.find_runs(good) == [good] and W.find_runs(tmp_path / "no") == []
    w = W.write_up([good, other])
    assert len(w.runs) == 1 and "a smd run" in w.skipped[0] and "Left out:" in w.markdown()
    with pytest.raises(W.WriteUpError):
        W.write_up([other])


# ------------------------------------------------------------------------------------------------ the citations
def test_citation_styles(hexane, tmp_path):
    f = _slab(hexane, tmp_path / "r")
    ay = W.write_up([f], cite="author-year").text()
    assert "[1, Jorgensen et al. 1996" in ay and ", Kirkwood 1949]" in ay
    tex = W.write_up([f], cite="latex")
    assert "\\cite{Jorgensen1996" in tex.text() and "\\langle P_{zz}" in tex.text() and "\\AA{}" in tex.text()
    keys = [x for part in tex.text().split("\\cite{")[1:] for x in part.split("}")[0].split(",")]
    bib = tex.bibtex()
    assert keys and all(f"{{{k},\n" in bib for k in keys) and bib.count("@") == len(tex.references)
    with pytest.raises(ValueError, match="citation style"):
        W.write_up([f], cite="footnotes")


def test_recorded_references_become_entries():
    known = W._guide_by_doi()
    r = W.recorded_reference("Jorgensen, Maxwell, Tirado-Rives. Something else. J. X 1996, 118, 1-2. doi:10.1021/ja9621760 (a note)",
                             known)
    assert r.title.startswith("Development and testing of the OPLS") and r.label == "Jorgensen et al. 1996"
    r = W.recorded_reference("Doe, Roe. A title. J. Test. 2020, 5, 10-12. doi:10.1000/xyz123", known)
    assert (r.authors, r.year, r.volume, r.pages, r.label) == ("Doe, Roe", "2020", "5", "10-12", "Doe 2020")
    r = W.recorded_reference("GROMACS share/top/oplsaa.ff, LGPL-2.1", known)
    assert r.citation() == "GROMACS share/top/oplsaa.ff, LGPL-2.1" and "@misc{GROMACS," in W.bibtex([r])


def test_number_wording():
    assert W._ranges([3, 1, 2, 7, 5, 6]) == "1-3, 5-7" and W._ranges([1, 2]) == "1, 2"
    assert W._span([40, 40.0], "Å") == "40 Å" and W._span([1, 2], "fs") == "1 or 2 fs" and W._span([300, 512, 431]) == "300 to 512"
    assert W._span([]) == "" and W._span([None, 1200]) == "1,200"
    assert W.with_error(20.4224, 0.678) == "20.4 ± 0.7" and W.with_error(18.93, 1.234) == "18.9 ± 1.2"
    assert W.with_error(0.76761, 0.00018, 4) == "0.7676 ± 0.0002" and W.with_error(1.5, None) == "1.50"


# ------------------------------------------------------------------------------------------------ CLI and window
def test_cli_writes_report_table_and_bibtex(hexane, tmp_path, capsys):
    _slab(hexane, tmp_path / "runs" / "r1", seed=1)
    _slab(hexane, tmp_path / "runs" / "r2", seed=2, done=False)
    out = [tmp_path / n for n in ("r.md", "t.csv", "b.bib")]
    assert cli.main(["md", "write-up", str(tmp_path / "runs"), "--finished", "-o", str(out[0]), "--csv", str(out[1]),
                     "--bib", str(out[2])]) == 0
    err = capsys.readouterr().err
    assert "1 run(s); the checklist has" in err and "replicas" in err
    assert "Before you submit" in out[0].read_text(encoding="utf-8") and "hexane" in out[1].read_text(encoding="utf-8")
    assert "@article{Jorgensen1996" in out[2].read_text(encoding="utf-8")
    assert cli.main(["md", "write-up", str(tmp_path / "runs"), "--text"]) == 0
    assert capsys.readouterr().out.startswith("Liquid hexane was described")
    assert cli.main(["md", "write-up", str(tmp_path / "nothing")]) == 2


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display")
def test_window_ticks_the_replicas_and_saves(hexane, perfluoropentane, tmp_path):
    from PySide6.QtWidgets import QApplication

    from quantabench.gui.write_up_dialog import WriteUpDialog

    app = QApplication.instance() or QApplication([])
    a = _slab(hexane, tmp_path / "a_r1", seed=1)
    b = _slab(hexane, tmp_path / "a_r2", seed=2)
    c = _slab(perfluoropentane, tmp_path / "pf", seed=3)
    dlg = WriteUpDialog()
    assert not dlg.copy_btn.isEnabled()
    dlg.set_runs([a, b, c, tmp_path], a)
    assert dlg.list.count() == 3 and sorted(dlg.ticked()) == sorted([str(a), str(b)])
    assert "hexane" in dlg.view.toPlainText() and "replicas" not in dlg.todo.text()
    dlg.all_btn.click()
    assert len(dlg.ticked()) == 3 and "The 2 liquids" in dlg.view.toPlainText()
    dlg.style_box.setCurrentIndex(dlg.style_box.findData("latex"))
    dlg.save("references", tmp_path / "x.bib")
    dlg.save("table", tmp_path / "x.csv")
    assert "@article" in (tmp_path / "x.bib").read_text(encoding="utf-8")
    assert "pf-pentane" in (tmp_path / "x.csv").read_text(encoding="utf-8")
    dlg.copy_text()
    assert app.clipboard().text().startswith("The 2 liquids")
    dlg.none_btn.click()
    assert dlg.write_up is None and not dlg.save_btn.isEnabled()
    dlg.deleteLater()
