"""Do the repeats of a liquid agree? (``md.repeats``, MD-REPEATS-1): the flags on made-up runs whose differences are known, the
command, the campaign's warning column and the window."""

import csv
import io
import json
from dataclasses import replace

import numpy as np
import pytest
from conftest import HAS_DISPLAY

from quantabench.dist import campaign as C
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import repeats as R
from quantabench.md import sim

needs_display = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
RING = "CC1CCC(C)CC1"                                      # cis or trans: the SMILES does not say
CIS, TRANS = "C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"
N = 48


# ------------------------------------------------------------------------------------------------ made-up runs
@pytest.fixture(scope="module")
def pentane():
    return F.type_molecule("CCCCC", "pentane", "oplsaa")


@pytest.fixture(scope="module")
def ring():
    return F.type_molecule(RING, "1,4-dimethylcyclohexane", "oplsaa")


def shape(tm, smiles=None, torsion=None, seed=7):
    """Coordinates in ``tm``'s atom order: of ``smiles`` (an isomer of it), one torsion set to ``torsion`` degrees."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem import rdMolTransforms as T

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles or tm.smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    for atoms, degrees in torsion or ():
        T.SetDihedralDeg(conf, *atoms, float(degrees))
    return np.array(conf.GetPositions())


def result(folder, sigma=16.0, sem=0.2, rho=0.6200, rho_se=0.0004, **more):
    d = {"generator": "QuantaBench test",
         "sigma": {"mean_mN_m": sigma, "sem_mN_m": sem, "n_blocks": 10, "production_ns": 10.0, "sigma_precision": "double"},
         "sigma_estimator": "on-the-fly", "sigma_test_area": {"mean_mN_m": sigma + 0.1},
         "density": {"plateau_g_cm3": rho, "plateau_sem_g_cm3": rho_se, "tanh_fit": {"width_10_90": 6.1}},
         "bulk": {"density_g_cm3": rho * 1.001, "sem_g_cm3": rho_se}, "box_A": [40.1, 40.1, 180.0],
         "performance_ns_day": {"bulk": 300.0, "slab": 410.0}, "checks": [{"check": "slab drift", "ok": True, "detail": ""}], **more}
    (folder / "surface_tension.json").write_text(json.dumps(d), encoding="utf-8")
    return folder


def slab(tm, folder, shapes, seed=1, weights=None, end=None, done=True, **config):
    """A liquid-slab folder whose molecules start in ``shapes`` (one, or several with ``weights``), finished, with a
    ``slab_final.data``: the start again (nothing moved), or the start structure of the folder ``end``."""
    weights = weights or [1.0] * len(shapes)
    ens = L.ConformerEnsemble(list(shapes), [0.0] * len(shapes), list(weights), "made up", source="made up")
    cfg = L.LiquidSlabConfig(**{"packing": "lattice", "engine": "openmm", "seed": seed, "n_molecules": N, **config})
    L.write_liquid_slab(tm, folder, cfg, density_estimate=0.62, ensemble=ens, force=True)
    if done:
        run = sim.Run.load(folder)
        build = {"engine": "openmm", "version": "8.6.1", "platform": "OpenCL", "precision": "mixed"}
        run.segments = [sim.Segment(i, p.name, machine="m", build=build, status="done", returncode=0, first_step=p.stages[0].start,
                                    last_step=p.stages[-1].end) for i, p in enumerate(run.protocol.parts, 1)]
        run.state = "done"
        run.save(folder)
        (folder / R.END_FILE).write_text(((end or folder) / R.START_FILE).read_text(encoding="utf-8"), encoding="utf-8")
    return folder


TORSION = (0, 1, 2, 3)                                     # C1-C2-C3-C4 of pentane; C2-C3-C4-C5 is alike by symmetry
OTHER = (1, 2, 3, 4)


@pytest.fixture(scope="module")
def pentanes(tmp_path_factory, pentane):
    """r1 all trans, r2 with one of its two torsions gauche in every molecule (neither moved in the "run"), r3 and r4 from a
    half-and-half start."""
    root = tmp_path_factory.mktemp("pentane")
    trans = shape(pentane, torsion=((TORSION, 180.0), (OTHER, 180.0)))
    bent = shape(pentane, torsion=((TORSION, 65.0), (OTHER, 180.0)))
    r1 = result(slab(pentane, root / "pentane_r1", [trans], seed=1), 16.0, 0.2, 0.6200)
    r2 = result(slab(pentane, root / "pentane_r2", [bent], seed=2), 15.8, 0.2, 0.6241)
    r3 = result(slab(pentane, root / "pentane_r3", [trans, bent], seed=3), 16.1, 0.2, 0.6205)
    r4 = result(slab(pentane, root / "pentane_r4", [trans, bent], seed=4), 15.9, 0.2, 0.6208)
    return root, (r1, r2, r3, r4)


def run_of(name, **kw):
    base = R.Run(folder=f"/x/{name}", name=name, liquid="L", smiles="CCCCC", key="K", forcefield="OPLS-AA", temperature_K=298.15,
                 n_molecules=300, lateral_A=40.0, seed=hash(name) % 1000, finished=True, sigma=16.0, sigma_se=0.2, density=0.6200,
                 density_se=0.0002)
    return replace(base, **kw)


def kinds(c):
    return [f["kind"] for g in c["groups"] for f in g["flags"]]


# ------------------------------------------------------------------------------------------------ the numbers
def test_repeats_that_agree_have_no_flags():
    c = R.compare_runs([run_of("a", seed=1), run_of("b", seed=2, sigma=16.3, density=0.6212)])
    (g,) = c["groups"]
    assert g["flags"] == [] and R.verdict(g) == "The runs agree." and c["flags"] == 0
    assert g["pooled"]["n"] == 2 and g["pooled"]["mean"] == pytest.approx(16.15) and g["density_spread"] == pytest.approx(0.0012 / 0.6206)
    assert R.verdict(R.compare_runs([run_of("a")])["groups"][0]).startswith("A single run")


@pytest.mark.parametrize(("other", "se", "flagged"), [
    (0.6200 * 1.0025, 0.0002, False),                      # 0.25 %: under the 0.3 %
    (0.6200 * 1.0065, 0.0002, True),                       # well over it
    (0.6200 * 1.0065, 0.0008, False),                      # ... is nothing when four combined errors are 0.73 %
    (0.6200 * 1.0100, 0.0008, True),
])
def test_density_flag_is_the_larger_of_a_share_and_four_errors(other, se, flagged):
    c = R.compare_runs([run_of("a", seed=1, density_se=se), run_of("b", seed=2, density=other, density_se=se)])
    assert (kinds(c) == ["density"]) == flagged
    if flagged:
        f = c["groups"][0]["flags"][0]
        assert f["runs"] == ["a", "b"] and f["relative"] == pytest.approx(other / 0.62 - 1, rel=0.01) and "%" in f["text"]


def test_sigma_flag_at_three_combined_errors():
    def got(diff):
        return kinds(R.compare_runs([run_of("a", seed=1), run_of("b", seed=2, sigma=16.0 + diff)]))

    combined = 0.2 * 2 ** 0.5
    assert got(2.9 * combined) == [] and got(3.1 * combined) == ["sigma"]
    c = R.compare_runs([run_of("a", seed=1), run_of("b", seed=2, sigma=17.0)])
    assert "3.5 combined standard errors" in c["groups"][0]["flags"][0]["text"]
    assert c["groups"][0]["pooled"]["birge"] == pytest.approx(1.0 / combined)       # the pooled error is widened, as the campaign's


def test_the_bulk_density_is_compared_when_a_run_has_no_plateau():
    a = run_of("a", seed=1, density=None, bulk_density=0.620, bulk_density_se=0.0002)
    b = run_of("b", seed=2, bulk_density=0.626, bulk_density_se=0.0002)
    (g,) = R.compare_runs([a, b])["groups"]
    assert g["density_from"] == "bulk" and [f["kind"] for f in g["flags"]] == ["density"]
    assert "bulk stage's" in R.format_text({"groups": [g], "runs": 2, "flags": 1})


def test_groups_seeds_and_settings():
    runs = [run_of("a", seed=5, settings={"Time step (fs)": "2", "Precision": "mixed"}),
            run_of("b", seed=5, settings={"Time step (fs)": "1", "Precision": "mixed"}),
            run_of("big", n_molecules=600, seed=6), run_of("other-ff", forcefield="GAFF2", seed=7), run_of("hot", temperature_K=320.0)]
    c = R.compare_runs(runs)
    assert sorted(len(g["runs"]) for g in c["groups"]) == [1, 1, 1, 2] and kinds(c) == ["seed"]
    g = next(g for g in c["groups"] if len(g["runs"]) == 2)
    assert g["differences"] == [{"setting": "Time step (fs)", "values": {"a": "2", "b": "1"}}]
    assert "Time step (fs): 2 (a); 1 (b)" in R.format_text(c) and "the same seed (5)" in R.format_markdown(c)


def test_a_molecule_more_or_less_is_still_a_repeat():
    """A box whose count comes from the build's density estimate ends at 347 molecules in one run and 348 in the next."""
    runs = [run_of("r1", n_molecules=347, seed=1), run_of("r2", n_molecules=348, seed=2, density=0.63), run_of("r3", n_molecules=347, seed=3),
            run_of("2x", n_molecules=694, seed=4)]
    c = R.compare_runs(runs)
    assert [[r["name"] for r in g["runs"]] for g in c["groups"]] == [["r1", "r2", "r3"], ["2x"]]
    assert c["groups"][0]["flagged_runs"] == ["r1", "r2", "r3"]                             # r2 differs from both
    assert "347 to 348 molecules, 3 runs" in R.format_text(c) and "694 molecules, 1 run" in R.format_text(c)


def test_two_runs_with_one_folder_name_are_told_apart():
    c = R.compare_runs([run_of("r1", folder="/one/r1", seed=1), run_of("r1", folder="/two/r1", seed=2)])
    assert [r["name"] for r in c["groups"][0]["runs"]] == ["one/r1", "two/r1"]


# ------------------------------------------------------------------------------------------------ the structures
def test_a_molecule_cut_by_the_box_is_put_together():
    x = np.array([[[0.5, 5, 5], [9.6, 5, 5], [8.2, 6, 5], [8.0, 7.2, 5.9]]])                 # the first atom wrapped to the other side
    w = R.whole(x, [(0, 1, "b"), (1, 2, "b"), (2, 3, "b")], np.array([10.0, 10.0, 50.0]))
    assert w[0, 1].tolist() == pytest.approx([-0.4, 5, 5]) and w[0, 3].tolist() == pytest.approx([-2.0, 7.2, 5.9])
    assert np.abs(np.diff(w[0], axis=0)).max() < 1.5


def test_a_torsion_that_never_mixed_is_named(pentanes):
    root, (r1, r2, r3, r4) = pentanes
    s1, s2 = R.read_structure(r1), R.read_structure(r2)
    t1, t2 = s1["torsions"][0], s2["torsions"][0]
    assert s1["isomers"] is None and len(s1["torsions"]) == 1 and t1["alike"] == 2 and t1["types"] == "CT-CT-CT-CT"
    assert t1["start"] == pytest.approx([0, 0, 1]) and t1["end"] == pytest.approx([0, 0, 1])
    assert t2["start"] == pytest.approx([0, 0.5, 0.5])                                         # one of the two alike torsions is gauche
    c = R.compare([r1, r2])
    (g,) = c["groups"]
    assert [f["kind"] for f in g["flags"]] == ["density", "torsion"]
    f = g["flags"][1]
    assert f["end_tv"] == pytest.approx(0.5) and f["start_tv"] == pytest.approx(0.5) and f["types"] == "CT-CT-CT-CT"
    assert "Torsion CT-CT-CT-CT (C1-C2-C3-C4)" in f["text"] and "started in different conformers" in f["text"]
    assert "100 % trans against 50 % trans, 50 % gauche" in f["text"]
    assert g["flagged_runs"] == ["pentane_r1", "pentane_r2"] and R.verdict(g) == "The runs disagree: density, torsion."
    # two runs that hold the same mixture agree, whatever each molecule does
    (g,) = R.compare([r3, r4])["groups"]
    assert g["flags"] == [] and g["runs"][0]["torsions"][0]["end"] == pytest.approx([0, 0.25, 0.75])
    # the whole folder: one group of four; the half-and-half runs are within 0.3 of both others, so only r1 against r2 is flagged
    c = R.compare([root])
    assert c["runs"] == 4 and [f["runs"] for f in c["groups"][0]["flags"] if f["kind"] == "torsion"] == [["pentane_r1", "pentane_r2"]]


def test_runs_that_started_alike_and_end_apart_say_so(pentanes, pentane, tmp_path):
    _root, (r1, r2, _r3, _r4) = pentanes
    trans = shape(pentane, torsion=((TORSION, 180.0), (OTHER, 180.0)))
    a = result(slab(pentane, tmp_path / "a", [trans], seed=1))
    b = result(slab(pentane, tmp_path / "b", [trans], seed=2, end=r2))                         # it ends as r2 began
    (f,) = R.compare([a, b])["groups"][0]["flags"]
    assert f["kind"] == "torsion" and f["start_tv"] == 0.0 and "started alike" in f["text"]
    # mixed in both runs: different starts are forgiven when the ends agree
    c = result(slab(pentane, tmp_path / "c", [trans], seed=3, end=r2))
    d = result(slab(pentane, tmp_path / "d", [shape(pentane, torsion=((TORSION, 65.0), (OTHER, 180.0)))], seed=4))
    assert R.compare([c, d])["groups"][0]["flags"] == []
    # a run without its end structure: no torsion flag, and the start is still read
    (tmp_path / "d" / R.END_FILE).unlink()
    (g,) = R.compare([a, tmp_path / "d"])["groups"]
    assert g["flags"] == [] and g["runs"][1]["torsions"][0]["end"] is None and g["runs"][1]["torsions"][0]["start"] is not None


def test_cis_and_trans_builds_of_one_smiles_are_caught(ring, tmp_path):
    assert R.has_stereo(RING) and not R.has_stereo("CCCCC")
    folders = [result(slab(ring, tmp_path / f"ring_r{k}", [shape(ring, smi, seed=k)], seed=k), 25.0 + 0.1 * k)
               for k, smi in enumerate((TRANS, TRANS, CIS), 1)]
    c = R.compare(folders)
    (g,) = c["groups"]
    assert [(f["kind"], f["runs"]) for f in g["flags"]] == [("isomer", ["ring_r1", "ring_r3"]), ("isomer", ["ring_r2", "ring_r3"])]
    assert [r["isomer_label"] for r in g["runs"]] == ["A", "A", "B"] and set(g["isomers"]) == {"A", "B"}
    assert g["runs"][0]["isomers"] != g["runs"][2]["isomers"] and sum(g["runs"][2]["isomers"].values()) == N
    assert g["runs"][0]["isomer_source"] == "the geometry in system.data"
    text, md = R.format_text(c), R.format_markdown(c)
    assert "1 conformer, isomer B" in text and "Isomers as built: A = " in text
    assert "\\[C@" in md and "[C@" in text                                                    # a SMILES is no link in Markdown
    # the box is believed before the isomer the build wrote down (STEREO-1), which counts only without a start structure
    said = next(iter(g["runs"][0]["isomers"]))
    meta = json.loads((folders[2] / "liquid_setup.json").read_text())
    meta["start"]["stereo"] = {"built_smiles": said}
    (folders[2] / "liquid_setup.json").write_text(json.dumps(meta))
    got = R.compare(folders)["groups"][0]
    assert [f["kind"] for f in got["flags"]] == ["isomer", "isomer"] and got["runs"][2]["isomer_source"] == "the geometry in system.data"
    (folders[2] / "system.data").unlink()
    got = R.compare(folders)["groups"][0]
    assert "isomer" not in [f["kind"] for f in got["flags"]] and got["runs"][2]["isomer_source"] == "liquid_setup.json"


def test_mirror_images_are_one_liquid():
    r, s = "C[C@H](O)CC", "C[C@@H](O)CC"
    assert R.mirrored({r: 10}) == R.canonical({s: 10}) != R.canonical({r: 10})
    assert R.isomer_distance({r: 10}, {s: 10}) == 0.0 and R.isomer_distance({r: 10}, {r: 5, s: 5}) == 0.5
    a, b = run_of("a", seed=1, isomers={r: 300}), run_of("b", seed=2, isomers={s: 300})
    assert kinds(R.compare_runs([a, b])) == []
    assert kinds(R.compare_runs([a, run_of("c", seed=3, isomers={r: 150, s: 150})])) == ["isomer"]
    cis, trans = "C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"
    assert R.isomer_distance({cis: 4}, {trans: 4}) == 1.0
    shapes = [[{"torsion": "C1-C2-C3-C4", "types": "CT-CT-CT-CT", "start": x, "end": x}] for x in ([0, 0, 1], [0, 1, 0])]
    pair = [run_of(n, seed=i, isomers={iso: 300}, torsions=t) for i, (n, iso, t) in enumerate(zip("ab", (cis, trans), shapes, strict=True))]
    assert kinds(R.compare_runs(pair)) == ["isomer"]           # a side chain that sits otherwise on another isomer is no second fault
    assert kinds(R.compare_runs([replace(r, isomers={cis: 300}) for r in pair])) == ["torsion"]


def test_what_a_folder_says(pentanes):
    _root, (r1, _r2, _r3, _r4) = pentanes
    r = R.read(r1)
    assert (r.liquid, r.forcefield, r.n_molecules, r.seed, r.finished, r.conformers) == ("pentane", "OPLS-AA", N, 1, True, 1)
    assert (r.sigma, r.sigma_se, r.sigma_test_area, r.density, r.width_10_90_A, r.ns_day) == (16.0, 0.2, 16.1, 0.62, 6.1, 410.0)
    assert r.settings["Engine"] == "openmm 8.6.1" and r.settings["Precision"] == "mixed" and r.settings["Multiple time stepping"] == "off"
    assert r.settings["Built with"].startswith("QuantaBench") and r.settings["Analyzed with"] == "QuantaBench test"
    assert R.read(r1, structure=False).torsions == []
    with pytest.raises(R.RepeatsError):
        R.read(r1.parent)


def test_single_precision_uses_the_campaigns_rule(pentanes, pentane, tmp_path):
    trans = shape(pentane)
    a = result(slab(pentane, tmp_path / "a", [trans]), 14.3, 0.7, sigma_corrected={"mean_mN_m": 14.2, "sem_mN_m": 0.71})
    d = json.loads((a / "surface_tension.json").read_text())
    d["sigma"]["sigma_precision"] = "single"
    (a / "surface_tension.json").write_text(json.dumps(d))
    r = R.read(a, structure=False)
    assert (r.sigma, r.sigma_se) == (14.2, 0.71) and "frame check" in r.sigma_source
    del d["sigma_corrected"]
    (a / "surface_tension.json").write_text(json.dumps(d))
    r = R.read(a, structure=False)
    assert r.sigma == 14.3 and any("frame check has not run" in n for n in r.notes)
    (a / "surface_tension.json").unlink()
    r = R.read(a, structure=False)
    assert r.sigma is None and any("no surface_tension.json" in n for n in r.notes)


def test_the_cache_reads_a_folder_once(pentanes, tmp_path, monkeypatch):
    _root, (r1, r2, _r3, _r4) = pentanes
    calls = []
    real = R.molecules
    monkeypatch.setattr(R, "molecules", lambda path, tm, n: (calls.append(path), real(path, tm, n))[1])
    cache = R.Cache(tmp_path / "log" / "repeats_m.json")
    first = R.compare([r1, r2], cache=cache)
    assert len(calls) == 4 and (tmp_path / "log" / "repeats_m.json").is_file()
    again = R.compare([r1, r2], cache=R.Cache(tmp_path / "log" / "repeats_m.json"))
    assert len(calls) == 4 and again["groups"][0]["flags"] == first["groups"][0]["flags"]
    assert R.Cache(tmp_path / "log" / "repeats_m.json").get(r1.parent / "pentane_r3") is None  # another folder
    stale = R.Cache(tmp_path / "log" / "repeats_m.json")
    stale.data["pentane_r1"]["stamp"][0] = [1, 1]                                              # its start structure has changed
    assert stale.get(r1) is None and stale.get(r2) is not None


# ------------------------------------------------------------------------------------------------ the command
def test_the_command(pentanes, tmp_path, capsys):
    from quantabench.cli import main

    root, (r1, r2, _r3, _r4) = pentanes
    assert main(["md", "compare", str(r1), str(r2), "-q"]) == 0                                # flags are information: still 0
    out = capsys.readouterr().out
    assert "2 runs in 1 group, 2 flags" in out and "pentane, OPLS-AA, 298.15 K, 48 molecules, 2 runs" in out
    assert "! Torsion: Torsion CT-CT-CT-CT (C1-C2-C3-C4)" in out and "! Density: The density differs by 0.66 %" in out
    head = next(line for line in out.splitlines() if line.startswith("Run "))
    assert head.split() == "Run Seed σ (mN/m) Test-area σ Density (g/cm³) Width 10-90 (Å) ns/day Start Flags".split()
    assert main(["md", "compare", str(root), "--json", "-q"]) == 0
    c = json.loads(capsys.readouterr().out)
    assert c["runs"] == 4 and c["limits"]["torsion_total_variation"] == 0.3 and len(c["groups"][0]["runs"]) == 4
    report = tmp_path / "repeats.md"
    assert main(["md", "compare", str(root), "--markdown", "-q", "-o", str(report)]) == 0
    md = capsys.readouterr().out
    assert md == report.read_text(encoding="utf-8") and md.startswith("# Repeats compared") and "| pentane_r1 | 1 | 16.00 ± 0.20 |" in md
    assert "\N{EM DASH}" not in md
    assert main(["md", "compare", str(r1), str(r2), "-q", "--no-structure"]) == 0
    assert "Torsion" not in capsys.readouterr().out.split("Flagged between")[0]
    assert main(["md", "compare", str(tmp_path / "nothing")]) == 2
    assert "no liquid-slab folder" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------ the campaign
def _campaign(tmp_path, pentanes):
    """A campaign whose two pentane slots are filled by r1 and r2 (the torsion that never mixed), and one liquid without runs."""
    _root, (r1, r2, _r3, _r4) = pentanes
    spec = C.Spec.from_dict({"name": "t", "seed": 1, "replicas": {"1x": 2}, "claim_wait_s": 0,
                             "liquids": [{"key": "pentane", "smiles": "CCCCC", "name": "Pentane", "sigma_ref": 15.5},
                                         {"key": "hexane", "smiles": "CCCCCC", "name": "Hexane"}],
                             "machines": {"m": {"writes_status": True}}})
    runs = []
    for k, folder in enumerate((r1, r2), 1):
        name = f"pentane_1x_r{k}__m"
        d = json.loads((folder / "surface_tension.json").read_text())
        s = d["sigma"]
        runs.append(C.RunObs(name=name, **C.parse_run_name(name), state="done", sigma=s["mean_mN_m"], se=s["sem_mN_m"], area=1.0,
                             density=d["bulk"]["density_g_cm3"], finished=1.79e9 + k, changed=1.79e9, folder=str(folder)))
    return spec, runs


def test_the_campaign_carries_the_flags_and_keeps_its_numbers(pentanes, tmp_path):
    spec, runs = _campaign(tmp_path, pentanes)
    plans = C.plan(spec, runs, [])
    before = json.dumps(C.summarize(spec, plans), sort_keys=True, default=str)
    flags = C.repeat_flags(spec, plans, tmp_path)
    assert set(flags) == {"pentane"} and [f["kind"] for f in flags["pentane"]] == ["density", "torsion"]
    assert C.repeat_cell(flags["pentane"]) == "density, torsion" and C.repeat_cell([]) == "ok" and C.repeat_cell(None) == ""
    assert not (tmp_path / "log").exists()                                                    # looking writes nothing
    written = C.write_status(tmp_path, spec, runs, [])
    assert {p.name for p in written} == {"status.md", "summary.csv", "runs.csv"}
    assert json.dumps(C.summarize(spec, plans), sort_keys=True, default=str) == before
    rows = list(csv.DictReader(io.StringIO((tmp_path / "summary.csv").read_text(encoding="utf-8"))))
    assert [r["repeat_flags"] for r in rows] == ["density; torsion", ""]
    pooled = C.pool((r.sigma, r.se) for r in runs)
    assert float(rows[0]["sigma_1x"]) == pytest.approx(pooled["mean"], rel=1e-5) and rows[0]["n_1x"] == "2"
    status = (tmp_path / "status.md").read_text(encoding="utf-8")
    line = next(x for x in status.splitlines() if x.startswith("| Pentane |"))
    assert line.endswith("| 2/2 | density, torsion |") and f"{pooled['mean']:.2f} ± {pooled['se']:.2f} (2)" in line
    assert "## Repeats that disagree" in status and "- Pentane: Torsion CT-CT-CT-CT (C1-C2-C3-C4) ends differently" in status
    assert len(list((tmp_path / "log").glob("repeats_*.json"))) == 1                          # this machine's own file


def test_a_campaign_without_folders_has_an_empty_column(tmp_path):
    spec = C.Spec.from_dict({"name": "t", "seed": 1, "replicas": {"1x": 2}, "claim_wait_s": 0,
                             "liquids": [{"key": "pfa", "smiles": "CCCCC", "name": "A"}], "machines": {"m": {}}})
    runs = [C.RunObs(name=f"pfa_1x_r{k}__m", **C.parse_run_name(f"pfa_1x_r{k}__m"), state="done", sigma=13.0 + 0.1 * k, se=0.3) for k in (1, 2)]
    text = "\n".join(C.status_lines(spec, runs, [], folder=tmp_path))
    assert "| 2/2 |  |" in text and "Repeats that disagree" not in text
    assert C.repeat_flags(spec, C.plan(spec, runs, []), tmp_path / "missing") == {}


def test_runs_pooled_that_are_not_repeats_are_said(pentanes, pentane, tmp_path):
    _root, (r1, _r2, _r3, _r4) = pentanes
    big = result(slab(pentane, tmp_path / "big", [shape(pentane)], seed=9, n_molecules=N + 16))
    (flag,) = R.pooled_flags({"pentane": [r1, big], "one": [r1], "gone": [tmp_path / "a", tmp_path / "b"]})["pentane"]
    assert flag["kind"] == "group" and "not repeats of one system" in flag["text"] and "64 molecules" in flag["text"]


# ------------------------------------------------------------------------------------------------ the window
def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=60.0):
    import time

    from PySide6.QtCore import QEvent

    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        app.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        time.sleep(0.02)
    return cond()


@needs_display
def test_the_window(pentanes, tmp_path):
    from PySide6.QtCore import Qt

    from quantabench.gui import repeats_dialog as D

    root, (r1, r2, r3, r4) = pentanes
    app = _app()
    d = D.RepeatsDialog()
    try:
        d.show()
        assert d.result is None and "Tick two or more runs" in d.verdict.text() and not d.copy_btn.isEnabled()
        d.set_runs([r1, r2, root.parent], selected=r1)                                         # a folder that is no run is left out
        assert d.list.count() == 2 and d.ticked() == [str(r1), str(r2)] and d.running
        assert d.liquid_box.count() == 2 and d.liquid_box.itemText(1) == "pentane (2 runs)"
        assert _wait(app, lambda: not d.running and d.result is not None)
        assert "repeats that disagree" in d.verdict.text() and "pentane" in d.verdict.text()
        t = d.table
        assert t.rowCount() == 3 and t.columnSpan(0, 0) == len(R.COLUMNS) and "The runs disagree: density, torsion." in t.item(0, 0).text()
        flags = len(R.COLUMNS) - 1
        assert [t.horizontalHeaderItem(k).text() for k in range(t.columnCount())] == list(R.COLUMNS)
        assert t.horizontalHeader().visualIndex(flags) == 1                                    # beside the run's name
        assert t.item(1, 0).text() == "pentane_r1" and t.item(1, flags).text() == "density, torsion"
        assert "Torsion CT-CT-CT-CT" in t.item(1, flags).toolTip() and t.item(2, 2).text() == "15.80 ± 0.20"
        notes = d.notes.toPlainText()
        assert "started in different conformers" in notes and "Pooled σ" in notes and "Flagged between two runs" in notes
        for key in ("sigma", "density"):                                                       # error bars and points of both runs
            items = d.plots[key].getPlotItem().items
            assert sum(type(i).__name__ == "ErrorBarItem" for i in items) >= 1
            assert sum(len(i.getData()[0]) for i in items if type(i).__name__ == "ScatterPlotItem") == 2
        assert d.plots["sigma"].getPlotItem().getAxis("bottom")._tickLevels[0] == [(0, "r1"), (1, "r2")]
        assert d.plots["density"].getPlotItem().getAxis("left").autoSIPrefixScale == 1.0       # 0.62 g/cm³ is not shown as 620
        d.grab().save(str(tmp_path / "repeats.png"))
        assert (tmp_path / "repeats.png").stat().st_size > 20_000
        d.save(tmp_path / "out.md")
        assert (tmp_path / "out.md").read_text(encoding="utf-8").startswith("# Repeats compared") and d.state.text() == "Saved out.md."
        d.save(tmp_path / "out.json")
        assert json.loads((tmp_path / "out.json").read_text(encoding="utf-8"))["runs"] == 2
        d.copy_report()
        assert "# Repeats compared" in app.clipboard().text()
        # more runs of the liquid: the list grows, the liquid's entry ticks them all, the agreeing pair alone is green
        assert d.add_folder(root) == 2 and d.list.count() == 4
        assert _wait(app, lambda: not d.running and d.result is not None and d.result["runs"] == 4)
        assert d.table.rowCount() == 5 and d.liquid_box.itemText(1) == "pentane (4 runs)"
        d.tick([str(r3), str(r4)])
        assert _wait(app, lambda: not d.running and d.result is not None and d.result["runs"] == 2)
        assert "The repeats agree" in d.verdict.text() and d.table.item(1, flags).text() == "ok"
        d.list.item(0).setCheckState(Qt.CheckState.Checked)                                    # a tick by hand reads again, after a moment
        assert _wait(app, lambda: not d.running and d.result is not None and d.result["runs"] == 3)
        d.liquid_box.setCurrentIndex(1)
        d._pick_liquid()
        assert _wait(app, lambda: not d.running and d.result["runs"] == 4) and len(d.ticked()) == 4
        d.tick(())
        assert d.result is None and d.table.rowCount() == 0
    finally:
        d.close()
        assert _wait(app, lambda: not d.running, 20)


def test_short_names_for_the_plots():
    from quantabench.gui.repeats_dialog import short_names

    assert short_names(["pfdbe_1x_r1__tower", "pfdbe_1x_r2__tower"]) == ["r1", "r2"]
    assert short_names(["pfdbe_1x_r1__tower", "pfdbe_1x_r2__mac"]) == ["r1__tower", "r2__mac"]
    assert short_names(["a", "a"]) == ["a", "a"] and short_names(["one"]) == ["one"] and short_names(["x_1", "x_10"]) == ["1", "10"]


@needs_display
def test_the_runs_step_and_the_tools_menu_open_it(pentanes, tmp_path):
    from test_gui_simulate_panel import _close, _window

    from quantabench.gui import keymap as km

    root, (r1, r2, _r3, _r4) = pentanes
    app = _app()
    w = _window(tmp_path)
    try:
        p = w.simulate_panel
        assert p.repeats_btn.isEnabled()                                                       # always: the window can add folders itself
        p.runs = [{"folder": str(f), "state": "done"} for f in (r1, r2)]
        p._fill_runs(select=str(r2))
        assert p.repeats_btn.isEnabled() and "md compare" in p.repeats_btn.toolTip()
        d = p.compare_repeats()
        assert d.isVisible() and sorted(d.ticked()) == [str(r1), str(r2)]
        assert _wait(app, lambda: not d.running and d.result is not None) and d.result["flags"] == 2
        (action,) = w.keymap.actions("tools.compare_repeats")
        assert action.text() == "Compare MD repeats..." and km.BY_NAME["tools.compare_repeats"].default == ()
        tools = next(a.menu() for a in w.menuBar().actions() if a.text().replace("&", "") == "Tools")
        assert action in tools.actions()
        from quantabench.gui import help_search

        assert any(i.title.startswith("Compare MD repeats") for i in help_search.search(help_search.menu_items(w), "repeats"))
        d.close()
        action.trigger()                                                                       # the same window again
        assert w._repeats_dialog is d and d.isVisible()
        assert _wait(app, lambda: not d.running)
        d.close()
    finally:
        _close(app, w)
