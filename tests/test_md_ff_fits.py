"""Fits to liquids read back (``md.ff_fits``, ``ff fits``), on folders that ``md ff-step`` and ``md ff-surrogate`` wrote from made-up runs."""

import argparse
import csv
import io
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest
from test_md_ff_surrogate import ARMS, GOAL, made_up, truth
from test_md_reweight import _ensemble

from quantabench import cli, cli_ff_fit
from quantabench.md import ff_fits as FIT
from quantabench.md import ff_surrogate as S
from quantabench.md import forcefield as F
from quantabench.md import reweight as R

EPS, CHARGE = "epsilon:opls_956", "charge:opls_956/opls_957"


def ff(*argv) -> int:
    """``quantabench-cli ff ...`` with these two commands only."""
    p = argparse.ArgumentParser(prog="quantabench-cli ff")
    cli_ff_fit.register(p.add_subparsers(dest="ff_command", required=True))
    args = p.parse_args([str(a) for a in argv])
    return args.func(args)


@pytest.fixture(scope="module")
def folders(tmp_path_factory):
    """Two steps, a surrogate that can be used, one that cannot, and one of a liquid nobody measured."""
    top = tmp_path_factory.mktemp("fits")
    liquids = {n: F.type_molecule(s, n, "oplsaa-pf") for n, s in (("fluoroethane", "CCF"), ("1-fluorobutane", "CCCCF"))}
    etf = liquids["fluoroethane"]
    first = _ensemble(etf, "298K", frames=2000)
    first.measured = {k: v * f for (k, v), f in zip(first.values.items(), (1.004, 0.99))}
    second = _ensemble(R.changed(etf, {p: 0.0625 for p in R.parameters(etf) if p.name == EPS}), "298K-b", frames=2000)
    second.measured = dict(first.measured)
    rng = np.random.default_rng(1)
    runs = [made_up(tm, ch, rng, False, truth(tm, GOAL)) for tm in liquids.values() for ch in ARMS]
    wild = [made_up(etf, ch, rng, False, truth(etf, GOAL)) for ch in [*ARMS, {EPS: 0.07}, {EPS: 0.075}]]
    for r, jump in zip(wild, (0.0, 0.05, -0.06, 0.04, -0.05, 0.07)):
        r.values["density"] += jump
    alone = [made_up(etf, ch, rng, False) for ch in ARMS]
    with pytest.MonkeyPatch.context() as m:
        for name, load, commands in (("load", {"a": first, "b": second}, [("step1", "ff-step", "a", ["--params", EPS, CHARGE]), ("step2", "ff-step", "b", ["--params", EPS])]),
                                     ("read", {"good": runs, "wild": wild, "alone": alone},
                                      [(k, "ff-surrogate", k, ["--next", "2"] if k == "good" else []) for k in ("good", "wild", "alone")])):
            for out, command, key, options in commands:
                many = load[key] if isinstance(load[key], list) else [load[key]]
                table = {r.name: r for r in many}
                m.setattr(R if name == "load" else S, name, lambda folder, _t=table, **_kw: _t[folder.name])
                assert cli.main(["md", command, *table, *options, "-o", str(top / out)]) == 0
    return top


def test_a_step_is_read_as_it_was_written(folders):
    f = FIT.read_fit(folders / "step1")
    d = json.loads((folders / "step1" / "ff_step.json").read_text(encoding="utf-8"))
    assert f.kind == "step" and f.usable is None and f.name == "step1" and f.title == "step1 (step from 1 run)"
    eps, q = f.parameters
    assert (eps.name, eps.unit, q.name, q.unit) == (EPS, "kcal/mol", CHARGE, "e")
    assert eps.start == d["parameters"][0]["old"] and eps.value == d["parameters"][0]["new"] and eps.prior == pytest.approx(0.1 * eps.start)
    assert eps.by_data == d["parameters"][0]["decided_by_data"] and 0 <= eps.by_data <= 1 and eps.error is None
    assert q.start == 0.0 and "charge moved" in q.note
    dens, hov = f.results
    assert (dens.liquid, dens.quantity, dens.unit, hov.quantity, hov.unit) == ("298K", "density", "g/cm³", "heat of vaporization", "kJ/mol")
    row = d["rows"][0]
    assert (dens.measured, dens.before, dens.after, dens.error) == (row["measured"], row["now"], row["predicted"], row["error"])
    assert "its frames with new weights give" in dens.note
    assert f"Misfit {d['chi2_now']:.2f} before and {d['chi2_expected']:.2f} expected after, for 2 measured values and 2 parameters." in f.verdict
    assert [Path(p).name for p in f.overrides] == ["298K.overrides.json"] and json.loads(Path(f.overrides[0]).read_text(encoding="utf-8"))["lj"]


def test_a_surrogate_is_read_as_it_was_written(folders):
    f = FIT.read_fit(folders / "good" / "ff_surrogate.json")
    assert f == FIT.read_fit(str(folders / "good"))                               # the folder or its file
    d = json.loads((folders / "good" / "ff_surrogate.json").read_text(encoding="utf-8"))
    assert f.kind == "surrogate" and f.usable is True and d["verdict"] in f.verdict and f.title == "good (8 runs of 2 liquids)"
    by = {p.name: p for p in f.parameters}
    assert by[EPS].value == d["best"]["values"][EPS] and by[EPS].error == d["best"]["errors"][EPS] and by[EPS].by_data is None
    assert by[EPS].start == pytest.approx(0.061) and by[CHARGE].start == 0.0
    r = next(r for r in f.results if r.liquid == "1-fluorobutane" and r.quantity == "density")
    want = d["best"]["expected"]["1-fluorobutane"]["density"]
    assert (r.after, r.error, r.measured) == (want["value"], want["error"], d["liquids"][1]["measured"]["density"])
    tm = F.type_molecule("CCCCF", "1-fluorobutane", "oplsaa-pf")
    assert r.before == pytest.approx(truth(tm, {})["density"], abs=0.003)           # from the report beside it: the JSON file does not have it
    assert [Path(p).name for p in f.overrides] == [f"set{i}-{q}.overrides.json" for i in (1, 2) for q in ("1-fluorobutane", "fluoroethane")]


def test_a_fit_without_its_report_or_a_best_set_still_opens(folders, tmp_path):
    shutil.copy(folders / "good" / "ff_surrogate.json", tmp_path / "ff_surrogate.json")
    for i in (11, 2, 1):
        (tmp_path / f"set{i}-x.overrides.json").write_text("{}", encoding="utf-8")
    f = FIT.read_fit(tmp_path)
    assert all(r.before is None and r.after is not None for r in f.results)
    assert [Path(p).name for p in f.overrides] == [f"set{i}-x.overrides.json" for i in (1, 2, 11)]
    wild = FIT.read_fit(folders / "wild")
    assert wild.usable is False and wild.verdict.startswith("Not to be used yet.") and "too far to search in" in wild.verdict
    alone = FIT.read_fit(folders / "alone")
    assert all(p.value is None and p.error is None for p in alone.parameters) and "nothing to fit to" in alone.verdict and alone.results == []
    assert "Fitted" not in FIT.fit_text(alone)                                    # a column with nothing in it is left out
    shutil.copy(folders / "good" / "ff_surrogate.json", tmp_path / "kept.json")    # --json saved under a name of one's own
    assert FIT.read_fit(tmp_path / "kept.json").title.startswith("kept (")


def test_two_fits_in_one_folder(folders, tmp_path):
    for name in ("step1", "good"):
        for p in (folders / name).iterdir():
            shutil.copy(p, tmp_path / p.name)
    os.utime(tmp_path / "ff_step.json", ns=(1, 1))
    f = FIT.read_fit(tmp_path)
    assert f.kind == "surrogate" and all(Path(p).name.startswith("set") for p in f.overrides)        # the newer one
    s = FIT.read_fit(tmp_path / "ff_step.json")
    assert s.kind == "step" and [Path(p).name for p in s.overrides] == ["298K.overrides.json"]


def test_what_is_not_a_fit_says_so(folders, tmp_path):
    assert FIT.is_fit(folders / "step1") and FIT.is_fit(folders / "good" / "ff_surrogate.json")
    empty = tmp_path / "empty"
    empty.mkdir()
    (tmp_path / "text.json").write_text("not json", encoding="utf-8")
    (tmp_path / "other.json").write_text('{"parameters": 3}', encoding="utf-8")
    (tmp_path / "half.json").write_text('{"parameters": [{"old": 1.0}], "rows": []}', encoding="utf-8")
    (tmp_path / "odd.json").write_text('{"parameters": ["epsilon"], "rows": []}', encoding="utf-8")
    (tmp_path / "pic.json").write_bytes(b"\x89PNG\xff\xfe")
    (tmp_path / "notes.txt").write_text("{}", encoding="utf-8")
    for name in ("empty", "missing", "text.json", "other.json", "pic.json", "notes.txt"):
        assert not FIT.is_fit(tmp_path / name), name
    for path, why in ((empty, "has no ff_step.json or ff_surrogate.json"), (tmp_path / "missing", "does not exist"), (tmp_path / "text.json", "not a JSON file"),
                      (tmp_path / "pic.json", "not a JSON file"), (tmp_path / "other.json", "not a result of md ff-step or md ff-surrogate"),
                      (tmp_path / "half.json", "is not whole: an entry has no 'name'"), (tmp_path / "odd.json", "not laid out as"),
                      (folders, "These folders in it have one: alone, good, step1, step2, wild")):
        with pytest.raises(ValueError, match="(?s)" + why.replace(".", r"\.")):
            FIT.read_fit(path)


def test_side_by_side(folders):
    fits = [FIT.read_fit(folders / n) for n in ("step1", "step2", "good")]
    t = FIT.side_by_side(fits)
    assert t.headings == ["step1", "step2", "good"] and [r[:2] for r in t.rows] == [(EPS, "kcal/mol"), (CHARGE, "e")]
    _name, _unit, start, values = t.rows[0]
    assert start is None and values == [f.parameters[0].value for f in fits]                  # step2 began at 0.0625
    assert t.starts[0] == pytest.approx([0.061, 0.0625, 0.061]) and t.errors[0][:2] == [None, None] and t.errors[0][2] > 0
    assert t.rows[1][2] == 0.0 and t.rows[1][3][1] is None                                      # step2 did not fit the charge
    text = FIT.table_text(t)
    assert "differs" in text and f"{EPS}: 0.061 in step1, 0.0625 in step2, 0.061 in good" in text and " ± " in text
    rows = list(csv.reader(io.StringIO(FIT.table_csv(t))))
    assert rows[0] == ["Parameter", "Unit", "Before", "step1: before", "step1", "step2: before", "step2", "good: before", "good", "good: ±"]
    assert rows[1][2] == "" and float(rows[1][4]) == values[0] and float(rows[1][5]) == 0.0625 and rows[2][6] == ""
    assert {len(r) for r in rows} == {10}
    one = list(csv.reader(io.StringIO(FIT.table_csv(FIT.side_by_side(fits[:1])))))
    assert one[0] == ["Parameter", "Unit", "Before", "step1"] and float(one[1][2]) == pytest.approx(0.061)
    bare = FIT.FitTable(["a"], [(EPS, "kcal/mol", 0.06, [0.07])])                                # as the contract has it, without the rest
    assert FIT.table_csv(bare) == f"Parameter,Unit,Before,a\n{EPS},kcal/mol,0.06,0.07\n" and "0.07" in FIT.table_text(bare)
    both = FIT.results_side_by_side(fits)
    assert both.names == ("Quantity", "Measured") and ("fluoroethane, density", "g/cm³") in {r[:2] for r in both.rows}


def test_fits_of_the_same_name_stay_apart(folders, tmp_path):
    for a in ("x", "y"):
        shutil.copytree(folders / "step1", tmp_path / a / "fit")
    fits = [FIT.read_fit(tmp_path / a / "fit") for a in ("x", "y", "x")]
    assert FIT.side_by_side(fits[:2]).headings == ["x: fit", "y: fit"] and FIT.side_by_side(fits).headings == ["x: fit (1)", "y: fit", "x: fit (2)"]


def test_the_text_of_one_fit(folders):
    text = FIT.fit_text(FIT.read_fit(folders / "good"))
    head = next(line for line in text.splitlines() if line.startswith("Parameter"))
    assert head.split() == ["Parameter", "Unit", "Before", "Fitted", "±", "Change", "Allowed"]             # no share of the data in this file
    assert "Expected after" in text and "set 1 is the best set" in text and "set1-fluoroethane.overrides.json" in text
    step = FIT.fit_text(FIT.read_fit(folders / "step1"))
    assert "From the data" in step and " % " in step and "Run " in step and "only straight" not in step


def test_the_command(folders, tmp_path, capsys):
    assert ff("fits", folders / "good") == 0
    assert capsys.readouterr().out == FIT.fit_text(FIT.read_fit(folders / "good"))
    out = tmp_path / "new" / "fits.csv"
    assert ff("fits", folders / "step1", folders / "good", "-o", out) == 0
    got = capsys.readouterr()
    assert "step1: One step from 1 run." in got.out and "Quantity" in got.out and "Measured" in got.out and "Wrote" in got.err
    assert out.read_bytes().startswith(b"\xef\xbb\xbf") and next(csv.reader(out.open(encoding="utf-8-sig")))[:4] == ["Parameter", "Unit", "Before", "step1"]
    assert ff("fits", folders / "step1", folders / "wild", "--json") == 0
    d = json.loads(capsys.readouterr().out)
    assert [f["name"] for f in d["fits"]] == ["step1", "wild"] and d["fits"][1]["usable"] is False and d["fits"][0]["parameters"][0]["unit"] == "kcal/mol"
    assert ff("fits", folders / "step1", folders / "nothing", tmp_path) == 2
    err = capsys.readouterr().err
    assert err.count("Refused: ") == 2 and "nothing does not exist" in err
    assert ff("fits", folders / "step1", "-o", tmp_path / "fits.xlsx") == 2 and "has to end in .csv" in capsys.readouterr().err
