"""The surrogate of a refit's runs (``md.ff_surrogate``, ``md ff-surrogate``) on made-up liquids whose answers are known."""

import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import ff_surrogate as S
from quantabench.md import forcefield as F
from quantabench.md import reweight as R

ARMS = [{}, {"epsilon:opls_956": 0.08}, {"epsilon:opls_956": 0.09, "charge:opls_956/opls_957": -0.044}, {"charge:opls_956/opls_957": -0.088}]


@pytest.fixture(scope="module")
def liquids():
    return {n: F.type_molecule(s, n, "oplsaa-pf") for n, s in (("fluoroethane", "CCF"), ("1-fluorobutane", "CCCCF"))}


def by_name(tm, changes):
    names = {p.name: p for p in R.parameters(tm)}
    return {names[k]: v for k, v in changes.items()}


def truth(tm, changes):
    """Density and heat of vaporization of the made-up liquid, curved in both parameters."""
    eps = by_name(tm, {"epsilon:opls_956": 0}).popitem()[0].value(tm)
    a, b = (changes.get("epsilon:opls_956", eps) - eps) / (0.1 * eps), changes.get("charge:opls_956/opls_957", 0.0) / 0.03
    size = 1.0 if tm.name == "fluoroethane" else 0.6
    return {"density": 0.80 * (1 + size * (0.008 * a - 0.012 * b - 0.0004 * a * a + 0.002 * b * b + 0.0003 * a * b)),
            "dHvap": 21.0 / size * (1 + size * (0.006 * a - 0.040 * b - 0.0005 * a * a + 0.005 * b * b))}


def made_up(tm, changes, rng, slopes=True, measured=None, noise=1.0):
    err = {"density": 0.0008, "dHvap": 0.06}
    new = R.changed(tm, by_name(tm, changes)) if changes else tm
    vals = {k: v + noise * err[k] * rng.normal() for k, v in truth(tm, changes).items()}

    def slope(params):
        out = {}
        for p in params:
            at = changes.get(p.name, p.value(tm))
            h = 1e-3 * (abs(at) if p.kind != "charge" else 0.03)
            up, dn = truth(tm, {**changes, p.name: at + h}), truth(tm, {**changes, p.name: at - h})
            g = {k: (up[k] - dn[k]) / (2 * h) for k in up}
            e = {k: 0.1 * abs(g[k]) + 1e-6 for k in g}
            out[p] = ({k: g[k] + noise * e[k] * rng.normal() for k in g}, e)
        return out

    name = f"{tm.name}-" + ("ff" if not changes else "_".join(f"{v:g}" for v in changes.values()))
    return S.Run(name, new, 298.15, vals, err, measured or {}, slope if slopes else None, "ewald, 12 Å")


GOAL = {"epsilon:opls_956": 0.074, "charge:opls_956/opls_957": -0.05}


@pytest.fixture(scope="module")
def runs(liquids):
    rng = np.random.default_rng(1)
    return [made_up(tm, ch, rng, measured=truth(tm, GOAL)) for tm in liquids.values() for ch in ARMS]


def test_the_kernels_slopes_are_the_slopes_of_its_values():
    rng = np.random.default_rng(0)
    a, b, h = rng.normal(size=(3, 2)), rng.normal(size=(4, 2)), 1e-5
    full = S._kernel(a, b, 1.7, 2.3, True, True)
    value = S._kernel(a, b, 1.7, 2.3, False, False)
    assert np.allclose(full[:3, :4], value) and np.allclose(S._kernel(a, b, 1.7, 2.3, False, True), full[:3])
    for j in range(2):
        e = np.eye(2)[j] * h
        num = (S._kernel(a, b + e, 1.7, 2.3, False, False) - S._kernel(a, b - e, 1.7, 2.3, False, False)) / (2 * h)
        assert np.allclose(full[:3, 4 + j::2], num, atol=1e-6)
        num = (S._kernel(a + e, b, 1.7, 2.3, False, True) - S._kernel(a - e, b, 1.7, 2.3, False, True)) / (2 * h)
        assert np.allclose(full[3 + j::2], num, atol=1e-5)
    k = S._kernel(a, a, 1.7, 2.3, True, True)
    assert np.allclose(k, k.T) and np.linalg.eigvalsh(k).min() > -1e-9


def test_differences_find_what_a_run_changed(liquids):
    tm = liquids["1-fluorobutane"]
    want = by_name(tm, {"epsilon:opls_956": 0.08, "sigma:opls_956": 2.99, "charge:opls_956/opls_957": -0.044, "V3:F-CT-CT-HC": 0.7})
    got = S.differences(tm, R.changed(tm, want))
    assert {p.name for p in got} == {p.name for p in want} and all(got[p] == pytest.approx(v) for p, v in want.items())
    assert S.differences(tm, tm) == {}
    two = by_name(tm, {"charge:opls_956/opls_957": -0.03, "charge:opls_957/opls_958": -0.02})
    assert {p.name: v for p, v in S.differences(tm, R.changed(tm, two)).items()} == pytest.approx({p.name: v for p, v in two.items()})


def test_the_surrogate_finds_the_parameters_behind_the_measured_values(runs):
    s = S.build(runs)
    assert [p.name for p in s.space.parameters] == ["epsilon:opls_956", "charge:opls_956/opls_957"]
    for q in s.liquids:                                                       # between the runs, it knows the function
        for ch in ({"epsilon:opls_956": 0.075, "charge:opls_956/opls_957": -0.03}, GOAL):
            x = s.space.x(by_name(q.base, ch))
            for k, (y, e) in q.at(x).items():
                want = truth(q.base, ch)[k]
                assert abs(y - want) < 0.0015 * want + 3 * e and e < 0.01 * want
    rows = S.left_out(s)
    good, text = S.verdict(s, rows)
    assert good and len(rows) == 16 and np.sqrt(np.mean([r["z"] ** 2 for r in rows])) < 2.5, text
    b = S.best(s)
    got = {p.name: (v, e * w) for (p, v), e, w in zip(s.space.values(b.x).items(), b.error, s.space.width)}
    for k, v in GOAL.items():
        assert abs(got[k][0] - v) < 3 * got[k][1] + 0.01 * abs(v), (k, got[k])
    assert b.misfit[1] < 2.0 < b.misfit[0] and not b.edge
    sets = S.proposals(s, b, 3)
    done = [s.space.x(S.differences(r_base, r.tm)) for r in runs for r_base in [next(q.base for q in s.liquids if r in q.runs)]]
    for i in range(1, 3):
        assert min(np.linalg.norm(sets[i] - y) for y in [*done, *sets[:i]]) > 0.3


def test_slopes_make_up_for_missing_runs(liquids):
    """Two runs with slopes know the way to the third corner; two runs without do not, and say so."""
    rng = np.random.default_rng(5)
    tm, ask = liquids["fluoroethane"], {"charge:opls_956/opls_957": -0.044}
    errors = []
    for slopes in (True, False):
        pair = [made_up(tm, ch, rng, slopes, truth(tm, GOAL)) for ch in ({}, ARMS[2])]
        s = S.build(pair, ["epsilon:opls_956", "charge:opls_956/opls_957"])
        y, e = s.liquids[0].at(s.space.x(by_name(tm, ask)))["density"]
        assert abs(y - truth(tm, ask)["density"]) < 3 * e
        errors.append(e)
    assert errors[0] < 0.2 * errors[1]


def test_a_surrogate_that_misses_is_not_used(liquids):
    rng = np.random.default_rng(2)
    tm = liquids["fluoroethane"]
    wild = [made_up(tm, ch, rng, False, truth(tm, GOAL)) for ch in [*ARMS, {"epsilon:opls_956": 0.07}, {"epsilon:opls_956": 0.075}]]
    for r, jump in zip(wild, (0.0, 0.05, -0.06, 0.04, -0.05, 0.07)):
        r.values["density"] += jump
    s = S.build(wild)
    rows = S.left_out(s)
    good, _text = S.verdict(s, rows)
    assert not good and "**Not to be used yet.**" in S.report(s, rows, S.best(s))


def test_what_every_run_overrode_is_kept_and_what_cannot_be_shared_is_refused(liquids):
    rng = np.random.default_rng(3)
    tm = liquids["fluoroethane"]
    kept = [made_up(tm, {**ch, "V3:F-CT-CT-HC": 0.7}, rng, measured={"density": 0.8}) for ch in ARMS[:3]]
    s = S.build(kept)
    assert {p.name for p in s.fixed} == {"V3:F-CT-CT-HC"} and "V3:F-CT-CT-HC" not in {p.name for p in s.space.parameters}
    o = S.overrides(s.liquids[0], s, np.zeros(2), "test")
    assert o["dihedrals"]["F-CT-CT-HC"][2] == pytest.approx(0.7)
    assert o["charges"]["atoms"] == pytest.approx(list(tm.charges))
    with pytest.raises(R.ReweightError, match="also differ in"):
        S.build(kept, ["epsilon:opls_956"])
    with pytest.raises(R.ReweightError, match="all have the same force field"):
        S.build([made_up(tm, {}, rng)])
    one = S.build([made_up(tm, {}, rng)], ["epsilon:opls_956"])
    assert "nothing to fit to" in one.notes[-1] and not S.verdict(one, S.left_out(one))[0]
    with pytest.raises(R.ReweightError, match="nothing to fit"):
        S.best(one)


def test_cli(runs, monkeypatch, tmp_path, capsys):
    table = {r.name: r for r in runs}
    monkeypatch.setattr(S, "read", lambda folder, **_kw: table[folder.name])
    out = tmp_path / "next"
    assert cli.main(["md", "ff-surrogate", *table, "--next", "2", "-o", str(out), "--at", "epsilon:opls_956=0.09",
                     "charge:opls_956/opls_957=-0.044"]) == 0
    text = capsys.readouterr().out
    assert "## The best set" in text and "## The runs to do next" in text and "At `epsilon:opls_956` = 0.09" in text
    names = {p.name for p in out.iterdir()}
    assert names == {"ff_surrogate.md", "ff_surrogate.json", "set1-fluoroethane.overrides.json", "set1-1-fluorobutane.overrides.json",
                     "set2-fluoroethane.overrides.json", "set2-1-fluorobutane.overrides.json"}
    d = json.loads((out / "ff_surrogate.json").read_text(encoding="utf-8"))
    tm = F.type_molecule("CCCCF", "1-fluorobutane", "oplsaa-pf", overrides=json.loads(
        (out / "set1-1-fluorobutane.overrides.json").read_text(encoding="utf-8")))
    assert tm.lj_types["opls_956"].epsilon == pytest.approx(d["best"]["values"]["epsilon:opls_956"], rel=1e-6)
    assert math.isclose(tm.net_charge, 0.0, abs_tol=1e-9)
    assert cli.main(["md", "ff-surrogate", *table, "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["usable"] is True
    assert cli.main(["md", "ff-surrogate", next(iter(table))]) == 2
