"""chem.pose_check (BIND-1i): a pair is tried in the poses of a related one, and a better pose found there is a warning and nothing else. The molecules are
plain alcohols with water and the engines are simple functions, so that a test can say which search fails. The last test runs the xtb program."""

import csv
import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.chem import binding as X
from quantabench.chem import bond_strength as B
from quantabench.chem import pose_check as C

PROPANOL, BUTANOL, PENTANOL = "CCCO", "CCCCO", "CCCCCO"
NAMED = {"propanol": f"propanol={PROPANOL}", "butanol": f"butanol={BUTANOL}", "pentanol": f"pentanol={PENTANOL}"}
ATOMS = {PROPANOL: 12, BUTANOL: 15, PENTANOL: 18}
WATER = 3
BEST, WIDTH = 2.8, 1.0                                                              # Å between the two O in the good pose, and how fast that fades


def acid(n: int) -> str:
    return "[O-]C(=O)" + "C(F)(F)" * (n - 2) + "C(F)(F)F"


def oxygens(numbers, p):
    """How far the guest's O is from the water's."""
    where = [i for i, z in enumerate(numbers) if z == 8]
    return float(np.linalg.norm(p[where[0]] - p[where[-1]]))


def good_pose(p):
    """Water, and an alcohol with its O at ``BEST`` Å and its chain pointing away."""
    from scipy.spatial.transform import Rotation

    host, guest = p[:WATER], p[WATER:]
    o = next(i for i in range(len(guest)) if i == (len(guest) - 6) // 3 + 1)         # C(n)H(2n+2)O: the O follows the n carbons
    away = guest[:o].mean(0) - guest[o]
    turn = Rotation.align_vectors([[1.0, 0.0, 0.0]], [away / np.linalg.norm(away)])[0]
    side = np.array([1.0, 0.0, 0.0])
    if (host[1:].mean(0) - host[0]) @ side > 0:
        side = -side
        turn = Rotation.from_euler("z", 180, degrees=True) * turn
    return np.vstack([host, turn.apply(guest - guest[o]) + host[0] + BEST * side])


@pytest.fixture
def engines(monkeypatch):
    """The two hold on to each other the more the closer their O are. The force field finds the good pose for the alcohols in ``finds`` and
    pushes every other one 3 Å away. GFN2-xTB takes a pair near the good pose into it, always in the same shape, and leaves the others.
    ``curled`` (eV) makes that shape better for the alcohol alone, ``motion`` (kcal/mol) adds to the thermal part of a pair by its O···O distance,
    ``fails`` picks the pairs whose frequencies fail."""
    shapes = {ATOMS[x]: molecule(x).positions for x in (PROPANOL, BUTANOL, PENTANOL)}
    state = {"finds": {PROPANOL, BUTANOL, PENTANOL}, "depth": 0.3, "refined": 0, "relaxed": [], "breaks": None, "curled": 0.0,
             "motion": lambda far: 0.0, "fails": lambda atoms, far: False}

    def apart(p):
        return np.linalg.norm(p[:, None] - p[None], axis=-1)

    def energy(numbers, p):
        p = np.asarray(p, float)
        if list(numbers).count(8) < 2:
            curled = len(p) in shapes and np.abs(apart(p) - apart(shapes[len(p)])).max() < 0.05
            return -0.01 * len(numbers) - state["curled"] * curled
        return -0.01 * len(numbers) - state["depth"] * math.exp(-abs(oxygens(numbers, p) - BEST) / WIDTH)

    def relax(numbers, starts, charge, method, fmax, s, stop):
        starts = [np.asarray(p, float).copy() for p in starts]
        if list(numbers).count(8) == 2 and numbers[0] == 6:                          # the alcohol is the host: the same with the water first
            n = len(numbers) - WATER
            swapped = relax([*numbers[n:], *numbers[:n]], [np.vstack([p[n:], p[:n]]) for p in starts], charge, method, fmax, s, stop)
            return [(e, np.vstack([p[WATER:], p[:WATER]])) for e, p in swapped]
        state["relaxed"].append((len(starts), list(numbers).count(8) == 2))
        if state["breaks"] and state["breaks"](method, numbers, starts):
            raise RuntimeError("xtb fell over\nand said more")
        if method == "gfnff":
            if len(numbers) - WATER in {ATOMS[x] for x in state["finds"]}:
                starts[0] = good_pose(starts[0])
            else:
                for p in starts:
                    away = p[WATER:].mean(0) - p[:WATER].mean(0)
                    p[WATER:] += 3.0 * away / np.linalg.norm(away)
        elif len(numbers) - WATER in shapes and list(numbers).count(8) == 2:
            starts = [good_pose(np.vstack([p[:WATER], shapes[len(p) - WATER]])) if oxygens(numbers, p) < 3.5 else p for p in starts]
        return sorted(((energy(numbers, p), p) for p in starts), key=lambda x: x[0])

    def thermal(m, p, s, stop):
        if list(m.numbers).count(8) < 2:
            return p, 2.0 + 0.1 * len(m.numbers), []
        state["refined"] += 1
        far = oxygens(m.numbers, p)
        if state["fails"](len(m.numbers) - WATER, far):
            raise RuntimeError("the Hessian failed")
        return p, 2.0 + 0.1 * len(m.numbers) + state["motion"](far), []

    monkeypatch.setattr(X, "_relax_all", relax)
    monkeypatch.setattr(X, "_thermal", thermal)
    monkeypatch.setattr(X, "_energy", lambda numbers, p, charge, s, stop, ghosts=(): energy(numbers, p))
    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    return state


def setup(**options):
    return X.Setup(**{"level": "gfn2", "solvent": "gas", "poses": 6, "keep": 4, "refine": 2, **options})


def run(guests, s=None, **how):
    return {b.guest: b for b in X.screen(["O"], [NAMED[g] for g in guests], s or setup(), **how)}


def numbers_of(b):
    return [(p.energy_kcal, p.thermal_kcal, p.solvation_kcal, p.strain_kcal, p.positions.tolist()) for p in b.poses], b.free_kcal, b.alone[1].free_kcal


# ------------------------------------------------------------------------------------------------- the warning
def test_a_failed_search_gets_a_warning_and_keeps_its_numbers(engines):
    engines["finds"] = {BUTANOL}
    told = []
    got = run(["butanol", "pentanol"], on_revised=lambda b: told.append((b.guest, b.warning)))
    plain = run(["butanol", "pentanol"], setup(pose_check=False))
    failed, fine = got["pentanol"], got["butanol"]
    assert (failed.missed.lender, failed.missed.borrower) == ("butanol", "pentanol") and failed.tried_in == ["butanol"]
    assert oxygens(failed.numbers, failed.missed.pose.positions) == pytest.approx(BEST, abs=0.1)      # in the butanol's place
    assert oxygens(failed.numbers, failed.best.positions) > 4.0
    assert failed.missed.lower_kcal == pytest.approx(failed.best.free_kcal - failed.missed.pose.free_kcal) and failed.missed.lower_kcal > 3.0
    assert fine.missed is None and fine.warning == "" and fine.tried_in == ["pentanol"]
    for name, b in got.items():                                                      # a warning, and nothing else
        assert numbers_of(b) == numbers_of(plain[name]) and b.revised == 0 and b.notes == plain[name].notes
        assert plain[name].tried_in == [] and plain[name].missed is None
    assert told == [("pentanol", failed.warning)]                                    # the window and the CSV hear of it
    assert "missed a better pose. With pentanol laid into the pose of butanol" in failed.warning and failed.missed.alone == []
    assert f"{failed.missed.lower_kcal:.1f} kcal/mol lower" in failed.warning and "ΔG was not changed" in failed.warning


def test_a_better_shape_of_the_molecule_alone_changes_nothing_either(engines):
    """The pose that is laid in can hold a shape that is better for the molecule alone than any it had. The other rows would change with it."""
    engines["finds"], engines["curled"] = {BUTANOL}, 0.05
    got = run(["butanol", "pentanol"])
    plain = run(["butanol", "pentanol"], setup(pose_check=False))
    b = got["pentanol"]
    gain = 0.05 * X.KCAL_PER_EV
    assert b.missed.pose.strain_kcal[1] == pytest.approx(-gain)                       # such a shape was there
    assert b.missed.alone == [("pentanol", pytest.approx(gain))]                      # and the warning tells of it
    assert "The shape of pentanol there is also 1.2 kcal/mol better for the molecule alone, so its other pairs can be too strong by as much." in b.warning
    assert "probably too weak" in b.warning
    d = b.to_dict()["missed_pose"]
    assert d["alone_lower_kcal"] == [{"molecule": "pentanol", "kcal": pytest.approx(gain)}]
    assert d["dG_kcal"] == pytest.approx(b.missed.pose.free_kcal + gain)              # ΔG gains only the rest
    assert f"a pose that the search missed, dG(bind) {d['dG_kcal']:.2f} kcal/mol" in d["xyz"].splitlines()[1]
    for name, x in got.items():
        assert numbers_of(x) == numbers_of(plain[name]) and x.notes == plain[name].notes and x.revised == plain[name].revised
        assert x.alone[1].positions == pytest.approx(plain[name].alone[1].positions) and x.alone[1].found == plain[name].alone[1].found


def test_a_better_shape_that_explains_it_all_is_a_note(engines):
    engines["finds"], engines["curled"], engines["depth"] = {BUTANOL}, 0.05, 0.05
    got = run(["butanol", "pentanol"])
    b = got["pentanol"]
    assert b.missed is None and b.warning == "" and b.tried_in == ["butanol"]
    assert b.notes == ["with pentanol laid into the pose of butanol, the pair is 1.1 kcal/mol lower, but ΔG would hardly change. The shape of pentanol there "
                       "is also 1.2 kcal/mol better for the molecule alone, so its other pairs can be too strong by as much"]
    text = "\n".join(X.report(list(got.values())))
    assert "WARNING" not in text and "No pose there would change ΔG by more than 0.5 kcal/mol, which is no proof" in text


@pytest.mark.parametrize("itself, gains, change, told, says", [
    (False, (0.0, 0.0), -2.0, 0, "weak"),
    (False, (0.05, 0.9), -1.05, 1, "weak"),
    (False, (0.8, 0.9), -0.3, 2, ""),                                                # both together leave next to nothing
    (False, (0.0, 2.8), 0.8, 1, "strong"),
    (True, (1.6, 0.0), 1.2, 1, "strong"),                                            # a molecule with itself: the shape counts for both
    (True, (0.9, 0.8), -0.2, 1, "")])
def test_what_the_better_shapes_leave_of_it(monkeypatch, itself, gains, change, told, says):
    """A pose that is 2.0 kcal/mol lower, with shapes that are ``gains`` better for the host and the guest alone."""
    host = molecule(BUTANOL)
    alone = (host, host if itself else molecule(BUTANOL))                            # one compound under two names has two shapes alone
    places = np.vstack([host.positions, alone[1].positions + [9.0, 0.0, 0.0]])
    b = X.Binding("a", "b", BUTANOL, BUTANOL, (0, 0), "gfn2", "", "", host.numbers + alone[1].numbers,
                  [X.Pose(0.0, 0.0, 0.0, places, search_ev=0.0, pair_kcal=(0.0, 0.0, 0.0))], n_host=len(host.numbers), alone=alone)
    c = X.Binding("a", "c", BUTANOL, PROPANOL, (0, 0), "gfn2", "", "", [], [])
    left = list(gains)
    monkeypatch.setattr(C, "laid_in", lambda *x: [[places + 1.0]])
    monkeypatch.setattr(X, "_poses", lambda *x: ([(-0.1, places)], None))
    monkeypatch.setattr(X, "_refined", lambda *x: X.Pose(0.0, 0.0, 0.0, places, search_ev=-0.1, pair_kcal=(-2.0, 0.0, 0.0)))
    monkeypatch.setattr(C, "_alone_gains", lambda *x: left.pop(0))
    b.set_against_alone(b.best)
    C.check(b, [(c, "")], setup())
    if says:
        assert b.missed.change_kcal == pytest.approx(change) and len(b.missed.alone) == told and f"is probably too {says}" in b.warning and not b.notes
        assert ("counts twice" in b.warning) == itself
        assert b.missed.free_kcal - b.best.free_kcal == pytest.approx(change)
    else:
        assert b.missed is None and len(b.notes) == 1 and b.notes[0].count("better for the molecule alone") == told


def test_a_failed_shape_alone_leaves_no_verdict(engines):
    """What would be left for ΔG is not known then, and a warning could name the wrong direction."""
    engines["finds"], engines["curled"], engines["depth"] = {BUTANOL}, 0.05, 0.05
    checking = []
    engines["breaks"] = lambda method, numbers, starts: bool(checking) and len(numbers) == ATOMS[PENTANOL]
    got = run(["butanol", "pentanol"], progress=lambda i, n, text: checking.append(1) if "pentanol: check with" in text else None)
    b = got["pentanol"]
    assert b.missed is None and b.tried_in == [] and b.notes == [
        "with pentanol laid into the pose of butanol, the pair is 1.1 kcal/mol lower, but it could not be computed what that does to ΔG",
        "the check with the poses of related molecules failed: xtb fell over"]
    text = "\n".join(X.report(list(got.values())))
    assert "WARNING" not in text and "Pose check: 1 of 2 pairs" in text


def test_free_energies_are_compared(engines):
    assert C.MISSED_KCAL == 0.5
    engines["finds"] = {BUTANOL}
    engines["motion"] = lambda far: 12.0 if far < 3.5 else 0.0                       # deeper by 7 kcal/mol, and too stiff
    b = run(["butanol", "pentanol"], setup(refine=1))["pentanol"]
    assert b.tried_in == ["butanol"] and b.missed is None
    b = run(["butanol", "pentanol"])["pentanol"]                                     # of two poses the one with the lower free energy counts
    assert oxygens(b.numbers, b.missed.pose.positions) > 3.5
    engines["depth"], engines["motion"] = 0.01, lambda far: -3.0 if far < 3.5 else 0.0       # the search energy hardly tells the two apart
    b = run(["butanol", "pentanol"])["pentanol"]
    assert 3.0 < b.missed.lower_kcal < 3.3
    p = X.Pose(0.0, 0.0, 0.0, np.zeros((0, 3)), counterpoise_kcal=0.7, pair_kcal=(-10.0, 2.0, -1.0))
    assert p.total_kcal == pytest.approx(-8.3)                                       # with the counterpoise correction in it


def test_related_hosts(engines):
    """The same water on two hosts that are alike: here the host is laid in, and the guest stays where it was."""
    engines["finds"] = {BUTANOL}
    butanol, pentanol = X.screen([NAMED["butanol"], NAMED["pentanol"]], ["water=O"], setup())
    assert (pentanol.missed.lender, pentanol.missed.borrower) == ("butanol", "pentanol") and pentanol.tried_in == ["butanol"]
    assert butanol.missed is None and butanol.tried_in == ["pentanol"]
    assert oxygens(pentanol.numbers, pentanol.missed.pose.positions) == pytest.approx(BEST, abs=0.1)
    text = "\n".join(X.report([butanol, pentanol]))
    assert "WARNING, pentanol: the pose search missed a better pose. With pentanol laid into the pose of butanol" in text


def test_the_order_of_the_run_does_not_matter(engines):
    engines["finds"] = {BUTANOL}
    assert run(["pentanol", "butanol"])["pentanol"].missed is not None


def test_a_search_that_found_the_pose_gets_no_warning_and_no_more_frequencies(engines):
    run(["propanol", "butanol", "pentanol"], setup(refine=1, pose_check=False))
    before, engines["refined"] = engines["refined"], 0
    got = run(["propanol", "butanol", "pentanol"], setup(refine=1))
    assert not any(b.missed for b in got.values()) and [len(b.tried_in) for b in got.values()] == [2, 2, 2]
    assert before == engines["refined"] == 3                                        # the poses laid in came back to the pair's own


def test_a_little_lower_is_not_a_missed_pose(engines):
    engines["finds"] = {BUTANOL}
    engines["depth"] = 0.9 * C.MISSED_KCAL / X.KCAL_PER_EV
    b = run(["butanol", "pentanol"])["pentanol"]
    assert b.tried_in == ["butanol"] and b.missed is None


def test_a_pose_far_above_the_own_ones_is_not_refined(engines):
    engines["finds"] = {PENTANOL}                                                    # butanol lends poses that are 3 Å too far
    engines["depth"] = 1.0
    got = run(["butanol", "pentanol"], setup(refine=1))
    own, engines["refined"] = engines["refined"], 0
    run(["butanol", "pentanol"], setup(refine=1, pose_check=False))
    assert got["butanol"].missed and not got["pentanol"].missed
    assert own == engines["refined"] + 1                                             # only the butanol in the pentanol's pose


def test_a_laid_in_pose_that_reacts_is_no_better_pose(engines, monkeypatch):
    engines["finds"] = {BUTANOL}
    real = X.changed
    monkeypatch.setattr(X, "changed", lambda numbers, p, bonds: "a proton moved from O to O" if len(numbers) == WATER + ATOMS[PENTANOL]
                        and oxygens(numbers, p) < 3.5 else real(numbers, p, bonds))
    b = run(["butanol", "pentanol"], setup(refine=1))["pentanol"]
    assert b.missed is None and b.tried_in == []                                     # and it does not count as a check that was passed


def test_a_laid_in_pose_that_reacts_in_the_last_step(engines, monkeypatch):
    engines["finds"] = {BUTANOL}
    real, hit = X._refined, []

    def refined(host, guest, start, *rest):
        if len(guest.numbers) == ATOMS[PENTANOL] and oxygens(host.numbers + guest.numbers, start) < 3.5:
            hit.append(1)
            return None
        return real(host, guest, start, *rest)

    monkeypatch.setattr(X, "_refined", refined)
    got = run(["butanol", "pentanol"], setup(refine=1))
    assert hit and got["pentanol"].missed is None and got["pentanol"].tried_in == []
    assert "Pose check: 1 of 2 pairs were tried" in "\n".join(X.report(list(got.values())))


def test_a_refinement_that_fails_does_not_stop_the_others(engines):
    engines["finds"], engines["depth"] = {BUTANOL}, 0.2                              # two poses to refine: the good one and one farther off
    checking = []

    def told(i, n, text):
        checking[:] = [text] if "pentanol: check with" in text else []

    engines["fails"] = lambda atoms, far: bool(checking) and far > 3.5
    got = run(["butanol", "pentanol"], progress=told)
    b = got["pentanol"]
    assert "Pose check: 2 of 2 pairs were tried" in "\n".join(X.report(list(got.values())))
    assert b.missed.lender == "butanol" and b.missed.lower_kcal > 3.0                 # what the first one found is kept
    assert b.notes == ["the check with the poses of related molecules failed: the Hessian failed"] and b.tried_in == []
    engines["fails"] = lambda atoms, far: bool(checking) and far < 3.5
    b = run(["butanol", "pentanol"], progress=told)["pentanol"]
    assert oxygens(b.numbers, b.missed.pose.positions) > 3.5 and b.tried_in == []    # the second one is computed though the first failed
    engines["fails"] = lambda atoms, far: bool(checking)
    got = run(["butanol", "pentanol"], progress=told)
    assert got["pentanol"].missed is None and got["pentanol"].tried_in == [] and got["pentanol"].notes == b.notes
    assert "Pose check: 1 of 2 pairs were tried" in "\n".join(X.report(list(got.values())))      # the one that failed does not count


def test_the_work_is_limited(engines):
    engines["finds"], engines["depth"] = {BUTANOL}, 0.2
    marks = []

    def told(i, n, text):
        if "check with" in text or text.endswith(": checked"):
            marks.append((len(engines["relaxed"]), engines["refined"]))

    got = run(["propanol", "butanol", "pentanol"], setup(keep=3, refine=2), progress=told)          # four poses are lent
    assert len(marks) == 6 and got["pentanol"].missed and got["propanol"].missed
    work = [(sum(starts for starts, of_a_pair in engines["relaxed"][a:z] if of_a_pair), after - before)
            for (a, before), (z, after) in zip(marks[::2], marks[1::2], strict=True)]
    assert max(x for x, _y in work) == 3 and max(y for _x, y in work) == 2


def test_poses_of_an_earlier_run(engines):
    engines["finds"] = {BUTANOL}
    earlier = run(["butanol"])["butanol"]
    assert earlier.tried_in == []                                                    # nobody to compare with
    was = numbers_of(earlier)
    b = run(["pentanol"], setup(known=[earlier]))["pentanol"]
    assert b.missed.lender == "butanol" and numbers_of(earlier) == was and earlier.tried_in == []
    again = run(["butanol"], setup(known=[earlier]))["butanol"]
    assert again.tried_in == []                                                      # a pair is not its own relative
    one = X.compute("O", NAMED["pentanol"], "gfn2", solvent="gas", poses=6, keep=4, refine=2, known=[earlier])
    assert one.missed.lender == "butanol" and numbers_of(one) == numbers_of(b)       # a single pair is checked too


def test_a_check_that_fails_or_is_stopped_leaves_the_results(engines):
    told, steps = [], []
    # the check relaxes three starts of a pair from one relative: one for each F, or here H, that the chain can go on from
    engines["finds"] = {BUTANOL}
    engines["breaks"] = lambda method, numbers, starts: bool(steps) and "check with" in steps[-1]
    got = run(["butanol", "pentanol"], progress=lambda i, n, text: steps.append(text), on_revised=lambda b: told.append(b.guest))
    assert [b.notes for b in got.values()] == [["the check with the poses of related molecules failed: xtb fell over"]] * 2
    assert told == ["butanol", "pentanol"] and not any(b.missed for b in got.values())
    calls = []

    def once(method, numbers, starts):
        if "propanol: check with" not in steps[-1]:
            return False
        calls.append(len(starts))
        return len(calls) == 1

    engines["finds"], engines["breaks"] = {BUTANOL, PENTANOL}, once                  # one relative fails and the other one shows the better pose
    b = run(["propanol", "butanol", "pentanol"], progress=lambda i, n, text: steps.append(text))["propanol"]
    assert calls and b.missed and b.tried_in == [] and "failed: xtb fell over" in b.notes[0]
    engines["breaks"] = None
    done = []
    for b in X.screen(["O"], [NAMED["butanol"], NAMED["pentanol"]], setup(), should_stop=lambda: len(done) == 2):
        done.append(b)
    assert len(done) == 2 and not any(b.tried_in or b.missed for b in done)


def test_nothing_that_goes_wrong_in_the_check_costs_the_results(engines, monkeypatch):
    from quantabench.chem import optimize

    def broken(*args):
        raise TypeError

    monkeypatch.setattr(C, "check", broken)
    got = run(["butanol", "pentanol"])
    assert [b.notes for b in got.values()] == [["the check with the poses of related molecules failed: TypeError"]] * 2

    def stopped(*args):
        raise optimize.Cancelled

    monkeypatch.setattr(C, "check", stopped)
    with pytest.raises(optimize.Cancelled):                                          # Stop is not a failure
        run(["butanol", "pentanol"])


def test_the_steps_of_the_check_are_counted(engines):
    seen = []
    run(["butanol", "pentanol"], progress=lambda i, n, text: seen.append((i, n, text)))
    assert seen[0][:2] == (0, 13) and seen[-1] == (13, 13, "O + pentanol: checked")
    assert [i for i, n, _t in seen if i == n] == [13]                                # the last step comes once, when all is done
    assert all(i <= n for i, n, _t in seen)


# ------------------------------------------------------------------------------------------------- what it looks like
def test_report_table_and_json(engines):
    engines["finds"] = {BUTANOL}
    got = run(["butanol", "pentanol"])
    text = "\n".join(X.report(list(got.values())))
    assert "  WARNING, O: the pose search missed a better pose" in text
    assert "Pose check: 2 of 2 pairs were tried in the poses of related molecules. The search of 1 missed a better pose" in text
    assert X.row(got["pentanol"])["notes"].startswith("WARNING: the pose search missed") and X.row(got["butanol"])["notes"] == ""
    d, e = got["pentanol"].to_dict(), got["butanol"].to_dict()
    assert d["missed_pose"]["pose_of"] == "butanol" and d["missed_pose"]["molecule"] == "pentanol" and d["warning"] and d["tried_in_poses_of"] == ["butanol"]
    assert d["missed_pose"]["dG_kcal"] == got["pentanol"].missed.pose.free_kcal < got["pentanol"].best.free_kcal - 3.0
    assert X.read_xyz(d["missed_pose"]["xyz"]) == pytest.approx(got["pentanol"].missed.pose.positions, abs=1e-5)
    assert e["missed_pose"] is None and e["warning"] == "" and json.dumps([d, e])
    engines["finds"] = {BUTANOL, PENTANOL}
    text = "\n".join(X.report(list(run(["butanol", "pentanol"]).values())))
    assert "WARNING" not in text and "No pose there would change ΔG by more than 0.5 kcal/mol, which is no proof" in text
    assert "Pose check" not in "\n".join(X.report(list(run(["butanol"]).values())))


def test_command_line(engines, tmp_path, capsys):
    engines["finds"] = {BUTANOL}
    out, folder = tmp_path / "b.csv", tmp_path / "xyz"
    argv = ["binding", NAMED["butanol"], NAMED["pentanol"], "--to", "O", "--level", "gfn2", "--solvent", "gas", "--poses", "6", "-q"]
    assert cli.main([*argv, "--out", str(out), "--structures", str(folder)]) == 0
    assert "WARNING, O: the pose search missed" in capsys.readouterr().out
    with open(out, encoding="utf-8-sig") as fh:
        notes = {r["guest"]: r["notes"] for r in csv.DictReader(fh)}
    assert notes["pentanol"].startswith("WARNING: ") and notes["butanol"] == ""      # the table on disk has what came at the end
    assert sorted(p.name for p in folder.iterdir()) == ["butanol_O.xyz", "pentanol_O.missed.xyz", "pentanol_O.xyz"]
    own, better = ((folder / f"pentanol_O{x}.xyz").read_text(encoding="utf-8") for x in ("", ".missed"))
    numbers = [8, 1, 1, *molecule(PENTANOL).numbers]
    assert oxygens(numbers, X.read_xyz(better)) == pytest.approx(BEST, abs=0.1) and oxygens(numbers, X.read_xyz(own)) > 4.0
    assert cli.main([*argv, "--no-pose-check", "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert [(r["warning"], r["tried_in_poses_of"]) for r in d["results"]] == [("", []), ("", [])]
    engines["finds"] = {BUTANOL, PENTANOL}                                           # computed again into the same folder, and found
    assert cli.main([*argv, "--structures", str(folder)]) == 0
    assert sorted(p.name for p in folder.iterdir()) == ["butanol_O.xyz", "pentanol_O.xyz"]


def test_a_table_that_is_open_in_excel(engines, monkeypatch, tmp_path, capsys):
    """Windows locks it. The run goes on, and the table is written once more at the end."""
    engines["finds"] = {BUTANOL}
    real, tries = X.write_csv, []
    locked = {3}                                                                     # the write after the check

    def write(path, results):
        tries.append(len(results))
        if len(tries) in locked:
            raise PermissionError(13, "Permission denied", str(path))
        return real(path, results)

    monkeypatch.setattr(X, "write_csv", write)
    out = tmp_path / "b.csv"
    argv = ["binding", NAMED["butanol"], NAMED["pentanol"], "--to", "O", "--level", "gfn2", "--solvent", "gas", "--poses", "6", "-q", "--out", str(out)]
    assert cli.main(argv) == 0 and tries == [1, 2, 2, 2]
    assert "WARNING: " in out.read_text(encoding="utf-8-sig") and "WARNING, O" in capsys.readouterr().out
    tries.clear()
    locked |= {4}
    assert cli.main(argv) == 1                                                       # still open at the end: the report comes anyway
    said = capsys.readouterr()
    assert "WARNING, O" in said.out and "the files lack the last results" in said.err and "Permission denied" in said.err and "Wrote" not in said.err
    tries.clear()
    locked = {1}                                                                     # opened while the first pair is computed
    assert cli.main(argv) == 0 and tries == [1, 2, 2, 2]
    tries.clear()
    locked, folder = {2, 3, 4}, tmp_path / "poses"                                    # the poses are written all the same
    assert cli.main([*argv, "--structures", str(folder)]) == 1
    assert sorted(p.name for p in folder.iterdir()) == ["butanol_O.xyz", "pentanol_O.missed.xyz", "pentanol_O.xyz"]


def test_no_place_for_the_results_is_told_before_anything_is_computed(engines, tmp_path, capsys):
    argv = ["binding", NAMED["butanol"], "--to", "O", "--level", "gfn2", "--solvent", "gas", "--poses", "6", "-q"]
    (tmp_path / "file").write_text("", encoding="utf-8")
    for wrong in (["--out", str(tmp_path / "nowhere" / "b.csv")], ["--out", str(tmp_path)], ["--structures", str(tmp_path / "file")]):
        assert cli.main([*argv, *wrong]) == 1 and engines["refined"] == 0
        said = capsys.readouterr()
        assert said.err.startswith("binding: ") and said.out == ""
    old = tmp_path / "old.csv"
    old.write_text("the table of an earlier run", encoding="utf-8")
    assert cli.main(["binding", "no SMILES", *argv[2:], "--out", str(old)]) == 2
    assert old.read_text(encoding="utf-8") == "the table of an earlier run"          # looking does not empty it


def test_two_molecules_do_not_share_a_file(engines):
    from quantabench.cli_binding import _file_name

    names = {_file_name(acid(n), acid(n)) for n in (8, 10, 12)}
    assert len(names) == 3 and all(len(x) == 40 for x in names) and _file_name("PFOA 1", acid(8)) == "PFOA-1" and _file_name("O", "O") == "O"
    for two in (("CC(=O)O", "CC(=O)[O-]"), ("C[C@H](O)CC", "C[C@@H](O)CC"), ("C=CC", "C#CC"), ("c1ccccc1", "C1CCCCC1")):
        assert len({_file_name(x, x).lower() for x in two}) == 2
        assert _file_name("mine", two[0]) == "mine"


def test_the_benchmark_says_what_was_checked(engines, monkeypatch, tmp_path, capsys):
    import importlib.util
    import sys
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("binding_benchmark", Path(__file__).resolve().parents[1] / "scripts" / "binding_benchmark.py")
    bench = sys.modules[spec.name] = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    monkeypatch.setattr(bench, "SETS", {"made-up": bench.Set("made-up", "Alcohols and water", "nobody", tuple((x, "O", NAMED[x], m) for x, m in (
        ("butanol", -1.0), ("pentanol", -2.0))), "relative")})
    monkeypatch.setattr(X, "_solvation", lambda *x: 0.0)                              # it is water there, which xtb would do
    engines["finds"] = {BUTANOL}
    file = tmp_path / "r.json"
    argv = [str(file), "--set", "made-up", "--level", "gfn2", "--poses", "6", "--threads", "1"]
    assert bench.main(argv) == 0
    done = json.loads(file.read_text(encoding="utf-8"))
    assert {k.split("/")[2]: v["tried_in_poses_of"] for k, v in done.items()} == {"butanol": ["pentanol"], "pentanol": ["butanol"]}
    out = capsys.readouterr().out
    assert "pentanol: the pose search missed a better pose" in out and "Pose check: 2 of 2 pairs were tried" in out
    del done["gfn2/made-up/pentanol"]                                                # computed again alone, it has nobody to be checked with
    file.write_text(json.dumps(done), encoding="utf-8")
    assert bench.main(argv) == 0
    out = capsys.readouterr().out
    assert "missed a better pose" not in out and "Pose check: 1 of 2 pairs were tried" in out
    engines["breaks"] = lambda method, numbers, starts: len(numbers) == WATER + ATOMS[PENTANOL]
    file.unlink()                                                                    # one pair that fails does not stop the set
    assert bench.main(argv) == 0
    done = json.loads(file.read_text(encoding="utf-8"))
    assert "xtb fell over" in done["gfn2/made-up/pentanol"]["error"] and "dG_kcal" in done["gfn2/made-up/butanol"]


# ------------------------------------------------------------------------------------------------- who is related
def pair(host: str, guest: str, name: str = "") -> X.Binding:
    return X.Binding(host, name or guest, host, guest, (0, 0), "gfn2", "", "", [], [X.Pose(0.0, 0.0, 0.0, np.zeros((0, 3)))])


def test_the_two_most_alike_are_the_neighbours():
    acids = {n: pair("O", acid(n), f"C{n}") for n in range(4, 9)}

    def names(n, others=None):
        return [c.guest for c, _piece in C.neighbours(acids[n], list((others or acids).values()))]

    assert names(6) == ["C7", "C5"] and names(4) == ["C5"] and names(8) == ["C7", "C6"]        # one CF2 longer or shorter, where there is one
    assert names(6, {4: acids[4], 8: acids[8]}) == ["C8"]                             # C4 has less than two thirds of C6
    protonated = pair("O", acid(5).replace("[O-]", "O"))
    assert C.neighbours(acids[6], [protonated, pair("N", acid(5)), acids[6], pair("O", acid(6), "the same")]) == []      # charge, host, itself
    old, new = pair("O", acid(5), "old"), pair("O", acid(5), "new")
    assert [c.guest for c, _piece in C.neighbours(acids[6], [old, new])] == ["new"]
    assert C.neighbours(pair("O", "C[Q]"), [acids[4]]) == [] and C.neighbours(pair("O", "O"), [pair("O", "CO")]) == []


def test_a_long_list_is_not_searched_to_the_end(monkeypatch):
    """The largest common piece of two molecules can take RDKit a second."""
    many = [pair("O", "C" * n + "O", f"C{n}") for n in range(20, 60)]
    b = pair("O", "C" * 40 + "O")
    asked = []
    monkeypatch.setattr(C, "common", lambda a, b: asked.append((a, b)))
    assert C.neighbours(b, many) == [] and len(asked) == C.CANDIDATES
    asked.clear()
    monkeypatch.setattr(C, "common", lambda a, b: asked.append((a, b)) or (0.71 + 0.05 * len(asked), "piece"))
    assert [c.guest for c, _piece in C.neighbours(b, many)] == ["C42", "C39"] and len(asked) == 3       # 0.76, 0.81, 0.86: two that will do


def test_either_molecule_can_be_the_related_one():
    (_n, amide), (_m, urethane) = X.group("amide"), X.group("urethane")
    same, other = pair(amide, acid(4)), pair(amide, acid(5))
    assert [c is same for c, _piece in C.neighbours(pair(urethane, acid(4)), [same, other])] == [True]       # one molecule of the pair stays
    share, _smarts = C.common(amide, urethane)
    assert share == pytest.approx(2 / 3) and C.common(urethane, amide)[0] == share    # two thirds is enough
    alpha, beta = X.group("alpha-cyclodextrin")[1], X.group("beta-cyclodextrin")[1]
    assert C.common(alpha, beta) is None                                              # rings of another size do not lie on each other


# ------------------------------------------------------------------------------------------------- laying one molecule into the place of another
def molecule(smiles: str, seed: int = 7) -> X.Molecule:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    m = X._structure("", smiles)
    AllChem.EmbedMolecule(m, randomSeed=seed)
    return X.Molecule(smiles, smiles, [a.GetAtomicNum() for a in m.GetAtoms()], m.GetConformer().GetPositions(), Chem.GetFormalCharge(m),
                      [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()])


def test_a_longer_chain_goes_on_where_there_is_room():
    old, new = molecule(acid(4)), molecule(acid(5))
    last = [i for i, j in enumerate(old.numbers) if j == 9][-3:]                     # the three F of the CF3
    for blocked in last:
        carbon = max(i for i, z in enumerate(old.numbers) if z == 6)
        out = old.positions[blocked] - old.positions[carbon]
        wall = old.positions[blocked] + 2.9 * out / np.linalg.norm(out)              # an atom of the host: it leaves room for that F, not for a CF3
        laid = [x for _side, x in C.overlay(new, acid(4), C.common(acid(4), acid(5))[1], [(old.positions, wall[None])], [8])]
        assert len(laid) == 3                                                       # the chain can go on from each of the three F
        gaps = [np.linalg.norm(x - wall, axis=1).min() for x in laid]
        assert gaps[0] > 2.7 > gaps[2]                                               # the one that runs into the wall is the last choice
        for x in laid:
            assert X.changed(new.numbers, x, new.bonds) == ""                        # a whole molecule
            head = [0, 1, 2, 3]                                                      # O, C, O and the first CF2's carbon
            assert x[head] == pytest.approx(old.positions[head], abs=0.05)


def test_a_shorter_chain_and_the_direction_of_a_hydrogen():
    old, new = molecule(PENTANOL), molecule(BUTANOL)
    x = C.overlay(new, PENTANOL, C.common(PENTANOL, BUTANOL)[1], [(old.positions, np.array([[50.0, 0.0, 0.0]]))], [8])[0][1]

    def hydroxyl(m, p):
        o = m.numbers.index(8)
        h = next(j if i == o else i for i, j in m.bonds if o in (i, j) and 1 in (m.numbers[i], m.numbers[j]))
        return p[[o, h]]

    assert hydroxyl(new, x) == pytest.approx(hydroxyl(old, old.positions), abs=0.05)


def relaxed(smiles: str, seed: int = 7) -> X.Molecule:
    """As GFN2-xTB would leave it: angles and bonds that are not those RDKit embeds with."""
    from dataclasses import replace

    from rdkit import Chem
    from rdkit.Chem import AllChem

    m = X._structure("", smiles)
    AllChem.EmbedMolecule(m, randomSeed=seed)
    Chem.SanitizeMol(m)
    assert AllChem.MMFFOptimizeMolecule(m, maxIters=2000) == 0
    return replace(molecule(smiles, seed), positions=m.GetConformer().GetPositions())


@pytest.mark.parametrize("smiles, relative", [("CCCCC(=O)O", "CCCCCC(=O)O"), ("CCOC(=O)NCC", "CCOC(=O)NCCC"), ("COC(=O)NC", "CC(=O)NC"),
                                              ("CCC(=O)NCCO", "CCCC(=O)NCCO"), ("CCCn1cc[n+](C)c1", "CCCCn1cc[n+](C)c1")])
def test_atom_on_atom_in_a_relaxed_pose(smiles, relative):
    """RDKit does not manage to embed around the hydrogens of a relaxed structure too."""
    piece = C.common(smiles, relative)[1]
    for seed in (1, 2, 3):
        new, old = relaxed(smiles, seed + 10), relaxed(relative, seed)
        got = C.overlay(new, relative, piece, [(old.positions, np.array([[50.0, 0.0, 0.0]]))], [8])
        polar = [i for i, z in enumerate(old.numbers) if z in (7, 8)]
        polar += [j if i in polar else i for i, j in old.bonds if 1 in (old.numbers[i], old.numbers[j]) and (i in polar or j in polar)]
        for i in polar:                                                              # N and O in their places, and their H point the same way
            mine = [k for k, z in enumerate(new.numbers) if z == old.numbers[i]]
            assert np.linalg.norm(got[0][1][mine] - old.positions[i], axis=1).min() < (0.6 if old.numbers[i] == 1 else 0.3)


def test_what_differs_goes_where_the_relative_differs():
    """Aniline in the place of phenol: the N on the O, however the SMILES is written. The other ways round leave the place of the O empty."""
    for phenol in ("Oc1ccccc1", "c1ccccc1O", "C1=CC=C(C=C1)O"):
        new, old = molecule("Nc1ccccc1"), molecule(phenol)
        o = old.positions[old.numbers.index(8)]
        got = C.overlay(new, phenol, C.common(new.smiles, phenol)[1], [(old.positions, o[None] + 60.0)], [8])
        assert len(got) == 6 and np.linalg.norm(got[0][1][new.numbers.index(7)] - o) < 0.3 < np.linalg.norm(got[1][1][new.numbers.index(7)] - o)


def test_a_cage_beside_a_molecule_that_has_a_mirror_image():
    """Adamantane has no isomers, but its atoms can be numbered in two ways that are mirror images. Only one fits, and here the pose cannot be mirrored."""
    new, old = "[O-]C(=O)C12CC3CC(CC(C3)C1)C2", "[O-]C(=O)CC12CC3CC(CC(C3)C1)C2"
    piece = C.common(new, old)[1]
    for seed, other in ((1, 21), (2, 23), (3, 21), (3, 22), (4, 22)):                # with one numbering only the first of them works
        m, lent = molecule(new, seed), molecule(old, other)
        got = C.overlay(m, old, piece, [(lent.positions, np.array([[50.0, 0.0, 0.0]]))], [8])
        carbons, theirs = ([i for i, z in enumerate(x.numbers) if z == 6] for x in (m, lent))
        gap = np.linalg.norm(got[0][1][carbons[1:]][:, None] - lent.positions[theirs][None], axis=-1)
        assert gap.min(1).max() < 0.4


def test_a_ring_fits_wherever_it_is_the_same_isomer():
    from rdkit import Chem

    new, old = "CC1CCC(O)CC1", "CCC1CCC(O)CC1"
    piece = C.common(new, old)[1]
    fits = []
    for seed in range(1, 5):
        for other in (21, 22, 23):
            m, lent = molecule(new, seed), molecule(old, other)
            same = Chem.CanonSmiles("C" + isomer(new, m.positions)) == Chem.CanonSmiles(isomer(old, lent.positions))
            assert bool(C.overlay(m, old, piece, [(lent.positions, np.array([[50.0, 0.0, 0.0]]))], [8])) == same
            fits.append(same)
    assert 2 < sum(fits) < 10


def test_a_phosphonate_has_no_isomers():
    """RDKit takes the P of a monoanion for a centre, because the SMILES has one O with a double bond and one with a charge."""
    new, old = "OP(=O)([O-])CCCC", "OP(=O)([O-])CCCCC"
    piece = C.common(new, old)[1]
    for seed in range(1, 7):
        m, lent = molecule(new, seed), molecule(old, seed + 20)
        got = C.overlay(m, old, piece, [(lent.positions, np.array([[50.0, 0.0, 0.0]]))], [8])
        assert len(got) == 2 and min(np.linalg.norm(x[0] - lent.positions[0]) for _side, x in got) < 0.2       # the OH on the OH


def test_a_guest_turned_round_in_a_cyclodextrin_is_another_pose():
    from rdkit import Chem

    ring = Chem.AddHs(Chem.MolFromSmiles(X.group("beta-cyclodextrin")[1]))
    host, guest = X.stored_structure(ring), molecule("CCCCCCO")
    middle = host - host.mean(0)
    axis = np.linalg.svd(middle[[a.GetIdx() for a in ring.GetAtoms() if a.GetAtomicNum() > 1]], full_matrices=False)[2]
    chain = guest.positions - guest.positions.mean(0)
    chain = chain @ np.linalg.svd(chain, full_matrices=False)[2].T                    # its length along x
    one, other = (np.vstack([middle @ axis.T, (chain * [a, b, 1.0])[:, [2, 1, 0]]]) for a, b in ((1.0, 1.0), (-1.0, -1.0)))
    b = X.Binding("ring", "hexanol", "", "CCCCCCO", (0, 0), "gfn2", "", "", [a.GetAtomicNum() for a in ring.GetAtoms()] + guest.numbers, [],
                  bonds=[(x.GetBeginAtomIdx(), x.GetEndAtomIdx()) for x in ring.GetBonds()] + [(i + len(host), j + len(host)) for i, j in guest.bonds],
                  n_host=len(host))
    alike = C._alike(b)
    assert len(host) == 7 * 21 and len(set(alike[:len(host)])) == 20                 # seven units that are the same, and the two H of a CH2 are
    noisy = one + np.random.default_rng(1).normal(0.0, 0.03, one.shape)
    assert C._same((0.0, one), (0.01, noisy), alike, len(host))
    assert not C._same((0.0, one), (0.01, other), alike, len(host))
    unlabelled = [np.sort(np.linalg.norm(p[:len(host), None] - p[None, len(host):], axis=-1).ravel()) for p in (one, other)]
    assert np.abs(unlabelled[0] - unlabelled[1]).mean() < X.SAME_A                    # the distances all together do not tell


def test_the_two_oxygens_of_an_anion_are_alike():
    m = molecule(acid(3))
    b = X.Binding("w", "a", "O", m.smiles, (0, -1), "gfn2", "", "", m.numbers, [], bonds=m.bonds)
    alike = C._alike(b)
    assert alike[0] == alike[2] and len({int(alike[i]) for i, z in enumerate(m.numbers) if z == 9}) == 2       # O, C, O; two F and three F


def isomer(smiles: str, positions) -> str:
    """The SMILES with the stereocentres that the shape has."""
    from rdkit import Chem

    m = X._structure("", smiles)
    conf = Chem.Conformer(len(positions))
    for i, p in enumerate(positions):
        conf.SetAtomPosition(i, p.tolist())
    m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(m)
    return Chem.MolToSmiles(Chem.RemoveHs(m))


def beside_water(guest: X.Molecule, name: str = "", poses: int = 1) -> X.Binding:
    water = molecule("O")
    there = np.vstack([water.positions, guest.positions + [9.0, 0.0, 0.0]])
    return X.Binding("water", name or guest.name, "O", guest.smiles, (0, 0), "gfn2", "", "", water.numbers + guest.numbers,
                     [X.Pose(0.0, 0.0, 0.0, there)] * poses, n_host=WATER, alone=(water, guest))


def drawn(smiles: str, as_smiles: str) -> X.Molecule:
    """The isomer ``smiles`` of a molecule whose SMILES does not say which one it is."""
    from dataclasses import replace

    return replace(molecule(smiles), name=as_smiles, smiles=as_smiles)


def test_a_molecule_stays_the_isomer_it_was():
    """4-Methyl- and 4-ethylcyclohexanol without cis or trans in the SMILES. The relative was computed as the other isomer: its pose must not turn this
    one into it, or the warning would compare two compounds."""
    open_, longer = "CC1CCC(O)CC1", "CCC1CCC(O)CC1"
    one, two = "C[C@H]1CC[C@@H](O)CC1", "C[C@H]1CC[C@H](O)CC1"
    share, piece = C.common(open_, longer)
    assert share == pytest.approx(8 / 9)
    for mine in (one, two):
        b = beside_water(drawn(mine, open_))
        off = []
        for theirs in ("C" + one, "C" + two):
            c = beside_water(drawn(theirs, longer))
            starts = C.laid_in(b, c, piece)
            assert len(starts) == 1 and starts[0]
            assert {isomer(open_, q[WATER:]) for q in starts[0]} == {isomer(open_, b.alone[1].positions)} == {isomer(mine, molecule(mine).positions)}
            ring = [1, 2, 3, 4, 5, 6, 7]                                             # with its O; the relative counts one atom more
            off.append(float(np.linalg.norm(starts[0][0][WATER:][ring] - c.best.positions[WATER:][[i + 1 for i in ring]], axis=1).max()))
        same = off[(one, two).index(mine)]
        assert same < 0.3 < max(off)                                                 # atom on atom only where the two are the same isomer


def test_the_other_hand_is_laid_into_the_mirror_image():
    """Water is the same in the mirror, so the mirror image of a pose of the left-handed alcohol is one of the right-handed."""
    right, left = "C[C@H](O)CCCO", "C[C@@H](O)CCCO"
    b, c = beside_water(molecule(right)), beside_water(molecule(left))
    q = C.laid_in(b, c, C.common(right, left)[1])[0][0]
    assert isomer(right, q[WATER:]) == isomer(right, molecule(right).positions)
    heavy = [i for i, z in enumerate(b.numbers) if z > 1]
    assert np.sqrt(((q - c.best.positions * [-1.0, 1.0, 1.0])[heavy] ** 2).sum(1).mean()) < 0.3
    # a host that is not the same in the mirror leaves only the shape as it is
    host = molecule("C[C@H](F)Cl")
    n = len(host.numbers)
    for x in (b, c):
        x.host_smiles, x.n_host, x.alone = host.smiles, n, (host, x.alone[1])
        x.numbers = host.numbers + x.numbers[WATER:]
        x.poses = [X.Pose(0.0, 0.0, 0.0, np.vstack([host.positions, x.best.positions[WATER:]]))]
    q = C.laid_in(b, c, C.common(right, left)[1])[0][0]
    assert np.array_equal(q[:n], host.positions) and isomer(right, q[n:]) == isomer(right, molecule(right).positions)
    assert np.linalg.norm(q[n:].mean(0) - c.best.positions[n:].mean(0)) < 1.0


def test_every_way_to_put_one_molecule_on_the_other():
    def ways(new, old):
        from rdkit import Chem

        return len(C._ways(X._structure("", new), X._structure("", old), Chem.MolFromSmarts(C.common(new, old)[1])))

    assert ways("CC[N+](C)(C)C", "C[N+](C)(C)C") == 4                                # the ethyl group at each of the four methyl groups
    assert ways("Cc1ccccc1", "Clc1ccccc1") == 6                                      # the methyl group at each of the six carbons
    assert ways(acid(9), acid(8)) == 3 and ways(acid(8), acid(9)) == 1


def test_a_related_host_goes_where_the_other_one_was():
    amide, urethane, guest = molecule("CC(=O)NC"), molecule("COC(=O)NC"), molecule(acid(4))
    n = len(amide.numbers)
    there = np.vstack([amide.positions, guest.positions + [9.0, 0.0, 0.0]])
    c = X.Binding("amide", "PFBA", amide.smiles, guest.smiles, (0, -1), "gfn2", "", "", amide.numbers + guest.numbers, [X.Pose(0.0, 0.0, 0.0, there)] * 2,
                  n_host=n)
    b = X.Binding("urethane", "PFBA", urethane.smiles, guest.smiles, (0, -1), "gfn2", "", "", urethane.numbers + guest.numbers, [],
                  n_host=len(urethane.numbers), alone=(urethane, guest))
    starts = C.laid_in(b, c, C.common(amide.smiles, urethane.smiles)[1])
    assert len(starts) == 2 and all(len(q) == len(b.numbers) for x in starts for q in x)
    q = starts[0][0]
    assert np.array_equal(q[b.n_host:], there[n:])                                   # the guest has not moved
    assert np.linalg.norm(q[urethane.numbers.index(7)] - there[amide.numbers.index(7)]) < 0.05       # N on N


# ------------------------------------------------------------------------------------------------- with the xtb program
@pytest.mark.external
@pytest.mark.skipif(not __import__("quantabench.chem.eng_xtb", fromlist=["x"]).available()[0] or not B.geometry_engine(),
                    reason="needs the xtb program")
def test_a_search_that_starts_at_the_wrong_end_with_the_real_xtb(monkeypatch):
    """Water beside the OH of hexanol, and beside the far methyl group of heptanol, where one start does not get away from."""
    real = X.place

    def wrong_end(host, guest, n, seed=42):
        if guest.name != "heptanol":
            return real(host, guest, n, seed)
        a, g = host.positions - host.positions.mean(0), guest.positions
        out = g[0] - g[guest.numbers.index(8)]
        return [np.vstack([a + g[0] + 3.6 * out / np.linalg.norm(out), g])]

    monkeypatch.setattr(X, "place", wrong_end)
    hexanol, heptanol = X.screen(["O"], ["hexanol=CCCCCCO", "heptanol=CCCCCCCO"], setup(poses=12, refine=1))
    assert hexanol.missed is None and heptanol.missed.lender == "hexanol"
    assert oxygens(heptanol.numbers, heptanol.missed.pose.positions) < 3.1 < 8.0 < oxygens(heptanol.numbers, heptanol.best.positions)
    assert heptanol.missed.pose.energy_kcal < heptanol.best.energy_kcal - 3.0 and 0.5 < heptanol.missed.lower_kcal < 3.0
