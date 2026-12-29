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
    pushes every other one 3 Å away. GFN2-xTB takes a pair near the good pose into it, always in the same shape, and leaves the others."""
    shapes = {ATOMS[x]: molecule(x).positions for x in (PROPANOL, BUTANOL, PENTANOL)}
    state = {"finds": {PROPANOL, BUTANOL, PENTANOL}, "depth": 0.3, "refined": 0, "relaxed": [], "breaks": None}

    def energy(numbers, p):
        p = np.asarray(p, float)
        if list(numbers).count(8) < 2:
            return -0.01 * len(numbers)
        return -0.01 * len(numbers) - state["depth"] * math.exp(-abs(oxygens(numbers, p) - BEST) / WIDTH)

    def relax(numbers, starts, charge, method, fmax, s, stop):
        starts = [np.asarray(p, float).copy() for p in starts]
        state["relaxed"].append((method, len(numbers), len(starts)))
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
        state["refined"] += len(m.numbers) > WATER + min(ATOMS.values()) - 1 and list(m.numbers).count(8) == 2
        return p, 2.0 + 0.1 * len(m.numbers), []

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
    assert "missed a better pose. With pentanol laid into the pose of butanol" in failed.warning
    assert f"{failed.missed.lower_kcal:.1f} kcal/mol lower" in failed.warning and "ΔG was not changed" in failed.warning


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


def test_poses_of_an_earlier_run(engines):
    engines["finds"] = {BUTANOL}
    earlier = run(["butanol"])["butanol"]
    assert earlier.tried_in == []                                                    # nobody to compare with
    was = numbers_of(earlier)
    b = run(["pentanol"], setup(known=[earlier]))["pentanol"]
    assert b.missed.lender == "butanol" and numbers_of(earlier) == was and earlier.tried_in == []
    again = run(["butanol"], setup(known=[earlier]))["butanol"]
    assert again.tried_in == []                                                      # a pair is not its own relative


def test_a_check_that_fails_or_is_stopped_leaves_the_results(engines):
    told, steps = [], []
    # the check relaxes three starts of a pair from one relative: one for each F, or here H, that the chain can go on from
    engines["finds"] = {BUTANOL}
    engines["breaks"] = lambda method, numbers, starts: bool(steps) and steps[-1].endswith("in the poses of related molecules")
    got = run(["butanol", "pentanol"], progress=lambda i, n, text: steps.append(text), on_revised=lambda b: told.append(b.guest))
    assert [b.notes for b in got.values()] == [["the check with the poses of related molecules failed: xtb fell over"]] * 2
    assert told == ["butanol", "pentanol"] and not any(b.missed for b in got.values())
    engines["breaks"] = None
    done = []
    for b in X.screen(["O"], [NAMED["butanol"], NAMED["pentanol"]], setup(), should_stop=lambda: len(done) == 2):
        done.append(b)
    assert len(done) == 2 and not any(b.tried_in or b.missed for b in done)


def test_the_steps_of_the_check_are_counted(engines):
    seen = []
    run(["butanol", "pentanol"], progress=lambda i, n, text: seen.append((i, n, text)))
    assert seen[0][:2] == (0, 11) and seen[-1][:2] == (13, 13) and "tried in the poses" in seen[-1][2]
    assert all(i <= n for i, n, _t in seen)


# ------------------------------------------------------------------------------------------------- what it looks like
def test_report_table_and_json(engines):
    engines["finds"] = {BUTANOL}
    got = run(["butanol", "pentanol"])
    text = "\n".join(X.report(list(got.values())))
    assert "  WARNING, O: the pose search missed a better pose" in text
    assert "Pose check: 2 of 2 pairs were tried in the poses of related molecules. 1 of them missed a better pose" in text
    assert X.row(got["pentanol"])["notes"].startswith("WARNING: the pose search missed") and X.row(got["butanol"])["notes"] == ""
    d, e = got["pentanol"].to_dict(), got["butanol"].to_dict()
    assert d["missed_pose"]["pose_of"] == "butanol" and d["missed_pose"]["molecule"] == "pentanol" and d["warning"] and d["tried_in_poses_of"] == ["butanol"]
    assert X.read_xyz(d["missed_pose"]["xyz"]) == pytest.approx(got["pentanol"].missed.pose.positions, abs=1e-5)
    assert e["missed_pose"] is None and e["warning"] == "" and json.dumps([d, e])
    engines["finds"] = {BUTANOL, PENTANOL}
    text = "\n".join(X.report(list(run(["butanol", "pentanol"]).values())))
    assert "WARNING" not in text and "None had missed a better pose" in text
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
    assert cli.main([*argv, "--no-pose-check", "--json"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert [(r["warning"], r["tried_in_poses_of"]) for r in d["results"]] == [("", []), ("", [])]


# ------------------------------------------------------------------------------------------------- who is related
def pair(host: str, guest: str, name: str = "") -> X.Binding:
    return X.Binding(host, name or guest, host, guest, (0, 0), "gfn2", "", "", [], [X.Pose(0.0, 0.0, 0.0, np.zeros((0, 3)))])


def test_the_two_most_alike_are_the_neighbours():
    acids = {n: pair("O", acid(n), f"C{n}") for n in range(4, 9)}

    def names(n, others=None):
        return [c.guest for c in C.neighbours(acids[n], list((others or acids).values()))]

    assert names(6) == ["C7", "C5"] and names(4) == ["C5"] and names(8) == ["C7", "C6"]        # one CF2 longer or shorter, where there is one
    assert names(6, {4: acids[4], 8: acids[8]}) == ["C8"]                             # C4 has less than two thirds of C6
    protonated = pair("O", acid(5).replace("[O-]", "O"))
    assert C.neighbours(acids[6], [protonated, pair("N", acid(5)), acids[6], pair("O", acid(6), "the same")]) == []      # charge, host, itself
    old, new = pair("O", acid(5), "old"), pair("O", acid(5), "new")
    assert [c.guest for c in C.neighbours(acids[6], [old, new])] == ["new"]
    assert C.neighbours(pair("O", "C[Q]"), [acids[4]]) == [] and C.neighbours(pair("O", "O"), [pair("O", "CO")]) == []


def test_either_molecule_can_be_the_related_one():
    (_n, amide), (_m, urethane) = X.group("amide"), X.group("urethane")
    same, other = pair(amide, acid(4)), pair(amide, acid(5))
    assert [c is same for c in C.neighbours(pair(urethane, acid(4)), [same, other])] == [True]       # one molecule of the pair stays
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
        laid = C.overlay(new, acid(4), old.positions, ([8], wall[None]))
        assert len(laid) == 3                                                       # the chain can go on from each of the three F
        gaps = [np.linalg.norm(x - wall, axis=1).min() for x in laid]
        assert gaps[0] > 2.7 > gaps[2]                                               # the one that runs into the wall is the last choice
        for x in laid:
            assert X.changed(new.numbers, x, new.bonds) == ""                        # a whole molecule
            head = [0, 1, 2, 3]                                                      # O, C, O and the first CF2's carbon
            assert x[head] == pytest.approx(old.positions[head], abs=0.05)


def test_a_shorter_chain_and_the_direction_of_a_hydrogen():
    old, new = molecule(PENTANOL), molecule(BUTANOL)
    far = ([8], np.array([[50.0, 0.0, 0.0]]))
    x = C.overlay(new, PENTANOL, old.positions, far)[0]

    def hydroxyl(m, p):
        o = m.numbers.index(8)
        h = next(j if i == o else i for i, j in m.bonds if o in (i, j) and 1 in (m.numbers[i], m.numbers[j]))
        return p[[o, h]]

    assert hydroxyl(new, x) == pytest.approx(hydroxyl(old, old.positions), abs=0.05)


def test_the_other_hand_is_laid_over_as_it_is():
    from rdkit import Chem

    right, left = "C[C@H](O)CCCO", "C[C@@H](O)CCCO"
    old, new = molecule(left), molecule(right)
    laid = C.overlay(new, left, old.positions, ([8], np.array([[50.0, 0.0, 0.0]])))
    assert laid
    for x in laid:                                                                   # it keeps its own handedness
        m = X._structure("", right)
        conf = Chem.Conformer(len(x))
        for i, p in enumerate(x):
            conf.SetAtomPosition(i, p.tolist())
        m.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(m)
        assert Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.CanonSmiles(right)
        assert np.linalg.norm(x.mean(0) - old.positions.mean(0)) < 1.0


def test_a_related_host_goes_where_the_other_one_was():
    amide, urethane, guest = molecule("CC(=O)NC"), molecule("COC(=O)NC"), molecule(acid(4))
    n = len(amide.numbers)
    there = np.vstack([amide.positions, guest.positions + [9.0, 0.0, 0.0]])
    c = X.Binding("amide", "PFBA", amide.smiles, guest.smiles, (0, -1), "gfn2", "", "", amide.numbers + guest.numbers, [X.Pose(0.0, 0.0, 0.0, there)] * 2,
                  n_host=n)
    b = X.Binding("urethane", "PFBA", urethane.smiles, guest.smiles, (0, -1), "gfn2", "", "", urethane.numbers + guest.numbers, [],
                  n_host=len(urethane.numbers), alone=(urethane, guest))
    starts = C.laid_in(b, c)
    assert len(starts) == 2 and all(len(q) == len(b.numbers) for x in starts for q in x)
    q = starts[0][0]
    assert np.array_equal(q[b.n_host:], there[n:])                                   # the guest has not moved
    assert np.linalg.norm(q[urethane.numbers.index(7)] - there[amide.numbers.index(7)]) < 0.05       # N on N


# ------------------------------------------------------------------------------------------------- with the xtb program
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
