"""Did the pose search of a pair miss a better pose? (BIND-1i)

Two molecules that are nearly alike sit in nearly the same place on the same host. So when ``binding.screen`` has computed a pair and one
with a related molecule in it, the best poses of the relative are a test of the pair's own search:

1. ``neighbours``: up to ``NEIGHBOURS`` pairs that have one molecule in common with this one, while the other is related: the same charge,
   and at least two thirds of the heavy atoms of the larger one in a common piece (``common``). In a series of acids those are the ones a CF2
   shorter and longer.
2. ``laid_in``: this pair's molecule is laid into the refined poses of the relative. The atoms they share go where the relative has them,
   the rest is embedded around them, away from the other molecule. It stays the isomer it was.
3. ``check``: as many of these starts as a pair has (``Setup.keep``) are relaxed with GFN2-xTB. What comes back to a pose of the pair's own
   is no news. The lowest ``Setup.refine`` of the others get the full free energy, as the pair's own poses did.
4. A better pose can owe something to a better shape of a molecule, which would have helped the molecule alone too. That part cancels in ΔG.

If ΔG would change by more than ``MISSED_KCAL`` with a pose from there that is lower than the best one of the pair's own search, that search
failed, and the result says so (``Binding.missed``, ``Binding.warning``). Where the better shape explains it all, there is a note.
**Nothing else changes:** no number, no pose, no molecule alone. The other way round proves little: a relative whose own search failed in
the same way has no better pose to lend.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import binding as X

NEIGHBOURS = 2                                                  # relatives whose poses are tried: one CF2 shorter and one longer, in a series
CANDIDATES = 12                                                 # pairs that are looked at for them; RDKit can take a second for each
ALIKE = 0.8                                                     # two relatives that share this much are good enough to stop looking
MISSED_KCAL = X.RESEED_KCAL                                     # a pose this much lower is a missed one; less is within what two relaxations differ by
WAYS = 12                                                       # ways to put one molecule on the other that are tried in a pose
LABELLINGS = 12                                                 # and ways to number the atoms of one of them
CONFORMERS = 20                                                 # embeddings a placement is chosen from
IN_PLACE_A = 0.3                                                # how far the common atoms may be from their places, root mean square
EMPTY_A = 1.0                                                   # an atom of the relative with no other this near has nothing in its place
TOLD_KCAL = 0.1                                                 # a shape of a molecule alone that is this much better is told
MCS_TIMEOUT_S = 1


# ------------------------------------------------------------------------------------------------- who is related
def _heavy(smiles: str):
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        return Chem.MolFromSmiles(smiles)
    finally:
        del quiet


@lru_cache(maxsize=4096)
def _elements(smiles: str) -> tuple[int, Counter] | None:
    """(charge, heavy atoms by element)."""
    from rdkit import Chem

    m = _heavy(smiles)
    return None if m is None else (Chem.GetFormalCharge(m), Counter(a.GetAtomicNum() for a in m.GetAtoms()))


def _at_most(a: str, b: str) -> float:
    """The largest share of atoms in common that the elements allow; 0 for molecules that cannot be related."""
    x, y = _elements(a), _elements(b)
    if x is None or y is None or x[0] != y[0]:
        return 0.0
    return sum((x[1] & y[1]).values()) / max(x[1].total(), y[1].total(), 1)


def common(a: str, b: str) -> tuple[float, str] | None:
    """(the share of the larger molecule's heavy atoms that both have in one piece, that piece as SMARTS); None for two that are not related."""
    return _common(*sorted((a, b)))


@lru_cache(maxsize=4096)
def _common(a: str, b: str) -> tuple[float, str] | None:
    from rdkit.Chem import rdFMCS

    if 3 * _at_most(a, b) < 2 - 1e-9:
        return None
    mols = [_heavy(a), _heavy(b)]
    found = rdFMCS.FindMCS(mols, timeout=MCS_TIMEOUT_S, ringMatchesRingOnly=True, completeRingsOnly=True)
    wide = max(m.GetNumAtoms() for m in mols)
    if found.canceled or found.numAtoms < 3 or 3 * found.numAtoms < 2 * wide:      # fewer than three atoms do not say how it is turned
        return None
    return found.numAtoms / wide, found.smartsString


def neighbours(b: X.Binding, others: Sequence[X.Binding]) -> list[tuple[X.Binding, str]]:
    """The pairs of ``others`` whose poses ``b`` can be tried in, the most alike first, each with the common piece of the two related molecules
    as SMARTS. Of a pair that is there twice, the later one counts."""
    maybe, seen = [], {(b.host_smiles, b.guest_smiles)}
    for c in reversed(others):
        pair = (c.host_smiles, c.guest_smiles)
        if pair in seen or not c.poses:
            continue
        if c.host_smiles == b.host_smiles:
            two = (b.guest_smiles, c.guest_smiles)
        elif c.guest_smiles == b.guest_smiles:
            two = (b.host_smiles, c.host_smiles)
        else:
            continue
        seen.add(pair)
        maybe.append((_at_most(*two), two, c))
    out: list[tuple[float, X.Binding, str]] = []
    for most, two, c in sorted(maybe, key=lambda x: -x[0])[:CANDIDATES]:
        if len(out) == NEIGHBOURS and out[-1][0] >= min(most, ALIKE):             # nobody further down can be more alike, or these will do
            break
        if (found := common(*two)) is not None:
            out = sorted([*out, (found[0], c, found[1])], key=lambda x: -x[0])[:NEIGHBOURS]
    return [(c, piece) for _share, c, piece in out]


# ------------------------------------------------------------------------------------------------- one molecule in another's place
def _on(shape: np.ndarray, at: dict[int, np.ndarray]) -> np.ndarray:
    """``shape`` moved and turned so that its atoms lie on the places ``at`` as well as they can."""
    from scipy.spatial.transform import Rotation

    a, b = shape[list(at)], np.array(list(at.values()))
    return Rotation.align_vectors(b - b.mean(0), a - a.mean(0))[0].apply(shape - a.mean(0)) + b.mean(0)


def _isomer(mol, shape: np.ndarray):
    """``mol`` with the stereocentres and double bonds as ``shape`` has them. A SMILES often leaves them open, and then the pair was still computed
    for one of the isomers."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    out = Chem.Mol(mol)
    conf = Chem.Conformer(out.GetNumAtoms())
    for i, x in enumerate(shape):
        conf.SetAtomPosition(i, Point3D(*map(float, x)))
    out.RemoveAllConformers()
    out.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(out)
    out.RemoveAllConformers()
    for a in out.GetAtoms():                                                  # the =O and the O- of a phosphonate are alike, so its P is no centre
        if a.GetAtomicNum() in (15, 16) and sum(b.GetOtherAtom(a).GetAtomicNum() == 8 and (b.GetBondTypeAsDouble() == 2 or b.GetOtherAtom(a).GetFormalCharge() < 0)
                                                for b in a.GetBonds()) > 1:
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return out


def _same_isomer(m: X.Molecule, shape: np.ndarray) -> bool:
    from rdkit import Chem

    mol = X._structure(m.name, m.smiles)
    a, b = (Chem.MolToSmiles(Chem.RemoveHs(_isomer(mol, x))) for x in (m.positions, shape))
    return a == b


def _embedded(mol, at: dict[int, np.ndarray], seed: int) -> list[np.ndarray]:
    """Shapes of ``mol`` with the atoms ``at`` in their places and the others wherever the bonds let them be. None when that cannot be, such as a
    stereocentre of the other hand."""
    from rdkit import rdBase
    from rdkit.Chem import rdDistGeom
    from rdkit.Geometry import Point3D

    p = rdDistGeom.ETKDGv3()
    p.randomSeed, p.useRandomCoords, p.maxIterations = seed, True, 20
    p.SetCoordMap({i: Point3D(*map(float, x)) for i, x in at.items()})
    quiet = rdBase.BlockLogs()
    try:
        made = list(rdDistGeom.EmbedMultipleConfs(mol, CONFORMERS, p))
    except RuntimeError:                                                      # RDKit's minimizer gives up on places that contradict each other
        return []
    finally:
        del quiet
    there = np.array(list(at.values()))
    shapes = [_on(mol.GetConformer(i).GetPositions(), at) for i in made]
    return [x for x in shapes if np.sqrt(((x[list(at)] - there) ** 2).sum(1).mean()) < IN_PLACE_A]


def _ways(mol, old, piece) -> list[list[dict[int, int]]]:
    """Every way to put the atoms of ``mol`` on those of its relative ``old``. The next CF2 of a chain can go on from each of the three F of a
    CF3, and the ethyl group of an ammonium can take the place of each of four methyl groups. Two that differ only by atoms of ``mol`` that are
    alike are one way, and it comes with its labellings, each as {atom of mol: atom of old}: a ring lies on a ring in two, one the mirror
    image of the other, and a molecule with stereocentres fits only one of them."""
    from rdkit import Chem

    alike = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    inner = {a.GetIdx() for a in mol.GetAtoms() if sum(x.GetAtomicNum() > 1 for x in a.GetNeighbors()) > 1}       # to swap the two F of a CF2 is nothing new
    out: dict[tuple, dict[tuple, dict[int, int]]] = {}
    for mine in mol.GetSubstructMatches(piece):
        for theirs in (*old.GetSubstructMatches(piece), *old.GetSubstructMatches(piece, uniquify=False, maxMatches=2000)):
            on = dict(zip(mine, theirs, strict=True))
            way = tuple(sorted((alike[i], j) for i, j in on.items()))
            if way not in out and len(out) == WAYS:
                continue
            labellings = out.setdefault(way, {})
            if len(labellings) < LABELLINGS:
                labellings.setdefault(tuple(sorted((i, j) for i, j in on.items() if i in inner)), on)
    return [list(x.values()) for x in out.values()]


def overlay(m: X.Molecule, other: str, piece: str, sides: Sequence[tuple[np.ndarray, np.ndarray]], near: Sequence[int], seed: int = 42,
            stiff: bool = False, should_stop=None) -> list[tuple[int, np.ndarray]]:
    """Positions of ``m`` in the place of its relative ``other`` (a SMILES), one for every way (``_ways``) that works. ``piece`` is what the two
    have in common (``common``). ``sides`` are the places that can be taken, each as (the relative's atoms, the atoms of the molecule beside it,
    whose numbers are ``near``): a pose and its mirror image. Returned as (which side, positions). Those that leave none of the relative's
    places empty come first, then those that overlap least with themselves and the molecule beside them. ``stiff`` lays the shape of ``m`` over
    as it is, on the side where it fits best."""
    from rdkit import Chem

    from . import optimize

    mol, old = X._structure(m.name, m.smiles), X._structure("", other)
    ways = _ways(mol, old, Chem.MolFromSmarts(piece))
    mol = _isomer(mol, m.positions)
    r = X._radii(m.numbers)
    reach = 0.95 * (r[:, None] + X._radii(near)[None, :])
    itself = np.where(np.triu(Chem.GetDistanceMatrix(mol) > 2), 0.75 * (r[:, None] + r[None, :]), 0.0)       # atoms three bonds apart and more
    heavy, theirs = ([a.GetIdx() for a in x.GetAtoms() if a.GetAtomicNum() > 1] for x in (mol, old))

    def apart(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        return np.linalg.norm(x[:, None] - y[None], axis=-1)

    def hydrogens(of, i: int) -> list[int]:
        return [a.GetIdx() for a in of.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]

    def misfit(x: np.ndarray, way: dict[int, int], places: np.ndarray, beside: np.ndarray) -> tuple[int, float]:
        """(places left empty, Å of overlap and of O-H and N-H that point elsewhere)."""
        overlap = sum(float(np.maximum(far - apart(x, y), 0.0).sum()) for far, y in ((reach, beside), (itself, x)))
        for i, j in way.items():
            h, g = hydrogens(mol, i), hydrogens(old, j)
            if h and g and m.numbers[i] != 6:
                overlap += float(apart(places[g], x[h]).min(1).sum())
        return int((apart(places[theirs], x[heavy]).min(1) > EMPTY_A).sum()), overlap

    def put(way: list[dict[int, int]]) -> list[tuple[tuple[int, float], int, np.ndarray]]:
        for side, (places, beside) in enumerate(sides):
            for on in way:
                if should_stop is not None and should_stop():
                    raise optimize.Cancelled()
                at = {i: places[j] for i, j in on.items()}
                with_h = dict(at)
                for i, j in on.items():
                    h, g = hydrogens(mol, i), hydrogens(old, j)
                    if len(h) == len(g):
                        with_h.update({x: places[y] for x, y in zip(h, g, strict=True)})
                # RDKit often fails with the hydrogens of a relaxed structure in their places too, and then the other atoms have to do
                if shapes := _embedded(mol, with_h, seed) or (_embedded(mol, at, seed) if len(at) < len(with_h) else []):
                    return [(misfit(x, on, places, beside), side, x) for x in shapes]
        return []

    def put_stiff(way: list[dict[int, int]]) -> list[tuple[tuple[int, float], int, np.ndarray]]:
        fits = []
        for side, (places, beside) in enumerate(sides):
            for on in way:
                x = _on(m.positions, {i: places[j] for i, j in on.items()})
                fits.append((float(((x[list(on)] - places[list(on.values())]) ** 2).sum()), side, x, on, places, beside))
        _off, side, x, on, places, beside = min(fits, key=lambda f: f[0])
        return [(misfit(x, on, places, beside), side, x)]

    best = [min(made, key=lambda c: c[0]) for way in ways if (made := (put_stiff if stiff else put)(way))]
    return [(side, x) for _misfit, side, x in sorted(best, key=lambda c: c[0])]


def laid_in(b: X.Binding, c: X.Binding, piece: str, seed: int = 42, should_stop=None) -> list[list[np.ndarray]]:
    """Start geometries of the pair ``b`` in each pose of its neighbour ``c``, the best fitting ones first. Both molecules stay the isomers
    that ``b`` was computed with, or the check would compare two compounds. The mirror image of a pose is as good as the pose, so it is used
    where that puts a stereocentre right."""
    k = c.n_host
    guests = c.host_smiles == b.host_smiles                                   # the guests are related and the host is the same
    stays, m, other = (*b.alone, c.guest_smiles) if guests else (*b.alone[::-1], c.host_smiles)
    out = []
    for p in c.poses:
        halves = [(q[:k], q[k:]) for q in (p.positions, p.positions * [-1.0, 1.0, 1.0])]
        sides = [(q[1], q[0]) if guests else q for q in halves if _same_isomer(stays, q[0] if guests else q[1])]
        starts = next((x for stiff in (False, True) if sides and (x := overlay(m, other, piece, sides, stays.numbers, seed, stiff, should_stop))), [])
        out.append([np.vstack([sides[side][1], x] if guests else [x, sides[side][1]]) for side, x in starts])
    return out


# ------------------------------------------------------------------------------------------------- the check
def _alike(b: X.Binding) -> np.ndarray:
    """A number for every atom of the pair. Those that are bound to the same have the same, whatever the order of the bonds: the two O of a
    carboxylate, and every seventh part of a β-cyclodextrin."""
    near: list[list[int]] = [[] for _z in b.numbers]
    for i, j in b.bonds:
        near[i].append(j)
        near[j].append(i)
    kind = list(b.numbers)
    while True:
        wider = [(kind[i], *sorted(kind[j] for j in js)) for i, js in enumerate(near)]
        rank = {x: n for n, x in enumerate(sorted(set(wider)))}
        if len(rank) == len(set(kind)):
            return np.array(kind)
        kind = [rank[x] for x in wider]


def _same(a: tuple[float, np.ndarray], b: tuple[float, np.ndarray], alike: np.ndarray, n_host: int) -> bool:
    """Whether two poses (search energy in eV, positions) are one. The energies may differ by more than in ``binding.distinct``, because one of
    the two has been relaxed further since. So the distances are compared kind by kind (``_alike``): all together they hardly tell a guest in
    a cyclodextrin from the same one turned round."""
    kinds = (alike[:n_host, None] * (int(alike.max()) + 1) + alike[None, n_host:]).ravel()
    d, e = (x[np.lexsort((x, kinds))] for x in (np.linalg.norm(p[:n_host, None] - p[None, n_host:], axis=-1).ravel() for _e, p in (a, b)))
    return abs(a[0] - b[0]) * X.KCAL_PER_EV < X.RESEED_KCAL and float(np.abs(d - e).mean()) < X.SAME_A


def check(b: X.Binding, near: Sequence[tuple[X.Binding, str]], s: X.Setup, should_stop=None) -> None:
    """Try ``b`` in the poses of ``near`` (from ``neighbours``) and set ``b.missed`` if one of them is better than its own. ``b``'s numbers stay.
    A calculation that fails does not stop the others and is raised at the end; ``b.tried_in``, the relatives, then stays empty."""
    host, guest = b.alone
    n = b.n_host
    b.missed, b.tried_in = None, []
    per_pose = [(c, starts) for c, piece in near for starts in laid_in(b, c, piece, s.seed, should_stop)]
    rounds = [(c, starts[i]) for i in range(max((len(x) for _c, x in per_pose), default=0)) for c, starts in per_pose if i < len(starts)]
    found: list[tuple[float, np.ndarray, X.Binding]] = []
    lenders = []
    best = failed = None
    for c, _piece in near:
        mine = [q for of, q in rounds[:s.keep] if of is c]
        try:
            whole = X._poses(b.numbers, mine, sum(b.charges), b.bonds, n, s, should_stop)[0] if mine else []
        except (ValueError, RuntimeError) as exc:
            failed = exc
            continue
        if whole:
            lenders.append(_lender(b, c))
        found += [(e, p, c) for e, p in whole]
    own, alike = [(p.search_ev, p.positions) for p in b.poses], _alike(b)
    new: list[tuple[float, np.ndarray, X.Binding]] = []
    for x in sorted(found, key=lambda x: x[0]):
        if not any(_same(x[:2], y[:2], alike, n) for y in (*own, *new)):
            new.append(x)
    low = min(x[0] for x in (*own, *new))
    good = [x for x in new if (x[0] - low) * X.KCAL_PER_EV <= X.WINDOW_KCAL][:s.refine]
    for e, start, c in good:
        try:
            p = X._refined(host, guest, start, e, s, should_stop, [])
        except (ValueError, RuntimeError) as exc:
            failed = exc
            continue
        if p is not None and (best is None or p.total_kcal < best[0].total_kcal):
            best = (p, c)
    if best is not None and (lower := b.best.total_kcal - best[0].total_kcal) > MISSED_KCAL:
        b.set_against_alone(best[0])
        missed = X.Missed(_lender(b, best[1]), b.guest if best[1].host_smiles == b.host_smiles else b.host, lower, best[0], twice=host is guest)
        gains = []
        for m, part in ((host, slice(0, n)), (guest, slice(n, None))):
            try:
                gains.append((m.name, _alone_gains(m, best[0].positions[part], s, should_stop)))
            except (ValueError, RuntimeError) as exc:
                failed = exc
        whole = len(gains) == 2
        if missed.twice:                                                      # a molecule with itself: a better shape is one for both
            gains = sorted(gains, key=lambda x: -x[1])[:1]
        missed.alone = [x for x in gains if x[1] >= TOLD_KCAL]
        missed.alone_kcal = (2 if missed.twice else 1) * sum(x for _name, x in gains)
        if not whole:
            b.notes.append(missed.unclear)
        elif abs(missed.change_kcal) > MISSED_KCAL:
            b.missed = missed
        else:
            b.notes.append(missed.explained)
    if failed is not None:
        raise failed
    if best is not None or not good:                                          # else no new pose kept its bonds and nothing was compared
        b.tried_in = lenders


def _alone_gains(m: X.Molecule, shape: np.ndarray, s: X.Setup, should_stop) -> float:
    """By how many kcal/mol the molecule alone would come down if it took this shape, relaxed. It does not take it."""
    if len(m.numbers) < 3:
        return 0.0
    cut = [x for x in X._relax_all(m.numbers, [shape], m.charge, "xtb-gfn2", 0.03, s, should_stop) if not X.changed(m.numbers, x[1], m.bonds)]
    return X._adopt(replace(m, passed=list(m.passed)), cut, "", s, should_stop)


def _lender(b: X.Binding, c: X.Binding) -> str:
    return c.guest if c.host_smiles == b.host_smiles else c.host
