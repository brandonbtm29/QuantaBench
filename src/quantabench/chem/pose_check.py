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
4. A better pose can owe something to a better shape of a molecule, which would have helped the molecule alone too. How much is told with
   the warning, because ΔG would gain only the rest.

If one of them ends more than ``MISSED_KCAL`` below the best pose of the pair's own search, that search failed, and the result says so
(``Binding.missed``, ``Binding.warning``). **Nothing else changes:** no number, no pose, no molecule alone. The other way round proves
little: a relative whose own search failed in the same way has no better pose to lend.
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
CONFORMERS = 20                                                 # embeddings a placement is chosen from
IN_PLACE_A = 0.3                                                # how far the common atoms may be from their places, root mean square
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


def _ways(mol, old, piece) -> list[dict[int, int]]:
    """Every way to put the atoms of ``mol`` on those of its relative ``old``, as {atom of mol: atom of old}. The next CF2 of a chain can go on
    from each of the three F of a CF3, and the ethyl group of an ammonium can take the place of each of four methyl groups. Two ways that
    differ only by atoms of ``mol`` that are alike are one."""
    from rdkit import Chem

    alike = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    out: dict[tuple, dict[int, int]] = {}
    for mine in mol.GetSubstructMatches(piece):
        for theirs in (*old.GetSubstructMatches(piece), *old.GetSubstructMatches(piece, uniquify=False, maxMatches=2000)):
            out.setdefault(tuple(sorted((alike[i], j) for i, j in zip(mine, theirs, strict=True))), dict(zip(mine, theirs, strict=True)))
            if len(out) == WAYS:
                return list(out.values())
    return list(out.values())


def overlay(m: X.Molecule, other: str, piece: str, places: np.ndarray, near: tuple[Sequence[int], np.ndarray], seed: int = 42,
            stiff: bool = False) -> list[np.ndarray]:
    """Positions of ``m`` in the place of its relative ``other`` (a SMILES), whose atoms are at ``places``. ``piece`` is what the two have in
    common (``common``). There is one for every way (``_ways``) that works. The one that overlaps least with itself and with ``near`` (the
    numbers and positions of the molecule beside it) comes first. ``stiff`` lays the shape of ``m`` over as it is."""
    from rdkit import Chem

    mol, old = X._structure(m.name, m.smiles), X._structure("", other)
    ways = _ways(mol, old, Chem.MolFromSmarts(piece))
    mol = _isomer(mol, m.positions)
    r = X._radii(m.numbers)
    reach = 0.95 * (r[:, None] + X._radii(near[0])[None, :])
    itself = np.where(np.triu(Chem.GetDistanceMatrix(mol) > 2), 0.75 * (r[:, None] + r[None, :]), 0.0)       # atoms three bonds apart and more

    def hydrogens(of, i: int) -> list[int]:
        return [a.GetIdx() for a in of.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]

    def overlap(x: np.ndarray) -> float:
        return sum(float(np.maximum(far - np.linalg.norm(x[:, None] - y[None], axis=-1), 0.0).sum()) for far, y in ((reach, near[1]), (itself, x)))

    out = []
    for way in ways:
        at = {i: places[j] for i, j in way.items()}
        if stiff:
            shapes = [_on(m.positions, at)]
        else:
            for i, j in way.items():                                          # an O-H or N-H keeps its direction
                h, g = hydrogens(mol, i), hydrogens(old, j)
                if len(h) == len(g):
                    at.update({x: places[y] for x, y in zip(h, g, strict=True)})
            shapes = _embedded(mol, at, seed)
        if shapes:
            out.append(min(((overlap(x), k, x) for k, x in enumerate(shapes)), key=lambda t: t[:2]))
    return [x for _o, _k, x in sorted(out, key=lambda t: t[0])]


def laid_in(b: X.Binding, c: X.Binding, piece: str, seed: int = 42) -> list[list[np.ndarray]]:
    """Start geometries of the pair ``b`` in each pose of its neighbour ``c``, those with the least overlap first. Both molecules stay the isomers
    that ``b`` was computed with, or the check would compare two compounds. The mirror image of a pose is as good as the pose, so it is used
    where that puts a stereocentre right."""
    k = c.n_host
    guests = c.host_smiles == b.host_smiles                                   # the guests are related and the host is the same
    stays, m, other = (*b.alone, c.guest_smiles) if guests else (*b.alone[::-1], c.host_smiles)

    def lay(shape: np.ndarray, stiff: bool) -> list[np.ndarray]:
        host, guest = shape[:k], shape[k:]
        its, places = (host, guest) if guests else (guest, host)
        return [np.vstack([its, x] if guests else [x, its]) for x in overlay(m, other, piece, places, (stays.numbers, its), seed, stiff)]

    out = []
    for p in c.poses:
        sides = [x for x in (p.positions, p.positions * [-1.0, 1.0, 1.0]) if _same_isomer(stays, x[:k] if guests else x[k:])]
        out.append(next((starts for stiff in (False, True) for x in sides if (starts := lay(x, stiff))), []))
    return out


# ------------------------------------------------------------------------------------------------- the check
def _same(a: tuple[float, np.ndarray], b: tuple[float, np.ndarray], n_host: int) -> bool:
    """Whether two poses (search energy in eV, positions) are one. The energies may differ by more than in ``binding.distinct``, because one of
    the two has been relaxed further since."""
    d, e = (np.sort(np.linalg.norm(p[:n_host, None] - p[None, n_host:], axis=-1).ravel()) for _e, p in (a, b))
    return abs(a[0] - b[0]) * X.KCAL_PER_EV < X.RESEED_KCAL and float(np.abs(d - e).mean()) < X.SAME_A


def check(b: X.Binding, near: Sequence[tuple[X.Binding, str]], s: X.Setup, should_stop=None) -> None:
    """Try ``b`` in the poses of ``near`` (from ``neighbours``) and set ``b.missed`` if one of them is better than its own. ``b``'s numbers stay.
    A calculation that fails does not stop the others and is raised at the end; ``b.tried_in``, the relatives, then stays empty."""
    host, guest = b.alone
    n = b.n_host
    b.missed, b.tried_in = None, []
    per_pose = [(c, starts) for c, piece in near for starts in laid_in(b, c, piece, s.seed)]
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
    own = [(p.search_ev, p.positions) for p in b.poses]
    new: list[tuple[float, np.ndarray, X.Binding]] = []
    for x in sorted(found, key=lambda x: x[0]):
        if not any(_same(x[:2], y[:2], n) for y in (*own, *new)):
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
        b.missed = X.Missed(_lender(b, best[1]), b.guest if best[1].host_smiles == b.host_smiles else b.host, lower, best[0])
        for m, part in ((host, slice(0, n)), (guest, slice(n, None))):
            try:
                gain = _alone_gains(m, best[0].positions[part], s, should_stop)
            except (ValueError, RuntimeError) as exc:
                failed = exc
                continue
            if gain > MISSED_KCAL:
                b.missed.alone.append((m.name, gain))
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
