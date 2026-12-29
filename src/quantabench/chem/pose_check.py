"""Did the pose search of a pair miss a better pose? (BIND-1i)

Two molecules that are nearly alike sit in nearly the same place on the same host. So when ``binding.screen`` has computed a pair and one
with a related molecule in it, the best poses of the relative are a test of the pair's own search:

1. ``neighbours``: up to ``NEIGHBOURS`` pairs that have one molecule in common with this one, while the other is related: the same charge,
   and at least two thirds of the heavy atoms of the larger one in a common piece (``common``). PFHxA has PFPeA and PFHpA.
2. ``laid_in``: this pair's molecule is laid into the refined poses of the relative. The atoms they share go where the relative has them,
   the rest is embedded around them, away from the other molecule.
3. ``check``: as many of these starts as a pair has (``Setup.keep``) are relaxed with GFN2-xTB. What comes back to a pose of the pair's own
   is no news. The lowest ``Setup.refine`` of the others get the full free energy, as the pair's own poses did.

If one of them ends more than ``MISSED_KCAL`` below the best pose of the pair's own search, that search failed, and the result says so
(``Binding.missed``, ``Binding.warning``). **Nothing else changes:** no number, no pose, no molecule alone. The other way round proves
little: a relative whose own search failed in the same way has no better pose to lend.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from functools import lru_cache

import numpy as np

from . import binding as X

NEIGHBOURS = 2                                                  # relatives whose poses are tried: one CF2 shorter and one longer, in a series
MISSED_KCAL = X.RESEED_KCAL                                     # a pose this much lower is a missed one; less is within what two relaxations differ by
CONFORMERS = 20                                                 # embeddings a placement is chosen from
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
    """The largest share that ``common`` could give, from the elements alone; 0 for molecules that cannot be related."""
    x, y = _elements(a), _elements(b)
    if x is None or y is None or x[0] != y[0]:
        return 0.0
    return sum((x[1] & y[1]).values()) / max(x[1].total(), y[1].total(), 1)


@lru_cache(maxsize=4096)
def common(a: str, b: str) -> tuple[float, str] | None:
    """(the share of the larger molecule's heavy atoms that both have in one piece, that piece as SMARTS); None for two that are not related."""
    from rdkit.Chem import rdFMCS

    if 3 * _at_most(a, b) < 2 - 1e-9:
        return None
    mols = [_heavy(a), _heavy(b)]
    found = rdFMCS.FindMCS(mols, timeout=MCS_TIMEOUT_S, ringMatchesRingOnly=True, completeRingsOnly=True)
    wide = max(m.GetNumAtoms() for m in mols)
    if found.canceled or found.numAtoms < 3 or 3 * found.numAtoms < 2 * wide:      # fewer than three atoms do not say how it is turned
        return None
    return found.numAtoms / wide, found.smartsString


def neighbours(b: X.Binding, others: Sequence[X.Binding]) -> list[X.Binding]:
    """The pairs of ``others`` whose poses ``b`` can be tried in, the most alike first. Of a pair that is there twice, the later one."""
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
    out: list[tuple[float, X.Binding]] = []
    for most, two, c in sorted(maybe, key=lambda x: -x[0]):
        if len(out) >= NEIGHBOURS and most <= out[NEIGHBOURS - 1][0]:             # nobody further down can be more alike
            break
        if (found := common(*two)) is not None:
            out = sorted([*out, (found[0], c)], key=lambda x: -x[0])
    return [c for _share, c in out[:NEIGHBOURS]]


# ------------------------------------------------------------------------------------------------- one molecule in another's place
def _on(shape: np.ndarray, at: dict[int, np.ndarray]) -> np.ndarray:
    """``shape`` moved and turned so that its atoms lie on the places ``at`` as well as they can."""
    from scipy.spatial.transform import Rotation

    a, b = shape[list(at)], np.array(list(at.values()))
    return Rotation.align_vectors(b - b.mean(0), a - a.mean(0))[0].apply(shape - a.mean(0)) + b.mean(0)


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
    return [_on(mol.GetConformer(i).GetPositions(), at) for i in made]


def overlay(m: X.Molecule, other: str, places: np.ndarray, near: tuple[Sequence[int], np.ndarray], seed: int = 42) -> list[np.ndarray]:
    """Positions of ``m`` in the place of its relative ``other`` (a SMILES), whose atoms are at ``places``. One for every way to say which of
    the relative's atoms are the common ones: the next CF2 of a chain can go on from each of the three F of a CF3. The one that overlaps least with
    itself and with ``near`` (the numbers and positions of the molecule beside it) comes first."""
    from rdkit import Chem

    piece = Chem.MolFromSmarts(common(m.smiles, other)[1])
    mol, old = X._structure(m.name, m.smiles), X._structure("", other)
    mine = mol.GetSubstructMatch(piece)
    r = X._radii(m.numbers)
    reach = 0.95 * (r[:, None] + X._radii(near[0])[None, :])
    itself = np.where(np.triu(Chem.GetDistanceMatrix(mol) > 2), 0.75 * (r[:, None] + r[None, :]), 0.0)       # atoms three bonds apart and more

    def hydrogens(of, i: int) -> list[int]:
        return [a.GetIdx() for a in of.GetAtomWithIdx(i).GetNeighbors() if a.GetAtomicNum() == 1]

    def overlap(x: np.ndarray) -> float:
        return sum(float(np.maximum(far - np.linalg.norm(x[:, None] - y[None], axis=-1), 0.0).sum()) for far, y in ((reach, near[1]), (itself, x)))

    out = []
    for theirs in old.GetSubstructMatches(piece):
        at = {i: places[j] for i, j in zip(mine, theirs, strict=True)}
        for i, j in zip(mine, theirs, strict=True):                           # an O-H or N-H keeps its direction
            h, g = hydrogens(mol, i), hydrogens(old, j)
            if len(h) == len(g):
                at.update({x: places[y] for x, y in zip(h, g, strict=True)})
        shapes = _embedded(mol, at, seed) or [_on(m.positions, {i: at[i] for i in mine})]
        out.append(min(((overlap(x), k, x) for k, x in enumerate(shapes)), key=lambda t: t[:2]))
    return [x for _o, _k, x in sorted(out, key=lambda t: t[0])]


def laid_in(b: X.Binding, c: X.Binding, seed: int = 42) -> list[list[np.ndarray]]:
    """Start geometries of the pair ``b`` in each pose of its neighbour ``c``, those with the least overlap first."""
    n, k = b.n_host, c.n_host
    out = []
    for p in c.poses:
        host, guest = p.positions[:k], p.positions[k:]
        if c.host_smiles == b.host_smiles:
            out.append([np.vstack([host, x]) for x in overlay(b.alone[1], c.guest_smiles, guest, (b.numbers[:n], host), seed)])
        else:
            out.append([np.vstack([x, guest]) for x in overlay(b.alone[0], c.host_smiles, host, (b.numbers[n:], guest), seed)])
    return out


# ------------------------------------------------------------------------------------------------- the check
def _same(a: tuple[float, np.ndarray], b: tuple[float, np.ndarray], n_host: int) -> bool:
    """Whether two poses (search energy in eV, positions) are one. The energies may differ by more than in ``binding.distinct``, because one of
    the two has been relaxed further since."""
    d, e = (np.sort(np.linalg.norm(p[:n_host, None] - p[None, n_host:], axis=-1).ravel()) for _e, p in (a, b))
    return abs(a[0] - b[0]) * X.KCAL_PER_EV < X.RESEED_KCAL and float(np.abs(d - e).mean()) < X.SAME_A


def check(b: X.Binding, near: Sequence[X.Binding], s: X.Setup, should_stop=None) -> None:
    """Try ``b`` in the poses of ``near`` and set ``b.missed`` if one of them is better than its own (``b.tried_in`` names the relatives). ``b``'s
    numbers stay."""
    host, guest = b.alone
    n = b.n_host
    b.missed, b.tried_in = None, []
    per_pose = [(c, starts) for c in near for starts in laid_in(b, c, s.seed)]
    rounds = [(c, starts[i]) for i in range(max((len(x) for _c, x in per_pose), default=0)) for c, starts in per_pose if i < len(starts)]
    found: list[tuple[float, np.ndarray, X.Binding]] = []
    for c in near:
        mine = [q for of, q in rounds[:s.keep] if of is c]
        whole = X._poses(b.numbers, mine, sum(b.charges), b.bonds, n, s, should_stop)[0] if mine else []
        if whole:
            b.tried_in.append(_lender(b, c))
        found += [(e, p, c) for e, p in whole]
    own = [(p.search_ev, p.positions) for p in b.poses]
    new: list[tuple[float, np.ndarray, X.Binding]] = []
    for x in sorted(found, key=lambda x: x[0]):
        if not any(_same(x[:2], y[:2], n) for y in (*own, *new)):
            new.append(x)
    low = min(x[0] for x in (*own, *new))
    best = None
    for e, start, c in [x for x in new if (x[0] - low) * X.KCAL_PER_EV <= X.WINDOW_KCAL][:s.refine]:
        p = X._refined(host, guest, start, e, s, should_stop, [])
        if p is not None and (best is None or p.total_kcal < best[0].total_kcal):
            best = (p, c)
    if best is not None and (lower := b.best.total_kcal - best[0].total_kcal) > MISSED_KCAL:
        b.set_against_alone(best[0])
        b.missed = X.Missed(_lender(b, best[1]), b.guest if best[1].host_smiles == b.host_smiles else b.host, lower, best[0])


def _lender(b: X.Binding, c: X.Binding) -> str:
    return c.guest if c.host_smiles == b.host_smiles else c.host
