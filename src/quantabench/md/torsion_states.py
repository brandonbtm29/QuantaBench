"""Backbone torsions of the molecules in a liquid, and whether they moved between the start and the end of a run
(CONF-CHECK-1, 2026-12-24).

Why: a liquid box starts from conformers of a gas-phase search. A torsion with a high barrier may never change state
in the nanoseconds of a run, and then the liquid keeps the start's conformers instead of its own populations. In two
finished builds of perfluorodibutyl ether the C-C-C-O torsions never changed state in 371 molecules over 13 ns at
298 K, and the two builds, which had started from different conformers, were different liquids with different
densities.

* ``backbone_torsions``: one torsion per central bond, over atoms that are not chain ends (a hydrogen, a fluorine and
  any other atom with one bond is an end), ring bonds left out.
* ``states``: each molecule's state of each torsion, by |angle|: cis below 30 degrees, gauche 30 to 120, trans above.
  At a branch (an isopropyl group, a ring atom) the bond has several such angles and the widest one counts, so a
  rotor with one chain anti to another reads trans whichever of its equal arms that is.
* ``compare``: start against end; ``folder_check`` does it for a run folder (``system.data`` against
  ``slab_final.data``, or ``bulk_final.data`` for a bulk liquid) and ``check_lines`` gives the report's lines.

The rule of the warning, per torsion (the same central bond in every molecule): the start had every molecule in one
state that is not trans and at least ``STUCK_SAME`` of them are still in it; or the start had a mix of states and fewer
than ``STUCK_CHANGED`` of the molecules changed theirs. A torsion that sits in trans from start to end does not warn: a
stiff torsion with one populated state looks the same. The check cannot tell that case from a trans start that is
stuck, so it is a warning about what it can see, not a proof of equilibrium. Ring puckers are not looked at.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

CIS, GAUCHE, TRANS = 0, 1, 2
STATE_NAMES = ("cis", "gauche", "trans")
CIS_BELOW = 30.0                      # degrees of |angle|
TRANS_ABOVE = 120.0
STUCK_SAME = 0.99                     # a non-trans start: this fraction still in the start's state warns
STUCK_CHANGED = 0.01                  # a mixed start: fewer than this fraction changed warns
#: the end structure of a run, first found: the slab's, else the bulk liquid's
END_FILES = ("slab_final.data", "bulk_final.data")


def _mol_dict(tm) -> Mapping:
    return tm if isinstance(tm, Mapping) else tm.to_dict()


def _ring_bonds(n: int, bonds: Sequence[tuple[int, int]]) -> set[tuple[int, int]]:
    """The bonds that are in a ring: their ends stay connected without them."""
    nb: dict[int, set[int]] = {i: set() for i in range(n)}
    for i, j in bonds:
        nb[i].add(j)
        nb[j].add(i)
    out = set()
    for i, j in bonds:
        seen, stack = {i}, [i]
        while stack:
            a = stack.pop()
            for b in nb[a]:
                if (a, b) in ((i, j), (j, i)) or b in seen:
                    continue
                seen.add(b)
                stack.append(b)
        if j in seen:
            out.add((min(i, j), max(i, j)))
    return out


def backbone_torsions(tm) -> list[tuple]:
    """(i, j, k, l, label, pairs) for every bond j-k that is not in a ring and whose two atoms each carry another
    atom that is not a chain end: one torsion per central bond, i and l the lowest-numbered such neighbours and
    ``pairs`` every (i, l) of them (more than one at a branch). ``label`` is the force field's name of the i-j-k-l
    dihedral where the molecule has one (``pfe OS-CF-CF-CF``), else the four atom types. ``tm``: a ``TypedMolecule``
    or its dict."""
    m = _mol_dict(tm)
    el = list(m.get("elements") or [])
    n = len(el)
    bonds = [(int(b[0]), int(b[1])) for b in m.get("bonds") or []]
    nb: dict[int, list[int]] = {i: [] for i in range(n)}
    for i, j in bonds:
        nb[i].append(j)
        nb[j].append(i)
    inner = {i for i in range(n) if len(nb[i]) >= 2 and el[i] != "H"}
    rings = _ring_bonds(n, bonds)
    labels = {}
    for d in m.get("dihedrals") or []:
        key = tuple(int(x) for x in d[:4])
        labels.setdefault(key, str(d[4]))
        labels.setdefault(key[::-1], str(d[4]))
    types = list(m.get("atom_types") or el)
    out = []
    for j, k in sorted((min(b), max(b)) for b in bonds):
        if (j, k) in rings or j not in inner or k not in inner:
            continue
        left = sorted(a for a in nb[j] if a != k and a in inner)
        right = sorted(a for a in nb[k] if a != j and a in inner)
        if not left or not right:
            continue
        i, l_ = left[0], right[0]
        label = labels.get((i, j, k, l_)) or "-".join(str(types[a]) for a in (i, j, k, l_))
        out.append((i, j, k, l_, label.split(":")[0], tuple((a, b) for a in left for b in right)))
    return out


def dihedral_angles(x: np.ndarray, box: Sequence[float] | None, quads: np.ndarray) -> np.ndarray:
    """Dihedral angles in degrees (-180 to 180) of the atom quadruples ``quads`` (rows of four indices into ``x``);
    with ``box`` the bond vectors take the nearest image, so wrapped coordinates do."""
    x = np.asarray(x, dtype=float)
    q = np.asarray(quads, dtype=int).reshape(-1, 4)
    b = [x[q[:, a + 1]] - x[q[:, a]] for a in range(3)]
    if box is not None:
        L = np.asarray(box, dtype=float)
        b = [v - L * np.round(v / L) for v in b]
    n1, n2 = np.cross(b[0], b[1]), np.cross(b[1], b[2])
    y = np.linalg.norm(b[1], axis=1) * np.einsum("ij,ij->i", b[0], n2)
    return np.degrees(np.arctan2(y, np.einsum("ij,ij->i", n1, n2)))


def state_of(angle_deg) -> np.ndarray:
    """cis (0), gauche (1) or trans (2) from |angle|."""
    a = np.abs(np.asarray(angle_deg, dtype=float))
    return np.where(a < CIS_BELOW, CIS, np.where(a < TRANS_ABOVE, GAUCHE, TRANS)).astype(int)


def states(x: np.ndarray, box: Sequence[float] | None, n_mol: int, n_atoms: int,
           torsions: Sequence[tuple]) -> np.ndarray:
    """(torsions, molecules) states of ``n_mol`` equal molecules of ``n_atoms`` stored one after another in ``x``."""
    return state_of(widest_angles(x, box, n_mol, n_atoms, torsions))


def widest_angles(x: np.ndarray, box: Sequence[float] | None, n_mol: int, n_atoms: int,
                  torsions: Sequence[tuple]) -> np.ndarray:
    """(torsions, molecules) dihedral angles in degrees: of each torsion's i-j-k-l, or at a branch the one of its
    ``pairs`` with the largest |angle| (signed)."""
    out = np.zeros((len(torsions), int(n_mol)))
    shift = np.arange(int(n_mol)) * int(n_atoms)
    for t, tor in enumerate(torsions):
        j, k = int(tor[1]), int(tor[2])
        pairs = tor[5] if len(tor) > 5 and tor[5] else ((tor[0], tor[3]),)
        ang = np.stack([dihedral_angles(x, box, np.array([a, j, k, b])[None, :] + shift[:, None]) for a, b in pairs])
        out[t] = ang[np.argmax(np.abs(ang), axis=0), np.arange(int(n_mol))]
    return out


def compare(start: np.ndarray, end: np.ndarray, torsions: Sequence[tuple]) -> list[dict]:
    """One row per torsion from the (torsions, molecules) states at the start and the end: the label and atoms, the
    fraction of molecules in each state at either time, the fraction that changed state, and ``stuck`` with ``why``
    (the module docstring's rule)."""
    rows = []
    for t, s0, s1 in zip(torsions, np.asarray(start), np.asarray(end)):
        n = len(s0)
        f0 = [float((s0 == k).mean()) for k in (CIS, GAUCHE, TRANS)]
        f1 = [float((s1 == k).mean()) for k in (CIS, GAUCHE, TRANS)]
        changed = float((s0 != s1).mean())
        top = int(np.argmax(f0))
        stuck, why = False, ""
        if max(f0) == 1.0:
            if top != TRANS and f1[top] >= STUCK_SAME:
                stuck = True
                why = (f"every molecule started {STATE_NAMES[top]} and {f1[top]:.1%} still are")
        elif changed < STUCK_CHANGED:
            stuck = True
            mix = ", ".join(f"{f:.0%} {STATE_NAMES[k]}" for k, f in enumerate(f0) if f > 0)
            why = f"the start was a mix ({mix}) and {changed:.1%} of the molecules changed state"
        rows.append({"label": t[4], "atoms": [int(a) + 1 for a in t[:4]], "molecules": int(n),
                     "start": dict(zip(STATE_NAMES, (round(f, 4) for f in f0))),
                     "end": dict(zip(STATE_NAMES, (round(f, 4) for f in f1))),
                     "changed": round(changed, 4), "stuck": stuck, "why": why})
    return rows


def _read_data(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """(positions sorted by atom id, box lengths) of a LAMMPS data file."""
    from .lammps import read_data_atoms

    box = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.split("#")[0].strip()
            for ax in ("x", "y", "z"):
                if s.endswith(f"{ax}lo {ax}hi"):
                    lo, hi = map(float, s.split()[:2])
                    box[ax] = hi - lo
            if s.startswith("Atoms"):
                break
    return read_data_atoms(path)["x"], np.array([box["x"], box["y"], box["z"]])


def folder_check(folder: str | Path) -> dict | None:
    """``compare`` for a run folder of one liquid: ``system.data`` against the first of ``END_FILES`` that is there.
    None when the folder has no end structure yet, no molecule record, or a molecule without backbone torsions."""
    folder = Path(folder)
    end = next((folder / n for n in END_FILES if (folder / n).is_file()), None)
    start = folder / "system.data"
    if end is None or not start.is_file():
        return None
    try:
        meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    mol = meta.get("molecule") or {}
    torsions = backbone_torsions(mol) if mol.get("elements") else []
    if not torsions:
        return None
    na = len(mol["elements"])
    x0, b0 = _read_data(start)
    x1, b1 = _read_data(end)
    if len(x0) != len(x1) or len(x0) % na:
        return None
    n = len(x0) // na
    rows = compare(states(x0, b0, n, na, torsions), states(x1, b1, n, na, torsions), torsions)
    return {"start": start.name, "end": end.name, "molecules": n, "torsions": rows,
            "stuck": [r["label"] for r in rows if r["stuck"]],
            "rule": {"cis_below_deg": CIS_BELOW, "trans_above_deg": TRANS_ABOVE, "same": STUCK_SAME,
                     "changed": STUCK_CHANGED}}


def check_lines(r: dict) -> list[dict]:
    """The report's check for ``folder_check``'s result: one line, a warning when a torsion looks stuck."""
    rows = r.get("torsions") or []
    stuck = [t for t in rows if t["stuck"]]
    name = "backbone torsions moved"
    if not stuck:
        moved = [t for t in rows if t["changed"] >= STUCK_CHANGED]
        detail = (f"{len(rows)} backbone torsion{'s' if len(rows) != 1 else ''} per molecule, {r['start']} against "
                  f"{r['end']}: {len(moved)} changed state in at least {STUCK_CHANGED:.0%} of the {r['molecules']} "
                  "molecules, the others started and stayed trans")
        return [{"check": name, "ok": True, "detail": detail}]
    parts = [f"{t['label']} (atoms {'-'.join(str(a) for a in t['atoms'])}): {t['why']}" for t in stuck]
    detail = (f"{len(stuck)} of {len(rows)} backbone torsions did not move between {r['start']} and {r['end']}: "
              + "; ".join(parts) + ". The run may not be at conformational equilibrium: the liquid keeps the "
              "conformers it started from, and another start can give another density and surface tension. Compare "
              "a build from other conformers (--conformers), or melt and cool (--anneal-temperature)")
    return [{"check": name, "ok": False, "warn": True, "detail": detail}]
