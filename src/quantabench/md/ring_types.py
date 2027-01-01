"""Atom types of their own for the carbons and fluorines of perfluorinated rings (FF-1h).

Watkins & Jorgensen fitted their perfluoroalkyl parameters to linear chains, and ``oplsaa`` and ``oplsaa-pf`` use the
same numbers for the CF2 and CF of a ring (opls_962, opls_963) and for the F on them (opls_965). A refit of rings must not move the
chains, so the ring's atoms can have names of their own:

* ``ring6_C``: every carbon of a perfluorinated ring of six. One type for its CF2 and CF, as W&J give both the same numbers.
* ``ring6_F``: the F on these carbons.
* ``ring5_C``, ``ring5_F`` and so on for other ring sizes. An atom in two rings belongs to the smaller one.

The types have the numbers of the types they replace, and charges, bonds, angles and torsions are not touched: typing and energies
are the same until an overrides file gives a ring type another value. Nothing has these types unless it asks for them:

* an overrides file that names one (``"lj": {"ring6_C": {"epsilon": 0.060}}``, ``TypedMolecule.apply_overrides``);
* ``md ff-gradients``, ``ff-reweight``, ``ff-step`` and ``ff-surrogate``, for finished runs as well (``--ring-types``, or a parameter such
  as ``epsilon:ring6_C``): the frames are the same, only the sums are kept apart.

A ring counts when all of its atoms are carbons with a W&J type (opls_961 to opls_964). A ring keeps the types it has with an O, N, CH2 or
C=C in it, with a carbon that has no F (two CF3 on it, or shared by two rings in a spiro compound), or with an ether O on it where the carbon
is ``oplsaa-pf``'s pfpe_141. So does a group on a ring: the CF3 of perfluoromethylcyclohexane is a chain's.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import replace
from typing import TYPE_CHECKING

from . import oplsaa as O

if TYPE_CHECKING:
    from .forcefield import TypedMolecule

FLUORINE = "opls_965"
_NAME = re.compile(r"ring[0-9]+_[CF]")


def is_ring_type(name: str) -> bool:
    return bool(_NAME.fullmatch(str(name)))


def plain(name: str) -> str:
    """The published type with the same numbers (``ring6_C``: opls_962); any other name unchanged."""
    return (FLUORINE if name.endswith("F") else "opls_962") if is_ring_type(name) else name


def named(overrides: Mapping) -> bool:
    """Whether an overrides file gives a ring type a value of its own."""
    charges = overrides.get("charges")
    charges = charges if isinstance(charges, Mapping) else {}
    return any(is_ring_type(t) for t in (*(overrides.get("lj") or ()), *(charges.get("types") or ()), charges.get("balance")))


def asked(names: Iterable[str]) -> bool:
    """Whether a parameter's name or pattern (``epsilon:ring6_C``, ``sigma:ring*_F=2.96``, ``*ring6_C``) means a ring type."""
    return any("ring" in str(n).partition("=")[0] for n in names)


def ring_sizes(types: Sequence[str], bonds: Iterable[Sequence]) -> dict[int, int]:
    """{atom: size of the smallest ring it is in}, for rings made of W&J's perfluoroalkyl carbons alone."""
    nb: dict[int, list[int]] = {i: [] for i, t in enumerate(types) if t in O.PERFLUORO_CARBONS}
    for i, j, *_ in bonds:
        if i in nb and j in nb:
            nb[i].append(j)
            nb[j].append(i)
    out = {}
    for i in nb:
        found = [n for a in nb[i] if (n := _path(nb, a, i))]
        if found:
            out[i] = min(found) + 1
    return out


def _path(nb: Mapping[int, Sequence[int]], start: int, end: int) -> int:
    """Bonds on the shortest way from ``start`` to its neighbour ``end`` that is not the bond between them; 0 without one."""
    seen, front, n = {start}, [start], 0
    while front:
        n += 1
        step = []
        for a in front:
            for b in nb[a]:
                if b == end and a != start:
                    return n
                if b not in seen and b != end:
                    seen.add(b)
                    step.append(b)
        front = step
    return 0


def has(tm: TypedMolecule) -> bool:
    return any(is_ring_type(t) for t in tm.atom_types)


def split(tm: TypedMolecule) -> int:
    """Give the atoms of ``tm``'s perfluorinated rings their own types, in place, with the numbers they have. Returns how many atoms
    that were: 0 without such a ring, and for a molecule that has the types already."""
    sizes = ring_sizes(tm.atom_types, tm.bonds)
    new = {i: f"ring{n}_C" for i, n in sizes.items()}
    for i, j, *_ in tm.bonds:
        for c, f in ((i, j), (j, i)):
            if c in sizes and tm.atom_types[f] == FLUORINE:
                new[f] = f"ring{sizes[c]}_F"
    if not new:
        return 0
    members: dict[str, list[str]] = {}
    for i in sorted(new):
        olds = members.setdefault(new[i], [])
        if tm.atom_types[i] not in olds:
            olds.append(tm.atom_types[i])
    made = {}
    for name, olds in members.items():
        lj = [tm.lj_types[t] for t in olds]
        if len({(x.epsilon, x.sigma) for x in lj}) > 1:
            raise ValueError(f"the atoms of {name} have different Lennard-Jones values ({', '.join(olds)}): one type cannot stand for them")
        what = f"{'C' if name.endswith('C') else 'F on a C'} of a perfluorinated ring of {name[4:-2]}, a type of its own"
        made[name] = replace(lj[0], name=name, source=f"{what} with the numbers of {', '.join(olds)}: {lj[0].source}")
    tm.atom_types = [new.get(i, t) for i, t in enumerate(tm.atom_types)]
    tm.lj_types = {t: made.get(t) or tm.lj_types[t] for t in dict.fromkeys(tm.atom_types)}
    _carry_overrides(tm, members)
    tm.options["ring_types"] = {t: tm.atom_types.count(t) for t in members}
    tm.notes.append("the perfluorinated ring has atom types of its own: " + ", ".join(
        f"{t} ({tm.atom_types.count(t)} atoms, until now {' and '.join(olds)})" for t, olds in members.items()))
    return len(new)


def _carry_overrides(tm: TypedMolecule, members: Mapping[str, Sequence[str]]) -> None:
    """A Lennard-Jones value that was overridden stays one under the new name; a type that no atom has any more is forgotten."""
    for name, olds in members.items():
        if rec := next((tm.overrides[t] for t in olds if t in tm.overrides), None):
            tm.overrides[name] = dict(rec)
    gone = {t for olds in members.values() for t in olds} - set(tm.atom_types)
    tm.overrides = {k: v for k, v in tm.overrides.items() if k not in gone}
    over = tm.options.get("overridden")
    if over and over.get("lj"):
        lj = {*over["lj"], *(n for n, olds in members.items() if set(olds) & set(over["lj"]))} - gone
        tm.options["overridden"] = {**over, "lj": sorted(lj)}


def lines(tm: TypedMolecule) -> list[str]:
    """A line for the README and the command line on the ring's types; empty without them."""
    n = (tm.options or {}).get("ring_types") or {}
    return [f"Ring types: {', '.join(f'{t} ({k} atoms)' for t, k in n.items())}: the perfluorinated ring has Lennard-Jones types of its own "
            "(docs/FORCEFIELDS.md)."] if n else []
