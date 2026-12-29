"""Build ``src/quantabench/chem/hosts.json``: α-, β- and γ-cyclodextrin with an open ring, for ``chem.binding``.

    python scripts/build_cyclodextrins.py [--tries 14] [--threads 4]            # needs the xtb program; a few hours
    python scripts/build_cyclodextrins.py --from-stored [--only beta-cyclodextrin]     # only the second search, from the rings in hosts.json
    python scripts/build_cyclodextrins.py --from-stored --also results.json            # and the rings in the poses of scripts/binding_benchmark.py

A conformer search finds collapsed rings only. Here the glycosidic oxygens are held on a circle while RDKit embeds the molecule, one glucose unit of each
of the best embeddings is copied round the ring by the molecule's own rotation, and the lowest of those (MMFF94) are relaxed with GFN-FF and then GFN2-xTB
in water. No measured coordinates are used.

The second search (``turned``, BIND-1f) then turns the hydroxyl groups and the CH2OH arms of all units together, through every combination of staggered angles.
On the rings stored before 2026-12-25 it finds shapes that are 16.1 (α) and 6.4 kcal/mol (β) lower. Turning each group of β by itself at random (29 tries) found
nothing lower. The lowest β ring known, 11.4 kcal/mol below the one stored before, is not among them: it came out of a pose with a guest (``--also``). Its arms
stand at 115 degrees, between the staggered angles, and GFN-FF moves it far away, so this search cannot find it.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

OUT = Path(__file__).resolve().parents[1] / "src" / "quantabench" / "chem" / "hosts.json"
#: glucose units and the radius of the glycosidic oxygens' circle in crystals (Å, two digits)
RINGS = {"alpha-cyclodextrin": (6, 4.25), "beta-cyclodextrin": (7, 5.03), "gamma-cyclodextrin": (8, 5.85)}


def smiles(n: int) -> str:
    """``n`` glucose units joined 1,4-α into a ring."""
    s = "OC[C@H]1O[C@@H]2O"
    for k in range(3, n + 2):
        s += f"[C@H]{k}[C@H](O)[C@@H](O)[C@@H](O"
    s += f"[C@H]1[C@H](O)[C@H]2O)O[C@@H]{n + 1}CO"
    for k in range(n, 2, -1):
        s += f")O[C@@H]{k}CO"
    return s


def _rotations(mol, bridges: list[int]) -> tuple[list[int], dict[int, list[int]]]:
    """(the bridging oxygens in order round the ring, {k: atom -> atom of the rotation by k units})."""
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6]

    def next_to(o: int, before: int | None) -> int:
        for c in mol.GetAtomWithIdx(o).GetNeighbors():
            ring = next(r for r in rings if c.GetIdx() in r)
            for other in bridges:
                if other not in (o, before) and any(x.GetIdx() in ring for x in mol.GetAtomWithIdx(other).GetNeighbors()):
                    return other
        raise ValueError("not a ring of glucose units")

    order = [bridges[0]]
    while len(order) < len(bridges):
        order.append(next_to(order[-1], order[-2] if len(order) > 1 else None))
    at = {o: i for i, o in enumerate(order)}
    hs = {a.GetIdx(): [x.GetIdx() for x in a.GetNeighbors() if x.GetAtomicNum() == 1] for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    heavy = Chem.RemoveHs(mol)
    out = {}
    for p in heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True):
        if (at[p[order[1]]] - at[p[order[0]]]) % len(order) == 1:                # a rotation and no turning over
            full = [0] * mol.GetNumAtoms()
            for i, j in enumerate(p):                                            # the heavy atoms come first and keep their numbers
                full[i] = j
                for a, b in zip(hs[i], hs[j], strict=True):
                    full[a] = b
            out[at[p[order[0]]]] = full
    return order, out


def _unit(mol, bridges: list[int], order: list[int]) -> list[int]:
    """The atoms of one glucose unit with one of its two bridging oxygens."""
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    ring = next(r for r in rings if any(c.GetIdx() in r for c in mol.GetAtomWithIdx(order[0]).GetNeighbors()))
    unit, stack = {*ring, order[0]}, list(ring)
    while stack:
        for x in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
            if x.GetIdx() not in unit and x.GetIdx() not in bridges:
                unit.add(x.GetIdx())
                stack.append(x.GetIdx())
    return sorted(unit)


def symmetric(n: int, radius: float, tries: int) -> list[tuple[float, object]]:
    """(MMFF94 energy, molecule) of rings whose units are all alike, lowest first."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles(n)))
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    bridges = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "O" and a.GetDegree() == 2 and all(x.GetSymbol() == "C" for x in a.GetNeighbors())
               and not any(a.GetIdx() in r for r in rings)]
    order, turns = _rotations(mol, bridges)
    unit = _unit(mol, bridges, order)
    circle = {o: Point3D(radius * math.cos(2 * math.pi * i / n), radius * math.sin(2 * math.pi * i / n), 0.0) for i, o in enumerate(order)}
    field = AllChem.MMFFGetMoleculeProperties(mol)
    first = []
    for seed in range(1, tries + 1):
        m = Chem.Mol(mol)
        if AllChem.EmbedMolecule(m, coordMap=circle, randomSeed=seed, useRandomCoords=True, maxAttempts=20) < 0:
            continue
        for hold in (True, False):
            ff = AllChem.MMFFGetMoleculeForceField(m, field)
            ff.Initialize()
            for o in bridges if hold else ():
                ff.MMFFAddPositionConstraint(o, 0.3, 20.0)
            ff.Minimize(maxIts=2000 if hold else 4000)
        first.append((ff.CalcEnergy(), m.GetConformer().GetPositions()))
    out = []
    for _e, x in sorted(first, key=lambda t: t[0])[:10]:
        middle = x[order].mean(0)
        y = (x - middle) @ np.linalg.svd(x[order] - middle)[2].T
        angle = np.unwrap(np.arctan2(y[order, 1], y[order, 0]))
        sense = 1.0 if angle[-1] > angle[0] else -1.0
        for t in range(n):                                                        # unit t, copied round
            z = np.zeros_like(y)
            for i in unit:
                for k, turn in turns.items():
                    a = sense * 2.0 * math.pi * (k - t) / n
                    z[turn[i]] = [math.cos(a) * y[turns[t][i], 0] - math.sin(a) * y[turns[t][i], 1],
                                  math.sin(a) * y[turns[t][i], 0] + math.cos(a) * y[turns[t][i], 1], y[turns[t][i], 2]]
            m = Chem.Mol(mol)
            conf = Chem.Conformer(m.GetNumAtoms())
            for i, p in enumerate(z):
                conf.SetAtomPosition(i, Point3D(*map(float, p)))
            m.AddConformer(conf, assignId=True)
            ff = AllChem.MMFFGetMoleculeForceField(m, field)
            ff.Minimize(maxIts=4000)
            Chem.AssignStereochemistryFrom3D(m)
            if Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.MolToSmiles(Chem.RemoveHs(mol)):          # a mirrored copy is another molecule
                out.append((ff.CalcEnergy(), m))
    out.sort(key=lambda t: t[0])
    return [x for i, x in enumerate(out) if i == 0 or x[0] - out[i - 1][0] > 0.05]


def _far_side(mol, a: int, c: int, most: int = 6) -> bool:
    """Whether ``c``'s side of the bond a-c, which is in no ring, has at most ``most`` atoms."""
    seen, todo = {c}, [c]
    while todo and len(seen) <= most:
        for x in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
            if x.GetIdx() != a and x.GetIdx() not in seen:
                seen.add(x.GetIdx())
                todo.append(x.GetIdx())
    return len(seen) <= most


def rotors(mol) -> list[list[tuple[int, int, int, int]]]:
    """The bonds that turn an end group (O-H, CH2OH), those that are alike in one list: four atoms of the dihedral angle each."""
    rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False, includeChirality=True))

    def reference(atom, other: int) -> int:                                       # the heaviest neighbour, the same one in every unit
        return min((x for x in atom.GetNeighbors() if x.GetIdx() != other), key=lambda x: (-x.GetAtomicNum(), rank[x.GetIdx()], x.GetIdx())).GetIdx()

    out: dict[tuple[int, int], list] = {}
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondTypeAsDouble() != 1.0 or min(b.GetBeginAtom().GetDegree(), b.GetEndAtom().GetDegree()) < 2:
            continue
        for a, c in ((b.GetBeginAtom(), b.GetEndAtom()), (b.GetEndAtom(), b.GetBeginAtom())):
            if _far_side(mol, a.GetIdx(), c.GetIdx()):
                out.setdefault((rank[a.GetIdx()], rank[c.GetIdx()]), []).append((reference(a, c.GetIdx()), a.GetIdx(), c.GetIdx(), reference(c, a.GetIdx())))
                break
    return [out[k] for k in sorted(out)]


def turned(mol, positions: np.ndarray, angles: tuple[float, ...] = (-60.0, 60.0, 180.0)) -> list[np.ndarray]:
    """The ring with every end group at each of ``angles``, the ones that are alike at the same angle: 81 shapes of a cyclodextrin."""
    from rdkit.Chem import rdMolTransforms as T

    work = Chem.Mol(mol)
    work.RemoveAllConformers()
    conf = Chem.Conformer(work.GetNumAtoms())
    for i, x in enumerate(np.asarray(positions, float)):
        conf.SetAtomPosition(i, Point3D(*map(float, x)))
    kinds = rotors(work)
    out = []
    for choice in itertools.product(angles, repeat=len(kinds)):
        m = Chem.Mol(work)
        m.AddConformer(conf, assignId=True)
        for kind, angle in zip(kinds, choice, strict=True):
            for r in kind:
                T.SetDihedralDeg(m.GetConformer(), *r, angle)
        out.append(m.GetConformer().GetPositions().copy())
    return out


def in_poses(path: Path, smiles_: str, n: int) -> list[np.ndarray]:
    """The rings (``n`` atoms) of the poses, and of the molecules alone, in a results file of scripts/binding_benchmark.py."""
    from quantabench.chem import binding as X

    out = []
    for v in json.loads(path.read_text(encoding="utf-8")).values():
        if v.get("host_smiles") == smiles_:
            out += [X.read_xyz(p["xyz"])[:n] for p in v["poses"]]
            out += [X.read_xyz(v["alone"]["host"]["xyz"])] if v.get("alone") else []
    return out


def lowest_turned(mol, positions: np.ndarray, keep: int, threads: int, more: list[np.ndarray], say=print) -> tuple[float, np.ndarray]:
    """(GFN2-xTB energy in water in eV, positions) of the lowest of ``positions``, ``more`` and the ``turned`` shapes of ``positions``. The turned shapes are
    relaxed with GFN-FF and ranked by single points with GFN2-xTB, and the ``keep`` lowest distinct ones are relaxed with it, as ``positions`` and ``more`` are
    without GFN-FF. A shape that is no longer the same molecule is left out."""
    from quantabench.chem import binding as X

    numbers = [a.GetAtomicNum() for a in mol.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    s = X._checked(X.Setup(level="gfn2", threads=threads, solvation_model="alpb"))
    rough = [p for _e, p in X._relax_all(numbers, turned(mol, positions), 0, "gfnff", 0.2, s, None) if not X.changed(numbers, p, bonds)]
    ranked = X.distinct_shapes((_single_point(numbers, p), p) for p in rough)
    say(f"  {len(rough)} shapes with GFN-FF, {len(ranked)} distinct; GFN2-xTB single points, kcal/mol:",
        [round((e - ranked[0][0]) * X.KCAL_PER_EV, 1) for e, _p in ranked[:10]], flush=True)
    fine = X._relax_all(numbers, [positions, *more, *(p for _e, p in ranked[:keep])], 0, "xtb-gfn2", 0.03, s, None)
    fine = [(e, p) for e, p in fine if not X.changed(numbers, p, bonds)]
    start = X._relax_all(numbers, [positions], 0, "xtb-gfn2", 0.03, s, None)[0][0]
    say("  relaxed with GFN2-xTB, kcal/mol against the start relaxed:", [round((e - start) * X.KCAL_PER_EV, 2) for e, _p in fine], flush=True)
    return fine[0]


def _single_point(numbers, positions) -> float:
    from quantabench.chem import eng_xtb, external

    with external.work_dir("cyclodextrin") as d:
        return eng_xtb.HARTREE_EV * eng_xtb.run_xtb(d, "xtb-gfn2", numbers, positions, charge=0, threads=1, grad=False, solvent="water").energy_eh


def relaxed(mol, threads: int) -> tuple[float, np.ndarray]:
    """(GFN2-xTB energy in water in eV, positions)."""
    from ase import Atoms

    from quantabench.chem import eng_xtb

    atoms = Atoms([a.GetAtomicNum() for a in mol.GetAtoms()], mol.GetConformer().GetPositions())
    eng_xtb.native_optimize(atoms, 0.05, 500, None, method="gfnff", charge=0, solvent="water", threads=threads)
    r = eng_xtb.native_optimize(atoms, 0.03, 500, None, method="xtb-gfn2", charge=0, solvent="water", threads=threads)
    return r.energy_ev, atoms.get_positions()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--tries", type=int, default=14)
    p.add_argument("--keep", type=int, default=3, help="how many of each go through GFN2-xTB")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--from-stored", action="store_true", help="start from the rings in hosts.json and only turn their end groups")
    p.add_argument("--also", type=Path, metavar="RESULTS", help="also start from the rings in the poses of a results file of binding_benchmark.py")
    p.add_argument("--only", action="append", choices=list(RINGS), help="only this ring; the others stay as they are; may be repeated")
    p.add_argument("--out", type=Path, default=OUT)
    args = p.parse_args()
    before = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() else {}
    hosts = dict(before)
    for key, (n, radius) in RINGS.items():
        if args.only and key not in args.only:
            continue
        print(key, flush=True)
        if args.from_stored:
            mol = Chem.AddHs(Chem.MolFromSmiles(before[key]["smiles"]))
            start = np.array(before[key]["positions_A"], float).reshape(-1, 3)
        else:
            found = symmetric(n, radius, args.tries)
            mol, start = found[0][1], min((relaxed(m, args.threads) for _e, m in found[:args.keep]), key=lambda t: t[0])[1]
        more = in_poses(args.also, smiles(n), mol.GetNumAtoms()) if args.also else []
        best = lowest_turned(mol, start, args.keep, args.threads, more)
        x = best[1] - best[1].mean(0)
        hosts[key] = {"smiles": smiles(n), "how": "the lowest known shape in GFN2-xTB with ALPB water, scripts/build_cyclodextrins.py",
                      "positions_A": [round(float(v), 3) for v in x.ravel()]}
        print(f"  {best[0]:.4f} eV", flush=True)
        args.out.write_text(json.dumps(hosts, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
