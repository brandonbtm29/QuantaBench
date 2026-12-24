"""Build ``src/quantabench/chem/hosts.json``: α-, β- and γ-cyclodextrin with an open ring, for ``chem.binding``.

    python scripts/build_cyclodextrins.py [--tries 14] [--threads 4]            # needs the xtb program; about an hour

A conformer search finds collapsed rings only. Here the glycosidic oxygens are held on a circle while RDKit embeds the molecule, one glucose unit of each
of the best embeddings is copied round the ring by the molecule's own rotation, and the lowest of those (MMFF94) are relaxed with GFN-FF and then GFN2-xTB
in water. No measured coordinates are used.
"""

from __future__ import annotations

import argparse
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
    args = p.parse_args()
    hosts = {}
    for key, (n, radius) in RINGS.items():
        found = symmetric(n, radius, args.tries)
        best = min((relaxed(m, args.threads) for _e, m in found[:args.keep]), key=lambda t: t[0])
        x = best[1] - best[1].mean(0)
        hosts[key] = {"smiles": smiles(n), "how": "GFN2-xTB in water (ALPB) from a symmetric start, scripts/build_cyclodextrins.py",
                      "positions_A": [round(float(v), 3) for v in x.ravel()]}
        print(key, f"{best[0]:.4f} eV", flush=True)
    OUT.write_text(json.dumps(hosts, ensure_ascii=False, separators=(",", ":")) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
