"""Fit the lines of ``quantabench.chem.pka`` (pKa against the GFN2-xTB energy of losing a proton in water) to IUPAC's graded values.

    python scripts/fit_pka.py --cache energies.json [--per-kind 60] [--jobs 4] [--csv points.csv]

Fetches IUPAC's table once (``chem.iupac_pka``; CC BY-NC 4.0), takes the neutral molecules of at most 20 heavy atoms with one site of a kind and
nothing else that ionizes near it, computes each (a second or so; the cache continues a stopped run) and prints a line per kind: slope,
intercept, the mean absolute error of leaving each molecule out, and the error of going by the most similar measured relative instead.
The lines are straight and robust (Huber weights). Then it tests them on fluorinated molecules that no line saw. Paste the result into ``KINDS``.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ELEMENTS = {"C", "H", "N", "O", "F", "S", "Cl", "Br", "P"}
#: kinds with too few values, or without a trend (tried 2026-12-24)
NO_LINE = {"sulfonic", "sulfonimide", "phosphonic", "peroxy", "enol", "lactim", "thioacid", "acylsulfonamide", "amidine"}
#: fluorinated molecules that no line sees: (set, name, kind, SMILES, measured pKa)
TESTS = (
    # 19F-NMR in mostly water: Balasuryia et al. 2025, doi:10.1021/acs.estlett.5c00688 (the abstract)
    *(("PFAS acids", n, "carboxylic", s, v) for n, s, v in (
        ("monofluoroacetic acid", "OC(=O)CF", 2.58), ("difluoroacetic acid", "OC(=O)C(F)F", 1.22), ("trifluoroacetic acid", "OC(=O)C(F)(F)F", 0.03),
        ("PFPrA", "OC(=O)C(F)(F)C(F)(F)F", -0.36), ("PFOA", "OC(=O)" + "C(F)(F)" * 6 + "C(F)(F)F", -0.27),
        ("GenX", "OC(=O)C(F)(C(F)(F)F)OC(F)(F)C(F)(F)C(F)(F)F", -0.20), ("PFMPA", "OC(=O)C(F)(F)C(F)(F)OC(F)(F)F", -0.26),
        ("NFDHA", "OC(=O)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F", -0.32), ("6:2 FTUCA", "OC(=O)C=C(F)" + "C(F)(F)" * 4 + "C(F)(F)F", 2.59),
        ("5:3 FTCA", "OC(=O)CC" + "C(F)(F)" * 4 + "C(F)(F)F", 4.05))),
    # gathered in the supporting information of Lazare et al. (EPA, doi:10.23719/1531665): Ballinger and Long 1959, Filler and Schure 1967,
    # Middleton and Lindsey 1964, Baldasare and Seybold 2021
    *(("fluorinated alcohols", n, "alcohol", s, v) for n, s, v in (
        ("2,2,2-trifluoroethanol", "OCC(F)(F)F", 12.4), ("2,2,3,3-tetrafluoropropanol", "OCC(F)(F)C(F)F", 12.74),
        ("pentafluoropropanol", "OCC(F)(F)C(F)(F)F", 11.35), ("heptafluorobutanol", "OCC(F)(F)C(F)(F)C(F)(F)F", 11.4),
        ("1,1,1-trifluoro-2-propanol", "CC(O)C(F)(F)F", 11.8), ("hexafluoro-2-propanol", "OC(C(F)(F)F)C(F)(F)F", 9.3),
        ("hexafluoro-2-methyl-2-propanol", "CC(O)(C(F)(F)F)C(F)(F)F", 9.6), ("perfluoro-tert-butanol", "OC(C(F)(F)F)(C(F)(F)F)C(F)(F)F", 5.3),
        ("bis(perfluoropropyl)methanol", "OC(C(F)(F)C(F)(F)C(F)(F)F)C(F)(F)C(F)(F)C(F)(F)F", 10.6))),
    # the same source: Trepka et al. 1974, doi:10.1021/jo00922a016
    *(("fluorinated sulfonamides", n, "sulfonamide", s, v) for n, s, v in (
        ("trifluoromethanesulfonamide", "NS(=O)(=O)C(F)(F)F", 6.33), ("N-methyl-", "CNS(=O)(=O)C(F)(F)F", 7.56),
        ("N-phenyl-", "O=S(=O)(Nc1ccccc1)C(F)(F)F", 4.45), ("N-(4-chlorophenyl)-", "O=S(=O)(Nc1ccc(Cl)cc1)C(F)(F)F", 3.90),
        ("N-(3-trifluoromethylphenyl)-", "O=S(=O)(Nc1cccc(C(F)(F)F)c1)C(F)(F)F", 3.50),
        ("N-(4-methylsulfonylphenyl)-", "CS(=O)(=O)c1ccc(NS(=O)(=O)C(F)(F)F)cc1", 2.84))),
    # the same source: Boswell et al. 2005
    *(("fluorinated amines", n, "primary-amine", s, v) for n, s, v in (("2,2,2-trifluoroethylamine", "NCC(F)(F)F", 5.7),
                                                                       ("3,3,3-trifluoropropylamine", "NCCC(F)(F)F", 8.7))),
)


def picks(per_kind: int, seed: int = 1) -> list[tuple[str, str, float, str]]:
    """(kind, SMILES, pKa, grade), at most ``per_kind`` of a kind, the fluorinated ones first, then the best graded; the test molecules are left out."""
    from rdkit import Chem, RDLogger

    from quantabench.chem import iupac_pka as I
    from quantabench.chem import pka as P

    RDLogger.DisableLog("rdApp.*")
    table = I.load(log=print)
    tested = {Chem.MolToInchiKey(Chem.MolFromSmiles(t[3])) for t in TESTS}
    basic = Chem.MolFromSmarts("[#7;X2,X3;+0;!$([nX3]);!$(N-C=[O,S]);!$(N-S(=O)=O);!$(N=[O,N]);!$(N-[O,N]);!$(N(a)a)]")
    by: dict[str, list] = {}
    for key, smiles in table.smiles.items():
        rows = table.rows(key)
        if key in tested or {r.kind for r in rows} & {"pKa2", "pKaH2", "pKb2"}:
            continue
        acid, base = I.estimate(rows, "pka"), I.estimate(rows, "pkah")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or not 2 <= mol.GetNumHeavyAtoms() <= 20 or len(Chem.GetMolFrags(mol)) > 1 or Chem.GetFormalCharge(mol) \
                or any(a.GetSymbol() not in ELEMENTS or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            continue
        sites = P.find_sites(mol)
        acids, bases = [s for s in sites if s[1].acid], [s for s in sites if not s[1].acid]
        acids = [s for s in acids if s[1].key not in ("alcohol", "azole-nh")] or [s for s in acids if s[1].key != "alcohol"] or acids
        loose = {m[0] for m in mol.GetSubstructMatches(basic)} - {s[0] for s in bases}       # a basic nitrogen of no kind
        ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
        loose = {i for i in loose if ranks[i] not in {ranks[s[0]] for s in sites}}
        for e, mine, other in ((acid, acids, base), (base, bases, acid)):
            if e is None or e.derived or (e.spread or 0.0) > 0.3 or len(mine) != 1:
                continue
            if loose and (mine is bases or other is None):
                continue
            if {s[1].key for s in acids} & {"sulfonic", "sulfonimide", "phosphonic", "carboxylic"} and bases:         # a zwitterion
                continue
            if other is not None and base.value > acid.value - 2.0 or other is None and any(
                    s[1].key not in ("aniline", "azole", "alcohol", "azole-nh", "phenol") for s in (bases if mine is acids else acids)):
                continue
            if mine[0][1].key in NO_LINE:
                continue
            by.setdefault(mine[0][1].key, []).append((mine[0][1].key, Chem.MolToSmiles(mol), e.value, e.sources[0].method.split(";")[0]))
    rank = {"Reliable": 0, "Approximate": 1}
    out = []
    for v in by.values():
        random.Random(seed).shuffle(v)  # noqa: S311
        v.sort(key=lambda x: ("F" not in x[1], rank.get(x[3], 2)))
        out += v[:per_kind]
    return out


def energy(job: tuple[str, str]) -> tuple[str, float | None]:
    """D of the one site of the kind."""
    from rdkit import Chem

    from quantabench.chem import pka as P

    kind, smiles = job
    try:
        mol = Chem.MolFromSmiles(smiles)
        d = P.losses(mol, [next(s for s in P.find_sites(mol) if s[1].key == kind)])[0]
        if isinstance(d, str):
            print("left out:", kind, smiles, d)
            return f"{kind} {smiles}", None
        return f"{kind} {smiles}", d
    except Exception as exc:  # noqa: BLE001 - one molecule must not stop the table
        print("left out:", kind, smiles, type(exc).__name__, exc)
        return f"{kind} {smiles}", None


def line(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    a = np.c_[x, np.ones(len(x))]
    w = np.ones(len(y))
    for _ in range(40):
        c = np.linalg.lstsq(a * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]
        r = np.abs(a @ c - y)
        w = 1.0 / np.maximum(1.0, r / (1.5 * 1.4826 * np.median(r) + 1e-9))
    return c


def main() -> int:
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    from quantabench.chem import pka as P

    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cache", type=Path, default=Path("pka_energies.json"))
    p.add_argument("--per-kind", type=int, default=60)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--csv", type=Path)
    args = p.parse_args()
    points = picks(args.per_kind)
    cache = json.loads(args.cache.read_text()) if args.cache.is_file() else {}
    todo = [(k, s) for k, s, _v, _g in points if f"{k} {s}" not in cache] + [t[2:4] for t in TESTS if f"{t[2]} {t[3]}" not in cache]
    with ProcessPoolExecutor(args.jobs) as pool:
        for i, (key, d) in enumerate(pool.map(energy, todo)):
            cache[key] = d
            if i % 20 == 19 or i == len(todo) - 1:
                args.cache.write_text(json.dumps(cache))
                print(f"{i + 1} of {len(todo)}", flush=True)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2)
    lines, table = {}, []
    for kind in (k for k in P.KINDS if k.key not in NO_LINE):
        got = [(s, v, cache[f"{kind.key} {s}"], g) for k, s, v, g in points if k == kind.key and cache.get(f"{kind.key} {s}") is not None]
        if len(got) < 8:
            print(f"{kind.key:16s} {len(got)} molecules: no line")
            continue
        x, y = np.array([g[2] for g in got]), np.array([g[1] for g in got])
        c = lines[kind.key] = line(x, y)
        n = len(y)
        out = np.array([np.r_[x[i], 1.0] @ line(np.delete(x, i), np.delete(y, i)) for i in range(n)]) - y
        fps = [gen.GetFingerprint(Chem.MolFromSmiles(g[0])) for g in got]
        near = []
        for i in range(n):
            sim = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
            j = max((k for k in range(n) if k != i), key=lambda k: sim[k])
            near.append((sim[j], y[j] + c[0] * (x[i] - x[j]) - y[i]))
        close = np.array([abs(e) for s, e in near if s >= 0.5])
        print(f"{kind.key:16s} n {n:4d}  slope {c[0]:.4f}  intercept {c[1]:8.3f}  D {x.min():.1f} to {x.max():.1f}  pKa {y.min():.1f} to {y.max():.1f} (sd {y.std():.2f})"
              f"  left out: mean {np.abs(out).mean():.2f}, median {np.median(np.abs(out)):.2f}, 90 % {np.quantile(np.abs(out), 0.9):.2f}"
              f"  from the nearest relative (n {len(close)}): {close.mean() if len(close) else float('nan'):.2f}")
        for i in np.argsort(-np.abs(out))[:4]:
            print(f"      {got[i][0]}  measured {y[i]:.2f}, line {y[i] + out[i]:.2f}  ({got[i][3]})")
        table += [{"kind": kind.key, "smiles": g[0], "pka": g[1], "D_kcal": round(g[2], 3), "left_out": round(g[1] + e, 3), "grade": g[3]} for g, e in zip(got, out, strict=True)]
    for group in dict.fromkeys(t[0] for t in TESTS):
        errors = []
        for _g, name, kind, smiles, v in (t for t in TESTS if t[0] == group):
            d = cache.get(f"{kind} {smiles}")
            if d is None or kind not in lines:
                continue
            q = float(np.r_[d, 1.0] @ lines[kind])
            errors.append(abs(q - v))
            print(f"  {name:32s} measured {v:6.2f}  line {q:6.2f}  D {d:.1f}")
        if errors:
            print(f"  {group} that no line saw: mean absolute error {np.mean(errors):.2f}")
    if args.csv:
        with open(args.csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(table[0]))
            w.writeheader()
            w.writerows(table)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
