"""How the charge schemes of ``md.ff_charges`` compare with OPLS-AA's own published charges, and the scale of xtb's CM5.

    python scripts/check_charge_scale.py [--json out.json]

For twelve liquids that the published tables type completely, computes xtb's GFN1 CM5 charges, GFN1 and GFN2 Mulliken
charges and MMFF94 charges, each symmetrized, and compares them atom by atom with the published OPLS-AA charges: the
root-mean-square difference, the single scale that fits best (least squares through the origin) and what is left with
it, the CM5 scale each molecule alone would want, the error for each molecule with the scale fitted to the other eleven,
and each molecule's dipole moment. ``md.ff_charges.CM5_XTB_SCALE`` is the CM5 line's best scale. Needs xtb; takes a
few minutes on one core. Prints Markdown.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from quantabench.md import ff_any as A  # noqa: E402
from quantabench.md import ff_charges as Q  # noqa: E402
from quantabench.md import forcefield as F  # noqa: E402

MOLECULES = {"hexane": "CCCCCC", "toluene": "Cc1ccccc1", "1-butanol": "CCCCO", "diethyl ether": "CCOCC", "ethyl acetate": "CCOC(C)=O",
             "1-fluoroheptane": "CCCCCCCF", "fluorobenzene": "Fc1ccccc1", "4-fluorotoluene": "Cc1ccc(F)cc1",
             "hexafluorobenzene": "Fc1c(F)c(F)c(F)c(F)c1F", "perfluorohexane": "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
             "3:1 FTOH": "OCC(F)(F)C(F)(F)C(F)(F)F", "HFE-7100": "COC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"}
SCHEMES = {"cm5": "CM5, GFN1-xTB", "gfn1": "Mulliken, GFN1-xTB", "gfn2": "Mulliken, GFN2-xTB", "mmff": "MMFF94"}
DEBYE = 4.80320


def dipole(q: np.ndarray, pos: np.ndarray) -> float:
    return float(np.linalg.norm((q[:, None] * (pos - pos.mean(axis=0))).sum(axis=0)) * DEBYE)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--json", type=Path)
    a = ap.parse_args(argv)
    pooled: dict[str, list[float]] = {k: [] for k in ("opls", *SCHEMES)}
    rows, cm5 = {}, {}
    for name, smi in MOLECULES.items():
        mol = F.prepare_molecule(smi)
        tm = F.type_molecule(smi, name, A.KEY, mol=mol)
        if tm.options["charges"]["status"] != A.PUBLISHED:
            raise SystemExit(f"{name}: its charges are not all published, so there is nothing to compare with")
        cls = Q.symmetry_classes(mol)
        m1, c1, _p1, _v = Q.xtb_charges(mol, 1)
        m2, _none, p2, _v = Q.xtb_charges(mol, 2)
        q = {"cm5": Q.symmetrize(c1, cls), "gfn1": Q.symmetrize(m1, cls), "gfn2": Q.symmetrize(m2, cls), "mmff": Q.compute(mol, "mmff").charges}
        rows[name] = {"atoms": tm.n_atoms, "dipole_opls": dipole(tm.charges, p2), **{f"dipole_{k}": dipole(v, p2) for k, v in q.items()}}
        cm5[name] = (q["cm5"], np.array(tm.charges))
        pooled["opls"] += list(tm.charges)
        for k, v in q.items():
            pooled[k] += list(v)
        print(f"{name} done", file=sys.stderr, flush=True)
    o = np.array(pooled["opls"])
    fit = {}
    for k in SCHEMES:
        x = np.array(pooled[k])
        s = float((x * o).sum() / (x * x).sum())
        fit[k] = {"rms": float(np.sqrt(((x - o) ** 2).mean())), "scale": s, "rms_scaled": float(np.sqrt(((s * x - o) ** 2).mean())),
                  "rms_x1.2": float(np.sqrt(((1.2 * x - o) ** 2).mean()))}
    print(f"{len(MOLECULES)} molecules, {len(o)} atoms. Differences from the published OPLS-AA charges, e:\n")
    print("| Scheme | rms, unscaled | rms, times 1.2 | best single scale | rms with it |\n|---|---|---|---|---|")
    for k, label in SCHEMES.items():
        f = fit[k]
        print(f"| {label} | {f['rms']:.3f} | {f['rms_x1.2']:.3f} | {f['scale']:.2f} | {f['rms_scaled']:.3f} |")
    s = fit["cm5"]["scale"]
    print("\nCM5, molecule by molecule:\n\n| Molecule | scale it alone would want | rms with the scale of the other eleven |\n|---|---|---|")
    left = 0.0
    for name, (x, y) in cm5.items():
        num = sum(float((a * b).sum()) for n, (a, b) in cm5.items() if n != name)
        out = num / sum(float((a * a).sum()) for n, (a, _b) in cm5.items() if n != name)
        res = out * x - y
        left += float((res ** 2).sum())
        rows[name].update(cm5_scale=float((x * y).sum() / (x * x).sum()), cm5_scale_others=out, cm5_rms_others=float(np.sqrt((res ** 2).mean())))
        print(f"| {name} | {rows[name]['cm5_scale']:.2f} | {rows[name]['cm5_rms_others']:.3f} |")
    print(f"| all, each left out in turn | | {np.sqrt(left / len(o)):.3f} |")
    print(f"\nDipole moments, D (at the GFN2-xTB geometry):\n\n| Molecule | published OPLS-AA | CM5 x 1.2 | CM5 x {s:.2f} | GFN2 Mulliken |\n|---|---|---|---|---|")
    for name, r in rows.items():
        print(f"| {name} | {r['dipole_opls']:.2f} | {1.2 * r['dipole_cm5']:.2f} | {s * r['dipole_cm5']:.2f} | {r['dipole_gfn2']:.2f} |")
    print(f"\nmd.ff_charges.CM5_XTB_SCALE is {Q.CM5_XTB_SCALE:g}; this run's best scale is {s:.3f}.")
    if a.json:
        a.json.write_text(json.dumps({"molecules": rows, "fit": fit, "atoms": len(o)}, indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
