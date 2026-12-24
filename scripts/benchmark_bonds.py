"""How good are ``chem.bond_strength``'s numbers? Its bond enthalpies at 298.15 K against tabulated heats of formation
(BDE-1; the table in docs/BOND_STRENGTHS.md).

    python scripts/benchmark_bonds.py [--level m06-2x/def2-tzvp] [--level gxtb] [--threads 8]

The reference is ΔfH(A) + ΔfH(B) − ΔfH(AB). Heats of formation in kJ/mol at 298.15 K: Active Thermochemical Tables 1.202
(Ruscic and Bross 2024, 10.17038/CSE/2440256); marked *, the molecule's from Abeywardane and Goldsmith, ACS Phys. Chem. Au 2024 (10.1021/acsphyschemau.3c00056),
computed by a composite coupled-cluster method.
"""

from __future__ import annotations

import argparse

DFH = {"[H]": 217.998, "[F]": 79.360, "[Cl]": 121.302, "[CH3]": 146.482, "C[CH2]": 120.77, "F[C](F)F": -467.94, "[OH]": 37.517,
       "C[O]": 21.61, "[CH2]O": -16.41, "C": -74.510, "CC": -84.01, "CCC": -104.99, "CF": -235.47, "FC(F)F": -696.23,
       "FC(F)(F)F": -933.60, "FC(F)(F)C(F)(F)F": -1342.35, "FC(F)(F)Cl": -709.37, "CCl": -82.58, "CO": -200.84, "O": -241.806,
       "F": -272.726, "CC(F)(F)F": -752.5, "OC(F)(F)F": -902.0, "COC(F)(F)F": -889.0}
COMPUTED = {"CC(F)(F)F", "OC(F)(F)F", "COC(F)(F)F"}
#: molecule, bond (labels as in the SMILES), its two fragments
BONDS = (("FC(F)(F)F", "F1-C2", "F[C](F)F", "[F]"), ("CF", "C1-F2", "[CH3]", "[F]"), ("FC(F)F", "C2-H", "F[C](F)F", "[H]"),
         ("FC(F)(F)C(F)(F)F", "C2-C5", "F[C](F)F", "F[C](F)F"), ("CC(F)(F)F", "C1-C2", "[CH3]", "F[C](F)F"),
         ("OC(F)(F)F", "O1-C2", "[OH]", "F[C](F)F"), ("COC(F)(F)F", "O2-C3", "C[O]", "F[C](F)F"),
         ("FC(F)(F)Cl", "C2-Cl5", "F[C](F)F", "[Cl]"), ("CCl", "C1-Cl2", "[CH3]", "[Cl]"), ("C", "C1-H", "[CH3]", "[H]"),
         ("CC", "C1-C2", "[CH3]", "[CH3]"), ("CC", "C1-H", "C[CH2]", "[H]"), ("CCC", "C1-C2", "C[CH2]", "[CH3]"),
         ("CO", "C1-O2", "[CH3]", "[OH]"), ("CO", "O2-H", "C[O]", "[H]"), ("CO", "C1-H", "[CH2]O", "[H]"),
         ("O", "O1-H", "[OH]", "[H]"), ("F", "F1-H", "[F]", "[H]"))


def reference(molecule: str, a: str, b: str) -> float:
    """kcal/mol."""
    return (DFH[a] + DFH[b] - DFH[molecule]) / 4.184


def main(argv=None) -> int:
    from quantabench.chem import bond_strength as B

    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--level", action="append", default=[])
    p.add_argument("--threads", type=int, default=8)
    args = p.parse_args(argv)
    levels = args.level or [B.GXTB, "m06-2x/def2-tzvp", B.DEFAULT_LEVEL]
    errors: dict[str, list[float]] = {k: [] for k in levels}
    print("| bond | reference | " + " | ".join(levels) + " |")
    print("|---" * (2 + len(levels)) + "|")
    for smiles, bond, a, b in BONDS:
        ref = reference(smiles, a, b)
        cells = []
        for level in levels:
            got = B.compute(smiles, level, only=[bond], threads=args.threads).strengths[0].bde_kcal
            errors[level].append(got - ref)
            cells.append(f"{got:.1f} ({got - ref:+.1f})")
        print(f"| {a} + {b} | {ref:.1f}{'*' if smiles in COMPUTED else ''} | " + " | ".join(cells) + " |", flush=True)
    for name, f in (("mean absolute error", lambda e: sum(map(abs, e)) / len(e)), ("mean error", lambda e: sum(e) / len(e)),
                    ("largest", lambda e: max(e, key=abs))):
        print(f"| **{name}** | | " + " | ".join(f"**{f(errors[k]):.1f}**" for k in levels) + " |")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
