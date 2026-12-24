"""Compare ``chem.binding`` with measured binding: strong-base ion-exchange resins, quaternary ammoniums of different size, β-cyclodextrin, and two ion
pairs in water. The table in docs/BINDING.md comes from here.

    python scripts/binding_benchmark.py results.json [--set resin --set quaternary] [--level gxtb] [--threads 8]
    python scripts/binding_benchmark.py results.json --report                        # only the table, nothing is computed

A pair that is in ``results.json`` already is not computed again, so a stopped run goes on. Only differences between pairs are compared for the resins
and the cyclodextrin: a selectivity is an exchange against chloride and a polymer is not a molecule, but both cancel when the PFAS changes and the
site stays.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

RT = 0.0019872043 * 298.15                                       # kcal/mol
LN10 = math.log(10.0)


def acid(n: int) -> str:
    """The anion of the perfluorocarboxylic acid with ``n`` carbons."""
    return "[O-]C(=O)" + "C(F)(F)" * (n - 2) + "C(F)(F)F"


def sulfonate(n: int) -> str:
    return "[O-]S(=O)(=O)" + "C(F)(F)" * (n - 1) + "C(F)(F)F"


PFAS = {"PFBA": acid(4), "PFPeA": acid(5), "PFHxA": acid(6), "PFHpA": acid(7), "PFOA": acid(8), "PFNA": acid(9), "PFDA": acid(10),
        "PFBS": sulfonate(4), "PFHxS": sulfonate(6), "PFOS": sulfonate(8), "GenX": "[O-]C(=O)C(F)(OC(F)(F)C(F)(F)C(F)(F)F)C(F)(F)F"}


def benzylammonium(*chains: int) -> str:
    return "c1ccccc1C[N+]" + "".join(f"({'C' * n})" for n in chains[:-1]) + "C" * chains[-1]


@dataclass(frozen=True)
class Set:
    key: str
    title: str
    source: str
    pairs: tuple[tuple[str, str, str, float], ...]               # (name, host, guest, measured)
    measured: str                                                # "relative" ΔG in kcal/mol, "absolute" ΔG, or "rank" (1 = binds best)
    note: str = ""


def _resin() -> tuple:
    #: selectivity over chloride on CalRes 2304, Purofine PFA694E and PSR2 Plus (its Table 3)
    k = {"PFBA": (1.1e2, 9.1e1, 2.2e2), "PFHxA": (1.5e3, 1.1e3, 3.0e3), "PFOA": (1.1e4, 8.7e3, 1.8e4), "PFNA": (4.3e4, 2.8e4, 4.0e4),
         "PFDA": (2.7e5, 2.7e5, 2.0e5), "PFBS": (1.7e4, 1.5e4, 2.3e4), "PFHxS": (2.0e5, 1.4e5, 1.7e5), "PFOS": (3.2e6, 2.1e6, 1.8e6),
         "GenX": (2.4e3, 1.4e3, 3.3e3)}
    host = f"benzyltributylammonium={benzylammonium(4, 4, 4)}"
    return tuple((name, host, PFAS[name], -RT * sum(map(math.log, v)) / len(v)) for name, v in k.items())


SETS = {s.key: s for s in (
    Set("resin", "PFAS on a strong-base resin", "Wahman et al. 2023, 10.1021/acsestwater.3c00396", _resin(), "relative",
        "Three gel resins, their mean logarithm; PSR2 Plus carries tributylammonium groups, which the model is."),
    Set("quaternary", "Quaternary ammoniums of different size, PFOS", "Jiang et al. 2024, 10.1016/j.watres.2024.122749",
        tuple(("-".join(map(str, c)), f"{'-'.join(map(str, c))}={benzylammonium(*c)}", PFAS["PFOS"], rank)
              for c, rank in (((12, 1, 1), 1.0), ((8, 1, 1), 2.0), ((4, 4, 4), 3.0), ((4, 1, 1), 4.5), ((2, 2, 2), 4.5), ((1, 1, 1), 6.0))), "rank",
        "The order of the resins' selectivity for seven PFAS; the numbers are the carbons of the three chains on the nitrogen."),
    Set("cyclodextrin", "Perfluorocarboxylates in β-cyclodextrin", "Sha et al. 2026, 10.1021/acs.jpcb.6c02825",
        tuple((n, "beta-cyclodextrin", PFAS[n], -1.0 * i) for i, n in enumerate(("PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA"))), "relative",
        "By calorimetry each CF2 adds about 1 kcal/mol up to the length of the cavity; the values here are that rule, not single measurements."),
    Set("ion-pairs", "Acetate ion pairs in water", "Debiec et al. 2014, 10.1021/jp500958r",
        (("guanidinium", "guanidinium", "CC(=O)[O-]", -RT * math.log(0.37)), ("butylammonium", "CCCC[NH3+]", "CC(=O)[O-]", -RT * math.log(0.31))),
        "absolute", "Association constants of 0.37 and 0.31 L/mol: hardly a pair at all."),
)}


def compare(s: Set, computed: dict[str, float]) -> dict:
    """How the computed free energies (by the pairs' names) follow the measured ones; the pairs without one are left out."""
    from scipy import stats

    rows = [(name, measured, computed[name]) for name, _h, _g, measured in s.pairs if name in computed]
    out: dict = {"n": len(rows), "rows": rows}
    if len(rows) >= 3:
        out["rank_correlation"] = float(stats.spearmanr([r[1] for r in rows], [r[2] for r in rows]).statistic)
    if s.measured == "rank" or not rows:
        return out
    shift = sum(c - m for _n, m, c in rows) / len(rows) if s.measured == "relative" else 0.0
    out["offset"] = shift
    out["mean_absolute_error"] = sum(abs(c - m - shift) for _n, m, c in rows) / len(rows)
    acids = [(int(PF_CARBONS[n]), m, c) for n, m, c in rows if n in PF_CARBONS]
    if len(acids) >= 3:
        x = [a[0] for a in acids]
        out["per_CF2"] = (float(stats.linregress(x, [a[1] for a in acids]).slope), float(stats.linregress(x, [a[2] for a in acids]).slope))
    return out


PF_CARBONS = {n: 4 + i for i, n in enumerate(("PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA", "PFNA", "PFDA"))}


def table(s: Set, r: dict) -> str:
    """The set as Markdown."""
    unit = "order (1 = strongest)" if s.measured == "rank" else "ΔG, relative" if s.measured == "relative" else "ΔG"
    lines = [f"**{s.title}** ({s.source}). {s.note}", "", f"| | measured {unit} | computed ΔG |", "|---|---:|---:|"]
    for name, m, c in r["rows"]:
        lines.append(f"| {name} | {m - r['rows'][0][1] if s.measured == 'relative' else m:.1f} | {c:.1f} |")
    said = []
    if "rank_correlation" in r:
        said.append(f"rank correlation {r['rank_correlation']:.2f}")
    if "mean_absolute_error" in r:
        said.append(f"mean absolute error {r['mean_absolute_error']:.1f} kcal/mol" + (" after a common shift" if s.measured == "relative" else ""))
    if "per_CF2" in r:
        said.append(f"per CF2 {r['per_CF2'][0]:.2f} measured, {r['per_CF2'][1]:.2f} computed")
    text = "; ".join(said)
    return "\n".join([*lines, "", f"{text[0].upper()}{text[1:]}." if said else ""]).rstrip()


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("results", type=Path)
    p.add_argument("--set", action="append", choices=list(SETS), help="only this set; may be repeated")
    p.add_argument("--level", default="", help="as in quantabench-cli binding")
    p.add_argument("--poses", type=int, default=60)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--report", action="store_true", help="print the tables from the results and compute nothing")
    args = p.parse_args(argv)
    done = json.loads(args.results.read_text(encoding="utf-8")) if args.results.exists() else {}
    chosen = [SETS[k] for k in args.set or SETS]
    if not args.report:
        from quantabench.chem import binding as X

        level = X.choose_level(args.level)
        for s in chosen:
            for name, host, guest, _m in s.pairs:
                key = f"{level}/{s.key}/{name}"
                if "dG_kcal" in done.get(key, {}):
                    continue
                t = time.time()
                try:
                    done[key] = X.compute(host, guest, level, poses=args.poses, threads=args.threads).to_dict()
                except Exception as exc:  # noqa: BLE001  (a pair that fails must not stop the others)
                    done[key] = {"error": f"{type(exc).__name__}: {exc}"}
                done[key]["seconds"] = round(time.time() - t)
                args.results.write_text(json.dumps(done, indent=1, ensure_ascii=False), encoding="utf-8")
                print(key, done[key].get("dG_kcal", done[key].get("error")), done[key]["seconds"], "s", flush=True)
    for level in dict.fromkeys(k.split("/")[0] for k in done):
        for s in chosen:
            found = {k.split("/", 2)[2]: v["dG_kcal"] for k, v in done.items() if k.startswith(f"{level}/{s.key}/") and "dG_kcal" in v}
            if found:
                print(f"\n{level}\n\n{table(s, compare(s, found))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
