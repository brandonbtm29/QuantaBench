"""Compare ``chem.binding`` with measured binding: strong-base ion-exchange resins, quaternary ammoniums of different size, β-cyclodextrin, and two ion
pairs in water. The table in docs/BINDING.md comes from here.

    python scripts/binding_benchmark.py results.json [--set resin --set quaternary] [--level gxtb] [--threads 8]
    python scripts/binding_benchmark.py results.json --report                        # only the table, nothing is computed

A pair that is in ``results.json`` already is not computed again, so a stopped run goes on. The pairs of a set are one screen: they share
each molecule alone, and a lower shape of it that one pair finds counts for all of them. Only differences between pairs are compared for the resins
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


#: L/mol, 1:1, β-cyclodextrin, ¹⁹F NMR. PFHxA is Wilson and Verrall 1998 (10.1021/la9802365), the others Weiss-Errico and O'Shea 2017
CYCLODEXTRIN_K = {"PFBA": 2.90e2, "PFPeA": 7.60e2, "PFHxA": 2.35e4, "PFHpA": 4.30e5, "PFOA": 5.00e5}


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
    Set("quaternary", "Quaternary ammoniums of different size, PFOS", "Jiang et al. 2025, 10.1016/j.watres.2024.122749",
        tuple(("-".join(map(str, c)), f"{'-'.join(map(str, c))}={benzylammonium(*c)}", PFAS["PFOS"], rank)
              for c, rank in (((12, 1, 1), 1.0), ((8, 1, 1), 2.0), ((4, 4, 4), 3.0), ((4, 1, 1), 4.5), ((2, 2, 2), 4.5), ((1, 1, 1), 6.0))), "rank",
        "The order of the resins' selectivity for seven PFAS; the numbers are the carbons of the three chains on the nitrogen."),
    Set("cyclodextrin", "Perfluorocarboxylates in β-cyclodextrin", "Weiss-Errico and O'Shea 2017, 10.1016/j.jhazmat.2017.01.017",
        tuple((n, "beta-cyclodextrin", PFAS[n], -RT * math.log(k)) for n, k in CYCLODEXTRIN_K.items()), "absolute",
        "1:1 association constants from ¹⁹F NMR titrations at pH 7 and room temperature, read in the reprint of the paper in the first author's "
        "dissertation (10.25148/etd.fidc006877, Table 2.2). PFHxA is Wilson and Verrall 1998, 10.1021/la9802365, as that dissertation quotes it."),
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


def older_reference(done: dict, prefix: str) -> list[str]:
    """Lines about pairs in the file whose molecule alone is more than 0.5 kcal/mol above the lowest shape that another pair of the set has. It happens
    when a stopped run goes on and then finds a lower shape: the pairs of the first run are not in the second one's screen."""
    mine = {k.removeprefix(prefix): v for k, v in done.items() if k.startswith(prefix) and v.get("alone")}
    low: dict[str, float] = {}
    for v in mine.values():
        for m in v["alone"].values():
            low[m["smiles"]] = min(low.get(m["smiles"], math.inf), m["free_kcal"])
    out = []
    for name, v in mine.items():
        for m in v["alone"].values():
            if (above := m["free_kcal"] - low[m["smiles"]]) > 0.5:
                out.append(f"{name}: its {m['name']} alone is {above:.1f} kcal/mol above the lowest shape in this file. Its ΔG is too negative by up to as much: "
                           "delete the pair from the file and run it again.")
    return out


def run(s: Set, done: dict, args, level: str, save) -> None:
    """Compute the set's missing pairs as one screen, so that its pairs share each molecule alone (BIND-1f). The shapes of the molecules
    alone that earlier pairs ended with are starts for the search, so a stopped run does not lose them."""
    from quantabench.chem import binding as X

    todo = [p for p in s.pairs if "dG_kcal" not in done.get(f"{level}/{s.key}/{p[0]}", {}) and (not args.pair or p[0] in args.pair)]
    if not todo:
        return
    shapes: dict[str, list] = {}
    for v in done.values():
        for m in (v.get("alone") or {}).values():
            shapes.setdefault(m["smiles"], []).append(X.read_xyz(m["xyz"]))
    by_smiles = {(X.group(h)[1], X.group(g)[1]): name for name, h, g, _m in todo}
    setup = X.Setup(level=level, poses=args.poses, keep=args.keep, refine=args.refine, threads=args.threads, shapes=shapes)
    t = [time.time()]

    def keep(b, revised=False) -> None:
        key = f"{level}/{s.key}/{by_smiles[(b.host_smiles, b.guest_smiles)]}"
        seconds = done.get(key, {}).get("seconds", 0) + round(time.time() - t[0])
        done[key] = {**b.to_dict(), "seconds": seconds, "revised": b.revised, "poses_tried": args.poses, "keep": args.keep, "refine": args.refine}
        t[0] = time.time()
        save()
        print(key, done[key]["dG_kcal"], "revised" if revised else "", seconds, "s", flush=True)

    def lost(host, guest, exc) -> None:
        name = next(n for n, h, g, _m in todo if X.group(h)[0] in (host, X.group(h)[1]) and X.group(g)[0] in (guest, X.group(g)[1]))
        done[f"{level}/{s.key}/{name}"] = {"error": f"{type(exc).__name__}: {exc}"}
        save()
        print(f"{level}/{s.key}/{name}", done[f"{level}/{s.key}/{name}"]["error"], flush=True)

    say = (lambda i, n, text: print(f"  {time.strftime('%H:%M:%S')} {i}/{n} {text}", flush=True)) if args.verbose else None
    made = []
    for b in X.screen(list(dict.fromkeys(h for _n, h, _g, _m in todo)), list(dict.fromkeys(g for _n, _h, g, _m in todo)), setup,
                      progress=say, on_error=lost, on_revised=lambda b: keep(b, True)):
        made.append(b)
        keep(b)
    for b in made:                                                             # the check at the end tells only of the pairs it warns about
        done[f"{level}/{s.key}/{by_smiles[(b.host_smiles, b.guest_smiles)]}"]["tried_in_poses_of"] = list(b.tried_in)
    save()


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("results", type=Path)
    p.add_argument("--set", action="append", choices=list(SETS), help="only this set; may be repeated")
    p.add_argument("--pair", action="append", metavar="NAME", help="only this pair of a set, by its name in the table (PFBA); may be repeated")
    p.add_argument("--level", default="", help="as in quantabench-cli binding")
    p.add_argument("--poses", type=int, default=60)
    p.add_argument("--keep", type=int, default=8, help="poses relaxed with GFN2-xTB (default 8)")
    p.add_argument("--refine", type=int, default=3, help="poses that get frequencies (default 3)")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--verbose", action="store_true", help="print every step with the time")
    p.add_argument("--report", action="store_true", help="print the tables from the results and compute nothing")
    args = p.parse_args(argv)
    done = json.loads(args.results.read_text(encoding="utf-8")) if args.results.exists() else {}
    chosen = [SETS[k] for k in args.set or SETS]
    if not args.report:
        from quantabench.chem import binding as X

        level = X.choose_level(args.level)
        for s in chosen:
            run(s, done, args, level, lambda: args.results.write_text(json.dumps(done, indent=1, ensure_ascii=False), encoding="utf-8"))
    for level in dict.fromkeys(k.split("/")[0] for k in done):
        for s in chosen:
            found = {k.split("/", 2)[2]: v["dG_kcal"] for k, v in done.items() if k.startswith(f"{level}/{s.key}/") and "dG_kcal" in v}
            if found:
                of = {name: done[f"{level}/{s.key}/{name}"] for name in found}
                missed = [f"Pose check: {sum(1 for v in of.values() if v.get('tried_in_poses_of') or v.get('warning'))} of {len(of)} pairs were tried in "
                          "the poses of related molecules. A pair of an earlier, stopped run is not tried again.",
                          *(f"{name}: {v['warning']}." for name, v in of.items() if v.get("warning"))]
                print("\n".join([f"\n{level}\n\n{table(s, compare(s, found))}", *older_reference(done, f"{level}/{s.key}/"), *missed]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
