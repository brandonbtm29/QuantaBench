"""``quantabench-cli measured``: a compound's measured properties (``chem.measured``): the articles of NIST's ThermoML
Archive, and the handbooks' compiled values when the ``data`` extra is installed.

    quantabench-cli measured "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"      # density, sigma, dHvap, ... at 25 °C
    quantabench-cli measured perfluorohexane --property surface_tension --at 293.15 --sources
    quantabench-cli measured 110-54-3 --property all --csv hexane.csv            # every article value
    quantabench-cli measured --list molecules.csv --out measured.csv             # one row per molecule
"""

from __future__ import annotations

import json
import sys


def register(sub) -> None:
    from .chem import thermoml as T

    p = sub.add_parser("measured", help="measured properties of a pure compound (density, surface tension, heat of "
                                        "vaporization, ...) from journal articles (NIST ThermoML) and handbooks",
                       description="Asks NIST's ThermoML Archive (the numerical data of five thermophysics journals, "
                                   "2003 to 2019) for a compound's measured properties and gives one value at a "
                                   "temperature from every article that has it, with the spread between them. Beside it, "
                                   "what handbooks compiled (REFPROP, CRC, VDI, Perry's, ...) when the data extra is "
                                   "installed: pip install \"quantabench[data]\". The archive's answers are cached on "
                                   "this computer. See docs/MEASURED_DATA.md.")
    p.add_argument("compound", nargs="?", help="SMILES, InChIKey, or a name or CAS RN (looked up in PubChem)")
    p.add_argument("--at", type=float, default=298.15, metavar="K", help="temperature, K (default 298.15)")
    p.add_argument("--property", action="append", metavar="NAME",
                   help=f"one property, or all; may be repeated (default: {', '.join(T.DEFAULT_KEYS)}). "
                        f"One of {', '.join(T.PROPERTIES)}")
    p.add_argument("--sources", action="store_true", help="list each article's and handbook's value")
    p.add_argument("--csv", metavar="FILE", help="write every value measured in the articles, with its article")
    p.add_argument("--list", metavar="FILE", help="a molecule list instead of one compound: a CSV/Excel table with SMILES, "
                                                  "CAS or name columns, an SD file or a QuantaBench run folder")
    p.add_argument("--out", metavar="FILE", help="with --list: the CSV to write, one row per molecule")
    p.add_argument("--no-articles", action="store_true", help="handbooks only (offline and instant)")
    p.add_argument("--max-articles", type=int, default=T.MAX_ARTICLES,
                   help=f"articles read per property (default {T.MAX_ARTICLES}; a common solvent has hundreds)")
    p.add_argument("--cache", metavar="FILE", help="cache file of the archive's answers (default: this computer's)")
    p.add_argument("--offline", action="store_true", help="only read the cache")
    p.add_argument("--json", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def run(args) -> int:
    from .chem import henry as H
    from .chem import iupac_pka as I
    from .chem import measured as M
    from .chem import pubchem_measured as D
    from .chem import thermoml as T

    def say(text: str, end: str = "") -> None:
        if not args.quiet:
            print(text, end=end, file=sys.stderr, flush=True)

    if bool(args.compound) == bool(args.list):
        print("Give one compound, or a list with --list.", file=sys.stderr)
        return 2
    if args.list and not args.out:
        print("--list needs --out FILE.", file=sys.stderr)
        return 2
    try:
        keys = T.property_keys(args.property) if args.property else list(T.DEFAULT_KEYS)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2
    client = None if args.no_articles else T.ThermoMLClient(args.cache, offline=args.offline,
                                                            log=lambda s: print(s, file=sys.stderr))
    try:
        if args.list:
            from .chem.pubchem_enrich import read_queries

            queries = read_queries(args.list)
            data, columns = M.table(queries, keys, args.at, client=client, archive=client is not None,
                                    max_articles=max(1, args.max_articles),
                                    progress=lambda i, name: say(f"\r  {i + 1} of {len(queries)}: {name[:40]:40s}"))
            say("", "\n")
            M.write_table(args.out, data, columns)
            print(f"Wrote {len(data)} molecules to {args.out}: " + ", ".join(
                f"{T.PROPERTIES[k].words} for {sum(1 for r in data if r.get(k))}" for k in keys))
            return 0

        def progress(i: int, n: int) -> None:
            if n:
                say(f"\r  reading article {min(i + 1, n)} of {n}", "" if i < n else "\n")

        ans = M.look_up(args.compound, keys, client=client, archive=client is not None,
                        max_articles=max(1, args.max_articles), progress=progress)
    except (ValueError, OSError) as exc:
        print(exc, file=sys.stderr)
        return 2
    except T.ThermoMLError as exc:
        print(exc, file=sys.stderr)
        return 1
    finally:
        if client is not None:
            client.close()
    rows = M.rows(ans, keys, args.at)
    if args.csv:
        T.write_csv(args.csv, ans.records)
    if args.json:
        print(json.dumps({"inchikey": ans.inchikey, "smiles": ans.smiles, "cas": ans.cas, "temperature_K": args.at,
                          "properties": [{"property": r.key, "articles": r.articles.to_dict() if r.articles else None,
                                          "handbooks": r.handbooks.to_dict() if r.handbooks else None,
                                          **({"databases": r.databases.to_dict()} if r.databases else {})} for r in rows],
                          "articles_found": ans.result.found, "articles_read": ans.result.read,
                          "notes": ans.notes, "source": T.ATTRIBUTION,
                          **({"henry": ans.henry.to_dict(), "henry_source": H.ATTRIBUTION} if ans.henry else {}),
                          **({"iupac_source": I.ATTRIBUTION} if ans.pkas else {}),
                          **({"pubchem": ans.page.url, "pubchem_source": D.ATTRIBUTION} if ans.page else {})}, indent=1, ensure_ascii=False))
        return 0
    for line in report(ans, rows, keys, args.at, args.sources):
        print(line)
    if args.csv:
        print(f"Wrote {len(ans.records)} values to {args.csv}")
    return 0


def _sources(e, how: bool) -> list[str]:
    """``how``: say how each value was made (a compilation's note), not only when it is a line through others."""
    from .chem import thermoml as T

    prop = T.PROPERTIES[e.property]
    out = []
    for s in e.sources:
        err = f" ± {T.shown(s.uncertainty, prop)}" if s.uncertainty is not None else ""
        out.append(f"      {T.shown(s.value, prop)}{err}  {s.source}" + (f", doi:{s.doi}" if s.doi else "")
                   + (f", {s.purity}" if s.purity else "")
                   + (f" ({s.method})" if how and s.method else f" ({s.how})" if s.how in ("line", "point") else ""))
    return out


def report(ans, rows, keys, at: float, sources: bool) -> list[str]:
    """The answer in plain lines."""
    from .chem import compiled as C
    from .chem import henry as H
    from .chem import iupac_pka as I
    from .chem import pubchem_measured as D
    from .chem import thermoml as T

    out = [f"{ans.query}  {ans.inchikey}" + (f"  ({ans.how})" if ans.how not in ("SMILES", "InChIKey") else "")
           + (f"  CAS {ans.cas}" if ans.cas and ans.cas != ans.query else "")]
    if not rows and not ans.records:
        out.append("  No value of these properties for the pure compound.")
    for r in rows:
        point = not r.prop.at_temperature
        head = r.prop.label + ("" if point else f" at {at:g} K")
        for e, name in ((r.articles, "articles"), (r.handbooks, "handbooks"), (r.databases, "databases")):
            if e is None:
                continue
            out.append(f"  {head:36s} {'compilation' if e is r.articles and r.prop.elsewhere else name:11s} {e.text()}")
            head = ""
            if sources:
                out += _sources(e, e is r.articles and bool(r.prop.elsewhere))
    have = {r.key for r in rows}
    missing = [T.PROPERTIES[k].words for k in keys if k not in have]
    if missing and (rows or ans.records):
        ranges = []
        for k in keys:
            ts = [r.temperature_K for r in ans.records if r.property == k and r.temperature_K is not None]
            if k not in have and ts:
                ranges.append(f"{T.PROPERTIES[k].words} {min(ts):.1f}-{max(ts):.1f} K")
        out.append(f"  Nothing at {at:g} K for: {', '.join(missing)}" + (f" (measured: {'; '.join(ranges)})" if ranges else ""))
    out += [f"  note: {n}" for n in ans.all_notes()]
    if ans.result is not None and ans.result.records:
        out.append(f"  Articles: {T.ATTRIBUTION}")
    if ans.henry is not None:
        out.append(f"  log Kaw: {H.ATTRIBUTION}")
    if any(r.articles and r.key in I.PROPERTIES for r in rows):
        out.append(f"  pKa: {I.ATTRIBUTION}")
    if any(r.databases for r in rows):
        out.append(f"  Databases: {D.ATTRIBUTION}; {ans.page.url}")
    if any(r.handbooks for r in rows):
        out.append(f"  Handbooks: {C.ATTRIBUTION}")
    return out
