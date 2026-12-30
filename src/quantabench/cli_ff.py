"""``quantabench-cli ff``: force-field parameters, with the source of every number and a grade (FF-PIPE).

    quantabench-cli ff build "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F" -o butyl_hfb          # types, charges, report, torsions to fit
    quantabench-cli ff build perfluorotriethylamine --charges mmff                     # a name (PubChem); no xtb needed
    quantabench-cli ff build molecule.sdf -o out --json
    quantabench-cli ff report butyl_hfb                                                # the report of a build or of an MD run folder
    quantabench-cli ff list                                                            # the force fields, and which this computer has
    quantabench-cli ff list oplsaa-pf --find "ether O" --kind bond torsion             # its published values
    quantabench-cli ff coverage --file molecules.csv --groups -o coverage.csv          # what is published for each molecule of a list
    quantabench-cli ff compare COCCOC CCOCC --show shared                              # the parameters of several molecules side by side
    quantabench-cli ff compare "FC(F)(F)OC(F)(F)C(F)(F)F" --ether-torsions black2017 refit2026 --show differ
    quantabench-cli ff compare run_a run_b -o parameters.csv                           # what two runs used

``ff build`` uses the force field ``oplsaa-any``; an MD run uses the same parameters with ``--ff oplsaa-any`` (``md liquid-slab``,
``md bulk-liquid``, ``md water-slab`` ...). Fitted torsions go back in with ``--overrides``. ``ff list``, ``ff coverage`` and ``ff compare``
print what ``md.ff_catalog``, ``md.ff_census`` and ``md.ff_compare`` work out, which the window shows too.
"""

from __future__ import annotations

import json
import os
import shutil
import sys
import textwrap
from pathlib import Path


def register(sub) -> None:
    from .md import forcefield as F
    from .md.ff_any import CHARGE_CHOICES, charge_choice
    from .units import KCAL, KJ

    p = sub.add_parser("ff", help="force-field parameters: type a molecule, list published values, check a list of molecules, compare parameters")
    fsub = p.add_subparsers(dest="ff_command", required=True)
    b = fsub.add_parser("build", help="type a molecule with oplsaa-any: published OPLS-AA values where they exist, labelled "
                                      "fallbacks elsewhere, computed charges, and the torsions to fit",
                        description="Types one molecule with the force field oplsaa-any and writes its parameters with their "
                                    "sources. A molecule oplsaa-pf types comes out identical. Anything else gets published "
                                    "OPLS-AA types where its groups are in the tables, the nearest type or a generic term "
                                    "elsewhere (each marked FALLBACK), and computed charges. The grade says how much is "
                                    "published. See docs/FORCEFIELDS.md, 'Parameters for any molecule'.")
    b.add_argument("molecule", help="a SMILES, a structure or table file (its first molecule), or a name or CAS RN (PubChem)")
    b.add_argument("-o", "--out", metavar="FOLDER", help="write ff_report.md, ff_provenance.json, molecule.json, "
                                                         "torsions_to_fit.json and overrides_template.json here")
    b.add_argument("--name", default="", help="a short name for the report")
    b.add_argument("--charges", type=charge_choice, default="auto", metavar="SCHEME",
                   help="auto (default): the tables' charges when every atom has a published one and they add up, else computed "
                        "(xtb's CM5 charges scaled to OPLS-AA's level, MMFF94 charges without xtb); published: the tables' or an "
                        f"error; computed whatever the tables have: {', '.join(CHARGE_CHOICES[2:])}, or cm5x<number> for CM5 with "
                        "another scale (cm5x1.2)")
    b.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"], help="as md liquid-slab")
    b.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"], help="as md liquid-slab")
    b.add_argument("--overrides", metavar="FILE.json", help="parameters to replace, as md liquid-slab (fitted torsions)")
    b.add_argument("--seed", type=int, default=42, help="seed of the conformer search (default 42, as the MD recipes)")
    b.add_argument("--all", action="store_true", help="print every parameter, not only the fallbacks")
    b.add_argument("--json", action="store_true")
    b.set_defaults(func=_build)
    r = fsub.add_parser("report", help="the provenance report of a built molecule or of an MD run folder")
    r.add_argument("path", help="a folder of ff build, an MD run folder (liquid_setup.json, bulk_setup.json ...), or a molecule.json")
    r.add_argument("--json", action="store_true")
    r.set_defaults(func=_report)
    t = fsub.add_parser("table", help="foyer's OPLS-AA table, which oplsaa-any fetches on first use: where it is, get it now, or take it from a file",
                        description="oplsaa-any reads the general OPLS-AA values from foyer's oplsaa.xml. The file is not part of QuantaBench: it is "
                                    "fetched from GitHub the first time it is needed (0.4 MB), checked and kept on this computer.")
    t.add_argument("--file", metavar="oplsaa.xml", help="take it from this file, for a computer without internet")
    t.set_defaults(func=_table)

    ls = fsub.add_parser("list", help="the force fields QuantaBench offers, or the published values of one",
                         description="Without a name: every force field, what it covers, where its charges come from, what is known about liquids, and whether this "
                                     "computer has it. With one: its published values and their sources. Only oplsaa, oplsaa-pf and oplsaa-any have such a table.")
    ls.add_argument("forcefield", nargs="?", metavar="FORCEFIELD", help="oplsaa, oplsaa-pf or oplsaa-any")
    ls.add_argument("--find", default="", metavar="TEXT", help="only values with all these words in the name, the description, the status or the source")
    ls.add_argument("--kind", type=_kind, nargs="+", action="extend", metavar="KIND", help=_KINDS_HELP)
    ls.add_argument("--units", choices=(KJ, KCAL), default=KJ, help="energy unit of the table (default kJ/mol; --json is always kcal/mol)")
    ls.add_argument("--json", action="store_true")
    ls.set_defaults(func=_list)

    ff_help = f"{', '.join(F.BACKENDS)}; without it oplsaa, and oplsaa-pf for a molecule that oplsaa refuses"
    c = fsub.add_parser("coverage", help="which molecules of a list have published parameters, and which groups the others miss",
                        description="Types every molecule and prints a line for each: the force field used, the grade, how many values are not published, and the groups the "
                                    "published tables miss. A molecule that is refused gets a line with the reason. Nothing is written except the file of -o.")
    c.add_argument("molecules", nargs="*", metavar="MOLECULE", help="a SMILES, a name or CAS RN (PubChem), a table or structure file (all of its molecules), or a "
                                                                    "folder with typed molecules")
    c.add_argument("--file", action="append", default=[], metavar="LIST", help="a table, list or structure file, read as build --file reads it")
    c.add_argument("--smiles-col", metavar="NAME", help="tables: the SMILES column")
    c.add_argument("--id-col", metavar="NAME", help="tables: the id column")
    c.add_argument("--ff", choices=list(F.BACKENDS), default="", metavar="FORCEFIELD", help=ff_help)
    c.add_argument("--charges", type=charge_choice, default="auto", metavar="SCHEME", help="charges of oplsaa-any, as ff build: auto (default) computes them only where the "
                                                                                                     "tables have none, any other scheme for every molecule")
    c.add_argument("--groups", action="store_true", help="also the missing groups, by how many molecules need them, and the best order to add them")
    c.add_argument("-o", "--out", metavar="TABLE.csv", help="write the lines here, with the whole reasons")
    c.add_argument("--json", action="store_true")
    c.set_defaults(func=_coverage)

    m = fsub.add_parser("compare", help="the parameters of several molecules, force fields or runs side by side",
                        description="Puts the parameters of several molecules in one table, or those of one molecule under several force fields or torsion sets. One molecule is "
                                    "compared atom by atom, different molecules by the names of the parameters. A torsion is compared by its energy, so the same torsion in "
                                    "OPLS and in Fourier form is equal. Several values of --ff, --ether-torsions, --charges or --overrides type every molecule once with each.")
    m.add_argument("items", nargs="+", metavar="ITEM", help="a SMILES, a name or CAS RN (PubChem), a structure or table file (its first molecule), a folder of ff build, an "
                                                            "MD run folder, or a molecule.json. Folders are compared as they are")
    m.add_argument("--ff", choices=list(F.BACKENDS), nargs="+", action="extend", metavar="FORCEFIELD", help=ff_help)
    m.add_argument("--ether-torsions", choices=["black2017", "refit2026"], nargs="+", action="extend", help="torsions beside a perfluoroether O, as md liquid-slab")
    m.add_argument("--charges", type=charge_choice, nargs="+", action="extend", metavar="SCHEME", help="charges of oplsaa-any, as ff build")
    m.add_argument("--overrides", nargs="+", action="extend", metavar="FILE.json", help="parameters to replace, as md liquid-slab; none stands for the values without them")
    m.add_argument("--by", choices=["auto", "name", "atoms"], default="auto", help="line the rows up atom by atom (one molecule) or by name; auto chooses")
    m.add_argument("--show", choices=["all", "differ", "shared"], default="all", help="all rows, those that differ, or those every column has")
    m.add_argument("--kind", type=_kind, nargs="+", action="extend", metavar="KIND", help=_KINDS_HELP)
    m.add_argument("--find", default="", metavar="TEXT", help="only rows with all these words in the name, a status or a source")
    m.add_argument("--units", choices=(KJ, KCAL), default=KJ, help="energy unit of the tables (default kJ/mol; --json is always kcal/mol)")
    m.add_argument("-o", "--out", metavar="FILE", help="write the table to FILE.csv or FILE.md, uncut and with the sources in the CSV")
    m.add_argument("--json", action="store_true")
    m.set_defaults(func=_compare)

    from . import cli_ff_fit

    cli_ff_fit.register(fsub)                                         # ff torsion, ff fits


_KINDS_HELP = "only these kinds: Lennard-Jones (lj), charge, bond, angle, torsion, improper"


def _kind(text: str) -> str:
    import argparse

    from .md.ff_compare import kind_of

    try:
        return kind_of(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def resolve(text: str) -> tuple[str, str]:
    """(SMILES, name) of a molecule given as a SMILES, a file or a name."""
    from rdkit import Chem

    from .chem import inputs

    p = Path(text).expanduser()
    if os.path.isfile(p):                                             # Path.is_file raises for a SMILES longer than a file name can be
        items = inputs.read_raw(p)
        if not items:
            raise ValueError(f"{p}: no molecule in this file")
        m = items[0]
        smi = m.smiles or Chem.MolToSmiles(Chem.RemoveHs(m.to_mol()))
        return smi, m.name or p.stem
    if inputs.looks_like_smiles(text) and Chem.MolFromSmiles(text) is not None:
        return text, ""
    if "/" in text or "\\" in text or p.suffix.lower() in (*inputs.FILE_TYPES, ".json"):
        raise ValueError(f"{text}: no such file or folder, and not a SMILES RDKit can read")       # a path is not a name to ask PubChem about
    m = inputs.lookup_name(text)
    return m.smiles, m.name or text


def _print(tm, show_all: bool) -> None:
    from .md import ff_any as A
    from .md import forcefield as F

    g, why = A.grade(tm)
    qi = A.charge_model(tm)
    print(f"{tm.name}  ({tm.smiles})")
    print(f"  Force field: {tm.forcefield}. {tm.label}")
    print(f"  PARAMETER GRADE: {g.upper()}. {why[0].upper() + why[1:]}.")
    if g != A.GRADE_PUBLISHED:
        print(f"  That means: {A.GRADES[g]}.")
    print(f"  Charges: {qi['label']} ({qi['status']}); sum "
          f"{float(tm.charges.sum()):+.4f} e, molecule {f'{tm.formal_charge:+d}' if tm.formal_charge else 0}.")
    for line in F.ether_lines(tm):
        print(f"  {line}")
    s = A.summary(tm)
    names = {"lj": "Lennard-Jones types (per atom)", "charge": "charges (per atom)", "bond": "bonds", "angle": "angles",
             "dihedral": "torsions", "improper": "impropers"}
    for kind, label in names.items():
        if kind in s:
            print(f"  {label + ':':32s}" + ", ".join(f"{n} {st}" for st, n in s[kind].items()))
    rows = [r for r in A.provenance(tm) if show_all or r["status"] in (*A.FALLBACKS, A.TRANSFERRED, "overridden")]
    if rows:
        print("  All parameters:" if show_all else "  Parameters that are not published values:")
        for r in rows:
            val = r["value"] if not isinstance(r["value"], list) else " ".join(f"{v:g}" for v in r["value"])
            print(f"    {r['kind']:9s} {r['name']:34s} x{r['count']:<3d} {val}  [{r['status']}] {str(r['source'])[:150]}")
    fits = A.torsions_to_fit(tm)
    if fits:
        print(f"  Torsions to fit ({len(fits)} bonds), most important first:")
        for r in fits[:12]:
            print(f"    {r['rank']:2d}. bond {r['bond_elements']} {r['bond'][0]}-{r['bond'][1]} ({' / '.join(r['bond_types'])}), {r['status']}, "
                  + ("ring bond" if r["in_ring"] else f"moves {r['heavy_atoms_moved']} heavy atoms") + f": {'; '.join(r['labels'])}")
        if len(fits) > 12:
            print(f"    ... and {len(fits) - 12} more (torsions_to_fit.json)")


def _build(args) -> int:
    from .cli_md import _read_overrides
    from .md import ff_any as A
    from .md import forcefield as F

    try:
        smiles, found = resolve(args.molecule)
        overrides = _read_overrides(args.overrides)
    except (OSError, ValueError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    try:
        mol = F.prepare_molecule(smiles, seed=args.seed)
        tm = F.type_molecule(smiles, args.name or found, A.KEY, mol=mol, overrides=overrides, fccf_torsion=args.fccf_torsion,
                             ions=True, charges=args.charges, ether_torsions=args.ether_torsions)
    except F.ForceFieldError as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    files = A.write_folder(tm, Path(args.out).expanduser()) if args.out else []
    if args.json:
        g, why = A.grade(tm)
        print(json.dumps({"molecule": tm.name, "smiles": tm.smiles, "forcefield": tm.forcefield, "grade": g, "grade_why": why,
                          "counts": A.summary(tm), "charges": tm.options.get("charges", {}), "torsions_to_fit": A.torsions_to_fit(tm),
                          "parameters": A.provenance(tm), "files": [str(f) for f in files]}, indent=1, ensure_ascii=False))
        return 0
    _print(tm, args.all)
    if files:
        print(f"Wrote {', '.join(f.name for f in files)} to {files[0].parent}")
    ether = args.ether_torsions if tm.options.get("ether_torsions") else ""
    if args.ether_torsions and not ether:
        print(f"--ether-torsions {args.ether_torsions} changes nothing: none of the terms this molecule got here is one of those torsions.")
    print(f"Use it in a run with --ff {A.KEY}" + (f" --ether-torsions {ether}" if ether else "") + (" (ions: md water-slab)" if tm.formal_charge else "")
          + "; fitted torsions go in with --overrides.")
    return 0


def _table(args) -> int:
    from .md import ff_table as T

    try:
        if args.file:
            T.put(Path(args.file).expanduser().read_bytes())
        else:
            T.load(log=print)
    except (OSError, T.TableError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    n = T.read(T.load(offline=True))
    print(f"{T.path()}: {len(n['types'])} atom types, {len(n['bonds'])} bonds, {len(n['angles'])} angles, {len(n['propers'])} torsions.")
    print(f"{T.SOURCE}; {T.LICENSE}.")
    return 0


def _report(args) -> int:
    from .md import ff_any as A
    from .md.ff_compare import molecules_in

    path = Path(args.path).expanduser()
    try:
        tms = molecules_in(path)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        print(f"Refused: {path}: {exc}", file=sys.stderr)
        return 2
    if not tms:
        print(f"Refused: {path}: no typed molecule found (a folder of ff build, an MD run folder, or a molecule.json)", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps([{"molecule": tm.name, "smiles": tm.smiles, "forcefield": tm.forcefield, "grade": A.grade(tm)[0],
                           "grade_why": A.grade(tm)[1], "counts": A.summary(tm), "parameters": A.provenance(tm)} for tm in tms],
                         indent=1, ensure_ascii=False))
        return 0
    for tm in tms:
        print(A.report(tm))
    return 0


# ------------------------------------------------------------------------------------------------ text tables
def _width() -> int:
    """Columns of the terminal; 140 when the output goes to a file or a pipe."""
    return max(80, shutil.get_terminal_size(fallback=(140, 24)).columns - 1)


def _cut(text: str, n: int) -> str:
    return text if len(text) <= n else text[:max(n - 1, 0)].rstrip() + "…"


def _line(cells, widths) -> str:
    """One line of a table; a column of width 0 is left out."""
    return "  ".join(f"{_cut(str(c), w):{w}s}" for c, w in zip(cells, widths, strict=True) if w).rstrip()


def _widths(rows, limits) -> list[int]:
    """The width of each column: what its longest text takes, at most its limit."""
    return [min(limit, max((len(str(r[i])) for r in rows), default=0)) for i, limit in enumerate(limits)]


def _wrapped(text: str, indent: str) -> str:
    return textwrap.fill(text, _width(), initial_indent=indent, subsequent_indent=indent, break_long_words=False, break_on_hyphens=False)


def _units_of(kind: str, energy: str) -> str:
    """What the numbers of one kind are, for a line above them."""
    from .md.ff_compare import KIND_LABELS

    return KIND_LABELS[kind] + {"lj": f" (σ in Å, ε in {energy})", "charge": " (e)", "bond": f" (K in {energy}/Å², r0 in Å)", "angle": f" (K in {energy}/rad²)",
                                "dihedral": f" (V1 to V4 in {energy}, zeros left out; or K in {energy} with n and phase)", "improper": f" (K in {energy})"}[kind]


# ----------------------------------------------------------------------------------------------------- ff list
def _list(args) -> int:
    from .md import ff_any as A
    from .md import ff_catalog as CAT
    from .md import ff_compare as FC
    from .md import ff_table as T

    if not args.forcefield:
        if args.find or args.kind:
            print("Refused: --find and --kind search the values of one force field, so name it: ff list oplsaa-pf --find ...", file=sys.stderr)
            return 2
        ffs = [(f, *CAT.available(f.key)) for f in CAT.force_fields()]
        if args.json:
            print(json.dumps([{"key": f.key, "label": f.label, "role": f.role, "available": ok, "why_not": "" if ok else why, "covers": f.covers, "charges": f.charges,
                               "checked": f.checked, "needs": f.needs, "references": f.references, "has_table": f.has_table} for f, ok, why in ffs],
                             indent=1, ensure_ascii=False))
            return 0
        role = {"default": "the default", "automatic fallback": "used by itself for a molecule the default refuses", "choice": "used when asked for",
                "comparison": "for comparison, used when asked for"}
        for f, ok, _why in ffs:
            here = " (not on this computer)" if not ok else " (its table is fetched on first use)" if f.key == A.KEY and not T.path().is_file() else ""
            print(f"{f.key}: {f.label}, {role[f.role]}{here}")
            for text in (f.covers, f"Charges: {f.charges}", f"Liquids: {f.checked}", f.needs if not ok else ""):
                if text:
                    print(_wrapped(text, "    "))
            print()
        print(f"Published values: ff list {' | '.join(CAT.WITH_TABLE)}. Choose one for a run with --ff.")
        return 0
    try:
        values = CAT.table(args.forcefield)
    except (T.TableError, ValueError, OSError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    rows = CAT.find(values, args.find, args.kind)
    if args.json:
        print(json.dumps({"forcefield": args.forcefield, "units": {k: v for k, v in FC.UNITS.items() if k in {r.cell.text_kind for r in rows}},
                          "values": [{"kind": r.kind, "name": r.name, "what": r.what, "form": r.cell.text_kind, "values": list(r.cell.values), "status": r.cell.status,
                                      "source": r.cell.source} for r in rows]}, indent=1, ensure_ascii=False))
        return 0
    for kind in FC.KINDS:
        of_kind = [(r.name, _short(FC.value_text(r.cell, args.units, unit=False)), "" if kind == "dihedral" else r.what, r.cell.status if r.cell.status != "published" else "",
                    _source(r)) for r in rows if r.kind == kind]
        if of_kind:
            print(_units_of(kind, args.units))
            w = _widths(of_kind, (30, 62, 54, 12, 400))
            room = _width() - 2 * sum(1 for x in w if x)              # without the indent and the gaps
            left = room - w[0] - w[1] - w[3]
            if left >= 24:                                            # names and numbers whole, the description and the source share the rest
                w[2], w[4] = _share([w[2], w[4]], left)
            else:
                w = _share(w, room)
            for r in of_kind:
                print("  " + _line(r, w))
            print()
    own = sum(r.cell.status != "published" for r in rows)
    print(_wrapped((f"{len(rows)} of " if len(rows) != len(values) else "") + f"{len(values)} values of {args.forcefield}"
                   + (f", {own} of them QuantaBench's own fits and rules (transferred)" if own else "") + ".", ""))
    if any(r.kind in ("bond", "angle") for r in rows):
        print(_K_NOTE)
    return 0


def _short(text: str) -> str:
    """A torsion without the V that are 0: "V3 1.26" for "V1 0, V2 0, V3 1.26, V4 0"."""
    return ", ".join(x for x in text.split(", ") if not x.endswith(" 0")) if text.startswith("V1 ") else text


def _source(v) -> str:
    """The source without the name and the description, which stand beside it."""
    text = v.cell.source.split(f" ({v.what}): ", 1)[-1]
    return text.split(f"OPLS-AA {v.kind} {v.name}: ", 1)[-1]


_K_NOTE = "K of a bond or angle is LAMMPS' K, E = K (x - x0)², half the k of GROMACS files."


# ------------------------------------------------------------------------------------------------- ff coverage
def _progress(done: int, total: int) -> None:
    if sys.stderr.isatty() and total > 5:
        print(f"\r{done} of {total}" + ("\r" + " " * 24 + "\r" if done == total else ""), end="", file=sys.stderr, flush=True)


def _coverage(args) -> int:
    from .chem import inputs
    from .md import ff_any as A
    from .md import ff_census as CENSUS
    from .md import ff_compare as FC

    choice = FC.Choice(ff=args.ff, charges=args.charges)
    found: list = []                                                  # an entry that is ready, or (id, name, SMILES) to type
    try:
        for path in [*args.file, *(m for m in args.molecules if os.path.isfile(Path(m).expanduser()) and Path(m).suffix.lower() != ".json")]:
            for m in inputs.read_file(Path(path).expanduser(), args.smiles_col, args.id_col, log=lambda text: print(text, file=sys.stderr)):
                found.append((m.id, m.name or m.id, m.smiles or _smiles_of(m)))
    except (OSError, ValueError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    for text in args.molecules:
        p = Path(text).expanduser()
        try:
            if os.path.isdir(p) or (os.path.isfile(p) and p.suffix.lower() == ".json"):
                found += FC.read_entries(p)
            elif not os.path.isfile(p):
                smiles, name = resolve(text)
                found.append(("", name or smiles, smiles))
        except (OSError, ValueError) as exc:
            found.append(FC.Entry(text, "", None, error=_one_line(exc).removeprefix(f"{text}: "), choice=choice))
    if not found:
        print("Refused: no molecule given (SMILES or names, or --file LIST)", file=sys.stderr)
        return 2
    typed = iter(FC.type_many([x for x in found if isinstance(x, tuple)], choice, _progress, quick=True))
    entries = [next(typed) if isinstance(x, tuple) else x for x in found]
    if args.out:
        try:
            _save(Path(args.out).expanduser(), FC.coverage_csv(entries))
        except OSError as exc:
            print(f"Refused: {exc}", file=sys.stderr)
            return 2
    tables = args.ff in ("", "oplsaa", "oplsaa-pf")                   # these refuse for the groups they lack; any other force field has its own reasons
    need = [e.groups if tables else e.missing for e in entries]
    lacking = [(i, g, entries[i].error) for i, g in enumerate(need) if g and not set(g) & set(CENSUS.NOT_GROUPS)]
    groups, order = CENSUS.groups_table(lacking), CENSUS.greedy([frozenset(g) for _i, g, _w in lacking])
    if args.json:
        print(json.dumps({"forcefield": choice.label(), "molecules": [FC.entry_json(e) for e in entries],
                          "missing_groups": [{"group": g.name, "needed_by": g.needed_by, "alone": g.alone, "molecules": list(g.molecules)} for g in groups],
                          "best_order": [{"group": g, "unlocks": n, "unlocked_so_far": total} for g, n, total in order]}, indent=1, ensure_ascii=False))
        return 0
    head = ("Molecule", "Force field", "Grade", "Not published", "Charges", "Missing groups, or why it is refused")
    unnamed = {*CENSUS.NOT_GROUPS, CENSUS.UNKNOWN}
    by_groups = tables and args.charges == "auto"                     # else a refusal is not about the groups
    rows = [(e.name, e.forcefield if e.tm is not None else "", e.grade or "refused", f"{e.not_published} of {e.scored}" if e.tm is not None else "", e.charges,
             "; ".join(e.missing) if set(e.missing) - unnamed and (by_groups or e.tm is not None) else e.error) for e in entries]
    w = _widths([head, *rows], (34, 27, 16, 13, 18, 1000))
    room = _width() - sum(w[:5]) - 10
    below = room < min(w[5], 30)                                      # a narrow terminal: the reason goes under its line, so that names and force fields stay whole
    w = [*_share(w[:5], _width() - 8), 0] if below else [*w[:5], room]
    for r in [head, *rows]:
        if below:
            print(_line(r, w) + (f"\n{_wrapped(r[5], '    ')}" if r[5] else ""))
            continue
        why, *more = textwrap.wrap(r[5], w[5], break_on_hyphens=False) or [""]
        for line in ((*r[:5], why), *(("",) * 5 + (x,) for x in more)):
            print(_line(line, w))
    n = {g: sum(e.grade == g for e in entries) for g in (*A.GRADES, "")}
    print(f"\n{len(entries)} molecule{'s' if len(entries) != 1 else ''}: " + ", ".join(f"{k} {g or 'refused'}" for g, k in n.items() if k) + ".")
    if args.ff != A.KEY and any(e.tm is None and e.smiles and not set(e.groups) & set(CENSUS.NOT_GROUPS) for e in entries):
        print(_wrapped(f"{A.KEY} types most of what the published tables refuse, with labelled fallbacks: --ff {A.KEY}.", ""))
    if args.groups and lacking:
        have, of = sum(bool(e.smiles) and not e.groups for e in entries), len(entries)      # not a SMILES that cannot be read, or a salt
        if not tables:                                                # only the molecules counted above, which that force field refuses or lacks values for
            have, of = 0, len(lacking)
        print("\nGroups that oplsaa-pf has no parameters for" + ("" if tables else f", in the {of} molecule{'s' if of != 1 else ''} with a gap"))
        rows = [("Missing group", "Molecules that need it", "It alone is missing"), *((g.name, g.needed_by, g.alone) for g in groups)]
        w = _share(_widths(rows, (90, 22, 22)), _width() - 6)
        for r in rows:
            print("  " + _line(r, w))
        rows = [("Best order to add them", "Covers", "Covered by oplsaa-pf then"), *((g, f"+{k}", f"{have + total} of {of}") for g, k, total in order)]
        w = _share(_widths(rows, (90, 22, 25)), _width() - 6)
        print()
        for r in rows:
            print("  " + _line(r, w))
    elif args.groups:
        print("No molecule here lacks a group with published parameters.")
    if args.out:
        print(f"Wrote {args.out}")
    return 0


def _one_line(exc) -> str:
    return " ".join(str(exc).split())


def _smiles_of(item) -> str:
    from rdkit import Chem

    return Chem.MolToSmiles(Chem.RemoveHs(item.to_mol()))


def _save(path: Path, text: str) -> None:
    """A table for people: the mark at the start of a CSV file tells a spreadsheet program that it is UTF-8 (σ, Å)."""
    with path.open("w", encoding="utf-8-sig" if path.suffix.lower() == ".csv" else "utf-8", newline="") as fh:
        fh.write(text)


# -------------------------------------------------------------------------------------------------- ff compare
def _choices(args) -> list:
    """Every combination of the options that can have several values."""
    from .md import forcefield as F
    from .md.ff_compare import Choice, read_overrides

    ffs = args.ff or [""]
    if any(c != "auto" for c in args.charges or ()) and "oplsaa-any" not in ffs:      # an option no column can take is not dropped without a word
        raise ValueError("--charges is for --ff oplsaa-any (the other force fields have their own charges)")
    if args.ether_torsions and not any(ff in ("", *F.ETHER_BACKENDS) for ff in ffs):
        raise ValueError(f"--ether-torsions is for --ff {' and '.join(F.ETHER_BACKENDS)}")
    files = ["" if f.lower() == "none" else f for f in args.overrides or [""]]
    for f in files:
        read_overrides(f)                                             # a missing or broken file is said before anything is typed
    out = []
    for ff in dict.fromkeys(ffs):
        for charges in dict.fromkeys(args.charges or ["auto"]) if ff == "oplsaa-any" else ("auto",):
            for ether in dict.fromkeys(args.ether_torsions or [""]) if ff in ("", *F.ETHER_BACKENDS) else ("",):
                out += [Choice(ff=ff, charges=charges, ether_torsions=ether, overrides_file=f) for f in dict.fromkeys(files)]
    return out


def _entries(args) -> list:
    """The entries of ``ff compare``: folders as they are, molecules typed once with each choice. Perfluoroether torsion sets are tried only on a molecule
    that has such torsions, so that no column comes twice."""
    from .chem import inputs
    from .md import ff_compare as FC
    from .md import forcefield as F

    choices, out = _choices(args), []
    for text in args.items:
        p = Path(text).expanduser()
        try:
            if os.path.isdir(p) or (os.path.isfile(p) and p.suffix.lower() == ".json"):
                out += FC.read_entries(p)
                continue
            smiles, name = resolve(text)
            if os.path.isfile(p) and (n := len(inputs.read_raw(p))) > 1:
                print(f"{p.name}: the first of its {n} molecules is taken (ff coverage reads them all).", file=sys.stderr)
        except (OSError, ValueError) as exc:
            out.append(FC.Entry(text, "", None, error=_one_line(exc).removeprefix(f"{text}: ")))
            continue
        same: set[tuple] = set()
        for c in choices:
            what = (c.ff, c.charges, c.overrides_file)
            if what in same:
                continue
            e = FC.type_one(smiles, name, c)
            out.append(e)
            if e.tm is not None and not F.recorded_ether_torsions(e.tm):
                same.add(what)
    return out


def _compare(args) -> int:
    from .md import ff_compare as FC

    out = Path(args.out).expanduser() if args.out else None
    if out is not None and out.suffix.lower() not in (".csv", ".md"):
        print(f"Refused: -o {args.out}: the file name has to end in .csv or .md", file=sys.stderr)
        return 2
    try:
        entries = _entries(args)
    except ValueError as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    typed, refused = [e for e in entries if e.tm is not None], [e for e in entries if e.tm is None]
    c = FC.compare(entries, "name" if args.by == "auto" and len(typed) == 1 else args.by)
    rows = FC.select(c, args.show, args.kind, args.find)
    if out is not None and typed:
        try:
            _save(out, (FC.rows_to_markdown if out.suffix.lower() == ".md" else FC.rows_to_csv)(c, rows, args.units))
        except OSError as exc:
            print(f"Refused: {exc}", file=sys.stderr)
            return 2
    if args.json:
        print(json.dumps({"entries": [FC.entry_json(e) for e in typed], "refused": [FC.entry_json(e) for e in refused], **FC.to_json(c, rows)}, indent=1, ensure_ascii=False))
        return 0 if typed else 2
    for e in refused:
        ff = f" with {e.choice.label().replace('default', 'the default force field', 1)}" if e.smiles and e.choice != FC.Choice() else ""
        print(f"Refused: {e.name}{ff}: {e.error}", file=sys.stderr)
    if not typed:
        return 2
    split = FC.split_headings(typed)
    one = len({name for name, _what in split}) == 1 and len(typed) > 1 and all(what for _name, what in split[1:])
    heads = [what or "no. 1" for _name, what in split] if one else c.headings
    if one:
        print(f"{typed[0].name}" + (f"  ({typed[0].smiles})" if typed[0].smiles != typed[0].name else ""))
    for h, e in zip(heads, typed, strict=True):
        print(f"  {h}: " + (f"{e.forcefield}, " if e.forcefield not in h else "") + f"{e.grade} ({e.not_published} of {e.scored} values are not published), charges {e.charges}")
    print((_wrapped(c.note, "") + "\n") if len(typed) > 1 else "")
    n = sum(r.differs for r in rows)
    stars = 0 < n < len(rows)                                         # a mark on every row would say nothing
    _print_rows(c, rows, heads, args.units, stars)
    text = f"{len(rows)} parameter{'s' if len(rows) != 1 else ''}"
    if len(typed) > 1:
        gone = sum(r.missing for r in rows)
        text += f", {n} differ{'s' if n == 1 else ''}" + (" (marked *)" if stars else "") + (f", {gone} of them because a column has none" if gone else "")
    print(text + (f"; {len(c.rows)} without the filter" if len(rows) != len(c.rows) else "") + ".")
    if found := sorted({x.status for r in rows for x in r.cells if _own(x)}):
        print(f"†: not a published value ({', '.join(found)}). A CSV file (-o) and --json have the status and the source of every value.")
    if any(r.kind in ("bond", "angle") for r in rows):
        print(_K_NOTE)
    if out is not None:
        print(f"Wrote {out}")
    return 0


_DAGGER = " †"


def _own(cell) -> bool:
    """Whether a value is marked: it is not a published one (and not the 0 of a torsion that a force field leaves out)."""
    from .md.ff_any import PUBLISHED

    return cell is not None and cell.status not in ("", PUBLISHED)


def _print_rows(c, rows, heads, energy: str, stars: bool) -> None:
    """The rows, one block for as many columns as fit beside each other with at least 26 characters for each. A block leaves out the rows that all of its
    columns lack, and a column that has none of the rows is only named. ``stars`` marks the rows that differ."""
    from .md import ff_compare as FC

    if not rows:
        return
    texts = [["none" if x is None else _short(t) + (_DAGGER if _own(x) else "") for x, t in zip(r.cells, FC.row_texts(r, energy, unit=False), strict=True)] for r in rows]
    names = [r.name for r in rows]
    shown = [i for i in range(len(heads)) if any(r.cells[i] is not None for r in rows)]
    if c.by == "name":                                                # say what an atom type is where that takes no room from the values
        said = [f"{r.name}, {FC.what(r)}" if r.kind == "lj" and FC.what(r) else r.name for r in rows]
        if sum(max(len(heads[i]), *(len(t[i]) for t in texts)) + 2 for i in shown) + min(44, max(len(n) for n in said)) + 4 <= _width():
            names = said
    first = min(44 if c.by == "name" else 34, max(len(n) for n in names))
    room = _width() - first - 4
    fit = max(1, room // 28)
    for start in range(0, len(shown), fit):
        cols = shown[start:start + fit]
        w = _share([max(len(heads[i]), *(len(t[i]) for t in texts)) for i in cols], room - 2 * len(cols))
        if fit < len(shown):
            print(f"Columns {start + 1} to {start + len(cols)} of {len(shown)}" if len(cols) > 1 else f"Column {start + 1} of {len(shown)}")
        print("    " + _line(["", *(heads[i] for i in cols)], [first, *w]))
        kind = ""
        for name, r, t in zip(names, rows, texts, strict=True):
            if all(r.cells[i] is None for i in cols):
                continue
            if r.kind != kind:
                kind = r.kind
                print(_units_of(kind, energy))
            cells = [_cut(t[i].removesuffix(_DAGGER), n - len(_DAGGER)) + _DAGGER if t[i].endswith(_DAGGER) else t[i] for i, n in zip(cols, w, strict=True)]
            print(f"  {'*' if stars and r.differs else ' '} " + _line([name, *cells], [first, *w]))
        print()
    if len(shown) < len(heads):
        print(f"Without such parameters: {', '.join(h for i, h in enumerate(heads) if i not in shown)}.\n")


def _share(wanted: list[int], room: int) -> list[int]:
    """Column widths that add up to at most ``room``: a narrow column keeps what it needs, and the wide ones share the rest."""
    out, left = [0] * len(wanted), room
    for k, i in enumerate(sorted(range(len(wanted)), key=lambda i: wanted[i])):
        out[i] = min(wanted[i], max(left // (len(wanted) - k), 8))
        left -= out[i]
    return out
