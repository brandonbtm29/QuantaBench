"""``quantabench-cli ff build`` and ``ff report``: force-field parameters for any organic molecule, with the source of every
number and a grade (FF-PIPE, ``md.ff_any``).

    quantabench-cli ff build "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F" -o butyl_hfb          # types, charges, report, torsions to fit
    quantabench-cli ff build perfluorotriethylamine --charges mmff                     # a name (PubChem); no xtb needed
    quantabench-cli ff build molecule.sdf -o out --json
    quantabench-cli ff report butyl_hfb                                                # the report of a build or of an MD run folder

``ff build`` uses the force field ``oplsaa-any``; an MD run uses the same parameters with ``--ff oplsaa-any`` (``md liquid-slab``,
``md bulk-liquid``, ``md water-slab`` ...). Fitted torsions go back in with ``--overrides``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path


def register(sub) -> None:
    from .md.ff_any import CHARGE_CHOICES, charge_choice

    p = sub.add_parser("ff", help="force-field parameters for any organic molecule, with every number's source and a grade")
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


def resolve(text: str) -> tuple[str, str]:
    """(SMILES, name) of a molecule given as a SMILES, a file or a name."""
    from rdkit import Chem

    from .chem import inputs

    p = Path(text).expanduser()
    if p.is_file():
        items = inputs.read_raw(p)
        if not items:
            raise ValueError(f"{p}: no molecule in this file")
        m = items[0]
        smi = m.smiles or Chem.MolToSmiles(Chem.RemoveHs(m.to_mol()))
        return smi, m.name or p.stem
    if inputs.looks_like_smiles(text) and Chem.MolFromSmiles(text) is not None:
        return text, ""
    m = inputs.lookup_name(text)
    return m.smiles, m.name or text


def _print(tm, show_all: bool) -> None:
    from .md import ff_any as A
    from .md import forcefield as F

    g, why = A.grade(tm)
    qi = tm.options.get("charges") or {}
    print(f"{tm.name}  ({tm.smiles})")
    print(f"  Force field: {tm.forcefield}. {tm.label}")
    print(f"  PARAMETER GRADE: {g.upper()}. {why[0].upper() + why[1:]}.")
    if g != A.GRADE_PUBLISHED:
        print(f"  That means: {A.GRADES[g]}.")
    print(f"  Charges: {qi.get('label', 'the force field own charges')} ({qi.get('status', A.PUBLISHED)}); sum "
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


SETUP_FILES = ("molecule.json", "liquid_setup.json", "bulk_setup.json", "transport_setup.json", "water_slab_setup.json",
               "solvation_setup.json", "water_surface_setup.json")


def _molecules(path: Path) -> list:
    """The typed molecules a folder or JSON file holds."""
    from .md.forcefield import TypedMolecule

    files = [path] if path.is_file() else [path / n for n in SETUP_FILES if (path / n).is_file()] or sorted(path.glob("*_setup.json"))
    out = []
    for f in files:
        data = json.loads(f.read_text(encoding="utf-8"))

        def walk(x) -> None:
            if isinstance(x, dict):
                if {"atom_types", "lj_types", "charges", "elements"} <= set(x):
                    out.append(TypedMolecule.from_dict({k: v for k, v in x.items() if k in TypedMolecule.__dataclass_fields__}))
                    return
                for v in x.values():
                    walk(v)
            elif isinstance(x, list):
                for v in x:
                    walk(v)

        walk(data)
    return out


def _report(args) -> int:
    from .md import ff_any as A

    path = Path(args.path).expanduser()
    try:
        tms = _molecules(path)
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
