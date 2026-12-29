"""``quantabench-cli monolayer``: a close-packed monolayer of each molecule, from its projected area.

    quantabench-cli monolayer SMILES [SMILES ...]          quick MMFF94s conformers, Boltzmann-averaged areas
    quantabench-cli monolayer --run FOLDER [--ids ID ...]  a run folder's descriptors (built molecules)
    quantabench-cli monolayer --area A2 [--molar-mass M]   a typed projected area
        [--orientation upright|flat|random|all] [--packing hexagonal|rsa|F] [--amount "5 mg"] [--surface-m2 S]
        [--conformers 10] [--radii bondi|spartan] [--best] [--json]

A SMILES may carry a name: ``PFOA:OC(=O)C(F)(F)...``. ``--surface-m2`` is a surface in m²: with a sorbent's BET
area (m²/g) the answer is the capacity per gram of sorbent. The numbers and their meaning: ``chem.monolayer``.
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

from .chem import monolayer as ML
from .chem import projected_area as PA


def register(sub) -> None:
    p = sub.add_parser("monolayer", help="area per molecule and maximum surface excess (Γmax) of a close-packed "
                                         "monolayer, from projected areas",
                       description=__doc__.split("\n\n", 1)[0])
    p.add_argument("smiles", nargs="*", help="SMILES (NAME:SMILES to name one)")
    p.add_argument("--run", metavar="FOLDER", help="a run folder: its molecules' proj_area_* descriptors")
    p.add_argument("--ids", nargs="+", metavar="ID", help="with --run: only these molecules")
    p.add_argument("--area", type=float, metavar="A2", help="a projected area (Å²) instead of a molecule")
    p.add_argument("--molar-mass", type=float, metavar="G_PER_MOL", help="with --area: the molar mass, for masses")
    p.add_argument("--orientation", default=ML.DEFAULT_ORIENTATION, choices=[*ML.ORIENTATIONS, "all"],
                   help="upright = minimum projected area (default), flat = maximum, random = mean")
    p.add_argument("--packing", default="hexagonal",
                   help="packing fraction: hexagonal (0.9069, default), rsa (0.547) or a number in (0, 1]")
    p.add_argument("--amount", metavar="AMOUNT", help='an amount to spread out, e.g. "5 mg", "2 umol": the area it '
                                                      "covers")
    p.add_argument("--surface-m2", type=float, metavar="S", help="a surface (m²): how much fits on it (a BET area "
                                                                 "in m²/g gives the amount per gram of sorbent)")
    p.add_argument("--conformers", type=int, default=10, help="with SMILES: conformers to average (default 10)")
    p.add_argument("--radii", choices=["bondi", "spartan"], help="with SMILES: radii set (default: Settings > "
                                                                  "Surfaces & radii)")
    p.add_argument("--best", action="store_true", help="the lowest conformer's areas, not the Boltzmann average")
    p.add_argument("--json", action="store_true", help="print JSON")
    p.set_defaults(func=_monolayer)


def _named(arg: str) -> tuple[str, str]:
    """``(name, SMILES)`` of "NAME:SMILES", else ``(arg, arg)``."""
    m = re.fullmatch(r"([A-Za-z][\w\-]*):(.+)", arg)
    if m:
        from rdkit import Chem, RDLogger

        RDLogger.DisableLog("rdApp.*")
        try:
            if Chem.MolFromSmiles(arg) is None and Chem.MolFromSmiles(m.group(2)) is not None:
                return m.group(1), m.group(2)
        finally:
            RDLogger.EnableLog("rdApp.*")
    return arg, arg


def _has_areas(d: dict) -> bool:
    try:
        return all(math.isfinite(float(d[f"{k}_boltz"])) for k in PA.KEYS)
    except (KeyError, TypeError, ValueError):
        return False


def _run_rows(folder: Path, ids) -> list[tuple[str, dict, str]]:
    """``(id, descriptors, note)`` of a run folder's built molecules; areas computed from the conformer files for
    molecules built before the projected areas existed."""
    from .chem import jobs
    from .chem import radii as radii_mod

    table = folder / "descriptors.csv"
    rows: dict[str, dict] = {}
    if table.is_file():
        with table.open(encoding="utf-8", newline="") as fh:
            rows = {r["id"]: r for r in csv.DictReader(fh) if r.get("id")}
    else:
        rows = {mid: desc for mid, _summary, desc in jobs.stored_tables(folder)}
    if ids:
        missing = [i for i in ids if i not in rows]
        if missing:
            raise ValueError(f"not in {folder.name}: {', '.join(missing)}")
        rows = {i: rows[i] for i in ids}
    config: dict = {}
    out = []
    for mid, d in rows.items():
        note = ""
        if not _has_areas(d):
            if not config:
                with jobs._read_store(folder) as store:
                    config = (store.get_run() or {}).get("config") or {"radii_set": "bondi"}
            res = jobs.load_result(folder, mid)
            if res.mol is None or not res.conformers:
                out.append((mid, d, "no conformers"))
                continue
            r = radii_mod.radii([a.GetAtomicNum() for a in res.mol.GetAtoms()], config.get("radii_set") or "bondi",
                                config.get("radii_overrides") or {})
            d = {**d, **ML.ensemble_areas(res.mol, [c.conf_id for c in res.conformers],
                                          [c.weight for c in res.conformers], r)}
            note = "areas computed from the conformer file"
        out.append((mid, d, note))
    return out


def _monolayer(args) -> int:
    try:
        packing = ML.packing_fraction(args.packing)
        sources = sum(bool(x) for x in (args.smiles, args.run, args.area is not None))
        if sources != 1:
            raise ValueError("give SMILES, --run FOLDER or --area A2 (one of them)")
        orientations = list(ML.ORIENTATIONS) if args.orientation == "all" else [args.orientation]
        suffix = "_best" if args.best else "_boltz"
        layers: list[tuple[str, ML.Monolayer, str]] = []
        if args.area is not None:
            layers.append(("typed", ML.Monolayer(args.area, packing, args.molar_mass, "typed"), ""))
        else:
            if args.run:
                rows = _run_rows(Path(args.run).expanduser(), args.ids)
            else:
                radii_set, overrides = ML.settings_radii(args.radii)
                rows = []
                for arg in args.smiles:
                    name, smi = _named(arg)
                    d = ML.descriptors_for_smiles(smi, args.conformers, radii_set, overrides)
                    rows.append((name, d, ML.estimate_note(d, radii_set)))
            for mid, d, note in rows:
                for o in orientations:
                    try:
                        layers.append((mid, ML.from_descriptors(d, o, packing, suffix), note))
                    except ValueError as exc:
                        layers.append((mid, None, str(exc)))
        out = []
        for mid, layer, note in layers:
            if layer is None:
                out.append({"id": mid, "error": note})
                continue
            amount = ML.parse_amount(args.amount, layer.molar_mass) if args.amount else None
            out.append({"id": mid, **layer.summary(amount, args.surface_m2), **({"note": note} if note else {})})
    except (ValueError, OSError) as exc:
        print(f"monolayer: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(out, indent=1))
    else:
        _print(format_table(out, packing))
    return 0 if all("error" not in r for r in out) else 1


def format_table(rows: list[dict], packing: float) -> str:
    """The CLI's text table."""
    head = ["id", "orientation", "A_proj Å²", "area/molecule Å²", "Γmax µmol/m²", "Γmax mg/m²", "molecules/nm²"]
    extra_amount = any("area_covered_m2" in r for r in rows)
    extra_surface = any("fits_umol" in r for r in rows)
    if extra_amount:
        head.append("covers m²")
    if extra_surface:
        head += ["fits µmol", "fits mg"]
    lines = []
    for r in rows:
        if "error" in r:
            lines.append([r["id"], "error: " + r["error"]])
            continue
        mg = r["gamma_max_mg_m2"]
        line = [r["id"], r["orientation"], f"{r['projected_area_A2']:.1f}", f"{r['area_per_molecule_A2']:.1f}",
                f"{r['gamma_max_umol_m2']:.3f}", f"{mg:.3f}" if mg is not None else "-",
                f"{r['molecules_per_nm2']:.3f}"]
        if extra_amount:
            line.append(f"{r['area_covered_m2']:.4g}" if "area_covered_m2" in r else "-")
        if extra_surface:
            line += [f"{r['fits_umol']:.4g}" if "fits_umol" in r else "-",
                     f"{r['fits_mg']:.4g}" if r.get("fits_mg") is not None else "-"]
        lines.append(line)
    widths = [max(len(str(x[i])) for x in [head] + [ln for ln in lines if len(ln) == len(head)]) for i in
              range(len(head))]
    text = ["  ".join(str(h).ljust(w) for h, w in zip(head, widths)).rstrip()]
    for ln in lines:
        text.append("  ".join(str(x).ljust(w) for x, w in zip(ln, widths)).rstrip() if len(ln) == len(head)
                    else "  ".join(ln))
    notes = list(dict.fromkeys(f"{r['id']}: {r['note']}" for r in rows if r.get("note")))
    text.append(f"packing fraction {packing:.4f}; Γmax is an upper bound (real monolayers are looser)")
    text += [f"note: {n}" for n in notes]
    return "\n".join(text)


def _print(text: str) -> None:
    """Print, replacing what the console's encoding cannot show (Å, µ, Γ in a cp1252 console)."""
    try:
        print(text)
    except UnicodeEncodeError:
        enc = sys.stdout.encoding or "ascii"
        print(text.encode(enc, "replace").decode(enc, "replace"))
