"""The property recipes' results for many molecules, as columns to join to a table (COL-1): the pKa, the partition coefficients, the surface activity
and the weakest bond of every molecule of a run or a list.

    kinds = ["pka", "partition"]
    rows = run(queries, kinds, ph=7.4, jobs=4)               # one dict per molecule, with its id
    write_csv("computed.csv", rows, columns(kinds))

``KINDS`` says what there is. A build has the molecule in the form it has at its pH; these recipes want the neutral one, so an ion is
given its protons back first, and ``computed_note`` says so; the surface activity alone takes the ion as it is. What one molecule cannot do
is a note in its row, never the end of the list.
"""

from __future__ import annotations

import csv
import os
import threading
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

NOTE = "computed_note"


class ExtraError(ValueError):
    """A kind that does not exist, or whose program is missing."""


@dataclass(frozen=True)
class Kind:
    key: str
    label: str
    tip: str
    time: str                                # for one molecule
    columns: tuple[str, ...]
    available: Callable[[], tuple[bool, str]]
    compute: Callable[[str, dict, Callable[[], bool] | None], dict]     # neutral SMILES, options -> {column: value}, NOTE for a remark
    as_given: bool = False                   # in the form the run has it, an ion as an ion


def _pka_available():
    from . import pka

    return pka.available()


def _pka(smiles: str, options: dict, should_stop) -> dict:
    from . import pka as X

    out: dict = {}
    try:
        r = X.compute(smiles, threads=1, should_stop=should_stop)
    except X.PkaError as exc:
        if "no acid hydrogen" in str(exc):
            return {"ionized_fraction": 0.0}
        raise
    ph, neutral, unknown = float(options.get("ph", 7.4)), 1.0, []
    for sites, a, b in ((r.acids, "pka_acid", "acid"), (r.bases, "pkah_base", "base")):
        if not sites:
            continue
        first = X.strongest(sites)
        if first is None or first.share(ph) is None:                       # a group without a line, alone or beside one that has it
            unknown += [s.label for s in sites if s.best is None]
            first = next((s for s in sites if s.best is not None), sites[0])
        out[f"{b}_group"] = first.label
        if first.best is not None:
            out |= {a: round(first.best, 2), f"{a}_error": round(first.best_error, 2)}
        neutral *= 1.0 - (first.share(ph) or 0.0)
    if unknown:
        out[NOTE] = f"no line for its {', '.join(dict.fromkeys(unknown))}"
    else:
        out["ionized_fraction"] = round(1.0 - neutral, 4)
    return out


def _partition_available():
    from . import partition

    return partition.available()


def _partition(smiles: str, options: dict, should_stop) -> dict:
    from . import partition as P

    p = P.compute(smiles, conformers=int(options.get("conformers", P.DEFAULT_CONFORMERS)), should_stop=should_stop)
    return {"log_kaw_cpcmx": round(p.log_kaw, 3), "log_kow_cpcmx": round(p.log_kow, 3), "log_koa_cpcmx": round(p.log_koa, 3),
            "dG_water_kcal": round(p.dG["water"] + p.correction("water"), 3), "dG_octanol_kcal": round(p.dG["octanol"] + p.correction("octanol"), 3)}


def _bonds_available():
    from . import bond_strength as B

    return B.available(B.GXTB)


def _bonds(smiles: str, options: dict, should_stop) -> dict:
    from . import bond_strength as B

    r = B.compute(smiles, B.GXTB, should_stop=should_stop)
    heavy = [s for s in r.strengths if "H" not in s.bond.label.split("-")]
    w = r.weakest
    out = {"weakest_bond": w.bond.label, "weakest_bond_kcal": round(w.bde_kcal, 1)}
    if heavy:
        h = min(heavy, key=lambda s: s.bde_kcal)
        out |= {"weakest_heavy_bond": h.bond.label, "weakest_heavy_bond_kcal": round(h.bde_kcal, 1)}
    return out


def _always():
    return True, ""


def _surface(smiles: str, options: dict, should_stop) -> dict:
    from . import surface_activity as S

    e = S.estimate(smiles)
    return {"log_kia_estimate": round(e.log_kia, 2), "tension_falls_at_mg_L": float(f"{1e3 * e.fall * e.molar_mass:.3g}")} | (
        {NOTE: "; ".join(e.notes)} if e.notes else {})


KINDS: dict[str, Kind] = {k.key: k for k in (
    Kind("pka", "pKa of the strongest acid and base, charged share at the pH",
         "GFN2-xTB energies on lines fitted to IUPAC's values, each with the mean error of its kind of group (docs/PKA.md)", "a few seconds",
         ("pka_acid", "pka_acid_error", "acid_group", "pkah_base", "pkah_base_error", "base_group", "ionized_fraction"), _pka_available, _pka),
    Kind("partition", "log Kaw, log Kow, log Koa of the neutral molecule",
         "GFN2-xTB conformers and CPCM-X solvation (docs/PARTITION.md): for neutral PFAS log Kaw is about 0.4 off on average", "about a minute",
         ("log_kaw_cpcmx", "log_kow_cpcmx", "log_koa_cpcmx", "dG_water_kcal", "dG_octanol_kcal"), _partition_available, _partition),
    Kind("surface", "How strongly it gathers at the surface of water (log K_ia)",
         "from the molar volume and the charge (docs/SURFACE_ACTIVITY.md): 0.4 log units off on average; K_ia in cm, without salt", "no time",
         ("log_kia_estimate", "tension_falls_at_mg_L"), _always, _surface, as_given=True),
    Kind("bonds", "The weakest bond and its strength",
         "g-xTB, for ranking (docs/BOND_STRENGTHS.md): of all single bonds outside a ring, and of those between two heavy atoms", "about a minute",
         ("weakest_bond", "weakest_bond_kcal", "weakest_heavy_bond", "weakest_heavy_bond_kcal"), _bonds_available, _bonds),
)}


def kinds(keys: Iterable[str]) -> list[Kind]:
    out = []
    for k in keys:
        k = k.strip().lower()
        if k not in KINDS:
            raise ExtraError(f"{k!r}: one of {', '.join(KINDS)}")
        if KINDS[k] not in out:
            out.append(KINDS[k])
    return out


def columns(keys: Iterable[str]) -> list[str]:
    return [c for k in kinds(keys) for c in k.columns]


def neutral_form(smiles: str) -> tuple[str, bool]:
    """(the neutral molecule's SMILES, whether it was an ion). Raises ``ValueError`` for a salt or what is no molecule."""
    from rdkit import Chem

    from .pka import molecule

    mol, changed = molecule(smiles)
    return Chem.MolToSmiles(mol), changed


def one(ident: str, smiles: str, wanted: Sequence[Kind], options: dict, should_stop=None) -> dict:
    row: dict = {"id": ident}
    notes = []
    try:
        neutral, changed = neutral_form(smiles)
    except ValueError as exc:
        return row | {NOTE: str(exc).splitlines()[0]}
    if changed and not all(k.as_given for k in wanted):
        notes.append("of the neutral form")
    for k in wanted:
        if should_stop is not None and should_stop():
            break
        try:
            got = k.compute(smiles if k.as_given else neutral, options, should_stop)
            if said := got.pop(NOTE, ""):
                notes.append(f"{k.key}: {said}")
            row |= got
        except Exception as exc:  # noqa: BLE001 - what one molecule cannot do is a note in its row
            notes.append(f"{k.key}: {str(exc).splitlines()[0] if str(exc) else type(exc).__name__}")
    return row | {NOTE: "; ".join(notes)}


def run(queries, keys: Iterable[str], *, ph: float = 7.4, jobs: int = 0, progress: Callable[[int, str], None] | None = None,
        on_row: Callable[[dict], None] | None = None, should_stop: Callable[[], bool] | None = None) -> list[dict]:
    """A row per query (an ``id`` and a ``smiles``), in their order, ``jobs`` molecules at a time (default: half of the processor's cores). A stopped
    run returns the rows it finished."""
    wanted = kinds(keys)
    for k in wanted:
        ok, why = k.available()
        if not ok:
            raise ExtraError(f"{k.label}: {why}")
    queries = [q for q in queries if q.smiles]
    options = {"ph": ph}
    lock = threading.Lock()
    done = 0

    def work(q) -> dict | None:
        nonlocal done
        if should_stop is not None and should_stop():
            return None
        row = one(str(q.id), q.smiles, wanted, options, should_stop)
        if should_stop is not None and should_stop():                      # half an answer
            return None
        with lock:                                                         # the callbacks see one molecule after the other
            done += 1
            if on_row is not None:
                on_row(row)
            if progress is not None:
                progress(done, q.name or str(q.id))
        return row

    with ThreadPoolExecutor(jobs or max(1, (os.cpu_count() or 2) // 2)) as pool:
        return [r for r in pool.map(work, queries) if r is not None]


def write_csv(path: str | Path, rows: Iterable[dict], names: Sequence[str]) -> Path:
    path = Path(path).expanduser()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, ["id", *names, NOTE], restval="", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return path
