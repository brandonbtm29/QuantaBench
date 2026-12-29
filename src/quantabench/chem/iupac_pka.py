"""Measured acid dissociation constants from IUPAC's digitized tables (DATA-4): 24,000 values in water for 10,600 compounds, the books of
Perrin (bases, 1965 and 1972) and Serjeant and Dempsey (acids, 1979) as a table by Zheng and Lafontant-Joseph.

    table = load()                                  # once: two files of 7 MB from GitHub, kept on this computer
    rows = table.rows(inchikey)
    estimate(rows, "pka" | "pkah", temperature_K)   # thermoml.Estimate or None

``pka`` is the first acid dissociation constant of the compound as drawn (HA -> A- + H+); ``pkah`` that of its conjugate acid (BH+ -> B + H+),
which says how strong a base it is. The books give both for an amino acid. Where they give only a base constant pKb at 25 °C, pkah is
13.995 - pKb and the answer says so.

One value at a temperature: each article's own, measured within ``NEAR_K`` of it or between two of its temperatures; a value without a
temperature stands for 25 °C. Then the median over the articles of the best class IUPAC gave them: Reliable (known within 0.005), Approximate
(0.04), Uncertain. Left out: values in mixed solvents or in strong acid as the solvent, at high pressure, of excited states, and bounds.

The data are CC BY-NC 4.0: free to use with attribution, not for commercial purposes. That is why QuantaBench fetches them for you and does
not contain them.
"""

from __future__ import annotations

import csv
import io
import re
import statistics
import threading
import urllib.parse
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from . import thermoml as T
from .pubchem import USER_AGENT, Transport, default_cache_path, urllib_transport

COMMIT = "a1e958d264edf35ddf548ed594684d60a73b8f08"
VERSION = "2.4"
BASE = f"https://raw.githubusercontent.com/IUPAC/Dissociation-Constants/{COMMIT}/"
FILES = {"data": "iupac_high-confidence_v2_4.csv", "references": "reference_code_translation.csv"}
SITE = "https://github.com/IUPAC/Dissociation-Constants"
DOI = "10.5281/zenodo.7236452"
LICENSE = "CC BY-NC 4.0"
ATTRIBUTION = (f"IUPAC Digitized pKa Dataset v{VERSION} (Zheng and Lafontant-Joseph, doi:{DOI}), {LICENSE}, not for commercial use; reproduced by "
               "permission of International Union of Pure and Applied Chemistry")
PROPERTIES = ("pka", "pkah")
TYPES = {"pka": ("pKa1",), "pkah": ("pKaH1",)}
PKB = ("pKb1", "pKb")
PKW_25 = 13.995
NEAR_K = 2.0
CLASSES = {"Reliable": (0, 0.005), "Approximate": (1, 0.04), "Probably approximate": (1, 0.04), "Uncertain": (2, None), "": (3, None),
           "Unknown": (3, None), "Very uncertain": (4, None)}


class IupacError(Exception):
    """The table cannot be fetched or read."""


@dataclass(frozen=True)
class Value:
    kind: str                                # the table's pka_type
    value: float
    temperature_K: float | None
    grade: str                               # IUPAC's assessment
    reference: str                           # the article, as the book cites it
    code: str                                # its code in the book
    book: str                                # "perrin", "perrin_supp" or "serjeant"
    remarks: str

    @property
    def source(self) -> str:
        """"Kurz 1969"."""
        t = re.sub(r"^(?:[A-Z][a-z]?\.[ -]?)+", "", self.reference.strip())
        who = re.split(r",|;| and | et al|\.(?=\s)", t, maxsplit=1)[0].strip()
        years = re.findall(r"\((?:\w+ \d*,? ?)?(1[89]\d\d)\)", self.reference) or re.findall(r"\b(1[89]\d\d)\b", self.reference)
        return f"{who} {years[0]}".strip() if who and years else who or f"{self.book} {self.code}"


BOOKS = {"perrin": "Perrin 1965", "perrin_supp": "Perrin 1972", "serjeant": "Serjeant and Dempsey 1979"}


class Table:
    """The table by InChIKey: ``rows(key)``, and ``smiles[key]``, the structure as the table draws it."""

    def __init__(self, data: str, references: str = ""):
        from rdkit import Chem

        rows = csv.DictReader(io.StringIO(data.lstrip("\ufeff")))
        if not {"InChI", "pka_type", "pka_value", "T", "assessment"} <= set(rows.fieldnames or ()):
            raise IupacError("the pKa table does not look as expected; a newer QuantaBench may read it")
        refs = {r["code"]: r for r in csv.DictReader(io.StringIO(references.lstrip("\ufeff")))} if references else {}
        self._by: dict[str, list[Value]] = {}
        self.smiles: dict[str, str] = {}
        keys: dict[str, str] = {}
        for r in rows:
            v = self._read(r, refs)
            if v is None:
                continue
            key = keys.get(r["InChI"])
            if key is None:
                key = keys[r["InChI"]] = Chem.InchiToInchiKey(r["InChI"])
                self.smiles.setdefault(key, r.get("SMILES") or "")
            self._by.setdefault(key, []).append(v)

    @staticmethod
    def _read(r: dict, refs: dict) -> Value | None:
        if r.get("cosolvent") or (r.get("pressure") or "").strip() not in ("", "1 (bar)", "1 (atm)") or "excited" in r["pka_type"]:
            return None
        try:
            value = float(r["pka_value"])
        except ValueError:                                                # "<9", "3.1 to 3.4"
            return None
        try:
            kelvin = float(r["T"]) + 273.15
        except ValueError:
            kelvin = None
        book = r.get("source") or ""
        code = (r.get("ref") or "").strip()
        named = refs.get(code, {}).get(f"{book}_source" if book != "perrin_supp" else "perrin_supp_source", "")
        return Value(r["pka_type"], value, kelvin, (r["assessment"] or "").strip(), named, code, BOOKS.get(book, book),
                     re.sub(r"\s+", " ", r.get("remarks") or "").strip())

    def rows(self, inchikey: str) -> list[Value]:
        return self._by.get(inchikey, [])

    def __len__(self) -> int:
        return len(self._by)


# ------------------------------------------------------------------------------------------------ fetching
def cache_folder() -> Path:
    return default_cache_path().parent.parent / "iupac"


_TABLE: Table | None = None
_LOCK = threading.Lock()


def load(folder: str | Path | None = None, *, offline: bool = False, transport: Transport | None = None,
         log: Callable[[str], None] | None = None) -> Table:
    """The table, from this computer's cache or, the first time, from GitHub (7 MB). ``IupacError`` when it is not here and cannot be had."""
    global _TABLE
    with _LOCK:
        if folder is None and transport is None and _TABLE is not None:
            return _TABLE
        where = Path(folder) if folder is not None else cache_folder()
        texts = {}
        for what, name in FILES.items():
            path = where / f"{COMMIT[:8]}-{name}"
            if not path.is_file():
                if offline:
                    raise IupacError("IUPAC's pKa table has not been fetched to this computer yet (offline)")
                if log is not None:
                    log(f"Fetching {name} from {SITE} ({LICENSE})")
                _fetch(BASE + urllib.parse.quote(name), path, transport or urllib_transport)
            texts[what] = path.read_text(encoding="utf-8-sig")
        table = Table(texts["data"], texts["references"])
        if folder is None and transport is None:
            _TABLE = table
        return table


def _fetch(url: str, path: Path, transport: Transport) -> None:
    try:
        resp = transport("GET", url, None, {"User-Agent": USER_AGENT}, 60.0)
    except OSError as exc:
        raise IupacError(f"IUPAC's pKa table cannot be reached ({exc})") from exc
    if resp.status != 200 or not resp.body:
        raise IupacError(f"IUPAC's pKa table cannot be fetched (HTTP {resp.status})")
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(".part")
    part.write_bytes(resp.body)
    part.replace(path)


# ------------------------------------------------------------------------------------------------ one value
def of_kind(rows: list[Value], key: str) -> tuple[list[Value], str]:
    """The rows of ``key`` and how they became it ("" = as they stand)."""
    got = [r for r in rows if r.kind in TYPES[key]]
    if got or key != "pkah":
        return got, ""
    base = [r for r in rows if r.kind in PKB and (r.temperature_K is None or abs(r.temperature_K - 298.15) <= 1.0)]
    return [Value("pKaH1", PKW_25 - r.value, r.temperature_K, r.grade, r.reference, r.code, r.book, f"pKb {r.value:g}. {r.remarks}".strip())
            for r in base], "from pKb" if base else ""


def _at(rows: list[Value], kelvin: float) -> tuple[float, str, Value] | None:
    """One article's value at the temperature."""
    near = [r for r in rows if abs((r.temperature_K or 298.15) - kelvin) <= NEAR_K]
    if near:
        d = min(abs((r.temperature_K or 298.15) - kelvin) for r in near)
        best = [r for r in near if abs(abs((r.temperature_K or 298.15) - kelvin) - d) < 1e-6]
        return statistics.fmean(r.value for r in best), "measured" if d <= T.SAME_K else "point", best[0]
    pts = sorted(((r.temperature_K, r.value, r) for r in rows if r.temperature_K is not None), key=lambda p: p[:2])
    for (t1, a, r1), (t2, b, _r) in zip(pts, pts[1:], strict=False):
        if t1 < kelvin < t2:
            return a + (b - a) * (kelvin - t1) / (t2 - t1), "line", r1
    return None


def estimate(rows: list[Value], key: str, temperature_K: float = 298.15) -> T.Estimate | None:
    prop = T.PROPERTIES[key]
    rows, how = of_kind(rows, key)
    by: dict[tuple, list[Value]] = {}
    for r in rows:
        by.setdefault((r.book, r.code, r.grade), []).append(r)
    got = [(CLASSES.get(g[2], (3, None)), x) for g, rs in by.items() if (x := _at(rs, temperature_K)) is not None]
    if not got:
        return None
    best = min(c[0] for c, _x in got)
    sources = sorted((T.SourceValue(v, c[1], 1, kind, r.source, "", "", "; ".join(x for x in (r.grade or "not graded", r.remarks, r.book) if x))
                      for c, (v, kind, r) in got if c[0] == best), key=lambda s: s.value)
    values = [s.value for s in sources]
    mid = statistics.median(values)
    near = min(sources, key=lambda s: abs(s.value - mid))
    return T.Estimate(key, prop.label, mid, prop.unit, temperature_K, 0.5 * (values[-1] - values[0]) if len(values) > 1 else None, near.uncertainty,
                      sources, how, "source")


def measurements(rows: list[Value], keys, name: str = "") -> list[T.Measurement]:
    """Every value as a row for ``measured --csv``."""
    out = []
    for key in keys:
        got, how = of_kind(rows, key) if key in TYPES else ([], "")
        for r in got:
            years = re.findall(r"\b(1[89]\d\d)\b", r.reference)
            out.append(T.Measurement(key, r.value, "", r.temperature_K, None, CLASSES.get(r.grade, (3, None))[1], "",
                                     "; ".join(x for x in (r.grade, how, r.remarks) if x), "", "", years[0] if years else "", r.book, r.reference,
                                     r.source.rsplit(" ", 1)[0], name))
    return out


def look_up(smiles: str, key: str, temperature_K: float = 298.15, *, table: Table | None = None, offline: bool = False) -> T.Estimate | None:
    """The measured ``key`` of a SMILES, without its stereo when only that is known; None when the books do not have it."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"not a SMILES: {smiles}")
    table = table or load(offline=offline)
    first = Chem.MolToInchiKey(mol)
    Chem.RemoveStereochemistry(mol)
    for k in dict.fromkeys((first, Chem.MolToInchiKey(mol))):
        if (e := estimate(table.rows(k), key, temperature_K)) is not None:
            return e
    return None
