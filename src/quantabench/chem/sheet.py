"""Everything about one molecule on one page (SHEET-1): what the recipes compute beside what somebody measured, each number with where it is from.

    s = make("perfluorobutanoic acid", ["pka", "partition", "measured"], ph=7.4)     # Sheet; a SMILES, a name, a CAS RN or an InChIKey
    s.rows; s.pictures; s.notes
    to_html(s); to_markdown(s); s.to_dict()

``PARTS`` are the recipes, each its own module: ``chem.pka``, ``chem.partition``, ``chem.bond_strength``, ``md.own_runs`` (finished MD runs of the molecule
under ``runs``) and ``chem.measured``. A part that cannot run here, or not for this molecule, is a line under the table and never the end of the page. The
measured values are looked up while the rest computes.

An ion is taken as its neutral form (``chem.pka.molecule``), which is what the recipes and most tables are for, and the page says so.
"""

from __future__ import annotations

import base64
import math
import re
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from html import escape

PARTS = {"pka": "pKa and the charge at the pH (seconds)",
         "partition": "Between air, water and octanol (about a minute)",
         "surface": "Adsorption to the surface of water (no time)",
         "bonds": "Bond strengths with g-xTB (minutes)",
         "runs": "Your own finished MD runs of it (seconds)",
         "measured": "Measured values (needs the internet)"}
WATER, LIQUID, BONDS = "In water, air and octanol", "As a pure compound", "Which bond breaks first (gas phase, 298 K)"
SECTIONS = (WATER, LIQUID, BONDS)
#: what is looked up, by section, in the page's order
MEASURED = {WATER: ("pka", "pkah", "log_kow", "log_kaw", "water_solubility"),
            LIQUID: ("melting_point", "boiling_point", "density", "surface_tension", "vapor_pressure", "heat_of_vaporization", "viscosity",
                     "self_diffusion", "refractive_index")}
N_BONDS = 5


class SheetError(ValueError):
    """What was asked for is no molecule, or no part of the page."""


@dataclass
class Row:
    section: str
    key: str
    label: str
    unit: str = ""
    computed: float | None = None
    error: float | None = None               # of the computed one: the recipe's mean error
    text: str = ""                           # what to print for the computed value; "" = by ``computed`` and ``error``
    measured: float | None = None
    spread: float | None = None
    measured_text: str = ""
    sources: str = ""                        # of the measured one
    note: str = ""


@dataclass
class Sheet:
    query: str
    name: str
    smiles: str
    inchikey: str
    formula: str
    molar_mass: float
    ph: float
    temperature_K: float
    cas: str = ""
    facts: list[tuple[str, str]] = field(default_factory=list)
    rows: list[Row] = field(default_factory=list)
    pictures: dict[str, str] = field(default_factory=dict)          # "structure", "pka", "bonds" -> SVG
    methods: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def section(self, title: str) -> list[Row]:
        return [r for r in self.rows if r.section == title]

    def row(self, key: str) -> Row | None:
        return next((r for r in self.rows if r.key == key), None)

    def to_dict(self) -> dict:
        d = asdict(self)
        d.pop("pictures")
        d["facts"] = dict(self.facts)
        d["rows"] = [{k: v for k, v in r.items() if v not in (None, "")} for r in d["rows"]]
        return d


# ------------------------------------------------------------------------------------------------ what can run
def available(part: str) -> tuple[bool, str]:
    if part == "pka":
        from . import pka

        return pka.available()
    if part == "partition":
        from . import partition

        return partition.available()
    if part == "bonds":
        from . import bond_strength as B

        return B.available(B.GXTB)
    return True, ""


def parts(names: Iterable[str]) -> list[str]:
    out = []
    for n in names:
        n = n.strip().lower()
        if n not in PARTS:
            raise SheetError(f"{n!r}: one of {', '.join(PARTS)}")
        if n not in out:
            out.append(n)
    return out


# ------------------------------------------------------------------------------------------------ the page
def make(text: str, names: Iterable[str] = tuple(PARTS), *, name: str = "", ph: float = 7.4, temperature_K: float = 298.15, threads: int = 0, runs=None,
         progress: Callable[[int, int, str], None] | None = None, should_stop: Callable[[], bool] | None = None, lookup=None) -> Sheet:
    """The page of a molecule: ``text`` as ``measured.look_up`` reads it. ``runs``: the folder that finished MD runs are looked for in (``md.own_runs``).
    ``progress(done, total, what)``."""
    wanted = parts(names)
    s, smiles = _identity(text, name, ph, temperature_K, lookup)
    total, done = len(wanted), 0

    def tell(what: str) -> None:
        if progress is not None:
            progress(done, total, what)

    def attempt(part: str, work: Callable[[], None]) -> None:
        nonlocal done
        ok, why = available(part)
        label = PARTS[part].rsplit(" (", 1)[0]
        tell(label)
        if ok:
            try:
                work()
            except Exception as exc:  # noqa: BLE001 - what one recipe cannot do is a line on the page
                if should_stop is not None and should_stop():
                    raise
                why = (str(exc).splitlines() or [type(exc).__name__])[0]
                ok = False
        if not ok:
            s.notes.append(f"{label}: " + re.sub(r" at \S*[/\\]\S+", "", why))        # no paths of this computer on a page to share
        done += 1

    state: dict = {}
    with ThreadPoolExecutor(1) as pool:
        job = pool.submit(_ask, s.inchikey, smiles, temperature_K, should_stop) if "measured" in wanted else None
        if "pka" in wanted:
            attempt("pka", lambda: _pka(s, smiles, state, threads, should_stop))
        if "partition" in wanted:
            attempt("partition", lambda: _partition(s, smiles, state, threads, should_stop))
        if "surface" in wanted:
            attempt("surface", lambda: _surface(s, smiles))
        if "bonds" in wanted:
            attempt("bonds", lambda: _bonds(s, smiles, threads, should_stop))
        if "runs" in wanted:
            attempt("runs", lambda: _runs(s, smiles, runs, should_stop))
        if job is not None:
            attempt("measured", lambda: _measured(s, job.result()))
    order = {k: i for i, k in enumerate(("pka", "pkah", "log_kow", "log_d", "log_kaw", "log_kaw_md", "log_koa", "henry", "water_solubility", "log_kia", "log_kia_md", "fall", *MEASURED[LIQUID]))}
    s.rows.sort(key=lambda r: (SECTIONS.index(r.section), order.get(r.key.split(":")[0], 99)))
    tell("")
    return s


def _identity(text: str, name: str, ph: float, kelvin: float, lookup) -> tuple[Sheet, str]:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    from . import pka as P
    from . import thermoml as T

    query = str(text or "").strip()
    if not query:
        raise SheetError("no molecule: a SMILES, a name, a CAS RN or an InChIKey")
    _key, smiles, how = T.identify(query, lookup)
    if not smiles:                                                                     # an InChIKey alone
        from .pubchem import lookup as by_name

        smiles = str((lookup or by_name)(query).get("smiles") or "")
    if not smiles:
        raise SheetError(f"{query}: no structure")
    mol, changed = P.molecule(smiles)
    smiles = Chem.MolToSmiles(mol)
    s = Sheet(query, name or (query if how != "SMILES" else rdMolDescriptors.CalcMolFormula(mol)), smiles, Chem.MolToInchiKey(mol),
              rdMolDescriptors.CalcMolFormula(mol), float(Descriptors.MolWt(mol)), float(ph), float(kelvin))
    fluorine = sum(a.GetSymbol() == "F" for a in mol.GetAtoms())
    on_carbon = [sum(n.GetSymbol() == "F" for n in a.GetNeighbors()) for a in mol.GetAtoms() if a.GetSymbol() == "C" and a.GetDegree() == 4]
    s.facts = [("Formula", s.formula), ("Molar mass", f"{s.molar_mass:.2f} g/mol"), ("Monoisotopic mass", f"{rdMolDescriptors.CalcExactMolWt(mol):.4f}")]
    if fluorine:
        groups = [f"{n} {what}" for n, what in ((on_carbon.count(3), "CF₃"), (on_carbon.count(2), "CF₂")) if n]
        s.facts.append(("Fluorine", f"{fluorine} atom{'s' * (fluorine > 1)}, {100 * 18.998403 * fluorine / s.molar_mass:.0f} % of the mass"
                        + (f"; {', '.join(groups)}" if groups else "")))
    s.facts += [("SMILES", smiles), ("InChIKey", s.inchikey)]
    if changed:
        s.notes.append("an ion was given: the page is about the neutral molecule")
    s.pictures["structure"] = _drawing(mol)
    return s, smiles


def _drawing(mol) -> str:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.Mol(mol)
    AllChem.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DSVG(480, 240)
    d.drawOptions().clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    return d.GetDrawingText()


def _pka(s: Sheet, smiles: str, state: dict, threads: int, should_stop) -> None:
    from . import pka as P

    try:
        r = P.compute(smiles, name=s.name, threads=threads, should_stop=should_stop)
    except P.PkaError as exc:
        if "no acid hydrogen" not in str(exc):
            raise
        s.facts.append((f"At pH {s.ph:g}", "neutral: no acid hydrogen and no basic nitrogen"))
        state["pka"] = None
        return
    state["pka"] = r
    for site in r.sites:
        share = site.share(s.ph)
        kind = "anion" if site.acid else "cation"
        s.rows.append(Row(WATER, f"{'pka' if site.acid else 'pkah'}:{site.atom + 1}",
                          f"pKa{'' if site.acid else ' of the cation'}: {site.label} ({site.element}{site.atom + 1})", "", site.best, site.best_error,
                          "" if site.best is not None else "strong acid" if site.strong else "",
                          note="; ".join(x for x in (site.note, "" if share is None else f"{P.share_text(share)} {kind} at pH {s.ph:g}",
                                                     "outside the range of the line" if site.outside else "") if x)))
    first = {"acid": P.strongest(r.acids), "base": P.strongest(r.bases)}
    state["first"] = first
    shares = {k: x.share(s.ph) for k, x in first.items() if x is not None}
    if all(v is not None for v in shares.values()) and (first["acid"] or not r.acids) and (first["base"] or not r.bases):
        state["neutral"] = math.prod(1.0 - v for v in shares.values())
        top = max(shares.items(), key=lambda x: x[1], default=("", 0.0))
        said = "mostly neutral" if top[1] < 0.5 else f"mostly {'an anion' if top[0] == 'acid' else 'a cation'}"
        s.facts.append((f"At pH {s.ph:g}", f"{said} ({P.share_text(1.0 - state['neutral'])} ionized, computed)"))
    if any(x.best is not None for x in r.sites):
        s.pictures["pka"] = P.picture(r)
    s.methods.append(f"pKa: {P.LEVEL} with and without the proton, on lines fitted to IUPAC's values; ± is the mean error for the kind of group.")


def _partition(s: Sheet, smiles: str, state: dict, threads: int, should_stop) -> None:
    from . import partition as X

    p = X.compute(smiles, name=s.name, threads=threads or 1, should_stop=should_stop)
    for key, label in (("log_kow", "log Kow, octanol over water"), ("log_kaw", "log Kaw, air over water"), ("log_koa", "log Koa, octanol over air")):
        s.rows.append(Row(WATER, key, label, "", getattr(p, key), note="of the neutral molecule"))
    s.rows.append(Row(WATER, "henry", "Henry's law constant", "Pa·m³/mol", X.henry(p.log_kaw), text=X.henry_text(p.log_kaw), note="from log Kaw"))
    neutral = state.get("neutral")
    if neutral is not None and 1e-12 < neutral < 0.999:
        s.rows.append(Row(WATER, "log_d", f"log D at pH {s.ph:g}", "", p.log_kow + math.log10(neutral),
                          note="log Kow and the computed pKa, as if only the neutral form enters octanol"))
    s.methods.append(f"Partition coefficients: {X.LEVEL}" + (f"; corrected for {t}" if (t := p.correction_text()) else "")
                     + ". For neutral PFAS log Kaw is about 0.4 off on average (docs/PARTITION.md).")


def _surface(s: Sheet, smiles: str) -> None:
    from . import surface_activity as SA

    e = SA.estimate(smiles, s.name, kelvin=s.temperature_K)
    value, source = SA.measured(smiles)
    r = Row(WATER, "log_kia", "log K_ia, surface of water over water (K_ia in cm)", "", e.log_kia, e.error, note="; ".join(["from its size and charge", *e.notes]))
    if value is not None:
        r.measured, r.measured_text, r.sources = value, f"{value:.2f}", source.split(", ", 1)[1]
    s.rows.append(r)
    if e.log_kia > -7.0:                                                 # below, no surfactant: its solubility comes first
        s.rows.append(Row(WATER, "fall", "Concentration from which it lowers the surface tension", "", e.fall, text=SA.amount(e.fall, e.molar_mass),
                          note="by 2.5 %; from log K_ia, without salt"))
    s.methods.append("Adsorption to the surface of water: a line through 39 measured surfactants; ± is its mean error (docs/SURFACE_ACTIVITY.md).")


def _bonds(s: Sheet, smiles: str, threads: int, should_stop) -> None:
    from . import bond_strength as B

    r = B.compute(smiles, B.GXTB, name=s.name, threads=threads or 1, should_stop=should_stop)
    for i, x in enumerate(r.strengths[:N_BONDS]):
        s.rows.append(Row(BONDS, f"bond:{i}", x.bond.label + (f" (and {x.bond.count - 1} alike)" if x.bond.count > 1 else ""), "kcal/mol", x.bde_kcal,
                          text=f"{x.bde_kcal:.0f}", note="into " + " and ".join(x.products)))
    s.pictures["bonds"] = B.picture(r)
    s.methods.append(f"Bond strengths: {B.level_text(r.level)}, for ranking the bonds of one molecule (docs/BOND_STRENGTHS.md).")


def _runs(s: Sheet, smiles: str, runs, should_stop) -> None:
    from ..md import own_runs
    from . import thermoml as T

    if not runs:
        raise SheetError("no folder of runs was given")
    found = own_runs.find(runs, smiles, s.temperature_K, should_stop=should_stop)
    if not found:
        s.notes.append(f"no finished MD run of this molecule within {own_runs.NEAR_K:g} K of {s.temperature_K:g} K in your runs folder")
        return
    if (k := found.pop("log_kia", None)) is not None:
        s.rows.append(Row(WATER, "log_kia_md", "log K_ia, by simulation", "", k.value, k.error, note=f"simulated: {k.text}"))
    for key, v in found.items():
        prop = T.PROPERTIES[key]
        water = key == "log_kaw"
        text = T.shown(v.value, prop) + (f" ± {T.shown(v.error, prop)}" if v.error else "")
        s.rows.append(Row(WATER if water else LIQUID, "log_kaw_md" if water else key, "log Kaw, by simulation" if water else prop.label, prop.unit, v.value,
                          v.error, text, note=f"simulated: {v.text}"))
    s.methods.append("Simulated values: the reports of your own finished MD runs, averaged where there are several; ± is one standard error and says nothing of "
                     "the force field's own error.")


def _ask(inchikey: str, smiles: str, kelvin: float, should_stop):
    from . import measured as M

    return M.look_up(smiles or inchikey, [k for keys in MEASURED.values() for k in keys], should_stop=should_stop)


def _measured(s: Sheet, answer) -> None:
    from . import measured as M
    from . import thermoml as T

    s.cas = answer.cas
    if s.cas:
        s.facts.insert(0, ("CAS RN", s.cas))
    found = {r.key: r for r in M.rows(answer, [k for keys in MEASURED.values() for k in keys], s.temperature_K)}
    for section, keys in MEASURED.items():
        for key in keys:
            if key not in found:
                continue
            e, prop = found[key].best, T.PROPERTIES[key]
            row = _place(s, section, key, prop)
            row.measured, row.spread = e.value, e.error
            row.measured_text = T.shown(e.value, prop) + (f" ± {T.shown(e.error, prop)}" if e.error else "")
            row.unit = row.unit or e.unit
            who = list(dict.fromkeys(x.source for x in e.sources if x.source))
            row.sources = "; ".join(who[:3]) + (f" and {len(who) - 3} more" if len(who) > 3 else "") + (f" ({e.derived})" if e.derived else "")
    if not found:
        s.notes.append("nobody's measured values were found for this molecule")
    s.notes += answer.all_notes()
    s.methods.append(f"Measured values at {s.temperature_K:g} K (a transition at its own temperature): NIST's ThermoML archive, Sander's Henry's law constants, "
                     "IUPAC's pKa tables (not for commercial use), PubChem's experimental records and handbooks; ± is the larger of the spread and "
                     "the stated uncertainty.")


def _place(s: Sheet, section: str, key: str, prop) -> Row:
    """The computed row that a measured value belongs beside, or a new one."""
    if key in ("pka", "pkah"):
        mine = [r for r in s.rows if r.key.startswith(key + ":")]
        if len(mine) == 1 or mine and (mine[0].text == "strong acid" or all(r.computed is not None for r in mine)):
            return mine[0]                                             # sorted: the strongest first
    elif (r := s.row(key)) is not None:
        return r
    r = Row(section, key, prop.label, prop.unit)
    s.rows.append(r)
    return r


# ------------------------------------------------------------------------------------------------ output
def computed_text(r: Row) -> str:
    if r.text or r.computed is None:
        return r.text
    d = 1 if r.key.startswith("pka") else 2
    return f"{r.computed:.{d}f}" + (f" ± {r.error:.{d}f}" if r.error else "")


HEAD = ("Property", "Computed", "Measured", "Unit", "Remarks")


def table(s: Sheet, title: str) -> list[tuple[str, str, str, str, str]]:
    return [(r.label, computed_text(r), r.measured_text, r.unit, "; ".join(x for x in (r.note, f"measured: {r.sources}" if r.sources else "") if x))
            for r in s.section(title)]


def to_markdown(s: Sheet) -> str:
    out = [f"# {s.name}", "", *(f"- **{k}:** {f'`{v}`' if k in ('SMILES', 'InChIKey') else v}" for k, v in s.facts)]
    for title in SECTIONS:
        if rows := table(s, title):
            out += ["", f"## {title}", "", "| " + " | ".join(HEAD) + " |", "|---|---:|---:|---|---|",
                    *("| " + " | ".join(x.replace("|", "\\|") for x in r) + " |" for r in rows)]
    return "\n".join([*out, *_foot(s, "", "- ", "")]) + "\n"


def _foot(s: Sheet, before: str, bullet: str, after: str) -> list[str]:
    out = []
    for title, lines in (("How", s.methods), ("What is missing, and remarks", s.notes)):
        if lines:
            out += ["", f"{before or '## '}{title}{after}", "", *(f"{bullet}{x if x.startswith('pK') else x[0].upper() + x[1:]}" + ("" if x.endswith((".", "?")) else ".") for x in lines)]
    return out


STYLE = ("body{font-family:system-ui,'Segoe UI',Helvetica,Arial,sans-serif;color:#1b1f24;max-width:52rem;margin:2rem auto;padding:0 1rem;font-size:15px}"
         "h1{font-size:1.6rem;margin-bottom:.2rem}h2{font-size:1.1rem;margin-top:1.6rem}table{border-collapse:collapse;width:100%}"
         "td,th{border-bottom:1px solid #d5d9de;padding:4px 8px;text-align:left;vertical-align:top}td.n,th.n{text-align:right;white-space:nowrap}"
         "td.r{color:#57606a;font-size:13px}img{max-width:100%}.facts td{border:0;padding:1px 10px 1px 0}.facts td:first-child{color:#57606a}")


def to_html(s: Sheet, image: Callable[[str], str] | None = None) -> str:
    """A page of its own. ``image(key)``: the address of a picture; None puts it into the page."""
    def address(key: str) -> str:
        return image(key) if image else "data:image/svg+xml;base64," + base64.b64encode(s.pictures[key].encode()).decode()

    def picture(key: str, alt: str) -> str:
        return f'<p><img src="{address(key)}" alt="{escape(alt)}" width="480"></p>' if key in s.pictures else ""

    out = ["<!DOCTYPE html>", '<html lang="en"><head><meta charset="utf-8">', f"<title>{escape(s.name)}</title><style>{STYLE}</style></head><body>",
           f"<h1>{escape(s.name)}</h1>", picture("structure", f"The structure of {s.name}") if "pka" not in s.pictures else
           picture("pka", f"The structure of {s.name} with the computed pKa of each group"),
           '<table class="facts">', *(f"<tr><td>{escape(k)}</td><td>{escape(v)}</td></tr>" for k, v in s.facts), "</table>"]
    for title in SECTIONS:
        rows = table(s, title)
        if not rows:
            continue
        out += [f"<h2>{escape(title)}</h2>", picture("bonds", "Every bond's strength in kcal/mol") if title == BONDS else "", "<table>",
                "<tr>" + "".join(f'<th{" class=n" if 0 < i < 3 else ""}>{h}</th>' for i, h in enumerate(HEAD)) + "</tr>"]
        out += ["<tr>" + "".join(f"<td{' class=n' if 0 < i < 3 else ' class=r' if i == 4 else ''}>{escape(x)}</td>" for i, x in enumerate(r)) + "</tr>"
                for r in rows]
        out.append("</table>")
    foot = _foot(s, "<h2>", "<li>", "</h2>")
    for line in foot:
        out.append(("<li>" + escape(line[4:]) + "</li>") if line.startswith("<li>") else line)
    out.append("</body></html>")
    return "\n".join(x for x in out if x) + "\n"


def write(path, s: Sheet) -> None:
    """By the ending: ``.html``, ``.md`` or ``.json``."""
    import json
    from pathlib import Path

    path = Path(path).expanduser()
    kind = path.suffix.lower()
    if kind not in (".html", ".htm", ".md", ".json"):
        raise SheetError(f"{path.name}: .html, .md or .json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(to_markdown(s) if kind == ".md" else json.dumps(s.to_dict(), indent=1, ensure_ascii=False) + "\n" if kind == ".json"
                    else to_html(s), encoding="utf-8")


def lines(s: Sheet) -> list[str]:
    """For a terminal."""
    out = [s.name, *(f"  {k + ':':20s} {v}" for k, v in s.facts)]
    for title in SECTIONS:
        if rows := table(s, title):
            w = max(len(r[0]) for r in rows)
            out += ["", f"{title}", f"  {'':{w}s}  {'computed':>13s}  {'measured':>16s}"]
            out += [f"  {a:{w}s}  {b:>13s}  {c:>16s}  {u:10s} {n}".rstrip() for a, b, c, u, n in rows]
    return [*out, *(f"\nnote: {n}" if i == 0 else f"note: {n}" for i, n in enumerate(s.notes))]


def default_parts() -> list[str]:
    """What runs here, without the slow bonds."""
    return [p for p in PARTS if p != "bonds" and available(p)[0]]


__all__: Sequence[str] = ("PARTS", "Row", "Sheet", "SheetError", "available", "default_parts", "lines", "make", "parts", "table", "to_html", "to_markdown",
                          "write")
