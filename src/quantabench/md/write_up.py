"""The methods paragraph, the references, the results table and a checklist from finished MD runs (WRITE-UP-1).

``read(folder)`` takes what a liquid-slab, bulk-liquid or transport folder recorded about itself (``liquid_setup.json``,
``run.json`` and, when the analysis has been made, ``surface_tension.json``, ``bulk_properties.json`` or
``transport_properties.json``);
``write_up(folders)`` turns any number of them into

* **paragraphs** in plain journal English: the model, the boxes, the protocol, the engine and the analysis, each
  setting stated once, with a range where the runs differ, and with citations;
* the **references** behind those citations: the force field's own (recorded in the folder) and the methods' (the
  Methods guide's, checked on Crossref), numbered in the order of the text, or as BibTeX;
* a **results table**: one row per liquid, its replicas pooled (``dist.campaign.pool``: the inverse-variance mean,
  its error widened when the replicas scatter more than their errors say), beside the measured value of the folder;
* a **checklist** of what a reviewer asks: replicas, length, box size, long-range dispersion, precision, the force
  field's record, measured values, software versions, input files. ``fix``: do it before the numbers go out; ``say``:
  it belongs in the text; ``ok``: recorded and fine. The questions follow the reliability and reproducibility checklist
  of Communications Biology (2023, 6, 268).

Nothing is computed from trajectories here and nothing is guessed: a setting that a folder did not record is left out
of the text and named in the checklist.

Runs with different kinds (slab, bulk), engines or treatments of the dispersion get paragraphs of their own.
"""

from __future__ import annotations

import csv
import io
import math
import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from . import sim

SLAB, BULK, FLOW, FILM = "liquid-slab", "bulk-liquid", "liquid-transport", "water-slab"
CITE_STYLES = ("number", "author-year", "latex")
CHECKLIST_URL = "https://doi.org/10.1038/s42003-023-04653-0"
MIN_REPLICAS = 3
MIN_PRODUCTION_NS = 7.0                    # md surface-tension's own limit (Tsige & Grest 2008)
#: what a reader needs to run a folder again
INPUTS = {SLAB: ("system.data", "ff.params", "in.bulk", "in.slab", "liquid_setup.json", "run.json"),
          BULK: ("system.data", "ff.params", "in.bulk", "liquid_setup.json", "run.json"),
          FLOW: ("system.data", "ff.params", "in.bulk", "in.flow", "liquid_setup.json", "run.json"),
          FILM: ("slab_start.data", "ff.params", "liquid_setup.json", "run.json")}
RESULTS = {SLAB: "surface_tension.json", BULK: "bulk_properties.json", FLOW: "transport_properties.json",
           FILM: "water_slab.json"}


class WriteUpError(ValueError):
    """A folder this module cannot describe."""


# ------------------------------------------------------------------------------------------------ one run
@dataclass
class Facts:
    """One run folder, as it described itself."""

    folder: Path
    kind: str
    name: str
    smiles: str
    engine: str
    cfg: dict
    meta: dict
    run: sim.Run
    result: dict | None

    @property
    def molecule(self) -> dict:
        return self.meta.get("molecule") or {}

    @property
    def has_hydrogen(self) -> bool:
        return "H" in (self.molecule.get("elements") or [])

    @property
    def ewald(self) -> bool:
        return self.cfg.get("dispersion") == "ewald"

    @property
    def mts(self) -> int:
        return int(self.cfg.get("mts_every") or 1)

    @property
    def lateral(self) -> float | None:
        """The lateral edge of the slab (Å) as it ran, else as it was asked for."""
        box = (self.result or {}).get("box_A") if self.kind == SLAB else None
        if box:
            return math.sqrt(float(box[0]) * float(box[1]))
        v = self.cfg.get("lateral")
        return float(v) if v else None

    @property
    def liquid(self) -> tuple:
        """What replicas share: the molecule, the force field with its changes, the temperature and the box."""
        lat = self.cfg.get("lateral") if self.kind == SLAB else None
        if self.kind == FILM:                      # a film: the water model and the molecules on a surface too
            lat = (self.cfg.get("lateral"), (self.meta.get("water") or {}).get("key"), self.meta.get("per_side"))
        return (self.kind, self.smiles or self.name, self.molecule.get("label") or "",
                float(self.cfg.get("temperature") or 0.0), lat)

    def builds(self) -> list[dict]:
        return [s.build or {} for s in self.run.segments if s.status != "failed"] or [{}]

    def stage(self, part: str, name: str):
        for p in self.run.protocol.parts:
            if p.name == part:
                for s in p.stages:
                    if s.name == name:
                        return s
        return None


def read(folder: str | Path) -> Facts:
    """The facts of one folder; ``WriteUpError`` when it is not a liquid slab or a bulk liquid."""
    folder = Path(folder)
    meta = sim.read_json(folder / "liquid_setup.json")
    if not meta:
        raise WriteUpError(f"{folder}: no liquid_setup.json (a folder of md liquid-slab, bulk-liquid, transport or water-slab)")
    kind = meta.get("kind") or SLAB
    if kind not in RESULTS:
        raise WriteUpError(f"{folder}: a {kind} run; the write-up covers liquid slabs, bulk liquids, transport "
                           "runs and films on water")
    if meta.get("oil"):
        raise WriteUpError(f"{folder}: water beside another liquid; the write-up covers water with a vacuum above it")
    try:
        run = sim.Run.load(folder)
    except (sim.RunError, OSError, KeyError, TypeError) as exc:
        raise WriteUpError(f"{folder}: run.json cannot be read ({exc})") from exc
    mol = meta.get("molecule") or {}
    if kind == FILM and not meta.get("per_side"):
        mol = {**mol, "name": f"clean {(meta.get('water') or {}).get('label', '')} water"}
    return Facts(folder, kind, mol.get("name") or folder.name, mol.get("smiles") or "", run.engine or "lammps",
                 meta.get("config") or {}, meta, run, sim.read_json(folder / RESULTS[kind]))


# ------------------------------------------------------------------------------------------------ references
@dataclass(frozen=True)
class Ref:
    """One entry of the list: a paper with its parts, or the text a folder recorded."""

    key: str                               # the DOI, or the text itself
    authors: str = ""
    year: str = ""
    title: str = ""
    journal: str = ""
    volume: str = ""
    pages: str = ""
    doi: str = ""
    text: str = ""

    def citation(self, markdown: bool = False) -> str:
        """The entry as one line. Its DOI is a link that works whatever characters the DOI has (``quantabench.doi``): in Markdown the
        DOI as printed, linked to the encoded address; in plain text the address, with the DOI before it when the two differ."""
        from .. import doi as D

        if self.text:
            if not self.doi:
                return self.text
            if markdown:                                # a folder's own line: its "doi:..." becomes the link
                m = re.search(r"doi:\s*" + re.escape(self.doi), self.text, re.IGNORECASE)
                return self.text[:m.start()] + D.markdown(self.doi) + self.text[m.end():] if m else f"{self.text} {D.markdown(self.doi)}"
            return self.text if D.is_plain(self.doi) else f"{self.text} ({D.url(self.doi)})"
        where = ", ".join(x for x in (self.volume, self.pages) if x)
        a = self.authors if self.authors.endswith(".") else self.authors + "."
        return f"{a} {self.title}. {self.journal} {self.year}{', ' + where if where else ''}. " + (D.markdown(self.doi) if markdown else D.text(self.doi))

    @property
    def label(self) -> str:
        """``Tsige and Grest 2008`` as an in-text key: the first author, ``et al.`` from three authors on."""
        if not self.authors:
            return self.text.split(",")[0].split("(")[0].strip() or "source"
        names = [x.strip() for x in self.authors.removesuffix(" et al.").split(",") if x.strip()]
        many = len(names) > 2 or self.authors.endswith("et al.")
        return f"{names[0]}{' et al.' if many else ''} {self.year or 'n.d.'}"

    @property
    def bibkey(self) -> str:
        import unicodedata

        base = (self.authors.split(",")[0].split(" et al")[0].split(" ")[-1] if self.authors else self.text.split(" ")[0])
        base += self.year
        plain = unicodedata.normalize("NFKD", base).encode("ascii", "ignore").decode()
        return re.sub(r"[^A-Za-z0-9]", "", plain) or "source"


def _from_guide(r) -> Ref:
    return Ref(r.doi.lower(), r.authors, str(r.year), r.title, r.journal, r.volume, r.pages, r.doi)


def _guide_by_doi() -> dict[str, Ref]:
    from ..chem import method_guide as G

    return {r.doi.lower(): _from_guide(r) for n, r in vars(G).items() if n.startswith("R_") and getattr(r, "doi", "")}


_RECORDED = re.compile(r"^(?P<authors>.+?)\. (?P<title>.+?)\. (?P<rest>.+?) (?P<year>(?:18|19|20)\d\d), (?P<vol>[^,]+), "
                       r"(?P<pages>[^,.\s]+)\.? doi:\s*(?P<doi>10\.\S+?)(?:\s.*)?$")


def recorded_reference(text: str, known: dict[str, Ref] | None = None) -> Ref:
    """A reference line of a folder's force field: the Methods guide's entry when the DOI is there, else its parts."""
    text = " ".join(str(text).split())
    m = re.search(r"doi:\s*(10\.\d{4,9}/\S+)", text)
    if m:
        doi = m.group(1).rstrip(".,;")              # a DOI may hold ";" and brackets, so only what trails it is cut
        while doi.endswith(")") and doi.count(")") > doi.count("("):
            doi = doi[:-1].rstrip(".,;")
        hit = (known if known is not None else _guide_by_doi()).get(doi.lower())
        if hit:
            return hit
        p = _RECORDED.match(text)
        if p:
            return Ref(doi.lower(), p["authors"], p["year"], p["title"], p["rest"], p["vol"], p["pages"], doi)
        return Ref(doi.lower(), text=text, doi=doi)
    return Ref(text, text=text)


_CITE = re.compile(r"\s?⟦([^⟧]*)⟧")


def _cite(*refs) -> str:
    """A citation in the raw text: resolved when the write-up is rendered (``_Citer``)."""
    keys = []
    for r in refs:
        r = r if isinstance(r, Ref) else _from_guide(r)
        _POOL[r.key] = r
        if r.key not in keys:
            keys.append(r.key)
    return f" ⟦{'¦'.join(keys)}⟧" if keys else ""


#: every reference a paragraph has cited, by key (the texts hold only the keys)
_POOL: dict[str, Ref] = {}


class _Citer:
    """Numbers the citations in the order of the text and writes them in one style."""

    def __init__(self, style: str):
        if style not in CITE_STYLES:
            raise ValueError(f"citation style {style!r}: {', '.join(CITE_STYLES)}")
        self.style, self.order = style, []
        self._bib: dict[str, str] = {}

    def number(self, key: str) -> int:
        if key not in self.order:
            self.order.append(key)
        return self.order.index(key) + 1

    def bibkey(self, key: str) -> str:
        if key not in self._bib:
            base, taken, k = _POOL[key].bibkey, set(self._bib.values()), 0
            name = base
            while name in taken:
                k += 1
                name = base + "abcdefghijklmnopqrstuvwxyz"[k]
            self._bib[key] = name
        return self._bib[key]

    def __call__(self, text: str) -> str:
        def put(m: re.Match) -> str:
            keys = sorted(m.group(1).split("¦"), key=self.number)
            if self.style == "latex":
                return "~\\cite{" + ",".join(self.bibkey(k) for k in keys) + "}"
            if self.style == "author-year":
                return " [" + "; ".join(f"{self.number(k)}, {_POOL[k].label}" for k in keys) + "]"
            return " [" + _ranges([self.number(k) for k in keys]) + "]"

        if self.style == "latex":                                          # the keys inside the marks stay as they are
            parts = re.split(r"(⟦[^⟧]*⟧)", text)
            text = "".join(p if p.startswith("⟦") else _latex(p) for p in parts)
        return _CITE.sub(put, text)

    def references(self) -> list[Ref]:
        return [_POOL[k] for k in self.order]


_LATEX = (("%", "\\%"), ("_", "\\_"), ("&", "\\&"),
          ("η = Aρ/(Vk^2) with k = 2π/Lz", "$\\eta = A\\rho/(Vk^2)$ with $k = 2\\pi/L_z$"),
          ("A cos(2πz/Lz)", "$A\\cos(2\\pi z/L_z)$"), ("nm/ps^2", "nm/ps$^2$"), ("A^2", "$A^2$"), ("σ = (Lz/2)<Pzz - (Pxx + Pyy)/2>",
          "$\\sigma = (L_z/2)\\langle P_{zz} - (P_{xx} + P_{yy})/2\\rangle$"),
          ("ΔHvap = <U>gas - <U>liquid/N + RT", "$\\Delta H_\\mathrm{vap} = \\langle U\\rangle_\\mathrm{gas} - "
           "\\langle U\\rangle_\\mathrm{liquid}/N + RT$"), ("ΔHvap", "$\\Delta H_\\mathrm{vap}$"),
          ("σ", "$\\sigma$"), ("±", "$\\pm$"), ("Å", "\\AA{}"), (" x ", " $\\times$ "))


def _latex(text: str) -> str:
    """The paragraph's signs as LaTeX (before its citations are written)."""
    for a, b in _LATEX:
        text = text.replace(a, b)
    return re.sub(r"(\b10|\br)\^(-?\d+)", r"$\1^{\2}$", text)


def _ranges(nums: Sequence[int]) -> str:
    out: list[str] = []
    nums = sorted(set(nums))
    i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out += [str(nums[i])] if j == i else ([str(nums[i]), str(nums[j])] if j == i + 1 else [f"{nums[i]}-{nums[j]}"])
        i = j + 1
    return ", ".join(out)


def bibtex(refs: Iterable[Ref], keys: Callable[[str], str] | None = None) -> str:
    out = []
    for r in refs:
        k = keys(r.key) if keys else r.bibkey
        if r.title:
            etal = r.authors.endswith(" et al.")
            names = [x.strip() for x in r.authors.removesuffix(" et al.").split(",")] + (["others"] if etal else [])
            rows = [("author", " and ".join(n if n == "others" else "{" + n + "}" for n in names)), ("title", "{" + r.title + "}"),
                    ("journal", r.journal), ("year", r.year), ("volume", r.volume), ("pages", r.pages.replace("-", "--")),
                    ("doi", r.doi)]
            out.append(f"@article{{{k},\n" + ",\n".join(f"  {a} = {{{b}}}" for a, b in rows if b) + "\n}")
        else:
            out.append(f"@misc{{{k},\n  note = {{{r.text}}}\n}}")
    return "\n\n".join(out) + ("\n" if out else "")


# ------------------------------------------------------------------------------------------------ wording
def _g(x: float) -> str:
    """A number as a person writes it: 40, 0.5, 298.15, 10,344."""
    x = float(x)
    if abs(x - round(x)) < 1e-6 * max(1.0, abs(x)):
        return f"{round(x):,}"
    return f"{x:.4g}" if abs(x) < 100 else f"{x:.6g}"


def _distinct(values: Iterable) -> list:
    out = []
    for v in values:
        if v is not None and v not in out:
            out.append(v)
    return out


def _span(values: Iterable, unit: str = "") -> str:
    """``40 Å``, ``298.15 or 310 K``, ``300 to 512``: the values the runs have, in one phrase; "" for none."""
    v = sorted(_distinct(round(float(x), 6) for x in values if x is not None))
    if not v:
        return ""
    u = f" {unit}" if unit else ""
    if len(v) == 1:
        return _g(v[0]) + u
    if len(v) == 2:
        return f"{_g(v[0])} or {_g(v[1])}{u}"
    return f"{_g(v[0])} to {_g(v[-1])}{u}"


def _list(items: Sequence[str], word: str = "and") -> str:
    items = [str(x) for x in items]
    if len(items) < 3:
        return f" {word} ".join(items)
    return ", ".join(items[:-1]) + f" {word} " + items[-1]


_WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split()


def _n(k: int, noun: str = "", plural: str = "") -> str:
    w = _WORDS[k] if 0 <= k < len(_WORDS) else f"{k:,}"
    return w if not noun else f"{w} {noun if k == 1 else (plural or noun + 's')}"


def _cap(s: str) -> str:
    return s[:1].upper() + s[1:]


def with_error(value: float, se: float | None, nd: int = 2) -> str:
    """``20.4 ± 0.7``: the error to one significant digit (two when it starts with 1), the value to the same place;
    never more than ``nd`` decimals."""
    if se is None or not math.isfinite(se) or se <= 0:
        return f"{value:.{nd}f}"
    e = math.floor(math.log10(se))
    if round(se / 10 ** e, 6) < 1.95:
        e -= 1
    d = min(max(0, -e), nd)
    return f"{value:.{d}f} ± {se:.{d}f}"


# ------------------------------------------------------------------------------------------------ the paragraphs
def _group_key(f: Facts) -> tuple:
    return f.kind, f.engine, f.ewald            # MTS-2: not the time stepping, which follows the molecule


def _mts_sentence(runs: Sequence[Facts], G) -> str:
    """Which films ran with multiple time stepping (MTS-1; the default without hydrogen at 2 fs, MTS-2), and how."""
    on = [f for f in runs if f.mts > 1]
    if not on:
        return ""
    if len(on) == len(runs):
        where = "In the film"
    elif not any(f.has_hydrogen for f in on) and all(f.has_hydrogen for f in runs if f.mts <= 1):
        where = "In the films of the molecules without hydrogen"
    else:
        where = "In the films of " + _list(sorted(_distinct(f.name for f in on)))
    out = []
    for split in ("nonbonded", "reciprocal"):
        part = [f for f in on if (f.cfg.get("mts_split") or "nonbonded") == split]
        if part:
            dt = [f.mts * float(f.cfg.get("timestep") or 1.0) for f in part]
            out.append(("reciprocal-space" if split == "reciprocal" else "nonbonded")
                       + f" forces were evaluated every {_span(dt, 'fs')}")
    return f" {where} the " + " or the ".join(out) + " and the others every step" + _cite(G.R_RESPA, G.R_LAGARDERE) + "."


def _timestep(runs: Sequence[Facts]) -> str:
    if runs[0].kind == FILM:
        return _span([f.cfg.get("timestep") for f in runs], "fs")
    dts = {f.has_hydrogen: set() for f in runs}
    for f in runs:
        dts[f.has_hydrogen].add(float(f.cfg.get("timestep") or 1.0))
    if len(dts) == 2 and all(len(v) == 1 for v in dts.values()) and dts[True] != dts[False]:
        return (f"{_g(next(iter(dts[True])))} fs for the molecules with hydrogen and {_g(next(iter(dts[False])))} fs for "
                "those without")
    return _span({x for v in dts.values() for x in v}, "fs")


def _software(runs: Sequence[Facts], G) -> str:
    openmm = runs[0].engine == "openmm"
    builds = [b for f in runs for b in f.builds() if b]
    versions = _distinct(b.get("version") for b in builds)
    s = ("OpenMM" if openmm else "LAMMPS") + (f" {_list([str(v) if openmm else f'({v})' for v in versions], 'and')}"
                                            if versions else "")
    s += _cite(G.R_OPENMM8 if openmm else G.R_LAMMPS)
    if openmm:
        platforms = _distinct(b.get("platform") for b in builds)
        precisions = _distinct(b.get("precision") for b in builds)
        if platforms:
            s += (f" ({_list(platforms, 'or')} platform" + ("s" if len(platforms) > 1 else "")
                  + (f", {_list(precisions, 'or')} precision" if precisions else "") + ")")
    return s


def _model(runs: Sequence[Facts], G, known) -> str:
    liquids = _distinct((f.smiles or f.name) for f in runs)
    labels: dict[str, list[Facts]] = {}
    for f in runs:
        labels.setdefault(_field_name(f), []).append(f)
    what = f"The {len(liquids)} liquids were" if len(liquids) > 1 else f"Liquid {runs[0].name} was"
    parts = []
    for label, fs in labels.items():
        refs = _distinct(r for f in fs for r in (f.molecule.get("references") or []))
        cites = _cite(*[recorded_reference(r, known) for r in refs])
        where = "" if len(labels) == 1 else f" ({_n(len(_distinct(f.smiles for f in fs)), 'liquid')})"
        parts.append(f"{label}{cites}{where}")
    s = f"{what} described with the all-atom force field{'s' if len(parts) > 1 else ''} {_list(parts)}. "
    s += _fallback_sentence(runs)
    mixing = _distinct(f.molecule.get("mixing") for f in runs)
    words = {"geometric": "are the geometric means of the atoms' own", "arithmetic": "follow the Lorentz-Berthelot rules",
             "sixthpower": "follow the sixth-power rules"}
    bits = []
    if mixing:
        bits.append("The Lennard-Jones parameters of unlike atoms " + _list([words.get(m, f"follow the {m} rule")
                                                                            for m in mixing], "or"))
    s14 = _distinct((tuple(f.molecule.get("special_lj") or ()), tuple(f.molecule.get("special_coul") or ())) for f in runs)
    if len(s14) == 1 and len(s14[0][0]) == 3 and len(s14[0][1]) == 3:
        lj, co = s14[0][0][2], s14[0][1][2]
        bits.append("the 1-4 Lennard-Jones and Coulomb interactions are scaled by "
                    + (_g(lj) if abs(lj - co) < 1e-9 else f"{lj:.4g} and {co:.4g}"))
    if bits:
        s += _cap(", and ".join(bits)) + ". "
    s += "No bond or angle was constrained."
    changed = [f for f in runs if f.molecule.get("overrides")]
    if changed:
        which = "this run" if len(runs) == 1 else "all runs" if len(changed) == len(runs) else f"{_n(len(changed))} of the runs"
        sets = _distinct(_overrides(f) for f in changed)
        s += (f" In {which} parameters differ from the published force field: " + "; or ".join(sets) + "."
              if len(sets) <= 3 else f" In {which} parameters differ from the published force field, in {len(sets)} different "
              "ways: the supporting information should list them.")
    return s + _refit_sentence(runs)


def _refit_sentence(runs: Sequence[Facts]) -> str:
    """FF-1g: what the paragraph says of runs whose perfluoroether torsions are not the published ones."""
    refit = [f for f in runs if (f.molecule.get("options") or {}).get("ether_torsions") == "refit2026"]
    if not refit:
        return ""
    which = "" if len(refit) == len(runs) else f" In {_n(len(refit))} of the runs"
    return ((which + " the" if which else " The") + " torsions about the C-C and C-O bonds next to a perfluoroether oxygen were not the published "
            "ones: they were refitted to relaxed torsion scans of small perfluoroethers at the ωB97X-D3(BJ)/def2-TZVPP level on GFN2-xTB "
            "geometries (QuantaBench's set refit2026), with all other parameters unchanged.")


def _fallback_sentence(runs: Sequence[Facts]) -> str:
    """What a methods paragraph must say when a molecule's parameters are not all published (``md.ff_any``'s grade), or are
    LigParGen's (``md.ligpargen``: a comparison set). One sentence per molecule and force field; it names the force field where the
    molecule was run with more than one."""
    from .forcefield import short_label

    seen: dict[tuple, str] = {}
    models: dict[str, set] = {}
    for f in runs:
        models.setdefault(f.smiles or f.name, set()).add(short_label(f.molecule))
    changed = {(f.smiles or f.name, short_label(f.molecule)) for f in runs if f.molecule.get("overrides")}
    for f in runs:
        m = f.molecule
        mol, ff = f.smiles or f.name, short_label(m)
        several = len(models[mol]) > 1
        tier = str(m.get("tier") or "")
        if m.get("forcefield") == "oplsaa-any" and tier and tier != "all published":
            charges = ((m.get("options") or {}).get("charges") or {})
            how = f" Its partial charges are {charges['label']}." if charges.get("status") == "computed" and charges.get("label") else ""
            who = f"{f.name} with {ff}" if several else f.name
            seen.setdefault((mol, ff), f"For {who}, not every parameter is a published value ({tier}: {m.get('recipe', '')}); "
                            "the others come from the nearest OPLS-AA type, a generic term, a related group or a fit to quantum chemistry, each listed with its source "
                            f"in the run's force-field report.{how} This model has not been validated against measured liquid properties. ")
        lpg = (m.get("options") or {}).get("ligpargen")
        if lpg:
            avg = " (the charges averaged over symmetry-equivalent atoms)" if lpg.get("charges_averaged") else ""
            own = ", apart from the changed ones," if (mol, ff) in changed else ""
            who = f"In the runs of {f.name} with {ff}, the" if several else "The"
            of = "" if several else f" of {f.name}"
            by = f"the output of LigParGen {lpg.get('version', '')}{avg}"
            if m["options"].get("wj_lj"):                  # QuantaBench's mix, not LigParGen's output as it stands
                seen.setdefault((mol, ff), f"{who} atom types, bonded parameters and partial charges{of} are{own} {by}; the Lennard-Jones parameters "
                                "of its perfluoroalkyl carbons and fluorines were replaced by Watkins and Jorgensen's, as OPLS-AA/PF assigns them. "
                                "This combination was made with QuantaBench for comparison; it is not LigParGen's output as it stands and has not been "
                                "validated here against measured liquid properties. ")
                continue
            seen.setdefault((mol, ff), f"{who} parameters and the partial charges{of} are{own} {by}, used for comparison; they have not been "
                            "validated here against measured liquid properties. ")
    return "".join(seen.values())


def _field_name(f: Facts) -> str:
    return (f.molecule.get("label") or f.molecule.get("forcefield") or "an unnamed force field").split(":")[0].strip()


def _overrides(f: Facts, limit: int = 4) -> str:
    """The changed parameters of one run in words: ``the charge of opls_956 (-0.22 to -0.308)``."""
    o = f.molecule.get("overrides") or {}
    out = []
    for name, v in o.items():
        word, _, rest = str(name).partition(" ")
        what = f"the {word} of {rest}" if rest else f"the Lennard-Jones parameters of {name}"
        v = v if isinstance(v, dict) else {}
        new, was = ((x if isinstance(x, (list, tuple)) else [x]) for x in (v.get("charge"), v.get("was")))      # a list: md.ring_types
        out.append(what + (f" ({', '.join(f'{b:g} to {a:g}' for a, b in zip(new, was))})" if all(isinstance(x, (int, float)) for x in (*new, *was))
                           else ""))
    return _list(out) if len(out) <= limit else _list([*out[:limit], f"{_n(len(out) - limit)} more"])


def _n_conformers(f: Facts) -> int:
    """The conformers the box started from (``liquid_setup.json``'s ``start``); 1 for a folder without the record."""
    conf = ((f.meta.get("start") or {}).get("conformers") or {})
    try:
        return max(1, int(conf.get("n") or 1))
    except (TypeError, ValueError):
        return 1


def _run_shapes(f: Facts) -> str:
    """How a QuantaBench run folder's conformers were made (``--conformers-from``), "" for a start from the box's own
    search: "tblite-gfn2 energies"."""
    conf = ((f.meta.get("start") or {}).get("conformers") or {})
    return str(conf.get("method") or "").split(" (QuantaBench run ")[0] if conf.get("source") else ""


def _stereo_built(f: Facts) -> str:
    """The isomer built when the SMILES left stereo open with isomers that are different liquids, else ""."""
    st = (f.meta.get("start") or {}).get("stereo") or (f.meta.get("molecule") or {}).get("stereo") or {}
    return str(st.get("built_smiles") or "") if st.get("open") and int(st.get("distinct") or 1) > 1 else ""


def _start(runs: Sequence[Facts], G) -> str:
    slab = runs[0].kind == SLAB
    n = _span([f.meta.get("n_molecules") for f in runs])
    atoms = _span([f.meta.get("n_atoms") for f in runs])
    pack = _distinct(f.meta.get("packing") for f in runs)
    how = {"lattice": "placed on a lattice" + (" with random orientations" if all(
        f.cfg.get("orientation") == "random" for f in runs) else ""), "packmol": "packed with Packmol" + _cite(G.R_PACKMOL)}
    s = f"{'Each box' if len(runs) > 1 else 'The box'} held {n} molecules ({atoms} atoms)"
    if pack:
        s += ", " + _list([how.get(p, f"packed by {p}") for p in pack], "or")
    given = [f for f in runs if _run_shapes(f)]
    nconf = [_n_conformers(f) for f in runs if not _run_shapes(f)]
    if not nconf:
        pass
    elif max(nconf) == 1:
        s += " in the lowest-energy conformer of an MMFF94s conformer search" + _cite(G.R_MMFF94S, G.R_ETKDG3)
    else:                                       # CONF-START-1: what was built, not what was asked for
        many = sorted(_distinct(n for n in nconf if n > 1))
        s += (f" in {_span(many)} low-energy conformers of an MMFF94s conformer search" + _cite(G.R_MMFF94S, G.R_ETKDG3)
              + ", assigned at random with the weights of their MMFF94s Boltzmann factors")
        if min(nconf) == 1:
            s += " (one conformer for the molecules without a backbone torsion)"
    if given:                                   # BULK-START-1: shapes from a QuantaBench run folder
        k = [_n_conformers(f) for f in given]
        s += (f", or, in {_n(len(given), 'run')}," if nconf else "") + (
            " in the lowest-energy conformer" if max(k) == 1 else f" in {_span(k)} low-energy conformers"
        ) + f" of a separate conformer search ({'; '.join(_distinct(_run_shapes(f) for f in given))})" + (
            "" if max(k) == 1 else ", assigned at random with the weights of their Boltzmann factors")
    s += ". "
    for name, built in _distinct((f.name, _stereo_built(f)) for f in runs if _stereo_built(f)):     # STEREO-1
        s += f"The stereochemistry of {name} was not given, and the isomer {built} was built. "
    warm = _span([f.cfg.get("warmup_ps") for f in runs], "ps")
    s += f"After an energy minimization and {warm} of dynamics at constant volume with half the time step"
    comp = [f for f in runs if f.stage("bulk", "compress")]
    if comp:
        s += f", {'the lattice starts were' if len(comp) < len(runs) else 'each box was' if len(runs) > 1 else 'the box was'} compressed to the estimated liquid " \
             f"density in {_span([f.cfg.get('compress_ps') for f in comp], 'ps')}"
    ann = [f for f in runs if f.cfg.get("anneal_temperature")]
    if ann:
        s += (f", annealed at {_span([f.cfg['anneal_temperature'] for f in ann], 'K')} for "
              f"{_span([f.cfg.get('anneal_ps') for f in ann], 'ps')} and cooled over "
              f"{_span([f.cfg.get('cool_ps') for f in ann], 'ps')}")
    t = _span([f.cfg.get("temperature") for f in runs], "K")
    p = _span([f.cfg.get("pressure_atm") for f in runs], "atm")
    if slab:
        s += (f", and the bulk liquid was equilibrated at {t} and {p} for {_span([f.cfg.get('bulk_ns') for f in runs], 'ns')} "
              "with isotropic volume changes. "
              f"The box was then opened along z with {_span([f.cfg.get('vacuum') for f in runs], 'Å')} of vacuum on each side, "
              f"which left a liquid film about {_span([f.cfg.get('slab_thickness') for f in runs], 'Å')} thick with two free "
              f"surfaces and {_edges(runs)}. The film was held at {t} and constant volume for "
              f"{_span([f.cfg.get('settle_ns') for f in runs], 'ns')} to settle and "
              f"{_span([f.cfg.get('production_ns') for f in runs], 'ns')} of production.")
    elif runs[0].kind == FLOW:
        ch = [f.meta.get("choices") or {} for f in runs]
        flow = [f.meta.get("flow") or {} for f in runs]
        acc = _distinct(x["acceleration_nm_ps2"] for w in flow for x in w.get("stages") or [])
        length = _span([round(float((f.result or {}).get("box_A", [0, 0, f.cfg.get("slab_thickness") or 0])[2]), 1)
                        for f in runs], "Å")
        s += (f", the liquid ran at {t} and {p} with isotropic volume changes, {_span([c.get('equil_ns') for c in ch], 'ns')} "
              f"to equilibrate and {_span([c.get('volume_ns') for c in ch], 'ns')} for its mean volume, which the box then kept. "
              f"In this box, {length} long, every atom got the acceleration A cos(2πz/Lz) along x, with A = "
              f"{_list([_g(a) for a in sorted(acc)])} nm/ps^2 one after the other, {_span([w.get('settle_ps') for w in flow], 'ps')} "
              f"to settle and {_span([w.get('ns') for w in flow], 'ns')} of production each.")
    else:
        eq = [f.meta.get("equil_ns") for f in runs]
        npt = [f.stage("bulk", "npt") for f in runs]
        prod = [st.ns - float(e or 0.0) for st, e in zip(npt, eq) if st is not None]
        s += f", the liquid ran at {t} and {p} with isotropic volume changes, {_span(eq, 'ns')} to equilibrate and " \
             f"{_span([round(x, 4) for x in prod], 'ns')} of production."
        gas = [f.meta["gas"] for f in runs if f.meta.get("gas")]
        if gas:
            s += (f" The vapour was treated as an ideal gas: {_span([g.get('copies') for g in gas])} copies of the molecule "
                  "that do not interact with each other, with the same force field and time step, for "
                  f"{_span([g.get('ns') for g in gas], 'ns')} each.")
    return s


def _edges(runs: Sequence[Facts]) -> str:
    v = sorted(_distinct(round(f.lateral, 1) for f in runs if f.lateral))
    if not v:
        return "the cross section of the bulk box"
    sq = [f"{x:.1f} x {x:.1f}" for x in v]
    if len(v) == 1:
        return f"a cross section of {sq[0]} Å"
    return f"cross sections of {sq[0]} or {sq[1]} Å" if len(v) == 2 else f"cross sections from {sq[0]} to {sq[-1]} Å"


def _film_model(runs: Sequence[Facts], G, known) -> str:
    """The molecules of the films, the water and the ions with their force fields."""
    films = {f.smiles: f for f in runs if f.meta.get("per_side")}
    parts = {c["role"]: {} for f in runs for c in f.meta.get("components") or []}
    for f in runs:
        for c in f.meta.get("components") or []:
            parts[c["role"]].setdefault(c["molecule"].get("label") or c["name"], c)

    def cite(c: dict) -> str:
        return _cite(*[recorded_reference(r, known) for r in c["molecule"].get("references") or []])

    s = ""
    if films:
        s += (f"{_list([f.name for f in films.values()])} {'was' if len(films) == 1 else 'were'} described with the all-atom force "
              "field " + _list([label.split(":")[0] + cite(c) for label, c in parts["film"].items()]) + ". ")
    s += "The water was " + _list(["rigid " + label.removesuffix(", rigid") + cite(c) for label, c in parts["water"].items()], "or")
    if parts.get("ion"):
        ions = _distinct(c["name"] for c in parts["ion"].values())
        s += f", with {_list(ions)} as the counter-ion{'s' if len(ions) > 1 else ''}" + cite(next(iter(parts["ion"].values())))
    mixing = _distinct(f.molecule.get("mixing") for f in runs if f.meta.get("per_side"))
    if mixing == ["geometric"]:
        s += (". The Lennard-Jones parameters of unlike atoms, the water's oxygen included, are the geometric means of the atoms' "
              "own")
    elif mixing == ["arithmetic"]:
        s += ". The Lennard-Jones parameters of unlike atoms, the water's oxygen included, follow the Lorentz-Berthelot rules"
    s += ". The water molecules and the X-H bonds of the others were rigid."
    changed = _distinct(_overrides(f) for f in runs if f.molecule.get("overrides"))
    if changed:
        s += f" Parameters that differ from the published force field: {'; or '.join(changed)}."
    films_of = [f for f in runs if f.meta.get("per_side")]
    said = _fallback_sentence(films_of).strip()
    return s + _refit_sentence(films_of) + (f" {said}" if said else "")


def _film_start(runs: Sequence[Facts], G) -> str:
    films = [f for f in runs if f.meta.get("per_side")]
    s = (f"A layer of water {_span([f.cfg.get('slab_thickness') for f in runs], 'Å')} thick with a cross section of "
         f"{_list([f'{_g(x)} x {_g(x)}' for x in sorted(_distinct(f.cfg.get('lateral') for f in runs))], 'or')} Å stood between two "
         f"vacuum gaps of at least {_span([f.cfg.get('vacuum') for f in runs], 'Å')}")
    if films:
        areas = _span([round(float(f.meta["area_per_molecule_A2"]), 1) for f in films], "Å^2")
        s += (f". {_span([f.meta['per_side'] for f in films])} molecules were placed on each of its two surfaces, the heads in the "
              f"water and the tails out, which gives {areas} per molecule")
        if len(films) < len(runs):
            s += "; the clean water was simulated in the same way"
    t = _span([f.cfg.get("temperature") for f in runs], "K")
    return s + (f". After an energy minimization the system was held at {t} and constant volume for "
                f"{_span([f.cfg.get('settle_ns') for f in runs], 'ns')} to settle and "
                f"{_span([f.cfg.get('production_ns') for f in runs], 'ns')} of production.")


def _film_analysis(runs: Sequence[Facts], G) -> str:
    done = [f.result for f in runs if f.result]
    s = "The surface tension was calculated with the test-area method" + _cite(G.R_GLOOR, G.R_VEGA_SURFACE)
    eps = _span([(r.get("sigma") or {}).get("strain") for r in done])
    if eps:
        s += f", with area changes of ±{eps} every {_span([f.cfg.get('ta_every', 0) * float(f.cfg.get('timestep') or 1.0) for f in runs], 'fs')}"
    s += ", the molecules moved as wholes. Its standard error comes from block averages. "
    if any(r.get("pressure_mN_m") is not None for r in done):
        s += "The surface pressure is the difference from the clean water of the same model. "
    if any((r.get("structure") or {}).get("film") for r in done):
        s += ("The surface of the water is its Gibbs dividing surface; a molecule counts to the film when its head lies less than 6 "
              "Å below it, and the area per molecule is that of the film.")
    return s.strip()


def _dynamics(runs: Sequence[Facts], G) -> str:
    f0 = runs[0]
    openmm = f0.engine == "openmm"
    s = f"The simulations ran in {_software(runs, G)} with a time step of {_timestep(runs)}. "
    if openmm:
        s += ("The temperature was kept by Langevin dynamics (the middle scheme" + _cite(G.R_LANGEVIN_MIDDLE) + ", friction "
              f"{_span([f.cfg.get('friction') for f in runs])} per ps)" + (". " if f0.kind == FILM else
              " and the pressure by a Monte Carlo barostat"
              + _cite(G.R_MC_BAROSTAT) + f" every {_span([f.cfg.get('barostat_every') for f in runs])} steps. "))
    else:
        s += ("Nosé-Hoover chains" + _cite(G.R_NOSE, G.R_HOOVER, G.R_MTK) + " kept the temperature and the pressure, with "
              f"damping times of {_span([f.cfg.get('tdamp') for f in runs], 'fs')} and "
              f"{_span([f.cfg.get('pdamp') for f in runs], 'fs')}. ")
    if f0.kind == FLOW and openmm:
        s += ("Under the acceleration a stochastic velocity rescaling" + _cite(G.R_BUSSI) + " with a time constant of "
              f"{_span([(f.meta.get('flow') or {}).get('thermostat_ps') for f in runs], 'ps')} kept the temperature of the "
              "velocities without the flow. ")
    elif f0.kind == FLOW:
        s += "Under the acceleration the thermostat saw the velocities without the flow. "
    rc = _span([f.cfg.get("cutoff") for f in runs], "Å")
    acc = _distinct(f.cfg.get("kspace_accuracy") for f in runs)
    if f0.ewald:
        s += ("The dispersion interactions were summed without a cutoff, in "
              + ("the particle mesh Ewald method for r^-6" + _cite(G.R_SPME, G.R_INTVELD) if openmm
                 else "a particle-particle particle-mesh method for r^-6" + _cite(G.R_INTVELD, G.R_ISELE_HOLDER))
              + f" with a real-space range of {rc}")
    else:
        s += f"The Lennard-Jones interactions were cut off at {rc}"
        s += (", with the homogeneous tail correction to the energy and the pressure of the bulk liquid" if f0.kind != SLAB else
              ", with the homogeneous tail correction during the bulk stage and none in the film")
    s += (", and the Coulomb interactions " + ("by particle mesh Ewald" + _cite(G.R_SPME) if openmm else
          "by the particle-particle particle-mesh method" + (f" at a relative accuracy of {_accuracy(acc)}" if acc else "")) + ".")
    s += _mts_sentence(runs, G)
    return s


def _accuracy(acc: Sequence[float]) -> str:
    out = []
    for a in sorted(acc):
        e = round(math.log10(a))
        out.append(f"10^{e}" if abs(a / 10 ** e - 1) < 1e-6 else f"{a:g}")
    return _list(out, "or")


def _sigma_analysis(runs: Sequence[Facts], G) -> str:
    done = [f for f in runs if f.result and f.result.get("sigma")]
    s = ("The surface tension follows from the pressure tensor, σ = (Lz/2)<Pzz - (Pxx + Pyy)/2>" + _cite(G.R_KIRKWOOD_BUFF)
         + ", where the factor of one half counts the two surfaces")
    if not done:
        return s + "."
    est = _distinct(f.result.get("sigma_estimator") for f in done)
    every = _span([f.result["sigma"].get("sample_every_fs") for f in done], "fs")
    prec = _distinct(f.result["sigma"].get("sigma_precision") for f in done)
    s += ". "
    if every:
        double = [f for f in done if f.result["sigma"].get("sigma_precision") == "double"]
        s += f"It was sampled every {every} of production"
        if prec == ["double"]:
            s += ", in double precision"
        elif double:
            s += (f", in double precision in {_n(len(double))} runs and at the precision of the dynamics in the other "
                  f"{_n(len(done) - len(double))}")
        s += ". "
    blocks = _distinct((f.result["sigma"].get("n_blocks"), round(float(f.result["sigma"].get("block_ns") or 0), 3)) for f in done
                       if f.result["sigma"].get("error_bar", "blocks") == "blocks")
    if len(blocks) == 1:
        s += f"Its standard error comes from {_n(int(blocks[0][0]))} blocks of {_g(blocks[0][1])} ns. "
    else:
        s += "Its standard error comes from block averages" + _cite(G.R_FLYVBJERG) + ". "
    chk = [f.result["sigma_frame_check"] for f in done if f.result.get("sigma_frame_check")]
    if chk and "on-the-fly" in est:
        worst = max(abs(float(c.get("offset_mN_m") or 0.0)) for c in chk)
        n = _span([c.get("n") for c in chk])
        s += (f"An independent evaluation of {n} saved configurations{' per run' if len(done) > 1 else ''} in double precision"
              f" agreed within {max(worst, 0.01):.2f} mN/m on average. ")
    ta = [f for f in done if f.result.get("sigma_test_area")]
    if ta:
        eps = _span([f.result["sigma_test_area"].get("strain") for f in ta])
        s += ("The test-area method" + _cite(G.R_GLOOR) + f", with area changes of ±{eps}, gave a second estimate"
              + ("" if len(ta) == len(done) else f" for {_n(len(ta))} of the runs") + ". ")
    tail = [f for f in done if (f.result.get("sigma") or {}).get("tail")]
    if tail:
        s += ("The dispersion beyond the cutoff was added to σ afterwards from the fitted density profile" + _cite(G.R_BLOKHUIS)
              + ". ")
    s += "The density of the liquid is the mean over the second half of the bulk stage."
    return s


def _bulk_analysis(runs: Sequence[Facts], G) -> str:
    s = ("The density is the mean over the production; more of the start was left out where the density or the energy "
         "settled later" + _cite(G.R_CHODERA_EQ) + ". The thermal expansion and the isothermal compressibility follow from "
         "the fluctuations of the volume and the energy.")
    if any(f.meta.get("gas") for f in runs):
        s += (" The heat of vaporization is ΔHvap = <U>gas - <U>liquid/N + RT, without corrections for the polarization of "
              "the molecule in the liquid, for quantum vibrations or for the vapour's non-ideality; the solubility parameter "
              "is the root of (ΔHvap - RT) over the molar volume.")
    return s + (" Standard errors are the larger of the one from ten blocks and the one from the correlation time.")


def _flow_analysis(runs: Sequence[Facts], G) -> str:
    s = ("The viscosity follows from the amplitude V of the flow, η = Aρ/(Vk^2) with k = 2π/Lz" + _cite(G.R_GOSLING, G.R_HESS_VISCOSITY)
         + ". ")
    how = _distinct((f.result.get("viscosity") or {}).get("how") for f in runs if f.result)
    if "extrapolated" in how:
        s += ("Where it changed with A, it was extrapolated to A = 0 along a straight line in A^2, and otherwise averaged over "
              "the accelerations. " if len(how) > 1 else "It was extrapolated to A = 0 along a straight line in A^2. ")
    elif "mean" in how:
        s += "It did not change with A within its errors, so the mean over the accelerations is given. "
    if any((f.result or {}).get("diffusion") for f in runs):
        s += ("The self-diffusion coefficient is the slope of the mean square displacement of the molecules' centres of mass "
              "along y and z, across the flow, from the lag at which they had moved by their own diameter, corrected for the "
              "periodic images" + _cite(G.R_YEH_HUMMER) + " with the viscosity of the same run. ")
    return s + "The density is that of the constant-pressure stage."


def _replicas(runs: Sequence[Facts]) -> str:
    by = _by_liquid(runs)
    if len(runs) == 1:
        return ""
    n = sorted({len(v) for v in by.values()})
    if n == [1]:
        return ""
    each = "Every liquid" if len(by) > 1 else "The liquid"
    count = f"{_n(n[0])} times" if len(n) == 1 else f"{_n(n[0])} to {_n(n[-1])} times"
    count = {"one times": "once", "two times": "twice"}.get(count, count)
    return (f"{each} was simulated {count} from independent starts; the values given are the means of the runs, weighted by "
            "their errors, and the error is widened where the runs scatter more than their own errors say.")


def _by_liquid(runs: Iterable[Facts]) -> dict[tuple, list[Facts]]:
    out: dict[tuple, list[Facts]] = {}
    for f in runs:
        out.setdefault(f.liquid, []).append(f)
    return out


def paragraphs(runs: Sequence[Facts], known: dict[str, Ref] | None = None) -> list[str]:
    """The paragraphs of one group of runs (same kind, engine and treatment of the dispersion), citations unresolved."""
    from ..chem import method_guide as G

    known = _guide_by_doi() if known is None else known
    if runs[0].kind == FILM:
        rep = _replicas(runs)
        return [_film_model(runs, G, known), _film_start(runs, G), _dynamics(runs, G), _film_analysis(runs, G) + (f" {rep}" if rep
                                                                                                             else "")]
    last = {SLAB: _sigma_analysis, BULK: _bulk_analysis, FLOW: _flow_analysis}[runs[0].kind](runs, G)
    rep = _replicas(runs)
    return [_model(runs, G, known), _start(runs, G), _dynamics(runs, G), last + (f" {rep}" if rep else "")]


# ------------------------------------------------------------------------------------------------ the results
def results(runs: Sequence[Facts]) -> list[dict]:
    """One row per liquid, box and temperature: its runs pooled, and the measured value the folders have."""
    from ..dist.campaign import pool
    from .forcefield import ether_suffix

    rows = []
    for fs in _by_liquid(runs).values():
        f = fs[0]
        row: dict = {"liquid": f.name if len({x.name for x in fs}) == 1 else _shared_name(fs), "smiles": f.smiles,
                     "kind": f.kind,
                     "force_field": _field_name(f) + ether_suffix(f.molecule) + (" (changed)" if f.molecule.get("overrides") else ""),
                     "temperature_K": float(f.cfg.get("temperature") or 0.0), "runs": len(fs),
                     "molecules": f.meta.get("n_molecules"), "atoms": f.meta.get("n_atoms")}
        done = [x.result for x in fs if x.result]
        if f.kind == SLAB:
            row["edge_A"] = f.lateral
            s = pool((_sigma(r), r["sigma"].get("sem_mN_m")) for r in done if r.get("sigma"))
            if s:
                row.update(sigma=s["mean"], sigma_se=s["se"])
            row.update(_plain("density", [(r.get("bulk") or {}).get("density_g_cm3") for r in done],
                              [(r.get("bulk") or {}).get("sem_g_cm3") for r in done]))
            row["sigma_measured"] = next((x.cfg["reference_sigma"] for x in fs if x.cfg.get("reference_sigma")), None)
            row["density_measured"] = next((x.cfg["reference_density"] for x in fs if x.cfg.get("reference_density")), None)
        elif f.kind == FILM:
            row["water"] = (f.meta.get("water") or {}).get("label")
            row["area"] = f.meta.get("area_per_molecule_A2")
            got = [((r.get("structure") or {}).get("film") or {}).get("area_per_molecule_A2") for r in done]
            row.update(_plain("film_area", got, [None] * len(got)))
            row.pop("film_area_se", None)
            for out, key, se in (("sigma", "sigma_mN_m", "sigma_se"), ("pressure", "pressure_mN_m", "pressure_se")):
                p = pool((r.get(key), r.get(se)) for r in done if r.get(key) is not None)
                if p:
                    row.update({out: p["mean"], f"{out}_se": p["se"]})
        elif f.kind == FLOW:
            for out, part, key, se in (("density", None, "density_g_cm3", "density_se"),
                                       ("viscosity", "viscosity", "eta_mPa_s", "eta_se"),
                                       ("diffusion", "diffusion", "D_1e9_m2_s", "D_se")):
                got = [r if part is None else (r.get(part) or {}) for r in done]
                p = pool((g.get(key), g.get(se)) for g in got)
                if p:
                    row.update({out: p["mean"], f"{out}_se": p["se"]})
            refs = [x.meta.get("references") or {} for x in fs]
            for out, key in (("density", "density_g_cm3"), ("viscosity", "viscosity_mPa_s"),
                             ("diffusion", "diffusion_1e9_m2_s")):
                row[f"{out}_measured"] = next((r[key] for r in refs if r.get(key)), None)
        else:
            for out, key, se in (("density", "density_g_cm3", "density_se"), ("dHvap", "dHvap_kJ_mol", "dHvap_se"),
                                 ("solubility", "solubility_parameter_MPa05", "solubility_parameter_se")):
                p = pool((r.get(key), r.get(se)) for r in done)
                if p:
                    row.update({out: p["mean"], f"{out}_se": p["se"]})
            refs = [x.meta.get("references") or {} for x in fs]
            row["density_measured"] = next((r["density_g_cm3"] for r in refs if r.get("density_g_cm3")), None)
            row["dHvap_measured"] = next((r["dHvap_kJ_mol"] for r in refs if r.get("dHvap_kJ_mol")), None)
        row["given"] = _given(row, fs)
        rows.append(row)
    return rows


#: a row's value to compare with -> the property it is (``chem.thermoml.PROPERTIES``)
_REFERENCE_KEYS = {"sigma": "surface_tension", "density": "density", "dHvap": "heat_of_vaporization", "viscosity": "viscosity",
                   "diffusion": "self_diffusion"}


def _given(row: dict, fs: Sequence[Facts]) -> str:
    """The row's values to compare with that were typed in at set-up and not looked up ("sigma, density"), by the folders' notes. Only a
    value from the look-up may be called measured."""
    from ..chem import measured as MS

    note = next((n for x in fs if (n := str(x.cfg.get("reference_note") or (x.meta.get("references") or {}).get("note") or "").strip())), "")
    return ", ".join(k for k, prop in _REFERENCE_KEYS.items() if row.get(f"{k}_measured") is not None and not MS.looked_up(note, prop))


def _is_given(row: dict, key: str) -> bool:
    return key.removesuffix("_measured") in str(row.get("given") or "").split(", ")


def _shared_name(fs: Sequence[Facts]) -> str:
    """c6f14_r1, c6f14_r2 -> c6f14: the names' common start, when it says something."""
    import os

    p = os.path.commonprefix([f.name for f in fs]).rstrip("_- .")
    p = re.sub(r"[_\- ]r$", "", p)
    return p if len(p) >= 3 else fs[0].name


def _sigma(r: dict) -> float | None:
    s = r["sigma"]
    return s.get("corrected_mN_m", s.get("mean_mN_m"))


def _plain(name: str, values: list, errors: list) -> dict:
    v = [(float(x), float(e or 0.0)) for x, e in zip(values, errors) if x is not None]
    if not v:
        return {}
    m = sum(x for x, _ in v) / len(v)
    own = math.sqrt(sum(e * e for _, e in v)) / len(v)
    sd = math.sqrt(sum((x - m) ** 2 for x, _ in v) / (len(v) - 1) / len(v)) if len(v) > 1 else 0.0
    return {name: m, f"{name}_se": max(own, sd)}


_COLUMNS = {
    SLAB: (("Liquid", "liquid", None), ("T (K)", "temperature_K", None), ("Runs", "runs", None),
           ("Molecules", "molecules", None), ("Edge (Å)", "edge_A", None), ("Density (g/cm³)", "density", 4),
           ("Measured", "density_measured", None), ("σ (mN/m)", "sigma", 2), ("Measured", "sigma_measured", None)),
    BULK: (("Liquid", "liquid", None), ("T (K)", "temperature_K", None), ("Runs", "runs", None),
           ("Molecules", "molecules", None), ("Density (g/cm³)", "density", 4), ("Measured", "density_measured", None),
           ("ΔHvap (kJ/mol)", "dHvap", 2), ("Measured", "dHvap_measured", None), ("δ (MPa^0.5)", "solubility", 2)),
    FLOW: (("Liquid", "liquid", None), ("T (K)", "temperature_K", None), ("Runs", "runs", None),
           ("Molecules", "molecules", None), ("Density (g/cm³)", "density", 4), ("Measured", "density_measured", None),
           ("Viscosity (mPa·s)", "viscosity", 3), ("Measured", "viscosity_measured", None),
           ("D (10⁻⁹ m²/s)", "diffusion", 2), ("Measured", "diffusion_measured", None)),
    FILM: (("Film", "liquid", None), ("Water", "water", None), ("T (K)", "temperature_K", None), ("Runs", "runs", None),
           ("Area set (Å²)", "area", 1), ("Area in the film (Å²)", "film_area", 1), ("σ (mN/m)", "sigma", 2),
           ("Π (mN/m)", "pressure", 2)),
}


def _cell(row: dict, key: str, nd: int | None) -> str:
    v = row.get(key)
    if v is None:
        return ""
    if nd is not None:
        return with_error(float(v), row.get(f"{key}_se"), nd)
    if isinstance(v, str):
        return v
    return f"{v:.1f}" if key == "edge_A" else _g(v)


def table_markdown(rows: Sequence[dict]) -> str:
    out = []
    for kind, cols in _COLUMNS.items():
        rs = [r for r in rows if r["kind"] == kind]
        if not rs:
            continue
        cols = [c for c in cols if c[0] != "Measured" or any(r.get(c[1]) is not None for r in rs)]
        typed = {c[1] for c in cols if c[0] == "Measured" and any(_is_given(r, c[1]) for r in rs)}
        cols = [("Reference", *c[1:]) if c[1] in typed else c for c in cols]      # a column is "Measured" only when all of it was looked up
        if len({r["force_field"] for r in rs}) > 1:
            cols = [cols[0], ("Force field", "force_field", None), *cols[1:]]
        out += ["| " + " | ".join(c[0] for c in cols) + " |", "|" + "---|" * len(cols)]
        out += ["| " + " | ".join((_cell(r, c[1], c[2]) + (" (given)" if c[1] in typed and _is_given(r, c[1]) else "")).replace("|", "\\|")
                                  for c in cols) + " |" for r in rs]
        out.append("")
        if typed:
            out += ["(given): a reference value typed in when the run was set up, not one that QuantaBench looked up. The others in a "
                    "Reference column are measured values from the look-up.", ""]
    return "\n".join(out).rstrip() + ("\n" if out else "")


def differences(rows: Sequence[dict]) -> list[str]:
    """How far the results are from the measured values, one line per property with at least two of them."""
    out = []
    for key, ref, name, unit in (("sigma", "sigma_measured", "σ", "mN/m"), ("density", "density_measured", "The density", "%"),
                                 ("dHvap", "dHvap_measured", "ΔHvap", "kJ/mol"),
                                 ("viscosity", "viscosity_measured", "The viscosity", "%"),
                                 ("diffusion", "diffusion_measured", "The self-diffusion coefficient", "%")):
        used = [r for r in rows if r.get(key) is not None and r.get(ref)]
        pairs = [(float(r[key]), float(r[ref])) for r in used]
        if len(pairs) < 2:
            continue
        d = [100.0 * (a / b - 1.0) if unit == "%" else a - b for a, b in pairs]
        mean = sum(d) / len(d)
        what = "reference" if any(_is_given(r, ref) for r in used) else "measured"
        out.append(f"{name} is {sum(abs(x) for x in d) / len(d):.2f} {unit} from the {what} value on average (mean absolute "
                   f"difference, {len(d)} rows; mean {mean:+.2f} {unit}).")
    return out


def table_csv(rows: Sequence[dict]) -> str:
    keys = _distinct(k for r in rows for k in r)
    buf = io.StringIO()
    w = csv.DictWriter(buf, keys, lineterminator="\n")
    w.writeheader()
    w.writerows({k: ("" if v is None else v) for k, v in r.items()} for r in rows)
    return buf.getvalue()


# ------------------------------------------------------------------------------------------------ the checklist
@dataclass(frozen=True)
class Item:
    status: str                            # ok | say | fix
    topic: str
    text: str


def checklist(runs: Sequence[Facts]) -> list[Item]:
    """What a reviewer asks of these runs, worst first."""
    items: list[Item] = []

    def add(status: str, topic: str, text: str) -> None:
        items.append(Item(status, topic, text))

    def names(fs: Iterable[Facts], limit: int = 4) -> str:
        n = [f.folder.name for f in fs]
        return _list(n[:limit]) if len(n) <= limit else ", ".join(n[:limit]) + f" and {len(n) - limit} more"

    total = len(runs)
    all_ = "the run" if total == 1 else f"all {total} runs"
    unfinished = [f for f in runs if not finished(f.folder)]
    if unfinished:
        add("fix", "Finished", f"not finished: {names(unfinished)}")
    else:
        add("ok", "Finished", f"{all_} reached the last step")
    for kind, cmd in ((SLAB, "md surface-tension"), (BULK, "md bulk-properties"), (FLOW, "md transport-properties"),
                      (FILM, "md water-slab-properties")):
        miss = [f for f in runs if f.kind == kind and not f.result]
        if miss:
            add("fix", "Analysed", f"no {RESULTS[kind]} in {names(miss)}: run quantabench-cli {cmd} on "
                                   f"{'it' if len(miss) == 1 else 'them'}")
    _check_replicas(runs, add)
    _check_length(runs, add, names)
    _check_flow(runs, add, names)
    _check_films(runs, add, names)
    _check_failed(runs, add, names)
    _check_physics(runs, add, names)
    _check_force_field(runs, add, names)
    _check_measured(runs, add, names)
    _check_software(runs, add, names)
    _check_files(runs, add, names)
    order = {"fix": 0, "say": 1, "ok": 2}
    return sorted(items, key=lambda i: order[i.status])


def _check_replicas(runs, add) -> None:
    by = _by_liquid(runs)
    few = {k: v for k, v in by.items() if len(v) < MIN_REPLICAS}
    single = [v[0].folder.name for v in by.values() if len(v) == 1]
    same = [v[0].name for v in by.values() if len(v) > 1 and len({f.cfg.get("seed") for f in v}) < len(v)]
    if same:
        add("fix", "Replicas", f"runs with the same seed are not independent: {_short(same)}")
    if single:
        add("fix", "Replicas", f"a single run of its liquid and box: {_short(single)}. A second seed is the test of the error "
                               "bar; three are what the checklist asks for")
    if few and len(few) > len(single):
        add("say", "Replicas", f"{_n(len(few) - len(single), 'liquid')} (or boxes) with two runs; the checklist asks for at least three "
                               "independent ones, so say why two are enough")
    if not few and not same:
        add("ok", "Replicas", f"at least {_n(min(len(v) for v in by.values()))} runs with different seeds per liquid")


def _short(items: Sequence[str], limit: int = 6) -> str:
    items = _distinct(items)
    return _list(items) if len(items) <= limit else ", ".join(items[:limit]) + f" and {len(items) - limit} more"


def _check_length(runs, add, names) -> None:
    slabs = [f for f in runs if f.kind == SLAB and f.result and f.result.get("sigma")]
    if slabs:
        short = [f for f in slabs if float(f.result["sigma"].get("production_ns") or 0) < MIN_PRODUCTION_NS]
        if short:
            add("fix", "Length", f"less than {MIN_PRODUCTION_NS:g} ns of production: {names(short)}")
        else:
            add("ok", "Length", _span([round(float(f.result['sigma']['production_ns']), 2) for f in slabs], "ns")
                + " of production per film")
        drift = []
        for f in slabs:
            s = f.result["sigma"]
            a, b, se = s.get("first_half_mN_m"), s.get("second_half_mN_m"), s.get("sem_mN_m")
            if None not in (a, b, se) and abs(a - b) > 4.0 * float(se):          # each half has √2 the error, their
                drift.append(f)                                                 # difference 2 se: 4 se is two sigma
        if drift:
            add("fix", "Settled", f"the two halves of the production differ by more than their errors: {names(drift)}")
        else:
            add("ok", "Settled", "the two halves of every production agree within their errors")
    late = [f for f in runs if f.kind == BULK and f.result and float(f.result.get("dropped_ns") or 0)
            > float(f.meta.get("equil_ns") or 0) + 1e-6]
    if late:
        add("say", "Settled", f"more than the planned equilibration was left out, as the density or the energy settled "
                              f"later: {names(late)}")


def _check_flow(runs, add, names) -> None:
    flows = [f for f in runs if f.kind == FLOW and f.result]
    if not flows:
        return
    odd = [f for f in flows if any("own diameter" in n or "heated" in n for n in f.result.get("notes") or [])]
    if odd:
        add("fix", "Flow", f"the report has a note about the molecules' motion or the temperature: {names(odd)}")
    add("say", "Box size", "the viscosity belongs to a wave as long as the box: state its length, or show that a longer box "
                           "gives the same")


def _check_films(runs, add, names) -> None:
    films = [f for f in runs if f.kind == FILM and f.meta.get("per_side")]
    if not films:
        return
    done = [f for f in films if f.result]
    alone = [f for f in done if f.result.get("pressure_mN_m") is None]
    if alone:
        add("fix", "Clean water", f"no clean slab of the same water, so no surface pressure: {names(alone)}. Run one (md water-slab "
                                  "without --smiles) and give both folders to md water-slab-properties")
    moving = [f for f in done if any("still changes" in n or "has not settled" in n for n in f.result.get("notes") or [])]
    if moving:
        add("fix", "Settled", f"the film or its surface tension still changes: {names(moving)}")
    lost = [f for f in done if ((f.result.get("structure") or {}).get("film") or {}).get("share_in_film", 1.0) < 0.98]
    if lost:
        add("say", "Film", f"some molecules went into the water; give the area per molecule in the film, not the one set: {names(lost)}")
    add("say", "Film", "the coverage was set, not found from a concentration in the water: say so")
    add("say", "Water model", "the clean water's surface tension is the model's own: state it beside the measured one")


def _check_failed(runs, add, names) -> None:
    failed: dict[str, list[Facts]] = {}
    for f in runs:
        for c in (f.result or {}).get("checks") or []:
            if isinstance(c, dict) and not c.get("ok", True) and c.get("check") not in ("production length", "sigma drift"):
                failed.setdefault(str(c["check"]), []).append(f)
    for check, fs in failed.items():
        add("fix", "Analysis checks", f"'{check}' is not ok in {names(fs)}: read the line in the report")


def _check_physics(runs, add, names) -> None:
    slabs = [f for f in runs if f.kind == SLAB]
    if slabs:
        sizes: dict[tuple, set] = {}
        for f in slabs:
            sizes.setdefault(f.liquid[:4], set()).add(f.cfg.get("lateral"))
        one = sum(len(v) == 1 for v in sizes.values())
        if one:
            add("say", "Box size", ("one cross section per liquid" if one == len(sizes) else
                                    f"one cross section for {_n(one)} of the {_n(len(sizes))} liquids")
                + ": state it, and either correct for its size or show that a larger one gives the same σ (small boxes read "
                  "high)")
        else:
            add("ok", "Box size", "more than one cross section for every liquid: show σ against 1/area")
        cut = [f for f in slabs if not f.ewald]
        if cut:
            add("say", "Dispersion", f"a cutoff in the film makes σ too low; the tail correction gives part of it back: "
                                     f"{names(cut)}")
        else:
            add("ok", "Dispersion", "summed without a cutoff in every film")
        prec = [f for f in slabs if f.result and f.result.get("sigma")
                and f.result["sigma"].get("sigma_precision") != "double" and not f.result.get("sigma_frame_check")
                and f.engine == "openmm"]
        if prec:
            add("fix", "Precision", f"σ was sampled below double precision and not checked by a rerun: {names(prec)}")
        elif any(f.result for f in slabs):
            add("ok", "Precision", "σ sampled or checked in double precision")
    hot = [f for f in runs if f.kind != FILM and f.has_hydrogen and float(f.cfg.get("timestep") or 1.0) > 1.0]
    if hot:
        add("fix", "Time step", f"more than 1 fs with free C-H bonds: {names(hot)}")


def _check_force_field(runs, add, names) -> None:
    from .ligpargen import changes_here

    guessed, over = [], []
    for f in runs:
        for c in getattr(f.run.parameterization, "checks", None) or []:
            if c.get("id") == "guessed-parameters" and c.get("severity") not in ("ok", "note"):
                guessed.append(f)
            if c.get("overridden"):
                over.append(f)
    if guessed:
        add("say", "Force field", f"parameters taken by analogy: list them ({names(guessed)}; liquid_setup.json has each one's "
                                  "source)")
    changed = [f for f in runs if f.molecule.get("overrides")]
    if changed:
        add("say", "Force field", f"changed parameters: give the old and the new values in a table ({names(changed)})")
    lpg = [f for f in runs if (f.molecule.get("options") or {}).get("ligpargen")]
    for what in _distinct(tuple(changes_here(f.molecule)) for f in lpg):
        those = [f for f in lpg if tuple(changes_here(f.molecule)) == what]
        papers = ["LigParGen's four papers"]
        if any(f.molecule["options"].get("wj_lj") for f in those):                   # the mix cites where its Lennard-Jones is from
            papers.append("Watkins and Jorgensen 2001")
            if any(t.startswith("wj_pfpe") for f in those for t in f.molecule.get("lj_types") or {}):
                papers.append("Black et al. 2017")
        add("say", "Force field", "LigParGen's values " + (f"with changes made in QuantaBench ({', '.join(what)}) " if what else "")
            + f"are a comparison set: say so, cite {_list(papers)}, and compare the density or the heat of vaporization with a "
              f"measured value ({names(those)})")
    if not guessed and not changed and not lpg:
        add("ok", "Force field", "published parameters for every term, each with its source in liquid_setup.json")
    if over:
        add("say", "Pre-flight", f"a pre-flight error was overridden: {names(_distinct(over))}")


def _check_measured(runs, add, names) -> None:
    def has(f: Facts) -> bool:
        r = f.meta.get("references") or {}
        return bool(f.cfg.get("reference_sigma") or f.cfg.get("reference_density")
                    or any(v for k, v in r.items() if k != "note"))

    runs = [f for f in runs if f.kind != FILM]                   # an isotherm is compared as a whole
    without = _distinct(f.name for f in runs if not has(f))
    if without:
        add("say", "Measured values", f"none beside {_short(without)}: look them up (quantabench-cli measured) or say that none "
                                      "is known")
    notes = _distinct(str(f.cfg.get("reference_note") or (f.meta.get("references") or {}).get("note") or "").strip() for f in runs
                      if has(f))
    if any(has(f) for f in runs):
        blank = [f for f in runs if has(f) and not (f.cfg.get("reference_note") or (f.meta.get("references") or {}).get("note"))]
        if blank:
            add("fix", "Measured values", f"a value to compare with that has no source: {names(blank)}")
        else:
            add("say", "Measured values", f"cite the source of {'the value' if len(notes) == 1 else 'each value'}: "
                                          + "; ".join(notes[:3]) + (f"; and {len(notes) - 3} more" if len(notes) > 3 else ""))


def _check_software(runs, add, names) -> None:
    none = [f for f in runs if not any(b.get("version") for b in f.builds())]
    versions = _distinct(f"{'OpenMM' if f.engine == 'openmm' else 'LAMMPS'} {b['version']}" for f in runs for b in f.builds()
                         if b.get("version"))
    if none:
        add("fix", "Software", f"no engine version recorded: {names(none)}")
    if versions:
        qb = _distinct(str(f.run.generator or f.meta.get("generator") or "") for f in runs)
        add("ok" if len(versions) == 1 else "say", "Software",
            ("" if len(versions) == 1 else "more than one version: ") + _list(versions) + ", set up by " + _list([q for q in qb if q]))
    devices = _distinct(b.get("device") for f in runs for b in f.builds() if b.get("device"))
    machines = _distinct(s.machine for f in runs for s in f.run.segments if s.machine)
    if devices or machines:
        add("ok", "Hardware", _list(_distinct([*devices, *machines])))
    moved = [f for f in runs if len({s.machine for s in f.run.segments if s.machine}) > 1]
    if moved:
        add("say", "Restarts", f"continued on another computer: {names(moved)}")


def _check_files(runs, add, names) -> None:
    lost, short, size = [], [], 0
    for f in runs:
        miss = [n for n in INPUTS[f.kind] if not (f.folder / n).is_file()]
        size += sum((f.folder / n).stat().st_size for n in INPUTS[f.kind] if n not in miss)
        if miss:
            lost += [n for n in miss if n not in lost]
            short.append(f)
    if lost:
        add("fix", "Input files", f"{_list(lost)} missing in {names(short)}: without them nobody can repeat the run")
    else:
        want = _distinct(n for f in runs for n in INPUTS[f.kind])
        add("say", "Input files", f"deposit them with the paper and give the link: {_list(want)} of every run, "
                                  f"{max(size / 1e6, 0.1):.1f} MB in all")


# ------------------------------------------------------------------------------------------------ all of it
@dataclass
class WriteUp:
    runs: list[Facts]
    groups: list[tuple[str, list[str]]]    # (heading, paragraphs with their citations written)
    references: list[Ref]
    rows: list[dict]
    items: list[Item]
    style: str
    skipped: list[str] = field(default_factory=list)
    _keys: Callable[[str], str] | None = None

    def bibtex(self) -> str:
        return bibtex(self.references, self._keys)

    def text(self) -> str:
        """The paragraphs alone, to paste into a manuscript."""
        many = len(self.groups) > 1
        return "\n\n".join(("" if not many else f"{h}\n\n") + "\n\n".join(p) for h, p in self.groups) + "\n"

    def reference_list(self, markdown: bool = False) -> str:
        return "\n".join(f"{i}. {r.citation(markdown)}" for i, r in enumerate(self.references, 1)) + "\n"

    def markdown(self) -> str:
        many = len(self.groups) > 1
        L = ["# Simulation details", ""]
        for h, ps in self.groups:
            if many:
                L += [f"## {h}", ""]
            for p in ps:
                L += [p, ""]
        L += ["## Results", "", table_markdown(self.rows).rstrip() or "No results yet.", ""]
        L += [x for line in differences(self.rows) for x in (line, "")]
        if any(r["runs"] > 1 for r in self.rows):
            L += ["Runs of one liquid are pooled with weights from their errors. ± is one standard error.", ""]
        elif self.rows:
            L += ["± is one standard error.", ""]
        if self.style == "latex":
            L += ["## BibTeX", "", "```bibtex", self.bibtex().rstrip(), "```", ""]
        else:
            L += ["## References", "", self.reference_list(markdown=True).rstrip(), ""]
        L += ["## Before you submit", "",
              f"The questions follow the reliability and reproducibility checklist of Communications Biology ({CHECKLIST_URL}).",
              "Fix: do it before the numbers go out. Say: it belongs in the text or the supporting information.", ""]
        L += [f"- [{'x' if i.status == 'ok' else ' '}] {'' if i.status == 'ok' else _cap(i.status) + ': '}**{i.topic}**: {i.text}"
              for i in self.items]
        if self.skipped:
            L += ["", "Left out:", ""] + [f"- {x}" for x in self.skipped]
        L += ["", "Written by QuantaBench from the run folders. Read it against what you did before you use it.", ""]
        text = "\n".join(L)                               # two bare asterisks in one paragraph would be read as emphasis
        return text if self.style == "latex" else text.replace("1.14*CM1A", "1.14\\*CM1A")


def _heading(runs: Sequence[Facts]) -> str:
    f = runs[0]
    s = {SLAB: "Liquid films", BULK: "Bulk liquids", FLOW: "Viscosity and self-diffusion",
         FILM: "Films on water"}[f.kind]
    s += " in " + ("OpenMM" if f.engine == "openmm" else "LAMMPS")
    s += "" if f.ewald else " with a Lennard-Jones cutoff"
    return s + (", multiple time steps" if all(r.mts > 1 for r in runs) else "")


def write_up(folders: Iterable[str | Path], *, cite: str = "number", strict: bool = False) -> WriteUp:
    """The write-up of run folders. A folder that cannot be described is left out and named (``strict``: an error)."""
    runs, skipped = [], []
    for d in folders:
        try:
            runs.append(read(d))
        except WriteUpError as exc:
            if strict:
                raise
            skipped.append(str(exc))
    if not runs:
        raise WriteUpError("; ".join(skipped) or "no run folders")
    groups: dict[tuple, list[Facts]] = {}
    for f in runs:
        groups.setdefault(_group_key(f), []).append(f)
    known = _guide_by_doi()
    citer = _Citer(cite)
    done = [(_heading(g), [citer(p) for p in paragraphs(g, known)]) for g in groups.values()]
    return WriteUp(runs, done, citer.references(), results(runs), checklist(runs), cite, skipped, citer.bibkey)


def find_runs(path: str | Path) -> list[Path]:
    """The liquid folders in ``path``: itself, or those one or two levels below it (a campaign's ``runs``)."""
    path = Path(path)
    if (path / "liquid_setup.json").is_file():
        return [path]
    if not path.is_dir():
        return []
    hits = [p.parent for pat in ("*/liquid_setup.json", "*/*/liquid_setup.json") for p in path.glob(pat)]
    return sorted(h for h in hits if (h / "run.json").is_file())


def finished(folder: str | Path) -> bool:
    """Whether every part of the folder's run has reached its last step."""
    try:
        run = sim.Run.load(folder)
    except sim.RunError:
        return False
    return bool(run.protocol.parts) and all(run.part_done(p.name) for p in run.protocol.parts)
