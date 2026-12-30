"""Fits of a force field to liquids, read back for viewing: the folders of ``md ff-step`` and ``md ff-surrogate`` (``ff fits``,
the Force fields workspace).

Both commands write a JSON file beside their report. ``ff_step.json`` is one step from a few runs: every parameter's old and new
value, how much of the step the measured values decided, and what the straight lines expect of each run. ``ff_surrogate.json`` is
many runs at once: the best set with its uncertainties, the values expected there, and a verdict on whether the surrogate knows the
liquids well enough to be used. ``read_fit`` turns either into a ``Fit`` with the same fields and leaves a field ``None`` that the
file does not have: a step has no uncertainty of the new values, a surrogate has no share decided by the data.

Values keep the units of the files and of ``--overrides``: ε and torsions kcal/mol, σ Å, charges e. A charge parameter is the charge
moved along one kind of bond, so the force field itself is 0. Nothing here computes a fit or changes one.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

STEP, SURROGATE = "ff_step.json", "ff_surrogate.json"
QUANTITIES = {"density": "density", "dHvap": "heat of vaporization"}
UNITS = {"density": "g/cm³", "dHvap": "kJ/mol"}
DIGITS = {"density": 4, "dHvap": 2}
MOVED = "charge moved along this kind of bond; 0 is the force field"


@dataclass(frozen=True)
class FitParameter:
    """One fitted number. ``prior`` is the spread the fit was given for it, ``by_data`` the share of it (0 to 1) that the measured values
    decided."""

    name: str                                  # "epsilon:opls_956", "V3:F-CT-CT-HC", "charge:opls_956/opls_957"
    unit: str
    start: float | None
    value: float | None                        # None: the fit found no best set
    error: float | None
    prior: float | None
    by_data: float | None
    note: str = ""


@dataclass(frozen=True)
class FitResult:
    """One measured quantity of one liquid. ``error`` belongs to ``before`` for a step (the run's own) and to ``after`` for a surrogate."""

    liquid: str                                # a step knows its runs by name only: then the run
    quantity: str                              # "density", "heat of vaporization"
    unit: str
    measured: float | None
    before: float | None
    after: float | None
    error: float | None
    note: str = ""


@dataclass(frozen=True)
class Fit:
    kind: str                                  # "step" | "surrogate"
    title: str
    path: str                                  # of the JSON file
    verdict: str
    usable: bool | None                        # the surrogate's own judgement; None: the file has none
    parameters: list[FitParameter] = field(default_factory=list)
    results: list[FitResult] = field(default_factory=list)
    overrides: list[str] = field(default_factory=list)              # paths of the --overrides files beside it, the best set first

    @property
    def name(self) -> str:
        """The folder's name, which is what tells one fit from another."""
        p = Path(self.path)
        return (p.parent.name or str(p.parent)) if p.name in (STEP, SURROGATE) else p.stem


@dataclass(frozen=True)
class FitTable:
    """Several fits, one column each. ``rows``: (name, unit, start, one value per fit); a start is ``None`` where the fits began from different
    values, and a value where a fit does not have that row."""

    headings: list[str]
    rows: list[tuple[str, str, float | None, list[float | None]]]
    #: per row, what ``rows`` leaves out: every fit's own start and its uncertainty
    starts: list[list[float | None]] = field(default_factory=list)
    errors: list[list[float | None]] = field(default_factory=list)
    names: tuple[str, str] = ("Parameter", "Before")                # of the first column and of the start


# ------------------------------------------------------------------------------------------------ reading
def _load(path: Path) -> dict:
    try:
        d = json.loads(path.read_text(encoding="utf-8-sig"))
    except FileNotFoundError:
        raise ValueError(f"{path} does not exist") from None
    except OSError as exc:
        raise ValueError(f"{path} cannot be read: {exc.strerror or exc}") from exc
    except ValueError as exc:                                         # not JSON, or not text
        raise ValueError(f"{path} is not a JSON file: {exc}") from exc
    if _kind(d) is None:
        raise ValueError(f"{path} is not a result of md ff-step or md ff-surrogate")
    return d


def _kind(d) -> str | None:
    if not isinstance(d, Mapping) or not isinstance(d.get("parameters"), list):
        return None
    return "step" if isinstance(d.get("rows"), list) else "surrogate" if isinstance(d.get("liquids"), list) else None


def _files(folder: Path) -> list[Path]:
    return [p for n in (STEP, SURROGATE) if (p := folder / n).is_file()]


def is_fit(path: str | Path) -> bool:
    """Is ``path`` a folder of ``md ff-step`` or ``md ff-surrogate``, or the JSON file of one?"""
    p = Path(path).expanduser()
    if p.is_dir():
        return bool(_files(p))
    if p.suffix.lower() != ".json" or not p.is_file():
        return False
    try:
        _load(p)
    except ValueError:
        return False
    return True


def _file(path: Path) -> Path:
    """The JSON file of ``path``; of two in one folder the newer."""
    if not path.is_dir():
        return path
    if found := _files(path):
        return max(found, key=lambda p: p.stat().st_mtime_ns)
    below = sorted(p.name for p in path.iterdir() if p.is_dir() and _files(p))
    raise ValueError(f"{path} has no {STEP} or {SURROGATE}. md ff-step and md ff-surrogate write them with -o FOLDER"
                     + (f". These folders in it have one: {', '.join(below)}" if below else ""))


def _num(v) -> float | None:
    """A number, or ``None`` for one that is missing or not finite."""
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) else None


def _unit(name: str) -> str:
    kind = name.split(":")[0]
    return {"sigma": "Å", "charge": "e"}.get(kind, "kcal/mol")


def _overrides(file: Path) -> list[str]:
    """The --overrides files that the same command wrote, the set to try first at the front."""
    if file.name not in (STEP, SURROGATE):
        return []
    found = []
    both = len(_files(file.parent)) == 2
    for p in file.parent.glob("*.overrides.json"):
        m = re.match(r"set(\d+)-", p.name)                            # ff-surrogate's; ff-step names them after the runs
        if file.name == SURROGATE and not m or file.name == STEP and both and m:
            continue
        found.append((int(m[1]) if m else 0, p.name, str(p)))
    return [path for _n, _name, path in sorted(found)]


def _plural(n: int, what: str) -> str:
    return f"{n} {what}{'' if n == 1 else 's'}"


def _step(d: Mapping, file: Path, name: str) -> Fit:
    params = [FitParameter(p["name"], _unit(p["name"]), _num(p.get("old")), _num(p.get("new")), None, _num(p.get("prior")), _num(p.get("decided_by_data")),
                           MOVED if p["name"].startswith("charge:") else "") for p in d["parameters"]]
    results = []
    for r in d["rows"]:
        k, note = r["property"], ""
        if (w := _num(r.get("reweighted"))) is not None:
            note = f"its frames with new weights give {w:.{DIGITS.get(k, 4)}f}"
            if not r.get("trusted"):
                n = _num(r.get("effective"))
                note += ", which " + (f"only {n:.0f} effective samples carry" if n is not None else "too few frames carry")
        results.append(FitResult(r["run"], QUANTITIES.get(k, k), UNITS.get(k, ""), _num(r.get("measured")), _num(r.get("now")), _num(r.get("predicted")),
                                 _num(r.get("error")), note))
    runs = len({r["run"] for r in d["rows"]})
    a, b = _num(d.get("chi2_now")), _num(d.get("chi2_expected"))
    said = [f"One step from {_plural(runs, 'run')}."]
    if a is not None and b is not None:
        said.append(f"Misfit {a:.2f} before and {b:.2f} expected after, for {_plural(len(results), 'measured value')} and {_plural(len(params), 'parameter')}.")
    if d.get("limited"):
        said.append("The step was held back to the largest move allowed, so another round will go further.")
    if len(results) < len(params):
        said.append("There are fewer measured values than parameters, so the starting values decide part of the step.")
    said.append("The values after it follow straight lines. A run with the new parameters is the test.")
    return Fit("step", f"{name} (step from {_plural(runs, 'run')})", str(file), " ".join(said), None, params, results, _overrides(file))


#: a line of the best set's table in ``ff_surrogate.md``: liquid, property, measured, force field, best
_ROW = re.compile(r"\|\s*(?P<liquid>.+?)\s*\|\s*(?P<what>density|heat of vaporization) \([^)]*\)\s*\|[^|]*\|"
                  r"\s*(?P<before>[-+\d.eE]+) ± [-+\d.eE]+\s*\|\s*[-+\d.eE]+ ± ")


def _before(file: Path) -> dict[tuple[str, str], float]:
    """What the surrogate expects of the unchanged force field, by (liquid, quantity). The JSON does not have it; the report beside it does."""
    report = file.with_suffix(".md")
    if file.name != SURROGATE or not report.is_file():
        return {}
    try:
        lines = report.read_text(encoding="utf-8").splitlines()
    except (OSError, ValueError):
        return {}
    return {(m["liquid"], m["what"]): float(m["before"]) for line in lines if (m := _ROW.match(line))}


def _surrogate(d: Mapping, file: Path, name: str) -> Fit:
    best = d.get("best") or {}
    values, errors, edge = best.get("values", {}), best.get("errors", {}), best.get("at_the_limit", [])
    params = []
    for p in d["parameters"]:
        n = p["name"]
        notes = [MOVED] * n.startswith("charge:") + ["stopped at the largest move allowed"] * (n in edge)
        params.append(FitParameter(n, p.get("unit") or _unit(n), _num(p.get("force_field")), _num(values.get(n)), _num(errors.get(n)), _num(p.get("prior_width")),
                                   None, "; ".join(notes)))
    before, results = _before(file), []
    for q in d["liquids"]:
        measured, expected = q.get("measured") or {}, (best.get("expected") or {}).get(q["name"], {})
        for k in dict.fromkeys([*expected, *measured]):
            e, what = expected.get(k) or {}, QUANTITIES.get(k, k)
            results.append(FitResult(q["name"], what, UNITS.get(k, ""), _num(measured.get(k)), before.get((q["name"], what)), _num(e.get("value")),
                                     _num(e.get("error")), "" if k in measured else "not measured, so not fitted"))
    good = d.get("usable")
    runs = sum(len(q.get("runs", [])) for q in d["liquids"])
    said = ["Not to be used yet."] if good is False else []
    said.append(str(d.get("verdict", "")).strip())
    a, b = _num(best.get("misfit_force_field")), _num(best.get("misfit_best"))
    if a is not None and b is not None:
        said.append(f"Misfit {a:.1f} with the force field and {b:.1f} expected with the best set.")
    if not best and not d.get("notes"):                               # its notes say so as well
        said.append("No liquid has a measured value to fit to, so there is no best set.")
    if edge:
        said.append(f"{', '.join(edge)} ended at the largest move allowed: the measured values pull further than a refit should go.")
    if fixed := d.get("fixed"):
        said.append("The same in every run, and kept: " + ", ".join(f"{n} = {v:.5g}" for n, v in fixed.items()) + ".")
    said += [str(n) for n in d.get("notes") or []]
    return Fit("surrogate", f"{name} ({_plural(runs, 'run')} of {_plural(len(d['liquids']), 'liquid')})", str(file), " ".join(s for s in said if s),
               good if isinstance(good, bool) else None, params, results, _overrides(file))


def read_fit(path: str | Path) -> Fit:
    """The fit in a folder of ``md ff-step`` or ``md ff-surrogate``, or in its JSON file. A ``ValueError`` says what is wrong with it."""
    file = _file(Path(path).expanduser())
    d = _load(file)
    file = file.absolute()
    name = (file.parent.name or str(file.parent)) if file.name in (STEP, SURROGATE) else file.stem
    try:
        return (_step if _kind(d) == "step" else _surrogate)(d, file, name)
    except KeyError as exc:
        raise ValueError(f"{file} is not whole: an entry has no {exc}") from exc
    except (TypeError, AttributeError, ValueError) as exc:
        raise ValueError(f"{file} is not laid out as md ff-step and md ff-surrogate write it: {exc}") from exc


# ------------------------------------------------------------------------------------------------ several
def _headings(fits: Sequence[Fit]) -> list[str]:
    """The fits' names; fits of the same name get their parent folder in front, and a number if that is the same too."""
    names = [f.name for f in fits]
    n = Counter(names)
    names = [f"{Path(f.path).parent.parent.name}: {x}" if n[x] > 1 and Path(f.path).name in (STEP, SURROGATE) else x for f, x in zip(fits, names)]
    n, seen, out = Counter(names), Counter(), []
    for x in names:
        seen[x] += 1
        out.append(f"{x} ({seen[x]})" if n[x] > 1 else x)
    return out


def _same(values: Sequence[float | None]) -> float | None:
    have = [v for v in values if v is not None]
    return have[0] if have and all(math.isclose(v, have[0], rel_tol=1e-6, abs_tol=1e-12) for v in have) else None


def _side_by_side(fits: Sequence[Fit], rows_of, names: tuple[str, str]) -> FitTable:
    """``rows_of(fit)``: {(name, unit): (start, value, error)}."""
    each = [rows_of(f) for f in fits]
    t = FitTable(_headings(fits), [], names=names)
    for key in dict.fromkeys(k for d in each for k in d):
        start, value, error = ([d[key][i] if key in d else None for d in each] for i in range(3))
        t.rows.append((*key, _same(start), value))
        t.starts.append(start)
        t.errors.append(error)
    return t


def side_by_side(fits: Sequence[Fit]) -> FitTable:
    """The fitted values, one column per fit; a parameter that only some fits have is there too."""
    return _side_by_side(fits, lambda f: {(p.name, p.unit): (p.start, p.value, p.error) for p in f.parameters}, ("Parameter", "Before"))


def results_side_by_side(fits: Sequence[Fit]) -> FitTable:
    """What each fit expects of the measured quantities, one column per fit, with the measured value in place of the start."""
    return _side_by_side(fits, lambda f: {(f"{r.liquid}, {r.quantity}", r.unit): (r.measured, r.after, r.error if f.kind == "surrogate" else None)
                                          for r in f.results}, ("Quantity", "Measured"))


# ------------------------------------------------------------------------------------------------ for people
def number_text(v: float | None, unit: str, digits: int = 5) -> str:
    """The decimals that a density, a heat of vaporization or a charge has everywhere, else ``digits`` digits."""
    places = {"e": 4, **{u: DIGITS[k] for k, u in UNITS.items()}}.get(unit)
    return "" if v is None else f"{v:.{places}f}" if places is not None else f"{v:.{digits}g}"


def error_text(v: float | None, unit: str) -> str:
    """An uncertainty or a spread."""
    return number_text(v, unit, 2)


def _grid(head: Sequence[str], rows: Sequence[Sequence[str]], left: int = 2) -> list[str]:
    """Columns as text, the first ``left`` to the left and the rest to the right; a column with nothing in it is left out."""
    keep = [i for i in range(len(head)) if i == 0 or any(r[i] for r in rows)]
    width = {i: max(len(head[i]), *(len(r[i]) for r in rows)) if rows else len(head[i]) for i in keep}
    lines = ["  ".join(r[i].ljust(width[i]) if i < left else r[i].rjust(width[i]) for i in keep).rstrip() for r in [head, *rows]]
    return [lines[0], "-" * max(map(len, lines)), *lines[1:]]


def _change(p: FitParameter) -> str:
    if p.start is None or p.value is None:
        return ""
    if p.name.split(":")[0] in ("epsilon", "sigma") and p.start:
        return f"{100 * (p.value / p.start - 1):+.1f} %"
    return f"{p.value - p.start:+.4f}"


def fit_text(fit: Fit) -> str:
    """One fit in full, as text."""
    out = [fit.title, fit.path, "", fit.verdict, ""]
    rows = [[p.name, p.unit, number_text(p.start, p.unit), number_text(p.value, p.unit), error_text(p.error, p.unit), _change(p), error_text(p.prior, p.unit),
             "" if p.by_data is None else f"{100 * p.by_data:.0f} %"]
            for p in fit.parameters]
    out += _grid(["Parameter", "Unit", "Before", "Fitted", "±", "Change", "Allowed", "From the data"], rows)
    legend = []
    if any(p.error is not None for p in fit.parameters):
        legend.append("± is what the measured values, the runs' errors and the starting values leave open.")
    if any(p.prior is not None for p in fit.parameters):
        legend.append("Allowed is the spread the fit was given for a parameter.")
    if any(p.by_data is not None for p in fit.parameters):
        legend.append("From the data is how much of a value the measurements decided; the rest is the starting value.")
    if legend:
        out += ["", " ".join(legend)]
    if notes := [f"{p.name}: {p.note}." for p in fit.parameters if p.note]:
        out += notes
    if fit.results:
        step = fit.kind == "step"

        def pm(v: float | None, r: FitResult, mine: bool) -> str:
            return "" if v is None else number_text(v, r.unit) + (f" ± {error_text(r.error, r.unit)}" if mine and r.error is not None else "")

        out += ["", *_grid(["Run" if step else "Liquid", "Quantity", "Unit", "Measured", "Before", "Expected after"],
                           [[r.liquid, r.quantity, r.unit, number_text(r.measured, r.unit), pm(r.before, r, step), pm(r.after, r, not step)] for r in fit.results], 3)]
        if notes := [f"{r.liquid}, {r.quantity}: {r.note}." for r in fit.results if r.note]:
            out += ["", *notes]
    if fit.overrides:
        out += ["", "Files for --overrides" + (", set 1 is the best set" if fit.kind == "surrogate" else "") + ":", *(f"  {p}" for p in fit.overrides)]
    return "\n".join(out) + "\n"


def table_text(table: FitTable) -> str:
    """Several fits side by side, as text."""
    what, start = table.names
    rows, uneven = [], []
    for k, (name, unit, begin, values) in enumerate(table.rows):
        errors = table.errors[k] if table.errors else [None] * len(values)
        rows.append([name, unit, number_text(begin, unit), *(number_text(v, unit) + (f" ± {error_text(e, unit)}" if v is not None and e is not None else "")
                                                       for v, e in zip(values, errors))])
        if begin is None and table.starts and any(s is not None for s in table.starts[k]):
            rows[-1][2] = "differs"
            uneven.append(f"{name}: " + ", ".join(f"{number_text(s, unit)} in {h}" for s, h in zip(table.starts[k], table.headings) if s is not None))
    out = _grid([what, "Unit", start, *table.headings], rows)
    if uneven:
        out += ["", "The fits began from different values:" if start == "Before" else "The fits were given different values:", *(f"  {u}" for u in uneven)]
    return "\n".join(out) + "\n"


def table_csv(table: FitTable) -> str:
    """The same as CSV. A fit with uncertainties gets a column for them; where the fits began from different values, every fit gets one for its own."""
    what, start = table.names
    n = len(table.headings)
    errors, starts = (x or [[None] * n for _ in table.rows] for x in (table.errors, table.starts))
    has = [any(e[i] is not None for e in errors) for i in range(n)]
    uneven = any(r[2] is None and any(v is not None for v in s) for r, s in zip(table.rows, starts))
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    head = [what, "Unit", start]
    for h, e in zip(table.headings, has):
        head += [f"{h}: {start.lower()}"] * uneven + [h] + [f"{h}: ±"] * e
    w.writerow(head)
    for (name, unit, begin, values), s, e in zip(table.rows, starts, errors):
        row: list = [name, unit, begin]
        for i, v in enumerate(values):
            row += [s[i]] * uneven + [v] + [e[i]] * has[i]
        w.writerow(["" if v is None else repr(v) if isinstance(v, float) else v for v in row])
    return buf.getvalue()
