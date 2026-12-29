"""The tools ``quantabench-cli mcp`` offers (MCP-1): guides, measured values, estimates, builds and MD runs.

Most of them run a ``quantabench-cli`` command in a process of its own and hand back what it prints, so a tool gives what the
command line gives, and a crash or a cancelled call ends that process only. Three rules keep them safe:

* **Folders:** a tool reads and writes only inside the output folder and the folders given with ``--folder`` (``Desk.inside``).
* **No options from outside:** text from a caller is never read as an option: it follows ``--name=`` or a ``--``.
* **What starts work is marked** (``writes``), so a client can ask before each; ``--read-only`` leaves those tools out. Nothing
  deletes or overwrites a run.
"""

from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import sys
import threading
from collections.abc import Mapping, Sequence
from datetime import datetime
from pathlib import Path

from .mcp_server import Call, Tool, ToolCancelled, ToolError, ToolResult

LONGEST = 60_000                            # characters of one answer
INSTRUCTIONS = (
    "QuantaBench is a desktop workbench for molecular modeling: conformers and geometries with xTB, AIMNet2 or MMFF, "
    "descriptors, partition coefficients, and molecular dynamics of liquids and films. Molecules are SMILES. Runs are folders in "
    "the output folder; give their names back as list_runs shows them. find_property says which way leads to a number. Before a method or a number is recommended, read "
    "methods_guide: it says what each method is bad at. build_molecules and start_md_run return at once and work on; ask "
    "run_status later. Report every simulated number with its error and what the report's notes say about it.")

STR = {"type": "string"}
SMILES = {"type": "string", "description": "SMILES of the molecule", "maxLength": 2000}


def _text(what: str, **more) -> dict:
    return {"type": "string", "description": what, **more}


def _num(what: str, lo: float | None = None, hi: float | None = None, kind: str = "number") -> dict:
    d = {"type": kind, "description": what}
    if lo is not None:
        d["minimum"] = lo
    if hi is not None:
        d["maximum"] = hi
    return d


class Desk:
    """What the tools share: the folders they may touch and the command line."""

    def __init__(self, output: str | Path, folders: Sequence[str | Path] = ()):
        self.output = Path(output).expanduser().resolve()
        self.roots = [self.output, *(Path(f).expanduser().resolve() for f in folders)]

    # ------------------------------------------------------------------ folders
    def inside(self, folder: str) -> Path:
        """The run folder a caller means: a path, or a name in one of the roots; only what lies inside the roots."""
        p = Path(folder).expanduser()
        tries = [p] if p.is_absolute() else [r / p for r in self.roots]
        for t in tries:
            q = t.resolve()
            if any(q == r or r in q.parents for r in self.roots) and q.is_dir():
                return q
        raise ToolError(f"There is no folder {folder!r} in {', '.join(map(str, self.roots))}. list_runs shows the runs.")

    def new(self, name: str) -> Path:
        """A new folder in the output folder, named after ``name`` and the time."""
        slug = re.sub(r"[^A-Za-z0-9._-]+", "-", name).strip("-.")[:60] or "run"
        base = self.output / f"{slug}-{datetime.now():%Y%m%d-%H%M}"
        out, k = base, 1
        while out.exists():
            k += 1
            out = base.with_name(f"{base.name}-{k}")
        return out

    def shown(self, folder: Path) -> str:
        for r in self.roots:
            if r in folder.parents:
                return folder.relative_to(r).as_posix()
        return str(folder)

    # ------------------------------------------------------------------ the command line
    def cli(self, argv: Sequence[str], call: Call, timeout: float = 120.0, ok: Sequence[int] = (0,)) -> str:
        """What ``quantabench-cli argv`` prints; its error text as a ToolError when it fails."""
        from . import proctree

        env = {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONUTF8": "1", "NO_COLOR": "1"}
        kwargs: dict = {"creationflags": 0x08000000} if sys.platform == "win32" else {"start_new_session": True}
        proc = proctree.start([sys.executable, "-m", "quantabench.cli", *argv], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, env=env, cwd=str(self.output if self.output.is_dir() else Path.home()), **kwargs)
        stop = lambda: proctree.kill_tree(proc)  # noqa: E731
        call.stop.append(stop)
        late = threading.Event()
        timer = threading.Timer(timeout, lambda: (late.set(), stop()))
        timer.daemon = True
        timer.start()
        try:
            if call.cancelled.is_set():
                stop()
            out, err = proc.communicate()
        finally:
            timer.cancel()
            call.stop.remove(stop)
            proctree.release(proc)
        if call.cancelled.is_set():
            raise ToolCancelled
        out, err = out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
        if late.is_set():
            raise ToolError(f"Stopped after {timeout:g} s without an answer.")
        if proc.returncode not in ok:
            raise ToolError(_tail(err.strip() or out.strip() or f"exit code {proc.returncode}"))
        return out.strip()

    def json(self, argv: Sequence[str], call: Call, timeout: float = 120.0, ok: Sequence[int] = (0,)) -> ToolResult:
        out = self.cli(argv, call, timeout, ok)
        try:
            data = json.loads(out)
        except ValueError:
            return ToolResult(_cut(out))
        text = json.dumps(data, ensure_ascii=False, indent=1)
        return ToolResult(text, data if isinstance(data, dict) and len(text) <= LONGEST else None) if len(text) <= LONGEST else \
            ToolResult(_cut(text))


def _cut(text: str) -> str:
    return text if len(text) <= LONGEST else text[:LONGEST] + f"\n[cut: {len(text) - LONGEST:,} characters more]"


def _tail(text: str, lines: int = 12) -> str:
    return "\n".join(text.splitlines()[-lines:])[-3000:]


# ------------------------------------------------------------------------------------------------- the tools
def tools(desk: Desk, read_only: bool = False) -> list[Tool]:
    def find(a: Mapping, call: Call):
        smiles = [f"--smiles={a['smiles']}"] if a.get("smiles") else []
        return _cut(desk.cli(["find", *smiles, *(["--", a["property"]] if a.get("property") else [])], call))

    def methods(a: Mapping, call: Call):
        if a.get("search"):
            return _cut(desk.cli(["methods", "--search=" + a["search"]], call))
        return _cut(desk.cli(["methods", "--", a["name"]] if a.get("name") else ["methods"], call))

    def guide(a: Mapping, call: Call):
        if a.get("search"):
            return _cut(desk.cli(["guide", "--search=" + a["search"]], call))
        return _cut(desk.cli(["guide", "--", a["chapter"]] if a.get("chapter") else ["guide"], call))

    def doctor(a: Mapping, call: Call):
        return _cut(desk.cli(["doctor"], call, 180, ok=(0, 1)))

    def measured(a: Mapping, call: Call):
        argv = ["measured", "--json", "-q", f"--at={a.get('temperature_K', 298.15)}"]
        argv += [f"--property={p}" for p in a.get("properties", ())]
        return desk.json([*argv, "--", a["compound"]], call, 300)

    def pubchem(a: Mapping, call: Call):
        return _cut(desk.cli(["pubchem", "lookup", *(["--experimental"] if a.get("experimental") else []), "--", a["identifier"]],
                             call, 120))

    def picture(a: Mapping, call: Call):
        return _picture(a["smiles"])

    def review(a: Mapping, call: Call):
        return desk.json(["review", "--json", *_build_options(a), "--", *_smiles_args(a["molecules"])], call, 180, ok=(0, 1))

    def partition(a: Mapping, call: Call):
        argv = ["partition", "--json", "-q", *(f"--solvent={s}" for s in a.get("solvents", ()))]
        if a.get("relatives"):
            argv += [f"--of={a.get('coefficient', 'log_kaw')}", *(f"--like={r['smiles']}" + (f"={r['value']}" if "value" in r else "") for r in a["relatives"])]
        if a.get("measured"):
            argv.append("--measured")
        return desk.json([*argv, "--", a["smiles"]], call, 1800)

    def bond_strengths(a: Mapping, call: Call):
        argv = ["bond-strengths", "--json", "-q", *([f"--level={a['level']}"] if a.get("level") else []),
                *(f"--bond={b}" for b in a.get("bonds", ()))]
        return desk.json([*argv, "--", a["smiles"]], call, 7200)

    def sheet(a: Mapping, call: Call):
        argv = ["sheet", "--json", "-q", f"--ph={float(a.get('ph', 7.4))}", f"--at={float(a.get('temperature_K', 298.15))}", f"--runs={desk.output}"]
        if a.get("include"):
            argv.append("--with=" + ",".join(a["include"]))
        return desk.json([*argv, "--", a["compound"]], call, 3600)

    def pka(a: Mapping, call: Call):
        argv = ["pka", "--json", "-q", f"--ph={float(a.get('ph', 7.4))}",
                *(f"--like={r['smiles']}" + (f"={r['value']}" if "value" in r else "") for r in a.get("relatives", ()))]
        if a.get("measured"):
            argv.append("--measured")
        return desk.json([*argv, "--", a["smiles"]], call, 1800)

    def binding(a: Mapping, call: Call):
        argv = ["binding", "--json", "-q", f"--solvent={a.get('solvent', 'water')}", *(f"--to={t}" for t in a["to"]),
                *([f"--level={a['level']}"] if a.get("level") else []), *([f"--poses={int(a['poses'])}"] if a.get("poses") else [])]
        return desk.json([*argv, "--", a["smiles"]], call, 14400)

    def isotherm(a: Mapping, call: Call):
        return _isotherm(a)

    def monolayer(a: Mapping, call: Call):
        return desk.json(["monolayer", "--json", f"--orientation={a.get('orientation', 'upright')}", "--", a["smiles"]], call, 300)

    def list_runs(a: Mapping, call: Call):
        return _list_runs(desk, int(a.get("limit", 40)))

    def status(a: Mapping, call: Call):
        d = desk.inside(a["run"])
        if (d / "jobs.sqlite").is_file():
            return desk.cli(["status", "--", str(d)], call)
        if _is_md(d):
            return desk.json(["md", "status", "--json", "--", str(d)], call, ok=(0, 1, 2, 3))
        raise ToolError(f"{desk.shown(d)} is not a run folder.")

    def report(a: Mapping, call: Call):
        return _report(desk, desk.inside(a["run"]))

    def table(a: Mapping, call: Call):
        return _table(desk.inside(a["run"]), a.get("table", "descriptors"), a.get("columns"), a.get("molecules"),
                      int(a.get("limit", 50)))

    def templates(a: Mapping, call: Call):
        return _cut(desk.cli(["md", "templates", *(["--", a["name"]] if a.get("name") else [])], call))

    def check_md(a: Mapping, call: Call):
        if a.get("template") == "water-slab":
            raise ToolError("The film on water is checked when it is written: use set_up_md.")
        return _cut(desk.cli([*_md_setup(a), "--check"], call, 300, ok=(0, 1)))

    def analyze(a: Mapping, call: Call):
        d = desk.inside(a["run"])
        kind = _md_kind(d)
        if a.get("structure"):
            if kind != "liquid-slab":
                raise ToolError("The structure is read from a slab of a pure liquid.")
            return _cut(desk.cli(["md", "structure", "-q", "--", str(d), *(str(desk.inside(x)) for x in a.get("with_runs", ()))], call, 1800))
        cmd = {"liquid-slab": "surface-tension", "bulk-liquid": "bulk-properties", "liquid-transport": "transport-properties",
               "water-slab": "water-slab-properties", "solvation": "solvation-energy",
               "water-surface": "surface-energy"}.get(kind)
        if not cmd:
            raise ToolError(f"{desk.shown(d)} is not a liquid run this can analyse ({kind or 'no MD folder'}).")
        more = [str(desk.inside(x)) for x in a.get("with_runs", ())]
        return _cut(desk.cli(["md", cmd, "--", str(d), *more], call, 1800, ok=(0, 1)))

    def build(a: Mapping, call: Call):
        return _start_build(desk, a, call)

    def set_up(a: Mapping, call: Call):
        out = desk.new("md-" + (a.get("name") or "run"))
        argv = [*_md_setup(a), f"--out={out}"]
        text = desk.cli(argv, call, 600)
        return ToolResult(_cut(text), {"run": desk.shown(out), "folder": str(out)})

    def start(a: Mapping, call: Call):
        d = desk.inside(a["run"])
        if not _is_md(d):
            raise ToolError(f"{desk.shown(d)} is not an MD run folder (build_molecules starts its own work).")
        from .md import sim

        state = (sim.read_json(d / sim.RUN_FILE) or {}).get("state", "written")
        verb = "run" if state in ("written", "") else "resume"
        return desk.cli(["md", verb, "--detach", "--", str(d)], call, 120)

    def pause(a: Mapping, call: Call):
        return desk.cli(["md", "pause", "--", str(desk.inside(a["run"]))], call, 120)

    molecules = {"type": "array", "minItems": 1, "maxItems": 500, "description": "the molecules",
                 "items": {"type": "object", "properties": {"id": _text("a short name without spaces", maxLength=80), "smiles": SMILES},
                           "required": ["id", "smiles"], "additionalProperties": False}}
    levels = {"method": _text("energy and geometry method", enum=["auto", "gfn2-xtb", "gfn1-xtb", "aimnet2", "mmff", "gfnff"]),
              "phase": _text("gas phase or water", enum=["gas", "water"]),
              "conformers": _text("conformer search: rdkit is quick, crest is thorough and slow", enum=["rdkit", "crest", "auto"]),
              "max_conformers": _num("conformers kept per molecule", 1, 500, "integer"),
              "ph": _num("protonation state at this pH (default 7)", 0, 14)}
    run = _text("the run: its name from list_runs, or its folder")
    from .md import templates as T

    ready = [t.key for t in T.TEMPLATES if t.status == "ready" and t.kind != "surface"]
    setup = {"template": _text("what to simulate (md_templates explains each)", enum=ready),
             "smiles": {**SMILES, "description": "SMILES of the molecule; leave it out for clean water (template water-slab)"},
             "name": _text("a short name for files and reports", maxLength=60),
             "temperature_K": _num("temperature (default 298.15)", 50, 1000),
             "production_ns": _num("ns of production (default: the template's)", 0.01, 500),
             "molecules": _num("number of molecules (not for a film on water)", 10, 100000, "integer"),
             "lateral_A": _num("width of the box (default 40)", 20, 200),
             "seed": _num("random seed: another one for each replica", 1, 2_000_000_000, "integer"),
             "area_A2": _num("film on water: surface per molecule (a fluorocarbon chain standing upright covers about 28)", 10, 5000),
             "water": _text("film on water: the water model", enum=["tip4p2005", "opc", "spce", "tip3p"]),
             "cation": _text("film on water: counter-ion of an anion", enum=["Li", "Na", "K"])}

    out = [
        Tool("find_property", "Find a property", "How QuantaBench gets a property: measured, estimated, from quantum chemistry or "
             "from molecular dynamics, how good each way is, how long it takes and the command; or that it does not do it. Ask "
             "this first. Without arguments: the list of properties.", find,
             {"property": _text("the property in any words, such as heat of vaporization or log P"),
              "smiles": {**SMILES, "description": "the molecule, to fill in the commands"}}),
        Tool("methods_guide", "Methods guide", "What a method, basis set, solvent model or MD force field is, what it is good and "
             "bad at, and what it costs. Without arguments: the list of entries.", methods,
             {"name": _text("an entry, such as gfn2, wb97x-d, crest, oplsaa-pf, md-water-film"),
              "search": _text("list the entries that contain every word")}),
        Tool("user_guide", "User guide", "How to do something in QuantaBench. Without arguments: the list of chapters.", guide,
             {"chapter": _text("a chapter's number, name or title"), "search": _text("list the sections that contain every word")}),
        Tool("doctor", "What this computer has", "The engines, the GPU and the settings of this computer.", doctor),
        Tool("measured_properties", "Measured properties", "Measured properties of a pure compound from journal articles (NIST "
             "ThermoML), handbooks and PubChem's records, with the spread between the sources: density, surface tension, heat of vaporization, "
             "vapour pressure, viscosity, log Kow, solubility in water, pKa and more. Slow for a common solvent.", measured,
             {"compound": _text("SMILES, InChIKey, CAS number or name"), "temperature_K": _num("temperature (default 298.15)", 50, 1000),
              "properties": {"type": "array", "maxItems": 12, "items": STR,
                             "description": "for example density, surface_tension, heat_of_vaporization, vapor_pressure, viscosity, "
                                            "boiling_point, log_kaw, log_kow, water_solubility, pka; or all"}}, ("compound",), network=True),
        Tool("pubchem_lookup", "PubChem", "What PubChem has for a compound: identifiers, computed properties and, on request, its "
             "experimental records.", pubchem,
             {"identifier": _text("CAS number, name, InChIKey, SMILES or CID:number"),
              "experimental": {"type": "boolean", "description": "also the experimental records"}}, ("identifier",), network=True),
        Tool("draw_molecule", "Draw a molecule", "A picture of the molecule, to see that a SMILES means what you think.", picture,
             {"smiles": SMILES}, ("smiles",)),
        Tool("review_molecules", "Review before a build", "What is in a list of molecules, which methods fit it and what to change, "
             "before anything runs.", review, {"molecules": molecules, **levels}, ("molecules",)),
        Tool("partition_coefficients", "Partition coefficients", "log Kaw (Henry's constant), log Kow and log Koa of a neutral molecule "
             "from quantum chemistry (GFN2-xTB and CPCM-X). About a minute. For neutral PFAS log Kaw is within about 0.4 on average, "
             "and closer still from a relative whose value has been measured.", partition,
             {"smiles": SMILES, "solvents": {"type": "array", "items": STR, "maxItems": 8, "description": "other solvents, such as hexadecane"},
              "relatives": {"type": "array", "maxItems": 5, "description": "close relatives with a measured value of the coefficient; "
                            "without a value, its measured log Kaw or log Kow is looked up",
                            "items": {"type": "object", "properties": {"smiles": SMILES, "value": _num("its measured value")},
                                      "required": ["smiles"], "additionalProperties": False}},
              "measured": {"type": "boolean", "description": "also the molecule's measured log Kaw and log Kow (Sander's compilation, PubChem), needs the "
                                                             "internet"},
              "coefficient": _text("which one the relatives' values are", enum=["log_kaw", "log_kow", "log_koa"])}, ("smiles",)),
        Tool("bond_strengths", "Bond strengths", "The enthalpy at 298 K of breaking each single bond of a molecule, weakest first. "
             "level gxtb takes about a minute and is several kcal/mol too high for bonds to a CF3 group; the default, a density "
             "functional through Psi4, takes minutes to hours and is within about 1.5 kcal/mol.", bond_strengths,
             {"smiles": SMILES, "level": _text("gxtb, or functional/basis such as m06-2x/def2-tzvp"),
              "bonds": {"type": "array", "items": STR, "maxItems": 20,
                        "description": "only these bonds (C2-C3, numbered as in the SMILES) or kinds (C-F)"}}, ("smiles",)),
        Tool("molecule_sheet", "Molecule sheet", "Everything about one molecule at once: the computed pKa, charge at a pH and partition coefficients beside "
             "the measured ones, the measured density, surface tension, boiling point and more beside those of finished MD runs, and on request its bond strengths. A minute or two; for one "
             "property its own tool is quicker.", sheet,
             {"compound": _text("a SMILES, a name, a CAS RN or an InChIKey"), "ph": _num("for the charge and log D, default 7.4"),
              "temperature_K": _num("of the measured values, default 298.15"),
              "include": {"type": "array", "items": {"type": "string", "enum": ["pka", "partition", "surface", "bonds", "runs", "measured"]},
                          "description": "what goes on it, default all but bonds, which take minutes"}}, ("compound",), network=True),
        Tool("pka", "pKa", "The pKa of every acidic hydrogen and every basic nitrogen (for a base that of its cation) of a molecule in water at "
             "25 °C, from GFN2-xTB energies on lines fitted to measured values, with the mean error of each kind of group and the range the line "
             "is good for. Seconds.", pka,
             {"smiles": SMILES, "ph": _num("for the share of each group that is charged, default 7.4"),
              "relatives": {"type": "array", "maxItems": 5, "description": "relatives with the same kind of group and a measured pKa; without a "
                            "value, the measured one is looked up",
                            "items": {"type": "object", "properties": {"smiles": SMILES, "value": _num("its measured pKa")},
                                      "required": ["smiles"], "additionalProperties": False}},
              "measured": {"type": "boolean", "description": "also the molecule's own measured pKa (IUPAC's tables, PubChem), needs the internet"}},
             ("smiles",)),
        Tool("binding_energy", "Binding energy", "How strongly a molecule holds on to functional groups of a sorbent or to other molecules, as "
             "1:1 pairs at 298 K and 1 mol/L: free energy, its parts, the closest contacts and the best pose. Minutes a pair. A first guess at "
             "the order: differences below 2 kcal/mol are none, the absolute numbers are several kcal/mol uncertain, and cyclodextrins are "
             "not validated (docs/BINDING.md). A result with a `warning` has a pose search that failed: pass the warning on with the number.", binding,
             {"smiles": _text("the molecule in the form it has at the pH: PFOA as its anion"),
              "to": {"type": "array", "items": STR, "minItems": 1, "maxItems": 20,
                     "description": "built-in groups (" + ", ".join(_binding_groups()) + ") or SMILES"},
              "solvent": _text("water (default), gas, octanol, hexane, ..."),
              "level": _text("gxtb (default where installed), gfn2, or functional/basis such as m06-2x/def2-tzvp"),
              "poses": _num("start poses, default 60")}, ("smiles", "to")),
        Tool("surface_tension_isotherm", "Surface tension isotherm", "From surface tensions a person measured at several concentrations of a "
             "surfactant in water: the maximum surface excess, the area per molecule, the critical micelle concentration, with errors "
             "(Langmuir's, Volmer's or Frumkin's equation). Seconds.", isotherm,
             {"points": {"type": "array", "minItems": 4, "maxItems": 200, "description": "one per concentration; concentration 0 is the water alone",
                         "items": {"type": "object", "properties": {"concentration": _num("in the unit given"), "surface_tension": _num("mN/m")},
                                   "required": ["concentration", "surface_tension"], "additionalProperties": False}},
              "unit": _text("of the concentrations", enum=["mol/L", "mmol/L", "umol/L", "nmol/L", "g/L", "mg/L", "ug/L", "ng/L"]),
              "molar_mass": _num("g/mol, for concentrations by mass"),
              "ionic": {"type": "boolean", "description": "true for a 1:1 ionic surfactant without added salt (Gibbs' n = 2)"},
              "temperature_K": _num("default 298.15")}, ("points", "unit", "ionic")),
        Tool("monolayer", "Area per molecule", "The projected area of a molecule and the densest monolayer it could make, from its "
             "conformers.", monolayer,
             {"smiles": SMILES, "orientation": _text("how it lies", enum=["upright", "flat", "random", "all"])}, ("smiles",)),
        Tool("list_runs", "Runs", "The builds and MD runs in the output folder, newest first, with their state.", list_runs,
             {"limit": _num("how many (default 40)", 1, 200, "integer")}),
        Tool("run_status", "State of a run", "How far a build or an MD run is, its speed and its time left.", status, {"run": run}, ("run",)),
        Tool("read_report", "Reports of a run", "The reports a run folder holds (surface tension, bulk properties, viscosity, film on "
             "water, ...), or the summary of a build.", report, {"run": run}, ("run",)),
        Tool("read_table", "Table of a build", "Rows and columns of a build's tables: descriptors (one row per molecule) or summary "
             "(energies, states, notes). Ask first without columns to see their names.", table,
             {"run": run, "table": _text("which table", enum=["descriptors", "summary"]),
              "columns": {"type": "array", "items": STR, "maxItems": 60, "description": "the columns to give"},
              "molecules": {"type": "array", "items": STR, "maxItems": 500, "description": "only these ids"},
              "limit": _num("rows (default 50)", 1, 500, "integer")}, ("run",)),
        Tool("md_templates", "MD templates", "What each MD setup measures, what its choices cost and when to take it.", templates,
             {"name": _text("one template, for its full text", enum=ready)}),
        Tool("check_md_setup", "Check an MD setup", "Types the molecule with the force field and runs the checks, without writing "
             "anything: says whether the force field covers it.", check_md,
             {k: v for k, v in setup.items() if k not in ("area_A2", "water", "cation")}, ("template", "smiles")),
        Tool("analyze_md_run", "Analyse an MD run", "The properties a liquid run gives, with errors and checks, also while it still "
             "runs; writes the report into its folder. For a film on water give the clean water's run in with_runs.", analyze,
             {"run": run, "with_runs": {"type": "array", "items": STR, "maxItems": 20, "description": "more runs of the same kind"},
              "structure": {"type": "boolean", "description": "a liquid slab's structure (neighbours, gauche share, the groups its surface shows) "
                                                              "instead of its surface tension"}},
             ("run",), writes=True),
        Tool("build_molecules", "Build molecules", "Starts a build: conformers, geometries, energies and descriptors of the molecules, "
             "in a new run folder. Returns at once.", build,
             {"molecules": molecules, "name": _text("a name for the run folder", maxLength=60), **levels}, ("molecules",), writes=True),
        Tool("set_up_md", "Set up an MD run", "Writes a run folder for a template and a molecule; start_md_run starts it. Refuses what "
             "the force field does not cover.", set_up, setup, ("template",), writes=True),
        Tool("start_md_run", "Start an MD run", "Starts or resumes an MD run on this computer. It works on for hours, uses the GPU "
             "and does not stop with this conversation: ask the person first.", start, {"run": run}, ("run",), writes=True),
        Tool("pause_md_run", "Pause an MD run", "Pauses an MD run at a checkpoint; start_md_run goes on from there.", pause,
             {"run": run}, ("run",), writes=True),
    ]
    return [t for t in out if not (read_only and t.writes)]


# ------------------------------------------------------------------------------------------------- their parts
def _binding_groups() -> list[str]:
    from .chem import binding

    return [*binding.GROUPS, *binding.HOSTS]


def _isotherm(a: Mapping) -> ToolResult:
    from .analysis import isotherm as I

    table = "c,surface tension\n" + "".join(f"{p['concentration']},{p['surface_tension']}\n" for p in a["points"])
    try:
        fit = I.fit_isotherm(I.read_text(table, unit=a["unit"], molar_mass=a.get("molar_mass")), ions=2.0 if a["ionic"] else 1.0,
                             temperature=float(a.get("temperature_K", 298.15)))
    except I.IsothermError as exc:
        raise ToolError(f"{exc}.") from exc
    return ToolResult(I.format_report(fit), fit.to_dict())


def _smiles_args(molecules: Sequence[Mapping]) -> list[str]:
    return [m["smiles"] for m in molecules]


def _build_options(a: Mapping) -> list[str]:
    names = {"method": "method", "phase": "phase", "conformers": "conformers", "max_conformers": "max-confs", "ph": "ph"}
    return [f"--{flag}={a[k]}" for k, flag in names.items() if k in a]


def _md_setup(a: Mapping) -> list[str]:
    """The command that writes (or checks) an MD folder for the tool's arguments."""
    film = a["template"] == "water-slab"
    if not film and not a.get("smiles"):
        raise ToolError("smiles is missing: only the template water-slab can do without a molecule (clean water).")
    if film and a.get("molecules"):
        raise ToolError("A film on water takes area_A2, not molecules.")
    argv = ["md", "water-slab"] if film else ["md", "setup", f"--template={a['template']}"]
    names = {"smiles": "smiles", "name": "name", "temperature_K": "temperature", "production_ns": "production-ns",
             "lateral_A": "lateral", "seed": "seed", **({"area_A2": "area", "water": "water", "cation": "cation"} if film else
                                                         {"molecules": "molecules"})}
    if not film and any(k in a for k in ("area_A2", "water", "cation")):
        raise ToolError("area_A2, water and cation are for the template water-slab.")
    if film and "area_A2" in a and "smiles" not in a:
        raise ToolError("area_A2 needs a molecule: clean water has no film.")
    return argv + [f"--{flag}={a[k]}" for k, flag in names.items() if k in a]


def _is_md(folder: Path) -> bool:
    from .md import sim

    return sim.is_run_folder(folder)


def _md_kind(folder: Path) -> str:
    from .md import simulate as SIM

    return SIM.folder_kind(folder) if _is_md(folder) else ""


def _list_runs(desk: Desk, limit: int) -> ToolResult:
    from .md import simulate as SIM

    rows = []
    for root in desk.roots:
        if not root.is_dir():
            continue
        for r in SIM.find_runs(root, limit=limit):
            f = Path(r["folder"])
            rows.append({"run": desk.shown(f), "what": f"MD, {SIM.folder_kind(f) or r['template'] or 'other'}", "state": r["state"],
                         "changed": r["modified"]})
        for f in [root, *(d for d in root.iterdir() if d.is_dir())]:
            if (f / "jobs.sqlite").is_file():
                p = _read_json(f / "progress.json")
                done, n = p.get("done"), p.get("total") or p.get("n")
                rows.append({"run": desk.shown(f) if f != root else str(f), "what": "build",
                             "state": f"{done} of {n} done" if None not in (done, n) else "", "changed": (f / "jobs.sqlite").stat().st_mtime})
    rows.sort(key=lambda r: -r["changed"])
    rows = rows[:limit]
    for r in rows:
        r["changed"] = f"{datetime.fromtimestamp(r['changed']):%Y-%m-%d %H:%M}"
    if not rows:
        return ToolResult(f"No runs in {', '.join(map(str, desk.roots))} yet.", {"runs": []})
    w = max(len(r["run"]) for r in rows)
    text = "\n".join(f"{r['run']:<{w}}  {r['what']:<22} {r['state']:<16} {r['changed']}" for r in rows)
    return ToolResult(f"In {', '.join(map(str, desk.roots))}:\n{text}", {"runs": rows})


def _read_json(path: Path) -> dict:
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def _report(desk: Desk, folder: Path) -> str:
    found = sorted(p for p in folder.glob("*.md") if p.is_file() and p.name.lower() != "readme.md")
    if found:
        return _cut("\n\n".join(p.read_text(encoding="utf-8", errors="replace").strip() for p in found))
    if (folder / "summary.csv").is_file():
        return _table(folder, "summary", ["id", "status", "error", "smiles", "charge", "method", "phase", "n_conformers",
                                          "best_energy_eV", "notes"], None, 50).text
    raise ToolError(f"{desk.shown(folder)} has no report yet" + (": analyze_md_run writes one." if _is_md(folder) else "."))


def _table(folder: Path, name: str, columns: Sequence[str] | None, ids: Sequence[str] | None, limit: int) -> ToolResult:
    path = folder / f"{name}.csv"
    if not path.is_file():
        raise ToolError(f"There is no {name}.csv in this run yet.")
    with open(path, encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        names = list(reader.fieldnames or [])
        if columns is None:
            n = sum(1 for _ in reader)
            return ToolResult(f"{n} rows. Columns: {', '.join(names)}", {"rows": n, "columns": names})
        missing = [c for c in columns if c not in names]
        if missing:
            near = [n for n in names if any(m.lower() in n.lower() for m in missing)][:20]
            raise ToolError(f"No column {', '.join(missing)}." + (f" There are: {', '.join(near)}." if near else
                                                                  " Ask without columns for their names."))
        show = [*(["id"] if "id" in names and "id" not in columns else []), *columns]
        want = set(ids) if ids else None
        rows, total = [], 0
        for r in reader:
            if want is None or r.get("id") in want:
                total += 1
                if len(rows) < limit:
                    rows.append({c: r[c] for c in show})
    head = "| " + " | ".join(show) + " |\n|" + "---|" * len(show) + "\n"
    body = "\n".join("| " + " | ".join(str(r[c] or "").replace("|", "\\|").replace("\n", " ") for c in show) + " |" for r in rows)
    more = f"\n\n{len(rows)} of {total} rows." if total > len(rows) else ""
    return ToolResult(_cut(head + body + more), {"rows": rows, "total": total})


def _picture(smiles: str) -> ToolResult:
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.Draw import rdMolDraw2D

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles)
    finally:
        del quiet
    if mol is None:
        raise ToolError(f"RDKit cannot read the SMILES {smiles!r}.")
    d = rdMolDraw2D.MolDraw2DCairo(500, 350)
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    charge = Chem.GetFormalCharge(mol)
    return ToolResult(f"{rdMolDescriptors.CalcMolFormula(mol)}, {rdMolDescriptors.CalcExactMolWt(mol):.3f} Da (monoisotopic), charge "
                      f"{charge:+d}, canonical SMILES {Chem.MolToSmiles(mol)}", png=d.GetDrawingText())


def _start_build(desk: Desk, a: Mapping, call: Call) -> ToolResult:
    ids = [m["id"] for m in a["molecules"]]
    if len(set(ids)) < len(ids):
        raise ToolError("Every molecule needs an id of its own.")
    out = desk.new(a.get("name") or (ids[0] if len(ids) == 1 else "build"))
    out.mkdir(parents=True)
    with open(out / "molecules.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["id", "smiles"])
        w.writerows([m["id"], m["smiles"]] for m in a["molecules"])
    argv = ["build", f"--file={out / 'molecules.csv'}", "--smiles-col=smiles", "--id-col=id", f"--run-dir={out}", *_build_options(a)]
    proc = _detached([sys.executable, "-m", "quantabench.cli", *argv], out / "build.log", out)
    if call.cancelled.wait(3.0):
        return ToolResult("Started.")
    if proc.poll() not in (None, 0):
        raise ToolError("The build did not start: " + _tail((out / "build.log").read_text(encoding="utf-8", errors="replace")))
    name = desk.shown(out)
    return ToolResult(f"Building {len(ids)} molecule{'s' if len(ids) > 1 else ''} in {name}. Ask run_status, then read_table or "
                      "read_report.", {"run": name, "folder": str(out)})


def _detached(cmd: Sequence[str], log: Path, cwd: Path) -> subprocess.Popen:
    """A process that outlives this server, its output in ``log``."""
    env = {**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8", "PYTHONUTF8": "1"}
    with open(log, "ab") as fh:
        kwargs: dict = {"cwd": str(cwd), "stdin": subprocess.DEVNULL, "stdout": fh, "stderr": subprocess.STDOUT, "close_fds": True,
                        "env": env}
        if sys.platform == "win32":
            flags = 0x8 | 0x200 | 0x08000000                                # detached, its own group, no window
            try:
                return subprocess.Popen(cmd, creationflags=flags | 0x01000000, **kwargs)  # noqa: S603 - out of the client's job
            except OSError:
                return subprocess.Popen(cmd, creationflags=flags, **kwargs)  # noqa: S603
        return subprocess.Popen(cmd, start_new_session=True, **kwargs)  # noqa: S603
