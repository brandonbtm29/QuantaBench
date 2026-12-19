"""Write the User guide's settings reference (chapter 50) from the Settings dialog and settings.py (USER-GUIDE-1).

    python scripts/write_settings_doc.py           # rewrite src/quantabench/user_guide/50-settings-reference.md
    python scripts/write_settings_doc.py --check   # exit 1 if the chapter differs from what this would write

The dialog is built offscreen from the default settings (``Settings()``: no settings file is read, and the settings,
cache and window-state folders point at a temporary folder) and walked as Help > Search walks it
(``gui.help_search.settings_index``): every page, section and field in the dialog's order, with its label, tooltip,
ⓘ text, choices and default. ``FIELDS`` adds what the dialog does not say: the settings.json value a field sets,
whether every computer shares it or each keeps its own, the ``quantabench-cli`` commands that set it, and a text where
the tooltip is missing or depends on the computer. ``ELSEWHERE`` says where the values of settings.py that are not on
the dialog are set. The chapter's text down to the ``MARKER`` line is hand-written and kept as it is.

tests/test_settings_doc.py fails when the chapter is out of date, when the dialog has a field ``FIELDS`` does not
describe, when a settings.py value is in neither ``FIELDS`` nor ``ELSEWHERE``, or when a command named here does not
exist: run this script after changing the Settings dialog or settings.py.
"""

from __future__ import annotations

import argparse
import html
import json
import os
import re
import sys
import tempfile
import textwrap
from dataclasses import dataclass, fields, is_dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHAPTER = ROOT / "src" / "quantabench" / "user_guide" / "50-settings-reference.md"
#: the line that ends the hand-written introduction; everything after it is written here
MARKER = ("The rest of this chapter is generated from the Settings dialog and `settings.py` "
          "(`scripts/write_settings_doc.py`).")
WIDTH = 120

#: where a field's value is kept
SHARED = "shared"        # settings.json, the same for every computer that uses the file
MACHINE = "machine"      # settings.json, this computer's entry of a per-computer table (settings.PER_MACHINE_TABLES)
WINDOW = "window"        # this computer's window settings, with the window layout (not settings.json)
POINTER = "pointer"      # settings_location.json, which says where settings.json is
#: commands whose options apply to one run only (the others save the value)
ONE_RUN = ("build", "grid build", "worker")


@dataclass(frozen=True)
class Field:
    """What the Settings dialog does not say about one of its fields."""

    widget: str                     # the dialog's attribute ("threads", "import_form.grow_h", "program_paths[xtb]"),
                                    # or "@Page > Section > Label" for a button that is no attribute
    key: str = ""                   # the value it sets: "resources.threads" (settings.json), "keymap/preset" (WINDOW)
    store: str = ""                 # SHARED (the default with a key), MACHINE, WINDOW, POINTER; "" = not stored
    cli: tuple[str, ...] = ()       # quantabench-cli commands that set the same value ("settings --priority LEVEL")
    text: str = ""                  # what it does, instead of the tooltip (none, or it names this computer)
    note: str = ""                  # said after the tooltip
    default: str = ""               # the default, where the dialog shows this computer's
    label: str = ""                 # instead of the dialog's label (a choice of radio buttons)
    choices: bool = True            # list a combo box's or a list's items
    drop: str = ""                  # a pattern: the part of the tooltip that depends on the computer
    group: tuple[str, ...] = ()     # the other radio buttons of the same choice (one entry for all)
    info: bool = True               # add the text of the ⓘ next to the field (False: it repeats the tooltip)

    @property
    def where(self) -> str:
        return self.store or (SHARED if self.key else "")


#: each page's opening words (a page missing here is reported)
PAGES = {
    "Compute": "How much of this computer a run may use. The run priority, *Leave free* and the lanes are this "
               "computer's own (the Machines dock edits the same values); the others are shared by every computer "
               "that uses the same settings.json.",
    "Jobs": "What the Jobs dock shows and when it tells you about a job; no job runs differently. The Jobs dock's "
            "Options menu has the same choices, and [Running jobs](30-running-jobs.md) explains the bars, the ETAs "
            "and the states.",
    "Build defaults": "The science settings new builds start from. The Pipeline dock (Calculate workspace) edits the "
                      "same values and has the rest (the conformer search, the solvent, the rank level, the QM "
                      "stage). They are stored with each run, so a run folder resumes with the settings it was "
                      "started with.",
    "Import": "The choices File > Open's Import Options dialog starts from and remembers. They are also the defaults "
              "of `quantabench-cli build --file`, whose import options override them.",
    "Surfaces & radii": "The atom radii and the solvent probe behind the areas and volumes QuantaBench computes "
                        "(Spartan's Preferences > VDW Radii).",
    "Display": "How the window shows energies: units and number format. The *Example* line shows a total energy and "
               "an energy difference as they will look.",
    "Controls": "The keys of every command (the keymap). It is kept on this computer with the window layout, not in "
                "settings.json: Windows and macOS have different modifier keys. Plain keys (letters, arrows, Space) "
                "work in the structure views only, and changes apply when you press OK. "
                "[docs/CONTROLS.md](../../../docs/CONTROLS.md) explains how the defaults were chosen.",
    "Lookups": "The Molecules list's right-click *Look up* menu, which opens a web database's page for the selected "
               "molecule, and PubChem's answer cache.",
    "Engines": "The external programs QuantaBench runs, how their runs are set up, and the MD engine. Leave a "
               "program's path blank to let QuantaBench find it (on PATH and in the usual conda and mamba "
               "environments); on Windows, `wsl:/full/path/to/crest` runs a Linux build inside WSL. The paths and "
               "the MD engine are saved for this computer only. "
               "[docs/ENGINES.md](../../../docs/ENGINES.md) has each program.",
    "Machines": "The computers QuantaBench knows of, and the settings their workers share: how one computer reaches "
                "another's worker, the token every request carries, and when a grid run stops waiting for a computer "
                "that went quiet. Every value on this page is shared by the computers that use the same settings.json; "
                "each computer's own lanes and run priority are on Compute, and its split, pause and budget in the "
                "Machines dock. [Your computers](40-your-computers.md) explains workers.",
    "Folders": "Where the results go and where the settings live.",
}

_PRIORITY_CLI = ("settings --priority LEVEL", "machines set --priority LEVEL", "build --priority LEVEL")
_FREE_CLI = ("settings --free-threads N", "machines set --free-threads N", "build --free-threads N")
_LANES_CLI = ("machines set --lanes SPEC", "build --lanes SPEC")
_LOOKUPS = "Lookups > Look up in a web database (the molecule list's right-click menu)"

#: every field of the Settings dialog (a field missing here is reported); the program paths are added below
FIELDS: tuple[Field, ...] = (
    # ------------------------------------------------------------------ Compute
    Field("threads", "resources.threads", cli=("build --threads N",), default="Auto"),
    Field("priority", "resources.machine_priority", MACHINE, _PRIORITY_CLI, default="Low", info=False),
    Field("free_threads", "resources.machine_free_threads", MACHINE, _FREE_CLI, default="1"),
    Field("gpu", "resources.gpu", cli=("build --gpu MODE",)),
    Field("gpu_index", "resources.gpu_index", choices=False, default="0 (the first GPU)",
          text="Which GPU PyTorch uses when this computer has more than one: the list shows the GPUs the hardware "
               "check found, each with its index, name, memory and backend."),
    Field("gpu_env", "resources.gpu_env", cli=("build --gpu-env MODE",),
          drop=r"(Found: .*?\.(?=\s|$)|None found in this checkout\.)"),
    Field("mem", "resources.gpu_memory_fraction"),
    Field("lane_count", "dist.machine_lanes", MACHINE, _LANES_CLI, choices=False,
          note="The choices go from one at a time to as many lanes as this computer has physical cores, then Custom."),
    Field("lanes", "dist.machine_lanes", MACHINE, _LANES_CLI),
    Field("linalg", "resources.linalg"),
    Field("dxtb_gpu", "resources.dxtb_gpu"),
    Field("speed_aware", "resources.speed_aware_lanes", cli=("build --speed-aware-lanes",)),
    Field("dynamic_threads", "resources.dynamic_threads", cli=("build --dynamic-threads",)),
    Field("memory_budget", "resources.memory_budget_gb", cli=("build --memory-budget GB",), default="0 GB (automatic)"),
    Field("molecule_timeout", "resources.molecule_timeout_s", cli=("build --molecule-timeout S",)),
    # ------------------------------------------------------------------ Jobs
    Field("jobs_notify", "jobs.notify", drop=r"This system shows no notifications.*$"),
    Field("jobs_outside", "jobs.outside_runs"),
    Field("jobs_outside_hours", "jobs.outside_hours"),
    Field("jobs_machine_bars", "jobs.machine_bars"),
    # ------------------------------------------------------------------ Build defaults
    Field("method", "build.refine_method", cli=("build --method NAME",), choices=False,
          text="The method that refines the lowest conformers. Auto (best available) picks one for each molecule "
               "from the engines that are installed; an engine that is not installed is marked so. The Pipeline "
               "dock's Refinement > Method is the same value."),
    Field("ph", "build.ph", cli=("build --ph PH",),
          text="The pH at which a molecule's charge state is assigned. The Pipeline dock's Standardize & protonate "
               "> pH is the same value."),
    Field("protonate", "build.protonate", cli=("build --protonate",),
          text="Gives each molecule the charge state it has at the pH above; off keeps the input's. The Pipeline "
               "dock's Assign protonation state is the same value."),
    Field("max_confs", "build.max_conformers", cli=("build --max-confs N",),
          text="The most conformers the search keeps for a molecule after pruning. The Pipeline dock's Conformer "
               "search > Max conformers is the same value."),
    Field("ring_conformers", "build.ring_conformers", cli=("build --ring-conformers MODE",)),
    Field("twist_boat_seeds", "build.twist_boat_seeds", cli=("build --twist-boat-seeds N",)),
    Field("window", "build.energy_window_kcal", cli=("build --window KCAL",), default="6 kcal/mol (25.104 kJ/mol)",
          note="The Pipeline dock's Conformer search > Energy window is the same value."),
    Field("rmsd", "build.rmsd_threshold",
          text="A conformer whose heavy atoms are within this RMSD (symmetry-aware) of a lower conformer that is "
               "kept is dropped as a duplicate. The Pipeline dock's Conformer search > Duplicate RMSD is the same "
               "value."),
    Field("fmax", "build.fmax", cli=("build --fmax F",),
          text="The refinement's optimizer stops when the largest force on an atom is below this. The Pipeline "
               "dock's Refinement > Force convergence is the same value."),
    Field("strip_water", "build.strip_water", cli=("build --strip LIST",),
          text="Removes water (a hydrate's) from every molecule a build computes."),
    Field("strip_acids", "build.strip_acids", cli=("build --strip LIST",),
          text="Removes these fragments from every molecule a build computes, before the largest-fragment rule."),
    Field("strip_list", "build.strip_counterions", cli=("build --strip LIST",),
          text="The named counter-ions removed from every molecule a build computes, before the largest-fragment "
               "rule, each also in its neutral form; a named counter-ion is removed even where it is the larger "
               "ion."),
    Field("desalt", "build.keep_largest_fragment",
          text="Of what is left after the fragments above are removed, keeps the largest fragment; off computes the "
               "remaining fragments together. The Pipeline dock's Keep largest fragment is the same value."),
    Field("counterion_entries", "build.counterion_entries", cli=("build --counterion-entries",)),
    # ------------------------------------------------------------------ Import
    Field("import_ask", "import_.ask"),
    Field("import_form.convert_2d", "import_.convert_2d", cli=("build --convert-2d",)),
    Field("import_form.grow_h", "import_.grow_hydrogens", cli=("build --grow-h",)),
    Field("import_form.keep_coords", "import_.keep_coords", cli=("build --keep-coords",)),
    Field("import_form.post_fields", "import_.post_fields", cli=("build --post-fields",)),
    Field("import_form.parse_fields", "import_.parse_fields", cli=("build --import-options parse_fields=false",),
          text="Numbers in the posted fields are read as numbers; a unit in a value goes into the column's name."),
    Field("import_form.id_field", "import_.id_field", cli=("build --import-options id_field=NAME",), choices=False),
    Field("import_form.name_field", "import_.name_field", cli=("build --name-field NAME",), choices=False),
    Field("import_form.water", "import_.remove_water", cli=("build --filter LIST",),
          text="Removes water from the structures as the file is read."),
    Field("import_form.acids", "import_.remove_acids", cli=("build --filter LIST",),
          text="Removes these small fragments from the structures as the file is read."),
    Field("import_form.counterions", "import_.strip_counterions", cli=("build --filter LIST",),
          text="Removes counter-ions such as these as the file is read (the build's Keep the largest fragment "
               "removes them anyway)."),
    Field("import_form.largest", "import_.keep_largest", cli=("build --filter LIST",)),
    Field("import_form.read_order", "import_.label_order", cli=("build --label-order ORDER",),
          group=("import_form.standard_order",), label="Atom order",
          text="The order of the atoms, and so their labels and indices: as in the file, or RDKit's canonical "
               "order."),
    Field("import_form.as_molecules", "import_.same_constitution", cli=("build --same-structures MODE",),
          group=("import_form.as_conformers",), label="Read them as",
          text="Structures of a file that share one constitution (the same molecule drawn several times): separate "
               "molecules, or the conformers of one molecule."),
    # ------------------------------------------------------------------ Surfaces & radii
    Field("radii_set", "surfaces.radii_set"),
    Field("sasa_probe", "surfaces.sasa_probe_A"),
    Field("radii_filter", info=False,
          text="Shows only the elements whose symbol starts with the text typed, or the element of that atomic "
               "number."),
    Field("radii_table", "surfaces.radii_overrides", default="no changes",
          text="Each element's Bondi and Spartan radius, the set in use in bold. A radius typed in *Your value* "
               "replaces the set's for that element; blank uses the set's. A value that is not a radius from 0 to "
               "10 Å turns red and is ignored."),
    Field("@Surfaces & radii > Van der Waals radii > Reset selected",
          text="Clears *Your value* in the selected rows."),
    Field("@Surfaces & radii > Van der Waals radii > Reset all", text="Clears *Your value* in every row."),
    # ------------------------------------------------------------------ Display
    Field("energy_unit", "display.energy_unit"),
    Field("relative_unit", "display.relative_energy_unit"),
    Field("sig_digits", "display.significant_digits"),
    Field("number_style", "display.number_style"),
    # ------------------------------------------------------------------ Controls (gui.controls_page)
    Field("controls.preset_box", "keymap/preset", WINDOW),
    Field("controls.search", text="Shows only the actions whose name, category or keys contain the text."),
    Field("controls.table", "keymap/overrides", WINDOW,
          text="Every action of the window with its category and keys. Select one to change its keys; changed keys "
               "are bold, and a key that another action also has is red, with that action in its tooltip."),
    Field("controls.capture", "keymap/overrides", WINDOW,
          note="A key another action has in the same place asks whether to swap the two actions' keys or clear the "
               "other one."),
    Field("controls.b_clear"),
    Field("controls.b_reset_action"),
    Field("controls.b_reset_all"),
    Field("controls.b_import"),
    Field("controls.b_export"),
    # ------------------------------------------------------------------ Lookups
    Field("lookup_table", "lookups.urls", default="PubChem, NIST WebBook, nmrshiftdb2 (13C spectrum, JCAMP-DX), "
                                                  "EPA CompTox",
          text="The *Look up* menu's entries: a name and a URL template. A template's placeholders stand for the "
               "selected molecule's values: {placeholders}. A molecule that lacks a template's value has it greyed "
               "out. A row whose URL is not an http or https address turns red and is not saved; the line under the "
               "table shows the selected template filled in for PFOA."),
    Field(f"@{_LOOKUPS} > Add", text="Adds an empty row."),
    Field(f"@{_LOOKUPS} > Remove", text="Removes the selected rows."),
    Field(f"@{_LOOKUPS} > Reset to defaults", text="Puts back the default entries in place of the table's."),
    Field("pubchem_cache", "lookups.pubchem_cache_dir", default="blank (this computer's cache folder)"),
    Field("pubchem_age", "lookups.pubchem_max_age_days"),
    # ------------------------------------------------------------------ Engines (the program paths: _program_fields)
    Field("@Engines > External programs > Detect now",
          text="Checks the paths typed above (before you press OK), or searches for the programs whose path is "
               "blank, and lists the version and place of each, Psi4's Python and OpenMM's platforms."),
    Field("scratch", "engines.scratch_dir", default="blank (a QuantaBench folder in the system's temporary folder)",
          text="The folder the external programs run their jobs in. `quantabench-cli scratch` shows or cleans it."),
    Field("keep_scratch", "engines.keep_scratch"),
    Field("stacksize", "engines.omp_stacksize"),
    Field("qm_memory", "engines.qm_memory_gb", cli=("build --qm-memory GB",),
          text="The memory each Psi4 job (the QM stage) may use."),
    Field("ext_timeout", "engines.timeout_s",
          text="A time limit for each run of an external program; No limit: none."),
    Field("crest_wsl_scratch", "engines.crest_wsl_scratch", cli=("settings --crest-wsl-scratch MODE",)),
    Field("md_engine", "engines.machine_md_engine", MACHINE, ("settings --md-engine ENGINE",),
          drop=r"Saved for \S+ only\.\s*"),
    # ------------------------------------------------------------------ Machines (gui.settings_machines)
    Field("machines_page.computers",
          note="Each row as last stored: nothing on this page asks a worker or measures a computer. The page reads "
               "the files again each time it is shown."),
    Field("machines_page.addresses", "dist.workers", cli=("grid build --worker NAME=URL",), default="none"),
    Field("@Machines > Worker addresses > Add", text="Adds an empty row."),
    Field("@Machines > Worker addresses > Remove", text="Removes the selected rows."),
    Field("machines_page.bind", "dist.worker_bind", cli=("worker --bind ADDRESS",)),
    Field("machines_page.port", "dist.worker_port", cli=("worker --port N",)),
    Field("machines_page.token", "dist.worker_token",
          note="A worker makes one the first time it starts when there is none. `quantabench-cli settings` hides it "
               "too; `--show-token` prints it."),
    Field("machines_page.show_token"),
    Field("machines_page.new_token_btn",
          note="The new token is saved when you press OK; Cancel keeps the old one."),
    Field("machines_page.away_after", "dist.away_after_s", cli=("grid build --away-after S",)),
    Field("machines_page.away_running", "dist.away_running_after_s"),
    Field("machines_page.rejoin_wait", "dist.rejoin_wait_s"),
    # ------------------------------------------------------------------ Folders
    Field("output", "output_dir", cli=("build --out DIR",), default="blank (QuantaBench/Runs in your Documents "
                                                                    "folder)",
          text="The folder every run writes its run folder into."),
    Field("@Folders > Output folder > Browse...", text="Chooses the output folder."),
    Field("@Folders > Settings folder > Change...", store=POINTER, cli=("settings --set-dir DIR",),
          text="Moves the settings to another folder, for example a synced one, so several computers share them. "
               "settings.json is copied there when that folder has none (nothing is deleted), and the settings in "
               "that folder are used from then on. It takes effect at once, also if you then press Cancel, and on OK "
               "the settings in that folder replace this window's: make other changes in a separate visit."),
    Field("@Folders > Settings folder > Use default", store=POINTER, cli=("settings --set-dir",),
          text="Back to the default settings folder; otherwise as Change..."),
    Field("@Folders > Settings folder > Open folder", text="Opens the settings folder in the file manager."),
)

_PIPELINE = "The Pipeline dock (Calculate workspace) > "
#: the values of settings.py that are not on the Settings dialog: (where they are set, commands that set them); a
#: value in neither FIELDS nor here is reported
ELSEWHERE: dict[str, tuple[str, tuple[str, ...]]] = {
    "build.conformer_search": (_PIPELINE + "Conformer search > Search.", ("build --conformers MODE",)),
    "build.crest_min_rotors": (_PIPELINE + "Conformer search > CREST from.", ("build --crest-min-rotors N",)),
    "build.crest_with_rdkit": (_PIPELINE + "Conformer search > Add RDKit's conformers to CREST's pool.",
                               ("build --crest-with-rdkit",)),
    "build.random_seed": (_PIPELINE + "Conformer search > Random seed.", ()),
    "build.solvent": (_PIPELINE + "Refinement > Solvent (blank: the gas phase).", ("build --solvent NAME",)),
    "build.solvation_model": (_PIPELINE + "Refinement > Solvation model: ALPB or GBSA for the xtb program and tblite "
                              "(the other engines keep their own model). A solvent GBSA has no parameters for "
                              "(ethanol, octanol, ethyl acetate; with GFN1-xTB also DMF and hexane) runs with ALPB, "
                              "and the molecule's notes say so.", ("build --solvation-model MODEL",)),
    "build.max_steps": (_PIPELINE + "Refinement > Max steps.", ()),
    "build.batched": (_PIPELINE + "Refinement > Conformer batching.", ("build --batched MODE",)),
    "build.rank_method": (_PIPELINE + "Conformer ranking > Rank level.", ("build --rank LEVEL",)),
    "build.rank_window_kj": (_PIPELINE + "Conformer ranking > Rank window.", ("build --rank-window KJ",)),
    "build.frequencies": (_PIPELINE + "Properties > Frequencies + thermochemistry.", ("build --freq",)),
    "build.temperature_k": (_PIPELINE + "Properties > Temperature.", ("build --temperature K",)),
    "build.qm_method": (_PIPELINE + "QM (DFT) > Run a QM stage, Functional and Basis set (blank: no QM stage).",
                        ("build --qm FUNCTIONAL/BASIS",)),
    "resources.priority": ("The run priority of a computer that has none of its own. QuantaBench never writes it: "
                           "Compute > Run priority, the Machines dock and the commands set each computer's own.", ()),
    "resources.free_threads": ("The free threads of a computer that has none of its own; QuantaBench never writes "
                               "it either.", ()),
    "resources.parallel_molecules": ("More than 0: the automatic lane plan (Molecules at once = Automatic) runs this "
                                     "many molecules at once, as far as the hardware allows.", ()),
    "engines.paths": ("Program paths for every computer that has none of its own: Engines sets this computer's "
                      "own.", ()),
    "engines.md_engine": ("The MD engine of a computer that has none of its own: Engines > MD engine sets this "
                          "computer's own.", ()),
    "engines.crest_wsl_shm_min_gb": ("CREST scratch through WSL = Automatic uses WSL's memory only when this much "
                                     "(GB) stays free, plus twice the job's expected size.", ()),
    "engines.md_sigma_error": ("The error bar `md surface-tension` and the Simulate panel report σ with: blocks "
                               "(1-ns blocks, the default), half-blocks (0.5-ns blocks) or plateau (the blocking "
                               "curve's plateau). surface_tension.json holds all three.",
                               ("settings --md-sigma-error KIND", "md surface-tension --sigma-error KIND")),
    "dist.lanes": ("The lane spec of a computer that has none of its own.", ()),
    "dist.machine_control": ("Each computer's part of a grid split, its manual weight, whether its worker pauses on "
                             "battery, its CPU share and its time window: the Machines dock.",
                             ("machines set --split MODE", "machines set --weight W", "machines set --pause-on-battery",
                              "machines set --max-cpu PCT", "machines set --window HH:MM-HH:MM")),
    "dist.machine_updated": ("Written by QuantaBench: when each computer's own values were last set, so that a newer "
                             "value in a SyncThing conflict copy of settings.json is merged back.", ()),
    "sensors.enabled": ("Read temperatures, clocks and power for the machine monitor and `quantabench-cli monitor` "
                        "(utilization and memory are always read). `monitor --set` stores this computer's own "
                        "value, in `sensors.machine`.", ("monitor --set enabled=false",)),
    "sensors.interval_s": ("How often the machine monitor and `quantabench-cli monitor` sample, s (0.5 to 60).",
                           ("monitor --set interval_s=S",)),
    "sensors.lhm_url": ("LibreHardwareMonitor's web server, for the temperatures on Windows.",
                        ("monitor --set lhm_url=URL",)),
    "sensors.machine": ("Each computer's own sensor values.", ("monitor --set KEY=VALUE",)),
    "recipes": ("Your own recipes, saved with the job dialog's Save as recipe... (Build > New job...).", ()),
}


# ====================================================================== text
_TAG = re.compile(r"(<[^<>]*>)")
_RICH = re.compile(r"<\s*/?\s*(br|code|tt|i|em|b|strong|a|div|span|p)\b[^<>]*>", re.IGNORECASE)
_MARKS = {"code": "`", "tt": "`", "i": "*", "em": "*", "b": "**", "strong": "**"}
#: names written in code: identifiers with an underscore (summary.csv's counterion_of, OMP_STACKSIZE) and options
_IDENT = re.compile(r"(?<![\w`.\\/-])([A-Za-z][A-Za-z0-9]*(?:[._][A-Za-z0-9]+)*_[A-Za-z0-9]+(?:[._][A-Za-z0-9]+)*\+?)")
_OPTION = re.compile(r"(?<![\w`/-])(--[a-z0-9][a-z0-9-]*)")
#: what textwrap must not split: code, links, bold, the short italic words ("*Command line:*")
_KEEP = re.compile(r"`[^`]*`|\[[^\]]*\]\([^)]*\)|\*\*[^*]+\*\*|(?<![\\*])\*[^*\s][^*]{0,30}\*(?!\*)")
#: a word that would start a list, a heading, a quote or a table at the start of a line
_LEADS = re.compile(r" (?=(?:[-+*]|\d+[.)]|#{1,6}|>|\|)(?: |$))")


def md_text(text: str) -> str:
    """A tooltip or an ⓘ text (plain or Qt rich text) as one line of Markdown: code, italics and bold kept, other tags
    dropped, Markdown's own characters escaped, identifiers and options in code."""
    t = str(text or "")
    rich = bool(_RICH.search(t))
    pieces = _TAG.split(t) if rich else [t]
    out = []
    for i, p in enumerate(pieces):
        if i % 2:
            m = re.match(r"<\s*/?\s*([A-Za-z]+)", p)
            name = m.group(1).lower() if m else ""
            out.append(_MARKS.get(name, " " if name in ("br", "p", "div") else ""))
        else:
            s = html.unescape(p) if rich else p
            out.append(s.replace("\\", "\\\\").replace("*", "\\*").replace("<", "\\<").replace("`", "'"))
    t = " ".join("".join(out).split())
    parts = t.split("`")
    for i in range(0, len(parts), 2):
        parts[i] = _OPTION.sub(r"`\1`", _IDENT.sub(r"`\1`", parts[i]))
    return "`".join(parts)


def sentence(text: str) -> str:
    text = text.strip()
    return text if not text or text.endswith((".", "!", "?")) else text + "."


def wrap(text: str, first: str = "", rest: str = "") -> str:
    """``text`` in lines of at most WIDTH characters, never splitting code, a link or bold words."""
    glued = _KEEP.sub(lambda m: m.group(0).replace(" ", "\0"), text)
    glued = _LEADS.sub("\0", glued)
    lines = textwrap.wrap(glued, WIDTH, initial_indent=first, subsequent_indent=rest, break_long_words=False,
                          break_on_hyphens=False)
    return "\n".join(line.replace("\0", " ") for line in lines)


# ====================================================================== settings.py and the command line
def settings_keys() -> list[str]:
    """Every value of settings.json, as "section.name" ("resources.threads") or "name" ("output_dir"), in order."""
    from quantabench import settings as sm

    out = []
    s = sm.Settings()
    for f in fields(s):
        value = getattr(s, f.name)
        out += [f"{f.name}.{g.name}" for g in fields(value)] if is_dataclass(value) else [f.name]
    return out


def default_value(key: str):
    from quantabench import settings as sm

    obj = sm.Settings()
    for part in key.split("."):
        obj = getattr(obj, part)
    return obj


def per_machine(key: str) -> bool:
    """``key`` is a table with one entry per computer (``settings.PER_MACHINE_TABLES``)."""
    from quantabench import settings as sm

    return tuple(key.split(".", 1)) in sm.PER_MACHINE_TABLES


def _subparser(parser: argparse.ArgumentParser, name: str):
    for action in parser._actions:                       # noqa: SLF001 - argparse keeps its subcommands here
        if isinstance(action, argparse._SubParsersAction) and name in action.choices:   # noqa: SLF001
            return action.choices[name]
    return None


def cli_problem(command: str, parser: argparse.ArgumentParser | None = None) -> str:
    """"" when ``command`` ("machines set --priority LEVEL") is a quantabench-cli command with these options."""
    if parser is None:
        from quantabench.cli import build_parser

        parser = build_parser()
    words = command.split()
    p, n = parser, 0
    while n < len(words) and not words[n].startswith("-"):
        sub = _subparser(p, words[n])
        if sub is None:
            break
        p, n = sub, n + 1
    if n == 0:
        return f"command line {command!r}: quantabench-cli has no command {words[0] if words else ''!r}"
    options = [w.split("=", 1)[0] for w in words[n:] if w.startswith("--")]
    if not options:
        return f"command line {command!r}: no option of {' '.join(words[:n])}"
    missing = [o for o in options if o not in p._option_string_actions]   # noqa: SLF001
    return f"command line {command!r}: {' '.join(words[:n])} has no {', '.join(missing)}" if missing else ""


def _one_run(command: str) -> str:
    """"for one run" when ``command``'s options apply to that run only ("" when the command saves the value)."""
    for name, words in (("build", "for one run"), ("grid build", "for one grid run"), ("worker", "for one worker")):
        if command == name or command.startswith(name + " "):
            return words
    return ""


def cli_text(commands: tuple[str, ...]) -> str:
    saved = [f"`{c}`" for c in commands if not _one_run(c)]
    runs: dict[str, list[str]] = {}
    for c in commands:
        if _one_run(c):
            runs.setdefault(_one_run(c), []).append(f"`{c}`")
    parts = [", ".join(saved)] if saved else []
    parts += [f"{words}: {', '.join(cs)}" for words, cs in runs.items()]
    return "; ".join(parts)


def store_text(where: str, key: str) -> str:
    if where == SHARED:
        return f"`{key}` in settings.json, shared by every computer"
    if where == MACHINE:
        return f"this computer's own entry in `{key}` (settings.json)"
    if where == WINDOW:
        named = f"`{key}`, " if key else ""
        return f"this computer's window settings ({named}not settings.json)"
    if where == POINTER:
        return "`settings_location.json` in the checkout (or in the default settings folder), not settings.json"
    return ""


# ====================================================================== the dialog
def resolve(dialog, spec: str):
    """The widget ``spec`` names: "threads", "import_form.grow_h", "program_paths[xtb]"."""
    obj = dialog
    for part in spec.split("."):
        m = re.fullmatch(r"(\w+)(?:\[(\w+)\])?", part)
        if m is None:
            raise AttributeError(spec)
        obj = getattr(obj, m.group(1))
        if m.group(2):
            obj = obj[m.group(2)]
    return obj


def program_fields(dialog) -> list[Field]:
    """Engines > External programs: a path per program of ``SettingsDialog.PROGRAM_FIELDS``."""
    from quantabench.chem import external

    known = (*external.PROGRAMS, "psi4_python", "openmm_python")      # what settings --engine-path accepts
    return [Field(f"program_paths[{key}]", "engines.machine_paths", MACHINE,
                  (f"settings --engine-path {key}=PATH",) if key in known else (), default="blank (automatic)",
                  text=f"Where {label} is: the {title}.")
            for key, label, title in dialog.PROGRAM_FIELDS]


def widget_default(w) -> str:
    """The value a field shows, as text ("Auto", "on", "1800 s", "blank (automatic)")."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QAbstractButton, QComboBox, QDoubleSpinBox, QLineEdit, QListWidget, QSpinBox

    if isinstance(w, QComboBox):
        return re.sub(r"\s*\(default\)$", "", w.currentText()).strip()
    if isinstance(w, (QSpinBox, QDoubleSpinBox)):
        if w.specialValueText() and w.value() == w.minimum():
            return w.specialValueText()
        v = w.value()
        return (f"{v:g}" if isinstance(v, float) else str(v)) + w.suffix()
    if isinstance(w, QAbstractButton) and w.isCheckable():
        return "on" if w.isChecked() else "off"
    if isinstance(w, QLineEdit):
        return w.text() or (f"blank ({w.placeholderText()})" if w.placeholderText() else "blank")
    if isinstance(w, QListWidget):
        ticked = [w.item(i).text() for i in range(w.count())
                  if w.item(i).checkState() == Qt.CheckState.Checked]
        return ", ".join(ticked) or "none"
    return ""


def widget_choices(w) -> tuple[list[str], bool]:
    """(items, editable) of a combo box or a list."""
    from PySide6.QtWidgets import QComboBox, QListWidget

    if isinstance(w, QComboBox):
        return [w.itemText(i) for i in range(w.count())], w.isEditable()
    if isinstance(w, QListWidget):
        return [w.item(i).text() for i in range(w.count())], False
    return [], False


def info_text(w) -> str:
    """The ⓘ next to a field (``collapsible.with_info``), if it has one."""
    from quantabench.gui.collapsible import Section

    row = w.parentWidget()
    button = getattr(row, "info_button", None) if row is not None and not isinstance(row, Section) else None
    return button.info_text() if button is not None else ""


def is_button(w) -> bool:
    from PySide6.QtWidgets import QAbstractButton

    return isinstance(w, QAbstractButton) and not w.isCheckable()


def entry(label: str, desc: str, *, button: bool = False, choices: list[str] | None = None, editable: bool = False,
          default: str = "", where: str = "", key: str = "", cli: tuple[str, ...] = ()) -> str:
    """One field as a list item."""
    parts = [f"**{label}**" + (" (button)" if button else "") + ":", sentence(desc)]
    if choices:
        parts.append(f"*{'Suggestions' if editable else 'Choices'}:* " + "; ".join(md_text(c) for c in choices) + ".")
    if default:
        parts.append(f"*Default:* {sentence(md_text(default))}")
    if where:
        parts.append(f"*Stored:* {store_text(where, key)}.")
    elif not button:
        parts.append("*Not stored.*")
    if cli:
        parts.append(f"*Command line:* {cli_text(cli)}.")
    return wrap(" ".join(p for p in parts if p), "- ", "  ")


def _field_entry(dialog, f: Field, w, label: str) -> str:
    from quantabench import lookups

    members = [w, *(resolve(dialog, g) for g in f.group)]
    if f.group:                       # a choice of radio buttons: one entry
        choices = [m.text().replace("&", "") for m in members]
        default = next((c for c, m in zip(choices, members, strict=True) if m.isChecked()), "")
        editable = False
    else:
        choices, editable = widget_choices(w) if f.choices else ([], False)
        default = f.default or (widget_default(w) if f.where else "")      # a search box has none worth saying
    tip = " ".join(re.sub(r"(?<=\w)-\n(?=\w)", "-", w.toolTip()).split())   # "MMFF94s-\noptimized": one word
    if f.drop:
        tip = re.sub(f.drop, "", tip).strip()
    desc = f.text or md_text(tip)
    if "{placeholders}" in desc:
        desc = desc.replace("{placeholders}", ", ".join(f"`{p}` ({what})" for p, what in
                                                        lookups.PLACEHOLDER_HELP.items()))
    for more in (f.note, md_text(info_text(w)) if f.info else ""):
        if more:
            desc = sentence(desc) + " " + more
    return entry(f.label or label, desc, button=is_button(w), choices=choices, editable=editable,
                 default="" if is_button(w) else default, where=f.where, key=f.key, cli=f.cli)


def _elsewhere_section(elsewhere: dict, documented: set[str]) -> list[str]:
    out = ["## Settings that are not on this dialog", "",
           wrap("settings.json has more values than the dialog shows. Each is listed here with its default and "
                "where it is set; one that is set nowhere else is changed by editing settings.json."), ""]
    for key in settings_keys():
        if key in documented or key not in elsewhere:
            continue
        text, cli = elsewhere[key]
        desc = sentence(text) + (" One entry per computer." if per_machine(key) else "")
        default = json.dumps(default_value(key), ensure_ascii=False)
        parts = [f"`{key}` (default `{default}`):", desc]
        if cli:
            parts.append(f"*Command line:* {cli_text(cli)}.")
        out.append(wrap(" ".join(parts), "- ", "  "))
    return out


def read_intro(path: Path = CHAPTER) -> tuple[str, str]:
    """(the chapter's hand-written text down to and with the MARKER line, a problem or "")."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        return "", f"cannot read {path.name}: {exc}"
    lines = text.splitlines()
    if MARKER not in lines:
        return "", f"{path.name} has no line {MARKER!r}: the hand-written introduction must end with it"
    return "\n".join(lines[:lines.index(MARKER) + 1]), ""


def generate(intro: str | None = None, specs: tuple[Field, ...] = FIELDS,
             elsewhere: dict | None = None) -> tuple[str, list[str]]:
    """(the chapter, what is wrong): ``intro`` (default: the chapter's own, down to MARKER), then every page of the
    Settings dialog built offscreen from ``Settings()``, then the settings.py values the dialog does not set."""
    from PySide6.QtWidgets import QApplication

    from quantabench import settings as sm
    from quantabench.cli import build_parser
    from quantabench.gui import help_search as hs
    from quantabench.gui.settings_dialog import SettingsDialog

    elsewhere = ELSEWHERE if elsewhere is None else elsewhere
    problems: list[str] = []
    if intro is None:
        intro, problem = read_intro()
        if problem:
            problems.append(problem)
    app = QApplication.instance() or QApplication([])      # noqa: F841 - the dialog needs one
    dialog = SettingsDialog(sm.Settings(), None)
    try:
        index = hs.settings_index(dialog)
        problems += [f"Help > Search cannot name the field {u}" for u in index.unlabeled]
        specs = (*specs, *program_fields(dialog))
        by_widget, by_place, members = {}, {}, set()
        for f in specs:
            if f.widget.startswith("@"):
                by_place[f.widget[1:]] = f
                continue
            try:
                by_widget[id(resolve(dialog, f.widget))] = f
                members |= {id(resolve(dialog, g)) for g in f.group}
            except (AttributeError, KeyError, TypeError):
                problems.append(f"FIELDS: the Settings dialog has no {f.widget}")
        # the index's fields in the dialog's order, each with its place ("Compute > GPU") and label
        keys = [k for k, w in index.widgets.items() if k.count("::") == 2]
        items = [it for it in index.items if it.kind == "setting"]
        if len(keys) != len(items):
            problems.append("the Settings index's fields and items do not match")
        sections = {f"{it.path} > {it.title}" if it.path else it.title: it.detail
                    for it in index.items if it.kind == "section"}
        pages = [it.title for it in index.items if it.kind == "page"]
        problems += [f"PAGES: no text for the page {p!r}" for p in pages if p not in PAGES]
        problems += [f"PAGES: the dialog has no page {p!r}" for p in PAGES if p not in pages]
        entries: dict[str, dict[str, list[str]]] = {p: {} for p in pages}
        used: set[int] = set()
        for key, item in zip(keys, items, strict=False):
            w = index.widgets[key]
            if id(w) in members:
                continue                                    # a radio button listed with the first of its choice
            f = by_widget.get(id(w)) or by_place.get(f"{item.path} > {item.title}")
            if f is None:
                problems.append(f"FIELDS: nothing says what {item.path} > {item.title} stores ({type(w).__name__})")
                continue
            used.add(id(f))
            page = item.path.split(" > ", 1)[0]
            entries[page].setdefault(item.path, []).append(_field_entry(dialog, f, w, item.title))
        problems += [f"FIELDS: {f.widget} is not a field of the Settings dialog" for f in specs if id(f) not in used]
    finally:
        dialog.deleteLater()

    # what each field stores, and the commands
    all_keys = settings_keys()
    documented = {f.key for f in specs if f.where in (SHARED, MACHINE)}
    for f in specs:
        if f.where in (SHARED, MACHINE):
            if f.key not in all_keys:
                problems.append(f"FIELDS: {f.widget} stores {f.key}, which settings.py does not have")
            elif (f.where == MACHINE) != per_machine(f.key):
                right = MACHINE if per_machine(f.key) else SHARED
                problems.append(f"FIELDS: {f.widget}: {f.key} goes with store={right} "
                                "(settings.PER_MACHINE_TABLES lists the per-computer tables)")
    problems += [f"settings.py: {k} is in neither FIELDS nor ELSEWHERE" for k in all_keys
                 if k not in documented and k not in elsewhere]
    problems += [f"ELSEWHERE: settings.py has no {k}" for k in elsewhere if k not in all_keys]
    problems += [f"ELSEWHERE: {k} is on the dialog (FIELDS)" for k in elsewhere if k in documented]
    parser = build_parser()
    for command in sorted({c for f in specs for c in f.cli} | {c for _t, cs in elsewhere.values() for c in cs}):
        problem = cli_problem(command, parser)
        if problem:
            problems.append(problem)

    lines = [intro.rstrip("\n"), ""]
    for page in pages:
        lines += [f"## {page}", "", wrap(PAGES.get(page, "")), ""]
        paths = sorted(entries[page], key=lambda p: (p != page, list(entries[page]).index(p)))
        shown: set[str] = {page}
        for path in paths:
            parts = path.split(" > ")
            for depth in range(2, len(parts) + 1):        # the headings of the section and the ones it is in
                sub = " > ".join(parts[:depth])
                if sub in shown:
                    continue
                shown.add(sub)
                lines += ["#" * (depth + 1) + " " + parts[depth - 1], ""]
                if sections.get(sub):
                    lines += [wrap(sentence(md_text(sections[sub]))), ""]
            lines += [*entries[page][path], ""]
    lines += _elsewhere_section(elsewhere, documented)
    text = "\n".join(lines).rstrip("\n") + "\n"
    here = sm.this_machine()
    if here and re.search(rf"\b{re.escape(here)}\b", text.lower()):
        problems.append(f"the chapter names this computer ({here}): give that field a text or a drop pattern")
    return text, problems


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--check", action="store_true", help="only check that the chapter is up to date")
    args = p.parse_args(argv)
    sys.path.insert(0, str(ROOT / "src"))
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    # never this computer's settings, caches or window layout: the defaults, in a folder of our own
    tmp = Path(tempfile.mkdtemp(prefix="qb-settings-doc-"))
    for name in ("SETTINGS_DIR", "CACHE_DIR", "WORKER_STATE", "SCRATCH_DIR", "LOG_DIR"):
        os.environ[f"QUANTABENCH_{name}"] = str(tmp / name.lower())
    os.environ["QUANTABENCH_WINDOW_STATE"] = str(tmp / "window_state.ini")
    text, problems = generate()
    name = CHAPTER.relative_to(ROOT).as_posix()
    if problems:
        print(f"{name}: cannot be written until these are fixed in {Path(__file__).name}, the dialog or settings.py:",
              file=sys.stderr)
        for line in problems:
            print(f"  {line}", file=sys.stderr)
        return 2
    current = CHAPTER.read_text(encoding="utf-8") if CHAPTER.is_file() else ""
    if args.check:
        if current != text:
            print(f"{name} is out of date: run python scripts/write_settings_doc.py", file=sys.stderr)
            return 1
        print(f"{name} is up to date")
        return 0
    if current == text:
        print(f"{name} unchanged")
        return 0
    CHAPTER.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
