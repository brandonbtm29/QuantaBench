# UI plan

How QuantaBench's interface is organized and where it is going. The backlog that implements it is
`docs/dev/BACKLOG.md`.

## Principles

- **Its own app, not a clone.** Spartan, Avogadro, OVITO, Materials Studio and others are a feature
  checklist, not layouts to copy. Group commands by what the user is trying to do.
- **General-purpose:** molecular quantum chemistry and ML (geometry, conformers, properties at a chosen
  level of theory) *and* molecular dynamics (system building, force fields, running and analyzing
  simulations).
- **MD ideas come from MD tools** (LAMMPS-GUI, VMD + QwikMD, CHARMM-GUI, OpenMM-Setup, Materials Studio
  Forcite, MAPS, SAMSON, Packmol/moltemplate, OVITO), via the RES-1 survey.
- **Every long operation runs off the GUI thread, can be cancelled, and is resumable.**

## Task-oriented workspaces

A left activity bar switches workspaces. All of them share the 2D/3D viewport, the
molecule/system navigator, the playback bar and the job monitor.

1. **Build:** import (SMILES, InChI, names, CAS, CompTox tables, and files in many formats, with
   Spartan-style import options: UI-4), a 2D sketcher (an embedded open-source editor, Ketcher or
   Schrödinger's Sketcher: UI-6), a 3D model kit (element, then geometry; metals with coordination
   geometries; groups, rings, PFAS fragments, geometry tools, minimize: UI-7), one undo/redo history for 2D and 3D, isomer/tautomer
   generation, surfaces/slabs/boxes/packing.
2. **Calculate (molecular):** one job dialog built around a *level of theory* and a *task* (see below).
   Presets plus an Advanced section. Conformer distributions, frequencies, constraints/scans,
   transition states.
3. **Simulate (MD):** system → force field → protocol (minimize / equilibrate NVT/NPT / production /
   steered / annealing) → engine (OpenMM, LAMMPS) and resources → live telemetry (T, E, P, pull
   force) → trajectory. The design, from the MD front-end survey (RES-1), is
   [SIMULATE_DESIGN.md](SIMULATE_DESIGN.md) (approved by Brandon on 2026-11-23). SIM-1 PR 1 runs MD folders as
   jobs (segments, pause, resume, live ns/day and ETA in the Jobs dock; Simulate > Run MD folder...); PR 2 is the
   panel: a six-step stepper in the Simulate dock (system, force field, protocol, engine, review and write, runs)
   for a liquid slab, with the Surface builder for a molecule on a surface.
4. **Analyze:** spreadsheet (molecules × properties) with formula columns and plots; spectra (IR, with
   experimental overlay; clicking a peak animates the mode); surfaces (ESP-colored SAS first, orbitals
   later); trajectory analysis (RDF, MSD, density profiles, work/PMF); overlay/align.
5. **Library:** project database of results, substructure search, previous runs and resumable batches.
6. **Force Fields** (the reading side is built, see [FORCE_FIELD_WORKSPACE.md](FORCE_FIELD_WORKSPACE.md); fitting and validation are
   planned, BACKLOG FF-PIPE; Brandon, 2026-11-28): develop and tune force fields as a pipeline:
   training set with target data, starting parameters and charges, QM targets, the MD runs of each iteration,
   objective and optimizer, held-out validation, then a versioned force field that Simulate offers like the shipped
   ones. Simulate keeps the per-molecule step (typing and charges for one molecule).

**The molecule navigator holds any number of molecules** (SCALE-1, done 2026-11-05). Spartan keeps every
molecule of a document rendered in memory, which cut the 14,000-molecule PFAS QSAR set into 200-molecule
documents. QuantaBench's Molecules dock is a virtualized table (`gui.molecule_list`): one light row per
molecule (input order, status, id, conformers, best energy, name, method, formula), sortable by any
column, with a search box (id, name, SMILES, formula) and a status filter. Only the selected molecule and
the last 12 viewed keep their full result in memory; the others are read from their run-folder folder
when selected, off the GUI thread. A batch's finished molecules become rows, not results kept in memory.
**File > Open run folder...** lists a run folder (finished or partial) from its job table, and
**Build > Resume run folder** continues its unfinished molecules with the folder's stored settings. The
Library workspace and the project document (UI-2) build on this.

**The shell is in (UI-1, 2026-11-12):** `gui.workspaces` defines each workspace as a set of docks per area
(the first of a tab group in front) and keeps the user's arrangement per workspace (`saveState`, in the
window settings). The panels are the same objects in every workspace, so a new workspace or a new panel is a
line in `WORKSPACES` plus a dock with an object name. Today's mapping: Build = molecules + Appearance;
Calculate = pipeline, Machines, Appearance; Simulate = the Simulate panel's stepper (SIM-1 PR 2), the Surface builder and Run MD folder (the Jobs dock below);
Force fields (2026-12-29) = the Force field dock and, below, the Parameters tables; Analyze =
the Table and Plot (UI-3) in front, surfaces, Appearance, the conformer table and spectra behind their tabs;
Library = run folders under the output folder.

**The spreadsheet is in (UI-3, 2026-11-12):** Analyze's Table dock is the molecules x properties sheet over the
Molecules dock's rows (descriptors from results in memory or a run folder's CSVs), with formula columns (an `ast`
whitelist evaluated with NumPy, never `eval`) and a fit helper for formulas with parameters such as the quantum
parachor; the Plot dock scatters two of its columns. A column whose name is not an identifier is referenced by an
alias the column chooser shows. The column choices and formula columns live in the window settings, and with a
project open also in the project (UI-2).

**Projects are in (UI-2, 2026-11-13):** a `<name>.qbproj` folder with `project.json` (build settings, the table's
state, workspace, selected molecule), `molecules.jsonl` (light rows and inputs), `runs/` and `results/`; File > New /
Open / Open recent / Save / Save as / Close project, the title's unsaved mark and question, resume. The feature builder
(DESC-3) adds the table's Features menu, Join... and the Plot's 1:1 view. The playback bar steps through molecules too.
Model... (QSAR-4) fits cross-validated property models on the table's columns and joins their predictions back.

**Less crowded (UI-8, 2026-11-14):** the Pipeline dock's stages are collapsible sections with one-line summaries,
the method notes sit behind ⓘ pop-outs, a molecule's details and notes fold, the Table toolbar has four menus, and any
panel pops out into a window of its own (View > Pop out panel; Dock all panels brings them back).
**UI-8b (2026-11-16)** applies the same to more of the window:
- the Surfaces panel (Surface / Color / Descriptors) and the Spectra panel (a Spectrum menu, Normal modes folding),
  and Settings > Compute (sections with summaries), with the long explanations behind ⓘ;
- every dock's title bar has ⧉ (pop out and back) and ✕;
- the Results dock shrinks to one row for a molecule with one conformer (View > Fold Results for one conformer).

**Keyboard controls (UI-9, 2026-11-22):** every shortcut is a named action in one registry (`gui.keymap`), and
**Settings > Controls** chooses a keymap and rebinds keys. Brandon (2026-11-22): "be careful about copying Spartan too
closely for IP reasons... There are a couple of layouts (QuantaBench, others from other software, Spartan) with the
option to reset to the default QuantaBench or rebind keys." The default keymap follows the platforms' standard keys
and QuantaBench's own logic (Ctrl+digit mouse modes, Alt+digit workspaces, plain keys only in the structure views:
arrows step conformers and molecules); the Avogadro 2, VMD and Spartan keymaps come from their public documentation.
Keymaps are per computer (macOS and Windows modifiers differ), with export and import. docs/CONTROLS.md.

**Help > Search (UI-10, 2026-11-29):** Brandon: "One thing I really like about Mac apps, is that on the Help tab, it's
possible to search settings. Can we add something similar to the Windows/Linux versions?" On Windows and Linux the
Help menu starts with a search field; on every system Help > Search menus and settings... (Ctrl+Shift+P, ⇧⌘P; a
named action, so Settings > Controls rebinds it) opens a search window with the results as you type. It finds what
macOS's own Help search finds (menu commands, with their path and key, greyed when disabled) and what it cannot:
every Settings page, section and field (Enter opens Settings there, the field focused and highlighted for a moment),
the key bindings (Enter opens Settings > Controls at the action) and the Methods guide's entries. The Settings index
is read from the dialog itself, so a new setting is found without a list to keep; a test fails on a field with no
label. macOS keeps its native Help search above the item. `gui/help_search.py`.

**A 13-inch screen (UI-14, 2026-12-30):** Brandon agreed that the bars shrink, and that only what can't get smaller scrolls. Rows of
buttons wrap, the playback bar moves its rarer controls into a ⋯ menu, long parts scroll inside their dock, and the default
arrangement gives the view its width first. View > Names under the workspace icons is on; off, the activity bar shows icons only.
`gui/fit.py`; a test holds the smallest window of every workspace.

**Shared chrome:**
- A playback bar for conformers, molecules and trajectory frames.
- A status bar with counts, point group, CPU threads, GPU and VRAM.
- A properties inspector: click an atom or bond to see its details.
- One **Appearance** panel for style, labels, colors, hydrogens, H-bonds and R/S labels.

## Structure input (plan 2026-11-07)

Three ways in, all ending in the same `chem.inputs.MoleculeInput` so the CLI and the GUI agree:

- **Text and files (UI-4).** The Molecules box takes SMILES, InChI, InChIKey, names and CAS. File > Open
  reads SDF/MOL, MOL2, PDB, XYZ, SMILES and InChI lists, tables, ChemDraw CDX/CDXML, Marvin MRV, CML, CIF
  and Gaussian/ORCA inputs, and anything else Open Babel reads when the user has it installed. An Import
  Options dialog modeled on Spartan's (2D → 3D, grow hydrogens, post SD fields to the table, filters for
  water, HCl and counter-ions, atom label order) is shown when a file has choices. Ctrl+V pastes from
  ChemDraw, other editors, spreadsheets and text (through the same Import Options); Copy as SMILES, canonical
  SMILES, InChI, InChIKey, MOL/SDF, XYZ or CDXML goes back (Edit menu and the molecule list's right-click menu);
  files and folders can be dropped on the window or the list.
- **2D sketcher (UI-6).** A mature open-source editor embedded in a dock (QtWebEngine): Schrödinger's
  Sketcher (BSD-3, RDKit-based), Brandon's choice on 2026-11-07 (Ketcher was the other candidate). It
  hands a MOL block to the pipeline; the 3D view follows. Writing a ChemDraw-class editor from scratch is
  years of work and not the goal.
- **3D model kit (UI-7).** Built into the PyVista view: pick an element, then its geometry (or a group,
  ring or PFAS fragment), and click a free valence to attach it; set bond
  lengths, angles and dihedrals; minimize with MMFF. Every edit is an undoable command on one edit model
  shared with the sketcher. Built 2026-11-22: the 3D view's Build mode (Ctrl+4) and the Model Kit dock in
  the Build workspace, with Edit > Undo / Redo (`docs/dev/MODEL_KIT_GUI.md`).

## Job model: level of theory × task × resources

- **Level of theory**, by family:
  - force field (MMFF94s, UFF; OpenFF/GAFF2/OPLS for MD)
  - tight binding (GFN1/GFN2-xTB via dxtb, tblite or the xtb program; GFN-FF)
  - semi-empirical (PM7, PM6-D3H4X via MOPAC)
  - ML potential (AIMNet2; UMA/OMol25, MACE-OFF, AceFF later)
  - DFT/HF (Psi4 QM stage today: functional + basis; PySCF later for NMR and GPU DFT)
- **Settings:** solvent and charge/multiplicity where supported.
- **Molecular tasks:** single point, optimize, conformer distribution, frequencies + thermochemistry,
  scan, transition state, properties.
- **MD tasks:** minimize, NVT/NPT, production, steered MD, annealing; engine, timestep, length,
  temperature/pressure, force field.
- **Recipes:** saved multi-level protocols such as "Screen: MMFF conformers → GFN2 → AIMNet2 → DFT
  single point". A recipe is a generalization of today's pipeline.
- **In the app since 2026-11-15 (UI-5):** Build > New job... (Ctrl+J) and the Jobs dock.
  - **Job dialog** (`gui.job_dialog`, `chem.recipes`), four pages:
    - Job: the name, the molecules, a recipe, the task;
    - Level of theory: by family, with the solvent, charge and multiplicity, conformers, the rank step and DFT;
    - Resources: Run on, threads, priority, GPU, memory, the time limit;
    - Review: ADV-1's review of the molecules for this job, Apply and the presets acting on the dialog.
  - **Recipes:** Screen, Standard and Careful are built in; the user's own are kept in the settings.
  - **Tasks:** conformer distribution, optimize, single point, frequencies + thermochemistry; scan later.
  - **Queue and Jobs dock** (`gui.job_queue`, `gui.job_monitor`): every build is a job, one at a time in order.
    The dock shows each job's status, progress and log; it can cancel, reorder and open a job's folder, and shows
    what the running job uses next to this computer's live load. Every job submitted (Run, the job dialog, Resume
    run folder, Run MD folder) brings the dock into view in any workspace, and it stays open (2026-11-30).
  - **Run on** (2026-11-16, UI-5b / DIST-3): this computer, Auto (the fastest machine for the method per job it already
    has), or a reachable worker. A job on a worker is sent there at once as one share and followed in the Jobs dock
    (machine, state, molecule, log; Cancel goes there). Its results come back through the synced output folder,
    else the worker's archive, into the Molecules list.
- **Progress bars and ETAs for every kind of job (JOBS-PROGRESS-1, 2026-11-30).** Brandon (2026-11-30) approved:
  real bars in the Jobs dock for every job kind, ETAs from data already recorded, runs started outside the app shown
  read-only, one shared progress file, and optional notifications and per-machine bars.
  - **One record** (`job_progress`): `progress.json` in a run folder (MD, batches, `batch run`), `progress.<kind>.json`
    beside another job's (the frame rerun, `md test-area`), and this computer's log folder for benchmarks. Fields:
    state, stage, done/total/unit, rate, ETA (text and how it was made), started/updated/heartbeat, pid/host, stages,
    the molecules running now. Atomic writes, at most every 2 s, a heartbeat every minute.
  - **ETAs:** MD: ns/day over the last minutes (the supervisor's); batches: the molecules finished in this call,
    weighted by the CREST cost model (SCHED-2) when every molecule runs CREST, with the run folder's earlier throughput
    (TELEM's `telemetry_runs`) as a rough prior; frames and benchmark variants: the rate over the last minutes.
    "estimating..." until there is enough data; a rough one is marked "~" and rounded coarser.
  - **The Jobs dock:** a bar per job with its rate and ETA; an MD job's stages (bulk, the slab's settle time and
    production) and a build's running molecules (with the CREST time the cost model expects) as rows under it; a
    compact bar in the status bar. **Runs started outside the window** (read-only; Open folder only): CLI chains,
    WMI-started runs and the other machine's worker jobs, found in the output folder and through `GET /v1/jobs`, with
    running / stalled (no heartbeat for 5 min) / stopped (its process is gone) / done / failed and the reason.
  - **Options** (the dock's Options menu and Tools > Settings > Jobs, `Settings.jobs`): desktop notification when a job
    ends or fails, or an outside run stalls (JOBS-PROGRESS-2; on where the system has a tray), the outside runs (on;
    an ended one listed 24 h, set on the Settings page), a progress bar per machine in the Machines dock (off).
- **Resources per job:** CPU threads, GPU on/off/device, memory cap, and the machine: this one, a
  worker such as the Windows workstation or the MacBook, or auto (DIST-3 in the backlog, PLATFORMS.md). Jobs run in a queue shown in the
  job monitor and can be resumed.
- **The review before submitting (ADV-1, in the app since 2026-11-09).** Brandon (2026-11-09): "a review checking what
  types of atoms and groups are present in the molecules about to be submitted, and which makes recommendations of
  which models to choose from... I didn't know how to choose models or what they were intended to correct."
  - Today it is the Review window (`gui.review_panel`), opened by Run (Build > Review before each run turns that
    off), by Review... next to the Run buttons and by Build > Review molecules... (F6). It never blocks: Run anyway
    starts the run, Cancel run drops it.
  - It shows the batch profile (counts with click-through to the molecules), the methods that can take the batch,
    where each step runs, the findings with icons, Apply (sets the finding's settings in the pipeline pages) and
    Explain (the methods guide at the entry), and the Fast screen / Recommended / Careful presets with estimated
    times.
  - In UI-5's job dialog it becomes the dialog's last page before Submit: the same `chem.advisor.Review`, its
    presets next to the recipes, Apply acting on the dialog's level of theory. The CLI has it as
    `quantabench-cli review` and the header `build` prints.
  - User guide: docs/CHOOSING_METHODS.md.

## Job monitor: live machine metrics (MON-1, 2026-11-09)

Brandon (2026-11-09): "during the submit job page, we could monitor other PC metrics like what the current actual
thread speed is and the temperature of the PC."

- **Today: the machine monitor strip** (`gui.machine_monitor`), in the Pipeline dock just above Run all / Run
  selected / Cancel, so it is in view while a run is set up and while it runs. A "Machine monitor" header folds it
  to one summary line (remembered per machine). One block per machine, this computer first, then every worker that
  answers `GET /v1/sensors` (the MacBook's `quantabench-cli worker`):
  - **CPU** utilization, effective clock (average and the fastest core, as Task Manager's "Speed"), temperature and
    package power;
  - **GPU** utilization, temperature and VRAM used / total (the line is hidden on machines without GPU sensors);
  - **RAM** used / total and percent;
  - sparklines of the last 10 minutes: utilization and temperature for CPU and GPU, RAM percent.
- **Colours:** temperatures amber from 80 °C and red from 90 °C; RAM and VRAM amber from 85 % and red from 95 %; the
  clock amber when the CPU runs below 80 % of its base clock at >= 50 % load (likely throttling). Units always shown
  (%, GHz/MHz, °C, W, GB).
- **Tooltips** say where each number comes from (Windows performance counters, LibreHardwareMonitor, macmon,
  sysfs) and why a missing one is missing; a grey note next to the machine's name says how to get temperatures
  ("brew install macmon", "turn on LibreHardwareMonitor's web server").
- **Never blocks the window:** this computer is sampled by a `sensors.Monitor` thread and the workers by one polling
  thread (every 5 s, 2.5 s timeout; unreachable workers again after a minute, older ones without sensors after ten);
  a QTimer only copies their latest samples. Both stop while the strip is hidden and when the window closes.
- The Machines dock's worker status also shows each worker's latest CPU load, clock and temperature (from
  `/v1/info`).
- **With UI-5's Jobs dock (2026-11-15):** a line under the job list mirrors this computer's CPU, GPU and RAM from the
  strip's monitor, next to the running job's threads, GPU and priority. **Later:** per-job markers on the sparklines
  (when a stage or molecule started), the run's own CPU share (the run timings' `own_cpu_percent`) against the
  machine's, and a throttling banner from `timings`' rule while a run is going.

## Machines dock: split, budget and pause per machine (DIST-7, 2026-11-11)

Brandon (2026-11-11): "how we balance the machine split and also how many processors / much processing is used ...
include a pause button on a machine and the work is redistributed?"

- **Today** (`gui.machines_panel`): one row per machine (this computer first, then the registry and the workers
  that answer).
  - **Status:** idle, busy, `paused (drain)` or `paused (now)`, "waiting for its grid client after a wake". A worker
    that does not answer shows what its status file last said: `unreachable, paused (last said)`.
  - **Split:** *Auto (measured speed)*, *Manual weight* with a weight box (1 = an average Auto machine) or *Off*.
    This is what `grid build --weights auto` uses, saved per machine at once.
  - **Share:** the molecules of the current molecule list it would get, e.g. "28 of 40 (70 %)". It needs an
    explicit method; Auto uses the last grid of the same protocol, else the benchmark.
  - **Run:** a Pause / Resume button for all the work of that computer: its worker, its MD queue and its campaigns
    (PAUSE-1, 2026-12-29). It works for a computer that does not answer too, because it writes the synced pause file.
    The arrow has *Pause now*, which stops what runs at its next checkpoint, and *Pause its molecule jobs only*, the
    worker's own pause of DIST-7 (this computer: its pause file, which a grid build's local share and this window's
    own batch follow too; another: its worker's `POST /v1/pause`). **Pause every computer** is above the table.
  - The same two are in Tools > Pause work, and while one holds the status bar has a button that lifts it.
  - Hardware, throughput (benchmark) and profile age, as before. The MD column (MD-BENCH-1) ends in "older
    benchmark (version N)" when a newer QuantaBench changed the MD benchmark (MD-BENCH-3).
- **A changed MD benchmark** (MD-BENCH-3, 2026-11-23; Brandon: "just ask the user if they would like to rerun the
  new benchmark if a future release changes the benchmarking process"): a notice above the table says that this
  computer's MD numbers come from an older benchmark version and asks whether to run it again, with **Run MD
  benchmark** and **Not now**. No dialog; the status bar mentions it once at start. Nothing re-runs it on its own
  (docs/WORKERS.md, "The MD benchmark").
  - Brandon (2026-11-24) on the two follow-ups: **Not now** is remembered per machine for that benchmark version
    (`md_bench_not_now`), so the notice returns only when a later release changes the benchmark again; the **Run MD
    benchmark** button under the table runs it any time, on the selected machine (this computer, or another through
    its worker).
  - Other machines: after Check workers, each worker that reports an older MD benchmark (`/v1/info` `md_bench`) gets
    a notice of its own under this computer's, with **Run on <machine>** (`POST /v1/bench`; its worker refuses while it
    runs a job or is paused, and the note says why) and **Not now**. A worker from before MD-BENCH-3 reports nothing;
    its MD cell's tooltip has the command to run there.
- **Processing budget** box under the table, for the selected machine: run priority (default, normal, low,
  background), free threads, a *Max CPU* percent that sets the free threads from its thread count, its lane spec,
  and *Pause its worker while it runs on battery* (on by default). "Save for this machine" writes only that
  machine's entries (a fresh read and write), and says when they apply: the priority at once to running lanes, lanes
  and free threads with the next job.
- **Done (UI-5b):** the job dialog's Run on sends a job to a worker. **Later:** the job monitor shows each share's
  moves (paused, away, work sharing) next to the sparklines. A tray icon on the laptop with Pause / Resume would save
  opening the app.

## Priorities

- **Tier 1:** app shell (UI-1), project document (UI-2), spreadsheet/plots/formulas (UI-3), structure
  input: import formats and options (UI-4), 2D sketcher (UI-6) and 3D model kit (UI-7), job dialog +
  monitor (UI-5), Simulate design (RES-1) then v1.
- **Tier 2:** properties inspector, align/overlay, trajectory player synced with telemetry plots.
  (Done 2026-11-01: the Surfaces panel with ESP-mapped density and vdW/SAS surfaces, and the Spectra
  panel with experimental overlay and mode animation; both are docks that UI-1 will place into the
  Analyze workspace. The pipeline dock gained Conformer search (CREST), Solvent and QM (DFT) pages.)
- **Tier 3:** constraints/scans/TS, isomer/tautomer enumeration (branched vs linear PFAS),
  substructure search, force-field assignment for full bonded MD.
- **De-prioritized:** protein ribbons/Ramachandran, NOE/pharmacophore points, NMR entry dialogs.
