---
title: Getting started
order: 10
keywords: install, installer, launcher, start menu, shortcut, python environment, venv, pytorch, gpu, rocm, cuda, mps, first molecule, workspaces, update, check for updates, files, output folder, run folder, settings folder, project
---

This chapter takes you from installing QuantaBench to a first result: what the app is, how to install and start it,
a first molecule from SMILES to files on disk, the six workspaces, updating, and where QuantaBench keeps its files.

## What QuantaBench is

QuantaBench is an open molecular modeling workbench: a desktop app and a command line (`quantabench-cli`) that do
the same work. Give it a name, a SMILES, a structure file or a list of thousands of compounds, and it builds 3D
structures: the charge state at your pH, a conformer search, refinement with a force field, tight binding (xTB), a
semi-empirical method or a machine-learning potential (AIMNet2), optionally a DFT stage (Psi4), then Boltzmann
weights, descriptors, spectra and files for QSAR and molecular dynamics. It also sets up and runs molecular dynamics
(liquid slabs for surface tension, a molecule pulled off graphite) with LAMMPS or OpenMM. Batches are resumable and
can be split over several computers. What each method is and when to use it is the subject of the Methods guide
(Help > Methods guide...); this guide is about the app.

## Installing

One script per operating system does the whole installation, and it is safe to run again: steps that are already done
are skipped, so rerunning it is also how you repair or finish an install. You need **git** and **Python 3.12**; add
`--dry-run` (Windows: `-DryRun`) to see the steps first. The commands for Windows, macOS and Linux are in
[docs/INSTALL.md, Quick install](../../../docs/INSTALL.md#quick-install). In short, the script:

1. creates `.venv` in the repository folder and installs PyTorch first, the build that matches your computer (below);
2. installs QuantaBench into it with `pip install -e ".[all,dev]"`, so the environment runs the code of the checkout;
3. with `--with-engines` (`-WithEngines`), installs Miniforge if needed and the conda environments of the external
   programs (xtb, CREST, MOPAC, Psi4; on Windows CREST runs through WSL);
4. with `--settings-dir DIR` (`-SettingsDir`), keeps the settings in `DIR`, for example a synced folder
   ([where files live](#where-files-live));
5. makes the launchers and ends with `quantabench-cli doctor`, which lists the hardware and engines QuantaBench can
   use. Run `quantabench-cli doctor` again any time something seems missing.

[What the scripts do](../../../docs/INSTALL.md#what-the-scripts-do) has every step and option, and
[docs/ENGINES.md](../../../docs/ENGINES.md) the external programs.

## Starting QuantaBench: the launchers and the Python environments

The installer makes a **launcher** for each Python environment of the checkout (`quantabench-cli shortcuts` or Help >
Create app shortcuts... makes them again, for example after the checkout moved). A launcher starts the app without
a terminal window, with the QuantaBench icon:

- **Windows:** a Start menu entry (and one on the Desktop with `-DesktopShortcut`). Pin it to the taskbar: the
  running window groups with it.
- **macOS:** `~/Applications/QuantaBench.app` (Launchpad, Spotlight; drag it to the Dock).
- **Linux:** an entry in the application menu (`quantabench.desktop`; in WSL, WSLg also lists it in the Windows Start
  menu).

`QuantaBench.bat` and `QuantaBench.command` in the repository folder also start it (with a console window for a
moment), and so does `quantabench` in a terminal with the environment activated. The launchers point at the
checkout, so an update needs no new launcher.

**Which environment.** `.venv` is "QuantaBench"; any other `.venv-NAME` gets "QuantaBench (NAME)", except the GPU
environment `.venv-rocm` (AMD's ROCm build of PyTorch), which has no launcher: QuantaBench uses it by itself (below).
The environments differ only in their PyTorch build, which decides the device that the engines running inside
QuantaBench (AIMNet2, dxtb) can use:

| Computer | Environments | Launchers |
|---|---|---|
| Windows, the default | `.venv`: PyPI's PyTorch, the CPU build on Windows | "QuantaBench" |
| Windows with an AMD Radeon (`-Gpu rocm`) | `.venv` as above, plus the GPU environment `.venv-rocm`: AMD's ROCm PyTorch (Python 3.12) | "QuantaBench" |
| Windows or Linux with NVIDIA (`-Gpu cuda`, `--gpu cuda`) | `.venv` with NVIDIA's CUDA build | "QuantaBench" |
| macOS (Apple Silicon) | `.venv`: PyPI's PyTorch, which runs on the CPU and the Apple GPU (`mps`) | "QuantaBench" |

On the Windows workstation, start **"QuantaBench"** for everything. PyPI's CPU build has a much faster math library
than AMD's wheel for the CPU work (MMFF, the xTB engines, dxtb: a dxtb GFN1-xTB batch ran 5.7 times faster with it,
backlog PERF-1), and the **ML stages go to the GPU by themselves**: when this environment's PyTorch has no GPU
and `.venv-rocm` is there, a refinement with AIMNet2, the rank step's AIMNet2 single points and AIMNet2 frequencies
run in a helper process with `.venv-rocm`'s PyTorch on the Radeon, and the rest of the molecule stays on the CPU
(ENV-1). A GPU lane (`gpu:1x4,cpu:4x2`, or Automatic's) works the same way, with a helper of its own. AIMNet2's
refinement runs about 10 times faster on the GPU, although a whole run gains less, because embedding, MMFF and the
properties still run on the CPU. The helper starts at the first such molecule of a run (tens of seconds) and ends with
the run. It is not used while an MD run is on this computer's GPU, and Settings > Compute > GPU environment = Off (or
`build --gpu-env off`) turns it off. The molecule's notes say where each of these steps ran. The "QuantaBench (AMD
GPU)" launcher of earlier versions is gone (`quantabench-cli shortcuts` removes it). dxtb stays on the CPU unless you
turn it on (Settings > Compute; why:
[What the AMD GPU can do today](../../../docs/INSTALL.md#what-the-amd-gpu-can-do-today-windows-rocm-721)). With
NVIDIA, PyTorch calls the GPU `cuda`; on a Mac it is `mps` (no float64, so dxtb stays on the CPU there).

**The same checkout, settings and projects.** Every launcher runs the same code from the same checkout, reads the
same settings and writes to the same output folder; the window layout and key bindings are shared as well.
Help > Check for updates... updates the code once and reinstalls changed dependencies in every environment of the
checkout. You can switch launchers between runs without moving anything.

**The MD engines and the external programs do not depend on the launcher.** xtb, CREST, MOPAC and Psi4 are programs
in conda environments of their own. OpenMM runs in its own conda environment too (`qb-openmm`, from
`envs/openmm.yml`), and LAMMPS is its own program (`lmp`; on Windows the LAMMPS installer's `lmp.exe`, which has the
GPU package). QuantaBench starts them as separate processes, so OpenMM and LAMMPS reach the GPU (OpenCL, CUDA, HIP)
the same way whichever launcher you started. Settings > Engines shows where each was found on this computer and
lets you set its path; give LAMMPS its path there so every environment uses the same `lmp`.
[OpenMM, the second MD engine](../../../docs/ENGINES.md#openmm-the-second-md-engine---engine-openmm-openmm-1) has
the details.

**What the GPU labels say.** Settings > Compute > GPU, the status bar and `quantabench-cli doctor` give one line per
engine, because each reaches the GPU its own way. On the Windows workstation, started from "QuantaBench":

| Line | Example |
|---|---|
| ML potentials (PyTorch) | AMD Radeon RX 9060 XT through the GPU environment (.venv-rocm, PyTorch 2.9.1+rocm7.2.1): ML refinements run there in a helper process; PyTorch 2.15.0+cpu (a CPU build) in this environment for the rest |
| MD (OpenMM) | AMD Radeon RX 9060 XT (gfx1200) via OpenCL, FP64 yes |
| MD (LAMMPS) | AMD Radeon RX 9060 XT via the GPU package (OpenCL, mixed precision) |

The status bar sums them up: "GPU: AMD Radeon RX 9060 XT for ML potentials and MD" (with the GPU environment off:
"... for MD · ML potentials on the CPU"). `quantabench-cli doctor`'s "GPU env" line starts the helper for a moment and
says which GPU it found. The MD lines come from
this computer's machine profile: `quantabench-cli machines --refresh` records OpenMM's platforms and `machines --bench
md` LAMMPS's packages (both use the GPU for a moment, so not during an MD run); until then they say "not checked yet".
Settings > Compute's "PyTorch GPU" and "PyTorch device" are for the PyTorch engines only.

The code behind this section: `src/quantabench/launchers.py` and `src/quantabench/cli_shortcuts.py`.

## A first molecule

The first time QuantaBench starts it shows the **Calculate** workspace: the Molecules list on the left, the 2D and
3D views in the middle, the Pipeline dock on the right, and the Results and Jobs docks at the bottom.

1. **Add a molecule.** In the box at the top of the Molecules dock ("SMILES, name, or CAS"), type `CCO ethanol` and
   press Enter: a SMILES, then an optional id. A name or a CAS number works too (`caffeine`); those are looked up in
   PubChem, so they need the internet. The molecule appears in the list as not built yet.
2. **Look at it.** Select it: the 2D structure is on the left of the view, a 3D preview on the right. Drag in the 3D
   view to turn it; R resets the view while the views have the keyboard focus. Ctrl+1 to Ctrl+4 switch the mouse
   between Rotate, Select, Move and Build (the Model Kit); in Select mode, pick 2 to 4 atoms and the status bar shows
   their distance, angle or dihedral. The Appearance dock sets the style, labels, colours and hydrogens.
3. **Choose a quick calculation.** In the Pipeline dock, open **Refinement** and set *Method* to
   [MMFF94s (force field)](methods:mmff94s), then open **Conformer ranking** and set *Rank level* to *The refinement
   method (no rank step)*. That builds ethanol in seconds on any computer. The defaults (Auto) choose a better level
   for each molecule (often [AIMNet2](methods:aimnet2) or an xTB method, then a rank step) and take longer. Every
   choice has a line of explanation and a "More…" link to the Methods guide.
4. **Run it.** Press **Run all** under the Pipeline (or F5). The Review window opens first: it checks the molecules
   against the methods you chose and recommends settings
   ([docs/CHOOSING_METHODS.md](../../../docs/CHOOSING_METHODS.md)). Press **Run**. The Jobs dock shows the job and its progress; the Results dock's Log tab shows what each step did.
5. **Look at the result.** The 3D view now shows the lowest conformer. The Results dock's **Conformers** tab lists
   every conformer with its relative energy (ΔE), its Boltzmann weight and the refinement energy; select a row to
   see that conformer, or step through them with Left and Right in the views. The Analyze workspace (Alt+4) has the
   molecule's descriptors in its table.
6. **Find the files.** File > Open output folder opens the folder of the last run. Each run writes a run folder in
   the output folder, named by date, time and molecule (`2026-11-29_101500_ethanol`): a folder per molecule with the
   best structure (`ethanol.xyz`, `ethanol.extxyz`), every conformer (`ethanol_conformers.sdf`) and the full result
   (`ethanol_summary.json`), and the run's `summary.csv` and `descriptors.csv`.

For more control, **Build > New job...** (Ctrl+J) opens the job dialog: a recipe (Screen, Standard, Careful or your
own), the task (conformer distribution, optimize, single point, frequencies + thermochemistry), the level of theory,
the resources and the computer it runs on. The same build from the command line:

```
quantabench-cli build "CCO ethanol" --method mmff --rank refine
```

## The workspaces

The bar on the left switches between six workspaces (Alt+1 to Alt+6; ⌥⌘1 to ⌥⌘6 on macOS; also View > Workspace).
A workspace only arranges the docks around the shared 2D/3D view: the molecules, the selection and every panel stay
as they are, and each workspace remembers how you arranged it (View > Reset layout restores its default).

**Build** is for getting molecules in and editing them. Type SMILES, InChI, names or CAS numbers into the Molecules
box; open files with File > Open (SDF, MOL2, PDB, XYZ, ChemDraw, Marvin, CML, CIF, SMILES and InChI lists, CSV and
Excel tables, Gaussian and ORCA inputs), with import options when a file has choices; paste with Edit > Paste or drop
files on the window. The Model Kit edits the 3D structure (Build mode, Ctrl+4: elements, groups, rings, bond lengths
and angles, minimize), Build > Sketch a molecule... opens a 2D sketcher (it needs the `editor` extra:
[Optional extras](../../../docs/INSTALL.md#optional-extras)), and Appearance sets how molecules look.

**Calculate** is where molecules are built: the Pipeline dock (input, standardize and protonate, conformer search,
refinement, conformer ranking, properties, the QM (DFT) stage and export, each a section with a one-line summary),
**Run all** / **Run selected** with the Review before each run (Build > Review molecules..., F6), Build > New job...
(Ctrl+J), the Jobs dock (every run is a job in a queue: progress, log, cancel, reorder, its folder), and the Machines
dock with the computers that can take the work, their share and their processing budget. The machine monitor above
the Run buttons shows this computer's and the workers' CPU, GPU and memory while you work.

**Simulate** is molecular dynamics: a liquid slab for its surface tension, a bulk liquid for its density and heat of
vaporization, or a molecule pulled off graphite, set up step by step (system, force field, protocol, engine), checked,
run as a job and read. The run shows its result as it converges, can pause and resume, and goes on when the window is
closed. [Molecular dynamics, from a molecule to a number](35-molecular-dynamics.md) takes one liquid all the way.

**Force fields** shows the parameters such a run gets: every charge, Lennard-Jones value and torsion with its source and a
grade, a whole list at once, molecules and force fields side by side, and torsions against quantum chemistry
([Looking at force fields](37-force-fields.md)).

**Analyze** is the molecules x properties table: one row per molecule of the list and a column for each property,
with formula columns, ready-made features, columns joined from a CSV file, property models (QSAR) and export, plus a
plot of any two columns. The selected molecule's conformers, IR spectrum and surfaces (ESP-mapped density) are a
tab away.

**Library** lists the run folders under the output folder, this computer's and those synced from others, newest
first: their molecules, method and state. Open lists a folder's molecules in the Molecules dock (as File > Open run
folder... does), and Resume continues its unfinished molecules with the settings stored in it. It shows the folders
with a job table: batches of several molecules and every build in a project; a single molecule built outside a
project is in the output folder but not in this list.

## Updating

**Help > Check for updates...** fetches the newest QuantaBench from GitHub and shows what is new (the CHANGELOG
sections the new commits bring, then the commits). **Update** pulls it, reinstalls the dependencies when they changed,
in every environment of the checkout, and then offers **Restart now** or **Later**. It waits while work runs in the
window ("Update when they finish"), and refuses, saying why, when the checkout has local changes, is on another
branch or has commits of its own. Tick *Also upgrade the installed packages* to upgrade the packages too (PyTorch
stays the build you installed).

On the command line, `quantabench-cli update --check` says how far behind the checkout is and `quantabench-cli update`
updates it. Updates follow the main branch, where every merged change lands after its tests pass, not the releases.
A worker running on this computer keeps the old code until it restarts: the update offers to restart it when a
service keeps it. Details: [docs/INSTALL.md, Updating](../../../docs/INSTALL.md#updating).

## Where files live

| What | Where | Change it |
|---|---|---|
| Settings (`settings.json`) | the settings folder: `%APPDATA%\QuantaBench` on Windows, `~/Library/Application Support/QuantaBench` on macOS, `~/.config/QuantaBench` on Linux, unless you moved it | Settings > Folders > Settings folder, `quantabench-cli settings --set-dir DIR`, or the installer's `--settings-dir` |
| Results: run folders | the output folder, by default `Documents/QuantaBench/Runs` | Settings > Folders > Output folder |
| Projects | `NAME.qbproj` folders wherever you save them (File > Save project as...; it starts in the output folder) | File > New project, Open project..., Save project as... |
| Window layout and key bindings | this computer's own window settings (the registry on Windows), not `settings.json` | View > Reset layout; Settings > Controls |
| The program | the checkout (the repository folder) | Help > Check for updates... |

**Settings in a synced folder.** Point every computer at the same folder (for example in SyncThing) and they share one
`settings.json`. A git-ignored `settings_location.json` in the checkout records where it is. Some settings belong to
one computer and are stored per computer in the shared file: program paths, the parallel lanes, the run priority and
free threads, and the MD engine. Tools > Settings... (Ctrl+comma, ⌘, on macOS) edits them, and
`quantabench-cli settings` shows them.
[Settings in a synced folder](../../../docs/INSTALL.md#settings-in-a-synced-folder) has more.

**A run folder** holds a folder per molecule (its structures and `<id>_summary.json`), the run's `summary.csv` and
`descriptors.csv`, and, for a batch, its job table (`jobs.sqlite`), which makes the run resumable: Build > Resume run
folder, or `quantabench-cli build --resume RUN_DIR`. Point the output folder at a synced folder and the other
computers see the results too.

**A project** (`NAME.qbproj`) keeps a molecule list with its results and the settings they were built with:
`project.json`, `molecules.jsonl`, `runs/` (every build of the project writes its run folder there), `results/` and
`models/`. Paths inside it are relative, so a project can be moved, synced, or opened on Windows and macOS alike.

The checkout holds only code: never put data, results or settings into it.

[Files and formats](70-files-and-formats.md) has the rest: every file a run folder holds, the export formats, each
computer's own folders, and what to keep out of a synced folder.
