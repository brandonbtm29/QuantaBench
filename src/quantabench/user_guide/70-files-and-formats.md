---
title: Files and formats
order: 70
keywords: file, files, format, formats, open, import, export, run folder, summary.csv, descriptors.csv, jobs.sqlite, SDF, XYZ, extxyz, LAMMPS data, CSV, Excel, Spartan, cclib, project, qbproj, batch, grid, MD folder, settings folder, cache, units, SyncThing
---

# Files and formats

QuantaBench keeps everything in plain files: CSV tables, SDF and XYZ structures, JSON records and one small SQLite
job table per batch. None of them needs QuantaBench to open it, so a notebook, Excel or another program can read the
results. This chapter covers:

- what QuantaBench reads: molecule files, lists and tables, other programs' outputs, spectra;
- the run folder a build writes, its tables and each molecule's files;
- the export formats;
- the folders of batches, phases, grids and workers;
- MD run folders;
- projects;
- the folders that belong to one computer: settings, logs, caches, the worker's state, the scratch folder;
- keeping results in a synced folder, and the units in the files.

Where these folders are by default, and how to move them, is also in
[Getting started](10-getting-started.md#where-files-live); which file to look at when something fails is in
[Troubleshooting](60-troubleshooting.md#logs-run-folders-and-what-to-send).

## What QuantaBench reads

### Molecules: File > Open..., Paste and drag and drop

**File > Open...** (Ctrl+O), a drop onto the window and `quantabench-cli build --file FILE` read the same files.

| Kind | Extensions | How it is read |
|---|---|---|
| Lists | `.smi`, `.smiles`, `.txt`, `.inchi` | one molecule per line: a SMILES or an InChI, optionally followed by an id; an InChIKey or a name is looked up on PubChem. Empty lines and lines starting with `#` are skipped, and so is a line that cannot be read (the log says which) |
| Tables | `.csv`, `.xlsx`, `.xlsm` (`.xls` when the `xlrd` package is installed) | one molecule per row, from a SMILES column (below). The other columns stay with the molecule and can be posted into the results |
| Structure files | `.sdf`, `.sd`, `.mol`, `.xyz`, `.pdb`, `.mol2`, `.mrv` (Marvin), `.cdx` and `.cdxml` (ChemDraw), `.cml`, `.cif`, `.gjf` and `.com` (Gaussian inputs), `.inp` (ORCA inputs) | every record of the file, with its coordinates, hydrogens and charges. Formats without bonds (XYZ, CIF, Gaussian and ORCA inputs) get them from RDKit's bond perception, with the charge a Gaussian or ORCA input states |
| Anything else | any extension | converted to SDF by Open Babel when you have it (Settings > Engines > Open Babel), then read as SDF |

When a file has choices (2D drawings to turn into 3D, missing hydrogens, repeated structures, fields to post), the
**import options** dialog asks once; Tools > Settings > Import keeps the answers, and on the command line the
`--keep-coords`, `--grow-h`, `--convert-2d`, `--same-structures` and `--post-fields` options set them.

**Tables.** The SMILES column is found by its name, ignoring letter case: `smiles`, `qsar_ready_smiles`,
`ms_ready_smiles`, `canonical_smiles` or `isomeric_smiles`. A row whose first choice is empty, or does not parse,
falls back to the next of those columns that has a structure, and the log counts such rows. The id comes from a
column named `dtxsid`, `id`, `name`, `compound`, `preferred_name`, `cas` or `casrn`; without one, from the file name
and the row number. Exports of the EPA CompTox Chemicals Dashboard are read as they are. The Pipeline dock's SMILES
column, ID column, sheet and SMILES preference fields (`--smiles-col`, `--id-col`, `--sheet` and `--smiles-pref` on
the command line) name other columns, another Excel sheet, or prefer the QSAR-ready or MS-ready SMILES.

**SD files.** The id is the SD property you name (`--id-col CAS_RN`), else a `DTXSID` or `ID` property, else the
title line, else the file name and the record number. Records RDKit cannot read are skipped and listed with their
number and the reason.

**Paste** (Ctrl+V) and **Edit > Copy as** work with the clipboard: Paste takes ChemDraw (CDX, CDXML), MOL and SD
blocks, Marvin, XYZ, cells copied from a spreadsheet (with a SMILES column), file names, and lines of SMILES, InChI,
InChIKeys, names and CAS numbers. Copy as gives SMILES, canonical SMILES, InChI, InChIKey, MOL/SDF, XYZ or CDXML.

**Ids** name each molecule's folder and its row in every table, so QuantaBench makes them safe as folder names and
unique. Ids are compared ignoring letter case, because Windows and macOS file systems do: two different structures
with the same id become `id` and `id_2`, and an exact repeat (the same id and structure) is dropped. Reading the same
list again gives the same ids, which is what lets a run folder be resumed.

### Other programs' results: File > Import calculation output...

**File > Import calculation output...** and `quantabench-cli import FILE ...` read:

- **Output files** of Gaussian, ORCA, Psi4, Q-Chem, GAMESS, NWChem, xtb, MOPAC, Turbomole and the other programs
  [cclib](https://cclib.github.io/) reads (`.log`, `.out`, `.dat`, `.output`, `.lis`): the last geometry, the
  energies, charges, dipole, frequencies, IR intensities and normal modes. Each file becomes a built molecule in the
  window; on the command line it is written out in the export formats (XYZ, SDF, extended XYZ and the IR spectrum
  by default; `--formats`).
- **Spartan documents** (`.spartan`): any number of them become one table with a row per molecule and document
  (`--table`, default `spartan.csv`), keyed by the molecule label; `--sdf` also writes every geometry to one SDF a
  QuantaBench run can start from, and `--wide` a QSAR table with one row per label and each level of theory's best
  result as prefixed columns. [Spartan documents](../../../docs/ENGINES.md#spartan-documents-spartan) has the details.

File > Open... passes `.log`, `.out` and `.spartan` files on to the import by itself.

### Spectra and tables to join

- **Experimental IR spectra**: the Spectra panel's **Load experimental...** overlays a CSV, TSV or
  whitespace-separated table (x, y) or a JCAMP-DX file (4.24 or 5.x, compressed or not). Transmittance becomes
  absorbance, and micrometres or nanometres become wavenumbers (cm⁻¹).
- **Columns from another table**: the Analyze table's join reads a CSV, TSV or text table and matches its rows to
  the molecules by the id column you pick, for example measured values to model.

## What a build writes: the run folder

Every build that writes files makes a **run folder** in the output folder (Settings > Folders > Output folder):
`<YYYY-MM-DD_HHMMSS>_<label>`, where the label is the molecule's id for one molecule and `batch_<N>` for a list. A
build of a project writes into the project's `runs/` folder instead, and `--run-dir DIR` names the folder yourself.
**File > Open run folder...** (Ctrl+Shift+R) lists a run folder's molecules, finished or not, and the **Library**
workspace lists the run folders under the output folder, newest first.

| File | What it holds |
|---|---|
| `summary.csv` | one row per molecule: what was built, how, and how it went (below) |
| `descriptors.csv` | one row per molecule that has descriptors: the id, the structure keys, then the descriptors |
| `jobs.sqlite` | the job table of a batch: the settings, every molecule's input and status, each finished molecule's result, and the timings of every step (`quantabench-cli timings`). It is what makes the folder resumable (Build > Resume run folder, `build --resume DIR`) |
| `jobs.lock` | while a batch runs: the computer and process working on the folder (removed at the end) |
| `progress.json` | while a batch runs: how far it is, which the Jobs dock and `python -m quantabench.job_progress DIR` read |
| `<id>/` | one folder per molecule that finished (below) |

`quantabench-cli build` of one molecule without `--run-dir` writes the molecule's folder and the tables, but no job
table. The tables of a batch are rebuilt from its job table at the end, so a resumed batch still has complete tables,
and `quantabench-cli status DIR` reads the job table of a batch that is still running.

### summary.csv

| Columns | What they say |
|---|---|
| `id`, `name` | the molecule's id and name |
| `status`, `error`, `notes` | `ok`, `failed` or `cancelled`; the error of a failed molecule; every note of the run (a fallback taken, a step skipped), separated by vertical bars |
| `input_smiles`, `smiles`, `inchikey`, `canonical_smiles`, `input_inchikey` | the structure as given and as built (after desalting, neutralization and protonation), with the keys to join other tables on |
| `input_charge`, `charge`, `multiplicity`, `removed_fragments` | the charge as drawn and as built, the spin multiplicity, the fragments removed |
| `method`, `forcefield`, `device` | the refinement method, the force field of the conformer search, CPU or GPU |
| `phase`, `solvent`, `solvation_model`, `phase_notes` | gas or solvent, and which steps used which solvent model |
| `conformer_search`, `conformer_fallback`, `n_embedded`, `n_conformers` | how the conformers were found, whether a fallback was used, how many were embedded and kept |
| `best_energy_eV`, `best_converged`, `dipole_debye` | the best conformer's energy (eV), whether its optimization converged, its dipole (D) |
| `qm_method`, `qm_energy_eV` | the QM step's level and energy, when it ran |
| `rank_method`, `rank_level`, `rank_energy_eV`, `rank_pick_changed`, `rank_n_pool` | the rank step: the method asked for and the level used, the best conformer's energy at that level, whether it picked another conformer than the refinement, and how many it ranked |
| `seconds` | the time the molecule took |
| `counterion_of` | on a counter-ion's row: the records it came from |
| the posted fields | columns of the input table or SD properties you chose to post on import; a name that is already one of the columns above gets a `file_` prefix |

### descriptors.csv

`descriptors.csv` starts with `id`, `inchikey`, `canonical_smiles` and `input_inchikey`, so it can be joined to other
tables on its own, then has one column per descriptor: graph descriptors, 3D descriptors of the best conformer and
Boltzmann averages over the ensemble, xTB properties, the density and polarizability estimates, and, after a frequency
run, `vib_*`. [Output layout](../../../docs/ARCHITECTURE.md#output-layout) lists them by group. The projected areas
(`proj_area_min_A2`, `_max_`, `_mean_`, `_axis1_` to `_axis3_`, each `_best` and `_boltz`) are the molecule's van der
Waals shadow on a plane in Å²; `quantabench-cli monolayer --run RUN_DIR` turns them into areas per molecule and Γmax.

### A molecule's folder

Each molecule that finished has a folder named by its id, `<id>/`:

| File | What it holds |
|---|---|
| `<id>.xyz` | the best conformer; its comment line holds the name, method, energy, charge and SMILES |
| `<id>_conformers.sdf` | every kept conformer, best first, with SD properties: `QB_Rank`, `QB_Method`, `QB_Energy_eV`, `QB_RelEnergy_kcal`, `QB_BoltzmannWeight`, `QB_Converged`, and after a rank step `QB_RankLevel`, `QB_RankEnergy_eV` and `QB_RefineRelEnergy_kcal` |
| `<id>.extxyz` | the best conformer with its per-atom charges, energy, method, total charge and SMILES |
| `<id>_summary.json` | everything about the molecule: its input, every conformer, the descriptors, notes, timings, and the frequencies and QM results when they ran. File > Open run folder... reads the results back from it and from the conformers' SDF |
| `<id>_ir.csv`, `<id>_modes.csv`, `<id>_freq.xyz` | after frequencies: the IR spectrum (Lorentzian, 20 cm⁻¹ wide, unscaled frequencies), the modes (frequency, IR intensity, reduced mass, force constant), and the re-optimized geometry they belong to |
| `<id>_qm_<label>.<ext>` | the QM step's files: `log` (Psi4's output), the `density` and `esp` cube files when they are kept, and `geometry` (the QM-optimized conformers, lowest first) after a QM optimization |
| `<id>_esp_profile.csv` | the distribution of the electrostatic potential on the density surface, when the QM step computed it |
| more structures | the other export formats you ticked (next section) |

## Export formats

The Pipeline dock's **Export** section chooses the formats every build writes into each molecule's folder;
**File > Export...** (Ctrl+E) writes the selected molecule in those formats into a folder you choose, and
`--formats` sets them on the command line (`build --formats xyz,sdf,lammps`). Without a choice a build writes `xyz`,
`sdf` and `extxyz`.

| Format | File | What it holds |
|---|---|---|
| `xyz` | `<id>.xyz` | the best conformer |
| `xyz-all` | `<id>_conformers.xyz` | every conformer as frames of one extended XYZ file, each with its rank, energy, relative energy and weight |
| `extxyz` | `<id>.extxyz` | the best conformer with its charges |
| `sdf` | `<id>_conformers.sdf` | every conformer with its energies and weights |
| `pdb` | `<id>.pdb` | the best conformer |
| `mol` | `<id>.mol` | the best conformer, as an MDL molfile |
| `lammps` | `<id>.lammps.data` | the best conformer as a LAMMPS data file: `atom_style charge`, `real` units, the molecule centred in a box with 10 Å of space on every side |
| `spectrum` | `<id>_ir.csv`, `<id>_modes.csv`, `<id>_freq.xyz` | the IR spectrum, the table of modes and the geometry they belong to, when frequencies were computed |

The **Analyze** table's **Export** button writes the rows and columns it shows as a CSV file (UTF-8) or, with the
`openpyxl` package, an Excel workbook.

## Batches, phases, grids and workers

**Phases** (`build --phases gas,water --run-dir DIR`): one ordinary run folder per phase, `DIR/gas` and `DIR/water`,
each resumable on its own, and `DIR/paired.csv` with one row per molecule: the identity columns, `pair_status`,
`dG_solv_kcal` and the other solvation energies, then `gas_*`, `water_*` and `delta_*` (water minus gas) for every
column of the two phases' tables. `quantabench-cli pair DIR` writes it again;
[Phases](../../../docs/ENGINES.md#phases-the-same-input-in-the-gas-phase-and-in-water) says what each column means.

**A batch** (`quantabench-cli batch run`) gets a folder of its own with `batch.json` (its settings, inputs, start and
end), `log.txt` (its own lines, with times), `progress.json`, `grid_<phase>_rN.log` (the grid's output of each
attempt), and at the end `paired.csv` and `report.md` (what ran where and how long it took). Each phase has a folder
with `phase.json` (its attempts), `todo_rN.csv` (the molecules of attempt N) and `partial_<run folder>` (what other
computers had finished, copied in). `quantabench-cli batch status DIR` sums it up.

**A grid** (`quantabench-cli grid build`) is recorded in
`<output folder>/<YYYY-MM-DD_HHMMSS>_grid_<label>/grid.json` (the computers, their job ids and run folders), and the
merged `summary.csv` and `descriptors.csv` are written next to it. Each computer's share runs in a run folder of its
own, `<YYYY-MM-DD_HHMMSS>_<label>_<computer>`, in that computer's output folder; a molecule finished on two computers
is merged once, from the first to finish. `quantabench-cli merge OUT DIR1 DIR2 ...` combines the tables of any run
folders (one row per id: an `ok` row wins over a failed one).

**A worker's run folder** also holds `worker.json` (the job, the worker's environment and the final tables) and
`worker.log` (the job's log). [Your computers](40-your-computers.md) covers workers and grids.

## MD run folders

`quantabench-cli md liquid-slab --out DIR` writes a folder for LAMMPS, which the plain `lmp` program can run without
Python, or for OpenMM (`--engine`; the default is Settings > Engines > MD engine), and `md run DIR` runs it. The units
are LAMMPS' `real` units: Å, fs, kcal/mol, g/mol, e and atm.

| When | Files |
|---|---|
| Written by `md liquid-slab` | `system.data` (the packed bulk box), `ff.params` (every force-field coefficient), `in.bulk`, `in.slab` and `in.run` (the LAMMPS inputs), `README.txt` (the model, its sources and the commands), `liquid_setup.json` (every setting and parameter with its source), `run.json` (the protocol), `packing/` (Packmol's input and log, when Packmol packed the box) |
| After the bulk | `log.bulk`, `bulk_density.txt` (the force field's own density over the NPT run), `bulk_final.data` |
| After the slab | `log.slab`, `slab_box.txt`, `density_profile.txt` and `slab_final.data`; from LAMMPS also `pressure_tensor.txt` (for the surface tension) and the frames, `slab.lammpstrj`; from OpenMM `sigma_kb.txt` (the surface tension sampled during the run), `slab_start.data` and `slab.dcd` (the production's frames, for the double-precision rerun; `--frames-in-settle` adds the settle part's) and, with test-area sampling (by default on a GPU with FP64), `test_area.txt` |
| While it runs | `supervisor.log` (what the run supervisor did), `run.json` (every segment: computer, engine build, variant, threads, steps, exit), `progress.json`, `supervisor.lock`, `screen.<part>.segN.txt` and `log.<part>.segN` for each later segment, and `STOP` after `md pause` |
| Checkpoints | LAMMPS: binary `*.restart` files (only that LAMMPS build on that computer can read them) and `<part>.pause.data` after a pause (any computer can); OpenMM: `<part>.state.a.xml` and `<part>.state.b.xml`, `<part>.pause.xml` and `<part>_final.xml` (portable) |
| The results | `surface_tension.json` and `surface_tension.md` (`md surface-tension DIR`), `test_area.json` and `test_area.md` (`md test-area DIR`); while they run, the frame rerun of `md surface-tension` writes `progress.rerun.json` and `md test-area` writes `progress.test-area.json` |

A **bulk liquid** (`md bulk-liquid --out DIR`) has the same files without the slab's, and `gas.data` with `in.gas` for
the gas phase; its run adds `log.gas` and `gas_energy.txt` (1-ps averages of the temperature and the energy of all
copies), and `md bulk-properties DIR` writes `bulk_properties.json` and `bulk_properties.md`.

With `--frames-ps` it also saves `bulk.dcd` and `gas.dcd`, and the first `md ff-gradients`, `md ff-reweight` or
`md ff-step` keeps the frames' sums in `basis_sums.npz` (safe to delete: it is made again from the frames), and in
`basis_sums_rings.npz` when you ask about the atoms of a perfluorinated ring on their own.

A **transport** folder (`md transport --out DIR`) has the bulk liquid's files with `in.flow` in place of the gas's. Between
its two parts the run writes `flow_start.data` and `flow_box.json` (the box at the mean volume), then `flow.txt` (the flow's
amplitude in Å/fs and the temperature without the flow, every 100 steps) and `molecule_yz.txt` (the molecules' centres
across the flow, every 2 ps). `md transport-properties DIR` writes `transport_properties.json` and
`transport_properties.md`.

A **water-slab** folder (`md water-slab --out DIR`) has `slab_start.data` (water, film and ions), `ff.params`,
`liquid_setup.json` and `run.json`. Its run writes `log.slab`, `slab.dcd` and `test_area.txt` (the energy when the surface grows
and shrinks by 0.02 %, every 200 fs). `md water-slab-properties DIR...` writes `water_slab.json`, `water_slab.md` and
`water_slab_profile.csv` (the densities against the distance from the middle of the water).

A **solvation** folder (`md solvation --out DIR`) has `solvation_start.data` (the molecule in its box of liquid), `ff.params`,
`liquid_setup.json` and `run.json`. Its run writes `log.solvation` and `solvation.txt` (the energies every window is compared by),
and `md solvation-energy DIR...` writes `solvation_energy.json` and `solvation_energy.md`.

A **water-surface** folder (`md water-surface --out DIR`) has `surface_start.data` in place of that start file. Its run writes
`log.surface` and `surface.txt` (the molecule's depth in every window), and `md surface-energy DIR...` writes
`surface_energy.json`, `surface_energy.md` and `surface_profile.csv` (the free energy against the depth).

`quantabench-cli md structure DIR...` reads a slab's frames and writes `liquid_structure.md`, `liquid_structure.json` and three
tables of curves, `liquid_structure_rdf.csv`, `_torsions.csv` and `_profile.csv`.

`quantabench-cli md compare DIR...` reads `surface_tension.json`, `liquid_setup.json`, `system.data` and `slab_final.data` of the runs of
one liquid and says where they disagree ([How do I check that my repeats agree?](25-how-do-i-calculate.md#how-do-i-check-that-my-repeats-agree)).
It writes a file only with `-o FILE`.

`quantabench-cli md write-up DIR...` reads those files of any number of folders and writes a methods paragraph with its
references, a results table and a checklist ([Writing it up](35-molecular-dynamics.md#writing-it-up)); it changes nothing
in the folders.

`quantabench-cli md status DIR` sums a folder up. A steered pull (`md smd`, or the surface builder's LAMMPS folder)
has `system.data`, `in.smd`, `README.txt` and `smd_setup.json`, and after its run `log.lammps`, `pull_force.txt`,
`smd.lammpstrj`, `equilibrated.data` and `final.data`.
[Surface tension](../../../docs/SURFACE_TENSION.md) explains the method and the numbers in the report.

## Projects

A project is a folder, `<name>.qbproj` (File > New project, Open project... (Ctrl+Shift+O), Save project as...
(Ctrl+Shift+S)):

| In the project | What it holds |
|---|---|
| `project.json` | the format and version, the name, when it was created and saved, the build settings, the Analyze table's state (columns, formula columns, joined files, plot), the workspace and the selected molecule |
| `molecules.jsonl` | one line per molecule, in the list's order: its row (status, method, conformers, best energy, formula, error, result and run folders, posted fields) and, for a molecule added in the window, its input |
| `runs/` | the project's builds: one run folder per build |
| `results/` | results that existed only in memory (an imported output, a build with file writing off), written when the project is saved |
| `models/` | the Analyze table's models: `<name>.csv` (the predictions the table joins) and `<name>.json` (the model, its metrics and coefficients) |

Paths inside the project are stored relative to it, so the folder can be moved, synced, or opened on Windows and
macOS alike; a run folder or joined file outside it is stored with its full path. Both files are written under a
temporary name first, so a crash while saving leaves the last saved project.

## Each computer's own folders

| What | Where (Windows; macOS; Linux) | What is in it |
|---|---|---|
| The settings folder | `%APPDATA%\QuantaBench`; `~/Library/Application Support/QuantaBench`; `~/.config/QuantaBench`, unless you moved it (Settings > Folders) | `settings.json`, and `machines/<computer>.json`: each computer's profile and benchmark results, which the grid and the Machines dock read. A synced settings folder is shared by every computer that points at it; `settings_location.json` (in the checkout, git-ignored, or in the per-user config folder) records where it is. `run_queue/<computer>/` holds each computer's MD run queue: `queue.json` (the list), `state.json` (what happened) and `queue.log`. `pause/` has the pause of every computer (`every_computer.json`) and of one (`computers/<computer>.json`) |
| The log folder | `%LOCALAPPDATA%\QuantaBench\Logs`; `~/Library/Logs/QuantaBench`; `~/.local/state/QuantaBench/log` | `jobs.log` (every line of the Jobs dock, rotated at 5 MB), `errors.log` (unexpected errors in the window), and `progress/` for the benchmarks' progress records |
| The cache | `%LOCALAPPDATA%\QuantaBench\Cache`; `~/Library/Caches/QuantaBench`; `~/.cache/QuantaBench` | `pubchem/pubchem_cache.sqlite` (PubChem answers; Settings > Lookups can move it), `rank_singlepoints.sqlite` (the rank step's single points), `program_versions.json` (the external programs' versions), and the MD benchmark's systems |
| The worker's state | `%LOCALAPPDATA%\QuantaBench\worker`; `~/Library/Application Support/QuantaBench/worker`; `~/.local/state/QuantaBench/worker` | `jobs.json` and `jobs.json.bak` (the worker's job list), `pause.json` (a pause that outlasts a restart), `worker.lock`, and the inputs of queued jobs. Never in the synced settings folder |
| The scratch folder | `%TEMP%\QuantaBench`; `/tmp/QuantaBench` (Settings > Engines > Scratch folder) | the job folders of xtb, CREST, MOPAC, Psi4 and g-xTB; a failed job's folder is kept for 3 days (`quantabench-cli scratch`) |
| Window layout and keys | the window settings (the registry on Windows) | the docks' layout, recent projects, your key bindings |

`QUANTABENCH_SETTINGS_DIR` and `QUANTABENCH_CACHE_DIR` point the settings and the cache elsewhere, and
`QUANTABENCH_WORKER_STATE` the worker's state.

## Results in a synced folder

The output folder can be a synced folder (SyncThing, for example), so every computer sees every run. Three rules keep
that safe:

1. **One computer writes a run folder.** The others only read it (`quantabench-cli status` and the Library workspace
   open a job table read-only). Never resume another computer's run folder through the synced copy; a grid gives
   every computer a run folder of its own.
2. **Keep SQLite's working files out of the sync.** Add these lines to the synced folder's ignore patterns (in
   SyncThing, `.stignore`): `*.sqlite-wal`, `*.sqlite-shm` and `*.sqlite-journal`. They belong to the process that has
   the table open and must never be copied to another computer.
3. **Keep MD's big and machine-bound files local.** Binary restart files (`*.restart`, `*.restart.*`) only work on the
   computer that wrote them, and trajectories (`*.lammpstrj`, `*.dcd`) are most of a folder's size: ignore them too.
   The text outputs, the logs, `run.json`, `progress.json` and the data files still sync, so the surface tension can be
   computed anywhere, but a rerun of the frames (`md surface-tension --rerun`, `md test-area`) has to run on the
   computer that has them.

A file that a run keeps appending to (a live `pressure_tensor.txt`) can reach the other computers late; read it where
the run is. [Settings in a synced folder](../../../docs/INSTALL.md#settings-in-a-synced-folder) covers the settings.

## Units in the files

| Quantity | Unit | Where |
|---|---|---|
| Energies | eV | `best_energy_eV`, `qm_energy_eV`, `rank_energy_eV`, `QB_Energy_eV`, the XYZ comments and extended XYZ |
| Relative energies, solvation energies | kcal/mol | `QB_RelEnergy_kcal`, `QB_RefineRelEnergy_kcal`, `dG_solv_kcal` in `paired.csv` |
| Dipole moments | debye | `dipole_debye` |
| Frequencies, IR intensities | cm⁻¹, km/mol | `<id>_ir.csv`, `<id>_modes.csv` |
| Coordinates | Å | every structure file |
| MD inputs and outputs | LAMMPS `real`: Å, fs, kcal/mol, g/mol, e, atm | MD run folders |
| Surface tension | mN/m | `surface_tension.json`, `surface_tension.md` |

QuantaBench writes its text files (CSV, XYZ, JSON, Markdown) as UTF-8, so names with Greek letters or accents read
the same on every system.
