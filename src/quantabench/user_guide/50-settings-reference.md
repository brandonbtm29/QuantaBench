---
title: Settings reference
order: 50
keywords: settings, preferences, options, settings.json, settings folder, per computer, shared, synced folder, compute, threads, run priority, gpu, lanes, jobs, build defaults, import, radii, display, energy units, controls, keymap, lookups, pubchem, engines, program paths, machines, workers, worker token, worker port, folders, output folder, command line
---

Every page and field of **Tools > Settings...**: what it does, its default, where QuantaBench keeps it, and the
command line that sets the same value. The folders themselves are summed up in
[Where files live](10-getting-started.md#where-files-live).

## Opening Settings

**Tools > Settings...** opens the dialog (Ctrl+comma; ⌘, on macOS, where the item sits in the QuantaBench menu), and
**Tools > Keyboard controls...** opens it at the Controls page. Its pages are Compute, Jobs, Build defaults, Import,
Surfaces & radii, Display, Controls, Lookups, Engines, Machines and Folders. Some pages fold into sections, each with a
one-line summary while it is folded, and an ⓘ next to a field explains more.

- **OK** applies the changes of every page and saves them; **Cancel** drops them. A new settings folder (Folders) is
  the exception: it applies at once.
- **Help's search** (the field at the top of the Help menu; on macOS, Help > Search menus and settings...; Ctrl+Shift+P
  anywhere in the window) finds any field by its label or tooltip and opens Settings with that field highlighted.
- The science settings (Build defaults, and the Pipeline dock's) are stored with each run, so a run folder keeps what
  it was built with. Jobs, Display, Controls, Lookups and Machines change no result.

## Where settings are kept

- **settings.json**, in the settings folder: `%APPDATA%\QuantaBench` on Windows,
  `~/Library/Application Support/QuantaBench` on macOS and `~/.config/QuantaBench` on Linux, unless you moved it
  (Folders > Settings folder, `quantabench-cli settings --set-dir DIR`, or the `QUANTABENCH_SETTINGS_DIR`
  environment variable). A small `settings_location.json` file records a moved folder.
- **Shared and per-computer values.** Computers that use the same settings folder (a synced one) share settings.json.
  The values that describe one computer are kept in it per computer, each under the computer's name: the run
  priority, the free threads, the lanes, the program paths and the MD engine, and the Machines dock's split, weight,
  battery, CPU share and time window. QuantaBench writes only this computer's entries and the values you changed, so
  two computers do not undo each other's changes; when SyncThing keeps a conflict copy of settings.json, the newer
  per-computer values in it are merged back the next time the settings are read.
- **This computer's window settings** (the registry on Windows), not settings.json: each workspace's window layout,
  the keymap (Controls), which folding sections are open, and the recent projects.

On the command line, `quantabench-cli settings` prints the settings file and this computer's run priority and free
threads. It prints the whole file with the workers' token hidden (`--show-token` prints it). `--init` writes a
settings.json with the defaults where there is none.

## Reading this reference

Each field is listed with its label as the dialog shows it and what it does (the dialog's tooltip and its ⓘ text),
then:

- *Choices* and *Default*: as the dialog shows them for a new settings file.
- *Stored*: the value's name in settings.json (`section.name`) and whether every computer shares it or each keeps its
  own; or this computer's window settings.
- *Command line*: the `quantabench-cli` commands that set the same value. `settings`, `machines set` and
  `monitor --set` save it; a `build` option applies to that run only.

The rest of this chapter is generated from the Settings dialog and `settings.py` (`scripts/write_settings_doc.py`).

## Compute

How much of this computer a run may use. The run priority, *Leave free* and the lanes are this computer's own (the
Machines dock edits the same values); the others are shared by every computer that uses the same settings.json.

### Threads and priority

- **CPU threads**: Threads of a run in one process. Auto: every logical thread but the ones left free. *Default:* Auto.
  *Stored:* `resources.threads` in settings.json, shared by every computer. *Command line:* for one run:
  `build --threads N`.
- **Run priority**: CPU and I/O priority of runs on this machine: the lanes, the programs they start (xtb, CREST, MOPAC,
  Psi4, also through WSL) and in-process work, never the window. Normal: as fast as possible. Low: below-normal CPU and
  low I/O priority, so the run gives way to what you do. Background: idle CPU and very low I/O priority, and at least a
  quarter of the threads (at least 2) stay free. *Choices:* Normal; Low (default); Background. *Default:* Low. *Stored:*
  this computer's own entry in `resources.machine_priority` (settings.json). *Command line:*
  `settings --priority LEVEL`, `machines set --priority LEVEL`; for one run: `build --priority LEVEL`.
- **Leave free**: Logical threads left free for you, on this machine: CPU threads = Auto, the 'auto' lane plan and the
  threads dynamic CREST threads borrow never use them. 1 = all threads but one (as before). An explicit lane spec is
  used as given. *Default:* 1. *Stored:* this computer's own entry in `resources.machine_free_threads` (settings.json).
  *Command line:* `settings --free-threads N`, `machines set --free-threads N`; for one run: `build --free-threads N`.

### GPU

- **PyTorch GPU**: For the engines that run on PyTorch in this environment (ML potentials, dxtb): auto: use the GPU when
  PyTorch sees one; on: require it; off: CPU only. OpenMM and LAMMPS find the GPU on their own (Engines > Molecular
  dynamics). *Choices:* auto; on; off. *Default:* auto. *Stored:* `resources.gpu` in settings.json, shared by every
  computer. *Command line:* for one run: `build --gpu MODE`.
- **PyTorch device**: Which GPU PyTorch uses when this computer has more than one: the list shows the GPUs the hardware
  check found, each with its index, name, memory and backend. *Default:* 0 (the first GPU). *Stored:*
  `resources.gpu_index` in settings.json, shared by every computer.
- **GPU environment**: ML refinements (AIMNet2; dxtb only with dxtb on the GPU = on) in a helper process started with
  the GPU environment's Python, when this environment's PyTorch has no GPU; the other steps stay here. Not used while an
  MD run is on this computer's GPU. *Choices:* Auto (when this environment has no GPU PyTorch); Off (this environment's
  PyTorch only). *Default:* Auto (when this environment has no GPU PyTorch). *Stored:* `resources.gpu_env` in
  settings.json, shared by every computer. *Command line:* for one run: `build --gpu-env MODE`.
- **GPU memory cap**: Upper limit on the share of GPU memory PyTorch may allocate. *Default:* 0.9. *Stored:*
  `resources.gpu_memory_fraction` in settings.json, shared by every computer.

### Parallel lanes

- **Molecules at once**: How many molecules of a batch run at once, each in its own worker process (lane). Automatic:
  from the cores, the GPU and the method, never more lanes than physical cores. One at a time: one process with all the
  threads. Custom: a lane spec typed under Expert (GPU lanes, threads per lane), up to the logical threads; hyperthreads
  add little for these engines. Saved for this machine only, like the Machines dock's. The choices go from one at a time
  to as many lanes as this computer has physical cores, then Custom. *Default:* One at a time (one process, all
  threads). *Stored:* this computer's own entry in `dist.machine_lanes` (settings.json). *Command line:*
  `machines set --lanes SPEC`; for one run: `build --lanes SPEC`.
- **Speed-aware lanes: leave the last molecules to faster lanes**: With lanes of different speed (a GPU lane next to CPU
  lanes), a slower lane does not start one of the last molecules when the faster lanes would finish all of them sooner.
  Off: every free lane takes the next molecule. *Default:* on. *Stored:* `resources.speed_aware_lanes` in settings.json,
  shared by every computer. *Command line:* for one run: `build --speed-aware-lanes`.
- **Dynamic CREST threads: a CREST search may use idle lanes' threads**: With CREST conformers and several lanes, a
  CREST search started while other lanes are idle may use their threads too (in whole lanes, when that is predicted to
  end the batch sooner). The threads go back when the search ends; the refinement after it runs on the lane's own
  threads. *Default:* on. *Stored:* `resources.dynamic_threads` in settings.json, shared by every computer.
  *Command line:* for one run: `build --dynamic-threads`.

### Limits

- **Memory per lane**: Memory each process (lane) may use for the dxtb steps (GFN1/GFN2-xTB refinement, xTB properties,
  frequencies). A step estimated to go over it takes a path with less memory (tblite polarizability, finite-difference
  Hessian) or is skipped with a note, instead of the process being killed for running out of memory. 0 = auto (the
  available memory divided by the lanes, at least 1.5 GB); Off = no guard. *Default:* 0 GB (automatic). *Stored:*
  `resources.memory_budget_gb` in settings.json, shared by every computer. *Command line:* for one run:
  `build --memory-budget GB`.
- **Time limit per molecule**: Wall-clock limit per molecule in a batch. A lane still on a molecule past it is
  restarted; one process stops the molecule at its next checkpoint. The molecule is marked failed 'time limit (N s)' and
  `--retry-failed` redoes it. The conformer embedding gets a quarter of it and keeps the conformers it has by then. Off
  = no limit. *Default:* 1800 s. *Stored:* `resources.molecule_timeout_s` in settings.json, shared by every computer.
  *Command line:* for one run: `build --molecule-timeout S`.

### Expert

Settings most runs leave alone: this machine's lane spec in full (GPU lanes, threads per lane), where dxtb's dense
linear algebra runs on a GPU, and whether dxtb uses the GPU at all. The header counts those that differ from the
defaults.

- **Lane spec**: Batches run in this many worker processes, each on its own molecule: 1 = one process with all threads;
  auto = from the hardware and the method; N = N CPU lanes sharing the threads; or a list such as gpu:1x4,cpu:5x2 (1 GPU
  lane with 4 threads + 5 CPU lanes with 2 threads). *Suggestions:* 1; auto; 2; 4; 6; gpu:1x4,cpu:5x2. *Default:* 1.
  *Stored:* this computer's own entry in `dist.machine_lanes` (settings.json). *Command line:*
  `machines set --lanes SPEC`; for one run: `build --lanes SPEC`.
- **GPU linear algebra**: Dense linear algebra a GPU build lacks (Cholesky on Windows ROCm, most of it on MPS): auto:
  run just those operations on the CPU; cpu: all of them on the CPU; device: never route (errors where the GPU lacks
  them). *Choices:* auto; cpu; device. *Default:* auto. *Stored:* `resources.linalg` in settings.json, shared by every
  computer.
- **dxtb on the GPU**: auto: dxtb (GFN1/GFN2-xTB) uses the GPU only where it has the linear algebra dxtb needs (CUDA);
  on AMD's Windows ROCm build and Apple GPUs it measured 5-8x slower than the CPU, so it stays on the CPU. on: use the
  GPU anyway; off: always the CPU. *Choices:* auto; on; off. *Default:* auto. *Stored:* `resources.dxtb_gpu` in
  settings.json, shared by every computer.

## Jobs

What the Jobs dock shows and when it tells you about a job; no job runs differently. The Jobs dock's Options menu has
the same choices, and [Running jobs](30-running-jobs.md) explains the bars, the ETAs and the states.

### The Jobs dock

- **Notify me when a job ends or fails, or a run stalls**: A desktop notification when a job in the queue ends or fails,
  and when a run started outside this window ends or stalls (no update for 5 minutes or more). Clicking it shows the
  Jobs dock. Windows' notification centre, macOS' Notification Centre or a Linux desktop's tray. A stalled run is not
  stopped: it may still be running on a computer that is asleep or offline, or it may have hung. *Default:* on.
  *Stored:* `jobs.notify` in settings.json, shared by every computer.
- **Show runs started outside this window**: MD runs, batches, frame reruns, test-area runs and benchmarks started from
  a terminal or a script, and the jobs of the other computers' workers, from the output folder's progress records
  (read-only). *Default:* on. *Stored:* `jobs.outside_runs` in settings.json, shared by every computer.
- **Keep ended runs listed for**: A run started outside that has ended or stalled stays listed this long after its last
  update; a running one always is. *Default:* 24 h. *Stored:* `jobs.outside_hours` in settings.json, shared by every
  computer.
- **Progress bar per machine in the Machines dock**: A Progress column in the Machines dock: one bar per computer, the
  mean progress of the jobs running there (the job's name when it runs one). *Default:* off. *Stored:*
  `jobs.machine_bars` in settings.json, shared by every computer.

## Build defaults

The science settings new builds start from. The Pipeline dock (Calculate workspace) edits the same values and has the
rest (the conformer search, the solvent, the rank level, the QM stage). They are stored with each run, so a run folder
resumes with the settings it was started with.

- **Refinement method**: The method that refines the lowest conformers. Auto (best available) picks one for each
  molecule from the engines that are installed; an engine that is not installed is marked so. The Pipeline dock's
  Refinement > Method is the same value. *Default:* Auto (best available). *Stored:* `build.refine_method` in
  settings.json, shared by every computer. *Command line:* for one run: `build --method NAME`.
- **pH**: The pH at which a molecule's charge state is assigned. The Pipeline dock's Standardize & protonate > pH is the
  same value. *Default:* 7. *Stored:* `build.ph` in settings.json, shared by every computer. *Command line:* for one
  run: `build --ph PH`.
- **Assign protonation state at this pH**: Gives each molecule the charge state it has at the pH above; off keeps the
  input's. The Pipeline dock's Assign protonation state is the same value. *Default:* on. *Stored:* `build.protonate` in
  settings.json, shared by every computer. *Command line:* for one run: `build --protonate`.
- **Max conformers**: The most conformers the search keeps for a molecule after pruning. The Pipeline dock's Conformer
  search > Max conformers is the same value. *Default:* 50. *Stored:* `build.max_conformers` in settings.json, shared by
  every computer. *Command line:* for one run: `build --max-confs N`.
- **Ring conformers**: Spartan's Conformer Rules for the RDKit search. Normal: the ring shapes ETKDG embeds and MMFF94s
  keeps (chairs; a twist-boat only where the embedding happens to make one). Thorough: for every saturated six-membered
  ring, the lowest conformers (Twist-boat seeds) are also held at each twist-boat and optimized, so twist-boat
  conformers of the same stereoisomer within the window join the pool (Max conformers still caps it). CREST makes its
  own. *Choices:* Normal (the rings ETKDG and the force field give); Thorough (also twist-boats of six-membered rings).
  *Default:* Normal (the rings ETKDG and the force field give). *Stored:* `build.ring_conformers` in settings.json,
  shared by every computer. *Command line:* for one run: `build --ring-conformers MODE`.
- **Twist-boat seeds**: Thorough ring conformers: twist-boats are made from this many of the lowest force-field
  conformers. 20 by default. More seeds give a larger pool and take longer: on 6 fused polycyclics (steroids, cinchona
  alkaloids) the force-field step took 2 to 3.3x as long with 20 as with 5, and the best conformer after the refinement
  was the same. Each seed costs 6 starts per ring. A science setting. *Default:* 20 lowest conformers. *Stored:*
  `build.twist_boat_seeds` in settings.json, shared by every computer. *Command line:* for one run:
  `build --twist-boat-seeds N`.
- **Energy window**: Conformers more than this above the lowest one are dropped. Shown in the relative-energy unit
  (Settings > Display); runs store it in kcal/mol (`energy_window_kcal`). The Pipeline dock's Conformer search > Energy
  window is the same value. *Default:* 6 kcal/mol (25.104 kJ/mol). *Stored:* `build.energy_window_kcal` in
  settings.json, shared by every computer. *Command line:* for one run: `build --window KCAL`.
- **Duplicate RMSD**: A conformer whose heavy atoms are within this RMSD (symmetry-aware) of a lower conformer that is
  kept is dropped as a duplicate. The Pipeline dock's Conformer search > Duplicate RMSD is the same value. *Default:*
  0.5 Å. *Stored:* `build.rmsd_threshold` in settings.json, shared by every computer.
- **Force convergence**: The refinement's optimizer stops when the largest force on an atom is below this. The Pipeline
  dock's Refinement > Force convergence is the same value. *Default:* 0.03 eV/Å. *Stored:* `build.fmax` in
  settings.json, shared by every computer. *Command line:* for one run: `build --fmax F`.

### Fragments

- **Strip water (hydrates)**: Removes water (a hydrate's) from every molecule a build computes. Applied to every
  molecule a build computes (SMILES, names, PubChem, files), before the largest-fragment rule, in this order: the
  fragments ticked here are removed, then *Keep the largest fragment* keeps one of the rest. Without it the rest is
  computed together (a hydrate's ion pair without its water). A named counter-ion is removed even where it is the larger
  ion (tetrabutylammonium trifluoroacetate). Science settings: stored with each run, sent to grid workers, and a run
  resumes only with the same ones. File > Open's own filters (Settings > Import) act on files first. *Default:* off.
  *Stored:* `build.strip_water` in settings.json, shared by every computer. *Command line:* for one run:
  `build --strip LIST`.
- **Strip acids: HCl, HBr, HI, HF and other small neutral inorganic fragments**: Removes these fragments from every
  molecule a build computes, before the largest-fragment rule. *Default:* off. *Stored:* `build.strip_acids` in
  settings.json, shared by every computer. *Command line:* for one run: `build --strip LIST`.
- **Strip these counter-ions**: The named counter-ions removed from every molecule a build computes, before the
  largest-fragment rule, each also in its neutral form; a named counter-ion is removed even where it is the larger ion.
  *Choices:* lithium; sodium; potassium; rubidium; cesium; magnesium; calcium; strontium; barium; ammonium;
  tetramethylammonium; tetraethylammonium; tetrabutylammonium; triethylammonium; ethanolammonium; diethanolammonium;
  triethanolammonium; fluoride; chloride; bromide; iodide; hydroxide; nitrate; sulfate; hydrogensulfate; phosphate;
  perchlorate; tetrafluoroborate; hexafluorophosphate; acetate; formate; trifluoroacetate; mesylate; tosylate.
  *Default:* none. *Stored:* `build.strip_counterions` in settings.json, shared by every computer. *Command line:* for
  one run: `build --strip LIST`.
- **Then keep the largest fragment (removes the remaining counter-ions)**: Of what is left after the fragments above are
  removed, keeps the largest fragment; off computes the remaining fragments together. The Pipeline dock's Keep largest
  fragment is the same value. *Default:* on. *Stored:* `build.keep_largest_fragment` in settings.json, shared by every
  computer.
- **Keep the counter-ions as separate entries (K-PFOS: PFOS⁻ and K⁺)**: Each counter-ion the build removes (an ion, or a
  named counter-ion; never water) becomes a molecule of its own in the same run: id \<record>_\<formula> (`kpfos_K+`),
  the record's posted fields, and summary.csv's `counterion_of` naming the records it came from. One entry per distinct
  ion (InChIKey). A science setting: stored with each run. *Default:* off. *Stored:* `build.counterion_entries` in
  settings.json, shared by every computer. *Command line:* for one run: `build --counterion-entries`.

## Import

The choices File > Open's Import Options dialog starts from and remembers. They are also the defaults of
`quantabench-cli build --file`, whose import options override them.

- **Show the Import Options dialog when a file has choices**: 2D structures, data fields, several fragments or several
  structures of one constitution. Off: these choices are used without asking. `quantabench-cli build --file` uses these
  too; its import flags (`--keep-coords`, `--filter`, ...) override them. *Default:* on. *Stored:* `import_.ask` in
  settings.json, shared by every computer.

### Fixup

- **Convert 2D structures to 3D**: A MOL/SDF record with the 2D flag or every z = 0, a ChemDraw or 2D Marvin drawing
  gets 3D coordinates (ETKDGv3 + MMFF94s). The build makes its own conformers anyway. *Default:* on. *Stored:*
  `import_.convert_2d` in settings.json, shared by every computer. *Command line:* for one run: `build --convert-2d`.
- **Grow hydrogens**: Add the implicit hydrogens as atoms, with coordinates. *Default:* on. *Stored:*
  `import_.grow_hydrogens` in settings.json, shared by every computer. *Command line:* for one run: `build --grow-h`.
- **Keep the file's 3D coordinates as the first conformer**: The build starts its conformer search from the structure in
  the file (MMFF94s-optimized like the others) besides new ETKDG conformers; with Max conformers 1 it uses only the
  file's structure. *Default:* off. *Stored:* `import_.keep_coords` in settings.json, shared by every computer.
  *Command line:* for one run: `build --keep-coords`.

### Additional data

- **Post data fields to the molecule table**: SD properties and table columns become columns of the molecule list and of
  summary.csv. *Default:* off. *Stored:* `import_.post_fields` in settings.json, shared by every computer.
  *Command line:* for one run: `build --post-fields`.
- **Post-process data fields (read numbers; a unit goes into the column name)**: Numbers in the posted fields are read
  as numbers; a unit in a value goes into the column's name. *Default:* on. *Stored:* `import_.parse_fields` in
  settings.json, shared by every computer. *Command line:* for one run: `build --import-options parse_fields=false`.
- **ID field**: SD property or column for the molecule ids (automatic): DTXSID, ID, then the title or file name.
  *Default:* (automatic). *Stored:* `import_.id_field` in settings.json, shared by every computer. *Command line:* for
  one run: `build --import-options id_field=NAME`.
- **Name field**: SD property or column for the names (automatic): the title. *Default:* (automatic). *Stored:*
  `import_.name_field` in settings.json, shared by every computer. *Command line:* for one run:
  `build --name-field NAME`.

### Filters (fragments removed on import)

- **Water**: Removes water from the structures as the file is read. *Default:* on. *Stored:* `import_.remove_water` in
  settings.json, shared by every computer. *Command line:* for one run: `build --filter LIST`.
- **HCl, HBr, HI and other small inorganic molecules**: Removes these small fragments from the structures as the file is
  read. *Default:* on. *Stored:* `import_.remove_acids` in settings.json, shared by every computer. *Command line:* for
  one run: `build --filter LIST`.
- **Counter-ions (Na+, K+, Cl-, SO4 2-, NH4+, ...)**: Removes counter-ions such as these as the file is read (the
  build's Keep the largest fragment removes them anyway). *Default:* off. *Stored:* `import_.strip_counterions` in
  settings.json, shared by every computer. *Command line:* for one run: `build --filter LIST`.
- **Keep only the largest fragment**: The fragment the build would keep. Fragments with metals other than Na+, K+, ...
  are left for the build, which does not compute a metal complex drawn as separate ions. *Default:* off. *Stored:*
  `import_.keep_largest` in settings.json, shared by every computer. *Command line:* for one run: `build --filter LIST`.

### Labeling

- **Atom order**: The order of the atoms, and so their labels and indices: as in the file, or RDKit's canonical order.
  *Choices:* Label atoms in read order; Label atoms in standard order (RDKit canonical ranks). *Default:* Label atoms in
  read order. *Stored:* `import_.label_order` in settings.json, shared by every computer. *Command line:* for one run:
  `build --label-order ORDER`.

### Several structures of one constitution

- **Read them as**: Structures of a file that share one constitution (the same molecule drawn several times): separate
  molecules, or the conformers of one molecule. *Choices:* Separate molecules; Conformers of one molecule. *Default:*
  Separate molecules. *Stored:* `import_.same_constitution` in settings.json, shared by every computer. *Command line:*
  for one run: `build --same-structures MODE`.

## Surfaces & radii

The atom radii and the solvent probe behind the areas and volumes QuantaBench computes (Spartan's Preferences > VDW
Radii).

### Areas and volumes

- **Radii set**: Radii of the atom spheres for `sasa_A2`, `vdw_area_A2` and `vdw_volume_A3`. `cpk_area_A2` and
  `cpk_volume_A3` always use Spartan's default radii, so they compare with Spartan's CPK area and volume whatever is
  chosen here. Changes apply to molecules built from now on; finished runs keep their values. The ESP polar areas use
  Spartan's fixed thresholds, |V| > 75, 100 and 125 kJ/mol. *Choices:* Bondi (Mantina where Bondi has none); Spartan
  '24/'26 defaults. *Default:* Bondi (Mantina where Bondi has none). *Stored:* `surfaces.radii_set` in settings.json,
  shared by every computer.
- **SASA probe radius**: Solvent probe radius rolled over the atom spheres for `sasa_A2`: 1.4 Å for water. Spartan's
  accessible area uses 1.0 Å on its density surface, not on spheres. *Default:* 1.4 Å. *Stored:* `surfaces.sasa_probe_A`
  in settings.json, shared by every computer.

### Van der Waals radii

- **Find an element (symbol or Z)**: Shows only the elements whose symbol starts with the text typed, or the element of
  that atomic number. *Not stored.*
- **Van der Waals radii**: Each element's Bondi and Spartan radius, the set in use in bold. A radius typed in
  *Your value* replaces the set's for that element; blank uses the set's. A value that is not a radius from 0 to 10 Å
  turns red and is ignored. *Default:* no changes. *Stored:* `surfaces.radii_overrides` in settings.json, shared by
  every computer.
- **Reset selected** (button): Clears *Your value* in the selected rows.
- **Reset all** (button): Clears *Your value* in every row.

## Display

How the window shows energies: units and number format. The *Example* line shows a total energy and an energy difference
as they will look.

### Energy units

- **Energies**: Total energies: the conformer table's E, the best energy in the molecule list, the QM energy, and H and
  G of the thermochemistry. *Choices:* kJ/mol; kcal/mol; eV; hartree (Eh). *Default:* kJ/mol. *Stored:*
  `display.energy_unit` in settings.json, shared by every computer.
- **Relative energies**: Energy differences: the conformers' ΔE and the energy window, ZPE, H − E and G − E (entropy
  follows: J/(mol·K) with kJ/mol), and the electrostatic potential on the Surfaces panel (its colour range, legend and
  descriptors). *Choices:* kJ/mol; kcal/mol; eV; hartree (Eh). *Default:* kJ/mol. *Stored:*
  `display.relative_energy_unit` in settings.json, shared by every computer.

### Numbers

- **Significant digits**: Automatic: each energy with QuantaBench's usual precision, converted to the unit (0.01
  kcal/mol is 0.01 kJ/mol, 0.0001 eV). A number: that many significant digits. *Default:* Automatic. *Stored:*
  `display.significant_digits` in settings.json, shared by every computer.
- **Number style**: Decimal: never an exponent. Scientific: always (-2.62550e+06). Automatic: decimal, with an exponent
  only where the decimal form would hide the value (or, with significant digits, as a spreadsheet's General format).
  *Choices:* Automatic; Decimal; Scientific. *Default:* Automatic. *Stored:* `display.number_style` in settings.json,
  shared by every computer.

## Controls

The keys of every command (the keymap). It is kept on this computer with the window layout, not in settings.json:
Windows and macOS have different modifier keys. Plain keys (letters, arrows, Space) work in the structure views only,
and changes apply when you press OK. [docs/CONTROLS.md](../../../docs/CONTROLS.md) explains how the defaults were
chosen.

- **Keymap**: Start from QuantaBench's keys or from a keymap modelled on another program's documented keys; your own
  changes stay on top of it. *Choices:* QuantaBench (default); Avogadro 2; VMD; Spartan. *Default:* QuantaBench.
  *Stored:* this computer's window settings (`keymap/preset`, not settings.json).
- **Search actions, categories or keys**: Shows only the actions whose name, category or keys contain the text.
  *Not stored.*
- **Actions and their keys**: Every action of the window with its category and keys. Select one to change its keys;
  changed keys are bold, and a key that another action also has is red, with that action in its tooltip. *Stored:* this
  computer's window settings (`keymap/overrides`, not settings.json).
- **New key for the selected action**: Click here and press the new key for the selected action. A key another action
  has in the same place asks whether to swap the two actions' keys or clear the other one. *Stored:* this computer's
  window settings (`keymap/overrides`, not settings.json).
- **Clear** (button): No key for the selected action.
- **Reset this action** (button): The selected action's keys in the chosen keymap (drops your change).
- **Reset to QuantaBench defaults** (button): The QuantaBench keymap and none of your changes (applied when you press
  OK).
- **Import...** (button): Read a keymap JSON file (from Export... here or on another computer).
- **Export...** (button): Save this keymap (its preset and your changes) as a JSON file.

## Lookups

The Molecules list's right-click *Look up* menu, which opens a web database's page for the selected molecule, and
PubChem's answer cache.

### Look up in a web database (the molecule list's right-click menu)

- **Look up in a web database (the molecule list's right-click menu)**: The *Look up* menu's entries: a name and a URL
  template. A template's placeholders stand for the selected molecule's values: `%inchikey` (InChIKey), `%inchi`
  (InChI), `%cas` (CAS RN), `%smiles` (SMILES), `%name` (name). A molecule that lacks a template's value has it greyed
  out. A row whose URL is not an http or https address turns red and is not saved; the line under the table shows the
  selected template filled in for PFOA. *Default:* PubChem, NIST WebBook, nmrshiftdb2 (13C spectrum, JCAMP-DX), EPA
  CompTox. *Stored:* `lookups.urls` in settings.json, shared by every computer.
- **Add** (button): Adds an empty row.
- **Remove** (button): Removes the selected rows.
- **Reset to defaults** (button): Puts back the default entries in place of the table's.

### PubChem cache

- **Folder**: Where PubChem's answers are kept (name lookups, quantabench-cli pubchem), so a rerun asks PubChem nothing
  twice. Blank: this computer's cache folder. A path under ~ works on every machine; keep it out of a synced folder
  (SQLite). *Default:* blank (this computer's cache folder). *Stored:* `lookups.pubchem_cache_dir` in settings.json,
  shared by every computer.
- **Maximum age**: A cached answer older than this is asked again (and replaced). Offline runs (`--offline`) still use
  old answers. No limit: kept until deleted. *Default:* No limit. *Stored:* `lookups.pubchem_max_age_days` in
  settings.json, shared by every computer.

## Engines

The external programs QuantaBench runs, how their runs are set up, and the MD engine. Leave a program's path blank to
let QuantaBench find it (on PATH and in the usual conda and mamba environments); on Windows, `wsl:/full/path/to/crest`
runs a Linux build inside WSL. The paths and the MD engine are saved for this computer only.
[docs/ENGINES.md](../../../docs/ENGINES.md) has each program.

### External programs

- **xtb**: Where xtb is: the xtb executable. *Default:* blank (automatic). *Stored:* this computer's own entry in
  `engines.machine_paths` (settings.json). *Command line:* `settings --engine-path xtb=PATH`.
- **CREST**: Where CREST is: the crest executable. *Default:* blank (automatic). *Stored:* this computer's own entry in
  `engines.machine_paths` (settings.json). *Command line:* `settings --engine-path crest=PATH`.
- **MOPAC**: Where MOPAC is: the MOPAC executable. *Default:* blank (automatic). *Stored:* this computer's own entry in
  `engines.machine_paths` (settings.json). *Command line:* `settings --engine-path mopac=PATH`.
- **Psi4 Python**: Where Psi4 Python is: the Python with psi4. *Default:* blank (automatic). *Stored:* this computer's
  own entry in `engines.machine_paths` (settings.json). *Command line:* `settings --engine-path psi4_python=PATH`.
- **Open Babel**: Where Open Babel is: the obabel executable (file formats QuantaBench does not read). *Default:* blank
  (automatic). *Stored:* this computer's own entry in `engines.machine_paths` (settings.json). *Command line:*
  `settings --engine-path obabel=PATH`.
- **LAMMPS**: Where LAMMPS is: the lmp executable (MD; the Windows installer's lmp.exe has the GPU package). *Default:*
  blank (automatic). *Stored:* this computer's own entry in `engines.machine_paths` (settings.json). *Command line:*
  `settings --engine-path lammps=PATH`.
- **LigParGen**: Where LigParGen is: the ligpargen command (MD: LigParGen's force field, for comparison). *Default:*
  blank (automatic). *Stored:* this computer's own entry in `engines.machine_paths` (settings.json). *Command line:*
  `settings --engine-path ligpargen=PATH`.
- **OpenMM Python**: Where OpenMM Python is: the Python with openmm (the qb-openmm environment of envs/openmm.yml:
  QuantaBench's second MD engine). *Default:* blank (automatic). *Stored:* this computer's own entry in
  `engines.machine_paths` (settings.json). *Command line:* `settings --engine-path openmm_python=PATH`.
- **Detect now** (button): Checks the paths typed above (before you press OK), or searches for the programs whose path
  is blank, and lists the version and place of each, Psi4's Python and OpenMM's platforms.

### Runs

- **Scratch folder**: The folder the external programs run their jobs in. `quantabench-cli scratch` shows or cleans it.
  *Default:* blank (a QuantaBench folder in the system's temporary folder). *Stored:* `engines.scratch_dir` in
  settings.json, shared by every computer.
- **Keep job folders (for debugging: also turns the scratch clean-up off)**: Normally a job's folder is deleted when it
  succeeds, a failed job keeps only its inputs and logs, and every run cleans what killed or crashed runs left
  (quantabench-cli scratch). *Default:* off. *Stored:* `engines.keep_scratch` in settings.json, shared by every
  computer.
- **OpenMP stack size**: `OMP_STACKSIZE` for xtb, CREST, MOPAC and Psi4 (reserves address space per thread). *Default:*
  4G. *Stored:* `engines.omp_stacksize` in settings.json, shared by every computer.
- **Psi4 memory per job**: The memory each Psi4 job (the QM stage) may use. *Default:* 4 GB. *Stored:*
  `engines.qm_memory_gb` in settings.json, shared by every computer. *Command line:* for one run:
  `build --qm-memory GB`.
- **Time limit per run**: A time limit for each run of an external program; No limit: none. *Default:* No limit.
  *Stored:* `engines.timeout_s` in settings.json, shared by every computer.
- **CREST scratch through WSL**: Windows, CREST as a wsl: path: the folder CREST runs in. Inside WSL, its many files
  never cross to the Windows disk; only the conformers and summaries come back, and the folder is removed afterwards.
  Automatic takes /dev/shm (WSL's memory) when it has `engines.crest_wsl_shm_min_gb` (default 2 GB) free plus twice the
  job's expected size, else WSL's own disk. Off runs it in the scratch folder above through /mnt/c, as before (slow,
  heavy disk writes). Native CREST (Linux, macOS) is not affected. *Choices:* Automatic: /dev/shm if it has room, else
  WSL's disk; WSL's memory (/dev/shm); WSL's own disk; Off: the scratch folder through /mnt/c (slow). *Default:*
  Automatic: /dev/shm if it has room, else WSL's disk. *Stored:* `engines.crest_wsl_scratch` in settings.json, shared by
  every computer. *Command line:* `settings --crest-wsl-scratch MODE`.

### Molecular dynamics

- **MD engine**: The engine new liquid-slab folders are written for on this computer (quantabench-cli md liquid-slab; md
  run `--engine` switches a folder that has not started). OpenMM runs much faster on GPUs, at reduced arithmetic
  precision: single precision on Apple GPUs (no FP64), mixed on most others. On a GPU with FP64 its σ samples are
  evaluated in double precision (a second context; GPU-SCREEN-2), and a test-area σ is sampled there too, every 200 fs
  by default; elsewhere the σ samples are at the run's precision. A double-precision rerun of the saved frames checks
  them afterwards. LAMMPS stays the reference engine. *Choices:* Automatic: OpenMM where this computer has a usable GPU,
  else LAMMPS; LAMMPS (the reference engine); OpenMM (fast on GPUs, reduced precision). *Default:* Automatic: OpenMM
  where this computer has a usable GPU, else LAMMPS. *Stored:* this computer's own entry in `engines.machine_md_engine`
  (settings.json). *Command line:* `settings --md-engine ENGINE`.

## Machines

The computers QuantaBench knows of, and the settings their workers share: how one computer reaches another's worker, the
token every request carries, and when a grid run stops waiting for a computer that went quiet. Every value on this page
is shared by the computers that use the same settings.json; each computer's own lanes and run priority are on Compute,
and its split, pause and budget in the Machines dock. [Your computers](40-your-computers.md) explains workers.

### Known computers

- **Known computers**: Every computer the settings folder knows, this one first, as last stored: its profile's system
  and devices, lanes, run priority, grid split, the last pause it reported, its worker's address and how old its record
  is. Read only. Each row as last stored: nothing on this page asks a worker or measures a computer. The page reads the
  files again each time it is shown. *Not stored.*

### Worker addresses

- **Worker addresses**: Addresses for computers the machine registry has none for, or to reach one at another address: a
  computer name and an address such as 100.64.0.10, bench-pc:8765 or http://bench-pc:8765 (the port defaults to 8765). A
  worker writes its own address into the registry when it starts, so most computers need none. A row that is not a name
  and an address turns red and is not saved. *Default:* none. *Stored:* `dist.workers` in settings.json, shared by every
  computer. *Command line:* for one grid run: `grid build --worker NAME=URL`.
- **Add** (button): Adds an empty row.
- **Remove** (button): Removes the selected rows.

### Workers

- **Listen on**: Where a worker listens. Its Tailscale address: only the computers of your tailnet reach it, and
  Tailscale encrypts the traffic. Its own computer only: nothing else reaches it. One worker elsewhere: quantabench-cli
  worker `--bind` ADDRESS. A worker reads this when it starts. *Choices:* Its Tailscale address (recommended); Its own
  computer only (127.0.0.1). *Default:* Its Tailscale address (recommended). *Stored:* `dist.worker_bind` in
  settings.json, shared by every computer. *Command line:* for one worker: `worker --bind ADDRESS`.
- **Port**: The port a worker listens on; it writes its address with this port into the registry. A worker reads it when
  it starts. Windows' firewall rule for the worker names the port (8765 in the setup steps): change the rule with it.
  *Default:* 8765. *Stored:* `dist.worker_port` in settings.json, shared by every computer. *Command line:* for one
  worker: `worker --port N`.
- **Shared token**: The workers' shared secret: every request to a worker carries it, and a worker refuses any other.
  Hidden until Show the token. Keep it to yourself: not in an issue, a chat or a screenshot. A worker makes one the
  first time it starts when there is none. `quantabench-cli settings` hides it too; `--show-token` prints it. *Default:*
  blank (none yet: the first worker start makes one). *Stored:* `dist.worker_token` in settings.json, shared by every
  computer.
- **Show the token**: Shows the token in the box beside it while this dialog is open. *Not stored.*
- **New token...** (button): Makes a new random token (asks first). Every worker must be restarted once settings.json
  has synced to its computer; until then they refuse this computer's requests. The new token is saved when you press OK;
  Cancel keeps the old one.

### When a computer stops answering (grid runs)

- **Away after**: A computer whose worker has not answered for this long is away: its molecules that have not started go
  to the other computers. *Default:* 120 s. *Stored:* `dist.away_after_s` in settings.json, shared by every computer.
  *Command line:* for one grid run: `grid build --away-after S`.
- **Its running molecules move after**: After this long away, the molecules it was running go to the other computers
  too. Never shorter than Away after. *Default:* 600 s. *Stored:* `dist.away_running_after_s` in settings.json, shared
  by every computer.
- **A waking worker waits up to**: A worker that wakes up holds its next molecules for up to this long, until its grid
  run has said which of them are still its own. *Default:* 600 s. *Stored:* `dist.rejoin_wait_s` in settings.json,
  shared by every computer.

## Folders

Where the results go and where the settings live.

### Output folder

- **Output folder**: The folder every run writes its run folder into. *Default:* blank (QuantaBench/Runs in your
  Documents folder). *Stored:* `output_dir` in settings.json, shared by every computer. *Command line:* for one run:
  `build --out DIR`.
- **Browse...** (button): Chooses the output folder.

### Settings folder

- **Change...** (button): Moves the settings to another folder, for example a synced one, so several computers share
  them. settings.json is copied there when that folder has none (nothing is deleted), and the settings in that folder
  are used from then on. It takes effect at once, also if you then press Cancel, and on OK the settings in that folder
  replace this window's: make other changes in a separate visit. *Stored:* `settings_location.json` in the checkout (or
  in the default settings folder), not settings.json. *Command line:* `settings --set-dir DIR`.
- **Use default** (button): Back to the default settings folder; otherwise as Change... *Stored:*
  `settings_location.json` in the checkout (or in the default settings folder), not settings.json. *Command line:*
  `settings --set-dir`.
- **Open folder** (button): Opens the settings folder in the file manager.

## Settings that are not on this dialog

settings.json has more values than the dialog shows. Each is listed here with its default and where it is set; one that
is set nowhere else is changed by editing settings.json.

- `resources.parallel_molecules` (default `0`): More than 0: the automatic lane plan (Molecules at once = Automatic)
  runs this many molecules at once, as far as the hardware allows.
- `resources.priority` (default `"low"`): The run priority of a computer that has none of its own. QuantaBench never
  writes it: Compute > Run priority, the Machines dock and the commands set each computer's own.
- `resources.free_threads` (default `1`): The free threads of a computer that has none of its own; QuantaBench never
  writes it either.
- `build.rank_method` (default `"auto"`): The Pipeline dock (Calculate workspace) > Conformer ranking > Rank level.
  *Command line:* for one run: `build --rank LEVEL`.
- `build.rank_window_kj` (default `30.0`): The Pipeline dock (Calculate workspace) > Conformer ranking > Rank window.
  *Command line:* for one run: `build --rank-window KJ`.
- `build.max_steps` (default `500`): The Pipeline dock (Calculate workspace) > Refinement > Max steps.
- `build.temperature_k` (default `298.15`): The Pipeline dock (Calculate workspace) > Properties > Temperature.
  *Command line:* for one run: `build --temperature K`.
- `build.random_seed` (default `42`): The Pipeline dock (Calculate workspace) > Conformer search > Random seed.
- `build.batched` (default `"auto"`): The Pipeline dock (Calculate workspace) > Refinement > Conformer batching.
  *Command line:* for one run: `build --batched MODE`.
- `build.frequencies` (default `false`): The Pipeline dock (Calculate workspace) > Properties > Frequencies +
  thermochemistry. *Command line:* for one run: `build --freq`.
- `build.conformer_search` (default `"rdkit"`): The Pipeline dock (Calculate workspace) > Conformer search > Search.
  *Command line:* for one run: `build --conformers MODE`.
- `build.crest_min_rotors` (default `9`): The Pipeline dock (Calculate workspace) > Conformer search > CREST from.
  *Command line:* for one run: `build --crest-min-rotors N`.
- `build.crest_with_rdkit` (default `false`): The Pipeline dock (Calculate workspace) > Conformer search > Add RDKit's
  conformers to CREST's pool. *Command line:* for one run: `build --crest-with-rdkit`.
- `build.solvent` (default `""`): The Pipeline dock (Calculate workspace) > Refinement > Solvent (blank: the gas phase).
  *Command line:* for one run: `build --solvent NAME`.
- `build.solvation_model` (default `"alpb"`): The Pipeline dock (Calculate workspace) > Refinement > Solvation model:
  ALPB or GBSA for the xtb program and tblite (the other engines keep their own model). A solvent GBSA has no parameters
  for (ethanol, octanol, ethyl acetate; with GFN1-xTB also DMF and hexane) runs with ALPB, and the molecule's notes say
  so. *Command line:* for one run: `build --solvation-model MODEL`.
- `build.qm_method` (default `""`): The Pipeline dock (Calculate workspace) > QM (DFT) > Run a QM stage, Functional and
  Basis set (blank: no QM stage). *Command line:* for one run: `build --qm FUNCTIONAL/BASIS`.
- `engines.paths` (default `{}`): Program paths for every computer that has none of its own: Engines sets this
  computer's own.
- `engines.crest_wsl_shm_min_gb` (default `2.0`): CREST scratch through WSL = Automatic uses WSL's memory only when this
  much (GB) stays free, plus twice the job's expected size.
- `engines.md_engine` (default `"auto"`): The MD engine of a computer that has none of its own: Engines > MD engine sets
  this computer's own.
- `engines.md_sigma_error` (default `"blocks"`): The error bar `md surface-tension` and the Simulate panel report σ
  with: blocks (1-ns blocks, the default), half-blocks (0.5-ns blocks) or plateau (the blocking curve's plateau).
  surface_tension.json holds all three. *Command line:* `settings --md-sigma-error KIND`,
  `md surface-tension --sigma-error KIND`.
- `dist.lanes` (default `"1"`): The lane spec of a computer that has none of its own.
- `dist.machine_control` (default `{}`): Each computer's part of a grid split, its manual weight, whether its worker
  pauses on battery, its CPU share and its time window: the Machines dock. One entry per computer. *Command line:*
  `machines set --split MODE`, `machines set --weight W`, `machines set --pause-on-battery`,
  `machines set --max-cpu PCT`, `machines set --window HH:MM-HH:MM`.
- `dist.machine_updated` (default `{}`): Written by QuantaBench: when each computer's own values were last set, so that
  a newer value in a SyncThing conflict copy of settings.json is merged back. One entry per computer.
- `sensors.enabled` (default `true`): Read temperatures, clocks and power for the machine monitor and
  `quantabench-cli monitor` (utilization and memory are always read). `monitor --set` stores this computer's own value,
  in `sensors.machine`. *Command line:* `monitor --set enabled=false`.
- `sensors.interval_s` (default `2.0`): How often the machine monitor and `quantabench-cli monitor` sample, s (0.5 to
  60). *Command line:* `monitor --set interval_s=S`.
- `sensors.lhm_url` (default `"http://127.0.0.1:8085"`): LibreHardwareMonitor's web server, for the temperatures on
  Windows. *Command line:* `monitor --set lhm_url=URL`.
- `sensors.machine` (default `{}`): Each computer's own sensor values. One entry per computer. *Command line:*
  `monitor --set KEY=VALUE`.
- `recipes` (default `[]`): Your own recipes, saved with the job dialog's Save as recipe... (Build > New job...).
