# Architecture

```
            +------------------------- GUI (PySide6) --------------------------+
            | Build        |  Molecules dock | 2D view | 3D view | workspace's  |
            | Calculate    |                 | playback bar      | docks        |
            | Simulate     |  Conformers, Log; Analyze: Table, Plot, Spectra    |
            | Force fields |  Force field | Parameters (tables, torsion fits)   |
            | Analyze      |  Settings | Surface builder | Library | Machines   |
            | Library      |  (activity bar: gui.workspaces)                    |
            +-----------------------------+------------------------------------+
                                          | QThread workers (never block the UI)
            +--------------- CLI (argparse) --------------+
                                          |
                     +--------------------v---------------------+
                     |  chem.jobs.run_resumable (batches, SQLite)|  crash-safe, chunkable
                     |  chem.pipeline.run(inputs, BuildConfig)   |  UI-agnostic, cancellable,
                     |  progress / log / on_result callbacks     |  per-molecule error capture
                     +--+------+------+-------+-------+------+---+
                        |      |      |       |       |      |
                  inputs  standardize conformers engines properties export
                                    crest   batch_opt  vibrations   qm -> surfaces/cube
                                    eng_xtb, eng_tblite, eng_mopac (plugins)
                        \_______ external: subprocess runner for xtb, CREST, MOPAC, Psi4 _______/
                     build.surfaces -> md.lammps (steered-MD setup) -> md.lammps_log
                                          |
                     +--------------------v---------------------+
                     |  resources: threads, GPU device, memory   |
                     |  settings: JSON in a (synced) folder       |
                     +-------------------------------------------+
```

## Packages

| Module | Responsibility |
|---|---|
| `quantabench.resources` | Hardware detection (CPU, RAM, WSL, PyTorch backend: ROCm/CUDA/MPS), thread caps for BLAS/OpenMP/PyTorch, device selection with memory cap, matmul benchmark. |
| `quantabench.settings` | `Settings` dataclasses, JSON load/save, and the settings-folder pointer (env var, then repo-local pointer, then per-user config). |
| `quantabench.priority` | Run priority (`normal`/`low`/`background`) and free threads, per machine: the thread budget and its cap for the auto plans and borrowed CREST threads, lowering a lane, CLI or worker process (`apply_to_process`) or the GUI's build thread (`thread_lowered`), and how `run_program` starts a program at that priority (`child_options`: Windows priority class and I/O priority, `nice`/`ionice` or `taskpolicy` in the POSIX and WSL wrappers). |
| `quantabench.dist` | Lanes, machine profiles, the weighted split, the HTTP worker and `grid build` (docs/WORKERS.md). `dist.control` (DIST-7): this machine's pause file, the status files, `ClockWatch` (sleep and wake), the battery, the split choices and learned rates, `machines set` and `worker pause|resume`; `jobs.BatchControl` pauses a running batch; `client.MachineWatch` moves a paused or away machine's molecules while a grid is followed. `dist.pause` (PAUSE-1): the pause of one computer and of every computer, two kinds of synced files that the worker, `md.run_queue.Worker`, `campaign.Agent`, `control.pause_gate` and `gui.computer_pause` read (`state`) beside their own pause; nobody but `dist.pause` writes them. |
| `quantabench.sensors` | Live machine metrics (MON-1): `read()` (never raises, about a second at most) and `Monitor` (a sampling thread with 10 minutes of history) over per-OS providers: psutil, Windows performance counters (ctypes PDH) and LibreHardwareMonitor's web server, macmon on macOS, cpufreq/hwmon/RAPL/amdgpu sysfs and nvidia-smi on Linux. Used by `cli_monitor` (`monitor`, `doctor`), `gui.machine_monitor`, the worker's `/v1/sensors` and the run timings' load samples. |
| `quantabench.units` | Energy units and number format for the GUI (`Settings.display`): conversion factors (the computations' own), `EnergyDisplay` (unit per kind, text, headers). Display only: results and exports keep their units. |
| `chem.inputs` | `MoleculeInput` records from SMILES, InChI, InChIKeys and PubChem names, structure files, CSV and Excel (CompTox-aware: DTXSID, preferred name, SMILES-column fallback per row, `ReadReport` of skipped rows). `read_raw` reads a file as it is; `read_file(..., options=)` applies the import options. |
| `chem.formats`, `chem.import_options` | More structure formats (MOL2, Marvin, ChemDraw CDX/CDXML, CML, CIF, Gaussian/ORCA inputs; Open Babel for the rest) and the Spartan-style import options (2D to 3D, hydrogens, keep coordinates, data fields, filters, atom order, structures as conformers), with `survey` deciding whether File > Open asks. |
| `chem.interchange` | Structures as text and bytes, for the clipboard and drops: `parse_structure_text` (MOL V2000/V3000, SD, CDXML, Marvin MRV, XYZ, a CSV or tab-separated table with a SMILES column, else `inputs.parse_text`; the molecules carry `read_raw`'s reader, coordinate kind and data fields, so the import options treat a paste like a file), `parse_cdx_bytes` (binary ChemDraw: `cdx_to_cdxml` translates it for RDKit's CDXML reader, since RDKit 2026.09's Python wrapper reads only CDXML), MDLCT, and `to_smiles` / `to_inchi` / `to_inchikey` / `to_molblock` / `to_sdf` / `to_cdxml` (2D) / `to_xyz`. |
| `chem.edit`, `chem.fragments` | The model kit's edit model (UI-7): `EditableMolecule`, an RDKit molecule with one 3D conformer changed only through undoable `Command`s; main-group atoms by VSEPR, metals as coordination centres (`COORDINATION`, UFF in Minimize) (attach / replace / delete, bond order, charge, make / break bond, set distance / angle / dihedral, positions, Minimize, local relax), with VSEPR free valences (`free_valences`) and `to_input()` for the pipeline; `History` is its undo stack outside the GUI. `chem.fragments`: the groups, rings, substituents and PFAS pieces as SMILES with `[*:1]` attachment points. GUI-free. |
| `lookups`, `gui.lookup_menu` | SETTINGS-1: URL templates with `%inchikey`, `%inchi`, `%cas`, `%smiles`, `%name` (`settings.lookups.urls`), expanded for a molecule (its structure as drawn, a CAS RN from its fields, id or name) and opened from the molecule list's right-click *Look up* menu. |
| `chem.pubchem`, `chem.pubchem_enrich` | PubChem PUG REST + PUG View client within the usage policy (rate limit, `X-Throttling-Control` backoff, SQLite response cache with a folder and maximum age from Settings > Lookups, offline mode); CAS RN check digit; experimental records with units, temperature and condition class; `enrich` (CIDs, `pubchem_*` columns, structure check by CAS RN) behind `pubchem enrich`. |
| `chem.measured`, `chem.thermoml`, `chem.compiled` | Measured properties of a pure compound (docs/MEASURED_DATA.md; `gui.measured_dialog`, and `gui.measured_columns_dialog` for the Analyze table): NIST's ThermoML Archive (search by InChIKey and property, one JSON per article, SQLite cache; an estimate at T per article, then the median and spread), the compiled tables of the `thermo` and `chemicals` packages (the `data` extra), and both together for one compound or a molecule list. Behind `quantabench-cli measured` (`cli_measured`) and Tools > Measured properties... (`gui.measured_dialog`). |
| `chem.standardize` | RDKit cleanup, the build filters (`FragmentStrip`: water, acids, named counter-ions), largest fragment, neutralize, and the pH protonation rule table (or Dimorphite-DL). |
| `chem.conformers` | ETKDGv3 embedding, MMFF94s/UFF, energy-window plus RMSD pruning, Boltzmann weights. |
| `chem.engines` | Engine registry and ASE calculator factory: `DxtbCalculator`, AIMNet2, and `register()` for plugin engines (`PLUGINS`), each with an availability check, a calculator factory, optional properties and native optimizer. `method_keys`, `auto_candidates` (solvent-aware). |
| `chem.external` | External programs: discovery (settings, `QUANTABENCH_<NAME>`, PATH, conda envs, `wsl:`), `program_env` (threads, `OMP_STACKSIZE`, `PSI_SCRATCH`, `WSLENV`), `work_dir`, `run_program` (log file, timeout, process-tree cancellation, the run priority through `popen_args`; `program_cwd` for a folder inside WSL). |
| `proctree` | Programs cannot outlive QuantaBench (ENG-3): `start` puts each in a Windows kill-on-close job object (`Job`; lanes are adopted into their parent's), `kill_tree`, `release`, and `run_probe` for `--version` probes that cannot hang. |
| `chem.wsl_scratch` | CREST-SCRATCH-1: a `wsl:` program's job folder inside WSL (`/dev/shm/quantabench` when it and WSL's memory have room, else WSL's ext4 disk; `engines.crest_wsl_scratch`), with the inputs copied in, only the results copied back (small files on a failure), removal in a `finally`, and the sweep of folders whose owner ended. Every step is a POSIX shell script run through `wsl.exe` (`run_sh`). |
| `chem.eng_xtb`, `chem.eng_tblite`, `chem.eng_mopac` | Plugin engines: the xtb program (GFN2/GFN1/GFN-FF), tblite in process, MOPAC PM7/PM6-D3H4X. |
| `chem.eng_gxtb` | g-xTB single points with the official g-xtb build of xtb (`xtb --gxtb`): its own program entry `gxtb`, the build's SHA-256 against the pinned releases (`KNOWN_BUILDS`), a start check, the command and the energy. Not a refinement engine. |
| `chem.cpcm_worker` | FAIL-1: the rank step's GFN1-xTB gas and CPCM terms in a helper process (one per process, started again after a crash), because tblite 0.8.0's ddX CPCM corrupts the heap at some geometries; JSON lines over stdin/stdout. |
| `chem.rank` | The rank step (RANK-2): `rank_method` levels and the `auto` rules by phase with their fallbacks (`resolve`), single points of the refined conformers at the rank level (`compute`: g-xTB, AIMNet2, the GFN1-xTB CPCM ΔG_solv of tblite), the per-machine single-point cache, the rank window and the molecule's `rank` record. |
| `finder`, `gui.finder_dialog` | FIND-1: the table of properties and their routes (how, how good, how long, where the number lands, the command, what the window opens), and what QuantaBench does not do; `search`. Tools > Find a property..., Help > Search, `cli_find`, the assistants' `find_property`. A new recipe gets a row here. |
| `mcp_server`, `mcp_tools` | MCP-1: `quantabench-cli mcp`, a Model Context Protocol server over stdin and stdout, without a package of its own: `Server` (JSON-RPC, protocol 2026-07-28 and the older `initialize` handshake, cancelling), the tools (most run a `quantabench-cli` command in its own process; `Desk` keeps them in the output folder and `--folder`s). `cli_mcp`. |
| `chem.bond_strength` | BDE-1: the enthalpy of breaking each acyclic single bond (`bonds`, `compute` -> `Result`): GFN2-xTB geometries and frequencies of the molecule and its fragments, energies from Psi4 or g-xTB, spin-orbit energies of bare halogen atoms, the drawing (`picture`). docs/BOND_STRENGTHS.md |
| `chem.surface_activity` | SURF-1: log K_ia (the air-water interfacial adsorption coefficient) from Girolami's volume and the charge (`estimate` -> `Estimate`), fitted to Brusseau's measured values (`TRAINING`, `fit`, `COEFFICIENTS`), and Szyszkowski's curve from it (`sigma_at`, `curve`). `cli_surface_activity`, `gui.isotherm_dialog` (Estimate), `chem.extra_columns` (kind `surface`); docs/SURFACE_ACTIVITY.md. |
| `analysis.isotherm` | ISO-1: surface tension against concentration: Langmuir's, Volmer's and Frumkin's isotherms with an optional plateau at the CMC (`fit_isotherm` -> `Fit`), the area from the slope alone (`slope_area`), tables from text or CSV (`read_text`, units in the title), and MD films on the measured curve (`read_films`, `compare_films`). `cli_isotherm`, `gui.isotherm_dialog`; docs/ISOTHERMS.md. |
| `chem.iupac_pka` | DATA-4: IUPAC's digitized pKa tables, fetched once (`load` -> `Table`, `rows(inchikey)`), one value at a temperature by grade (`estimate`), `look_up(smiles, key)`. `measured` shows them as the properties `pka` and `pkah`. |
| `chem.pubchem_measured` | DATA-3: numbers from the texts of PubChem's experimental records: log Kow, solubility in water, pKa, and the vapour pressure, boiling and melting point where the other sources have none (`fetch(inchikey)` -> `Page`, `values`, `estimate` -> `thermoml.Estimate`, `look_up(smiles, key)`). Used by `chem.measured`, `cli_partition` and `gui.partition_dialog`. |
| `chem.henry` | HENRY-1: Sander's compilation of Henry's law constants, one page a compound (`HenryClient.species`, `parse` -> `Species`, `Constant`), log Kaw at a temperature, which kinds count as measured (`Species.measured`), `estimate` -> `thermoml.Estimate`. `measured` shows it as the property `log_kaw`, `cli_partition --measured` and `gui.partition_dialog` beside the computed value. |
| `chem.sheet` | SHEET-1: one page about one molecule (`make` -> `Sheet`): the results of `chem.pka`, `chem.partition`, `chem.bond_strength` and `md.own_runs` (the reports of finished MD runs, found by structure) beside `chem.measured`'s values, as HTML in one file, Markdown or JSON (`to_html`, `to_markdown`, `write`). `cli_sheet`, `gui.sheet_dialog` (PDF through Qt). |
| `chem.extra_columns` | COL-1: the property recipes for many molecules as columns to join (`KINDS`: pka, partition, bonds; `run`, `write_csv`), from the neutral form of each. `cli_columns`, `gui.computed_columns_dialog`. |
| `md.solvation` | MD-FEP-1: the folder of one molecule in a box of a liquid with its windows (`write_solvation`, `plan`). `md.alchemy`: the windows (`schedule`), the switched OpenMM system (`decouple`: charges by a parameter offset, Lennard-Jones through a soft core), MBAR and its error (`mbar`), overlap, statistical inefficiency. `md.solvation_analysis`: ΔG(solv), log Kaw, partition coefficients, vapour pressure, the checks. `openmm_run.Runner.run_solvation` runs it; `cli_md_solvation`; docs/SOLVATION_MD.md. |
| `md.water_surface` | MD-PMF-1: the folder of two copies of a molecule pulled through the two surfaces of a layer of water in opposite directions (`write_water_surface`, `plan`, `windows_record`), and the springs and height readings on the OpenMM system (`add_pull`). `md.water_surface_analysis`: MBAR over the windows, the free energy profile, K_ia, log Kaw, the checks, the chart. `openmm_run.Runner.run_surface` runs it; `cli_md_water_surface`; docs/WATER_SURFACE.md. |
| `chem.pka` | PKA-1: the pKa of each acidic hydrogen and basic nitrogen (`compute` -> `Result`, `Site`): the kinds of group and their fitted lines (`KINDS`), GFN2-xTB energies in water with and without the proton (`energy`), measured relatives, measured values (`compare`), the share that is charged (`charged`), the drawing (`picture`). `scripts/fit_pka.py` fits the lines to `chem.iupac_pka`'s table. `cli_pka`, `gui.pka_dialog`; docs/PKA.md. |
| `chem.binding` | BIND-1: the binding free energy of a 1:1 pair (`compute`, `screen` -> `Binding`, `Pose`): start poses (`place`), GFN-FF and GFN2-xTB relaxation in the solvent, `distinct`, what counts as a reaction (`changed`), the level's energies (`bond_strength.level_energy`), counterpoise, frequencies, CPCM-X or ALPB; the sorbent groups (`GROUPS`). `cli_binding`, `gui.binding_dialog`, `gui.pose_view`; docs/BINDING.md. |
| `chem.pose_check` | BIND-1i: whether the pose search of a pair missed a better pose: related pairs of a run (`neighbours`, by the largest common piece: `common`), one molecule laid into the other's pose as the same isomer (`overlay`, `laid_in`), and the comparison of free energies (`check`, which sets `Binding.missed`, `Binding.tried_in`). `chem.binding.screen` calls it last. It never changes a number. |
| `chem.partition` | PART-1: log Kaw (Henry's constant), log Kow, log Koa and the coefficients with 20 other solvents from GFN2-xTB conformers and xtb's CPCM-X (`compute` -> `Partition`), the constants for aliphatic OH and iodine (`CORRECTIONS`), values from measured relatives (`from_relatives`), the apparent value at a pH (`ionized`). `cli_partition`, `gui.partition_dialog`; docs/PARTITION.md. |
| `chem.solvents` | One canonical solvent name mapped to ALPB/GBSA, COSMO (ε) and PCM keywords. |
| `chem.crest` | CREST conformer search into a `ConformerSet` (atom order and topology checked); through WSL it runs in a `chem.wsl_scratch` folder. |
| `chem.search_rule` | CONF-AUTO: which conformer search a molecule gets (`decide`, `crest_for`: "rdkit", "crest", or "auto" = CREST for a neutral molecule with at least `crest_min_rotors` strict rotatable bonds), the charge class and rotor count the advisor uses too, `may_use_crest` for run-level planning, and `merge_pools` (CREST's lowest `refine_top` + RDKit's, duplicates dropped, `ConformerSet.refine_count` so every conformer is refined). |
| `chem.qm`, `chem.psi4_driver` | QM stage: the driver runs inside Psi4's own Python (stdlib + numpy + psi4) on a JSON task; the parent builds `result.qm`, descriptors and the vibrational analysis. |
| `chem.cube`, `chem.surfaces` | Gaussian cubes; density isosurfaces, ESP mapping, GIPF descriptors, point-charge ESP surfaces. |
| `chem.io_cclib`, `chem.spectra_io` | Import other programs' outputs (cclib) and experimental spectra (CSV, JCAMP-DX). |
| `chem.optimize` | ASE LBFGS/FIRE with cancellation. |
| `chem.batch_opt` | Batched L-BFGS and FIRE over `[B, N, 3]` torch tensors, batched dxtb and AIMNet2 models, `refine_batched` (drop-in for `pipeline._refine`), VRAM-based batch sizing with halving on out-of-memory. |
| `chem.vibrations` | Hessian (dxtb autograd or finite differences), Eckart normal modes, IR intensities (km/mol), RRHO/qRRHO thermochemistry (Grimme, *Chem. Eur. J.* 2012, 18, 9955), IR spectra, mode trajectories. |
| `chem.properties` | GFN1-xTB charges, dipole and polarizability at a fixed geometry; GFN2-xTB's polarizability (tblite) for runs whose refinement engine gave none. |
| `chem.estimates` | Cheap estimates in every phase's descriptors step (DESC-2): liquid density and molar volume (Girolami; a packing coefficient on the Bondi volume, fitted to PubChem densities), additive polarizabilities (Bosque-Sales, Wildman-Crippen refractivity), the D4 model's polarizability (optional: PyTorch + tad-dftd4) and Sugden's parachor; no value and a note where a method has no parameters. |
| `chem.liquid` | Dimensionless liquid-state groups from those estimates and the descriptors (DESC-3): Lorentz-Lorenz with Bosque's α and its refractive index, the dipole orientation ratio, packing fraction, sphericity, the Lifshitz Hamaker constant and σ, and kT/v_m^⅔ (the reduced surface tension's unit). |
| `chem.descriptors` | Graph descriptors and 3D ensemble descriptors (best and Boltzmann-weighted). |
| `chem.projected_area`, `chem.monolayer` | Projected areas of the van der Waals spheres (`proj_area_*_A2`: the exact area of a union of discs by Green's theorem over the exposed arcs; min, max and mean over orientations, the principal axes) and the monolayer calculator (area per molecule, Γmax, the area an amount covers, the amount a surface holds) behind `quantabench-cli monolayer` (`cli_monolayer`) and Tools > Monolayer calculator... (`gui.monolayer_dialog`). |
| `chem.conformer_compare` | Two programs' conformer sets (Spartan documents or imports, QuantaBench run folders) joined by constitution and matched by a symmetric heavy-atom RMSD that factors out PFAS sibling-group symmetry, plus torsions and stereo; coverage, same-lowest, search vs ranking at a GFN2-xTB common level (tblite), dipole split (`conformers compare`, `cli_conformers`). |
| `chem.export` | Per-molecule writers and batch CSV tables; `read_molecule` reads a molecule's folder back into a `MoleculeResult` (every conformer from the SDF). |
| `chem.pipeline` | `BuildConfig`, `MoleculeResult`, `run_molecule` (the rank step `_rank_step` between the refinement and the descriptors), `run`, `use_batched` (when to batch). |
| `chem.method_guide`, `chem.advisor` | The methods guide as data (entries, what each corrects, the element, charge and spin `COVERAGE` of every method, basis set and CREST level) and the model advisor: `review(inputs, cfg)` profiles a batch (fast path for neutral single-fragment records, a per-process cache), checks coverage, and returns findings tied to docs/VALIDATION.md and three presets with cost estimates (docs/CHOOSING_METHODS.md). |
| `user_guide`, `gui.user_guide_window`, `cli_guide` | The User guide (USER-GUIDE-1): task-oriented chapters as Markdown files in `src/quantabench/user_guide/` (`NN-slug.md` with a `title` / `order` / `keywords` header), and the loader beside them: `list_chapters`, `get`, `search` (titles, keywords, sections), `resolve` / `links` (chapters, sections, `methods:` entries, repository files, pictures), `problems` (what `tests/test_user_guide.py` checks) and `text` for `quantabench-cli guide`. Help > User guide... renders a chapter with `QTextBrowser.setMarkdown`, with a table of contents, search and Find in page. No Qt in the loader. |
| `chem.jobs` | Resumable batch runs: `JobStore` (SQLite, WAL), run lock, config guard, hash-based chunks, `run_resumable`, `open_run`, `rebuild_tables`, `merge_tables`; read helpers for the GUI: `molecule_rows` (light rows via SQLite `json_extract`), `stored_tables` (the summary rows and descriptors of built molecules, for a run whose CSVs are missing or incomplete), `load_result`, `load_inputs`, `stored_config`. |
| `analysis.formula` | Formula columns without `eval` (UI-3): `parse` checks an `ast` against a whitelist (numbers, names, `+ - * / **`, unary minus, `log log10 exp sqrt abs min max pow`), `Formula.evaluate` walks the tree with NumPy (NaN in, NaN out), `alias`/`aliases` (identifiers for column names), `fit` (`scipy.optimize.least_squares` of a formula's parameters to a target: values, standard errors, n, MAE, RMSE, R², the fitted formula), `linear_fit`, `parity_stats` (DESC-3). |
| `project` | Project documents (UI-2): the `.qbproj` folder (`project.json`, `molecules.jsonl`, `runs/`, `results/`, `models/`), `save` / `load` with relative "/" paths inside the project and atomic writes, `ProjectError` for another format or a newer version. Plain Python. |
| `analysis.features` | The table's feature presets (DESC-3): `chem.liquid`'s dimensionless groups, ratios of α, μ, V and A and the reduced target σ* as formula templates; `plan` resolves them against the table's columns (a descriptor the run has is reused, a dependency is added first). |
| `analysis.models` | Property models on the table's columns (QSAR-4): `ModelSpec`, `run` (k-fold out-of-fold predictions, leave-one-group-out, a holdout column, the final fit's predictions for every row, the reduced target y/scale multiplied back), `RidgeModel` (NumPy; α by efficient leave-one-out), elastic net / random forest / gradient boosting through scikit-learn when installed, median imputation and standardization inside each fold, `write` (the CSV the table joins and a JSON report). No Qt. |
| `analysis.sheet` | The Analyze table's data without Qt: `ColumnStore` (values per molecule id by column: float64 or object arrays), `Block` and `read_run_tables` (a run folder's summary.csv + descriptors.csv + `jobs.stored_tables`, on a worker thread), `result_values`, `write_csv` / `write_xlsx` (openpyxl, optional) / `tsv`, and `TableState` (column choices, formula columns, plot settings as JSON). |
| `build.surfaces` | Graphite and metal slabs, orientation, placement, overlap report. |
| `md.params` | UFF Lennard-Jones table (Rappé 1992) and graphite presets (AMBER parm94, Steele 1973). |
| `md.lammps` | `write_smd_setup`: `system.data`, `in.smd` (rigid adsorbate, frozen slab, Langevin, `fix smd`), README, JSON; `run_lammps` via the Python module. |
| `md.lammps_log` | `log.lammps` thermo blocks, `pull_force.txt`, detachment work and peak force. |
| `md.oplsaa` | MD-2: OPLS-AA atom typing (alkanes, Watkins-Jorgensen perfluoroalkanes, (fluoro)benzenes with GROMACS' ring C-F types) and its parameter table, each value with its GROMACS `oplsaa.ff` line (cross-checked against foyer's XML by `scripts/check_oplsaa_params.py`); RB to OPLS torsion conversion; the F-C-C-F torsion option (`FCCF_TORSIONS`, FF-1b). |
| `md.forcefield` | MD-2: `type_molecule(smiles, ff=)` -> `TypedMolecule` (types, charges, LJ, bonded terms in LAMMPS real units, a source per parameter, LJ overrides; `ff_choice` and `options`, FF-1b); backends `oplsaa` (in process; `ff=None`, the default, switches to `oplsaa-pf` for a molecule `oplsaa` refuses), `oplsaa-pf` (FF-1, `md.oplsaa_pf`), `gaff2` and `openff` (AmberTools/OpenFF in their own conda env through `md/ff_driver.py`, the Python found next to `antechamber`). |
| `md.liquid` | MD-2: the liquid-slab folder: box plan, Packmol or lattice packing, `system.data`, `ff.params`, `in.bulk` (NPT), `in.slab` (opens the box along z, NVT, pressure tensor and density profile), README, JSON; `run_liquid_slab` via the Python module. SIM-1: the inputs' STOP lines and `run ... upto` stage ends, `run.json` (`run_record`, `protocol_for`), and the segment inputs that continue from a checkpoint (`resume_input`, `write_segment_input`). |
| `md.surface_tension` | MD-2: σ = (Lz/2)⟨Pzz − (Pxx+Pyy)/2⟩ with block errors, statistical inefficiency, blocking curve; centred density profiles and their tanh fit; bulk density, drift and checks; the LJ tail beyond rc for cutoff variants (Blokhuis et al. 1995); `surface_tension.json` / `.md`. |
| `md.sim` | SIM-1: an MD run as data (`run.json`): System, Parameterization, Protocol (parts of stages with their step ranges, the files they append to, how they resume), Run and its Segments (machine, LAMMPS build, variant, threads, start and end checkpoints, steps, ns/day); `restart_step` (a binary restart file's step from its header), `data_step`, `cut_at` (outputs cut at a resume's step), `merge_by_step`. Pure Python. |
| `md.supervisor` | SIM-1: the run supervisor (`md run/status/pause/resume`): one LAMMPS process per segment through `chem.external.run_program` at the run priority, `progress.json` every few seconds, pause through a STOP file (the inputs' `fix halt`), stop now, resume from the furthest checkpoint this machine and build may read (`choose_checkpoint`), `supervisor.lock`; `start_detached` (the GUI's way to start it), `read_status`. |
| `md.live` | SIM-4: what a run has measured so far (`Reader(folder).read()`): a slab's σ in 0.25-ns blocks with the running mean and its standard error, the bulk density, a flow's viscosity, a pull's force; reads only the new lines of the outputs. The plots of the Simulate dock's Runs step. |
| `md.transport`, `md.transport_analysis` | SIM-5: a bulk liquid under a cosine-shaped acceleration, for its viscosity and self-diffusion: the folder (parts `bulk` and `flow`, both engines), the step between the parts (`write_flow_start`, called by the supervisor), the box correction; the analysis and its report. `cli_md_transport`. |
| `md.basis_sums`, `md.reweight` | FF-3: the energy of a bulk liquid's saved frames as sums that the parameters multiply (r⁻¹², r⁻⁶, Ewald sums per pair of charge classes, the torsions' cosines; `compute`, `check` against the engine's energies); from them the gradients of the density and ΔHvap, reweighting, and a least-squares step shared by several liquids (`gradients`, `reweight`, `fit_step`, `next_overrides`). `cli_md_ff`. |
| `md.ff_surrogate` | FF-3: what all bulk-liquid runs of a refit say together: the parameters in which they differ (`differences`), a Gaussian process per liquid and property from values and gradients (`build`), each run predicted from the others (`left_out`), the best shared set (`best`) and the runs to do next (`proposals`); `md ff-surrogate` |
| `md.ff_compare`, `md.ff_census`, `md.ff_catalog` | FF-PIPE, the Force fields page: a molecule typed or read from a folder with its grade (`Entry`, `type_one`, `type_many`, `read_entries`), the parameters of several lined up by name or atom by atom (`compare`, `parameters`, `select`); the groups a list lacks in the published tables and the best order to add them (`coverage`, `missing`, `groups_table`); the force fields on offer and their published values (`force_fields`, `table`, `find`). `cli_ff` (`ff list`, `ff coverage`, `ff compare`), `gui.forcefield_panel`, `gui.forcefield_tables`. |
| `md.torsion_profile`, `md.ff_fits` | FF-PIPE: a force field's gas-phase energy around one bond against a relaxed scan, in NumPy (`read_scans`, `shipped`, `profile`, `figure`), and the files of `md ff-step` and `md ff-surrogate` read for viewing (`read_fit`, `side_by_side`). `cli_ff_fit` (`ff torsion`, `ff fits`), `gui.forcefield_fits`. |
| `md.water`, `md.water_slab`, `md.water_slab_analysis` | MD-WATER-1: the rigid water models and counter-ions; a layer of water with a film on both surfaces, or clean, and a vacuum or another liquid beyond it (`write_water_slab`, `Oil`; one part, `slab`, OpenMM only; `rigid_record` lists the constraints and virtual sites for `openmm_engine.rigid_model`); σ from the test area, the surface pressure, the film's coverage, tilt and profiles. `cli_md_water`. |
| `md.liquid_structure` | MD-STRUCT-1: a slab's saved frames → g(r), touching molecules, torsions, the groups the vapour sees, how the molecules lie (`analyze(folder)` → dict, `write_report`, `saved`, `format_table`); no new MD. `cli_md_structure`, `gui.liquid_structure_dialog`. |
| `md.run_queue` | RUN-QUEUE-1: run folders worked through one after another on one computer by a process of its own (`Worker.work`, `start`); `queue.json` is what is wanted (`add`, `move`, `remove`, `pause`, `resume`, `retry`), `state.json` what happened, each with one writer; `overview` is what the dock and `md queue` show. `cli_md_queue`, `gui.run_queue_panel`. |
| `md.repeats` | MD-REPEATS-1: the runs of the same liquid side by side and what differs between them (`read(folder)` → `Run`, `compare(paths)` → groups with flags, `pair_flags`, `pooled_flags` for a campaign's summary, `Cache`); densities, σ, the isomers that were built (from `system.data`) and the backbone torsions' states at the end (`slab_final.data`, the torsions of `md.liquid_structure`). Reads only. `cli_md_repeats`, `gui.repeats_dialog`, `dist.campaign.repeat_flags`. |
| `md.write_up` | WRITE-UP-1: the methods paragraphs with citations, the reference list or BibTeX, the pooled results table and the publication checklist from finished liquid folders of any kind (`read(folder)` → `Facts`, `write_up(folders)` → `WriteUp`); reads only the folders' JSON records. `cli_md_write_up`, `gui.write_up_dialog`. |
| `md.telemetry` | SIM-1: `LogTail` (a growing LAMMPS log read incrementally: thermo rows, `Performance:`, errors, `QB_*` tags), `SpeedMeter` (ns/day over the last minutes), ETA, alerts (errors, temperature off target, a log that stopped growing). |
| `md.bench` | MD-BENCH-1/2: this machine's LAMMPS ns/day on a cached liquid C6F14 box (by default a 3,800-atom slab with vacuum, as surface-tension runs have; bulk boxes on request) per accelerator (OpenMP, GPU package, KOKKOS) and long-range variant, `lmp -h`, `Performance:`, k-space grid and timing-breakdown parsing, the CPU/GPU `run 0` pressure check, the registry record (`MachineProfile.md_throughput`, keys `<variant>[@slab]`), its display, the scaling rule (`scaled_rate`) and run-time estimates (`md estimate`); `md.long_range`'s recommendation takes its speeds from it. MD-BENCH-3: `outdated` / `rerun_note` / `notice_due` / `status`, the question asked when a release changed the benchmark (`MD_BENCH_VERSION`, `VERSION_CHANGES`; Not now remembered per machine and version; a worker reports it in `/v1/info` and runs it on `POST /v1/bench`). |
| `gui.main_window` | Window, docks, toolbars, the Appearance dock, the status line, the 2D/3D splitter and the shared selection; File > Open run folder, Build > Resume run folder. |
| `gui.workspaces` | UI-1's task workspaces: `WORKSPACES` (Build, Calculate, Simulate, Force fields, Analyze, Library: the docks each shows, by object name and area) and `WorkspaceManager` (the activity bar, switching, each workspace's own `saveState` kept in the window settings, Reset layout). |
| `gui.forcefield_panel`, `gui.forcefield_tables`, `gui.forcefield_fits` | The Force fields workspace (FF-PIPE; docs/FORCE_FIELD_WORKSPACE.md): `ForceFieldPanel` holds the choice, the typed molecules and the current one, and maps its atoms to the conformer in the view; `ParametersPanel` has the five tables, whose rows mark atoms through `win.selection`. Typing and torsion curves run on worker threads. |
| `gui.playback` | `PlaybackBar` under the view: first / previous / play / next / last, a slider, a label and a rate; it holds only an index and a count, so conformers now and frames or molecules later. Where it is narrow, what it has no room for moves into its ⋯ menu (UI-14). |
| `gui.fit` | UI-14, what lets the window fit a 13-inch screen: `WrapRow` (a row of buttons that goes on in a second row), `ShortScroll` (a part that gives way and scrolls where there is no room), `Column` (a scrolling dock that is never narrower than its widest section), `StatusText` (a line of the status bar that takes a share of it), `narrow` and `first_size`. `tests/test_gui_small_screen.py` holds the smallest window of every workspace. |
| `gui.library_panel` | The Library dock: `find_run_folders` (run folders under the output folder, read-only, off the GUI thread) and `LibraryPanel` (filter, sort, Open, Resume). |
| `gui.molecule_list` | The Molecules dock for any number of molecules: `MoleculeTableModel` (light rows), `MoleculeFilter` (search, status), `MoleculeListView`, and `ResultStore` (`win.results`: full results read back from run folders on selection, LRU of 12; imports pinned). |
| `gui.table_panel`, `gui.table_dialogs` | The Table dock (UI-3, Analyze): `SheetModel` over the Molecules dock's rows (row fields, posted fields, `analysis.sheet` values, formula columns; its own numeric sort and filter; refreshes only while the Table or Plot dock is in view), `SheetView` (Copy / Copy with column titles as TSV: keymap actions), `TablePanel` (selection synced with the Molecules dock, CSV/XLSX export on a worker thread, state in the window settings under `analyze/table` until UI-2), the column chooser, formula and fit dialogs, the Features menu and Join... (`JoinDialog`: columns of a CSV by id, `analysis.sheet.read_join`; DESC-3). It follows `MainWindow.moleculeResult` and `runFolderOpened`. |
| `gui.plot_panel` | The Plot dock (UI-3, Analyze): pyqtgraph scatter of two numeric table columns over the rows the table shows, colour by a third, least-squares line with R², the 1:1 parity view (DESC-3), click a point to select its molecule. |
| `gui.model_dialog` | The Table dock's Model... dialog (QSAR-4): target, model kind, features (presets for the liquid groups and α, μ, V), σ*, folds, seed, group and holdout columns; `analysis.models.run` on a worker thread; Add to table writes into the project's (or the output folder's) models/ and joins the predictions; Plot 1:1. |
| `gui.project_actions` | Projects in the window (UI-2): `ProjectController` (`win.project`): File > New / Open / Open recent / Save / Save as / Close project, the title's `[*]` and the unsaved-changes question (also from `closeEvent`), pinned results written to the project's results/, builds into its runs/ (`MainWindow.run_build`), job-table news and the table's values read on open (`TablePanel.read_tables`). |
| `gui.viewer3d` | `MoleculeViewer3D`: PyVista, instanced glyphs, NumPy ray picking, Rotate/Select/Move/Build modes. Build mode draws the free valences it is given as stubs (`set_stubs`) and reports clicks (`buildClicked`); it never edits. `gui.viewer` is a compatibility shim (`MoleculeViewer`). |
| `gui.model_kit` | The Model Kit dock (UI-7): element (common row, periodic table), geometry (`chem.edit.geometry_options`: VSEPR shapes, or coordination geometries for metals), charge and bond pickers, fragments, SMILES / InChI, the edit tools and the controller of Build mode. An open edit owns the 3D and 2D views (as the Surface Builder does; `MainWindow.kit_owns_view`); each edit is a `chem.edit.Command` on a `QUndoStack` (`UndoAdaptor`, Edit > Undo / Redo); Add to list / Replace hand `model.to_input()` to the molecule list. |
| `gui.viewer2d` | `MoleculeViewer2D`: RDKit SVG depiction in a `QGraphicsView`, full-index atom map, in-plane rotation, export. |
| `gui.selection` | `SelectionModel` (ordered atom indices, `changed` signal), measurements, the shared accent color. |
| `gui.spectra_panel`, `gui.surface_panel`, `gui.table_panel`, `gui.plot_panel`, `gui.import_action` | Optional panels installed by `MainWindow._install_panels` (one that fails is logged and left out); they follow `MainWindow.resultChanged` (and `displayChanged` for energy units). |
| `gui.clipboard` | Edit > Paste (ChemDraw CDX, CDXML, MOL, MDLCT, text, in that order; the macOS pasteboard is also read directly for ChemDraw's type), read on a worker thread, then File > Open's Import Options; Copy as SMILES / canonical SMILES / InChI / InChIKey / MOL-SDF / XYZ / CDXML (Edit menu and the molecule list's right-click menu, through `MoleculeListView.menu_hooks`; large selections on a worker thread); drops on the window and the molecule list (files through `open_files`, run and project folders, other folders as their files, text). |
| `gui.sketcher_dock`, `gui.sketcher_view`, `gui.sketcher_web` | The Sketch dock (UI-6): Schrödinger's Sketcher (WebAssembly) in a `QWebEngineView`, served from a `qb-sketcher://` URL scheme registered before the QApplication; buttons hand MOL V3000 to `chem.sketch` (RDKit checks, `MoleculeInput`). Qt WebEngine is optional and loaded only when the dock opens. `sketcher_assets` fetches the editor's files (pinned sha256) into the programs folder. |
| `gui.keymap`, `gui.controls_page` | UI-9: every keyboard shortcut is a named `QAction` (`objectName` "file.open", "view3d.along_x", ...) in the registry `keymap.SPECS` (title, category, default keys as `QKeySequence.StandardKey` or portable text, scope: window, views, 3D view, 2D view, table, ...); `PRESETS` (QuantaBench, Avogadro 2, VMD, Spartan) as differences from the defaults; `KeymapState` (a preset and the user's overrides, JSON export/import); `Keymap` (the window's: binds actions, applies keys and tooltips, keeps the state per computer in the window settings); `local_action`/`dispatch_key` for the views' and the table's own keys. Settings > Controls (`ControlsPage`): preset, searchable table, key capture, conflicts (swap / clear), resets. docs/CONTROLS.md. |
| `gui.help_search` | UI-10: Help > Search. One index of the menu bar's commands (with their menu path, key and enabled state), the Settings dialog's pages, sections and fields (read from the dialog itself by `settings_index`: form labels, own text, accessible names, captions, group boxes), the key bindings and the Methods guide's entries; `search` ranks exact > prefix > word > place > fuzzy, with synonyms. `SearchWindow` (a popup: results as you type, keyboard only), the Help menu's field on Windows/Linux (`QWidgetAction`), the `help.search` action (Ctrl+Shift+P) on every system; `reveal` opens Settings at a field (focused, with a fading highlight) or at a key on the Controls page. `register(provider)` adds another module's items, each with its `opener` (the User guide's hook). |
| `gui.collapsible`, `gui.popout` | UI-8: `Section` (a header with an arrow, a one-line summary, a status and an ⓘ over a body that folds), `Accordion` (one section open, remembered), `InfoLabel`/`InfoButton`/`with_info` (a field's notes in a pop-out, ⚠ when something is missing), `Notes` (notes folded to one line); `popout.pop_out`/`dock_all` and View > Pop out panel / Dock all panels. The Pipeline dock's stages, the Molecules dock's details and the Plot's ⧉ use them. UI-8b: the Surfaces and Spectra panels' and Settings > Compute's sections and ⓘ, and `popout.DockTitleBar` (title, ⧉, ✕) on every dock. |
| `gui.results_fold` | UI-8b: the Results dock shrinks to the conformer table's header and row for a molecule with one conformer (or none) and gets its height back with more, or when another tab is in front; View > Fold Results for one conformer. |
| `gui.machine_monitor` | The machine monitor strip in the Pipeline dock, above the Run buttons: this computer (`sensors.Monitor`) and the workers (`RemotePoller`, `/v1/sensors`), sparklines, colours by threshold; a QTimer only copies the threads' latest samples. |
| `chem.recipes` | UI-5's job model, UI-agnostic: `TASKS` (conformer distribution, optimize, single point, frequencies; scan not yet), each a set of `BuildConfig` changes; `Recipe` and the built-in Screen / Standard / Careful (the "gfn2" alias resolved to the installed engine); the user's recipes in `Settings.recipes`; `levels()` by family; `JobSpec` (name, recipe, task, configuration, charge and multiplicity overrides, Run on) and `job_inputs`. |
| `dist.remote_job` | UI-5b / DIST-3: a job sent from the job dialog to a worker and followed on its own thread (`RemoteJob`): submit as one share (`client.job_body`), poll, cancel, then the run folder (the synced copy once its `worker.json` vouches for its tables, else the archive into `from_workers/<worker>/`); `choose_machine` for Run on "auto" (the grid's "auto" weights per waiting job). |
| `dist.scheduler` | SCHED-3 PR 1, the device planner (`quantabench-cli jobs plan`): for a job (an MD run folder or an `md:`/`build:`/`crest:` spec) and a machine of the registry, the time of the CPU only, the GPU only and the GPU + threads from its benchmarks (`md_throughput` scaled by `md.bench.estimate_hours`, `throughput` per lane), its own MD segments and, optionally, earlier runs' timings or the fitted CREST cost model; the fastest and the lean assignment with the reasons; whether two jobs finish sooner side by side (threads that share physical cores slow each other: `capacity`). Plans only; the job dialog's Resources page shows its note (`dialog_text`). |
| `gui.job_dialog`, `gui.job_queue`, `gui.job_monitor` | UI-5: the job dialog (Job / Level of theory / Resources / Review pages, Save as recipe..., `submit_spec`); the job queue (every build is a `Job`; `MainWindow.submit_job` hands it over, `_start_job` runs it as before, `_on_finished` / `_on_failed` end it and the next starts); the Jobs dock (status, progress, each job's log, cancel, reorder, open folder, what the running job uses and the machine monitor's latest sample), Build > New job... (Ctrl+J). JOBS-PROGRESS-1: progress bars with the rate and an ETA, an MD job's stages and a build's running molecules under it, the runs started outside the window (read-only, from `job_progress.scan` and the workers' `GET /v1/jobs`), desktop notifications, the status bar's jobs bar. |
| `job_progress` | JOBS-PROGRESS-1: one progress record for every kind of job (`progress.json`, or `progress.<kind>.json` beside another job's): the schema, a throttled atomic `Writer` with a heartbeat thread, the ETA estimators (`RateEta`; `BatchEta`, weighted by the CREST cost model, with the run's earlier throughput as a prior), `judge` (running / stalled / stopped), `scan` (records, a command chain's `run_status.txt`, a held job table) and the workers' jobs (`poll_workers`). Written by `chem.jobs.run_resumable`, `md.supervisor`, `md.openmm_sigma.rerun`, `md.test_area.compute`, `dist.batch.run_batch`, `md.bench.run_md_benchmark` and `dist.profile.benchmark`. Pure Python. |
| `gui.review_panel` | The Review window (ADV-1): shown when Run is pressed (`MainWindow.request_run` -> `review_before_run`) and on demand (Review..., F6); the review runs on a worker thread; Apply sets a finding's or preset's settings in the pipeline pages, Explain opens the methods guide. |
| `gui.surface_dialog`, `gui.settings_dialog`, `gui.workers` | Dialogs and `QThread` workers. |
| `gui.energy_widgets` | `EnergySpinBox`: an energy input shown in the display unit and stored in a fixed one (the energy window in kcal/mol), returning the stored value exactly until it is edited. |
| `cli` | `doctor`, `build` (resumable for batches), `status`, `merge`, `freq`, `import`, `slab`, `md smd`, `md parse`, `settings`; `md liquid-slab`, `md surface-tension`, `md estimate` (`cli_md`); `pubchem enrich`/`lookup` (`cli_pubchem`); `conformers compare` (`cli_conformers`); `sketcher` (`cli_sketcher`); `monitor` (`cli_monitor`: live machine metrics); `methods` (`cli_methods`); `review` and the review header of `build` (`cli_review`). |

## Key decisions

- **PySide6, not PyQt6.** LGPL licensing suits a public MIT app, and OVITO's embeddable viewport
  (`ovito.gui.create_qwidget`) is PySide6-only.
- **PyTorch is the GPU abstraction.** AMD ROCm (Windows and Linux), NVIDIA CUDA, and Apple MPS all
  surface as torch devices, so engines written in PyTorch (dxtb, AIMNet2, future MLIPs) inherit GPU
  support. PyTorch is not a hard dependency: users install the build that matches their GPU.
- **Engines are optional and self-describing.** `available()` returns a reason, the GUI shows it, and
  the pipeline falls back (`auto` picks AIMNet2, then GFN2, then GFN1, then MMFF; GPU errors drop to
  CPU) and records each fallback in the molecule's notes.
- **External programs run as subprocesses.** xtb, CREST, MOPAC and Psi4 bring their own OpenMP/BLAS
  runtimes; in-process they would fight PyTorch over threads, and a crash would take the GUI down.
  As subprocesses they can live in their own conda environment (Psi4 must), be cancelled by killing the
  process tree, and run through WSL on Windows. Commands use file names relative to the job folder so
  the same command works natively and in WSL.
- **ASE calculators are the engine contract.** Anything that can be an ASE calculator can plug in.
  Batched engines add a second contract: `energy_and_forces(positions[B, N, 3] Å) -> (E[B] eV,
  F[B, N, 3] eV/Å)`, as a `batch_opt.BatchedModel` (with an optional per-atom charge buffer and
  `supports_subset` for evaluating only unconverged systems). `BuildConfig.batched` = `auto` uses it on
  a GPU, `on` everywhere, `off` never; results match the sequential path.
- **Batches are resumable.** Batches go through `chem.jobs`: every finished molecule is committed to
  `jobs.sqlite` in its own transaction, so a crash loses at most the molecule in progress; a molecule
  that crashes the process twice is marked failed so it cannot block later resumes. Run folders may live
  in a SyncThing folder (Brandon's output folder does), but only one machine may ever *write* a given
  run folder: each machine writes its own (`--chunk`), the others only read it (`status` opens the
  database read-only and never checkpoints it), and `merge_tables` combines the CSVs. Add
  `jobs.sqlite-wal` and `jobs.sqlite-shm` to the SyncThing folder's `.stignore` (see the README) so the
  transient WAL files are never synced. The run lock records host, OS (Windows vs WSL2) and pid.
- **Outputs are plain files.** One folder per run, one subfolder per molecule, a `summary.json` per
  molecule, and CSV tables per batch. Nothing proprietary, and easy to sync (SyncThing) and to read
  from notebooks.
- **Threads are set before heavy imports.** The GUI applies the thread cap before PyTorch or NumPy
  thread pools start. The CLI does it at the start of a run.

## GUI: 2D and 3D views

The central widget is a `QSplitter`: `MoleculeViewer2D` (left, narrower, can be hidden with "Show 2D")
and `MoleculeViewer3D`. The main window creates one `SelectionModel` and passes it to both views.

- **Indices.** The selection holds full-molecule atom indices (explicit hydrogens included): the same
  numbers as RDKit's atom order and ASE's `Atoms`. The 2D view hides hydrogens by default, so it keeps
  a map from depicted atoms to full indices; picking, highlights, index labels and charges go through
  it. A hidden hydrogen selected in 3D simply is not highlighted in 2D.
- **Flow.** A click in either view calls `select`/`toggle` on the model; the model emits `changed`;
  both views redraw their highlights (the 3D view only rebuilds its halo and measurement actors). The
  3D view emits `measurementChanged(str)` for 2-4 selected atoms, shown in the status bar.
- **Showing results.** Selecting a molecule or a conformer row calls `show_rdkit` on both views; the 3D
  view also gets the conformer's charges (for charge coloring and labels). The selection is cleared
  when a different structure is shown (another molecule, or the input preview replaced by the built,
  protonated molecule), since its indices would point at other atoms.
- **Modes.** Rotate / Select / Move act on the 3D view. In Move mode a press grabs atoms as Avogadro's
  manipulate tool does (`grab_group`): on an atom, its whole molecule (connected fragment, or the
  adsorbate on a surface), or the selection if that atom is selected; on empty space, the selection,
  else atoms tagged 1, else everything. A drag rotates the group rigidly about its centroid (Shift:
  slides it); a click does not change the selection; `coordinatesChanged` fires once per drag. Build
  mode (the Model Kit, `gui.model_kit`): a drag still turns the camera, a click is reported as
  `buildClicked` (a stub, an atom or empty space) and hydrogens are drawn as stubs; Ctrl+click selects.
- **Surface builder.** The dialog is modeless and previews in the 3D view (the 2D panel is hidden
  meanwhile). Its "Move adsorbate" button switches to Move mode; `coordinatesChanged` writes the new
  positions into the dialog's system and re-runs the overlap report (and warns if a bond inside the
  molecule changed by more than 0.5 Å), so Save and "Export LAMMPS SMD setup..." use the moved
  geometry. While it is open, selecting another molecule updates only the side panels. The SMD export
  runs on a worker thread owned by the main window, so closing the dialog cannot destroy it.
- **Colors.** One amber accent (`selection.ACCENT_RGB`) marks selected atoms in both views. Charge
  coloring is red = negative, blue = positive on a symmetric scale.

## Threading model (GUI)

`BuildWorker` runs `pipeline.run` (one molecule) or `jobs.run_resumable` (a batch, so an interrupted
GUI batch can be finished with Build > Resume run folder or `quantabench-cli build --resume`) on a `QThread`.
A finished molecule becomes a row of the molecule list (`gui.molecule_list`); selecting one reads its result
from its folder with a `FunctionWorker`, one read at a time. Callbacks become Qt
signals (`progress`, `log`,
`molecule_done`, `finished`). Work done in the GUI process (one lane) runs on that thread lowered to the run
priority (`priority.thread_lowered`); lanes lower their own processes, and the GUI thread and process keep theirs.
Cancel sets a `threading.Event` that is checked between conformers and
at every optimizer step. PubChem lookups, file and Excel reading, hardware detection and the LAMMPS export also run in
workers. Their callbacks must run on the GUI thread: PySide6 runs a closure or lambda connected to a
worker signal in the *worker* thread, so `workers.start(..., on_done=, on_failed=)` routes them through
a relay QObject; connect worker signals directly only to bound methods of GUI-thread QObjects. Closing
never blocks: with work running, the window cancels the build, says "Closing after the current
step...", and closes itself once every worker thread has stopped (a QThread destroyed while running
aborts the process).

## Output layout

```
<output_dir>/<YYYY-MM-DD_HHMMSS>_<label>/
    summary.csv            one row per molecule: status, error, charge as drawn and computed, multiplicity,
                           removed fragments, method, force field, device, best energy, notes
    descriptors.csv        one row per molecule: graph + 3D (best/Boltzmann, proj_area_*) + xTB + estimates (density_*,
                           polarizability_*, parachor_sugden) + vib_* (frequencies)
    jobs.sqlite            batch runs: job table (config, inputs, status, per-molecule summaries), and the
                           timings of each run (telemetry_* tables, chem/telemetry.py; quantabench-cli timings)
    jobs.lock              batch runs: host + pid of the process working on the folder (removed on exit)
    <id>/
        <id>.xyz           best conformer
        <id>.extxyz        best conformer with per-atom charges
        <id>_conformers.sdf  all kept conformers with energies and Boltzmann weights
        <id>_ir.csv        IR spectrum (Lorentzian, 20 cm-1 FWHM), with --freq / "spectrum"
        <id>_modes.csv     frequencies, IR intensities, reduced masses, force constants
        <id>_freq.xyz      the tightly re-optimized geometry the frequencies belong to
        <id>_summary.json  everything about this molecule, including notes, timings and vibrations

<smd folder>/              md smd, slab --lammps-dir, or the surface builder
    system.data  in.smd  README.txt  smd_setup.json
    log.lammps  pull_force.txt  smd.lammpstrj  equilibrated.data  final.data   (after the run)

<liquid-slab folder>/      md liquid-slab (MD-2)
    system.data  ff.params  in.bulk  in.slab  in.run  README.txt  liquid_setup.json  packing/
    log.bulk  bulk_density.txt  bulk_final.data                                 (after in.bulk)
    log.slab  slab_box.txt  pressure_tensor.txt  density_profile.txt  slab.lammpstrj  slab_final.data  (in.slab)
    surface_tension.json  surface_tension.md                                    (md surface-tension)
```
