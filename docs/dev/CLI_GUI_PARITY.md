# The command line and the window, side by side (PARITY-1)

Rule (Brandon, 2026-12-24): a feature of `quantabench-cli` is also in the window, unless there is a reason it should not be.
This page says where each command and each option is, and which are missing. It was first written on 2026-12-25.

## How it is kept

- `docs/dev/cli_gui_parity.toml` has one entry per command and one line per option. It is the source of the tables below.
- `tests/test_cli_gui_parity.py` walks the real argument parser. It fails when a command or an option has no line, or a line names
  one that is gone. So a pull request that adds an option also says where it is in the window: a control, a fixed value, a gap,
  or command line by choice with the reason.
- `python scripts/write_parity_doc.py` rewrites the tables. `--missing` prints what the file lacks.
- An option that several commands share is counted once for each command.

The words in the tables:

| Word | Meaning |
|---|---|
| control | the window has a field, a list, a tick box or a button for it |
| fixed in the window | the window always uses one value, which the table names |
| not reachable | a gap: the command line can do it and the window cannot |
| command line by choice | left out on purpose: machine set-up, batch plumbing, output for scripts, developer tools |

## How the audit was made

The commands and options come from the argument parser itself, with their help texts. The window's side comes from the built main
window under a virtual display: its menus, its docks and each dialog, with every input's label, name and tool tip. For `build`
each option was traced to its settings field and the field searched for in the window's code. The lines were then written by hand
from those two lists and the code of each dialog. A line that says "control" names the control as the window labels it.

Not checked by a program: that a control named in a line still exists. A renamed control leaves its line stale until someone
reads it.

## What was closed with this page (2026-12-25)

| Command and option | Now in the window |
|---|---|
| `--overrides` of all six MD set-ups | Simulate > Force field > More options > Parameter overrides, with Browse... |
| `bond-strengths --bond` | Bond strengths > More options > Only these bonds |
| `binding --refine` | Binding energy > More options > Poses refined |
| `pka --acids`, `--bases` | pKa > More options > Groups |
| `sheet --at` | Molecule sheet > More options > Measured values at |
| `isotherm --sigma0` | Surface tension isotherm > More options > Without surfactant |
| `md structure --r-max` | Structure of a simulated liquid > g(r) out to |

"More options" is one closed section per window (`gui.collapsible.more_options`). Options that few runs need go there, so the
first look at a window stays as short as it was.

## Only in the window

These have no command, and need none:

- projects (File > New, Open, Save project), the Molecules list, the 2D and 3D views, Appearance, the mouse modes
- the sketcher, the Model Kit, Clean up the 2D layout and the 3D structure
- the Spectra dock with the normal modes played, the Surfaces dock
- the Table's formula columns, fits, joins and filter, the Plot dock, Model a property (Table > Models)
- the Library dock, the workspaces and their layouts, Keyboard controls
- Edit > Copy as (SMILES, InChI, MOL, XYZ, CDXML), Find a molecule
- the live plot of a running MD job in Simulate > Runs

Model a property is the one that a script might want. It is noted in the ranked list.

## The gaps left, ranked

Most useful first. S is a control or two in a window that exists, about half a day with its test. M is a new section or a small
window, one to two days. L is a new workspace or a week.

| # | Gap | Commands and options | Size |
|---|---|---|---|
| 1 | More options of the MD set-up | `--pressure`, `--frames-ps`, `--gas-copies`, `--anneal-temperature` with `--anneal-ps` and `--cool-ps`, `--conformer-window` and `--conformers-from`, `--mts-split`, `--sigma-precision`, `--ta-every`, `--kb-every`, `--openmm-platform`, `--openmm-precision`, `--settle-ps`, `--elec-steps`, `--vdw-steps`, `--depth`, `--height`, `--spacing`, the box of the one-molecule set-ups (`--edge`, `--lateral`), `--per-side` of a film | M, or S each |
| 2 | Measured values typed by hand | `--sigma-ref`, `--density-ref`, `--dhvap-ref`, `--viscosity-ref`, `--diffusion-ref`, `--reference`, `--reference-tension`, `--ref-note` | S |
| 3 | Several runs in one table | `md bulk-properties`, `md transport-properties`, `md water-slab-properties` (the Π-A table), `md structure`, `md surface-energy` with several folders; `md solvation-energy` with two folders for a partition coefficient | M |
| 4 | How σ is analysed | `md surface-tension --skip-ns`, `--block-ns`, `--sigma-estimator`, `--sigma-error`, `--rerun`, `--keep-frames`; `settings --md-sigma-error` | S to M |
| 5 | A force-field fitting window | `md ff-gradients`, `md ff-reweight`, `md ff-step`, `md ff-surrogate` | L |
| 6 | A surface activity window | `surface-activity --at`, `--curve` | S to M |
| 7 | Gas and solvent runs of one list, paired | `build --phases`, `pair` | M |
| 8 | Frequencies of a structure as it is | `freq --as-is`, `--no-opt`; `build --freq-hessian`, `--freq-imag-retries` | S to M |
| 9 | Resume choices of a build | `build --retry-failed`, `--force` | S |
| 10 | The pull of the Surface builder | `md smd --temperature`, `--velocity`, `--spring`, `--distance`, `--graphite`; `md parse` (the detachment work shown in Runs) | S to M |
| 11 | Spartan imports | `import --wide`, `--sdf`, `--conformers all` | S |
| 12 | σ by the test-area method on saved frames | `md test-area` | S |
| 13 | Binding of a list | `binding --list` (a kind in Compute more columns) | M |
| 14 | Small ones | `isotherm --cmc VALUE`, `--ions`, column titles; `measured --max-articles`, `--offline`; `scratch --clean`; the benchmark's options in `machines`; `machines set` is complete | S each |
| 15 | Model a property from a script | no command for Table > Models | M |
| 16 | The validation tools | `sample`, `validate`, `conformers compare` | L, by choice |

Notes on the order. Row 1 is first because each option is a pass-through to a value the set-up already has, and `--frames-ps`
is what row 5 needs before it can start. Row 16 stays on
the command line unless the validation against Spartan becomes something a user does.

## Design notes for the larger ones

### A force-field fitting window (row 5)

What the four commands do in a row: `md ff-gradients` says which parameters a liquid's density and heat of vaporization react to,
`md ff-reweight` says what a finished run would have given with other values, `md ff-step` proposes the next values for several
liquids at once, and `md ff-surrogate` learns from all runs of a refit. Each reads bulk-liquid folders and the last two write
overrides files.

Since 2026-12-29 the results of the last two open in the Force fields workspace, under Parameters > Fits: the parameters before and after, the
liquids, several fits side by side, and the overrides file handed to the set-up. The fit itself still runs on the command line.

A window for it, opened from Simulate > Runs as **Refit...**:

1. **Runs.** The bulk-liquid folders under the output folder, ticked like the Write up window's list. A run without saved frames
   is listed gray with the reason. This needs `--frames-ps` in the set-up first (row 1).
2. **Parameters.** The table `md ff-gradients` prints: one row per parameter, its value, and how much the density and the heat of
   vaporization move per step. Tick the ones to fit. The command's `--best` becomes a button that ticks them.
3. **Next values.** The step of `md ff-step`, or with four or more runs the surrogate's best set and its self-check. The tolerance
   and the largest move sit under More options with the commands' defaults.
4. **Try it.** One button per liquid writes the overrides file and puts it into the Simulate set-up's Parameter overrides field,
   with the molecule and the bulk-liquid template. This last step works today by hand: the files the commands write can be picked
   in that field.

The gradients take minutes per run on the CPU, so the window needs a worker with progress and a Stop button, as the Structure
window has. Size: about a week with tests on the argon runs that `tests/test_md_ff_surrogate.py` already has.

### Several runs in one table (row 3)

The analysis commands take any number of folders and print one table. The Runs step shows one run. A **Compare...** button there
could take the ticked runs of one kind and show the command's table, with Copy and Save, and for two solvation runs of one
molecule the partition coefficient. Compare repeats... (MD-REPEATS-1) already
puts slab runs of one liquid side by side. This should be the same window, not a second one.

### Gas and solvent runs of one list (row 7)

`build --phases gas,water` makes one run folder per phase and a paired table with the differences. In the window it would be a
tick box list of phases in the New job window, two jobs in the Jobs dock under one name, and the paired table opened in the
Table when both are done. The pairing is `pair`'s code. Size: one to two days, most of it the Jobs dock showing two runs as one.

<!-- parity tables: begin (scripts/write_parity_doc.py) -->

quantabench-cli has 119 commands and groups with 1156 options. 50 are in the window in full, 35 in part, 6 not at all, and 28 stay on the command line by choice. Of the 892 options of the commands in the window, 604 have a control, 55 are fixed there, 146 cannot be reached and 87 stay on the command line by choice.

## Every command

| Command | In the window | Where, or why not |
|---|---|---|
| `quantabench-cli` | in the window | Help > About QuantaBench |
| `doctor` | in the window | Tools > Hardware report |
| `build` | in the window, options missing | Pipeline dock, Build > New job..., Build > Run |
| `status` | in the window | Jobs dock, Library dock |
| `merge` | command line by choice | batch plumbing: joins the tables of a list that was split by hand with --chunk; a grid run merges by itself |
| `freq` | in the window, options missing | Build > New job... > Task: Frequencies + thermochemistry; Pipeline dock > Properties |
| `import` | in the window, options missing | File > Import calculation output... |
| `sample` | command line by choice | developer tool: picks a validation set from a Spartan table |
| `validate` | command line by choice | developer tool: compares a run with a Spartan table |
| `slab` | in the window | Build > Surface builder... |
| `md` | command line by choice | the group's own entry: it only lists its commands |
| `md smd` | in the window, options missing | Build > Surface builder... > Export LAMMPS SMD setup... |
| `md parse` | not in the window | the detachment work and peak force of a pull are not shown in the window |
| `md bulk-liquid` | in the window, options missing | Simulate dock > Set up: Bulk liquid (density, heat of vaporization) |
| `md bulk-properties` | in the window, options missing | Simulate dock > Runs > Bulk properties |
| `md structure` | in the window, options missing | Simulate dock > Runs > Structure... |
| `md solvation` | in the window, options missing | Simulate dock > Set up: Solvation energy |
| `md solvation-energy` | in the window, options missing | Simulate dock > Runs > Solvation energy |
| `md transport` | in the window, options missing | Simulate dock > Set up: Viscosity and diffusion |
| `md transport-properties` | in the window, options missing | Simulate dock > Runs > Viscosity |
| `md ff-gradients` | not in the window | force-field fitting has no window yet (design note below) |
| `md ff-reweight` | not in the window | force-field fitting has no window yet (design note below) |
| `md ff-step` | not in the window | the fit has no window yet (design note below); its result opens in Force fields > Parameters > Fits |
| `md ff-surrogate` | not in the window | the fit has no window yet (design note below); its result opens in Force fields > Parameters > Fits |
| `md water-slab` | in the window, options missing | Simulate dock > Set up: Film on water; Water and another liquid |
| `md water-slab-properties` | in the window, options missing | Simulate dock > Runs > Surface tension; Tools > Surface tension isotherm... > Add films from MD... |
| `md water-surface` | in the window, options missing | Simulate dock > Set up: Surface energy (one molecule through the surface) |
| `md surface-energy` | in the window, options missing | Simulate dock > Runs > Surface energy |
| `md write-up` | in the window | Simulate dock > Runs > Write up... |
| `md liquid-slab` | in the window, options missing | Simulate dock > Set up: Liquid slab (surface tension) |
| `md surface-tension` | in the window, options missing | Simulate dock > Runs > Surface tension |
| `md estimate` | in the window, options missing | Simulate dock > Review and write > Check (the run time on each machine) |
| `md run` | in the window, options missing | Simulate dock > Runs > Run; Simulate dock > Run MD folder...; Review and write > Write and run |
| `md resume` | in the window, options missing | Simulate dock > Runs > Run (Resume); Jobs dock > Resume |
| `md check` | in the window | Simulate dock > Review and write > Check |
| `md status` | in the window | Simulate dock > Runs; Jobs dock |
| `md pause` | in the window | Simulate dock > Runs > Pause, Stop now; Jobs dock |
| `md templates` | in the window | Simulate dock > Protocol > Template, with the ⓘ beside it |
| `md setup` | in the window, options missing | Simulate dock > Protocol > Template |
| `md compare` | in the window | Simulate dock > Runs > Compare repeats..., Tools > Compare MD repeats... |
| `md queue` | in the window | Run queue dock |
| `md queue list` | in the window | Run queue dock |
| `md queue add` | in the window | Run queue dock > Add runs..., Simulate > Runs > Add to queue |
| `md queue remove` | in the window | Run queue dock > Remove |
| `md queue move` | in the window | Run queue dock > Up, Down |
| `md queue retry` | in the window | Run queue dock > right-click a failed run > Try again |
| `md queue clear` | in the window | Run queue dock > right-click > Take the finished runs off the list |
| `md queue on-failure` | in the window | Run queue dock > After a failed run |
| `md queue start` | in the window | Run queue dock > Start |
| `md queue work` | command line by choice | machine set-up: what Start runs in the background |
| `md queue pause` | in the window | Run queue dock > Pause after this run |
| `md queue resume` | in the window | Run queue dock > Resume |
| `md queue hours` | in the window | Run queue dock > Times... |
| `md test-area` | not in the window | σ by the test-area method on saved frames: an expert cross-check with no button; an OpenMM run already writes its own test-area samples |
| `update` | in the window, options missing | Help > Check for updates... |
| `machines` | in the window, options missing | Machines dock |
| `machines pause` | in the window | Machines dock > Pause, Tools > Pause work |
| `machines resume` | in the window | Machines dock > Resume, Tools > Pause work, the status bar's button |
| `machines paused` | in the window | Machines dock > the line above the table, the Status column |
| `machines set` | in the window | Machines dock, the selected machine |
| `lanes` | command line by choice | developer tool: shows how a lane spec splits this machine |
| `worker` | command line by choice | machine set-up: the service another computer runs so that this one can send it jobs |
| `worker pause` | in the window | Machines dock > the arrow beside Pause > Pause its molecule jobs only |
| `worker resume` | in the window | Machines dock > Resume |
| `grid` | command line by choice | the group's own entry: it only lists its commands |
| `grid machines` | in the window | Machines dock > Check workers |
| `grid build` | in the window, options missing | Build > New job... > Run on: Auto or one machine. a job goes to one machine; splitting one list over several is batch plumbing |
| `grid status` | command line by choice | batch plumbing: a list split over several machines, with phases, attempts and a deadline; the Jobs dock follows the runs |
| `grid cancel` | command line by choice | batch plumbing: a list split over several machines, with phases, attempts and a deadline; the Jobs dock follows the runs |
| `grid merge` | command line by choice | batch plumbing: a list split over several machines, with phases, attempts and a deadline; the Jobs dock follows the runs |
| `batch` | command line by choice | the group's own entry: it only lists its commands |
| `batch run` | command line by choice | batch plumbing: a list split over several machines, with phases, attempts and a deadline; the Jobs dock follows the runs |
| `batch status` | command line by choice | batch plumbing: a list split over several machines, with phases, attempts and a deadline; the Jobs dock follows the runs |
| `timings` | command line by choice | developer tool: collects stage timings and refits the CREST cost model |
| `jobs` | command line by choice | the group's own entry: it only lists its commands |
| `jobs plan` | command line by choice | developer tool: the scheduler's plan for a list of jobs; the New job window shows the estimate of one job |
| `campaign` | command line by choice | the group's own entry: it only lists its commands |
| `campaign check` | command line by choice | batch plumbing: checks campaign.json before the agents start |
| `campaign work` | command line by choice | batch plumbing: the agent a machine runs |
| `campaign status` | in the window | Campaigns dock |
| `campaign pause` | in the window | Campaigns dock > Pause now |
| `campaign stop` | in the window | Campaigns dock > Stop after this run |
| `campaign resume` | in the window | Campaigns dock > Resume |
| `pair` | command line by choice | batch plumbing: one table of the gas and solvent runs that build --phases makes |
| `pubchem` | command line by choice | the group's own entry: it only lists its commands |
| `pubchem enrich` | command line by choice | batch plumbing for QSAR tables; Table > Look up measured values and Tools > Measured properties cover single look-ups |
| `pubchem targets` | command line by choice | batch plumbing for QSAR tables; its output joins the Table with Join columns from a CSV file |
| `pubchem lookup` | in the window, options missing | Molecules dock > Add (a name or CAS number); Tools > Measured properties... |
| `ff` | in the window | Force fields workspace |
| `ff build` | in the window | Force fields > Force field dock, Parameters > One molecule |
| `ff report` | in the window | Force fields > Force field dock > Add folder..., Parameters > One molecule |
| `ff table` | command line by choice | only for a computer without internet: the window fetches the table by itself the first time |
| `ff list` | in the window | Force fields > Force field dock > Force field and its info button, Parameters > Published values |
| `ff coverage` | in the window | Force fields > Force field dock > All molecules, Parameters > Molecules |
| `ff compare` | in the window | Force fields > Parameters > Compare |
| `ff torsion` | in the window | Force fields > Parameters > Fits |
| `ff fits` | in the window | Force fields > Parameters > Fits > Open > Fit to liquids... |
| `measured` | in the window, options missing | Tools > Measured properties...; for a list: Table > Look up measured values |
| `conformers` | command line by choice | the group's own entry: it only lists its commands |
| `conformers compare` | command line by choice | developer tool: compares two programs' conformer sets for validation |
| `scratch` | in the window, options missing | Tools > Settings... > Engines > Scratch folder, Keep job folders |
| `shortcuts` | in the window, options missing | Help > Create app shortcuts... |
| `sketcher` | in the window, options missing | Sketch dock (it offers the download) |
| `methods` | in the window | Help > Methods guide... (F1) |
| `guide` | in the window | Help > User guide... |
| `monitor` | in the window, options missing | Pipeline dock > Machine monitor; Machines dock |
| `review` | in the window, options missing | Build > Review molecules... (F6) |
| `monolayer` | in the window | Tools > Monolayer calculator... |
| `partition` | in the window | Tools > Partition coefficients...; for a list: Table > Compute more columns |
| `bond-strengths` | in the window | Tools > Bond strengths...; for a list: Table > Compute more columns |
| `columns` | in the window | Table dock > Columns > Compute more columns |
| `sheet` | in the window | Tools > Molecule sheet... |
| `pka` | in the window | Tools > pKa...; for a list: Table > Compute more columns |
| `binding` | in the window, options missing | Tools > Binding energy... |
| `isotherm` | in the window, options missing | Tools > Surface tension isotherm... |
| `surface-activity` | in the window, options missing | Tools > Molecule sheet... > Adsorption to the surface of water; Tools > Surface tension isotherm... > Estimate; Table > Compute more columns |
| `find` | in the window | Tools > Find a property... (Ctrl+Shift+F) |
| `mcp` | command line by choice | for an assistant such as Claude, not for the window: a Model Context Protocol server |
| `settings` | in the window, options missing | Tools > Settings... |

## The options that cannot be reached

| Command | Option | What the window does instead |
|---|---|---|
| `build` | `--freq-hessian` | the Hessian is always chosen automatically in the window |
| `build` | `--freq-imag-retries` | the window always uses the default of 3 |
| `build` | `--retry-failed` | a resumed run in the window skips the molecules that failed |
| `build` | `--force` | a run folder whose settings differ cannot be continued from the window |
| `build` | `--phases` | gas and solvent runs of one list, paired in one table: two jobs by hand in the window |
| `freq` | `--freq-hessian` | the Hessian is always chosen automatically in the window |
| `freq` | `--freq-imag-retries` | the window always uses the default of 3 |
| `freq` | `--as-is` | frequencies of a file's geometry as it is, without a conformer search |
| `freq` | `--no-opt` | with --as-is |
| `import` | `--sdf` | no SDF of all Spartan geometries |
| `import` | `--wide` | no QSAR table by level of theory |
| `import` | `--conformers` | always the lowest conformer per molecule |
| `md smd` | `--temperature` | 300 K |
| `md smd` | `--velocity` | 1e-4 Å/fs |
| `md smd` | `--spring` | 10 kcal/mol/Å² |
| `md smd` | `--distance` | 15 Å |
| `md smd` | `--graphite` | amber |
| `md smd` | `--force` | a set-up with a pre-flight error is not written |
| `md bulk-liquid` | `--ligpargen-charges` | LigParGen's charges as it gives them |
| `md bulk-liquid` | `--offxml` | OpenFF always with its default file |
| `md bulk-liquid` | `--pressure` | 1 atm |
| `md bulk-liquid` | `--conformer-window` | 3 kcal/mol |
| `md bulk-liquid` | `--conformers-from` | with --conformers |
| `md bulk-liquid` | `--gas-copies` | 64 copies |
| `md bulk-liquid` | `--frames-ps` | no frames, so md ff-gradients and md ff-reweight cannot use a run set up in the window |
| `md bulk-liquid` | `--density-ref` | only by the look-up, not typed |
| `md bulk-liquid` | `--dhvap-ref` | only by the look-up, not typed |
| `md bulk-liquid` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md bulk-properties` | `dirs` | one run at a time (Runs > Bulk properties); a table of several folders only on the command line |
| `md bulk-properties` | `--skip-ns` | the set-up's equilibration |
| `md structure` | `dirs` | one run at a time (Runs > Structure...); a table of several folders only on the command line |
| `md solvation` | `--pressure` | 1 atm |
| `md solvation` | `--edge` | by the cutoff and the molecule's length |
| `md solvation` | `--settle-ps` | 100 ps |
| `md solvation` | `--elec-steps` | 5 windows |
| `md solvation` | `--vdw-steps` | by the molecule's size |
| `md solvation` | `--reference` | only by the look-up, not typed |
| `md solvation` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md solvation-energy` | `dirs` | one run at a time (Runs > Solvation energy); two folders for a partition coefficient only on the command line |
| `md transport` | `--ligpargen-charges` | LigParGen's charges as it gives them |
| `md transport` | `--offxml` | OpenFF always with its default file |
| `md transport` | `--pressure` | 1 atm |
| `md transport` | `--width` | twice the cutoff + 6 Å |
| `md transport` | `--length` | 2.79 x the width |
| `md transport` | `--settle-ps` | 100 ps |
| `md transport` | `--viscosity-ref` | only by the look-up, not typed |
| `md transport` | `--diffusion-ref` | only by the look-up, not typed |
| `md transport` | `--density-ref` | only by the look-up, not typed |
| `md transport` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md transport-properties` | `dirs` | one run at a time (Runs > Viscosity); a table of several folders only on the command line |
| `md water-slab` | `--per-side` | the window takes the area per molecule, not a count |
| `md water-slab` | `--pressure` | 1 atm |
| `md water-slab` | `--reference-tension` | only by the look-up, not typed |
| `md water-slab` | `--frames-ps` | 10 ps |
| `md water-slab` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md water-slab-properties` | `dirs` | one run at a time (Runs > Surface tension); the Π-A table of several folders only on the command line |
| `md water-slab-properties` | `--csv` | with several folders |
| `md water-surface` | `--lateral` | by the cutoff and the molecule's length |
| `md water-surface` | `--depth` | 13 Å |
| `md water-surface` | `--height` | 14 Å, 6 for an ion |
| `md water-surface` | `--spacing` | 1.5 Å |
| `md water-surface` | `--settle-ps` | 200 ps |
| `md water-surface` | `--reference` | only by the look-up, not typed |
| `md water-surface` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md surface-energy` | `dirs` | one run at a time (Runs > Surface energy); a table of several folders only on the command line |
| `md liquid-slab` | `--ligpargen-charges` | LigParGen's charges as it gives them |
| `md liquid-slab` | `--offxml` | OpenFF always with its default file |
| `md liquid-slab` | `--disp-grid` | expert k-space setting |
| `md liquid-slab` | `--disp-gewald` | expert k-space setting |
| `md liquid-slab` | `--disp-spacing` | expert k-space setting |
| `md liquid-slab` | `--disp-accuracy` | expert k-space setting |
| `md liquid-slab` | `--coulomb-mesh` | expert k-space setting |
| `md liquid-slab` | `--frame-every` | 1000 steps |
| `md liquid-slab` | `--frame-keep-every` | the default thinning |
| `md liquid-slab` | `--frames-in-settle` | frames start with the production |
| `md liquid-slab` | `--kb-every` | every 20 steps |
| `md liquid-slab` | `--kb-every-double` | every 40 steps |
| `md liquid-slab` | `--sigma-precision` | auto |
| `md liquid-slab` | `--ta-every` | auto (every 200 fs) |
| `md liquid-slab` | `--mts-split` | nonbonded |
| `md liquid-slab` | `--openmm-platform` | auto |
| `md liquid-slab` | `--openmm-precision` | auto |
| `md liquid-slab` | `--conformer-window` | 3 kcal/mol |
| `md liquid-slab` | `--conformers-from` | with --conformers |
| `md liquid-slab` | `--anneal-temperature` | no melt-and-cool |
| `md liquid-slab` | `--anneal-ps` | with --anneal-temperature |
| `md liquid-slab` | `--cool-ps` | with --anneal-temperature |
| `md liquid-slab` | `--no-guard` | the guard is always on |
| `md liquid-slab` | `--guard-temperature` | default limits |
| `md liquid-slab` | `--guard-energy` | default limits |
| `md liquid-slab` | `--guard-bulk-temperature` | default limits |
| `md liquid-slab` | `--guard-bulk-density` | default limits |
| `md liquid-slab` | `--guard-bulk-plateau` | default limits |
| `md liquid-slab` | `--sigma-ref` | only by the look-up, not typed |
| `md liquid-slab` | `--density-ref` | only by the look-up, not typed |
| `md liquid-slab` | `--force` | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `md surface-tension` | `--skip-ns` | the set-up's settle time |
| `md surface-tension` | `--block-ns` | 1 ns |
| `md surface-tension` | `--rerun` | auto |
| `md surface-tension` | `--threads` | 2 |
| `md surface-tension` | `--kspace-accuracy` | the run's |
| `md surface-tension` | `--sigma-estimator` | on-the-fly |
| `md surface-tension` | `--no-isotropy` | always computed |
| `md surface-tension` | `--keep-frames` | frames are thinned as by default |
| `md estimate` | `--all-variants` | only the fastest |
| `md estimate` | `--include-unverified` | verified variants only |
| `md run` | `--engine` | a folder runs on the engine it was written for |
| `md run` | `--force` | a lock left by another machine cannot be taken over |
| `md resume` | `--engine` | a folder runs on the engine it was written for |
| `md resume` | `--force` | a lock left by another machine cannot be taken over |
| `md setup` | `--mts-split` | only what the template sets |
| `md setup` | `--force` | a set-up with a pre-flight error is not written from the window |
| `update` | `--upgrade-strategy` | the default strategy |
| `update` | `--reinstall` | only on the command line |
| `machines` | `--devices` | the default devices |
| `machines` | `--max-seconds` | the default limit |
| `machines` | `--bench-set` | the default set |
| `machines` | `--solvent` | the default |
| `machines` | `--md-size` | the default box |
| `machines` | `--md-variants` | the default variants |
| `machines` | `--md-threads` | the default |
| `grid build` | `--freq-hessian` | the Hessian is always chosen automatically in the window |
| `grid build` | `--freq-imag-retries` | the window always uses the default of 3 |
| `pubchem lookup` | `--offline` | only on the command line |
| `measured` | `--max-articles` | 40 |
| `measured` | `--offline` | only on the command line |
| `scratch` | `--clean` | cleaning left-behind job folders |
| `scratch` | `--older-than` | with --clean |
| `scratch` | `--dry-run` | with --clean |
| `shortcuts` | `--remove` | only on the command line |
| `sketcher` | `--from-zip` | only on the command line |
| `sketcher` | `--force` | only on the command line |
| `sketcher` | `--use` | a folder of your own |
| `monitor` | `--per-cpu` | one line per machine |
| `monitor` | `--set` | only on the command line |
| `monitor` | `--machine` | only on the command line |
| `review` | `--freq-hessian` | the Hessian is always chosen automatically in the window |
| `review` | `--freq-imag-retries` | the window always uses the default of 3 |
| `review` | `--phase` | one phase at a time |
| `binding` | `--list` | one molecule at a time in the window |
| `isotherm` | `--ions` | Gibbs' n other than 1 or 2 |
| `isotherm` | `--concentration` | the column is found by its title, or the first |
| `isotherm` | `--tension` | the column is found by its title, or the second |
| `surface-activity` | `--at` | the surface tension at a typed concentration |
| `surface-activity` | `--curve` | the estimated curve as a file |
| `settings` | `--md-sigma-error` | which error bar σ is reported with |

## Option by option

### `quantabench-cli`

Help > About QuantaBench.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--version` | control | Help > About QuantaBench shows the version |

### `doctor`

Tools > Hardware report.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--bench` | control | Machines dock > Benchmark this computer |
| `--json` | command line by choice | output for scripts |

### `build`

Pipeline dock, Build > New job..., Build > Run.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | Molecules dock: Add, paste, sketch |
| `--file` | control | File > Open... |
| `--smiles-col` | control | Pipeline dock > Input > Table SMILES column |
| `--id-col` | control | Pipeline dock > Input > Table ID column |
| `--sheet` | control | Pipeline dock > Input > Excel sheet |
| `--smiles-pref` | control | Pipeline dock > Input > SMILES preference |
| `--no-keep-coords` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-grow-h` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-convert-2d` | control | Import Options dialog, Tools > Settings... > Import |
| `--filter` | control | Import Options dialog: Water, acids, counter-ions, largest fragment |
| `--label-order` | control | Import Options dialog: Label atoms in read or standard order |
| `--same-structures` | control | Import Options dialog: Separate molecules or Conformers of one molecule |
| `--no-post-fields` | control | Import Options dialog: Post data fields |
| `--name-field` | control | Import Options dialog: Name field |
| `--import-options` | command line by choice | the same choices in one string, for scripts |
| `--method` | control | Build > New job... > Level of theory |
| `--solvent` | control | Build > New job... > Solvent |
| `--solvation-model` | control | Build > New job... > Solvation model |
| `--optimizer` | fixed in the window | the engine's own optimizer where it has one (the setting optimizer in settings.json) |
| `--fmax` | control | Pipeline dock > Refinement > Force convergence |
| `--threads` | control | Build > New job... > Threads |
| `--gpu` | control | Build > New job... > GPU |
| `--gpu-env` | control | Tools > Settings... > Performance > GPU environment |
| `--out` | control | Tools > Settings... > General > output folder |
| `--ph` | control | Pipeline dock > Standardize & protonate > pH |
| `--conformers` | control | Build > New job... > Search |
| `--crest-min-rotors` | control | Build > New job... > CREST from |
| `--no-crest-with-rdkit` | control | Build > New job... > Add RDKit's conformers to CREST's pool |
| `--crest-method` | control | Build > New job... > CREST level |
| `--crest-full` | control | Build > New job... > Quick, unticked |
| `--molecule-timeout` | control | Build > New job... > Time limit per molecule |
| `--crest-fallback` | control | Pipeline dock > Conformer search > If CREST fails, use RDKit's conformers |
| `--qm` | control | Build > New job... > DFT on the lowest conformers, Functional / basis |
| `--qm-task` | control | Build > New job... > Task (DFT) |
| `--qm-top` | control | Build > New job... > Conformers (DFT) |
| `--no-qm-freq` | control | Pipeline dock > QM (DFT) > Frequencies + thermochemistry |
| `--no-cubes` | control | Pipeline dock > QM (DFT) > Density/ESP cubes + surfaces |
| `--no-keep-cubes` | control | Pipeline dock > QM (DFT) > Keep the cube files |
| `--no-qm-properties` | control | Pipeline dock > QM (DFT) > Properties |
| `--qm-memory` | control | Build > New job... > Memory per DFT job |
| `--no-qm-polarizability` | control | Pipeline dock > QM (DFT) > Polarizability |
| `--no-protonate` | control | Pipeline dock > Standardize & protonate > Assign protonation state |
| `--protonation` | control | Pipeline dock > Standardize & protonate > Method |
| `--strip` | control | Tools > Settings... > Build: Strip water, Strip acids, counter-ions |
| `--no-counterion-entries` | control | Tools > Settings... > Build > Keep the counter-ions as separate entries |
| `--ring-conformers` | control | Tools > Settings... > Build > Ring conformers |
| `--twist-boat-seeds` | control | Tools > Settings... > Build > Twist-boat seeds |
| `--max-confs` | control | Pipeline dock > Conformer search > Max conformers |
| `--refine-top` | control | Pipeline dock > Refinement > Refine lowest |
| `--window` | control | Pipeline dock > Conformer search > Energy window |
| `--rank` | control | Build > New job... > Rank step |
| `--rank-window` | control | Pipeline dock > Conformer ranking > Rank window |
| `--formats` | control | Pipeline dock > Export |
| `--batched` | control | Pipeline dock > Refinement > Conformer batching |
| `--no-freq` | control | Pipeline dock > Properties > Frequencies + thermochemistry |
| `--freq-hessian` | not reachable | the Hessian is always chosen automatically in the window |
| `--symmetry-number` | control | Pipeline dock > Properties > Symmetry number |
| `--temperature` | control | Pipeline dock > Properties > Temperature |
| `--freq-imag-retries` | not reachable | the window always uses the default of 3 |
| `--lanes` | control | Tools > Settings... > Performance > Parallel lanes, Lane spec |
| `--no-speed-aware-lanes` | control | Tools > Settings... > Performance > Speed-aware lanes |
| `--no-dynamic-threads` | control | Tools > Settings... > Performance > Dynamic CREST threads |
| `--chunk-weights` | command line by choice | batch plumbing: the grid sets it for a share |
| `--run-dir` | control | File > Open run folder..., Build > Resume run folder |
| `--resume` | control | Build > Resume run folder, Library dock > Resume |
| `--chunk` | command line by choice | batch plumbing: one share of a list split by hand |
| `--retry-failed` | not reachable | a resumed run in the window skips the molecules that failed |
| `--force` | not reachable | a run folder whose settings differ cannot be continued from the window |
| `--memory-budget` | control | Build > New job... > Memory budget, tight binding |
| `--priority` | control | Build > New job... > Priority |
| `--free-threads` | control | Tools > Settings... > Performance > Leave free |
| `--no-review` | control | Build > Review before each run |
| `--phases` | not reachable | gas and solvent runs of one list, paired in one table: two jobs by hand in the window |

### `status`

Jobs dock, Library dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `run_dir` | control | the job's row in the Jobs dock; File > Open run folder... |

### `freq`

Build > New job... > Task: Frequencies + thermochemistry; Pipeline dock > Properties. As `build` where a line is not given.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | Molecules dock: Add, paste, sketch |
| `--file` | control | File > Open... |
| `--smiles-col` | control | Pipeline dock > Input > Table SMILES column |
| `--id-col` | control | Pipeline dock > Input > Table ID column |
| `--sheet` | control | Pipeline dock > Input > Excel sheet |
| `--smiles-pref` | control | Pipeline dock > Input > SMILES preference |
| `--no-keep-coords` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-grow-h` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-convert-2d` | control | Import Options dialog, Tools > Settings... > Import |
| `--filter` | control | Import Options dialog: Water, acids, counter-ions, largest fragment |
| `--label-order` | control | Import Options dialog: Label atoms in read or standard order |
| `--same-structures` | control | Import Options dialog: Separate molecules or Conformers of one molecule |
| `--no-post-fields` | control | Import Options dialog: Post data fields |
| `--name-field` | control | Import Options dialog: Name field |
| `--import-options` | command line by choice | the same choices in one string, for scripts |
| `--method` | control | Build > New job... > Level of theory |
| `--solvent` | control | Build > New job... > Solvent |
| `--solvation-model` | control | Build > New job... > Solvation model |
| `--optimizer` | fixed in the window | the engine's own optimizer where it has one (the setting optimizer in settings.json) |
| `--fmax` | control | Pipeline dock > Refinement > Force convergence |
| `--threads` | control | Build > New job... > Threads |
| `--gpu` | control | Build > New job... > GPU |
| `--gpu-env` | control | Tools > Settings... > Performance > GPU environment |
| `--out` | control | Tools > Settings... > General > output folder |
| `--freq-hessian` | not reachable | the Hessian is always chosen automatically in the window |
| `--symmetry-number` | control | Pipeline dock > Properties > Symmetry number |
| `--temperature` | control | Pipeline dock > Properties > Temperature |
| `--freq-imag-retries` | not reachable | the window always uses the default of 3 |
| `--max-confs` | control | Pipeline dock > Conformer search > Max conformers |
| `--refine-top` | control | Pipeline dock > Refinement > Refine lowest |
| `--as-is` | not reachable | frequencies of a file's geometry as it is, without a conformer search |
| `--no-opt` | not reachable | with --as-is |
| `--charge` | control | Build > New job... > charge |
| `--multiplicity` | control | Build > New job... > multiplicity |
| `--verbose` | command line by choice | more text in the terminal |

### `import`

File > Import calculation output....

| Option | In the window | Where, or what instead |
|---|---|---|
| `files` | control | the file dialog |
| `--out` | fixed in the window | a new run folder in the output folder |
| `--formats` | fixed in the window | the default formats |
| `--table` | fixed in the window | spartan.csv in the run folder |
| `--sdf` | not reachable | no SDF of all Spartan geometries |
| `--wide` | not reachable | no QSAR table by level of theory |
| `--conformers` | not reachable | always the lowest conformer per molecule |
| `--verbose` | command line by choice | more text in the terminal |

### `slab`

Build > Surface builder....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--nx` | control | Cells along x |
| `--ny` | control | Cells along y |
| `--layers` | control | Graphene layers |
| `--vacuum` | control | Vacuum above surface |
| `--fix-layers` | control | Fixed bottom layers |
| `--molecule` | control | the molecule selected in the Molecules dock |
| `--method` | fixed in the window | the geometry the molecule has in the window |
| `--height` | control | Gap above surface |
| `--orientation` | control | Orientation |
| `--output` | control | Save... |
| `--lammps-dir` | control | Export LAMMPS SMD setup... |
| `--lammps-gpu` | fixed in the window | from this computer's LAMMPS |

### `md smd`

Build > Surface builder... > Export LAMMPS SMD setup....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--system` | control | the system built in the Surface builder |
| `--out` | control | the folder dialog |
| `--temperature` | not reachable | 300 K |
| `--velocity` | not reachable | 1e-4 Å/fs |
| `--spring` | not reachable | 10 kcal/mol/Å² |
| `--distance` | not reachable | 15 Å |
| `--graphite` | not reachable | amber |
| `--gpu` | fixed in the window | from this computer's LAMMPS |
| `--run` | command line by choice | blocks the terminal for a short check; the window runs the folder as a job |
| `--force` | not reachable | a set-up with a pre-flight error is not written |

### `md bulk-liquid`

Simulate dock > Set up: Bulk liquid (density, heat of vaporization).

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--ff` | control | Force field > Force field |
| `--ff-charges` | control | Force field > More options > Charges |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--ligpargen-charges` | not reachable | LigParGen's charges as it gives them |
| `--offxml` | not reachable | OpenFF always with its default file |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--temperature` | control | System > Temperature |
| `--pressure` | not reachable | 1 atm |
| `--molecules` | control | System > Liquid > Number of molecules |
| `--density` | control | System > Density (Pack at) |
| `--packing` | control | System > Packing |
| `--conformers` | control | System > Starting shapes |
| `--stereo` | control | System > Open stereo |
| `--conformer-window` | not reachable | 3 kcal/mol |
| `--conformers-from` | not reachable | with --conformers |
| `--equil-ns` | control | Protocol > Equilibration |
| `--production-ns` | control | Protocol > Production |
| `--timestep` | control | Protocol > Time step |
| `--long-range` | control | Force field > Van der Waals |
| `--cutoff` | control | Force field > LJ cutoff |
| `--no-gas` | control | Protocol > Gas phase > Run, unticked |
| `--gas-copies` | not reachable | 64 copies |
| `--gas-ns` | control | Protocol > Gas phase |
| `--frames-ps` | not reachable | no frames, so md ff-gradients and md ff-reweight cannot use a run set up in the window |
| `--engine` | control | Engine > MD engine |
| `--seed` | control | Protocol > Seed |
| `--density-ref` | not reachable | only by the look-up, not typed |
| `--dhvap-ref` | not reachable | only by the look-up, not typed |
| `--ref-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |

### `md bulk-properties`

Simulate dock > Runs > Bulk properties.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Bulk properties); a table of several folders only on the command line |
| `--skip-ns` | not reachable | the set-up's equilibration |
| `--json` | command line by choice | output for scripts |

### `md structure`

Simulate dock > Runs > Structure....

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Structure...); a table of several folders only on the command line |
| `--frames` | control | Frames |
| `--r-max` | control | g(r) out to |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `md solvation`

Simulate dock > Set up: Solvation energy.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--solvent` | control | System > In |
| `--solvent-name` | fixed in the window | from the SMILES |
| `--solvent-density` | control | System > Density (Pack at) |
| `--water` | control | System > Water model |
| `--ff` | control | Force field > Force field |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--temperature` | control | System > Temperature |
| `--pressure` | not reachable | 1 atm |
| `--edge` | not reachable | by the cutoff and the molecule's length |
| `--cutoff` | control | Force field > LJ cutoff |
| `--window-ns` | control | Protocol > Each window |
| `--settle-ps` | not reachable | 100 ps |
| `--equil-ns` | control | Protocol > Equilibration |
| `--elec-steps` | not reachable | 5 windows |
| `--vdw-steps` | not reachable | by the molecule's size |
| `--timestep` | control | Protocol > Time step |
| `--reference` | not reachable | only by the look-up, not typed |
| `--reference-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--seed` | control | Protocol > Seed |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |

### `md solvation-energy`

Simulate dock > Runs > Solvation energy.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Solvation energy); two folders for a partition coefficient only on the command line |
| `--json` | command line by choice | output for scripts |

### `md transport`

Simulate dock > Set up: Viscosity and diffusion.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--ff` | control | Force field > Force field |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--ligpargen-charges` | not reachable | LigParGen's charges as it gives them |
| `--offxml` | not reachable | OpenFF always with its default file |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--temperature` | control | System > Temperature |
| `--pressure` | not reachable | 1 atm |
| `--width` | not reachable | twice the cutoff + 6 Å |
| `--length` | not reachable | 2.79 x the width |
| `--accelerations` | control | Protocol > Accelerations |
| `--flow-ns` | control | Protocol > Flow, each force |
| `--settle-ps` | not reachable | 100 ps |
| `--equil-ns` | control | Protocol > Equilibration |
| `--volume-ns` | control | Protocol > Mean volume |
| `--density` | control | System > Density (Pack at) |
| `--packing` | control | System > Packing |
| `--conformers` | control | System > Starting shapes |
| `--stereo` | control | System > Open stereo |
| `--timestep` | control | Protocol > Time step |
| `--long-range` | control | Force field > Van der Waals |
| `--cutoff` | control | Force field > LJ cutoff |
| `--engine` | control | Engine > MD engine |
| `--seed` | control | Protocol > Seed |
| `--viscosity-ref` | not reachable | only by the look-up, not typed |
| `--diffusion-ref` | not reachable | only by the look-up, not typed |
| `--density-ref` | not reachable | only by the look-up, not typed |
| `--ref-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |

### `md transport-properties`

Simulate dock > Runs > Viscosity.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Viscosity); a table of several folders only on the command line |
| `--json` | command line by choice | output for scripts |

### `md water-slab`

Simulate dock > Set up: Film on water; Water and another liquid.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--area` | control | System > Film > Å² per molecule |
| `--per-side` | not reachable | the window takes the area per molecule, not a count |
| `--water` | control | System > Water model |
| `--cation` | control | System > Counter-ion |
| `--ff` | control | Force field > Force field |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--temperature` | control | System > Temperature |
| `--lateral` | control | System > Box (lateral) |
| `--thickness` | control | System > Water |
| `--vacuum` | control | System > Vacuum |
| `--oil` | control | Set up: Water and another liquid, with the selected molecule |
| `--oil-name` | fixed in the window | the molecule's name |
| `--oil-thickness` | control | System > The liquid |
| `--oil-density` | control | System > Density (Pack at) |
| `--pressure` | not reachable | 1 atm |
| `--reference-tension` | not reachable | only by the look-up, not typed |
| `--reference-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--cutoff` | control | Force field > LJ cutoff |
| `--settle-ns` | control | Protocol > Settle |
| `--production-ns` | control | Protocol > Production |
| `--timestep` | control | Protocol > Time step |
| `--frames-ps` | not reachable | 10 ps |
| `--seed` | control | Protocol > Seed |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |

### `md water-slab-properties`

Simulate dock > Runs > Surface tension; Tools > Surface tension isotherm... > Add films from MD....

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Surface tension); the Π-A table of several folders only on the command line |
| `--csv` | not reachable | with several folders |
| `--json` | command line by choice | output for scripts |

### `md water-surface`

Simulate dock > Set up: Surface energy (one molecule through the surface).

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--water` | control | System > Water model |
| `--ff` | control | Force field > Force field |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--cation` | control | System > Counter-ion |
| `--temperature` | control | System > Temperature |
| `--lateral` | not reachable | by the cutoff and the molecule's length |
| `--per-side` | control | System > Molecules |
| `--thickness` | control | System > Water |
| `--depth` | not reachable | 13 Å |
| `--height` | not reachable | 14 Å, 6 for an ion |
| `--spacing` | not reachable | 1.5 Å |
| `--cutoff` | control | Force field > LJ cutoff |
| `--window-ns` | control | Protocol > Each window |
| `--settle-ps` | not reachable | 200 ps |
| `--equil-ns` | control | Protocol > Equilibration |
| `--timestep` | control | Protocol > Time step |
| `--reference` | not reachable | only by the look-up, not typed |
| `--reference-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--seed` | control | Protocol > Seed |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |

### `md surface-energy`

Simulate dock > Runs > Surface energy.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | not reachable | one run at a time (Runs > Surface energy); a table of several folders only on the command line |
| `--json` | command line by choice | output for scripts |

### `md write-up`

Simulate dock > Runs > Write up....

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | control | the list of runs, Add folder... |
| `--cite` | control | the citation style list |
| `--out` | control | Save report... |
| `--csv` | control | Save table... |
| `--bib` | control | Save references... |
| `--text` | control | Copy paragraphs |
| `--finished` | control | All finished |

### `md liquid-slab`

Simulate dock > Set up: Liquid slab (surface tension).

| Option | In the window | Where, or what instead |
|---|---|---|
| `--smiles` | control | System > Molecule (Use selected) |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--out` | control | Review and write > Folder |
| `--ff` | control | Force field > Force field |
| `--ff-charges` | control | Force field > More options > Charges |
| `--fccf-torsion` | control | Force field > F-C-C-F torsion |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--ligpargen-charges` | not reachable | LigParGen's charges as it gives them |
| `--offxml` | not reachable | OpenFF always with its default file |
| `--overrides` | control | Force field > More options > Parameter overrides |
| `--long-range` | control | Force field > Van der Waals |
| `--cutoff` | control | Force field > LJ cutoff |
| `--purpose` | control | Force field > Purpose |
| `--gpu` | fixed in the window | this computer's engine (Engine > Accelerator picks the run's variant) |
| `--coulomb-accuracy` | control | Force field > Electrostatics (PPPM accuracy) |
| `--disp-grid` | not reachable | expert k-space setting |
| `--disp-gewald` | not reachable | expert k-space setting |
| `--disp-spacing` | not reachable | expert k-space setting |
| `--disp-accuracy` | not reachable | expert k-space setting |
| `--coulomb-mesh` | not reachable | expert k-space setting |
| `--dispersion` | command line by choice | the older one-word form of --long-range and --cutoff |
| `--engine` | control | Engine > MD engine |
| `--frame-every` | not reachable | 1000 steps |
| `--frame-keep-every` | not reachable | the default thinning |
| `--frames-in-settle` | not reachable | frames start with the production |
| `--kb-every` | not reachable | every 20 steps |
| `--kb-every-double` | not reachable | every 40 steps |
| `--sigma-precision` | not reachable | auto |
| `--ta-every` | not reachable | auto (every 200 fs) |
| `--mts` | control | Protocol > Multiple time stepping (Default or Off) |
| `--mts-split` | not reachable | nonbonded |
| `--openmm-platform` | not reachable | auto |
| `--openmm-precision` | not reachable | auto |
| `--size` | control | System > Box (lateral) |
| `--molecules` | control | System > Liquid > Number of molecules |
| `--lateral` | control | System > Box (lateral) > Custom |
| `--thickness` | control | System > Liquid > Slab thickness |
| `--vacuum` | control | System > Vacuum |
| `--temperature` | control | System > Temperature |
| `--density` | control | System > Density (Pack at) |
| `--packing` | control | System > Packing |
| `--orientation` | control | System > Start |
| `--conformers` | control | System > Starting shapes |
| `--stereo` | control | System > Open stereo |
| `--conformer-window` | not reachable | 3 kcal/mol |
| `--conformers-from` | not reachable | with --conformers |
| `--anneal-temperature` | not reachable | no melt-and-cool |
| `--anneal-ps` | not reachable | with --anneal-temperature |
| `--cool-ps` | not reachable | with --anneal-temperature |
| `--no-guard` | not reachable | the guard is always on |
| `--guard-temperature` | not reachable | default limits |
| `--guard-energy` | not reachable | default limits |
| `--guard-bulk-temperature` | not reachable | default limits |
| `--guard-bulk-density` | not reachable | default limits |
| `--guard-bulk-plateau` | not reachable | default limits |
| `--bulk-ns` | control | Protocol > Bulk NPT |
| `--settle-ns` | control | Protocol > Slab: settle |
| `--production-ns` | control | Protocol > Slab: production |
| `--seed` | control | Protocol > Seed |
| `--sigma-ref` | not reachable | only by the look-up, not typed |
| `--density-ref` | not reachable | only by the look-up, not typed |
| `--ref-note` | fixed in the window | written by the look-up |
| `--refs` | control | Protocol > Look up measured values to compare with |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window (Apply fix instead) |
| `--list-ff` | control | Force field > Force field lists them; Check typing says what is installed |
| `--run` | command line by choice | blocks the terminal for a short check; the window has Write and run |
| `--run-var` | command line by choice | with --run |

### `md surface-tension`

Simulate dock > Runs > Surface tension.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the selected run |
| `--skip-ns` | not reachable | the set-up's settle time |
| `--block-ns` | not reachable | 1 ns |
| `--json` | command line by choice | output for scripts |
| `--rerun` | not reachable | auto |
| `--threads` | not reachable | 2 |
| `--kspace-accuracy` | not reachable | the run's |
| `--sigma-estimator` | not reachable | on-the-fly |
| `--sigma-error` | fixed in the window | the setting md_sigma_error, which only settings --md-sigma-error changes |
| `--no-isotropy` | not reachable | always computed |
| `--keep-frames` | not reachable | frames are thinned as by default |

### `md estimate`

Simulate dock > Review and write > Check (the run time on each machine).

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the set-up in the form |
| `--atoms` | command line by choice | an estimate without a set-up |
| `--ns` | command line by choice | an estimate without a set-up |
| `--dispersion` | fixed in the window | the set-up's |
| `--geometry` | fixed in the window | the set-up's |
| `--machine` | fixed in the window | every machine |
| `--all-variants` | not reachable | only the fastest |
| `--include-unverified` | not reachable | verified variants only |
| `--json` | command line by choice | output for scripts |

### `md run`

Simulate dock > Runs > Run; Simulate dock > Run MD folder...; Review and write > Write and run.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the selected run, or the folder dialog |
| `--variant` | control | Engine > Accelerator |
| `--engine` | not reachable | a folder runs on the engine it was written for |
| `--threads` | control | Engine > CPU threads |
| `--priority` | fixed in the window | the settings' |
| `--lammps` | control | Tools > Settings... > Engines > LAMMPS |
| `--detach` | fixed in the window | always its own process |
| `--force` | not reachable | a lock left by another machine cannot be taken over |
| `--ignore-preflight` | control | the pre-flight dialog asks before it starts |

### `md resume`

Simulate dock > Runs > Run (Resume); Jobs dock > Resume. As `md run` where a line is not given.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the selected run, or the folder dialog |
| `--variant` | control | Engine > Accelerator |
| `--engine` | not reachable | a folder runs on the engine it was written for |
| `--threads` | control | Engine > CPU threads |
| `--priority` | fixed in the window | the settings' |
| `--lammps` | control | Tools > Settings... > Engines > LAMMPS |
| `--detach` | fixed in the window | always its own process |
| `--force` | not reachable | a lock left by another machine cannot be taken over |
| `--ignore-preflight` | control | the pre-flight dialog asks before it starts |
| `--after-blowup` | control | Jobs dock > Resume asks after a blow-up |

### `md check`

Simulate dock > Review and write > Check.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the set-up in the form; a folder's checks when it is run |
| `--all` | control | Show the checks that passed |
| `--json` | command line by choice | output for scripts |
| `--no-after` | fixed in the window | both kinds |
| `--lammps` | fixed in the window | the LAMMPS of the settings |

### `md status`

Simulate dock > Runs; Jobs dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the selected run |
| `--json` | command line by choice | output for scripts |

### `md pause`

Simulate dock > Runs > Pause, Stop now; Jobs dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `dir` | control | the selected run |
| `--now` | control | Stop now |

### `md templates`

Simulate dock > Protocol > Template, with the ⓘ beside it.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the list |
| `--json` | command line by choice | output for scripts |

### `md setup`

Simulate dock > Protocol > Template.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--template` | control | Protocol > Template |
| `--smiles` | control | System > Molecule |
| `--name` | fixed in the window | the molecule's name |
| `--out` | control | Review and write > Folder |
| `--lateral` | control | System > Box (lateral) |
| `--molecules` | control | System > Liquid |
| `--thickness` | control | System > Liquid |
| `--temperature` | control | System > Temperature |
| `--production-ns` | control | Protocol |
| `--engine` | control | Engine > MD engine |
| `--gpu` | fixed in the window | this computer's engine |
| `--seed` | control | Protocol > Seed |
| `--refs` | control | Protocol > Look up measured values |
| `--conformers` | control | System > Starting shapes |
| `--stereo` | control | System > Open stereo |
| `--ether-torsions` | control | Force field > Perfluoroether torsions |
| `--mts` | control | Protocol > Multiple time stepping (Default or Off) |
| `--mts-split` | not reachable | only what the template sets |
| `--check` | control | Review and write > Check |
| `--force` | not reachable | a set-up with a pre-flight error is not written from the window |

### `md compare`

Simulate dock > Runs > Compare repeats..., Tools > Compare MD repeats....

| Option | In the window | Where, or what instead |
|---|---|---|
| `dirs` | control | the list of runs, with a box that ticks every run of one liquid |
| `--json` | command line by choice | output for scripts |
| `--markdown` | control | Copy or Save as Markdown |
| `--out` | control | Save |
| `--no-structure` | fixed in the window | the structures are always read |
| `--quiet` | command line by choice | progress text of the terminal |

### `md queue list`

Run queue dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `--json` | command line by choice | output for scripts |
| `--log` | control | Log |

### `md queue add`

Run queue dock > Add runs..., Simulate > Runs > Add to queue.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `dirs` | control | the list, Folder... |
| `--first` | control | Before the runs that wait |
| `--variant` | control | More options > Engine variant |
| `--priority` | control | More options > Priority |
| `--no-analysis` | control | Make each run's analysis when it is done |
| `--code` | control | More options > Runs with (a code folder beside the runs, or this QuantaBench) |
| `--start` | control | Start |

### `md queue remove`

Run queue dock > Remove.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `runs` | control | the selected runs |

### `md queue move`

Run queue dock > Up, Down.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `run` | control | the selected run |
| `place` | control | Up, Down |

### `md queue retry`

Run queue dock > right-click a failed run > Try again.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `run` | control | the run clicked |

### `md queue clear`

Run queue dock > right-click > Take the finished runs off the list.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |

### `md queue on-failure`

Run queue dock > After a failed run.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `what` | control | After a failed run |

### `md queue start`

Run queue dock > Start.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--stay` | command line by choice | for a log-in task |

### `md queue pause`

Run queue dock > Pause after this run.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `--now` | control | Pause now |
| `--at` | control | Times... > Pause once at |

### `md queue resume`

Run queue dock > Resume.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `--at` | control | Times... > Go on once at |

### `md queue hours`

Run queue dock > Times....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--machine` | control | Computer |
| `hours` | control | Works |
| `--finish-first` | control | Let the current run finish first |
| `--checkpoint` | control | Let the current run finish first |

### `update`

Help > Check for updates....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--check` | control | the dialog shows what is new first |
| `--upgrade-packages` | control | the dialog's package choice |
| `--upgrade-strategy` | not reachable | the default strategy |
| `--reinstall` | not reachable | only on the command line |
| `--restart-worker` | fixed in the window | the dialog restarts this computer's worker |

### `machines`

Machines dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--refresh` | control | Check workers |
| `--bench` | control | Benchmark this computer, Run MD benchmark |
| `--devices` | not reachable | the default devices |
| `--max-seconds` | not reachable | the default limit |
| `--bench-set` | not reachable | the default set |
| `--solvent` | not reachable | the default |
| `--md-size` | not reachable | the default box |
| `--md-variants` | not reachable | the default variants |
| `--md-lammps` | control | Tools > Settings... > Engines > LAMMPS |
| `--md-threads` | not reachable | the default |
| `--wsl` | command line by choice | machine set-up: benchmarks the WSL side of a Windows computer |
| `--json` | command line by choice | output for scripts |

### `machines pause`

Machines dock > Pause, Tools > Pause work.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the machine's row |
| `--all` | control | Pause every computer |
| `--drain` | control | Pause |
| `--now` | control | the arrow beside Pause > Pause now |

### `machines resume`

Machines dock > Resume, Tools > Pause work, the status bar's button.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the machine's row |
| `--all` | control | Resume every computer |

### `machines paused`

Machines dock > the line above the table, the Status column.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--json` | command line by choice | output for scripts |

### `machines set`

Machines dock, the selected machine.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the selected row |
| `--priority` | control | Run priority |
| `--free-threads` | control | Free threads |
| `--max-cpu` | control | Max CPU |
| `--lanes` | control | Lanes |
| `--split` | control | Split |
| `--weight` | control | Split > Manual weight |
| `--no-pause-on-battery` | control | Pause its worker while it runs on battery |
| `--window` | control | Time window |

### `worker pause`

Machines dock > the arrow beside Pause > Pause its molecule jobs only.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the machine's row |
| `--drain` | control | Pause its molecule jobs only |
| `--now` | control | Pause its molecule jobs only, now |
| `--worker` | command line by choice | machine set-up |
| `--state-dir` | command line by choice | machine set-up |
| `--allow-any-host` | command line by choice | machine set-up |

### `worker resume`

Machines dock > Resume.

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the selected machine |
| `--worker` | command line by choice | machine set-up |
| `--state-dir` | command line by choice | machine set-up |
| `--allow-any-host` | command line by choice | machine set-up |

### `grid machines`

Machines dock > Check workers.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--worker` | command line by choice | machine set-up |
| `--allow-any-host` | command line by choice | machine set-up |
| `--timeout` | fixed in the window | the default |
| `--json` | command line by choice | output for scripts |

### `grid build`

Build > New job... > Run on: Auto or one machine. As `build` where a line is not given.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | Molecules dock: Add, paste, sketch |
| `--file` | control | File > Open... |
| `--smiles-col` | control | Pipeline dock > Input > Table SMILES column |
| `--id-col` | control | Pipeline dock > Input > Table ID column |
| `--sheet` | control | Pipeline dock > Input > Excel sheet |
| `--smiles-pref` | control | Pipeline dock > Input > SMILES preference |
| `--no-keep-coords` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-grow-h` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-convert-2d` | control | Import Options dialog, Tools > Settings... > Import |
| `--filter` | control | Import Options dialog: Water, acids, counter-ions, largest fragment |
| `--label-order` | control | Import Options dialog: Label atoms in read or standard order |
| `--same-structures` | control | Import Options dialog: Separate molecules or Conformers of one molecule |
| `--no-post-fields` | control | Import Options dialog: Post data fields |
| `--name-field` | control | Import Options dialog: Name field |
| `--import-options` | command line by choice | the same choices in one string, for scripts |
| `--method` | control | Build > New job... > Level of theory |
| `--solvent` | control | Build > New job... > Solvent |
| `--solvation-model` | control | Build > New job... > Solvation model |
| `--optimizer` | fixed in the window | the engine's own optimizer where it has one (the setting optimizer in settings.json) |
| `--fmax` | control | Pipeline dock > Refinement > Force convergence |
| `--threads` | control | Build > New job... > Threads |
| `--gpu` | control | Build > New job... > GPU |
| `--gpu-env` | control | Tools > Settings... > Performance > GPU environment |
| `--out` | control | Tools > Settings... > General > output folder |
| `--ph` | control | Pipeline dock > Standardize & protonate > pH |
| `--conformers` | control | Build > New job... > Search |
| `--crest-min-rotors` | control | Build > New job... > CREST from |
| `--no-crest-with-rdkit` | control | Build > New job... > Add RDKit's conformers to CREST's pool |
| `--crest-method` | control | Build > New job... > CREST level |
| `--crest-full` | control | Build > New job... > Quick, unticked |
| `--molecule-timeout` | control | Build > New job... > Time limit per molecule |
| `--crest-fallback` | control | Pipeline dock > Conformer search > If CREST fails, use RDKit's conformers |
| `--qm` | control | Build > New job... > DFT on the lowest conformers, Functional / basis |
| `--qm-task` | control | Build > New job... > Task (DFT) |
| `--qm-top` | control | Build > New job... > Conformers (DFT) |
| `--no-qm-freq` | control | Pipeline dock > QM (DFT) > Frequencies + thermochemistry |
| `--no-cubes` | control | Pipeline dock > QM (DFT) > Density/ESP cubes + surfaces |
| `--no-keep-cubes` | control | Pipeline dock > QM (DFT) > Keep the cube files |
| `--no-qm-properties` | control | Pipeline dock > QM (DFT) > Properties |
| `--qm-memory` | control | Build > New job... > Memory per DFT job |
| `--no-qm-polarizability` | control | Pipeline dock > QM (DFT) > Polarizability |
| `--no-protonate` | control | Pipeline dock > Standardize & protonate > Assign protonation state |
| `--protonation` | control | Pipeline dock > Standardize & protonate > Method |
| `--strip` | control | Tools > Settings... > Build: Strip water, Strip acids, counter-ions |
| `--no-counterion-entries` | control | Tools > Settings... > Build > Keep the counter-ions as separate entries |
| `--ring-conformers` | control | Tools > Settings... > Build > Ring conformers |
| `--twist-boat-seeds` | control | Tools > Settings... > Build > Twist-boat seeds |
| `--max-confs` | control | Pipeline dock > Conformer search > Max conformers |
| `--refine-top` | control | Pipeline dock > Refinement > Refine lowest |
| `--window` | control | Pipeline dock > Conformer search > Energy window |
| `--rank` | control | Build > New job... > Rank step |
| `--rank-window` | control | Pipeline dock > Conformer ranking > Rank window |
| `--formats` | control | Pipeline dock > Export |
| `--batched` | control | Pipeline dock > Refinement > Conformer batching |
| `--no-freq` | control | Pipeline dock > Properties > Frequencies + thermochemistry |
| `--freq-hessian` | not reachable | the Hessian is always chosen automatically in the window |
| `--symmetry-number` | control | Pipeline dock > Properties > Symmetry number |
| `--temperature` | control | Pipeline dock > Properties > Temperature |
| `--freq-imag-retries` | not reachable | the window always uses the default of 3 |
| `--priority` | control | Build > New job... > Priority |
| `--free-threads` | control | Tools > Settings... > Performance > Leave free |
| `--no-review` | control | Build > Review before each run |
| `--machines` | control | Run on |
| `--weights` | command line by choice | batch plumbing |
| `--exclude` | command line by choice | batch plumbing |
| `--away-after` | control | Tools > Settings... > Machines > Away after |
| `--wait` | command line by choice | batch plumbing |
| `--no-share-work` | command line by choice | batch plumbing |
| `--label` | control | New job > Name |
| `--worker` | command line by choice | machine set-up |
| `--allow-any-host` | command line by choice | machine set-up |
| `--allow-version-mismatch` | command line by choice | machine set-up |
| `--allow-auto-method` | command line by choice | batch plumbing |
| `--poll` | command line by choice | batch plumbing |
| `--sync-wait` | command line by choice | batch plumbing |
| `--timeout` | command line by choice | batch plumbing |

### `campaign status`

Campaigns dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `folder` | control | Open folder... |
| `--write` | fixed in the window | the dock reads the status itself |
| `--json` | command line by choice | output for scripts |

### `campaign pause`

Campaigns dock > Pause now.

| Option | In the window | Where, or what instead |
|---|---|---|
| `folder` | control | the campaign shown |
| `--machine` | control | the selected machine |

### `campaign stop`

Campaigns dock > Stop after this run.

| Option | In the window | Where, or what instead |
|---|---|---|
| `folder` | control | the campaign shown |
| `--machine` | control | the selected machine |

### `campaign resume`

Campaigns dock > Resume.

| Option | In the window | Where, or what instead |
|---|---|---|
| `folder` | control | the campaign shown |
| `--machine` | control | the selected machine |
| `--no-start` | fixed in the window | this computer's agent is started |

### `pubchem lookup`

Molecules dock > Add (a name or CAS number); Tools > Measured properties....

| Option | In the window | Where, or what instead |
|---|---|---|
| `identifier` | control | the name typed |
| `--experimental` | control | Tools > Measured properties... |
| `--cache` | fixed in the window | this computer's |
| `--offline` | not reachable | only on the command line |

### `ff build`

Force fields > Force field dock, Parameters > One molecule.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecule` | control | the Molecules dock; the current molecule |
| `--out` | control | Force field dock > Save > Report folder... |
| `--name` | fixed in the window | the molecule's name in the Molecules dock |
| `--charges` | control | Force field dock > More options > Charges, with oplsaa-any chosen |
| `--fccf-torsion` | control | Force field dock > More options > F-C-C-F torsion |
| `--ether-torsions` | control | Force field dock > More options > Perfluoroether torsions |
| `--overrides` | control | Force field dock > More options > Parameter overrides |
| `--seed` | control | Force field dock > More options > Geometry seed |
| `--all` | control | Parameters > One molecule, Only what is not published unticked |
| `--json` | command line by choice | output for scripts |

### `ff report`

Force fields > Force field dock > Add folder..., Parameters > One molecule.

| Option | In the window | Where, or what instead |
|---|---|---|
| `path` | control | Force field dock > Add folder... |
| `--json` | command line by choice | output for scripts |

### `ff list`

Force fields > Force field dock > Force field and its info button, Parameters > Published values.

| Option | In the window | Where, or what instead |
|---|---|---|
| `forcefield` | control | Published values > the list of force fields |
| `--find` | control | Published values > the search field |
| `--kind` | control | Published values > the list of kinds, one at a time |
| `--units` | control | Tools > Settings... > Display |
| `--json` | command line by choice | output for scripts |

### `ff coverage`

Force fields > Force field dock > All molecules, Parameters > Molecules.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | the Molecules dock; Add folder... for typed ones |
| `--file` | control | File > Open... |
| `--smiles-col` | control | Pipeline dock > Input > Table SMILES column |
| `--id-col` | control | Pipeline dock > Input > Table ID column |
| `--ff` | control | Force field dock > Force field |
| `--charges` | control | Force field dock > More options > Charges, with oplsaa-any chosen |
| `--groups` | control | the list beside the Molecules table |
| `--out` | control | Molecules > Save table... |
| `--json` | command line by choice | output for scripts |

### `ff compare`

Force fields > Parameters > Compare.

| Option | In the window | Where, or what instead |
|---|---|---|
| `items` | control | the rows selected in Parameters > Molecules; Add folder... for runs |
| `--ff` | control | Force field dock > Force field, then Selected molecules for each |
| `--ether-torsions` | control | Force field dock > More options > Perfluoroether torsions, then Selected molecules for each |
| `--charges` | control | Force field dock > More options > Charges, then Selected molecules for each |
| `--overrides` | control | Force field dock > More options > Parameter overrides, then Selected molecules for each |
| `--by` | control | Compare > Line up |
| `--show` | control | Compare > Show |
| `--kind` | control | Compare > the list of kinds, one at a time |
| `--find` | control | Compare > the search field |
| `--units` | control | Tools > Settings... > Display |
| `--out` | control | Compare > Save table... |
| `--json` | command line by choice | output for scripts |

### `ff torsion`

Force fields > Parameters > Fits.

| Option | In the window | Where, or what instead |
|---|---|---|
| `scans` | control | Fits > Open > Torsion scan... |
| `--scan` | control | the list of scans in Fits |
| `--ff` | control | Force field dock > Force field, then Fits > Add chosen force field |
| `--ether-torsions` | control | Force field dock > More options > Perfluoroether torsions, then Fits > Add chosen force field |
| `--overrides` | control | Force field dock > More options > Parameter overrides, then Fits > Add chosen force field |
| `--no-full` | fixed in the window | the whole circle is drawn |
| `--step` | fixed in the window | a point every 10 degrees |
| `--units` | control | Tools > Settings... > Display |
| `--figure` | control | Fits > Save figure... |
| `--json` | command line by choice | output for scripts |

### `ff fits`

Force fields > Parameters > Fits > Open > Fit to liquids....

| Option | In the window | Where, or what instead |
|---|---|---|
| `folders` | control | Fits > Open > Fit to liquids..., one after another |
| `--out` | control | Fits > Save table... |
| `--json` | command line by choice | output for scripts |

### `measured`

Tools > Measured properties...; for a list: Table > Look up measured values.

| Option | In the window | Where, or what instead |
|---|---|---|
| `compound` | control | Compound |
| `--at` | control | at (temperature) |
| `--property` | control | All properties; the list of the Table's window |
| `--sources` | control | the sources table |
| `--csv` | control | Export values... |
| `--list` | control | Table > Look up measured values |
| `--out` | control | the Table, then Export |
| `--no-articles` | control | Table's window: Ask NIST's ThermoML Archive, unticked; not in Tools > Measured properties |
| `--max-articles` | not reachable | 40 |
| `--cache` | fixed in the window | this computer's |
| `--offline` | not reachable | only on the command line |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `scratch`

Tools > Settings... > Engines > Scratch folder, Keep job folders.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--clean` | not reachable | cleaning left-behind job folders |
| `--older-than` | not reachable | with --clean |
| `--dry-run` | not reachable | with --clean |

### `shortcuts`

Help > Create app shortcuts....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--desktop` | control | Also on the Desktop |
| `--remove` | not reachable | only on the command line |
| `--dry-run` | command line by choice | a test for scripts |

### `sketcher`

Sketch dock (it offers the download).

| Option | In the window | Where, or what instead |
|---|---|---|
| `--install` | control | the dock's download button |
| `--from-zip` | not reachable | only on the command line |
| `--force` | not reachable | only on the command line |
| `--use` | not reachable | a folder of your own |
| `--machine` | command line by choice | machine set-up |

### `methods`

Help > Methods guide... (F1).

| Option | In the window | Where, or what instead |
|---|---|---|
| `name` | control | the guide's list |
| `--search` | control | the guide's search field |
| `--width` | command line by choice | the terminal's width |

### `guide`

Help > User guide....

| Option | In the window | Where, or what instead |
|---|---|---|
| `chapter` | control | the chapter list |
| `--search` | control | the search field |

### `monitor`

Pipeline dock > Machine monitor; Machines dock.

| Option | In the window | Where, or what instead |
|---|---|---|
| `--interval` | fixed in the window | the window's own |
| `--count` | command line by choice | for scripts |
| `--json` | command line by choice | output for scripts |
| `--per-cpu` | not reachable | one line per machine |
| `--worker` | control | the other machines' rows |
| `--set` | not reachable | only on the command line |
| `--machine` | not reachable | only on the command line |

### `review`

Build > Review molecules... (F6). As `build` where a line is not given.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | Molecules dock: Add, paste, sketch |
| `--file` | control | File > Open... |
| `--smiles-col` | control | Pipeline dock > Input > Table SMILES column |
| `--id-col` | control | Pipeline dock > Input > Table ID column |
| `--sheet` | control | Pipeline dock > Input > Excel sheet |
| `--smiles-pref` | control | Pipeline dock > Input > SMILES preference |
| `--no-keep-coords` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-grow-h` | control | Import Options dialog, Tools > Settings... > Import |
| `--no-convert-2d` | control | Import Options dialog, Tools > Settings... > Import |
| `--filter` | control | Import Options dialog: Water, acids, counter-ions, largest fragment |
| `--label-order` | control | Import Options dialog: Label atoms in read or standard order |
| `--same-structures` | control | Import Options dialog: Separate molecules or Conformers of one molecule |
| `--no-post-fields` | control | Import Options dialog: Post data fields |
| `--name-field` | control | Import Options dialog: Name field |
| `--import-options` | command line by choice | the same choices in one string, for scripts |
| `--method` | control | Build > New job... > Level of theory |
| `--solvent` | control | Build > New job... > Solvent |
| `--solvation-model` | control | Build > New job... > Solvation model |
| `--optimizer` | fixed in the window | the engine's own optimizer where it has one (the setting optimizer in settings.json) |
| `--fmax` | control | Pipeline dock > Refinement > Force convergence |
| `--threads` | control | Build > New job... > Threads |
| `--gpu` | control | Build > New job... > GPU |
| `--gpu-env` | control | Tools > Settings... > Performance > GPU environment |
| `--out` | control | Tools > Settings... > General > output folder |
| `--ph` | control | Pipeline dock > Standardize & protonate > pH |
| `--conformers` | control | Build > New job... > Search |
| `--crest-min-rotors` | control | Build > New job... > CREST from |
| `--no-crest-with-rdkit` | control | Build > New job... > Add RDKit's conformers to CREST's pool |
| `--crest-method` | control | Build > New job... > CREST level |
| `--crest-full` | control | Build > New job... > Quick, unticked |
| `--molecule-timeout` | control | Build > New job... > Time limit per molecule |
| `--crest-fallback` | control | Pipeline dock > Conformer search > If CREST fails, use RDKit's conformers |
| `--qm` | control | Build > New job... > DFT on the lowest conformers, Functional / basis |
| `--qm-task` | control | Build > New job... > Task (DFT) |
| `--qm-top` | control | Build > New job... > Conformers (DFT) |
| `--no-qm-freq` | control | Pipeline dock > QM (DFT) > Frequencies + thermochemistry |
| `--no-cubes` | control | Pipeline dock > QM (DFT) > Density/ESP cubes + surfaces |
| `--no-keep-cubes` | control | Pipeline dock > QM (DFT) > Keep the cube files |
| `--no-qm-properties` | control | Pipeline dock > QM (DFT) > Properties |
| `--qm-memory` | control | Build > New job... > Memory per DFT job |
| `--no-qm-polarizability` | control | Pipeline dock > QM (DFT) > Polarizability |
| `--no-protonate` | control | Pipeline dock > Standardize & protonate > Assign protonation state |
| `--protonation` | control | Pipeline dock > Standardize & protonate > Method |
| `--strip` | control | Tools > Settings... > Build: Strip water, Strip acids, counter-ions |
| `--no-counterion-entries` | control | Tools > Settings... > Build > Keep the counter-ions as separate entries |
| `--ring-conformers` | control | Tools > Settings... > Build > Ring conformers |
| `--twist-boat-seeds` | control | Tools > Settings... > Build > Twist-boat seeds |
| `--max-confs` | control | Pipeline dock > Conformer search > Max conformers |
| `--refine-top` | control | Pipeline dock > Refinement > Refine lowest |
| `--window` | control | Pipeline dock > Conformer search > Energy window |
| `--rank` | control | Build > New job... > Rank step |
| `--rank-window` | control | Pipeline dock > Conformer ranking > Rank window |
| `--formats` | control | Pipeline dock > Export |
| `--batched` | control | Pipeline dock > Refinement > Conformer batching |
| `--no-freq` | control | Pipeline dock > Properties > Frequencies + thermochemistry |
| `--freq-hessian` | not reachable | the Hessian is always chosen automatically in the window |
| `--symmetry-number` | control | Pipeline dock > Properties > Symmetry number |
| `--temperature` | control | Pipeline dock > Properties > Temperature |
| `--freq-imag-retries` | not reachable | the window always uses the default of 3 |
| `--phase` | not reachable | one phase at a time |
| `--json` | command line by choice | output for scripts |
| `--width` | command line by choice | the terminal's width |
| `--ids` | control | the molecules selected |

### `monolayer`

Tools > Monolayer calculator....

| Option | In the window | Where, or what instead |
|---|---|---|
| `smiles` | control | the selected molecule (Follow the selection), Estimate |
| `--run` | control | a run opened in the window: its molecules' areas |
| `--ids` | control | the selection |
| `--area` | control | Projected area (Typed area) |
| `--molar-mass` | control | Molar mass |
| `--orientation` | control | Orientation |
| `--packing` | control | the packing list |
| `--amount` | control | Amount |
| `--surface-m2` | control | Surface |
| `--conformers` | fixed in the window | 10 conformers |
| `--radii` | control | Tools > Settings... > Surfaces & radii |
| `--best` | control | Boltzmann average, unticked |
| `--json` | command line by choice | output for scripts |

### `partition`

Tools > Partition coefficients...; for a list: Table > Compute more columns.

| Option | In the window | Where, or what instead |
|---|---|---|
| `smiles` | control | Molecule |
| `--solvent` | control | Other solvent (one at a time) |
| `--like` | control | Measured relative, Look up |
| `--measured` | control | Compare with measured values |
| `--of` | control | the list beside Measured relative |
| `--pka` | control | Ionizes, pKa; Compute pKa |
| `--ph` | control | at pH |
| `--base` | control | the acid or base list |
| `--uncorrected` | control | the table shows both |
| `--conformers` | control | Conformers |
| `--threads` | fixed in the window | one per xtb run |
| `--jobs` | control | Table > Compute more columns > At a time |
| `--list` | control | Table > Compute more columns |
| `--out` | control | Copy table; the Table's Export |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `bond-strengths`

Tools > Bond strengths...; for a list: Table > Compute more columns.

| Option | In the window | Where, or what instead |
|---|---|---|
| `smiles` | control | Molecule |
| `--level` | control | Energies from |
| `--bond` | control | More options > Only these bonds |
| `--no-hydrogens` | control | Bonds to hydrogen too, unticked |
| `--list` | control | Table > Compute more columns (g-xTB) |
| `--out` | control | Copy table; the Table's Export |
| `--image` | control | Save drawing... |
| `--threads` | fixed in the window | half of this computer's |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `columns`

Table dock > Columns > Compute more columns.

| Option | In the window | Where, or what instead |
|---|---|---|
| `list` | control | the run or table open in the Table |
| `--add` | control | the list of what to compute |
| `--out` | control | the Table, then Export |
| `--ph` | control | pH |
| `--jobs` | control | At a time |
| `--quiet` | command line by choice | progress text of the terminal |

### `sheet`

Tools > Molecule sheet....

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecule` | control | Molecule |
| `--name` | control | Title |
| `--with` | control | What |
| `--ph` | control | pH |
| `--at` | control | More options > Measured values at |
| `--out` | control | Save... |
| `--runs` | fixed in the window | the output folder of the settings |
| `--threads` | fixed in the window | the recipes' own |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `pka`

Tools > pKa...; for a list: Table > Compute more columns.

| Option | In the window | Where, or what instead |
|---|---|---|
| `molecules` | control | Molecule |
| `--list` | control | Table > Compute more columns |
| `--acids` | control | More options > Groups |
| `--bases` | control | More options > Groups |
| `--ph` | control | pH |
| `--like` | control | Measured relative, Look up |
| `--measured` | control | Compare with measured values |
| `--out` | control | Copy table; the Table's Export |
| `--threads` | fixed in the window | the default |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `binding`

Tools > Binding energy....

| Option | In the window | Where, or what instead |
|---|---|---|
| `guests` | control | Molecule |
| `--to` | control | Binds to, and the field for your own |
| `--groups` | control | tick every group |
| `--list` | not reachable | one molecule at a time in the window |
| `--solvent` | control | In |
| `--level` | control | Energies from |
| `--counterpoise` | control | Counterpoise correction |
| `--poses` | control | Start poses |
| `--refine` | control | More options > Poses refined |
| `--no-pose-check` | control | More options > Check the search with related molecules |
| `--threads` | fixed in the window | half of this computer's |
| `--out` | control | Save table... |
| `--structures` | control | Save pose... (one at a time) |
| `--json` | command line by choice | output for scripts |
| `--quiet` | command line by choice | progress text of the terminal |

### `isotherm`

Tools > Surface tension isotherm....

| Option | In the window | Where, or what instead |
|---|---|---|
| `file` | control | Open CSV..., or paste |
| `--ionic` | control | Surfactant |
| `--ions` | not reachable | Gibbs' n other than 1 or 2 |
| `--model` | control | Equation |
| `--cmc` | control | Plateau (CMC); a typed value only on the command line |
| `--sigma0` | control | More options > Without surfactant |
| `--temperature` | control | Temperature |
| `--concentration` | not reachable | the column is found by its title, or the first |
| `--tension` | not reachable | the column is found by its title, or the second |
| `--unit` | control | Concentrations in |
| `--molar-mass` | control | Molar mass |
| `--films` | control | Add films from MD... |
| `--out` | control | Save curve... |
| `--json` | command line by choice | output for scripts |

### `surface-activity`

Tools > Molecule sheet... > Adsorption to the surface of water; Tools > Surface tension isotherm... > Estimate; Table > Compute more columns.

| Option | In the window | Where, or what instead |
|---|---|---|
| `smiles` | control | the Molecule fields of those windows |
| `--list` | control | Table > Compute more columns > surface |
| `--salt` | control | the isotherm window's Surfactant choice |
| `--at` | not reachable | the surface tension at a typed concentration |
| `--temperature` | control | the isotherm window's Temperature |
| `--curve` | not reachable | the estimated curve as a file |
| `--out` | control | the Table's Export |
| `--json` | command line by choice | output for scripts |

### `find`

Tools > Find a property... (Ctrl+Shift+F).

| Option | In the window | Where, or what instead |
|---|---|---|
| `words` | control | the search field |
| `--smiles` | control | the selected molecule |

### `settings`

Tools > Settings....

| Option | In the window | Where, or what instead |
|---|---|---|
| `--set-dir` | control | General > settings folder > Change... |
| `--init` | command line by choice | machine set-up: writes a first settings file |
| `--engine-path` | control | Engines |
| `--priority` | control | Performance > Threads and priority |
| `--free-threads` | control | Performance > Leave free |
| `--md-engine` | control | Engines > MD engine |
| `--crest-wsl-scratch` | control | Engines > CREST scratch through WSL |
| `--md-sigma-error` | not reachable | which error bar σ is reported with |
| `--machine` | command line by choice | machine set-up: another machine's values |
| `--show-token` | control | Machines > Shared token |

<!-- parity tables: end -->
