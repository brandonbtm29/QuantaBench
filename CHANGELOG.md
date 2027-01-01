# Changelog

## Unreleased (after 0.5.0)

## 0.5.0 (2027-01-01)

The third tagged release (`v0.5.0`): the work since 0.4.0. In short:

- **A Force fields workspace.** See a molecule's parameters with their sources, compare force fields and fits side by side, and check torsions against quantum
  chemistry, in the window or with `quantabench-cli ff`.
- **More force fields to compare with.** LigParGen's parameters and charges from your own LigParGen 3, also with Watkins and Jorgensen's fluorine, and types of
  their own for perfluorinated rings in an overrides file.
- **One pause for a computer, or for all of them**, which holds the worker, the MD run queue and campaigns.
- **The window fits a 13-inch screen** in every workspace.
- **Bulk liquids can start from shapes you give**, and binding runs warn when a pose search missed a lower pose.
- **A fix for `build --ring-conformers thorough`**, which could return another stereoisomer than the one asked for. Check older thorough builds of molecules
  with a stereocentre on a saturated six-membered ring.

**The same command can give another answer than in 0.4.0:**

- Perfluoroethers get the refitted torsions by default (`--ether-torsions black2017` gives the published set).
- A thorough ring search leaves out the conformers of another stereoisomer, and so does a liquid that starts from a run folder.

**Not validated yet:** `--ff oplsaa-any` has been run on no liquid, the LigParGen sets are not validated for fluorinated liquids, and binding energies in
cyclodextrins missed the measured ones.

Computers that share work need the same version, so update them together, and restart their workers and MD queues: programs that were started before the
update do not follow the new pause.

### Perfluorinated rings can have parameters of their own (FF-1h, 2026-12-31)
- **An overrides file can change a perfluorinated ring without touching the chains.** `ring6_C` and `ring6_F` name the carbons of a ring of six and the F on them,
  `ring5_C` and `ring5_F` those of a ring of five, and so on. Until now a ring shared its Lennard-Jones types with every perfluoroalkyl chain.
- **No default changes.** A molecule gets these types only when a file names one. They start from the numbers of the types they replace, and nothing else
  about the molecule changes.
- **`md ff-gradients`, `ff-reweight`, `ff-step` and `ff-surrogate`** take `epsilon:ring6_C` and the like, for finished runs too, and have `--ring-types` to list
  them. [docs/FORCEFIELDS.md](docs/FORCEFIELDS.md) says which rings count.

### The window fits a 13-inch screen (UI-14, 2026-12-30)
- **Every workspace fits a 13-inch screen now.** In use, Calculate needed a window at least 1476 points wide on Linux and more on a Mac, where a 13-inch screen
  has 1440. The widest workspace now needs about 1000 points, and the tallest about 660.
- **The bars get smaller first.** Rows of buttons go on in a second row where a dock is narrow (Pipeline, Jobs, Run queue, Simulate, Molecules). A field that does not fit
  beside its label goes under it. The playback bar moves the speed, then First and Last, then the choice between conformers and molecules into a **⋯** menu.
- **Only what can't get smaller scrolls:** the details of the molecule and of a job, the machine monitor with several computers, Run queue and Campaigns.
- **The first window is no larger than the screen,** and on a small one the docks start narrower so that the view keeps its room. View > Reset layout gives a
  workspace that you arranged before the new sizes.
- **View > Names under the workspace icons** turns the names off, for 40 more points of view. They are on unless you turn them off.
- **Going back to a large window** gives the docks at its sides their widths back, and a small window keeps its size when you go through the workspaces.
- The status bar shortens its texts only where it has no room for them, and the GPU memory in use goes last. The whole text is in the tooltip. The Surfaces panel is no longer cut
  off at its right edge.
- Another tab in front of a folded Results dock (Jobs, the Log) gets the full height back, and so does Results in another workspace or after the next start.
- Jobs: while nothing runs outside the window, that list is one line, and the jobs have its room. A run started outside has its first row in sight on a small screen too: an
  empty list of jobs gives up its column names for it, and then its line.
- The tooltip of a shortened text always has the whole text as it is now. It could stay on an older one, such as the molecule selected before.
- The machine monitor's line with a computer's name and its note ("temperatures and clocks: brew install macmon") ends in "..." in a narrow dock. On a Mac, that line alone made
  Calculate 1375 points wide.
- In a narrow Library dock the run folders keep their names (the table scrolls sideways instead), and the one-line summaries of the Pipeline and Simulate stages end in "..."
  instead of being cut in the middle of a word.
- The user guide's pictures of the window are taken again, at 1280 points wide.

### A Force fields workspace (FF-PIPE, 2026-12-29)
- **The window has a sixth workspace, Force fields** (Alt+6), after Simulate. Select a molecule and its parameters are there: atom types, charges, Lennard-Jones,
  bonds, angles, torsions and impropers, each with its source and with a word for how sure it is. A line marks its atoms in the 2D and 3D views, and atoms
  selected there filter the table.
- **Whole lists, side by side.** A table of all molecules with grades and missing groups, the group that most of them need first; several molecules, several force
  fields or finished run folders in columns, lined up atom by atom when the molecule is the same; the published tables, searchable.
- **Torsions against quantum chemistry.** A plot of the energy of turning a bond with any of the force fields or an overrides file, over a scan's points. The six
  perfluoroether scans behind `refit2026` now come with QuantaBench. Fits to liquids (`md ff-step`, `md ff-surrogate`) can be opened and set side by side.
- **On the command line:** `ff list`, `ff coverage`, `ff compare`, `ff torsion` and `ff fits`. Energies are in kJ/mol unless you ask for kcal/mol; `ff fits` keeps the units of
  the overrides files.
- The user guide has a chapter on it, [Looking at force fields and their parameters](src/quantabench/user_guide/37-force-fields.md).

### One pause for a computer, and one for all of them (PAUSE-1, 2026-12-29)
- **`machines pause [NAME]`** holds all the work of a computer: its worker, its MD run queue and its campaigns. **`machines pause --all`** holds every computer that
  shares the settings folder. What runs finishes, or stops at its next checkpoint with `--now`: an MD run goes on from there later, a molecule starts
  again from the beginning. `machines resume` ends it, and `machines paused` shows what is paused, what still runs and which computer has not confirmed it. A
  computer that is off or offline follows when it is back.
- **In the window:** Tools > Pause work, Pause every computer in the Machines dock, and a button in the status bar while a pause holds.
- **The Machines dock's Pause button now holds all the work of that computer.** It held its molecule jobs alone; that is now under the arrow beside it.
- **Pause now stops the molecule that runs in the window** also for a batch in one lane, and for a single molecule. Before, such a batch read the pause only between
  two molecules, and a single molecule not at all.
- `worker pause`, `md queue pause` and `campaign pause` do what they did, and stay as they are when a computer is paused and resumed. Restart the worker and the MD
  queue after the update: programs that were started before it do not follow the new pause.

### Perfluoroethers get the refitted torsions by default (FF-1g, 2026-12-28)
- **The same command can give another answer than in 0.4.0.** A perfluoroether, which here means carbon, fluorine and open-chain ether O and nothing else, now
  gets the five torsions that were refitted to quantum chemistry (`refit2026`). With the published ones the bonds beside the O have barriers of 9 to 13 kcal/mol,
  against 3 to 5 in quantum chemistry, so the liquid kept the conformers it was built with. `--ether-torsions black2017`, or the same choice in Simulate's Force
  field step, gives the published set again.
- **Every other molecule keeps the published set.** One C-H bond is enough: hydrofluoroethers such as HFE-7000 and chains with a -CF2CH2OH end do not change, and
  neither does a perfluoroether chain on an ionic head. The refit is still there by name for them. The molecule's notes say which set it has, and whether
  that is its default or was given by name, by the command, an overrides file or a campaign.
- **Runs that exist keep their force field.** A run folder holds its own parameters, so a run that goes on, or is run again from its folder, is what it was. A
  campaign whose perfluoroethers have runs with the published set stays with it, for the liquids it has not started as well. `"ether_torsions"` in
  `campaign.json` names one set for all its runs. A new folder set up with the old command gets the new default, so add `--ether-torsions black2017` to a
  series that began with 0.4.0. Update all machines of a campaign together: 0.4.0 gives a perfluoroether the published set, and it stops at the new field.
- **The two sets are not mixed by accident.** `md compare` no longer takes runs with different sets for repeats, the Molecule sheet and the table of `md write-up` name the
  set of a perfluoroether, log K from two solvation runs needs one set in both, and `md ff-step` and `md ff-surrogate` refuse to fit one liquid with both. The overrides
  files those two write now carry the set, and the next run takes it from there. In a file from 0.4.0, add `"ether_torsions": "black2017"`.
- A perfluoroether is now labelled `transferred`, and the check before a run says so, because its torsions are not published values. Compare the density of
  your liquid with a measured one before a slab.
- With the refit, most perfluoroethers have no phase angles left and are written with `dihedral_style opls`. An `--overrides` file that
  replaces one of the five torsions as published (`pfe OS-CF-CF-F` and so on), or holds `[K, n, phase]` values for such a molecule, then stops and says so. It
  works as before with `--ether-torsions black2017`.
- `md setup`, `ff build` and `--ff oplsaa-any` take `--ether-torsions` too. The methods paragraph names the refit for films on water as well.

### LigParGen's values with Watkins and Jorgensen's fluorine (FF-2, 2026-12-29)
- **`--ff ligpargen-cm1a-lbcc-wjlj`** keeps LigParGen's atom types, charges and bonded terms and gives the perfluoroalkyl carbons and their fluorines the
  Lennard-Jones parameters `oplsaa-pf` gives them (Watkins and Jorgensen 2001). In practice the fluorines change (σ 2.90 to 2.95 Å, ε 0.060 to
  0.053 kcal/mol). Set beside `ligpargen-cm1a-lbcc`, it shows what the Lennard-Jones alone does.
- It is a comparison set too: a mix made here, not LigParGen's output as it stands, not validated for fluorinated liquids and never chosen for you.
- Which atoms count follows `oplsaa-pf`'s rules atom by atom, so it works on molecules that `oplsaa-pf` refuses (docs/FORCEFIELDS.md). A molecule without such
  atoms gets LigParGen's values as they are, and its files say so. `md compare` keeps the mix apart from LigParGen's own values.
- LigParGen's own output for four more small molecules is among the test files, included with the authors' permission.

### LigParGen's parameters and charges, for comparison (FF-2, 2026-12-29)
- **`--ff ligpargen-cm1a-lbcc`** runs a molecule with the OPLS-AA parameters and 1.14*CM1A-LBCC charges your own LigParGen 3 gives it (the Jorgensen group's
  desktop app, https://jorgensenresearch.com/ligpargen/). It is there to set LigParGen's values beside `oplsaa-pf` and `oplsaa-any`. It is never the default and
  never chosen for you.
- **The values are LigParGen's output, not validated for fluorinated liquids.** README.txt, ff.params, the checks before a run and the methods paragraph
  say so, and where you changed something (averaged charges, `--overrides`) they say that too. Compare the liquid's density or heat of vaporization with a
  measured value first (`md bulk-liquid`).
- **LigParGen is found without setup** on Windows and macOS, inside its app. A path in Settings > Engines, `QUANTABENCH_LIGPARGEN` and PATH are looked at first. If
  it is missing, the message names the download page. **Detect now** looks for it too, and the Engines page scrolls: at the size it opened, its path fields were
  squeezed flat.
- **Results are kept** by InChIKey, LigParGen version and charge model, with LigParGen's files unedited and their header in place
  (`QUANTABENCH_LIGPARGEN_CACHE`, else this computer's cache folder). A computer without LigParGen uses a kept result and says so.
- **`--ligpargen-charges symmetric`** (`md liquid-slab`, `md bulk-liquid`, `md transport`) averages the charges of atoms that are equivalent by symmetry; LigParGen's
  own charges are the default, and `md compare` keeps the two apart. Ions are refused.
- A run lists LigParGen's and BOSS's versions, the charge model and the four papers to cite. QuantaBench's files give the energy of LigParGen's own LAMMPS file term
  by term for three molecules. The test files are LigParGen's own output for four small molecules, included with the authors' permission.
- When neither `oplsaa` nor `oplsaa-pf` types a molecule, the message now names `oplsaa-any` first. The methods paragraph of a film on water gives `oplsaa-any`'s
  grade, as a liquid's did, and a liquid run with two force fields gets the sentence for each.

### A bulk liquid that starts from given shapes (BULK-START-1, 2026-12-28)
- **`md bulk-liquid --conformers-from RUN_FOLDER`** starts the liquid and the gas from the conformers of a QuantaBench run folder, as `md liquid-slab` could
  for its liquid. With `--conformers 1` every molecule has that run's lowest one. It is for a ring that MMFF94s puts in another shape than a better method
  does: a ring may keep its shape for the whole run, and the heat of vaporization needs the same shape in the liquid and in the gas.
  `--conformer-window` sets how far above the lowest a conformer may lie. Without these options the liquid, the gas and the results are what they were.
- **Conformers of another stereoisomer are left out** when a liquid or a slab starts from a run folder, and the notes say how many. `build --ring-conformers
  thorough` could turn one cis/trans isomer into the other (FIX-18, below), and such a conformer went into the box unnoticed. A run whose SMILES leaves the stereo open can now be
  used too: its conformers of the isomer that is built are taken, and those of its mirror image are reflected.
- The notes, README.txt and the methods paragraph of `md write-up` name the level that ranked those conformers. The paragraph said MMFF94s before.

### The thorough ring search keeps the stereoisomer (FIX-18, 2026-12-29)
- **`build --ring-conformers thorough` could return another isomer than the one asked for**, in 0.4.0 and earlier: a build of cis-decalin gave trans-decalin as its
  best conformer. Forcing a ring into a twist-boat could turn a stereocentre over. Such a ring is now turned in small steps, and left out if a stereocentre still
  turns over. The molecule's notes count both. Twisted rings of the right isomer are found as before, and some more. The normal search, the default, is unchanged.
- **Check older thorough builds of molecules with a stereocentre on a saturated six-membered ring**, steroids and sugars among them. Their notes have a line that
  begins with "thorough ring conformers". The FIX-18 entry of `docs/dev/BACKLOG.md` has a few lines of Python that list the conformers of another isomer in a run folder. A run
  that is resumed keeps the molecules it has finished, so build those again in a new folder.
- **Twist-boat seeds** stays at 20, but its reason was partly this fault: the lower conformers it had found over 5 seeds do not come back with the right isomers.

### Binding energies warn of a pose search that failed (BIND-1i, 2026-12-29)
- **At the end of a run each pair is tried in the poses of related molecules**, such as an acid one CF2 shorter or longer on the same host. If that gives a lower free
  energy than the best pose of the pair's own search, the result carries a WARNING, and in the window a ⚠. The numbers do not change (docs/BINDING.md).
- A run with related molecules takes longer for it. `--no-pose-check`, or More options > Check the search with related molecules, leaves it out.
- `binding --out` goes on when the table is open in Excel, and says before it computes anything that a folder does not exist. Pose files of two molecules no longer
  share a name: a SMILES without a name of its own gets a short code.

### Computer names out of the repository again (2026-12-29)
- Some documents, comments and tests written since November named the maintainer's computers. They say "the workstation" and "the MacBook" now, and `bench-pc`,
  `bench-mac` or `tower` in examples, as decided on 2026-11-17. The folder names of two literature reviews that are not in the repository are gone as well.
- `CLAUDE.md` has the rule. Earlier commits still contain the names; the history is not rewritten.

## 0.4.0 (2026-12-27)

The second tagged release (`v0.4.0`): five and a half weeks of work since 0.3.0, most of it on molecular dynamics of liquids. In short:

- **Liquids and their surfaces, from the window or the command line.** The Simulate workspace and `quantabench-cli md` set up, check, run and analyze liquid
  slabs (surface tension), bulk liquids (density, heat of vaporization), viscosity and self-diffusion, films on water, water beside another liquid, solvation
  and one molecule through the surface of water, with LAMMPS or OpenMM. Runs pause and resume, wait in a queue that goes on when the window is closed, and
  can be spread over several computers as a campaign.
- **Force fields for fluorinated molecules.** OPLS-AA/PF from published parameters, hydrofluoroethers, an optional refit of the perfluoroether torsions, and
  parameters for any organic molecule with the source of every number.
- **Properties of a molecule.** Measured values from journals, handbooks, IUPAC, PubChem and Sander's compilation; pKa, partition coefficients, bond
  strengths, binding energies and surface tension isotherms; all of it on one page with the molecule sheet.
- **The app.** A User guide and a search for everything, an Update button, launchers without a terminal, paste and drag-and-drop, a 3D build mode, Clean up, keys
  of your own, and a server that lets assistants such as Claude use QuantaBench.

**The same command can give another answer than in 0.3.0 or an earlier `main`:**

- Liquids start from up to eight conformers (`--conformers 1` gives the old start).
- OpenMM slabs of molecules without hydrogen at 2 fs use multiple time stepping (`--mts off`).
- The run queue follows the computer's Time window from View > Machines.

**Not validated yet:** `--ff oplsaa-any` has been run on no liquid, and binding energies in cyclodextrins missed the measured ones. Both say so in the app. IUPAC's
pKa values are not for commercial use (CC BY-NC 4.0); QuantaBench fetches them when you ask for a measured pKa and does not contain them.

Computers that share work need the same version, so update them together and restart their workers.

### Three recipes run again where OpenMM has a Python of its own (FIX-17, 2026-12-25)
- Viscosity (`md transport`), solvation (`md solvation`) and one molecule through the surface of water (`md water-surface`) stopped at the first line of their
  main part with `No module named 'rdkit'` when OpenMM lives in its own small environment (`envs/openmm.yml`), as it does on Windows and macOS. The liquid
  part before it is kept: `quantabench-cli md resume FOLDER` goes on from there. Liquids, slabs and films on water were not affected.
- A test now loads everything an OpenMM run imports with numpy and openmm alone, and runs a very short viscosity run that way.
- Run queue: a time to go on now also lifts a hold, as **Resume** does. A run that had been paused by itself kept the queue waiting past that time.

### OpenMM is found whatever lies in the temporary folder (FIX-16, 2026-12-25)
- QuantaBench checked for OpenMM from the computer's shared temporary folder. Python looks for its modules in the current folder first, so a file called `re.py`
  that another program had left there made the check fail, and with it every OpenMM run. The checks now run in an empty folder of their own, and OpenMM's
  Python no longer imports anything from the current folder.
- In the run queue, a paused run that could not be started again was shown as "paused by itself", and the queue waited for Resume. It is now shown as failed, with the reason,
  and the queue goes on with the next run.

### The run queue keeps to the clock (RUN-QUEUE-2, 2026-12-25)
- **Times...** in the Run queue dock: the hours the queue may work, a time to pause once and a time to go on once. When it is time, the current run stops with a
  checkpoint and later goes on from there, or it finishes first if you choose that. The expected end counts the rests.
- A queue follows its computer's **Time window** from View > Machines unless you give it hours of its own. **If a time window is set there, MD runs in the queue
  now stop outside it.** Resume lets the queue work anyway until the window ends the next time.
- `quantabench-cli md queue pause --at 11:00`, `md queue resume --at 23:00`, `md queue hours 22:00-07:00`.

### Force-field parameters for any organic molecule (FF-PIPE, 2026-12-25)
- **`quantabench-cli ff build MOLECULE`** gives any organic molecule (a SMILES, a name or a file) OPLS-AA parameters and says where each number comes from. Published
  values are used where they exist. A missing one is taken from the nearest group or a general rule and marked as a fallback. Charges are computed with xtb where no
  published ones fit. The result has a grade: all published, some fallbacks or mostly fallbacks. `ff report FOLDER` prints the report again, also for an MD run.
- **`--ff oplsaa-any`** runs the same parameters in every MD recipe, and `--ff-charges` chooses the charges in `md liquid-slab` and `md bulk-liquid`. It is never chosen automatically, and
  `oplsaa-pf` refuses what it refused before. The grade stands in the README, the reports, the checks before a run and the methods paragraph.
- It lists the torsions that should be fitted, the most important first, and takes the fitted values back through `--overrides`.
- Dodecyl sulfate and other alkyl sulfates and sulfonates can be films on water now (`md water-slab --ff oplsaa-any`), from published parameters.
- No liquid has been run with fallback parameters yet. The plan for that, group by group, is in docs/FORCEFIELDS.md.
- The general OPLS-AA table comes from the foyer project. It is not part of QuantaBench: it is downloaded the first time it is needed (0.4 MB), checked
  and kept. `quantabench-cli ff table --file oplsaa.xml` is for a computer without internet.

### A rare freeze of the window on Windows (FIX-15, 2026-12-25)
- The window could stop answering for good when a background task ended in the same instant as a dock's tab bar went away. The two threads waited for
  each other. A test run on GitHub caught it with the stacks of both threads. A background task's object now stays in the window's own thread the whole
  time, so nothing has to be moved back at the end, which is where it got stuck.

### A run queue for MD that goes on when the window is closed (RUN-QUEUE-1, 2026-12-25)
- **View > Run queue**, a tab beside Jobs in the Simulate workspace: a list of run folders that this computer works through one after another. Each run
  gets its analysis when it is done, and its result stands in the list with the start and end times. The runs that wait show when they are expected to
  start and end.
- It is a process of its own, so a night of runs no longer needs an open window or a script. **Pause after this run**, **Pause now** and **Resume** work
  at any time. After a failed run it goes on with the next one, or waits, as you choose. A run that was cut off continues from its checkpoint.
- **Add to queue** in Simulate's Runs step, **Add runs...** in the dock, and `quantabench-cli md queue` with `add`, `start`, `pause`, `resume`, `move`,
  `remove`, `retry`, `clear` and `on-failure`.
- Computers that share the settings folder see and change each other's queues. Only Start has to be pressed on the computer itself.
- The Simulate workspace's saved arrangement starts afresh once, because it has a new dock.

### A running job no longer blinks out of the Jobs dock on Windows (JOBS-PROGRESS-2, 2026-12-25)
- Reading a job's progress file in the instant its writer replaced it failed on Windows, and the job was gone until the
  next look. The reader tries again for up to 0.1 s. It showed as a test that failed once in a while on GitHub.

### The User guide after a day of new features (USER-GUIDE-1, FIND-1, 2026-12-25)
- **Two new recipes in "How do I calculate ...?":** "A force field that fits your liquid" (which parameter to change, and an overrides file with
  charges and torsions, with what the folder then says) and "The methods section of a paper" (`md write-up`).
- **Chapter 20** lists the View and Tools menus as they are now, in their groups, names all eight kinds of run of the Simulate dock and the Runs
  step's **Write up...** and **Structure...**, and has a table of the Tools windows.
- **Chapter 35:** hydrofluoroethers in the force field table, with what `transferred` means; the three sections of an overrides file.
  **Chapter 70:** the files of `md solvation` and `md water-surface` folders.
- **Six new pictures** (the molecule sheet, Compute more columns, the Tools menu, the error window, a film on water in the Simulate dock, the
  write-up window), each with a method in `scripts/user_guide_shots.py`.
- **Fixed in the guide:** `quantabench-cli columns pfas.csv --with surface` is `--add surface --out FILE`.
- **Find a property** knows three more things to ask for: a force field that fits a liquid, the methods section for a paper, and a vapour pressure
  from a simulation; a table's computed and measured columns are routes of "Descriptors for QSAR".
- **Fixed: `quantabench-cli find pKa` ended with "pKa: not in QuantaBench"**, under the two ways it had just listed. That line and the one that
  said no interfacial tension of two liquids were from before both were built. Three numbers in the finder that no document has are gone (IUPAC's
  tables have 24,000 values for 10,600 compounds, as docs/MEASURED_DATA.md says).
### Binding energies: a molecule alone is searched together with its pairs (BIND-1f, 2026-12-25)
- **Fixed: a pair could gain energy from a shape that the molecule alone was never allowed to take.** Each molecule is now cut out of the poses and relaxed by itself. A lower shape
  becomes the reference for every pair of the run, and is put into the pairs as well. Pairs computed earlier are corrected and searched again. The window rewrites their rows.
- The stored α-, β- and γ-cyclodextrin rings are 16.1, 11.4 and 15.1 kcal/mol lower than before (GFN2-xTB, ALPB water).
- The cyclodextrin test now compares with measured association constants of all five acids instead of a rule of 1 kcal/mol per CF2.
- **Cyclodextrins are still not validated.** On the poses of the first run the repair takes the reversed order away (rank correlation −0.60 to 0.30 in the search energy), but
  does not make it right. The full calculation has not been run again. The window shows a note when a cyclodextrin is ticked.
- docs/BINDING.md lists what is and what is not balanced between a pair and the two molecules alone.

### Binding energies: the cyclodextrin test failed, and the texts say what was tested (BIND-1f, 2026-12-25)
- The benchmark's cyclodextrin set has run: five perfluorocarboxylates in β-cyclodextrin come out in the reverse of the measured order with GFN2-xTB and CPCM-X
  (rank correlation −0.90, n = 5), and 2 to 9 kcal/mol too strongly bound. Do not use `binding` for cyclodextrins yet. docs/BINDING.md has the table and the reason:
  the ring alone was not searched as well as the ring in a pair, so up to 10 kcal/mol of the ring's own energy was counted as binding.
- **A result now says when this happens.** Every pose records what its shape in the pair costs each molecule (`strain_kcal` in `--json` output and the benchmark's
  file). A molecule that is more than 2 kcal/mol lower in the pair's shape than alone gets a note with the amount, in the table, the CSV file and the window.
- docs/BINDING.md, the user guide, the Methods guide, the window and the command's help now claim what the benchmark measured: sulfonate against carboxylate on one
  site comes out right, the length of a perfluoroalkyl chain for the most part (rank correlation 0.72 for nine PFAS, with a mean absolute error larger than that of
  calling all nine equal), the chains on a quaternary nitrogen and the cyclodextrin do not, and the kind of group has not been tested against measurements.
- Reference 4 of docs/BINDING.md is in *Water Research* 2025, volume 268, not 2024.
### The new windows on a Mac (UI-13, 2026-12-24)
A walk through every window and dock added on 2026-12-24, on macOS and on Linux, and what it turned up.
- Fixed: on a Retina screen the five workspace icons at the left showed only their top left quarter.
- Fixed: on macOS the fields of the new windows kept their smallest size, so a SMILES field showed a dozen characters and a list's
  text was cut (Partition coefficients, pKa, Bond strengths, Binding energy, Molecule sheet, Surface tension isotherm, Monolayer
  calculator, the Simulate steps, the Surface builder, the table's two look-up windows, the Machines dock). They fill their row
  now, as on Windows and Linux.
- Fixed: the Machines dock set the smallest size of the whole window. In the Calculate workspace the window could not be made
  narrower than 1734 points on a MacBook, wider than its 1728-point screen. The dock scrolls now and its four buttons stand in
  two rows, and the Simulate dock's OVITO button has a short name. The smallest window in Calculate is 1636 x 785 points there
  now, in Simulate 1486 x 817.
- Fixed: in the Machines dock on macOS the Split list showed its text twice, one over the other.
- The plots of Simulate > Runs > Structure... are in the window's colours before the first result too, not black.
- Build > Model Kit (Build mode) is spelled like the dock. Tooltips on a dozen fields that said little by themselves.
### Liquids start from several conformers, open stereo is named, and stuck torsions are reported (CONF-START-1, STEREO-1, CONF-CHECK-1, 2026-12-24)
- **Why.** Every liquid started from one conformer, picked with the run's seed. In two finished builds of
  perfluorodibutyl ether the seeds picked different conformers, and the C-C-C-O torsion never changed state in any of
  371 molecules over 13 ns, so the two repeats were different liquids. And a SMILES of
  perfluoro-4-isopropyl-1-methylcyclohexane without stereo marks was built cis or trans by chance.
- **`--conformers auto` is the default** for liquid slabs, bulk liquids and viscosity runs: a molecule with a backbone
  torsion starts from up to 8 distinct conformers within 3 kcal/mol, weighted by their MMFF94s energies, the same set
  for every seed. A molecule without one starts from one conformer. `--conformers 1` gives the old start. MMFF94s
  energies are not the populations of the run's force field, so this is a hedge, not an equilibrium start. On C8F18,
  whose torsions relax, an 8-conformer start had moved σ by +0.45 ± 0.80 mN/m, which is nothing.
- **Open stereo gives a warning and one isomer for every seed.** A stereocentre, a double bond or a ring's cis/trans
  that the SMILES leaves open is named in the command's output, in the pre-flight findings (so in Simulate's Review),
  in README.txt and in the notes. The isomer with the lowest MMFF94s energy is built, and its SMILES is written to
  `liquid_setup.json` (`start.stereo.built_smiles`). `--stereo error` stops instead. Write `@` and `@@` to choose.
- **`md surface-tension` checks whether the backbone torsions moved** between the start and the end of the slab
  (trans, gauche or cis per molecule). It warns, with the torsion's atom types, when all molecules started in a state
  that is not trans and at least 99 % stayed, or when a mixed start changed in fewer than 1 % of the molecules.
  `md bulk-properties` notes the same. A torsion that stays trans does not warn.
- Folders that exist keep their start. `conformers` in campaign.json sets it for a campaign.

### Multiple time stepping is the default for liquids without hydrogen (MTS-2, 2026-12-24)
- **An OpenMM liquid slab of a molecule without hydrogen at the 2 fs time step now runs at 4/2 fs by default:** the
  nonbonded forces every 4 fs, the bonded forces and the thermostat every 2 fs. This applies to
  `md setup --template liquid-slab-2fs`, Simulate at 2 fs and campaigns. A molecule with hydrogen keeps 1 fs with every
  force every step, and `md liquid-slab`, whose folders are at 1 fs, is unchanged.
- Measured against plain 2 fs on the workstation, two 1x slabs each way: perfluorodecalin σ −1.7 ± 1.8 mN/m and
  slab-centre density +0.02 %, perfluorodibutyl ether −0.4 ± 1.2 mN/m and +0.04 %. The slabs ran 1.08 to 1.11
  times faster. A shift of σ under about 2 mN/m would not show in these pairs. The density is the sharp check.
- **`--mts off`** turns it off and `--mts OUTER/INNER` sets another: a set choice always wins. Simulate has a Multiple
  time stepping row (Default or Off) in the Protocol step. `"mts": "off"` in campaign.json does it for a campaign.
- The choice and its reason are recorded (`mts_source`, `mts_why` in liquid_setup.json and run.json, README.txt, the
  Review), and the methods text of `md write-up` says which films ran with it.
- Folders that exist run as they were written. In a campaign, a liquid that already has a run without it keeps its
  later runs without it.
### Do the repeats of a liquid agree? (MD-REPEATS-1, 2026-12-25)
- **Simulate > Runs > Compare repeats...**, **Tools > Compare MD repeats...** and **`quantabench-cli md compare RUN...`** put the runs of the same
  liquid side by side: σ, density, interface width, speed and seed of each, with a flag where two runs differ too much. Give it single runs or a
  folder of runs, such as a campaign's; it groups them by molecule, force field, temperature and box.
- Four things are flagged. Densities more than 0.3 % and four combined standard errors apart. Surface tensions more than three combined standard
  errors apart. Builds that hold different stereoisomers, read from the start structure, which happens when a SMILES leaves cis and trans open.
  And a backbone torsion that ends in different states in two runs, with a note when the runs also started in different conformers there.
- Settings that differ between the runs (time step, multiple time stepping, cutoff, precision, versions) are listed, so a difference you meant is
  seen as one. Nothing is written into the run folders, and the command's exit code stays 0.
- A campaign's `status.md` and `summary.csv` have a **Repeats** column with these flags and a list of what was found. The pooled numbers are
  unchanged.
- The Runs step shows the result line under its buttons now, where it has the dock's whole width.
### What the command line can do, the window can do: an audit and the first gaps closed (PARITY-1, 2026-12-25)
- **Simulate > Force field > More options > Parameter overrides** takes the overrides file that `--overrides` takes, for all six
  set-ups. The file is read as the command line reads it. What it replaces, or what is wrong with it, shows under the field, and
  the folder records every replaced parameter.
- New under **More options** in the tool windows: Only these bonds (Bond strengths, `--bond`), Poses refined (Binding energy,
  `--refine`), Groups: acids or bases only (pKa, `--acids`, `--bases`), Measured values at a temperature (Molecule sheet,
  `--at`), the surface tension without surfactant (Surface tension isotherm, `--sigma0`). The Structure window has how far g(r)
  goes (`--r-max`). More options is closed until asked for, so each window looks as it did.
- **docs/dev/CLI_GUI_PARITY.md** lists every command and option of `quantabench-cli` with where it is in the window, and ranks the
  gaps that are left. A test fails when a new command or option has no line in `docs/dev/cli_gui_parity.toml`.
### Three faults found on 2026-12-24 (FIX-14)
- Fixed: **`md resume` could start a run again from step 0 and write over its results.** This happened when the folder had results but `run.json` had
  no record of a segment: the engine had been started by hand, or the computer restarted first. `md resume` now goes on from the newest checkpoint
  that fits the output files, cuts them back to that step, and records the segment. With no such checkpoint it refuses and changes nothing.
  `md run` refuses such a folder and points to `md resume`. `md status` says when a folder is in this state, and the Run button reads Resume.
  It holds for every kind of run: slab, bulk liquid, viscosity, solvation, one molecule through the surface, film on water and two liquids.
- Fixed: **a DOI with brackets was linked only in part** in the write-up of MD runs (`md write-up`, Simulate > Runs > Write up...). Halgren's
  MMFF94s paper, `10.1002/(SICI)1096-987X(199905)20:7<720::AID-JCC7>3.0.CO;2-X`, showed as plain text with `720::AID-JCC7` as the only link. The
  window and the Markdown file now show the DOI as printed and link it whole. The plain reference list gives such a DOI and the address that works.
  A DOI with a semicolon in a folder's own reference line is no longer cut at the semicolon. Tools > Measured properties opens such a DOI rightly too.
- Fixed: **a report called a number "measured" that somebody had typed in.** A value to compare with is "measured" only when QuantaBench looked it up,
  and then its source stands beside it. One given at set-up (`--sigma-ref`, `--density-ref`, `--dhvap-ref`, `--viscosity-ref`, `--diffusion-ref`,
  `--reference`, `--reference-tension`, or the fields in the window) is a "reference value given at set-up", with its note or the words "no source noted".
  This holds for the reports of slabs, bulk liquids, viscosity, solvation, the surface of water and water against another liquid, for the write-up's table
  and for the line under the live plot.
### A dialog closed at the wrong moment, and how good binding energies are (FIX-13, BIND-1, 2026-12-24)
- Fixed: a dialog that was closed in the moment its background thread ended could take the whole program down ("QThread: Destroyed while thread is still
  running"). It now waits for the thread first. Seen as a rare crash of the tests on macOS.
- docs/BINDING.md has the benchmark now: with GFN2-xTB and CPCM-X nine PFAS on a resin's site come out in the right order for the most part (rank correlation 0.72), and
  quaternary ammoniums of different size do not (−0.55).

### The force field that all the runs of a refit point to (FF-3, 2026-12-24)
- **`quantabench-cli md ff-surrogate RUN RUN ...`** learns from every bulk-liquid run of a refit, the ones that missed included, how density and heat of
  vaporization depend on the parameters, and finds the set that should fit all the measured values best. It checks itself first by predicting each run from the
  others, and says so when it should not be used. On liquid argon four runs predict the density of four others within 0.002 g/cm³. `--next 3 -o FOLDER` writes the overrides of the runs to do next; `--at NAME=VALUE` says what to expect anywhere.
  Runs with saved frames (`--frames-ps`) count for several, because their gradients go in as well.

### Hydrofluoroethers in the force field (FF-1f, 2026-12-24)
- **`oplsaa-pf`** types HFE-7000, -7100, -7200, -7300, -7500 and the other open-chain ethers with an alkyl group on one side of the O and a perfluoroalkyl group
  on the other, and dialkyl ethers up to the glymes. Every charge is a published one: OPLS-AA's ethers and Black et al.'s perfluoroethers give the O the same,
  so half of each makes a neutral molecule. The C-O-C angle and the torsions about the O's two bonds are fitted to quantum chemistry. Such a molecule is labelled
  `transferred`; compare its density with a measured one before a slab (HFE-7000's agrees: 1.402 ± 0.005 against 1.404 g/cm³). Why, and what is refused: docs/FORCEFIELDS.md.

### Perfluoroether bonds that can turn (FF-1g, 2026-12-25)
- **`--ether-torsions refit2026`** (every `md` command that sets up a run) and Simulate > Set up > Force field > Perfluoroether torsions: a refit of five
  torsions beside the O of a perfluoroether. With the published set (`black2017`, still the default) these bonds have barriers of 9 to 13 kcal/mol in the
  whole force field, against 3 to 5 in quantum chemistry, so a simulated liquid keeps the conformers it was built with. The refit follows the quantum
  chemistry scans within 0.05 to 0.33 kcal/mol (rms) and is the same for both directions of rotation. It also acts on the perfluoroalkyl side of
  hydrofluoroethers. No liquid property has been compared yet.
- A perfluoroether's notes say which set it has and what that means. ff.params, run.json and the methods paragraph name the refit. docs/FORCEFIELDS.md has
  the scans, the fit, what the paper's own tables and figures show, and a figure. `scripts/ether_torsions.py` repeats all of it.

### Adsorption to the surface of water from a simulation (MD-PMF-1, 2026-12-24)
- **`quantabench-cli md water-surface`** and Simulate > Set up > One molecule through the surface of water hold a molecule at every depth in turn, from the
  vapour down into the water, and **`md surface-energy`** gives the free energy at each, K_ia with its error, and for a neutral molecule log Kaw. A second copy goes
  the opposite way through the other surface, and the report says whether the two agree. With `--per-side 4` eight copies share the work. Simulate > Runs
  draws the free energy while the run goes on. Measured K_ia of 39 surfactants stand beside it (`--refs measured`).
- The **Molecule sheet** has log K_ia now: estimated, measured, and from your own finished runs.

### How strongly a molecule gathers at the surface of water (SURF-1, 2026-12-24)
- **`quantabench-cli surface-activity SMILES`** estimates log K_ia, the air-water interfacial adsorption coefficient, and the concentration from which the
  surface tension falls, from the molar volume and the charge: 0.4 log units off on average over 39 measured surfactants, each predicted from the others.
- **Tools > Surface tension isotherm...** draws the estimated curve of a SMILES as a dashed line, alone or beside the measured points, and gives the log
  K_ia of your own measurements. `columns --with surface` adds the estimate to a table.

### Errors in the window (2026-12-24)
- On Windows, started from the Start menu, an unexpected error was never shown: the app has no console there, and the attempt to write to it failed first.
  Every such error now goes to `errors.log` in the app's log folder and opens a window that says it in a sentence, with the traceback behind Show Details
  and a Copy button. The same error does not open a window again and again, and a table that cannot be saved because Excel has it open is told as that.

### Menus in order (2026-12-24)
- **View** and **Tools** list their entries in groups, in the order one looks for them, instead of the order the panels were built in: under Tools first Find a
  property, the Molecule sheet and Measured properties, then the calculators for one molecule, then those for measurements, then the app's own.

### Everything about a molecule on one page (SHEET-1, 2026-12-24)
- **Tools > Molecule sheet...**, the molecule list's right-click menu and **`quantabench-cli sheet MOLECULE --out page.html`** put the computed pKa, the charge
  at a pH, log Kow, log D, log Kaw, Henry's constant and, if asked, the bond strengths beside what was measured, and the density, the surface tension,
  the boiling point and more, measured and from your own finished MD runs of the molecule. Saved as a web page in one file, a PDF, Markdown or JSON; the assistants' tool is `molecule_sheet`.

### A new README (2026-12-24)
- What QuantaBench does today, with pictures, a short list of commands and the way into the guides. What it said about every button is in the User guide.

### More columns for a table (COL-1, 2026-12-24)
- **Analyze > Columns > Compute more columns...** and **`quantabench-cli columns RUN --add pka,partition,bonds`** compute the pKa of the strongest acid and
  base with the ionized share at a pH, log Kaw, log Kow and log Koa, or the weakest bond, for every molecule of a run or a list: descriptors for a
  property model that a build does not make. Several molecules at a time; Stop keeps what is done, and the command goes on where it stopped.

### Free energy of solvation: a second methane run, and what the check does and does not show (MD-FEP-1, 2026-12-25)
- docs/SOLVATION_MD.md has both methane runs in TIP4P water now: 2.23 ± 0.14 and 2.40 ± 0.10 kcal/mol, which agree within their errors, against a measured 1.99.
  The earlier text called Jorgensen's 2.60 a value "for the same force field". That is not established: that work used the latest OPLS-AA, whose methane parameters were changed in 2022, and
  QuantaBench has those of 1996. The doc now lists what two short runs of one small molecule do not test: the charges, larger molecules, the default settings and the GPU.
- No change to the program.

### Free energy of solvation from a simulation (MD-FEP-1, 2026-12-24)
- **`quantabench-cli md solvation`** and Simulate > Set up > One molecule in water or another liquid switch a molecule off step by step in water, another
  liquid or its own, and **`md solvation-energy`** gives the free energy with its error (MBAR), log Kaw, the partition coefficient between two
  liquids or the vapour pressure, with checks of the windows' overlap and of their two halves. On OpenMM, with pause and resume like every run.
- TIP4P joins the water models.

### pKa of acids and bases (PKA-1, 2026-12-24)
- **Tools > pKa...** and **`quantabench-cli pka`** compute the pKa of every acidic hydrogen and every basic nitrogen of a molecule in seconds,
  each with the mean error for its kind of group and the share that is charged at a pH: GFN2-xTB energies in water with and without the proton,
  on straight lines fitted to IUPAC's values. For carboxylic acids the mean error is 0.42, and 0.33 for ten PFAS acids that the line
  never saw. `--like SMILES=VALUE` goes by a measured relative, `--measured` shows the measured value beside it, `--list` does a table.

### Measured pKa values from IUPAC's tables (DATA-4, 2026-12-24)
- **`quantabench-cli measured COMPOUND --property pka`**, and `pkah` for how strong a base is (the pKa of its conjugate acid), read IUPAC's
  digitized tables: 24,000 graded values in water for more than 9,000 compounds, at the temperature asked for. In Tools > Measured properties..., the Analyze
  table's columns and the assistants' tool too. The tables are fetched the first time (7 MB) and are not for commercial use (CC BY-NC 4.0).

### Measured log Kow, solubility in water and pKa (DATA-3, 2026-12-24)
- **`quantabench-cli measured COMPOUND --property log_kow`** (also `water_solubility`, `pka`) and Tools > Measured properties... read them from
  the experimental records PubChem gathers, each with its source. Estimates are left out and copies count once.
- A vapour pressure, a boiling or a melting point that no article and no handbook has comes from there too, which covers many PFAS.
- **`partition --measured`** also shows the measured log Kow, and `--of log_kow --like SMILES`, or **Look up**, finds a relative's.

### How a simulated liquid and its surface are built (MD-STRUCT-1, 2026-12-24)
- **Simulate > Runs > Structure...** and **`quantabench-cli md structure RUN...`** read the frames a finished surface-tension slab saved:
  how many molecules each one touches and the g(r) curves, the gauche share of every backbone torsion, the groups the surface
  shows the vapour against a cut through the liquid, and how the molecules lie there. No new simulation. Several runs give one table.

### Binding energies (BIND-1, 2026-12-24)
- **Tools > Binding energy...** and **`quantabench-cli binding`** rank a sorbent's functional groups for a PFAS, or PFAS for a group: the free
  energy of holding the two together in water, another solvent or the gas phase, its parts, the closest contacts and the best pose,
  which the window draws. Seventeen groups are built in (quaternary ammonium, amines, amide, urea, fluoroalkyl, ...) and any
  SMILES works. Energies from g-xTB, a density functional (with a counterpoise correction) or GFN2-xTB.
- α-, β- and γ-cyclodextrin are built in with an open ring, and half of the start poses thread the guest through it.
- `scripts/binding_benchmark.py` tests the recipe against measured selectivities of ion-exchange resins, cyclodextrins and ion pairs.
- An xtb program built without CPCM-X (conda-forge's) now says so in `partition` instead of ending in a page of output.

### Measured Henry's law constants (HENRY-1, 2026-12-24)
- **`quantabench-cli measured COMPOUND --property henry`** and Tools > Measured properties... find the measured air/water partition
  coefficients (log Kaw) of a compound in Rolf Sander's compilation of Henry's law constants (10,173 species, PFAS among them), with
  every source, its kind and its notes. Predictions in it never count as measured.
- **`partition --measured`** and **Compare with measured log Kaw** in Tools > Partition coefficients... put them beside the computed
  value. A relative no longer needs its value typed: `--like SMILES`, or **Look up**, finds it.

### Surface tension against concentration (ISO-1, 2026-12-24)
- **Tools > Surface tension isotherm...** and **`quantabench-cli isotherm FILE.csv`** turn surface tensions measured at several
  concentrations into the maximum surface excess, the area per molecule and the critical micelle concentration, with errors, by
  Langmuir's (Szyszkowski), Volmer's or Frumkin's equation, and say when another one fits as well and gives another area. `--films` puts films on water from MD on the measured curve: which concentration
  makes each, and the pressure measured there. Find a property, the Methods guide and the assistants' tools know it.

### Measured values as columns of the Analyze table (DATA-1c, 2026-12-24)
- **Columns > Look up measured values...** finds the measured density, surface tension or any other property of Measured
  properties for every molecule the table shows, and adds each as a column with its unit, its error and its source: a target for a
  property model, or the measured axis of a plot. The values are written to a CSV file and stay with the project.

### Water beside another liquid: the interfacial tension (SIM-6, 2026-12-24)
- **`quantabench-cli md water-slab --oil SMILES`** and **Simulate > Set up > Water and another liquid** put an alkane, a
  perfluoroalkane or another liquid that does not mix with water beside it, at 1 atm and a constant area, and give the
  interfacial tension, the density of each liquid and the profiles. With `--smiles`, a film between the two.
- **`quantabench-cli measured COMPOUND --property interfacial_tension_water`** finds the measured one in NIST's ThermoML Archive, and
  `--refs measured` puts it in the run's report. Find a property knows both.

### Measured values in an MD report by themselves (DATA-1b, 2026-12-24)
- **`--refs measured`** on `md setup`, `md liquid-slab`, `md bulk-liquid` and `md transport`, and a box in the Simulate dock's
  Protocol step, look up the measured density, surface tension, heat of vaporization, viscosity or self-diffusion coefficient at
  the run's temperature, so its report and its live plot compare with them. The folder keeps the sources.

### Bond strengths (BDE-1, 2026-12-24)
- **Tools > Bond strengths...** and **`quantabench-cli bond-strengths`** compute the enthalpy at 25 °C of breaking each
  single bond outside a ring, weakest first, as a table and on a drawing of the molecule (`--image`), for neutral molecules
  and singly charged anions such as PFOA's. The energies come from ωB97M-V/def2-TZVPPD through Psi4 (mean absolute error
  1.1 kcal/mol over 18 bonds with well-known values), another functional, or g-xTB in about a minute (3.6 kcal/mol).
  `--list` does a list; Find a property and the assistants' tools know it. docs/BOND_STRENGTHS.md has the test.

### Fixed: a crash of the window when docks are re-arranged (TEST-WIN-1, 2026-12-24)
- When a group of docks was taken apart while Qt was still moving its tabs (a workspace switch, closing or dragging a dock),
  Qt could crash the whole program. It is Qt's own fault: it destroys the group's tab bar before the animation that moves
  it. QuantaBench now ends those animations first.
- Selecting a job that waits on another computer, with nothing waiting on this one, no longer raises an error in the Jobs dock.

### Find a property (FIND-1, 2026-12-24)
- **Tools > Find a property...** (Ctrl+Shift+F) and **`quantabench-cli find`**: type what you want to know, such as "log P" or
  "heat of vaporization", and see every way QuantaBench gets it: measured, estimated, from quantum chemistry or from
  molecular dynamics, how good each is, how long it takes, the command for your molecule, and a button that opens the right
  place. It also says what QuantaBench cannot do and what comes nearest. Help > Search finds the properties too.

### QuantaBench as a tool for Claude and other assistants (MCP-1, 2026-12-24)
- **`quantabench-cli mcp`** is a Model Context Protocol server: an assistant such as Claude Desktop or Claude Code can read
  the guides, measured values, runs, reports and tables, and start builds and MD runs. `--config` prints its settings,
  `--read-only` leaves out what starts or writes something. It stays in the output folder and deletes nothing.

### Films on water: surface tension and surface pressure (MD-WATER-1, 2026-12-24)
- **`quantabench-cli md water-slab`** puts a PFAS or another surfactant on both surfaces of a layer of water at a chosen area
  per molecule, with Li⁺, Na⁺ or K⁺ for an anion, or writes clean water. **`md water-slab-properties`** gives the surface
  tension, the surface pressure against the clean water, how many molecules stayed at the surface and how upright they stand,
  and the density profiles; several films make the isotherm (`--csv`).
- **Simulate > Set up > Film on water** does the same in the window, with the surface tension so far in the Runs step's plot;
  the `water-slab` template for `md setup`; `md write-up` describes the runs.
- Rigid water in the OpenMM engine: TIP4P/2005 (the default), OPC, SPC/E and TIP3P, with the X-H bonds of the film rigid too,
  at 2 fs. The energies agree with LAMMPS' for the same coordinates.

### Which force field parameter to change, from one run (FF-3, 2026-12-24)
- **`quantabench-cli md bulk-liquid --frames-ps 5`** saves frames of the liquid and the gas (OpenMM), and three commands read
  them: **`md ff-gradients`** lists how fast the density and the heat of vaporization change with every ε, σ, charge and
  torsion, with errors; **`md ff-reweight --set epsilon:TYPE=+1%`** gives what the run would have shown with other values;
  **`md ff-step`** fits a few parameters shared by several liquids to their measured values, holds them back by priors and
  writes the overrides for the next runs.
- The energies rebuilt from the frames are compared with the run's own first, and a mismatch stops the analysis. The gradients
  of liquid argon from two runs agree with those of four more runs at other values of ε and σ.

### Viscosity and self-diffusion of a liquid (SIM-5, 2026-12-24)
- **`quantabench-cli md transport`** writes a run folder that keeps a bulk liquid flowing with a weak wave-shaped force, on
  LAMMPS or OpenMM, and **`md transport-properties`** gives the shear viscosity and the self-diffusion coefficient with their
  errors. Three strengths of the force show whether the flow was weak enough; if not, the report extrapolates to none. The
  self-diffusion coefficient is corrected for the size of the box.
- **Simulate > Set up > Bulk liquid (viscosity, self-diffusion)** does the same in the window, with the viscosity so far in
  the Runs step's plot; the `liquid-transport` template for `md setup`.
- Checked on the Lennard-Jones liquid at its triple point: 3.19 ± 0.04 (OpenMM) and 3.22 ± 0.03 (LAMMPS) in reduced units,
  against 3.24 ± 0.04 from Green-Kubo.

### Writing up MD runs (WRITE-UP-1, 2026-12-24)
- **Simulate > Runs > Write up...** and **`quantabench-cli md write-up DIR...`** turn finished liquid runs
  into a methods section: paragraphs with every recorded setting (a range where the runs differ), the references behind
  them, a results table with the replicas pooled beside the measured values, and a checklist of what to fix or to say
  before the numbers are published. Citations as numbers, as author and year, or as `\cite{...}` with BibTeX; the table
  as CSV.

### The User guide: recipes, molecular dynamics and pictures (USER-GUIDE-1, 2026-12-24)
- **"How do I calculate ...?"** (chapter 25): one recipe per property, from conformers and spectra to partition
  coefficients, densities, surface tensions and tables for thousands of molecules, each with the button, the command, the
  column the number lands in and what to watch out for.
- **"Molecular dynamics, from a molecule to a number"** (chapter 35): which run answers which question, testing a force
  field on the bulk liquid first, setting a slab up, reading the report, and what to do before the number is published.
- **Pictures** in chapters 20, 25, 35 and 40, taken by `scripts/user_guide_shots.py`; the guide's window fits them to its
  width.
- docs/VISION.md's comparison with other tools is up to date again.

### What a run has measured so far (SIM-4, 2026-12-24)
- **Simulate > Runs plots the result while the run goes on:** a slab's surface tension (blocks of 0.25 ns, the running mean
  with its standard error from the end of the settling time on, and the measured value when the folder has one), the bulk
  density the same way, and a steered pull's force against the distance. A line under the plot says where it stands ("σ so
  far 12.4 ± 0.4 mN/m from 3.25 ns"). The plot starts with what the run is for; the temperature, energy, density and
  pressure of the log are in the same list. Only new lines are read (a finished slab's 9 MB of samples: 0.1 s once, then
  0.01 s). The number to report still comes from **Surface tension** or **Bulk properties**, which check it.
- The plot follows the window's light or dark colours.

### A bulk liquid with its gas phase (SIM-2, 2026-12-24)
- **`quantabench-cli md bulk-liquid`** writes a run folder for a bulk liquid (NPT) and the same molecule in the gas
  phase, on LAMMPS or OpenMM, with the force fields, overrides, pre-flight checks, pause and resume of the slabs.
- **`md bulk-properties DIR...`** gives the density, the heat of vaporization, the cohesive energy density and the
  solubility parameter, the thermal expansion and the isothermal compressibility, each with its standard error, against
  measured values when the folder has them; several folders make a table.
- **Simulate > Set up > Bulk liquid** (and the `bulk-liquid` template, until now listed as planned) does the same in the
  window, with **Bulk properties** in the Runs step.

### Charge and torsion overrides (FF-1c, 2026-12-23)
- **`md liquid-slab --overrides FILE.json` now replaces charges and torsions too**, not only Lennard-Jones parameters:
  `"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}` (the balance type keeps the molecule neutral) or
  every atom's charge (`"atoms": [...]`), and `"dihedrals": {"F-CT-CT-F": [-2.5, 0, 0.25, 0]}` (V1 to V4, or
  `[[K, n, phase], ...]` for the Fourier style of GAFF2, OpenFF and perfluoroethers). Every replaced value is recorded
  with the old one and its source, in ff.params too, and the force field's label says it was overridden.
- **Changed: an unknown section in the file is an error.** A misspelt section used to be ignored, so the run went on
  with the force field's own parameters.

### Partition coefficients between air, water and octanol (PART-1, 2026-12-24)
- **Tools > Partition coefficients...** and **`quantabench-cli partition`**: log Kaw with Henry's law constant, log Kow and
  log Koa of a neutral molecule at 25 °C, and the coefficients with 20 other solvents, from GFN2-xTB conformers and the
  CPCM-X solvation model (the xtb program, 6.6 or later). From a measured relative with `--like`, at a pH with `--pka`,
  for a list with `--list` (a second run continues it).
- Two groups that CPCM-X solvates too weakly, aliphatic OH and iodine, get a constant fitted to the 642 measured hydration
  free energies of FreeSolv. With it, log Kaw of 21 neutral PFAS that are not in FreeSolv has an RMSE of 0.42 log units
  (1.19 without it; GFN2-xTB/ALPB 2.79). log Kow of PFAS is less good (1.0). docs/PARTITION.md has every number.
- The Methods guide has an entry on CPCM-X.

### Measured properties of a compound, from journal articles and handbooks (DATA-1, 2026-12-24)
- **Tools > Measured properties...** (also in the molecule list's right-click menu) and **`quantabench-cli measured`**:
  density, surface tension, heat of vaporization, vapour pressure, viscosity and 12 more properties of a pure compound
  at a temperature, given as a SMILES, a name, a CAS RN or an InChIKey. The articles of NIST's ThermoML Archive (five
  journals, 2003 to 2019, each value with its uncertainty, sample and DOI) and, with the new `data` extra
  (`pip install "quantabench[data]"`), what REFPROP, the CRC Handbook, the VDI Heat Atlas, Perry's and others compiled,
  side by side with the spread between the sources. A plot of every measured point against the temperature, CSV export,
  and `--list` for a whole molecule list. docs/MEASURED_DATA.md says how an article becomes a number.
- **PubChem's experimental strings (PUBCHEM-1):** "25 dynes/cm; 0.025 Newtons/meter" is one surface tension of 25, not
  a second one of 0.025; "Relative density (water = 1): 1.2" is 1.2, not 1.0; a Density string's heat capacities,
  vapour densities (air = 1) and conductivities are no longer read as densities; lb/cu ft, lb/gal and Newtons/meter are
  understood. 411 of the 43,382 distinct strings of the November pull read differently now, 398 of them densities.

### Small fixes (FIX-12, 2026-12-24)
- Two conformers that are the same to rounding read ΔE 0.00, not 2.82e-08.
- The playback bar's text and the Simulate dock's molecule end in "..." when they are too long for their place, with the
  whole text in the tooltip, instead of being cut in the middle of a word.
- The Machines dock's table keeps room for up to four computers in a low dock (it could shrink to one row).
- `quantabench-cli ... | head` ends quietly instead of with a traceback.

### A Campaigns dock, and pausing a campaign's machine (CAMPAIGN-2, 2026-12-19)
- **View > Campaigns** (Simulate workspace): the MD campaigns in the output folder, each with its slot counts and
  MAE, one row per machine (working, stopping, paused, stopped or idle; its run with ns done and the ETA; its stop
  file), the liquids' summary table, the runs and the selected machine's log, read every 30 s while shown. **Pause
  now**, **Stop after this run** and **Resume** act on the selected machine, this computer or another one.
- **`quantabench-cli campaign pause|stop|resume DIR [--machine NAME]`**: the same from the command line. Pause writes
  the machine's stop file and asks its running run to pause at its next checkpoint; resume removes the stop file and,
  on this computer, starts the agent, which continues the paused run. Both reach another machine through SyncThing.
- An agent now waits 60 s before resuming a run that paused on request, so a stop file that syncs a little after the
  pause still holds it. A paused run's progress shows its real ns done (the `md status` count).

### GBSA as a choice; GIPF at 0.001 au too; A₊/A₋ cut at V = 0; a color bar in the 3D view (ENG-3, 2026-12-15)
- **Refinement > Solvation model** (`build --solvation-model alpb|gbsa`, setting `build.solvation_model`): ALPB, the
  default as before, or GBSA for the xtb program and tblite. A science setting, stored with each run. Where GBSA has
  no parameters for the solvent (xtb 6.7.1: ethanol, octanol, ethyl acetate, and with GFN1-xTB also DMF and hexane)
  the xtb program stopped with "not parametrized"; the run now goes on with ALPB, as tblite does, and the molecule's
  notes, the run log, `solvation_model` and `phase_notes` say so. The job dialog has the same choice.
- **The Murray-Politzer GIPF statistics on the 0.001 au density surface as well**, the isovalue of the published
  GIPF work: `qm_surf_esp_sigma2_tot_iso001` and the other GIPF columns (area, volume, V min/max, means, σ²₊, σ²₋,
  σ²tot, ν, Π, A₊, A₋), each named as its 0.002 au column plus `_iso001`, and `qm_surf_iso_au_iso001` = 0.001. The
  0.002 au columns keep their names. Where the cube's grid does not hold the 0.001 au surface the columns are left out,
  with a QM note. HF/def2-SVP water: σ²tot 437 (0.002 au) and 315 (0.001 au) (kcal/mol)².
- **Changed: A₊ and A₋ are cut at the V = 0 line** (`qm_surf_esp_area_pos_A2`, `_neg_A2`, and the Surfaces panel's
  Area V > 0 and V < 0): each triangle is split along its zero line instead of summing the vertex areas of each sign.
  Exact for a potential linear on each triangle, and much less dependent on the mesh. HF/def2-SVP water's A₊ changes by +0.2 % (0.002 au) and
  −0.3 % (0.001 au); a run resumed across this change mixes the two in these two columns.
- **Surfaces: the ESP colour scale in the 3D view**, at its right edge, labelled in the display unit and following
  the colormap, range and theme (Surfaces > Color > Color bar in the 3D view, on by default), so screenshots of the
  view carry it.

### Settings > Machines (SETTINGS-1, 2026-12-15)
- **Settings > Machines**, the last page of SETTINGS-1 (Spartan's Available Servers and Embedded Server). *Known
  computers* lists this computer and every other one the settings folder knows, from what is stored (the machine
  registry and the workers' status files; no worker is asked): system and devices, lanes, run priority, grid split,
  the last pause it reported, its worker's address and how old the record is. Below it are the values the workers
  share, until now only in settings.json: worker addresses typed by hand (`dist.workers`), where a worker listens and
  on which port, the shared token (hidden until *Show the token*; *New token...* asks first) and how long a grid run
  waits for a computer that went quiet. Every value is shared by the computers that use the same settings.json, and
  none is a science setting. The settings reference (User guide, chapter 50) has the page.

### Projected areas and a monolayer calculator (DESC-4, 2026-12-15)
- **New descriptors `proj_area_min_A2`, `proj_area_max_A2`, `proj_area_mean_A2` and `proj_area_axis1_A2` to
  `proj_area_axis3_A2`** (each `_best` and `_boltz`): the molecule's van der Waals shadow on a plane, smallest and
  largest over orientations, the mean over orientations and the views along its principal axes, in Å², with the radii
  of Settings > Surfaces & radii. The area of each shadow is exact (no grid); the min and max agree with 20,000 sampled
  directions to 0.1 % for PFOA, PFOS and GenX. Molecules built before have no such columns.
- **`quantabench-cli monolayer`** and **Tools > Monolayer calculator...**: area per molecule, molecules per nm², Γmax
  (mol/m², µmol/m², mg/m²), the area an amount covers and the amount a surface (or a BET area per gram) holds, for an
  upright (default), flat or randomly oriented layer and a packing fraction (hexagonal 0.9069 by default, 0.547 for
  random sequential adsorption, or any value). Input: SMILES (a quick MMFF94s estimate), a run folder, or a typed area.

### Small fixes (FIX-11, 2026-12-15)
- **Fixed: `quantabench-cli update --restart-worker` said no worker from this checkout ran on a Mac whose worker
  did.** The check went by the worker's interpreter with links followed, and a venv's `bin/python` links out of the
  checkout. On macOS the command line also shows Homebrew's framework Python in its place. The worker is now matched
  by the checkout: its working folder, the venv it was started from, or a path on its command line such as
  `.venv/bin/quantabench-cli`. When it runs QuantaBench and nothing says from where, it counts as this checkout's.
  The message also tells "no worker" apart from "a worker of another checkout".
- Two GUI tests no longer depend on the computer that runs them: the Simulate panel's vacuum check on a machine whose
  LAMMPS can use a GPU, and the Molecules dock's width under Qt's offscreen platform on Windows.

### MD campaigns over several machines (CAMPAIGN-1, 2026-12-13)
- **`quantabench-cli campaign check|work|status DIR`**: many liquid-slab sigma runs from one `campaign.json` in a
  synced folder, run by an agent on each machine. Replicas per liquid and box size, a new attempt with a new seed
  after a blow-up, a third replica when two disagree by more than 1.645 combined standard errors, machine rules (box
  size limit, variant, priority, order), claims that keep two machines off one slot, and `status.md`, `summary.csv`
  and `runs.csv` with each liquid's pooled and box-corrected sigma against its reference. See `docs/CAMPAIGNS.md`.

### A lattice start's compression in several LAMMPS runs (2026-12-07)
- **Fixed: a lattice start's bulk could stop with "Out of range atoms - cannot compute PPPM" during its NVT
  compression.** PPPM sets the margin of its grid for atoms that leave the box between neighbor-list builds when a
  run starts, and the compression shrank the box under it in one 50 ps `fix deform` run: 100 C6F14 from 49.5 to
  32.2 Å stopped at 34.7 Å, the box 30 % smaller (FF-2 gate, 2026-12-06). `in.bulk` now compresses in several runs
  along the same straight path, each one set up anew: as few as keep every run's shrink of a box edge within 5 %
  (that box: 11 runs of 4.5 ps). The target box, the stage's total time and its steps are unchanged, and a
  compression within 5 % stays the single run it was.
- A segment resumed inside the compression continues the runs (each skipped once its end step is past); folders
  written before keep their `in.bulk`, and their resumed segments use the runs too. The MD benchmark's start box
  (`in.prep`) is compressed the same way. OpenMM is not affected: it moves the box itself every 100 steps.

### σ's error bar from 0.5-ns blocks and the blocking plateau (SIGMA-ERR-1, 2026-12-15)
- `md surface-tension` now gives three error bars for every σ it reports (on the fly, rerun, corrected and the
  on-the-fly test area): 1-ns blocks as before, blocks half as long (0.5 ns), and the plateau of the Flyvbjerg-Petersen
  blocking curve, found by a simple rule that docs/SURFACE_TENSION.md states. The report has a line with all three.
- **`md surface-tension --sigma-error blocks|half-blocks|plateau`** and the setting `engines.md_sigma_error`
  (`settings --md-sigma-error`) choose which one leads. The default is the 1-ns blocks, so reports read as before.
  `surface_tension.json` keeps `sem_mN_m` as the headline error and adds `sem_blocks_mN_m`, `sem_half_blocks_mN_m`,
  `sem_plateau_mN_m`, `blocking_plateau`, `error_bar` and `sigma_error`. Re-run `md surface-tension DIR --rerun none
  --keep-frames` on a finished run to add them without any MD.

### Single-precision σ samples without the per-run offset (SIGMA-F32-1, 2026-12-06)
- OpenMM σ samples taken at the run's own single or mixed precision (Apple GPUs, GPUs without FP64, the CPU platform)
  were each off by a constant of their own (−0.50 to +0.51 mN/m against the double-precision rerun of the frames).
  The cause was the float32 rounding of the two strained boxes. Their strain now moves by at most 5 % to where both
  boxes round alike, which removes ~90 % of the offset (on the MacBook's GPU: −0.40 → −0.03 and +0.34 → +0.06 mN/m;
  on the CPU platform: +0.54 → +0.03 and +0.42 → +0.01). Samples in double precision are unchanged.

### Multiple time stepping for OpenMM slabs, opt-in (MTS-1, 2026-12-06)
- **`md liquid-slab --engine openmm --mts OUTER/INNER [--mts-split nonbonded|reciprocal]`**: the slab's NVT
  evaluates the nonbonded forces (or only their PME meshes) every OUTER fs and the bonded forces and the thermostat
  every INNER fs, the folder's time step. Off by default. On the MacBook's GPU, 4/2 fs made a 10,000-atom C8F18 slab
  1.32 x faster than plain 2 fs, and 6/3 1.59 x. On the workstation, whose double-precision σ samples MTS cannot
  shorten, it was 1.10 x and 1.23 x. Validated 2026-12-07 (BACKLOG MTS-1):
  three C8F18 runs at 4/2 fs gave σ 16.46 ± 0.49 mN/m against 16.11 ± 0.27 at 1 fs and 16.13 ± 0.34 at plain 2 fs, and
  the workstation's validation run was 1.15 x faster than its plain 2 fs runs. `md setup --template liquid-slab-2fs --mts 4/2` takes it too. A pre-flight check puts the outer
  step against the fastest bond's period; run.json, README.txt and the log record it.

### Setup templates (SIM-2 PR 1, 2026-12-05)
- **Common MD setups as templates:** `quantabench-cli md templates` lists them and `md setup --template NAME
  --smiles ...` writes one's folder; the Simulate panel's Protocol step offers the same list. Ready: the liquid slab
  with this computer's recommended settings, the validated surface-tension recipe (OPLS-AA/PF, OpenMM LJ-PME, lattice
  start, 1 + 2 + 10 ns), the same at a 2 fs time step for molecules without hydrogen (refused for others), a LAMMPS
  reference value, and the rigid pull (Surface builder). Planned and listed: bulk liquid, solvation box, polymer
  melt, liquid-liquid interface.
- Each template's help says what it measures, where its values come from and what the choices cost, including the
  lateral box size and the 2 fs time step, which stay options: no default changed.

### The Simulate panel (SIM-1 PR 2, 2026-12-05)
- **The Simulate dock is a stepper:** System, Force field, Protocol, Engine, Review and write, Runs, each a step that
  folds to one line. It sets up a liquid slab for its surface tension from the selected molecule and writes the folder
  `md liquid-slab` writes for the same choices (same defaults); a molecule on a surface still goes through the
  Surface builder.
- **Force field step:** the force field with Check typing (on a worker thread), the F-C-C-F torsion option, the
  long-range treatment, the LJ cutoff (screening length), the purpose and the Coulomb accuracy, with the
  recommendation for the setup and how the choice differs from it.
- **Review and write:** Check runs the pre-flight checks without writing; errors block the folder, Apply makes the
  change a finding's fix names (vacuum, slab thickness, lateral edge, time step); the run time from each machine's
  MD benchmark; Write folder, or Write and run as an MD job.
- **Runs step:** the output folder's MD runs, the selected run's state, speed and ETA, a plot of its temperature,
  energy, density or pressure, Run / Resume, Pause, Stop now, Open folder and Surface tension (σ ± error and the
  report).
- **A new window follows the MD runs a supervisor on this computer runs** (started from the command line, or before
  the window was closed) in the Jobs dock.

### OpenMM slab frames from the production on (OPENMM-2, 2026-12-05)
- **A new OpenMM liquid slab saves `slab.dcd` from the production's first step**, not from the start of the settle
  part: the double-precision rerun, its check and the frame analyses (test area, isotropy) use only the production,
  so the settle part's frames cost rerun time and disk for nothing (1/6 of both at 2 + 10 ns).
  `md liquid-slab --frames-in-settle` (`frames_in_settle` in `liquid_setup.json`) keeps them, to watch the slab settle.
  Folders written before keep their frames from step 0, also when resumed.

### `doctor` checks the Psi4 environment (DOCTOR-1, 2026-12-05)
- Under its `psi4 Python` line, `quantabench-cli doctor` now shows whether qcelemental can convert units with the
  installed pint (`!!` with `conda install "pint<0.25"` when pint 0.25+ breaks it, which would fail every QM
  optimization) and whether the -D3 and -D4 dispersion modules load (`--` with the install line when not), with the
  messages a QM run gives. `doctor --json` has them as `psi4_env`.

### MOPAC polarizability on Linux; Windows test runs (TEST-WIN-1, 2026-12-05)
- **Fixed: PM7/PM6 polarizabilities on Linux were 3-11 % low.** conda-forge's linux-64 MOPAC 23.2.5 prints a
  lopsided TDHF POLAR tensor (water 1.259 Å³, PFOA 15.07); its Windows and macOS builds, and MOPAC's finite-field
  STATIC in every build, give 1.347 and 16.80. A POLAR tensor more than 0.5 % off symmetric is now replaced by a
  STATIC run, with a note. Windows and macOS values are unchanged.
- Tests: the real-MOPAC references are the right values (1.347, 3.22) on every OS; under Qt's offscreen platform
  the test suite sets `PYVISTA_OFF_SCREEN` and skips what needs a drawn 3D view; a timing flake in `test_gui.py` fixed.

### Methods guide: the MD and surface-tension chapters' numbers (DOCS-ST-1, DOCS-MD-1, 2026-12-05)
- **The reruns' results are in the Methods guide:** σ against ThermoML for six OPLS-AA/PF liquids, the C8F18 box-size
  fit (the 40 Å box adds about 1 mN/m; 15.07 ± 0.33 for an infinitely wide surface), the replicas behind the error
  bars, the start options (no effect on σ), 2 fs for hydrogen-free liquids (same σ, faster) and the cost of each
  choice; the slab-thickness question stays open until its second run.

### Follow-ups to the 2 December PRs (Brandon's answers, 2026-12-02)
- **Test area by default also on a GPU run that is itself in double precision** (its own σ samples are double).
- **`quantabench-cli settings` hides the workers' token** (`--show-token` prints it); the unused
  `Settings.recent_files` is gone (an old settings.json still loads); `build --twist-boat-seeds`' help says 20.
- **LAMMPS inputs keep a loose backstop on the potential energy's size** (|pe| over 1e4 kT per atom at the run's
  highest temperature), for a run started by hand; the run supervisor's jump check stays the guard.
- **`md resume` refuses a run that blew up**; `md resume --after-blowup` continues it anyway, and the Jobs dock's
  Resume asks first (Cancel is the default).
- **Pre-flight:** a time step with 9-10 steps per period of the fastest bond is a note, not a warning (an alcohol at
  1 fs no longer makes Run MD folder... ask); an error in the checks after the bulk stops the run before the slab
  (`md resume` continues; `--ignore-preflight` does not stop).
- **GPU "On (require it)"** now fails the rank step's AIMNet2 single points and the frequencies too when the GPU
  environment cannot be used, as the refinement does.
- **Each benchmark records the Python environment that measured it** (`benchmarks[key]["env"]`).
- **User guide chapter 60** names GitHub issues as the place to report problems and links the developer documents.

### One app: the rank step and frequencies in the GPU environment, no "QuantaBench (AMD GPU)" (ENV-1 PR 2b, 2026-12-02)
- **The rank step's AIMNet2 single points and AIMNet2 frequencies run on the GPU too**, from the "QuantaBench"
  launcher: in the same helper as the refinement, with the GPU environment's PyTorch. The notes say where each ran;
  beside an MD run on the GPU, or when the helper cannot take them, they run on the CPU with a note.
- **One Start Menu entry:** the GPU environment (`.venv-rocm`) no longer gets a launcher of its own;
  `quantabench-cli shortcuts` (run by the setup script) removes the "QuantaBench (AMD GPU)" entry, and
  `QuantaBench.bat rocm` is gone. `scripts\install_windows.ps1 -Gpu rocm` still makes `.venv-rocm`, now only as the
  GPU environment. Two environments stay under the hood: PyPI's CPU PyTorch is much faster for CPU math (PERF-1).
- The ML line, the CPU-build note and the "On (require it)" message name the GPU environment and its setting
  (Settings > Compute > GPU environment) instead of a launcher.
- Fixed: `quantabench-cli shortcuts --remove --dry-run` removed the Windows shortcuts instead of only listing them.

### GPU lanes in the GPU environment (ENV-1 PR 2a, 2026-12-02)
- **A "gpu" lane works from the "QuantaBench" launcher:** when this environment's PyTorch has no GPU (PyPI's CPU
  build), a lane spec such as `gpu:1x4,cpu:4x2` and Automatic's GPU lane now give a lane that computes on the CPU and
  sends its ML refinements (AIMNet2; dxtb only with dxtb GPU = on) to a helper with the GPU environment's PyTorch,
  instead of "no usable GPU". The plan says "cuda:0 in the GPU environment"; the helper ends with the lane.
- **Automatic decides from the GPU environment's benchmark:** `<method>@gpuenv:cuda:0`, which `machines --bench` now
  measures through the helper when this environment has no GPU, else `<method>@cuda:0` measured in the GPU
  environment itself, against `<method>@cpu`. dxtb still gets CPU lanes unless dxtb GPU = on.
- With the GPU environment off (Settings > Compute), a "gpu" item is still refused, and the message says so.
- Not yet: the rank step's AIMNet2 single points and the frequencies in the helper; one Start-menu entry (ENV-1 PR 2b).

### Pre-flight checks for MD setups (SIM-3 PR 1, 2026-12-02)
- **Before an MD run starts, its setup is checked** for the usual reasons a run fails or gives wrong numbers: missing
  or guessed force-field parameters, charges and net charge, the cutoff against half the box, overlaps after packing,
  the k-space settings, the time step against the fastest bond vibration, vacuum and slab thickness, thermostat and
  barostat, one combining rule and one 1-4 scaling, units, the tail correction, and the disk space the outputs need.
  Each finding is an error, a warning, a note or a pass, with what to change.
- **Errors stop the run:** `md liquid-slab` and `md smd` refuse to write such a folder (`--force` writes it, the
  errors recorded as overridden), `md run` refuses to start it (`--ignore-preflight`), and Simulate > Run MD folder...
  shows the errors instead of submitting. **Warnings ask:** the dialog offers Run anyway or Cancel; the command line
  prints them and goes on.
- **`quantabench-cli md check DIR`** lists every check (`--all` with the passed ones, `--json`); `md status` and the
  Jobs dock show the summary; README.txt and `run.json` record the findings.
- **After the fact**, never stopping a run: the bulk NPT's density drift and equilibration when the bulk part ends,
  the k-space meshes LAMMPS printed for a slab (pilot A's 2 x 2 x 8 dispersion mesh is an error), and `md
  surface-tension`'s checks and whether σ's blocking curve levelled off; they appear as alerts in the Jobs dock.

### MD: LAMMPS runs stop when their energy jumps, and a bulk off its own plateau starts no slab (GUARD-2, OPENMM-2, 2026-12-02)
- **LAMMPS liquid slabs:** the run supervisor now checks each thermo row as LAMMPS writes it and stops the run when
  the potential energy jumps by more than 100 kT per atom from the row before (`--guard-energy`), or a value is no
  longer finite, with a `QB_ERROR: blow-up guard: ...` line. The inputs no longer bound the energy's size, which would
  have stopped a liquid whose energy is simply large; they still stop on a temperature far from the thermostat's.
- **Both engines:** before the slab starts, the supervisor checks that the bulk NPT ended on its own density plateau
  (the mean of its last tenth within 5 % of the median of its second half, `--guard-bulk-plateau`); otherwise the
  segment fails and `bulk_final.data` is renamed `bulk_final.rejected.data`.
- **After a blow-up,** `supervisor.log` and `md status` say to start the run over from a new folder instead of
  suggesting `md resume`, which would continue from a checkpoint that can already hold the blow-up.
- A LAMMPS run that ends with a signal after its input has run to the end (the PyPI wheel's MPI on macOS) now counts
  as done.

### The test-area σ on the fly by default on GPUs with FP64 (TA-DEFAULT, 2026-12-01)
- **OpenMM liquid slabs now sample the test area every 200 fs without being asked** wherever their σ samples are
  evaluated in double precision on a GPU with FP64 (`--sigma-precision auto` on such a GPU), so `md surface-tension`
  reports a second, independent σ with a usable error bar. It costs about 14 % more wall time on a 10,000-atom slab
  (one sample is about 36 ms on a Radeon RX 9060 XT); every 200 fs is about as precise per ns as every 100 fs at half
  the cost, and every 1 ps is 25-65 % less precise (docs/SURFACE_TENSION.md, "On the fly by default on a GPU with
  FP64").
- **Off by default on GPUs without FP64** (Apple's: keep the 1-ps frames and use `md test-area`) **and on the CPU
  platform** (not measured). `md liquid-slab --ta-every N` (steps) and `--ta-every 0` (off) always win, on any
  platform; `--ta-every auto` is the default, and `md liquid-slab --help`, README.txt and the build's printout say
  what it means.
- **Recorded where a reader looks:** each slab segment's `build` in `run.json` (`ta_every`, `ta_every_fs`,
  `ta_source` "default" or "set", `ta_why`), a `# ta_every ...` line at the top of `test_area.txt` (and at each
  resumed segment's start), `supervisor.log`, and the report's row "σ by test-area (second estimate; every 200 fs,
  the default on a GPU with FP64)" (`sigma_test_area.setting` in `surface_tension.json`). A slab resumed on a
  computer without FP64 stops sampling there, and the default never starts the samples in the middle of a slab.
- Folders written before keep `ta_every` 0 (off).

### User guide: a tour of the workspaces and the settings reference (USER-GUIDE-1, 2026-12-02)
- **Chapter 20, A tour of the workspaces:** the activity bar and its keys; what every workspace shares (the 2D and 3D
  views, the playback bar, the mouse modes and the keys of the views, the Molecules and Results docks, the menus,
  toolbars and status bar); Build, Calculate, Simulate, Analyze and Library, each with its docks and commands;
  arranging, popping out and resetting the docks; and how a typical task moves from one workspace to the next.
- **Chapter 50, Settings reference:** every page and field of Tools > Settings with what it does, its default, where
  it is stored (settings.json for every computer, this computer's own entry in it, or this computer's window settings)
  and the command line that sets the same value, then the settings.json values the dialog does not show and where
  they are set. It is written from the dialog itself and `settings.py` by `scripts/write_settings_doc.py`;
  `tests/test_settings_doc.py` fails when the chapter is out of date, when a new field or value is not described, or
  when a command it names does not exist.

### User guide: "Files and formats" (USER-GUIDE-1, 2026-11-30)
- **User guide, chapter 70 (Files and formats):** what QuantaBench reads (lists, tables, structure files, other
  programs' results, spectra), the run folder file by file (`summary.csv` and `descriptors.csv` column by column, each
  molecule's files), the export formats, the files of batches, grids and workers, MD run folders, projects, each
  computer's own folders on Windows, macOS and Linux, keeping a synced results folder safe, and the units in the
  files. Chapter 10's "Where files live" links to it.
- A test keeps home folders with a name in them (`C:\Users\NAME`, `/Users/NAME`, `/home/NAME`) and Tailscale
  addresses out of the User guide; it shows each OS's own locations (`%APPDATA%`, `~`) instead.

### The Jobs dock opens for every job you submit (2026-11-30)
- Run (F5), Run selected, Resume run folder and Run MD folder now bring the Jobs dock into view, in any workspace, as
  the job dialog's Submit already did; it stays open after the job ends.
- A GPU-environment helper (ENV-1) left from earlier molecules now ends as soon as an MD run is found on this
  computer's GPU, instead of keeping its GPU memory until the run ends or it has been idle for 15 minutes.

### ML refinements run in the GPU environment by themselves (ENV-1 PR 1, 2026-11-30)
- **One launcher is enough on the AMD workstation:** started from "QuantaBench" (`.venv`, PyPI's CPU build of
  PyTorch), a refinement with AIMNet2 now runs on the Radeon in a helper process with `.venv-rocm`'s PyTorch, kept for
  the run's molecules; the rest of the molecule stays on the CPU, where the CPU build is faster. Its notes say where
  the refinement ran, and `device` in the results is the GPU's.
- Not while an MD run is on this computer's GPU, and not when the helper cannot start (another RDKit or QuantaBench
  version there, no GPU): the refinement then runs on the CPU with a note ("On (require it)": the molecule fails).
- **Settings > Compute > GPU environment** (Auto / Off) and `build --gpu-env auto|off`; the ML line and the status bar
  name the GPU environment; `doctor` has a "GPU env" line that starts the helper for a moment.
- The job dialog accepts "On (require it)" when the GPU environment will run the job's ML refinements.
- Not yet: GPU lanes in a lane spec, the rank step and frequencies there (ENV-1 PR 2).

### Tools > Settings > Jobs, a notification when a run stalls, and the User guide's Running jobs (JOBS-PROGRESS-2, 2026-11-30)
- **Tools > Settings > Jobs**: the Jobs dock's options (notifications, the runs started outside, the per-machine bars
  in the Machines dock), worded as in its Options menu, and how long a run started outside stays listed after it ends
  or stalls (24 h by default). The dock shows a change as soon as the dialog closes.
- **A notification when a run stalls:** a run started outside the window that stops updating while it runs (no update
  for 5 minutes) now gives a desktop notification, as its end already did, and its end after a stall gives one too.
- **The job dialog refuses "On (require it)" without a GPU:** for a job on this computer, when this environment's
  PyTorch sees no GPU (the "QuantaBench" launcher's CPU build), the dialog says so and names the launcher that can use
  the GPU, instead of letting the job fail at its start. Jobs for a worker are not affected.
- **User guide, chapter 30 (Running jobs):** Run and the review before it, the job dialog, MD runs, the queue and the
  Jobs dock, what the progress bars and ETAs say ("~", "estimating..."), cancelling and resuming, the runs started
  outside and their states (stalled, stopped), the options, and the same from the command line.

### Progress bars and ETAs for every kind of job, and the runs started outside the app (JOBS-PROGRESS-1, 2026-11-30)
- **One progress file for every job** (`quantabench.job_progress`): `progress.json` in the run folder of a batch (GUI,
  `build`, a worker's job, a grid share), of `batch run` (its phases as stages) and of an MD run (the supervisor's
  record keeps all its fields and adds the shared ones, with the stages bulk, the slab's settle time and production);
  `progress.rerun.json` and `progress.test-area.json` beside them for the double-precision frame rerun of
  `md surface-tension` and for `md test-area`; benchmarks (`machines --bench`, the MD benchmark) in this computer's
  log folder. Written atomically, at most every 2 s, with a heartbeat every minute. `python -m
  quantabench.job_progress DIR` lists what a folder holds.
- **ETAs from what is already recorded:** an MD run's ns/day; a batch's molecules, weighted by the CREST cost model
  (atoms and rotatable bonds, `timings --fit`) when every molecule runs CREST, and before it has its own numbers the
  throughput of the run folder's earlier calls (its telemetry); frames and benchmark variants by their rate over the
  last minutes. "estimating..." until there is enough data, "~" for a rough one, rounded to what it can say.
- **The Jobs dock** draws a bar per job with its rate and ETA; an MD job lists its stages under it, a build the
  molecules it runs now (with the CREST time the cost model expects, where this computer has a fitted model). A
  compact bar in the status bar sums up the running jobs (click: the Jobs dock).
- **Runs started outside the app**, read-only: command chains (`run_status.txt`), MD runs, reruns, test-area runs and
  benchmarks started from a terminal or a script, found in the output folder, and every reachable worker's jobs (`GET
  /v1/jobs`, which now carries the job's rate and ETA as `progress_record`). Each shows its machine, state (running,
  stalled: no update for 5 minutes, stopped: its process is gone, done, failed with the reason), progress and ETA,
  and Open folder.
- **Options** (the Jobs dock's Options menu): a desktop notification when a job ends or fails (on, where the system
  has a tray), the outside runs (on), a progress bar per machine in the Machines dock (off).

### What GPU each engine can use (GPU-LABEL-1, 2026-11-30)
- **Settings and the status bar no longer say "no GPU" while MD runs on it.** They reported only PyTorch's device, and
  the "QuantaBench" launcher's environment has PyPI's CPU build of PyTorch. Now each engine gets its own line:
  **ML potentials (PyTorch)** (the GPU this environment's PyTorch sees, or "CPU in this environment (PyTorch 2.15.0+cpu,
  a CPU build); the "QuantaBench (AMD GPU)" launcher can use the AMD Radeon RX 9060 XT"), **MD (OpenMM)** and **MD
  (LAMMPS)** (the GPU, the platform and the precision: "AMD Radeon RX 9060 XT (gfx1200) via OpenCL, FP64 yes", "... via
  the GPU package (OpenCL, mixed precision)"). The MD lines come from this computer's machine profile (`machines
  --refresh`, `machines --bench md`); nothing opens a GPU context to label it.
- Where: Settings > Compute > GPU (the three lines, then "PyTorch GPU" and "PyTorch device", whose empty list says why:
  "None: this environment's PyTorch is a CPU build"), the status bar ("GPU: AMD Radeon RX 9060 XT for MD · ML
  potentials on the CPU", every line in its tooltip), Tools > Hardware report, the job dialog (a note under its GPU
  choice, which is PyTorch's), the Machines dock's Hardware column, `quantabench-cli doctor` (a "GPU use" block;
  `doctor --json`'s `gpu_use`) and `quantabench-cli machines`. The ML line's tooltip points to backlog ENV-1 (one
  launcher).
- The note on a CPU build of PyTorch no longer says to install AMD's ROCm wheels over `.venv`: it says the MD engines
  use the GPU anyway and names the GPU launcher when the checkout has one (else `install_windows.ps1 -Gpu rocm`).
  The hardware summary says "PyTorch GPU" instead of "GPU: none usable".
- The machine profile records the checkout's Python environments with their PyTorch (`torch_environments`) and the
  GPU's name from the OS (`gpu_adapter`), so the Machines dock can say the same for another computer; profiles from
  before load as they are.

### Small fixes: the job dialog's Background label, a resumable `batch run` default, the job log file, Help search finds the User guide (2026-11-30)
- **The job dialog's run priority "Background"** read "Background (Brandon's runs: half capacity)": a name in the
  public UI, and wrong (`priority.py` leaves at least a quarter of the threads free, at least 2). It now reads
  "Background (idle; a quarter of the threads stay free)", and each priority's item has `priority.py`'s description as
  its tooltip. A test keeps personal names out of the app's text (labels, messages, CLI help, User guide chapters).
- **`batch run` without `--run-dir` resumes on another day.** The default folder `<output folder>/<date>_<label>`
  carried the day's date, so the same command the next day started over. Now it continues the newest unfinished
  `<date>_<label>` folder of the same molecules (a fingerprint in `batch.json`; older folders: the same number of
  molecules), phases and method, and says so (`Run folder: ... (resuming the unfinished batch in ...)`); a finished
  batch is never reopened on another day, and `--run-dir` still chooses any folder.
- **The app's job log is written to a file.** Every line of a job's log in the Jobs dock (which keeps the last 2,000)
  also goes to `jobs.log` in the app's log folder (`%LOCALAPPDATA%\QuantaBench\Logs` on Windows,
  `~/Library/Logs/QuantaBench` on macOS, `~/.local/state/QuantaBench/log` on Linux; `QUANTABENCH_LOG_DIR` overrides
  it), with the time and the job's number and name, rotating at 5 MB (three old files kept). `quantabench-cli doctor`
  prints the folder; the User guide's Troubleshooting chapter points to it.
- **Help > Search finds the User guide**: every chapter and every `##` section is a result ("User guide", with the
  chapter as its place), and Enter opens the guide there (UI-10's hook, USER-GUIDE-1's `show_user_guide`).
- Docs: Pádua 2002's title (FORCEFIELDS.md ref. 8 and the reference every OPLS-AA/PF run's README.txt carries) is
  Crossref's, "... Hydrocarbon-Fluorocarbon Diblocks and Perfluoroalkylbromides"; FORCEFIELDS.md no longer says
  `oplsaa-pf` covers no ethers (it covers the open-chain perfluoroethers); INSTALL.md says `.venv` holds PyPI's CPU
  PyTorch and the optional `.venv-rocm` AMD's ROCm build (PERF-1); SIMULATE_DESIGN.md, ENGINES.md and
  `md.forcefield` no longer say Träg & Zahn's GAFF2 refit goes through `--overrides` (it is a torsion refit; the hook
  replaces only Lennard-Jones terms).

### User guide: "Your computers" (USER-GUIDE-1, 2026-11-29)
- A chapter on using several computers: adding a worker (Tailscale, the shared Settings folder and its token), the
  Machines dock, the throughput and MD benchmarks, budgets (run priority, free threads, Max CPU, lanes), time windows
  and pausing on battery, pausing by hand (drain or now) and what happens to the work, Run on, grid runs with work
  sharing, `batch run` with a deadline, a laptop that closes its lid, the device planner (`jobs plan`), recipes, and
  which features are command line only.

### User guide: the Troubleshooting chapter (USER-GUIDE-1, 2026-11-29)
- A Troubleshooting chapter (`60-troubleshooting.md`): `quantabench-cli doctor` and how to read it, where the logs are
  and what to send with a report, and problems by symptom (engines not found, CREST through WSL, Psi4, the GPU, MD runs,
  memory, cancel, slow runs, the 3D view, updates), each with its cause and fix. Its MD part follows SLAB-START-1 (the
  blow-up guard in both engines and its options; the on-the-fly σ with the frame check beside it, `--sigma-estimator`;
  the isotropy checks) and SIGMA-TA (`md test-area`).

### Help > User guide... and its first chapter (USER-GUIDE-1, 2026-11-29)
- **A User guide beside the Methods guide:** how to do things in the app, chapter by chapter. Help > User guide...
  shows a table of contents with each chapter's sections, a search over titles, keywords and text, links between
  chapters and to the Methods guide and the docs, and Find in page (Ctrl+F, every match highlighted).
  `quantabench-cli guide [CHAPTER] [--search TEXT]` prints a chapter or searches them. Settings > Controls can give
  it a key (`help.user_guide`).
- **First chapters:** "About this guide" and "Getting started": installing, the launchers and Python environments
  (CPU, AMD GPU, NVIDIA, Apple), a first molecule from SMILES to files, the five workspaces, updating, where files live.
- The chapters are Markdown files in `src/quantabench/user_guide/` with a short header; `quantabench.user_guide`
  reads, searches and checks them (`tests/test_user_guide.py` fails on a broken header or link).

### Help > Search: menus, Settings, keys and the Methods guide from one field (UI-10, 2026-11-29)
- **A search field at the top of the Help menu** on Windows and Linux, and **Help > Search menus and settings...**
  (Ctrl+Shift+P, ⇧⌘P on macOS; rebindable on Settings > Controls) on every system: a search window with the results
  as you type (Up/Down, Enter, Esc). macOS keeps its own Help search over the menu items.
- It finds every **menu command** (its menu path and key; a disabled one is greyed and Enter only says it is not
  available now), every **Settings page, section and field** (label, tooltip, choices: Enter opens Settings at that
  page, opens the section, focuses the field and highlights it for a moment), every **key binding** (Enter opens
  Settings > Controls at that action) and every **Methods guide** entry (Enter opens the guide there).
- Ranking: exact label, then prefix, then every word, then the item's place or choices, then its tooltip; typos
  ("setings") and letters in order ("opnprj") only when nothing better matches; synonyms such as "theme" → Appearance,
  "shortcut" → keys, "preferences" → Settings.
- The Settings index is read from the Settings dialog itself (form labels, check box and button texts, accessible
  names, captions, group boxes), so new settings are found without updating a list; `tests/test_gui_help_search.py`
  fails on a field with no label. Settings > Controls' table and key field got accessible names for it.
- `gui.help_search.register(provider)` lets another module add its own results with what Enter does (the hook for the
  User guide's chapters).
- Buttons that reset, remove or clear settings (Reset all, Remove, Use default...) are found, but Enter only opens
  their page; they are never focused or pressed from the search.
- **macOS: the Methods guide is ⌥⌘/ (and F1) instead of ⌘?**, so ⌘? reaches the system's own Help search again.

### σ by the test-area method on the saved frames, a third estimator (SIGMA-TA, 2026-11-29)
- **`quantabench-cli md test-area DIR`** (`md.test_area`): σ = −(kT/ΔA) ln⟨exp(−ΔU/kT)⟩ for a small increase and a small
  decrease of the interface area at constant volume (Gloor et al. 2005), their mean, on the frames a liquid-slab run
  saved (OpenMM `slab.dcd`, LAMMPS `slab.lammpstrj`); no new MD. Molecules move as rigid bodies (centres of mass scaled)
  and ΔU is the nonbonded energy in double precision with the run's own model and long-range treatment: a LAMMPS rerun
  (`in.slab` for a LAMMPS run, the LAMMPS form of an OpenMM run's model; plain LJ cutoffs shifted at rc), or OpenMM's
  Reference platform (`--engine openmm`). Writes `test_area_frames_<engine>.txt` (resumable; more ε values add to it),
  `test_area.json` and `test_area.md`: σ(+ΔA), σ(−ΔA), their mean with 1-ns block errors, the ε table, the checks, the
  pressure-tensor σ beside it.
- **The same convention and estimator as the on-the-fly sampler** OpenMM runs already had (`--ta-every`): the deformation
  is `md.openmm_run.strained` (each interface's area × (1 ± ε)), and `md.openmm_sigma.test_area_sigma` now calls
  `md.test_area.estimate` (same numbers as before on its samples). Where a run has both, the report compares them on the
  frames they share.
- **ε = 2e-4 by default**, from the ε test on C6F14's slab: σ the same at 1e-4 and 2e-4 (and equal to the first-order,
  molecular-virial value), +0.11 mN/m at 5e-4 (the on-the-fly default until now), +0.52 at 1e-3.
- **The on-the-fly sampler's `ta_strain` default is 2e-4** (was 5e-4; Brandon, 2026-11-30): new OpenMM folders with
  `--ta-every`; folders written before keep theirs. For a precise test area, sample it on the fly in double precision on
  a GPU with FP64 (`--ta-every 200`) rather than keeping every frame (docs/SURFACE_TENSION.md).
- **`md surface-tension` reports `md test-area`'s σ** (from `test_area.json`) beside its headline, with the difference
  and the ± check (`sigma_test_area_frames` in `surface_tension.json`).
- C6F14 (A-fine's model, OpenMM with double-precision σ samples, 10,001 frames): 12.27 ± 0.87 mN/m by test area against
  12.52 ± 0.39 from the pressure tensor. The other slabs: docs/SURFACE_TENSION.md.

### Docs: methods-guide chapters on MD force fields and MD basics (DOCS-MD-1, 2026-11-29)
- Help > Methods guide... has two new families (14 entries; `quantabench-cli methods mdff-overview`,
  docs/METHODS.md): **MD force fields** (choosing one and the per-system rules, OPLS-AA, OPLS-AA/PF with its
  coverage, refusals, default fallback and `--fccf-torsion`, OpenFF Sage, GAFF2, the steered pull's rigid UFF,
  water and ion models) and **MD basics** (ensembles, thermostats and barostats, time step and constraints,
  equilibration, long-range interactions, precision on GPUs, block averaging). The Simulate dock links to them.

### Docs: a methods-guide chapter on surface tension from MD (DOCS-ST-1, 2026-11-29)
- Help > Methods guide... has a new chapter, "Surface tension from MD" (9 entries; `quantabench-cli methods
  st-overview`, docs/METHODS.md): how a liquid slab is built, its size and shape (with a drawing of the box), σ from
  the pressure tensor and the frame check, long-range dispersion, why a slab and not a droplet, the pressure tensor
  against steered pulls and the test-area method, the error bar and the report's checks, and comparing with
  experiment (what a reviewer asks). The Simulate dock links to it; a guide search also matches family names
  ("surface tension" lists the chapter); an entry can carry a plain-text figure.

### The liquid slab's start and its isotropy; σ corrected by a well-measured frame-check offset (SLAB-START-1, 2026-11-29)
- **Random orientations on the lattice** (`md liquid-slab --orientation random|aligned`, default `random`): every
  molecule turned by its own uniform rotation, in cells that clear any turn, then the same compression. `aligned` gives
  the earlier builds exactly; Packmol starts are unchanged; the MD benchmark's box stays aligned.
- **A conformer ensemble** (`--conformers N`, `--conformer-window KCAL`, default 1 and 3): up to N distinct low-energy
  conformers of QuantaBench's own search, Boltzmann-weighted at the run's temperature and assigned at random; or a
  QuantaBench run folder's refined conformers (`--conformers-from RUN_FOLDER`).
- **Melt-and-cool** (`--anneal-temperature K`, `--anneal-ps 200`, `--cool-ps 200`; off by default): NVT at K after the
  warm-up/compression, a linear cool to T, then the bulk NPT, in LAMMPS' inputs and the OpenMM runner alike, with
  pauses and resumes inside it. About 0.8 T_c is recommended (400 K for C8F18 and C6F6).
- The start is recorded in `liquid_setup.json` (`start`), `run.json` (`system.packing`, the stages) and README.txt.
- **Isotropy checks** (`md.isotropy`): the molecules' nematic order S after the bulk NPT (`isotropy.json`, written by the
  run supervisor) and per production block in the slab's centre and its interfacial layers, next to each block's σ, in
  `md surface-tension`'s report (`ok`/`warn` lines and a table; `--no-isotropy` skips it), each against the isotropic
  baseline for its number of molecules (random unit vectors, corrected for the liquid's neighbour alignment).
- **`md surface-tension`: the frame check beside σ, not in it.** An OpenMM run's σ is the on-the-fly mean with its
  statistical error; the frame check's offset (on the fly − double-precision rerun, same frames) is reported beside it
  as a systematic term with its error and meaning (precision bias, or an OpenMM-vs-LAMMPS difference when both are
  double precision), ok below half the statistical error or 1 % of σ, warn above. The corrected value and the rerun's σ
  are stored and shown as secondary lines; `--sigma-estimator on-the-fly|corrected|rerun` (default on-the-fly) picks the
  headline, recorded as `sigma_estimator`. Before, a check that failed its 0.1 mN/m + 2 SE test made the rerun's σ
  (25-50x fewer samples) the headline: C6F6 now reads 23.97 ± 1.06 mN/m (stat) with a +0.117 ± 0.001 frame check, not
  25.63 ± 4.18.
- **A blow-up guard in both engines** (on by default; `md liquid-slab --no-guard`, `--guard-temperature LO HI` 0.5 2,
  `--guard-energy KT` 100, `--guard-bulk-temperature` 0.8 1.2, `--guard-bulk-density` 0.75 1.25): a thermo row whose
  temperature leaves the band around the thermostat's, or whose potential energy jumps (OpenMM) or grows (LAMMPS) beyond
  the bound, stops the run with a `QB_ERROR` (LAMMPS: `fix halt`, exit code 3), and the bulk's end refuses to hand a
  far-off bulk to the slab. Recorded in liquid_setup.json, run.json (`protocol.guard`) and README.txt. A C8F18 control
  bulk had run 6.5 GPU-hours at 2.8e14 K because only a non-finite energy stopped a run.

### Docs: Silva et al. 2020's MD surface tensions (2026-11-29)
- FORCEFIELDS.md said Silva et al. took σ from soft-SAFT; their OPLS-AA slabs did compute σ, 1-2.5 mN/m above the
  measured values for the six fluorotelomer alcohols (read in the full text).

### FF-1's follow-ups: the default force field's switch, C6F6 types in `oplsaa`, the F-C-C-F option, ThermoML references (FF-1b, 2026-11-28)
- **The default `--ff` switches to `oplsaa-pf` when `oplsaa` refuses a molecule `oplsaa-pf` types.** `md liquid-slab`
  prints a NOTE (why, and that `--ff oplsaa` keeps the strict behaviour); the force field asked for, the one used and
  the reason are in README.txt, liquid_setup.json, run.json and ff.params. An explicit `--ff oplsaa` still refuses.
  `md.forcefield.type_molecule(ff=None)` is the default; `TypedMolecule.ff_choice` records it.
- **Hexafluorobenzene in `oplsaa` takes its own types, opls_720/721** (FF-1's bulk check: -1.9 % in density against
  +7.6 % with fluorobenzene's 718/719): `oplsaa` types a ring C-F as `oplsaa-pf` does (727/728 next to one ring F), so
  the two give the same model for every molecule `oplsaa` types. The never-run C6F6 pilot folder was written again.
- **`--fccf-torsion gromacs|wj2001`** for both OPLS-AA force fields: GROMACS' 1,2-difluoride term (V3 = 0, the
  validated pilots') stays the default; `wj2001` is Watkins & Jorgensen 2001's own (V3 = 0.25 kcal/mol). Recorded in
  ff.params, liquid_setup.json and run.json. C6F14's bulk density (0.25 ns checks): 1.668 g/cm³ with V3 = 0, 1.687
  with 0.25, against 1.675 measured (docs/FORCEFIELDS.md, caveat 2).
- **Reference σ from ThermoML:** C6F14's target is Freire et al. 2006's point as NIST TRC's ThermoML holds it, 12.23 ±
  0.14 mN/m at 298.15 K (was 12.33): `md.long_range.REFERENCES`, the docs and the tests. A-fine's 12.62 ± 0.40 is
  +3.2 % on it, the four-run mean 12.46 +1.9 %.
- docs/FORCEFIELDS.md: why the 3:1 fluorotelomer alcohol's ΔHvap excess (+5.6 kJ/mol; Silva et al.'s own MD +4.9) is
  accepted; the ThermoML values of the other Freire references (C8F18 14.47, C6F6 22.02, C7F14 15.10 mN/m).

### Double-precision σ samples on GPUs with FP64; OpenMM LJ-PME the GPU σ screen there (GPU-SCREEN-2, 2026-11-28)
- **OpenMM σ samples in double precision.** The dynamics stay in mixed precision; every 40 fs (`--kb-every-double`) the
  Kirkwood-Buff σ sample is evaluated in a second, double-precision context of the full System on the same GPU
  (`--sigma-precision auto|double|run`; auto = double where the GPU has FP64). `openmm_engine.fp64_check` verifies FP64
  (`doctor`, the machine profile, `run.json`, `sigma_kb.txt`'s header and `surface_tension.json` record it).
- **The GPU σ screen on FP64 GPUs is OpenMM's LJ-PME** (Brandon's option 2 of GPU-SCREEN-1): on A-fine's C6F14 slab it gave
  12.52 ± 0.39 mN/m against A-fine's 12.62 ± 0.40, with the frame-rerun check at +0.006 ± 0.001 mN/m (GPU-SCREEN-1's mixed
  samples: +0.30), at 57 ns/day on one CPU thread. Pilot-table row `openmm-ljpme-fp64`; without FP64 (Apple GPUs) the
  OpenMM screen stays 16 Å + tail, and LAMMPS' GPU package keeps it too. `--md-variants openmm` also times
  `openmm-gpu-ewald`, and OpenMM's slab benchmark includes its σ samples' cost.
- A resumed segment keeps the run's σ sample interval.

### One frequency analysis for every Hessian (ENG-3, 2026-11-28)
- Internal: xTB, MMFF and ML Hessians and Psi4's go through one function, `vibrations.from_hessian`; no numbers
  change. Psi4 frequency results now record the thermochemistry's time.

### OPLS-AA/PF, a force field for fluorinated liquids and PFAS (FF-1, 2026-11-28)
- **`md liquid-slab --ff oplsaa-pf`:** OPLS-AA with Watkins & Jorgensen's perfluoroalkyl types, extended only with
  published OPLS-AA-compatible groups (GROMACS' other fluorine types, Pádua's fluorocarbon/hydrocarbon junction
  torsions, Silva et al.'s 1H,1H-perfluoroalcohols, Black et al.'s perfluoroethers, CL&P's sulfonate and
  trifluoroacetate heads, OPLS-AA Li+/Na+/K+),
  every value with its source line and no charge redistribution; anything else is refused with the reason. It gives
  the pilots' C6F14 model unchanged (`oplsaa` stays the default) and labels each molecule with the published recipe
  it follows. Covers 29 of the 93 fluorinated σ liquids and 384 of the 3,857 fluorinated PFAS-set molecules
  (`oplsaa`: 19 and 75). In bulk liquid runs, C6F14, C6F6, a fluorotelomer alcohol, 4-fluorotoluene and
  1-fluoroheptane come within 2.5 % of their measured densities. Why and what is left: docs/FORCEFIELDS.md;
  parameter check: `scripts/check_oplsaa_pf_params.py`.

### The device planner: CPU, GPU or both for a job, and which jobs to run side by side (SCHED-3 PR 1, 2026-11-28)
- **`quantabench-cli jobs plan JOB ...`** compares, for each job on a machine of the registry, its time on the CPU
  only, the GPU only and the GPU + threads, from the machine's benchmarks (MD scaled to the job's atoms and box), the
  run's own MD segments, earlier runs' timings (`--timings`) and the fitted CREST cost model; it marks the fastest, gives
  the lean assignment (GPU MD with LAMMPS: the GPU and a few threads, since PPPM runs on the CPU; OpenMM: the GPU and one
  thread) and says why. For two or more jobs it says whether each pair finishes sooner side by side than one after the
  other, with the times of each (threads that share physical cores slow each other; a running job goes first). A JOB is
  an MD run folder or a spec (`md:atoms=9780,ns=13,dispersion=cutoff16`, `build:method=aimnet2,molecules=5000`,
  `crest:molecules=1318,atoms=40,threads=10,running=yes`). The job dialog's Resources page shows the same comparison
  for a build on this computer (Devices). It plans only; starting jobs side by side is SCHED-3 PR 2.

### Clean up for a molecule's 2D layout and 3D structure (BUILD-CLEAN, 2026-11-28)
- **Clean up** in the Molecules dock's right-click menu, the Model Kit (next to Minimize), the Sketch dock and the Build
  menu. *2D layout* lays the drawing out again with RDKit's CoordGen (long chains as a zig-zag, as the 2D view draws
  them) and undoes rotations and flips; *3D structure* minimizes in the Model Kit until it converges (MMFF94, or UFF
  where MMFF94 has no parameters) as one step that Undo takes back, with the selected atoms held fixed when asked.
  Bonds and stereo are checked first: a clean-up that would change them is refused with the atoms named, and nothing
  changes. The 2D view now draws a molecule with CoordGen when the zig-zag rule would squash bonds (GenX's C=O was
  drawn at half length).

### OpenMM LJ-PME against A-fine (GPU-SCREEN-1, 2026-11-25)
- A-fine's C6F14 slab on the workstation's GPU with OpenMM's LJ-PME (mixed precision, one CPU thread, 74 ns/day):
  the model equals A-fine's frame by frame in double precision, and its σ, 13.02 ± 0.63 mN/m once corrected, matches
  A-fine's 12.62 ± 0.40. Its on-the-fly σ samples, though, read 0.30 ± 0.08 mN/m high in mixed precision (the
  `NonbondedForce` with LJ-PME; cutoff runs are not affected), so the GPU σ screen stays 16 Å + tail until Brandon
  picks a fix (BACKLOG GPU-SCREEN-1). `Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_report.md`.
- Fixed: an OpenMM LJ-PME folder without a dispersion mesh spacing (`disp_grid accuracy`, or written before MD-LR)
  gave OpenMM a zero mesh (−inf on the CPU platform, a crash on Reference); the mesh now always follows the spacing
  rule (`md.openmm_engine.ljpme_parameters`).
- The OpenMM recommendation's LJ-PME note says what this check found instead of "provisional".

### After #59 and #61: pilot B's corrected σ in the OpenMM reason, MD benchmark version 4 (MD-LR-2 follow-up, 2026-11-25)
- **MD benchmark version 4:** the benchmark's cutoff variants now use MD-LR-2's Coulomb mesh rule, as the
  surface-tension runs do, so their ns/day can differ from version 3's. Each machine is asked whether to run it
  again (MD-BENCH-3); nothing re-runs it by itself.
- The long-range recommendation for OpenMM with a GPU quotes pilot B's Coulomb-corrected σ (11.41 ± 0.30 mN/m, was
  11.71 as run) and, like LAMMPS' reason, that 16 Å + tail reads 9.6 % below A-fine as a screen. The OpenMM
  validation's comparison with pilot B (docs/ENGINES.md, docs/PLATFORMS.md) gives B's corrected value beside the
  value as run: −0.35 ± 0.61 mN/m.

### A live priority change on Linux lowers every thread of a lane (PRIO-2, 2026-11-24)
- Linux keeps a nice value and an I/O priority per thread. A run priority changed while a batch ran (the Machines
  dock, `machines set`) lowered only each lane's main thread, so the threads it already ran (PyTorch's and OpenMP's
  pools, a dxtb or AIMNet2 refine) kept the old priority. `priority.apply_to_pids` now lowers every thread under
  `/proc/<pid>/task`, never raising one. macOS and Windows are unchanged.

### OpenMM as a second MD engine, with the Apple GPU (OPENMM-1, 2026-11-23)
- **The MD engine is a choice:** LAMMPS (the reference) or OpenMM, which runs much faster on GPUs at reduced
  arithmetic precision (single on Apple GPUs, mixed on most others); σ itself is computed afterwards in double
  precision. `md liquid-slab --engine openmm`, `md run --engine openmm` (a folder that has not started), Settings >
  Engines > **MD engine** (with the OpenMM Python path), and Simulate > Run MD folder... asks for a liquid-slab folder
  that has not started; each says what the choice means.
- **`envs/openmm.yml`** (the `qb-openmm` conda environment); `doctor`, `machines` and Settings > Engines > Detect show
  OpenMM's platforms (CUDA, OpenCL, HIP, CPU) and the precisions each allows (Apple: single only).
- **The same folder, the same model:** OpenMM builds the folder's LAMMPS model (harmonic, opls, fourier, cvff;
  1-4 scaling; Lorentz-Berthelot or geometric mixing; PME; an LJ cutoff with the tail, or LJ-PME for full long-range
  dispersion), checked term by term against LAMMPS. The run supervisor runs it like a LAMMPS run (segments, pause,
  resume from portable state XML, progress, the Jobs dock) and it writes the same files, plus `slab.dcd` and
  on-the-fly σ samples (`sigma_kb.txt`). Pilot B's slab runs at 84 ns/day on the M3 Max's GPU and 137 on the
  workstation's RX 9060 XT (LAMMPS' GPU package: 21).
- **`md surface-tension` on an OpenMM run** first evaluates its saved frames in double precision (`--rerun auto`:
  LAMMPS where found, else OpenMM's CPU platform; `--threads`), checks the on-the-fly samples against them, and
  reports σ with the error bar of the series that passed (the other beside it), plus an optional test-area estimate.
- `machines --bench md --md-variants default,openmm` also times OpenMM (`openmm-gpu-cutoff16`; any
  `openmm-gpu-<dispersion>` or `openmm-cpu-<dispersion>`); `md estimate` and the long-range
  recommendation use it (on OpenMM, full long-range dispersion runs on the GPU as LJ-PME).
- Fixed: `md run --detach --priority P` started the supervisor at the settings' priority instead of P.
- Validated on pilot B (C6F14, 16 Å) on the MacBook's GPU in single precision: σ 11.09 mN/m with the tail against
  B's 11.41 ± 0.30 as MD-LR-2 corrected it for its Coulomb mesh (−0.35 ± 0.61; 11.71 and −0.65 as run), bulk and
  plateau densities within 0.3 %; the GPU's on-the-fly σ minus a double-precision rerun of the same frames:
  −0.10 ± 0.09 mN/m (`Runs\openmm-validation-2026-11-23`).
- Decided (Brandon, 2026-11-24):
  - **The MD engine is set per computer.** Settings > Engines > MD engine saves this computer's choice only
    (`engines.machine_md_engine`); the default, **Automatic**, is OpenMM where OpenMM finds a usable GPU (CUDA, HIP
    or OpenCL), else LAMMPS. `doctor` prints which one this computer uses and why.
  - **σ of an OpenMM run** is the run's own 20-fs on-the-fly samples when they pass the check against the
    double-precision rerun of the frames, else the rerun's.
  - **Frames are thinned after that check:** once the slab part has finished, every frame is rerun and the check has
    passed, `md surface-tension` keeps every 10th frame of `slab.dcd` (`frame_keep_every`, `--frame-keep-every`;
    `--keep-frames` keeps all) and deletes the rest; never before. `*.dcd` stays out of SyncThing.
  - **Coulomb 1e-6 for LAMMPS cutoff runs** (was 1e-5, pilot B's, which put σ +0.25 mN/m high on pilot B's system).
    `md liquid-slab`'s `cutoffN` variants and the MD benchmark's cutoff variants use it (MD benchmark version 3, so
    each machine is asked whether to run it again, MD-BENCH-3); OpenMM's PME stays at 1e-5, which already matches
    LAMMPS at 1e-7 there.

### Update button and terminal-free launchers on all three OSes (DIST-1, 2026-11-23)
- **Help > Check for updates... shows what is new**: the CHANGELOG.md sections the new commits bring, rendered, then
  the commits, why updates follow main (not releases) and how far main is past the newest release.
  `quantabench-cli update --check` prints the same headings. **Update** pulls, then shows what changed and offers
  **Restart now** or **Later** (it no longer restarts without asking).
- **Updates wait for running work.** A build in the window or local jobs in the queue: "Update when they finish"
  (Help > Check for updates... cancels the wait). The worker on this computer running or about to run a job from
  this checkout: "Update when idle" in the app; the command line refuses. A worker of another checkout does not
  count.
- **This computer's worker after an update**: when it runs this checkout, is idle and is kept by the macOS LaunchAgent
  or the Windows scheduled task, "Restart this computer's worker too" (`launchctl kickstart -k`, or ending and
  starting the task) and `quantabench-cli update --restart-worker`; a worker started by hand gets instructions.
- **The checkout's other environments** (`.venv-rocm` next to `.venv`) get the same reinstall when the dependencies
  change, each with its own extras and its own PyTorch build.
- **`quantabench-cli update --reinstall`** runs that reinstall in every environment with nothing to pull, and
  `--restart-worker` works with nothing to pull too: `update --reinstall --restart-worker` finishes a checkout that the
  cross-machine update script fast-forwarded (docs/DISTRIBUTION.md, "In-app updates and the cross-machine update
  script").
- **pip fails: back to the old commit.** When the new code needs packages pip could not install, the checkout goes
  back (`git reset --keep`) and QuantaBench keeps working, as Brandon's other apps do. Git and pip never wait for
  an answer (no Git Credential Manager window either).
- **Launchers with the QuantaBench icon that hide the terminal** (`quantabench-cli shortcuts [--desktop] [--remove]`,
  Help > Create app shortcuts..., and the three installers): Start menu shortcuts to `pythonw.exe -m quantabench` with
  the app's taskbar ID on Windows (the running window groups with a pinned shortcut, under the QuantaBench icon),
  `~/Applications/QuantaBench.app` with an icon on macOS, `quantabench.desktop` with the icon on Linux. One per
  environment: "QuantaBench", "QuantaBench (AMD GPU)". The app sets the same icon and taskbar ID itself.
- **The app icon** (`src/quantabench/assets/quantabench.svg`, rendered to PNG/ICO/ICNS by `scripts/make_icons.py`).
- **docs/DISTRIBUTION.md**: the 0.5 installer design (constructor, a frozen app, or a bootstrap installer; updates,
  the GPU wizard, signing, where installs live), recommending a bootstrap installer that builds the environment.

### Ask before re-running a changed MD benchmark (MD-BENCH-3, 2026-11-23)
- When a release changes the MD benchmark (`md.bench.MD_BENCH_VERSION`, 4 since MD-LR-2) and a machine's stored numbers come
  from an older version, QuantaBench **asks** whether to run it again and never re-runs it by itself:
  `quantabench-cli machines` prints a note under that machine with the command (`--json`: `md_bench_rerun`), the
  Machines dock shows this computer's note with **Run MD benchmark** and **Not now** and marks other machines' MD
  numbers "older benchmark (version N)", and a worker logs the note at start and leaves the benchmark alone.
- **Not now is remembered** per machine for that benchmark version (`md_bench_not_now` in the machine's settings
  entry), so the notice comes back only when a later release changes the benchmark again. A **Run MD benchmark**
  button under the Machines table runs it any time, on the selected machine.
- **Other machines too:** a worker reports its MD benchmark in `GET /v1/info` (`md_bench`: version, stored version,
  outdated, note, running, last), and runs it when asked with `POST /v1/bench` `{"methods": ["md"]}` (new jobs wait
  meanwhile; refused while a job runs, the machine is paused or a benchmark runs). After Check workers, the Machines
  dock shows a notice for each such machine with **Run on <machine>** and **Not now**.

### No user or machine names in the tests and the DEVLOG (FIX-9, 2026-11-24)
- Two tests' example Windows paths use the placeholder user `me`; a DEVLOG line names "the workstation" instead of a
  machine. Nothing else changes.

### MD runs as jobs: segments, pause and resume (SIM-1 PR 1, 2026-11-23)
- **`quantabench-cli md run DIR`** runs a folder written by `md liquid-slab`, `md smd` or the Surface builder under a
  run supervisor: one LAMMPS process (segment) per part at the run priority, the GPU where LAMMPS has one and the
  folder's dispersion has GPU styles (`--variant`, `--threads`, `--priority`, `--detach`). `md status` shows the state,
  ns done, ns/day, the ETA, alerts and every segment; `md pause` pauses at the next pause point with a checkpoint
  (`--now` also stops LAMMPS after 30 s); `md resume` continues from the furthest checkpoint this machine and LAMMPS
  build may read: a binary restart, else the portable data file. Outputs are cut at the checkpoint's step and
  appended to, so they stay one series.
- **The run folder** gains `run.json` (the system, the force field as applied, the protocol's parts and stages, and the
  segments: machine, build, variant, threads, start and end steps, ns/day), `progress.json` while it runs, and
  per-segment inputs and logs (`in.slab.seg3`, `log.slab.seg3`). The liquid slab's inputs pause on a file named
  `STOP` (also without QuantaBench), run each stage `upto` its end step and write restart files every 100 ps (was
  1 ns); the steered pull pauses too (and runs again from its start on resume). Folders written before run as well.
- **In the GUI:** Simulate > **Run MD folder...** submits a folder as an MD job. It runs in a process of its own
  beside the window's builds (one MD job at a time here) and keeps running when the window closes; the Jobs dock,
  now also in the Simulate workspace, shows its ns, ns/day and ETA, Cancel becomes Pause, and Resume continues it.
- `md surface-tension` reads outputs merged by step and lists each segment's speed.

### A small slab benchmark that matches the surface-tension runs (MD-BENCH-2, 2026-11-23)
- `machines --bench md` now times a **3,800-atom C6F14 slab with vacuum** by default (`--md-size slab`): 40 x 40 Å,
  about 39 Å of liquid and half that of vacuum on each side, the slab stage's styles, pppm/disp's mesh of the slab box,
  the pressure tensor every 10 steps and the density profile. Same box / liquid ratio as the `md liquid-slab` sizes,
  so its ns/day scales to them by the atoms. `--md-size pilot-slab` times the 9,780-atom pilot slab itself; `small`
  and `pilot` are the bulk boxes as before. Each variant stops after 60 s.
- The variants are MD-LR's options with their defaults (`ewald` with the slab-safe mesh rule, `cutoff12`/`cutoff16`
  with the tail in the bulk only, GPU variants where LAMMPS has the GPU package). Each record names its geometry, box,
  threads, accelerator, LAMMPS build, long-range settings, the k-space grids LAMMPS used and its timing breakdown.
  Slab records are keyed `<variant>@slab`, so a machine keeps bulk and slab numbers side by side.
- **Measured speeds in the recommendation:** `md liquid-slab`'s "Recommended for this setup" takes its ns/day from
  this computer's MD benchmark when it has a matching record (scaled by atoms, the k-space share by the box volume),
  else from the pilot table, and says which. `md estimate` and the run-time estimate of `md liquid-slab` prefer slab
  records (`--geometry slab|bulk`) and note a fallback to a bulk record.
- **The MacBook's failed run (2026-11-21):** `QUANTABENCH_LAMMPS` had lost its backslashes on its way through
  PowerShell and SSH, so it named no file, and the benchmark quietly timed the venv's PyPI wheel instead. Now a
  settings path for this computer or a `QUANTABENCH_LAMMPS` that names no file stops the benchmark with the reason;
  `--md-lammps PATH` gives the program directly. A LAMMPS whose OPENMP package has no threads (the macOS PyPI wheel)
  runs on one thread and says so. A box set-up that fails keeps its inputs and logs (`md_bench/failed-<size>-<time>`)
  and names how LAMMPS ended (exit 143 = SIGTERM from outside QuantaBench).

### A-fine in the pilot table, and an isotropic Coulomb mesh for the cutoff runs (MD-LR-2, 2026-11-24)
- **The cutoff variants (plain `pppm`) set their Coulomb mesh themselves**: G is LAMMPS' own first estimate for the
  Coulomb accuracy, pinned, and the mesh has one spacing h ≤ 0.47 / G along x, y and z, computed in the input from the
  box (again after the slab's box opens). LAMMPS' own choice was about 1.5 times coarser along a slab box's z and put
  pilot C's σ 2.37 mN/m high (B's 0.30); on the same frames the rule is within 0.013 ± 0.004 (C) and 0.002 ± 0.004 (B)
  of converged at 1e-6, with fewer mesh points. `--coulomb-mesh accuracy` (`coul_grid`) keeps LAMMPS' mesh, with a
  warning for a slab; folders written before keep it, also when resumed.
- **The pilot table is no longer provisional**: A-fine (pilot A with converged `pppm/disp`) measured σ 12.62 ± 0.40
  mN/m for C6F14, on Freire 2006's 12.33; B and C carry their Coulomb-corrected values (B 9.30 raw / 11.41 + tail, C
  5.60 / 8.76). The recommendation's reasons and warnings quote them (16 Å + tail reads 9.6 % below A-fine, 12 Å +
  tail 31 %) and A-fine's production speed (5.85 ns/day on 8 threads). The rules are unchanged.

### Long-range settings for slabs: options and recommendations (MD-LR, 2026-11-23)
- **Slab-safe pppm/disp defaults** for `md liquid-slab`'s full long-range dispersion (`ewald`): G = 2.77 / rc and a
  dispersion mesh no coarser than 0.52 / G, computed in the input from the box (again once the slab's box is open),
  and Coulomb PPPM at 1e-6. The old defaults (LAMMPS Howto_dispersion's `force/disp/real 1e-4`,
  `force/disp/kspace 2e-3`, Coulomb 1e-5) gave pilot A's C6F14 slab a 2 x 2 x 8 dispersion mesh and a σ 1.36 mN/m
  too low (mesh check); the new ones are the A-fine run's converged settings (18 x 18 x 90 for A's box), about 40 %
  slower. Folders written before keep their settings.
- **The options**, on the command line and in `LiquidSlabConfig`: `--long-range ewald|cutoff` (full long-range
  dispersion, or an LJ cutoff + the analytic tail), `--cutoff` (the LJ cutoff, "screening length"),
  `--coulomb-accuracy`, `--disp-grid spacing|accuracy`, `--disp-gewald`, `--disp-spacing`, `--disp-accuracy REAL
  KSPACE`. `--dispersion ewald|cutoff16|...` still works. `md.long_range` gives the Simulate panel the same choices
  with labels, defaults and ranges.
- **Recommendations by setup:** `md.recommend_long_range` picks the method, cutoff, accelerator and accuracies from
  the geometry (slab or bulk), the box, the size, whether LAMMPS can use a GPU (`--gpu auto|yes|no`) and the purpose
  (`--purpose screen|reference`), with a one-line reason and a speed from the pilots: 16 Å + tail on a GPU, converged
  pppm/disp on a CPU-only machine and for reference values, a warning for 12 Å slabs. Without a choice
  `md liquid-slab` uses it; with one, it prints both and where they differ. README.txt and `liquid_setup.json` record
  both. The numbers are provisional until A-fine finishes.
- `machines --bench md` records the long-range settings of each variant it times (`long_range`); `cpu-ewald` now times
  the new defaults.

### A cancel reaches a paused job (FIX-8, 2026-11-22)
- Cancelling a job that a machine's pause had stopped with molecules left (a grid share on a paused machine:
  `grid cancel`, the GUI's job monitor, `POST /v1/jobs/<id>/cancel`) left it paused, and the machine's next resume ran
  it on. It now ends cancelled at once, with its run folder's tables and worker.json finished, and a resume leaves it
  alone.

### Settings > Controls: keymaps and key rebinding (UI-9, 2026-11-22)
- Every keyboard shortcut is a named action in one registry (`gui.keymap`); **Settings > Controls** (also Tools >
  Keyboard controls...) chooses a keymap (QuantaBench, or ones modelled on Avogadro 2, VMD or Spartan from their public
  documentation), rebinds any action with a key-capture field, warns when a key is taken (Swap / Clear the other),
  resets one action or everything, and exports or imports the keymap as JSON. Kept per computer. docs/CONTROLS.md.
- New default keys, chosen from platform conventions: Open project Ctrl+Shift+O (was Ctrl+Alt+O), Open run folder
  Ctrl+Shift+R (was Ctrl+Shift+O), Close project Ctrl+W, Help the platform's key (⌘? on macOS), workspaces ⌥⌘1-5 on
  macOS (was Control+1-5), ⌘. cancels a run on macOS; in the structure views Left/Right, Home/End and Space step and
  play conformers, Up/Down and Ctrl+Home/End step molecules, + and - zoom and Ctrl+arrows turn the 3D view, Esc and
  Ctrl+A clear and select the atoms in both views, R resets the view there; Edit > Find a molecule (Ctrl+F).
- The Model Kit's Undo / Redo, Build mode and Minimize, and Paste, Copy molecules and Copy as are keymap actions too.
- Switching workspaces no longer animates the docks (a Qt crash when a tab bar was deleted mid-animation).

### Lane plans fit the memory that is free (MEM-1, 2026-11-22)
- `auto` lanes are capped by the memory available when the run starts (less 2 GB), not only by three quarters of the
  RAM. On the workstation the desktop and other programs use about 20 of its 32 GB, and Psi4 lanes planned on the RAM
  alone left it under 1 GB free (2026-11-12/13). The plan's reason says `capped by memory (N GB free of M GB)`.

### SETTINGS-1 follow-ups: salts as separate entries, lanes at the physical cores, twist-boat seeds (2026-11-22)
- **Keep the counter-ions as separate entries** (Settings > Build defaults, `build --counterion-entries`; science
  setting `counterion_entries`, off): the counter-ions a build removes become molecules of the run. K-PFOS gives
  PFOS⁻ and `kpfos_K+`, whose `counterion_of` column names the records it came from; posted fields are copied; one
  entry per InChIKey in a run.
- **Automatic lanes** never exceed the physical cores. A typed lane spec may go up to the logical threads, and the
  plan line says when it runs more lanes than cores (hyperthreads add little for these engines).
- **Twist-boat seeds** (Build defaults, `--twist-boat-seeds`; science setting `twist_boat_seeds`, default 20, was
  5): Thorough ring conformers seed twist-boats from the 20 lowest conformers. On 45 QSAR molecules with saturated
  six-membered rings, 20 seeds lowered the refined best conformer of 6 fused polycyclics by 0.1-2.8 kcal/mol and
  never raised one; the force-field step took 2.6x as long. Thorough runs stored before keep 5 when resumed.

### The lifeline guard for native programs on macOS and Linux (ENG-3b, 2026-11-22)
- xtb, CREST, MOPAC, Psi4 and g-xTB on the MacBook (and Linux) now end when the GUI or CLI that started them dies,
  even of SIGKILL: they run under the guard CREST through WSL already had, whose lifeline is their stdin. Run timings
  still report the program's own peak memory and CPU time, and a program killed by a signal still reports it.

### The 3D model kit's Build mode (UI-7, 2026-11-22)
- **Build mode** in the 3D view (View toolbar *Build*, Ctrl+4) and a **Model Kit** dock in the Build workspace. Pick
  an element (a row of common elements; the others, metals included, in a compact periodic table), then its geometry
  (each drawn as a small schematic: tetrahedral, pyramidal, bent, trigonal planar, linear, terminal; S, Se, P and As
  also at their higher valences), its charge and the bond it attaches by; or a fragment (functional groups, ring
  systems, small substituents, PFAS pieces) or a SMILES or InChI. Free valences are drawn as stubs; click one to attach
  the choice at its ideal bond length and direction, click an atom to replace it, click in empty space to place the
  first atom (Shift+click: a separate piece). A drag still rotates; Ctrl+click selects.
- **Metals** (s- and d-block, Al, Ga, In, Tl, Sn, Pb, Bi) are coordination centres: terminal, linear, trigonal,
  tetrahedral, square planar, trigonal bipyramidal or octahedral, chosen by the user; open sites stay empty. Minimize
  and the relax use UFF for them (MMFF94 has no parameters), with the metal typed by its geometry; the dock says which
  force field applies and why. Trans ligands of a square-planar, trigonal-bipyramidal or octahedral metal are held
  at 179-180° under UFF, whose general angle term would otherwise fold a square-planar centre.
- **Edit tools** on the selected atoms: delete (atoms or a whole piece), bond order, charge ±, make / break a bond,
  a box that sets the selected distance, angle or dihedral, Add H, and **Minimize** (selected atoms frozen on
  request). A quick local relax follows each edit.
- **Edit > Undo / Redo** (Ctrl+Z, Ctrl+Y) for every Model Kit edit, Move-mode drags during an edit included. The mouse
  modes and Undo / Redo are named actions (`view.mode_build`, `edit.undo`, ...) with their default keys in
  `gui.action_ids`, ready for a rebinding page.
- **Add to list** puts the structure in the molecule list with its 3D coordinates (source "model kit"); **Replace**
  updates the molecule the edit started from. Entering Build mode edits the selected molecule.
- The Build workspace's default layout changed: saved window layouts of an older version are reset once.
- Fixed: the Results dock could undo a resize by hand when the event loop was slow (the fold recorded the user's
  height as its own and restored the old one when unfolding).

### Paste, drag-and-drop and Copy as (UI-4, 2026-11-22)
- Edit > Paste (Ctrl+V) now takes XYZ, CSV and spreadsheet cells with a SMILES column, InChI and InChIKeys besides
  ChemDraw, MOL/SD, CDXML, Marvin and SMILES, and goes through File > Open's Import Options (filters, 2D → 3D,
  data fields posted as molecule-list columns). An unreadable clipboard gives a message.
- Copy molecules (Ctrl+Shift+C in the Molecules dock): the selected rows as a table (ID, SMILES, name, the data
  fields shown) for Excel, and back with Ctrl+V. The Import Options dialog and the paste log name Tools > Settings
  > Import.
- Copy as (Edit menu and the molecule list's new right-click menu): SMILES, canonical SMILES, InChI, InChIKey,
  MOL/SDF, XYZ of the conformer shown, CDXML. 14,000 rows copy as SMILES in a quarter second; other formats run on a
  worker thread for large selections.
- Drops on the window and the molecule list: several files at once in every File > Open format, run folders,
  project folders, and plain folders (the files in them).

### The Simulate workspace design (RES-1, 2026-11-22)
- Docs only: `docs/SIMULATE_DESIGN.md`, a survey of MD front ends and the proposed Simulate workspace (flow, data
  model, engines, force fields, templates, build order, open questions). It waits for Brandon's approval before SIM-1.
  With Brandon's first answers: splitting across machines (v2, after a pilot A consistency test), a resource-aware
  scheduler (SCHED-3), a COMSOL-like parameterization builder, 16 Å + tail on the GPU as the σ default. New backlog
  items BUILD-CLEAN and SCHED-3.

### Settings > Lookups and the molecule list's Look up menu (SETTINGS-1, 2026-11-22)
- Spartan's Preferences > URLs: right-click a molecule for **Look up** in PubChem (by InChIKey), the NIST WebBook (by
  CAS RN), nmrshiftdb2 (13C spectrum by InChI, JCAMP-DX) and EPA CompTox (by InChIKey). Settings > Lookups edits the
  templates (`%inchikey`, `%inchi`, `%cas`, `%smiles`, `%name`, percent-encoded); a template whose value a molecule
  lacks is greyed out with the reason. The CAS RN comes from a posted CAS field, the id or the name.
- PubChem's cache: a folder (`lookups.pubchem_cache_dir`) and a maximum age (`lookups.pubchem_max_age_days`, 0 = no
  limit): an older answer is asked again and replaced; `--offline` still reads it. Not science settings.

### Settings > Build defaults: build filters and ring conformers (SETTINGS-1, 2026-11-22)
- Spartan's Import Filters as build filters, for every input: water, acids (HCl, HBr, HI, HF, ...) and counter-ions
  picked by name (sodium, potassium, ammonium, tetrabutylammonium, chloride, ... 34 in all) are stripped before the
  largest-fragment rule. A hydrate's ion pair is computed dry with *Keep largest fragment* off; a salt whose cation is
  larger keeps its anion. Notes and `removed_fragments` name what was stripped. `build --strip water,sodium`.
- Spartan's Conformer Rules: *Ring conformers: Thorough* also makes twist-boats of every saturated six-membered ring
  from the 5 lowest force-field conformers (`build --ring-conformers thorough`); Max conformers still caps the pool.
- New science fields (`jobs.SCIENCE_FIELDS`, checked by `dist.worker.validate_config`, stored with each run):
  `strip_water` (false), `strip_acids` (false), `strip_counterions` ("", sorted names), `ring_conformers`
  ("normal"). The defaults are the behaviour before, so existing runs resume unchanged.

### Settings > Compute: an Expert box and this computer's cores (SETTINGS-1, 2026-11-22)
- Spartan's Preferences > Jobs: a line with this computer's cores ("12 cores, 24 logical"), *Molecules at once*
  (Automatic, one at a time, or N lanes) in Parallel lanes, and a folded **Expert** box with the full lane spec, GPU
  linear algebra and dxtb on the GPU; its header counts the ones not at their defaults. Same settings as before
  (`dist.machine_lanes`, `resources.linalg`, `resources.dxtb_gpu`), none of them science.
- The tab's changes to this machine's priority, free threads and lanes are stamped like the Machines dock's, and an
  unchanged lane spec is no longer written back (it overwrote a change the Machines dock saved while the dialog was
  open).

### Programs never outlive QuantaBench; probes can't hang (ENG-3, 2026-11-22)
- Windows: xtb, CREST (wsl.exe), MOPAC, Psi4, g-xTB and tblite's CPCM helper run in kill-on-close job objects, and the
  lanes in one of their parent's, so a crashed or killed GUI or CLI takes them along; a cancel ends the whole job.
- CREST through WSL runs under a guard that kills its process group when wsl.exe ends or QuantaBench dies, and what it
  left behind when it ends (CREST's xtb after a cancel).
- Version probes write to files and kill their process tree: bounded by their timeout. The conda scan takes the newest
  version, not the first environment alphabetically. The GUI's first start probes versions in a worker.

### CREST through WSL: one BLAS thread per CREST thread, and its output kept inside WSL (CREST-LOG-1, 2026-11-22)
- CREST now gets `OPENBLAS_NUM_THREADS=1` (CREST's install notes). The WSL CREST links a pthreads OpenBLAS, which
  printed "OpenBLAS Warning : Detect OpenMP Loop and this application may hang" on every BLAS call inside CREST's
  OpenMP threads (a 368 MB log in 11 minutes in the CREST rebuild) and ran extra BLAS threads (a 5-thread lane used
  about 8.5 cores). Other programs keep their thread caps.
- Through WSL, CREST's stdout and stderr go to `crest.out` in its folder inside WSL; `crest.log` in the Windows job
  folder gets a bounded copy when CREST ends: the first 200 and the last 2,000 lines, 1 MiB at most, repeated lines
  collapsed to one line and a count (`external.run_program(program_log=...)`, `wsl_scratch.output_tail`).

### A finished worker job no longer leaves jobs.sqlite-wal behind on Windows (FIX-7, 2026-11-22)
- A status poll that was reading the job table when the run ended kept its read-only connection open across the
  worker's checkpoint, so -wal and -shm came back after the checkpoint had removed them. This was the flaky
  `test_archive_manifest_sync_temp_files_and_failed_streams` on Windows CI.
- `Job.table_lock`: a poll checks whether the job is finishing and reads the table in one step, and the end of the run
  waits for a read in progress before it writes the final tables and checkpoints.

### A live priority change no longer lost to a starting process on macOS (FIX-6, 2026-11-22)
- macOS drops a nice value set while a process is inside exec(), although it reports the new value until the exec
  ends. A live change (DIST-7) that reached a lane or a program that was just starting could leave it at the old
  priority. This is also why `test_priority_applied_to_running_processes` failed now and then on macOS CI: python.org's
  framework python re-execs itself into Python.app right after it starts.
- `priority.apply_to_pids` (POSIX) looks again at the processes it lowered after 0.25 s and lowers once more those an
  exec put back; the log line says how many. The test now waits until its child runs.

### The LJ tail beyond the cutoff in `md surface-tension` (MD-2, 2026-11-21)
- **Why:** pilot C (C6F14, OPLS-AA, plain 12 Å LJ cutoff, 10 ns on the GPU) gave σ = 7.96 ± 0.32 mN/m, 29 % below
  Tsige & Grest 2008 (11.25 at 16 Å with an analytic tail correction) and 30-35 % below experiment. A slab can't use
  LAMMPS' tail correction, which assumes a uniform density.
- **Now** `md.surface_tension` adds the mean-field LJ tail for a tanh profile (Blokhuis et al. 1995), as Tsige &
  Grest did, for `cutoff*` folders: `lj_tail_sigma`, `tail_integral` (Gauss-Legendre; checked against SciPy's
  `dblquad` and the sharp-interface limit (3π/2)εσ⁶ρ²/rc²) and `read_lj_types` (`ff.params`, the mixing rule of
  `in.slab`, the counts and masses of `bulk_final.data`).
  - The report gains "σ + LJ tail beyond rc" with the tail, its width w and the sharp-interface upper bound, and
    the reference row shows both deviations. `surface_tension.json` has `sigma.tail` and `sigma.corrected_mN_m`.
  - Pilot C: 7.96 + 3.16 = 11.12 mN/m (sharp interface +3.99).
  - The note says the tail does not undo the slab's lower density (C: −4.7 % against the bulk run), so a corrected
    cutoff σ is a check against the `ewald` variant.
  - Non-LJ pair styles and sixthpower mixing get no correction (the old note).

### MD on AMD OpenCL GPUs: no nonbonded forces with LAMMPS' default tuning (MD-2 fix, 2026-11-20)
- On the workstation's RX 9060 XT (gfx1200), the GPU package's "AMD_GPU" OpenCL tuning built empty neighbor lists without an error.
  - The pair style and `pppm/gpu` returned no force, energy or virial, so an NPT box of C6F14 expanded to half its density.
  - `clear` then hung while the device shut down.
  - `device_type generic` fixes both: the forces match the CPU to 1e-6.
- `md.liquid.gpu_switches()` now gives the GPU command line: `-sf hybrid gpu omp -pk gpu 1 device_type generic pair/only on -pk omp N`.
  - With `pair/only on`, PPPM and the bonded terms run on N OpenMP threads.
  - It was the fastest setup measured: 15.2 ns/day for 9,780 atoms, against 10.2 with everything on the GPU.
  - `device_type generic` is left out on CUDA/HIP builds.
  - The MD-2 README and the MD benchmark's GPU variants use it.
- `in.bulk` and `in.slab` now stop with `QB_ERROR` and exit code 3 when the pair style returns no energy at all.
  - The check is `run 0` plus a guard on `ecoul` and `evdwl − etail`, so a GPU failure like this one can't run silently.

### An MD benchmark of each machine (MD-BENCH-1, 2026-11-20)
- `quantabench-cli machines --bench md` measures how many ns/day this machine's LAMMPS runs a molecular liquid.
  - The liquid is C6F14 with OPLS-AA: 3,000 atoms by default, or with `--md-size pilot` the 9,780 atoms of MD-2's pilot slab.
  - Each variant runs NVT for up to 60 s (`--max-seconds`).
  - The box is built once per QuantaBench version and cached on the machine.
  - Each variant is its own LAMMPS process, and ns/day is LAMMPS' own `Performance:` line.
- The variants:
  - On the CPU with OpenMP: `ewald`, `cutoff12` and `cutoff16`.
  - Where `lmp -h` lists the GPU package: `md.liquid.gpu_switches()` (see the fix above) with `cutoff12` and `cutoff16`.
  - `--md-variants` picks others (`cpu-cutoff18`, `kokkos-cutoff16`), and `--md-threads N` sets the CPU threads.
- **A CPU/GPU check.** On the workstation the GPU package's NPT expanded a C6F14 box to half its density while the CPU held it.
  - Each GPU (or KOKKOS) variant now repeats the CPU's `run 0` on the same configuration and velocities.
  - A pressure more than 20 atm off, or an energy difference beyond mixed-precision rounding, marks it `mismatch`. Its ns/day is then *unverified*.
- **In the registry.** The results go into `md_throughput` in `machines/<name>.json`; older files without it load as before.
  - `quantabench-cli machines` shows a line like `md: cpu-ewald 6.5 ns/day (9,780 atoms, 6 thr), gpu-cutoff16 10.6 ns/day (9,780 atoms, OpenCL) [pressure check: mismatch]`.
  - The Machines dock shows it in a new "MD (ns/day)" column.
- **Opt-in.** The default benchmark set is unchanged, so a worker starts as fast as before.
  - `--bench default,md` measures both.
  - `worker --bench-methods default,md` adds it to the worker's start-up benchmark; `auto` then measures only what is missing.
- **Run-time estimates.**
  - `quantabench-cli md estimate DIR` (or `--atoms N --ns NS [--dispersion ewald]`) gives each machine's hours: its ns/day scaled by the atom ratio.
  - Unverified GPU variants are left out unless `--include-unverified`.
  - `md liquid-slab` prints the estimate and adds it to the folder's README.txt.
- `chem.external` now finds LAMMPS (`lmp`; Settings > Engines > LAMMPS, `--engine-path lammps=PATH`, `QUANTABENCH_LAMMPS`). `machines` and `doctor` list its version with the other programs.
- Brandon (2026-11-20): "Maybe the worker benchmarking could include a short MD run?"

### CREST through WSL runs in a folder inside WSL (CREST-SCRATCH-1, 2026-11-20)
- **Before:** on Windows, CREST (a `wsl:` path) ran in its Windows job folder, reached from Linux as `/mnt/c/.../Temp/QuantaBench/crest_*`. Every file it wrote (MTD trajectories, the optimization of every snapshot, many small temporary files per thread, in every lane) crossed WSL's 9P bridge to NTFS: about 20 MB/s of disk writes (some 70 GB an hour) just after a CREST batch started on the workstation, and slow.
- **Now** each CREST job runs in a folder of WSL's own file system (`chem.wsl_scratch`):
  - `/dev/shm/quantabench/<job>` when /dev/shm and WSL's available memory both have `engines.crest_wsl_shm_min_gb` (default 2 GB) free plus twice the job's expected size (64 MiB + 4 MiB per atom); else `~/.cache/quantabench/scratch/<job>` on WSL's disk.
  - Only `crest_conformers.xyz`, `crest.energies` and `crest_best.xyz` come back; CREST's output is QuantaBench's log in the Windows job folder, as before. A failure or the time limit also brings back the folder's top-level files up to 8 MB; Keep job folders brings back everything.
  - The folder inside WSL is removed whatever happens (success, failure, cancel, time limit). A killed run's is removed by the scratch clean-up (each Windows job folder names it) and by the next CREST job (the folder's owner record); `quantabench-cli scratch` lists and cleans them too.
  - A note on each molecule says which scratch was used ("CREST scratch: WSL /dev/shm (...)").
- `engines.crest_wsl_scratch`: `auto` (default), `shm`, `disk`, `off` (the old way). Settings > Engines > CREST scratch through WSL, or `quantabench-cli settings --crest-wsl-scratch`. Native CREST (Linux, macOS) is unchanged.
- `external.run_program(program_cwd=...)` runs a WSL program in a folder inside WSL (its cancel and a dead lane's clean-up kill it there).

### Liquid-slab MD and surface tension (MD-2, 2026-11-20)
- `quantabench-cli md liquid-slab --smiles ... -o DIR` writes a LAMMPS folder for a liquid-vapour slab of a pure liquid. `in.bulk` packs, minimizes and runs NPT at 298.15 K and 1 atm. `in.slab` opens the box along z with 5 nm of vacuum per side and runs NVT, writing the pressure tensor every 10 fs and the density profile along z. Both run with the plain `lmp` executable.
- `quantabench-cli md surface-tension DIR` gives σ = (Lz/2)⟨Pzz − (Pxx+Pyy)/2⟩ with a 1-ns block-averaged error, the statistical inefficiency, the slab's plateau and vapour densities against the bulk NPT density, the interface width and the drift (`surface_tension.json`, `.md`).
- Force fields (`--ff`):
  - `oplsaa` (default): OPLS-AA with Watkins & Jorgensen's perfluoroalkane types, typed in process for alkanes, perfluoroalkanes and (fluoro)benzenes. Every value carries its GROMACS `oplsaa.ff` line and was checked against foyer's XML (`scripts/check_oplsaa_params.py`).
  - Perfluoroalkyl C-C-C-C torsions get Watkins & Jorgensen's own torsion. foyer's XML and a bond-type lookup give the hydrocarbon torsion there.
  - `gaff2` and `openff` (Sage 2.3.0) with AM1-BCC charges, through AmberTools and OpenFF in their own conda environment.
- Long-range dispersion (`--dispersion`): `ewald` (`lj/long/coul/long` + `pppm/disp`, the default), or plain cutoffs `cutoff12`, `cutoff16` and `cutoff18`. Only the cutoffs run on the GPU package. `pair_modify tail yes` is used in the bulk only, never in the slab.
- `chem.external` now finds `packmol` (optional: without it the box starts as a lattice and is compressed) and `antechamber`.

### "conformer pools merged" is logged once (2026-11-19)
- A molecule whose CREST and RDKit conformer pools were merged logged the merge line twice: once when the pools were merged, and again with the pool's other notes. It is now logged once, with the other notes.

### Staged batches from the CLI: phases, attempts, a deadline and resume (BATCH-1, 2026-11-18)
- `quantabench-cli batch run` runs a molecule list as phases (`--phases gas,water`) on the machines that answer, into one run folder, and `batch status` shows where it stands. Running the same command again resumes: only molecules without a result run.
- Each phase runs as attempts (a `grid build --wait` each, at most `--max-attempts`); a machine that went away with molecules leaves them to the next attempt.
- `--deadline 07:00` cancels the remote shares and stops the local share at its next molecule (exit 5, resumable).
- What other machines finished in their synced run folders is copied into the phase folder from every unmerged `grid.json`, so a killed attempt still counts. On Nov 18 a killed attempt of the script left 337 finished molecules uncounted.
- `--include-paused` keeps a paused machine (a time window) in the grid; `--list` runs several input files one after the other; the end pairs the phases (`paired.csv`) and writes `report.md`.
- Until now these were `run_tranche.py` and `qb_grid.py`, scratch scripts on the workstation with no tests.

### A time window per machine (BATCH-1, 2026-11-18)
- `quantabench-cli machines set NAME --window 02:00-08:00`, or the Machines dock's "Time window": the hours a machine
  may work, in its own local time (`22:00-06:00` wraps midnight; `none` removes it).
- Its worker pauses itself with drain when the window closes and resumes when it opens. A grid moves the unstarted
  molecules of the paused machine to the others, and work sharing gives it molecules again after the resume.
- Only the window's edges act: a pause by hand inside the window stays, and a resume by hand outside it holds until
  the window next closes. A worker that starts outside its window starts paused; removing the window lifts its
  pause.
- Brandon (2026-11-17): "The macbook is free to run at night from the 2 am to 8 am time frame." Until now a script on
  the workstation paused and resumed the MacBook's worker for the CREST rebuild.

### CREST lanes of 4 threads or more, and rotatable bonds in the CREST cost model (SCHED-2, 2026-11-18)
- **Before:** `--conformers crest` on a machine with no known performance cores (the workstation) got 2-thread lanes on all threads (11 x 2), and the CREST cost model knew atom counts only.
  - In the CREST rebuild of Nov 17-18 (7 x 2 lanes through WSL, 90-minute limit), 37 of the 88 molecules with 17-19 rotatable bonds ran out of time; 59 of the workstation's 230 lane-hours went to molecules that then ran out of time. The MacBook's 4-thread lanes had none.
- **Now:**
  - The lanes: `--conformers crest` there plans lanes of at least 4 threads on all threads, the threads left over one per lane (23 threads: 3 x 5 + 2 x 4; a 15-thread budget: 3 x 5). `--conformers auto` and the other external programs keep 2-thread lanes; Apple Silicon keeps 3 x 4.
  - The fit: `quantabench-cli timings --fit` fits CREST time = A x atoms^p x (1 + rotatable bonds)^r x threads^-q when the timing rows have rotor counts, and prints the atoms-only scatter next to it. On the rebuild's 738 searches the rotor term took the scatter from x2.91 to x2.76.
  - The runs: a saved fit's rotor term goes into the dynamic CREST threads, the predicted seconds in the timing rows and the review's estimate, and a CREST run with such a fit hands out its most expensive molecules (atoms and rotatable bonds) first.
  - The built-in model keeps atoms^4 with no rotor term: the rebuild had no molecule under 9 rotatable bonds.
  - Old cost-model files load as before (no rotor term).

## 0.3.0 (2026-11-18)

The first tagged release (`v0.3.0`). It holds everything below, back to 0.1.0, none of which was tagged before.
In short: the geometry builder (0.1); the linked 2D/3D viewer, resumable batches, frequencies and the LAMMPS
steered-MD bridge (0.2); and for 0.3, external engines (xtb, tblite, MOPAC, CREST, Psi4), implicit solvent,
density and ESP surfaces, Spartan's radii, the rank step, `--conformers auto`, run timings, the review before a
run, machine control across computers, task workspaces, projects, the Analyze table with features, models and
plots, and the job dialog with "Run on". It ran the PFAS QSAR set (13,206 molecules, gas and water) in 15 staged
batches. The 0.3 items still open (orbital surfaces, NMR, scans, VAL-2, the rest of the settings) carry over.


### Timings of killed attempts keep the molecule's features and the stages that finished (2026-11-18)
- **Before:** a molecule whose lane was killed by the time limit (or died) got a timing row with only the stage it was killed in.
  - The molecule's features (atoms, heavy atoms, rotatable bonds, rings, charge, F/O/S/N) were empty: the lane sends them with its result.
  - The stages it had finished were missing. A molecule that timed out in `refine` after a 90-minute CREST search had no `conformers` row, so the slowest CREST searches never reached the cost fit.
  - Seen in the CREST rebuild: 26 timed-out molecules on the workstation, all without features.
- **Now:**
  - The features come from the input when the molecule is dispatched.
  - The parent records each stage it sees begin. A killed attempt gets one row per stage: those that finished as `ok` with their wall time, and the last one with the attempt's outcome (`timeout`, `crashed`, `cancelled`).
  - CPU time and memory stay empty for such an attempt; nothing can read them from a killed process.

### A conformer batch stopped by the time limit no longer fails the molecule (2026-11-17)
- **Gitoxin failed with "conformer embedding ran out of time (450 s) without a conformer"**, also after FAIL-1's fixes.
  - Its first conformer took 9 s with RDKit's small-ring torsions, so QuantaBench asked for 39 of 50 in the 441 s left.
  - RDKit's timeout stopped that batch before its first conformer. No time was left for another way, and the timed conformer was lost.
- **Now the batch after the timed conformer may use 80 % of the time left** (`conformers.EMBED_BATCH_SHARE`).
  - A batch stopped by the time limit keeps the timed conformer (or the one RDKit returned).
  - The rest are embedded without small-ring torsions in the remaining time, about half a second each for a glycoside, and a note says so.
  - Molecules whose batch finishes in time get the same conformers as before.

### No machine names, addresses or personal paths in the repository (2026-11-17)
- Docs, comments, messages and tests no longer name the maintainer's computers, a Tailscale network or address, or a personal folder. This follows the rule for every public repo in the maintainer's `GitHub Projects` folder.
  - The Windows workstation (Ryzen 9 7900X, Radeon RX 9060 XT) is "the workstation" in prose, and `bench-pc` in examples.
  - The MacBook keeps "the MacBook" or "the Mac", and is `bench-mac` in examples.
  - Test machines are `tower`, `bench-pc` and `bench-mac`. They sort like the old names, so plans that order machines by name split the same way.
  - The example Tailscale address is `100.64.0.10`, and the example network name is `tail1234`.
  - Paths use `%USERPROFILE%`, `$HOME`, `<you>` or `me`.
- The method guide's and the advisor's timings now say what they were measured on: a Ryzen 9 7900X lane.
- Earlier commits still contain the old names; the history is not rewritten.

### Tests: garbage collected only in the main thread; a worker and its runner hold no cycle, FIX-5 (2026-11-16)
- **Main's Windows CI after #21 aborted** in `test_gui_declutter.py` ("Fatal Python error: Aborted"). The native stack: the GUI thread was deleting a Qt object (a posted DeferredDelete), and inside `~QObject` a pure virtual function was called. A sensors thread was busy allocating at that moment.
  - #22's Windows CI then crashed the same way with a corrupted heap (0xc0000374), in `test_gui_table.py`.
  - The likely cause: the worker and its runner from FIX-3 referred to each other, so only Python's cyclic garbage collector could free them. The collector runs in whichever thread allocates. In a sensors thread it deleted their Qt objects outside the GUI thread, while the GUI thread delivered their posted `deleteLater` to the same objects.
  - The app has collected only in its GUI thread since `a717844` (`gui/app.py`). **The tests now do the same:** automatic collection is off; the young generations are collected after every test and everything at the end of each module, in the main thread.
  - Not reproduced on Linux (no sensors thread loading certificates there): every GUI test passed with the collector made to run very often.
- **`gui.workers.start`:** a worker and its runner (FIX-3) referred to each other, so only the garbage collector could free them. `_Keeper` now holds both and lets go of them in the GUI thread.
- **The CI hang watchdog** kills with psutil: the test process first, then the other processes it started, never itself. It logs if the process is still there 15 s later.
  - After the abort the process hung in Windows' process exit: VTK's DLL teardown waited for the GIL. The watchdog said "killing pid" at 7 min, but the job still ran into its 30 min limit.

### A finished run is no longer failed by a status poll at its last moment, FIX-4 (2026-11-16)
- **On Windows, a run could end "failed" just after its last molecule.** The end of a run removes its lock file, `jobs.lock`, and status polls read that file (a worker's job status, the GUI, `status`). Windows cannot delete a file while anyone has it open, so a poll at that moment made the removal raise, and a worker marked the whole job failed.
  - Most likely what failed one CI run (main after #18, Windows, `test_worker.py::test_partial_merge_and_per_share_errors`; the job's error was not printed). In a scratch test on the workstation with a thread reading the lock without pause, 1,592 of 3,000 lock releases failed.
  - **The fix:** the removal is tried again for up to 2 s; a reader holds the file for microseconds. Should it still fail, the run does not fail for it: the lock file is emptied, so it no longer names a live process, and the next run takes it over without a word.

### Run a job on a worker from the job dialog, UI-5 / DIST-3 (2026-11-16)
- **Run on** in the job dialog (Resources) lists this computer, **Auto** and every known worker.
  - The workers are asked in the background whether they answer. A reachable worker with the same QuantaBench version can be chosen and shows how busy it is ("macbook-pro (idle)"); one that is not reachable is listed as unavailable, with the reason in its tooltip.
- **A job on a worker** is sent there at once, as one share the way `grid build` sends one: the molecules with the dialog's charge, multiplicity and starting coordinates, the science settings, the memory per DFT job and the time limit. The worker uses its own threads, GPU and priority; those fields are greyed out.
- It does not wait in this computer's queue: local jobs keep running here one at a time meanwhile.
- **The Jobs dock follows it** every few seconds on a thread of its own. It has a new Machine column, and shows the worker's state, counts, the molecule and stage running, and the worker's log.
  - A worker that stops answering shows "unreachable" and is retried.
  - **Cancel** sends the cancel to the worker.
  - The job's molecules show "on <worker>" in the Molecules list while it runs.
- **When it ends, the results come back like a grid share's:**
  - the worker's run folder synced into this computer's output folder, once its `worker.json` vouches for its tables;
  - otherwise the worker's archive, downloaded into `<output folder>/from_workers/<worker>/`.
  - The job's rows in the Molecules list take the results (status, conformers, energy, folder).
- **Auto** chooses when the job is sent: this computer or a worker, whichever has the highest speed for the job's method per job it already has. Speeds are taken the way `grid build --weights auto` splits a list: the Machines dock's split settings, the newest grid of the same protocol, else the benchmark. When this computer wins, the job runs in the local queue.
- Closing the window stops following the jobs on workers; they go on there, and their run folders can be opened later (File > Open run folder).

### More collapsible sections and pop-outs, UI-8b (2026-11-16)
- **Surfaces panel:** three folding sections.
  - **Surface:** show, source, isovalue.
  - **Color:** folded by default to a one-line summary (`ESP · bwr reversed · ±129.0 kJ/mol (auto) · opacity 0.85`).
  - **Descriptors:** the GIPF table; folded it shows V min and max.
  - The colour bar stays in view while Color is folded.
  - The legend's sentence (which colour is negative), the sources and the isovalue are explained behind ⓘ buttons.
  - The rows "Area V > 0" and "Area V < 0" show their full labels again (the "<" was read as HTML).
- **Spectra panel:**
  - Load experimental..., Clear and Export... are one **Spectrum** menu.
  - The broadening and scale factor are explained behind an ⓘ next to Scale.
  - The **Normal modes** table and animation fold to a header with "18 modes · mode 18: 3659.8 cm⁻¹", and the plot takes the dock's width.
- **Settings > Compute:** folding sections with summaries: Threads and priority, GPU, Parallel lanes, Limits, This computer. The run priority's explanation is behind an ⓘ, as are the notes of the Import, Surfaces & radii, Display, Engines and Folders tabs.
- **Every dock's title bar has ⧉ and ✕:** ⧉ pops the panel into a window of its own and back, ✕ closes it. Dragging and double-clicking the title still move and float it.
- **The Results dock folds for one conformer.** A molecule with one conformer (or none) shrinks the Results dock to the table's header and its row, and the 3D view gets the height. A molecule with more conformers brings the height back, unless the dock was resized by hand. View > Fold Results for one conformer turns it off.
- The open and closed sections are remembered per machine, like the Pipeline dock's.

### Conformer search "auto": CREST for flexible neutral molecules, CONF-AUTO (2026-11-16)
- **`--conformers auto`** (GUI: Search > Auto, in the Pipeline dock and the job dialog) decides per molecule:
  - CREST for a neutral molecule with at least `--crest-min-rotors` rotatable bonds (default 9; RDKit's strict count);
  - RDKit ETKDGv3 + MMFF94s for ions, zwitterions and smaller molecules.
  - The log says which, and why ("conformer search auto: CREST (neutral, 12 rotatable bonds >= 9)"). summary.csv's `conformer_search` records the search each molecule got.
- **Why:** the conformer checks of Nov 13-15.
  - RDKit's search converged up to 8 rotatable bonds but not from 9.
  - For flexible neutral molecules CREST (GFN-FF, quick) found the lower conformer for most: 10 of 23 best known in gas (RDKit 3), 16 of 21 in ALPB water (RDKit 6).
  - For ions it was worse (two anions 108 and 281 kJ/mol above the best known in gas).
- **`--crest-with-rdkit`** (GUI: "Add RDKit's conformers to CREST's pool"): where CREST runs, RDKit's search runs too, and the lowest `--refine-top` of each pool are refined. The two energy scales (CREST's, MMFF94s's) are never compared; the refinement ranks them. In water RDKit still held a conformer more than 5 kJ/mol lower for 5 of 21 molecules. Not with `--method mmff`, which ranks by the pool's own energies. summary.csv says `crest+rdkit`.
- **The Careful recipe and the review's Careful preset** use "auto" with the merged pool instead of CREST for every molecule.
- **The review flags flexible neutral molecules** under the RDKit search ("search.flexible-neutrals"), with Apply for "auto". Its cost estimate charges CREST only to the molecules that get it.
- Lane planning, dynamic CREST threads, the cost model and the engines a run records treat "auto" like "crest". A merged pool's conformer-stage time is left out of the CREST cost-model fit.

### The failed molecules of the QSAR tranches, FAIL-1 (2026-11-16)
Of the 13,206 molecules of b01-b15, 8 failed in the gas phase and 13 in water, for three causes. Each one is fixed here:
- **"Bad Conformer Id"** (5 glycosides, both phases: digitoxin, digoxin, gitoxin, glycyrrhizin, maltopentaose).
  - With RDKit 2026.09's small-ring torsions, ETKDG found no conformer within the 450 s embedding limit.
  - RDKit's timeout then returned the id -1, which QuantaBench took for a conformer.
  - Now -1 is dropped. An ETKDG start that finds no first conformer in 60 s gives way to the next one (without small-ring torsions, then random coordinates), with a note. Digitoxin now embeds 50 conformers (its whole MMFF build took 40 s on the workstation).
- **"crashed the process 2 times"** (6 molecules in water, all at the rank step).
  - tblite 0.8.0's ddX CPCM solver corrupts the heap at some geometries, which killed the lane: 0xC0000374 on Windows, glibc's abort on Linux.
  - The rank step's GFN1-xTB CPCM terms now run in a helper process. A crash there costs that conformer's rank energy (noted), not the molecule.
- **"SCF not converged in 250 cycles"** (tblite GFN2-xTB: 3 molecules in gas, 2 in water; 1423-20-7 in both phases).
  - A failed SCF now gets a last try from atomic densities, with mixer damping 0.2 and up to 1,000 cycles. 1423-20-7 does not converge in 1,000 cycles at tblite's default damping (0.4), but converges at 0.2. The damping changes the path to the solution, not the converged energy. A note counts these single points.
  - A conformer whose optimization still fails is dropped with a note. The molecule fails only if every conformer does.

### CI: native stacks of a hung test, FIX-3 (2026-11-16)
- **The CI hang is found and fixed: a deadlock between a worker thread and the GUI thread.** It was seen on Linux, Windows and macOS, about 1 in 10 CI runs, while a project or run folder loaded. It could freeze the app the same way.
  - A worker object (`gui.workers.start`) was destroyed in its own thread when that thread ended. Its `~QObject` held one of Qt's signal-slot locks while PySide waited for Python's GIL to drop the Python callables connected to it.
  - Meanwhile the GUI thread held the GIL while it showed a widget (the molecule's notes), and the layout's `QObject::connect` waited for the same lock.
  - The watchdog below caught it with native stacks on its first hang (#17's Linux run).
  - **The fix:** a worker now moves itself back to the GUI thread when its `run` returns, and is destroyed there. Its Python wrapper is also released there.
- **Why pytest-timeout never fired.** That thread holds Python's GIL, and pytest-timeout's thread needs the GIL to dump and exit. So the Windows job ran into its 30 min limit.
- **A watchdog process now watches the tests in CI** (`tests/hang_watchdog.py`, `QB_HANG_WATCHDOG=1`). It has its own interpreter:
  - a test still running after 200 s gets every thread's native and Python frames dumped into the log with `py-spy dump --native`, including whether the thread holds the GIL (macOS, where py-spy has no native mode: py-spy's Python frames and the system's `sample`);
  - at 420 s the watchdog kills the process, so the job fails in 7 minutes instead of 30.

### `grid build --molecule-timeout` (2026-11-16)
- `grid build` takes `--molecule-timeout S`, like `build`, and every machine's share runs with it.
- Before this, the option was `build`'s only. A grid run took the client's settings value (1,800 s by default) on every machine, which is too short for CREST on the largest flexible molecules.
- **A worker's finished run folder is one file again on Windows.** When a status poll's connection overlapped the end of a job, `jobs.sqlite-wal` stayed beside the job table, and a flaky CI test (`test_archive_manifest_sync_temp_files_and_failed_streams`) failed on it. The worker's final checkpoint now tries again for up to 3 s, until the poll has let go.

### A resume keeps the run's `--lanes` on the machine that chose it, RESUME-2 (2026-11-16)
- The run stores the lane spec in force: the spec, whether it was chosen with `--lanes` or came from the machine's setting, and the machine.
- `build --resume` without `--lanes`, and Build > Resume run folder, use a chosen spec again when they run on the machine that chose it ("Lanes kept from the run: --lanes auto"). Another machine uses its own setting and says so; the run keeps its choice for a later resume there.
- `quantabench-cli status` shows the stored spec. Run folders from before this have no record and resume as before.

### Job dialog, recipes and the Jobs dock, UI-5 (2026-11-15)
- **Build > New job... (Ctrl+J)**, also a New job... button next to the Pipeline dock's Run buttons, submits the selected molecules (or all) as one job. It starts from the Pipeline dock's settings, and the job keeps its own: the dock is not changed. The dialog has four pages:
  - **Job:** the name, the molecules, a **recipe** and the **task**.
  - **Level of theory:** the refinement engine by family (force field, tight binding, semi-empirical, ML potential); engines that are not installed are listed, disabled, with why. Also the solvent, charge and multiplicity for every molecule (default: each one's own), the conformer search, the rank step and the DFT stage.
  - **Resources:** where it runs, threads, priority, GPU, memory per DFT job, the tight-binding memory budget and the time limit per molecule.
  - **Review:** the review of the molecules for this job, with the Fast screen / Recommended / Careful presets; Apply sets the dialog's fields.
- **Tasks:**
  - conformer distribution;
  - optimize and single point: one structure, a structure file's 3D coordinates when it has them;
  - frequencies + thermochemistry;
  - scan: listed, not available yet.
- **Recipes** are named protocols:
  - **Screen:** RDKit 30 → GFN2-xTB on the lowest 10 → the rank step;
  - **Standard:** RDKit 50 → auto refinement on the lowest 20 → the rank step;
  - **Careful:** CREST GFN-FF quick → auto refinement → the rank step → ωB97X-D/def2-SVP single points of the lowest 3.
  - **Save as recipe...** keeps the dialog's level, task and conformer settings in the settings, which sync to the other machines.
  - "GFN2" in a recipe means whichever GFN2-xTB engine is installed.
- **The Jobs dock** (Calculate, next to Results) lists every build:
  - Run all, Run selected, Resume and the dialog's jobs all go through one queue and run one at a time in the order submitted;
  - each job shows its status, progress, time, settings, run folder and its own log;
  - Cancel (a queued job never starts; the running one stops after the current step and the next starts), Up / Down, Open output folder, Clear finished;
  - a line of what the running job uses: threads, GPU, priority, and this computer's live CPU, GPU and RAM from the machine monitor.
- Run on lists the workers, but jobs run on this computer for now: routing a job to a worker is DIST-3's next step. `quantabench-cli grid build` runs a batch across machines today.
- The saved dock layouts are reset once (workspace state version 3), so Calculate shows the new dock.

### CI: the two flaky tests (2026-11-15)
- **macOS: `test_the_load_sampler_records_sensors_or_skips_them`.** It failed with KeyError `cpu_temp_c`. The load sampler kept a last sample without its sensor reading when `stop()` arrived while that sample was being taken. Such a sample is now dropped, so a sensors-on run's samples always carry the sensor columns. A new test reproduces the race deterministically.
- **Linux: a test that hung for 30 minutes** (2026-11-13, somewhere in tests 1081-1152).
  - pytest-timeout's signal method never fires while a test waits inside Qt's event loop, so the Linux job now uses `--timeout-method=thread`. A stuck test is killed after 300 s with every thread's stack in the log.
  - `faulthandler_timeout = 240` dumps the stacks of any test still running after 240 s on every OS.

### Collapsible sections and pop-out panels, UI-8 (2026-11-14)
- **The Pipeline dock is an accordion.** Each stage (Input ... Export) is a collapsible section. Its header shows the stage, a one-line summary of its settings while it is closed (`tblite GFN2 · Gas phase · lowest 20`, `QM (DFT): off`) and the stage's time for the selected molecule. Opening one closes the others, and the open one is remembered.
- **The help text is behind ⓘ.** Each stage's description and the method guide's notes next to Method, Solvent, Optimizer, Search, CREST level, Rank level, Functional and Basis set now open in a pop-out from an ⓘ button; links to the Methods guide still work. The ⓘ turns into an orange ⚠ while its note says something is not available or not installed.
- **Molecules dock:** the selected molecule's **Details** fold away (a one-line summary stays), and its engine and fallback notes fold to one line, "⚠ 2 notes", that opens to show them.
- **The Analyze table's toolbar** has four menus instead of seven buttons: **Columns** (Show or hide columns..., New formula column..., Join columns from a CSV file...), **Features**, **Models** (Fit a formula..., Model a property...) and **Export**.
- **Pop-out panels:** **View > Pop out panel** lists the panels in view; checking one puts it in a window of its own (at least 640 × 520). **View > Dock all panels** (Ctrl+Shift+D) brings every one back. The Plot has a ⧉ button for it. A popped-out panel is part of its workspace's saved arrangement.

### `build --resume` keeps the run's memory, cube and time-limit options, RESUME-1 (2026-11-14)
- **The bug.** A resume restored the run's science settings and output formats only. `--qm-memory`, `--no-keep-cubes` and `--molecule-timeout` came from the settings instead.
- **Its cost last night.** b03's ESP pass was started with `--qm-memory 6 --no-keep-cubes`. Resumed by its controller, it ran 753 molecules at the settings' 4 GB per Psi4 job, which made the automatic lane plan give 5 lanes × 2 threads instead of 3 × 4, and it kept the cube files (14.5 GB). Most of that night's 54 failures were time-outs that happened anyway: 29 in the first segment, before the resume.
- **The fix.** These three options are now stored with the run and kept on a resume, from the command line, Build > Resume run folder, and a new phase of a paired run. A line says which ones were kept; an option given again still wins. They are not science settings, so changing one never needs `--force`. A run folder from before this takes the settings' values, as before.

### Property models in the Analyze table: Model..., QSAR-4 (2026-11-13)
- **Model...** in the Table dock fits a model of one column (a measured σ joined from a CSV, an imported field) on other columns, and joins its predictions back into the table:
  - models: ridge regression (NumPy only; its penalty chosen by efficient leave-one-out), and with scikit-learn (the new `qsar` extra, also in `all`) elastic net, random forest and histogram gradient boosting;
  - features: a filterable, checkable list of the numeric columns, with two presets: **Liquid groups** (Lorentz-Lorenz, dipole orientation ratio, packing fraction, sphericity; DESC-3) and **α, μ, V** (the raw descriptors);
  - **σ\***: model target/(kT/v_m^⅔) and multiply the predictions back, guessed for a surface-tension column;
  - validation: k-fold with a fixed seed, leave one group out by any column, and a holdout column whose rows never train and are scored separately; MAE, RMSE, R² and bias for each, the standardized coefficients or the importances.
- Missing feature values are filled with the training rows' medians inside each fold; the fit runs on a worker thread and uses the rows the table shows.
- **Add to table** writes `<name>.csv` (`id`, `<name>_pred`, `<name>_oof`) and `<name>.json` (the spec, metrics, coefficients) into the project's new `models/` folder (without a project: `models/` in the output folder) and joins the CSV, so the columns persist with the table and the project. **Plot 1:1** plots the target against the out-of-fold prediction.

### Projects: save and reopen a molecule list with its results, UI-2 (2026-11-13)
- **File > New / Open / Open recent / Save / Save as / Close project** (Ctrl+N, Ctrl+Alt+O, Ctrl+S, Ctrl+Shift+S). A project is a `<name>.qbproj` folder:
  - `project.json`: the build settings of the Pipeline dock, the Analyze table's state (columns, formula columns, joined files, plot), the workspace and the selected molecule;
  - `molecules.jsonl`: each molecule's light row and its input, structure files with their coordinates;
  - `runs/`: the project's run folders;
  - `results/`: results that existed only in memory, such as an imported output.
- **Paths inside the project are relative** (with "/"), so a moved or synced project opens on another machine. Paths outside it are absolute.
- **Builds in a project** write into its `runs/` folder, every build through a run folder (one molecule too), so the project can always be resumed.
- **Opening** shows the list at once. Off the GUI thread it then reads the job tables (molecules finished by a command-line resume since the save show as built) and the Analyze table's values. Build > Resume run folder continues the project's unfinished molecules.
- **Unsaved changes** mark the title (`[*]`). New, Open, Close project and Quit (with a project open) ask whether to save them. Without a project, Quit does not ask, as before.
- **Playback bar:** a Conformers / Molecules box. In Molecules it steps and plays through the list, in its order and filter.

### Feature builder: dimensionless liquid-state groups, joined targets and a parity plot, DESC-3 (2026-11-13)
- **New descriptors in every phase** (`chem/liquid.py`), from Bosque's α, the dipole, the van der Waals volume and area, and the packing molar volume. With v_m = V_m/N_A, one molecule's volume in the liquid:
  - `lorentz_lorenz_bosque` = (4π/3)α/v_m = (n²−1)/(n²+2), and `refractive_index_bosque`: within 0.02 of n_D for hexane, perfluorohexane and benzene;
  - `dipole_orientation_ratio`, `packing_fraction_vdw`, `sphericity_vdw`;
  - `hamaker_lifshitz_zJ` and `sigma_lifshitz_mN_m`, Israelachvili's Lifshitz approximation: a feature, off by several mN/m;
  - `sigma_scale_kT_mN_m` = kT/v_m^⅔, the unit of the reduced surface tension σ* = σ·v_m^⅔/kT.
  - A run without a dipole (MMFF, no xTB properties) gets all but the dipole groups.
- **Analyze table, Features:** the same groups as formula columns for run folders made before them (`analysis/features.py`; a group the run has as a descriptor is greyed out), ratios of α, μ, V and A, and the reduced target σ* of any column.
- **Analyze table, Join...:** columns of a CSV file joined by id (case and spaces ignored; comma, semicolon or tab separated). Use it for measured surface tensions or densities, or `pubchem targets` output. The dialog counts the matching molecules. The file, its id column and the columns are part of the table's state and are read again at the next start; a missing file is reported and its columns left out.
- **Plot, 1:1:** the parity view. It draws y = x on one range for both axes and gives MAE, RMSE, bias (y − x) and R² about the line (`formula.parity_stats`).
- **Methods guide:** a `liquid-groups` entry. docs/SURFACE_TENSION.md has a new section, "Dimensionless groups and the reduced target".
### QM cubes: the grid widens until the 0.002 au density surface closes (2026-11-13)
- **The problem.** An ESP test on CH2I2 (ωB97X-D/def2-SVP: iodine needs def2-SVP and its ECP, since 6-31G* has no iodine basis) left the surface descriptors empty. At Psi4's 4 bohr grid margin the density on the cube's faces was 0.0021 au, so the 0.002 au surface did not close (`OpenSurfaceError`).
- **The fix.** The Psi4 driver recomputes the cubes with a margin 2 bohr wider while the faces still carry 0.002 au, up to 10 bohr. A note in the QM warnings says when the margin was widened. `cubes.overage_bohr` records the margin used.
- **Unchanged:** compact densities (every molecule of the b02 and b03 ESP passes so far closed at 4 bohr) cost one cubeprop as before.

### `conformers compare` reads every machine's share of a grid run (2026-11-13)
- **The bug.** Given a grid run's phase folder (or its grid folder), `conformers compare` read only this machine's run folder. The other machines' molecules were silently left out.
  - Those shares live in the grid folder's `parts/<machine>/<run folder>` when the grid build downloaded them, or in the output folder when SyncThing brought them.
  - In the 2026-11-13 conformer checks, 4 of 10 pilot molecules had run on the MacBook.
- **The fix.** `read_sources` follows `grid.json`'s shares to wherever this machine has them: the downloaded archive first, else the synced copy beside the grid folder or up to two levels above it. Each run folder is read once.
  - A share found nowhere is logged with its molecule count.
  - A share name from `grid.json` (a synced file) must be a plain folder name.
  - The log now gives each run folder's molecule count.

### Scratch never piles up; Psi4 memory per run, SCRATCH-1 (2026-11-13)
- **What happened.** In b03's ESP pass, lanes killed at the 30-minute per-molecule limit could not delete their Psi4 job folders. By morning the workstation's `%TEMP%\QuantaBench` held 59 of them with 479 GB of DF integrals (`psi.<pid>.97`, 13-21 GB each).
- **A failed job's folder** keeps its inputs and logs for inspection. Psi4's scratch files and anything over 8 MB are deleted, and the error says how much was freed.
- **Owner records.** Every scratch folder now holds an owner record (`.qb_owner.json`: pid, start time, host). `external.sweep_scratch` cleans the folders of processes that have ended:
  - their bulky files go at once;
  - the folder itself, with its logs, goes after 3 days;
  - a running job's folder, or another host's, is never touched;
  - a folder without an owner record (older versions) counts after 12 hours without a change.
- **When the sweep runs:**
  - the lane supervisor sweeps a lane it killed (time limit) or found dead, at once, and every lane's when the pool closes;
  - every run sweeps when it starts.
  - A log line says what was freed: `Scratch of lane cpu3 (302-27-2): 15.1 GB freed in 1 left-behind scratch folder(s) ...`.
- **`quantabench-cli scratch`** shows the scratch folder (running, left behind, without an owner record) and `--clean [--dry-run] [--older-than DAYS]` cleans it. Settings > Engines > Keep job folders also turns the sweep off. The Psi4 driver calls `psi4.core.clean()` after a failure as well.
- **`--qm-memory GB`** (`BuildConfig.qm_memory_gb`, a resource, not a science field) sets each Psi4 job's memory for a run, over Settings > Engines > QM memory.
  - The auto lane plan fits the QM lanes to the RAM. Lanes capped by memory now share the thread budget: the workstation with 4 GB per job ran 5 lanes × 2 threads of 19, and now runs 5 × 3.
  - Too little memory makes DF-SCF keep its integrals on disk (DiskDFJK), many times slower: the workstation timed out on 55 of 65 large molecules.
  - The driver now says so before the SCF, with the size: naux · nbf(nbf+1)/2 · 8 bytes, 12.1 GB for 784/4,901 basis functions.
  - `qm["df"]` records `nbf`, `naux`, `tensor_gb` and `algorithm`, and a warning notes a disk-based run.
- **Tests:** `QUANTABENCH_SCRATCH_DIR` points the scratch root elsewhere when the settings name none. The test suite sets it, so a test's run never sweeps the real scratch folder.

### QM stage: switches for an ESP study, and imaginary modes at the QM level (2026-11-12)
- **`--no-qm-polarizability`** (BuildConfig `qm_polarizability`, a science field; the QM page's new Polarizability
  box): skips the static polarizability of the best QM conformer. With DFT the CPSCF (or finite-field) SCFs are the
  slowest part of the properties step: most of b02's 31-minute ESP pass. Dipole, charges and orbitals stay.
  **`--qm-properties/--no-qm-properties`** switches the whole properties step from the command line (it was only
  in the GUI). A run folder from before keeps its polarizability (the default).
- **`--no-keep-cubes`** (`qm_keep_cubes`, files only; the QM page's "Keep the cube files"): deletes the density
  and ESP cubes (~16 MB per molecule) once the surface descriptors and the 5 kJ/mol ESP profile are saved. When
  the surface analysis did not finish, the cubes stay, with a note. The default keeps them, as before: the
  Surfaces panel draws the QM surface from them. For an ESP pass over many molecules:
  `--qm wb97x-d/6-31g* --cubes --no-qm-polarizability --no-keep-cubes`.
- **Imaginary modes in the QM frequencies** (`--qm-freq`): a mode below -20 cm-1 left after the tight
  re-optimization is removed as in the pipeline's own frequency step (`freq_imag_retries`, default 3): Psi4's
  driver steps 0.15 Å (largest atom) along the lowest mode both ways, re-optimizes both, keeps the lower and
  computes a new Hessian. `qm["vibrations"]` records `imag_found_cm1`, `imag_steps`, `imag_left_cm1`,
  `imag_energy_change_ev` and `imag_max_shift_A`, and a note says what was done.

### The Analyze table: molecules x properties, a plot, formula columns and fits, UI-3 (2026-11-12)
- **Table dock** (Analyze, in front at the bottom, with Results and Spectra as tabs): one row per molecule of the
  Molecules dock, the same rows in the same order, virtualized (14,000 rows build, sort and filter in well under a
  second). Columns: #, ID, name, status, formula, conformers, best energy (in the unit of Settings > Display),
  method, SMILES; the data fields an imported file posted; every summary and descriptor value of the built
  molecules; and formula columns. The values come from the results in memory (a batch's finished molecules,
  imports, results read from their folders) and, for File > Open run folder, from the folder's summary.csv and
  descriptors.csv, read on a worker thread (the job table fills in molecules those files miss, as in an
  interrupted batch).
- **Columns...** shows or hides columns (remembered), grouped by where they come from, with the name each one has in
  formulas. Sort by any column (numbers as numbers, missing values last), filter by ID, name, SMILES, formula or
  method. Selecting a row selects the molecule in the Molecules dock and the other way round (a molecule hidden by
  the Molecules dock's search clears that search).
- **Copy and export:** Ctrl+C copies the selected cells as tab-separated text for Excel, Ctrl+Shift+C with the
  column titles; Export writes the rows and columns shown to CSV (UTF-8 with a byte-order mark, so Excel reads µ
  and Å) or to an Excel workbook when openpyxl is installed (otherwise the menu entry says
  `pip install openpyxl`). Numbers keep 15 significant digits.
- **Formula columns** (New column..., or right-click a header to edit or remove one): `+ - * / **`, parentheses,
  numbers, column names and `log`, `log10`, `exp`, `sqrt`, `abs`, `min`, `max`, `pow`, evaluated row by row with
  NumPy; a missing value gives an empty cell. Nothing else is accepted (no attribute access, indexing, other calls,
  comparisons, lambdas, comprehensions, f-strings or `__` names), and the text never reaches `eval` or `exec`
  (`analysis.formula`: an `ast` whitelist and a tree-walking evaluator). A column whose name is not an identifier
  is referenced by its alias (`E (kJ/mol)` -> `E_kJ_mol`, `σ` -> `sigma`), shown in the column chooser; the best
  energy is `best_energy_eV`, in eV.
- **Fit...** fits the parameters of a formula (its names that are not columns, e.g. a, b, c in the quantum parachor
  `((a*alpha + b*mu**2 + c)/Vm)**4`) to a target column with `scipy.optimize.least_squares` on the rows the table
  shows where every value is present: the parameters with standard errors, n, MAE, RMSE and R², and Add as column
  puts the fitted formula in the table.
- **Plot dock** (Analyze, in front on the right, with Surfaces and Appearance as tabs): any two numeric columns,
  colour by a third (viridis), a least-squares line with slope, intercept, R² and n; the table's filter filters it;
  clicking a point selects that molecule, which is ringed.
- **Kept:** the column choices, formula columns and plot settings are kept in the window settings until the project
  document (UI-2) holds them. The workspace layouts' version is now 2: layouts saved by the UI-1 build are dropped
  once, and Analyze starts with its new default.

### The app shell: task workspaces, Appearance, playback bar, status line, Library, UI-1 (2026-11-12)
- **Workspaces:** an activity bar on the left switches the window between **Build**, **Calculate**,
  **Simulate**, **Analyze** and **Library** (Alt+1 ... Alt+5, Control+1 ... Control+5 on macOS, or View >
  Workspace; Ctrl+1 ... Ctrl+3 stay the mouse modes). A workspace is an arrangement of the same docks around the
  shared 2D/3D view: Build shows the molecules and Appearance; Calculate the pipeline, Machines and Appearance;
  Simulate the surface builder and LAMMPS export (a stub page for the MD workspace to come); Analyze surfaces and
  spectra next to the conformer table; Library the run folders. Nothing is rebuilt on a switch: the selection, the
  view and every panel stay as they are.
- **Each workspace keeps its own layout:** a dock moved, closed or tabbed in Analyze stays that way in Analyze only,
  also after a restart (kept per machine in the window settings, like the window size). View > Reset layout
  restores the current workspace's default, View > Reset all workspace layouts every one. The dock layout saved by
  earlier versions is not carried over: the first start shows the defaults (Calculate, the closest to the old
  window).
- **Appearance dock:** style, labels, colours, hydrogens in 3D and 2D and the 2D view in one place, instead of the
  combo boxes on the view toolbar. Ctrl+D (show 2D), View > Hydrogens in 2D and the mouse modes stay where they were.
- **Playback bar** under the view: first / previous / play / next / last, a slider and "Conformer 3 of 6, ΔE 3.15
  kJ/mol, weight 15.2 %" for the selected molecule's conformers (1, 2, 4 or 8 per second; play wraps around). It
  and the conformer table follow each other.
- **Status line:** the number of molecules, the selected molecule and conformer, next to CPU threads and the GPU;
  on a GPU also the memory PyTorch has allocated (refreshed once a second, only once torch is loaded).
- **Library:** the run folders under the output folder (three levels deep), newest first, with their molecules
  (built, failed), method, phase and state (finished, *n* to do, running); filter and sort them, double-click or
  Open to list a folder's molecules, Resume to continue its unfinished ones. Read-only, off the GUI thread, scanned
  when the Library is first shown and on Refresh.

### Imaginary frequencies removed in the frequency step (2026-11-12)
- In batch b03, 75 of 1,000 molecules per phase ended with an imaginary mode below -20 cm-1. Two causes: a residual
  force on a soft torsion (90 %: -20 to -50 cm-1; the pre-optimization stops at fmax 0.01 eV/Å and most stopped at
  0.009), and saddle points kept by symmetry, such as a planar NH2 on an aromatic ring (-100 to -430 cm-1), which
  no tighter optimization leaves.
- `vibrations.analyze(imag_retries=N)` and the pipeline's `freq_imag_retries` (default 3; `--freq-imag-retries`
  for `build`, `grid build` and `freq`): when a mode is below -20 cm-1 the geometry is re-optimized to fmax 0.002
  eV/Å; while one is left, the analysis steps along the lowest imaginary mode both ways (largest atom 0.15 Å),
  re-optimizes both and keeps the lower energy, at most N times, a new Hessian after each. A clean minimum costs
  nothing extra. The result records it (`imag_found`, `imag_tightened`, `imag_steps`, `imag_energy_change_ev`,
  `imag_max_shift_A` in the vibrations dict, a note). On b03's 150 cases: 146 become minima (the energy falls by a
  median 0.15 kcal/mol; about 2 s per affected molecule); 4 near-free rotors stay at -22 to -36 cm-1.
- A run folder started before this resumes with the old behaviour (`freq_imag_retries` 0), as for the rank step.

### The ESP distribution on the molecular surface (2026-11-12)
- With `--cubes` the QM stage now keeps the whole distribution of the electrostatic potential over the 0.002 au
  density surface, not only Spartan's three polar areas (|V| > 75/100/125 kJ/mol), which stay:
  - 22 descriptors `qm_surf_esp_area_<lo>_<hi>_A2`: the surface area in each 25 kJ/mol interval of V from -250 to
    +250 kJ/mol (`m`/`p` = minus/plus: `qm_surf_esp_area_m025_p000_A2` is -25 <= V < 0), plus
    `qm_surf_esp_area_below_m250_A2` and `qm_surf_esp_area_above_p250_A2`; they add up to `qm_surf_area_A2`.
  - The finer profile, 5 kJ/mol intervals over the molecule's own range, in the summary
    (`qm.surface.esp_profile`) and as `<id>_esp_profile.csv` (lo_kjmol, hi_kjmol, area_A2), so another binning or
    the polar area at any multiple of 5 kJ/mol can be had later without the cubes (`chem.surfaces.profile_area`,
    `profile_polar_area`). The ESP analogue of a COSMO-RS σ-profile.

### Machine control: the split, each machine's budget, and pausing a machine, DIST-7 (2026-11-11)
- **Pause a machine** (the Machines dock's Pause / Resume per machine, `quantabench-cli worker pause [NAME]
  [--drain|--now]`, `worker resume`, `POST /v1/pause {"paused", "mode"}`): it takes no new molecules; `drain` (the
  default) lets the running ones finish, `now` stops them at their next checkpoint (they count as not started). A
  worker's batch then ends as `paused`, freeing its lanes, and goes on at resume. The pause is saved in the worker
  state folder (`pause.json`), so a restart stays paused; this machine's worker, a `grid build`'s local share and the
  GUI's own batch (which holds and goes on) all follow it. `grid machines` and the dock show it.
- **The work moves:** while `grid build` follows a grid, a paused machine's unstarted molecules go to the other
  machines by their rate (DIST-6 work sharing stays on). A worker that stops answering (a closed laptop) is away after
  `dist.away_after_s` (120 s): its unstarted molecules go to the others, after `dist.away_running_after_s` (600 s)
  the running ones too, and `--wait` stops waiting for it. When it answers again, or notices its own sleep (a
  wall-clock jump) or that its client stopped polling, it holds new molecules until the client says which are still
  its own (`POST /v1/jobs/<id>/sync`; the synced `grid.json` if the client is gone; at most `dist.rejoin_wait_s`).
  `GET /v1/jobs/<id>/molecules` gives the client each molecule's status; `release` now works on paused and queued
  jobs.
- **No double counting:** a molecule two machines finished is merged once, from the first to finish
  (`grid.json` `duplicates`); `timings` marks the dropped rows `duplicate=1` and prints the molecules per machine.
  `grid build --wait` and `grid status` end with the molecules each machine contributed, the moves and the
  measured rates.
- **The split:** `grid build --weights auto` (default) follows each machine's split setting (the dock's *Auto
  (measured speed)* / *Manual weight* / *Off*; `machines set NAME --split ... --weight W`); `measured` uses the
  molecules/hour of the last grid of the same protocol (`grid.json` `rates`, written at the end of each followed
  grid; paused or away machines are not recorded), else the benchmark; `equal`; `benchmark` (the old `auto`);
  `--exclude NAME`. The dock shows each machine's share of the current molecule list.
- **Processing budget per machine, also remote:** the dock's budget box and `quantabench-cli machines set NAME
  --priority --free-threads --max-cpu --lanes --[no-]pause-on-battery`. A running worker re-reads its values every
  15 s: the run priority is applied to its running lanes at once (`priority.apply_to_pids`), lanes and free threads
  with its next job. `pause_on_battery` (on by default) pauses a laptop's worker on battery and resumes it on power.
- **Settings are merged, not overwritten:** every save merges with the file as it is now (per-machine tables entry
  by entry, the rest key by key) and does not write when nothing changes (the GUI saves at every Run); per-machine
  values are stamped (`dist.machine_updated`) and a newer entry in a SyncThing conflict copy
  (`settings.sync-conflict-*.json`) is merged back on load. Workers never write settings.json: their state goes to
  `pause.json` and `Settings/machines/status/<name>.json`.
- **The Mac's worker** was found gone on 2026-11-09 because a restart ended its `nohup` process (sleep does not):
  docs/WORKERS.md now says to run it from the LaunchAgent and why.

### Density and polarizability estimates for every molecule, DESC-2 (2026-11-11)
- **`chem/estimates.py`**, in the descriptors step of every phase (graph or best conformer, milliseconds):
  `density_girolami_g_cm3` and `molar_volume_girolami_cm3` (Girolami's atom-volume rule), `density_packing_g_cm3`
  and `molar_volume_packing_cm3` (V_m = N_A V_vdW / k: the Bondi van der Waals volume of the best conformer and a
  packing coefficient from composition, H-bond donors and rings, fitted to 831 PubChem/HSDB liquid densities near
  25 °C), `polarizability_bosque_A3` (Bosque & Sales' composition model), `polarizability_crippen_A3`
  (Wildman-Crippen molar refractivity through Lorentz-Lorenz), `polarizability_d4_A3` (the D4 model with EEQ
  charges; only where PyTorch and tad-dftd4 or the dxtb fork are installed) and `parachor_sugden` (Sugden's group
  parachor, Quayle's table). A method with no parameters for an element of the molecule writes no value (an empty
  cell) and a note; the densities are not defined for ions.
- **Measured** (docs/VALIDATION.md, DESC-2): densities on 237 PubChem test liquids, 2.7 % mean error for the packing
  model and 5.3 % for Girolami; on 26 fluorinated liquids (≥ 3 F) 3.2 % and 6.4 %, on the 11 of them the fit
  never saw 3.8 % and 6.8 %. Polarizabilities against
  Lorentz-Lorenz values from PubChem's n_D and ρ: Crippen 1.7 %, Bosque-Sales 2.8 %, D4 5.2 % (696-726 liquids);
  against ωB97X-D/def2-SVPD (Psi4, 48 molecules, 14 of them PFAS): Bosque-Sales 4.2 % and Crippen 5.0 % (r 0.996 and
  0.998, PFAS included), D4 1.01 x DFT for organics but 1.11 x for PFAS, GFN1-/GFN2-xTB at 0.59 and 0.69 of DFT.
- **Both xTB polarizabilities in every run:** the properties step adds GFN2-xTB's (`tblite_gfn2_polarizability_*`,
  tblite, the run's solvent) when the refinement engine gave none, and computes the gas-phase GFN1-xTB properties
  with tblite where dxtb is not installed.
- **Methods guide:** a "Property estimates" family (Girolami and packing densities, Bosque-Sales, Crippen, D4 and
  xTB polarizabilities, Sugden parachor) with what each corrects and when to use it; docs/METHODS.md regenerated.
- **docs/SURFACE_TENSION.md:** the options for densities and polarizabilities (accuracy, cost, coverage,
  dependencies, license), which surface tension values to train on (reference tiers, the 20 → 25 °C correction,
  the gases), and where to get Jasper, ThermoML and DIPPR.

### The rank step: g-xTB + CPCM and AIMNet2 rank the conformers, RANK-2 (2026-11-11)
- **A rank step between the refinement and the descriptors** (`chem/rank.py`): every refined conformer gets a single
  point at the rank level at its refined geometry, and those energies set the lowest conformer, the window and the
  Boltzmann weights. Every descriptor taken from the lowest conformer or the ensemble follows it: `dipole_debye_best`
  and `_boltz`, the 3D `_best`/`_boltz` descriptors, `xtb_*`, the frequencies and the QM stage's `--qm-top`
  conformers. Before the step the refined conformers are pruned only as RMSD duplicates; the rank window (default
  30 kJ/mol) prunes after it.
- **`rank_method`** (BuildConfig, settings `build.rank_method`, `build --rank`, `grid build --rank`, worker job
  configs, the GUI's new Conformer ranking page): `auto` (the default), `refine` (the refinement's energies and
  `--window`, as before), `gxtb+cpcm` (g-xTB gas + ΔG_solv = E(GFN1-xTB CPCM) − E(GFN1-xTB gas), tblite's ddX, in the
  run's solvent), `gxtb`, `aimnet2`, `aimnet2+cpcm`, `qm` (the QM stage's level on every conformer). `auto` ranks by
  phase, not by fluorine content (RANK-1b): in a solvent `gxtb+cpcm`, else `aimnet2+cpcm`, else `refine`; in the gas
  phase `aimnet2` where its elements, charge and a closed shell allow, else `gxtb`, else `refine`. A level that cannot
  run for a molecule falls back with a note. `rank_window_kj` (`--rank-window`, shown in the display unit).
- **The outputs record it:** `summary.csv` `rank_method`, `rank_level`, `rank_energy_eV`, `rank_pick_changed`,
  `rank_n_pool`; `descriptors.csv` `rank_method`; per conformer `rank_energy_ev` and `refine_rel_kcal` (summary JSON,
  the SDF's `QB_RankEnergy_eV`/`QB_RefineRelEnergy_kcal`/`QB_RankLevel`, two new columns in the GUI's conformer
  table); `<id>_summary.json` `rank` with every pooled conformer's refinement and rank energies, their terms, the
  pick and the engines; the phase note `rank: g-xTB + CPCM(GFN1, water)`. `energy_ev` stays the refinement's;
  `rel_kcal` and the weights follow the rank level.
- **g-xTB** (`chem/eng_gxtb.py`): the official grimme-lab/g-xtb v2.0.1 build of xtb (`xtb --gxtb --chrg Q
  --norestart`, `--uhf` only for open shells), its own program entry `gxtb` (a plain `xtb` is never taken for it),
  found through this machine's path in the settings or `QUANTABENCH_GXTB`. Every molecule's `rank` record and the
  run's telemetry name the build (release, platform, SHA-256 of the executable); `doctor` shows it. A binary that
  does not start counts as missing. A rank level only, not a refinement engine. GPL-3.0: run as a separate program.
- **Installers:** `--with-engines` / `-WithEngines` download the platform's g-xTB v2.0.1 build from
  `scripts/fork-packages.json` ("programs" > "gxtb", pinned by URL and SHA-256) and set it as this machine's path.
  The macOS arm64 build ships without `libgcc_s.1.1.dylib`; `install_macos.sh` copies conda-forge's from `qb-tools`.
- **Telemetry:** a `rank` stage (wall and CPU time, the engine with the g-xTB build); `telemetry_runs` records the
  g-xTB build and the rank settings.
- **Cache:** g-xTB and tblite single points are cached per conformer in the per-machine cache folder
  (`rank_singlepoints.sqlite`), so a molecule computed again after an interruption does not redo them.
- **Resume:** `rank_method` and `rank_window_kj` are science settings (a change is refused unless forced). A run
  folder from before RANK-2 resumes as `refine`, unchanged: a stored config without `rank_method` ran at the
  refinement level (`jobs.LEGACY_DEFAULTS`, `jobs.stored_science`).
- **The review** (ADV-1) judges the level that ranks each molecule. In water the rank step (`rank_method auto`)
  replaces the DFT re-rank it recommended, and AIMNet2 single points (the rank step) the switch of the refinement
  method in the gas phase; where no rank engine is installed it says so and keeps the DFT re-rank. The presets set
  `--rank auto`: Recommended in water no longer runs DFT; Careful checks the rank step's lowest 8 with
  ωB97X-D/def2-SVPD. New findings for g-xTB + CPCM, AIMNet2 + CPCM, g-xTB and a narrow rank window.
- Checked: RANK-1b's 136 pools and RANK-1's 8 holdout ions through the rank code path give the benchmark's picks in
  196 of 196 molecule-levels, with relative energies equal to 2e-9 kJ/mol (docs/VALIDATION.md, "RANK-2 integration
  check"). In real builds on the workstation the step changed the pick in 6 of 8 PFAS and other ions in water and 6 of 10
  neutrals in the gas phase.
- `grid build --rank auto` warns that a machine without the rank engines falls back to another level.
- The methods guide's g-xTB and conformer-ranking entries, docs/METHODS.md, docs/ENGINES.md ("The rank step",
  "g-xTB"), docs/CHOOSING_METHODS.md.

### PubChem target tables, for the staged QSAR batches (QSAR-1, 2026-11-11)
- **`quantabench-cli pubchem targets RECORDS --out TABLE`** (`chem/pubchem_targets.py`): one value per molecule
  from the long-form records of `pubchem enrich --records`, e.g. the pure-liquid surface tension at 25 °C. Records
  of the wanted condition class with a stated temperature in a window (`--window`, default 20-30 °C), moved to the
  target with the molecule's own dσ/dT when its records give a plausible one, else -0.1 mN/m per K; one value per
  reference, references tiered (compilations such as the CRC Handbook and Riddick first, the U.S. Coast Guard's
  CHRIS manual last) and the median of the best tier. Records to review, estimated values and records without a
  temperature are left out and counted; surface tensions printed in N/m for mN/m are repaired and flagged. The raw
  value, its temperature, the correction and the spread over all references stay in the row. `--heading Density`
  makes a density table the same way.
- docs/ENGINES.md (PubChem) and docs/SURFACE_TENSION.md (Data assembly); BACKLOG QSAR-1 is now the staged-batch
  plan.

### Run priority and free threads, PRIO-1 (2026-11-09)
- **Runs give way to what you do on the PC.** A new run priority per machine: `normal`, `low` (the new default)
  or `background`. `low` means below-normal CPU and low I/O priority on Windows (nice 10 and ionice best-effort 7
  on Linux, nice 10 and the utility disk I/O policy on macOS). `background` means idle CPU and very low I/O
  priority (nice 19 and the idle I/O class; the throttle policy on macOS), and at least 25 % of the threads left
  free.
  - It applies to the lane processes, a CLI `build`, `grid build` or `worker` process, and in the GUI only the
    build thread of in-process work (never the window).
  - It also applies to every program QuantaBench starts (xtb, CREST, MOPAC, Psi4), with what those start.
    Through WSL, `nice`/`ionice` go into the wrapper, since Windows priorities do not reach the Linux VM.
  - A priority is only ever lowered.
  - Before, runs used normal priority, unless started from a lowered shell, and normal I/O priority.
- **Free threads per machine** (default 1, the old "all threads but one", so every lane plan stays as it was):
  the automatic thread budget, the `auto` lane plan and the threads dynamic CREST threads borrow leave them free.
  An explicit thread count or lane spec is used as given.
- Settings > Compute: "Run priority" and "Leave free". `quantabench-cli settings --priority/--free-threads
  [--machine NAME]`; `--priority`/`--free-threads` on `build`, `grid build`, `worker` and `lanes`. `doctor`
  prints this machine's values, and run timings record them in `telemetry_runs.config_json` (no schema change).
- Both are stored per machine in the shared settings (`resources.machine_priority`,
  `resources.machine_free_threads`), like the CREST path and the lanes; QuantaBench 0.3.0.dev3 and older drops
  them when it saves the settings.
- Checked on the workstation: programs at `low` and `background` and their children get the priority class and the I/O
  priority. docs/ENGINES.md, "Run priority and free threads".
- `quantabench-cli lanes` without a spec shows this machine's lane spec (`Settings.lanes_for`), not the shared
  default.

### Live machine metrics, MON-1 (2026-11-09)
- **What the machine is doing while a job runs** (`quantabench/sensors.py`): CPU utilization (total and per logical
  CPU), the effective CPU clock as Task Manager shows it (average, min-max over the cores) and the base clock, CPU
  temperature and package power, GPU utilization, temperature, clock, power and VRAM, RAM, fans where cheap.
  Windows: the performance counters through ctypes (no new dependency) and LibreHardwareMonitor's web server for
  temperatures and power; macOS: macmon (`brew install macmon`); Linux: cpufreq, hwmon, RAPL, amdgpu sysfs and
  nvidia-smi; WSL2 says the sensors are on the Windows side. A read never raises and takes about a second at most;
  whatever is missing says why and how to enable it.
- **GUI: a machine monitor strip** in the Pipeline dock, above the Run buttons: this computer and every worker, with
  CPU %, effective clock, temperatures, GPU % and VRAM, RAM, 10-minute sparklines and colours by threshold. It
  samples on background threads and folds to one line. The Machines dock's worker status shows each worker's load
  and temperature too.
- **`quantabench-cli monitor [--interval 2] [--count N]`** prints one line per sample (`--per-cpu`, `--json`,
  `--worker NAME`); `monitor --set lhm_url=... [--machine NAME]` stores this machine's sensor settings.
  `quantabench-cli doctor` has a Sensors section.
- **Workers** answer `GET /v1/sensors` and add the latest sample to `/v1/info`; older workers answer 404 and are shown
  as "older worker without sensors".
- **Run timings:** the job table's schema is 5: the 60 s load samples also hold the effective clock, CPU temperature
  and power, and GPU utilization, temperature and power (older tables get the columns on their next run).
  `quantabench-cli timings` prints mean/max temperature and clock per run and flags likely thermal throttling
  (a clock well below the run's typical clock under the same load, at >= 85 °C).
- **Settings:** `sensors.enabled`, `sensors.interval_s` and `sensors.lhm_url`, each also per machine in
  `sensors.machine` (the file is shared by SyncThing); the defaults need no configuration. docs/ENGINES.md, Live
  machine metrics.

### The review before a run: a model advisor, ADV-1 (2026-11-09)
- **QuantaBench reviews the molecules before a run** and recommends methods, saying what each one is for and what
  it corrects (`chem/advisor.py`; user guide docs/CHOOSING_METHODS.md).
  - The batch: elements, charge class at the run's pH, PFAS (OECD 2021) and chain length, functional groups,
    sizes, salts, stereo, radicals, isotopes, metals. Every count lists its molecules.
  - Which methods, basis sets and CREST levels can take the batch (elements, charge, spin), and where each step
    runs in a solvent run.
  - Findings tied to QuantaBench's measured results. Examples:
    - GFN2-xTB ranks PFAS ions no better than a random pick (RANK-1, RANK-1b); the finding recommends a DFT
      re-rank in PCM on a wide pool until the rank step (RANK-2) lands.
    - AIMNet2 is a closed-shell model, which method `auto` does not check.
    - A functional without dispersion, or a basis without diffuse functions for anions (def2-SVP favours compact
      PFAS-ion conformers by 15 kJ/mol per Å).
    - Ions in the gas phase; salts; undefined stereocentres; a proton on a sulfonamide N.
  - Three presets (Fast screen, Recommended, Careful) with estimated times on this machine.
- **App:** the Review window opens when you press Run (Run anyway starts the build; Build > Review before each run
  turns it off) and from Review... or F6. It has the batch with click-through to the molecules, Apply and Explain
  per finding, and the presets.
- **CLI:** `quantabench-cli review` (build's inputs and options, `--phase gas|water`, `--json`). `build` and
  `grid build` print a short review first; `--no-review` skips it.
- **Methods guide:**
  - New entries for g-xTB, r2SCAN-3c and the -3c composites, basis-set superposition error and gCP, conformer
    ranking, and protonation.
  - "Corrects / Use for / Avoid for" lines on 35 entries.
  - docs/METHODS.md gains the element, charge and spin coverage table (`method_guide.COVERAGE`, with sources).
- **Faster protonation:** the rule table's SMARTS are compiled once and its distance matrix is built only when a
  base sits near an N+. The results are unchanged.

### Conformer ranking benchmark, RANK-1b (2026-11-08)
- docs/VALIDATION.md, "RANK-1b": RANK-1's cheap rankers on Brandon's non-fluorinated handbook molecules (12
  hydrocarbons, 28 polar organics, 8 ions) and a matched control of 20 neutral PFAS. All went through one protocol
  against r2SCAN-3c in the gas phase and in PCM water; RANK-1's 13 PFAS ions are the ion context.
  - GFN2-xTB's weak ranking of neutrals is about polarity, not fluorine: in water, 16 of 28 polar organics and 14 of
    20 PFAS within 4 kJ/mol.
  - Its catastrophic ion failure is fluorine's: 0 of 13 PFAS ions, against about a random pick on non-fluorinated
    ions.
  - g-xTB, AIMNet2 and g-xTB + GFN1-xTB CPCM generalize to non-fluorinated neutrals.
  - r2SCAN-3c agrees with ωB97X-D/def2-TZVP. def2-SVP's lean toward compact conformers also appears without
    fluorine, at half the PFAS anions' size.
- No code change. BACKLOG RANK-2 now picks the rank level by phase: g-xTB + CPCM in water, AIMNet2 in the gas phase.

### Fixes (2026-11-08)
- `tests/test_lanes.py::test_speed_aware_fast_lane_crash_releases_the_slow_lane` failed about one run in three:
  the fast lane crashed the moment it took TFE, sometimes before the slow lane had started, so the slow lane was
  never held back. The crash test hook takes a delay (`QUANTABENCH_TEST_LANE_CRASH=TFE@2`) and the test uses it.
- Run timings on Windows (Python 3.12): the load sampler's stop event was called `_stop`, which hides
  `threading.Thread._stop()`, so stopping it raised and the run row was never closed (no end time, an interrupted
  molecule left as "running"). Renamed.
- `tests/test_sensors.py::test_linux_sysfs_provider` skips on Windows: its fake sysfs needs names like `intel-rapl:0`,
  which Windows forbids.
- A program's CPU time on Windows counts the processes it starts (a job object, as `getrusage` does on POSIX):
  a venv's `python.exe` is a launcher, and its own time was all that was recorded.

### Run timings (2026-11-08)
- **Every batch records its timings in its job table** (`chem/telemetry.py`, SCHED-1 step 1). Per run: versions,
  machine, CPU, cores, RAM, thread budget, lane plan, dynamic threads, engines and their versions, the settings
  that change the cost, and the machine's load every 60 s. Per molecule attempt and stage: lane, threads planned,
  borrowed and given (CREST's `-T`), wall and CPU time (also of CREST, xtb and Psi4), peak memory, queue wait,
  outcome, conformers in and out, and the molecule's size, rotatable bonds, rings, charge and F/O/S/N counts.
  Lanes send their numbers with the result; a lane that dies or is killed leaves a partial row. Always on, about
  0.3 % of a run; it never fails a molecule or a run. Old run folders get the tables on their next run.
- **`quantabench-cli timings [PATHS]`** collects them from run folders and grid parts into one CSV, with a
  summary per machine, stage and engine. **`timings --fit`** refits the CREST cost model (time ~ atoms^p,
  speedup threads^q) per machine and CREST level, and saves it to `<settings>/machines/cost-models/` when there
  are at least 30 molecules over 2 thread widths; the dynamic CREST threads then use that machine's constants.
  docs/ENGINES.md, Run timings.

### Conformer ranking benchmark, RANK-1 (2026-11-08)
- docs/VALIDATION.md, "RANK-1": which cheap method ranks PFAS conformers as DFT does, on 17 ions in water
  (ωB97X-D/def2-SVP PCM, a holdout of 8 included) and the Essential 76 neutrals in the gas phase (Spartan's
  ωB97X-D/6-31G*). A reference check with r2SCAN-3c and ωB97X-D/def2-SVPD finds the def2-SVP reference
  favours compact conformers; g-xTB gas + GFN1-xTB CPCM ΔG_solv is the recommended cheap ranker for ions. No code
  change; the pipeline's rank step is BACKLOG RANK-2.
- Methods guide: GFN2-xTB, ALPB, PCM, GFN1-xTB, AIMNet2, PM7, PM6-D3H4X, GFN-FF, MMFF94s, B3LYP-D3(BJ), r2SCAN,
  HF, def2-SVP and def2-SVPD say what the benchmark found. GFN2-xTB ranks PFAS anions' conformers no better than
  chance and overbinds short anionic O···F contacts. GFN1-xTB's CPCM solvation differences track IEF-PCM's.
  AIMNet2 is the best cheap gas-phase ranker for the neutrals. def2-SVP favours compact anion conformers. The
  entries also give r2SCAN-3c, HF-3c and def2-SVPD costs in Psi4.

### Tests never reach the real settings (2026-11-08)
- A GUI test called `monkeypatch.undo()`, which also undid the per-test settings folder; its window then saved
  on close into the folder `settings_location.json` points at. On the MacBook (2026-11-07 15:10) that overwrote
  the shared settings.json: `output_dir` became a pytest folder and the per-machine engine paths were dropped.
  conftest now points the settings, window state and cache at a session folder before any test runs, so nothing
  in a test run can fall back to the real one; the test uses `MonkeyPatch.context()`. The settings were put back
  (output_dir `~/SyncThing/QuantaBench/Runs`, the MacBook's CREST path); the overwritten file is kept as
  `settings.json.bak-test-overwrite-20261108-011301`.

### Dynamic CREST threads (2026-11-07)
- **A CREST search may use idle lanes' threads** (`dist/threads.py`, `dist/lanes.py`). The parent of a parallel
  run owns the CPU lanes' threads and sets each CREST call's `-T` when it starts. A molecule that would set the
  end of the batch on its own gets whole lanes' worth more; a run with fewer molecules than lanes lends the
  unused lanes' threads, and a run of one molecule gives its search all of them. The threads go back when the
  search ends; refinement and properties stay on the lane's threads. The threads in use never exceed the plan's.
  The log shows each loan ("54950-05-9: CREST with 8 threads (borrowed 4 from idle lanes)").
- The rule was chosen with a batch simulation on the measured CREST times: no change for the Mac's 3 x 4 on the
  20 PFAS or for large batches, the workstation's 11 x 2 on the 20 PFAS 1,244 -> 819 s. On the Mac (GFN-FF gas): the 20 PFAS
  842 s with nothing widened; two large PFAS 585 and 555 s instead of 1,309 and 1,096 s (CREST's sampling is
  part of that).
- On by default. `build --no-dynamic-threads`, Settings > Compute "Dynamic CREST threads"
  (`resources.dynamic_threads`) turn it off; `lanes` says when it applies.

### Methods guide (2026-11-07)
- **What the methods mean** (`chem/method_guide.py`): one entry for every engine (GFN2-xTB once, with how dxtb,
  tblite and the xtb program differ), CREST level, functional, basis set, solvent model and optimizer, plus
  Spartan's B3LYP/6-311+G** (C-PCM), ωB97X-D/6-31G* and PM6, and the concepts behind them (dispersion
  corrections and why plain B3LYP favours extended chains, basis-set names, implicit solvation, single point vs
  optimization, Boltzmann weights, xTB HOMO/LUMO as trend descriptors). Each says what it is, what it is good and
  bad at, the cost (QuantaBench's own timings where there are some), dispersion, solvation and 1-3 references
  (checked against Crossref). 49 entries.
- **GUI:** the pipeline pages show the entry's one-line summary under Method, Solvent (the model the chosen engine
  uses), Optimizer, Search, CREST level, Functional and Basis set, with a "More…" link; the items' tooltips carry
  the summaries. Method keeps its availability and gas-phase warnings. Help > Methods guide... (F1) lists every
  entry by family, with a search box and links between entries.
- **CLI:** `quantabench-cli methods` lists the entries, `methods NAME` shows one (case, hyphens and ω/w do not
  matter: `methods wB97X-D`, `methods gfn2`, `methods 6-31G(d)`; `methods wb97x-d/def2-svp` shows both).
- **docs/METHODS.md** is written from the same data by `scripts/write_methods_doc.py`; a test fails when it is out
  of date. A test also fails when an engine, CREST level, functional or basis set in the GUI has no entry.
- **The DFT conformer test** (docs/VALIDATION.md, VAL-3) is now in the B3LYP, dispersion and GFN2-xTB entries.
  For PFAS ions in water, the missing dispersion in Spartan's B3LYP is a small part of the disagreement with
  GFN2/ALPB; ωB97X-D and B3LYP-D3(BJ) also put Spartan's pick below GFN2's in most ions, and GFN2's ranking is the
  outlier.

### After the merge (2026-11-07)
- **One CDX reader.** `.cdx` files and ChemDraw's clipboard data go through the same converter
  (`chem.interchange.cdx_to_cdxml`), which was checked against files ChemDraw wrote. The file reader's own copy
  expected a 28-byte header before the document object, so it would have failed on real ChemDraw files.
- **The Mac's CREST build is released:** `brandonbtm29/crest` release `qb-v3.0.2-macos1` (the CI tarball,
  unchanged). `scripts/fork-packages.json` points at it, so `install_macos.sh --with-engines` installs it.
  The Accelerate bug is reported to conda-forge (crest-feedstock#22) and on crest-lab/crest#412.

### CREST lanes on Apple Silicon, largest molecules first (2026-11-07)
- **CREST lanes on Apple Silicon** (`dist/lanes.py`, `resources.py`): `--lanes auto` for a CREST run gives
  4 threads per lane, one lane per 4 performance cores (`sysctl hw.perflevel0.physicalcpu`; the physical cores
  when that cannot be read). The M3 Max gets 3 x 4 instead of 6 x 2. On that machine 3 x 4 took 773 s and 6 x 2
  3,108 s for 20 PFAS with GFN-FF in the gas phase. Other machines keep 2-thread lanes on all threads (the workstation:
  11 x 2). `doctor` shows the performance cores ("14 cores (10 performance)").
- **Largest molecules first** (`dist/lanes.py`): parallel runs hand out the largest molecules first (atoms
  with hydrogens), as grid shares already did. A batch no longer ends with one large molecule on 2 threads while
  the other lanes are idle. Molecules that crashed a lane still go last. Results stay in input order.
- **`settings --engine-path NAME=PATH --machine`**: `--machine` with no name means this machine (before, it
  was an error).

### 3D model kit core (UI-7, 2026-11-07)
- **Edit model** (`chem/edit.py`, no GUI yet): an RDKit molecule with 3D coordinates where every change is an
  undoable command. Pick an atom type (an element with its hybridization: C sp3 / sp2 / sp, N, O, P, S, Si,
  H, halogens, =O, =S, ≡N) or a fragment and attach it at a free valence: it goes at its ideal bond length, and
  its open valences get hydrogens. Also replace an atom, delete, bond order, formal charge, make/break bond,
  set distance / angle / dihedral (the smaller side moves; ring bonds are refused), Minimize (MMFF94, UFF
  when MMFF has no parameters, frozen atoms) and a local relax near the last edit. SMILES and MOL blocks in
  and out; `to_input()` hands the molecule to the pipeline.
- **Fragment library** (`chem/fragments.py`): groups, rings (chair cyclohexane), substituents and PFAS
  pieces (CF3, `(CF2)n` and `CnF2n+1` builders, ether O, fluorotelomer CH2CH2, PFCA/PFSA heads). Chains
  start extended (anti).
- Tests build PFOA, PFOS, GenX and 6:2 FTS with kit operations only: the SMILES match, and after Minimize
  every bond is within 0.03 Å of an MMFF94 reference.

### Import from many formats, with Spartan-style import options (UI-4, 2026-11-07)
- **More formats** (`chem/formats.py`, through `inputs.read_file`, so File > Open and `--file` agree): MOL2 (several
  molecules per file), Marvin MRV, ChemDraw CDXML and binary CDX, CML, InChI lists (`.inchi`), CIF of molecular
  crystals (molecules made whole across the cell edges, one entry per unique molecule), Gaussian `.gjf`/`.com` and
  ORCA `.inp` inputs (bonds from the geometry with the file's charge; a radical keeps single bonds; a geometry with
  several molecules is split). SDF V3000 already worked and now has a test. RDKit 2026.09's Python ChemDraw reader
  takes every file as CDXML, so binary CDX is turned into CDXML first (`formats.cdx_to_cdxml`).
- **Open Babel fallback:** another extension is converted to SDF by the user's `obabel` (Settings > Engines, PATH,
  conda environments) in a temporary folder. Open Babel is GPL-2.0: it is only run, never imported or bundled.
  Each molecule records its reader (`meta["qb_reader"]`) and the log says it.
- **The Molecules box** also takes InChI (parsed locally) and InChIKeys (PubChem, like names).
- **Import options** (`chem/import_options.py`, the Import Options dialog of File > Open, Settings > Import,
  `Settings.import_`): convert 2D structures to 3D, grow hydrogens, keep the file's 3D coordinates as the first
  conformers of the build (the pipeline seeds RDKit's conformer search with them), post SD fields and table columns
  to the molecule list and `summary.csv` (numbers parsed), id and name fields, filters (water, HCl and small
  inorganic molecules, counter-ions, largest fragment; metal fragments are left for the build), atom order (read or
  standard), several structures of one constitution as molecules or conformers. What the import removed is in the
  molecule's notes and in `removed_fragments`. The dialog appears when a file has choices; "Don't ask again"
  keeps them.
- **CLI:** `--keep-coords`, `--grow-h/--no-grow-h`, `--convert-2d/--no-convert-2d`, `--filter`, `--label-order`,
  `--same-structures`, `--post-fields`, `--name-field` and `--import-options key=value,...` for `--file` inputs;
  the defaults are the stored choices.
- File > Open hands `.spartan`, `.log` and `.out` files to Import calculation output.
- SD properties keep their text as written ("007" was read as 7).

### Paste from ChemDraw, Copy as SMILES / MOL / CDXML, drag and drop (UI-4, 2026-11-07)
- **Edit > Paste (Ctrl+V)** adds the structures on the clipboard to the Molecules list (`gui.clipboard`). It
  tries ChemDraw's own format (binary CDX: Windows "ChemDraw Interchange Format", macOS
  `com.cambridgesoft.chemdraw.cdx`), then CDXML, an MDL molfile (`chemical/x-mdl-molfile`, Windows "MDLCT"),
  copied files, and text. The log says which format it used. In a text field, Ctrl+V pastes text as before;
  in the Molecules box it adds molecules only for a structure format or several lines of text.
- **Text formats** (`chem.interchange.parse_structure_text`): MOL blocks (V2000, V3000), SD text with several
  records, CDXML, Marvin MRV, else lines of SMILES, names and CAS numbers (`inputs.parse_text`). Parsing runs
  off the GUI thread, since names go to PubChem.
- **Binary CDX** (`parse_cdx_bytes`): RDKit 2026.09's Python wrapper reads CDX only as CDXML, so
  `cdx_to_cdxml` translates the CDX objects that describe molecules (fragments, nodes, bonds, labels,
  nicknames such as CF3) and RDKit's CDXML reader does the chemistry. A newer RDKit that reads CDX bytes is
  used first. Checked on ChemDraw-written files from RDKit's test data (same SMILES and stereo as their
  CDXML). The file header is optional, since clipboard data may lack it.
- **ChemDraw salts:** when a drawing's charged fragments add up to zero (K+ and PFOS-), they become one
  molecule; neutral fragments stay separate molecules.
- **Edit > Copy as SMILES / MOL / CDXML** puts the selected molecules (as entered) on the clipboard: SMILES
  lines, a 2D MOL block (V3000 only when needed; SD text for several) or CDXML. Plain text is always there,
  for ChemDraw's Edit > Paste Special.
- **Drag and drop:** structure files and tables open as with File > Open; calculation outputs and Spartan
  documents go through Import calculation output; a folder opens as a run folder; dropped text is read like
  a paste.
- Needs a hand check: copying from real ChemDraw on Windows and macOS (only Brandon has ChemDraw).

### 2D sketcher: Schrödinger's Sketcher in a Sketch dock (UI-6, 2026-11-07)
- **Sketch dock** (Build > Sketch a molecule..., View > Sketch): Schrödinger's 2D Sketcher (BSD-3-Clause,
  WebAssembly build of release v2026-4) in Qt WebEngine. New, Edit selected, Add to list, Replace selected
  (keeps the id, name and place in the list) and Insert fragment (CF3, (CF2)n, COOH, COO-, SO3H, SO3-, SO2NH2,
  CH2CH2, ether O, phosphate). The drawing goes over as MOL V3000 and is checked with RDKit first
  (`chem/sketch.py`): valence, aromatic rings that cannot be kekulized and query atoms are reported in words.
- **Optional:** `pip install -e ".[editor]"` adds Qt WebEngine (the `PySide6` package). Without it the dock says
  what to install and nothing else changes. `QUANTABENCH_NO_SKETCHER=1` keeps Qt WebEngine from loading.
- **The editor's files are downloaded on first use** (17.5 MB, `sketcher_assets.py`) into the programs folder,
  checked against a pinned sha256, unpacked, with Schrödinger's licence next to them; nothing large is in the
  repository. `quantabench-cli sketcher --install [--from-zip FILE]` fetches them ahead of time or offline;
  `--use DIR` or `QUANTABENCH_SKETCHER_DIR` points at a self-built version. `doctor` shows the state.
- **How the page is served** (`gui/sketcher_web.py`, `gui/sketcher_view.py`): a custom `qb-sketcher://` scheme
  registered before the QApplication (`gui/app.py`), no local server. The view draws with Qt Quick's software
  renderer, because Qt's GPU composition and VTK's OpenGL 3D view spoiled each other under Linux/Mesa
  (`QUANTABENCH_SKETCHER_GPU=1` turns it back on to try).

### CREST on the Mac, loud CREST failures, engine paths per machine (2026-11-06)
- **Why the Mac's CREST failed.** conda-forge's osx-arm64 `crest 3.0.2` links Apple's Accelerate, whose classic
  BLAS returns a double from `sdot` (f2c convention). ANCOPT's Davidson step (19+ atoms) then fails, so every
  initial optimization of 19+ atoms stops ("Initial geometry optimization failed!"). Separately, libgfortran 16
  stops `crest --opt` at ANCOPT's first printout (a format without a comma; Linux too). Details in
  docs/ENGINES.md (CREST) and the fork's `docs/MACOS.md`.
- **The fork's macOS build** (`brandonbtm29/crest`, branch `qb/macos`, workflow `qb-macos`): conda-forge's
  compilers with OpenBLAS instead of Accelerate (`-DBLA_VENDOR=OpenBLAS`), one OpenMP runtime (libomp),
  packaged as a folder that runs from anywhere (`crest-macos-arm64.tar.gz`: `bin/crest` + `lib/`).
- **CREST failures are loud** (`chem/pipeline.py`, `chem/crest.py`, `chem/jobs.py`):
  - each molecule: a note with CREST's own reason ("Initial geometry optimization failed! (exit code 1; job
    files in ...)"), a WARNING log line, and `summary.csv`'s new `conformer_fallback` column;
  - each batch: "WARNING: CREST failed for N of M molecule(s) ..." at the end, the count in `status`, in the
    GUI's run summary and on its status bar;
  - `--crest-fallback fail` (GUI: untick "If CREST fails, use RDKit's conformers") fails those molecules
    instead of building them with RDKit's conformers;
  - a CREST that exits 0 after a stage in which no optimization succeeded ("0 of N structures successfully
    optimized", crest-lab/crest#412) counts as failed;
  - `doctor` and the build log name a CREST linked to Accelerate on macOS.
- **Engine paths per machine** (`engines.machine_paths`, like `dist.machine_lanes`): the shared settings file can
  hold the workstation's `wsl:` CREST and the Mac's own. Settings > Engines saves for this machine only;
  `quantabench-cli settings --engine-path crest=PATH [--machine NAME]` sets it from a script. Older versions drop
  `machine_paths` when they save the settings: update every machine sharing the file first.
- **Saving keeps the other machines' entries** (`settings.save`): the per-machine tables (`engines.machine_paths`,
  `dist.machine_lanes`) are merged with the file as it is now, so a GUI that stayed open for hours (it saves at
  every Run) no longer writes back its old copy of another machine's CREST path or lanes.
- **Proposed install of the Mac build** (not released): `scripts/fork-packages.json` > `macos` > `programs` >
  `crest` (url, sha256, exe). `install_macos.sh --with-engines` downloads it, checks the sha256, unpacks it into
  `~/Library/Application Support/QuantaBench/programs` and sets the Mac's CREST path. The url stays empty
  until a fork release exists.

### Comparing conformer sets: `conformers compare` (2026-11-06)
- **`quantabench-cli conformers compare --a ... --b ... --out DIR`** (`chem/conformer_compare.py`): which
  conformers two programs found for the same molecules. Either side can be Spartan documents, a Spartan import
  (`import --conformers all --table --sdf`) or QuantaBench run folders, so CREST runs compare the same way.
  - Molecules join by constitution (`io_spartan.constitution_key`).
  - Two conformers are the same when their symmetric heavy-atom RMSD is at most 0.5 Å, their backbone and polar-H
    torsions agree within 60° and every stereocentre keeps its configuration. Mirror images count as the same.
  - PFAS symmetry is factored instead of enumerated. Terminal sibling atoms (the F of CF3/CF2, the O of
    SO3-/COO-) are assigned per group after aligning a reduced skeleton, so PFOS (4,608 automorphisms) costs
    1.6 ms per pair. Up to 2,000 automorphisms the full group is enumerated exactly, which equals RDKit's
    `GetBestRMS`.
- **Reports** (`molecules.csv`, `levels.csv`, `levels_summary.csv`, `conformers.csv`, `summary.csv`, `report.md`):
  - how many of A's conformers within 5 and 10 kJ/mol of A's minimum B found, and the reverse;
  - whether the two lowest are the same, with their RMSD and torsion differences;
  - per level: B3LYP, MMFF, QuantaBench's and the common one.
- **Search or ranking** (`--rescore gas,water --relax water`):
  - Every conformer of both sides gets GFN2-xTB single points (tblite, gas and ALPB) and a GFN2 optimization.
    The results are cached in `rescore_cache.jsonl`.
  - An optimization that changes the bonds (a proton moves) is set aside.
  - Each molecule then gets a cause: same best, ranking (B has A's best, or the common level would not prefer
    it), or search (B missed a conformer that its own level puts lower).
  - The dipoles of each side's lowest conformer split the dipole gap into method and conformer.
- **C3A/C3B water ions of the 2026-11-06 validation** (61; `Runs/conformers-compare-2026-11-06`):
  - Only 6 of the 61 lowest conformers are the same. QuantaBench has Spartan's lowest (B3LYP/C-PCM over its
    DFT_Top5) for 10.
  - The conformer explains 88 % of the 4.35 D dipole gap. GFN2/ALPB at Spartan's lowest geometry is 0.52 D from
    B3LYP; QuantaBench's own lowest is 4.35 D away.
  - Cause of the 55 differences: ranking 38, search 16, one tautomerizes at GFN2. GFN2 ranks Spartan's B3LYP-lowest
    11th of about 33 (median).
  - QuantaBench's search is still short at its own level: in 49 molecules Spartan's MMFF pool holds a conformer
    that GFN2 puts lower, on average 14.8 kJ/mol below QuantaBench's lowest.
  - That conformer has an even lower dipole: 6.2 D MAE from Spartan. A better GFN2 search alone would widen the
    gap, not close it.
- **Essential 76 in the gas phase** (63; Spartan's Est. DFT conformers against a new QuantaBench gas run):
  - 8 of the 63 lowest conformers are the same. Cause: search 35, ranking 20.
  - QuantaBench's lowest is 6.2 kJ/mol above GFN2's lowest of both sets (mean).
  - The 1.28 D dipole gap is 37 % conformer; the rest is the method (GFN2 is +0.76 D above ωB97X-D).
  - Spartan's TFA and PFPrA documents hold one anti-acid conformer each, 17-19 kJ/mol above syn at GFN2.
- `io_spartan.constitution_key` and `perceived_bonds`; `structure_key` uses them.

### Work sharing between machines in grid builds (2026-11-06)
- **A machine that finishes early takes the others' unstarted molecules.** While `grid build` follows a
  grid, it measures each machine's rate and moves molecules a busy machine has not started to an idle one.
  It moves only when the busy machine's part ends at least 60 s sooner, after a 30 s start-up charge.
  - The busy batch hands them over between molecules, from the end of its queue, and marks them `moved` in
    its job table, so no molecule runs twice. The idle machine runs them as a new share of the grid
    (`parent`, `ids` in `grid.json`).
  - On by default; `--no-share-work` keeps the split as it is. New worker endpoint:
    `POST /v1/jobs/<id>/release`.
  - In the 2026-11-05 water run, the MacBook had been idle for 8 of 21 minutes.
- **Largest molecules first:** each share's list is sorted by size before it is submitted.
- `jobs.Handoff` and the `moved` status: `RunStatus.total` leaves moved molecules out, and a resume does not
  run them.
- **Fix:** the hardware probe (`resources.detect_isolated`) ignored a cancel when its child process finished
  within the first 0.25 s poll. This made CI red on Linux and Windows.

### macOS: first full test run on the MacBook (2026-11-06)
- **Spectra panel under NumPy 2.** Selecting a mode passed a `numpy.bool` to Qt (`marker.setVisible(f > 0)`),
  which PySide6 refuses with NumPy 2 ("'numpy.bool' object cannot be interpreted as an integer"): every mode
  selection raised, so the info line stayed empty and no mode could be selected or animated. The workstation's NumPy 1.26
  hid it. A new test needs no cclib, so the core CI install runs it.
- **GUI tests run on macOS.** They were skipped wherever `$DISPLAY` was unset, which on a Mac is always: CI's
  macOS job and the MacBook never ran one. `conftest.HAS_DISPLAY` counts Windows and macOS as having a display.
- **CI on `macos-15`.** GitHub no longer starts `macos-14` jobs ("The configuration 'macos-14-arm64-us-default'
  is not supported"); every macOS job since 2026-11-05 20:24 UTC was cancelled in 2 s.
- **`detect_isolated(cancel=...)` with the event already set** returns None at once. Without torch (CI's core
  install) the child finished inside the first 0.25 s wait and its report came back instead, which failed
  `test_detect_isolated_runs_in_a_child_and_can_be_cancelled` on Ubuntu and Windows since 2026-11-05.
- **LAMMPS on macOS:** the `md` extra installs `lammps[mpi]` there. PyPI's macOS wheel links MPICH's
  `libmpi.12.dylib` without shipping it, so running LAMMPS failed with "Library not loaded"; the `mpi` extra
  brings PyPI's `mpich` wheel into the venv's `lib/`, where liblammps looks for it.
- **Conda environments outside `~/miniforge3`:** external programs are also found in Homebrew's Miniforge cask
  (which `install_macos.sh` uses when it finds it) and in any environment listed in `~/.conda/environments.txt`.
- `test_machine_name` no longer depends on the Mac it runs on (the Bonjour name came first there).

### Energies in kJ/mol: Settings > Display (2026-11-06)
- **The GUI shows energies in kJ/mol by default**, as Brandon's Spartan does. **Settings > Display** (Spartan's
  Preferences > Document) sets:
  - **Energies**: totals, such as a conformer's E, the best energy in the molecule list, the QM energy, and H and G.
  - **Relative energies**: ΔE of conformers, the energy window, ZPE, H − E, G − E, and the electrostatic
    potential on surfaces. Entropy follows it: J/(mol·K) with kJ/mol.
  - Units: kJ/mol, kcal/mol, eV or hartree.
  - **Significant digits**: Automatic keeps the precision QuantaBench showed before, converted (0.01 kcal/mol
    becomes 0.01 kJ/mol). A number sets that many significant digits.
  - **Number style**: Automatic, Decimal or Scientific.
- Where it applies: the conformer table (ΔE and E headers and values), the molecule list's E column, the
  molecule's info line and the Properties page's thermochemistry, the energy window on the Conformer search page
  and in Settings > Build defaults, and the Surfaces panel's colour range, legend and ESP descriptors (σ² in
  (kJ/mol)²). Orbital energies (the HOMO-LUMO gap) stay in eV. The Properties page's list of descriptor
  columns keeps the column names, whose units are in the name (`esp_min_kcal`).
- **Display only.** `settings.display` is not a science setting, and grid workers never see it. CSV, JSON and SDF
  files keep their columns and units (`rel_kcal`, `best_energy_eV`, `esp_min_kcal`, `zpe_kcal`).
  - The energy window is still stored in kcal/mol (`energy_window_kcal`). Its box shows the display unit and gives
    back exactly the stored value until it is edited, so 6 kcal/mol shown as 25.10 kJ/mol is still 6.0, and a
    resumed run never sees a changed setting.
  - The surface colour range works the same way: the colours do not change with the unit.
- New `quantabench.units`: conversion factors (the computations' own: 23.060548 kcal/mol per eV,
  27.211386245988 eV per hartree, 4.184 kJ per kcal) and formatting. New `gui.energy_widgets.EnergySpinBox`.

### Update: package upgrades, and fork packages that arrive with a pull (2026-11-06)
- **`quantabench-cli update --upgrade-packages`** (Help > Check for updates: "Also upgrade the installed
  packages", or "Upgrade packages..." when there is nothing to pull) also upgrades what is installed. Until
  now an update reinstalled only when `pyproject.toml` changed, and pip left every package that still fit at
  its version.
  - It runs `pip install -e ".[<installed extras>]" <fork packages> --upgrade --upgrade-strategy eager`
    (`--upgrade-strategy only-if-needed` for the narrow one), with PyTorch pinned to the installed build.
  - The result lists what pip changed (`pip list` before and after). The app shows it and asks before it
    restarts.
  - Windows: if a file in use blocks pip, the message says to close the app and rerun from a terminal.
  - macOS: tblite's `libomp.dylib` is linked to PyTorch's again afterwards, as the installer does.
- **`scripts/fork-packages.json`** holds the packages the installers add on top of `pyproject.toml`, per
  platform. On Windows these are the dxtb fork (`qb-v0.4.0.post1`), tad-libcint 0.4 and tblite from the
  fork's `qb-v0.8.0-win1` release. On macOS, the dxtb fork, tad-libcint 0.4 and `--only-binary tblite`. On
  Linux, `tad-libcint<0.4`.
  - `install_windows.ps1`, `install_macos.sh` and `install_linux.sh` read the file instead of their own
    copies. Their pip lines and install stamps are unchanged, so nothing reinstalls because of this.
  - `update` reinstalls when this platform's entry changes in a pull. A package from a git tag or a release
    page whose entry changed is then reinstalled with `--force-reinstall --no-deps`: a new build keeps its
    version number (the coming OpenBLAS tblite, `qb-v0.8.0-win2`, PERF-2).
  - Every reinstall and upgrade keeps the fork packages on pip's command line, so a dependency change or an
    upgrade never swaps the dxtb fork for PyPI's dxtb. Without a readable file, `--upgrade-packages` stops.
- **Workers** keep running the code they started with; docs/WORKERS.md now says to restart them after an
  update. Options for updating them automatically are in BACKLOG UPD-1.

### Spartan's Essential 76 PFAS and the QM stage (VAL-2, 2026-11-06)
- **QuantaBench's Psi4 stage reproduces Spartan's ωB97X-D/6-31G*.** At Spartan's own geometries (TFA, PFPrA,
  triflic acid, PFHpA) the total energies agree to 5e-5 Eh with exact integrals and to 4e-4 Eh with the default
  density fitting. The dipoles agree to 0.001 D, with the same vector. Spartan's 6-31G* uses Cartesian d
  functions, like Psi4's.
- **Spartan import:**
  - The documents a multi-step conformer search writes its conformers to label them `Molecule1`,
    `Molecule41`, ... These labels are now resolved by structure like `M0003`. The Essential 76 set now gives
    76 wide rows, not 847.
  - Est. Density Functional single points (`SOPT DLXD2XV`) give their ωB97X-D/6-31G* SCF dipole (`QM_DIPOLE`)
    as `dipole_debye`, with the SCF's level in `qm_dipole_level`.
  - A level's best row is the one with the lowest `POSTENERGY`, the energy Spartan ranks conformers by.
  - `validate` pairs `qm_dipole_debye` with that level.
- **QM stage robustness:**
  - A failed free-atom SCF (MBIS volume ratios) no longer leaves its scratch files to the next SCF. One left
    the polarizability failing and Psi4 hanging at exit.
  - `run_driver` stops a driver that is still running 60 s after writing its result, and uses the result.

### Areas and volumes: a SASA bug fixed, Spartan's radii as an option (2026-11-06)
- **`sasa_A2` was wrong for every non-protein molecule.** It passed the radii of FreeSASA's ProtOr classifier,
  and those are 0 for any atom outside a protein residue, so the value was the union of bare 1.4 Å probe
  spheres on the atom centres. It is now the solvent-accessible area: Bondi radii plus a 1.4 Å probe. Columns
  from older runs keep the old value.
- **New columns:**
  - `vdw_area_A2` and `vdw_volume_A3`: the union of van der Waals spheres, with the run's radii set (Bondi by
    default).
  - `cpk_area_A2` and `cpk_volume_A3`: the same, with Spartan's radii table. Spartan's CPKVOLUME is reproduced
    to 0.1 % and CPKAREA to 0.5 % on the C3A B3LYP documents, at about 5 ms per conformer. `validate` compares
    them directly with Spartan's CPK values.

  Spartan's carbon radius is 1.92 Å against Bondi's 1.70, which is why its volumes ran about 7 % above
  QuantaBench's.
- **Settings `surfaces`:** the radii set (`bondi` or `spartan`), per-element overrides as in Spartan's
  editable table, and the SASA probe radius. Spartan's "accessible area" uses 1.0 Å. These reach
  `BuildConfig.radii_set`, `radii_overrides` and `sasa_probe_A`.
  - In the GUI: **Settings > Surfaces & radii**. It has the radii set, the SASA probe, and a 111-element table:
    Bondi, Spartan, and your value, with a search box and Reset selected / Reset all.
  - They are science settings. A resumed run keeps the values it started with, and a grid sends them to every
    worker, so all machines compute the same columns.
- **Version 0.3.0.dev3.** A run started before it is not resumed without `--force`, whatever its method,
  because its `sasa_A2` column would mix the old value with the corrected one.
- **ESP surfaces** gain `esp_polar_area_75_A2`, `esp_polar_area_100_A2` and `esp_polar_area_125_A2`: the area
  where |V| exceeds 75, 100 or 125 kJ/mol, as Spartan's polar areas.

### Dipoles from the validation run (300 molecules, gas and water, 2026-11-05)
- **Spartan ion dipoles are now about the centre of mass.** Spartan writes an ion's `DIPOLE_VEC` about the
  origin of the document's coordinates (its GUI hides the value, since it depends on where the molecule sits).
  The import now moves it to the centre of mass, QuantaBench's convention for ions, and keeps Spartan's own value
  in `spartan_dipole_origin_debye`. On the C3A B3LYP/C-PCM anions, 30 % moved by more than 1 D and some by up
  to 10.5 D. `validate` states the convention and warns when a wide table was imported before this change.
- **tblite conformers carry the real GFN2 dipole.** Each refined conformer used to store a Mulliken
  point-charge dipole; it now stores tblite's electronic dipole, moved to the centre of mass. The calculator
  already computes it, so this costs nothing. `dipole_debye_best` now equals the properties step's value, and
  `dipole_debye_boltz` averages real dipoles.
- What the validation showed for water (58 molecules, all ions):
  - At Spartan's own geometries, GFN2/ALPB reproduces B3LYP/C-PCM dipoles to within 0.41 D for anions
    (r 0.997) and 1.9 D for cations.
  - The remaining 4.2 D gap between QuantaBench and Spartan comes from the conformer each program picks.
    An ion's dipole about its centre of mass grows with the distance between the charge and the centre of mass.
- **Windows: xtb dipoles and gaps were silently charge-only.** xtb 6.7.1 writes its "program call" with raw
  backslashes, so `xtbout.json` was not valid JSON on Windows. Water came out at 1.6 D instead of 2.29 D. The
  file is now read anyway.
- **PubChem: `component_of_mixture`.** A CAS RN whose PubChem record has several components (a mixture, or a
  salt with an organic counter-ion) no longer counts as `different_structure` when QuantaBench's structure is
  one of the components. The note names the other components and flags when QuantaBench kept a smaller one than
  the largest. The 50-molecule trial found one such case: a dipropylammonium salt of HFPO-DA kept as the amine.
  The empty-cache line of `pubchem enrich` no longer says "cache: none".
- **Windows: short per-molecule time limits now trip.** They are timed with `perf_counter`, because
  `time.monotonic` ticks only every ~16 ms on Python 3.12.

### PubChem: identifiers, a structure check by CAS RN, and experimental values (surface tension groundwork, 2026-11-05)
- **`quantabench-cli pubchem enrich LIST --out enriched.csv`** looks every molecule of a CSV/Excel table, SD
  file or run folder up in PubChem. It finds the CID by CAS RN (cross-checked with the CIDs' registry
  numbers), InChIKey, SMILES or name, and writes `pubchem_*` columns:
  - the CID(s), title and CAS RNs (check digit verified);
  - formula, weights, SMILES and connectivity SMILES (PubChem's 2025 names; the old ones are still read),
    InChI(Key);
  - XLogP, TPSA, complexity, H-bond counts and charge.
- **`--validate`** says whether QuantaBench's structure is PubChem's for that CAS RN: `match`,
  `stereo_differs`, `charge_or_protonation_differs`, `different_structure`, `cas_not_in_pubchem` or
  `ambiguous_cas`.
- **`--experimental`** adds PubChem's experimental values (PUG View). Surface tension, density, mp, bp, vapor
  pressure, viscosity, solubility, logP, pKa and more each become a record:
  - the raw text, the parsed value and unit, and the value in mN/m (or g/cm3, °C, Pa, ...);
  - the temperature, the source and the reference;
  - for liquid properties, a condition class (`pure_liquid`, `aqueous_solution`, `unknown`) from the text, the
    reference and the melting point.

  `--records` writes them in long form. PFOA's "15.2 dynes/cm" (HSDB, from a review of fluorinated
  surfactants; PFOA melts at 54 °C) is flagged as probably an aqueous value at the CMC, not the pure liquid's.
- Within PubChem's usage policy:
  - at most 5 requests/s and 400/min, slower when its `X-Throttling-Control` header turns Yellow or Red;
  - 503/504 retried with backoff;
  - a `QuantaBench/<version>` User-Agent with the repository URL.

  Every answer is cached on disk (SQLite), so a 14,000-molecule pull resumes after an interruption and
  `--offline` reruns it without the network.
- `pubchem lookup ID` prints one compound. Name lookups in the GUI and CLI use the same rate-limited, cached
  client.
- docs/SURFACE_TENSION.md surveys sources of surface tension and lays out the modeling plan (QSAR-3):
  - which sources hold pure-liquid and which aqueous γ_CMC values;
  - the parachor and QuantaBench-descriptor baselines;
  - splits by cohort and class, and the applicability domain.

### macOS: one machine name (MacBook, 2026-11-05)
- On a Mac the hostname follows the network (on Tailscale it became `Bench-MBP.tail....ts.net`), so the MacBook
  appeared in the registry as both `bench-mac` and `bench-mbp`. Machine names on macOS now come from
  the Bonjour name in System Settings (`scutil --get LocalHostName`).

### Spartan import: no more hangs in bond perception (full re-import, 2026-11-05)
- The re-import of all 1,067 documents stalled on one molecule: a tetrasodium dye whose four Na+ Spartan drew at one
  point, where RDKit's bond-order search never finishes (and its Hueckel mode crashes). Overlapping atoms (< 0.5 Å)
  now give no perceived bonds (no structure key, with the reason), and molecules with more than three P/S/As/Se atoms
  or over 150 atoms get connectivity only instead of the search. The stalled document now reads in 1.5 s.

### macOS: tblite and PyTorch share one OpenMP runtime (MacBook, 2026-11-05)
- tblite's macOS wheel and PyTorch each bundle `libomp.dylib`; a run that loaded both aborted with "OMP: Error #15"
  (the Mac's benchmark stopped at tblite-gfn2). `install_macos.sh` now links tblite's copy to PyTorch's on every run,
  and where both copies are still present tblite reports itself unavailable with the fix instead of aborting.
  Energies are unchanged (GFN2-xTB water identical to 1e-12 Eh with either runtime).

### Gas and water phases, paired per molecule (PFAS QSAR run, 2026-11-05)
- **`build --phases gas,water`** (any list of solvents; `gas` = none) runs the same input once per phase into
  sibling run folders, `RUN/gas` and `RUN/water`: normal resumable runs with their own job tables, so
  `--resume`, `--retry-failed`, lanes, chunks and `grid build --solvent` work per phase. Then it writes
  `RUN/paired.csv`. `build --phases ... --resume RUN` continues every phase and starts a missing one from a
  sibling's inputs and settings.
- **`quantabench-cli pair RUN/gas RUN/water [...] --out paired.csv`** rebuilds the paired table from finished or
  unfinished runs (read from their job tables), joining by molecule id and input InChIKey, never by row order:
  the identity columns once, `pair_status`/`pair_notes`, `dG_solv_kcal` (E_water − E_gas, each phase's best
  conformer at its own geometry), `dG_solv_G_kcal` (from G when both ran frequencies), `dG_solv_vertical_kcal`
  (fixed geometry), then `gas_<col>`, `water_<col>`, `delta_<col>`. The definition (ALPB's energy already holds
  the solvation free energy; 1 mol/L → 1 mol/L state) is in docs/ENGINES.md, "Phases".
- **The water phase is solvated in every step that can be.** Before, a `tblite-gfn2` run in water refined,
  computed its dipole/HOMO/LUMO and its frequencies in ALPB, but its polarizability was computed in the gas
  phase on purpose, and the GFN1-xTB `xtb_*` properties (charges, dipole, polarizability) came from dxtb in the
  gas phase without a word. Now the engine's polarizability is the finite-field response in ALPB (verified
  against −d²E/dF² to 1e-4 Å³), and in a solvent the `xtb_*` properties come from tblite's GFN1-xTB with the
  same solvation (dxtb and tblite agree to 5e-5 e in the gas phase). New: `tblite_gfn2_gsolv_kcal`,
  `tblite_gfn2_solvation`.
- summary.csv records `phase`, `solvent`, `solvation_model` and **`phase_notes`**: per step where it ran
  (`conformers: gas (MMFF94s has no implicit solvent ...); refine: ALPB(water); properties: ALPB(water);
  xtb_properties: ALPB(water), tblite GFN1-xTB; frequencies: ALPB(water)`) or why a step fell back to the gas
  phase.
- **Structure keys**: every summary.csv and descriptors.csv row has `inchikey` and `canonical_smiles` of the
  computed species and `input_inchikey` of the record as drawn, for joining to other tables (Spartan) by
  structure. Empty, with a note, when InChI cannot represent the species.
- **Metal counter-ions**: bondless Al³⁺, Zn²⁺, Fe²⁺/³⁺ and Cu²⁺ cations next to an organic ion are stripped like
  Na⁺/K⁺/Ca²⁺/Mg²⁺/Ba²⁺/Sr²⁺ and listed in `removed_fragments` (fosetyl-Al: one ethyl phosphonate anion). A metal
  next to neutral ligands (CO, phosphines, a corrin) or carbanions (Cp⁻, CN⁻) still fails as a metal complex;
  covalently drawn organometallics (Sn, Hg) stay whole.
- **pH 7 rules**: two basic sites within three bonds get one proton (piperazine, 1,2-diamines and guanidine were
  dications); 1,3-diamines keep two.
- **`--id-col CAS_RN` on SD files**: a record without the property takes its title as the id (it took DTXSID/ID
  first), with a note in the molecule's notes.
- Version 0.3.0.dev2. A solvent run (other than MMFF) started with an earlier version is not resumed silently: its
  gas-phase `xtb_*` and tblite polarizability columns would mix with solvated ones (`--force` continues anyway).

### Validation against Spartan: structure keys, `sample`, `validate` (VAL-1, 2026-11-05)
- **The Spartan tables carry structure keys QuantaBench can match**: `inchikey` and `canonical_smiles` of the
  structure as Spartan drew it (its bonds and bond orders, formal charges from each atom's bond-order sum, R/S
  and E/Z from the geometry), made by the same function as QuantaBench's species (`chem.validate.
  species_keys`). Ions no longer depend on rdDetermineBonds: a carboxylate, sulfonate or quaternary ammonium
  is keyed as drawn, and `to_mol` uses Spartan's bonds for them too.
- **`charge_check`**: `mismatch` when Spartan calculated another charge than the structure it drew
  (`structure_charge`); in the staged C3A sample, 12 of 47 ions (cations calculated as -1, phosphate dianions
  as -1). Those rows join but give no values in a validation.
- **Ambiguous structures get a wide row**: one per structure, `label_resolved` empty, `label_source` =
  ambiguous, `cas_candidates` = the CAS numbers it could be. `import` prints how many.
- `spartan_solvent` is QuantaBench's solvent name (`WASSER` -> `water`); `spartan_solvent_raw` and the level
  text keep Spartan's keyword.
- **`quantabench-cli sample`**: a reproducible validation set from the wide table, stratified by cohort (the
  document prefix, `C1A_`, ...) and charge class, with filters for Spartan values (PM6 / DFT-water), elements
  (AIMNet2's by default), charge classes and size; DFT-water molecules first within a stratum; writes SMILES +
  id + cohort for `build --file` and a design JSON.
- **`quantabench-cli validate`**: compares run folders, merged tables or the paired gas/water table with the
  wide table: joins by InChIKey, canonical SMILES and the stereo-free InChIKey with a CAS cross-check; gas vs
  PM6, ALPB water vs DFT in C-PCM water, solvation shifts (flagged: mixed levels); dipole, HOMO/LUMO/gap,
  polarizability, area/volume and charge extrema (correlation only where the quantities differ); N, MAE,
  RMSE, mean signed error, Pearson r, Spearman ρ, a linear fit and outliers, overall and per cohort and
  charge class. Writes `validation.csv`, `join.csv`, `summary.csv`, `report.md` and parity plots (new optional
  extra `quantabench[validate]` = matplotlib). See docs/VALIDATION.md.

### Runtime guards for the 14,223-molecule split (QSAR-2, SCALE-1 follow-ups, 2026-11-05)
- **Memory guard for the frequencies stage.** dxtb's analytic Hessian is the largest memory consumer of a
  molecule (measured: atoms x nao², 0.26-1.2 GB for 5-14 atoms, more than 6 GB for the PFOA anion). Over the
  lane's budget it now becomes central finite differences of the analytic forces (the memory of one energy +
  forces, about the same time on one thread); finite differences that do not fit skip the frequencies, and dxtb
  dipole derivatives that do not fit skip the IR intensities, each with a note. Measurements and the rule are
  in docs/ENGINES.md and `chem/memory_guard.py` (`frequencies_plan`).
- **Time limit for the conformer embedding.** RDKit ETKDG has no checkpoint, so a 90-heavy-atom peptide or a
  metal complex could embed for minutes past the per-molecule limit in one process. The embedding now gets a
  quarter of `resources.molecule_timeout_s` (450 s of the default 1800 s): one conformer is timed first, fewer
  are asked for when they would not fit, and RDKit's `EmbedParameters.timeout` is the hard stop. A note says
  when the embedding ran out of time and with how many conformers.
- **`lanes auto` prefers the faster device.** A GPU lane is planned only where this machine's benchmark says
  the GPU is the faster lane (`<method>@<gpu>` beats `<method>@cpu`): the MacBook gets CPU lanes only for
  AIMNet2 (6,387/h CPU vs 2,978/h MPS), the workstation keeps its GPU lane. The reason gives the numbers, or says there is no
  benchmark (then the GPU lane as before).
- **Benchmarks in water, and a mixed benchmark set.** `machines --bench M --solvent water` records
  `M+water@<device>`, never mixed with gas-phase keys; methods without a water model (and runs that fell back to
  gas phase) give no water number. `--bench-set mixed` adds neutral baseline organics and cholesterol to the
  five PFAS anions; the set and the solvent are recorded with each number. Speed-aware lanes, `lanes auto`,
  `grid build --weights auto` and `build --chunk-weights auto` read the keys of the run's solvent.
- **Settings > Compute** has "Memory per lane" (`resources.memory_budget_gb`; 0 = auto, Off = no guard) and
  "Time limit per molecule" (`resources.molecule_timeout_s`; Off = none).

### Apple GPU: AIMNet2 on MPS (first run on the MacBook, 2026-11-05)
- AIMNet2's Warp-free path failed on the Apple GPU with "Undefined type Double": `t.to("cpu", torch.float64)` casts on
  the device before the copy, and MPS has no float64. Tensors now move to the CPU first and are cast there (and the
  batched optimizer casts on the CPU side when bringing energies to the GPU). A test keeps the pattern out.
- The benchmark no longer "times" dxtb on a GPU where QuantaBench keeps dxtb on the CPU (MPS, AMD's Windows wheel):
  it records why instead of a fell-back-to-CPU error.

### Spartan QSAR documents: macOS streams, levels of theory, CAS join, wide table (IMPORT-2, 2026-11-05)
- **Documents saved by Spartan for macOS are read.** They hold `Input`, `PropertyArchive`, ... uncompressed
  where Spartan for Windows writes `Input.gz`, ...; all of those molecules (the PM6 and conformer documents
  of the PFAS QSAR project among them) were skipped as "no Input.gz". A molecule that still cannot be read is
  counted under a named reason, which the CLI prints.
- Every row carries its **level of theory** (`spartan_version`, `spartan_task`, `spartan_method`,
  `spartan_basis`, `spartan_solvent`) and `spartan_status` (completed, or failed with Spartan's message).
- **QSAR properties of PM6/DFT jobs** take QuantaBench columns where quantity and unit match: `homo_ev`,
  `lumo_ev`, `gap_ev` (from hartree), `dipole_debye`, `zpe_kcal`, `h_corr_kcal`, `g_corr_kcal`,
  `entropy_cal_molK`. The rest (CPK area/volume, ESP areas, Spartan's estimated polarizability, ...) stays
  `spartan_*` with its unit documented.
- **Labels are resolved**: rows labelled `M0003`/`M0001[2]` by Spartan are joined by structure to the CAS
  label of their base document (`C1B_P5_*.spartan` -> `C1B_P5.spartan`): `label_resolved`, `label_source`
  (input, structure, ambiguous, unresolved), `label_note`, `structure_key`. Ambiguous structures are never
  guessed.
- **`import --wide qsar.csv`**: one row per label, each level's best result as prefixed columns (`conf_*`,
  `pm6_*`, `dft_*`, ...), prefixes from the method and task.
- Faster on large documents: stream lookups no longer scan the document's directory each time (olefile's
  lookup is linear in the molecules of a document).

### Batches survive molecules that blow up memory or run forever (QSAR-2, 2026-11-05)
- **Memory guard for dxtb** (`chem/memory_guard.py`). dxtb's full-mode autograd keeps every SCF iteration, so
  memory grows as iterations x nao². The GFN1 polarizability took 1.5 GB for deca-alanine and for the C20 PFCA
  anion, and more than 1.9 GB for a dication. Before each dxtb step the pipeline estimates its memory from the
  basis size, charge and spin (a rule fitted to measurements, see docs/ENGINES.md) and compares it with the
  budget of the lane: by default the available memory divided by the lanes, at least 1.5 GB, set with
  `resources.memory_budget_gb` or `build --memory-budget GB`, < 0 = off. Over the budget:
  - the xTB polarizability comes from **tblite**'s GFN1-xTB finite field, the same quantity (39.1012 vs
    39.1009 Å³ for Ala10) at ~1/40 of the memory, with a note and `xtb_polarizability_method`;
  - without tblite, the polarizability is skipped with a note (or the whole properties step, if even the
    charges do not fit); the molecule stays ok;
  - dxtb refinement: batched runs use smaller batches. A molecule where not even one conformer fits fails with
    `MemoryGuardError: ... estimated X GB ...`, and `auto` tries its next engine instead.
- **Per-molecule time limit:** `resources.molecule_timeout_s`, `build --molecule-timeout S`, default 1800 s,
  0 = off. A lane still on one molecule after the limit is killed and restarted. In one process the molecule
  stops at its next checkpoint (best effort). Either way the molecule is recorded failed with
  `time limit (1800 s) in <stage>`. This is not a crash: it is not retried in the run, and `--retry-failed`
  redoes it. The GUI batch gets both settings from settings.json.

### Fixed: the GUI reset the Pipeline settings at start-up (2026-11-05)
- Opening the window copied the Pipeline widgets into the settings before they had been filled from them (the
  Machines dock asks for the current configuration while it is built), so pH, protonation, conformer count,
  temperature, steps and seed took their minimums (pH 0, 1 conformer, 1 K), and closing the window saved them.
  CLI runs were not affected. If you closed the GUI since the Machines dock arrived, check Settings and the
  Pipeline values once.

### Windows: non-ASCII names (stress sample on the workstation, 2026-11-05)
- XYZ, extXYZ and LAMMPS files are written as UTF-8 on every OS: on Windows a molecule named "β-..." failed its
  export (ASE opened the file in cp1252).
- Molecule ids (folder and file names) spell Greek letters out (β-Tocopherol -> `beta-Tocopherol`), drop accents
  and never start with "-".

### Research inputs: salts, metals, charges, spin (stress sample, 2026-11-05)
From a 325-molecule stratified sample of the PFAS QSAR set (PFAS and baseline cohorts: salts,
organometallics, ions from -5 to +2, up to 157 heavy atoms), run through MMFF, GFN2-xTB (tblite), GFN1-xTB
(dxtb), AIMNet2 and `auto`:
- **No metal is dropped silently.** Keeping the largest fragment of a complex drawn as ions computed CO for
  metal carbonyls, a bare corrin for cobalamins and cyclopentadiene for ferrocene; those records now fail
  with `metal complex: ... would remove Co (...)` and the batch goes on. Alkali/alkaline-earth ions are
  counter-ions as before.
- **Organometallics are computed whole.** Only bonds to group 1/2 metals are disconnected; RDKit's default
  also split Hg-O and Sn-O, so R-Hg-OAc became R-Hg+ (charge +1) and bis(trialkyltin) oxides half a molecule.
- **What standardization did is in the notes and `summary.csv`:** new columns `input_charge` (as drawn),
  `multiplicity`, `removed_fragments` and `forcefield`; notes such as `removed 2 x [Br-]` and
  `charge +0 as drawn, -1 computed (counter-ions removed, then neutralized and protonated for pH 7)`.
- **Spin**: drawn radicals give the high-spin multiplicity (it was always 1), an odd electron count a
  doublet, with a note; an impossible explicit multiplicity fails the molecule.
- **`auto` says why** it passed an engine over ("AIMNet2 ... has no parameters for Sn; using GFN2-xTB").
- **MMFF94s -> UFF** is noted (the energies of method `mmff` are then UFF's; descriptor `method` = UFF). With
  no force field at all (e.g. Cr(III) complexes) method `mmff` fails instead of reporting 0 eV.
- **Cyclopentanes embed again**: RDKit 2026.09's ETKDG small-ring torsions abort plain cyclopentanes
  (cyclopentane, cyclopentanol, cis-1,2-cyclopentanediol) with "Invariant Violation: bad direction in
  linearSearch" for every seed; the embedding is repeated without small-ring torsions, with a note.
- R groups, `*` and molfile atom lists fail with "not a definite structure" (ETKDG aborted with an RDKit
  invariant violation and a C++ stack trace in the log).
- GFN1-xTB polarizabilities that cannot be physical (4x10^5 Å³ for a gas-phase phosphate dianion) are
  discarded with a note.
- **SD files**: unreadable records are reported (record number, title, RDKit's reason) instead of vanishing;
  `--id-col` works for SD properties (e.g. `--id-col CAS_RN`); repeated titles get `_2`; RDKit's
  per-record hydrogen warnings and UFFTYPER messages no longer flood the log.
- An AIMNet2 model that cannot be loaded (weights not downloadable offline) fails the next molecules at once
  with the reason and "--retry-failed", instead of retrying the download for every molecule of a batch.
- The "Warp CUDA warning: Could not find or load the NVIDIA CUDA driver" line every aimnet lane printed on
  AMD/CPU machines is filtered (other Warp output passes through).

### The GUI at 14,000 molecules (SCALE-1, 2026-11-05)
- **The Molecules dock is a virtualized table** (`gui.molecule_list`): one light row per molecule (input
  order, status, id, conformers, best energy, name, method, formula) instead of a list item plus the full
  result in memory. Sort by any column; search id, name, SMILES or formula; filter built / failed / not
  built. Only the selected molecule and the last 12 viewed keep their full result; the others are read from
  their folder when selected, off the GUI thread (a few ms). A batch's finished molecules update their row
  instead of keeping their result (a 400-molecule MMFF batch: +8 MB; the rest is a backlog follow-up).
- **File > Open run folder...** lists a run folder, finished or partial, from its job table (or the
  summary.csv of a plain batch). A synthetic 14,000-molecule folder opens in 0.6 s (first molecule shown
  at 1.0 s) and adds 31 MB to the window's memory.
- **Build > Resume run folder** continues the opened (or last) run folder's unfinished molecules with its
  stored science settings: the 0.2 item "resume a run folder from the GUI".
- New read helpers: `export.read_molecule` (a molecule's folder back into a `MoleculeResult`, every
  conformer from the SDF), `jobs.molecule_rows`, `jobs.load_result`, `jobs.load_inputs`, `jobs.stored_config`.

### GUI start-up memory and selection speed (SCALE-1 follow-ups, 2026-11-05)
- **The window no longer imports torch, dxtb or tad-libcint** (~500 MB) to label engines and GPUs. Menus and
  labels use `engines.available(key, quick=True)` / `libcint_status(check_import=False)`: installed versions
  and files only (`libcint_status_from_versions`). The GPU list and the full libcint check run in a child
  Python process after the window shows (`resources.detect_isolated`, killed when the window closes); its
  verdict replaces the version-based guess, so an unusable GFN2 is still marked, with its reason. Runs and
  `quantabench-cli doctor` keep the full checks. Idle memory with a 14,000-molecule run folder open: 1,133 →
  634 MB (Linux, software OpenGL), of which VTK is ~355 MB; without VTK the window would be ~280 MB.
- **One 3D render per selection** (was 3-9): render requests within one event-loop pass share one render, the
  camera fit no longer renders by itself, and pyvistaqt's default 5-per-second idle re-render is off.
  Selecting a molecule: median 557 → 224 ms under software OpenGL; scrolling the 14,000 rows 10 → 2.5 s.
- The Log view keeps 5,000 lines (was 20,000): each line holds ~7 KB, so the old cap let a long batch's log
  grow to ~140 MB; this was most of a GUI batch's per-molecule memory growth (~3 lines, ~21 KB per molecule).

### Spartan documents in one table (IMPORT-2, 2026-11-05)
- `quantabench-cli import *.spartan --table out.csv [--sdf out.sdf] [--conformers all]` reads any number of
  Spartan '24 documents into one CSV: one row per molecule and document, keyed by the label, with
  `source_file`, `molecule_index` and a `duplicate_label` flag (all rows kept). Scalar Spartan properties
  become `spartan_<name>` columns; conformer libraries report the conformer count and the lowest-energy
  conformer. Streams molecule by molecule (~0.7 s and < 100 MB for a 100-molecule batch).
- File > Import calculation output accepts `.spartan` documents (one result per molecule, conformers ranked).
- New core dependency `olefile` (pure Python, BSD) for the OLE container.

### Speed-aware lanes (DIST-5, 2026-11-05)
- With lanes of different speed (`--lanes auto` for AIMNet2 on a GPU machine: one GPU lane plus CPU lanes), a
  slower lane no longer starts one of the last molecules when the faster lanes would finish everything left
  before it: a small batch now ends no later than on the GPU lane alone. Speeds are measured per kind of lane
  as molecules finish (seconds per atom), seeded from this machine's benchmark in the registry
  (`machines --bench`); unknown speeds behave as before. A fast lane that dies or stalls releases the held
  molecules. One log line says when lanes start holding back; the run ends with the measured lane speeds.
- On by default: `build --no-speed-aware-lanes`, Settings > Compute "Speed-aware lanes" or
  `resources.speed_aware_lanes` turn it off. Lanes of one kind (`--lanes 6`) are not affected.

### Installing with the dxtb fork (2026-11-05)
- Fixed `pip` `ResolutionImpossible` when installing `.[all]` together with the dxtb fork (Windows and macOS
  installers): the `ml` extra no longer lists `tad-dftd3`, whose every release pins an old tad-mctc. AIMNet2's
  Warp-free path takes D3 from the fork's vendored tad-dftd3 (else PyPI's), and the ROCm/MPS linear-algebra
  routing also patches the fork's vendored D3 weights, `storch.eighb` and EEQ guess.
- The Windows and macOS installers remove a tad-dftd3/tad-dftd4 left over from PyPI's dxtb once the fork is in.

### Large batches and joining machines (2026-11-05)
- A worker measures its machine's throughput on its first start (a machine joining the pool), holding jobs
  meanwhile; `worker --bench auto|always|never`. Machines dock: "Benchmark this computer"; this computer is
  always listed, "not measured" until it is.
- Batch runs from the CLI, the GUI and workers no longer keep every molecule's RDKit ensemble and normal
  modes in memory (`run_resumable(keep_results=False)`, `jobs.light_result`): everything is on disk already.
- GUI: Python's cyclic garbage collection runs in the GUI thread on a timer, so a closed window or panel is
  never destroyed by a worker thread (Qt aborts the process when that happens; seen in the test suite).

### Review fixes for lanes, weighted splits and GPU paths (0.3.0.dev1, 2026-11-05)
- **Named `--chunk-weights` are a mapping**: `a=3,b=1` and `b=1,a=3` give the same split (chunks are the
  names sorted; this machine's is found by name). In typed order, two machines could overlap and leave a
  quarter of a list out.
- **`--chunk-weights auto` is resolved once per list**: the first machine stores the split in
  `<settings>/machines/splits/`, the others reuse it even after a re-benchmark (SyncThing conflict copies:
  the oldest wins, with a warning).
- Equal weights: the printed plan, `grid build`'s split and the worker's weights filter now select exactly
  what runs (the modulo split).
- **Lanes**: an error raised by a callback (a closed stdout, a full disk under the job log) no longer counts
  as a lane crash (it marked whole batches "crashed the process 2 times"); a molecule sent to a lane that
  had just died goes back to the queue uncounted; external programs (xtb, CREST, Psi4) a dead or killed lane
  left running are killed, `wsl:` programs on the Linux side too; at most 31 lanes on Windows.
- `--lanes auto` never mixes a float32 dxtb GPU lane with float64 CPU lanes (CPU lanes, or one GPU lane
  with dxtb GPU = on).
- The aimnet neighbor-list guard is applied to the class, so lists aimnet creates later are covered too.
  Resuming an `aimnet2`/`auto` run started before 0.3.0.dev1 is refused unless forced: its earlier AIMNet2
  energies may carry the neighbor-list error.
- Settings > Compute's dxtb linear-algebra and GPU modes now apply to every CLI command and GUI action, not
  only to builds.

### Splitting work across cores, GPUs and machines; forks for Windows and macOS (2026-11-05)
- **Lanes** (`dist.lanes`, `build --lanes auto | N | gpu:1x4,cpu:5x2`, Settings > Compute > Parallel
  lanes): a batch runs in parallel worker processes that share this machine's threads and GPU; the parent
  stays the only `jobs.sqlite` writer, a crashed lane is restarted. The workstation: MMFF 3.7x, GFN1-xTB 3.45x.
- **Machine registry and weighted chunks** (`dist.profile`, `dist.plan`): `quantabench-cli machines
  [--refresh] [--bench]` writes each machine's hardware, engines and measured molecules/hour to
  `<settings>/machines/`; `build --chunk 1/2 --chunk-weights auto` (or `3,1`, `bench-pc=3,...`) splits a
  list in proportion. The weights are stored with the run.
- **Workers over Tailscale** (`dist.worker`, `dist.client`): `quantabench-cli worker` (token, Tailscale
  address only) and `grid build|status|cancel|merge`, which splits a list across machines, follows them and
  merges the tables (synced run folders are read in place, others downloaded). docs/WORKERS.md.
- **Machines dock** in the GUI: the registry, worker status and this computer's lane plan.
- **AIMNet2 on AMD and Apple GPUs** without NVIDIA Warp (`chem/aimnet_torch.py`): ~10x the CPU on an
  RX 9060 XT. **Fixes a stock aimnet neighbor-list bug** that gave wrong energies for larger molecules
  evaluated after smaller ones in the same process (CPU): re-run earlier multi-molecule AIMNet2 CPU batches.
- **dxtb on ROCm/MPS** through CPU routing of the missing linear algebra (`chem/torch_compat.py`); off by
  default because dxtb 0.4 is slower on those GPUs than on the CPU (Settings > Compute > dxtb on the GPU).
- **GFN2-xTB, polarizability and IR intensities in dxtb on Windows and macOS** with the dxtb fork
  (`brandonbtm29/dxtb@qb-v0.4.0.post1` + `tad-libcint>=0.4`); `doctor` says what is missing.
- **tblite on Windows** from the fork's wheels (`brandonbtm29/tblite` release `qb-v0.8.0-win1`).
- **One-command installers** `scripts/install_macos.sh`, `install_linux.sh`, `install_windows.ps1`
  (`--with-engines`, `-Gpu rocm` for a second `.venv-rocm`), launchers without a terminal window,
  **Help > Check for updates** / `quantabench-cli update`.
- CI: `external-engines.yml` (xtb, CREST, MOPAC, Psi4 on Ubuntu and macOS).
- `doctor` shows which AIMNet2 and dxtb path each GPU gets.
- Resuming a run now also compares solvent, CREST and QM settings (they change the science).
- Windows + ROCm: QuantaBench's entry points exit with `os._exit` after using the GPU, because AMD's runtime can hang at process exit (`QUANTABENCH_HARD_EXIT`). The console/GUI scripts now point at `cli:entry` / `gui.app:entry` (`pip install -e .` once after updating).

### External engines, QM stage, surfaces and spectra (2026-11-01)
- **External-engine layer** (`chem/external.py`): finds xtb, CREST, MOPAC and Psi4 (settings,
  `QUANTABENCH_<NAME>`, PATH, conda/mamba envs, `wsl:` on Windows), runs them with thread caps,
  `OMP_STACKSIZE`, scratch folders, log files, timeouts and process-tree cancellation. Settings > Engines
  tab with "Detect now"; `doctor` lists the programs.
- **Engine plugins** (`engines.register`): `xtb-gfn2`, `xtb-gfn1`, `gfnff` (xtb program), `tblite-gfn2`,
  `tblite-gfn1`, `mopac-pm7`, `mopac-pm6`. Each brings its own properties (`gfn2_*`, `tblite_gfn2_*`,
  `pm7_*` descriptors) and, for xtb and MOPAC, its own optimizer (`--optimizer native`).
- **Implicit solvent** for every engine that has one (`--solvent`, GUI Refinement > Solvent): ALPB/GBSA,
  COSMO, PCM; gas phase with a note otherwise.
- **CREST** conformer search (`--conformers crest`, `--crest-method`, GUI Conformer search page) with
  RDKit fallback.
- **QM stage with Psi4** (`--qm wb97x-d/def2-svp`, `--qm-task`, `--qm-top`, `--qm-freq`, `--cubes`; GUI
  "QM (DFT)" page): energies or optimizations, dipole, charges (Mulliken/Löwdin/MBIS), orbitals,
  polarizability, PCM, frequencies + IR + thermochemistry, density/ESP cubes; `qm_*` descriptors and
  `<id>_qm_*` files.
- **Surfaces**: Gaussian cube reader/writer, 0.002 au density surfaces with ESP and GIPF descriptors
  (`qm_surf_*`), point-charge ESP fallback, Surfaces panel (red = negative, as in Spartan).
- **Spectra panel**: IR spectrum with sticks, QM trace, experimental overlay (CSV, JCAMP-DX incl.
  compressed forms), click a peak to animate its normal mode.
- **Import** of other programs' outputs through cclib: File > Import calculation output,
  `quantabench-cli import`.
- `envs/` conda files for the external programs; `docs/ENGINES.md`.
- `pyqtgraph` is a core dependency; `tblite` joins the `xtb` extra (not on Windows); new `interop` extra.

## 0.2.0 (not tagged; part of 0.3.0)

### Fixed on native Windows (2026-10-27)
- Pin `pyvistaqt<0.13`: its new framebuffer OpenGL widget crashes on AMD/Windows; 0.12 works.
- xTB polarizability and IR intensities degrade with a note when dxtb's libcint backend is missing
  (native Windows), instead of failing; GFN1 Hessians no longer request dipole integrals.
- Dark-mode 2D viewer test no longer assumes a light desktop.
- LAMMPS SMD: charged single atoms (counter-ions) use Joung-Cheatham ion LJ parameters (`Na_ion`, ...)
  and stay on `nve/limit` in every stage. With UFF's neutral-atom LJ, Na+ collapsed onto a carboxylate
  oxygen in vacuum and the run blew up ("Out of range atoms") for 3 of 6 seeds on Windows.

Viewer:

- 2D structure view (RDKit SVG depiction) next to the 3D view, both sharing one atom selection: pick
  in either view, see the highlight in both. Grab-to-rotate in-plane, pan, zoom, CIP and charge notes,
  SVG/PNG export. Long perfluoroalkyl chains are drawn as clean 120° zig-zags.
- 3D viewer rewritten (`gui.viewer3d`): Avogadro/PyMOL mouse and keys, double-click to recenter,
  axis views, perspective/orthographic, exact NumPy picking, Rotate / Select (box) / Move (rigid
  rotate and slide of the selection or adsorbate) modes, distance/angle/dihedral readout in the status
  bar, labels (element, index, charge), element/charge/tag coloring, instanced rendering for 20k-atom
  slabs, 2x screenshots. `gui.viewer.MoleculeViewer` remains as a shim.
- Toolbar: mouse mode group (Ctrl+1/2/3), label and color modes, Show 2D (Ctrl+D).
- Surface builder is modeless and previews in the 3D view; "Move adsorbate" lets you orient the
  molecule by hand and Save uses the moved coordinates. New "Export LAMMPS SMD setup..." button.

Chemistry and runs:

- Batched conformer refinement (`chem.batch_opt`): vectorized L-BFGS and FIRE over all conformers of
  a molecule in one torch batch (dxtb, AIMNet2); identical results to sequential ASE LBFGS, 2.4x faster
  on CPU for PFOA x 8 conformers. `BuildConfig.batched` = auto (GPU only) / on / off; `--batched`.
- Frequencies and thermochemistry (`chem.vibrations`): exact dxtb Hessian with a memory guard, finite
  differences otherwise, IR intensities and spectra, RRHO/qRRHO ZPE, H, S, G. `build --freq`, new `freq`
  command, a Properties-page checkbox, `vib_*` descriptors, `<id>_ir.csv` and `<id>_modes.csv` (export
  format `spectrum`).
- Resumable batch runs (`chem.jobs`): SQLite job table, crash-safe commits, run lock, config guard,
  `--chunk k/n` across machines, `--resume`, `--retry-failed`, `status` and `merge` commands. GUI
  batches write the job table too.
- Excel input (`.xlsx`, `.xlsm`) and CompTox-aware tables: DTXSID and preferred name, SMILES →
  QSAR-ready → MS-ready fallback per row, duplicate ids handled, skipped rows reported.
- LAMMPS steered-MD bridge (`quantabench.md`): rigid adsorbate pulled off a frozen graphite slab, UFF
  and graphite LJ presets, PPPM slab, GPU package flags; log and pull-force parsing with detachment
  work and peak force. `md smd`, `md parse`, `slab --lammps-dir`.
- `doctor` lists lammps and openpyxl. New extras `md` and `excel` (both in `all`).

Fixes:

- `.gitignore` no longer hides `src/quantabench/build/` (the surface builder was missing from 0.1.0
  commits).

Review fixes (science, GUI, robustness):

- Frequencies no longer overwrite the best conformer: its ranking energy, charges and 3D descriptors
  stay paired with its exported geometry. The tightly re-optimized frequency geometry is kept in the
  summary (`vibrations.positions_A`), written as `<id>_freq.xyz`, and its shift is the
  `vib_geometry_max_shift_A` descriptor.
- Single-atom ions get H and G with their electronic energy, like every polyatomic molecule.
- The rotational symmetry number σ is detected per molecule from its point group (`symmetry_number`
  0 = auto, the new default in the CLI, GUI and `BuildConfig`); `vib_symmetry_number` records it.
- pH 7 protonation keeps halide anions (no more HCl/HBr from the Uncharger) and turns NH3 into NH4+.
- `md parse` / `md smd --run` subtract the thermostat's Langevin drag work from the detachment work
  (and print the raw W next to it); `smd_setup.json` stores the drag force.
- GUI: worker callbacks (adding a SMILES/name, opening files, hardware detection) run on the GUI
  thread (they ran on the worker thread, unsafe on Windows); Move mode grabs the whole molecule
  pressed on and a click no longer changes the selection, with a warning in the Surface Builder if a
  move changes a bond; Cancel is Shift+Esc (Esc clears the selection) and asks before stopping a batch;
  closing while work runs no longer freezes the window or aborts the process; closing the Surface
  Builder during the LAMMPS export no longer aborts; its preview survives selecting another molecule;
  the selection is cleared when the preview is replaced by the built molecule; 3D labels are no
  longer scaled twice on HiDPI screens; the 3D view follows light/dark theme changes.
- Runs: `status` opens `jobs.sqlite` read-only (it used to checkpoint and delete the -wal of a synced
  copy); a molecule that crashes the process twice is marked failed instead of blocking every resume;
  the run lock records Windows vs WSL2; `merge` reports missing or unfinished run folders (and reads
  their job tables) and exits non-zero.
- CLI: `--no-freq` and `--protonate/--no-protonate` override settings saved by the GUI; `--sheet 1`
  is a 0-based index; `freq --as-is` reports unreadable files and falls back from a missing default
  engine.
- Inputs: all-letter SMILES (CCCO, OCCO, NCCN, ...) are no longer sent to PubChem as names, and one bad
  line in a .smi/.txt list is reported and skipped instead of aborting the batch.
- Tests no longer overwrite the real GUI window layout (`QUANTABENCH_WINDOW_STATE`); CI installs Mesa
  OpenGL on Windows and has job and per-test timeouts.

## 0.1.0 (not tagged; part of 0.3.0)

First public scaffold.

- Geometry builder pipeline:
  - inputs: SMILES, PubChem names, structure files, CSV lists
  - standardization and PFAS-aware protonation
  - ETKDGv3 + MMFF94s conformer search with energy-window and RMSD pruning
  - refinement with AIMNet2, GFN1/GFN2-xTB (dxtb) or MMFF, with GPU-to-CPU fallback
  - Boltzmann weights, descriptors, and GFN1-xTB charges, dipole and polarizability
  - export to XYZ, extXYZ, SDF, PDB, MOL, LAMMPS data, and batch CSV tables
- Surface builder: AB graphite and metal slabs, adsorbate placement, overlap report.
- PySide6 GUI with an OVITO-style layout, PyVista viewport, and optional embedded OVITO viewport.
- CLI: `doctor` (with `--bench`), `build`, `slab`, `settings`.
- Resource manager: thread caps and GPU device policy (ROCm, CUDA, MPS) with a memory cap.
- Settings can live in a synced folder through a pointer file.
