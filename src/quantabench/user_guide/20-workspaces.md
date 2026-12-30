---
title: A tour of the workspaces
order: 20
keywords: workspaces, activity bar, small screen, laptop, 13-inch, narrow window, icons only, build, calculate, simulate, force fields, analyze, library, docks, panels, layout, reset layout, pop out, dock all panels, molecules dock, pipeline, results, jobs, machines, appearance, model kit, sketch, table, plot, spectra, surfaces, 2D view, 3D view, playback bar, mouse mode, status bar, menus, toolbar, Alt+1, monolayer, projected area, surface excess
---

QuantaBench's window is one pair of structure views with panels (docks) around it. Six **workspaces** arrange the
docks for a task: Build, Calculate, Simulate, Force fields, Analyze and Library. This chapter shows what every workspace shares,
what each one is for, with its docks and main commands, how to arrange the docks, and how a typical task moves from
one workspace to the next.

Keys are written as on Windows and Linux. On macOS, Ctrl is ⌘ (Command); the few keys that differ more are given
where they come up. Settings > Controls lists every key and lets you change it (see
[its page in the settings reference](50-settings-reference.md#controls)).

## Switching workspaces

The **activity bar** down the left edge has a button per workspace. Click one, press **Alt+1** to **Alt+6** (⌥⌘1 to
⌥⌘6 on macOS) for Build, Calculate, Simulate, Analyze, Library and Force fields, or use **View > Workspace**. The window
opens in the workspace you left; the first time, in Calculate.

A switch only moves the docks. The molecules, the selection, the views and every panel stay as they are, so nothing
is reloaded or rebuilt, and a run goes on whatever workspace you look at.

## What every workspace shares

### The structure views and the playback bar

The middle of the window is the selected molecule in two views: the **2D view** on the left and the **3D view** on
the right. View > Show 2D (Ctrl+D) hides or shows the 2D view, and the Appearance dock sets how both look. Under the
views, the **playback bar** steps through the selected molecule's conformers, or, with its box set to Molecules,
through the molecules of the list in the list's order and filter: first, previous, play or pause, next and last, a
slider, a line that says which one is shown (with its ΔE for a conformer), and the speed of play. Where the bar is narrow,
the parts it has no room for are in the **⋯** menu at its right end.

The **mouse mode** decides what a drag in the 3D view does. The View toolbar and View > Mouse mode switch it:

| Mode | Key | A drag... |
|---|---|---|
| Rotate | Ctrl+1 | turns the view; a click selects an atom, Ctrl+click adds one |
| Select | Ctrl+2 | draws a selection box |
| Move | Ctrl+3 | turns the molecule rigidly; Shift+drag slides it |
| Build | Ctrl+4 | turns the view; a click edits the molecule with the Model Kit (Build, below) |

Select 2 to 4 atoms and the status bar shows their distance, angle or dihedral. The View toolbar also has
**Reset view** and **Screenshot...**.

These keys work while the 2D or the 3D view has the keyboard focus (click in a view first), so typing in a list or a
box is never taken over:

| Key | What it does |
|---|---|
| Left, Right | the previous or next conformer (or molecule, with the playback bar on Molecules) |
| Up, Down | the previous or next molecule of the list |
| Home, End | the first or last conformer |
| Ctrl+Home, Ctrl+End | the first or last molecule |
| Space | play or pause |
| R | reset both views |
| Esc | clear the atom selection |
| Ctrl+A | select every atom |
| X, Y, Z | 3D view: look down that axis (with Shift, from the negative side) |
| P | 3D view: perspective or orthographic |
| + and - | zoom |
| Ctrl+arrow keys | 3D view: turn the molecule; 2D view: Ctrl+Left and Ctrl+Right rotate it |
| F | 2D view: fit the structure |

### The Molecules dock

The **Molecules** dock is on the left in every workspace. It is the list QuantaBench works on:

- the box at the top takes a SMILES, an InChI, a name or a CAS number, optionally followed by an id; Enter (or
  **Add**) adds it. Names and CAS numbers are looked up in PubChem;
- the search box under it filters the list by id, name, SMILES or formula (Edit > Find a molecule, Ctrl+F, puts the
  cursor there), and the box next to it shows All, Built, Failed or Not built;
- under the list: how many molecules it has and how many are built, **Open file...**, **Remove** and **Clear**, and
  **Details**, the selected molecule's information and its notes;
- right-click a molecule for Paste, Copy molecules, Copy as and **Look up**, which opens a web database's page for it
  (Settings > Lookups sets the entries).

Selecting a molecule shows it in the views; a built one shows its lowest conformer, and its results fill the
Results dock.

### The Results dock

The **Results** dock is at the bottom of every workspace. Its **Conformers** tab lists the selected molecule's
conformers: the relative energy (ΔE), the Boltzmann weight, the refinement's energy (E), whether its optimization
converged and in how many steps, the dipole, and two columns for the rank step (E rank, ΔE refine). Select a row to
see that conformer. The **Log** tab has what each step of a run did. View > Fold Results for one conformer (on by
default) shrinks the dock to one row for a molecule with a single conformer, so the 3D view gets the room.

### Menus, toolbars and the status bar

- **File:** projects (New project, Ctrl+N; Open project..., Ctrl+Shift+O; Open recent project; Save project, Ctrl+S;
  Save project as..., Ctrl+Shift+S; Close project, Ctrl+W), Open... (Ctrl+O), Open run folder... (Ctrl+Shift+R),
  Export... (Ctrl+E, the selected molecule), Import calculation output..., Open output folder and Quit (Ctrl+Q).
- **Edit:** Undo and Redo (Ctrl+Z and Ctrl+Y, for the Model Kit), Paste (Ctrl+V), Copy molecules (Ctrl+Shift+C),
  Copy as (SMILES, canonical SMILES, InChI, InChIKey, MOL / SDF, XYZ, CDXML) and Find a molecule (Ctrl+F).
- **Build:** Review molecules... (F6), Review before each run, New job... (Ctrl+J), Run (F5), Cancel (Shift+Esc),
  Resume run folder, Surface builder..., Sketch a molecule..., Model Kit (Build mode), Minimize the Model Kit's
  structure, and Clean up the 2D layout or the 3D structure.
- **View**, in groups: what the views show (Workspace, Show 2D, Hydrogens in 2D, Mouse mode, Open in OVITO viewport);
  a toggle per dock, in the order of the workspaces (Molecules, Model Kit, Sketch and Appearance; Pipeline, Simulate,
  Jobs, Run queue, Machines and Campaigns; Results, Spectra, Table, Plot, Surfaces panel and Library); then the arrangement (Fold
  Results for one conformer, Pop out panel, Dock all panels, Reset layout, Reset all workspace layouts and Names under the
  workspace icons: [Arranging the docks](#arranging-the-docks)).
- **Tools**, in four groups:
  - where to begin: Find a property... (Ctrl+Shift+F), Molecule sheet... and Measured properties...;
  - one molecule: pKa..., Partition coefficients..., Bond strengths... and Binding energy...;
  - surfaces: Monolayer calculator... and Surface tension isotherm...;
  - Pause work: this computer, or every one ([Pausing](40-your-computers.md#pausing-and-resuming-by-hand));
  - the app: Settings... (Ctrl+comma), Keyboard controls... and Hardware report.

  ![The Tools menu](img/tools-menu.png)

  Each of the first nine opens a window of its own that stays open beside the main one:
  [The Tools windows](#the-tools-windows) below.
- **Help:** a search field at the top (on macOS, Help > Search menus and settings...; Ctrl+Shift+P anywhere in the
  window) that finds menu commands, settings, keys and Methods guide entries; Check for updates..., Create app
  shortcuts..., User guide..., Methods guide... (F1) and About QuantaBench.

The **Main** toolbar has Open..., Run, Cancel, Export..., Surface builder... and Settings...; the **View** toolbar
has the four mouse modes, Reset view and Screenshot.... The **status bar** at the bottom shows how many molecules the
list has with the selected molecule and conformer, the measurement of the selected atoms, what GPU the engines can
use, and a bar for the running jobs (click it for the Jobs dock). While this computer or every computer is paused, a button
there says so and resumes it.

## Build: getting molecules in and editing them

**Build** (Alt+1) is for making the molecule list and editing structures. Its docks: Molecules on the left, the
Model Kit and Appearance on the right (the Model Kit in front), Results at the bottom.

Ways to add molecules:

- type them into the Molecules box (above);
- **File > Open...** (Ctrl+O) or **Open file...** in the Molecules dock: structure files (SDF, MOL2, PDB, XYZ,
  ChemDraw, Marvin, CML, CIF, Gaussian and ORCA inputs), SMILES and InChI lists, and CSV or Excel tables. When a file
  has choices (2D drawings, data fields, salts, several structures of one molecule), the Import Options dialog asks
  how to read it ([Files and formats](70-files-and-formats.md#molecules-file--open-paste-and-drag-and-drop));
- **Edit > Paste** (Ctrl+V) what another program copied, or drop files on the window;
- **File > Import calculation output...** reads another program's results (Gaussian, ORCA, Psi4, xtb, MOPAC and
  more, or a Spartan document);
- **Build > Sketch a molecule...** opens the **Sketch** dock, a 2D sketcher: **New**, **Edit selected**, **Insert
  fragment** (PFAS pieces), **Clean up**, then **Add to list** or **Replace selected**. It needs the `editor` extra
  ([Optional extras](../../../docs/INSTALL.md#optional-extras)), and the first time it offers to download the
  editor's files.

The **Model Kit** dock builds and edits in the 3D view. Build mode (Ctrl+4, or Build > Model Kit (Build mode)) starts
an edit on the selected molecule, or on an empty model when none is selected (**New** starts an empty one, **Edit
selected** loads the selected molecule):

1. choose an element from the tiles (or **Inorganic and other elements** for the rest), its geometry, its charge and
   the bond to it; or choose a fragment (functional groups, rings, substituents, PFAS pieces) or type a SMILES;
2. click a free valence (the stubs the view draws) to attach it, click an atom to replace it, or click empty space to
   place the first atom of an empty model;
3. select atoms (Ctrl+click) for the tools: delete, bond order, charge, make or break a bond, set a distance, angle
   or dihedral to a value (**Set**), add hydrogens, **Minimize** and **Clean up**;
4. **Add to list** adds the structure as a new molecule; **Replace** gives the molecule you started from the new
   structure; **Close** drops the edit.

Edit > Undo and Redo (Ctrl+Z, Ctrl+Y) step through the edits. While an edit is open, the views show the model, not
the molecule selected in the list.

The **Appearance** dock (also in Calculate, Simulate and Analyze) sets the style of the 3D view, the atom labels
(indices count from 0), the colouring (element, charge or tag), hydrogens in 3D and 2D, and whether the 2D view is
shown.

## Calculate: setting up and running builds

![The Calculate workspace after a run of six molecules](img/calculate.png)

**Calculate** (Alt+2) is where molecules are built. Its docks: Molecules on the left; the Pipeline, Machines and
Appearance on the right (the Pipeline in front); Results and Jobs at the bottom (Results in front).

The **Pipeline** dock holds the settings a run uses, one section per stage: Input, Standardize & protonate,
Conformer search, Refinement, Conformer ranking, Properties, QM (DFT) and Export. Opening a section closes the one
that was open; a closed one shows a one-line summary of its settings. Each choice has a line of explanation and a
link into the Methods guide, for example [how the conformers are ranked](methods:conformer-ranking). Under the
sections:

- the **machine monitor**: this computer's and the workers' CPU, GPU and memory, live;
- **Run all** and **Run selected** (Build > Run, F5): build every molecule of the list, or the selected ones, with the
  Pipeline's settings, after the review (Build > Review before each run turns it off);
- **Cancel** (Build > Cancel, Shift+Esc): stop the build after its current step;
- **New job...** (Build > New job..., Ctrl+J): a job with settings of its own, without changing the Pipeline;
- **Review...** (Build > Review molecules..., F6): check the molecules against the settings without running.

Every run is a job. The **Jobs** dock lists them with their progress and ETA, cancels, reorders and resumes them,
and also shows the runs started outside this window
([Running jobs](30-running-jobs.md#the-queue-and-the-jobs-dock)). The **Machines** dock lists the computers that can
take the work, their share, their budget and their pause ([Your computers](40-your-computers.md#the-machines-dock)).
Build > Resume run folder continues the unfinished molecules of a run folder with the settings stored in it.

## Simulate: molecular dynamics

**Simulate** (Alt+3) is for molecular dynamics. Its docks: Molecules on the left; Simulate and Appearance on the
right; Results and Jobs at the bottom.

The **Simulate** dock is a stepper: choose what to set up (a **liquid slab** for its surface tension, a **bulk liquid**
for its density and heat of vaporization or for its viscosity, a **film on water** for its surface pressure, **water
and another liquid** for their interfacial tension, **one molecule in water or another liquid** for its free energy of
solvation, **one molecule through the surface of water** for how strongly it gathers there, or a **molecule on a
surface**, which opens the Surface builder), then go through six steps. Each step folds away to one
line that says what it holds, with ✓ when it is done and ⚠ or ✗ when something needs a look.

1. **System:** the molecule selected in the Molecules dock (**Use selected** takes another), the box's lateral edge
   (40 x 40 Å, 50 x 50 Å or your own), how much liquid (a slab thickness or a number of molecules), the vacuum on
   each side, the temperature, the density to pack at (QuantaBench's estimate unless you give a measured one), the
   packing and how the molecules start.
2. **Force field:** the force field for the molecule and **Check typing**, which says whether it can type the molecule
   and which parameters it used; then the physics: the long-range treatment (Recommended for this setup, full
   long-range dispersion, or an LJ cutoff with a tail correction), the LJ cutoff (screening length), the purpose
   (a quick screen or a reference value) and the electrostatics' accuracy.
3. **Protocol:** a **template** (a common setup: the liquid slab with this computer's recommended settings, the
   validated surface-tension recipe, the same at a 2 fs time step for molecules without hydrogen, a LAMMPS reference
   value, the rigid pull; the ⓘ says what each measures and what its choices cost, including the box size), then the
   stages the run will go through (minimize, warm up, bulk NPT, open the box, settle, production), their lengths, the
   time step and the random seed. A template only fills in the form; everything stays editable. The same templates
   are on the command line: `quantabench-cli md templates` and `md setup --template NAME`.
4. **Engine:** LAMMPS or OpenMM, the accelerator and threads, and where it runs (this computer for now). **Find
   LAMMPS** shows which LAMMPS this computer has and what its build can run.
5. **Review and write:** **Check** runs the pre-flight checks without writing anything: errors stop the folder from
   being written, warnings and notes explain. Select a finding and **Apply** where it offers a fix. **Write folder**
   writes the run folder (in the output folder unless you choose one); **Write and run** also starts it as a job.
6. **Runs:** the MD runs in the output folder: the selected run's state, how far it is, its speed and time left, and a
   plot of what it has measured so far: a slab's surface tension (each point a block of 0.25 ns, the line the running
   mean with its error, a dashed line the measured value when the folder has one; the settling time before the dotted
   line is left out), the bulk density, or a pull's force against the distance. The temperature, energy, density and
   pressure are in the same list. Then **Run** / **Resume**, **Pause**, **Stop now**, **Open folder** and **Surface
   tension** (σ with its error bar and checks, and a report in the folder: the number to use). Beside it, **Write
   up...** turns finished runs into the methods paragraphs, references and results table of a paper
   ([the recipe](25-how-do-i-calculate.md#the-methods-section-of-a-paper)), and **Structure...** reads a finished
   slab's frames for the neighbours, the chains' shape and what the surface shows
   ([the recipe](25-how-do-i-calculate.md#how-a-liquid-is-built)).

A **bulk liquid** takes the same steps with fewer choices: no vacuum or slab, a box size that is automatic unless you
give a number of molecules, and the lengths of the equilibration, the production and the **gas phase** (copies of the
molecule that do not see each other, which the heat of vaporization needs). For such a run the last button of the Runs
step is **Bulk properties**: the density, the heat of vaporization, the solubility parameter, the thermal expansion and
the compressibility, each with its error, and a report in the folder. It is the quickest way to see whether a force
field suits a liquid before a slab run.

**Bulk liquid (viscosity, self-diffusion)** keeps the liquid flowing with a weak force: you choose the equilibration, the
time for the mean volume, the strengths of the force and the time at each. The Runs step plots the viscosity so far, and its
last button is **Viscosity**.

**Film on water (surface tension, surface pressure)** puts the selected molecule on both surfaces of a layer of water: you
choose the area per molecule, the water model and, for an anion, the counter-ion. Untick **On both surfaces** for clean water,
which needs no molecule and which every film is compared with. The Runs step plots the surface tension so far, and its last
button is **Film on water**: with a finished run of clean water in the same folder of runs, the report has the surface
pressure too.

**Water and another liquid (interfacial tension)** puts a layer of the selected liquid next to a layer of water, with no
vapour ([the recipe](25-how-do-i-calculate.md#water-and-another-liquid)). **One molecule in water or another liquid
(free energy of solvation)** switches the selected molecule off step by step
([the recipe](25-how-do-i-calculate.md#a-molecule-in-a-liquid-by-simulation)). **One molecule through the surface of
water (adsorption K_ia)** holds it at every depth in turn, with 1, 2 or 4 molecules at each surface
([the recipe](25-how-do-i-calculate.md#how-strongly-it-gathers-at-the-surface-of-water)). For the last two the Runs
step's last button is **Solvation energy** or **Surface energy**.

Below the steps: **Surface builder...** (also Build > Surface builder...: the selected molecule on a graphite slab,
moved with the mouse, written out as a LAMMPS steered-MD set-up), **Run MD folder...** (runs any folder written by the
panel, the Surface builder or `quantabench-cli md liquid-slab` / `md bulk-liquid` / `md transport` / `md water-slab` /
`md solvation` / `md water-surface` / `md smd` as a job) and **Open in OVITO viewport**
(with the `ovito` package installed). The text at the top links the Methods guide's chapters on
[surface tension from MD](methods:st-overview) and [MD force fields](methods:mdff-overview).

Every MD run is a job in the Jobs dock, with its ns, ns/day and time left, pause and resume. Closing the window leaves
it running, and the next window follows it again.

## Force fields: parameters and their sources

**Force fields** (Alt+6) shows the parameters a run would get. Its docks: Molecules on the left; Force field and
Appearance on the right; Parameters at the bottom.

- **Force field:** the force field with its options, buttons that give the selected molecules or the whole list their
  parameters, and what the current molecule got: its grade, how much of it is published, and the torsions that still need a fit.
  **Save** writes a report, **Use in Simulate** takes the choice to a run.
- **Parameters** has five tables. **Molecules** is what each molecule of the list got and which groups are missing.
  **One molecule** has every value with its source, and a line you select marks its atoms in the views. **Compare** puts
  molecules, force fields or finished runs side by side. **Fits** draws a torsion against quantum chemistry and reads fits
  to liquids. **Published values** are the tables themselves.

It has [a chapter of its own](37-force-fields.md).

## Analyze: tables, plots, spectra and surfaces

![The Analyze workspace: the table, a plot of two columns and the selected molecule](img/analyze.png)

**Analyze** (Alt+4) is for looking at results. Its docks: Molecules on the left; Plot, Surfaces and Appearance on the
right (Plot in front); Table, Results and Spectra at the bottom (Table in front).

- **Table:** one row per molecule of the list and a column per property: the list's own fields, the data fields a
  file brought, and every summary value and descriptor of the built molecules. Its toolbar has **Columns** (show or
  hide columns, a new formula column, join columns from a CSV file, look up measured values, compute a pKa or a partition coefficient), **Features** (ready-made formula columns),
  **Models** (fit a formula, model a property) and **Export** (CSV, or an Excel workbook). Click a header to sort,
  type in its filter box to filter, and select a row to select the molecule. Ctrl+C copies the selected cells,
  Ctrl+Shift+C with the column titles.
- **Plot:** a scatter plot of any two numeric columns of the table, coloured by a third, with **Fit line** and
  **1:1** (parity: y against x with MAE, RMSE, bias and R²). Click a point to select its molecule; ⧉ gives the plot
  a window of its own.
- **Spectra:** the selected molecule's IR spectrum, with the normal modes in a table under it; select a mode and
  **Play** animates it in the 3D view (**Stop** puts the structure back). The **Spectrum** menu overlays a measured
  spectrum (Load experimental...) and exports the computed one as CSV.
- **Surfaces:** the molecular surface in the 3D view, coloured by the electrostatic potential: the QM density
  surface when the QM stage wrote its cube files, else a vdW or solvent-accessible surface from the atomic charges,
  with the surface descriptors. **Show surface** turns it on. The 3D view shows the colour scale at its right edge
  (Color > **Color bar in the 3D view**, on by default), so a screenshot of the view carries it.
- **Results:** the selected molecule's conformers, as everywhere.

Energies in the table, the plot, the conformers and the surfaces are shown in the units of Settings > Display; the
files keep their own units.

## The Tools windows

The nine windows of the Tools menu work on the selected molecule or on one you type. None of them needs a build first,
and each has a command of the same name. The four below are described here; for the others the recipe is the place:

| Window | What it answers | Recipe |
|---|---|---|
| Find a property... (Ctrl+Shift+F) | which way leads to a property, how good each is and how long it takes | [How do I calculate ...?](25-how-do-i-calculate.md) |
| Molecule sheet... | everything about one molecule on a page, computed beside measured | [One page about a molecule](25-how-do-i-calculate.md#one-page-about-a-molecule) |
| pKa... | the pKa of every acidic and basic group, and the charge at a pH | [How acidic, how basic](25-how-do-i-calculate.md#how-acidic-how-basic) |
| Binding energy... | which functional group of a sorbent holds a molecule best | [Binding to a functional group](25-how-do-i-calculate.md#binding-to-a-functional-group) |
| Surface tension isotherm... | the surface excess, the area per molecule and the CMC from measured surface tensions, and an estimate of the curve from the structure | [Surface tension against concentration](25-how-do-i-calculate.md#surface-tension-against-concentration) |

Molecule sheet... and Measured properties... are also on the right-click menu of the Molecules list.

### Monolayer calculator

Every build writes the molecule's **projected areas**: the area of its van der Waals shadow on a plane, smallest
(`proj_area_min_A2`, the molecule standing on its end), largest (`proj_area_max_A2`, lying flat) and averaged over
orientations (`proj_area_mean_A2`), per conformer and Boltzmann-averaged, with the radii of Settings > Surfaces & radii.
**Tools > Monolayer calculator...** turns them into a monolayer:

- **Molecule:** the selected built molecule while **Follow the selection** is on; for a molecule built before these
  columns existed, or one not built at all, type its SMILES and press **Estimate** (up to 10 MMFF94s conformers).
- **Orientation:** Upright (the default, as PFAS surfactants stand at full coverage), Flat or Random; or type an area.
- **Packing fraction:** hexagonal packing of discs (0.9069, the default), random sequential adsorption (0.547, for
  molecules that stick where they land) or your own.
- **Amount** and **Surface:** the area an amount covers, and how much a surface holds. A sorbent's BET area in m²/g
  as the surface gives the capacity per gram of sorbent.

It shows the area per molecule, molecules per nm² and the maximum surface excess Γmax in µmol/m² and mg/m². Γmax is
an upper bound: charged head groups and water keep real monolayers looser. On the command line:
`quantabench-cli monolayer "PFOA:OC(=O)C(F)(F)..." --orientation all --surface-m2 1000`, or `--run RUN_DIR` for a run
folder's molecules, or `--area 30 --molar-mass 414.07` for a typed area. The method and its accuracy are in the
Methods guide's entry *Projected area and monolayer packing*.

### Partition coefficients

**Tools > Partition coefficients...** computes how the selected neutral molecule divides itself at 25 °C between air and
water (log Kaw, with Henry's law constant), octanol and water (log Kow), octanol and air (log Koa) and, if you choose
one, another solvent. It needs the xtb program and takes seconds to a minute; **Stop** ends it.

- **Measured relative:** a close relative's SMILES and its measured value. The method's error is much the same for close
  relatives, so the column **From the relative** is the better answer when there is one. **Look up** finds its log Kaw in Sander's
  compilation of Henry's law constants, or its log Kow in PubChem's records.
- **Compare with measured values** asks the same two for the molecule itself. The **Measured** column shows the median and the range;
  point at it for every source.
- **Ionizes, pKa:** the value at a pH, where only the neutral form leaves the water. Changing the pKa, the pH or the
  measured value needs no new run.
- **Uncorrected** is the value before the constants that aliphatic OH groups and iodine get.

On the command line `quantabench-cli partition SMILES`, or `--list FILE --out FILE` for many molecules. How the numbers are
made and how good they are, class by class: [docs/PARTITION.md](../../../docs/PARTITION.md).

### Bond strengths

**Tools > Bond strengths...** computes how much energy it takes to break each single bond of the selected molecule outside
its rings. Choose where the energies come from (a density functional through Psi4, or g-xTB for an answer in about a minute),
clear **Bonds to hydrogen too** for a shorter table, and press **Compute**; **Stop** ends it.

- The drawing has the strengths in kcal/mol on the bonds, *H* and a number at an atom for its weakest bond to hydrogen, and
  the weakest bond of all marked. **Save drawing...** writes it as SVG.
- The table numbers the atoms as in the SMILES. **Alike** is how many bonds are the same by symmetry.

On the command line `quantabench-cli bond-strengths SMILES`. [The recipe](25-how-do-i-calculate.md#bond-strengths) says how good the numbers are.

### Measured properties

**Tools > Measured properties...**, or the same entry in the Molecules list's right-click menu, looks up what has been
measured for a pure compound: density, surface tension, heat of vaporization, vapour pressure and viscosity, or with
**All properties** also heat capacity, refractive index, boiling and critical points, log Kow, solubility in water, pKa and more. Type
a name, a CAS RN or a SMILES (the selected molecule's is filled in), set the temperature and press **Look up**.

- The table gives each property at that temperature from two kinds of source, side by side: **Articles**, the data of
  journal articles in NIST's ThermoML Archive, and **Handbooks**, compiled values; where neither has one, values from PubChem's
  records stand there, and the note says so. A pKa stands under Articles, from IUPAC's tables. **±** is the larger of half the
  sources' range and the measurement's own uncertainty; **No.** is how many sources there are.
- Select a property to see its sources, with sample purity and method, and a plot of every measured point against the
  temperature. The circle is the articles' value, the square the handbooks'. Double-click an article to open it.
- Change the temperature at any time: the table follows without asking again. Where nothing was measured near it, the
  note gives the range that was.
- **Copy table** copies the table; **Export values...** writes every measured value with its article to a CSV.

The articles need the network the first time; the answers are then kept on this computer. The handbook values need one
extra package, `pip install "quantabench[data]"`. On the command line: `quantabench-cli measured perfluorohexane
--sources`, and `quantabench-cli measured --list molecules.csv --out measured.csv` for a whole list.

## Library: run folders

**Library** (Alt+5) lists the run folders in the output folder, newest first: this computer's and those synced from
other computers. Its docks: Molecules on the left, Library on the right, Results at the bottom.

The **Library** dock reads each run folder's job table (`jobs.sqlite`) without changing it: its name, when it last
changed, its molecules (built and failed), the method, the phase (gas or a solvent) and its state, such as whether a
process runs it now. Click a header to sort.

- **Open** (or a double-click) lists the folder's molecules in the Molecules dock, as File > Open run folder... does;
  their results load as you select them.
- **Resume** continues its unfinished molecules with the settings stored in the folder.
- **Refresh** looks again (the list is read the first time the Library is shown); **Other folder...** opens a run
  folder from anywhere (File > Open run folder...).

The Library lists folders that have a job table: batches of several molecules and every build in a project. A single
molecule built outside a project is in the output folder but not in this list.

## Arranging the docks

Each workspace keeps its own arrangement: a dock you move, close, resize or tab with another stays that way in that
workspace only, also after a restart.

- **View > (a dock's name)** shows or hides a dock in the current workspace. A dock a workspace does not use is hidden
  there, and its toggle brings it in.
- **Drag a dock by its title** to another edge, or onto another dock to tab them. **✕** in its title closes it.
- **⧉** in its title (or a double-click on the title, or View > Pop out panel) gives a dock a window of its own; ⧉ again
  puts it back. **View > Dock all panels** (Ctrl+Shift+D) brings every popped-out dock back. A popped-out dock is part
  of the workspace's arrangement, so Analyze can keep its Plot in a window of its own while Calculate does not.
- **View > Reset layout** puts the current workspace back to its default arrangement; **View > Reset all workspace
  layouts** does it for all six.

The arrangements are kept on this computer with the window's other settings (the registry on Windows), not in the
shared settings.json.

### On a small screen

The window fits a 13-inch screen in every workspace. Where a dock is narrow, its buttons go on in a second row and a field goes
under its label, and a part that needs more height than there is scrolls. Three things give the structure more room:

- Drag the line between a dock and the views, at the sides or above the bottom dock. The docks can be made smaller than they
  start.
- Turn off **View > Names under the workspace icons**. The activity bar then shows icons only; hold the pointer over one to read
  its name.
- Turn off **View > Show 2D** (Ctrl+D). The 3D view then has the width of both.

To give the Pipeline's stages or the list of molecules more height, click **Machine monitor** in the Pipeline dock or
**Details** in the Molecules dock to fold them.

A narrow window makes the docks at its sides narrower. They get their widths back when it is wide again. After you move to a
smaller screen, **View > Reset layout** gives a workspace sizes that suit it.

## A typical task, from list to results

Building a property table for a list of molecules goes through the workspaces in order:

1. **Build:** open the list (File > Open..., a CSV with a SMILES column) or type the molecules in; check a few in the
   views, and fix a structure in the Model Kit if one needs it.
2. **Calculate:** open the Pipeline's sections and choose the method, the solvent and the properties; press
   **Review...** (F6) and apply what it recommends; then **Run all** (F5), or **New job...** (Ctrl+J) to give the job
   its own settings or send it to another computer. Watch it in the Jobs dock. You can switch workspaces while it
   runs.
3. **Analyze:** the Table fills as molecules finish. Add formula columns or features, plot one column against
   another, look at a molecule's conformers, spectrum or surface, and **Export** the table.
4. **Library**, later: open the run folder again, on this computer or another one that syncs it, or **Resume** it
   after a cancel or a crash.

For molecular dynamics, add the molecule first (Build), then go to **Simulate**: the stepper sets up and runs a
liquid slab, and the Surface builder a molecule on graphite.

[Getting started](10-getting-started.md#a-first-molecule) walks through one molecule from SMILES to files, and
[Running jobs](30-running-jobs.md) has the job dialog, the queue and the review in full.
