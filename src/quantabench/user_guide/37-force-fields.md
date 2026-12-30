---
title: Looking at force fields and their parameters
order: 37
keywords: force field, force fields, parameters, atom types, partial charges, lennard-jones, sigma, epsilon, bonds, angles, torsions, dihedrals, impropers, provenance, source, grade, all published, stand-in, by analogy, transferred, coverage, missing group, compare force fields, compare parameters, torsion scan, torsion profile, quantum chemistry, fit, refit, overrides, overrides template, oplsaa, opls-aa/pf, oplsaa-any, openff, gaff2, ligpargen, ff build, ff list, ff coverage, ff compare, ff torsion, ff fits
---

This chapter is about the numbers a simulation runs on: which force fields QuantaBench has, what a molecule gets from one
of them and where each number comes from, which molecules of a list are covered, how two force fields or several molecules
differ, and how well a torsion follows quantum chemistry. Which force field to choose for a liquid is in
[Molecular dynamics](35-molecular-dynamics.md#choosing-a-force-field), and the physics is in
[the MD force fields' chapter](methods:mdff-overview).

## The Force fields workspace

**Force fields** (Alt+6, ⌥⌘6 on macOS) stands after Simulate on the bar on the left. Nothing here starts a run or changes
one. It shows the parameters a run would get.

![The Force fields workspace: a list of molecules, one of them in the views, and its parameters below](img/force-fields.png)

- On the right is the **Force field** dock: the force field and its options, the buttons that give molecules their
  parameters, and what the current molecule got.
- In the middle are the 2D and 3D views, as everywhere. A parameter you select marks its atoms in both.
- At the bottom is the **Parameters** dock with five tables: **Molecules**, **One molecule**, **Compare**, **Fits** and
  **Published values**.

Select a molecule in the Molecules dock and its parameters are there at once, with the force field chosen on the right.
OpenFF, GAFF2 and LigParGen run as programs of their own and take a few seconds to a minute, so they wait until you press
**Selected molecules**. Every molecule you look at gets a row in **Molecules** at the bottom, and **Clear** empties the table.

The parameters come from the molecule's SMILES, in the way a run's set-up makes them, so the numbers are the ones a run
would get. They don't depend on the conformer in the view.

Energies are in the unit of Settings > Display, kJ/mol unless you changed it. **Fits** draws a torsion in kJ/mol when the
setting is eV or hartree, because the differences would vanish. Files such as an overrides file keep their own units.

## The force fields

`quantabench-cli ff list` names the force fields, says what each covers, and whether this computer has what it needs. The same
is in the list of the Force field dock, with the details behind its ⓘ. The first line of that list, the default, is what a run
takes when you leave the choice alone.

Under **More options** are the choices some of them have: where the charges come from, the published or the refitted torsions of
perfluoroethers, and a file of [parameter overrides](35-molecular-dynamics.md#trying-other-parameters). They mean the same as in
Simulate's Force field step.

## What one molecule gets

The Force field dock shows the current molecule's **grade**, how many of its values are published for exactly this group, and
the notes the force field made. The grade is explained in
[A molecule that nothing here covers](35-molecular-dynamics.md#a-molecule-that-nothing-here-covers). "All published" says where the
numbers come from. It does not say that this liquid was tested. A torsion that QuantaBench fitted counts as not published. So a
perfluoroether with the refitted torsions, which are the default, is graded "some fallbacks", and with the published ones "all
published", although the refitted ones follow quantum chemistry far better.

**One molecule** in the Parameters dock has every number: the Lennard-Jones σ and ε and the charge of each atom type, then the
bonds, angles, torsions and impropers. Open a line to see each place in the molecule where it is used. Every line has a source and
one of these words:

| Word | The number |
|---|---|
| published | is the force field's own value for this group |
| transferred | was made or fitted for another molecule, or fitted by QuantaBench |
| by analogy | is borrowed from the nearest group that has one |
| generic | is a general value for these elements, not for this group |
| computed | was calculated for this molecule, as the charges from xtb are |
| overridden | is yours, from an overrides file |

- Select a line and its atoms are marked in the 2D and 3D views.
- Tick **Only the selected atoms** and select atoms in a view: the table keeps the parameters those atoms take part in. Two bonded
  atoms leave their bond and every angle and torsion that holds both, four in a row their torsion and the bonds and angles
  inside it.
- Tick **Only what is not published** to see the weak places.
- **Torsions to fit**, in the Force field dock, lists the rotations that run on a stand-in, the most important first.

**Save > Report folder...** writes what `quantabench-cli ff build` writes: the report, a table of all values, and an
overrides template with the stand-in torsions, ready for fitted values. `quantabench-cli ff report FOLDER` prints the report of a
folder you already have, also of an MD run.

## A whole list

**All molecules** goes through the Molecules list. **Molecules** in the Parameters dock then has a line for each: the force field that
was used, the grade, the groups that `oplsaa-pf` has no parameters for, and how many values are not published. A click on a row
brings that molecule into the views and the dock, where it stays until you use the Molecules list or the form again. The views
then show the form that got the parameters. For an acid that was built as its anion that is the acid of its SMILES, and a click
on it in the Molecules list brings the built conformers back.

Beside the table is the same turned around: each missing group with the number of molecules that need it. Select a group and
the rows of its molecules are selected in the table. The first in the list is the group that most molecules need. The line below
the list names the one that would cover the most molecules by itself, and `ff coverage --groups` prints the best order to add
them.

On the command line:

```
quantabench-cli ff coverage --file molecules.csv --groups -o coverage.csv
```

A refused molecule is a line in the table, not an error. `oplsaa-any` types most of what the others refuse, with a lower grade.

## Comparing molecules and force fields

**Compare** puts parameters side by side, one column per molecule or force field. It takes the rows you selected in **Molecules**,
or all of them when fewer than two are selected.

![A perfluoroether with the published and with the refitted torsions, side by side](img/force-fields-compare.png)

- **The same molecule with two force fields:** press **Selected molecules**, change the force field or an option, and press it
  again. Then select its two rows in **Molecules** (Ctrl+click) and open **Compare**. The columns are lined up atom by atom, so it
  doesn't matter what each force field calls its types.
- **Different molecules:** the columns are lined up by the names of the parameters. "none" means that the molecule doesn't
  have that parameter.
- **What a finished run was made with:** **Add folder...** reads the parameters written in an MD run folder. Compare them with
  today's for the same molecule to see whether an older run still stands for what you would run now.

The first line is the grade of every column. Values that differ are tinted. **Show** keeps only what differs, parameters that a
column lacks included, or only what all columns have. **Save table...** writes what you see as CSV or Markdown.

```
quantabench-cli ff compare "FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F" --ether-torsions black2017 refit2026 --show differ
quantabench-cli ff compare CCCCCC CCCCCCCF --show shared
quantabench-cli ff compare old_run "CCCCCCCF" --show differ -o changed.md
```

A large difference in one number is not yet a difference in the liquid. A charge and a σ can change together and leave the density
where it was. Which parameter moves what in a liquid is what
[`md ff-gradients`](35-molecular-dynamics.md#which-parameter-to-change) measures.

## A torsion against quantum chemistry

**Fits** draws the energy of turning one bond. The points are quantum chemistry, and each line is a set of parameters. For
every angle the program holds the bond there and lets the rest of the molecule relax.

![A torsion scan of a perfluoroether with the published and the refitted torsions](img/force-fields-fits.png)

It starts with the scans that come with QuantaBench: six bonds of perfluoroethers, with the published torsions and QuantaBench's refit
([why there is one](35-molecular-dynamics.md#choosing-a-force-field)). The table beside the plot has the root-mean-square difference
from the points, the largest one, and the highest energy of each curve, and below it are the torsion coefficients. The two
differences are taken after the curve is shifted up or down to fit the points best. So they are smaller than the gaps you see in
the plot, where every curve starts at its own lowest energy.

- **Add chosen force field** draws a line for the force field and options of the Force field dock, an overrides file included. After
  you edit that file, press it again for the new curve.
- Click a point to see its geometry in the 3D view, with the bond's four atoms selected. Click your molecule in the Molecules dock
  to get it back.
- **Open > Torsion scan...** reads your own scan. **Save figure...** writes the plot for a report.

```
quantabench-cli ff torsion --scan A
quantabench-cli ff torsion my_scan.json --ff oplsaa-any --overrides fitted.json --figure torsion.png
```

A scan file is JSON. The atoms are in the order of the SMILES with the hydrogens after them, and are counted from 0:

```json
{"level": "wB97X-D3(BJ)/def2-TZVPP on GFN2-xTB geometries",
 "scans": {"my bond": {
   "smiles": "CCCC",
   "torsion": [0, 1, 2, 3],
   "phi": [0, 60, 120, 180],
   "energy_kcal": [5.5, 0.6, 3.4, 0.0],
   "elements": ["C", "C", "C", "C", "H", "..."],
   "xyz": [[["x", "y", "z"], "one line per atom"], "one geometry per angle"]}}}
```

The numbers above only show the layout. The coordinates `xyz` are in Å, one geometry per angle in the order of `phi`. A curve that follows the points means that the bond turns as it should in the gas phase. It says
nothing about the density, so run a [bulk liquid](35-molecular-dynamics.md#start-with-the-bulk-liquid) after a change.

## Fits to liquids

`md ff-step` and `md ff-surrogate` propose new parameters from the density and the heat of vaporization of real liquids
([the recipe](25-how-do-i-calculate.md#a-force-field-that-fits-your-liquid)). **Open > Fit to liquids...** in **Fits**
reads the folder they wrote. It shows each parameter before and after, from `md ff-surrogate` with its uncertainty and from
`md ff-step` with how much of the value the measurements decided (**From the data**), and each liquid's measured value beside
what the model gave before and is expected to give after. The parameters are in the units of an overrides file: ε in kcal/mol,
σ in Å and charges in e.

Open several fits and select them together in the list on the left (Ctrl+click): their parameters stand side by side. **Use its
overrides** puts the fitted values of one fit into the Force field dock.

```
quantabench-cli ff fits fit_1 fit_2 -o fits.csv
```

The values "after" are predictions from the runs you had. Only a new run with the overrides confirms them.

## Published values

**Published values** in the Parameters dock lists the tables behind `oplsaa`, `oplsaa-pf` and `oplsaa-any`, each value with its
article or database. Type words to search in the names, descriptions and sources. The others have no such table here,
because their programs choose the values.

```
quantabench-cli ff list oplsaa-pf --find ether --kind dihedral
```

## Using it in a run

**Use in Simulate** hands the current molecule, the force field and its options to the Simulate dock, where you set up the
[run](35-molecular-dynamics.md). An ion is set up there as a film on water with its counter-ion, so the button is off for it. A
molecule read from a run folder keeps the force field and options of that run, but an overrides file has to be chosen again.

To try a fitted torsion:

1. **Save > Overrides template...** writes the torsions of the current molecule that run on stand-ins. Put V1 to V4 into it, in kcal/mol: a value in
   kJ/mol divided by 4.184.
2. Choose the file under **More options > Parameter overrides**.
3. In **Fits**, open your scan of that molecule and press **Add chosen force field** to see the curve.
4. Press **Use in Simulate**.

## What the page does not do yet

It reads and compares. Making a torsion scan with quantum chemistry and fitting the torsion to it are not in the window yet, and
neither is a table of measured against simulated liquids per force field. Until then a scan comes from a program of
your choice, in the layout above, and the liquids are in the reports of the runs.
