# Design note: the Force Fields workspace

2026-12-25, brought up to date 2026-12-29. FF-PIPE's window. Views 1 and 2 and the reading half of view 3 are built; making a scan and fitting a torsion from the window, and
view 4, are not. How to use what is there is in the [user guide](../src/quantabench/user_guide/37-force-fields.md).

## What is built

The workspace stands after Simulate on the activity bar. It has the last key (Alt+6), so that Analyze and Library keep theirs. It is arranged like OVITO's window: the settings on the
right, the 2D and 3D views in the middle, the data of what is in the view below.

| Part | Where | Code | Command |
|---|---|---|---|
| Force field dock: the choice and its options, parameters for the selected or all molecules, run folders, the current molecule's grade and torsions to fit, reports | right | `gui/forcefield_panel.py` | `ff build` |
| Molecules: grade, missing groups | Parameters dock | `gui/forcefield_tables.py`, `md/ff_census.py` | `ff coverage` |
| One molecule: every value with its source, linked to the atoms in the views | Parameters dock | `gui/forcefield_tables.py`, `md/ff_compare.py` | `ff report` |
| Compare: molecules, force fields or run folders side by side | Parameters dock | `md/ff_compare.py` | `ff compare` |
| Fits: a torsion against its scan, and fits to liquids | Parameters dock | `gui/forcefield_fits.py`, `md/torsion_profile.py`, `md/ff_fits.py` | `ff torsion`, `ff fits` |
| Published values | Parameters dock | `md/ff_catalog.py` | `ff list` |

Three choices were made while building. Selecting a molecule gives it its parameters at once when the force field runs in the program itself; OpenFF, GAFF2 and LigParGen
wait for a button. A row made this way is a look and follows the form, so that trying options does not fill the table. And a molecule is typed from its SMILES, as an MD set-up types it, so the
numbers are those a run would get; the atoms are matched to the conformer in the view by their bonds.

## What it is for

Simulate asks "what does this system do?" and works on one molecule and its runs. This workspace asks "are these parameters good enough, and what would make them better?" It
works on one force field across many molecules. It gets its own place on the activity bar (decided 2026-11-28), after Simulate.

## The four views, as planned

1. **Coverage.** (Built, except what is published for a selected group.) A list of molecules, from the Molecules dock or a file, with each one's grade and missing groups. Beside it the groups, sorted by how many molecules need each (`scripts/ff_census.py`
   moved into the package). Selecting a group shows its molecules and what is published for it.
2. **Parameters.** (Built.) One molecule in 3D and its table: kind, value, source, status. Published values are plain, fallbacks are coloured, and clicking a row marks the atoms. The grade stands at the top in words.
   The charges can be computed again with another scheme and compared side by side.
3. **Fit.** (The plot is built, the button and the fit are not.) The torsions to fit, the most important first. One button makes the scan of the selected bond as Calculate jobs. The plot shows the scan, the present torsion and the fitted one. Accepting
   writes an overrides file with its source.
4. **Validate.** (Not built.) The liquids of a group with measured density and heat of vaporization, the runs as Simulate jobs, and a pass or a fail against the marks in docs/FORCEFIELDS.md. Below it the refit tools:
   gradients, the next step, the surrogate's best set.

## Rules

- The grade is shown wherever a molecule's name is, never only in a tooltip.
- "Validated" is a separate mark from "published". It appears only when a liquid with that group has passed, and links to the run.
- A fallback never turns into a published value by itself. Only a person moves a group into `oplsaa-pf`, with its runs.
- A force field that was fitted here gets a name, a version, its training liquids and its held-out liquids. It never replaces one that ships.
- No new engine: the window calls `md.ff_any`, `md.reweight`, `md.ff_surrogate` and the job queue, as the command line does.

## What has to exist first

1. The relaxed torsion scan as a Calculate task ("Scan, not yet" today) and a fit of V1 to V4 to it.
2. The census as library code with a test. Done (`md/ff_census.py`).
3. One group taken through the whole path by hand, so that the window follows a path that worked. C-Cl beside C-F is the cheapest: three liquids with measured densities and heats of vaporization.

## Order of building

Views 1 and 2 first: they only read, and they are useful alone. Then 3, then 4. Next is the scan as a Calculate task, which the rest of view 3 needs.

## Open questions

- Is a group's pass mark the same for a surfactant tail as for a refrigerant?
- Where do fitted sets live, so that both computers see them: beside the settings, or in the runs folder?
