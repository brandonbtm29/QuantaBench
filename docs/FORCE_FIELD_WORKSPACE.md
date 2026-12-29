# Design note: the Force Fields workspace

2026-12-25. FF-PIPE's window. Nothing here is built. The parts it would show exist on the command line: `ff build`, `ff report`, `md ff-gradients`, `md ff-step`, `md ff-surrogate`.

## What it is for

Simulate asks "what does this system do?" and works on one molecule and its runs. This workspace asks "are these parameters good enough, and what would make them better?" It
works on one force field across many molecules. It gets its own place on the activity bar (decided 2026-11-28), after Simulate.

## The four views

1. **Coverage.** A list of molecules, from the Molecules dock or a file, with each one's grade and missing groups. Beside it the groups, sorted by how many molecules each unlocks (`scripts/ff_census.py`
   moved into the package). Selecting a group shows its molecules and what is published for it.
2. **Parameters.** One molecule in 3D and its table: kind, value, source, status. Published values are plain, fallbacks are coloured, and clicking a row marks the atoms. The grade stands at the top in words.
   The charges can be computed again with another scheme and compared side by side.
3. **Fit.** The torsions to fit, the most important first. One button makes the scan of the selected bond as Calculate jobs. The plot shows the scan, the present torsion and the fitted one. Accepting
   writes an overrides file with its source.
4. **Validate.** The liquids of a group with measured density and heat of vaporization, the runs as Simulate jobs, and a pass or a fail against the marks in docs/FORCEFIELDS.md. Below it the refit tools:
   gradients, the next step, the surrogate's best set.

## Rules

- The grade is shown wherever a molecule's name is, never only in a tooltip.
- "Validated" is a separate mark from "published". It appears only when a liquid with that group has passed, and links to the run.
- A fallback never turns into a published value by itself. Only a person moves a group into `oplsaa-pf`, with its runs.
- A force field that was fitted here gets a name, a version, its training liquids and its held-out liquids. It never replaces one that ships.
- No new engine: the window calls `md.ff_any`, `md.reweight`, `md.ff_surrogate` and the job queue, as the command line does.

## What has to exist first

1. The relaxed torsion scan as a Calculate task ("Scan, not yet" today) and a fit of V1 to V4 to it.
2. The census as library code with a test.
3. One group taken through the whole path by hand, so that the window follows a path that worked. C-Cl beside C-F is the cheapest: three liquids with measured densities and heats of vaporization.

## Order of building

Views 1 and 2 first: they only read, and they are useful alone. Then 3, then 4. In the meantime Simulate can offer `oplsaa-any` in its force field list, with the grade beside the name.

## Open questions

- Is a group's pass mark the same for a surfactant tail as for a refrigerant?
- Where do fitted sets live, so that both computers see them: beside the settings, or in the runs folder?
