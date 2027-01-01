---
title: Molecular dynamics, from a molecule to a number
order: 35
keywords: molecular dynamics, md, film on water, interfacial tension, oil and water, surface pressure, water model, force field fitting, refit, gradients, reweighting, viscosity, self-diffusion, diffusion coefficient, methods section, references, bibtex, checklist, publish, supporting information, surface tension, liquid slab, bulk liquid, density, heat of vaporization, solubility parameter, thermal expansion, compressibility, force field, oplsaa, opls-aa/pf, hydrofluoroether, hfe, ether, charges, torsions, lammps, openmm, box size, replica, error bar, campaign, overrides, pull, graphite, desorption, simulate, how long
---

This chapter takes one liquid from a SMILES to a surface tension you can put in a table: which kind of run answers
which question, choosing and testing a force field, setting the run up, how long it takes, reading the report, and what
to do before trusting the number. The panel's buttons are in
[the tour of the workspaces](20-workspaces.md#simulate-molecular-dynamics); what a failed run means is in
[Troubleshooting](60-troubleshooting.md#md-runs); the physics is in the Methods guide, starting with
[surface tension from MD](methods:st-overview).

## Which run answers which question

| You want | Set up | Report | About how long |
|---|---|---|---|
| the density, the heat of vaporization, the solubility parameter, the thermal expansion, the compressibility | a **bulk liquid** (`md bulk-liquid`) | `md bulk-properties` | an hour on a GPU |
| the viscosity and the self-diffusion coefficient | a **bulk liquid that flows** (`md transport`) | `md transport-properties` | an hour or two on a GPU |
| the surface tension of the pure liquid | a **liquid slab** (`md liquid-slab`) | `md surface-tension` | 5 to 8 hours on a GPU, days on a CPU |
| the surface pressure of a surfactant on water, and how it stands there | a **film on water** and clean water (`md water-slab`) | `md water-slab-properties` | a few hours each on a GPU |
| the interfacial tension between water and another liquid | **water and another liquid** (`md water-slab --oil`) | `md water-slab-properties` | a few hours on a GPU |
| the free energy of solvation in water or another liquid, log Kaw, a vapour pressure | **one molecule in a liquid** (`md solvation`) | `md solvation-energy` | an hour or two on a GPU |
| how strongly one molecule gathers at the surface of water (K_ia) | **one molecule through the surface of water** (`md water-surface`) | `md surface-energy` | a few hours on a GPU |
| the force and work to pull a molecule off graphite | a **molecule on a surface** (Build > Surface builder..., `md smd`) | `md parse` | minutes |

What QuantaBench does not set up yet: an ion with its shell of water, a mixture, two liquids that are both not water, or a polymer melt.
The templates list them as planned (`quantabench-cli md templates`). A liquid slab's surface tension is a pure liquid's
against its own vapour, not that of a PFAS solution in water; for that, take a film on water
([the recipe](25-how-do-i-calculate.md#a-film-on-water)).

"About how long" is for a gaming-class GPU. Your own numbers come from the MD benchmark
([MD: ns per day](40-your-computers.md#md-ns-per-day)): `quantabench-cli md estimate DIR` then says how long a folder
takes on each of your computers.

## Start with the bulk liquid

A slab gives you one number after a night. A bulk liquid gives you two that are easy to check after an hour, the density
and the heat of vaporization, and a force field that misses those will miss the surface tension too: σ grows with about
the fourth power of the density, so a liquid that is 5 % too thin comes out about 20 % low in σ. So:

1. **Find what is measured.** Tools > Measured properties..., or

   ```
   quantabench-cli measured "CCCCCF"
   ```

   lists the density, the surface tension and the heat of vaporization from journal articles and handbooks, with the
   spread between them ([Measured properties](../../../docs/MEASURED_DATA.md)).
2. **Check that the force field can type the molecule.** In the Simulate dock's Force field step, **Check typing**; or
   just write the folder: a molecule it has no published parameters for is refused, with the group that is missing.
3. **Write and run it**, with the measured values beside, so the report compares. `--refs measured` looks them up (in the
   window, the box in the Protocol step); `--density-ref` and `--dhvap-ref` give your own. The report calls a value
   "measured" only when it was looked up, and then names its source. A number you give is a "reference value given at
   set-up" there, with your `--ref-note`, so say in the note where it is from:

   ```
   quantabench-cli md bulk-liquid --smiles CCCCCF --name fluoropentane --refs measured -o fluoropentane-bulk
   quantabench-cli md run fluoropentane-bulk
   quantabench-cli md bulk-properties fluoropentane-bulk
   ```

4. **Read it.** The density within 1 to 2 % and the heat of vaporization within 1 to 2 kJ/mol of the measured values is
   what a good force field reaches. If it is further off, a slab run will only confirm it.

Two things to know about the heat of vaporization. The gas and the liquid must come from the same engine and time step,
which is why one folder runs both: at 1 fs the potential energy of the C-H bonds is about 2 kJ/mol high in either phase,
and it cancels only in the difference. And the number leaves out small corrections (polarization, quantum vibrations,
the vapour's non-ideality), together a kJ/mol or so.

**Does it also move like the real liquid?** The density and the heat of vaporization do not tell. The
[viscosity](25-how-do-i-calculate.md#viscosity-and-self-diffusion) does, and it is a hard test: it feels the density ten
times over.

## Choosing a force field

| Force field | For | Not for |
|---|---|---|
| `oplsaa`, the default | alkanes, perfluoroalkanes, benzene and fluorobenzenes | anything else: it says what is missing |
| `oplsaa-pf` | the same and fluorotelomer-like chains, fluoroaromatics, alkyl fluorides, alcohols and fluoroalcohols, dialkyl ethers, open-chain perfluoroethers and hydrofluoroethers such as HFE-7000 to HFE-7500, from published parameters, with a few fitted torsions beside an ether O | molecules with a group nobody has published |
| `oplsaa-any` | any organic molecule: published numbers where there are some, marked stand-ins elsewhere, and a grade | results you want to rely on, unless the grade is "all published" and the liquid was checked |
| `ligpargen-cm1a-lbcc` | LigParGen's values for a neutral organic molecule, to compare with the others; needs your own LigParGen 3 | results you want to rely on: not validated for fluorinated liquids |
| `ligpargen-cm1a-lbcc-wjlj` | the same with `oplsaa-pf`'s Lennard-Jones on the perfluoroalkyl C and F, to see what those do: a mix made here, not LigParGen's output | results you want to rely on, for the same reason |
| `openff` | most organic molecules | not tested here on perfluorinated liquids |
| `gaff2` | most organic molecules | perfluorinated chains: perfluorohexane's σ came out 2.6 times too high |

To see what a molecule gets from any of these, value by value and side by side, open the Force fields workspace
([its chapter](37-force-fields.md)) or use `quantabench-cli ff compare`.

Leave the choice alone and QuantaBench takes `oplsaa`, or `oplsaa-pf` where only that one types the molecule, and records
which. `openff` and `gaff2` need a conda environment of their own ([docs/ENGINES.md](../../../docs/ENGINES.md)). LigParGen is the Jorgensen
group's program, with their terms: [when it is not found](60-troubleshooting.md), and [what to cite](methods:ligpargen).

How well OPLS-AA/PF does depends on the class of molecule. In QuantaBench's own slabs perfluorohexane came out 2.4 %
above the measured σ and perfluoromethylcyclohexane 13.5 %, part of it because of the box (below); alkanes with one
fluorine come out too thin, so their σ is low. That is why the bulk liquid comes first.

A hydrofluoroether has no published OPLS-AA set of its own. `oplsaa-pf` joins two published halves at the oxygen, OPLS-AA's
ether and the perfluoroethers', and says so when it writes the folder:

```
quantabench-cli md bulk-liquid --smiles "COC(F)(F)C(F)(F)C(F)(F)F" --name hfe7000 --density-ref 1.404 -o hfe7000-bulk
```

```
  note: recipe (transferred): hydrofluoroether: OPLS-AA's ether and alkyl groups on one side of the O, ...
  Pre-flight checks: 0 errors, 1 warning, 1 note, 12 passed
      warning: Missing or guessed parameters: hfe7000 (oplsaa-pf): 3 parameters not the force field's own value for this group: ...
```

The warning is the point: `transferred` means that no article tested this combination.

HFE-7000's density came out at 1.402 ± 0.005 g/cm³ against the measured 1.404, in one short run. Its heat of vaporization
and surface tension, and the branched HFE-7300 and HFE-7500, have not been compared yet, so run the bulk liquid of yours
before a slab. Refused: an O next to a CHF or CHF2 group, in a ring, on a benzene ring or beside a C=O. More in [the MD force fields' chapter](methods:mdff-overview) and
[docs/FORCEFIELDS.md](../../../docs/FORCEFIELDS.md).

**Perfluoroethers have refitted torsions.** With the published torsions the bonds beside the O have barriers of 9 to 13
kcal/mol, where quantum chemistry gives 3 to 5. They do not turn at room temperature, so the liquid keeps the shapes it was
built with. A perfluoroether, that is a molecule of carbon, fluorine and open-chain ether O only, therefore gets five torsions
refitted to quantum chemistry. Any other molecule, a hydrofluoroether included, keeps the published ones. Choose a set yourself
with `--ether-torsions black2017` (published) or `refit2026`, or with **Perfluoroether torsions** in Simulate's Force field
step. The refit is labelled `transferred`, so compare the density with a measured one before a slab. Runs set up with
QuantaBench 0.4.0 or earlier have the published set unless you asked for the refit, and they keep it. For a study that
compares runs, use the same set in all of them; the README of every run folder names it.

### A molecule that nothing here covers

```
quantabench-cli ff build "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F" -o butyl_hfb
```

This gives any organic molecule a set of OPLS-AA parameters and tells you where each number comes from. A molecule can also be a name or a file. The most
important line is the grade:

- **All published**: every number comes from a published table. That is where the numbers come from, not a promise that this liquid was tested.
- **Some fallbacks**: some numbers are borrowed from the nearest group or were fitted by QuantaBench, or the charges were computed.
- **Mostly fallbacks**: half or more of the terms are borrowed. Use it to see something move, not to measure.

The first time, it downloads a table of published values from the foyer project (0.4 MB). A computer without internet takes it from a file:
`quantabench-cli ff table --file oplsaa.xml`.

The folder has the report (`ff_report.md`), the same as a table for other programs, and `torsions_to_fit.json`: the rotations that need a fit to quantum
chemistry, the most important first. Fitted values go into `overrides_template.json`, which the runs take with `--overrides`.

[The Force fields workspace](37-force-fields.md#what-one-molecule-gets) shows the same in the window, and **Fits** there draws a fitted torsion against
its scan.

To run the molecule, choose the force field by name; QuantaBench never picks this one by itself:

```
quantabench-cli md bulk-liquid --smiles "CCCCOC(=O)C(F)(F)C(F)(F)C(F)(F)F" --name butyl_hfb --ff oplsaa-any -o run
```

The grade then stands in the run's README, in its reports, in the checks before the run and in the methods paragraph. Compare the density and the heat of
vaporization with measured values before you believe anything else. The charges need xtb; without it simpler ones are used, and the report says so.
It works for dodecyl sulfate and other alkyl sulfates and sulfonates too: `md water-slab --ff oplsaa-any`. Silicon and metals are not covered. In Simulate, choose it in the
Force field step; where the charges come from is under More options.

### Trying other parameters

`--overrides FILE.json`, or **Parameter overrides** under More options in the Simulate dock's Force field step, replaces
Lennard-Jones parameters, charges or torsions for one run, without touching the force field:

```json
{"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"},
 "dihedrals": {"F-CT-CT-HC": [0.0, 0.0, 0.3, 0.0]},
 "lj": {"opls_956": {"epsilon": 0.066, "sigma": 3.5}},
 "source": "test: a larger C-F dipole in CH2F"}
```

- **`charges`:** by atom type, in e. The balance type takes up the difference, so the molecule stays neutral. Or every
  atom's charge in the molecule's own order: `{"atoms": [...]}`.
- **`dihedrals`:** by the four atom classes, the four OPLS coefficients V1 to V4 in kcal/mol. For the Fourier style of
  GAFF2, OpenFF, the hydrofluoroethers and the perfluoroethers with the published torsions, a list of `[K, n, phase]`.
  `ff.params` names the style.
- **`lj`:** by atom type, ε in kcal/mol and σ in Å. A perfluorinated ring shares its types with the chains. To change the ring alone, use
  `ring6_C` for the carbons of a ring of six and `ring6_F` for the F on them (`ring5_C` and `ring5_F` for a ring of five). These names work
  with the force fields `oplsaa`, `oplsaa-pf` and `oplsaa-any`.

Every replaced value is recorded with the old one, in `ff.params` too, and the report's force field line says that it
was overridden, so a trial never passes for the real thing. A section the file misspells is an error, not ignored.
`md liquid-slab`, `md bulk-liquid`, `md transport`, `md water-slab`, `md solvation` and `md water-surface` take the
option, and Simulate has it under **Force field > More options**. Test a change on the bulk liquid first
([the recipe, with what the folder then says](25-how-do-i-calculate.md#a-force-field-that-fits-your-liquid)).

### Which parameter to change

One run can answer that for all of them at once, if it saves frames (`--frames-ps 5`, on OpenMM):

```
quantabench-cli md bulk-liquid --smiles CCF --name etf -o etf --engine openmm --frames-ps 5 \
    --density-ref 0.8175 --dhvap-ref 20.10 --temperature 235.5
quantabench-cli md run etf
quantabench-cli md ff-gradients etf
```

The table lists every parameter, the strongest first, with what 1 % of it, or 0.01 e, does to the density and the heat of
vaporization. A parameter that moves both the way you need is a candidate; one that moves neither is not worth a run.
Then ask what the run would have given with another value:

```
quantabench-cli md ff-reweight etf --set epsilon:opls_956=+1%
```

This is good for a percent or two. Beyond that too few frames carry the answer, which the report says, and the straight
line beside it is only a direction. To let several liquids decide together:

```
quantabench-cli md ff-step etf butf pentf --params 'epsilon:opls_956' 'sigma:opls_956' -o step1
```

A perfluorinated ring has names of its own here too, such as `epsilon:ring6_C`, even in a run that was made without them. Only a run that gave the
CF2 and the CF of a ring different values cannot be read that way.

`step1` gets a report and one overrides file per liquid for the next runs. Those runs are the test, and so is a liquid that
you left out of the fit. How it works: [the Methods guide](methods:md-ff-fit).

After a round or two you have runs at several sets of parameters. Give them all to one command, the ones that missed as well:

```
quantabench-cli md ff-surrogate etf etf-2 etf-3 butf butf-2 pentf --next 3 -o round3
```

It learns how each liquid's density and heat of vaporization depend on the parameters that differ among the runs, and finds the set that
should fit all the measured values best. Read the end of the report first: there every run is predicted from the others, and if
that fails, so does the rest. `round3` gets the overrides of the best set and of two more that could still turn out better.
`--at epsilon:opls_956=0.09` says what to expect anywhere else. How it works: [the Methods guide](methods:md-ff-surrogate).

## Setting up a slab

![The Simulate workspace with a liquid slab of perfluorohexane](img/simulate.png)

In the Simulate dock choose **Liquid slab**, press **Use selected**, and in the Protocol step take the template **Liquid
slab, the validated σ recipe**. On the command line:

```
quantabench-cli md setup --template liquid-slab-validated --smiles "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name c6f14 -o c6f14_r1
quantabench-cli md run c6f14_r1
```

What it sets, and when to change it:

- **The box: 40 x 40 Å**, a film 100 Å thick with 50 Å of vacuum on each side, about 10,000 atoms. Small boxes read
  high: over the liquids tested the 40 Å box adds about 1 mN/m. Either subtract that (0.95 ± 0.33 mN/m, and say so) or
  run a larger box, which costs in proportion to its area.
- **The vacuum:** 75 Å for a liquid that boils near room temperature.
- **The time step: 1 fs.** A molecule without hydrogen may run at 2 fs (template `liquid-slab-2fs`). Anything with a C-H
  bond is refused there.
- **Multiple time stepping: 4/2 fs for a molecule without hydrogen at 2 fs on OpenMM.** The bonded forces and the
  thermostat go every 2 fs, the nonbonded forces every 4 fs. This is the default since 2026-12-24 and nothing you have
  to set. A molecule with hydrogen runs at 1 fs with every force every step, as before. On perfluorodecalin and
  perfluorodibutyl ether the surface tension agreed with plain 2 fs within the errors (−1.7 ± 1.8 and −0.4 ± 1.2 mN/m)
  and the density within 0.04 %, and the slabs ran about 1.1 times faster on the workstation. Two runs each way cannot
  show a shift under about 2 mN/m, so the density is the sharper check. To turn it off choose Off under Multiple time
  stepping in the Protocol step, or give `--mts off`. The Review and the folder's README.txt say what was chosen and
  why. A folder that already exists runs as it was written.
- **The conformers the molecules start in: auto.** A molecule with a backbone torsion (a chain it can bend) starts
  from up to 8 low-energy conformers, mixed by their MMFF94s energies. A rigid one starts from one. Before 2026-12-24
  every molecule started in the same conformer, and a torsion that cannot cross its barrier during the run then kept
  it: two builds of perfluorodibutyl ether were two different liquids. The mix is a hedge, not the liquid's own
  populations, because MMFF94s is not the force field of the run. `--conformers 1` gives the old start. The report
  checks whether the backbone torsions moved ([Reading the report](#reading-the-report)).
- **A ring in another shape.** A ring may keep the shape it starts in for the whole run, and MMFF94s does not always put
  the right one lowest. Build the molecule first, then start from that run: add `--conformers 1 --conformers-from
  RUN_FOLDER` to `md liquid-slab` or `md bulk-liquid`, and every molecule has that run's lowest conformer. In a bulk liquid
  the gas copies start in it too, so the heat of vaporization compares like with like. To look for
  twisted six-membered rings, build with `--ring-conformers thorough --window 15`, and look at the ring before you use it.
  In 0.4.0 and earlier that search could also turn one cis/trans isomer into the other. The start leaves such conformers of an
  older run out and says how many.
- **Stereo.** If the SMILES leaves a stereocentre or a ring's cis/trans open, the build warns, names the isomer it
  built and builds the same one for every seed. Write `@` and `@@` into the SMILES to choose
  ([Troubleshooting](60-troubleshooting.md#md-runs)).
- **The length:** 1 ns of bulk liquid, 2 ns for the slab to settle, 10 ns of production. Below 7 ns of production the
  report warns.
- **Long-range dispersion: LJ-PME**, not a cutoff. With a 12 Å cutoff perfluorohexane's σ came out 31 % lower, even
  after a tail correction ([why](methods:st-long-range)).
- **The seed:** a second run with another seed (a **replica**) is the honest test of the error bar. Two per liquid is a
  good habit.

**Check** (or `quantabench-cli md check DIR`) lists what the pre-flight checks think of the folder before you spend a
night on it.

## Running it

**Write and run** starts the folder as a job, and `quantabench-cli md run DIR` does the same from a terminal. The run
does not need the window: close it, and the next window finds the run again. `md pause DIR` stops it at a checkpoint
and `md resume DIR` goes on, on the same computer or, for an OpenMM run, on another one that sees the folder.

A folder can hold results that its `run.json` knows nothing of: the engine was started by hand instead of with
`md run`, or the computer restarted before the first record was written. `md status DIR` says so. `md run` then
refuses, because it would begin at step 0 and write over them. `md resume` goes on from the newest checkpoint that
fits the results, cuts the output files back to that step so that nothing is counted twice, and records the
segment. When no checkpoint fits, it refuses too and changes nothing.

While it runs, the Runs step plots what it has measured so far: for a slab the surface tension, one point per 0.25 ns,
with the running mean and its error from the end of the settling time (the dotted line) on, and a dashed line at the
value to compare with when the folder has one (the line under the plot says whether it was looked up, "measured", or "given"). A mean that still drifts after 5 ns of production needs a longer run, not a
closer look.

![A slab's surface tension converging in the Runs step](img/simulate-runs.png)

`md status DIR` shows the speed, the time left and any alerts in a terminal. One MD run at a time on a computer's GPU is
the rule: two share the card and both take longer. For several runs in a row, **Add to queue** puts the selected run into the
[run queue](30-running-jobs.md#many-md-runs-one-after-another), which goes on when the window is closed.

**Many liquids** are a [campaign](../../../docs/CAMPAIGNS.md): one `campaign.json` with the liquids, the box sizes and
the number of replicas, a folder that your computers sync, and `quantabench-cli campaign work DIR` on each of them. It
hands out the runs, repeats one that blew up with a new seed, adds a third replica when two disagree, and keeps a table
with one row per liquid. View > Campaigns shows it.

## Reading the report

`quantabench-cli md surface-tension DIR` (**Surface tension** in the Runs step) writes `surface_tension.md` and
`surface_tension.json` into the folder. In the order to read it:

1. **The checks.** Every line should say ok. A `warn` names what to look at; the table in
   [Troubleshooting](60-troubleshooting.md#md-runs) says what each one means.
   One of them, **backbone torsions moved**, compares every molecule's chain torsions at the start and at the end. A
   warning there means the liquid may have kept the conformers it started from, and the number may depend on the start.
2. **The density in the middle of the slab** against the bulk run's and the measured one. If the density is off, the
   surface tension is too, for the same reason.
3. **σ ± its error.** The error is statistical: how much the mean would move if you ran the same model again. It does not
   say how good the model is. With replicas, use the spread between them as well: when it is larger than the error bars,
   believe the spread.
4. **The frame check** (OpenMM): the same frames evaluated in double precision. An offset much smaller than the error
   bar is fine.
5. **The second estimate** by the [test-area method](methods:st-other-routes), where the GPU has double precision. The
   two routes should agree within their errors.

**Structure...** beside it reads the same run's frames and says how the liquid is built: which groups the vapour sees,
how bent the chains are, how many neighbours a molecule has:
[How a liquid is built](25-how-do-i-calculate.md#how-a-liquid-is-built).

### Before you publish the number

- At least two replicas, and the box correction or a larger box, named in the text.
- Replicas that agree. **Compare repeats...** in the Runs step puts them side by side and flags two that differ too much, or
  that were built as different isomers or from conformers that never mixed:
  [How do I check that my repeats agree?](25-how-do-i-calculate.md#how-do-i-check-that-my-repeats-agree)
- The force field's own record: the density and heat of vaporization of this liquid, and σ of a close relative that has
  been measured.
- The measured value's own spread. Two careful laboratories differ by several tenths of a mN/m, and old values for
  impure samples by more. **Measured properties** shows the values side by side with their articles.
- What you did not vary: the force field, the cutoff, the temperature.

### Writing it up

**Write up...** in the Runs step (or `quantabench-cli md write-up DIR...`) turns finished runs into the parts of a paper:

- **the methods paragraphs**, with every setting the folders recorded (the force field, the boxes, the stages, the engine
  and its version, the analysis), stated once and as a range where the runs differ;
- **the references** behind them, the force field's own included, as numbers, as author and year, or as BibTeX;
- **a results table**, the replicas of a liquid pooled, beside the measured values;
- **a checklist** of what a reviewer asks. *Fix* means before the numbers go out: a liquid with one run, a production
  that has not settled, an input file that is gone. *Say* means that it belongs in the text: the box size, changed
  parameters, where the measured values come from.

![The write-up window with one finished slab of perfluorohexane](img/write-up.png)

The window starts with the selected run and its replicas; tick more, or **Add folder...** for a campaign. On the command
line, name the campaign's `runs` folder:

```
quantabench-cli md write-up my-campaign/runs --finished -o methods.md --csv table_s1.csv --bib methods.bib
```

It writes only what the folders say. Read it against what you did, and put the liquids' proper names in place of the
short ones. `run.json` and `liquid_setup.json` hold everything it was written from.

## A molecule pulled off a surface

The [Surface builder](20-workspaces.md#simulate-molecular-dynamics) puts the selected molecule on a graphite slab; move
it with the mouse, then **Export LAMMPS SMD setup...** and run the folder. `quantabench-cli md parse DIR` gives the peak
force and the work of detachment. Two cautions: the molecule is rigid and there is no water, so this compares molecules
and is not an adsorption energy from solution; and the work depends on the pulling speed, so compare runs at the same
speed.
