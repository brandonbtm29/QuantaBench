---
title: How do I calculate ...?
order: 25
keywords: cookbook, recipe, how to, property, conformers, pKa, protonation, dipole, homo, lumo, gap, polarizability, volume, surface area, projected area, monolayer, infrared, ir spectrum, thermochemistry, gibbs energy, electrostatic potential, esp, bond strength, bond dissociation energy, bde, weakest bond, solvation free energy, henry, partition coefficient, log kow, log p, density, heat of vaporization, solubility parameter, surface tension, surface pressure, surfactant, film on water, isotherm, surface excess, cmc, critical micelle concentration, k_ia, interfacial adsorption coefficient, surface activity, viscosity, self-diffusion, langmuir, frumkin, szyszkowski, adsorption, binding energy, sorbent, functional group, amine, quaternary ammonium, host guest, association constant, qsar, descriptors, measured value, measured column, computed column, vapour pressure, force field fitting, overrides, methods section, write-up, molecule sheet, fact sheet, data sheet, acid, base, acidity, basicity, ionization, repeats, replicas, seeds agree, compare runs, isomer, cis, trans, stereoisomer
---

Find the property, follow its recipe. Each one says where the button is, the same thing as a command, the column or
file the number lands in, and what to watch out for. The commands use a small fluorotelomer alcohol, `OCCC(F)(F)C(F)(F)F`;
put your own SMILES, name or file in its place.

In the window, **Tools > Find a property...** (Ctrl+Shift+F) is this chapter as a search: type what you want to know, in
your own words. It lists the ways to get it with how good each one is and how long it takes, shows the command for the
selected molecule, and opens the right place. The same on the command line is `quantabench-cli find "heat of vaporization"`.

![Find a property: the three ways to a liquid's density](img/finder.png)

## At a glance

| You want | Recipe | The number is in |
|---|---|---|
| the 3D structure and the conformers | [Structure and conformers](#structure-and-conformers) | `<id>.xyz`, `<id>_conformers.sdf` |
| the form a molecule has at a pH | [Charge at a pH](#charge-at-a-ph) | `charge`, `smiles` |
| the dipole, the HOMO-LUMO gap, the polarizability | [Electronic properties](#electronic-properties) | `dipole_debye_boltz`, `gfn2_gap_ev`, `qm_*` |
| the volume, the surface area, how a molecule packs | [Size, shape and monolayers](#size-shape-and-monolayers) | `vdw_volume_A3_boltz`, `proj_area_*` |
| the infrared spectrum, the free energy | [Infrared spectrum and thermochemistry](#infrared-spectrum-and-thermochemistry) | `<id>_ir.csv`, `vib_*` |
| how strong each bond is, which one breaks first | [Bond strengths](#bond-strengths) | the Bond strengths window, `bond-strengths --out` |
| where a molecule is positive or negative | [Electrostatic potential](#electrostatic-potential) | the Surfaces dock, `qm_surf_*` |
| solvation, Henry's constant, log Kow, log D | [Between air, water and octanol](#between-air-water-and-octanol) | `dG_solv_kcal`, `log_kaw`, `log_kow` |
| solvation from a simulation, a vapour pressure | [A molecule in a liquid, by simulation](#a-molecule-in-a-liquid-by-simulation) | `solvation_energy.md` |
| the density, the heat of vaporization, the solubility parameter | [Density and heat of vaporization](#density-and-heat-of-vaporization) | `density_*`, `bulk_properties.md` |
| the viscosity, how fast the molecules move in their liquid | [Viscosity and self-diffusion](#viscosity-and-self-diffusion) | `transport_properties.md` |
| the surface tension of a liquid | [Surface tension](#surface-tension) | `surface_tension.md` |
| the neighbours in a liquid, how bent its chains are, what its surface shows | [How a liquid is built](#how-a-liquid-is-built) | `liquid_structure.md` |
| whether two runs of one liquid agree | [How do I check that my repeats agree?](#how-do-i-check-that-my-repeats-agree) | the Compare repeats window, `md compare` |
| the surface pressure of a PFAS film on water, how a surfactant stands there | [A film on water](#a-film-on-water) | `water_slab.md` |
| the surface excess, the area per molecule or the CMC from measured surface tensions | [Surface tension against concentration](#surface-tension-against-concentration) | the Surface tension isotherm window |
| how strongly a PFAS gathers at the surface of water, from which concentration it lowers the surface tension | [How strongly it gathers](#how-strongly-it-gathers-at-the-surface-of-water) | `surface-activity`, `surface_energy.md` |
| the interfacial tension between water and an oil or a perfluorinated liquid | [Water and another liquid](#water-and-another-liquid) | `water_slab.md` |
| which functional group of a sorbent holds a PFAS best | [Binding to a functional group](#binding-to-a-functional-group) | the Binding energy window, `binding --out` |
| how strongly a molecule holds on to graphite, how much fits on a sorbent | [On a surface](#on-a-surface) | `md parse`, the Monolayer calculator |
| which parameter of a force field to change so that a liquid comes out right | [A force field that fits your liquid](#a-force-field-that-fits-your-liquid) | `md ff-gradients`, an overrides file |
| the methods paragraphs, references and results table of finished MD runs | [The methods section of a paper](#the-methods-section-of-a-paper) | `methods.md`, a `.bib` file |
| the pKa of an acid or a base, how much of it is charged | [How acidic, how basic](#how-acidic-how-basic) | the pKa window, `pka --out` |
| a measured value to compare with, the solubility in water | [Measured values](#measured-values) | the Measured properties window |
| everything about one molecule, to print or to send | [One page about a molecule](#one-page-about-a-molecule) | the Molecule sheet window, `sheet --out` |
| all of it for a list of molecules | [A table for many molecules](#a-table-for-many-molecules) | `descriptors.csv` |

Two habits save most mistakes. Run one molecule you know the answer for before the list. And read the `notes` column
of `summary.csv`: it says when a step fell back to another method or was skipped.

## Structure and conformers

Type the molecule in the Molecules dock, leave the Pipeline on its defaults and press **Run all** (F5).

```
quantabench-cli build "OCCC(F)(F)C(F)(F)F ftoh"
```

The Results dock lists the conformers with their relative energies and Boltzmann weights; the lowest is in `<id>.xyz`,
all of them in `<id>_conformers.sdf`. For a flexible molecule (nine or more rotatable bonds) set Conformer search to
**Auto**, which adds a CREST search: it finds shapes that random embedding misses. Which method ranks conformers
best depends on the molecule and the phase, so the default lets the rank step choose
([how, and how well](methods:conformer-ranking)).

**Watch out:** relative energies below about 0.5 kcal/mol are within the methods' error. Report the ensemble, not one
winner.

## Charge at a pH

In the Pipeline's Standardize & protonate section choose the pH. On the command line:

```
quantabench-cli build "OC(=O)C(F)(F)C(F)(F)F pfpra" --ph 7.4
```

`charge` and `smiles` in `summary.csv` are the form that was built. The rules know that perfluorinated acids and
sulfonic acids are strong; for a molecule near its pKa check the result, and build both forms if both matter
(`--no-protonate` keeps the molecule as you drew it).

## Electronic properties

Every build gives the dipole. With an xTB refinement it also gives the HOMO-LUMO gap. For numbers to publish, add the QM
(DFT) stage: it recomputes the lowest conformers with Psi4.

```
quantabench-cli build "OCCC(F)(F)C(F)(F)F ftoh" --qm wb97x-d/def2-tzvp --qm-polarizability
```

| Column | What |
|---|---|
| `dipole_debye_best`, `dipole_debye_boltz` | the dipole of the best conformer and the Boltzmann average, D |
| `gfn2_gap_ev` | the xTB gap: for trends within one kind of molecule, not to compare with a DFT gap |
| `qm_homo_ev`, `qm_lumo_ev`, `qm_gap_ev`, `qm_dipole_debye` | the DFT values |
| `qm_polarizability_iso_A3` | the DFT polarizability; `polarizability_bosque_A3` is an instant estimate for every molecule |

**Watch out:** the conformers of a flexible molecule can have very different dipoles, so use the Boltzmann average. A gap
belongs to its method; never compare gaps from two methods.

## Size, shape and monolayers

Also in every build: van der Waals volume and area, solvent-accessible area, radius of gyration, and the projected areas
(the molecule's shadow standing up, lying down and averaged). Tools > **Monolayer calculator...** turns a projected area
into the area per molecule and the most a surface can hold.

```
quantabench-cli monolayer "OCCC(F)(F)C(F)(F)F" --orientation all --surface-m2 1000
```

![The Monolayer calculator on perfluorobutanoic acid](img/monolayer.png)

With a sorbent's BET area as the surface, the answer is an upper bound of its capacity per gram. The radii set (Settings
> Surfaces & radii) changes these numbers by several percent: keep one set through a study.

## Infrared spectrum and thermochemistry

Tick **Frequencies + thermochemistry** in the Pipeline's Properties, or:

```
quantabench-cli freq "OCCC(F)(F)C(F)(F)F ftoh" --method gfn2-xtb
```

![The infrared spectrum of phenol in the Analyze workspace](img/spectrum.png)

The Spectra dock shows the spectrum, plays each vibration in the 3D view and overlays a measured one. `vib_gibbs_kcal`,
`vib_enthalpy_kcal`, `vib_entropy_cal_molK` and `vib_zpe_kcal` are the thermochemistry at 298.15 K and 1 atm.

**Watch out:** `vib_n_imaginary` must be 0, else the structure is not a minimum. The frequencies are unscaled: DFT's are a
few percent high. For a reaction, both sides need the same method.

## Bond strengths

**Tools > Bond strengths...** breaks every single bond outside a ring of the selected molecule and gives what each costs, as
a table and on a drawing with the weakest one marked:

```
quantabench-cli bond-strengths "OCCC(F)(F)C(F)(F)F" --image bonds.svg
```

![Bond strengths of 2:2 FTOH](img/bonds.png)

The number is the enthalpy at 25 °C of pulling the bond apart into two fragments in the gas phase. By default the energies
come from ωB97M-V/def2-TZVPPD (it needs Psi4), within about 1 kcal/mol of the best known values for small molecules. It
is the slow choice, and the time grows steeply with the size of the molecule: try a short one first. Two quicker choices: M06-2X/def2-TZVP, nearly
as good, and g-xTB, a minute for everything and right about the order of most bonds, but several kcal/mol too high wherever a
CF₃ group comes off. `--bond C-C` or `--bond C2-C3` breaks only those, `--no-hydrogens` leaves out the bonds to hydrogen, and
`--list FILE --out FILE` does a list.

**Watch out:** the weakest bond is where a hot molecule in the gas phase falls apart. In water, on a catalyst, or after
an electron or a radical has been added, the path is another one. How the numbers were tested is in
[docs/BOND_STRENGTHS.md](../../../docs/BOND_STRENGTHS.md).

## Electrostatic potential

Surfaces dock > **Show surface**. Without a DFT density it colours a van der Waals surface by the atomic charges, which is
a sketch. For the real one, run the QM stage with cube files (`--qm wb97x-d/def2-svp --cubes`): the surface is then the
electron density's, and `qm_surf_*` holds its statistics (the most positive and negative values, the balance between
them), which are useful in QSAR models.

## Between air, water and octanol

**Tools > Partition coefficients...** gives log Kaw with Henry's constant, log Kow and log Koa of the selected molecule in
a minute or so (it needs the xtb program):

```
quantabench-cli partition "OCCC(F)(F)C(F)(F)F"
```

How good it is depends on the molecule. For neutral PFAS log Kaw is within about 0.4 log units of the measured values,
over all kinds of molecules within about 1.2, and log Kow of PFAS comes out about a unit too low. When a close relative
has been measured, give it as well: the two share most of the error, so the answer is better, for a homologue about
0.4 log units.

```
quantabench-cli partition "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --of log_kow --like "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F=3.30"
```

![Partition coefficients of 6:2 FTOH, with the measured value of 4:2 FTOH](img/partition.png)

`--measured`, or **Compare with measured values** in the window, puts measured values beside the computed ones, each with its
source: log Kaw from Sander's compilation of Henry's law constants, log Kow from PubChem's records. For a PFAS the log Kaw values
can lie two units apart, so read them before you call either side wrong. A relative without its value (`--like SMILES`, or
**Look up**) gets it from there.

For an acid or a base add its [pKa](#how-acidic-how-basic) and the pH: only the neutral form evaporates or dissolves in octanol, so log D falls by
one unit per pH unit past the pKa. The method, its accuracy per class of molecule and the PFAS it was tested on are in
[docs/PARTITION.md](../../../docs/PARTITION.md).

A third way rests on a force field instead of a continuum: [one molecule switched off in a simulation](#a-molecule-in-a-liquid-by-simulation).

The **solvation free energy** of many molecules, conformers optimized in each phase, comes from a build in two phases:
`--phases gas,water` writes `paired.csv` with `dG_solv_kcal` and every other property's shift between the phases. It uses
the [ALPB](methods:alpb) model, which is fine for geometries and shifts but makes perfluoroalkyl chains far too soluble:
for PFAS take the partition recipe.

`logp_crippen` in every build's descriptors is a group-contribution log Kow: instant, and unreliable for PFAS.

## How acidic, how basic

Whether a molecule is charged decides most of what it does in water: whether it evaporates, how it holds on to a resin, whether it
gathers at the surface. Select it and open **Tools > pKa...**, or:

```
quantabench-cli pka "OC(=O)C(F)(C(F)(F)F)OC(F)(F)C(F)(F)C(F)(F)F" --ph 7.4
```

Every acidic hydrogen gets its pKa and every basic nitrogen the pKa of its cation, each with the mean error for that kind of group, and
the share that is charged at your pH. It takes seconds: the energies are GFN2-xTB's, and a straight line for each kind of group, fitted to
IUPAC's measured values, turns them into pKa.

![The pKa of an amino acid with a perfluoroalkyl chain](img/pka.png)

The error depends on the group: about 0.4 for carboxylic acids and phenols, 0.8 for amines, 1.2 for alcohols. Ten perfluorinated and
fluorotelomer acids that the line never saw came out within 0.3 of their measured values on average.

Three things to know. Each number is for its own group with the rest of the molecule neutral, so the second proton of a diacid is harder to
lose than its number says. A strong acid (sulfonic, or an N-H between two sulfonyls) gets no number: it is an anion at every pH you will meet.
And a pKa from the line should be looked at beside a measured one, which `--measured`, or **Compare with measured values**, fetches. With a
measured relative (`--like SMILES=VALUE`) only the difference between the two is computed:

```
quantabench-cli pka "OC(=O)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F" --like "OC(=O)C(F)(F)F=0.03"
```

The method, the lines and the tests are in [docs/PKA.md](../../../docs/PKA.md).

## Density and heat of vaporization

- **An estimate, at once:** every build has `density_girolami_g_cm3` and `density_packing_g_cm3`, good to about 5 %
  for ordinary organic liquids.
- **From molecular dynamics:** set up a **Bulk liquid** in the Simulate dock, or:

  ```
  quantabench-cli md bulk-liquid --smiles "OCCC(F)(F)C(F)(F)F" --name ftoh -o ftoh-bulk
  quantabench-cli md run ftoh-bulk
  quantabench-cli md bulk-properties ftoh-bulk
  ```

  It gives the density, the heat of vaporization, the solubility parameter, the thermal expansion and the
  compressibility with their errors, in about an hour on a GPU.

[Molecular dynamics, from a molecule to a number](35-molecular-dynamics.md#start-with-the-bulk-liquid) goes through it.

## Viscosity and self-diffusion

How easily the liquid flows, and how fast its molecules wander in it, from one run:

```
quantabench-cli md transport --smiles CCCCCC --name hexane -o hexane-flow
quantabench-cli md run hexane-flow
quantabench-cli md transport-properties hexane-flow
```

or **Bulk liquid (viscosity, self-diffusion)** in the Simulate dock, with **Viscosity** in its Runs step. A weak force keeps
the liquid flowing at three strengths; the report compares them and says when the flow was too strong or the run too short.
It takes about as long as the bulk liquid. Run that one first: a density that is 1 % off puts the viscosity off by about
10 %. For a liquid as viscous as water or more, add `--flow-ns 5`. How it works:
[the Methods guide](methods:md-transport).

`quantabench-cli measured SMILES` lists measured viscosities to compare with (`--viscosity-ref`).

## Surface tension

- **An estimate:** `parachor_sugden` with a density gives σ ≈ (P ρ / M)⁴ ([Sugden's parachor](methods:parachor-sugden)):
  rough, and as good as the density.
- **From molecular dynamics:** a liquid slab, about a night on a GPU.

  ```
  quantabench-cli md setup --template liquid-slab-validated --smiles "OCCC(F)(F)C(F)(F)F" --name ftoh -o ftoh-slab
  quantabench-cli md run ftoh-slab
  quantabench-cli md surface-tension ftoh-slab
  ```

Run the bulk liquid first, and read
[the chapter on MD](35-molecular-dynamics.md#reading-the-report) before you report the number. This is the pure liquid's
surface tension; for a surfactant at the surface of water take the next recipe.

## How a liquid is built

A finished surface-tension slab knows more than its surface tension. Select it in the Simulate dock's Runs step and press
**Structure...**, or:

```
quantabench-cli md structure ftoh-slab
```

![The structure window: the radial distribution functions of liquid octane and the report](img/structure.png)

It reads the frames the run saved, in about a minute, and gives three things:

- **Neighbours.** How many other molecules each one touches, and the distances at which its atoms meet those of others,
  as g(r) curves: 1 means no more than chance.
- **Shape.** The share of the backbone's torsions that are gauche, one by one along the chain, and how long the
  molecules are.
- **The surface.** Which groups the vapour sees, against a cut through the middle of the liquid. A ratio of 1.2 for
  CH3 means that a fifth more of the surface is methyl than chance would put there. Then how wide the surface is,
  and whether the molecules lie flat in it.

Several folders give one table, to compare liquids or force fields. The curves are in `liquid_structure_*.csv`.

The shape is a test of the force field, because it has been measured. OPLS-AA keeps alkyl chains too straight: about 20 %
gauche in octane, where X-ray scattering found 45 ± 8 % in alkanes from heptane to eicosane. How it works, and the
articles: [the Methods guide](methods:md-structure).

## How do I check that my repeats agree?

Two runs of one liquid with different seeds should give the same density and the same surface tension within their errors.
When they do not, the runs are often not repeats at all. Select one of them in the Simulate dock's Runs step and press
**Compare repeats...** (or **Tools > Compare MD repeats...**), or:

```
quantabench-cli md compare runs/ftoh_r1 runs/ftoh_r2
quantabench-cli md compare runs
```

The second form takes a folder of runs, a campaign's for example, and sorts them into liquids itself.

![The Compare repeats window on made-up runs: one liquid built as two isomers, one that agrees, one whose chains started differently](img/repeats.png)

Each liquid gets a table with one row per run: seed, σ, density, the width of the interface, the speed, and a **Flags**
column. `ok` means nothing was found. Otherwise it names what differs:

- **density.** The two densities are more than 0.3 % apart, and more than four of their combined errors.
- **sigma.** The surface tensions are more than three combined errors apart.
- **isomer.** The two boxes hold different stereoisomers. This happens when the SMILES leaves cis and trans open: each
  build picks one. Write the isomer you mean into the SMILES and run it again.
- **torsion.** A torsion of the backbone ends in different shapes in the two runs, say all trans in one and half gauche
  in the other. The text says whether the runs also started that way. If they did, the chains never turned during the
  run, and the two runs are two different liquids. Start from several conformers (`--conformers 5`) or melt and cool
  the box first (`--anneal-temperature`).
- **seed.** Two runs with the same seed are one run twice.

Under the flags the window lists the **settings that differ** between the runs, such as the time step or the precision.
A difference you meant to make shows up there and explains a flag. The two plots show σ and the density of each run with
their error bars. The grey band in the density plot is 0.3 % wide.

A flag is a reason to look, not a verdict. The window and the command change nothing in the run folders. In a
[campaign](../../../docs/CAMPAIGNS.md), the status table has a Repeats column with the same flags.

## A film on water

How much a PFAS (or another surfactant) lowers the surface tension of water at a given coverage. The same number of
molecules stands on both surfaces of a layer of water, and a layer of clean water is what it is compared with:

```
quantabench-cli md water-slab -o clean
quantabench-cli md water-slab --smiles "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name PFBS --area 60 -o pfbs-60
quantabench-cli md run clean
quantabench-cli md run pfbs-60
quantabench-cli md water-slab-properties clean pfbs-60 --csv isotherm.csv
```

or **Film on water** in the Simulate dock, with a button of the same name in its Runs step:

![The Simulate dock set to a film on water, with the area per molecule, the water model and the counter-ion](img/simulate-film.png)

The report gives the surface tension,
the surface pressure (clean water less film), how many molecules are still at the surface, the area each has there, how upright
they stand, and the density of water, heads, tails and ions through the layer. More folders at other areas make the isotherm.

Three things to know:

- **You choose the coverage.** The run does not say which concentration in the water would make it; a measured
  curve does ([next recipe](#surface-tension-against-concentration)).
- **One clean layer serves every film** with the same water model, temperature and box. It takes as long as a film: a liquid
  slab's time, so a few hours on a GPU. It needs OpenMM.
- **What can be typed:** sulfonates such as PFBS and PFOS, fluorotelomer alcohols and other neutral molecules of OPLS-AA/PF.
  PFOA and the other perfluorocarboxylates have no published head group there and are refused.

A fluorocarbon chain standing upright covers about 28 Å², which is the densest film to try: 28.3 Å² is the cross-section of a
perfluorinated chain in monolayers of perfluorinated acids ([Fontaine and others, 2019](https://doi.org/10.3390/molecules24193590)). How it works:
[the Methods guide](methods:md-water-film).

## Surface tension against concentration

You have measured the surface tension of a surfactant solution at several concentrations, or found such a curve in an article.
**Tools > Surface tension isotherm...** turns it into how much of the surfactant is at the surface, the area each molecule has
there, and the critical micelle concentration (CMC). Paste the table from a spreadsheet, titles included, or open a CSV file:

```
c (mM)   surface tension (mN/m)
0        72.0
0.3      69.4
1        63.0
...
```

![A surface tension isotherm](img/isotherm.png)

The fit follows whatever you change. Two choices matter:

- **Neutral or ionic.** A 1:1 ionic surfactant without added salt takes its counterion to the surface, so the same slope means
  half as many molecules there. PFOA's or PFOS's salts in pure water are ionic; with much added salt, or for a fluorotelomer
  alcohol, take the first line.
- **The equation.** Automatic takes Langmuir's, the usual one, unless Volmer's or Frumkin's fits clearly better, and says when
  another fits as well.

On the command line, with folders of films on water ([the recipe above](#a-film-on-water)) placed on the measured curve:

```
quantabench-cli isotherm pfbs.csv --ionic --films pfbs-60 pfbs-80
```

Each film gets the concentration that would make its coverage, and the pressure the measured curve has there.

**Watch out:** any good fit reproduces the surface tension, but the area is its slope, so it is less sure than the curve looks,
and the smallest area is an extrapolation beyond the data. Quote the area at the CMC, with the one from the points alone beside
it, and compare your surfactants with the same equation. A dip before the plateau means an impurity. How it works: [docs/ISOTHERMS.md](../../../docs/ISOTHERMS.md) and
[the Methods guide](methods:surface-isotherm).

## How strongly it gathers at the surface of water

Before anybody has measured anything: how surface-active is this molecule, and at which concentration does it begin to lower the surface
tension? The estimate takes no time and needs only the structure:

```
quantabench-cli surface-activity "PFOA=OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --at "100 mg/L"
quantabench-cli columns pfas.csv --add surface --out pfas-surface.csv
```

The first prints

```
PFOA: log K_ia -3.6 ± 0.3 (K_ia 2.7e-04 cm) at the surface of deionized water
  the surface tension starts to fall at about 140 µmol/L (59 mg/L), within a factor of 2.2
  at 240 µmol/L (100 mg/L): about 69 mN/m, 0.53 µmol/m² on the surface
```

and the second writes the columns `log_kia_estimate` and `tension_falls_at_mg_L` for every molecule of a table.

log K_ia is the amount on 1 cm² of surface over the concentration in the water, on a log scale: PFBA has -5.6, PFOA -3.6, PFOS -2.7. The
second number is the concentration at which the surface tension is 2.5 % lower than water's: measure from a tenth of it upwards. In **Tools >
Surface tension isotherm...**, a SMILES under **Estimate** draws the expected curve as a dashed line, alone or beside your points.

![Measured surface tensions of a PFOA salt, the fit, and the estimate as a dashed line](img/surface-activity.png)

With `--salt` the water has 0.01 mol/L of a salt or more, and eight times as much of an ion goes to the surface.

**Watch out:** the estimate is off by a factor of 2.5 on average, and it goes by size and charge only, so isomers come out alike. It does not
know at which concentration micelles form. Draw the molecule without its counter-ion. How it is made and tested:
[docs/SURFACE_ACTIVITY.md](../../../docs/SURFACE_ACTIVITY.md) and [the Methods guide](methods:surface-activity).

**From a simulation.** A run holds the molecule at every depth in turn, from the vapour down into the water, and finds how much lower its free
energy is at the surface. It knows what the estimate cannot: a branched chain, an unusual head group, another temperature.

```
quantabench-cli md water-surface --smiles "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name pfbs --refs measured -o pfbs-surface
quantabench-cli md run pfbs-surface
quantabench-cli md surface-energy pfbs-surface
```

or **One molecule through the surface of water** in the Simulate dock. It takes a few hours on a GPU, less with **Molecules: 4 at each surface**
(`--per-side 4`): they share the depths among them in a wider box. The report shows the free energy against the
depth, log K_ia with its error beside the measured and the estimated value, and for a neutral molecule log Kaw. Two copies cross the two surfaces in
opposite directions; if they disagree, the report says so: then make each window longer (`--window-ns 5`). Draw an acid as the ion it is in
water. More in [docs/WATER_SURFACE.md](../../../docs/WATER_SURFACE.md) and [the Methods guide](methods:md-water-surface).

## Water and another liquid

The interfacial tension between water and a liquid that does not mix with it, such as an alkane or a perfluoroalkane. First
look for a measured one:

```
quantabench-cli measured hexane --property interfacial_tension_water
```

For a simulated one, a layer of water and a layer of the liquid share one box, so there are two flat interfaces and no vapour:

```
quantabench-cli md water-slab --oil CCCCCC --oil-name hexane --refs measured -o hexane-water
quantabench-cli md run hexane-water
quantabench-cli md water-slab-properties hexane-water
```

or **Water and another liquid** in the Simulate dock. The report gives the interfacial tension beside the measured one, the
density of each liquid away from the interface, and the profiles across it.

- **The box breathes across the layers** at 1 atm and keeps its width, so each liquid finds its own density. When the other
  liquid's density is off by more than about 2 %, its force field is the first thing to look at.
- **Which liquids:** any neutral molecule OPLS-AA/PF types, without O-H or N-H groups. Those mix with water or take much of it up, and
  are refused.
- **A film between the two:** add `--smiles` and `--area` as for a film on water. The clean interface with the same liquid is then
  what the film is compared with.

It takes a few hours on a GPU and needs OpenMM. How it works: [the Methods guide](methods:md-water-oil).

## Binding to a functional group

Which group of a sorbent holds a PFAS best in water, or which PFAS a group holds best. Select the molecule and open **Tools > Binding
energy...**, or:

```
quantabench-cli binding "PFBA=[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F" --to quaternary-ammonium --to amide --to alkyl
quantabench-cli binding "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F" --groups --out groups.csv --structures poses
```

![PFBA with five groups](img/binding.png)

Seventeen groups are built in; any SMILES works too, so you can try a longer spacer or two groups side by side. α-, β- and
γ-cyclodextrin are built in as well, and the PFAS is threaded through the ring in half of the start poses. Each row is the
free energy of one pair at 1 mol/L (below 0 it binds), split into the attraction ΔE, what the pair loses in motion, and what the solvent
takes back. Drag the picture to turn the best pose. It needs the xtb program and takes a few minutes a pair.

**Watch out:**

- **Draw both as they are at the pH.** PFOA and PFOS are anions; an amine below its pKa is the ammonium ion.
- **Read the order, not the number, and the order as a first guess.** For two ions in water the answer is what is left of two numbers
  of about 90 kcal/mol. A difference below 2 kcal/mol is not one. Against measurements, with GFN2-xTB energies, sulfonates and carboxylates
  on one site came out in the right order and so did most of nine chain lengths; the chains on a quaternary nitrogen did not.
- **Cyclodextrins are not validated.** Five perfluorocarboxylates in β-cyclodextrin came out in the reverse of the measured order, because
  the ring alone was in a worse shape than the ring in the pairs. That is repaired, but the full test has not been run again. The window
  shows a note when you tick one.
- **A row can change while a list is computed.** When a later pair finds a lower shape of a molecule alone, the rows before it are
  corrected, and a note says so.
- **A ⚠ before a name means that the pose search of that pair failed.** At the end each pair is tried in the poses of related molecules, such as an acid one CF2
  longer. If a better pose turns up there, the row says so and keeps its numbers: do not rely on its ΔG yet. Point at the row: it says whether ΔG is probably too weak or too strong. Compute that pair again with more start poses and more poses refined. The relatives
  are the pairs of the same run and what this window computed before. Earlier results are not checked again, so compute the first acid of a series once more at the end. No ⚠
  is no proof, because a relative can miss the same place, and a pair without a relative is not checked.
- **One pair is not an isotherm.** Chains, salt, pores and PFAS that hold on to each other are missing.

How it is computed and tested: [docs/BINDING.md](../../../docs/BINDING.md) and [the Methods guide](methods:binding-energy).

## A molecule in a liquid, by simulation

How much a molecule gains by going from the gas into water is the plainest question you can ask a force field, and few answer it without a
surprise. Set up **One molecule in water or another liquid** in the Simulate dock, or:

```
quantabench-cli md solvation --smiles "OCCC(F)(F)C(F)(F)F" --name ftoh -o ftoh-in-water --refs measured
quantabench-cli md run ftoh-in-water
quantabench-cli md solvation-energy ftoh-in-water
```

The molecule is switched off step by step, first its charges and then the rest, in 15 to 30 windows of 1 ns: an hour or two on a GPU. The
report gives the free energy of solvation with its error, log Kaw, and what the charges and the cavity contribute.

- **In another liquid:** `--solvent CCCCCCCCO`. Two folders, water first, give the partition coefficient:
  `md solvation-energy ftoh-in-water ftoh-in-octanol`. Real octanol next to water holds
  27 % water by moles at 25 °C ([Lang, 2012](https://doi.org/10.1021/je3001427)); this one is dry.
- **In its own liquid:** `--solvent` with the molecule's own SMILES gives the vapour pressure.
- **Read the checks.** Neighbouring windows have to share samples, and the first and the second half of the windows have to agree. The report
  says which windows need more time.
- **The error is the simulation's, not the force field's.** Published OPLS-AA alkanes are 0.6 to 1.1 kcal/mol too insoluble in water, and methane
  came out 0.4 too insoluble here. Compare a molecule you know first.
- Neutral molecules only, and only those the force field has: OPLS-AA/PF covers fluorinated and simple molecules, `--ff openff` most others.

The method and the checks against published values are in [docs/SOLVATION_MD.md](../../../docs/SOLVATION_MD.md).

## On a surface

- **How much fits:** the Monolayer calculator, above.
- **How strongly it holds:** Build > Surface builder... puts the molecule on graphite and writes a pulling run; the work of
  detachment compares molecules ([with these cautions](35-molecular-dynamics.md#a-molecule-pulled-off-a-surface)).

## A force field that fits your liquid

The bulk liquid's density or heat of vaporization is off, and you want to know which parameter to blame. One bulk-liquid
run answers that for all of them, if it runs on OpenMM and saves frames:

```
quantabench-cli md bulk-liquid --smiles CCF --name etf -o etf --engine openmm --frames-ps 5 --density-ref 0.8175 --dhvap-ref 20.10 --temperature 235.5
quantabench-cli md run etf
quantabench-cli md ff-gradients etf
quantabench-cli md ff-reweight etf --set epsilon:opls_956=+1%
```

`md ff-gradients` lists every parameter with what a change of 1 % does to the density and the heat of vaporization.
`md ff-reweight` says what the same run would have given with another value. Both read the frames and take seconds.

A value worth a real run goes into a file, and `--overrides FILE.json` gives it to the next run. It replaces
Lennard-Jones parameters, charges or torsions, for that run only:

```json
{"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"},
 "dihedrals": {"F-CT-CT-HC": [0.0, 0.0, 0.3, 0.0]},
 "source": "test: a larger C-F dipole in CH2F, a softer F-C-C-H torsion"}
```

```
quantabench-cli md bulk-liquid --smiles CCF --name etf -o etf-2 --overrides trial.json
```

The command says `charges, torsions overridden` in its force field line, and `ff.params` in the folder keeps every new
value beside the old one:

```
# Override: charge opls_956: -0.264 e (was -0.22); test: ...
# Override: charge opls_957: +0.064 e (was +0.02); test: ...; balances the others.
# Override: dihedral F-CT-CT-HC: opls 0 0 0.3 0; test: ...
```

- **Where it works:** `md liquid-slab`, `md bulk-liquid`, `md transport`, `md water-slab`, `md solvation` and
  `md water-surface` take `--overrides`. In the window it is **Simulate > Force field > More options > Parameter
  overrides**.
- **A misspelt section is an error**, so a trial never runs with the old parameters by mistake. The sections are `lj`,
  `charges`, `dihedrals`, `source` and `note`.
- **Several liquids at once**, and learning from every run of a refit (`md ff-step`, `md ff-surrogate`):
  [Which parameter to change](35-molecular-dynamics.md#which-parameter-to-change).

**Watch out:** reweighting is good for a percent or two of change. The run with the new parameters is the test, and so
is a liquid that you left out of the fit.

## The methods section of a paper

Finished MD runs know what was done to them. Select a run in the Simulate dock's Runs step and press **Write up...**,
or name the folders:

```
quantabench-cli md write-up my-campaign/runs --finished -o methods.md --csv table_s1.csv --bib methods.bib
```

![The write-up window: the runs to describe on the left, the methods paragraphs, the results table and the checklist on the right](img/write-up.png)

The command ends with one line that says how many runs it read and what is left to fix, for example
`1 run(s); the checklist has 1 point(s) to fix: replicas`. `methods.md` has four parts: the simulation details as
paragraphs, the results table, the references, and "Before you submit". A row of the table looks like this:

```
| Liquid | T (K) | Runs | Molecules | Edge (Å) | Density (g/cm³) | σ (mN/m) | Measured |
| c6f14 | 298.15 | 1 | 476 | 40.5 | 1.6670 ± 0.0010 | 12.6 ± 0.4 | 12.23 |
```

**Watch out:** it writes only what the folders recorded. Read it against what you did, and give the liquids their proper
names. More in [Writing it up](35-molecular-dynamics.md#writing-it-up).

## Measured values

Tools > **Measured properties...** collects the density, the surface tension, the heat of vaporization, the vapour
pressure, the viscosity and more from journal articles and handbooks, side by side:

![Measured properties of perfluorohexane: six articles' densities and a handbook's](img/measured.png)

```
quantabench-cli measured perfluorohexane --sources
```

A pKa (`--property pka`), or how strong a base is (`--property pkah`, the pKa of its conjugate acid), comes from IUPAC's tables of 24,000
graded values. The first time they are fetched (7 MB) and kept; their licence does not allow commercial use.

Two more come from the texts in PubChem's records, where they are gathered from other databases: log Kow and the solubility in
water. So do a PFAS's pKa, its vapour pressure and its boiling and melting points when the others have none:

```
quantabench-cli measured "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --property water_solubility --property pka --property vapor_pressure --sources
```

Estimates in those records are left out, and copies of one number count as one source.

The articles and PubChem need the internet the first time; the answers are then kept on this computer. The handbook
values need one extra package, `pip install "quantabench[data]"`; without it the Handbooks column stays empty.
Nobody measured the vapour pressure? A simulation gives one:
[A molecule in a liquid, by simulation](#a-molecule-in-a-liquid-by-simulation).

`quantabench-cli pubchem` adds PubChem's identifiers and its experimental notes for a list. When the sources disagree by
more than your calculation's error, that is worth a sentence in the paper: there is no single "experimental value".

## One page about a molecule

**Tools > Molecule sheet...** (also on the right-click menu of the molecule list) runs the recipes of this chapter on one molecule and puts their numbers
beside the measured ones: the pKa of every group and the charge at your pH, log Kow, log D, log Kaw and Henry's constant, log K_ia for the
surface of water, the measured density, surface tension, boiling point and more beside what your own finished MD runs of it gave, and if you tick it the strength of every bond. Each number has its error and where it is from.
**Save...** makes a web page in one file, a PDF, Markdown or JSON.

```
quantabench-cli sheet "perfluorobutanoic acid" --out pfba.html
quantabench-cli sheet "OCCC(F)(F)C(F)(F)F" --name "2:2 FTOH" --with all --ph 8
```

![The molecule sheet of 2:2 FTOH, computed on one computer; Measured values was not ticked, so that column is empty](img/sheet.png)

The command prints the same page as text, one line per number, computed on the left and measured on the right:

```
In water, air and octanol
                                                   computed          measured
  pKa: alcohol (O1)                              13.6 ± 1.2                      under 0.01 % anion at pH 7.4
  log Kow, octanol over water                          1.17                      of the neutral molecule
  log Kaw, air over water                             -2.52                      of the neutral molecule
  ...
```

`--with pka,partition,surface` chooses the parts (`bonds`, `runs` and `measured` are the others), and `--out` may be
repeated for several formats. A name or a CAS RN in place of the SMILES is looked up in PubChem, which needs the internet.

**Watch out:** the page is about the neutral molecule, and says so when you give it an ion. A part that cannot run on this computer, for example the
partition coefficients without CPCM-X, is missing and named at the bottom. Bond strengths take minutes and are off unless you ask for them.

## A table for many molecules

Open a CSV or Excel file with a SMILES column (File > Open), check the **Review** (F6), and run. Or:

```
quantabench-cli build --file molecules.csv --run-dir my-batch
quantabench-cli columns my-batch --add pka,partition --out more.csv --jobs 4
quantabench-cli measured --list molecules.csv --out measured.csv
```

`my-batch/descriptors.csv` has one row per molecule and is the start of a property model: the Analyze workspace opens it,
joins your measured column (**Columns > Join**, or **Columns > Look up measured values...** to fetch one from the
literature), and fits models with cross-validation (**Models**). A batch that stops
goes on where it was with the same command.

**More descriptors than a build makes:** **Columns > Compute more columns...**, or `quantabench-cli columns`, adds the pKa of the strongest acid and
base with the share that is ionized at a pH (`pka`), the partition coefficients (`partition`), log K_ia for the surface of water (`surface`), or
the weakest bond (`bonds`), for every molecule of the table. An ion is computed from its neutral form. A pKa takes seconds a molecule, log K_ia
no time, the others about a minute.

![Compute more columns: the pKa and log K_ia of the table's six molecules](img/columns.png)

The window writes the values to a CSV file in the project and joins them to the table, so they are there to plot and to
model. The command writes one row per molecule with its `id`, and goes on with the same `--out` file after a stop.

**Measured columns:** **Columns > Look up measured values...** asks the same sources as Measured properties for every
molecule the table shows, and adds each property as three columns: the value with its unit in the name
(`density_exp_g_cm3`), its error (`density_exp_error`) and its source (`density_exp_source`). An empty cell means that nothing was found. On the command line it is `measured --list`, above.

[Running jobs](30-running-jobs.md) and [Your computers](40-your-computers.md) say how to spread a long build.

## How good is the number?

Every method's entry in the Methods guide (Help > Methods guide...) has a "Watch out" and, where QuantaBench measured it,
an accuracy. [docs/VALIDATION.md](../../../docs/VALIDATION.md) has the comparisons themselves. Three questions to ask of
any computed property: is there a measured value for a similar molecule, does the same recipe reproduce it, and is the
difference you care about larger than that error?
