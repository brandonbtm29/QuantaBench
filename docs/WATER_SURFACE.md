# Adsorption to the surface of water from a simulation

`quantabench-cli md water-surface` holds one molecule at every depth in turn, from the vapour over a layer of water down into the water, and gives the free
energy at each. From that profile come K_ia, the air-water interfacial adsorption coefficient, and for a neutral molecule log Kaw.

```
quantabench-cli md water-surface --smiles "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name pfbs -o pfbs-surface --refs measured
quantabench-cli md run pfbs-surface
quantabench-cli md surface-energy pfbs-surface
```

In the window: Simulate > Set up > One molecule through the surface of water. It needs OpenMM, and a GPU to be of use.

| | |
|---|---|
| **K_ia** (cm) | the molecules on 1 cm² of surface over those in 1 cm³ of water, when there are few of them |
| **the well** | how much lower the free energy is at the surface than in the water, and at which height |
| **log Kaw** | from the plateau in the vapour; not for an ion, which does not leave the water |

[An estimate from the molecule's size](SURFACE_ACTIVITY.md) takes no time and is 0.4 log units off on average. The simulation is for what the estimate cannot
know: isomers, branched chains, a head group nobody has measured, another temperature.

## How it works

1. **The box.** 40 Å of rigid water with a vacuum on both sides. It is 28 Å wide or more, with the default 12 Å cutoff, and at least 16 Å wider than the molecule is long. Lennard-Jones PME,
   because a cutoff in the presence of a surface misses part of the attraction.
2. **Two copies.** The box has two surfaces anyway, so a second molecule costs next to nothing. The first starts in the vapour and goes down through the upper surface; the
   second starts deep in the water and comes out through the lower one. When one is deep, the other is far out.
   With `--per-side 4` there are four copies at each surface, out of each other's reach, and each does its own quarter of the heights. The run is four times shorter in a
   box four times as large, which a GPU likes better than 5,000 atoms.
3. **The springs.** A spring along z holds the centre of mass of each copy at a height over the centre of mass of the water. 14 to 20 windows, 1.5 Å apart, move
   that height from 14 Å over the surface (6 Å for an ion) to 13 Å under it. Each settles for 0.2 ns and is sampled for 2 ns. The spring is as stiff as makes neighbouring windows
   share about a third of their samples.
4. **MBAR** [1] joins the windows of both copies and takes the springs out again. The free energy deep in the water is set to 0.
5. **K_ia** = ∫ (exp(−w/RT) − 1) dz in the water + ∫ exp(−w/RT) dz over it. The surface is where the water would end if it had its bulk density everywhere (Gibbs' dividing surface).
   For a neutral molecule the gas is taken off the second part.
6. **The error** is the scatter of the results from four parts of every window, or half the difference between the two copies where that is more.

This is the method of Lemay and co-workers [2], who used one molecule, windows 2 Å apart and 40 ns in each.

## The checks in the report

- **Overlap:** neighbouring windows share at least 3 % of their samples (`--spacing`).
- **The deep end is flat:** otherwise the molecule still feels the surface there (`--depth`, `--thickness`), or the windows are too short (`--window-ns`).
- **The two directions agree** within 0.8 kcal/mol. A long chain that has not turned round yet shows here.

## How good it is

The analysis finds a made-up profile again within 0.06 log units from samples drawn from it, the springs and the heights are the same as those computed from the positions, and
a short run goes from start to end (tests).

**Not yet compared with a measured K_ia:** that takes about a day on a GPU. The set is chosen: PFBS, PFHxS and PFOS, and two fluorotelomer alcohols, against Brusseau's
values ([SURFACE_ACTIVITY.md](SURFACE_ACTIVITY.md)), with `--window-ns 5`. Until then trust differences between similar molecules more than a single number.

Published: for ten molecules, PFOA, PFOS, PFBS and PFHxS among them, OPLS-AA and SPC water came within 0.5 log units of the measured K_ia on average [2]; the values for the
PFAS were rather too high. The same study found log Kaw much less reliable, over a unit off for molecules with polar groups. The surface is mostly water, which the force field knows, and the gas is
not: take K_ia from this recipe with more confidence than log Kaw.

## What it leaves out

- **A crowded surface.** One molecule alone is the dilute limit. Beyond the concentration where the surface tension begins to fall, the molecules hold each other
  off. For that, `md water-slab` at a chosen area per molecule.
- **Salt.** An anion has its counter-ion and nothing else. 0.01 mol/L of a salt puts about eight times as much of an ion at the surface.
- **Cations** are refused: they would need an anion as their counter-ion.
- **An acid is what you draw.** PFOA is an ion in water: draw it as one, or the answer is for the acid that hardly exists there.

## References

1. Shirts, M. R.; Chodera, J. D. Statistically optimal analysis of samples from multiple equilibrium states. J. Chem. Phys. 2008, 129, 124105.
   [10.1063/1.2978177](https://doi.org/10.1063/1.2978177)
2. Lemay, A. C.; Sontarp, E. J.; Martinez, D.; et al. Molecular dynamics simulation prediction of the partitioning constants (K_H, K_iw, K_ia) of 82 legacy and emerging organic
   contaminants at the water-air interface. Environ. Sci. Technol. 2023, 57, 6296-6308. [10.1021/acs.est.3c00267](https://doi.org/10.1021/acs.est.3c00267). Their K_iw is the K_ia here.
