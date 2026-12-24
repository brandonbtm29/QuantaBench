# Free energy of solvation from a simulation

`quantabench-cli md solvation` puts one molecule in a box of water, of another liquid or of its own, and switches it off step by step. What that
costs, with the sign turned round, is the free energy of moving the molecule from the gas into the liquid.

```
quantabench-cli md solvation --smiles "OCCC(F)(F)C(F)(F)F" --name ftoh -o ftoh-in-water --refs measured
quantabench-cli md run ftoh-in-water
quantabench-cli md solvation-energy ftoh-in-water
```

In the window: Simulate > Set up > One molecule in water or another liquid. It needs OpenMM, and a GPU to be of use.

| Run in | gives |
|---|---|
| water | ΔG(solv), log Kaw = ΔG / (RT ln 10), Henry's constant |
| another liquid, and the same molecule in water | log K between the two (`md solvation-energy WATER OTHER`) |
| its own liquid | the vapour pressure, p = ρRT exp(ΔG / RT) with ρ in mol/m³ |

## How it works

1. **The box.** 29 Å or wider with the default 12 Å cutoff, and at least 14 Å wider than the molecule is long. The liquid is packed in loose layers, closed up under pressure along
   z in 60 ps, and equilibrated for 0.5 ns at 1 atm with the molecule fully there.
2. **The windows.** Five steps take the charges, then 10 to 24, by the molecule's size, take the Lennard-Jones energy between the molecule and the liquid.
   Each window settles for 100 ps and is sampled for 1 ns, every 1 ps.
3. **The soft core.** U = 4ελ [1/(α(1−λ) + (r/σ)⁶)² − 1/(α(1−λ) + (r/σ)⁶)] with α = 0.5 [1], so a water molecule can enter the fading molecule's
   place without an infinite energy.
4. **Inside the molecule nothing is switched.** Its own nonbonded pairs are bonds with their full energy. With both switches at 0 it is a molecule in the
   gas, so there is no second leg in a vacuum.
5. **MBAR** [2]. At every sample the energy at all the windows' switches is computed. Correlated samples are thinned by their statistical inefficiency,
   and all the windows together give the free energy. The error comes from the curvature of MBAR's likelihood; the tests compare it with the scatter of
   repeated samples whose answer is known.
6. **The Lennard-Jones tail** of the molecule beyond the cutoff is added as if the liquid were uniform there: −0.1 kcal/mol for methane, −0.8 for 6:2 FTOH.

Both states are 1 mol/L.

## The checks in the report

- **Overlap:** neighbouring windows share at least 3 % of their samples. Below that, add windows (`--vdw-steps`, `--elec-steps`).
- **Halves:** the first and the second half of every window give the same answer within the error.
- **Samples:** at least 20 independent ones in each window.

## How good it is

With both switches at 1 the energy and the forces are the plain system's (a test), and with both at 0 the molecule can move anywhere at no cost
(a test).

Methane in TIP4P water with OPLS-AA, from a deliberately short run (11 windows, 0.87 ns in all, on a CPU): 2.23 ± 0.14 kcal/mol. Jorgensen
2024 has 2.60 ± 0.05 for the same force field and water [3], so this one is 0.36 low, 2.4 times the combined error. That is one short run with a tenth of the
default sampling; it finds the size and the sign, and it does not settle whether the two agree. A full-length run comes next (BACKLOG).

**The force field's own error is another matter.** OPLS-AA in TIP4P water leaves alkanes 0.6 to 1.1 kcal/mol too insoluble and primary alcohols 0.3 to 0.6; the mean over 22 small
molecules is 1.0 kcal/mol [3]. So a simulated log Kaw of a molecule that nobody measured is no better than about 0.7 units until a relative has been compared.

## What it does not do

- **Ions.** Their free energy depends on the size of the box and on a convention for the surface of the water; a charged molecule is refused.
- **Polarization.** A fixed-charge molecule has the same dipole in the gas as in water.
- **Wet octanol.** Octanol in contact with water holds about a quarter of it by moles; here it is dry.

## References

1. Beutler et al., *Chem. Phys. Lett.* 1994, 222, 529-539, [10.1016/0009-2614(94)00397-1](https://doi.org/10.1016/0009-2614%2894%2900397-1).
2. Shirts, Chodera, *J. Chem. Phys.* 2008, 129, 124105, [10.1063/1.2978177](https://doi.org/10.1063/1.2978177).
3. Jorgensen, *Phys. Chem. Chem. Phys.* 2024, 26, 8141-8147, [10.1039/d4cp00297k](https://doi.org/10.1039/d4cp00297k).
