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

**Methane in TIP4P water**, with the OPLS-AA parameters of 1996 that QuantaBench has for alkanes. Two runs on a CPU, both far shorter than the default, with
different seeds, in a box of 405 water molecules with a 9 Å cutoff:

| | windows | sampled in each | in all | ΔG(solv), kcal/mol | first and second halves |
|---|---:|---:|---:|---:|---:|
| first run (2026-12-24) | 11 | 0.06 ns | 0.87 ns | 2.23 ± 0.14 | 2.21, 2.27 |
| second run (2026-12-25) | 12 | 0.15 ns | 2.09 ns | 2.40 ± 0.10 | 2.35, 2.45 |
| both, weighted by their errors | | | | 2.35 ± 0.08 | |
| measured [4] | | | | 1.99 | |
| Jorgensen 2024, Monte Carlo, the latest OPLS-AA in TIP4P [3] | | | | 2.60 ± 0.05 | |

The second run was stopped at 82 % and continued from its last checkpoint. Its samples are one even series, and no window was started again.

**What this shows.** The two runs differ by 0.17 ± 0.17 kcal/mol, so they agree within the errors that MBAR gives them. All the checks of the report pass in the second
run: the least overlap of neighbouring windows is 9 %, and no window has fewer than 103 independent samples. The answer has the right sign and size: methane comes out
0.36 ± 0.08 kcal/mol less soluble than the measured 1.99, and published simulations with OPLS-AA err the same way for alkanes [3].

**What it does not show.**

- **That the number is right for this force field.** The only published value at hand, 2.60 ± 0.05 [3], is 0.25 ± 0.10 above ours, 2.6 times the combined error. But it is not
  for the same parameters: that work used the latest OPLS-AA, in which methane's carbon and hydrogen have other Lennard-Jones parameters since 2022 [5]
  (σ 3.57 Å and ε 0.060 kcal/mol for the carbon, where the 1996 set has 3.50 and 0.066). It also used Monte Carlo, 500 water molecules and 10 Å cutoffs. So the 0.25
  may come from the parameters, from the method or from our sampling, and these runs cannot tell which. A published value for the 1996 parameters in TIP4P is still to be found.
- **Charges.** Methane's charges contribute 0.01 kcal/mol. The first leg of the switching is not tested by it. A polar molecule is needed, methanol or water itself.
- **Anything larger.** One molecule of five atoms says nothing about a chain, a fluorinated group, another liquid or the vapour pressure.
- **The default settings and the GPU.** Both runs have 6 % and 15 % of the default sampling in each window, a 9 Å cutoff where the default is 12 Å, and ran on the CPU platform.
- **The size of the error bar,** beyond the fact that two runs agree. Two runs cannot show whether ± 0.10 is right to within a factor of two.

**The force field's own error is another matter.** The latest OPLS-AA in TIP4P water leaves alkanes 0.6 to 1.1 kcal/mol too insoluble and primary alcohols 0.3 to 0.6; the mean
over 22 small molecules is 1.0 kcal/mol [3]. So a simulated log Kaw of a molecule that nobody measured is no better than about 0.7 units until a relative has been compared.

## What it does not do

- **Ions.** Their free energy depends on the size of the box and on a convention for the surface of the water; a charged molecule is refused.
- **Polarization.** A fixed-charge molecule has the same dipole in the gas as in water.
- **Wet octanol.** Octanol in contact with water holds 48.9 mg of it per gram at 25 °C, a mole fraction of 0.27 [6]; here it is dry.

## References

1. Beutler et al., *Chem. Phys. Lett.* 1994, 222, 529-539, [10.1016/0009-2614(94)00397-1](https://doi.org/10.1016/0009-2614%2894%2900397-1).
2. Shirts, Chodera, *J. Chem. Phys.* 2008, 129, 124105, [10.1063/1.2978177](https://doi.org/10.1063/1.2978177).
3. Jorgensen, *Phys. Chem. Chem. Phys.* 2024, 26, 8141-8147, [10.1039/d4cp00297k](https://doi.org/10.1039/d4cp00297k): its Table 5 has methane computed
   (2.595) and measured (1.99).
4. Ben-Naim, Marcus, *J. Chem. Phys.* 1984, 81, 2016-2027, [10.1063/1.447824](https://doi.org/10.1063/1.447824): the measured value, as quoted in [3].
5. Ghahremanpour, Tirado-Rives, Jorgensen, *J. Phys. Chem. B* 2022, 126, 5896-5907, [10.1021/acs.jpcb.2c03686](https://doi.org/10.1021/acs.jpcb.2c03686): the
   alkane parameters of OPLS/2020, Table 1.
6. Lang, *J. Chem. Eng. Data* 2012, 57, 2221-2226, [10.1021/je3001427](https://doi.org/10.1021/je3001427).
