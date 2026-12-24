# Partition coefficients between air, water and octanol

`quantabench-cli partition SMILES` and **Tools > Partition coefficients...** compute, for a neutral molecule at 25 °C:

- **log Kaw**, air/water (a ratio of concentrations), with Henry's law constant H = Kaw RT in Pa m³/mol;
- **log Kow**, octanol/water, and **log Koa**, octanol/air;
- with `--solvent NAME`, the coefficients between another solvent and water, and air (20 more solvents).

```
quantabench-cli partition "6:2 FTOH=OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
quantabench-cli partition SMILES --like "SMILES_OF_A_RELATIVE=-1.57"      # and its measured log Kaw
quantabench-cli partition SMILES --measured                               # beside the measured log Kaw values, with sources
quantabench-cli partition SMILES --pka 6.2 --ph 7.4                       # an acid: log D and the apparent log Kaw
quantabench-cli partition --list molecules.csv --out partition.csv --jobs 4
```

It needs the xtb program, 6.6 or later ([ENGINES.md](ENGINES.md)). A molecule takes between a few seconds and a minute.

## How a number is made

1. RDKit's conformers, the lowest 8 optimized with GFN2-xTB in the gas phase.
2. The free energy of solvation of each in each solvent with [CPCM-X][1] (Stahn, Ehlert and Grimme 2023): a polarizable
   continuum with a COSMO-RS-type treatment of the solvent and terms fitted to measured solvation free energies.
3. In each phase the conformers are weighed anew: G(phase) = −RT ln Σ exp(−(Eᵢ + ΔGᵢ)/RT).
4. A constant for every aliphatic OH group and every iodine atom (next section).
5. log Kaw = ΔG(water)/(RT ln 10), and so on. All free energies are for 1 mol/L gas to 1 mol/L solution.

## The correction for OH and iodine

Against the 642 measured hydration free energies of [FreeSolv][2] (version 0.52), CPCM-X as xtb runs it has no bias over
all molecules, but two groups are far off in water, both too weakly solvated: molecules with an aliphatic OH by 1.8 log
units on average and with iodine by 1.6. No other group of the table below is off by more than 1. For the simple alcohols
the error is nearly the same number (propanol 1.5, 2-butanol 1.3, cyclohexanol 1.5), so a constant per group takes it away:

| Added to ΔG per group, kcal/mol | water | octanol |
|---|---|---|
| aliphatic OH | −2.05 ± 0.14 | −1.01 ± 0.08 |
| iodine | −1.88 ± 0.32 | −3.09 ± 0.21 |

The four numbers are a robust (Huber) least-squares fit to FreeSolv, for octanol through the measured log Kow of 464 of
its molecules (CRC Handbook and SYRRES values); the errors are from 300 bootstrap samples. `--uncorrected` leaves them
out, and the table and the CSV always show the uncorrected log Kaw and log Kow too. Coefficients with any other solvent
are not corrected: there the errors of the two phases partly cancel.

## How good it is

**log Kaw of 21 neutral PFAS** measured by [Endo, Hammer and Matsuzawa (2023)][3], none of which is in FreeSolv:

| | RMSE | mean error |
|---|---|---|
| **`partition`** | **0.42** | −0.02 |
| the same without the correction | 1.19 | +0.89 |
| GFN2-xTB with ALPB, the solvent model of the builds | 2.79 | −2.69 |
| COSMOtherm (commercial), in that paper | 0.4 | −0.34 |
| LSER with IFSQSAR descriptors, in that paper | 1.3 | |
| OPERA, in that paper | 1.8 | |
| HenryWin (EPI Suite), in that paper | 2.2 | |

The largest errors are 5:2s FTOH (−1.2, a secondary alcohol next to the fluorinated chain) and EtFHxSE (+1.0); the other
19 are within 0.7. *A caution:* the two groups were picked after seeing that PFAS alcohols and iodides came out high. The
rule "every group that FreeSolv puts off by more than 1" gives the same two, and their size comes from FreeSolv alone, but
a test on PFAS that nobody had looked at would be better evidence.

**log Kow of 12 neutral PFAS** ([Endo 2023][4] and the values it cites) is not as good: RMSE 1.0 and 0.8 too low on
average (0.9 and 0.5 without the correction). The alcohols are the worst, 1 to 2 low for the longer chains. Use a measured
relative there.

**Other molecules**, log units, from FreeSolv and its measured log Kow. Within a group the errors still scatter by
about one unit.

| | log Kaw, mean error | n | log Kow, mean error | n |
|---|---|---|---|---|
| all, uncorrected | −0.12 (RMSE 1.41) | 642 | −0.06 (RMSE 0.95) | 464 |
| all, corrected (10-fold cross-validation) | −0.30 (RMSE 1.20) | 642 | −0.10 (RMSE 0.90) | 464 |
| hydrocarbons | −0.95 | 121 | −0.88 | 83 |
| chlorinated | −0.87 | 114 | −0.36 | 80 |
| fluorinated | −0.08 | 35 | +0.08 | 23 |
| brominated | −0.20 | 25 | +0.24 | 21 |
| phenols | +0.38 | 49 | −0.49 | 41 |
| carboxylic acids | +0.16 | 14 | −0.07 | 13 |
| esters | −0.26 | 55 | +0.43 | 32 |
| ethers | +0.34 | 77 | −0.04 | 51 |
| ketones, aldehydes | +0.01 | 36 | +0.66 | 25 |
| amines | −0.50 | 63 | −0.38 | 47 |
| amides | +0.12 | 23 | +0.60 | 17 |
| nitro compounds, nitrates | +0.82 | 37 | +1.12 | 24 |
| with sulfur | −0.95 | 40 | +0.45 | 24 |

(The groups' rows are uncorrected; an ether with an OH group counts in both.) For comparison, the molecular dynamics free
energies published with FreeSolv (GAFF, explicit water) have an RMSE of 1.54 kcal/mol, or 1.1 log units.

## From a measured relative

`--like SMILES=VALUE` (in the window: **Measured relative**) computes the relative the same way and adds the difference:
measured(relative) + computed(molecule) − computed(relative). Close relatives share most of the error:

| FreeSolv, nearest other molecule by Tanimoto similarity | n | RMSE computed | RMSE from the relative |
|---|---|---|---|
| 0.8 and more (a homologue, another isomer) | 84 | 1.09 | 0.40 |
| 0.6 to 0.8 | 152 | 1.49 | 0.85 |
| 0.4 to 0.6 | 304 | 1.03 | 0.86 |

Among the 21 PFAS it helps little for log Kaw (0.53 from one relative of the same class, against 0.42 computed), because
there the computed value already is as good as one relative can make it. For log Kow, and for every group with a large
mean error above, use it. Several relatives (`--like` again) give the mean and half their range.

**A relative without its value** (`--like SMILES`, or **Look up** in the window) gets the median of its measured log Kaw values from
Sander's compilation of Henry's law constants ([MEASURED_DATA.md](MEASURED_DATA.md)), printed with every source. Look at the spread first: for
the fluorotelomer alcohols the measured values lie up to two log units apart, and a relative is only as good as its measurement. With
`--of log_kow` it is the measured log Kow of PubChem's records.

## Beside the measured values

`--measured` (in the window: **Compare with measured values**) lists what that compilation has for the molecule itself, with the source, the
kind of measurement and the notes, and says where the computed value lies; below it the same for the log Kow of PubChem's records. With `--list` the CSV gets the median, the lowest, the highest
and the number of measured values. Predictions in the compilation are left out.

## What it does not do

- **Ions.** A coefficient belongs to one species, so an ion is refused. For an acid or a base, `--pka` and `--ph` give the
  apparent coefficients with only the neutral form crossing. PFOA, with a pKa near 0, is all ion at pH 7; its log D from
  this formula ignores that ions also partition into octanol with their counter-ions, and is a lower bound.
- **Water in the octanol.** Measured log Kow is for octanol saturated with water; the model's octanol is dry.
- **Other temperatures.** CPCM-X's parameters are for 25 °C.
- **Adsorption to the air-water interface**, which holds much of a surfactant's mass in a small bottle or a droplet.

## References

FreeSolv is under a CC BY 4.0 licence, and so is the article with the 21 PFAS.

1. M. Stahn, S. Ehlert, S. Grimme, J. Phys. Chem. A 2023, 127, 7036-7043, https://doi.org/10.1021/acs.jpca.3c04382
2. G. Duarte Ramos Matos et al., J. Chem. Eng. Data 2017, 62, 1559-1569, https://doi.org/10.1021/acs.jced.7b00104
3. S. Endo, J. Hammer, S. Matsuzawa, Environ. Sci. Technol. 2023, 57, 8406-8413, https://doi.org/10.1021/acs.est.3c02545
4. S. Endo, Environ. Sci. Technol. 2023, https://doi.org/10.1021/acs.est.3c07503

[1]: https://doi.org/10.1021/acs.jpca.3c04382
[2]: https://doi.org/10.1021/acs.jced.7b00104
[3]: https://doi.org/10.1021/acs.est.3c02545
[4]: https://doi.org/10.1021/acs.est.3c07503
