# Surface tension isotherms

`quantabench-cli isotherm FILE.csv` and **Tools > Surface tension isotherm...** fit surface tensions measured at several
concentrations of a surfactant in water and give the maximum surface excess, the area per molecule, the adsorption constant and the
critical micelle concentration (CMC), each with an error.

```
quantabench-cli isotherm pfoa.csv --ionic                              # a 1:1 ionic surfactant without added salt
quantabench-cli isotherm ftoh.csv --unit mg/L --molar-mass 264.09
quantabench-cli isotherm pfbs.csv --ionic --films pfbs-60 pfbs-80      # films on water from MD beside the measured curve
```

## The data

A table with one line of titles: a column of concentrations with the unit in its title (`c (mM)`, `conc_mg/L`), and one of surface
tensions in mN/m (`surface tension`, `sigma`, `gamma`). Commas, semicolons, tabs or spaces between the columns. A row at concentration
0 is the liquid alone; without one, water's surface tension at the temperature is taken (IAPWS), or `--sigma0`. Mass concentrations need
`--molar-mass`.

## The equations

Gibbs' equation: Γ = −(1/nRT) dσ/d ln c.

| | Coverage θ = Γ/Γₘ | Surface pressure Π = σ₀ − σ | The picture |
|---|---|---|---|
| Langmuir (Szyszkowski) | Kc = θ/(1 − θ) | nRTΓₘ ln(1 + Kc) | fixed sites |
| Volmer | Kc = y exp(y), y = θ/(1 − θ) | nRTΓₘ y | molecules that move freely and take room |
| Frumkin | Kc = θ/(1 − θ) · exp(−2aθ) | −nRTΓₘ [ln(1 − θ) + aθ²] | sites, with attraction (a > 0) or repulsion |

All three obey Gibbs' equation exactly. `--model auto` takes Langmuir's, the usual one, unless another is better by more than 4 in
Akaike's criterion for few points (AICc), and names those that fit as well but have another area. Volmer's equation described the
equilibrium isotherm of ammonium perfluorononanoate well [5].

**n** is 1 for a neutral surfactant, or an ionic one in a large excess of a salt with the same counterion, and 2 for a 1:1 ionic
surfactant alone (`--ionic`). Neutron reflection, which counts the molecules at the surface without Gibbs' equation, confirmed the
2 for anionic, cationic and fluorinated surfactants [2]. Between the two, with a little salt, n changes along the curve; these
equations do not describe that, and Wang and Niven [3] do, with the mean ionic activity.

**The CMC** is where σ stops falling. With `--cmc auto` it is part of the fit when at least two points lie above it and AICc is better
by more than 4. `--cmc 26` fixes it and leaves out the points above; `--cmc none` fits all points as one curve.

## How sure the numbers are

The ± is one standard error from the scatter of the points around the fit. It says nothing of what usually goes wrong:

- **The area is a slope.** Any good fit has the surface tension right; the surface excess is its slope, so small differences
  between two curves become large ones in the area. The report gives the area at the CMC twice: from the equation, and from a parabola
  in ln c through the points with more than a third of the largest pressure (within 5 % on exact Langmuir curves). A difference of more
  than a tenth is reported.
- **An example.** For 9 mmol/L ammonium perfluorooctanoate, Langmuir's equation with Wang and Niven's constants (17.52 mN/m and
  644.88 L/mol, fitted to PFOA's salts at many salt levels) gives a surface pressure of 33.6 mN/m; Ottewill and Ottewill [4] measured
  33.5. The same curve has 55 Å² per molecule there; their neutron reflection saw 47 ± 2.
- **The smallest area is an extrapolation.** Volmer's equation goes through that same curve within 0.2 mN/m on average, and its
  smallest area is 30 Å² instead of Langmuir's 47. Compare smallest areas only between fits of the same equation; the area at the CMC is
  the safer number.
- **Impurities.** A more surface-active one makes σ dip before the plateau. The report says so when it sees it.
- **Time.** Long chains at µmol/L take hours to reach the surface; a curve read too early lies too high at low concentrations.

## Films from MD on a measured curve

`md water-slab` sets the coverage and gives the pressure ([ENGINES.md](ENGINES.md)). `--films` takes such folders (with their reports) and
gives, by the fitted isotherm, the concentration that makes each film's area per molecule and the pressure the measured curve has at
that area. Since the area is the weakest part of the fit, compare the pressures at areas well above the smallest one, where every
equation rises without limit, and try the comparison with two equations (`--model volmer`).

## References

1. Chang, Franses, *Colloids Surf. A* 1995, 100, 1-45, [10.1016/0927-7757(94)03061-4](https://doi.org/10.1016/0927-7757%2894%2903061-4):
   the isotherms, their equations of state and the constants of many surfactants.
2. Eastoe, Nave, Downer, Paul, Rankin, Tribe, Penfold, *Langmuir* 2000, 16, 4511-4518,
   [10.1021/la991564n](https://doi.org/10.1021/la991564n).
3. Wang, Niven, *Chemosphere* 2021, 280, 130715,
   [10.1016/j.chemosphere.2021.130715](https://doi.org/10.1016/j.chemosphere.2021.130715).
4. Ottewill, Ottewill, *Croat. Chem. Acta* 1998, 71, 1075-1086,
   [hrcak.srce.hr/132439](https://hrcak.srce.hr/132439) (open access).
5. Sekine, Campbell, Valkovska, Day, Curwen, Martin, Holt, Eastoe, Bain, *Phys. Chem. Chem. Phys.* 2004, 6, 5061-5065,
   [10.1039/b411044g](https://doi.org/10.1039/b411044g).
