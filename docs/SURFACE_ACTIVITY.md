# Surface activity: how strongly a molecule gathers at the surface of water

`quantabench-cli surface-activity` and the **Estimate** field of **Tools > Surface tension isotherm...** estimate, from the structure alone, how strongly a
molecule goes to the surface of water and from which concentration on it lowers the surface tension.

```
quantabench-cli surface-activity "PFOS=OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --at "1 mg/L" --at "0.5 mM"
quantabench-cli surface-activity SMILES --salt --curve expected.csv
quantabench-cli surface-activity --list pfas.csv --out activity.csv
quantabench-cli columns pfas.csv --with surface
```

## What the number is

K_ia = Γ / c, the surface excess (mol/cm²) over the concentration in the water (mol/cm³), in the limit of a dilute solution: a length in cm. A foam, a spray or
the water films of an unsaturated soil with an area A and a volume V of water hold the share K_ia A / (K_ia A + V) of the molecule at their surface. For
PFOA (2.3·10⁻⁴ cm in deionized water) half of it is there when 1 mL of water has 0.4 m² of surface.

## How it is made

A cavity in water costs free energy in step with its size, so log K_ia rises in step with the molar volume. Brusseau
([2019](https://doi.org/10.1016/j.watres.2018.12.057)) found one line for 42 PFAS and 4 hydrocarbon surfactants, over eight powers of ten. QuantaBench uses 39 of
his values, those whose structure his names give, with two changes:

- **The volume** is Girolami's, which needs the formula only: 5 cm³/mol times the sum of the atoms' relative volumes (H 1, C to F 2, P and S 4).
- **The charge** has a constant of its own. At the same volume, neutral molecules go to the surface more readily than ions.

log K_ia = -7.08 + 0.0170 V - 0.74 (anion) or - 2.63 (cation)

Acids that have given up their proton in any water (carboxylic, sulfonic and phosphonic acids) are taken as the ion, however they are drawn.

**Salt.** From about 0.01 mol/L of a salt on, an ion's K_ia is about 8 times larger, and more salt changes little
([Brusseau and Van Glubt 2021](https://doi.org/10.1016/j.chemosphere.2021.130829)). `--salt` applies the factor.

**The surface tension** follows Szyszkowski's equation, σ = σ0 [1 - b ln(1 + c/a)], with b = 0.26 - 0.00032 V from the same paper and
a = σ0 b / (n R T K_ia); n is 2 for an ion without salt and 1 otherwise. "Starts to fall" is the concentration at which σ is 2.5 % lower, which the paper calls
the critical reference concentration: below it K_ia is constant.

## How good it is

Each molecule predicted from the 38 others:

| | Molecules | Mean error (log units) |
|---|---:|---:|
| Anions | 25 | 0.34 |
| Neutral molecules | 11 | 0.62 |
| Cations | 3 | too few; 0.40, the mean of all, is given |
| All | 39 | 0.40 |

The largest misses are octylphenol pentaethoxylate (2.2 too high: the ethoxylate chain likes water), the fluorinated thioether diethoxylate (1.2 too low),
10-perfluorohexyldecanoate (1.0 too low) and dodecyl sulfate (1.1 too high). A single line without the charge misses by 0.6.

For ammonium perfluorooctanoate at 9 mmol/L the estimated curve gives 41 mN/m, where 38.5 was measured. Take the curve as a guide to where to measure.

**What it does not know:** isomers (only the formula and the charge count), the critical micelle concentration, solubility, and whatever the counter-ion does.

The measured counterpart is [the isotherm](ISOTHERMS.md), whose report gives the log K_ia of your own surface tensions.
