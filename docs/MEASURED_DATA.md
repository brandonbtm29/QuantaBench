# Measured properties of a compound

`quantabench-cli measured` and Tools > Measured properties... answer one question: what has been measured for this pure
liquid, at this temperature, and how well do the sources agree? It is where a simulated density, surface tension or
heat of vaporization finds the number it is compared with. PubChem's experimental strings (`pubchem enrich`,
docs/SURFACE_TENSION.md) stay the broad source for thousands of molecules; these two are the careful ones.

```
quantabench-cli measured perfluorohexane --sources
quantabench-cli measured 306-94-5 --property all --at 293.15 --csv decalin.csv
quantabench-cli measured --list molecules.csv --out measured.csv [--no-articles]
```

## The two sources

They are shown side by side and never averaged: an article's value is one measurement with its own sample and
uncertainty; a handbook's is a fit, whose data may include that article.

**Articles: NIST's ThermoML Archive** (`chem.thermoml`; https://trc.nist.gov/ThermoML/). The numerical data of five
journals (J. Chem. Eng. Data, J. Chem. Thermodyn., Fluid Phase Equilibria, Thermochimica Acta, Int. J. Thermophys.) from
2003 to 2019, with an uncertainty for every value. No key is needed. QuantaBench searches it by the compound's standard
InChIKey and the property's name, reads each article's JSON, and keeps the answers in a cache on this computer, so a
second look needs no network (`--offline`). At most 3 requests a second.

**Handbooks** (`chem.compiled`; optional, `pip install "quantabench[data]"`). Caleb Bell's `chemicals` and `thermo`
packages (MIT) carry published tables and correlations: NIST REFPROP's fits, Jasper's surface tensions, Somayajulu, the
VDI Heat Atlas, Perry's Handbook (DIPPR), the CRC Handbook, Landolt-Börnstein, NIST WebBook, Zábranský, CoolProp's
equations of state. Offline and instant. Estimates (Joback, Wilson-Jasperson and other group contributions) are left
out, and so is a correlation outside its temperature range.

**Henry's law constants: Rolf Sander's compilation** (`chem.henry`; https://www.henrys-law.org, Atmos. Chem. Phys. 2023, 23,
10901-12440, CC BY 4.0). 46,434 values for 10,173 species in water from 995 references, PFAS among them. Its values become the
property `log_kaw` (also `henry`), the air/water partition coefficient that `partition` computes; it stands in the articles' place,
because neither other source has it. One page of the site per compound, asked for by InChIKey, at most one a second, kept on this
computer for a year. See "Henry's law constants" below.

**pKa: IUPAC's tables, digitized** (`chem.iupac_pka`; https://github.com/IUPAC/Dissociation-Constants, version 2.4). Perrin's books on
bases (1965, 1972) and Serjeant and Dempsey's on acids (1979) as one table of 24,211 rows for 10,626 compounds in water, by Zheng and
Lafontant-Joseph (doi:10.5281/zenodo.7236452). It gives two properties: `pka`, the first dissociation of the compound as drawn, and `pkah`, the
pKa of its conjugate acid, which says how strong a base it is and whether an amine is charged at a pH. The two files (7 MB) are fetched from
GitHub at the first question and kept on this computer.
**Their licence is CC BY-NC 4.0: with attribution, and not for commercial use.** That is why they do not come with QuantaBench. For
commercial work ask IUPAC, or leave the two properties out.

**PubChem's experimental records** (`chem.pubchem_measured`; https://pubchem.ncbi.nlm.nih.gov). PubChem gathers what other databases say about
a compound, as short texts with their references: the Hazardous Substances Data Bank, HMDB, the ILO's safety cards, Sangster's log P
collection, CAMEO, university laboratories. Two properties come only from there: `log_kow` and `water_solubility`. A pKa, the vapour
pressure, the boiling and the melting point are filled in from there when the other sources have none, which is the rule for
PFAS. See "PubChem's texts" below.

Neither of the first two has everything. The archive has nothing on 1-fluorobutane; the handbooks have only its vapour pressure. A
compound without a hit is worth a literature search, not a conclusion that nobody measured it: older data (before
2003) are only in the handbooks, and newer data (after 2019) in neither.

## How an article becomes a number

- **Only the pure compound.** A data set of one component, in the property's phase (a liquid's density, not its
  vapour's), given as the value itself. Differences from a reference state and mixtures are left out.
- **One pair: the interfacial tension against water** (`--property interfacial_tension_water`, or `ift`). The data set has to be of the
  compound and water alone: with a third component or at a stated composition it is left out. Articles only; the handbooks have none.
- **Units.** Density in g/cm³ (also from a specific volume, or from a molar volume or amount density through the molar
  mass), surface tension in mN/m, heats in kJ/mol, pressures in kPa, viscosity in mPa·s. `chem.thermoml.PROPERTIES`
  is the list.
- **Uncertainty.** The archive states expanded uncertainties at 95 %; QuantaBench halves them to one standard
  uncertainty.
- **Pressure.** Values near atmospheric pressure (101 ± 25 kPa) or along the saturation line count.
- **Temperature.** Each article gives one value at the temperature asked for: the mean of what it measured there (within
  0.2 K), else a straight line through its points within 20 K (for the vapour pressure and the viscosity, the logarithm
  against 1/T). An article that did not measure within 2 K of the temperature gives none.
- **Several articles.** The value is their median. The number after ± is the larger of half their range and the median
  article's own uncertainty. Read the list of sources before trusting it: one outlier widens the range without moving
  the median.
- **Two properties are worked out when nobody measured them**, and say so: the heat of vaporization from the slope of the
  vapour pressures (Clausius-Clapeyron, an ideal vapour, which overstates it by about 1 to 4 % near room temperature
  for volatile liquids), and the thermal expansion from the slope of the densities.
- **At most 40 articles per property** (`--max-articles`). A common solvent is in hundreds; the answer says how many of
  them were read.

## Henry's law constants

```
quantabench-cli measured "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --property henry --sources
```

The compilation gives Hˢᶜᵖ, the concentration in water over the pressure (mol m⁻³ Pa⁻¹), at 298.15 K and often its temperature
dependence B. QuantaBench shows log Kaw = −log₁₀(Hˢᶜᵖ R T), at another temperature through B; without B a value counts within 2 K.

- **Only measured values count.** Each row has a type. Values evaluated in a literature review (L) and measured ones (M) are used; if
  there are none, vapour pressure over solubility (V), then recalculated or thermodynamic ones (R, T, X), and the answer says so.
  Predictions (Q, E: EPI Suite, SPARC, COSMOtherm, group contributions) are listed in the JSON and never enter the value, though they
  often outnumber the measurements.
- **The median and the spread:** half the range, from five values on half the range of their middle two thirds. For 4:2 fluorotelomer alcohol four measured values run from −1.5 to +0.8: more than two powers of
  ten. The answer says when the spread is more than half a unit. Read the notes with `--sources`: a value extrapolated from a higher
  temperature, or measured in a small vial where a surfactant sits on the glass and at the surface, is worth less than its place in a median.
- The compilation closed in 2023, so newer work is not in it, such as Endo, Hammer and Matsuzawa's 21 PFAS
  ([docs/PARTITION.md](PARTITION.md)).

A structure drawn with stereo that neither source knows is asked for again without it, with a note: most measurements
of, say, perfluorodecalin are of the commercial mixture of isomers.

## IUPAC's pKa values

```
quantabench-cli measured "OC(=O)C(F)(F)F" --property pka --sources
quantabench-cli measured trimethylamine --property pkah --at 298.15 --sources
```

- **One value per article** at the temperature: measured within 2 K of it, or between two of its temperatures (a straight line); a value without
  a temperature stands for 25 °C.
- **The best grade alone counts.** IUPAC graded each value: *Reliable* (known within 0.005), *Approximate* (0.04) and *Uncertain*. The median is
  over the articles of the best grade there is; `--sources` prints the grade, the ionic strength and the method's notes.
- **Left out:** mixed solvents, strong acid as the solvent, high pressure, excited states, bounds.
- A base constant pKb at 25 °C becomes 13.995 − pKb when nothing else is there, and the answer says so.
- The books end in 1979. PFAS are rare in them (trifluoroacetic acid 0.52, pentafluoropropanoic −0.41); a longer acid's value comes from
  PubChem's records, where they disagree by units.

## PubChem's texts

```
quantabench-cli measured toluene --property log_kow --property water_solubility --sources
quantabench-cli measured "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --property vapor_pressure --property pka --sources
```

A record is a sentence such as "In water, 526 mg/L at 25 °C" or "0.37 ± 0.01 [log Psd at 298.15 K (Pa)]". What counts and what does not:

- **Left out:** estimates and predictions ("(est)", a reference to EPI Suite), bounds ("less than 1 mg/mL"), screening ranges,
  solubilities in anything but water, values at a pH or of a salt, a boiling point at reduced pressure or with decomposition, a second pKa.
  "Miscible with water" is a note, not a number.
- **A vapour pressure needs its temperature.** Several temperatures in one text give a value between them (ln P against 1/T); nothing is
  extrapolated. For a compound that is solid at the temperature it is the pressure over the solid.
- **Copies count once.** The databases copy one another, so equal numbers are one source that names them all. Values with a literature
  reference go before those without; when none has one, the answer says "no literature reference given".
- The value is the median, ± half the range, as elsewhere. PFOA's pKa is 2.05 ± 0.75 that way, from 1.3 and 2.8: a sign to read
  the articles, not a result.

Checked on 17 compounds read on 2026-12-24 (toluene, octane, phenol, caffeine, nine PFAS and others) against the texts themselves.

## An example: perfluorohexane at 298.15 K (2026-12-24)

| Property | Articles | Handbooks |
|---|---|---|
| Density, g/cm³ | 1.6795 ± 0.0092 (6) | 1.6763 (1) |
| Surface tension, mN/m | 12.23 ± 0.07 (1) | 11.67 (1) |
| Heat of vaporization, kJ/mol | 32.33 ± 0.16 (3, derived) | 32.10 ± 0.50 (3) |
| Vapour pressure, kPa | 29.21 ± 0.16 (3) | 29.31 ± 0.07 (3) |

The six densities span 1.1 %, ten times their stated uncertainties, and the two surface tensions differ by 0.56 mN/m.
That spread, not the simulation's own error bar, is the limit of what a comparison with them can show.

## For a simulation's report

`--refs measured` on `md setup`, `md liquid-slab`, `md bulk-liquid` and `md transport` looks these values up when the folder is
written and puts them where the report compares: the density with the surface tension, the heat of vaporization or the
viscosity and the self-diffusion coefficient, by the kind of run. In the Simulate dock it is **Look up measured values to compare
with** in the Protocol step. Each is the value `--list` would use, at the run's temperature. The folder keeps a note of the
sources, a value given by hand stays, and a source that cannot be reached is a note, not an error.

## A molecule list

`--list` takes what `pubchem enrich` takes (a CSV or Excel table with SMILES, CAS RN or name columns, an SD file, a run
folder) and writes one row per molecule: for each property the value to use, its error and which source it is
from, then each source's own value and count. The order of preference is an article's measurement, a handbook's value, one from
PubChem's records, a value derived from articles. `--no-articles` takes the handbooks only and needs no network when the list has SMILES.

**In the window:** the Analyze table's **Columns > Look up measured values...** asks for the molecules the table shows (its filter
applies), at one temperature, for the properties you tick. Each becomes a column with its unit in the name
(`surface_tension_exp_mN_m`), beside its error and its source, ready to plot, to export or as the target of a model. The file goes
to the project's measured/ folder, or to measured/ in the output folder, and is joined to the table like any CSV file. Stop keeps
the molecules read so far.

## Citing it

The archive asks to be cited (Riccardi et al., "Towards improved FAIRness of the ThermoML Archive", J. Comput. Chem.
2022, 43(12), 879, https://doi.org/10.1002/jcc.26842; data https://doi.org/10.18434/mds2-2422), and each measurement
belongs to its article, whose DOI is in every row of `--csv`. NIST warns that the data were extracted from the articles
without a guarantee: check the article before a number carries a conclusion. For handbook values cite the source the row
names and the `chemicals` package.
