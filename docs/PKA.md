# pKa of acids and bases

`quantabench-cli pka` and **Tools > pKa...** compute the pKa of every acidic hydrogen of a molecule, and for every basic nitrogen the pKa of its
cation, in water at 25 °C, and say how much of each is charged at a pH.

```
quantabench-cli pka "OC(=O)C(F)(F)C(F)(F)F" --ph 7.4
quantabench-cli pka "GenX=OC(=O)C(F)(C(F)(F)F)OC(F)(F)C(F)(F)C(F)(F)F" --like "OC(=O)C(F)(F)F=0.03" --measured
quantabench-cli pka --list molecules.csv --acids --out pka.csv
```

It takes seconds a molecule and needs GFN2-xTB: tblite (`pip install tblite`) or the xtb program.

## How a number is made

1. An ion is given its protons back: the neutral molecule is the start.
2. Each acidic hydrogen is taken off, and a proton put on each basic nitrogen, one at a time. Groups that are alike by symmetry count once.
3. The neutral molecule's three lowest conformers (RDKit) are relaxed with GFN2-xTB in water (ALPB), then the same three without the proton, or with one more. The
   lowest energy of each form counts. Starting the ion from the neutral geometry matters: the alkoxide of a fluorotelomer alcohol that starts
   elsewhere loses HF in the calculation, and the pKa comes out near 2 instead of 14.
4. D is the energy without the proton minus the energy with it. For each kind of group pKa = a D + b, with a and b fitted to IUPAC's
   critically graded values.

A perfect calculation would have a = 0.73 per kcal/mol. The fitted slopes are a fifth to a little over a half of that: a continuum exaggerates what a substituent does
to an ion, and by nearly the same factor for a whole family. That is why a line per kind works, and why the raw difference of energies does not.
Frequencies were tried and left out: for 151 acids the free energies fitted no better than the energies.

With `--like SMILES=VALUE` only the difference in D to a relative is used: pKa = pKa(relative) + a (D − D(relative)). The relative needs the same kind of
group. Without the value it is looked up (IUPAC's tables, then PubChem).

## How good it is

| Group | Molecules | their pKa | mean error | half of them within | from a similar measured relative |
|---|---:|---|---:|---:|---:|
| carboxylic acid | 60 | 0.5 to 4.9 | 0.42 | 0.31 | 0.12 |
| hydroxamic acid | 32 | 7.5 to 9.8 | 0.34 | 0.31 | 0.22 |
| oxime | 50 | 3.0 to 12.6 | 0.67 | 0.35 | 0.48 |
| phenol | 60 | 3.4 to 10.6 | 0.40 | 0.25 | 0.40 |
| alcohol | 36 | 3.9 to 19.2 | 1.17 | 0.79 | 0.64 |
| thiol | 60 | 4.7 to 11.2 | 0.78 | 0.68 | 0.53 |
| sulfonamide | 32 | 4.1 to 10.9 | 1.04 | 0.51 | 1.13 |
| N-H between two carbonyls | 60 | 4.7 to 11.7 | 0.47 | 0.26 | 0.38 |
| N-H of an azole | 60 | 1.9 to 13.4 | 1.35 | 1.41 | 0.63 |
| primary amine | 60 | -0.3 to 10.7 | 0.75 | 0.63 | 0.63 |
| secondary amine | 60 | 5.3 to 11.3 | 0.78 | 0.76 | 0.36 |
| tertiary amine | 60 | 3.4 to 11.1 | 1.02 | 0.82 | 1.34 |
| aromatic amine | 60 | 0.4 to 7.2 | 0.70 | 0.44 | 0.39 |
| pyridine or quinoline | 60 | -0.4 to 8.7 | 0.69 | 0.47 | 0.61 |
| ring nitrogen of a diazine or triazine | 24 | -4.3 to 5.5 | 0.85 | 0.45 | 0.58 |
| imidazole | 60 | 2.1 to 8.4 | 0.50 | 0.44 | 0.32 |
| ring nitrogen of another azole | 60 | -7.7 to 4.6 | 1.24 | 1.07 | 0.49 |

The mean error is that of each molecule left out of the fit once. The data: IUPAC's digitized tables ([MEASURED_DATA.md](MEASURED_DATA.md)), neutral molecules of at
most 20 heavy atoms with one group that ionizes, at 25 °C, whose sources agree within 0.3; fluorinated ones first, then the best graded.
`scripts/fit_pka.py` does all of it again.

**PFAS.** IUPAC's tables hold few, so the lines were tested on ten perfluoroalkyl acids measured by ¹⁹F-NMR in mostly water [1], which no line saw:

| | MFA | DFA | TFA | PFPrA | PFOA | GenX | PFMPA | NFDHA | 6:2 FTUCA | 5:3 FTCA |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| measured | 2.58 | 1.22 | 0.03 | −0.36 | −0.27 | −0.20 | −0.26 | −0.32 | 2.59 | 4.05 |
| computed | 3.1 | 1.8 | 0.5 | 0.1 | −0.2 | −0.3 | 0.0 | 0.1 | 2.5 | 3.7 |

Mean error 0.33.

Three more sets, gathered by the EPA from the literature [3]:

| Set | mean error | |
|---|---:|---|
| nine fluorinated alcohols | 0.92 | 2,2,2-trifluoroethanol 11.9 (12.40); hexafluoro-2-propanol 8.5 (9.30); perfluoro-tert-butanol 5.1 (5.30); bis(perfluoropropyl)methanol 7.0 (10.60) |
| six trifluoromethanesulfonamides | 1.19 | trifluoromethanesulfonamide 6.3 (6.33); N-methyl- 6.5 (7.56); N-phenyl- 5.6 (4.45), the N-aryl ones all 1.2 to 2.1 too high |
| two fluorinated amines | 0.86 | 2,2,2-trifluoroethylamine 5.2 (5.70); 3,3,3-trifluoropropylamine 7.5 (8.70) |

The measured value stands in brackets.

**A measured relative** helps where the last column of the table is clearly below the mean error: carboxylic acids, oximes, thiols, azoles, imidazoles,
secondary and aromatic amines. For tertiary amines and sulfonamides it does not. For the perfluorinated acids above, going by trifluoroacetic acid is no better
than the line (0.28 against 0.26).

## What it does not do

- **Several groups at once.** Each number is for its own group with the rest neutral. The second proton of a diacid is harder to lose than its number
  says, and an amino acid's zwitterion is not a state of its own here.
- **Strong acids.** Sulfonic acids and an N-H between two sulfonyls have no measured values to fit; the report says they are anions.
- **Other solvents and temperatures.** The lines are for water at 25 °C.
- **Tautomers.** The form that is drawn is the form that is computed.
- **At a surface or in a micelle** a PFAS acid holds its proton far better than in water: the numbers are for single molecules in the bulk.

**Where it misses.** Alkynoic acids come out 1.6 to 1.9 too high (propiolic acid), nitrogen mustards 2.5 to 4 too high, 2,6-dichloroaniline 3 too high,
4-nitroso-*N*,*N*-dimethylaniline 4.5 too low. An ion that falls apart in the calculation (a β-hydroxyethyl sulfonamide can lose its sulfinate) gets a
note instead of a number.

## References

1. Balasuryia et al., *Environ. Sci. Technol. Lett.* 2025, 12, 1238-1246, [10.1021/acs.estlett.5c00688](https://doi.org/10.1021/acs.estlett.5c00688) (values from the abstract).
2. Pracht, Grimme, *J. Phys. Chem. A* 2021, 125, 5681-5692, [10.1021/acs.jpca.1c03463](https://doi.org/10.1021/acs.jpca.1c03463): the same idea with CREST's
   conformers and free energies.
3. Lazare, Tebes-Stevens, Weber, Shields: supporting information of an EPA data set, [10.23719/1531665](https://doi.org/10.23719/1531665), with values from
   Ballinger and Long 1959, Middleton and Lindsey 1964, Filler and Schure 1967, Trepka et al. 1974, Boswell et al. 2005 and Baldasare and Seybold 2021.
