# Bond strengths

`quantabench-cli bond-strengths SMILES` and **Tools > Bond strengths...** compute the bond dissociation enthalpy at 298.15 K
of every single bond outside a ring, in the gas phase:

    A-B → A• + B•        BDE = H(A•) + H(B•) − H(A-B)

```
quantabench-cli bond-strengths "OCCC(F)(F)C(F)(F)F"                     # every kind of bond, weakest first
quantabench-cli bond-strengths SMILES --bond C-F --bond C2-C3           # only these
quantabench-cli bond-strengths SMILES --level gxtb --image bonds.svg    # a minute; the strengths on a drawing
quantabench-cli bond-strengths --list molecules.csv --out bonds.csv --no-hydrogens
```

It needs GFN2-xTB (tblite, installed with QuantaBench, or the xtb program) and Psi4 or g-xTB ([ENGINES.md](ENGINES.md)).

## How a number is made

1. The molecule: RDKit's conformers, the lowest three optimized with GFN2-xTB, the lowest of them kept.
2. Each bond is cut in that geometry and both fragments are relaxed with GFN2-xTB. Bonds that are the same by symmetry are done
   once, and so is a fragment that several bonds share.
3. Zero point energy and thermal enthalpy of each from its GFN2-xTB frequencies (rigid rotor, harmonic oscillator); 5/2 RT for
   an atom.
4. The electronic energies at those geometries from ωB97M-V/def2-TZVPPD through Psi4, another functional (`--level`), or g-xTB.
5. A bare F, Cl, Br or I atom is lowered by a third of its measured ²P splitting (0.39, 0.84, 3.51 and 7.25 kcal/mol): no level
   here has spin-orbit coupling, and in a molecule it is all but gone.

**Anions.** The extra electron can go with either fragment. An odd number of electrons gives a doublet, an even one a closed
shell, and the cheaper pair is reported. A carboxylate then comes apart into CO₂ and a carbanion.

**Left out:** bonds in rings, double and aromatic bonds, dative N⁺-O⁻ bonds, cations, and radicals as the starting molecule.

## How good it is

Against heats of formation from the [Active Thermochemical Tables][1], version 1.202, and for the three marked * from a
composite coupled-cluster method ([Abeywardane and Goldsmith 2024][2]). kcal/mol; in brackets the error.
`python scripts/benchmark_bonds.py` makes the table again.

| Bond | Best value | ωB97M-V/def2-TZVPPD | M06-2X/def2-TZVP | ωB97X-D/def2-TZVP | g-xTB |
|---|---:|---:|---:|---:|---:|
| CF₃-F | 130.3 | 130.6 (+0.3) | 130.8 (+0.6) | 127.2 (−3.0) | 134.0 (+3.7) |
| CH₃-F | 110.3 | 110.9 (+0.6) | 111.4 (+1.1) | 109.4 (−0.8) | 110.4 (+0.2) |
| CF₃-H | 106.7 | 107.1 (+0.4) | 105.9 (−0.8) | 103.9 (−2.7) | 109.6 (+3.0) |
| CH₃-H | 104.9 | 104.6 (−0.4) | 103.7 (−1.2) | 103.4 (−1.6) | 102.9 (−2.0) |
| CH₃-CH₃ | 90.1 | 90.7 (+0.6) | 90.7 (+0.6) | 90.3 (+0.2) | 89.9 (−0.2) |
| C₂H₅-H | 101.0 | 99.8 (−1.3) | 99.1 (−2.0) | 98.4 (−2.7) | 100.0 (−1.0) |
| CF₃-CF₃ | 97.1 | 98.8 (+1.6) | 97.0 (−0.2) | 92.6 (−4.6) | 107.4 (+10.2) |
| CH₃-CF₃ * | 103.0 | 104.7 (+1.7) | 103.6 (+0.6) | 101.0 (−2.1) | 106.6 (+3.6) |
| C₂H₅-CH₃ | 89.0 | 88.4 (−0.6) | 88.3 (−0.6) | 87.4 (−1.6) | 89.1 (+0.1) |
| CF₃-Cl | 86.7 | 88.6 (+1.9) | 86.6 (−0.1) | 84.4 (−2.3) | 95.5 (+8.8) |
| CH₃-Cl | 83.7 | 85.4 (+1.7) | 84.9 (+1.1) | 83.8 (+0.1) | 86.3 (+2.6) |
| CF₃-OH * | 112.7 | 115.2 (+2.4) | 116.3 (+3.6) | 112.1 (−0.6) | 125.3 (+12.6) |
| CH₃-OH | 92.0 | 92.7 (+0.7) | 94.3 (+2.3) | 91.8 (−0.1) | 97.5 (+5.5) |
| CH₃O-H | 105.3 | 103.3 (−2.0) | 103.1 (−2.2) | 99.9 (−5.3) | 105.2 (−0.1) |
| HOCH₂-H | 96.2 | 95.2 (−0.9) | 95.1 (−1.1) | 93.5 (−2.7) | 98.1 (+2.0) |
| CF₃-OCH₃ * | 105.8 | 104.8 (−1.0) | 106.6 (+0.8) | 99.9 (−5.9) | 111.3 (+5.5) |
| HO-H | 118.9 | 118.1 (−0.7) | 116.6 (−2.3) | 115.1 (−3.8) | 121.1 (+2.3) |
| F-H | 136.3 | 134.9 (−1.4) | 132.6 (−3.6) | 131.4 (−4.8) | 135.2 (−1.1) |
| **mean absolute error** | | **1.1** | **1.4** | **2.5** | **3.6** |
| mean error | | +0.2 | −0.2 | −2.5 | +3.1 |
| largest error | | 2.4 | 3.6 | 5.9 | 12.6 |

- **ωB97M-V/def2-TZVPPD is the default:** no bias, and no bond worse than 2.4 kcal/mol.
- **M06-2X/def2-TZVP** is nearly as good and quicker. Both also came out best for C-F bonds in the test of
  [Lorpaiboon and Ho (2023)][3] on 550 bonds of PFAS against DLPNO-CCSD(T): mean deviations of 1.7 (M06-2X) and 2.0 kcal/mol
  (ωB97M-V), growing with the number of fluorines and the size of the molecule. Expect that for a long chain, not 1.0.
- **ωB97X-D/def2-TZVP**, QuantaBench's usual functional, makes nearly every bond too weak, by 2.5 kcal/mol on average.
- **g-xTB** has the bonds of hydrocarbons and most C-F and C-H bonds right to 1 to 4 kcal/mol, but makes a bond to a CF₃ group
  too strong by 3 to 6, and hexafluoroethane's C-C bond, CF₃-Cl and CF₃-OH by 9 to 13. Good for a first look and for bonds of one kind, not for
  comparing a C-CF₃ bond with a C-C bond.
- **GFN2-xTB's own energies** are 20 kcal/mol off and are never used for a strength.

## Reading a result

- Two bonds less than about 2 kcal/mol apart can't be put in order.
- A strength is the cost of breaking the bond into radicals in the gas phase: it says where a molecule comes apart when it is
  heated. In water, on a catalyst, or after an electron or a radical has been added, another path is open, and a bond can be
  far weaker than here.
- The radicals keep the conformer they are cut from, which costs up to a few tenths of a kcal/mol for a flexible chain.

[1]: https://doi.org/10.17038/CSE/2440256
[2]: https://doi.org/10.1021/acsphyschemau.3c00056
[3]: https://doi.org/10.1021/acs.jpca.3c04750
