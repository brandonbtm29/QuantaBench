# LigParGen's own output for four small molecules

Used by tests/test_md_ligpargen.py, so that the tests run where LigParGen is not installed (CI). They are reference output from
LigParGen, for comparison: not validated properties of these molecules. Check a density or a heat of vaporization against a measured
value before using them as anything more.

LigParGen 3.0.1 (BOSS 5.1), the Jorgensen group's program (https://jorgensenresearch.com/ligpargen/), run by QuantaBench
(`md.ligpargen.run`: `ligpargen batch in.csv -o out -j 1 -f lammps,openmm,gromacs`) on 2026-12-06. Each folder holds
the five files QuantaBench keeps (`MOL.lammps.lmp`, `MOL.openmm.pdb`, `MOL.gmx.itp`, `MOL.log`, `MOL.z`), unedited and with
LigParGen's header (`MOL.openmm.pdb` came without one):

| folder | molecule | SMILES sent | charges |
|---|---|---|---|
| `c6f14` | perfluorohexane | `FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |
| `ftoh31` | 1H,1H-heptafluorobutan-1-ol (3:1 FTOH) | `OCC(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |
| `mtfa` | methyl trifluoroacetate (an improper torsion) | `COC(=O)C(F)(F)F` | 1.14*CM1A-LBCC |
| `tfa_anion_cm1a` | trifluoroacetate anion | `O=C([O-])C(F)(F)F` | CM1A (LigParGen's choice for ions; "CM1Ax1.00") |

These files are LigParGen's output, included with the authors' permission. LigParGen's terms apply to them, not QuantaBench's license.
Keep the header when you copy one, and cite:

- Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen. Nucleic Acids Res. 2017, 45, W331-W336. doi:10.1093/nar/gkx312
- Dodda, Vilseck, Tirado-Rives, Jorgensen. J. Phys. Chem. B 2017, 121, 3864-3870. doi:10.1021/acs.jpcb.7b00272
- Jorgensen, Tirado-Rives. J. Comput. Chem. 2005, 26, 1689-1700. doi:10.1002/jcc.20297
- Jorgensen, Maxwell, Tirado-Rives. J. Am. Chem. Soc. 1996, 118, 11225-11236. doi:10.1021/ja9621760
