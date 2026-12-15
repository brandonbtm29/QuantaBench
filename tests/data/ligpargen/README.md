# LigParGen output used by tests/test_md_ligpargen.py

LigParGen 3.0.1 (BOSS 5.1), the Jorgensen group's local program, run by QuantaBench's FF-2 backend
(`md.ligpargen.run`: `ligpargen batch in.csv -o out -j 1 -f lammps,openmm,gromacs`) on 2026-12-06. Each folder holds
the five files the backend keeps (`MOL.lammps.lmp`, `MOL.openmm.pdb`, `MOL.gmx.itp`, `MOL.log`, `MOL.z`), unedited:

| folder | molecule | SMILES sent | charges |
|---|---|---|---|
| `c6f14` | perfluorohexane | `FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |
| `ftoh31` | 1H,1H-heptafluorobutan-1-ol (3:1 FTOH) | `OCC(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |
| `mtfa` | methyl trifluoroacetate (an improper torsion) | `COC(=O)C(F)(F)F` | 1.14*CM1A-LBCC |
| `tfa_anion_cm1a` | trifluoroacetate anion | `O=C([O-])C(F)(F)F` | CM1A (LigParGen's choice for ions; "CM1Ax1.00") |
| `c8f18` | perfluorooctane | `FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |
| `pfdiglyme` | perfluorodiglyme | `FC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(F)OC(F)(F)F` | 1.14*CM1A-LBCC |
| `ofpol` | 1H,1H,5H-octafluoropentan-1-ol | `OCC(F)(F)C(F)(F)C(F)(F)C(F)F` | 1.14*CM1A-LBCC |
| `mpfpe` | methyl perfluoropropyl ether | `COC(F)(F)C(F)(F)C(F)(F)F` | 1.14*CM1A-LBCC |

The last four (2026-12-15, for `tests/test_md_ligpargen_wjlj.py`): `c8f18` run on that day, the other three from the
FF-2 gate's cache (made 2026-12-06).

They let the tests run where LigParGen is not installed (CI). If you use these parameters, cite LigParGen as it asks:
Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen, Nucleic Acids Res. 2017, 45, W331-W336; Dodda, Vilseck, Tirado-Rives,
Jorgensen, J. Phys. Chem. B 2017, 121, 3864-3870; Jorgensen, Tirado-Rives, J. Comput. Chem. 2005, 26, 1689-1700.
