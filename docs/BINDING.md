# Binding energies: a molecule and a sorbent's functional groups

`quantabench-cli binding` and **Tools > Binding energy...** compute how strongly two molecules hold each other as a 1:1 pair, in water,
another solvent or the gas phase, at 25 °C and 1 mol/L. The use it was made for: which group of a sorbent holds a PFAS best, and which
PFAS a group holds best, before anybody makes the polymer.

```
quantabench-cli binding "PFBA=[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F" --to quaternary-ammonium --to amide
quantabench-cli binding "[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F" --groups --out groups.csv --structures poses
quantabench-cli binding --list pfas.csv --to "mine=C[N+](C)(C)CCO" --out table.csv
```

Seventeen groups are built in, each as a small molecule with a methyl where the polymer goes on: quaternary, primary and tertiary
ammonium, guanidinium, imidazolium, amines, amide, urethane, urea, hydroxyl, ether, carboxylic acid, carboxylate, phenyl, alkyl and
fluoroalkyl (`quantabench-cli binding --help` lists them). Any SMILES works, with a longer spacer or two groups. Draw both in the
form they have at the pH: PFOA and PFOS as anions, an amine below its pKa as the ammonium ion.

**Hosts with a hollow:** `--to alpha-cyclodextrin`, `beta-cyclodextrin` and `gamma-cyclodextrin` are built in with an open ring, which a conformer search does
not find by itself (`scripts/build_cyclodextrins.py` made them: GFN2-xTB in water from a symmetric start). They are not part of `--groups`, because
126 to 168 atoms take about an hour a pair.

It needs the xtb program ([ENGINES.md](ENGINES.md)); g-xTB for the better energies, or Psi4 for a density functional.

## How a number is made

ΔG(bind) = ΔE + ΔG(thermal) + ΔΔG(solvation)

1. **Each molecule alone:** RDKit's lowest conformers, relaxed with GFN2-xTB in the solvent (ALPB).
2. **The start poses** (`--poses`, 60): the guest, randomly turned, is slid towards an atom of the host until the two touch; the directions
   cover the sphere evenly. When the host has a hollow, half of the starts have the guest threaded through it, either way round. GFN-FF relaxes every one, GFN2-xTB the eight lowest distinct ones, both in the solvent.
3. **Reactions are not binding.** A pose in which a proton moved or a bond broke or formed is left out, with a note.
4. **For the three lowest poses** (`--refine`) and each molecule alone, at those geometries:
   - ΔE, the electronic energy in the gas phase, from g-xTB (default), a density functional (`--level m06-2x/def2-tzvp`, with
     `--counterpoise` against the basis set superposition error) or GFN2-xTB;
   - the thermal free energy from GFN2-xTB frequencies in the solvent, low modes as hindered rotors (quasi-harmonic, 100 cm⁻¹), and the
     change from 1 atm to 1 mol/L (−1.89 kcal/mol);
   - the free energy of solvation from CPCM-X, or from ALPB where the xtb program was built without CPCM-X (conda-forge's is). The
     report says which.
5. The poses are weighed by their free energies.

## How good it is

`scripts/binding_benchmark.py` compares the recipe with four sets of measurements; a stopped run goes on, and `--report` prints the tables:

- **`resin`**, the best of them: nine PFAS on three commercial strong-base gel resins at drinking water concentrations [3], as differences between the PFAS on a
  benzyltributylammonium site. The chloride and the polymer cancel. Measured: 0.7 kcal/mol per CF2, and a sulfonate about 2 kcal/mol below the carboxylate
  with as many fluorinated carbons.
- **`quaternary`**: the order of six quaternary ammoniums, from trimethyl to dodecyldimethyl, by the selectivity of resins that carry them [4].
- **`cyclodextrin`**: PFBA to PFOA in β-cyclodextrin, where calorimetry finds about 1 kcal/mol per CF2 [5].
- **`ion-pairs`**: acetate with guanidinium and butylammonium, which hardly bind in water (association constants of 0.37 and 0.31 L/mol) [2].

**First results** (2026-12-24, kcal/mol, 25 °C, 1 mol/L) are from the fallback, GFN2-xTB with ALPB, which an xtb program without g-xTB and CPCM-X gives. They are poor,
and worth knowing:

| | computed | measured |
|---|---:|---:|
| guanidinium and acetate in water | −6.0 | +0.6 |
| butylammonium and acetate in water | −5.3 | +0.7 |
| PFBA, PFHxA, PFOA on benzyltributylammonium | +1.5, +1.6, +1.8 | each CF2 adds −0.7 on the resins |

So the fallback holds small hard ions far too tightly and does not see that a longer chain binds better. PFBA with the built-in groups came out between −1.8 (tertiary ammonium) and
+5.8, charged groups first (−1.8 to +0.9), then urea (+1.5) and the other neutral ones (+2.7 and more). With g-xTB and CPCM-X the same tests are running; until their table stands here, take
an order between charged and neutral groups from this recipe and no more.

**What limits it.** The binding of two ions in water is what is left of two numbers of about 90 kcal/mol, the attraction and the lost
solvation. A continuum has no bridging water molecule, and a single pair has no second chain, no counter-ion and no pore. So read
differences: one PFAS over several groups, or several PFAS on one group. A difference below 2 kcal/mol is not one.

**What others get.** For five perfluorocarboxylates in β-cyclodextrin a CREST and CENSO search with r²SCAN-3c energies came within 0.86 kcal/mol of
calorimetry on average [1]; molecular dynamics of seven PFAS in three cyclodextrins, in explicit water and in a continuum alike, missed it by 3.2 to 3.3 (root
mean square) [5]. For a single benzyltrimethylammonium site density functionals in a continuum put the exchange of chloride for PFOS, PFOA and PFHxA at +2
to +8 kcal/mol [6], where resins bind them by 4 to 9: the polymer around the site does much of the holding. Put as much of the pocket into the
model as you can.

## What it does not do

- **Uptake.** An isotherm needs the polymer, water, salt and many PFAS at once: molecular dynamics, not this.
- **pH.** Both molecules keep the charge you draw. Compute the ammonium and the amine separately and weigh them with the pKa.
- **Several of one kind:** micelle-like clusters of PFAS on a sorbent, which matter near saturation.

## References

1. Wacławek, Hobbs et al., *ChemPlusChem* 2026, [10.1002/cplu.70228](https://doi.org/10.1002/cplu.70228) (abstract read).
2. Debiec, Gronenborn, Chong, *J. Phys. Chem. B* 2014, 118, 6561-6569, [10.1021/jp500958r](https://doi.org/10.1021/jp500958r): the measured
   association constants of guanidinium and butylammonium acetate in water, and what six force fields make of them.
3. Wahman, Smith et al., *ACS ES&T Water* 2023, [10.1021/acsestwater.3c00396](https://doi.org/10.1021/acsestwater.3c00396): selectivity over chloride, Table 3.
4. Jiang, Luo et al., *Water Res.* 2024, [10.1016/j.watres.2024.122749](https://doi.org/10.1016/j.watres.2024.122749) (abstract read).
5. Sha, Soodan et al., *J. Phys. Chem. B* 2026, [10.1021/acs.jpcb.6c02825](https://doi.org/10.1021/acs.jpcb.6c02825).
6. Zwa, Mada, Dakshanamurthy, *Toxics* 2026, 14, 901, [10.3390/toxics14100901](https://doi.org/10.3390/toxics14100901).
