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
126 to 168 atoms take about an hour a pair. **Their numbers are not usable yet:** in the test below the recipe put five perfluorocarboxylates in β-cyclodextrin in
the reverse of the measured order, and the report of such a pair says why in a note.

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
- **`cyclodextrin`**: PFBA to PFOA in β-cyclodextrin against a rule, not against five measured values: each CF2 adds about 1 kcal/mol, as the script
  took it from calorimetry [5]. Titrations followed by ¹⁹F NMR give −3.4 and −3.9 kcal/mol for PFBA and PFPeA (association constants of 290 and 760 L/mol)
  and about −7 for the long chains (about 10⁵ L/mol) [7].
- **`ion-pairs`**: acetate with guanidinium and butylammonium, which hardly bind in water (association constants of 0.37 and 0.31 L/mol) [2].

**Results** (2026-12-24, 25 °C, 1 mol/L) with GFN2-xTB energies, because neither machine that ran them has g-xTB:

| Nine PFAS on benzyltributylammonium, kcal/mol against PFBA | measured [3] | GFN2-xTB with CPCM-X |
|---|---:|---:|
| PFHxA, PFOA, PFNA, PFDA | −1.5, −2.7, −3.3, −4.5 | −0.7, **+4.1**, −0.3, −3.1 |
| PFBS, PFHxS, PFOS | −2.9, −4.2, −5.8 | −2.5, −5.0, −4.0 |
| GenX | −1.7 | **+3.4** |

The rank correlation is 0.72 for these nine, the mean absolute error 1.9 kcal/mol after a common shift, and a CF2 is worth −0.2 instead of −0.7. Sulfonates come out below
carboxylates, as they should. PFOA and GenX are far off and it is not known why; a better pose that the search missed is the first thing to check. Calling all nine equal
would have a mean absolute error of 1.3 kcal/mol, less than the recipe's 1.9: the order is right for the most part, the sizes of the differences are not.

| Other tests | measured | GFN2-xTB with CPCM-X | with ALPB |
|---|---:|---:|---:|
| guanidinium and acetate in water, ΔG in kcal/mol [2] | +0.6 | +1.3 | −6.0 |
| butylammonium and acetate in water, ΔG in kcal/mol [2] | +0.7 | +3.6 | −5.3 |
| six quaternary ammoniums with PFOS, rank correlation [4] | 1 | −0.55 | |
| five perfluorocarboxylates in β-cyclodextrin, rank correlation | 1 | −0.90 | |

| Five perfluorocarboxylates in β-cyclodextrin, kcal/mol | PFBA | PFPeA | PFHxA | PFHpA | PFOA |
|---|---:|---:|---:|---:|---:|
| the rule, against PFBA | 0 | −1 | −2 | −3 | −4 |
| GFN2-xTB with CPCM-X, against PFBA | 0 | +1.2 | +2.8 | +1.8 | +3.8 |
| GFN2-xTB with CPCM-X, ΔG | −12.6 | −11.4 | −9.8 | −10.8 | −8.8 |
| the ring cut out of the best pose, against the ring alone | −15.4 | −11.3 | −0.1 | −4.1 | −0.6 |

**The cyclodextrin test failed** (2026-12-25, 60 start poses, three refined, 18 to 26 minutes a pair). Both columns are free energies of binding with the same
sign, so the −0.90 is a reversed order and no mix-up of signs: the shortest acid comes out bound most strongly, and a CF2 is worth +0.8 kcal/mol where the rule says −1.0.
The mean absolute error is 2.3 kcal/mol after a common shift, and calling all five equal would give 1.2. Against the titrations [7] PFBA and PFPeA are 9 and 7 kcal/mol too negative and PFOA about 2. With five molecules a correlation of −0.90 or beyond turns up by chance once in twelve tries, so this does not prove that the recipe reverses every such
series. It shows that it cannot rank this one.

The last row is the reason, at least a large part of it. In every pose the acid sits in the ring, so the placing works. But the ring by itself, cut out of the best pose and
not relaxed, is lower in energy than the ring that the recipe uses for the molecule alone: by 15 kcal/mol for PFBA and by less than 1 for PFHxA and PFOA (GFN2-xTB with
ALPB water, single points against the stored ring relaxed once more). The ring alone is one stored structure, relaxed once, with its 21 hydroxyl groups in a regular pattern. In a pair sixty starts are relaxed and the
lowest kept, and some of them find a better pattern of hydrogen bonds. That gain belongs to the ring and is counted as binding, by a different amount for every guest. A molecule
alone must be searched as hard as the pair. Until then (BIND-1f in the backlog) a pair whose host or guest is more than 2 kcal/mol lower in the pair's shape than alone gets a
note that says by how much, and the `strain_kcal` of every pose is in the results.

So the solvation model matters most: ALPB holds small hard ions 6 kcal/mol too tightly, CPCM-X does not. The size of a quaternary ammonium is not ranked at all: the resins prefer
long chains, which this recipe punishes. PFBA on the built-in groups puts the quaternary ammonium first (+2.0), then tertiary amine and ammonium (+3.0 and +3.5), a fluoroalkyl
chain (+3.8) and the others between +4.0 and +6.7. No measurement in these tests compares one kind of group with another, so that order is a guess that has not been checked.
With g-xTB the same script still has to run.

**What the tests carry, with GFN2-xTB and CPCM-X:**

| Question | Answer | From |
|---|---|---|
| sulfonate or carboxylate on a quaternary ammonium | yes: each of the three sulfonates below the carboxylate with as many carbons | 9 PFAS, one site |
| longer or shorter perfluoroalkyl chain on a quaternary ammonium | the direction for the most part, the size not: rank correlation 0.72, a CF2 worth a third of the measured, PFOA and GenX off by 7 and 5 kcal/mol | 9 PFAS, one site |
| which chains on the nitrogen | no: rank correlation −0.55 | 6 sites, PFOS |
| which acid a cyclodextrin holds best | no: rank correlation −0.90 | 5 acids, β-cyclodextrin |
| does a pair of small ions bind at all | 0.7 and 2.9 kcal/mol too weak with CPCM-X, 6 to 7 too strong with ALPB | 2 pairs |
| which kind of group | not tested | |
| g-xTB or a density functional for the energies | not tested | |

Every line is one set of a few molecules, computed once, on one model of the site.

**What limits it.** The binding of two ions in water is what is left of two numbers of about 90 kcal/mol, the attraction and the lost
solvation. A continuum has no bridging water molecule, and a single pair has no second chain, no counter-ion and no pore. So read
differences: one PFAS over several groups, or several PFAS on one group. A difference below 2 kcal/mol is not one. A host with many hydroxyl groups or long
chains has many shapes of nearly the same energy, and the one it has alone must be as low as the one it has in the pair: the cyclodextrin test shows what happens when it is not.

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
4. Jiang, Luo et al., *Water Res.* 2025, 268, 122749, [10.1016/j.watres.2024.122749](https://doi.org/10.1016/j.watres.2024.122749) (abstract read).
5. Sha, Soodan et al., *J. Phys. Chem. B* 2026, 130, 7718-7737, [10.1021/acs.jpcb.6c02825](https://doi.org/10.1021/acs.jpcb.6c02825): calorimetry and
   molecular dynamics of seven PFAS in three cyclodextrins (abstract read).
6. Zwa, Mada, Dakshanamurthy, *Toxics* 2026, 14, 901, [10.3390/toxics14100901](https://doi.org/10.3390/toxics14100901).
7. Weiss-Errico, O'Shea, *J. Incl. Phenom. Macrocycl. Chem.* 2019, 95, 111-117, [10.1007/s10847-019-00930-w](https://doi.org/10.1007/s10847-019-00930-w): its
   Table 1 lists the association constants of PFBA and PFPeA with β-cyclodextrin from the authors' earlier titrations, and its introduction the 10⁵ L/mol of the long chains.
