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
126 to 168 atoms take about an hour a pair. **They are not validated.** In the test below the recipe put five perfluorocarboxylates in β-cyclodextrin in the
reverse of the measured order. The fault behind that is fixed since, but the whole calculation has not been run again.

It needs the xtb program ([ENGINES.md](ENGINES.md)); g-xTB for the better energies, or Psi4 for a density functional.

## How a number is made

ΔG(bind) = ΔE + ΔG(thermal) + ΔΔG(solvation)

1. **Each molecule alone:** RDKit's lowest conformers, relaxed with GFN2-xTB in the solvent (ALPB). The three lowest get the full free energy, and the lowest of them
   is the molecule alone. A cyclodextrin starts from its stored ring.
2. **The start poses** (`--poses`, 60): the guest, randomly turned, is slid towards an atom of the host until the two touch; the directions
   cover the sphere evenly. When the host has a hollow, half of the starts have the guest threaded through it, either way round. GFN-FF relaxes every one, GFN2-xTB the eight lowest distinct ones, both in the solvent.
3. **Reactions are not binding.** A pose in which a proton moved or a bond broke or formed is left out, with a note.
4. **The same shapes for the pair and for the molecules alone.** Each molecule is cut out of the poses of step 2 and relaxed by itself. A shape that is lower than the
   molecule alone takes its place, for this pair and for every other pair of the run. The poses are then relaxed once more with that shape put in. When a later pair
   finds a lower shape, the pairs before it are set against it and searched again, and a note says so.
5. **For the three lowest poses** (`--refine`) and each molecule alone, at those geometries:
   - ΔE, the electronic energy in the gas phase, from g-xTB (default), a density functional (`--level m06-2x/def2-tzvp`, with
     `--counterpoise` against the basis set superposition error) or GFN2-xTB;
   - the thermal free energy from GFN2-xTB frequencies in the solvent, low modes as hindered rotors (quasi-harmonic, 100 cm⁻¹), and the
     change from 1 atm to 1 mol/L (−1.89 kcal/mol);
   - the free energy of solvation from CPCM-X, or from ALPB where the xtb program was built without CPCM-X (conda-forge's is). The
     report says which.
6. The poses are weighed by their free energies.
7. **Did the search miss a better pose?** When every pair is done, each one that has a related pair is tried in the poses of its relative (below).

Every pose also records what its shape in the pair costs each molecule (`strain_kcal` in the `--json` output): the energy and the solvation of the molecule cut out of the
pose, less those of the molecule alone. It should be a few kcal/mol above zero. Below −2 the result carries a note, because the molecule alone is then not in its lowest shape.

## When the search misses a better pose

Sixty start poses are a sample, and now and then none of them ends in the best place. A related molecule in the same run can show it: two acids that differ by one CF2 should sit in nearly the
same place on the same host. So at the end of a run each pair is tried in the poses of up to two others that have one molecule in common with it, while the other one is
related: the same charge, and at least two thirds of the heavy atoms of the larger molecule in one common piece. In a series of acids those are the ones a CF2 shorter and longer.

**Only pairs that are computed together can check each other.** On the command line that means one command: give it the whole series. The window computes one molecule at a time, so there the results of its
earlier runs count as relatives too, until QuantaBench is closed. Those earlier results are not checked again themselves. To check the first molecule of a series, compute it once more at the end.

The molecule is laid into the relative's refined poses, atom on atom where the two agree. It stays the isomer it was, also where the SMILES leaves a stereocentre open. Up to eight such starts are relaxed with GFN2-xTB, and the three lowest that are new get the full free
energy, as in step 5. If one of them is lower than the best pose of the pair's own search and would change ΔG by more than 0.5 kcal/mol, the result carries a warning. An example is diglyme and its next longer
relative on a primary ammonium, with GFN2-xTB energies and ALPB water:

```
quantabench-cli binding diglyme=COCCOCCOC ethyldiglyme=COCCOCCOCC --to primary-ammonium --level gfn2

WARNING, primary ammonium (protonated amine): the pose search missed a better pose. With ethyldiglyme laid into the pose of diglyme, the pair is 1.5 kcal/mol lower in free
energy than in the best pose that its own search refined. The shape of ethyldiglyme there is also 0.8 kcal/mol better for the molecule alone, so its other pairs can be too
strong by as much. ΔG was not changed and is probably too weak. Compute the pair again with more start poses and more of them refined
```

The warning was right: ΔG was +1.0 there and −1.7 kcal/mol with `--poses 200 --refine 6`, a better pose still than the borrowed one. Now diglyme got a warning, of 0.9 kcal/mol, from the
better pose of the longer one. So go on until no pair of the series has a warning.

- **It is a warning and changes nothing.** ΔG, the poses and the molecules alone stay what the pair's own search gave. Mixing in borrowed poses would treat the pairs of a table differently.
- **It compares free energies**, because ΔG is what people read. A pose that is lower only in the energy the search goes by gives no warning.
- **A better shape counts for the molecule alone too.** When the molecule would also be better alone in the shape it has there, the warning says by how much. ΔG gains only the rest, and can even be too strong.
  When next to nothing is left, there is a note instead of a warning. The other pairs of that molecule use the same shape of it alone, so their ΔG can be too strong by up to that much: compute them again together.
  For a molecule with itself the better shape counts twice.
- **What to do:** compute that pair again with more start poses (`--poses 200`) and more of them refined (`--refine 6`), together with the relative, so that it is checked again.
- **No warning is no proof.** The relative's search can have missed the same place. Two floppy molecules that hardly hold each other have many poses within 1 kcal/mol, and a warning there says little more than that three refined ones were too few. A pair without a relative is not checked at all. The last line of the report says how many were; if that line is missing, none was.
  `tried_in_poses_of` in the `--json` output names the relatives. When a calculation of the check fails, the pair gets a note, and it counts as checked only if a better pose was found all the same.
- The warning stands in the report, in the `notes` of the CSV and in the `--json` output, which has the better pose too (`missed_pose`). `--structures` writes that pose as `*.missed.xyz`. In the window the row
  gets a ⚠.
- **What it costs:** nothing for a pair without a relative. Three small acids on one ammonium took 1:49 minutes instead of 1:28. `--no-pose-check`, or the tick box under More options, leaves it out.

## How good it is

`scripts/binding_benchmark.py` compares the recipe with four sets of measurements; a stopped run goes on, and `--report` prints the tables:

- **`resin`**, the best of them: nine PFAS on three commercial strong-base gel resins at drinking water concentrations [3], as differences between the PFAS on a
  benzyltributylammonium site. The chloride and the polymer cancel. Measured: 0.7 kcal/mol per CF2, and a sulfonate about 2 kcal/mol below the carboxylate
  with as many fluorinated carbons.
- **`quaternary`**: the order of six quaternary ammoniums, from trimethyl to dodecyldimethyl, by the selectivity of resins that carry them [4].
- **`cyclodextrin`**: PFBA to PFOA in β-cyclodextrin against measured 1:1 association constants, all from ¹⁹F NMR titrations at pH 7 and room temperature: 290, 760, 23,500,
  430,000 and 500,000 L/mol, which is −3.4, −3.9, −6.0, −7.7 and −7.8 kcal/mol [8, 9]. That is −1.3 kcal/mol per CF2 on average, less at both ends. Calorimetry gives about −1 for the shorter
  chains [5]. The two longest acids also bind a second ring (2,300 and 1,200 L/mol [8]), which a 1:1 pair leaves out.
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
| five perfluorocarboxylates in β-cyclodextrin, rank correlation, before the repair [8, 9] | 1 | −0.90 | |

| Five perfluorocarboxylates in β-cyclodextrin, kcal/mol | PFBA | PFPeA | PFHxA | PFHpA | PFOA | rank correlation | per CF2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| measured ΔG [8, 9] | −3.4 | −3.9 | −6.0 | −7.7 | −7.8 | 1 | −1.3 |
| **recipe before 2026-12-25**, ΔG with CPCM-X | −12.6 | −11.4 | −9.8 | −10.8 | −8.8 | −0.90 | +0.8 |
| the same poses, search energy before the repair | −28.4 | −25.8 | −22.2 | −23.5 | −24.8 | −0.60 | +0.9 |
| the same poses, **search energy after the repair** | −17.0 | −17.7 | −17.3 | −16.4 | −18.8 | 0.30 | −0.2 |

**The cyclodextrin test failed, the fault is repaired, and the full test has not been run again.** The first run (60 start poses, three refined, 18 to 26 minutes a pair on the
workstation) put the shortest acid first and the longest last. It was 1 to 9 kcal/mol too negative.

**The fault.** The ring alone was one stored structure, relaxed once. It was not the lowest shape of the ring: relaxed by themselves, the rings cut out of the poses of PFBA, PFHpA and PFOA end
11.4 kcal/mol lower, all three in the same shape. For four of the 14 poses the ring was lower even as it sat in the pose, by up to 10.4 kcal/mol, and all of that was counted as binding.
An earlier version of this page said up to 15.4. That was measured against the stored coordinates, and the recipe had used them relaxed, which is 5.3 kcal/mol lower.

**The repair has two halves.** The better ring alone makes every acid weaker by the same 11.4 kcal/mol and changes no order. Then each pair gets the better ring as well, and that helps some more
than others: PFBA 0.0, PFPeA 3.3, PFHxA 6.5, PFHpA 4.3, PFOA 5.4 kcal/mol. PFBA had found that ring already, which is why it came out first. The recipe does both now (step 4), and the stored rings are the lowest
known: the old ones were 16.1 (α), 11.4 (β) and 15.1 kcal/mol (γ) higher.

**What the repair gives so far.** The two last rows are the energy that the search goes by: GFN2-xTB in ALPB water, without the thermal part and without CPCM-X. They start from the 14 poses of
the first run, two or three an acid, and not from 60 new ones. So they show what the repair does to the order, and they are no binding free energies. The reversal is gone, but the order is
**not right**: the five acids lie within 2.4 kcal/mol of each other where the measured ones span 4.4, and a difference below 2 kcal/mol is none. The search
scatters too: the same step for PFOA, done twice from rings alike within 0.01 Å, gave −18.1 and −18.8. Whether the whole recipe does better is open.
To find out takes the workstation, with an empty results file, because a pair that is in the file is not computed again:

```
python scripts/binding_benchmark.py new-results.json --set cyclodextrin --level gfn2 --threads 12 --verbose
```

`--pair PFBA --pair PFOA` runs only the two ends. A stopped run goes on.

The arms of the lowest β ring stand at 115 degrees, between the usual staggered angles. That may be a weakness of GFN2-xTB with ALPB, and a better method should look at it.

The numbers of the other three sets are from the recipe before the repair too. Their hosts are small, and on two groups with two anions the repaired recipe found nothing to correct (every
strain between 0.0 and +0.9 kcal/mol), but the sets have not been run again.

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
| which acid a cyclodextrin holds best | no: rank correlation −0.90 before the repair. After it only the search energies are known, 0.30 | 5 acids, β-cyclodextrin |
| does a pair of small ions bind at all | 0.7 and 2.9 kcal/mol too weak with CPCM-X, 6 to 7 too strong with ALPB | 2 pairs |
| which kind of group | not tested | |
| g-xTB or a density functional for the energies | not tested | |

Every line is one set of a few molecules, computed once, on one model of the site.

**What limits it.** The binding of two ions in water is what is left of two numbers of about 90 kcal/mol, the attraction and the lost
solvation. A continuum has no bridging water molecule, and a single pair has no second chain, no counter-ion and no pore. So read
differences: one PFAS over several groups, or several PFAS on one group. A difference below 2 kcal/mol is not one. A host with many hydroxyl groups or long
chains has many shapes of nearly the same energy, and the one it has alone must be as low as the one it has in the pair: the cyclodextrin test shows what happens when it is not. The recipe sees to that now, as far as its own poses reach.

**What others get.** For five perfluorocarboxylates in β-cyclodextrin a CREST and CENSO search with r²SCAN-3c energies came within 0.86 kcal/mol of
calorimetry on average [1]; molecular dynamics of seven PFAS in three cyclodextrins, in explicit water and in a continuum alike, missed it by 3.2 to 3.3 (root
mean square) [5]. For a single benzyltrimethylammonium site density functionals in a continuum put the exchange of chloride for PFOS, PFOA and PFHxA at +2
to +8 kcal/mol [6], where resins bind them by 4 to 9: the polymer around the site does much of the holding. Put as much of the pocket into the
model as you can.

## What is balanced between the pair and the two molecules alone

ΔG is a difference between three calculations. Whatever is done for one and not for the others ends up in it.

| Part | Pair and molecules alone | Effect |
|---|---|---|
| shapes | Searched together since 2026-12-25 (step 4). Before, the molecule alone could be in a worse shape than in the pair | was up to 11.4 kcal/mol for β-cyclodextrin |
| number of shapes weighed | **Not balanced.** Up to three poses are weighed together, each molecule alone counts with its lowest shape only | the pair at most 0.65 kcal/mol (RT ln 3) too strong |
| solvation | The same model for all three. The search uses ALPB and ΔG uses CPCM-X, so the lowest shape of the search need not be the lowest of the second. A result with that fault gets the note | not known |
| basis set superposition | GFN2-xTB and g-xTB have no correction for it that could be switched on. For a density functional `--counterpoise` corrects it, and it is off by default | makes a pair too strong, more in a small basis |
| motion | The same treatment for all three: GFN2-xTB frequencies, low modes as hindered rotors, and the change to 1 mol/L. The weak modes of the pair are the least certain | not known |
| symmetry | The lowest β ring has seven-fold symmetry and is counted so, as it should be: a guest has seven equal places in it. An irregular ring gets no such factor | 1.15 kcal/mol (RT ln 7) between a regular and an irregular ring, the same for every guest |
| charge | As drawn. The benchmark ran the acids as anions with a charge of −1 and the ring neutral, which is right at the pH of 7 of the titrations | none known |
| counter-ions and salt | None, in the pair or alone. They cancel unless the ion sits in the pair too | small for a neutral ring, large for two ions |
| water | A continuum. The water that leaves the hollow is not there, and it costs or gives more for a longer chain | not known, and a likely reason for a wrong slope |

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
   molecular dynamics of seven PFAS in three cyclodextrins. Passages of the text read. The single values are in its Table S1, which was not read.
6. Zwa, Mada, Dakshanamurthy, *Toxics* 2026, 14, 901, [10.3390/toxics14100901](https://doi.org/10.3390/toxics14100901).
7. Weiss-Errico, O'Shea, *J. Incl. Phenom. Macrocycl. Chem.* 2019, 95, 111-117, [10.1007/s10847-019-00930-w](https://doi.org/10.1007/s10847-019-00930-w): its
   Table 1 lists the association constants of PFBA and PFPeA with β-cyclodextrin from the authors' earlier titrations, and its introduction the 10⁵ L/mol of the long chains.
8. Weiss-Errico, O'Shea, *J. Hazard. Mater.* 2017, 329, 57-65, [10.1016/j.jhazmat.2017.01.017](https://doi.org/10.1016/j.jhazmat.2017.01.017). Read in its reprint, chapter 2 of
   M. J. Errico's dissertation, Florida International University 2018, [10.25148/etd.fidc006877](https://doi.org/10.25148/etd.fidc006877), Table 2.2: PFBA, PFPeA, PFHpA and PFOA in half
   D₂O, half H₂O.
9. Wilson, Verrall, *Langmuir* 1998, 14, 4710-4717, [10.1021/la9802365](https://doi.org/10.1021/la9802365): PFHxA. Not read. The value is the one that Table 3.3 of that dissertation quotes.
