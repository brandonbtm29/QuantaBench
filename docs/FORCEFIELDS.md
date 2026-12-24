# Force fields for fluorinated liquids and PFAS (FF-1 design note)

2026-11-28. Item FF-1 ("building a force field for PFAS in MD", Brandon, 2026-11-27). What QuantaBench should use to
parameterize PFAS and other fluorinated liquids for liquid-vapour σ (and later aqueous PFAS), what FF-1 built, how
far it reaches, and what is left. User-facing how-to: docs/ENGINES.md, "Liquid-slab MD and surface tension"; in
the app, Help > Methods guide... > MD force fields ([METHODS.md](METHODS.md#mdff-overview)).

## Recommendation in one paragraph

Stay in the OPLS-AA family and extend it only with published, OPLS-AA-compatible group parameters: Watkins &
Jorgensen's perfluoroalkyl types [2], the other fluorine types already in GROMACS' OPLS-AA distribution (fluoro-,
difluoro- and hexafluorobenzene, benzotrifluoride, monoalkyl fluorides, 2,2,2-trifluoroethanol) [1, 6], Pádua's
fluorocarbon/hydrocarbon junction torsions [8], Black et al.'s perfluoroether groups [12] and CL&P's sulfonyl and
carboxylate heads [9-11], all with OPLS-AA's
own transferable charges and geometric mixing. This is the route our own pilots validated (C6F14: σ 12.46 ± 0.40 mN/m
over four runs against Freire's 12.23 ± 0.14, +1.9 %) and the one the fluorinated-liquid literature validates for density, ΔHvap
and σ (below). It is built as the `oplsaa-pf` force field (`md.oplsaa_pf`). It covers the perfluorinated and the
simpler partly fluorinated molecules, the open-chain perfluoroethers (Black et al.'s groups [12]) and, since 2026-12-24, the
hydrofluoroethers R-O-CFn; it does not cover most functional PFAS (esters, ring ethers, amides, sulfonamides,
ketones, acids, CHF2 groups), because no published OPLS-AA group parameters exist for the CF2 next to those groups.
For those the next step is a per-molecule charge route inside OPLS-AA (LigParGen's 1.14·CM1A-LBCC [17, 18] or
1.2·CM5 [19]) with OPLS-AA Lennard-Jones and bonded terms, validated on the σ set's liquid densities before any σ
slab. GAFF2 stays out for fluorinated liquids (pilot: σ 2.6x, density +10 %), and OpenFF Sage is a cross-check, not
the route, until a density check on perfluorocarbons says otherwise.

## What the force field has to get right

- **The liquid density first.** σ rises steeply with liquid density along coexistence; a force field that misses
  the density by 10 % cannot give σ (the GAFF2 pilot: density +10 %, σ 32.18 vs 12.23, `pilot_GAFF2_report.md`). A
  1 ns bulk NPT is the cheap screen before a slab.
- **Dispersion summed properly** (pppm/disp or LJ-PME; MD-LR). The force field must have been fitted with a long-range
  treatment the slab can reproduce; OPLS-AA's were fitted with a cutoff plus a homogeneous tail correction, which is
  what full long-range dispersion gives in the bulk.
- **One mixing rule for all components.** OPLS-AA is geometric; GAFF, CHARMM and OpenFF are Lorentz-Berthelot.
  Combining parameters fitted under different rules gives large errors [27]. Every type in `oplsaa-pf` is
  geometric-mixing OPLS-AA.
- **H-F cross interactions.** Mixtures of hydrocarbons and fluorocarbons need an H-F (or C-F) cross term weaker than
  the geometric mean (about 25 % weaker in ε, Song et al. [28]; Pierce et al. used such a term for semifluorinated
  alkanes [13]; the Lisbon group applies 1.035 to σ_HF and 0.77 to ε_HF in hydrogenated/fluorinated mixtures [16]).
  For a pure liquid of one semifluorinated molecule the same intermolecular H-F pairs occur. `oplsaa-pf` does not
  apply such a term (global geometric mixing); see the caveats.
- **For aqueous PFAS (later):** ion and head-group parameters that match the water model's (CL&P and OPLS-AA ions
  were fitted with TIP3P/SPC-type water), and the counter-ion (Na+, K+) from the same family.

## The evidence

### Our pilots (`Runs/md-pilot-2026-11-20/`, NOVA and the MacBook)

| run | force field | σ (mN/m) | bulk density | against |
|---|---|---|---|---|
| A-fine + split test, four runs, 26 ns | OPLS-AA + W&J (`oplsaa`) | 12.46 ± 0.40 | 1.6716 g/cm³ (A-fine) | Freire 2006: 12.23 ± 0.14 (+1.9 %) |
| GAFF2 slab | GAFF2 + AM1-BCC | 32.18 ± 2.11 | 1.8364 (+10 %) | 2.6x Freire |

The measured σ are Freire et al. 2006's points as NIST TRC's ThermoML archive holds them
(trc.nist.gov/ThermoML/10.1021/je060199g.xml, 95 % expanded uncertainties; Brandon, 2026-11-28): C6F14 12.23 ± 0.14
mN/m at 298.15 K (the project compared against 12.33 until then), C8F18 14.47 ± 0.18 at 298.35 K (14.50 before),
C6F6 22.02 ± 0.18 at 298.45 K (22.11 before), perfluoro(methylcyclohexane) C7F14 15.10 ± 0.15 at 298.35 K (the same).
The nearest points are 0.2-0.3 K above 298.15 K; interpolated to 298.15 K they are 14.49 and 22.06 (C7F14 15.12),
well inside their uncertainties.
| OpenFF Sage | written (`c6f14_openff_ewald`), never run | | | |

### Published validations of the candidate force fields on fluorinated liquids

| force field | molecules | density | ΔHvap | σ | ref |
|---|---|---|---|---|---|
| OPLS-AA, Watkins & Jorgensen | CF4 to C6F14, branched, c-C4F8, c-C5F10 (MC, 12 Å + tail) | mean unsigned error 1 % (C6F14 1.681 vs 1.675 at 25 °C) | < 3 % (C6F14 7.86 vs 7.51 kcal/mol) | not fitted | [2] |
| same | C6-C9 perfluoroalkanes, slabs, 16 Å + tail | near experiment | | C6F14 11.25 vs 11.36 (Caço); C7-C9 within -1 to +3 % of older data | [3] |
| OPLS-AA + W&J, modified H-F terms | semifluorinated alkanes F(CF2)n(CH2)mH | agrees with the available data | | agrees (abstract) | [13] |
| OPLS-AA: W&J tail + TFE's -CF2CH2OH + Pádua junction | 1H,1H-perfluoroalcohols, n:1 FTOH (2:1-5:1) | within 2 % (Table 7) | 4-11 % high | MD slabs (14 Å, LJ-PME, 20 ns): 1-2.5 mN/m above measured for all six n:1 FTOH at 298 and 323 K (Silva et al. 2020, §3.3, Fig. 8) | [14, 15] |
| OPLS-AA-based PFPE (Black et al.) | perfluorodiglyme, perfluorotriglyme | < 0.02 g/cm³ | < 0.3 kcal/mol | | [12] |
| OPLS-AA (GROMACS) | 146 organic liquids incl. fluorobenzenes | OPLS somewhat better than GAFF | | cutoff-biased in [6]; 61 liquids with a proper long-range correction in [7]; LJ-PME in [20] | [6, 7, 20] |
| GROMOS 54A7 (ATB) | 19 PFAS | about 10 % too high | | | [24] |
| GAFF / GAFF2 | general organics; no perfluorocarbon σ or density benchmark found | GAFF density errors larger than OPLS [6] | | | [6]; our pilot |
| GAFF2, Träg & Zahn refit | perfluoro- and mixed alkanes | not reported | | | torsions only [21] |
| OpenFF Sage 2.0 | drug-like organics; no fluorocarbon σ/density benchmark found | ρ(x) of mixtures improved | | | [22] |
| HFE-specific all-atom FFs | HFE-7000 (Zhang et al.), HFE-7000 to 7500 (Aminian & Vinš) | 0.8 % (VLE) | 2.3 % | | [25, 26] |
| refrigerant-specific FFs | R134a (Peguin et al.), HFOs (Wang & Tse, polarizable) | 0.7 % | 2.2 % | in the measured range; MAE 1.36 mN/m | [29, 30] |

(The literature review of 2026-11-22, `SyncThing/Literature Reviews/2026-11-22 MD surface tension cutoffs and force
fields/`, has the wider evidence; this table adds [12, 14, 16, 25, 26, 29, 30] read for FF-1.)

### Options compared

| route | fits our validated C6F14 model | PFAS functional groups | charges | runs locally | verdict |
|---|---|---|---|---|---|
| **OPLS-AA + published fluorinated groups (`oplsaa-pf`)** | identical | only where a paper parameterized the group | OPLS-AA transferable group charges | yes, in process | **build now (FF-1)** |
| OPLS-AA + LigParGen (BOSS typing, 1.14·CM1A-LBCC) [17, 18] | same LJ family | any organic molecule | per molecule, CM1A from AM1 x 1.14 + bond corrections | no: BOSS is closed, the web server sends the SMILES out | the standard way to fill the gaps; needs a local equivalent |
| OPLS-AA + 1.2·CM5 [19] or AM1-BCC | same LJ family | any | CM5 from a Hirshfeld analysis (Psi4) or AM1-BCC (AmberTools) | yes (Psi4, AmberTools) | candidate for the gaps; not published for PFAS liquids, must be validated |
| OpenFF Sage 2.x [22] | Lorentz-Berthelot | any | AM1-BCC | yes (conda env) | cross-check; run the 1 ns C6F14 density first |
| GAFF2 (+ Träg & Zahn torsions) [21] | Lorentz-Berthelot | any | AM1-BCC / RESP | yes | out for fluorinated liquids (pilot) |
| TraPPE-UA | united atom | perfluoroalkanes, few heads | own | partly | no all-atom H/F detail, no PFAS heads |
| CGenFF / CHARMM | Lorentz-Berthelot | many | own | external | no perfluorocarbon σ/density benchmark found |
| GROMOS 54A7 / ATB [24] | different | many | ATB | web | density about 10 % high for PFAS |
| PFAS- or class-specific FFs (Barbosa 2024 [23], Isele-Holder 2014 [31], HFE and refrigerant FFs) | various | one class each | own | parameters in papers | import class by class where they fit OPLS-AA's rules |

## What FF-1 built: `--ff oplsaa-pf` (`md.oplsaa_pf`)

**Scope, most common first in the project's sets.** Perfluoroalkanes (linear, branched, cyclic; exactly `oplsaa`'s
types and terms); semifluorinated chains (a perfluoroalkyl block on an alkyl chain, as in fluorotelomer
backbones); benzene rings with H, F, CF3, CH3, CH2R and Br; monoalkyl fluorides; alcohols, 2,2,2-trifluoroethanol and
the 1H,1H-perfluoroalcohols; open-chain perfluoroethers and perfluoropolyethers (with -CF2CH2OH ends); dialkyl ethers and
hydrofluoroethers (HFE-7000 to HFE-7500, since FF-1f);
perfluoroalkanesulfonate anions (triflate, PFBS ... PFOS) and trifluoroacetate; Li+, Na+ and K+. The liquid slab takes
neutral molecules only; the anions and cations are for films on water (`md water-slab`, docs/ENGINES.md).

**Sources** (every number is stored as its source writes it, with its line; `scripts/check_oplsaa_pf_params.py`
re-reads the three files and checked all 204 entries, 0 mismatches, 2026-11-28; a test with three planted errors
showed it catches them):

| what | source |
|---|---|
| alkanes, perfluoroalkanes (opls_135-140, 961-965), benzene, fluorobenzene (145/146, 718/719) | GROMACS oplsaa.ff (commit bc88adaf4e), as `md.oplsaa` [1, 2, 5] |
| hexafluorobenzene, difluorobenzene, benzotrifluoride, bromobenzene ring types (opls_720-730) | GROMACS oplsaa.ff; added there for Caleman et al.'s liquid benchmark (foyer cites [6]) |
| toluene / ethylbenzene CH3, CH2 (148, 149); alcohols (154, 155, 157-159) | GROMACS oplsaa.ff [1] |
| monoalkyl fluorides (956-960) | GROMACS oplsaa.ff, which marks them "tentative" |
| 2,2,2-trifluoroethanol (160-165) and its CT_4 bonded terms | GROMACS oplsaa.ff ("Duffy's TFE" in [14]) |
| fluorocarbon/hydrocarbon junction torsions | Pádua 2002 [8], as CL&P's il.ff (commit 898c19d5a4, MIT) lines 455-461 carry them |
| perfluoroether groups: ether O, CF3-O, O-CF2-O, CF2(O)C, CF(O)C2, the Zdol -CF2CH2OH end, their bonded terms | Black et al. 2017 [12], as the authors' foyer file PFE.xml (mosdef-hub/forcefield_perfluoroethers, commit f8fa0aff6c; no license file, numbers cited, not copied as a file) |
| sulfonate (triflate) and perfluoroalkanesulfonyl head; trifluoroacetate | CL&P il.ff [9-11] |
| dialkyl ethers (opls_180, 181, 182, 185) and their bonded terms, since FF-1f | OPLS-AA [1] as the parameter file in the supplement of Soft Matter 2014, doi:10.1039/c4sm02275k writes it |
| Li+, Na+, K+ | GROMACS oplsaa.ff opls_406-408 (Åqvist [32]) |

**Rules** (in `md/oplsaa_pf.py`):
- **Typing** by explicit environment rules (RDKit), each pointing to its source; an atom no rule covers refuses the
  molecule with the atom and the reason. Nothing is guessed.
- **Charges are never redistributed.** Each atom carries its type's published charge (OPLS-AA's neutral groups),
  and the molecule must add up to its formal charge exactly. One value is derived, by a published rule: Silva et al.'s
  1H,1H-perfluoroalcohols take TFE's parameters for -CF2CH2OH "adjusting the partial charge of the fluorinated carbon
  to maintain the neutrality of the molecule" [14]: +0.326 e (labelled in the molecule's notes).
- **Bonded terms** are looked up in a fixed order: Black et al.'s PFE.xml for a term touching a perfluoroether atom;
  CL&P for a term touching an anion head; W&J's own C-C-C-C torsion for four perfluoroalkyl carbons (also through
  an O-bonded or Silva CF2, which have no C-C-C-C term of their own); GROMACS' TFE terms (bond type CT_4); Pádua's junction torsions for a
  fluorocarbon/hydrocarbon junction; then GROMACS by bond type, exactly as GROMACS looks it up (exact, then
  X wildcards). A term found nowhere refuses the molecule.
- **Perfluoroether torsions have phase angles** (Black et al.'s CFn-O terms), which LAMMPS' `dihedral_style opls`
  cannot hold: such a molecule is written with `dihedral_style fourier`, its OPLS torsions converted exactly
  (K = V/2, d = 0° or 180°; a test checks the energy at every angle). The OpenMM engine reads fourier torsions.
- **One labelled transfer**: the C-C-C-O torsion of a 1H,1H-perfluoroalcohol (CF2-CF2-CH2-OH) is in none of the
  sources (Silva et al. say they took the missing junction torsions from Pádua, whose set has no C-C-C-O term); the
  TFE CH2 is read as a plain CT and GROMACS' hydrocarbon alcohol term (ffbonded.itp line 1607) is used. Those
  molecules are tagged `transferred`.
- **Tier of each molecule** (`TypedMolecule.tier`, `.recipe`, in README.txt and liquid_setup.json): `published`
  (it follows a published recipe: W&J perfluoroalkanes, OPLS-AA alkanes/aromatics/alcohols/alkyl fluorides, the
  semifluorinated W&J + Pádua recipe, TFE, Silva's alcohols, Black et al.'s perfluoroethers, CL&P's anions),
  `composed` (published groups combined in
  a way no paper validated, e.g. an n:2 fluorotelomer alcohol) or `transferred`.

**What stays the same.** For every molecule `oplsaa` types, `oplsaa-pf` gives the same types, charges,
Lennard-Jones and bonded terms (a test compares them term by term, C6F14 and the fluorinated benzenes included, with
either F-C-C-F torsion, and C6F14's ff.params numbers line by line), so the validated C6F14 model is unchanged: the
pilots' own ff.params files (`c6f14_oplsaa_ewald`, `_finemesh`, `_cutoff16`) are identical, line for line, to what
`oplsaa-pf` writes (NOVA, 2026-11-28). Until FF-1b hexafluorobenzene and the other benzenes with neighbouring ring F
were the exception (caveat 1).

**The default `--ff` (FF-1b, Brandon 2026-11-28).** `oplsaa` stays the default. Without `--ff`, a molecule `oplsaa`
refuses but `oplsaa-pf` types gets `oplsaa-pf` automatically: `md liquid-slab` prints a NOTE saying why and that
`--ff oplsaa` keeps the strict behaviour, and the force field asked for, the one used and the reason go into README.txt,
liquid_setup.json (`forcefield`), run.json (the parameterization's component: `forcefield_requested`,
`forcefield_automatic`, `forcefield_reason`) and ff.params' header (`md.forcefield.type_molecule(ff=None)`,
`TypedMolecule.ff_choice`). Because `oplsaa-pf` gives `oplsaa`'s model wherever `oplsaa` types, the switch only widens
the coverage; it never changes a molecule `oplsaa` covers. An explicit `--ff oplsaa` still refuses, and a molecule
both refuse is refused with both reasons.

### Caveats (each also in the code or the molecule's notes)

1. **Hexafluorobenzene.** Until FF-1b `md.oplsaa` typed every aromatic C-F with fluorobenzene's opls_718/719
   (q ±0.22); GROMACS has hexafluorobenzene's own opls_720/721 (q ±0.13) and foyer assigns them. The validation below
   favours 720/721 clearly (density -1.9 % and ΔHvap +0.9 kJ/mol, against +7.6 % and +21 kJ/mol with 718/719).
   Since FF-1b (Brandon, 2026-11-28) both backends type a ring C-F the way GROMACS does: 718/719 with no fluorinated
   ring neighbour, 727/728 next to one (the difluorobenzenes' types), 720/721 between two. Besides C6F6 that changes
   `oplsaa` for the benzenes with neighbouring ring F (1,2-difluoro-, 1,2,4-trifluoro-, the tetrafluoro- and
   pentafluorobenzene: 6 molecules of the PFAS QSAR set; none of the σ set but C6F6); none of them was validated
   with either typing. The never-run pilot folder `c6f6_oplsaa_ewald` (718/719) was written again with 720/721; the
   2026-11-20 version is kept in `Runs/md-pilot-2026-11-20/_superseded_2026-11-28/`.
2. **W&J's F-C-C-F torsion.** Watkins & Jorgensen's Table 5 has F-C-C-F V1 = -2.500, V3 = 0.250 kcal/mol (the project's
   extraction, `Runs/md-plan-2026-11-19/wj2001_oplsaa_perfluoroalkane_params.csv`; CL&P and Black et al.'s PFE.xml
   carry the same V3). GROMACS' oplsaa.ff (and foyer) apply their 1,2-difluoride term instead, which has V3 = 0. The
   pilots ran with GROMACS' term, and it stays the default of both OPLS-AA backends so that C6F14 stays the validated
   model (Brandon, 2026-11-28). `--fccf-torsion wj2001` (`type_molecule(..., fccf_torsion="wj2001")`) gives every
   F-CT-CT-F the paper's term instead (labelled `F-CT-CT-F W&J 2001`); the choice is in ff.params' header,
   liquid_setup.json and run.json (`options`). C6F14's bulk density with each (FF-1b, the workstation, FF-1's protocol: 100
   molecules, 12 Å + tail, 0.25 ns NPT, the first 0.1 ns dropped; `Runs/ff-1b-2026-11-28/c6f14_fccf/`): V3 = 0
   1.668 ± 0.007 g/cm³ (-0.4 % against the measured 1.675; FF-1's run 1.667), V3 = 0.25 1.687 ± 0.006 (+0.7 %;
   W&J's own Monte Carlo with their term: 1.681 ± 0.005). The paper's term makes the liquid 1.1 % denser (+0.019 ±
   0.009 g/cm³, about two standard errors, which are lower bounds for runs this short); both stay within 1 % of the
   measured density, and which gives the better σ would need slabs.
3. **No H-F cross term.** Semifluorinated molecules use global geometric mixing. Pierce et al. reduced the H-F
   interaction for their semifluorinated alkanes [13]; without it, attraction between CH and CF segments is too
   strong [28], so density and σ of those liquids may come out high. Adding pair-specific cross terms needs the
   writers to emit `pair_coeff i j` (and OpenMM exceptions): not done.
4. **Monoalkyl fluorides are "tentative" in GROMACS' own file**, and no liquid validation of opls_956-960 was found.
5. **Long perfluoroalkyl chains**: OPLS-AA overpredicts their melting point and σ grows too fast with chain length
   [3]; above about C10 expect crystallization in slabs.
6. **Perfluoroethers mix two F-C-C-F terms**: a term that touches an O-bonded carbon takes Black et al.'s
   (V3 = 1.046 kJ/mol, W&J's paper value), one inside a perfluoroalkyl chain GROMACS' (V3 = 0, as in the pilots;
   with `--fccf-torsion wj2001` W&J's too, so all of them agree).
   Black et al.'s own molecules (perfluorodiglyme, -triglyme, Krytox, Zdol) have no chain C-C-C-C; through an O-bonded
   carbon it takes W&J's perfluoro torsion here.
7. **Anions**: the PFSA combination (W&J chain + CL&P's perfluoroalkanesulfonyl head) is what Damião et al. describe
   for PFSAs in water (per the 2026-11-22 literature review; their own files not checked).
8. **Perfluoroalkanoates (PFBA to PFOA and on) have a head of our own**, the one exception to "published parameters only"
   (next section). They are always `transferred`, and the pre-flight check warns.

### The perfluoroalkanoate head (FF-1e, 2026-12-24)

CL&P has trifluoroacetate, and nothing in OPLS-AA, GROMACS' files or CL&P has the CF₂ between a carboxylate and a
perfluoroalkyl chain. What `oplsaa-pf` does for it:

- **Charges and Lennard-Jones:** CL&P's trifluoroacetate, with one F (−0.20 e) replaced by the neutral chain, so the α carbon
  has 0.40 − 0.20 = +0.20 e. CL&P itself does this between triflate and its perfluoroalkanesulfonyl head (+0.35 to
  +0.19). The rest of the chain is W&J's, every CF₂ and CF₃ neutral.
- **C-C-C angle at the α carbon:** CL&P's perfluoroalkyl one (112.7°, 488.3 kJ/mol). In the scans below it opens to 113 to
  116°, quantum chemistry's to 114 to 117°. The C-CO₂ bond keeps CL&P's 1.55 Å; quantum chemistry has 1.59.
- **Three torsions** that trifluoroacetate does not have, fitted to relaxed scans of C₂F₅CO₂⁻ and C₃F₇CO₂⁻ at
  ωB97X-D3(BJ)/def2-TZVPD on B3LYP-D3(BJ)/def2-SVPD geometries (PySCF), in OPLS form, kJ/mol:

| torsion | V1 | V2 | V3 | V4 | what the scan shows |
|---|---|---|---|---|---|
| O₂-CO-CF₂-CF | 0 | 2.02 | 0 | 0 | a nearly free rotor: 0.24 kcal/mol over the whole turn, lowest with a C-C-C-O of 0°. Without the term the model prefers 90° by 0.65 |
| F-CF-CF₂-CO | 0 | 0 | 0 | 0 | a barrier of 3.2 kcal/mol, which the other terms already give (3.2) |
| CF-CF-CF₂-CO | 40.20 | 0.64 | −4.90 | −4.19 | the chain beside the head: lowest bent at 60°, 0.4 kcal/mol higher in the chain's own helix at 165°, 2.7 between them at 120°. The fit follows it within 0.16 kcal/mol from 30 to 180°, and gives the point at 15°, which it did not see, within 0.1 |

W&J's own torsion inside the chain has the same shape (V1 = 27.7), and there the straight helix is lowest. Beside the carboxylate the
bent form gains, so the first bond of the tail is bent more often than the others.

**Not tested yet: a film or a solution.** The check is known: sodium perfluorooctanoate at its critical micelle concentration has
41 ± 2 Å² per molecule by neutron reflection and 40 ± 2 by tensiometry, and 22.6 mN/m (Hill et al. 2018,
[10.1016/j.jcis.2018.07.023](https://doi.org/10.1016/j.jcis.2018.07.023)); `md water-slab-properties` prints it beside a PFOA film.

**A published alternative, not compared yet:** Barbosa, Tavares and Striolo (J. Chem. Theory Comput. 2024, 20, 7300,
[10.1021/acs.jctc.4c00459](https://doi.org/10.1021/acs.jctc.4c00459)) fitted force fields for perfluoroalkyl carboxylic and sulfonic
acids to ab initio calculations and give them as GROMACS files. Others take PFOA from LigParGen.

## Hydrofluoroethers (FF-1f, 2026-12-24)

HFE-7000, -7100, -7200, -7300 and -7500 are R-O-CFn: a methyl or ethyl group on one side of the O and a perfluoroalkyl group on
the other. No published OPLS-AA set covers them, and of the two force fields made for some of them [25, 26] only the abstracts were read,
so neither was taken over. But two published halves meet at the O:

| | O | carbon beside it, with its H or F | O's σ and ε | C-O-C |
|---|---|---|---|---|
| OPLS-AA, dialkyl ethers [1] | -0.40 e | CH3 or CH2: +0.20 e | 2.90 Å, 0.140 kcal/mol | 109.5° |
| Black et al., perfluoroethers [12] | -0.40 e | CF3, CF2 or CF: +0.20 e | 2.79 Å, 0.152 kcal/mol | 121.4° |
| **hydrofluoroether, here** | -0.40 e | one of each | the mean: 2.845 Å, 0.146 kcal/mol | 112.0° (fitted) |

So a molecule with one side of each is neutral with every charge as published, and FF-1's rule, that no charge is redistributed,
holds. The alkyl side keeps OPLS-AA's bonded terms, the perfluoroalkyl side Black et al.'s and W&J's. Two things had to be decided:

- **The O's size.** Black et al. fitted theirs with the Lennard-Jones potential cut and shifted at 12 Å; with the long-range part, which all runs
  here have, it binds too strongly (BACKLOG, FF-1d), while OPLS-AA's own binds too weakly for a perfluoroether. The mean is a choice, not a fit.
- **The C-O-C angle and the torsions about the O's two bonds** were fitted to quantum chemistry: relaxed scans at ωB97X-D3(BJ)/def2-TZVPP on
  r2SCAN-D3(BJ)/def2-SVP geometries. The angle's 112.0° at rest gives the scans' geometries within 1° (root mean square; the liquid's mean is wider, because the two groups push
  each other apart). The torsions are OPLS V1 to V4 in kJ/mol:

| Torsion | V1 | V2 | V3 | V4 | Fitted to | Off by, rms (largest), kcal/mol |
|---|---|---|---|---|---|---|
| CT-OS-CF-CF, O on a CF2 | −2.078 | 3.907 | 2.354 | −0.634 | CH3OCF2CF3, 10 points | 0.07 (0.13) |
| CT-OS-CF-F, O on a CF2 or CF3 | | | 2.354 | | the same | |
| CT-OS-CF-CF, O on a branched CF | 0.086 | 8.964 | 2.583 | 0.749 | CH3OCF(CF3)2, 7 points | 0.13 (0.24) |
| CT-OS-CF-F, O on a branched CF | | | 2.583 | | the same | |
| CT-CT-OS-CF | −7.416 | 0.569 | 0.649 | | C2H5OCF2CF3, 7 points | 0.07 (0.13) |
| HC-CT-OS-CF | | | 1.080 | | the methyl group of CH3OCF3, 3 points | 0.02 (0.03) |

  Within one scan a threefold term on the C and one on the F cannot be told apart, so it is shared out equally. OPLS-AA's own ether torsions about the C-O bond, tried first, were far too stiff
  here: up to 3.9 kcal/mol too high along the ethyl group's scan, and 2.6 kcal/mol instead of 1.1 for turning the methyl group. Not fitted, and so a check: CH3OCF3 about its
  O-CF bond, 4 points, rms 0.07, the barrier 2.70 kcal/mol in the scan and 2.63 here.

**HFE-7000's density comes out right:** 1.402 ± 0.005 g/cm³ at 25 °C and 1 atm against 1.4043 measured (Rausch et al. 2015, 10.1021/acs.jced.5b00691), and no liquid went into the fit.
It is one short run on a CPU: 110 molecules, 0.4 ns after 0.1 ns, 9 Å cutoff with the tail correction, PPPM, rigid C-H bonds, 2 fs. The heat of vaporization, the surface
tension and the branched ethers (HFE-7300, -7500) have not been compared yet.

Every such molecule is labelled `transferred` and says why in its notes. Refused, because one of the two halves is missing: an O next to a CHF or
CHF2 group, a CH2 that carries a fluorinated carbon (CH3OCH2CF3), an O in a ring, on a benzene ring, or beside a C=O. Dialkyl ethers with CH3 and CH2
groups at the O (diethyl ether, the glymes) are typed too, as `published`.

HFE-7100 and -7200 are sold as mixtures of the n- and the isobutyl isomer, so a run needs both or a comparison with one isomer's data.

## Coverage (2026-11-28, NOVA; `Runs/ff-1-2026-11-27/coverage_summary.md`, per-molecule CSVs there)

| set | molecules | `oplsaa` | `oplsaa-pf` | published / composed / transferred |
|---|---|---|---|---|
| fluorinated σ liquids in the SIGMA-4 pool | 93 | 19 | 29 | 29 / 0 / 0 |
| the same, with FF-1f's hydrofluoroethers (2026-12-24) | 93 | 19 | 32 | 29 / 0 / 3 |
| fluorinated σ rows that boil below 25 °C or are solid | 21 | 3 | 5 | 5 / 0 / 0 |
| PFAS QSAR set, fluorinated (qsar-2026-11-19, anions at pH 7) | 3,857 | 75 | 384 | 298 / 66 / 20 |

- σ set: all perfluorinated alkanes and cycloalkanes, perfluorodibutyl ether, all simple fluoroaromatics but
  octafluorotoluene and 1-fluoronaphthalene, and the 1-fluoroalkanes. Not covered: the perfluoroamines, 30 esters
  (Jasper's fluorinated esters: ester O next to CF2, and most carry an H(CF2)n terminus), 6 ethers (HFEs and
  omega-H ethers), CHF2 groups (18 molecules' first refusal), chlorine (6), N and P compounds, Novec 649,
  TFA (neutral acid).
- PFAS set: semifluorinated chains (158 molecules) and perfluoroalkanes (64) are most of the gain; then the n:2 FTOHs
  and other alcohols on semifluorinated chains (composed), 24 perfluoroethers and PFPE alcohols, the n:1 FTOHs
  (transferred), 12 perfluoroalkanesulfonates. First refusal reasons, most common first:
  nitrogen (1,153), ether/ester/carbonyl/acid O (827), iodine (234), S outside a sulfonate (231), chlorine (212),
  sp2 carbons (200), CHF2 (138), P (119), Si (87).

## Validation in the cloud container (2026-11-28)

Bulk NPT at 298.15 K and 1 atm with `md.liquid`'s bulk stage: 2,000-2,100 atoms (90-170 molecules), LJ 12 Å with the
analytic tail, PPPM Coulomb 1e-5, 0.2-0.25 ns with the first 0.1 ns dropped, one CPU thread. ΔHvap = E_gas - E_liq/N
+ RT, with E_gas from 64 non-interacting copies of the molecule under Langevin dynamics (0.5 ns). For the two
near-rigid molecules that E_gas matches the harmonic estimate (C6F6 15.65 vs 15.55, 4-fluorotoluene 14.33 vs
14.32 kcal/mol). Two earlier gas protocols gave wrong energies and were dropped: one molecule under Langevin with its
angular momentum removed, and 64 copies under a single Nosé-Hoover thermostat, which is not ergodic for
non-interacting molecules. The full table, the sources of the measured values and the run files are in
`Runs/ff-1-2026-11-27/validation/validation.md`.

| liquid | `--ff` (tier) | ρ (g/cm³) | measured | ΔHvap (kJ/mol) | measured | published MD, same model |
|---|---|---|---|---|---|---|
| C6F14 | `oplsaa-pf` = `oplsaa` (published) | 1.667 (-0.5 %) | 1.675 | 31.7 | 31.4 | W&J 2001 MC 1.681, 32.9; pilot bulk 1.672 |
| C6F6, opls_720/721 | `oplsaa-pf` (published) | 1.582 (-1.9 %) | 1.612 | 36.8 | 35.9 | |
| C6F6, opls_718/719 ¹ | `oplsaa` | 1.735 (+7.6 %) | 1.612 | 57.1 | 35.9 | |
| 3:1 FTOH | `oplsaa-pf` (transferred) | 1.585 (-0.7 %) | 1.595 | 53.9 | 48.3 | Silva et al. 2016: 1.603, 53.2 |
| 4-fluorotoluene | `oplsaa-pf` (published) | 0.983 (-1.2 %) | 0.996 ² | 39.8 | 39.4 | |
| 1-fluoroheptane ¹ | `oplsaa-pf` (published, "tentative" types) | 0.786 (-2.5 %) | 0.806 | 41.3 | 40.8 (302 K) | |
| toluene (method check) ³ | `oplsaa-pf` (OPLS-AA) | 0.859 (-0.3 %) | 0.862 ² | 39.2 | 37.8 (301 K) | |
| n-hexane (method check) ³ | `oplsaa` (OPLS-AA) | 0.654 (-1.0 %) | 0.661 ² | 32.9 | 32.0 (301 K) | |

¹ NPT cut at about 160 ps by a container restart and averaged over the last ~100 ps. ² A weak measured value (product
sheets and compilations disagree on the temperature). ³ Resumed from its restart file after a container restart, and
run to the end.

What this shows:
- **C6F14**, the model the pilots validated for σ, comes out at -0.5 % in density and +0.3 kJ/mol in ΔHvap
  (Watkins & Jorgensen's own Monte Carlo: +0.4 % and +1.5 kJ/mol; the pilots' 1 ns bulk: 1.672): the protocol and
  the writers reproduce the published model.
- **The 3:1 FTOH recipe reproduces Silva et al.'s own MD** (density within 1 %, ΔHvap 53.9 vs their 53.2 ± 1.0). Its
  ~12 % excess over the measured ΔHvap is the recipe's: Silva et al.'s MD has it too. This checks the derived CF2
  charge and the labelled torsion transfer only as far as these two properties go.
- **The fluorotelomer alcohol's ΔHvap excess is accepted** (Brandon, 2026-11-28): +5.6 kJ/mol against the measured
  48.3 (Silva et al.'s own MD with the same recipe: +4.9). It stays, uncorrected, because (1) it belongs to the
  published recipe, not to our implementation: the model reproduces its authors' MD in density (-0.7 % here, +0.5 %
  theirs) and ΔHvap within the error bars, which is what checks the derived CF2 charge and the labelled torsion
  transfer; (2) FF-1's rule is to use published parameters as published and never tune a group to one property, and
  a correction would make the n:1 FTOHs a model no paper validated; (3) the density, which σ follows most closely,
  is within 1 %; (4) refitting the fluorinated alcohols against density, ΔHvap and σ together is FF-3's job, where
  this excess is a target. What it means for σ: a ΔHvap 12 % high says the liquid is too cohesive, so an n:1 FTOH
  slab's σ may come out high; read such a σ with that in mind.
- **Hexafluorobenzene needs its own types**: opls_720/721 are within 2 % and 1 kJ/mol; fluorobenzene's 718/719 bind
  far too strongly (+7.6 %, +21 kJ/mol). See caveat 1.
- **Ring F and alkyl F**: 4-fluorotoluene and 1-fluoroheptane are within 1.2-2.5 % in density and 0.5 kJ/mol in
  ΔHvap, so the "tentative" monoalkyl fluoride types hold up for these two properties.
- **Method checks**: plain OPLS-AA toluene and n-hexane come within 1 % in density and 1.4 kJ/mol in ΔHvap, so the
  protocol adds no large error of its own.
- The `oplsaa-pf` densities all come out 0.5-2.5 % low. With runs this short and boxes this small, read each to
  about ± 1 % (the standard errors, 0.2-0.4 %, are lower bounds).
- **Not tested**: σ (that needs slabs: proposal in the FF-1 report), the perfluoroethers, the sulfonates (ions; the
  liquid stage refuses them), and anything in water.

## Next steps (FF-1 follow-ups, BACKLOG)

1. σ slabs for the covered liquids that have measured σ, as Brandon's decision (proposal in the FF-1 report).
2. A charge route for the groups with no published charges (LigParGen-style 1.14·CM1A-LBCC, or 1.2·CM5 from Psi4),
   OPLS-AA LJ and bonded terms by bond type, gated by the bulk density of the σ set's esters and ethers.
3. CHF2 and HFC groups: the same way as the hydrofluoroethers, or from the class-specific force fields above. The
   hydrofluoroethers still need density, ΔHvap and σ of HFE-7000, -7300 and -7500 from full-length runs.
4. The H-F cross term (pair-specific `pair_coeff i j`) for semifluorinated molecules.
5. Aqueous PFAS: films on water are in (`md water-slab`, MD-WATER-1). Left: the test of the PFCA head on a PFOA film, and ions fitted
   with the water used.

## References (checked against Crossref, 2026-11-28)

1. Jorgensen, Maxwell, Tirado-Rives. J. Am. Chem. Soc. 1996, 118, 11225-11236. doi:10.1021/ja9621760
2. Watkins, Jorgensen. Perfluoroalkanes: conformational analysis and liquid-state properties from ab initio and Monte
   Carlo calculations. J. Phys. Chem. A 2001, 105, 4118-4125. doi:10.1021/jp004071w
3. Tsige, Grest. Surface tension and surface orientation of perfluorinated alkanes. J. Phys. Chem. C 2008, 112,
   5029-5035. doi:10.1021/jp710678w
4. Freire et al. Surface tension of liquid fluorocompounds. J. Chem. Eng. Data 2006, 51, 1820-1824.
   doi:10.1021/je060199g (the σ values as NIST TRC's ThermoML archive holds them: trc.nist.gov/ThermoML/10.1021/je060199g.xml,
   read 2026-11-28)
5. Jorgensen, Ulmschneider, Tirado-Rives. J. Phys. Chem. B 2004, 108, 16264-16270. doi:10.1021/jp0484579 (aromatic C-F
   types, as foyer cites them)
6. Caleman et al. Force field benchmark of organic liquids. J. Chem. Theory Comput. 2012, 8, 61-74.
   doi:10.1021/ct200731v
7. Zubillaga et al. Surface tension of organic liquids using the OPLS/AA force field. J. Chem. Theory Comput. 2013, 9,
   1611-1615. doi:10.1021/ct300976t
8. Pádua. Torsion energy profiles and force fields derived from ab initio calculations for simulations of
   hydrocarbon-fluorocarbon diblocks and perfluoroalkylbromides. J. Phys. Chem. A 2002, 106, 10116-10123.
   doi:10.1021/jp025732n (title as Crossref has it, checked 2026-11-30)
9. Canongia Lopes, Pádua. Molecular force field for ionic liquids composed of triflate or bistriflylimide anions.
   J. Phys. Chem. B 2004, 108, 16893-16898. doi:10.1021/jp0476545
10. Shimizu et al. Molecular force field for ionic liquids V. J. Phys. Chem. B 2010, 114, 3592-3600.
    doi:10.1021/jp9120468
11. CL&P il.ff (Canongia Lopes, Pádua et al.), github.com/paduagroup/clandp, commit 898c19d5a4 (version 2026/10/09;
    triflate's OTF and trifluoroacetate cite PCCP papers by line)
12. Black et al. Perfluoropolyethers: development of an all-atom force field ... J. Phys. Chem. B 2017, 121,
    6588-6600. doi:10.1021/acs.jpcb.7b00891
13. Pierce, Tsige, Borodin, Perahia, Grest. Interfacial properties of semifluorinated alkane diblock copolymers.
    J. Chem. Phys. 2008, 128, 214903. doi:10.1063/1.2924120
14. Silva et al. Vapor pressure and liquid density of fluorinated alcohols. Fluid Phase Equilib. 2016, 425, 297-304.
    doi:10.1016/j.fluid.2016.06.011
15. Silva et al. Detailed surface characterization of highly fluorinated liquid alcohols. J. Mol. Liq. 2020, 300,
    112294. doi:10.1016/j.molliq.2019.112294
16. Duarte, Machacaz, Pires, Eusébio, Morgado et al. Molecular origin of aneotropy and related surface tension
    anomalies in hydrogenated and fluorinated alcohol mixtures. Langmuir 2026, 42, 10485-10495.
    doi:10.1021/acs.langmuir.6c00218
17. Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen. LigParGen web server. Nucleic Acids Res. 2017, 45, W331-W336.
    doi:10.1093/nar/gkx312
18. Dodda, Vilseck, Tirado-Rives, Jorgensen. 1.14*CM1A-LBCC. J. Phys. Chem. B 2017, 121, 3864-3870.
    doi:10.1021/acs.jpcb.7b00272
19. Vilseck, Tirado-Rives, Jorgensen. Evaluation of CM5 charges for condensed-phase modeling. J. Chem. Theory Comput.
    2014, 10, 2802-2812. doi:10.1021/ct500016d
20. Fischer et al. Properties of organic liquids when simulated with long-range Lennard-Jones interactions. J. Chem.
    Theory Comput. 2015, 11, 2938-2944. doi:10.1021/acs.jctc.5b00190
21. Träg, Zahn. Improved GAFF2 parameters for fluorinated alkanes and mixed hydro- and fluorocarbons. J. Mol. Model.
    2019, 25, 39. doi:10.1007/s00894-018-3911-5
22. Boothroyd et al. Development and benchmarking of Open Force Field 2.0.0: the Sage small molecule force field.
    J. Chem. Theory Comput. 2023, 19, 3251-3275. doi:10.1021/acs.jctc.3c00039
23. Barbosa, Tavares, Striolo. Molecular interactions of perfluorinated and branched fluorine-free surfactants at
    interfaces. J. Chem. Theory Comput. 2024. doi:10.1021/acs.jctc.4c00459
24. Barbosa, Turner. J. Mol. Liq. 2023, 389, 122826. doi:10.1016/j.molliq.2023.122826
25. Zhang et al. A transferable all-atom force field for thermophysical properties of methyl nonafluorobutyl
    ether, 1-methoxyheptafluoropropane and its binary mixture. J. Chem. Eng. Data 2025, 70, 4105-4115.
    doi:10.1021/acs.jced.5c00485 (abstract only)
26. Aminian, Vinš. Molecular simulations of transport properties of polar hydrofluoroethers. J. Mol. Liq. 2023,
    389, 122847. doi:10.1016/j.molliq.2023.122847 (abstract only)
27. Oliveira, Hünenberger. Influence of the Lennard-Jones combination rules ... J. Chem. Theory Comput. 2023, 19,
    2048-2063. doi:10.1021/acs.jctc.2c01170
28. Song, Rossky, Maroncelli. Modeling alkane+perfluoroalkane interactions using all-atom potentials: failure of the
    usual combining rules. J. Chem. Phys. 2003, 119, 9145-9162. doi:10.1063/1.1610435
29. Peguin, Kamath, Potoff, da Rocha. All-atom force field for the prediction of vapor-liquid equilibria and interfacial
    properties of HFA134a. J. Phys. Chem. B 2009, 113, 178-187. doi:10.1021/jp806213w (abstract only)
30. Wang, Tse. Developing efficient and accurate polarizable molecular simulation models for studying refrigerants and
    their binary mixtures. J. Phys. Chem. B 2026, 130, 8052-8060. doi:10.1021/acs.jpcb.6c03275 (abstract only)
31. Isele-Holder, Ismail. Atomistic potentials for trisiloxane, alkyl ethoxylate, and perfluoroalkane-based surfactants
    with TIP4P/2005 ... J. Phys. Chem. B 2014, 118, 9284-9297. doi:10.1021/jp502975p
32. Åqvist. Ion-water interaction potentials derived from free energy perturbation simulations. J. Phys. Chem. 1990, 94,
    8021-8024. doi:10.1021/j100384a009
