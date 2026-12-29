# Methods guide

What each method, conformer search, functional, basis set and solvent model in QuantaBench is, what it is good
and bad at, and what it costs. The same text is in the app (the info under each pipeline choice, and
Help > Methods guide...) and on the command line (`quantabench-cli methods`, `quantabench-cli methods wb97x-d`).
The chapter [Surface tension from MD](#st-overview) explains the liquid-slab runs (`md liquid-slab`,
`md surface-tension`): how the slab is built, how σ is computed and how to read the result. The chapters
[MD force fields](#mdff-overview) and [MD basics](#md-ensembles) explain the force fields QuantaBench's MD uses and
the settings every run makes: ensembles, thermostats, the time step, equilibration, long-range interactions,
precision on GPUs and error bars.

QuantaBench does not try to reproduce Spartan exactly: its default levels include a dispersion correction, and
several of the Spartan results it is validated against (B3LYP, PM6) have none. The Spartan entries say what those
numbers are. Numbers marked "QuantaBench measured" are from [VALIDATION.md](VALIDATION.md),
[ENGINES.md](ENGINES.md) and [dev/BACKLOG.md](dev/BACKLOG.md); references were checked against Crossref.

Which method to choose for which molecules, and the review QuantaBench makes of a batch before it runs, are in
[CHOOSING_METHODS.md](CHOOSING_METHODS.md).

This file is generated from `src/quantabench/chem/method_guide.py` by `python scripts/write_methods_doc.py`.
Edit the data there, not this file (a test checks that the two agree).

## Contents

- **Machine-learning potentials:** [AIMNet2](#aimnet2)
- **Tight binding (xTB):** [GFN2-xTB](#gfn2-xtb), [GFN1-xTB](#gfn1-xtb), [g-xTB](#g-xtb)
- **Semi-empirical (NDDO):** [PM7](#pm7), [PM6-D3H4X](#pm6-d3h4x)
- **Force fields:** [MMFF94s](#mmff94s), [UFF](#uff), [GFN-FF](#gfn-ff)
- **Conformer search:** [RDKit ETKDGv3 + MMFF94s](#rdkit-etkdg), [CREST iMTD-GC](#crest), [CREST level:
  GFN2-xTB](#crest-gfn2), [CREST level: GFN-FF](#crest-gfnff), [CREST level: GFN2-xTB //
  GFN-FF](#crest-gfn2--gfnff), [CREST level: GFN1-xTB](#crest-gfn1)
- **DFT functionals and HF:** [DFT and functional names](#dft), [ωB97X-D](#wb97x-d),
  [B3LYP-D3(BJ)](#b3lyp-d3bj), [B3LYP (no dispersion)](#b3lyp), [PBE0-D3(BJ)](#pbe0-d3bj), [r2SCAN](#r2scan),
  [r2SCAN-3c and the -3c composites](#r2scan-3c), [M06-2X](#m06-2x), [Hartree-Fock (HF)](#hf), [ωB97M-D3(BJ) /
  ωB97M-V](#wb97m)
- **Basis sets:** [Basis sets (what the names mean)](#basis-sets), [def2-SVP](#def2-svp),
  [def2-SVPD](#def2-svpd), [def2-TZVP](#def2-tzvp), [6-31G\*](#6-31gs), [6-31+G\*](#6-31pgs),
  [6-311+G\*\*](#6-311pgss), [aug-cc-pVDZ](#aug-cc-pvdz)
- **Implicit solvation:** [Implicit solvation](#solvation), [Gas phase](#gas-phase), [ALPB](#alpb),
  [GBSA](#gbsa), [COSMO](#cosmo), [PCM (IEF-PCM, C-PCM)](#pcm), [CPCM-X](#cpcm-x), [SMD](#smd)
- **Optimizers:** [L-BFGS (ASE)](#lbfgs), [FIRE (ASE)](#fire), [Engine's own optimizer](#native-optimizer)
- **Spartan's levels:** [Spartan B3LYP/6-311+G\*\* (C-PCM water)](#spartan-b3lyp), [Spartan
  ωB97X-D/6-31G\*](#spartan-wb97x-d), [Spartan PM6](#spartan-pm6)
- **Property estimates:** [Girolami liquid density](#density-girolami), [Packing-coefficient liquid
  density](#density-packing), [Bosque-Sales additive polarizability](#polarizability-bosque), [Crippen
  molar-refractivity polarizability](#polarizability-crippen), [D4-model polarizability](#polarizability-d4),
  [xTB response polarizability (GFN1, GFN2)](#polarizability-xtb), [Sugden parachor](#parachor-sugden),
  [Dimensionless liquid-state groups](#liquid-groups), [Projected area and monolayer
  packing](#projected-area), [pKa from GFN2-xTB energies on fitted lines](#computed-pka), [Binding free energy
  of a 1:1 complex](#binding-energy), [Adsorption to the surface of water (K\_ia),
  estimated](#surface-activity), [Surface tension against concentration: Langmuir, Volmer,
  Frumkin](#surface-isotherm)
- **MD force fields:** [MD force fields: which one, and the rules](#mdff-overview), [OPLS-AA
  (oplsaa)](#oplsaa), [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [OPLS-AA/any (oplsaa-any)](#oplsaa-any),
  [LigParGen's OPLS-AA, for comparison (ligpargen-cm1a-lbcc)](#ligpargen), [OpenFF Sage
  (openff)](#openff-sage), [GAFF2 (gaff2)](#gaff2), [Which parameter, and which way: gradients and
  reweighting](#md-ff-fit), [The force field all the runs point to: a surrogate of the
  simulations](#md-ff-surrogate), [UFF, rigid (the steered pull)](#md-rigid-uff), [Water and ion
  models](#md-water-ions)
- **MD basics:** [Ensembles: NVE, NVT, NPT](#md-ensembles), [Thermostats and barostats: Nosé-Hoover, Langevin,
  Monte Carlo](#md-thermostats), [Time step and constraints](#md-timestep), [Equilibration: what it is and how
  long](#md-equilibration), [Long-range interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range),
  [Viscosity and self-diffusion from a driven flow](#md-transport), [Free energy of solvation by switching a
  molecule off](#md-solvation), [K\_ia from the free energy at every depth](#md-water-surface), [A film on
  water: surface tension and surface pressure](#md-water-film), [Water and another liquid: interfacial
  tension](#md-water-oil), [How a liquid and its surface are built](#md-structure), [Arithmetic precision on
  GPUs: single, mixed, double (FP64)](#md-precision), [Block averaging and statistical
  inefficiency](#md-block-averaging)
- **Surface tension from MD:** [Surface tension from MD: overview](#st-overview), [Building the
  slab](#st-slab-build), [Slab size and shape](#st-slab-size), [σ from the pressure tensor
  (Kirkwood-Buff)](#st-pressure-tensor), [Long-range dispersion and σ](#st-long-range), [Why a slab and not a
  droplet](#st-slab-vs-droplet), [Pressure tensor, steered pull or test-area](#st-other-routes), [Error bars
  and the report's checks](#st-error-bars), [Comparing with experiment, and what a reviewer
  asks](#st-vs-experiment)
- **Concepts:** [Bond dissociation enthalpies](#bond-strengths), [Dispersion corrections (D3, D3(BJ), D4,
  -D)](#dispersion), [Single point vs optimization](#single-point), [Boltzmann weighting](#boltzmann), [HOMO
  and LUMO energies](#homo-lumo), [Basis-set superposition error and gCP](#gcp), [Ranking conformers (which
  level picks the lowest)](#conformer-ranking), [Protonation state at pH](#protonation), [Auto (best
  available)](#auto)

## Which molecules each method takes

Elements, charge and spin each method, basis set and CREST level can handle (`method_guide.COVERAGE`). The review
before a run (`quantabench-cli review`, the Review window) never recommends a method for a molecule outside it.

| Method | Elements | Ions | Open shells | Solvent | Source |
|---|---|---|---|---|---|
| [MMFF94s](#mmff94s) | H, C, N, O, F, Si, P, S, Cl, Br, I (+ ions Li, Na, Mg, K, Ca, Fe, Cu, Zn) | yes | spin not modelled (no electrons) | none (gas phase) | Halgren, J. Comput. Chem. 1996, 17, 490 (MMFF94: C, H, N, O, F, Si, P, S, Cl, Br, I and those ions); checked: RDKit 2026.09 MMFFHasAllMoleculeParams on one probe molecule per element (2026-11-09): B, Se, As, Ge, Sn, Al, Hg and Te have none |
| [GFN-FF](#gfn-ff) | H-Rn | yes | spin not modelled (no electrons) | ALPB, GBSA (xtb, CREST) | Spicher, Grimme, Angew. Chem. Int. Ed. 2020, 59, 15665 (elements up to Rn); checked: the gfnff engine registers Z = 1-86 |
| [GFN1-xTB](#gfn1-xtb) | H-Rn | yes | yes | ALPB, GBSA, CPCM (tblite, xtb); none in dxtb | Grimme, Bannwarth, Shushkov, J. Chem. Theory Comput. 2017, 13, 1989 (Z = 1-86); checked: tblite 0.8 refuses Z \> 86 ('No support for elements with Z \>86', checked 2026-11-09); the dxtb, tblite and xtb engines register Z = 1-86 |
| [GFN2-xTB](#gfn2-xtb) | H-Rn | yes | yes | ALPB, GBSA, CPCM (tblite, xtb); none in dxtb | Bannwarth, Ehlert, Grimme, J. Chem. Theory Comput. 2019, 15, 1652 (H to Rn); checked: tblite 0.8 refuses Z \> 86 ('No support for elements with Z \>86', checked 2026-11-09); the dxtb, tblite and xtb engines register Z = 1-86 |
| [g-xTB](#g-xtb) (the rank step only (rank\_method gxtb, gxtb+cpcm, auto), not a refinement engine; the official xtb build runs it (`xtb --gxtb`)) | H-Lr | yes | yes | limited (generalized Born, COSMO; provisional); the rank step adds a GFN1-xTB CPCM term (Z = 1-86) | Froitzheim, Müller, Hansen, Grimme, ChemRxiv 2025 (H to Lr, Z = 1-103); grimme-lab/g-xtb README (preliminary version; --chrg, --uhf); checked: QuantaBench ran the v2.0.1 builds for Windows, Linux and macOS arm64 (2026-11-11; the same energies to 1e-12 Eh); elements beyond the test molecules not checked |
| [AIMNet2](#aimnet2) | H, B, C, N, O, F, Si, P, S, Cl, As, Se, Br, I | yes | no (closed shells only) | none (gas phase) | Anstine, Zubatyuk, Isayev, Chem. Sci. 2025, 16, 10228; the aimnet model card (isayevlab.github.io/aimnetcentral): 14 elements, 'assumes closed-shell electronic structure'; checked: engines.AIMNET2\_ELEMENTS (a test checks they agree) |
| [PM7](#pm7) | H-La, Lu-Bi | yes | yes | COSMO | openmopac.net manual, 'Elements available in PM7' (Ce-Yb only as 3+ Sparkles, left out); checked: eng\_mopac.ELEMENTS (a test checks they agree) |
| [PM6-D3H4X](#pm6-d3h4x) | H-La, Lu-Bi | yes | yes | COSMO | Stewart, J. Mol. Model. 2007, 13, 1173 (PM6: 70 elements, H-La and Lu-Bi); checked: eng\_mopac.ELEMENTS (a test checks they agree) |
| [def2-SVP](#def2-svp) | H-La, Hf-Rn | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [def2-SVPD](#def2-svpd) | H-La, Hf-Rn | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [def2-TZVP](#def2-tzvp) | H-La, Hf-Rn | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [6-31G\*](#6-31gs) | H-Kr | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [6-31+G\*](#6-31pgs) | H-Ca | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [6-311+G\*\*](#6-311pgss) | H-Ca | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [aug-cc-pVDZ](#aug-cc-pvdz) | H-Ar, Sc-Kr | yes | yes | PCM (Psi4) | Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [r2SCAN-3c](#r2scan-3c) (Psi4 directly (`energy('r2scan3c/')`), not the QM stage, which takes 'functional/basis') | H-La, Hf-Rn | yes | yes | PCM (Psi4) | Grimme et al., J. Chem. Phys. 2021, 154, 064103 (def2-mTZVPP, H to Rn); Psi4 manual, appendix 'Basis Sets by Element' (the basis files Psi4 ships), read 2026-11-09 |
| [CREST (GFN2-xTB)](#crest-gfn2) | H-Rn | yes | yes | ALPB | as GFN2-xTB (CREST runs it; charge and spin through --chrg and --uhf) |
| [CREST (GFN1-xTB)](#crest-gfn1) | H-Rn | yes | yes | ALPB | as GFN1-xTB |
| [CREST (GFN-FF)](#crest-gfnff) | H-Rn | yes | spin not modelled (no electrons) | ALPB | as GFN-FF |
| [CREST (GFN2-xTB // GFN-FF)](#crest-gfn2--gfnff) | H-Rn | yes | yes | ALPB | as GFN-FF and GFN2-xTB |

## Machine-learning potentials

<a id="aimnet2"></a>

### AIMNet2

> Neural network trained to reproduce ωB97M-D3(BJ)/def2-TZVPP DFT; 14 elements, closed shells, gas phase.

A machine-learned interatomic potential: a neural network maps the atoms' positions and elements and the total
charge to an energy, forces and atomic charges. It was trained on about 20 million hybrid-DFT calculations
([ωB97M](#wb97m)/def2-TZVPP) of neutral and charged molecules. Long-range electrostatics and D3(BJ) dispersion
are explicit physics terms added to the network's short-range energy.

- **Use for:** Neutral molecules in the gas phase: geometries and conformer ranking (RANK-1, RANK-1b).
- **Avoid for:** Open shells (a closed-shell model), elements outside its 14, solvent runs (no implicit
  solvent).
- **Good for:** Conformer energies and geometries of organic molecules and ions made of H, B, C, N, O, F, Si,
  P, S, Cl, As, Se, Br and I, at a small fraction of the DFT cost. The first choice of `auto` when it is
  installed. The best cheap gas-phase conformer ranker QuantaBench tested on neutral PFAS: its lowest
  conformer was within 4 kJ/mol of ωB97X-D/6-31G\*'s in 45 of 53 Essential 76 molecules (GFN2-xTB 36, a random
  pick 25; docs/VALIDATION.md, RANK-1).
- **Watch out:** Only those 14 elements, no transition metals, closed shells only (radicals need AIMNet2-NSE,
  which QuantaBench does not use). Its developers validated it up to about 100 heavy atoms. No implicit
  solvent in QuantaBench, so a water run refines in the gas phase (with a note). No orbitals, so no HOMO/LUMO;
  the dipole comes from its predicted atomic charges. It ranks the conformers of PFAS ions in water only
  moderately, even with a solvation term from GFN2-xTB/CPCM added (median ρ 0.64 against ωB97X-D/def2-SVP in
  PCM over 17 ions, 0.50 on the 9 hardest; RANK-1), and leans toward extended conformers.
- **Cost:** Fastest on a GPU, which refines all conformers of a molecule in one batch: QuantaBench measured 8
  PFOA conformers in 5.7 s on an RX 9060 XT and 59.8 s on the CPU (docs/PLATFORMS.md).
- **Dispersion:** Yes: D3 with Becke-Johnson damping (ωB97M parameters), added to the network energy.
- **Solvation:** None (gas phase).
- **In QuantaBench:**
  - `aimnet2`: aimnet package, in process. NVIDIA GPUs and the CPU through NVIDIA Warp; AMD (ROCm) and Apple
    GPUs through QuantaBench's Warp-free path (`chem/aimnet_torch.py`), the same energies to \< 1e-5 eV.
    Batched refinement on a GPU.
- **See also:** [ωB97M-D3(BJ) / ωB97M-V](#wb97m), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion),
  [Auto (best available)](#auto)
- **References:**
  - Anstine, Zubatyuk, Isayev. AIMNet2: a neural network potential to meet your neutral, charged, organic, and
    elemental-organic needs. Chem. Sci. 16, 10228-10244 (2025).
    [doi:10.1039/D4SC08572H](https://doi.org/10.1039/D4SC08572H)
- **Also found as:** `aimnet`, `aimnet 2`

## Tight binding (xTB)

<a id="gfn2-xtb"></a>

### GFN2-xTB

> Grimme's extended tight-binding method, a fast approximation to DFT: good geometries and conformers, H to
> Rn.

Tight binding is a semi-empirical simplification of DFT: a minimal valence basis, element parameters and
approximate integrals. GFN stands for the targets of the fit: geometries, frequencies and noncovalent
interactions. GFN2 adds atomic dipole and quadrupole electrostatics to GFN1's atomic charges and computes the
charge-dependent [D4 dispersion](#dispersion) self-consistently. It has parameters for every element up to
radon (Z = 86).

- **Corrects:** GFN1's charge-only electrostatics: atomic dipoles and quadrupoles describe anisotropic
  contacts (hydrogen and halogen bonds); D4 dispersion is computed self-consistently.
- **Use for:** Geometries in the gas phase and in ALPB; ranking pure hydrocarbon conformers (12 of 12,
  RANK-1b).
- **Avoid for:** Ranking the conformers of ions and polar molecules, in any solvent model (RANK-1, RANK-1b).
- **Good for:** Geometries and conformer ranking of organic molecules, ions and organometallics, in the gas
  phase or in [ALPB](#alpb) solvent, at low cost. Descriptors (dipole, charges, polarizability) for trends
  across molecules. QuantaBench's default refinement level for the PFAS validation.
- **Watch out:** Orbital energies are not what it was fitted to: treat HOMO, LUMO and the gap as trend
  descriptors ([HOMO and LUMO energies](#homo-lumo)). QuantaBench measured, at the same geometries: gas-phase
  dipoles 0.81 D MAE from ωB97X-D/6-31G\* (0.76 D higher on average, 63 PFAS), and water dipoles 0.52 D MAE
  from Spartan's B3LYP/C-PCM (61 ions; docs/VALIDATION.md, VAL-3). In the gas phase a multiply charged anion
  can have an unbound HOMO, and its polarizability can then diverge (QuantaBench discards implausible values
  with a note). Do not rank the conformers of PFAS ions with it, in any solvent model: against
  ωB97X-D/def2-SVP in PCM its lowest conformer was within 4 kJ/mol of DFT's in 4 of 17 ions with ALPB (5 with
  CPCM, 4 in the gas phase), no better than a random pick, and its median Spearman ρ was −0.13
  (docs/VALIDATION.md, RANK-1). It puts conformers with short anionic O···F contacts (\< 2.6 Å) 10-20 kJ/mol
  per contact too low, compactness held fixed. Its 6 kcal/mol window would have dropped DFT's lowest in 6 of
  the 17. Use it for geometries; rank ions' conformers with the QM stage in PCM (RANK-1 has a cheap
  alternative). For neutral PFAS in the gas phase its picks were within 4 kJ/mol of ωB97X-D/6-31G\*'s in 36 of
  53 molecules.
- **Cost:** Milliseconds to a fraction of a second per energy and gradient for PFAS-size molecules on one
  core. QuantaBench measured the whole pipeline for 24 PFAS on a Ryzen 9 7900X Windows workstation: 126 s with
  tblite GFN2, against 76 s with AIMNet2 and 34 s with MMFF94s alone (docs/dev/BACKLOG.md, PERF-1).
- **Dispersion:** Yes: D4, charge-dependent and self-consistent.
- **Solvation:** ALPB and GBSA (tblite, the xtb program, CREST); CPCM (tblite). None in dxtb.
- **In QuantaBench:**
  - `gfn2-xtb`: dxtb (PyTorch, in process): autograd forces and Hessians, batched refinement. It can run on a
    GPU but is 5-8x slower there than on the CPU (dxtb 0.4), so it stays on the CPU by default. Gas phase
    only. Needs dxtb's libcint backend (the dxtb fork on Windows and macOS).
  - `tblite-gfn2`: tblite (the reference library, in process, CPU): ALPB, GBSA or CPCM solvent; dipole,
    HOMO/LUMO, finite-field polarizability and the solvation energy. Matches the xtb program to 4e-9 Eh.
  - `xtb-gfn2`: the xtb program (one external run per calculation): ALPB or GBSA; its own optimizer, 4-10x
    faster than ASE stepping xtb; its polarizability is the D4 model's α(0), not the SCF response.
- **See also:** [GFN1-xTB](#gfn1-xtb), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion),
  [ALPB](#alpb), [HOMO and LUMO energies](#homo-lumo), [CREST level: GFN2-xTB](#crest-gfn2)
- **References:**
  - Bannwarth, Ehlert, Grimme. GFN2-xTB, an accurate and broadly parametrized self-consistent tight-binding
    quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. J.
    Chem. Theory Comput. 15, 1652-1671 (2019).
    [doi:10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)
  - Bannwarth, Caldeweyher, Ehlert, Hansen, Pracht, Seibert, Spicher, Grimme. Extended tight-binding quantum
    chemistry methods. WIREs Comput. Mol. Sci. 11, e1493 (2021).
    [doi:10.1002/wcms.1493](https://doi.org/10.1002/wcms.1493)
  - Friede, Hölzer, Ehlert, Grimme. dxtb, an efficient and fully differentiable framework for extended
    tight-binding. J. Chem. Phys. 161, 062501 (2024).
    [doi:10.1063/5.0216715](https://doi.org/10.1063/5.0216715)
- **Also found as:** `gfn2`, `gfn2 xtb`, `xtb`, `gfn2-xtb (dxtb)`, `gfn2-xtb (tblite)`, `gfn2-xtb (xtb
  program)`

<a id="gfn1-xtb"></a>

### GFN1-xTB

> The first GFN tight-binding method: like GFN2 with atomic charges only, D3(BJ) dispersion and a halogen
> term.

GFN1-xTB (2017) is the first of the GFN tight-binding methods. Its electrostatics use atomic charges only (no
atomic dipoles or quadrupoles), dispersion is [D3 with Becke-Johnson damping](#dispersion), and a halogen-bond
correction is added. It has parameters for H to Rn (Z = 1-86).

- **Corrects:** Halogen bonds, with an extra term.
- **Use for:** The CPCM solvation term of a conformer ranking (RANK-1); the `xtb_*` properties.
- **Good for:** A cross-check of GFN2-xTB results. QuantaBench's xTB properties step (the `xtb_*` charges,
  dipole and polarizability) uses it. dxtb runs it without the libcint backend, on the CPU or a GPU. With
  tblite's CPCM (ddX) its solvation energy differences between conformers of PFAS ions follow IEF-PCM's at
  ωB97X-D/def2-SVP to 3.9 kJ/mol MAE, closer than GFN2 with CPCM (9.7) or ALPB (20). Added to g-xTB's
  gas-phase energy, that term gave the cheap ranker closest to both DFT references tested (docs/VALIDATION.md,
  RANK-1).
- **Watch out:** The same caveats as GFN2-xTB for orbital energies ([HOMO and LUMO energies](#homo-lumo)) and
  for gas-phase anions. Its simpler electrostatics describe anisotropic contacts (hydrogen and halogen bonds)
  less well than GFN2's multipoles; GFN1 corrects halogen bonds with an extra term.
- **Cost:** About the same as GFN2-xTB.
- **Dispersion:** Yes: D3 with Becke-Johnson damping.
- **Solvation:** ALPB and GBSA (tblite, the xtb program, CREST); CPCM (tblite). None in dxtb.
- **In QuantaBench:**
  - `gfn1-xtb`: dxtb (PyTorch, in process): CPU or GPU, batched refinement, gas phase. Agrees with tblite's
    GFN1 to 5e-5 e in charges and 1e-4 D in dipoles (docs/ENGINES.md).
  - `tblite-gfn1`: tblite (in process, CPU): ALPB, GBSA or CPCM solvent; dipole, HOMO/LUMO and finite-field
    polarizability.
  - `xtb-gfn1`: the xtb program (external): ALPB or GBSA, its own optimizer.
- **See also:** [GFN2-xTB](#gfn2-xtb), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion), [CREST
  level: GFN1-xTB](#crest-gfn1)
- **References:**
  - Grimme, Bannwarth, Shushkov. A robust and accurate tight-binding quantum chemical method for structures,
    vibrational frequencies, and noncovalent interactions of large molecular systems parametrized for all
    spd-block elements (Z = 1-86). J. Chem. Theory Comput. 13, 1989-2009 (2017).
    [doi:10.1021/acs.jctc.7b00118](https://doi.org/10.1021/acs.jctc.7b00118)
  - Bannwarth, Caldeweyher, Ehlert, Hansen, Pracht, Seibert, Spicher, Grimme. Extended tight-binding quantum
    chemistry methods. WIREs Comput. Mol. Sci. 11, e1493 (2021).
    [doi:10.1002/wcms.1493](https://doi.org/10.1002/wcms.1493)
- **Also found as:** `gfn1`, `gfn1 xtb`, `gfn-xtb`

<a id="g-xtb"></a>

### g-xTB

> Grimme's general tight binding (2025, preliminary), fitted toward ωB97M-V; the rank step's gas-phase level.

g-xTB (2025) is a tight-binding method from Grimme's group fitted toward ωB97M-V/def2-TZVPPD energies for the
elements H to Lr (Z = 1-103). It keeps the minimal-basis tight-binding form of the GFN methods with new,
charge-dependent terms. The official build of the xtb program runs it with `--gxtb` (`--chrg` and `--uhf` as
for GFN2); its README calls it a preliminary version whose parameters may still change.

- **Use for:** Ranking conformers: the rank step, gas phase, and with a GFN1-xTB CPCM term in water (RANK-1,
  RANK-1b).
- **Avoid for:** Geometries (not a refinement engine here); its own provisional solvation models.
- **Good for:** The best cheap energy QuantaBench tested for ranking conformers. In the gas phase it picked a
  conformer within 4 kJ/mol of r2SCAN-3c's lowest in 40 of 40 non-fluorinated neutrals and 18 of 20 neutral
  PFAS. With a GFN1-xTB CPCM solvation term at the same geometry it did so in water in 38 of 40 neutrals and
  12 of 13 PFAS ions, and in 13 of 17 PFAS ions against ωB97X-D/def2-SVP (docs/VALIDATION.md, RANK-1 and
  RANK-1b).
- **Watch out:** A rank level only (`--rank gxtb`, `gxtb+cpcm`, and `auto` in water), not a refinement engine:
  QuantaBench runs the official build of xtb (`xtb --gxtb`, its own program entry `gxtb`). v2.0.1 is a
  preliminary release whose parameters are still being optimized: QuantaBench records the build's SHA-256 with
  every molecule, and the installers pin it. Its own solvation models (generalized Born `--gbe` and COSMO) are
  provisional per its README and ranked worse than the GFN1-xTB CPCM term (RANK-1), so in water the rank step
  adds that term. The macOS arm64 build ships without libgcc\_s.1.1.dylib (install\_macos.sh supplies it).
- **Cost:** About 0.1 s per single point for 20-40 atoms on one thread (the program's start included); with
  the GFN1-xTB CPCM term 0.3-1.3 s per conformer (median 0.8), about 0.1 % of a ωB97X-D/def2-SVP single point
  for PFAS ions (QuantaBench measured, RANK-1, RANK-2).
- **Dispersion:** Yes, part of the method.
- **Solvation:** Limited and provisional (generalized Born, COSMO); the rank step adds a GFN1-xTB CPCM term
  instead.
- **See also:** [GFN2-xTB](#gfn2-xtb), [GFN1-xTB](#gfn1-xtb), [Ranking conformers (which level picks the
  lowest)](#conformer-ranking), [PCM (IEF-PCM, C-PCM)](#pcm)
- **References:**
  - Froitzheim, Müller, Hansen, Grimme. g-xTB: a general-purpose extended tight-binding electronic structure
    method for the elements H to Lr (Z = 1-103). ChemRxiv (preprint) (2025).
    [doi:10.26434/chemrxiv-2025-bjxvt](https://doi.org/10.26434/chemrxiv-2025-bjxvt)
- **Also found as:** `gxtb`, `--gxtb`, `g xtb`, `gxtb+cpcm`

## Semi-empirical (NDDO)

<a id="pm7"></a>

### PM7

> Stewart's NDDO semi-empirical method (MOPAC), fitted to experiment; dispersion and H-bond terms built in.

NDDO methods (neglect of diatomic differential overlap) solve a minimal-basis Hartree-Fock problem in which
most two-electron integrals are dropped and the rest come from fitted parameters. PM7 (2013) was fitted to
experimental and high-level reference data, crystal structures included, with dispersion and hydrogen-bond
terms in the method. MOPAC reports the energy as a heat of formation ΔHf.

- **Corrects:** Dispersion and hydrogen bonds, with terms built into the method.
- **Use for:** Heats of formation; MOPAC's QSAR properties.
- **Avoid for:** Ranking the conformers of PFAS ions (RANK-1).
- **Good for:** Heats of formation, dipoles and polarizabilities (MOPAC POLAR) of organic molecules; COSMO
  areas and volumes as size descriptors; a second semi-empirical opinion next to xTB. For simple gas-phase
  organic molecules Stewart reports average ΔHf errors about 10 % below PM6's.
- **Watch out:** The energy is a heat of formation: compare it only within PM7. [COSMO](#cosmo) in MOPAC is
  not smooth, so optimizations in water can stop short of the force threshold and COSMO frequencies are
  approximate. Elements: H to La and Lu to Bi. It ranks the conformers of PFAS ions as badly as GFN2-xTB does
  (median ρ against ωB97X-D/PCM over 17 ions −0.38 gas, −0.05 COSMO) and overbinds short anionic O···F
  contacts about as much (docs/VALIDATION.md, RANK-1).
- **Cost:** One MOPAC run (an external program) per energy and gradient. With Optimizer = engine's own, a
  whole optimization is one run, 3-15x faster than ASE stepping MOPAC (docs/ENGINES.md).
- **Dispersion:** Yes: a damped pairwise dispersion term and a hydrogen-bond term, part of the method.
- **Solvation:** COSMO (from the dielectric constant).
- **In QuantaBench:**
  - `mopac-pm7`: MOPAC 22 or later (open source, external): COSMO solvent; heat of formation, dipole,
    HOMO/LUMO, ionization energy, POLAR polarizability (closed shells).
- **See also:** [PM6-D3H4X](#pm6-d3h4x), [COSMO](#cosmo), [Spartan PM6](#spartan-pm6)
- **References:**
  - Stewart. Optimization of parameters for semiempirical methods VI: more modifications to the NDDO
    approximations and re-optimization of parameters. J. Mol. Model. 19, 1-32 (2013).
    [doi:10.1007/s00894-012-1667-x](https://doi.org/10.1007/s00894-012-1667-x)
- **Also found as:** `pm7 (mopac)`

<a id="pm6-d3h4x"></a>

### PM6-D3H4X

> PM6 plus Grimme's D3 dispersion and Řezáč-Hobza hydrogen-bond (H4) and halogen (X) corrections (MOPAC).

PM6 (2007) is the NDDO method before PM7, parametrized for 70 elements. Plain PM6 describes dispersion and
hydrogen bonds poorly. D3H4X adds Grimme's D3 dispersion, the H4 hydrogen-bond correction and a correction for
halogen-oxygen and halogen-nitrogen contacts. QuantaBench's `mopac-pm6` engine always runs PM6-D3H4X.

- **Corrects:** Plain PM6's dispersion (D3), hydrogen-bond (H4) and halogen-contact (X) errors.
- **Use for:** Noncovalent contacts at semi-empirical cost.
- **Avoid for:** Ranking PFAS anion conformers: it overbinds short O···F contacts like GFN2-xTB (RANK-1).
- **Good for:** Noncovalent contacts (stacking, hydrogen and halogen bonds) at semi-empirical cost.
- **Watch out:** Not the same as Spartan's PM6, which is plain PM6 ([Spartan PM6](#spartan-pm6)): geometries
  and conformer energies of flexible molecules can differ. The energy is a heat of formation; COSMO caveats as
  for [PM7](#pm7). In the gas phase it overbinds short anionic O···F contacts as GFN2-xTB does; with COSMO it
  ranked PFAS ions' conformers better (median ρ 0.52 against ωB97X-D/PCM over 17 ions) but still picked one
  more than 4 kJ/mol above DFT's lowest in 4 of 17 (docs/VALIDATION.md, RANK-1).
- **Cost:** One MOPAC run (an external program) per energy and gradient. With Optimizer = engine's own, a
  whole optimization is one run, 3-15x faster than ASE stepping MOPAC (docs/ENGINES.md).
- **Dispersion:** Yes: D3, plus the H4 hydrogen-bond and X halogen corrections.
- **Solvation:** COSMO (from the dielectric constant).
- **In QuantaBench:**
  - `mopac-pm6`: MOPAC 22 or later (open source, external): COSMO solvent; the same properties as PM7.
- **See also:** [PM7](#pm7), [Spartan PM6](#spartan-pm6), [Dispersion corrections (D3, D3(BJ), D4,
  -D)](#dispersion)
- **References:**
  - Stewart. Optimization of parameters for semiempirical methods V: modification of NDDO approximations and
    application to 70 elements. J. Mol. Model. 13, 1173-1213 (2007).
    [doi:10.1007/s00894-007-0233-4](https://doi.org/10.1007/s00894-007-0233-4)
  - Řezáč, Hobza. Advanced corrections of hydrogen bonding and dispersion for semiempirical quantum mechanical
    methods. J. Chem. Theory Comput. 8, 141-151 (2012).
    [doi:10.1021/ct200751e](https://doi.org/10.1021/ct200751e)
  - Brahmkshatriya, Dobeš, Fanfrlík, Řezáč, Paruch, Bronowska, Lepšík, Hobza. Quantum mechanical scoring:
    structural and energetic insights into cyclin-dependent kinase 2 inhibition by
    pyrazolo\[1,5-a\]pyrimidines. Curr. Comput.-Aided Drug Des. 9, 118-129 (2013).
    [doi:10.2174/1573409911309010011](https://doi.org/10.2174/1573409911309010011)
- **Also found as:** `pm6`, `pm6-d3h4`, `pm6 d3h4x (mopac)`

## Force fields

<a id="mmff94s"></a>

### MMFF94s

> Merck molecular force field (static variant): classical terms, no electrons; milliseconds, used for
> conformers.

A force field computes the energy from bond stretches, angle bends, torsions, van der Waals contacts and fixed
atomic charges, with no electrons. MMFF94 was parametrized on quantum-chemical data for organic and drug-like
molecules; the 's' variant makes delocalized trigonal nitrogens (as in anilines) planar, which suits energy
minimization. RDKit's MMFF94s minimizes every embedded conformer, and the method `mmff` stops there.

- **Use for:** Pre-optimizing the conformer pool.
- **Avoid for:** The final conformer ranking; electronic properties.
- **Good for:** Fast pre-optimization and a first ranking of many conformers; large batches where only
  geometries and 2D/3D shape descriptors are needed.
- **Watch out:** Fixed charges: no polarization, no solvent, no electronic properties. Its conformer ranking
  is rough and in the gas phase, which is why QuantaBench refines the lowest 20 by default: as single points
  at fixed geometries its relative energies were 51 kJ/mol off ωB97X-D/PCM's on average for PFAS ions and 8
  kJ/mol off ωB97X-D/6-31G\*'s for neutral PFAS (docs/VALIDATION.md, RANK-1). Molecules it has no parameters
  for (Sn, Hg, B, hypervalent iodine, radicals) go to [UFF](#uff).
- **Cost:** Milliseconds per conformer. QuantaBench measured 24 PFAS through the MMFF94s-only pipeline in 34 s
  on a Ryzen 9 7900X Windows workstation (docs/dev/BACKLOG.md, PERF-1).
- **Dispersion:** A buffered 14-7 van der Waals term (part of the force field, not a DFT-style correction).
- **Solvation:** None.
- **In QuantaBench:**
  - `mmff`: RDKit, in process, CPU threads; UFF for molecules MMFF94s has no parameters for.
- **See also:** [UFF](#uff), [RDKit ETKDGv3 + MMFF94s](#rdkit-etkdg)
- **References:**
  - Halgren. Merck molecular force field. I. Basis, form, scope, parameterization, and performance of MMFF94.
    J. Comput. Chem. 17, 490-519 (1996).
    [doi:10.1002/(SICI)1096-987X(199604)17:5/6\<490::AID-JCC1\>3.0.CO;2-P](https://doi.org/10.1002/%28SICI%291096-987X%28199604%2917%3A5/6%3C490%3A%3AAID-JCC1%3E3.0.CO%3B2-P)
  - Halgren. MMFF VI. MMFF94s option for energy minimization studies. J. Comput. Chem. 20, 720-729 (1999).
    [doi:10.1002/(SICI)1096-987X(199905)20:7\<720::AID-JCC7\>3.0.CO;2-X](https://doi.org/10.1002/%28SICI%291096-987X%28199905%2920%3A7%3C720%3A%3AAID-JCC7%3E3.0.CO%3B2-X)
- **Also found as:** `mmff`, `mmff94`, `mmff94s (force field)`

<a id="uff"></a>

### UFF

> Universal force field: rule-based parameters for the whole periodic table; the fallback when MMFF94s has
> none.

UFF builds its parameters from element and hybridization rules, so it covers the whole periodic table.
QuantaBench (through RDKit) uses it for the conformer search when MMFF94s lacks parameters for a molecule, and
says so in the notes and the `forcefield` column.

- **Good for:** Starting geometries for organometallics, tin and mercury compounds and other unusual valences.
- **Watch out:** Less accurate than MMFF94s for organic molecules: treat its conformer energies only as a
  pre-sort before the refinement.
- **Cost:** Milliseconds per conformer.
- **Dispersion:** A Lennard-Jones van der Waals term.
- **Solvation:** None.
- **See also:** [MMFF94s](#mmff94s), [UFF, rigid (the steered pull)](#md-rigid-uff)
- **References:**
  - Rappé, Casewit, Colwell, Goddard, Skiff. UFF, a full periodic table force field for molecular mechanics
    and molecular dynamics simulations. J. Am. Chem. Soc. 114, 10024-10035 (1992).
    [doi:10.1021/ja00051a040](https://doi.org/10.1021/ja00051a040)
- **Also found as:** `universal force field`

<a id="gfn-ff"></a>

### GFN-FF

> Grimme's generic force field (H to Rn) that sets itself up from the structure; much faster than xTB.

GFN-FF builds its own force field from the coordinates and elements: bond topology, bond orders and EEQ atomic
charges come from the structure, so no atom types are needed. Dispersion is a simplified D4. On the
conformational subsets of the GMTKN55 benchmark it has a mean absolute deviation of 1.53 kcal/mol, which its
authors report as on par with the GFN-xTB methods.

- **Use for:** Fast CREST searches of large or unusual molecules.
- **Avoid for:** Ranking conformers: a search level only.
- **Good for:** Large or unusual molecules, molecules with metals, and fast conformer searches ([CREST level:
  GFN-FF](#crest-gfnff)).
- **Watch out:** The bond topology is fixed when it is set up: bonds cannot form or break. The dipole comes
  from the EEQ charges, not from an electron density, and there are no orbitals. Its conformer energies are a
  search level, not a ranking: for neutral PFAS its picks were no better than random against ωB97X-D/6-31G\*
  (within 4 kJ/mol in 22 of 53), and its errors for PFAS anions reached 100 kJ/mol (docs/VALIDATION.md,
  RANK-1).
- **Cost:** Far below xTB per step. CREST with GFN-FF searched 20 PFAS more than 6x faster than CREST with
  GFN2 on the same machine (QuantaBench measured, docs/ENGINES.md).
- **Dispersion:** Yes: a simplified D4.
- **Solvation:** ALPB and GBSA (the xtb program, CREST).
- **In QuantaBench:**
  - `gfnff`: the xtb program (external): ALPB or GBSA, its own optimizer; EEQ charges and the charge dipole as
    properties.
- **See also:** [CREST level: GFN-FF](#crest-gfnff), [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Spicher, Grimme. Robust atomistic modeling of materials, organometallic, and biochemical systems. Angew.
    Chem. Int. Ed. 59, 15665-15673 (2020).
    [doi:10.1002/anie.202004239](https://doi.org/10.1002/anie.202004239)
- **Also found as:** `gfnff`, `gff`, `gfn-ff (xtb program)`

## Conformer search

<a id="rdkit-etkdg"></a>

### RDKit ETKDGv3 + MMFF94s

> Distance-geometry embedding with experimental torsion preferences, then MMFF94s minimization; seconds per
> molecule.

ETKDG builds 3D structures by distance geometry: random interatomic distances within bond-length and angle
bounds, embedded in 3D and corrected with torsion-angle preferences from crystal structures and simple rules
(flat aromatic rings, linear triple bonds). Version 3 improves small rings and macrocycles. QuantaBench embeds
up to Max conformers structures (50 by default), minimizes each with [MMFF94s](#mmff94s), and prunes by the
energy window and an RMSD duplicate test.

- **Use for:** Fast, reproducible conformer pools.
- **Avoid for:** Ions in water with few conformers refined: the pool is ranked by gas-phase MMFF94s.
- **Good for:** The default search: fast, reproducible with the random seed, and it needs no external program.
- **Watch out:** The pool is ranked by gas-phase MMFF94s and only the lowest go on to the refinement, so
  conformers that a quantum method in water prefers can be lost there. In QuantaBench's comparison with
  Spartan (refining the 5 lowest), Spartan's pool held a conformer GFN2/ALPB puts below QuantaBench's lowest
  for 49 of 61 ions (docs/VALIDATION.md, VAL-3). Raise Refine lowest for flexible ions, or use
  [CREST](#crest).
- **Cost:** Seconds per molecule for PFAS. A cyclic peptide of 199 atoms took about 1.4 s per conformer on one
  core (docs/ENGINES.md).
- **Dispersion:** Only MMFF94s's van der Waals term.
- **Solvation:** None: gas phase, the same pool in every phase.
- **See also:** [MMFF94s](#mmff94s), [CREST iMTD-GC](#crest), [Boltzmann weighting](#boltzmann)
- **References:**
  - Riniker, Landrum. Better informed distance geometry: using what we know to improve conformation
    generation. J. Chem. Inf. Model. 55, 2562-2574 (2015).
    [doi:10.1021/acs.jcim.5b00654](https://doi.org/10.1021/acs.jcim.5b00654)
  - Wang, Witek, Landrum, Riniker. Improving conformer generation for small rings and macrocycles based on
    distance geometry and experimental torsional-angle preferences. J. Chem. Inf. Model. 60, 2044-2058 (2020).
    [doi:10.1021/acs.jcim.0c00025](https://doi.org/10.1021/acs.jcim.0c00025)
- **Also found as:** `rdkit`, `etkdg`, `etkdgv3`, `etkdg v3`

<a id="crest"></a>

### CREST iMTD-GC

> Grimme's metadynamics conformer search on xTB or GFN-FF: finds conformers ETKDG misses; minutes to hours.

CREST explores conformers with iterative metadynamics (iMTD): molecular dynamics with a bias that pushes the
structure away from conformers it has already visited, measured by RMSD. Low structures are optimized, and a
genetic crossover step (GC) combines parts of different conformers. Energies come from the chosen CREST level,
in [ALPB](#alpb) solvent when one is set. Quick mode (`--quick`, on by default here) uses reduced settings for
a cruder ensemble; turn it off for CREST's full search.

- **Use for:** Flexible molecules and ions in water; conformers ETKDG misses.
- **Avoid for:** Large batches of large flexible molecules at GFN2 (hours each).
- **Good for:** Flexible molecules and ions, especially in water, where a gas-phase force-field pool ranks
  poorly; ensembles for Boltzmann averages.
- **Watch out:** Needs the crest program (Linux, the fork build on macOS, WSL on Windows). Run time grows
  quickly with size and flexibility. CREST can find tautomers or broken bonds: QuantaBench drops conformers
  whose bonds differ from the input. If CREST fails, the molecule gets RDKit's conformers (when that box is
  checked) and a note.
- **Cost:** GFN-FF `--quick`: ethanol about 2 s. GFN2 `--quick`: PFBA about 2 min on 2 cores, a C8
  perfluoroalkyl acid tens of minutes (chem/crest.py).
- **Dispersion:** That of the CREST level: D4 (GFN2-xTB, GFN-FF) or D3(BJ) (GFN1-xTB).
- **Solvation:** ALPB.
- **See also:** [CREST level: GFN2-xTB](#crest-gfn2), [CREST level: GFN-FF](#crest-gfnff), [CREST level:
  GFN2-xTB // GFN-FF](#crest-gfn2--gfnff), [CREST level: GFN1-xTB](#crest-gfn1), [RDKit ETKDGv3 +
  MMFF94s](#rdkit-etkdg)
- **References:**
  - Pracht, Bohle, Grimme. Automated exploration of the low-energy chemical space with fast quantum chemical
    methods. Phys. Chem. Chem. Phys. 22, 7169-7192 (2020).
    [doi:10.1039/C9CP06869D](https://doi.org/10.1039/C9CP06869D)
  - Pracht et al. CREST, a program for the exploration of low-energy molecular chemical space. J. Chem. Phys.
    160, 114110 (2024). [doi:10.1063/5.0197592](https://doi.org/10.1063/5.0197592)
- **Also found as:** `crest imtd-gc`, `imtd-gc`, `imtd`, `crest quick`, `--quick`

<a id="crest-gfn2"></a>

### CREST level: GFN2-xTB

> The whole CREST search at GFN2-xTB: CREST's default and most accurate level, and the slowest.

Metadynamics, optimizations and the final ranking all use [GFN2-xTB](#gfn2-xtb), in ALPB when a solvent is
set.

- **Good for:** Final conformer ensembles when there is time, ions in water.
- **Watch out:** Large flexible PFAS take hours: on the M3 Max (6 lanes x 2 threads) GFN2 took 20,034 s for 16
  of 20 PFAS in the gas phase, and the 4 largest hit the 3 h limit per molecule (QuantaBench measured,
  docs/ENGINES.md).
- **Cost:** Minutes for small acids, hours for large flexible ones (above).
- **Dispersion:** Yes: D4.
- **Solvation:** ALPB.
- **See also:** [CREST iMTD-GC](#crest), [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Pracht, Bohle, Grimme. Automated exploration of the low-energy chemical space with fast quantum chemical
    methods. Phys. Chem. Chem. Phys. 22, 7169-7192 (2020).
    [doi:10.1039/C9CP06869D](https://doi.org/10.1039/C9CP06869D)
  - Bannwarth, Ehlert, Grimme. GFN2-xTB, an accurate and broadly parametrized self-consistent tight-binding
    quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. J.
    Chem. Theory Comput. 15, 1652-1671 (2019).
    [doi:10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)
- **Also found as:** `crest gfn2`, `crest --gfn2`

<a id="crest-gfnff"></a>

### CREST level: GFN-FF

> The whole search with the GFN-FF force field: more than 6x faster than GFN2; ranking at force-field level.

Metadynamics, optimizations and the ranking use [GFN-FF](#gfn-ff). The Refinement stage then re-optimizes the
lowest conformers with the refinement method.

- **Good for:** Large molecules and big batches; a first ensemble that the refinement re-ranks.
- **Watch out:** The ranking is at force-field level, so refine with xTB or better (the pipeline does). Bonds
  are fixed by GFN-FF's topology.
- **Cost:** QuantaBench measured 20 PFAS in the gas phase: 3,108 s on 6 lanes x 2 threads and 773 s on 3 x 4
  threads (M3 Max), 1,247 s on a Ryzen 9 7900X's WSL (20 x 2) (docs/ENGINES.md).
- **Dispersion:** Yes: a simplified D4.
- **Solvation:** ALPB.
- **See also:** [CREST iMTD-GC](#crest), [GFN-FF](#gfn-ff)
- **References:**
  - Pracht, Bohle, Grimme. Automated exploration of the low-energy chemical space with fast quantum chemical
    methods. Phys. Chem. Chem. Phys. 22, 7169-7192 (2020).
    [doi:10.1039/C9CP06869D](https://doi.org/10.1039/C9CP06869D)
  - Spicher, Grimme. Robust atomistic modeling of materials, organometallic, and biochemical systems. Angew.
    Chem. Int. Ed. 59, 15665-15673 (2020).
    [doi:10.1002/anie.202004239](https://doi.org/10.1002/anie.202004239)
- **Also found as:** `crest gfnff`, `crest gff`, `crest --gfnff`

<a id="crest-gfn2--gfnff"></a>

### CREST level: GFN2-xTB // GFN-FF

> Samples and optimizes with GFN-FF, ranks with GFN2-xTB single points; needs the xtb program.

'A//B' means energies at A on geometries from B. CREST runs the metadynamics and optimizations with
[GFN-FF](#gfn-ff) and evaluates the energies and sorts the ensemble with [GFN2-xTB](#gfn2-xtb). Its accuracy
lies between the two levels, because the geometries keep GFN-FF's biases (CREST's developers, crest-lab/crest
issue 72).

- **Good for:** Big searches that should be ranked at a quantum level.
- **Watch out:** CREST 3.0.2 runs this level only in `--legacy` mode, which calls the xtb program for every
  calculation, so it needs xtb and is slower than CREST's built-in GFN-FF.
- **Cost:** Between GFN-FF and GFN2-xTB.
- **Dispersion:** Yes: D4 (both levels).
- **Solvation:** ALPB.
- **See also:** [CREST iMTD-GC](#crest), [Single point vs optimization](#single-point), [GFN-FF](#gfn-ff),
  [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Pracht, Bohle, Grimme. Automated exploration of the low-energy chemical space with fast quantum chemical
    methods. Phys. Chem. Chem. Phys. 22, 7169-7192 (2020).
    [doi:10.1039/C9CP06869D](https://doi.org/10.1039/C9CP06869D)
- **Also found as:** `gfn2//gfnff`, `crest gfn2//gfnff`, `gfn2/gfnff`

<a id="crest-gfn1"></a>

### CREST level: GFN1-xTB

> The whole CREST search at GFN1-xTB: the other tight-binding level, at about GFN2's cost.

Metadynamics, optimizations and the ranking use [GFN1-xTB](#gfn1-xtb).

- **Good for:** A cross-check of a GFN2 ensemble.
- **Watch out:** The same run times as GFN2; GFN1's simpler electrostatics rank polar conformers differently.
- **Cost:** About that of CREST with GFN2-xTB.
- **Dispersion:** Yes: D3(BJ).
- **Solvation:** ALPB.
- **See also:** [CREST iMTD-GC](#crest), [GFN1-xTB](#gfn1-xtb)
- **References:**
  - Pracht, Bohle, Grimme. Automated exploration of the low-energy chemical space with fast quantum chemical
    methods. Phys. Chem. Chem. Phys. 22, 7169-7192 (2020).
    [doi:10.1039/C9CP06869D](https://doi.org/10.1039/C9CP06869D)
  - Grimme, Bannwarth, Shushkov. A robust and accurate tight-binding quantum chemical method for structures,
    vibrational frequencies, and noncovalent interactions of large molecular systems parametrized for all
    spd-block elements (Z = 1-86). J. Chem. Theory Comput. 13, 1989-2009 (2017).
    [doi:10.1021/acs.jctc.7b00118](https://doi.org/10.1021/acs.jctc.7b00118)
- **Also found as:** `crest gfn1`, `crest --gfn1`

## DFT functionals and HF

<a id="dft"></a>

### DFT and functional names

> Density functional theory gets the energy from the electron density; the functional's name says which
> approximation.

DFT computes the energy from the electron density. The unknown exchange-correlation part is approximated by a
functional. From cheap to expensive: GGA (density and its gradient: PBE, BLYP), meta-GGA (also the
kinetic-energy density: r2SCAN), hybrid (a fixed share of exact Hartree-Fock exchange: B3LYP 20 %, PBE0 25 %,
M06-2X 54 %) and range-separated hybrid (the share of exact exchange grows with the distance between
electrons: ωB97X-D). Suffixes name the [dispersion correction](#dispersion) (-D3BJ, -D4, -D, -V).

- **Good for:** Reading level names: 'ωB97X-D/6-31G\*' is functional/[basis set](#basis-sets);
  'B3LYP/6-311+G\*\*//MMFF' is a B3LYP single point at an MMFF geometry ([Single point vs
  optimization](#single-point)).
- **Watch out:** A level is functional + basis set + solvent model + geometry. The same functional with
  another basis, solvent model or geometry gives other numbers. GMTKN55, a broad benchmark of main-group
  chemistry, recommends dispersion corrections throughout and does not include B3LYP in its recommendations.
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N.
- **Dispersion:** Depends on the functional (see each entry).
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [ωB97X-D](#wb97x-d), [B3LYP-D3(BJ)](#b3lyp-d3bj), [Basis sets (what the names
  mean)](#basis-sets), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion)
- **References:**
  - Smith et al. Psi4 1.4: open-source software for high-throughput quantum chemistry. J. Chem. Phys. 152,
    184108 (2020). [doi:10.1063/5.0006002](https://doi.org/10.1063/5.0006002)
  - Goerigk, Hansen, Bauer, Ehrlich, Najibi, Grimme. A look at the density functional theory zoo with the
    advanced GMTKN55 database for general main group thermochemistry, kinetics and noncovalent interactions.
    Phys. Chem. Chem. Phys. 19, 32184-32215 (2017).
    [doi:10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)
- **Also found as:** `density functional theory`, `functional`, `functionals`, `qm`, `psi4`

<a id="wb97x-d"></a>

### ωB97X-D

> Range-separated hybrid with its own dispersion term (Chai and Head-Gordon); QuantaBench's default
> functional.

A range-separated hybrid: about 22 % exact exchange between nearby electrons, rising to 100 % at long range
(switching length set by ω = 0.2 per bohr). The '-D' is its own damped atom-pair dispersion term, fitted
together with the functional; it is an older pairwise form, not Grimme's D3. Full exact exchange at long range
improves anions, charge transfer and orbital energies over global hybrids such as B3LYP.

- **Corrects:** Dispersion (its own -D term); long-range exact exchange treats anions and orbital energies
  better than global hybrids.
- **Use for:** DFT single points and properties; QuantaBench's default QM functional.
- **Avoid for:** Ranking anion conformers at def2-SVP: use def2-SVPD (RANK-1).
- **Good for:** General organic chemistry: conformer energies, noncovalent contacts, dipoles and
  polarizabilities. Matching Spartan's ωB97X-D/6-31G\* results: at Spartan's geometry QuantaBench's Psi4 stage
  reproduces its energies to 4e-4 Eh and its dipoles to 0.001 D (docs/VALIDATION.md, VAL-2).
- **Watch out:** Its dispersion term predates D3(BJ) and D4. Psi4 computes its polarizability analytically,
  except in PCM.
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N.
- **Dispersion:** Yes: its own damped atom-pair term ('-D').
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion), [Spartan
  ωB97X-D/6-31G\*](#spartan-wb97x-d), [B3LYP-D3(BJ)](#b3lyp-d3bj), [DFT and functional names](#dft)
- **References:**
  - Chai, Head-Gordon. Long-range corrected hybrid density functionals with damped atom-atom dispersion
    corrections. Phys. Chem. Chem. Phys. 10, 6615 (2008).
    [doi:10.1039/B810189B](https://doi.org/10.1039/B810189B)
- **Also found as:** `wb97xd`, `ωb97xd`

<a id="b3lyp-d3bj"></a>

### B3LYP-D3(BJ)

> The classic global hybrid (20 % exact exchange) with Grimme's D3 dispersion and Becke-Johnson damping.

B3LYP mixes 20 % exact (Hartree-Fock) exchange with Becke's gradient-corrected exchange and the Lee-Yang-Parr
correlation functional, with three fitted mixing parameters. The -D3(BJ) suffix adds Grimme's D3 dispersion
with Becke-Johnson damping; without it B3LYP misses most of the London dispersion between nonbonded atoms
([B3LYP (no dispersion)](#b3lyp)).

- **Corrects:** Plain B3LYP's missing dispersion, with D3 and Becke-Johnson damping.
- **Use for:** B3LYP comparisons with the dispersion fixed.
- **Avoid for:** Ranking anion conformers at def2-SVP: it shares that basis' lean toward compact conformers
  (RANK-1).
- **Good for:** Comparing with the large literature that uses B3LYP, with the dispersion fixed; geometries and
  vibrational frequencies. Ranking the conformers of PFAS ions in PCM water: at def2-SVP it agreed with
  ωB97X-D (median ρ 0.95; its lowest within 4 kJ/mol of ωB97X-D's in 9 of 9 ions) at 0.72x the cost
  (docs/VALIDATION.md, RANK-1).
- **Watch out:** A global hybrid: less suited to anions and charge transfer than range-separated ones. GMTKN55
  does not include B3LYP in its recommendations. Needs `dftd3-python` in the Psi4 environment. Its agreement
  with ωB97X-D/def2-SVP on PFAS ions comes largely from the shared basis: against r2SCAN-3c in PCM, def2-SVP
  B3LYP-D3(BJ) favoured compact conformers (median ρ 0.60, 3 of 5 picks within 4 kJ/mol, against 0.94 and 5 of
  5 for g-xTB + GFN1-xTB CPCM; docs/VALIDATION.md, RANK-1).
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N. D3 itself adds almost nothing.
- **Dispersion:** Yes: D3 with Becke-Johnson damping.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [B3LYP (no dispersion)](#b3lyp), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion),
  [PBE0-D3(BJ)](#pbe0-d3bj), [DFT and functional names](#dft)
- **References:**
  - Becke. Density-functional thermochemistry. III. The role of exact exchange. J. Chem. Phys. 98, 5648-5652
    (1993). [doi:10.1063/1.464913](https://doi.org/10.1063/1.464913)
  - Stephens, Devlin, Chabalowski, Frisch. Ab initio calculation of vibrational absorption and circular
    dichroism spectra using density functional force fields. J. Phys. Chem. 98, 11623-11627 (1994).
    [doi:10.1021/j100096a001](https://doi.org/10.1021/j100096a001)
  - Grimme, Ehrlich, Goerigk. Effect of the damping function in dispersion corrected density functional
    theory. J. Comput. Chem. 32, 1456-1465 (2011). [doi:10.1002/jcc.21759](https://doi.org/10.1002/jcc.21759)
- **Also found as:** `b3lyp-d3(bj)`, `b3lyp-d3`, `b3lypd3bj`

<a id="b3lyp"></a>

### B3LYP (no dispersion)

> B3LYP without a dispersion correction, as in Spartan's B3LYP runs: underbinds folded and stacked structures.

Plain B3LYP is the functional of many older studies and of Spartan's B3LYP/6-311+G\*\* calculations. It has no
dispersion correction. London dispersion is the attraction between atoms that are close but not bonded, so a
folded conformer, where chain segments touch, loses an attraction an extended one does not need. Plain B3LYP
therefore tends to favour extended chains over folded ones. Even n-alkanes longer than about 17 carbons fold
into hairpins in the gas phase, held together by dispersion between the strands.

- **Corrects:** Nothing: no dispersion correction.
- **Use for:** Reproducing Spartan or older B3LYP numbers.
- **Avoid for:** New conformer energies: folded conformers come out too high.
- **Good for:** Reproducing older or Spartan results. Type `b3lyp` in the Functional box; use b3lyp-d3bj for
  new work.
- **Watch out:** This matters for PFAS conformers. In QuantaBench's comparison, GFN2/ALPB (with D4) put
  compact, low-dipole ions lowest and Spartan's B3LYP/C-PCM single points put extended ones lowest, and the
  conformer choice is 88 % of the 4.35 D water-dipole gap (docs/VALIDATION.md, VAL-3). Dispersion is only a
  small part of that: at common GFN2 geometries D3(BJ) moves the energy difference between the two picks by
  about 10 kJ/mol, and ωB97X-D and B3LYP-D3(BJ) in PCM water side with Spartan's pick, not GFN2's (the DFT
  conformer test, VAL-3).
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N.
- **Dispersion:** No.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [B3LYP-D3(BJ)](#b3lyp-d3bj), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion),
  [Spartan B3LYP/6-311+G\*\* (C-PCM water)](#spartan-b3lyp)
- **References:**
  - Stephens, Devlin, Chabalowski, Frisch. Ab initio calculation of vibrational absorption and circular
    dichroism spectra using density functional force fields. J. Phys. Chem. 98, 11623-11627 (1994).
    [doi:10.1021/j100096a001](https://doi.org/10.1021/j100096a001)
  - Grimme, Hansen, Brandenburg, Bannwarth. Dispersion-corrected mean-field electronic structure methods.
    Chem. Rev. 116, 5105-5154 (2016).
    [doi:10.1021/acs.chemrev.5b00533](https://doi.org/10.1021/acs.chemrev.5b00533)
  - Lüttschwager, Wassermann, Mata, Suhm. The last globally stable extended alkane. Angew. Chem. Int. Ed. 52,
    463-466 (2013). [doi:10.1002/anie.201202894](https://doi.org/10.1002/anie.201202894)
- **Also found as:** `b3lyp plain`, `b3lyp without dispersion`

<a id="pbe0-d3bj"></a>

### PBE0-D3(BJ)

> Non-empirical global hybrid (PBE with 25 % exact exchange) plus D3(BJ) dispersion: a general-purpose choice.

PBE0 takes the PBE gradient-corrected functional, built from physical constraints rather than fitted to data,
and replaces 25 % of its exchange with exact exchange. D3(BJ) adds dispersion.

- **Corrects:** Dispersion, through D3(BJ).
- **Use for:** A second hybrid next to B3LYP or ωB97X-D.
- **Good for:** Geometries, dipoles and polarizabilities; a second hybrid to check B3LYP or ωB97X-D results.
- **Watch out:** A global hybrid, with the same long-range limits as B3LYP for anions and charge transfer.
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N.
- **Dispersion:** Yes: D3 with Becke-Johnson damping.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [B3LYP-D3(BJ)](#b3lyp-d3bj), [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion), [DFT
  and functional names](#dft)
- **References:**
  - Perdew, Burke, Ernzerhof. Generalized gradient approximation made simple. Phys. Rev. Lett. 77, 3865-3868
    (1996). [doi:10.1103/PhysRevLett.77.3865](https://doi.org/10.1103/PhysRevLett.77.3865)
  - Adamo, Barone. Toward reliable density functional methods without adjustable parameters: the PBE0 model.
    J. Chem. Phys. 110, 6158-6170 (1999). [doi:10.1063/1.478522](https://doi.org/10.1063/1.478522)
  - Grimme, Ehrlich, Goerigk. Effect of the damping function in dispersion corrected density functional
    theory. J. Comput. Chem. 32, 1456-1465 (2011). [doi:10.1002/jcc.21759](https://doi.org/10.1002/jcc.21759)
- **Also found as:** `pbe0-d3(bj)`, `pbe0`, `pbeh`, `pbe0-d3`

<a id="r2scan"></a>

### r2SCAN

> Meta-GGA without exact exchange: cheaper than hybrids; no long-range dispersion as listed (r2SCAN-D4 adds
> it).

A meta-GGA uses the kinetic-energy density as well as the density and its gradient, which lets it tell single
bonds, double bonds and weak contacts apart. r2SCAN (regularized-restored SCAN) keeps most of SCAN's exact
constraints and is numerically stable on ordinary integration grids. It has no exact exchange.

- **Corrects:** Medium-range dispersion only, from the functional.
- **Use for:** Larger molecules when hybrids are too slow, with -D4 added.
- **Avoid for:** Conformer energies without -D4.
- **Good for:** Geometries and conformer energies of larger molecules when hybrids are too slow. The composite
  r2SCAN-3c was QuantaBench's check on the conformer reference for PFAS ions in PCM water. On 5 ions it agreed
  with ωB97X-D/def2-SVPD (median ρ 0.99) better than ωB97X-D/def2-SVP did (0.72). Of the cheap rankers, it
  agreed best with g-xTB + GFN1-xTB CPCM (ρ 0.94; docs/VALIDATION.md, RANK-1).
- **Watch out:** It captures some medium-range dispersion but not long-range dispersion: r2SCAN-D4 adds it
  (Psi4 needs `dftd4-python` for -d4 names). Without exact exchange, HOMO-LUMO gaps come out smaller than with
  hybrids. Psi4 uses a finite-field polarizability for meta-GGAs.
- **Cost:** No exact exchange: with density fitting, cheaper than a hybrid in the same basis. Not so the
  composite r2SCAN-3c (def2-mTZVPP basis, D4, gCP; Psi4 needs `mctc-gcp` on the PATH): in PCM it took 2x
  ωB97X-D/def2-SVP for a 37-atom PFAS ion in Psi4 1.9.1 (QuantaBench measured, RANK-1).
- **Dispersion:** Medium range only, from the functional itself.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [r2SCAN-3c and the -3c composites](#r2scan-3c), [Dispersion corrections (D3, D3(BJ), D4,
  -D)](#dispersion), [DFT and functional names](#dft)
- **References:**
  - Furness, Kaplan, Ning, Perdew, Sun. Accurate and numerically efficient r2SCAN meta-generalized gradient
    approximation. J. Phys. Chem. Lett. 11, 8208-8215 (2020).
    [doi:10.1021/acs.jpclett.0c02405](https://doi.org/10.1021/acs.jpclett.0c02405)
  - Ehlert, Huniar, Ning, Furness, Sun, Kaplan, Perdew, Brandenburg. r2SCAN-D4: dispersion corrected
    meta-generalized gradient approximation for general chemical applications. J. Chem. Phys. 154, 061101
    (2021). [doi:10.1063/5.0041008](https://doi.org/10.1063/5.0041008)
  - Grimme, Hansen, Ehlert, Mewes. r2SCAN-3c: a "Swiss army knife" composite electronic-structure method. J.
    Chem. Phys. 154, 064103 (2021). [doi:10.1063/5.0040021](https://doi.org/10.1063/5.0040021)
- **Also found as:** `r2-scan`, `r²scan`

<a id="r2scan-3c"></a>

### r2SCAN-3c and the -3c composites

> Grimme's composite DFT recipes: functional, matched basis, D4 or D3 and gCP in one; RANK-1b's reference.

A '-3c' method is a recipe of three parts chosen together: a functional, a basis set made for it, and
corrections for the two errors that basis leaves, [D4 or D3 dispersion](#dispersion) and the [gCP](#gcp)
correction for basis-set superposition error. r2SCAN-3c uses the [r2SCAN](#r2scan) meta-GGA with the
triple-zeta def2-mTZVPP basis and D4; HF-3c (Hartree-Fock, the minimal MINIX basis, D3(BJ)) and PBEh-3c are
cheaper relatives. Psi4 runs them by name with their own basis (`energy('r2scan3c/')`).

- **Corrects:** Bundles what a small basis lacks: D4 dispersion and gCP for basis-set superposition error, in
  a matched triple-zeta basis.
- **Use for:** A DFT reference for conformer energies (RANK-1b's).
- **Avoid for:** The QM stage today: not selectable yet.
- **Good for:** Conformer energies near triple-zeta hybrid quality at about twice the cost of
  ωB97X-D/def2-SVP. QuantaBench used r2SCAN-3c as its conformer reference: it agreed with ωB97X-D/def2-TZVP on
  8 neutrals (ρ 0.98, MAE 1.1 kJ/mol) and, on PFAS ions in PCM, with ωB97X-D/def2-SVPD better than
  ωB97X-D/def2-SVP did (docs/VALIDATION.md, RANK-1 and RANK-1b).
- **Watch out:** Not selectable in the QM stage yet: the stage takes 'functional/basis', and Psi4 wants the
  -3c methods with an empty basis. Psi4 needs `mctc-gcp` on the PATH and `dftd4-python` for r2SCAN-3c. HF-3c
  is much cheaper but ranked PFAS conformers poorly (10 of 17 ions within 4 kJ/mol, leaning to extended ones;
  RANK-1).
- **Cost:** r2SCAN-3c in PCM: 2x ωB97X-D/def2-SVP for a 37-atom PFAS ion on a 4-thread Ryzen 9 7900X lane;
  HF-3c 0.2-0.3x (QuantaBench measured, Psi4 1.9.1, RANK-1).
- **Dispersion:** Yes: D4 (r2SCAN-3c), D3 with Becke-Johnson damping (HF-3c, PBEh-3c).
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [Basis-set superposition error and gCP](#gcp), [r2SCAN](#r2scan), [Dispersion corrections (D3,
  D3(BJ), D4, -D)](#dispersion), [Ranking conformers (which level picks the lowest)](#conformer-ranking)
- **References:**
  - Grimme, Hansen, Ehlert, Mewes. r2SCAN-3c: a "Swiss army knife" composite electronic-structure method. J.
    Chem. Phys. 154, 064103 (2021). [doi:10.1063/5.0040021](https://doi.org/10.1063/5.0040021)
  - Sure, Grimme. Corrected small basis set Hartree-Fock method for large systems. J. Comput. Chem. 34,
    1672-1685 (2013). [doi:10.1002/jcc.23317](https://doi.org/10.1002/jcc.23317)
  - Kruse, Grimme. A geometrical correction for the inter- and intra-molecular basis set superposition error
    in Hartree-Fock and density functional theory calculations for large systems. J. Chem. Phys. 136, 154101
    (2012). [doi:10.1063/1.3700154](https://doi.org/10.1063/1.3700154)
- **Also found as:** `r2scan3c`, `hf-3c`, `hf3c`, `pbeh-3c`, `pbeh3c`, `3c`, `composite methods`

<a id="m06-2x"></a>

### M06-2X

> Truhlar's highly parametrized hybrid meta-GGA (54 % exact exchange) for main-group thermochemistry,
> barriers.

M06-2X is one of the Minnesota 2006 functionals; '2X' means twice the exact exchange of M06 (54 %). It was
fitted to main-group thermochemistry, reaction barriers and noncovalent interactions, so its parameters
describe medium-range dispersion.

- **Corrects:** Medium-range dispersion, through its fit.
- **Use for:** Reaction energies and barriers.
- **Avoid for:** Long-range contacts without an added D3 term.
- **Good for:** Reaction energies and barriers of organic molecules; noncovalent complexes at short range.
- **Watch out:** No long-range dispersion: GMTKN55 found that Minnesota functionals still need a D3
  correction. Meta-GGAs of the M06 family are sensitive to the integration grid. Psi4 uses a finite-field
  polarizability.
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N. It needs a finer integration grid for stable results.
- **Dispersion:** Medium range only, through its parametrization.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion), [DFT and functional names](#dft)
- **References:**
  - Zhao, Truhlar. The M06 suite of density functionals for main group thermochemistry, thermochemical
    kinetics, noncovalent interactions, excited states, and transition elements: two new functionals and
    systematic testing of four M06-class functionals and 12 other functionals. Theor. Chem. Acc. 120, 215-241
    (2008). [doi:10.1007/s00214-007-0310-x](https://doi.org/10.1007/s00214-007-0310-x)
  - Goerigk, Hansen, Bauer, Ehrlich, Najibi, Grimme. A look at the density functional theory zoo with the
    advanced GMTKN55 database for general main group thermochemistry, kinetics and noncovalent interactions.
    Phys. Chem. Chem. Phys. 19, 32184-32215 (2017).
    [doi:10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)
  - Wheeler, Houk. Integration grid errors for meta-GGA-predicted reaction energies: origin of grid errors for
    the M06 suite of functionals. J. Chem. Theory Comput. 6, 395-404 (2010).
    [doi:10.1021/ct900639j](https://doi.org/10.1021/ct900639j)
- **Also found as:** `m062x`, `m06 2x`

<a id="hf"></a>

### Hartree-Fock (HF)

> Mean-field wavefunction theory without electron correlation: a baseline, not a level for production
> energies.

Each electron moves in the average field of the others. Exchange is exact, but electron correlation is missing
entirely, dispersion included. Correlated wavefunction methods start from HF, and the NDDO methods (PM6, PM7)
are parametrized HF.

- **Corrects:** Nothing: no electron correlation, no dispersion.
- **Use for:** A baseline; Koopmans ionization energies.
- **Avoid for:** Conformer energies.
- **Good for:** A baseline; Koopmans' estimate of the ionization energy (−ε\_HOMO); the HF/6-31G\*
  electrostatic potential that classic force-field charges are fitted to.
- **Watch out:** No correlation and no dispersion: conformer energies of flexible chains and noncovalent
  contacts are unreliable, and HOMO-LUMO gaps are much larger than DFT's. HF-3c (Psi4's composite: the MINIX
  basis, D3, gCP and a short-range basis correction; it needs `mctc-gcp` on the PATH) does not fix that for
  PFAS conformers: against ωB97X-D/def2-SVP in PCM its lowest conformer was within 4 kJ/mol in 10 of 17 ions,
  favouring extended ones, and against ωB97X-D/6-31G\* in 18 of 27 neutrals (docs/VALIDATION.md, RANK-1).
- **Cost:** Similar to a hybrid DFT calculation in the same basis. HF-3c: 0.2-0.3x ωB97X-D/def2-SVP for PFAS
  ions in PCM, where the PCM steps then dominate (QuantaBench measured, RANK-1).
- **Dispersion:** No.
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [DFT and functional names](#dft), [HOMO and LUMO energies](#homo-lumo), [r2SCAN-3c and the -3c
  composites](#r2scan-3c)
- **References:**
  - Roothaan. New developments in molecular orbital theory. Rev. Mod. Phys. 23, 69-89 (1951).
    [doi:10.1103/RevModPhys.23.69](https://doi.org/10.1103/RevModPhys.23.69)
  - Koopmans. Über die Zuordnung von Wellenfunktionen und Eigenwerten zu den einzelnen Elektronen eines Atoms.
    Physica 1, 104-113 (1934).
    [doi:10.1016/S0031-8914(34)90011-2](https://doi.org/10.1016/S0031-8914%2834%2990011-2)
  - Sure, Grimme. Corrected small basis set Hartree-Fock method for large systems. J. Comput. Chem. 34,
    1672-1685 (2013). [doi:10.1002/jcc.23317](https://doi.org/10.1002/jcc.23317)
- **Also found as:** `hartree-fock`, `rhf`, `uhf`, `scf`

<a id="wb97m"></a>

### ωB97M-D3(BJ) / ωB97M-V

> Head-Gordon's range-separated hybrid meta-GGA; AIMNet2 was trained on ωB97M with D3(BJ) dispersion.

ωB97M-V combines range-separated exact exchange (as in ωB97X-D) with a meta-GGA form and the VV10 nonlocal
correlation functional for dispersion; its terms were chosen by a combinatorial search over many forms. The
D3(BJ) variant uses D3(BJ) instead of VV10. AIMNet2's training data are ωB97M/def2-TZVPP with D3(BJ), so
AIMNet2's numbers aim at this level, not at B3LYP or ωB97X-D.

- **Good for:** Knowing what [AIMNet2](#aimnet2) imitates. Psi4 runs ωB97M-V when you type `wb97m-v` in the
  Functional box.
- **Watch out:** VV10 makes Psi4 use a finite-field polarizability and adds grid work.
- **Cost:** Hybrid DFT: minutes per conformer for PFAS. QuantaBench measured ωB97X-D/def2-SVP on PFHpA (23
  atoms, 313 basis functions): SCF 101 s; with properties, cubes and the polarizability 507 s (2 threads,
  docs/VALIDATION.md). Other hybrids cost roughly the same; time grows about as N^2.5 with the number of basis
  functions N.
- **Dispersion:** Yes: VV10 (ωB97M-V) or D3(BJ).
- **Solvation:** PCM in Psi4 (single points).
- **See also:** [AIMNet2](#aimnet2), [ωB97X-D](#wb97x-d), [Dispersion corrections (D3, D3(BJ), D4,
  -D)](#dispersion)
- **References:**
  - Mardirossian, Head-Gordon. ωB97M-V: a combinatorially optimized, range-separated hybrid, meta-GGA density
    functional with VV10 nonlocal correlation. J. Chem. Phys. 144, 214110 (2016).
    [doi:10.1063/1.4952647](https://doi.org/10.1063/1.4952647)
  - Anstine, Zubatyuk, Isayev. AIMNet2: a neural network potential to meet your neutral, charged, organic, and
    elemental-organic needs. Chem. Sci. 16, 10228-10244 (2025).
    [doi:10.1039/D4SC08572H](https://doi.org/10.1039/D4SC08572H)
- **Also found as:** `wb97m-v`, `wb97m-d3bj`, `wb97m-d3(bj)`, `wb97m-d3`, `ωb97m-v`

## Basis sets

<a id="basis-sets"></a>

### Basis sets (what the names mean)

> The functions molecular orbitals are built from: more and wider functions give better answers at a steep
> cost.

Each molecular orbital is a sum of atom-centred Gaussian functions. Split-valence bases ('SV', 6-31G) give
each valence orbital two functions of different size, triple-zeta bases ('TZV', 6-311G) three. Polarization
functions ('P', '\*', '(d,p)') add higher angular momentum (d on C, N, O, F; p on H) so orbitals can bend and
bonds can polarize. Diffuse functions ('D', '+', 'aug-') are wide, slowly decaying functions for electrons far
from the nuclei.

- **Corrects:** Diffuse functions: the loosely bound electrons of anions, which a compact basis squeezes.
  Polarization functions: bonds that bend and polarize.
- **Use for:** A diffuse basis (def2-SVPD, 6-31+G\*) for anions, polarizabilities and ESP surfaces.
- **Avoid for:** A compact basis (def2-SVP, 6-31G\*) for ranking anion conformers.
- **Good for:** def2-SVP for screening, def2-TZVP for final energies, a diffuse basis (def2-SVPD, 6-31+G\*,
  aug-cc-pVDZ) for anions, polarizabilities and ESP surfaces.
- **Watch out:** Anions need diffuse functions: the extra electron occupies a spread-out orbital that a
  compact basis squeezes, which raises the anion's energy and shrinks its polarizability (carboxylates,
  sulfonates). Psi4 and Spartan use 6 Cartesian d functions in 6-31G\* (QuantaBench checked the basis-function
  counts, docs/VALIDATION.md); def2 and Dunning sets use 5 spherical ones.
- **Cost:** Basis functions for PFOA (C8HF15O2, 26 atoms): def2-SVP 355, 6-31G\* 377, 6-31+G\* 477,
  6-311+G\*\* 556, def2-SVPD 559, aug-cc-pVDZ 584, def2-TZVP 781 (6 Cartesian d functions in 6-31G\* and
  6-31+G\*, 5 spherical ones in the others). QuantaBench's Psi4 time grows about as N^2.5
  (docs/VALIDATION.md), so def2-TZVP costs about 7x def2-SVP.
- **Dispersion:** Not applicable (a basis set does not add dispersion).
- **Solvation:** Not applicable.
- **See also:** [def2-SVP](#def2-svp), [def2-TZVP](#def2-tzvp), [def2-SVPD](#def2-svpd), [6-31G\*](#6-31gs),
  [aug-cc-pVDZ](#aug-cc-pvdz)
- **References:**
  - Weigend, Ahlrichs. Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence
    quality for H to Rn: design and assessment of accuracy. Phys. Chem. Chem. Phys. 7, 3297 (2005).
    [doi:10.1039/B508541A](https://doi.org/10.1039/B508541A)
  - Hehre, Ditchfield, Pople. Self-consistent molecular orbital methods. XII. Further extensions of
    Gaussian-type basis sets for use in molecular orbital studies of organic molecules. J. Chem. Phys. 56,
    2257-2261 (1972). [doi:10.1063/1.1677527](https://doi.org/10.1063/1.1677527)
  - Clark, Chandrasekhar, Spitznagel, Schleyer. Efficient diffuse function-augmented basis sets for anion
    calculations. III. The 3-21+G basis set for first-row elements, Li-F. J. Comput. Chem. 4, 294-301 (1983).
    [doi:10.1002/jcc.540040303](https://doi.org/10.1002/jcc.540040303)
- **Also found as:** `basis`, `basis set`, `diffuse functions`, `polarization functions`, `split valence`

<a id="def2-svp"></a>

### def2-SVP

> Ahlrichs split-valence double-zeta with polarization: the standard fast DFT basis (355 functions for PFOA).

Two functions per valence orbital, one d set on heavy atoms and one p set on hydrogen. The def2 family
(Weigend and Ahlrichs) is balanced across the periodic table, H to Rn, with effective core potentials beyond
Kr.

- **Use for:** Fast DFT of neutral molecules.
- **Avoid for:** Ranking anion conformers: +15 kJ/mol per Å of radius of gyration toward compact ones for PFAS
  ions (RANK-1b).
- **Good for:** Geometries and screening at hybrid-DFT level; QuantaBench's default QM basis.
- **Watch out:** No diffuse functions, so anions come out too compact. QuantaBench measured, against
  ωB97X-D/6-31G\* at the same geometry for TFA and PFPrA: dipoles −0.05 to −0.07 D, HOMO/LUMO −0.21 to −0.25
  eV, polarizability −4 % (docs/VALIDATION.md, VAL-2). For conformers of PFAS ions in PCM water,
  ωB97X-D/def2-SVP favoured compact conformers over extended ones by 11-13 kJ/mol on average relative to
  def2-SVPD and r2SCAN-3c (docs/VALIDATION.md, RANK-1): use a diffuse or triple-zeta basis to rank them.
- **Cost:** PFHpA (313 functions) at ωB97X-D: SCF 101 s, full protocol 507 s on 2 threads (QuantaBench
  measured).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [def2-SVPD](#def2-svpd),
  [def2-TZVP](#def2-tzvp)
- **References:**
  - Weigend, Ahlrichs. Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence
    quality for H to Rn: design and assessment of accuracy. Phys. Chem. Chem. Phys. 7, 3297 (2005).
    [doi:10.1039/B508541A](https://doi.org/10.1039/B508541A)
- **Also found as:** `def2svp`, `svp`

<a id="def2-svpd"></a>

### def2-SVPD

> def2-SVP plus diffuse functions tuned for response properties: for anions and polarizabilities.

def2-SVP with diffuse functions (Rappoport and Furche) chosen to give accurate polarizabilities and other
response properties at small cost.

- **Corrects:** The loosely bound electrons of anions (diffuse functions).
- **Use for:** Anions: conformer ranking, polarizabilities, ESP.
- **Avoid for:** Large neutral batches, where it adds about 3x the cost for little.
- **Good for:** Anions (carboxylates, sulfonates), polarizabilities and ESP surfaces at DFT level. Conformer
  energies of PFAS ions: on the ion where ωB97X-D/def2-SVP and r2SCAN-3c disagreed most, def2-SVPD moved
  ωB97X-D to within 8 kJ/mol MAE of r2SCAN-3c, from 16 (docs/VALIDATION.md, RANK-1).
- **Watch out:** Diffuse functions slow the SCF and can make it harder to converge.
- **Cost:** 559 functions for PFOA: about 3x the def2-SVP time. ωB97X-D/def2-SVPD in PCM took 740-850 s for a
  37-atom PFAS ion on 4 threads, about 3x def2-SVP (QuantaBench measured, RANK-1).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [def2-SVP](#def2-svp)
- **References:**
  - Rappoport, Furche. Property-optimized Gaussian basis sets for molecular response calculations. J. Chem.
    Phys. 133, 134105 (2010). [doi:10.1063/1.3484283](https://doi.org/10.1063/1.3484283)
- **Also found as:** `def2svpd`, `svpd`

<a id="def2-tzvp"></a>

### def2-TZVP

> Ahlrichs triple-zeta with polarization: close to converged DFT energies; about 7x the cost of def2-SVP.

Three functions per valence orbital, two d sets and one f set on heavy atoms (C to F) and one p set on
hydrogen.

- **Corrects:** Most of a double-zeta basis' superposition error.
- **Use for:** Final energies and properties of neutral molecules.
- **Avoid for:** Anions, unless a diffuse set is added.
- **Good for:** Final energies and properties of neutral molecules at DFT level.
- **Watch out:** No diffuse functions, so anions and polarizabilities still need a diffuse basis.
- **Cost:** 781 functions for PFOA: about 7x the def2-SVP time.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [def2-SVP](#def2-svp)
- **References:**
  - Weigend, Ahlrichs. Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence
    quality for H to Rn: design and assessment of accuracy. Phys. Chem. Chem. Phys. 7, 3297 (2005).
    [doi:10.1039/B508541A](https://doi.org/10.1039/B508541A)
- **Also found as:** `def2tzvp`, `tzvp`

<a id="6-31gs"></a>

### 6-31G\*

> Pople split-valence with d functions on heavy atoms: the classic basis, and Spartan's ωB97X-D/6-31G\* level.

Core orbitals use one function (a contraction of 6 Gaussians), valence orbitals two (3 + 1 Gaussians); '\*'
adds one set of d functions on non-hydrogen atoms. Also written 6-31G(d).

- **Use for:** Like-for-like checks against Spartan's ωB97X-D/6-31G\*.
- **Avoid for:** Anions; elements beyond Kr (Psi4 has it for H-Kr only).
- **Good for:** Like-for-like comparisons with Spartan's ωB97X-D/6-31G\* results; quick DFT geometries.
- **Watch out:** No polarization on hydrogen (6-31G\*\* adds it) and no diffuse functions for anions.
- **Cost:** 377 functions for PFOA. PFHpA (332) at ωB97X-D: SCF 127 s, full protocol 533 s on 2 threads
  (QuantaBench measured).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [6-31+G\*](#6-31pgs), [Spartan
  ωB97X-D/6-31G\*](#spartan-wb97x-d)
- **References:**
  - Hehre, Ditchfield, Pople. Self-consistent molecular orbital methods. XII. Further extensions of
    Gaussian-type basis sets for use in molecular orbital studies of organic molecules. J. Chem. Phys. 56,
    2257-2261 (1972). [doi:10.1063/1.1677527](https://doi.org/10.1063/1.1677527)
  - Hariharan, Pople. The influence of polarization functions on molecular orbital hydrogenation energies.
    Theor. Chim. Acta 28, 213-222 (1973). [doi:10.1007/BF00533485](https://doi.org/10.1007/BF00533485)
- **Also found as:** `6-31g(d)`, `631g*`, `6-31gs`

<a id="6-31pgs"></a>

### 6-31+G\*

> 6-31G\* plus diffuse s and p functions on heavy atoms: the cheapest Pople basis for anions.

'+' adds one diffuse s and one diffuse p function on every non-hydrogen atom. Also written 6-31+G(d).

- **Corrects:** The loosely bound electrons of anions (diffuse s and p on heavy atoms).
- **Use for:** Anions at modest cost.
- **Avoid for:** Elements beyond Ca (Psi4 has it for H-Ca only).
- **Good for:** Anions at modest cost.
- **Watch out:** Still no functions beyond s on hydrogen.
- **Cost:** 477 functions for PFOA: about 2x the def2-SVP time.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [6-31G\*](#6-31gs)
- **References:**
  - Hehre, Ditchfield, Pople. Self-consistent molecular orbital methods. XII. Further extensions of
    Gaussian-type basis sets for use in molecular orbital studies of organic molecules. J. Chem. Phys. 56,
    2257-2261 (1972). [doi:10.1063/1.1677527](https://doi.org/10.1063/1.1677527)
  - Clark, Chandrasekhar, Spitznagel, Schleyer. Efficient diffuse function-augmented basis sets for anion
    calculations. III. The 3-21+G basis set for first-row elements, Li-F. J. Comput. Chem. 4, 294-301 (1983).
    [doi:10.1002/jcc.540040303](https://doi.org/10.1002/jcc.540040303)
- **Also found as:** `6-31+g(d)`, `631+g*`

<a id="6-311pgss"></a>

### 6-311+G\*\*

> Pople triple-split valence with diffuse and polarization functions: the basis of Spartan's B3LYP runs.

Valence orbitals get three functions; '+' adds diffuse s and p on heavy atoms and '\*\*' adds d on heavy atoms
and p on hydrogen. Also written 6-311+G(d,p).

- **Corrects:** Anions (diffuse functions) and polarization on hydrogen.
- **Use for:** Like-for-like checks against Spartan's B3LYP/6-311+G\*\* water numbers.
- **Avoid for:** Elements beyond Ca (Psi4 has it for H-Ca only).
- **Good for:** Like-for-like comparisons with Spartan's B3LYP/6-311+G\*\* water results; anions.
- **Watch out:** No f functions, and it costs about as much as def2-SVPD.
- **Cost:** 556 functions for PFOA: about 3x the def2-SVP time.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [Spartan B3LYP/6-311+G\*\* (C-PCM
  water)](#spartan-b3lyp)
- **References:**
  - Krishnan, Binkley, Seeger, Pople. Self-consistent molecular orbital methods. XX. A basis set for
    correlated wave functions. J. Chem. Phys. 72, 650-654 (1980).
    [doi:10.1063/1.438955](https://doi.org/10.1063/1.438955)
  - Clark, Chandrasekhar, Spitznagel, Schleyer. Efficient diffuse function-augmented basis sets for anion
    calculations. III. The 3-21+G basis set for first-row elements, Li-F. J. Comput. Chem. 4, 294-301 (1983).
    [doi:10.1002/jcc.540040303](https://doi.org/10.1002/jcc.540040303)
- **Also found as:** `6-311+g(d,p)`, `6311+g**`

<a id="aug-cc-pvdz"></a>

### aug-cc-pVDZ

> Dunning correlation-consistent double-zeta with diffuse functions on every atom, hydrogen included.

cc-pVnZ sets were designed so that results converge systematically from DZ to TZ to QZ in correlated
calculations. 'aug-' adds one diffuse function of each angular momentum on every atom.

- **Corrects:** Diffuse functions on every atom, hydrogen included.
- **Use for:** Anions, polarizabilities, weak complexes.
- **Avoid for:** Large molecules (nearly linearly dependent functions); K and Ca (not in Psi4's set).
- **Good for:** Anions, polarizabilities and weak complexes; the first step of a basis-set convergence series.
- **Watch out:** Diffuse functions on all atoms: slower, and in large molecules nearly linearly dependent
  functions can stall the SCF. For DFT, def2-SVPD costs about the same and was tuned for response properties.
- **Cost:** 584 functions for PFOA: about 3.5x the def2-SVP time.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Basis sets (what the names mean)](#basis-sets), [def2-SVPD](#def2-svpd)
- **References:**
  - Dunning. Gaussian basis sets for use in correlated molecular calculations. I. The atoms boron through neon
    and hydrogen. J. Chem. Phys. 90, 1007-1023 (1989).
    [doi:10.1063/1.456153](https://doi.org/10.1063/1.456153)
  - Kendall, Dunning, Harrison. Electron affinities of the first-row atoms revisited. Systematic basis sets
    and wave functions. J. Chem. Phys. 96, 6796-6806 (1992).
    [doi:10.1063/1.462569](https://doi.org/10.1063/1.462569)
- **Also found as:** `augccpvdz`, `aug-cc-pvdz (dunning)`

## Implicit solvation

<a id="solvation"></a>

### Implicit solvation

> The solvent as a polarizable continuum around the molecule; one name ('water') maps onto each engine's
> model.

An implicit (continuum) model replaces the solvent molecules with a dielectric medium outside a cavity around
the solute. The solute's charges polarize the medium, which acts back on them (the reaction field); some
models add empirical terms for cavity formation and dispersion with the solvent. QuantaBench takes one solvent
name and maps it onto each engine's model: [ALPB](#alpb) in tblite, xtb and CREST, [COSMO](#cosmo) (from ε) in
MOPAC, [PCM](#pcm) in Psi4. Engines without one (dxtb, AIMNet2, MMFF94s) run in the gas phase and the notes
say so.

- **Corrects:** The solvent's screening of charges and its solvation energy, which decide the conformers and
  dipoles of ions and polar molecules.
- **Use for:** Ions and polar molecules in water.
- **Good for:** Ions and polar molecules, where water changes conformer rankings and raises dipoles: at the
  same geometry PCM water raised the ωB97X-D/6-31G\* dipoles of TFA and PFPrA by 26-28 % (QuantaBench
  measured, docs/VALIDATION.md).
- **Watch out:** No explicit hydrogen bonds to water and no counter-ions. The RDKit conformer search is always
  in the gas phase; only CREST searches in ALPB. Solvation energies from different models are not
  interchangeable.
- **Cost:** ALPB adds little to an xTB calculation. In Psi4, PCM rules out analytic gradients and
  polarizabilities (gas-phase optimizations, finite fields).
- **Dispersion:** Not applicable.
- **Solvation:** The subject of this family.
- **See also:** [ALPB](#alpb), [GBSA](#gbsa), [COSMO](#cosmo), [PCM (IEF-PCM, C-PCM)](#pcm),
  [CPCM-X](#cpcm-x), [SMD](#smd), [Gas phase](#gas-phase)
- **References:**
  - Cramer, Truhlar. Implicit solvation models: equilibria, structure, spectra, and dynamics. Chem. Rev. 99,
    2161-2200 (1999). [doi:10.1021/cr960149m](https://doi.org/10.1021/cr960149m)
  - Tomasi, Mennucci, Cammi. Quantum mechanical continuum solvation models. Chem. Rev. 105, 2999-3094 (2005).
    [doi:10.1021/cr9904009](https://doi.org/10.1021/cr9904009)
- **Also found as:** `solvent`, `implicit solvent`, `continuum solvation`, `water`

<a id="gas-phase"></a>

### Gas phase

> The isolated molecule in vacuum: no solvent, and nothing screens an ion's charge.

With no solvent, or with an engine that has no solvent model, every step treats the molecule as isolated. This
is the reference state of most benchmark data and of Spartan's PM6 and ωB97X-D/6-31G\* results.

- **Corrects:** Nothing: the isolated molecule.
- **Use for:** Neutral molecules; gas-phase reference data.
- **Avoid for:** Ions: their charges are unscreened.
- **Good for:** Neutral molecules; comparison with gas-phase reference data.
- **Watch out:** Ions are unscreened: a multiply charged anion can be unbound in the gas phase (its HOMO above
  zero), and its xTB polarizability can then diverge. QuantaBench reports ions' dipoles about the centre of
  mass, because an ion's dipole depends on the origin.
- **Cost:** None.
- **Dispersion:** Not applicable.
- **Solvation:** None.
- **See also:** [Implicit solvation](#solvation)
- **Also found as:** `gas`, `vacuum`, `none`

<a id="alpb"></a>

### ALPB

> Analytical linearized Poisson-Boltzmann: the xTB solvent model (tblite, xtb, CREST), fitted per solvent.

ALPB is a generalized-Born-type model: it estimates the continuum's reaction field from atomic Born radii,
with an analytical correction for the solute's shape, and adds a surface-area term for cavity and dispersion
effects. It is parametrized for each method (GFN1, GFN2, GFN-FF) and for more than 20 solvents. Its authors
report hydration free energies with GFN1-xTB(ALPB) within 1.4 kcal/mol of experiment on average, and
octanol-water log K within about 0.65 with GFN2-xTB(ALPB).

- **Corrects:** Electrostatic screening (generalized Born) plus non-polar surface terms for the cavity and
  dispersion with the solvent.
- **Use for:** xTB geometries and properties in water.
- **Avoid for:** Ranking polar conformers: its solvation differences missed IEF-PCM's by 20 kJ/mol for PFAS
  ions (RANK-1).
- **Good for:** Fast solvated optimizations and conformer ranking at xTB level; QuantaBench's water runs.
- **Watch out:** A continuum: no explicit hydrogen bonds to water. GFN2/ALPB and B3LYP/C-PCM rank folded and
  extended PFAS ions differently (VAL-3). Between conformers of one PFAS ion, ALPB's solvation energy
  differences missed IEF-PCM's (at ωB97X-D/def2-SVP) by 20 kJ/mol on average, favouring the compact conformer;
  tblite's CPCM with GFN1-xTB missed them by 4 (docs/VALIDATION.md, RANK-1). ALPB's non-polar terms are not
  the cause: its electrostatic term alone does no better.
- **Cost:** Little more than the gas-phase xTB calculation.
- **Dispersion:** Not applicable.
- **Solvation:** Yes: more than 20 solvents.
- **See also:** [GBSA](#gbsa), [Implicit solvation](#solvation), [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Ehlert, Stahn, Spicher, Grimme. Robust and efficient implicit solvation model for fast semiempirical
    methods. J. Chem. Theory Comput. 17, 4250-4261 (2021).
    [doi:10.1021/acs.jctc.1c00471](https://doi.org/10.1021/acs.jctc.1c00471)
- **Also found as:** `alpb solvation`, `--alpb`

<a id="gbsa"></a>

### GBSA

> Generalized Born + solvent-accessible surface area: the older xTB solvent model, which ALPB replaced.

Generalized Born estimates the electrostatic solvation energy from pairwise atomic terms with effective Born
radii; the SASA term adds cavity and dispersion effects in proportion to the exposed surface. The CREST
documentation calls ALPB an improved version of GBSA.

- **Corrects:** Like ALPB: generalized Born screening plus a surface-area term.
- **Use for:** Reproducing older xtb results.
- **Avoid for:** New work: ALPB replaced it.
- **Good for:** Reproducing older xtb results.
- **Watch out:** GBSA has no parameters for ethanol, octanol and ethyl acetate (GFN1-xTB also DMF and hexane):
  tblite and the xtb program run those with ALPB, with a note. Choose it with Refinement \> Solvation model
  (`build --solvation-model gbsa`); ALPB is the default.
- **Cost:** Like ALPB.
- **Dispersion:** Not applicable.
- **Solvation:** Yes (fewer solvents than ALPB).
- **See also:** [ALPB](#alpb), [Implicit solvation](#solvation)
- **References:**
  - Still, Tempczyk, Hawley, Hendrickson. Semianalytical treatment of solvation for molecular mechanics and
    dynamics. J. Am. Chem. Soc. 112, 6127-6129 (1990).
    [doi:10.1021/ja00172a038](https://doi.org/10.1021/ja00172a038)
  - Ehlert, Stahn, Spicher, Grimme. Robust and efficient implicit solvation model for fast semiempirical
    methods. J. Chem. Theory Comput. 17, 4250-4261 (2021).
    [doi:10.1021/acs.jctc.1c00471](https://doi.org/10.1021/acs.jctc.1c00471)
- **Also found as:** `gb`, `generalized born`, `--gbsa`

<a id="cosmo"></a>

### COSMO

> Conductor-like screening model (MOPAC): surface charges for a perfect conductor, scaled to the solvent's ε.

COSMO first finds the surface charges that would screen the solute completely in a conductor, then scales them
down for a finite dielectric constant. C-PCM uses the same idea. QuantaBench passes MOPAC only the dielectric
constant (`EPS=`), so no solvent-specific parameters are involved.

- **Corrects:** Electrostatic screening, as a conductor scaled to the dielectric constant.
- **Use for:** Solvated PM7 and PM6-D3H4X energies; COSMO areas and volumes.
- **Avoid for:** Frequencies in solvent (MOPAC's COSMO is not smooth).
- **Good for:** Solvated PM7 and PM6 energies; the COSMO area and volume descriptors (MOPAC computes them in
  the gas phase too).
- **Watch out:** MOPAC's COSMO is not smooth: energies and gradients jump as surface segments switch, so
  optimizations in COSMO can stop short and COSMO frequencies are approximate (CF3COO⁻ in water: a −28 cm⁻¹
  spurious mode, docs/ENGINES.md).
- **Cost:** Small compared with the NDDO calculation.
- **Dispersion:** Not applicable.
- **Solvation:** Yes: any solvent, from its dielectric constant.
- **See also:** [PCM (IEF-PCM, C-PCM)](#pcm), [PM7](#pm7), [Implicit solvation](#solvation)
- **References:**
  - Klamt, Schüürmann. COSMO: a new approach to dielectric screening in solvents with explicit expressions for
    the screening energy and its gradient. J. Chem. Soc., Perkin Trans. 2 799-805 (1993).
    [doi:10.1039/P29930000799](https://doi.org/10.1039/P29930000799)
- **Also found as:** `conductor-like screening model`

<a id="pcm"></a>

### PCM (IEF-PCM, C-PCM)

> Polarizable continuum model: Psi4's IEF-PCM, Spartan's C-PCM and tblite's CPCM; the DFT-level continuum.

PCM puts apparent charges on the surface of a cavity made of atomic spheres so that they reproduce the
dielectric's reaction field. IEF-PCM (Psi4, through PCMSolver) solves the dielectric problem; C-PCM (Spartan)
and COSMO treat the solvent as a conductor and scale the result, which changes little for water (ε about 78).
tblite's CPCM solves it with the ddX library, from the dielectric constant alone.

- **Corrects:** Electrostatic screening by the solvent (the reaction field). As QuantaBench sets it up it has
  no cavity or dispersion terms, which favours extended chains of surfactant-like ions (RANK-1b).
- **Use for:** DFT single points in water; with GFN1-xTB charges (tblite's CPCM), the solvation term of a
  conformer ranking (RANK-1).
- **Avoid for:** Solvation free energies (use SMD in another program).
- **Good for:** DFT single points in water: dipoles, orbital energies, ESP and polarizabilities in the
  reaction field. tblite's CPCM is a cheap stand-in for the solvation part of a DFT/PCM conformer ranking:
  with GFN1-xTB charges its solvation energy differences between conformers of PFAS ions followed IEF-PCM's to
  3.9 kJ/mol MAE, with GFN2-xTB to 9.7 (docs/VALIDATION.md, RANK-1).
- **Watch out:** Electrostatics only in QuantaBench's setups (no cavity or dispersion terms, unlike
  [SMD](#smd)), so PCM energies are not solvation free energies. Psi4 has no analytic PCM gradients: QM
  optimizations and frequencies run in the gas phase, and polarizabilities use finite fields. PCMSolver has no
  DMF, n-hexane, diethyl ether, octanol or ethyl acetate (gas phase with a note).
- **Cost:** In QuantaBench's Psi4 runs, PCM water took about 1.7x the gas-phase time for PFHpA at
  ωB97X-D/def2-SVP (857 vs 507 s), the extra time being the finite-field polarizability (docs/VALIDATION.md).
- **Dispersion:** Not applicable.
- **Solvation:** Yes: the solvents PCMSolver knows (Psi4); any ε (tblite CPCM).
- **See also:** [COSMO](#cosmo), [SMD](#smd), [Implicit solvation](#solvation)
- **References:**
  - Tomasi, Mennucci, Cammi. Quantum mechanical continuum solvation models. Chem. Rev. 105, 2999-3094 (2005).
    [doi:10.1021/cr9904009](https://doi.org/10.1021/cr9904009)
  - Barone, Cossi. Quantum calculation of molecular energies and energy gradients in solution by a conductor
    solvent model. J. Phys. Chem. A 102, 1995-2001 (1998).
    [doi:10.1021/jp9716997](https://doi.org/10.1021/jp9716997)
  - Nottoli, Herbst, Mikhalev, Jha, Lipparini, Stamm. ddX: polarizable continuum solvation from small
    molecules to proteins. WIREs Comput. Mol. Sci. 14, e1726 (2024).
    [doi:10.1002/wcms.1726](https://doi.org/10.1002/wcms.1726)
- **Also found as:** `cpcm`, `c-pcm`, `iefpcm`, `ief-pcm`, `ddcosmo`, `pcm water`

<a id="cpcm-x"></a>

### CPCM-X

> Solvation free energies for partition coefficients: a continuum with COSMO-RS-type solvent terms, in xtb.

CPCM-X puts the GFN2-xTB molecule into a conductor-like continuum, then corrects the screening charges to the
real solvent the way COSMO-RS does (each solvent has its own charge profile) and adds surface terms fitted to
measured solvation free energies. QuantaBench runs it as single points on GFN2-xTB geometries, over the
conformers, for log Kaw with Henry's constant, log Kow and log Koa (Tools \> Partition coefficients...,
`quantabench-cli partition`), and adds a constant per aliphatic OH group and per iodine, fitted to FreeSolv
(docs/PARTITION.md).

- **Corrects:** Electrostatic screening, the real solvent's deviation from a conductor and fitted surface
  terms: solvation free energies.
- **Use for:** Partition coefficients of neutral molecules (air, water, octanol and 20 other solvents).
- **Avoid for:** Ions; geometry optimizations (no gradients).
- **Good for:** Air/water partition of neutral molecules, PFAS included: log Kaw of 21 PFAS with an RMSE of
  0.42 log units (1.19 without the constants; ALPB 2.79). Comparing the members of a series.
- **Watch out:** Neutral molecules at 25 °C only. Over FreeSolv's 642 molecules the RMSE is 1.2 log units;
  hydrocarbons and chlorinated molecules come out about 0.9 too low in log Kaw. log Kow of PFAS alcohols is 1
  to 2 too low: start from a measured relative (`--like`). No gradients: geometries are the gas phase's.
- **Cost:** Two to three xtb single points per conformer: seconds to a minute per molecule.
- **Dispersion:** Not applicable.
- **Solvation:** Yes: 22 solvents in QuantaBench, those of the Minnesota database in xtb.
- **See also:** [ALPB](#alpb), [SMD](#smd), [Implicit solvation](#solvation), [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Stahn, Ehlert, Grimme. Extended conductor-like polarizable continuum solvation model (CPCM-X) for
    semiempirical methods. J. Phys. Chem. A 127, 7036-7043 (2023).
    [doi:10.1021/acs.jpca.3c04382](https://doi.org/10.1021/acs.jpca.3c04382)
  - Duarte Ramos Matos, Kyu, Loeffler, Chodera, Shirts, Mobley. Approaches for calculating solvation free
    energies and enthalpies demonstrated with an update of the FreeSolv database. J. Chem. Eng. Data 62,
    1559-1569 (2017). [doi:10.1021/acs.jced.7b00104](https://doi.org/10.1021/acs.jced.7b00104)
  - Endo, Hammer, Matsuzawa. Experimental determination of air/water partition coefficients for 21 per- and
    polyfluoroalkyl substances reveals variable performance of property prediction models. Environ. Sci.
    Technol. 57, 8406-8413 (2023). [doi:10.1021/acs.est.3c02545](https://doi.org/10.1021/acs.est.3c02545)
- **Also found as:** `cpcmx`, `--cpcmx`, `partition coefficient`, `henry's law constant`, `log kaw`, `log kow`

<a id="smd"></a>

### SMD

> Truhlar's solvation model: PCM-type electrostatics plus fitted surface terms, for solvation free energies.

SMD adds to an IEF-PCM-type electrostatic term a CDS term (cavitation, dispersion, solvent structure) from
atomic surface tensions fitted to experimental solvation free energies in many solvents. Its authors report
mean unsigned errors of 0.6-1.0 kcal/mol for neutral solutes and about 4 kcal/mol for ions.

- **Corrects:** Electrostatics plus fitted non-electrostatic terms (cavity, dispersion, solvent structure):
  solvation free energies.
- **Use for:** Solvation free energies, in programs that have it.
- **Avoid for:** QuantaBench today: not available.
- **Good for:** Solvation free energies and partition coefficients at DFT level, in programs that have it.
- **Watch out:** QuantaBench's Psi4 stage runs IEF-PCM, not SMD: keep that in mind when comparing with SMD
  numbers from other programs.
- **Cost:** Like PCM.
- **Dispersion:** Not applicable.
- **Solvation:** Yes (not in QuantaBench).
- **See also:** [PCM (IEF-PCM, C-PCM)](#pcm), [Implicit solvation](#solvation)
- **References:**
  - Marenich, Cramer, Truhlar. Universal solvation model based on solute electron density and on a continuum
    model of the solvent defined by the bulk dielectric constant and atomic surface tensions. J. Phys. Chem. B
    113, 6378-6396 (2009). [doi:10.1021/jp810292n](https://doi.org/10.1021/jp810292n)
- **Also found as:** `smd solvation`

## Optimizers

<a id="lbfgs"></a>

### L-BFGS (ASE)

> Quasi-Newton optimizer that estimates the curvature from recent steps; the default, reliable for molecules.

Limited-memory BFGS keeps the last steps and gradient changes (100 in ASE) to estimate the curvature and takes
Newton-like steps, at most 0.2 Å per atom. It stops when the largest atomic force is below Force convergence
(0.03 eV/Å by default).

- **Good for:** Every engine; the batched GPU refinement has a batched version of it.
- **Watch out:** Each step is one engine call: with external programs (xtb, MOPAC) their own optimizer is
  several times faster.
- **Cost:** One energy and gradient per step; tens of steps for a flexible molecule.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [FIRE (ASE)](#fire), [Engine's own optimizer](#native-optimizer)
- **References:**
  - Liu, Nocedal. On the limited memory BFGS method for large scale optimization. Math. Program. 45, 503-528
    (1989). [doi:10.1007/BF01589116](https://doi.org/10.1007/BF01589116)
- **Also found as:** `l-bfgs`, `bfgs`

<a id="fire"></a>

### FIRE (ASE)

> Fast inertial relaxation engine: damped dynamics toward the minimum; tolerant of rough surfaces, often
> slower.

FIRE moves the atoms like a damped molecular-dynamics run, speeding up while the force points downhill and
stopping when it turns uphill. It needs no curvature estimate.

- **Good for:** Rough or noisy energy surfaces (COSMO, strained starting geometries) where L-BFGS steps go
  wrong.
- **Watch out:** Often takes more steps than L-BFGS on well-behaved molecules.
- **Cost:** One energy and gradient per step.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [L-BFGS (ASE)](#lbfgs)
- **References:**
  - Bitzek, Koskinen, Gähler, Moseler, Gumbsch. Structural relaxation made simple. Phys. Rev. Lett. 97, 170201
    (2006). [doi:10.1103/PhysRevLett.97.170201](https://doi.org/10.1103/PhysRevLett.97.170201)
- **Also found as:** `fire optimizer`

<a id="native-optimizer"></a>

### Engine's own optimizer

> The program's own optimizer in one run (xtb, MOPAC): several times faster than ASE stepping it; else L-BFGS.

xtb optimizes in approximate normal coordinates (ANCopt) and MOPAC with its own optimizer, each in one program
run instead of one run per step. QuantaBench converts Force convergence into the program's gradient-norm
criterion so that the result is at least as tight. Engines without one (dxtb, tblite, AIMNet2, MMFF94s) use
L-BFGS.

- **Good for:** Refinements with `xtb-gfn2`, `xtb-gfn1`, `gfnff`, `mopac-pm7` and `mopac-pm6`.
- **Watch out:** xtb exits successfully even when it runs out of cycles; QuantaBench reads its log and checks
  the final forces.
- **Cost:** xtb: 4-10x faster than ASE stepping xtb; MOPAC: 3-15x (docs/ENGINES.md).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [L-BFGS (ASE)](#lbfgs)
- **Also found as:** `native`, `ancopt`, `engine optimizer`

## Spartan's levels

<a id="spartan-b3lyp"></a>

### Spartan B3LYP/6-311+G\*\* (C-PCM water)

> Spartan's water numbers: B3LYP without dispersion, 6-311+G\*\*, C-PCM water, single points at MMFF
> geometries.

In the Spartan '24 results QuantaBench is validated against (docs/VALIDATION.md), the charged molecules have
B3LYP/6-311+G\*\* single points in C-PCM water (dielectric 78.3) at MMFF geometries. They give the water
dipoles, HOMO/LUMO and ESP values that QuantaBench is compared with. The functional has no dispersion
correction ([B3LYP (no dispersion)](#b3lyp)).

- **Good for:** Knowing what you compare with. QuantaBench's closest setting is the QM stage with
  `b3lyp/6-311+g**` in water (Psi4 uses IEF-PCM, not C-PCM).
- **Watch out:** QuantaBench does not try to match these numbers exactly: its levels include dispersion.
  GFN2/ALPB reproduces these dipoles to 0.52 D MAE at Spartan's geometries (61 ions), but QuantaBench's own
  lowest conformers differ by 4.35 D MAE, 88 % of it from the conformer choice (VAL-3).
- **Cost:** Not applicable (Spartan's results).
- **Dispersion:** No.
- **Solvation:** C-PCM water (ε 78.3).
- **See also:** [B3LYP (no dispersion)](#b3lyp), [PCM (IEF-PCM, C-PCM)](#pcm), [6-311+G\*\*](#6-311pgss),
  [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion)
- **References:**
  - Stephens, Devlin, Chabalowski, Frisch. Ab initio calculation of vibrational absorption and circular
    dichroism spectra using density functional force fields. J. Phys. Chem. 98, 11623-11627 (1994).
    [doi:10.1021/j100096a001](https://doi.org/10.1021/j100096a001)
  - Barone, Cossi. Quantum calculation of molecular energies and energy gradients in solution by a conductor
    solvent model. J. Phys. Chem. A 102, 1995-2001 (1998).
    [doi:10.1021/jp9716997](https://doi.org/10.1021/jp9716997)
- **Also found as:** `spartan b3lyp`, `spartan water`, `spartan dft water`

<a id="spartan-wb97x-d"></a>

### Spartan ωB97X-D/6-31G\*

> Spartan's gas-phase DFT level for the Essential 76 PFAS; QuantaBench's Psi4 stage reproduces it at the same
> geometry.

Spartan's ωB97X-D/6-31G\* gas-phase single points on its conformers, with energies and dipoles per conformer.
Its geometries come from DLFFG1, a neural-network estimate of ωB97X-D/6-31G\* geometries, and its ranking from
DLXD2XV, a neural-network estimate of ωB97X-V/6-311+G(2df,2p). At Spartan's geometry QuantaBench's Psi4 stage
gives the same energies to 4e-4 Eh and dipoles to 0.001 D (VAL-2).

- **Good for:** Like-for-like checks: the QM stage with `wb97x-d/6-31g*` in the gas phase.
- **Watch out:** For TFA and PFPrA Spartan's documents hold one anti acid conformer each, 17-19 kJ/mol above
  the syn one at GFN2 (VAL-3).
- **Cost:** Not applicable (Spartan's results).
- **Dispersion:** Yes: ωB97X-D's own term.
- **Solvation:** Gas phase.
- **See also:** [ωB97X-D](#wb97x-d), [6-31G\*](#6-31gs)
- **References:**
  - Chai, Head-Gordon. Long-range corrected hybrid density functionals with damped atom-atom dispersion
    corrections. Phys. Chem. Chem. Phys. 10, 6615 (2008).
    [doi:10.1039/B810189B](https://doi.org/10.1039/B810189B)
- **Also found as:** `spartan wb97x-d`, `dlxd2xv`, `spartan est. dft`

<a id="spartan-pm6"></a>

### Spartan PM6

> Spartan's gas-phase semi-empirical level: plain PM6, without dispersion or hydrogen-bond corrections.

Most neutral molecules have PM6 gas-phase optimizations with Spartan's QSAR properties (dipole, HOMO/LUMO,
areas, volumes). Spartan's keyword is plain PM6.

- **Good for:** Knowing what you compare with in the gas phase.
- **Watch out:** QuantaBench's `mopac-pm6` is [PM6-D3H4X](#pm6-d3h4x), so its geometries and energies differ
  from Spartan's PM6 where dispersion or hydrogen bonds matter. QuantaBench measured GFN2's LUMO about 5.5 eV
  below PM6's and its HOMO 1.1 eV below (gap 4.4 eV smaller, r 0.80-0.88), and gas dipoles 1.41 D MAE from
  PM6's (r 0.65) (docs/dev/BACKLOG.md, VAL-3).
- **Cost:** Not applicable (Spartan's results).
- **Dispersion:** No.
- **Solvation:** Gas phase.
- **See also:** [PM6-D3H4X](#pm6-d3h4x), [HOMO and LUMO energies](#homo-lumo)
- **References:**
  - Stewart. Optimization of parameters for semiempirical methods V: modification of NDDO approximations and
    application to 70 elements. J. Mol. Model. 13, 1173-1213 (2007).
    [doi:10.1007/s00894-007-0233-4](https://doi.org/10.1007/s00894-007-0233-4)
- **Also found as:** `spartan pm6`, `pm6 (spartan)`

## Property estimates

<a id="density-girolami"></a>

### Girolami liquid density

> A graph-only liquid density from relative atom volumes, for every molecule: `density_girolami_g_cm3`.

Girolami's rule sums relative atomic volumes (H 1, Li-F 2, Na-Cl 4, K-Br 5, Rb-I 7.5, Cs-Bi 9) and divides the
molar mass by five times the sum, giving g/cm³. The density is raised 10 % for each OH, COOH, primary or
secondary amine, amide, sulfoxide and ring, 20 % for a sulfone and 7.5 % per ring of a fused system, at most
30 % in all. QuantaBench writes the density and the molar volume M/ρ (`molar_volume_girolami_cm3`, cm³/mol) of
every neutral molecule in the descriptors step.

- **Corrects:** The missing liquid density, from the graph alone.
- **Use for:** A quick density and molar volume where none is measured; a cross-check of the packing density.
- **Avoid for:** Final densities of fluorinated or phosphorus compounds (6-13 % off, DESC-2).
- **Good for:** A density where none is measured, as a cross-check of [the packing density](#density-packing),
  and the molar volume V\_m that a parachor model σ = (P/V\_m)⁴ needs.
- **Watch out:** QuantaBench measured 5.3 % mean error on 237 PubChem test liquids, 6.4 % on fluorinated
  liquids (≥ 3 F) and 13 % on phosphorus compounds (docs/VALIDATION.md, DESC-2). Fluorine counts as any
  second-row atom. Not defined for ions (no value, with a note).
- **Cost:** None: it reads the molecular graph.
- **Dispersion:** Not applicable.
- **Solvation:** None: a pure-liquid property at room temperature.
- **See also:** [Packing-coefficient liquid density](#density-packing), [Sugden parachor](#parachor-sugden)
- **References:**
  - Girolami. A simple "back of the envelope" method for estimating the densities and molecular volumes of
    liquids and solids. J. Chem. Educ. 71, 962 (1994).
    [doi:10.1021/ed071p962](https://doi.org/10.1021/ed071p962)
- **Also found as:** `girolami`, `density_girolami_g_cm3`, `molar_volume_girolami_cm3`, `girolami density`

<a id="density-packing"></a>

### Packing-coefficient liquid density

> Liquid density from the computed van der Waals volume and a fitted packing coefficient:
> `density_packing_g_cm3`.

The liquid's molar volume is the molecules' van der Waals volume divided by how densely they pack: V\_m = N\_A
V\_vdW / k. QuantaBench computes V\_vdW with Bondi's radii at the best conformer and takes k (about 0.52-0.64)
from a linear model in the inverse number of heavy atoms, the fractions of F, Cl, Br, I, Si, S, P, N and O,
the H-bond donors and the ring and aromatic atoms, fitted on 831 PubChem/HSDB liquid densities near 25 °C
(DESC-2). It writes the density and `molar_volume_packing_cm3` (cm³/mol) for every neutral molecule.

- **Corrects:** The gap between the van der Waals volume and the liquid's molar volume (V\_vdW is 50-66 % of
  V\_m), with a packing coefficient fitted to measured densities.
- **Use for:** V\_m of a parachor model with no measured density, PFAS included (2.7 % mean error, DESC-2).
- **Avoid for:** Ions, elements it was not fitted for, liquids far from 25 °C and 1 atm.
- **Good for:** The molar volume of a parachor model when no density is measured, PFAS included; the best of
  the cheap estimates.
- **Watch out:** QuantaBench measured 2.7 % mean error on 237 test liquids it was not fitted to, 3.2 % on 26
  fluorinated liquids (3.8 % on the 11 it was not fitted to) and 3.0 % above 1.6 g/cm³ (docs/VALIDATION.md,
  DESC-2). Fitted for H, C, N, O, F, Si, P, S, Cl, Br, I only (other elements get no value), on neutral
  liquids at 1 atm; with non-default radii it computes its own Bondi volume.
- **Cost:** One grid volume of the best conformer: milliseconds.
- **Dispersion:** Not applicable.
- **Solvation:** None: a pure-liquid property at room temperature.
- **See also:** [Girolami liquid density](#density-girolami), [Sugden parachor](#parachor-sugden)
- **References:**
  - Bondi. van der Waals volumes and radii. J. Phys. Chem. 68, 441-451 (1964).
    [doi:10.1021/j100785a001](https://doi.org/10.1021/j100785a001)
  - Elbro, Fredenslund, Rasmussen. Group contribution method for the prediction of liquid densities as a
    function of temperature for solvents, oligomers, and polymers. Ind. Eng. Chem. Res. 30, 2576-2582 (1991).
    [doi:10.1021/ie00060a011](https://doi.org/10.1021/ie00060a011)
- **Also found as:** `packing density`, `density_packing_g_cm3`, `molar_volume_packing_cm3`, `packing
  coefficient`

<a id="polarizability-bosque"></a>

### Bosque-Sales additive polarizability

> Static polarizability from the composition alone: `polarizability_bosque_A3`.

Bosque and Sales fitted average atomic polarizabilities to the experimental polarizabilities of 340 solvents:
α (Å³) = 0.32 + 1.51 n\_C + 0.17 n\_H + 0.57 n\_O + 1.05 n\_N + 2.99 n\_S + 2.48 n\_P + 0.22 n\_F + 2.16 n\_Cl
+ 3.29 n\_Br + 5.45 n\_I. It ignores structure and charge.

- **Corrects:** The low absolute polarizability of the minimal-basis xTB response.
- **Use for:** Absolute α for dispersion descriptors (α/V, the quantum parachor).
- **Avoid for:** Si, B, metals (no parameters); isomers (it sees only the composition).
- **Good for:** An absolute polarizability that scales with size, for dispersion terms of a QSPR (α/V, the
  quantum parachor); PFAS included.
- **Watch out:** QuantaBench measured 2.8 % mean error against Lorentz-Lorenz polarizabilities of 696 PubChem
  liquids, 4.2 % against ωB97X-D/def2-SVPD (3.4 % for PFAS; r 0.996) and 4.8 % against 27 experimental values
  (water 18 % off) (docs/VALIDATION.md, DESC-2). No value for other elements (Si, B, metals) or isomers'
  differences.
- **Cost:** None.
- **Dispersion:** Not applicable.
- **Solvation:** None: a gas-phase molecular property.
- **See also:** [Crippen molar-refractivity polarizability](#polarizability-crippen), [D4-model
  polarizability](#polarizability-d4), [xTB response polarizability (GFN1, GFN2)](#polarizability-xtb)
- **References:**
  - Bosque, Sales. Polarizabilities of solvents from the chemical composition. J. Chem. Inf. Comput. Sci. 42,
    1154-1163 (2002). [doi:10.1021/ci025528x](https://doi.org/10.1021/ci025528x)
  - Miller. Additivity methods in molecular polarizability. J. Am. Chem. Soc. 112, 8533-8542 (1990).
    [doi:10.1021/ja00179a044](https://doi.org/10.1021/ja00179a044)
- **Also found as:** `bosque`, `bosque-sales`, `polarizability_bosque_A3`, `additive polarizability`

<a id="polarizability-crippen"></a>

### Crippen molar-refractivity polarizability

> Polarizability from Wildman-Crippen atom-type refractivities: `polarizability_crippen_A3`.

RDKit's Wildman-Crippen molar refractivity MR is a sum of atom-type contributions fitted to measured molar
refractivities. Lorentz-Lorenz turns it into a polarizability: α = 3 MR / (4π N\_A), 0.3964 Å³ per cm³/mol. It
is an optical (589 nm) polarizability, a few percent above the static one.

- **Corrects:** The low xTB response, with atom types fitted to measured refractivities.
- **Use for:** Absolute α where the atom types matter.
- **Avoid for:** Elements outside H C N O F P S Cl Br I.
- **Good for:** Like [Bosque-Sales](#polarizability-bosque), with atom types (hybridization, neighbours)
  instead of plain element counts.
- **Watch out:** QuantaBench measured 1.7 % against Lorentz-Lorenz values of PubChem liquids (it was fitted to
  that kind of data), 5.0 % against ωB97X-D/def2-SVPD (3.5 % for PFAS; r 0.998) and 3.8 % against 27
  experimental values (docs/VALIDATION.md, DESC-2). Only H, C, N, O, F, P, S, Cl, Br and I have their own
  types: other elements get no value.
- **Cost:** None.
- **Dispersion:** Not applicable.
- **Solvation:** None: a gas-phase molecular property.
- **See also:** [Bosque-Sales additive polarizability](#polarizability-bosque), [D4-model
  polarizability](#polarizability-d4)
- **References:**
  - Wildman, Crippen. Prediction of physicochemical parameters by atomic contributions. J. Chem. Inf. Comput.
    Sci. 39, 868-873 (1999). [doi:10.1021/ci990307l](https://doi.org/10.1021/ci990307l)
- **Also found as:** `crippen`, `wildman-crippen`, `molar refractivity`, `polarizability_crippen_A3`, `crippen
  mr`

<a id="polarizability-d4"></a>

### D4-model polarizability

> The D4 dispersion model's static polarizability with EEQ charges at the best conformer:
> `polarizability_d4_A3`.

D4 (the [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion) correction) weights TD-DFT reference
polarizabilities of each element by the atom's coordination number and its electronegativity-equalization
(EEQ) charge. The sum over atoms is a molecular static polarizability that responds to the environment and the
charge, with no SCF. QuantaBench computes it with tad-dftd4 (or the copy inside the dxtb fork) when PyTorch is
installed; without them the column is absent.

- **Corrects:** The low xTB response, with no SCF; responds to geometry and charge.
- **Use for:** Molecules with elements the additive tables lack (Si, metals).
- **Avoid for:** Mixing PFAS and other molecules without a rescale (11 % high for PFAS, DESC-2).
- **Good for:** A geometry- and charge-aware polarizability for every element up to Rn, silicon and metals
  included.
- **Watch out:** QuantaBench measured 1.01 x DFT (ωB97X-D/def2-SVPD) for non-fluorinated molecules but 1.11 x
  DFT for PFAS, and 0.96 x Lorentz-Lorenz (r 0.991) for PubChem liquids (docs/VALIDATION.md, DESC-2): rescale
  it before mixing fluorinated and other molecules. It is not the xTB response ([xTB response polarizability
  (GFN1, GFN2)](#polarizability-xtb)).
- **Cost:** Milliseconds after PyTorch is loaded.
- **Dispersion:** Not applicable.
- **Solvation:** None: the gas-phase EEQ charges.
- **See also:** [Dispersion corrections (D3, D3(BJ), D4, -D)](#dispersion), [Bosque-Sales additive
  polarizability](#polarizability-bosque), [xTB response polarizability (GFN1, GFN2)](#polarizability-xtb)
- **References:**
  - Caldeweyher, Ehlert, Hansen, Neugebauer, Spicher, Bannwarth, Grimme. A generally applicable atomic-charge
    dependent London dispersion correction. J. Chem. Phys. 150, 154122 (2019).
    [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222)
- **Also found as:** `polarizability_d4_A3`, `d4 polarizability`, `d4 alpha`, `dftd4 polarizability`

<a id="polarizability-xtb"></a>

### xTB response polarizability (GFN1, GFN2)

> The SCF response of GFN1-/GFN2-xTB to a field: `xtb_polarizability_iso_A3`,
> `tblite_gfn2_polarizability_iso_A3`.

The static polarizability of the [GFN1-xTB](#gfn1-xtb) and [GFN2-xTB](#gfn2-xtb) Hamiltonians: dxtb's autograd
or tblite's finite field (six SCFs in ±field), with the run's solvent when it has one. Every run with tblite
now writes both, whatever engine refined the conformers. The minimal valence basis cannot polarize much, so
the values are well below experiment.

- **Use for:** Trends within a class and solvent shifts of α.
- **Avoid for:** Absolute polarizabilities: half of DFT's for many molecules (DESC-2).
- **Good for:** Relative trends within one class, solvent shifts (water − gas), and recalibrated (one scale
  factor per class) when DFT is too expensive.
- **Watch out:** QuantaBench measured GFN2-xTB at 0.69 x and GFN1-xTB at 0.59 x ωB97X-D/def2-SVPD, with ratios
  from 0.35 to 2.3 (GFN2-xTB too large for bromine and iodine), and 0.65 x / 0.56 x Lorentz-Lorenz
  (docs/VALIDATION.md, DESC-2). As the α of a parachor model it fails without a volume term (b02). Gas-phase
  multiply charged anions can have unphysical values (discarded with a note).
- **Cost:** Six or seven SCFs: milliseconds to a second.
- **Dispersion:** Not applicable.
- **Solvation:** The run's solvent (ALPB by default) in the same SCF as the field.
- **See also:** [GFN1-xTB](#gfn1-xtb), [GFN2-xTB](#gfn2-xtb), [D4-model polarizability](#polarizability-d4),
  [Bosque-Sales additive polarizability](#polarizability-bosque)
- **References:**
  - Bannwarth, Ehlert, Grimme. GFN2-xTB, an accurate and broadly parametrized self-consistent tight-binding
    quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. J.
    Chem. Theory Comput. 15, 1652-1671 (2019).
    [doi:10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)
  - Grimme, Bannwarth, Shushkov. A robust and accurate tight-binding quantum chemical method for structures,
    vibrational frequencies, and noncovalent interactions of large molecular systems parametrized for all
    spd-block elements (Z = 1-86). J. Chem. Theory Comput. 13, 1989-2009 (2017).
    [doi:10.1021/acs.jctc.7b00118](https://doi.org/10.1021/acs.jctc.7b00118)
- **Also found as:** `xtb polarizability`, `xtb_polarizability_iso_A3`, `tblite_gfn2_polarizability_iso_A3`,
  `gfn2 polarizability`, `gfn1 polarizability`

<a id="parachor-sugden"></a>

### Sugden parachor

> Sugden's group parachor P, with σ ≈ (P ρ / M)⁴ for a pure liquid: `parachor_sugden`.

The parachor P = M σ^¼ / (ρ\_l − ρ\_v) is nearly additive over atoms and bonds. QuantaBench sums Sugden's
values as Quayle tabulated them (C 4.8, H 17.1, O 20.0, F 25.7, Cl 54.3, Br 68.0, ...; a double bond 23.2, a
six-ring 6.1, an ester group 60.0), in cm³ mol⁻¹ (mN/m)^¼. With a liquid density, measured or
[estimated](#density-packing), it predicts the surface tension with no fit.

- **Use for:** A no-fit surface-tension baseline, with a measured or estimated density.
- **Avoid for:** Surfactant solutions (γ at the CMC) and ions.
- **Good for:** A surface-tension baseline for any liquid with C, H, N, O, F, Si, P, S, Cl, Br, I or B.
- **Watch out:** QuantaBench measured on b02 (80 non-fluorinated liquids): 1.7 mN/m mean error with the
  measured density, 3.1 with the packing density, 6.7 with Girolami's (docs/SURFACE\_TENSION.md,
  docs/VALIDATION.md, DESC-2). Errors in P or ρ count four times in σ. Pure liquids only: not the surface
  tension of a surfactant solution.
- **Cost:** None: it reads the molecular graph.
- **Dispersion:** Not applicable.
- **Solvation:** None: a pure-liquid property.
- **See also:** [Packing-coefficient liquid density](#density-packing), [Girolami liquid
  density](#density-girolami), [Dimensionless liquid-state groups](#liquid-groups), [Surface tension from MD:
  overview](#st-overview)
- **References:**
  - Sugden. A relation between surface tension, density, and chemical composition. J. Chem. Soc., Trans. 125,
    1177-1189 (1924). [doi:10.1039/CT9242501177](https://doi.org/10.1039/CT9242501177)
  - Quayle. The parachors of organic compounds. An interpretation and catalogue. Chem. Rev. 53, 439-589
    (1953). [doi:10.1021/cr60166a003](https://doi.org/10.1021/cr60166a003)
- **Also found as:** `sugden`, `parachor`, `parachor_sugden`

<a id="liquid-groups"></a>

### Dimensionless liquid-state groups

> Pure numbers from α, μ, V, A and V\_m, and a Lifshitz σ: `lorentz_lorenz_bosque`, `sigma_scale_kT_mN_m`, ...

With v\_m the volume of one molecule in the liquid (the [packing](#density-packing) molar volume / N\_A): the
Lorentz-Lorenz function (4π/3)α/v\_m = (n²−1)/(n²+2) with [Bosque's](#polarizability-bosque) α and the
refractive index it implies; the dipole orientation ratio μ²/(3·4πε₀kT) per v\_m; the packing fraction
V\_vdW/v\_m; the sphericity π^⅓(6V)^⅔/A; the Hamaker constant from Lifshitz theory in Israelachvili's
approximation and σ = A\_H/(24πD₀²); and kT/v\_m^⅔, the unit of the reduced surface tension σ\* = σ·v\_m^⅔/kT
(Eötvös' rule, σ·V\_m^⅔ ∝ T\_c − T; corresponding states). They are written in every phase; the Analyze
table's Features menu makes the same groups as formula columns for older runs.

- **Good for:** Features of a σ model that has to extrapolate (PFAS are less polarizable per volume and less
  spherical than most training liquids), and the reduced target σ\* in place of σ.
- **Watch out:** The refractive index is within about 0.02 of measured n\_D for alkanes, perfluoroalkanes and
  aromatics (tests/test\_liquid.py). The Lifshitz σ ignores H-bonding and is off by several mN/m: a feature,
  not a prediction. The dipole groups need a dipole (xTB properties or a QM stage); polarizabilities from
  GFN2-xTB run too high for the Lorentz-Lorenz function, so it uses Bosque's.
- **Cost:** None: arithmetic on other descriptors.
- **Dispersion:** Not applicable.
- **Solvation:** The dipole is the phase's (ALPB in water); the other groups are the same in every phase.
- **See also:** [Sugden parachor](#parachor-sugden), [Packing-coefficient liquid density](#density-packing),
  [Bosque-Sales additive polarizability](#polarizability-bosque)
- **References:**
  - Israelachvili. Intermolecular and Surface Forces, 3rd ed. (Hamaker constants from Lifshitz theory; surface
    energies). Academic Press ch. 13 (2011).
    [doi:10.1016/C2009-0-21560-1](https://doi.org/10.1016/C2009-0-21560-1)
  - Guggenheim. The principle of corresponding states. J. Chem. Phys. 13, 253-261 (1945).
    [doi:10.1063/1.1724033](https://doi.org/10.1063/1.1724033)
  - Bosque, Sales. Polarizabilities of solvents from the chemical composition. J. Chem. Inf. Comput. Sci. 42,
    1154-1163 (2002). [doi:10.1021/ci025528x](https://doi.org/10.1021/ci025528x)
- **Also found as:** `dimensionless groups`, `lorentz-lorenz`, `lorentz_lorenz_bosque`,
  `refractive_index_bosque`, `hamaker`, `lifshitz`, `reduced surface tension`, `sigma_scale_kT_mN_m`, `packing
  fraction`, `sphericity`

<a id="projected-area"></a>

### Projected area and monolayer packing

> Van der Waals shadow on a plane (min, max, mean over orientations) and its monolayer: `proj_area_*_A2`.

Seen along a direction, each atom's sphere casts a disc, and the molecule's shadow is the union of the discs.
QuantaBench computes its area exactly, with Green's theorem over the exposed circle arcs (no grid), with the
run's radii (Settings \> Surfaces & radii, Bondi by default). Per conformer: the minimum and maximum over
orientations (a lattice of 128 directions plus the three principal axes, then a local search to about 0.06°),
the mean over the 128 directions, and the views along the principal axes of the atom positions (`axis1` the
longest). The `_boltz` columns are the Boltzmann averages. The monolayer calculator divides an orientation's
area by a packing fraction: area per molecule a, Γmax = 1/(N\_A a), the area an amount covers and the amount a
surface holds.

- **Good for:** Footprints of surfactants and PFAS: upright (the minimum) at a close-packed interface, flat
  (the maximum) for molecules lying on a surface, the mean for random orientations. The monolayer ceiling of a
  sorbent: its BET area times Γmax.
- **Watch out:** The areas are of hard van der Waals spheres: no solvation shell, no counter-ion. Γmax is the
  close-packed limit; charged head groups and water keep real monolayers looser, so measured Γmax from the
  Gibbs equation is lower. The default packing fraction 0.9069 is hexagonal packing of equal discs; molecules
  that stick where they land fill at most 0.547 of a surface (random sequential adsorption), and flat,
  elongated molecules pack less well than discs. The minimum of a flexible chain is that of its extended
  conformer: the Boltzmann average includes bent conformers with larger footprints.
- **Cost:** About 0.05-0.1 s per conformer for PFAS-sized molecules, in the descriptors step.
- **Dispersion:** Not applicable.
- **Solvation:** None: the conformers are the phase's, the areas are geometry.
- **See also:** [Surface tension against concentration: Langmuir, Volmer, Frumkin](#surface-isotherm),
  [Dimensionless liquid-state groups](#liquid-groups), [Boltzmann weighting](#boltzmann)
- **References:**
  - Feder. Random sequential adsorption. J. Theor. Biol. 87, 237-254 (1980).
    [doi:10.1016/0022-5193(80)90358-6](https://doi.org/10.1016/0022-5193%2880%2990358-6)
- **Also found as:** `projected area`, `proj_area`, `cross-section`, `footprint`, `monolayer`, `surface
  excess`, `gamma max`, `area per molecule`

<a id="computed-pka"></a>

### pKa from GFN2-xTB energies on fitted lines

> The energy of losing a proton in water, turned into a pKa by a line fitted to measured values.

pKa = a \[E(without the proton) − E(with it)\] + b. Both forms' three lowest conformers are relaxed with
GFN2-xTB in water (ALPB). Each kind of group (carboxylic acids, phenols, anilines, primary amines, ...) has
its own a and b, fitted to IUPAC's critically graded values. With a measured relative only the difference to
it is computed. docs/PKA.md has the lines and their errors.

- **Good for:** Whether a molecule is charged at a pH, and which of two acids is stronger. Tools \> pKa, or
  `pka`.
- **Watch out:** One group at a time, the rest of the molecule neutral. A kind of group without measured
  values gets no number, and one outside the range of its line is marked. Values in water at 25 °C only.
- **Cost:** Seconds a molecule.
- **Dispersion:** D4 in GFN2-xTB.
- **Solvation:** ALPB water; the line takes up its error for ions.
- **See also:** [Protonation state at pH](#protonation), [ALPB](#alpb), [GFN2-xTB](#gfn2-xtb),
  [CPCM-X](#cpcm-x)
- **References:**
  - Pracht, Grimme. Efficient quantum-chemical calculations of acid dissociation constants from free-energy
    relationships. J. Phys. Chem. A 125, 5681-5692 (2021).
    [doi:10.1021/acs.jpca.1c03463](https://doi.org/10.1021/acs.jpca.1c03463)
  - Balasuryia, Queral-Beltran, Vick et al. Experimental determination of pKa for 10 PFAS, mono-, di-, and
    trifluoroacetic acid by 19F-NMR. Environ. Sci. Technol. Lett. 12, 1238-1246 (2025).
    [doi:10.1021/acs.estlett.5c00688](https://doi.org/10.1021/acs.estlett.5c00688)
- **Also found as:** `acid dissociation constant`, `computed pka`, `acidity`, `basicity`, `linear free energy
  relationship`

<a id="binding-energy"></a>

### Binding free energy of a 1:1 complex

> Two molecules brought together in many ways, and the free energy of the best pairs in a solvent.

ΔG = ΔE + ΔG(thermal) + ΔΔG(solvation). The start poses are relaxed with GFN-FF and the best with GFN2-xTB in
the solvent; the electronic energy then comes from g-xTB, a density functional or GFN2-xTB in the gas phase,
the thermal part from GFN2-xTB frequencies (quasi-harmonic), the solvation from CPCM-X or ALPB. For 1 mol/L of
each at 298 K. A pose in which a proton moves is another species and is left out.

- **Good for:** Which functional group of a sorbent holds a PFAS best, or which PFAS a group holds best. Tools
  \> Binding energy, or `binding`.
- **Watch out:** Two ions in water: the answer is what is left of an attraction and a lost solvation of about
  90 kcal/mol each, and a continuum has no bridging water. Take its order as a first guess, and call a
  difference below 2 kcal/mol no difference. In the tests with GFN2-xTB (docs/BINDING.md) sulfonates against
  carboxylates on one site came out right and the length of a perfluoroalkyl chain for the most part (rank
  correlation 0.72 for nine PFAS); the chains on a quaternary nitrogen (−0.55, six sites) and five acids in
  β-cyclodextrin (−0.90) came out in the wrong order. For the cyclodextrin the reason is known and repaired:
  the ring alone was in a worse shape than the ring in the pairs. The full test has not been run again, so
  cyclodextrins are not validated. One pair is no isotherm: chains, counter-ions, pores and PFAS holding on to
  each other are missing. The pose search is a sample. A pair is also tried in the poses of related molecules
  of the same run, and the result warns when one of them would change ΔG by more than 0.5 kcal/mol. No warning
  is no proof.
- **Cost:** Minutes a pair of about 40 atoms; a cyclodextrin takes hours.
- **Dispersion:** D4 in GFN2-xTB and g-xTB; a density functional needs its own.
- **Solvation:** ALPB for geometries and frequencies, CPCM-X for the free energy of solvation (ALPB where xtb
  has no CPCM-X).
- **See also:** [Projected area and monolayer packing](#projected-area), [g-xTB](#g-xtb), [CPCM-X](#cpcm-x),
  [ALPB](#alpb), [Basis-set superposition error and gCP](#gcp)
- **References:**
  - Wacławek, Hobbs, Konopáčová et al. Chemical accuracy in computational prediction of PFAS-cyclodextrin
    binding: a multilevel SQM/QM study with experimental validation. ChemPlusChem 91, e70228 (2026).
    [doi:10.1002/cplu.70228](https://doi.org/10.1002/cplu.70228)
  - Debiec, Gronenborn, Chong. Evaluating the strength of salt bridges: a comparison of current biomolecular
    force fields. J. Phys. Chem. B 118, 6561-6569 (2014).
    [doi:10.1021/jp500958r](https://doi.org/10.1021/jp500958r)
- **Also found as:** `binding energy`, `host-guest`, `association constant`, `interaction energy`,
  `complexation`

<a id="surface-activity"></a>

### Adsorption to the surface of water (K\_ia), estimated

> log K\_ia from the molar volume and the charge: how strongly a surfactant gathers at the surface of water.

K\_ia is the amount on 1 cm² of surface divided by the concentration in the water. A bigger hydrophobic
molecule costs more room in water, so log K\_ia grows in step with the molar volume, and one line holds
fluorinated and hydrocarbon surfactants together. QuantaBench takes Girolami's volume, which needs only the
formula, and gives anions and cations a constant of their own; the four numbers were fitted to 39 of
Brusseau's values. Szyszkowski's equation turns K\_ia into the curve of the surface tension against the
concentration.

- **Good for:** A first idea of how surface-active a PFAS is, for choosing the concentrations of a
  measurement, or for a whole list of molecules. `surface-activity`, `columns --with surface`, or Estimate in
  Tools \> Surface tension isotherm.
- **Watch out:** 0.4 log units off on average, a factor of 2.5, each molecule predicted from the others; 0.6
  for neutral molecules. Isomers come out alike. The curve does not know the critical micelle concentration.
- **Cost:** No time.
- **Dispersion:** Water with 0.01 mol/L of a salt or more: 8 times as much of an ion at the surface.
- **Solvation:** Molar volumes of 70 to 510 cm³/mol: from trifluoroacetate to C12 surfactants. Leave out the
  counter-ion.
- **See also:** [Surface tension against concentration: Langmuir, Volmer, Frumkin](#surface-isotherm), [A film
  on water: surface tension and surface pressure](#md-water-film), [K\_ia from the free energy at every
  depth](#md-water-surface)
- **References:**
  - Brusseau. The influence of molecular structure on the adsorption of PFAS to fluid-fluid interfaces: Using
    QSPR to predict interfacial adsorption coefficients. Water Res. 152, 148-158 (2019).
    [doi:10.1016/j.watres.2018.12.057](https://doi.org/10.1016/j.watres.2018.12.057)
  - Brusseau, Van Glubt. The influence of molecular structure on PFAS adsorption at air-water interfaces in
    electrolyte solutions. Chemosphere 281, 130829 (2021).
    [doi:10.1016/j.chemosphere.2021.130829](https://doi.org/10.1016/j.chemosphere.2021.130829)
- **Also found as:** `kia`, `k_ia`, `air-water interfacial adsorption coefficient`, `surface activity`,
  `interfacial adsorption coefficient`, `critical reference concentration`

<a id="surface-isotherm"></a>

### Surface tension against concentration: Langmuir, Volmer, Frumkin

> Equations that turn surface tensions measured at several concentrations into a surface excess and an area
> per molecule.

Gibbs' equation says that the surface excess Γ is the slope of the surface tension σ against ln c, divided by
−nRT. An isotherm gives that slope a shape. Langmuir's, σ₀ − σ = nRTΓₘ ln(1 + Kc) (Szyszkowski), has sites
that do not feel each other; Volmer's has molecules that move freely and take room; Frumkin's adds one number
for how the molecules attract or repel each other. Above the critical micelle concentration σ stays put.

- **Good for:** Measured surface tensions of a PFAS or another surfactant in water: the maximum surface
  excess, the area per molecule, the CMC, and which concentration makes the coverage of a simulated film ([A
  film on water: surface tension and surface pressure](#md-water-film)). Tools \> Surface tension isotherm, or
  `isotherm`.
- **Watch out:** n is 1 for a neutral surfactant or an ionic one in much added salt, and 2 for a 1:1 ionic
  surfactant alone; a wrong n doubles or halves the area. Neutron reflection confirmed the 2 for anionic and
  cationic surfactants, fluorinated ones included. The area is a slope, and the smallest area lies beyond the
  data: two equations that fit equally well can put it at 30 and 47 Å². Compare surfactants with one equation,
  at the CMC. Impurities, and long chains that take hours to reach the surface, spoil the data before any
  equation does.
- **Cost:** Seconds.
- **Dispersion:** Not applicable.
- **Solvation:** None: the data are of the surfactant in water.
- **See also:** [Projected area and monolayer packing](#projected-area), [A film on water: surface tension and
  surface pressure](#md-water-film)
- **References:**
  - Chang, Franses. Adsorption dynamics of surfactants at the air/water interface: a critical review of
    mathematical models, data, and mechanisms. Colloids Surf. A 100, 1-45 (1995).
    [doi:10.1016/0927-7757(94)03061-4](https://doi.org/10.1016/0927-7757%2894%2903061-4)
  - Eastoe, Nave, Downer et al. Adsorption of ionic surfactants at the air-solution interface. Langmuir 16,
    4511-4518 (2000). [doi:10.1021/la991564n](https://doi.org/10.1021/la991564n)
  - Wang, Niven. Unification of surface tension isotherms of PFOA or GenX salts in electrolyte solutions by
    mean ionic activity. Chemosphere 280, 130715 (2021).
    [doi:10.1016/j.chemosphere.2021.130715](https://doi.org/10.1016/j.chemosphere.2021.130715)
- **Also found as:** `langmuir isotherm`, `szyszkowski`, `volmer isotherm`, `frumkin isotherm`, `gibbs
  adsorption`, `cmc`, `surfactant isotherm`, `critical micelle concentration`

## MD force fields

<a id="mdff-overview"></a>

### MD force fields: which one, and the rules

> What QuantaBench's MD runs with: OPLS-AA, OPLS-AA/PF where it refuses; OpenFF, GAFF2 to cross-check; UFF for
> pulls.

A force field gives the energy of a system from its atoms' positions: bond, angle and torsion terms,
Lennard-Jones (12-6) van der Waals terms and fixed atomic charges, with a rule for combining two atoms'
Lennard-Jones parameters (the mixing rule) and a scaling of the interactions of atoms three bonds apart (1-4
scaling). Unlike the [conformer-search force fields](#mmff94s), an MD force field has to reproduce a liquid:
its density, its heat of vaporization and, for QuantaBench's slabs, its surface tension. `md liquid-slab --ff`
chooses one: [OPLS-AA (oplsaa)](#oplsaa), [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [OPLS-AA/any
(oplsaa-any)](#oplsaa-any), [ligpargen-cm1a-lbcc](#ligpargen), [openff](#openff-sage) or [GAFF2
(gaff2)](#gaff2) (`--list-ff` lists those installed). The default is `oplsaa`, which switches to `oplsaa-pf`
for a molecule `oplsaa` refuses. The steered pull uses [rigid UFF](#md-rigid-uff); water and ions: [Water and
ion models](#md-water-ions). Every parameter goes into the run folder with its source (`ff.params`,
README.txt, `liquid_setup.json`), so the run needs only the MD program, and anyone can check what it ran.
Which parameter to change when a liquid comes out wrong: [Which parameter, and which way: gradients and
reweighting](#md-ff-fit) and [The force field all the runs point to: a surrogate of the
simulations](#md-ff-surrogate).

- **Good for:** Choosing a force field, and the rules QuantaBench follows for every system
  (docs/SIMULATE\_DESIGN.md §9). Coverage before writing: a molecule the force field cannot type is refused,
  with the atom and the reason, before anything is written, and the message names the force fields that might
  type it; nothing is typed by guess, but for [OPLS-AA/any (oplsaa-any)](#oplsaa-any), which you have to ask
  for and which marks every stand-in. One force field per system: water, ions and surfaces have their own
  parameters, listed with their sources, but two molecular force fields never share a box, because each comes
  with its own mixing rule and 1-4 scaling (OPLS-AA: geometric, 0.5/0.5; GAFF2 and OpenFF: Lorentz-Berthelot,
  0.5/0.8333) and LAMMPS sets both once per system. Defaults per class come from benchmarks against
  measurements: OPLS-AA for the perfluoroalkanes; no other class has a benchmarked default yet.
- **Watch out:** Check the liquid density first: σ rises steeply with the density, and a force field that
  misses it cannot give σ (GAFF2: C6F14's density +10 %, its σ 2.6 times the measured one). A 1-ns bulk NPT is
  the cheap screen before a slab. Parameters fitted under different mixing rules do not combine, and for
  alkanes with perfluoroalkanes even the usual rules make the H-F attraction too strong, so such mixtures need
  a weaker cross term (Song, Rossky and Maroncelli); QuantaBench applies none yet ([OPLS-AA/PF
  (oplsaa-pf)](#oplsaa-pf)). Accuracy is molecule by molecule: the published validations and QuantaBench's own
  are in docs/FORCEFIELDS.md.
- **Cost:** Typing takes milliseconds in process for the OPLS-AA backends; OpenFF and GAFF2 add an AM1
  calculation per molecule for their AM1-BCC charges, in their own conda environment. The MD's cost is set by
  the atoms, the long-range treatment and the engine ([Long-range interactions: PME, LJ-PME, pppm/disp, cutoff
  + tail](#md-long-range)), not by the force field.
- **Dispersion:** The Lennard-Jones r⁻⁶ term is the dispersion. OPLS-AA was fitted with a cutoff and the
  homogeneous tail correction, which full long-range dispersion reproduces in a bulk liquid ([Long-range
  interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)).
- **Solvation:** Pure liquids today; water models and ion sets: [Water and ion models](#md-water-ions).
- **See also:** [OPLS-AA (oplsaa)](#oplsaa), [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [Long-range interactions:
  PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range), [Surface tension from MD: overview](#st-overview)
- **References:**
  - Caleman, van Maaren, Hong, Hub, Costa, van der Spoel. Force field benchmark of organic liquids: density,
    enthalpy of vaporization, heat capacities, surface tension, isothermal compressibility, volumetric
    expansion coefficient, and dielectric constant. J. Chem. Theory Comput. 8, 61-74 (2012).
    [doi:10.1021/ct200731v](https://doi.org/10.1021/ct200731v)
  - Song, Rossky, Maroncelli. Modeling alkane+perfluoroalkane interactions using all-atom potentials: failure
    of the usual combining rules. J. Chem. Phys. 119, 9145-9162 (2003).
    [doi:10.1063/1.1610435](https://doi.org/10.1063/1.1610435)
- **Also found as:** `md force fields`, `md force field`, `force field for md`, `force fields for md`,
  `list-ff`, `parameterization`, `force field rules`, `mixing rule`, `combining rule`, `1-4 scaling`

<a id="oplsaa"></a>

### OPLS-AA (oplsaa)

> OPLS-AA with Watkins and Jorgensen's perfluoroalkane types: alkanes, perfluoroalkanes, (fluoro)benzenes. The
> default.

OPLS-AA (optimized potentials for liquid simulations, all-atom) was fitted to conformational energies and to
the densities and heats of vaporization of organic liquids; Watkins and Jorgensen (W&J) added perfluoroalkane
types (opls\_961-965) with their own C-C-C-C torsion in 2001. QuantaBench's `oplsaa` types, in process:
alkanes (linear, branched, cyclic), perfluoroalkanes (linear, branched, cyclic, CF4 included), and benzene and
its fluorinated derivatives (a ring C-F takes GROMACS' type for its pattern: fluorobenzene's opls\_718/719,
the difluorobenzenes' 727/728 next to one ring F, hexafluorobenzene's 720/721 between two). Everything else,
semifluorinated chains included, is refused. Geometric mixing; 1-4 interactions scaled by 0.5, Lennard-Jones
and Coulomb alike. Every number is GROMACS' oplsaa.ff value with its line, checked against foyer's oplsaa.xml
(97 checks, no difference, 2026-11-28). Two deliberate differences follow GROMACS: W&J's perfluoro torsion is
applied to every C-C-C-C dihedral of four perfluoroalkyl carbons, and aromatic carbons keep GROMACS' improper
torsion.

- **Use for:** Alkanes, perfluoroalkanes and (fluoro)benzenes: the validated C6F14 model (σ +2 to +3 % against
  ThermoML).
- **Avoid for:** Molecules outside its types (it refuses them; the default then tries OPLS-AA/PF).
- **Good for:** Alkanes and perfluoroalkanes: the model QuantaBench validated. C6F14, QuantaBench measured:
  bulk density 1.667 g/cm³ against the measured 1.675 (−0.5 %), ΔHvap 31.7 against 31.4 kJ/mol (FF-1); σ 12.62
  ± 0.40 mN/m with converged pppm/disp (pilot A-fine, +3.2 % against ThermoML's 12.23 ± 0.14), 12.46 ± 0.23
  pooled over four LAMMPS runs (+1.9 %), 12.52 ± 0.39 with OpenMM's LJ-PME and double-precision samples (+2.4
  %). n-Hexane's density: −1.0 % (FF-1's method check). C7F16 to C9F20, the ring liquids and the box-size
  check, run with [OPLS-AA/PF](#oplsaa-pf) (the same model for the perfluoroalkanes): [Comparing with
  experiment, and what a reviewer asks](#st-vs-experiment).
- **Watch out:** The chains are too trans. Borodin, Smith and Bedrov found 7.2 % gauche dihedrals in liquid
  C6F14 with OPLS-AA, about half the 15-18 % their quantum-chemistry-based force field gives for C5F12-C7F16,
  while Raman bands of the longer liquid perfluoroalkanes (C9F20-C20F42) give 19-24 %. QuantaBench's slabs
  agree: 7.2 % (C6F14) down to 6.2 % (C9F20) of the C-C-C-C dihedrals with |φ| \< 120° (2026-11-29). That was
  one candidate for the chains' σ reading high ([OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf)), but a C8F18 slab with
  W&J's own F-C-C-F term (`--fccf-torsion wj2001`) did not bring σ down: 17.22 ± 1.05 mN/m, 1.1 ± 1.1 above
  seven runs with the default term, with a 0.85 % denser bulk. Long chains: OPLS-AA puts the melting point of
  long perfluoroalkanes too high (Tsige and Grest), so above about C10 expect crystallization in a slab at 25
  °C; up to C9 QuantaBench's slabs showed no ordering ([Building the slab](#st-slab-build)'s isotropy checks).
  GROMACS' table carries revisions made after 1996 (its H-C-C-H torsion is marked 'new 11/99'): these are the
  parameters GROMACS and foyer users run.
- **Cost:** Typing takes milliseconds (core install, no external program). OpenMM needs a CustomNonbondedForce
  table for geometric mixing, which its CPU platform evaluates without SIMD (a 3,000-atom C6F14 box: 0.3
  ns/day on one thread, against LAMMPS' 8.4); on a GPU it is fast. Without a GPU, run LAMMPS.
- **Dispersion:** Lennard-Jones 12-6, geometric mixing, fitted with a cutoff and the homogeneous tail; a slab
  needs full long-range dispersion or a 16 Å cutoff + tail ([Long-range dispersion and σ](#st-long-range)).
- **Solvation:** None set up yet. OPLS-AA's own ions (Åqvist's, typed by [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf))
  were fitted with TIP3P/SPC-type water ([Water and ion models](#md-water-ions)).
- **See also:** [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [MD force fields: which one, and the
  rules](#mdff-overview), [Comparing with experiment, and what a reviewer asks](#st-vs-experiment)
- **References:**
  - Jorgensen, Maxwell, Tirado-Rives. Development and testing of the OPLS all-atom force field on
    conformational energetics and properties of organic liquids. J. Am. Chem. Soc. 118, 11225-11236 (1996).
    [doi:10.1021/ja9621760](https://doi.org/10.1021/ja9621760)
  - Watkins, Jorgensen. Perfluoroalkanes: conformational analysis and liquid-state properties from ab initio
    and Monte Carlo calculations. J. Phys. Chem. A 105, 4118-4125 (2001).
    [doi:10.1021/jp004071w](https://doi.org/10.1021/jp004071w)
  - Borodin, Smith, Bedrov. A quantum chemistry based force field for perfluoroalkanes and
    poly(tetrafluoroethylene). J. Phys. Chem. B 106, 9912-9922 (2002).
    [doi:10.1021/jp026158i](https://doi.org/10.1021/jp026158i)
- **Also found as:** `opls-aa`, `opls`, `opls-aa w&j`, `watkins-jorgensen`, `watkins and jorgensen`, `w&j
  2001`, `perfluoroalkane force field`

<a id="oplsaa-pf"></a>

### OPLS-AA/PF (oplsaa-pf)

> OPLS-AA for fluorinated liquids from published group parameters: types what oplsaa refuses, or says why not.

QuantaBench's OPLS-AA for fluorinated liquids and PFAS (FF-1, `md.oplsaa_pf`): the same family, with [W&J's
perfluoroalkyl types](#oplsaa), extended with published, OPLS-AA-compatible groups: GROMACS' other fluorine
types (hexafluoro- and difluorobenzene, benzotrifluoride, monoalkyl fluorides, 2,2,2-trifluoroethanol),
Pádua's fluorocarbon/hydrocarbon junction torsions, Silva et al.'s 1H,1H-perfluoroalcohols, Black et al.'s
perfluoroethers and CL&P's sulfonate and trifluoroacetate heads, with Li⁺, Na⁺ and K⁺. It covers the
perfluoroalkanes (exactly `oplsaa`'s model: a test compares them term by term), semifluorinated chains,
benzene rings carrying H, F, CF3, CH3, CH2R or Br, monoalkyl fluorides, alcohols, TFE and the n:1
fluorotelomer alcohols, open-chain perfluoroethers, dialkyl ethers and hydrofluoroethers such as HFE-7000
(OPLS-AA's ether on one side of the O, Black et al.'s on the other: both give the O the same charge); the ions
are typed for films on water ([A film on water: surface tension and surface pressure](#md-water-film); the
liquid slab takes neutral molecules). Charges are never redistributed: each atom carries its type's published
charge, and they must add up to the molecule's formal charge, with one value derived by Silva et al.'s
published rule. Each molecule is labelled with its tier: `published` (it follows a published recipe),
`composed` (published groups that no paper combined) or `transferred` (one labelled transfer). The torsions
beside a perfluoroether's O come in two sets (`--ether-torsions`). `black2017` is Black et al.'s as published:
with all terms of the force field together these bonds have barriers of 9 to 13 kcal/mol, 3 to 5 in quantum
chemistry, so they do not turn at room temperature and a liquid keeps the conformers it was built with.
`refit2026` replaces five of them by a fit to relaxed scans (ωB97X-D3(BJ)/def2-TZVPP energies on GFN2-xTB
geometries); such a molecule is labelled `transferred`. Since 2026-12-28 the refit is the default for a
perfluoroether, which means carbon, fluorine and open-chain ether O and nothing else. Any other molecule keeps
the published set unless the option says otherwise: a hydrofluoroether, where the choice acts on the
perfluoroalkyl side, a chain with a -CF2CH2OH end, or one on an ionic head.

- **Use for:** The fluorinated liquids its published groups cover: perfluoroalkanes, semifluorinated chains,
  fluoroaromatics, alkyl fluorides, n:1 FTOHs, perfluoroethers.
- **Avoid for:** Esters, amides, acids, CHF2 groups and most other functional PFAS: no published groups (it
  refuses them).
- **Good for:** The default's fallback: without `--ff`, a molecule `oplsaa` refuses but `oplsaa-pf` types gets
  `oplsaa-pf`, with a NOTE, and the force field asked for, the one used and why go into README.txt,
  `liquid_setup.json`, `run.json` and `ff.params`; `--ff oplsaa` keeps the strict behaviour. Coverage: 32 of
  the 93 fluorinated σ liquids (29 `published`, 3 hydrofluoroethers `transferred`; `oplsaa`: 19) and, on
  2026-11-28, 384 of the 3,857 fluorinated molecules of the PFAS QSAR set (298 published, 66 composed, 20
  transferred; `oplsaa`: 75; both counts are with the published ether torsions). Accuracy, QuantaBench
  measured: bulk densities 0.5-2.5 % below the measured ones (C6F14 −0.5 %, C6F6 −1.9 %, 1-fluoroheptane −2.5
  %) and ΔHvap within 1 kJ/mol, but for the 3:1 FTOH's +5.6 (the recipe's own: Silva et al.'s MD has it too).
  σ against ThermoML reads high: in the default 40 Å box, with full long-range dispersion, C6F14 +2.4 %, C7F16
  +4.6 %, C8F18 +11.6 % and C9F20 +4.1 %, and the two ring liquids, perfluoromethylcyclohexane +13.5 % and
  hexafluorobenzene +8.3 %. Part of that is the box, not the force field: for C8F18, boxes up to four times
  the area extrapolate to +4.2 % for an infinitely wide surface ([Slab size and shape](#st-slab-size)); the
  other liquids have not had that check yet. The values with their error bars: [Comparing with experiment, and
  what a reviewer asks](#st-vs-experiment). The F-C-C-F torsion (`--fccf-torsion`, both OPLS-AA backends):
  `gromacs`, the default, is GROMACS' 1,2-difluoride term (V3 = 0), which the validated C6F14 pilots ran;
  `wj2001` is W&J's own (V3 = 0.25 kcal/mol). C6F14's bulk density: 1.668 ± 0.007 g/cm³ with the first, 1.687
  ± 0.006 with the second, 1.675 measured. In a C8F18 slab `wj2001` gave 17.22 ± 1.05 mN/m, 1.1 ± 1.1 above
  seven runs with `gromacs`, and a 0.85 % denser bulk: no improvement on the default.
- **Watch out:** What it refuses, and why: most functional PFAS have no published OPLS-AA group parameters
  (above all charges) for the carbon next to the group, and FF-1's rule is to use published parameters as
  published, never to guess a type or redistribute a charge. So it refuses, with the atom and the reason, CHF2
  and other partly fluorinated carbons, a CF2 next to an ester O, a C=O, an N or a sulfonamide, ring and aryl
  ethers and ethers with a CHF or CH2CF3 group at the O, perfluoroalkanoates longer than trifluoroacetate (the
  α-CF2 has no published type), chlorine, iodine, P and Si. In the PFAS set the most common first refusals are
  N (1,153 molecules), O in ethers, esters, carbonyls and acids (827), I (234), S outside a sulfonate (231)
  and Cl (212). A molecule it refuses can still be typed with [OPLS-AA/any (oplsaa-any)](#oplsaa-any), with
  stand-ins and a grade. No H-F cross term: semifluorinated molecules use plain geometric mixing, so their
  density and σ may come out high. GROMACS marks the monoalkyl fluoride types 'tentative'. Check a `composed`
  or `transferred` molecule's bulk density against a measured one before a slab.
- **Cost:** Typing takes milliseconds, in process (core install). A perfluoroether with the published torsions
  is written with `dihedral_style fourier` (they have phase angles), which both engines read.
- **Dispersion:** As [OPLS-AA (oplsaa)](#oplsaa): Lennard-Jones 12-6, geometric mixing; a slab needs full
  long-range dispersion ([Long-range dispersion and σ](#st-long-range)).
- **Solvation:** Li⁺, Na⁺, K⁺ (OPLS-AA's, from Åqvist) and the sulfonate and trifluoroacetate anions, for
  films on explicit water ([A film on water: surface tension and surface pressure](#md-water-film), [Water and
  ion models](#md-water-ions)).
- **See also:** [OPLS-AA (oplsaa)](#oplsaa), [MD force fields: which one, and the rules](#mdff-overview),
  [OpenFF Sage (openff)](#openff-sage), [Comparing with experiment, and what a reviewer
  asks](#st-vs-experiment)
- **References:**
  - Pádua. Torsion energy profiles and force fields derived from ab initio calculations for simulations of
    hydrocarbon-fluorocarbon diblocks and perfluoroalkylbromides. J. Phys. Chem. A 106, 10116-10123 (2002).
    [doi:10.1021/jp025732n](https://doi.org/10.1021/jp025732n)
  - Silva, Morgado, Haley, Trejos Montoya, McCabe, Martins, Filipe. Vapor pressure and liquid density of
    fluorinated alcohols: experimental, simulation and GC-SAFT-VR predictions. Fluid Phase Equilib. 425,
    297-304 (2016). [doi:10.1016/j.fluid.2016.06.011](https://doi.org/10.1016/j.fluid.2016.06.011)
  - Black, Silva, Klein, Iacovella, Morgado, Martins, Filipe, McCabe. Perfluoropolyethers: development of an
    all-atom force field for molecular simulations and validation with new experimental vapor pressures and
    liquid densities. J. Phys. Chem. B 121, 6588-6600 (2017).
    [doi:10.1021/acs.jpcb.7b00891](https://doi.org/10.1021/acs.jpcb.7b00891)
- **Also found as:** `opls-aa/pf`, `oplsaa/pf`, `opls-pf`, `ff-1`, `fccf-torsion`, `F-C-C-F torsion`,
  `ether-torsions`, `perfluoroether torsions`, `pfas force field`

<a id="oplsaa-any"></a>

### OPLS-AA/any (oplsaa-any)

> OPLS-AA for any organic molecule: published numbers where they exist, marked stand-ins elsewhere, and a
> grade.

Gives a molecule [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf) refuses a set of OPLS-AA parameters all the same
(FF-PIPE, `md.ff_any`). What `oplsaa-pf` types comes out identical. Otherwise each atom gets its published
OPLS-AA type (GROMACS' and foyer's tables, foyer's downloaded on first use, CL&P's alkylsulfate and
alkylsulfonate anions) or, where its group has none, the nearest one; a missing bond, angle or torsion is read
from the nearest classes, or taken from the whole table. Published charges are used when every atom has one
and they add up; if not, the charges of the whole molecule are computed: 0.65 times the CM5 charges xtb prints
for GFN1-xTB, a scale fitted to OPLS-AA's own charges on twelve liquids. The usual 1.2 belongs to CM5 from a
density functional calculation and makes xtb's far too large.

- **Use for:** A first model of a molecule OPLS-AA/PF refuses, and the start of a fit; films of alkyl sulfates
  and sulfonates.
- **Avoid for:** Results to rely on, unless the grade is "all published" and the liquid's density was checked.
- **Good for:** A first model of a molecule with an ester, a CHF2 end, a perfluoroamine N, chlorine and so on,
  and the start of a fit: `quantabench-cli ff build MOLECULE -o FOLDER` writes every parameter with its
  source, the torsions to fit, the most important first, and a file that takes the fitted values back. Films
  of dodecyl sulfate and other alkyl sulfates and sulfonates, all from published parameters.
- **Watch out:** Read the grade: all published, some fallbacks or mostly fallbacks. It is part of the force
  field's name in every report. No liquid has been run with fallback parameters yet, so density and heat of
  vaporization come first. Perfluoroalkyl charges come out about a quarter too large with the one scale. All
  published means that the numbers come from papers, not that they were tested together. Sodium may sit too
  close to a sulfate head, as in other OPLS-AA models of SDS. Silicon, boron and metals are refused. Never
  chosen automatically (docs/FORCEFIELDS.md).
- **Cost:** Typing takes milliseconds; the charges take one GFN1-xTB optimization, seconds to minutes. Without
  xtb it falls back to MMFF94 charges and says so.
- **Dispersion:** As [OPLS-AA (oplsaa)](#oplsaa): Lennard-Jones 12-6, geometric mixing; a slab needs full
  long-range dispersion ([Long-range dispersion and σ](#st-long-range)).
- **Solvation:** Neutral molecules in liquids; anions as films on explicit water ([A film on water: surface
  tension and surface pressure](#md-water-film)).
- **See also:** [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [MD force fields: which one, and the
  rules](#mdff-overview), [Which parameter, and which way: gradients and reweighting](#md-ff-fit)
- **References:**
  - Marenich, Jerome, Cramer, Truhlar. Charge Model 5: an extension of Hirshfeld population analysis for the
    accurate description of molecular interactions in gaseous and condensed phases. J. Chem. Theory Comput. 8,
    527-541 (2012). [doi:10.1021/ct200866d](https://doi.org/10.1021/ct200866d)
  - Dodda, Vilseck, Cutrona, Jorgensen. Evaluation of CM5 charges for nonaqueous condensed-phase modeling. J.
    Chem. Theory Comput. 11, 4273-4282 (2015).
    [doi:10.1021/acs.jctc.5b00414](https://doi.org/10.1021/acs.jctc.5b00414)
  - Canongia Lopes, Pádua, Shimizu. Molecular force field for ionic liquids IV: trialkylimidazolium and
    alkoxycarbonyl-imidazolium cations; alkylsulfonate and alkylsulfate anions. J. Phys. Chem. B 112,
    5039-5046 (2008). [doi:10.1021/jp800281e](https://doi.org/10.1021/jp800281e)
- **Also found as:** `opls-aa/any`, `ff build`, `ff report`, `ff-charges`, `fallback parameters`, `cm5`,
  `ff-pipe`

<a id="ligpargen"></a>

### LigParGen's OPLS-AA, for comparison (ligpargen-cm1a-lbcc)

> OPLS-AA as LigParGen (BOSS) types it, with 1.14\*CM1A-LBCC charges: LigParGen's values for comparison.

LigParGen is the Jorgensen group's OPLS-AA parameter generator: BOSS assigns OPLS-AA atom types, Lennard-Jones
and bonded terms to an organic molecule, and the charges are 1.14\*CM1A-LBCC, AM1 CM1A charges scaled by 1.14
with localized bond-charge corrections. LigParGen 3 is a desktop app with a command line, so it runs on this
computer and the molecule never leaves it. `--ff ligpargen-cm1a-lbcc` runs the user's own copy once per
molecule, reads its LAMMPS file, maps its atoms onto QuantaBench's molecule by matching the bond graph (never
by atom number) and caches its files, unedited, by InChIKey, with LigParGen's version and the charge model.
Geometric mixing, 1-4 scaling 0.5/0.5, like [OPLS-AA (oplsaa)](#oplsaa). README.txt, `ff.params`,
`liquid_setup.json` and `run.json` record LigParGen's and BOSS's versions, the charge model, when the
parameters were made and LigParGen's own header line.

- **Use for:** Comparing LigParGen's OPLS-AA parameters and charges with another force field's for the same
  neutral molecule.
- **Avoid for:** Results to rely on before the liquid's density or heat of vaporization was checked; ions.
- **Good for:** Setting LigParGen's parameters and charges beside [OPLS-AA (oplsaa)](#oplsaa), [OPLS-AA/PF
  (oplsaa-pf)](#oplsaa-pf) or [OPLS-AA/any (oplsaa-any)](#oplsaa-any) for the same molecule. It is there for
  anyone who wants it and never chosen automatically.
- **Watch out:** These are LigParGen's output, not values validated for fluorinated liquids. Compute the
  density or the heat of vaporization of the liquid and compare it with a measured value before relying on
  them (`md bulk-liquid`). It is not OPLS-AA/PF with other charges: BOSS's generic fluorine (σ 2.90 Å, ε 0.060
  kcal/mol) replaces Watkins and Jorgensen's, and torsions fitted to one group become generic ones. `--ff
  ligpargen-cm1a-lbcc-wjlj` puts Watkins and Jorgensen's Lennard-Jones on the perfluoroalkyl carbons and
  fluorines (OPLS-AA/PF's rules pick the atoms) and keeps the rest: a mix made here, not LigParGen's output,
  and no more validated; cite Watkins and Jorgensen 2001 with it too (the run's README.txt has it, and
  [OPLS-AA (oplsaa)](#oplsaa) below). Atoms that are equivalent by symmetry can have slightly different
  charges, for example in the two halves of a chain; QuantaBench keeps them as LigParGen gives them unless
  `--ligpargen-charges symmetric` averages each symmetry class (the net charge stays). Neutral molecules only:
  LigParGen offers plain CM1A for ions, and a pure liquid of ions is refused anyway. Cite the four papers
  below with any result.
- **Cost:** A few seconds per molecule; a cached molecule types in under a second. It needs LigParGen 3 from
  the Jorgensen group, whose terms apply to the program and to what it writes; QuantaBench finds its command
  inside the app on Windows and macOS.
- **Dispersion:** As [OPLS-AA (oplsaa)](#oplsaa): Lennard-Jones 12-6, geometric mixing; a slab needs full
  long-range dispersion ([Long-range dispersion and σ](#st-long-range)).
- **Solvation:** Neutral molecules in liquids and in or on explicit water ([Water and ion
  models](#md-water-ions)); ions are refused.
- **See also:** [OPLS-AA/any (oplsaa-any)](#oplsaa-any), [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [MD force
  fields: which one, and the rules](#mdff-overview), [OPLS-AA (oplsaa)](#oplsaa)
- **References:**
  - Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen. LigParGen web server: an automatic OPLS-AA parameter
    generator for organic ligands. Nucleic Acids Res. 45, W331-W336 (2017).
    [doi:10.1093/nar/gkx312](https://doi.org/10.1093/nar/gkx312)
  - Dodda, Vilseck, Tirado-Rives, Jorgensen. 1.14\*CM1A-LBCC: localized bond-charge corrected CM1A charges for
    condensed-phase simulations. J. Phys. Chem. B 121, 3864-3870 (2017).
    [doi:10.1021/acs.jpcb.7b00272](https://doi.org/10.1021/acs.jpcb.7b00272)
  - Jorgensen, Tirado-Rives. Molecular modeling of organic and biomolecular systems using BOSS and MCPRO. J.
    Comput. Chem. 26, 1689-1700 (2005). [doi:10.1002/jcc.20297](https://doi.org/10.1002/jcc.20297)
  - Jorgensen, Maxwell, Tirado-Rives. Development and testing of the OPLS all-atom force field on
    conformational energetics and properties of organic liquids. J. Am. Chem. Soc. 118, 11225-11236 (1996).
    [doi:10.1021/ja9621760](https://doi.org/10.1021/ja9621760)
- **Also found as:** `ligpargen-cm1a-lbcc`, `lpg`, `cm1a-lbcc`, `1.14*cm1a-lbcc`, `ff-2`, `ligpargen 3`,
  `ligpargen-cm1a-lbcc-wjlj`

<a id="openff-sage"></a>

### OpenFF Sage (openff)

> Open Force Field's Sage 2.3.0 with AM1-BCC charges: organic molecules Sage covers; a cross-check, not
> benchmarked here.

Sage (OpenFF 2.x) is a small-molecule force field for drug-like molecules that assigns parameters by
substructure patterns (direct chemical perception) instead of atom types; its valence terms were fitted to
quantum-chemical data and its Lennard-Jones terms to condensed-phase mixture data. `--ff openff` uses
`openff-2.3.0.offxml` (`--offxml` for another), Lorentz-Berthelot mixing and 1-4 scaling 0.5 (Lennard-Jones) /
0.8333 (Coulomb). The charges are AM1-BCC: AM1 population charges (AmberTools' sqm, through the OpenFF
toolkit) plus bond-charge corrections fitted to reproduce HF/6-31G\* electrostatic potentials, computed on
QuantaBench's one conformer (ETKDGv3 + MMFF94s). NAGL, OpenFF's graph-network model of AM1-BCC charges
(independent of the conformer), is planned for the parameterization builder and is not in QuantaBench yet.
OpenFF Interchange writes the parameters; QuantaBench reads them and writes its own inputs.

- **Use for:** A cross-check on molecules the OPLS-AA backends refuse, marked as not benchmarked.
- **Avoid for:** Fluorocarbon densities and σ until a bulk-density check says otherwise.
- **Good for:** A cross-check of a molecule the OPLS-AA backends refuse, or of an OPLS-AA result, with a force
  field fitted by other means. The Simulate workspace's design offers it for the classes that have no
  benchmark yet, marked 'not benchmarked' (docs/SIMULATE\_DESIGN.md §9.1).
- **Watch out:** No benchmark of Sage on fluorocarbon densities or σ was found, and QuantaBench has not run
  one: the C6F14 pilot folder is written but never ran, and its 1-ns bulk density is the first check. AM1-BCC
  charges from one conformer can differ a little from a multi-conformer (ELF10) set. It needs AmberTools and
  the OpenFF toolkit from conda-forge, which have no native Windows build: write the folder in WSL, Linux or
  macOS; it then runs anywhere.
- **Cost:** An AM1 calculation per molecule when the folder is written, in the conda environment (`qbmd`,
  docs/ENGINES.md). Lorentz-Berthelot is OpenMM's native mixing, so OpenMM needs no mixing table for it.
- **Dispersion:** Lennard-Jones 12-6, Lorentz-Berthelot mixing; with pppm/disp the part beyond the cutoff is
  mixed geometrically (`kspace_modify mix/disp geom`), an approximation ([Long-range interactions: PME,
  LJ-PME, pppm/disp, cutoff + tail](#md-long-range)).
- **Solvation:** None set up yet ([Water and ion models](#md-water-ions)).
- **See also:** [GAFF2 (gaff2)](#gaff2), [MD force fields: which one, and the rules](#mdff-overview),
  [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf)
- **References:**
  - Boothroyd et al. Development and benchmarking of Open Force Field 2.0.0: the Sage small molecule force
    field. J. Chem. Theory Comput. 19, 3251-3275 (2023).
    [doi:10.1021/acs.jctc.3c00039](https://doi.org/10.1021/acs.jctc.3c00039)
  - Jakalian, Jack, Bayly. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II.
    Parameterization and validation. J. Comput. Chem. 23, 1623-1641 (2002).
    [doi:10.1002/jcc.10128](https://doi.org/10.1002/jcc.10128)
- **Also found as:** `openff`, `sage`, `open force field`, `openff sage 2.3.0`, `am1-bcc`, `nagl`, `offxml`

<a id="gaff2"></a>

### GAFF2 (gaff2)

> The general AMBER force field 2 with AM1-BCC charges: any organic molecule; out for perfluorinated chains.

GAFF is AMBER's general force field for organic molecules: atom types and parameters for almost any organic
molecule, with missing bonded terms estimated by parmchk2; GAFF2 is its revision in AmberTools. `--ff gaff2`
types the molecule with antechamber (AM1-BCC charges from sqm, as for [OpenFF](#openff-sage)), parmchk2 and
tleap, reads the result with ParmEd and writes QuantaBench's own inputs. Lorentz-Berthelot mixing, 1-4 scaling
0.5 (Lennard-Jones) / 0.8333 (Coulomb).

- **Use for:** A cross-check for general organic liquids.
- **Avoid for:** Perfluorinated chains: C6F14's density +10 % and σ 2.6 times the measured (pilot).
- **Good for:** A cross-check for organic molecules with a second, independently fitted force field.
- **Watch out:** Out for perfluorinated chains unless refitted: in QuantaBench's C6F14 pilot (2026-11-21) its
  bulk density was 1.836 g/cm³ against the measured 1.675 (+10 %) and its slab σ 32.18 ± 2.11 mN/m, 2.6 times
  the measured 12.23. Träg and Zahn refitted GAFF2's torsions for fluorinated alkanes and tested them on
  fluorinated monolayers, not on liquid densities; `--overrides FILE.json` replaces Lennard-Jones parameters,
  charges and torsions (and records the source), so it can carry such a refit once its numbers are taken from
  the paper. Any refit needs the bulk-density check before a slab. Rounded antechamber charges (±0.002 e on
  C6F14) are spread evenly so that the molecule is exactly neutral, with a note.
- **Cost:** As [OpenFF Sage (openff)](#openff-sage): an AM1 calculation per molecule when the folder is
  written, in the conda environment with AmberTools (no native Windows build).
- **Dispersion:** Lennard-Jones 12-6, Lorentz-Berthelot mixing; with pppm/disp the k-space part is mixed
  geometrically (`kspace_modify mix/disp geom`).
- **Solvation:** None set up yet ([Water and ion models](#md-water-ions)).
- **See also:** [OpenFF Sage (openff)](#openff-sage), [MD force fields: which one, and the
  rules](#mdff-overview), [OPLS-AA (oplsaa)](#oplsaa)
- **References:**
  - Wang, Wolf, Caldwell, Kollman, Case. Development and testing of a general amber force field. J. Comput.
    Chem. 25, 1157-1174 (2004). [doi:10.1002/jcc.20035](https://doi.org/10.1002/jcc.20035)
  - Jakalian, Jack, Bayly. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II.
    Parameterization and validation. J. Comput. Chem. 23, 1623-1641 (2002).
    [doi:10.1002/jcc.10128](https://doi.org/10.1002/jcc.10128)
  - Träg, Zahn. Improved GAFF2 parameters for fluorinated alkanes and mixed hydro- and fluorocarbons. J. Mol.
    Model. 25, 39 (2019). [doi:10.1007/s00894-018-3911-5](https://doi.org/10.1007/s00894-018-3911-5)
- **Also found as:** `gaff`, `general amber force field`, `antechamber`, `trag-zahn`

<a id="md-ff-fit"></a>

### Which parameter, and which way: gradients and reweighting

> One liquid run with saved frames tells how its density and heat of vaporization change with each parameter.

The frames of a run at one set of parameters also say what a slightly different set would give. The energy of
each frame is a sum of simple terms in the parameters (4εσ¹²/r¹² − 4εσ⁶/r⁶, products of charges, the torsions'
cosines), so QuantaBench keeps those sums once and has the energy at any parameters from then on. The change
of an average with a parameter λ is d⟨A⟩/dλ = ⟨∂A/∂λ⟩ − (⟨A ∂U/∂λ⟩ − ⟨A⟩⟨∂U/∂λ⟩)/kT. For a finite change each
frame is weighted by exp(−ΔU/kT).

- **Good for:** When a force field misses a liquid's density or heat of vaporization: which parameter moves
  which property, and how far it would have to go. `md bulk-liquid --frames-ps 5`, then `md ff-gradients`, `md
  ff-reweight` and `md ff-step`, which proposes one change shared by several liquids and writes the overrides
  of the next runs.
- **Watch out:** The gradients are straight lines at the run's own parameters. Reweighting is exact in
  principle, but the weights gather on a few frames once the change is more than a percent or two; the report
  counts the effective frames and says when they are too few. Two properties cannot settle ten parameters:
  `ff-step` holds each one back by a prior width and shows how much of its value the data decided. Fit to
  several liquids, keep some out, and check with new runs.
- **Cost:** The frames' sums take about a second per frame and core, once; every question after that takes
  seconds.
- **Dispersion:** Lennard-Jones ε and σ, charges moved along bonds, OPLS and Fourier torsions; density and
  heat of vaporization only.
- **Solvation:** Bulk liquids of one molecule, run on OpenMM. Not the surface tension yet: its change with the
  parameters takes the slab's own long-range forces.
- **See also:** [The force field all the runs point to: a surrogate of the simulations](#md-ff-surrogate),
  [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [Ensembles: NVE, NVT, NPT](#md-ensembles), [Block averaging and
  statistical inefficiency](#md-block-averaging)
- **References:**
  - Wang, Martinez, Pande. Building force fields: an automatic, systematic, and reproducible approach. J.
    Phys. Chem. Lett. 5, 1885-1891 (2014). [doi:10.1021/jz500737m](https://doi.org/10.1021/jz500737m)
  - Zwanzig. High-temperature equation of state by a perturbation method. I. Nonpolar gases. J. Chem. Phys.
    22, 1420-1426 (1954). [doi:10.1063/1.1740409](https://doi.org/10.1063/1.1740409)
- **Also found as:** `force field fitting`, `reweighting`, `sensitivity`, `gradients`, `refit`

<a id="md-ff-surrogate"></a>

### The force field all the runs point to: a surrogate of the simulations

> Learns density and heat of vaporization as functions of the parameters from every run, then fits them.

After a few rounds of a refit there are runs at many points of the parameters' space. A Gaussian process for
each liquid and property takes them all: a straight line plus a smooth deviation, with an error that grows
away from the runs. The runs' gradients ([Which parameter, and which way: gradients and
reweighting](#md-ff-fit)) go in beside their values, so that a run with saved frames counts for as many as
there are parameters. In this cheap copy of the simulations the search for the best parameters takes seconds:
the smallest expected misfit to the measured values, over all the liquids at once, held to the force field by
the same prior widths as `ff-step`.

- **Good for:** From the second round of a refit on, and for a scan of arms that has been run already: `md
  ff-surrogate` with every folder, whatever its overrides, those that missed included. It finds the parameters
  that differ among them by itself, writes the overrides of the best set and with `--next 3` of two more that
  could still turn out better.
- **Watch out:** Every run is predicted from the others first. When they come back further off than twice the
  fit's tolerance, the report says not to use the result. Between the runs and a little beyond the surrogate
  is good; the best set is a prediction until it has been run, and until a liquid that was left out has been
  tried. With as many parameters as measured values the prior decides part of the answer, which shows in the ±
  of each parameter.
- **Cost:** Seconds, once the frames' sums are there ([Which parameter, and which way: gradients and
  reweighting](#md-ff-fit)).
- **Dispersion:** As [Which parameter, and which way: gradients and reweighting](#md-ff-fit): Lennard-Jones ε
  and σ, charges moved along bonds, torsions; density and heat of vaporization.
- **Solvation:** Bulk liquids of one molecule. All the runs should share the cutoff and the long-range
  treatment; the report says when they do not.
- **See also:** [Which parameter, and which way: gradients and reweighting](#md-ff-fit), [OPLS-AA/PF
  (oplsaa-pf)](#oplsaa-pf)
- **References:**
  - Befort, DeFever, Tow, Dowling, Maginn. Machine learning directed optimization of classical molecular
    modeling force fields. J. Chem. Inf. Model. 61, 4400-4414 (2021).
    [doi:10.1021/acs.jcim.1c00448](https://doi.org/10.1021/acs.jcim.1c00448)
  - Carlozo, Wang, Dowling, Maginn. Development of accurate transferable hydrofluorocarbon refrigerant force
    fields using a machine learning and optimization approach. Digital Discovery 5, 1650-1674 (2026).
    [doi:10.1039/d5dd00537j](https://doi.org/10.1039/d5dd00537j)
  - Wang, Martinez, Pande. Building force fields: an automatic, systematic, and reproducible approach. J.
    Phys. Chem. Lett. 5, 1885-1891 (2014). [doi:10.1021/jz500737m](https://doi.org/10.1021/jz500737m)
- **Also found as:** `surrogate`, `gaussian process`, `force field optimization`, `ff-surrogate`

<a id="md-rigid-uff"></a>

### UFF, rigid (the steered pull)

> The steered pull's model: a rigid molecule with UFF Lennard-Jones terms and pipeline charges, on frozen
> graphite.

`md smd` and the Surface builder pull a molecule off a graphite slab without a bonded force field. Each
adsorbate molecule is one rigid body (`fix rigid/small`) with its geometry and atomic charges from the
pipeline (xTB or AIMNet2), so it needs no bonds, angles or torsions. Its atoms have [UFF](#uff)'s
Lennard-Jones terms, one pair per element (ε = D and σ = x/2^(1/6) from Rappé et al.'s table); graphite carbon
has AMBER's aromatic carbon (σ 3.40 Å, ε 0.086 kcal/mol) or Steele's (ε 0.0556 kcal/mol); geometric mixing;
counter-ions have Joung and Cheatham's parameters ([Water and ion models](#md-water-ions)); Coulomb is PPPM
with Yeh and Berkowitz's slab correction. The surface is frozen and not polarizable, and there is no solvent.

- **Use for:** Ranking adsorbates on graphite and checking a pull set-up.
- **Avoid for:** Adsorption free energies in water; conformational changes on the surface.
- **Good for:** Ranking adsorbates on graphite and checking a pull set-up: the work and peak force of each
  pull, by a spring of 10 kcal/mol/Å² whose end moves away from the surface at 10 m/s.
- **Watch out:** It gives a gas-phase detachment work, not an adsorption free energy in water: no water (the
  head group's solvation and the surface's dewetting are missing), no image charges in the conducting
  graphite, and no change of the molecule's conformation on the surface. One pull at a finite speed gives W ≥
  ΔF; a free energy needs many pulls or umbrella sampling ([Pressure tensor, steered pull or
  test-area](#st-other-routes)). The graphite choice changes the carbon-adsorbate attraction by about 24 %
  (√(0.086/0.0556) under geometric mixing): report which one was used.
- **Cost:** Seconds to write; the pull is short (15 Å at 10 m/s is 150 ps, after 50 ps of equilibration), and
  LAMMPS' GPU package can run it.
- **Dispersion:** Lennard-Jones 12-6 cut at 12 Å, geometric mixing (UFF's own rule).
- **Solvation:** None: vacuum.
- **See also:** [UFF](#uff), [Pressure tensor, steered pull or test-area](#st-other-routes), [Water and ion
  models](#md-water-ions)
- **References:**
  - Rappé, Casewit, Colwell, Goddard, Skiff. UFF, a full periodic table force field for molecular mechanics
    and molecular dynamics simulations. J. Am. Chem. Soc. 114, 10024-10035 (1992).
    [doi:10.1021/ja00051a040](https://doi.org/10.1021/ja00051a040)
  - Steele. The physical interaction of gases with crystalline solids. Surf. Sci. 36, 317-352 (1973).
    [doi:10.1016/0039-6028(73)90264-1](https://doi.org/10.1016/0039-6028%2873%2990264-1)
- **Also found as:** `rigid uff`, `uff rigid`, `smd model`, `steered pull model`, `md smd`, `graphite lj`,
  `surface builder model`

<a id="md-water-ions"></a>

### Water and ion models

> Rigid TIP4P/2005 (default), OPC, SPC/E and TIP3P, with OPLS-AA's Li⁺, Na⁺ and K⁺, for films on water.

Four published rigid water models: TIP4P/2005 and OPC, which put the negative charge on a massless site inside
the H-O-H angle, and SPC/E and TIP3P, which put it on the oxygen. Only the oxygen has a Lennard-Jones term.
The counter-ions of a film are OPLS-AA's Li⁺, Na⁺ and K⁺ (Åqvist's, opls\_406-408, typed by [OPLS-AA/PF
(oplsaa-pf)](#oplsaa-pf)). The steered pull runs in vacuum and takes Joung and Cheatham's Lennard-Jones terms
for its counter-ions, because UFF's neutral-atom terms are far too soft for a bare ion.

- **Good for:** [Films on water](#md-water-film) (`md water-slab --water`). TIP4P/2005 is the default because
  its surface tension is close to the measured one, and OPC's is slightly above it.
- **Watch out:** TIP3P's surface tension is about 20 mN/m too low and SPC/E's about 10, so a film on them is
  out of balance: holes open where a real film is whole. Ion parameters are fitted against one water model,
  and Åqvist's come from the time of TIP3P and SPC: with another water the ions' hydration and pairing shift.
  Compare two waters when the ions matter.
- **Cost:** Water multiplies the atoms: 2,700 molecules, a 50 Å layer of 40 x 40 Å, are 8,000 atoms in a
  three-site model and 10,700 with the fourth site.
- **Dispersion:** Ion and water Lennard-Jones terms mix with the solute's by the solute's force field's rule
  ([MD force fields: which one, and the rules](#mdff-overview)).
- **Solvation:** This entry. Implicit solvent in the conformer pipeline: [Implicit solvation](#solvation).
- **See also:** [A film on water: surface tension and surface pressure](#md-water-film), [UFF, rigid (the
  steered pull)](#md-rigid-uff), [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf), [MD force fields: which one, and the
  rules](#mdff-overview)
- **References:**
  - Abascal, Vega. A general purpose model for the condensed phases of water: TIP4P/2005. J. Chem. Phys. 123,
    234505 (2005). [doi:10.1063/1.2121687](https://doi.org/10.1063/1.2121687)
  - Tempra, Ollila, Javanainen. Accurate simulations of lipid monolayers require a water model with correct
    surface tension. J. Chem. Theory Comput. 18, 1862-1869 (2022).
    [doi:10.1021/acs.jctc.1c00951](https://doi.org/10.1021/acs.jctc.1c00951)
  - Åqvist. Ion-water interaction potentials derived from free energy perturbation simulations. J. Phys. Chem.
    94, 8021-8024 (1990). [doi:10.1021/j100384a009](https://doi.org/10.1021/j100384a009)
- **Also found as:** `water model`, `water models`, `ion model`, `ion parameters`, `tip3p`, `tip4p/2005`,
  `spc/e`, `opc`, `joung-cheatham`, `counter-ions`

## MD basics

<a id="md-ensembles"></a>

### Ensembles: NVE, NVT, NPT

> What a run holds fixed: NVE (the energy), NVT (the temperature: a thermostat) or NPT (and the pressure: a
> barostat).

An ensemble is the set of conditions a simulation samples, named after what stays fixed. NVE (the
microcanonical ensemble) integrates Newton's equations alone: the number of atoms N, the volume V and the
total energy E stay constant, and the temperature fluctuates. NVT (canonical) adds a
[thermostat](#md-thermostats) that holds the temperature on average. NPT (isothermal-isobaric) adds a barostat
that lets the box change size so that the pressure averages to its target, and the box settles at the force
field's own density. For a large system the averages of static properties agree between the ensembles; their
fluctuations, and what fluctuation formulas give (heat capacity, compressibility), do not.

- **Good for:** NPT for densities, and to bring a liquid to the force field's own density; NVT at that volume
  for what is measured at a fixed shape, such as a slab's σ; NVE to check the integration (a drifting total
  energy means the [time step](#md-timestep) is too long) or for dynamics without a thermostat's friction.
  QuantaBench's liquid slab: a 10-ps NVT warm-up at half the time step, 1 ns of NPT at 298.15 K and 1 atm
  (isotropic: the box keeps its shape), then the slab at constant volume (NVT), 2 ns of settling and 10 ns of
  production. The steered pull: NVT (Langevin) throughout.
- **Watch out:** A slab is never barostatted: an isotropic barostat would squeeze out the vacuum, and an
  anisotropic one changes the area σ is measured over; across the surfaces the pressure is only the vapour's.
  The slab takes its volume and area from the bulk NPT, so an NPT that is too short carries its density error
  into the slab (the report checks the slab's middle against the bulk density). An NPT density is only as good
  as the run: FF-1's 0.25-ns checks read each density to about ±1 %, their standard errors (0.2-0.4 %) being
  lower bounds.
- **Cost:** The thermostat and barostat cost little next to the forces; a Monte Carlo barostat move costs one
  energy evaluation (OpenMM, every 25 steps here).
- **Dispersion:** A cutoff run's NPT needs the homogeneous tail correction, or its density comes out low;
  QuantaBench adds it in the bulk NPT of cutoff folders ([Long-range interactions: PME, LJ-PME, pppm/disp,
  cutoff + tail](#md-long-range)).
- **Solvation:** Not applicable.
- **See also:** [Thermostats and barostats: Nosé-Hoover, Langevin, Monte Carlo](#md-thermostats),
  [Equilibration: what it is and how long](#md-equilibration), [Building the slab](#st-slab-build)
- **References:**
  - Thompson et al. LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic,
    meso, and continuum scales. Comput. Phys. Commun. 271, 108171 (2022).
    [doi:10.1016/j.cpc.2021.108171](https://doi.org/10.1016/j.cpc.2021.108171)
  - Eastman et al. OpenMM 8: molecular dynamics simulation with machine learning potentials. J. Phys. Chem. B
    128, 109-116 (2024). [doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)
- **Also found as:** `ensemble`, `ensembles`, `nve`, `nvt`, `npt`, `microcanonical`, `canonical ensemble`,
  `isothermal-isobaric`

<a id="md-thermostats"></a>

### Thermostats and barostats: Nosé-Hoover, Langevin, Monte Carlo

> LAMMPS: Nosé-Hoover chains (Tdamp 100 fs, Pdamp 1 ps); OpenMM: Langevin at 1/ps and a Monte Carlo barostat.

A thermostat adds or removes kinetic energy so that the temperature averages to its target and the run samples
the canonical ensemble. Nosé-Hoover is deterministic: an extra degree of freedom with its own inertia
exchanges energy with the atoms; LAMMPS chains three of them (`fix nvt`, `fix npt`), and the damping time
Tdamp sets how fast they respond. A Langevin thermostat adds a friction and a matching random force to every
atom: stochastic, and ergodic even for few or weakly coupled degrees of freedom. A barostat does the same for
the pressure: LAMMPS' Nosé-Hoover barostat (Martyna, Tobias and Klein's equations, damping time Pdamp) gives
the box its own equation of motion; OpenMM's Monte Carlo barostat tries a random change of the volume every
few steps and accepts or rejects it by the Metropolis rule.

- **Good for:** QuantaBench's defaults. LAMMPS liquid slabs: Nosé-Hoover with Tdamp 100 fs (50 fs in the
  warm-up) and Pdamp 1000 fs, about the 100 and 1000 time steps LAMMPS' manual suggests, isotropic, with `fix
  momentum` every 1000 steps against drift. OpenMM: the LangevinMiddleIntegrator with a friction of 1/ps
  (20/ps in the warm-up and a lattice start's compression, which turn strain into heat), the Monte Carlo
  barostat every 25 steps, isotropic, and the centre-of-mass motion removed every 1000 steps: the same
  ensembles as LAMMPS, other dynamics. The steered pull: Langevin on rigid bodies (100 fs; 10 fs in the soft
  start), because one rigid body has 6 degrees of freedom, too few for a deterministic thermostat to be
  ergodic.
- **Watch out:** Nosé-Hoover is not ergodic for few or non-interacting degrees of freedom: FF-1's gas-phase
  energies came out wrong with 64 non-interacting molecules under one Nosé-Hoover thermostat and right under
  Langevin (docs/FORCEFIELDS.md). Langevin friction slows the dynamics (diffusion, viscosity) but leaves
  static averages such as the density and σ alone: measure transport with a weak friction or in NVE. A
  thermostat on a pulled body adds a drag work of about M·v·d/τ, which is why the pull weakens it to 1000 fs.
  No weak-coupling (Berendsen) thermostat or barostat is used: it does not sample the canonical ensemble.
- **Cost:** Negligible next to the forces; a Monte Carlo barostat move costs one energy evaluation.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Ensembles: NVE, NVT, NPT](#md-ensembles), [Time step and constraints](#md-timestep), [UFF,
  rigid (the steered pull)](#md-rigid-uff)
- **References:**
  - Hoover. Canonical dynamics: equilibrium phase-space distributions. Phys. Rev. A 31, 1695-1697 (1985).
    [doi:10.1103/PhysRevA.31.1695](https://doi.org/10.1103/PhysRevA.31.1695)
  - Martyna, Tobias, Klein. Constant pressure molecular dynamics algorithms. J. Chem. Phys. 101, 4177-4189
    (1994). [doi:10.1063/1.467468](https://doi.org/10.1063/1.467468)
  - Åqvist, Wennerström, Nervall, Bjelic, Brandsdal. Molecular dynamics simulations of water and biomolecules
    with a Monte Carlo constant pressure algorithm. Chem. Phys. Lett. 384, 288-294 (2004).
    [doi:10.1016/j.cplett.2003.12.039](https://doi.org/10.1016/j.cplett.2003.12.039)
- **Also found as:** `thermostat`, `barostat`, `nose-hoover`, `nosé-hoover`, `langevin`, `langevin
  thermostat`, `monte carlo barostat`, `tdamp`, `pdamp`, `friction`, `berendsen`

<a id="md-timestep"></a>

### Time step and constraints

> 1 fs with every bond flexible (no SHAKE), 0.5 fs while warming up: the step must resolve the fastest
> vibration.

MD moves the atoms in steps of Δt (velocity Verlet in LAMMPS, a Langevin 'middle' scheme in OpenMM). The step
must be a small fraction of the fastest motion, the bond stretches: a C-H stretch near 3000 cm⁻¹ has a period
of about 11 fs, a C-F stretch near 1100 cm⁻¹ about 30 fs, and about a tenth of the shortest period, 1 fs, is
the usual step for a flexible all-atom model. Constraints hold chosen bonds (usually those to hydrogen) at
fixed lengths, solved at every step (SHAKE, RATTLE; SETTLE for rigid water); with them, and sometimes with
mass moved from heavy atoms onto their hydrogens, steps of 2-4 fs work, but the model is no longer the
flexible one.

- **Good for:** QuantaBench's defaults: 1 fs for the liquid slab's NPT, settling and production, with no
  constraints (`timestep` in `liquid_setup.json`; the validated pilots' setting); half of it, 0.5 fs, for the
  10-ps warm-up after the minimization, when a packed box still has strained contacts; the steered pull at 0.5
  fs in its soft start, then 1 fs with each adsorbate a rigid body, a constraint of its own that needs no
  bonded terms.
- **Watch out:** Constraints would change what was validated: σ's virial is dominated by the bonds' vibrations
  (several mN/m per sample), and fixed bond lengths change it; QuantaBench has no constraint option for liquid
  slabs. A perfluorocarbon has no hydrogen, so its fastest motion is the slower C-F stretch (a period of 30.8
  fs: 15.4 steps at 2 fs), and 2 fs was tested on two such liquids: four C8F18 slabs at 2 fs gave 16.02 ± 0.34
  mN/m against 16.15 ± 0.28 from seven at 1 fs, with bulk densities of 1.7545-1.7598 g/cm³ against 1.7557, and
  a C6F14 slab 12.84 ± 0.46 against 12.52 ± 0.39. So for these hydrogen-free liquids 2 fs gives the same σ; 1
  fs stays the default, and `md liquid-slab` has no time-step option yet (the `liquid-slab-2fs` template,
  Simulate and campaigns give 2 fs). With free C-H bonds 2 fs is too long: the pre-flight check counts the
  steps per period of the fastest free bond and refuses fewer than 7 (a free C-H bond at 2 fs gets 5.7), warns
  below 9 and notes 9-10. A step that is too long shows as a drifting total energy in NVE, heat the thermostat
  has to keep removing, or a run that stops with lost or out-of-range atoms.
- **Cost:** A run costs its number of steps: the slab's 13 ns at 1 fs are 13 million steps. Doubling the step
  halves the cost of the dynamics but not of what is sampled per fs (double-precision σ samples, the test
  area): a whole C8F18 run was 1.19 times faster at 2 fs on a Radeon RX 9060 XT with both, and 1.62 times on
  an Apple M3 Max without either. Multiple time stepping goes one step further: the cheap bonded forces every
  step and the expensive nonbonded ones every second step. On OpenMM a slab of a molecule without hydrogen at
  2 fs uses it by default (4/2 fs; `--mts off` turns it off). Against plain 2 fs it gave the same σ within the
  errors on C8F18 (+0.33 ± 0.60 mN/m), perfluorodecalin (−1.7 ± 1.8) and perfluorodibutyl ether (−0.4 ± 1.2),
  and the same density within 0.04 % on the last two. Pairs of runs like these cannot show a shift of σ under
  about 2 mN/m; the density is the sharp check. A plain 3 fs step read σ about 5 % low and is not offered.
- **Dispersion:** Not applicable.
- **Solvation:** Rigid water models (TIP4P/2005, SPC/E) are constrained by design, and films on water run at 2
  fs with their X-H bonds rigid too ([A film on water: surface tension and surface pressure](#md-water-film)).
- **See also:** [Ensembles: NVE, NVT, NPT](#md-ensembles), [Thermostats and barostats: Nosé-Hoover, Langevin,
  Monte Carlo](#md-thermostats), [σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor)
- **References:**
  - Swope, Andersen, Berens, Wilson. A computer simulation method for the calculation of equilibrium constants
    for the formation of physical clusters of molecules: application to small water clusters. J. Chem. Phys.
    76, 637-649 (1982). [doi:10.1063/1.442716](https://doi.org/10.1063/1.442716)
  - Ryckaert, Ciccotti, Berendsen. Numerical integration of the cartesian equations of motion of a system with
    constraints: molecular dynamics of n-alkanes. J. Comput. Phys. 23, 327-341 (1977).
    [doi:10.1016/0021-9991(77)90098-5](https://doi.org/10.1016/0021-9991%2877%2990098-5)
  - Zhang, Liu, Yan, Tuckerman, Liu. Unified efficient thermostat scheme for the canonical ensemble with
    holonomic or isokinetic constraints via molecular dynamics. J. Phys. Chem. A 123, 6056-6079 (2019).
    [doi:10.1021/acs.jpca.9b02771](https://doi.org/10.1021/acs.jpca.9b02771)
- **Also found as:** `timestep`, `time step`, `shake`, `rattle`, `constraints`, `bond constraints`, `hydrogen
  mass repartitioning`, `velocity verlet`

<a id="md-equilibration"></a>

### Equilibration: what it is and how long

> Run until nothing drifts, then measure: the slab has 1 ns of NPT and 2 ns of settling before 10 ns of
> production.

A run starts from a built structure, not from equilibrium: packed or lattice positions, one conformer (or a
few) copied into every molecule, random velocities. Equilibration is the part of the run that relaxes that
start until the properties fluctuate about steady values; it is discarded, and only what follows is averaged.
Its length is set by the slowest relaxation that matters: the density and energy of a small-molecule liquid
settle within tens to hundreds of ps, chain conformations and molecular reorientation take longer, and an
interface, with its capillary waves, longer still.

- **Good for:** QuantaBench's liquid slab: a minimization, 10 ps of NVT warm-up at 0.5 fs, for a lattice start
  50 ps of compression to the estimated density, a melt-and-cool if asked for (`--anneal-temperature K`: 200
  ps at K, 200 ps cooling to T), 1 ns of NPT and, after the box is opened, 2 ns of NVT settling; then 10 ns of
  production. The report's checks are the equilibration checks: production of at least 7 ns (Tsige and Grest
  needed that much for perfluoroalkane slabs), the slab's middle within 1 % of the bulk density, its centre
  drifting less than 5 Å, the two halves of the production agreeing, and the molecules' orientations isotropic
  after the bulk NPT and in the slab's centre ([Building the slab](#st-slab-build)).
- **Watch out:** Fixed stage lengths are a default, not a proof. In the 2026-11-29 slabs C9F20 still had 13 %
  gauche dihedrals when its 1-ns NPT ended, against 6.2 % in the production: the settle finished the job, but
  a longer or stiffer molecule may need more, so look at the running σ, the bulk density file and the halves
  check. A lattice start has to melt as well: its molecules are turned at random by default, a flexible
  molecule starts from several conformers (`--conformers`) and `--anneal-temperature` adds a melt-and-cool; in
  reruns neither option moved σ beyond its error, and C8F18 chains started 73-80 % gauche (MMFF94s conformers)
  were at 6-8 % by the end of the 1-ns NPT. The blow-up guard stops a run whose temperature or energy runs
  away ([Building the slab](#st-slab-build)). An automatic choice of the equilibration time (Chodera's:
  discard the start that leaves the most uncorrelated samples) is not in QuantaBench.
- **Cost:** About 3 of the slab run's 13 ns.
- **Dispersion:** The bulk NPT of a cutoff folder includes the homogeneous tail, so the density the slab
  inherits is right ([Long-range interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)).
- **Solvation:** Not applicable.
- **See also:** [Ensembles: NVE, NVT, NPT](#md-ensembles), [Block averaging and statistical
  inefficiency](#md-block-averaging), [Building the slab](#st-slab-build)
- **References:**
  - Chodera. A simple method for automated equilibration detection in molecular simulations. J. Chem. Theory
    Comput. 12, 1799-1805 (2016). [doi:10.1021/acs.jctc.5b00784](https://doi.org/10.1021/acs.jctc.5b00784)
  - Tsige, Grest. Surface tension and surface orientation of perfluorinated alkanes. J. Phys. Chem. C 112,
    5029-5035 (2008). [doi:10.1021/jp710678w](https://doi.org/10.1021/jp710678w)
- **Also found as:** `equilibration`, `equilibrate`, `equilibration time`, `burn-in`, `settling`

<a id="md-long-range"></a>

### Long-range interactions: PME, LJ-PME, pppm/disp, cutoff + tail

> Coulomb by Ewald mesh sums (PPPM, PME); Lennard-Jones cut at rc plus a tail, or summed in full (LJ-PME,
> pppm/disp).

Pair interactions are computed directly up to a cutoff rc. Coulomb's 1/r falls off too slowly to cut, so it is
split by Ewald's method: a short-range part in real space up to rc and the rest on a mesh in reciprocal space
(PPPM in LAMMPS, particle mesh Ewald, PME, in OpenMM), with an accuracy or a tolerance that sets the mesh. The
Lennard-Jones r⁻⁶ attraction falls off fast enough to cut at 10-16 Å in a uniform liquid, where the part
beyond rc depends only on the density and is added analytically (the tail correction to the energy and
pressure). Where the density is not uniform, as at an interface, that tail is wrong, and r⁻⁶ is summed by
Ewald's method too: LJ-PME in OpenMM, `lj/long/coul/long` with `pppm/disp` in LAMMPS.

- **Good for:** QuantaBench's defaults (`md.long_range`: chosen for the setup and the machine and printed with
  the reason; `--long-range`, `--cutoff`): Coulomb by PPPM at 1e-6 in LAMMPS and PME at tolerance 1e-5 in
  OpenMM (its energy matches LAMMPS' at 1e-7); full long-range dispersion (`ewald`) with rc 12 Å, G = 2.77/rc
  and a mesh no coarser than 0.52/G, set from the box; a cutoff (`cutoff`) of 16 Å with an isotropic Coulomb
  mesh (h ≤ 0.47/G). A bulk liquid: 12 Å plus the homogeneous tail, which is valid there (C6F14's bulk density
  1.6714, 1.6719 and 1.6716 g/cm³ with 12 Å + tail, 16 Å + tail and full dispersion). A slab: [Long-range
  dispersion and σ](#st-long-range). The steered pull: PPPM with Yeh and Berkowitz's slab correction
  (`kspace_modify slab 3.0`), since its box is not periodic along z; the liquid slab needs none, being
  periodic in all three directions with vacuum on both sides.
- **Watch out:** Meshes chosen from an accuracy assume a uniform density. In a slab box, half of it vacuum,
  LAMMPS chose a 2 x 2 x 8 dispersion mesh and σ came out 1.36 mN/m low, mostly from that mesh, and Coulomb
  meshes 1.5 times coarser along z put 2.37 mN/m into σ (pilot C); QuantaBench now sets both meshes from the
  box and warns when a setting is looser than the converged ones. LAMMPS' own tail correction assumes a
  uniform liquid and must not be used in a slab. The mesh part of pppm/disp mixes geometrically: exact for
  OPLS-AA, an approximation for Lorentz-Berthelot force fields (`kspace_modify mix/disp geom`).
- **Cost:** LAMMPS' pppm/disp has no GPU styles: full dispersion ran the 9,780-atom C6F14 slab at 5.85 ns/day
  on 8 CPU threads, a 16 Å cutoff + tail at 3.9 on 4 threads and 21 with the GPU; OpenMM runs LJ-PME on GPUs
  (55-57 ns/day with double-precision σ samples on a Radeon RX 9060 XT; docs/ENGINES.md).
- **Dispersion:** This entry; for σ, [Long-range dispersion and σ](#st-long-range). It is the same London
  attraction that [dispersion corrections](#dispersion) add to DFT.
- **Solvation:** Ions and charged solutes in water would need the Coulomb mesh as much as a slab does; no
  water box exists yet ([Water and ion models](#md-water-ions)).
- **See also:** [Long-range dispersion and σ](#st-long-range), [Dispersion corrections (D3, D3(BJ), D4,
  -D)](#dispersion), [Arithmetic precision on GPUs: single, mixed, double (FP64)](#md-precision)
- **References:**
  - Darden, York, Pedersen. Particle mesh Ewald: an N·log(N) method for Ewald sums in large systems. J. Chem.
    Phys. 98, 10089-10092 (1993). [doi:10.1063/1.464397](https://doi.org/10.1063/1.464397)
  - Essmann, Perera, Berkowitz, Darden, Lee, Pedersen. A smooth particle mesh Ewald method. J. Chem. Phys.
    103, 8577-8593 (1995). [doi:10.1063/1.470117](https://doi.org/10.1063/1.470117)
  - Yeh, Berkowitz. Ewald summation for systems with slab geometry. J. Chem. Phys. 111, 3155-3162 (1999).
    [doi:10.1063/1.479595](https://doi.org/10.1063/1.479595)
- **Also found as:** `long-range interactions`, `pme`, `particle mesh ewald`, `pppm`, `ewald`, `ewald sum`,
  `coulomb`, `kspace`, `slab correction`, `yeh-berkowitz`, `cutoff`, `lj cutoff`, `screening length`

<a id="md-transport"></a>

### Viscosity and self-diffusion from a driven flow

> How a liquid flows under a weak wave-shaped force gives its viscosity; how its molecules wander, the
> diffusion.

Every atom gets the acceleration A cos(2πz/Lz) along x. The liquid flows with the same shape, u = V
cos(2πz/Lz), and in the steady state the force balances the friction between the layers: η = Aρ / (V k²), k =
2π/Lz. The molecules' centres of mass are followed along y and z, where the flow does not carry them; their
mean square displacement grows as 2Dt in each direction. Periodic images slow the diffusion down by an amount
that hydrodynamics gives from the viscosity and the box, and that is added back.

- **Good for:** Liquids of 0.1 to about 5 mPa·s, a few ns each: whether a force field moves as the real liquid
  does, which its density and heat of vaporization do not tell. `md transport`, or Simulate \> Set up \> Bulk
  liquid (viscosity, self-diffusion).
- **Watch out:** Too strong a force thins the liquid, so three strengths run one after the other: when the
  viscosity changes with them, the report takes the straight line against A² to none. The value belongs to a
  wave as long as the box; a longer box shows whether that matters. A viscosity changes by about 10 % for 1 %
  in the density, so a force field with the wrong density has the wrong viscosity. A liquid far more viscous
  than water needs tens of ns, and its molecules may not leave their cages: the report says so.
- **Cost:** 0.5 + 1 ns of NPT and 3 x 2.1 ns of flow for 5,000 to 7,000 atoms: as much as a bulk liquid.
- **Dispersion:** As the bulk liquid's: LJ-PME on OpenMM, a cutoff with its tail on LAMMPS ([Long-range
  interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)).
- **Solvation:** Pure liquids only.
- **See also:** [Thermostats and barostats: Nosé-Hoover, Langevin, Monte Carlo](#md-thermostats), [Ensembles:
  NVE, NVT, NPT](#md-ensembles), [Block averaging and statistical inefficiency](#md-block-averaging)
- **References:**
  - Hess. Determining the shear viscosity of model liquids from molecular dynamics simulations. J. Chem. Phys.
    116, 209-217 (2002). [doi:10.1063/1.1421362](https://doi.org/10.1063/1.1421362)
  - Gosling, McDonald, Singer. On the calculation by molecular dynamics of the shear viscosity of a simple
    fluid. Mol. Phys. 26, 1475-1484 (1973).
    [doi:10.1080/00268977300102631](https://doi.org/10.1080/00268977300102631)
  - Yeh, Hummer. System-size dependence of diffusion coefficients and viscosities from molecular dynamics
    simulations with periodic boundary conditions. J. Phys. Chem. B 108, 15873-15879 (2004).
    [doi:10.1021/jp0477147](https://doi.org/10.1021/jp0477147)
- **Also found as:** `viscosity`, `shear viscosity`, `self-diffusion`, `diffusion coefficient`, `transport`,
  `nemd`, `cosine acceleration`, `periodic perturbation`

<a id="md-solvation"></a>

### Free energy of solvation by switching a molecule off

> One molecule in a box of a liquid loses first its charges, then its Lennard-Jones energy; what that costs is
> ΔG(solv).

Between the molecule that is fully there and the one that is not lie 14 to 30 windows, each a simulation at
partly switched energies. The Lennard-Jones energy fades through a soft core, so that nothing diverges when a
water molecule enters the empty place. At every sample the energy at all the other windows' switches is
computed as well, and MBAR joins them all into the free energy with the smallest error. The energy inside the
molecule is not switched, so no second simulation in a vacuum is needed.

- **Good for:** Whether a force field gets a molecule in water right; log Kaw, partition coefficients and
  vapour pressures that rest on the force field instead of a continuum. `md solvation`, or Simulate \> Set up
  \> One molecule in water or another liquid.
- **Watch out:** The error in the report is statistical: the force field's own is often larger. Neighbouring
  windows have to overlap, and a molecule that changes its shape in the liquid needs longer windows; the
  report checks both. No ions: their free energy depends on the box.
- **Cost:** 15 to 30 ns for about 4,000 atoms: an hour or two on a GPU.
- **Dispersion:** A cutoff with the homogeneous tail; the molecule's own part of it is added at the end
  ([Long-range interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)).
- **Solvation:** Any liquid the force field has.
- **See also:** [A film on water: surface tension and surface pressure](#md-water-film), [Long-range
  interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range), [CPCM-X](#cpcm-x), [Block averaging
  and statistical inefficiency](#md-block-averaging)
- **References:**
  - Shirts, Chodera. Statistically optimal analysis of samples from multiple equilibrium states. J. Chem.
    Phys. 129, 124105 (2008). [doi:10.1063/1.2978177](https://doi.org/10.1063/1.2978177)
  - Beutler, Mark, van Schaik et al. Avoiding singularities and numerical instabilities in free energy
    calculations based on molecular simulations. Chem. Phys. Lett. 222, 529-539 (1994).
    [doi:10.1016/0009-2614(94)00397-1](https://doi.org/10.1016/0009-2614%2894%2900397-1)
  - Jorgensen. Enthalpies and entropies of hydration from Monte Carlo simulations. Phys. Chem. Chem. Phys. 26,
    8141-8147 (2024). [doi:10.1039/d4cp00297k](https://doi.org/10.1039/d4cp00297k)
- **Also found as:** `free energy perturbation`, `fep`, `mbar`, `alchemical`, `hydration free energy`,
  `thermodynamic integration`, `soft core`, `decoupling`

<a id="md-water-surface"></a>

### K\_ia from the free energy at every depth

> One molecule is held at every depth in turn, from the vapour into the water; the well at the surface gives
> K\_ia.

A spring along z holds the molecule at a height over the middle of a layer of water, and 14 to 20 windows move
that height through the surface (umbrella sampling). MBAR joins the windows and takes the springs out again,
which leaves the free energy at every depth. Its excess over the bulk water, summed over the depth, is K\_ia;
its plateau in the vapour gives log Kaw. The two surfaces of the layer are both used: a second copy of the
molecule goes through the lower one in the opposite direction, and the two have to agree.

- **Good for:** How strongly a PFAS gathers at the surface when there is little of it in the water, from the
  force field instead of a fitted line ([Adsorption to the surface of water (K\_ia),
  estimated](#surface-activity)). `md water-surface`, or Simulate \> Set up \> One molecule through the
  surface of water.
- **Watch out:** One molecule alone: at a crowded surface the molecules push each other away ([A film on
  water: surface tension and surface pressure](#md-water-film)). A long chain near the surface turns slowly,
  so look at the difference between the two copies. An ion does not leave the water, so there is no log Kaw
  for it. The water model's surface tension enters the result.
- **Cost:** About 40 ns for 5,000 atoms: a few hours on a GPU.
- **Dispersion:** Lennard-Jones PME ([Long-range interactions: PME, LJ-PME, pppm/disp, cutoff +
  tail](#md-long-range)): a cutoff would make the well too shallow.
- **Solvation:** Water, with an anion's counter-ion. No other salt.
- **See also:** [Adsorption to the surface of water (K\_ia), estimated](#surface-activity), [A film on water:
  surface tension and surface pressure](#md-water-film), [Free energy of solvation by switching a molecule
  off](#md-solvation), [Long-range interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)
- **References:**
  - Lemay, Sontarp, Martinez et al. Molecular dynamics simulation prediction of the partitioning constants
    (KH, Kiw, Kia) of 82 legacy and emerging organic contaminants at the water-air interface. Environ. Sci.
    Technol. 57, 6296-6308 (2023). [doi:10.1021/acs.est.3c00267](https://doi.org/10.1021/acs.est.3c00267)
  - Shirts, Chodera. Statistically optimal analysis of samples from multiple equilibrium states. J. Chem.
    Phys. 129, 124105 (2008). [doi:10.1063/1.2978177](https://doi.org/10.1063/1.2978177)
  - Brusseau. The influence of molecular structure on the adsorption of PFAS to fluid-fluid interfaces: Using
    QSPR to predict interfacial adsorption coefficients. Water Res. 152, 148-158 (2019).
    [doi:10.1016/j.watres.2018.12.057](https://doi.org/10.1016/j.watres.2018.12.057)
- **Also found as:** `umbrella sampling through a surface`, `potential of mean force`, `pmf`, `adsorption free
  energy`, `free energy profile`

<a id="md-water-film"></a>

### A film on water: surface tension and surface pressure

> Molecules standing on both surfaces of a layer of water: the surface tension at a chosen area per molecule.

The same number of molecules is put on each of the two surfaces of a water layer, heads in, tails out, with
counter-ions for an anion. The surface tension σ comes from the test area, with rigid molecules moved as
wholes ([Pressure tensor, steered pull or test-area](#st-other-routes)). A clean layer of the same water gives
σ(clean), and Π = σ(clean) − σ is the surface pressure of the film. Runs at several areas per molecule make
the Π-A isotherm.

- **Good for:** PFAS and other surfactants at the surface of water: how far a given coverage lowers the
  surface tension, how many molecules fit, how they stand and where the ions sit. `md water-slab`, or Simulate
  \> Set up \> Film on water.
- **Watch out:** The coverage is set, not found: the run says what the film is like at that coverage, not
  which concentration in the water makes it. To compare with a measured surface tension against concentration,
  turn that into a coverage with an isotherm ([Surface tension against concentration: Langmuir, Volmer,
  Frumkin](#surface-isotherm)), as Lemay and Bourg did for PFOA, PFBS and PFHxS. The water model's own surface
  tension is part of the error ([Water and ion models](#md-water-ions)): give Π beside σ. Short chains partly
  dissolve; the report counts the molecules still in the film. A film takes nanoseconds to settle, and a dense
  one longer.
- **Cost:** About 10,000 atoms, 2 + 8 ns at 2 fs: as long as a liquid slab. One clean slab serves every film
  on the same water.
- **Dispersion:** Full long-range dispersion always, as for every surface ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** Explicit rigid water: TIP4P/2005 by default.
- **See also:** [Surface tension against concentration: Langmuir, Volmer, Frumkin](#surface-isotherm), [Water
  and ion models](#md-water-ions), [Pressure tensor, steered pull or test-area](#st-other-routes), [OPLS-AA/PF
  (oplsaa-pf)](#oplsaa-pf)
- **References:**
  - Vega, de Miguel. Surface tension of the most popular models of water by using the test-area simulation
    method. J. Chem. Phys. 126, 154707 (2007). [doi:10.1063/1.2715577](https://doi.org/10.1063/1.2715577)
  - Lemay, Sontarp, Martinez et al. Molecular dynamics simulation prediction of the partitioning constants
    (KH, Kiw, Kia) of 82 legacy and emerging organic contaminants at the water-air interface. Environ. Sci.
    Technol. 57, 6296-6308 (2023). [doi:10.1021/acs.est.3c00267](https://doi.org/10.1021/acs.est.3c00267)
  - Tempra, Ollila, Javanainen. Accurate simulations of lipid monolayers require a water model with correct
    surface tension. J. Chem. Theory Comput. 18, 1862-1869 (2022).
    [doi:10.1021/acs.jctc.1c00951](https://doi.org/10.1021/acs.jctc.1c00951)
- **Also found as:** `surface pressure`, `film on water`, `water slab`, `langmuir film`, `surfactant`,
  `pressure-area isotherm`, `air-water interface`

<a id="md-water-oil"></a>

### Water and another liquid: interfacial tension

> A layer of water and a layer of a liquid that does not mix with it, in one box: the tension of the
> interface.

Both liquids fill one periodic box, so there are two flat interfaces and no vapour. The box keeps its width
and breathes across the layers at 1 atm, so each liquid finds its own density. The interfacial tension comes
from the test area, with molecules moved as wholes: the work of making the interface a little larger at a
constant volume.

- **Good for:** How strongly an oil or a perfluorinated liquid and water avoid each other, and with a film
  between them, how far a surfactant lowers that. `md water-slab --oil`, or Simulate \> Set up \> Water and
  another liquid.
- **Watch out:** The value tests the attraction between unlike molecules, which the mixing rule makes up from
  two force fields that never saw each other. Look at both liquids alone first: the water model's surface
  tension ([Water and ion models](#md-water-ions)) and the other liquid's density and surface tension. Liquids
  with O-H or N-H groups are refused. What dissolves in the other liquid at 40 Å and 10 ns is too little to
  give a solubility.
- **Cost:** About 13,000 atoms, 2 + 8 ns at 2 fs: somewhat longer than a film on water.
- **Dispersion:** Full long-range dispersion always, as for every surface ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** Explicit rigid water: TIP4P/2005 by default.
- **See also:** [A film on water: surface tension and surface pressure](#md-water-film), [Water and ion
  models](#md-water-ions), [Pressure tensor, steered pull or test-area](#st-other-routes)
- **References:**
  - Vega, de Miguel. Surface tension of the most popular models of water by using the test-area simulation
    method. J. Chem. Phys. 126, 154707 (2007). [doi:10.1063/1.2715577](https://doi.org/10.1063/1.2715577)
- **Also found as:** `interfacial tension`, `oil-water interface`, `liquid-liquid interface`, `ift`

<a id="md-structure"></a>

### How a liquid and its surface are built

> Neighbours, bent and straight chains, and the groups a surface shows, read from the frames of a finished
> slab.

The radial distribution function g(r) counts the neighbours at each distance and divides by what an even
spread would give: 1 is no structure. A torsion of the backbone is trans when |φ| is over 120° and gauche
below. What the surface shows is found by letting a probe fall straight down on a fine grid: the group of the
first atom it meets. The same grid on a cut through the middle of the liquid says what no preference would
look like, and the ratio is the enrichment.

- **Good for:** Why two liquids differ in density or surface tension, and whether a force field bends its
  chains as the real ones bend: that is measured, by X-ray scattering and vibrational spectra. `md structure`,
  or Simulate \> Runs \> Structure...
- **Watch out:** OPLS-AA's chains are too straight: in liquid octane this finds 20 % gauche, as Jorgensen's
  own simulations of heptane and decane did (16 to 27 %), where X-ray scattering of heptane to eicosane gave
  45 ± 8 %. The centre-of-mass g(r) of a long molecule says little; the atoms' g(r) and the count of touching
  molecules say more. Capillary waves are part of the surface's width, and a longer box has more of them.
- **Cost:** About a minute for 200 frames; no new simulation.
- **Dispersion:** Not affected beyond what the run used.
- **Solvation:** Slabs of one kind of molecule, so far without water.
- **See also:** [Slab size and shape](#st-slab-size), [OPLS-AA (oplsaa)](#oplsaa), [OPLS-AA/PF
  (oplsaa-pf)](#oplsaa-pf), [Equilibration: what it is and how long](#md-equilibration)
- **References:**
  - Habenschuss, Narten. X-ray diffraction study of some liquid alkanes. J. Chem. Phys. 92, 5692-5699 (1990).
    [doi:10.1063/1.458500](https://doi.org/10.1063/1.458500)
  - Thomas, Christakis, Jorgensen. Conformation of alkanes in the gas phase and pure liquids. J. Phys. Chem. B
    110, 21198-21204 (2006). [doi:10.1021/jp064811m](https://doi.org/10.1021/jp064811m)
  - Borodin, Smith, Bedrov. A quantum chemistry based force field for perfluoroalkanes and
    poly(tetrafluoroethylene). J. Phys. Chem. B 106, 9912-9922 (2002).
    [doi:10.1021/jp026158i](https://doi.org/10.1021/jp026158i)
- **Also found as:** `radial distribution function`, `g(r)`, `rdf`, `gauche fraction`, `surface composition`

<a id="md-precision"></a>

### Arithmetic precision on GPUs: single, mixed, double (FP64)

> GPUs run MD in mixed or single precision, which is fine for the dynamics; σ's pressure samples need double
> (FP64).

Floating-point numbers carry about 7 significant digits in single precision (FP32) and 16 in double (FP64).
OpenMM's GPU platforms offer single (all FP32), mixed (forces in FP32, the integration in FP64) and double;
LAMMPS computes in double on the CPU, and the GPU package of the Windows installer's OpenCL build in mixed
precision. Consumer GPUs have little FP64 hardware, and Apple's have none.

- **Good for:** Dynamics, densities and structure run in mixed precision (single on Apple GPUs). σ is a small
  difference between large, noisy pressure components, so QuantaBench evaluates its samples in double
  precision where it can: on a GPU with FP64, verified by a probe (`quantabench-cli doctor` shows it), in a
  second double-precision context every 40 fs while the dynamics stay mixed (`--sigma-precision auto`);
  elsewhere at the run's precision. By default `md surface-tension` also evaluates the saved frames again in
  double precision on the CPU and reports the difference beside σ as the frame check, a systematic term that
  is never added to σ ([σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor)).
- **Watch out:** Mixed precision with LJ-PME read σ 0.30 ± 0.08 mN/m high on a Radeon RX 9060 XT (its meshes
  and its direct space both contribute); with a 12 Å cutoff the same comparison gave +0.024 ± 0.012.
  Single-precision samples are noisy (one was 19 mN/m off on an Apple GPU) but were unbiased on average in a
  cutoff run (−0.10 ± 0.09 mN/m over 10,001 frames); in LJ-PME C8F18 slabs on an Apple M3 Max, though, the
  frame check found offsets from −0.504 ± 0.086 to +0.513 ± 0.085 mN/m from run to run, so a single-precision
  run needs its double-precision frame check. FP64 is verified, not assumed: a double-precision context must
  get the energy of two slightly stretched bonds far from the origin within 2 % (single and mixed: 49-78 %
  off). A LAMMPS GPU build gets a CPU/GPU check at run 0 (`machines --bench md`): on the Radeon, LAMMPS'
  default OpenCL tuning built empty neighbour lists, with no forces and no error. Runs are reproducible
  statistically, not bitwise, across machines and precisions.
- **Cost:** On the RX 9060 XT a double-precision step cost 11.1 ms against 0.80 ms mixed (14 times): the whole
  run in double 7.2 ns/day, mixed with double-precision σ samples every 40 fs 55, mixed without samples 115
  (docs/ENGINES.md, GPU-SCREEN-2).
- **Dispersion:** LJ-PME is where mixed precision biased σ; the cutoff runs were not affected.
- **Solvation:** Not applicable.
- **See also:** [σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor), [Long-range interactions:
  PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range), [Block averaging and statistical
  inefficiency](#md-block-averaging)
- **References:**
  - Eastman et al. OpenMM 8: molecular dynamics simulation with machine learning potentials. J. Phys. Chem. B
    128, 109-116 (2024). [doi:10.1021/acs.jpcb.3c06662](https://doi.org/10.1021/acs.jpcb.3c06662)
  - Thompson et al. LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic,
    meso, and continuum scales. Comput. Phys. Commun. 271, 108171 (2022).
    [doi:10.1016/j.cpc.2021.108171](https://doi.org/10.1016/j.cpc.2021.108171)
- **Also found as:** `precision`, `fp64`, `fp32`, `double precision`, `mixed precision`, `single precision`,
  `gpu precision`, `sigma-precision`

<a id="md-block-averaging"></a>

### Block averaging and statistical inefficiency

> MD samples are correlated: a mean's error comes from block means or the statistical inefficiency, not SD/√N.

Successive samples of an MD run are correlated, so the naive standard error SD/√N is too small. The
statistical inefficiency g, from the autocorrelation function, counts how many correlated samples make one
independent one, and the standard error is SD·√(g/N). Block averaging cuts the series into blocks and takes
the standard error of the block means; as the blocks grow longer than the correlation time the estimate rises
and levels off at the true standard error (Flyvbjerg and Petersen's blocking curve).

- **Good for:** Every average QuantaBench reports from a trajectory. `md surface-tension` uses 1-ns blocks (at
  least 4; a shorter run gets 4 equal blocks and a note) and adds g and the blocking curve as checks; g
  follows Chodera et al.'s estimator (the autocorrelation summed until it first drops to zero). σ's samples
  decorrelate in about 20 fs, because the bonds' vibrations dominate the virial, which is why many samples
  matter ([Error bars and the report's checks](#st-error-bars)).
- **Watch out:** Block errors understate the error when (1) the quantity has fluctuations as long as the
  blocks: the blocking curve still rises at the longest blocks, and neighbouring block means are correlated
  (as in some of QuantaBench's perfluorocarbon slabs; for C8F18 in the default box, though, seven replicas
  scattered no more than the block errors said, [Error bars and the report's checks](#st-error-bars)); (2)
  there are few blocks: with 10 the error estimate is itself uncertain by about 24 % (1/√(2(n − 1))); (3) one
  trajectory sees only part of what matters: a slow mode, a start that has not fully relaxed or a rare event
  shows up only between runs (one of four C9F20 slabs read 4 standard errors above the other three).
  Independent replicas (a new `--seed`: another packing and new velocities) give the honest error, the SD of
  their means over √n. And no statistical error contains the systematic ones: the force field, the box size
  (for C8F18 the default box adds about 1 mN/m, [Slab size and shape](#st-slab-size)), the long-range
  treatment.
- **Cost:** Nothing extra to run; a replica, the honest check, is a whole run.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [Error bars and the report's checks](#st-error-bars), [Equilibration: what it is and how
  long](#md-equilibration), [Comparing with experiment, and what a reviewer asks](#st-vs-experiment)
- **References:**
  - Flyvbjerg, Petersen. Error estimates on averages of correlated data. J. Chem. Phys. 91, 461-466 (1989).
    [doi:10.1063/1.457480](https://doi.org/10.1063/1.457480)
  - Chodera, Swope, Pitera, Seok, Dill. Use of the weighted histogram analysis method for the analysis of
    simulated and parallel tempering simulations. J. Chem. Theory Comput. 3, 26-41 (2007).
    [doi:10.1021/ct0502864](https://doi.org/10.1021/ct0502864)
- **Also found as:** `block averaging`, `blocking analysis`, `correlated samples`, `autocorrelation`,
  `correlation time`, `standard error`, `error bar`

## Surface tension from MD

<a id="st-overview"></a>

### Surface tension from MD: overview

> A pure liquid's σ from a liquid-vapour slab: build the slab, run it, read σ ± its error and the checks.

QuantaBench computes the surface tension σ of a pure liquid the way most MD studies do: a film of the liquid
with vacuum on both sides (a slab), whose pressure tensor gives σ. Three steps. `quantabench-cli md
liquid-slab --smiles SMILES -o DIR` writes a run folder: the force field, the box, the long-range settings and
the engine (LAMMPS, or OpenMM on a GPU). Simulate \> Run MD folder... or `quantabench-cli md run DIR` runs it
as a job: 1 ns of bulk liquid, then 2 ns of settling and 10 ns of production as a slab. `quantabench-cli md
surface-tension DIR` writes `surface_tension.md` and `surface_tension.json`: σ ± its error, the densities and
the checks. This chapter explains [how the slab is built](#st-slab-build), [its size and
shape](#st-slab-size), [how σ is computed](#st-pressure-tensor), [why long-range dispersion
matters](#st-long-range), [why a slab and not a droplet](#st-slab-vs-droplet), [the other routes to
σ](#st-other-routes), [the error bar and the checks](#st-error-bars) and [comparing with
experiment](#st-vs-experiment).

- **Good for:** A σ where no measurement exists, or a force field tested against measured σ before it is used
  for other molecules. It is the pure liquid's σ against its own vapour (target 1 of
  docs/SURFACE\_TENSION.md), not the γ of a surfactant solution in water.
- **Watch out:** The σ is the force field's: test a force field against measured σ before trusting it for
  other molecules ([Comparing with experiment, and what a reviewer asks](#st-vs-experiment)). QuantaBench's
  OPLS-AA/PF slabs in the default 40 Å box read 2.4 % (C6F14) to 13.5 % (perfluoromethylcyclohexane) above the
  measured σ, and part of that is the box: for C8F18 the 40 Å box adds about 1 mN/m ([Slab size and
  shape](#st-slab-size)). GAFF2 put C6F14's σ 2.6 times too high (docs/ENGINES.md). Set it up in the Simulate
  dock or with md setup, and test the force field on the bulk liquid first (md bulk-liquid).
- **Cost:** About 13 ns of MD for about 10,000 atoms: about 5 h on a GPU with FP64 (OpenMM, LJ-PME: a C8F18
  slab took 4.6 h on a Radeon RX 9060 XT with double-precision σ samples, 5.1 h with the test area on as
  well), about 2 days on 8 CPU threads (LAMMPS, pppm/disp, 5.85 ns/day; docs/ENGINES.md).
- **Dispersion:** Full long-range dispersion (LJ-PME or pppm/disp) wherever the machine affords it:
  [Long-range dispersion and σ](#st-long-range).
- **Solvation:** None: the liquid faces its own vapour; there is no water or air in the box.
- **See also:** [Building the slab](#st-slab-build), [σ from the pressure tensor
  (Kirkwood-Buff)](#st-pressure-tensor), [Error bars and the report's checks](#st-error-bars), [Sugden
  parachor](#parachor-sugden), [MD force fields: which one, and the rules](#mdff-overview)
- **References:**
  - Tsige, Grest. Surface tension and surface orientation of perfluorinated alkanes. J. Phys. Chem. C 112,
    5029-5035 (2008). [doi:10.1021/jp710678w](https://doi.org/10.1021/jp710678w)
  - Kirkwood, Buff. The statistical mechanical theory of surface tension. J. Chem. Phys. 17, 338-343 (1949).
    [doi:10.1063/1.1747248](https://doi.org/10.1063/1.1747248)
- **Also found as:** `surface tension from md`, `surface tension md`, `md surface tension`, `md
  surface-tension`, `liquid slab`, `md liquid-slab`, `liquid-vapour slab`, `liquid-vapor slab`

<a id="st-slab-build"></a>

### Building the slab

> One or a few conformers, turned at random on a lattice or packed by Packmol; minimized, NPT for 1 ns, then a
> slab.

`md liquid-slab` adds hydrogens to the SMILES and runs QuantaBench's own conformer search (ETKDGv3 + MMFF94s,
up to 30 conformers), and the force field types the molecule. By default (`--conformers auto`) a molecule with
a backbone torsion starts from up to 8 distinct conformers within `--conformer-window` (3 kcal/mol),
Boltzmann-weighted by their MMFF94s energies at the run's temperature and assigned to the molecules at random,
and a molecule without one starts from the lowest conformer in every copy. `--conformers 1` gives that
single-conformer start to any molecule (the default before 2026-12-24) and `--conformers N` up to N;
`--conformers-from RUN_FOLDER` takes a QuantaBench run folder's refined conformers (e.g. GFN2-xTB). The copies
are packed at QuantaBench's [density estimate](#density-packing): by Packmol where it is installed (random
positions and orientations, at 95 % of the density), otherwise on a rectangular lattice. On the lattice each
molecule is turned at random (`--orientation random`, the default), in cubic cells wide enough that no turn
makes two molecules overlap; `--orientation aligned` turns every molecule onto its principal axes (every other
one flipped by 180° so the lattice has no net dipole), as every build before SLAB-START-1 did. The bulk stage:
an energy minimization, 10 ps of warm-up at half the time step, for a lattice 50 ps of compression to the
estimated density, a melt-and-cool if asked for (`--anneal-temperature K`: 200 ps of NVT at K, then 200 ps
cooling linearly to T; off by default), then 1 ns at 298.15 K and 1 atm (NPT), which gives the force field's
own density. The slab stage: every molecule is made whole across the box edge, the box is lengthened along z
by 50 Å of vacuum on each side, and the slab runs at constant volume (NVT, 1 fs steps): 2 ns to settle, then
10 ns of production that record the pressure tensor and the density profile.

- **Good for:** Reading what a run did: the folder's README.txt lists every stage, setting and force-field
  parameter with its source ("THE START": how the molecules were placed, which conformers);
  `liquid_setup.json` and `run.json` keep the same as data.
- **Watch out:** A lattice start is a crystal that the minimization, compression, NPT and settling have to
  melt. The aligned starts of the earlier builds left no order in the slabs checked (nematic order at the
  value random directions give), but chain conformers relax slowly (C9F20's were still relaxing at the end of
  the 1-ns NPT; the 2-ns settle finished it), so the start is now random, and a melt-and-cool at about 0.8 of
  the critical temperature (400 K for C8F18 or C6F6, about 360 K for C6F14) can help the liquid forget it.
  Reruns with the new starts found that the start does not move σ: a melt-and-cool changed it by +0.12 ± 0.53
  mN/m (C8F18, C6F6 and C9F20 together) and an 8-conformer start by +0.45 ± 0.80 (C8F18), while adding 15 %
  and 8 % to the run time; the melt-and-cool is off by default. Those were liquids whose torsions relax. A
  torsion with a high barrier does not: in two builds of perfluorodibutyl ether the C-C-C-O torsions kept the
  state they started in for 13 ns, so each build stayed the conformer its seed had picked. Since then a
  molecule with a backbone torsion starts from up to 8 conformers by default (`--conformers auto`;
  `--conformers 1` is the old start). The mix follows MMFF94s energies, not the run's force field, so it is a
  hedge against one unlucky conformer and not an equilibrium start. `md surface-tension` compares the backbone
  torsions at the start and the end and warns when one did not move. A SMILES that leaves a stereocentre or a
  ring's cis/trans open is built as one isomer, the same for every seed, with a warning that names it. A
  random lattice is 2-5 times less dense than an aligned one before the compression. `md surface-tension`
  checks what is left: the nematic order S of the molecules' axes after the bulk NPT and in the slab's centre
  in each production block, against the value for as many randomly turned molecules (`--no-isotropy` skips
  it); the interfacial layers are reported, never judged. A blow-up guard (on by default, both engines;
  `--no-guard`) stops a run whose temperature leaves 0.5-2 times the thermostat's, whose potential energy
  moves by more than 100 kT per atom from one thermo row to the next (for LAMMPS the run supervisor reads it
  in the log), or whose bulk ends outside 0.8-1.2 times T, 0.75-1.25 times the packing density or 5 % of the
  NPT's own density plateau (`--guard-temperature`, `--guard-energy`, `--guard-bulk-temperature`,
  `--guard-bulk-density`, `--guard-bulk-plateau`); a run that blew up is started over, not resumed.
- **Cost:** Writing the folder takes seconds (Packmol: up to minutes); about 3 of the run's 13 ns come before
  the production, 0.4 ns more with a melt-and-cool.
- **Dispersion:** The bulk NPT uses the folder's long-range setting; with a plain cutoff it adds the tail
  correction for a uniform liquid, so the bulk density is right ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** Not applicable: a pure liquid.
- **See also:** [Slab size and shape](#st-slab-size), [σ from the pressure tensor
  (Kirkwood-Buff)](#st-pressure-tensor), [RDKit ETKDGv3 + MMFF94s](#rdkit-etkdg), [MMFF94s](#mmff94s),
  [Equilibration: what it is and how long](#md-equilibration)
- **References:**
  - Wang, Witek, Landrum, Riniker. Improving conformer generation for small rings and macrocycles based on
    distance geometry and experimental torsional-angle preferences. J. Chem. Inf. Model. 60, 2044-2058 (2020).
    [doi:10.1021/acs.jcim.0c00025](https://doi.org/10.1021/acs.jcim.0c00025)
  - Halgren. MMFF VI. MMFF94s option for energy minimization studies. J. Comput. Chem. 20, 720-729 (1999).
    [doi:10.1002/(SICI)1096-987X(199905)20:7\<720::AID-JCC7\>3.0.CO;2-X](https://doi.org/10.1002/%28SICI%291096-987X%28199905%2920%3A7%3C720%3A%3AAID-JCC7%3E3.0.CO%3B2-X)
  - Martínez, Andrade, Birgin, Martínez. PACKMOL: a package for building initial configurations for molecular
    dynamics simulations. J. Comput. Chem. 30, 2157-2164 (2009).
    [doi:10.1002/jcc.21224](https://doi.org/10.1002/jcc.21224)
- **Also found as:** `slab build`, `build the slab`, `packmol`, `lattice start`, `bulk npt`, `slab start`,
  `random orientations`, `--orientation`, `conformer ensemble`, `--conformers`, `melt-and-cool`,
  `--anneal-temperature`, `isotropy check`, `nematic order`, `blow-up guard`, `--no-guard`

<a id="st-slab-size"></a>

### Slab size and shape

> 40 x 40 Å across, ~100 Å of liquid, 50 Å of vacuum per side: periodic, an endless film with two flat
> surfaces.

The default box (`--size pilot`) is 40 x 40 Å across and holds a 100 Å thick layer of liquid at the estimated
density, with 50 Å of vacuum on each side: a rectangular prism about 40 x 40 x 200 Å. The box is periodic in
all three directions, so the liquid is an endless flat film with two surfaces, one facing up and one down, and
no edges. What is fixed is the liquid's volume, not the number of atoms or molecules: perfluorocarbon slabs
come out near 10,000 atoms (489 molecules of C6F14, 388 of C8F18, 835 of C6F6), n-hexane at 753 molecules and
15,060 atoms. The NPT stage then sets the force field's own density, so the slab ends a little thicker or
thinner than 100 Å (C6F14: a 40.3 x 40.3 x 100.9 Å bulk box, 200.9 Å long as a slab).

```text
 z ^     +----------+  z = Lz, about 200 Å (periodic: the top joins the bottom)
   |     |          |
   |     |          |  vacuum, 50 Å (a little of the liquid's own vapour)
   |     |          |
   |     |~~~~~~~~~~|  interface, 7-10 Å wide
   |     |##########|
   |     |##########|
   |     |##########|  liquid, about 100 Å thick: a bulk-like
   |     |##########|  plateau between the two interfaces
   |     |##########|
   |     |~~~~~~~~~~|  interface
   |     |          |
   |     |          |  vacuum, 50 Å
   |     |          |
   +---> +----------+  z = 0
     x, y  ~40 Å       periodic in x and y too: an endless flat film, no edges
     (not to scale)
```

- **Good for:** Choosing the size: `--size full` (50 x 50 Å across), `--lateral L` (the edge, Å), `--thickness
  T` (Å of liquid), `--molecules N` (sets the thickness; the edge stays), `--vacuum V` (Å on each side).
- **Watch out:** The edge sets how long the surface's thermal ripples (capillary waves) can be: the
  interface's apparent width grows with the area, as capillary-wave theory predicts (Ismail et al. 2006), so a
  wider interface in a larger box is expected. In boxes with a small surface area σ itself oscillates with the
  area, a finite-size artefact (Orea et al. 2005). The edge must be more than twice the cutoff plus 1 Å
  (refused otherwise). The thickness must leave a bulk-like plateau between the two interfaces: the report
  checks the plateau against the bulk density. A thicker slab adds liquid but no surface, so it costs more and
  its σ is noisier per ns (σ = (Lz/2)·ΔP scales the pressure noise by the box length); a larger area should
  give a smaller error bar per ns. Control runs of C8F18 (OPLS-AA/PF, LJ-PME) tested both. The area: σ falls
  as the box widens, from 16.15 ± 0.28 mN/m at 40 Å (seven runs) to 15.24 ± 0.37 at twice the area (two runs),
  15.91 ± 0.30 at three times (one run; a second is under way) and 14.97 ± 0.35 at four times (two runs). A
  fit of σ = a + b/area gives a = 15.07 ± 0.33 for an infinitely wide surface (+4.2 % against ThermoML's
  14.47) and b = 1.05 ± 0.51: the 40 Å box adds about 1 mN/m, twice the area about half that. So far this is
  measured for C8F18 only. The thickness: one slab twice as thick read 19.57 ± 1.66, 3.4 ± 1.7 above the 40 Å
  runs, with twice their block scatter; a second thick run is under way, so whether the thickness matters is
  still open.
- **Cost:** The time grows about in proportion to the atoms (and the long-range mesh with the box volume).
  C8F18 on a Radeon RX 9060 XT: about 5 h per run at 40 Å, 9.4 h at twice the area, 15.7 h at three times,
  21.9 h at four times, 8.6 h at twice the thickness. A wider box gives a smaller error per run (0.53 mN/m at
  twice the area, against 0.78 at 40 Å) but not per hour of GPU: a GPU-day spent on 40 Å replicas gives ±
  0.36, on twice-the-area runs ± 0.33, on four-times runs ± 0.47. A wider box removes the bias; it does not
  buy precision.
- **Dispersion:** The long-range mesh covers the whole box, vacuum included; QuantaBench sets its spacing from
  the box ([Long-range dispersion and σ](#st-long-range)).
- **Solvation:** Not applicable.
- **See also:** [Building the slab](#st-slab-build), [Error bars and the report's checks](#st-error-bars),
  [Why a slab and not a droplet](#st-slab-vs-droplet)
- **References:**
  - Orea, López-Lemus, Alejandre. Oscillatory surface tension due to finite-size effects. J. Chem. Phys. 123,
    114702 (2005). [doi:10.1063/1.2018640](https://doi.org/10.1063/1.2018640)
  - Ismail, Grest, Stevens. Capillary waves at the liquid-vapor interface and the surface tension of water. J.
    Chem. Phys. 125, 014702 (2006). [doi:10.1063/1.2209240](https://doi.org/10.1063/1.2209240)
- **Also found as:** `slab size`, `box size`, `lateral size`, `slab thickness`, `capillary waves`, `vacuum
  gap`, `slab shape`

<a id="st-pressure-tensor"></a>

### σ from the pressure tensor (Kirkwood-Buff)

> σ = (Lz/2)·⟨Pzz − (Pxx + Pyy)/2⟩ from the slab's pressure at equilibrium: nothing is pulled or moved.

In the bulk liquid and in the vapour the pressure is the same in every direction. Inside an interface the
pressure along the surface is lower than the pressure across it: the surface pulls inward along its own plane,
which is what a tension is. The pressure tensor of the whole box measures this, P\_zz across the surfaces and
P\_xx, P\_yy along them, from the forces between the atoms (the virial) and their velocities. Kirkwood and
Buff's mechanical route gives σ = (Lz/2)·\[P\_zz − (P\_xx + P\_yy)/2\], with Lz the whole box length and the
1/2 because the slab has two surfaces. Every sample of the tensor gives one value, and σ is their average over
the production run; nothing is pulled or moved, the slab is simply simulated at equilibrium. LAMMPS writes the
tensor every 10 fs, in double precision. OpenMM takes its samples on the fly every 20 fs as the energy change
of a tiny change of the surface area at constant volume, the same quantity; on a GPU with verified FP64 they
are evaluated in double precision every 40 fs in a second context, because mixed precision read σ about 0.3
mN/m high with LJ-PME. OpenMM also saves a frame every 1 ps, and `md surface-tension` evaluates the frames
again in double precision (a LAMMPS rerun where QuantaBench finds LAMMPS): the frame check. The report's σ is
the on-the-fly mean with its statistical error; the check's offset (on the fly − rerun, on the same frames) is
reported beside it as a separate systematic term with its own error, never added to it. The offset is the
precision bias of single- or mixed-precision samples, or an OpenMM-vs-LAMMPS difference when both are double
precision; its line is ok below half the statistical error or 1 % of σ, else warn. The rerun's own σ (25-50
times fewer samples, a much larger error bar) and the corrected value (on the fly − offset) are secondary
lines: `md surface-tension --sigma-estimator corrected|rerun` makes one of them the headline (default
`on-the-fly`), and `surface_tension.json` records which.

- **Good for:** Every slab: it needs no extra simulation, and its error bar comes from the same samples.
- **Watch out:** Single samples are very noisy (several mN/m each, mostly the bonds' vibrations), so the
  precision comes from many samples over a long run: 10 ns gave error bars of 0.4-1.1 mN/m for the
  perfluorocarbons (QuantaBench measured). A plain LJ cutoff makes σ too low ([Long-range dispersion and
  σ](#st-long-range)). When the frame check warns, compare σ with the rerun's and find out why before quoting
  either.
- **Cost:** No extra simulation with LAMMPS. With OpenMM on a Radeon RX 9060 XT the double-precision samples
  took the run from 115 ns/day (no samples) to 55 (docs/ENGINES.md, GPU-SCREEN-2); the frames' rerun runs on
  the CPU afterwards.
- **Dispersion:** The virial contains the long-range dispersion when the run has it (LJ-PME, pppm/disp); for a
  cutoff run the attraction beyond the cutoff is added afterwards as a tail ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** Not applicable.
- **See also:** [Long-range dispersion and σ](#st-long-range), [Error bars and the report's
  checks](#st-error-bars), [Pressure tensor, steered pull or test-area](#st-other-routes)
- **References:**
  - Kirkwood, Buff. The statistical mechanical theory of surface tension. J. Chem. Phys. 17, 338-343 (1949).
    [doi:10.1063/1.1747248](https://doi.org/10.1063/1.1747248)
- **Also found as:** `kirkwood-buff`, `pressure tensor`, `mechanical route`, `virial route`, `frame rerun`,
  `on-the-fly sigma`, `sigma from the pressure tensor`, `frame check`, `--sigma-estimator`, `sigma estimator`

<a id="st-long-range"></a>

### Long-range dispersion and σ

> Cutting the van der Waals attraction off at 12-16 Å makes σ too low: use LJ-PME or pppm/disp, or add a tail.

The van der Waals attraction between molecules (London dispersion, the r⁻⁶ term of the Lennard-Jones
potential) weakens with distance but never reaches zero. In a uniform liquid the part beyond a cutoff can be
added analytically (a tail correction), which is why bulk densities from cutoff runs are fine. In a slab half
the box is vacuum: a molecule at the surface misses the pull of the liquid beyond the cutoff, the very
attraction that makes the surface tension, so a cutoff lowers σ and also leaves the slab less dense than the
bulk. Full long-range dispersion sums r⁻⁶ by Ewald's method, as for charges: LJ-PME in OpenMM (on GPUs too)
and pppm/disp in LAMMPS (CPU only). The cheaper alternative is a long cutoff (16 Å) with the mean-field tail
for the slab's own density profile added afterwards. `md liquid-slab` picks a setting for the machine and the
purpose (`--long-range auto|ewald|cutoff`, `--purpose screen|reference`) and says why in README.txt.

- **Good for:** Full long-range dispersion: reference values, and every run where the machine affords it
  (OpenMM's LJ-PME on a GPU with FP64 is the default there). 16 Å + tail: a fast screen on GPUs without FP64,
  knowing that it reads low.
- **Watch out:** QuantaBench measured on C6F14 (OPLS-AA, 489 molecules; docs/ENGINES.md): converged full
  dispersion 12.62 ± 0.40 mN/m (measured: 12.23 ± 0.14); 16 Å + tail 11.41 (−9.6 %); 12 Å + tail 8.76 (−31 %),
  with the slab 4.7 % less dense than its bulk: the tail recovers only part of the gap. The k-space mesh
  matters as well: LAMMPS' own choice for a slab box gave a 2 x 2 x 8 dispersion mesh and σ 1.36 mN/m low, so
  QuantaBench sets the meshes from the box.
- **Cost:** On a CPU full dispersion is affordable (pppm/disp 5.85 ns/day on 8 threads, a 16 Å cutoff 3.9 on
  4); on a GPU, LAMMPS ran 16 Å + tail at 21 ns/day and OpenMM ran LJ-PME at 55-57 ns/day with
  double-precision samples.
- **Dispersion:** This entry. It is the same London attraction that [dispersion corrections](#dispersion) add
  to DFT.
- **Solvation:** Not applicable.
- **See also:** [σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor), [Dispersion corrections
  (D3, D3(BJ), D4, -D)](#dispersion), [Error bars and the report's checks](#st-error-bars), [Long-range
  interactions: PME, LJ-PME, pppm/disp, cutoff + tail](#md-long-range)
- **References:**
  - in 't Veld, Ismail, Grest. Application of Ewald summations to long-range dispersion forces. J. Chem. Phys.
    127, 144711 (2007). [doi:10.1063/1.2770730](https://doi.org/10.1063/1.2770730)
  - Ismail, Tsige, in 't Veld, Grest. Surface tension of normal and branched alkanes. Mol. Phys. 105,
    3155-3163 (2007). [doi:10.1080/00268970701779663](https://doi.org/10.1080/00268970701779663)
  - Isele-Holder, Mitchell, Ismail. Development and application of a particle-particle particle-mesh Ewald
    method for dispersion interactions. J. Chem. Phys. 137, 174107 (2012).
    [doi:10.1063/1.4764089](https://doi.org/10.1063/1.4764089)
- **Also found as:** `lj-pme`, `pppm/disp`, `long-range dispersion`, `lj tail`, `tail correction`, `cutoff +
  tail`, `ewald dispersion`

<a id="st-slab-vs-droplet"></a>

### Why a slab and not a droplet

> A flat film gives the planar σ that experiments measure; a nanometre drop's σ depends on its size and
> definitions.

Measurements report σ of a flat surface: a drop or a bubble millimetres across is flat on the scale of
molecules. A slab's surfaces are flat, so it gives that σ directly. A simulated drop is a few nanometres
across, and three things blur its σ. Its surface tension depends on the curvature: Tolman's σ(R) ≈ σ∞/(1 +
2δ/R), with a Tolman length δ whose size, and for simple liquids even its sign, is hard to pin down. The
Laplace equation ΔP = 2σ/R needs a radius, and with an interface 7-10 Å thick around a drop of a few
nanometres, where the surface is taken to lie is a choice that changes R noticeably. And the local pressure
inside a curved interface is not uniquely defined by the laws of mechanics (Schofield and Henderson), so a σ
computed from a drop's pressure profile depends on a convention; for a flat slab the integral that gives σ is
the same whatever the convention.

- **Good for:** Knowing when a drop is the right model: questions about curvature itself (nucleation, small
  drops and bubbles, the Tolman length), not the σ of a liquid.
- **Watch out:** A slab has its own artefacts, each checked or chosen: enough liquid between the two surfaces
  (the plateau check), a lateral box that limits the capillary waves ([Slab size and shape](#st-slab-size)),
  and 50 Å of vacuum per side so that the slab's periodic images do not feel each other.
- **Cost:** A drop needs more atoms for less: a C6F14 drop 10 nm across has about 30,000 atoms, in a box that
  is mostly vacuum but still covered by the long-range mesh, and several sizes are needed to extrapolate to a
  flat surface. A slab gives the planar σ from about 10,000 atoms.
- **Dispersion:** A drop needs full long-range dispersion as much as a slab does ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** Not applicable.
- **See also:** [Slab size and shape](#st-slab-size), [σ from the pressure tensor
  (Kirkwood-Buff)](#st-pressure-tensor)
- **References:**
  - Tolman. The effect of droplet size on surface tension. J. Chem. Phys. 17, 333-337 (1949).
    [doi:10.1063/1.1747247](https://doi.org/10.1063/1.1747247)
  - Schofield, Henderson. Statistical mechanics of inhomogeneous fluids. Proc. R. Soc. Lond. A 379, 231-246
    (1982). [doi:10.1098/rspa.1982.0015](https://doi.org/10.1098/rspa.1982.0015)
- **Also found as:** `droplet`, `drop`, `tolman length`, `laplace pressure`, `curvature`, `slab vs droplet`

<a id="st-other-routes"></a>

### Pressure tensor, steered pull or test-area

> Pressure tensor and test-area give σ; a steered pull gives the work to remove one molecule, not σ.

Both the [pressure tensor](#st-pressure-tensor) and the test-area method (Gloor, Jackson, Blas and de Miguel)
give σ of the slab at equilibrium. The test-area method makes small virtual changes of the surface area at
constant volume and takes σ from the free-energy change, σ = −(kT/ΔA)·ln⟨exp(−ΔU/kT)⟩, from an increase and a
decrease of the area that should agree. A steered pull drags one molecule with a moving spring from the liquid
through the surface into the vapour. Its work is not σ: σ is the free energy of making more surface, per unit
area, while the pull measures the free energy of taking one molecule out of the liquid, a desorption or
vaporization free energy. And a pull at a finite speed is not at equilibrium: part of its work is lost as
friction, so on average a pull's work exceeds the free energy, the more so the faster it pulls. Jarzynski's
equality, ΔF = −kT·ln⟨exp(−W/kT)⟩ over many pulls, or umbrella sampling (restrained windows along the path)
gives the free energy itself.

- **Good for:** Test-area: a second, independent estimate of σ from the same run, which reviewers ask for.
  Pulls and free-energy profiles: what σ does not give, such as the free energy of a PFAS molecule moving from
  water to the air-water interface.
- **Watch out:** In QuantaBench, OpenMM runs sample the test-area σ on the fly (`--ta-every`: by default every
  200 fs where the GPU has FP64 and the samples are evaluated in double precision, off elsewhere; ε = 2e-4;
  the nonbonded energy, molecules moved as wholes), reported beside the pressure-tensor σ: on a C6F14 slab
  with a 16 Å cutoff, 9.39 ± 0.49 against 8.95 ± 0.53 mN/m, both without the tail (docs/ENGINES.md).
  `quantabench-cli md test-area DIR` (SIGMA-TA) computes it afterwards on the frames any run saved, in double
  precision, for both engines, with 1-ns block errors and checks (the increase and the decrease agree, σ does
  not depend on ε, test area against pressure tensor); `md surface-tension` then shows it beside its σ. Its
  error bar is set by the number of independent frames, so for a precise value sample it on the fly in double
  precision on a GPU with FP64 (the default there). The steered MD of today (`md smd`, the Surface builder)
  pulls one rigid molecule off a frozen graphite slab in vacuum and reports the work and peak force of each
  pull. Jarzynski averages, umbrella sampling, and pulls of several molecules at once from both faces of a
  liquid slab (spaced farther apart than they interact, so one run gives several pulls) belong to the
  free-energy add-in on the roadmap (docs/ROADMAP.md).
- **Cost:** Test-area on the fly: three energies of the nonbonded terms per sample (about 36 ms for 10,000
  atoms in double precision on a consumer GPU: about 14 % more run time every 200 fs); afterwards (`md
  test-area`): a rerun of the saved frames on the CPU. A free energy from pulls: tens of pulls, or tens of
  umbrella windows, for one molecule.
- **Dispersion:** Each route needs the same long-range treatment as the slab ([Long-range dispersion and
  σ](#st-long-range)).
- **Solvation:** A molecule pulled out of water needs an explicit water box, which the pull does not have;
  films on water: [A film on water: surface tension and surface pressure](#md-water-film).
- **See also:** [σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor), [Comparing with experiment,
  and what a reviewer asks](#st-vs-experiment)
- **References:**
  - Gloor, Jackson, Blas, de Miguel. Test-area simulation method for the direct determination of the
    interfacial tension of systems with continuous or discontinuous potentials. J. Chem. Phys. 123, 134703
    (2005). [doi:10.1063/1.2038827](https://doi.org/10.1063/1.2038827)
  - Jarzynski. Nonequilibrium equality for free energy differences. Phys. Rev. Lett. 78, 2690-2693 (1997).
    [doi:10.1103/PhysRevLett.78.2690](https://doi.org/10.1103/PhysRevLett.78.2690)
- **Also found as:** `test-area`, `test area`, `test-area method`, `md test-area`, `steered md`, `steered
  pull`, `jarzynski`, `umbrella sampling`, `sigma-ta`, `pulling`

<a id="st-error-bars"></a>

### Error bars and the report's checks

> σ ± the standard error of 1-ns block means, with check lines; independent replicas give the honest error
> bar.

`md surface-tension` cuts the 10 ns of production into 1-ns blocks and gives σ ± the standard error of the
block means: neighbouring samples are correlated, so the scatter of block means, not of single samples,
measures the precision. The report adds the statistical inefficiency (correlated samples per independent one)
and a blocking curve, the error estimated with ever longer blocks, which should level off. Its check lines:
production of at least 7 ns (Tsige and Grest needed that much for perfluoroalkanes); the slab's middle within
1 % of the bulk NPT density (else the slab is too thin, not equilibrated, or a cutoff lowered its density);
the slab's centre drifting less than 5 Å; for OpenMM runs, the frame check, an offset reported beside σ ([σ
from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor)); the isotropy of the bulk and of the slab's
centre in every block ([Building the slab](#st-slab-build)); and a warning when the two halves of the
production disagree beyond their error bars. Beside the 1-ns error it gives two more for every σ: from 0.5-ns
blocks (twice as many, so a steadier error bar where the correlations die out within ~100 ps, as in most of
QuantaBench's runs) and from the blocking curve's plateau, read by a stated rule. `--sigma-error
half-blocks|plateau` (or the setting `engines.md_sigma_error`) makes one of them the headline; the default
stays the 1-ns blocks.

- **Good for:** Deciding whether a number is ready to quote, and with what uncertainty.
- **Watch out:** 1-ns blocks understate the error when σ itself drifts or fluctuates over a nanosecond or
  more: the blocking curve then still rises at the longest blocks, and the block means are correlated; in some
  of QuantaBench's perfluorocarbon slabs it did not level off within 10 ns. Independent replicas (a new
  `--seed`: another packing and new velocities) give an honest error, the standard deviation of their σ over
  √n. QuantaBench checked the block error that way on C8F18 in the default box: seven independent 388-molecule
  runs scattered with a standard deviation of 0.73 mN/m, against an average block error of 0.78, so there the
  1-ns block error held. It has been checked only for that box; wider or thicker slabs relax more slowly, and
  their block errors may be too small. And one run can still be off: of four C9F20 runs, three agreed (16.03 ±
  0.55 together) and one read 19.04 ± 0.52, 4 standard errors higher, though its ordering checks passed. A
  second run with a new seed shows such a disagreement; a single run cannot.
- **Cost:** Each replica is a whole run (13 ns; about 5 h on a consumer GPU with FP64). Replicas or a wider
  box for the same GPU time: [Slab size and shape](#st-slab-size).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [σ from the pressure tensor (Kirkwood-Buff)](#st-pressure-tensor), [Comparing with experiment,
  and what a reviewer asks](#st-vs-experiment), [Slab size and shape](#st-slab-size), [Block averaging and
  statistical inefficiency](#md-block-averaging)
- **References:**
  - Flyvbjerg, Petersen. Error estimates on averages of correlated data. J. Chem. Phys. 91, 461-466 (1989).
    [doi:10.1063/1.457480](https://doi.org/10.1063/1.457480)
  - Tsige, Grest. Surface tension and surface orientation of perfluorinated alkanes. J. Phys. Chem. C 112,
    5029-5035 (2008). [doi:10.1021/jp710678w](https://doi.org/10.1021/jp710678w)
- **Also found as:** `block error`, `block average`, `blocking curve`, `replicas`, `statistical inefficiency`,
  `sigma checks`, `surface tension report`

<a id="st-vs-experiment"></a>

### Comparing with experiment, and what a reviewer asks

> Compare with a measured σ at the same temperature, from a good source; then the questions a reviewer asks.

Compare at the run's temperature (σ falls by about 0.1 mN/m per K for organic liquids) and with the
measurement's own uncertainty. Measured values differ between sources: for C6F14 at 25 °C, NIST TRC's ThermoML
archive holds Freire et al.'s 12.23 ± 0.14 mN/m, while Jasper's 1972 compilation gives 11.44 from a 1952
measurement; older values can run low. ThermoML keeps each published data set with its compound, phase,
temperature, method and uncertainty, which makes it the first source to check; evaluated σ(T) correlations are
in TRC's Web Thermo Tables and DIPPR 801 (subscriptions). `--sigma-ref` and `--density-ref` record a measured
σ and density in the folder, and the report compares against them.

- **Good for:** Validating a force field before trusting its σ for molecules without data, and writing a
  result up. QuantaBench's own validation, [OPLS-AA/PF (oplsaa-pf)](#oplsaa-pf) with OpenMM's LJ-PME at 298 K
  in the default 40 Å box, against Freire et al.'s values in ThermoML (mN/m): C6F14 12.52 ± 0.39 against 12.23
  ± 0.14 (+2.4 %); C7F16 14.17 ± 0.38 against 13.55 ± 0.12 (+4.6 %); C8F18 16.15 ± 0.28, the mean of seven
  independent runs, against 14.47 ± 0.18 (+11.6 %); C9F20 16.03 ± 0.55, the mean of three runs that agree,
  against 15.39 ± 0.16 (+4.1 %); perfluoromethylcyclohexane 17.14 ± 0.78 against 15.10 ± 0.15 (+13.5 %);
  hexafluorobenzene 23.85 ± 1.06 against 22.02 ± 0.18 (+8.3 %). A single run's ± is its 1-ns block error
  ([Error bars and the report's checks](#st-error-bars)); the measured values carry their 95 % uncertainties.
  For an infinitely wide surface C8F18 extrapolates to 15.07 ± 0.33 (+4.2 %, [Slab size and
  shape](#st-slab-size)).
- **Watch out:** The questions a skeptical reviewer asks, the run that answers each, and what QuantaBench's
  C8F18 controls found: replicas (the run-to-run scatter, [Error bars and the report's
  checks](#st-error-bars)): seven runs with new seeds, packings and starts scattered by 0.73 mN/m (standard
  deviation), and every one read above ThermoML; box size (σ at twice the lateral area and more): the 40 Å box
  reads about 1 mN/m high ([Slab size and shape](#st-slab-size)); thickness (a bulk plateau at the bulk
  density): one slab twice as thick read 19.57 ± 1.66, and a second is under way, so this one is open; the
  start (another seed, `--orientation aligned` against the random default, a conformer ensemble or a
  melt-and-cool, with the isotropy checks): no effect on σ and no ordering ([Building the
  slab](#st-slab-build)); the estimator (the pressure tensor and the test-area method agree, with full
  long-range dispersion): the test area agreed within its larger error, 14.07 ± 1.14 against 14.83 ± 0.53 at
  four times the area; the time step: 2 fs gave the same σ as 1 fs ([Time step and
  constraints](#md-timestep)); the machine: runs on a Radeon RX 9060 XT (mixed precision, double-precision σ
  samples) and on an Apple M3 Max (single precision) did not differ significantly (two 2 fs runs on each:
  −0.40 ± 0.69 mN/m apart), but single-precision samples need the frame check ([Arithmetic precision on GPUs:
  single, mixed, double (FP64)](#md-precision)); temperature (σ(T) with the measured slope, not one point);
  and a published number reproduced with the same setup: QuantaBench's 16 Å + tail C6F14 slab gave 11.41 mN/m
  against Tsige and Grest's 11.25, which tests the method apart from the force field. Once these checks are
  done, a difference of a few percent from experiment is usually the force field's.
- **Cost:** Each check is a run: a σ(T) curve one run per temperature, a box-size check one run at twice the
  area (about twice the time).
- **Dispersion:** Compare full-dispersion σ with experiment; a cutoff σ with its tail reads low ([Long-range
  dispersion and σ](#st-long-range)).
- **Solvation:** Not applicable: a pure liquid against its own vapour; measurements are against air or the
  saturated vapour.
- **See also:** [Error bars and the report's checks](#st-error-bars), [Pressure tensor, steered pull or
  test-area](#st-other-routes), [Sugden parachor](#parachor-sugden)
- **References:**
  - Freire, Carvalho, Queimada, Marrucho, Coutinho. Surface tension of liquid fluorocompounds. J. Chem. Eng.
    Data 51, 1820-1824 (2006). [doi:10.1021/je060199g](https://doi.org/10.1021/je060199g)
  - Jasper. The surface tension of pure liquid compounds. J. Phys. Chem. Ref. Data 1, 841-1010 (1972).
    [doi:10.1063/1.3253106](https://doi.org/10.1063/1.3253106)
  - Tsige, Grest. Surface tension and surface orientation of perfluorinated alkanes. J. Phys. Chem. C 112,
    5029-5035 (2008). [doi:10.1021/jp710678w](https://doi.org/10.1021/jp710678w)
- **Also found as:** `compare with experiment`, `thermoml`, `reviewer questions`, `sigma reference`,
  `experimental surface tension`

## Concepts

<a id="bond-strengths"></a>

### Bond dissociation enthalpies

> The enthalpy of breaking a bond into two radicals: which bond of a molecule gives way first.

BDE = H(A•) + H(B•) − H(A-B) at 298.15 K in the gas phase. QuantaBench (Tools \> Bond strengths...,
`quantabench-cli bond-strengths`) breaks every single bond outside a ring, relaxes the molecule and each
fragment with [GFN2-xTB](#gfn2-xtb), takes the zero point and thermal terms from its frequencies and the
energies from a density functional through Psi4 (ωB97M-V/def2-TZVPPD by default) or from [g-xTB](#g-xtb). A
bare halogen atom gets its spin-orbit energy. For an anion the charge goes to the fragment that costs less.

- **Good for:** Finding the weakest bond and ranking the bonds of similar molecules; the C-C, C-F and C-H
  bonds of PFAS. With ωB97M-V the mean absolute error over 18 bonds with well-known heats of formation is 1.1
  kcal/mol, with M06-2X 1.4, with ωB97X-D 2.5 (nearly all too low) and with g-xTB 3.6
  (docs/BOND\_STRENGTHS.md).
- **Watch out:** Bonds in rings, double bonds and dative bonds are left out. The radicals keep the conformer
  they are cut from. A strength is not a rate: a reaction in water, on a catalyst or with an electron or a
  radical added takes other paths, and a bond is much weaker once the molecule has taken up an electron. Two
  bonds closer than about 2 kcal/mol can't be told apart.
- **Cost:** One GFN2-xTB optimization with frequencies and one energy per fragment: about a minute with g-xTB,
  minutes to hours with DFT.
- **Dispersion:** Of the functional chosen; ωB97M-V has its own (VV10).
- **Solvation:** No: gas phase.
- **See also:** [g-xTB](#g-xtb), [ωB97M-D3(BJ) / ωB97M-V](#wb97m), [M06-2X](#m06-2x)
- **References:**
  - Ruscic, Bross. Active Thermochemical Tables (ATcT) values based on ver. 1.202 of the Thermochemical
    Network. Argonne National Laboratory (2024).
    [doi:10.17038/CSE/2440256](https://doi.org/10.17038/CSE/2440256)
  - Lorpaiboon, Ho. High-Level Quantum Chemical Prediction of C-F Bond Dissociation Energies of Perfluoroalkyl
    Substances. J. Phys. Chem. A 127, 7943-7953 (2023).
    [doi:10.1021/acs.jpca.3c04750](https://doi.org/10.1021/acs.jpca.3c04750)
- **Also found as:** `bde`, `bond dissociation energy`, `bond dissociation enthalpy`, `homolysis`, `bond
  strength`

<a id="dispersion"></a>

### Dispersion corrections (D3, D3(BJ), D4, -D)

> Adds the London attraction most density functionals miss: it matters for folded chains, stacking,
> conformers.

London dispersion is the attraction between atoms that are close but not bonded, from correlated fluctuations
of their electrons; it falls off as 1/R⁶. Common functionals (B3LYP, PBE0) describe it poorly, so a correction
adds damped −C6/R⁶ and −C8/R⁸ terms over atom pairs. D3 makes the C6 coefficients depend on each atom's
coordination number; '(BJ)' is Becke-Johnson damping, which keeps a finite attraction at short distance
instead of switching it off (zero damping, D3(0)). D4 makes them depend on atomic charges too. The '-D' of
ωB97X-D is Chai and Head-Gordon's own older pairwise term; VV10 (in ωB97M-V) is a nonlocal functional for the
same effect.

- **Corrects:** The London dispersion attraction most functionals and HF miss: without it, folded conformers,
  stacked rings and touching chain segments come out too high.
- **Use for:** Every DFT conformer energy: pick a level with -D3(BJ), -D4, -D or -V.
- **Avoid for:** Nothing: it costs milliseconds. The Spartan B3LYP and PM6 results QuantaBench is validated
  against have none, which is the cautionary case.
- **Good for:** In QuantaBench: AIMNet2 (D3(BJ)), GFN2-xTB and GFN-FF (D4), GFN1-xTB (D3(BJ)), PM6-D3H4X (D3),
  PM7 (built in), ωB97X-D (-D), B3LYP-D3(BJ) and PBE0-D3(BJ). None in plain B3LYP, HF or r2SCAN as listed;
  M06-2X only at medium range.
- **Watch out:** A functional without one, like plain B3LYP in Spartan's runs, lacks the attraction between
  chain segments that touch, so it tends to favour extended conformers over folded ones ([B3LYP (no
  dispersion)](#b3lyp)). For PFAS ions in water, GFN2/ALPB (D4) and Spartan's B3LYP/C-PCM disagree on folded
  vs extended conformers by tens of kJ/mol (VAL-3). A DFT test found dispersion only a small part of that
  (D3(BJ): about 10 kJ/mol): ωB97X-D and B3LYP-D3(BJ) also put Spartan's pick below GFN2's in most of those
  ions, and GFN2/ALPB is the outlier.
- **Cost:** Negligible: milliseconds even for large molecules.
- **Dispersion:** This entry.
- **Solvation:** Not applicable.
- **See also:** [B3LYP (no dispersion)](#b3lyp), [B3LYP-D3(BJ)](#b3lyp-d3bj), [ωB97X-D](#wb97x-d),
  [GFN2-xTB](#gfn2-xtb)
- **References:**
  - Grimme, Hansen, Brandenburg, Bannwarth. Dispersion-corrected mean-field electronic structure methods.
    Chem. Rev. 116, 5105-5154 (2016).
    [doi:10.1021/acs.chemrev.5b00533](https://doi.org/10.1021/acs.chemrev.5b00533)
  - Grimme, Antony, Ehrlich, Krieg. A consistent and accurate ab initio parametrization of density functional
    dispersion correction (DFT-D) for the 94 elements H-Pu. J. Chem. Phys. 132, 154104 (2010).
    [doi:10.1063/1.3382344](https://doi.org/10.1063/1.3382344)
  - Caldeweyher, Ehlert, Hansen, Neugebauer, Spicher, Bannwarth, Grimme. A generally applicable atomic-charge
    dependent London dispersion correction. J. Chem. Phys. 150, 154122 (2019).
    [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222)
- **Also found as:** `d3`, `d3bj`, `d3(bj)`, `d4`, `d2`, `london dispersion`, `-d`, `vv10`, `dispersion
  correction`, `becke-johnson`

<a id="single-point"></a>

### Single point vs optimization

> A single point computes the energy at a fixed geometry; an optimization first moves the atoms to a minimum.

A single point is one SCF at the given coordinates: cheap, and the result belongs to that geometry, not to the
method's own minimum. An optimization repeats energy-and-gradient steps until the forces vanish, so the
geometry and the energy are consistent at one level. 'B3LYP/6-311+G\*\*//MMFF' means a B3LYP single point at
an MMFF geometry; Spartan's water numbers are of that kind.

- **Good for:** Single points: properties at a trusted geometry, or re-ranking many conformers cheaply.
  Optimizations: final structures, and frequencies (which need a minimum at the same level).
- **Watch out:** Ranking conformers by single points at another method's geometries mixes two levels: a
  conformer that would relax a lot at the higher level is ranked too high. In Psi4 with PCM, optimizations run
  in the gas phase (no analytic PCM gradients).
- **Cost:** An optimization costs one energy and gradient per step, often tens of steps for a flexible
  molecule.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [CREST level: GFN2-xTB // GFN-FF](#crest-gfn2--gfnff), [Spartan B3LYP/6-311+G\*\* (C-PCM
  water)](#spartan-b3lyp)
- **Also found as:** `single point`, `optimization`, `optimize`, `energy`, `sp`, `opt`, `//`

<a id="boltzmann"></a>

### Boltzmann weighting

> Weights each conformer by exp(−ΔE/RT): at 298 K a conformer 1.36 kcal/mol up gets a tenth of the weight.

QuantaBench gives each kept conformer the weight w = exp(−ΔE/RT) / Σ exp(−ΔE/RT), with ΔE its refinement
energy above the lowest conformer and T the Temperature setting (298.15 K by default). The Boltzmann-averaged
descriptors (`dipole_debye_boltz` and the other `*_boltz` columns) use these weights. RT is 0.593 kcal/mol
(2.48 kJ/mol) at 298 K, so a conformer 4.1 kcal/mol up gets 1/1000 of the lowest's weight.

- **Good for:** Descriptors of flexible molecules, whose volume, area and dipole change between conformers.
- **Watch out:** The weights use electronic energies at the refinement level (in a solvent, including the ALPB
  or COSMO solvation energy), not free energies with vibrational entropy. An error of 1-2 kcal/mol in a
  relative energy changes a weight by a factor of 5-30, so an average is only as good as the ranking.
  Conformers outside the energy window are dropped before weighting.
- **Cost:** Free.
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [RDKit ETKDGv3 + MMFF94s](#rdkit-etkdg), [CREST iMTD-GC](#crest)
- **Also found as:** `boltzmann`, `boltzmann average`, `weights`, `conformer weights`

<a id="homo-lumo"></a>

### HOMO and LUMO energies

> xTB and PM6/PM7 orbital energies are trend descriptors: use them to rank molecules, not as absolute
> energies.

The HOMO and LUMO are the highest occupied and the lowest unoccupied molecular orbitals. In Hartree-Fock,
−ε\_HOMO approximates the ionization energy (Koopmans' theorem); in DFT, and even more in minimal-basis tight
binding, orbital energies depend strongly on the method. The GFN methods were fitted to geometries,
frequencies and noncovalent energies, not to orbital energies.

- **Good for:** QSAR descriptors within one method and one phase; comparing families of molecules.
- **Watch out:** Methods are offset from each other by electronvolts. In QuantaBench's 300-molecule validation
  GFN2's LUMO sits about 5.5 eV below PM6's and its HOMO 1.1 eV below, so its gap is 4.4 eV smaller, though
  the two correlate (r 0.80-0.88; docs/dev/BACKLOG.md, VAL-3). Use one method for a whole data set. In the gas
  phase the HOMO of a multiply charged anion can lie above zero (unbound).
- **Cost:** Free with any SCF method (xTB, NDDO, DFT).
- **Dispersion:** Not applicable.
- **Solvation:** The solvent shifts orbital energies: compare within one phase.
- **See also:** [GFN2-xTB](#gfn2-xtb), [Spartan PM6](#spartan-pm6), [Hartree-Fock (HF)](#hf)
- **References:**
  - Koopmans. Über die Zuordnung von Wellenfunktionen und Eigenwerten zu den einzelnen Elektronen eines Atoms.
    Physica 1, 104-113 (1934).
    [doi:10.1016/S0031-8914(34)90011-2](https://doi.org/10.1016/S0031-8914%2834%2990011-2)
  - Bannwarth, Ehlert, Grimme. GFN2-xTB, an accurate and broadly parametrized self-consistent tight-binding
    quantum chemical method with multipole electrostatics and density-dependent dispersion contributions. J.
    Chem. Theory Comput. 15, 1652-1671 (2019).
    [doi:10.1021/acs.jctc.8b01176](https://doi.org/10.1021/acs.jctc.8b01176)
- **Also found as:** `homo`, `lumo`, `gap`, `homo-lumo gap`, `orbital energies`

<a id="gcp"></a>

### Basis-set superposition error and gCP

> In a small basis, touching atoms borrow each other's functions and bind too strongly; gCP corrects that.

In a finite basis set the electrons of one atom can use the functions centred on its neighbours. Two parts of
a molecule that touch are then bound a little too strongly: the basis-set superposition error (BSSE). It is
largest in small basis sets and makes folded, compact conformers too low. The counterpoise correction (Boys
and Bernardi) removes it for complexes; gCP (Kruse and Grimme) is a cheap geometric estimate that also works
within one molecule, and the [-3c composites](#r2scan-3c) include it.

- **Corrects:** Basis-set superposition error: folded conformers and complexes bound too strongly in a small
  basis.
- **Use for:** Small-basis DFT and HF; built into the -3c composites.
- **Good for:** Knowing why def2-SVP and 6-31G\* lean toward compact conformers, and why r2SCAN-3c needs no
  larger basis.
- **Watch out:** QuantaBench measured the small-basis lean against r2SCAN-3c: ωB97X-D/def2-SVP in PCM favours
  compact conformers by +15.0 ± 2.4 kJ/mol per Å of radius of gyration for PFAS ions and +7.8 ± 1.0 for
  non-fluorinated ions; in the gas phase +3.7 ± 1.9 against def2-TZVP for neutrals, 1-2 kJ/mol across their
  pools (docs/VALIDATION.md, RANK-1b). For anions part of it is the missing diffuse functions. The QM stage
  has no gCP option: use a diffuse or triple-zeta basis instead.
- **Cost:** gCP itself costs nothing; a larger basis does (def2-SVPD about 3x, def2-TZVP about 7x def2-SVP).
- **Dispersion:** Not applicable.
- **Solvation:** Not applicable.
- **See also:** [r2SCAN-3c and the -3c composites](#r2scan-3c), [def2-SVP](#def2-svp),
  [def2-SVPD](#def2-svpd), [Basis sets (what the names mean)](#basis-sets)
- **References:**
  - Kruse, Grimme. A geometrical correction for the inter- and intra-molecular basis set superposition error
    in Hartree-Fock and density functional theory calculations for large systems. J. Chem. Phys. 136, 154101
    (2012). [doi:10.1063/1.3700154](https://doi.org/10.1063/1.3700154)
  - Boys, Bernardi. The calculation of small molecular interactions by the differences of separate total
    energies. Some procedures with reduced errors. Mol. Phys. 19, 553-566 (1970).
    [doi:10.1080/00268977000101561](https://doi.org/10.1080/00268977000101561)
- **Also found as:** `bsse`, `basis set superposition error`, `counterpoise`, `counterpoise correction`

<a id="conformer-ranking"></a>

### Ranking conformers (which level picks the lowest)

> Which method decides the lowest conformer: QuantaBench's measured choices by phase and molecule class.

After the refinement, the rank step (`--rank`, Settings: the Conformer ranking page) gives every refined
conformer a single point at the rank level, at its refined geometry. Those energies set the lowest conformer,
the rank window (30 kJ/mol by default) and the Boltzmann weights, and so every descriptor taken from the
lowest conformer or the ensemble (dipole, `xtb_*`, frequencies, the QM stage's conformers). Before the rank
step only RMSD duplicates are pruned, never by refinement energy. A method can give good geometries and still
rank conformers poorly, because conformer energy differences are a few kJ/mol and its errors can be larger.
QuantaBench measured cheap rankers against DFT references on conformer pools of PFAS and non-fluorinated
molecules (RANK-1, RANK-1b), and the rank step reproduces those picks (RANK-2).

- **Good for:** Choosing the rank level. `auto` (the default) ranks by phase: in water [g-xTB](#g-xtb) gas + a
  GFN1-xTB CPCM ΔG\_solv (`gxtb+cpcm`; 38 of 40 neutrals and 12 of 13 PFAS ions within 4 kJ/mol of
  r2SCAN-3c/PCM), falling back to AIMNet2 + that term and then the refinement; in the gas phase AIMNet2 (39 of
  40 non-fluorinated neutrals, 18 of 20 PFAS), else g-xTB (40 of 40, 18 of 20), else the refinement. `refine`
  keeps the refinement's energies (fine for pure hydrocarbons: GFN2-xTB 12 of 12); `qm` ranks every conformer
  at the QM stage's level (docs/VALIDATION.md, RANK-1b; docs/CHOOSING\_METHODS.md).
- **Watch out:** GFN2-xTB ranks polar molecules poorly in water (16 of 28 polar organics, 14 of 20 neutral
  PFAS with ALPB) and PFAS ions no better than a random pick in every solvent model (0 of 13 against
  r2SCAN-3c, 4 of 17 against ωB97X-D/def2-SVP); its 6 kcal/mol window dropped DFT's lowest in 6 of 17 ions
  (RANK-1), so do not rank polar molecules with `refine`. No cheap ranker did well on non-fluorinated ions in
  water (5 of 8, flat pools). Where descriptors must be at DFT quality, a QM stage on the rank step's lowest
  conformers checks it (r2SCAN-3c or a diffuse basis in PCM, not def2-SVP; RANK-1b).
- **Cost:** A single point per conformer at the rank level: in water 0.3-1.3 s per conformer on one thread for
  g-xTB + CPCM (most of it the CPCM SCF), about 0.1 % of a DFT single point; in the gas phase 0.1 s for g-xTB
  and 0.01 s for AIMNet2 (after a few seconds to load its model once per process); minutes per conformer for
  DFT (RANK-2).
- **Dispersion:** Not applicable.
- **Solvation:** In water the rank level needs a solvation term: g-xTB in the gas phase alone picked within 4
  kJ/mol in 11 of 17 PFAS ions, with the GFN1-xTB CPCM term 13 (RANK-1).
- **See also:** [GFN2-xTB](#gfn2-xtb), [AIMNet2](#aimnet2), [g-xTB](#g-xtb), [PCM (IEF-PCM, C-PCM)](#pcm),
  [Boltzmann weighting](#boltzmann)
- **Also found as:** `conformer ranking`, `ranking`, `rank step`, `rank-2`, `lowest conformer`, `rank method`,
  `rank_method`, `rank window`

<a id="protonation"></a>

### Protonation state at pH

> Acids lose and bases gain a proton at the run's pH (built-in rules); the charge then sets everything after.

Before the conformer search QuantaBench neutralizes each structure, then applies a small table of acid and
base sites with typical pKa values at the pH setting (7 by default): carboxylic, sulfonic and phosphonic acids
lose a proton, aliphatic amines and amidines gain one, and perfluoroalkyl sulfonamides (pKa about 6.5) lose
their N-H proton. Dimorphite-DL can replace the table. `--no-protonate` keeps the charges as drawn.

- **Good for:** Water runs of acids and bases, where the ion is the species present.
- **Watch out:** One state per molecule, the one the rule's pKa makes dominant; near a pKa both forms matter,
  and sulfonamide pKa values vary with substitution. With `--no-protonate` a record drawn with the proton in
  the wrong place keeps it: one ion of the DFT conformer test was drawn with the proton on its sulfonamide N,
  183 kJ/mol (ωB97X-D/PCM) above the amine-protonated cation (docs/VALIDATION.md).
- **Cost:** Free.
- **Dispersion:** Not applicable.
- **Solvation:** The charge state is chosen for water at that pH; a gas-phase run of the same ion stays
  charged.
- **See also:** [Gas phase](#gas-phase), [Implicit solvation](#solvation)
- **Also found as:** `ph`, `pka`, `charge state`, `tautomer`, `protonation state`

<a id="auto"></a>

### Auto (best available)

> Takes the best installed engine for the molecule's elements: AIMNet2, then GFN2-xTB, then GFN1-xTB, then
> MMFF94s.

QuantaBench tries AIMNet2, GFN2-xTB (dxtb, then tblite, then the xtb program) and GFN1-xTB in that order and
takes the first one that is installed and has parameters for every element. With a solvent it tries the
engines that can model it first. When it passes over an engine for a molecule, the notes say why.

- **Good for:** Mixed batches where some molecules have elements AIMNet2 lacks (Sn, Hg, metals).
- **Watch out:** Molecules of one batch can end up at different levels: check the method column of summary.csv
  before comparing energies or dipoles. With a solvent, AIMNet2 and dxtb (gas phase only) move behind tblite
  and xtb.
- **Cost:** That of the engine it takes.
- **Dispersion:** That of the engine it takes (all candidates have one).
- **Solvation:** Prefers an engine with a solvent model when a solvent is set.
- **See also:** [AIMNet2](#aimnet2), [GFN2-xTB](#gfn2-xtb), [GFN1-xTB](#gfn1-xtb), [MMFF94s](#mmff94s)
- **Also found as:** `auto (best available)`, `best available`
