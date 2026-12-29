# Engines

QuantaBench computes energies and properties with several engines. The in-process ones (MMFF, dxtb,
AIMNet2, tblite) are Python packages. The external ones (xtb, CREST, MOPAC, Psi4) are separate
programs that run as subprocesses: their OpenMP and BLAS stay out of PyTorch's way, a crash cannot take
the GUI down, a run can be cancelled by killing the process tree, and Linux-only programs can run
through WSL on Windows. `quantabench-cli doctor` lists what it found and where.

This page is about installing and running the engines. What each method is, what it is good and bad at, and
what it costs (GFN2-xTB, ωB97X-D, def2-SVP, ALPB, dispersion corrections, ...) is in [METHODS.md](METHODS.md),
the same text as Help > Methods guide... and `quantabench-cli methods NAME`.

| Engine key | What | Family | Runs | Solvent | Windows | Notes |
|---|---|---|---|---|---|---|
| `mmff` | MMFF94s / UFF (RDKit) | force field | in process | none | yes | conformer pre-optimization |
| `gfn1-xtb` | GFN1-xTB (dxtb) | tight binding | in process, CPU/GPU | none | yes | batched on GPU |
| `gfn2-xtb` | GFN2-xTB (dxtb + libcint) | tight binding | in process | none | dxtb fork | PyPI dxtb: Linux/WSL with `tad-libcint<0.4`; fork: all OSes (below) |
| `aimnet2` | AIMNet2 (ωB97M-D3 ML) | ML potential | in process, CPU/GPU (CUDA: stock aimnet; ROCm, MPS: Warp-free `aimnet_torch`) | none | yes | weights download |
| `tblite-gfn2`, `tblite-gfn1` | GFN-xTB (tblite) | tight binding | in process | ALPB, GBSA, CPCM | yes (fork wheel) | GFN2 without libcint |
| `xtb-gfn2`, `xtb-gfn1`, `gfnff` | the xtb program | tight binding / force field | external | ALPB, GBSA | yes | native optimizer |
| `mopac-pm7`, `mopac-pm6` | PM7, PM6-D3H4X (MOPAC) | semi-empirical | external | COSMO | yes | energy = ΔHf |
| CREST | iMTD-GC conformer search | conformers | external | ALPB | via WSL | `--conformers crest`; macOS: the fork build, not conda-forge's (below) |
| Psi4 | DFT/HF QM stage | DFT | external (own env) | PCM | yes | `--qm wb97x-d/def2-svp` |
| g-xTB (`gxtb`) | the official g-xTB build of xtb | tight binding | external | (its own: provisional, not used) | yes | the rank step only (`--rank`), not a refinement engine (below) |

`method="auto"` tries AIMNet2 > GFN2-xTB (dxtb) > GFN2-xTB (tblite) > GFN2-xTB (xtb) > GFN1-xTB > MMFF,
and with a solvent prefers the engines that can model it. When it passes an installed engine over for a
molecule's elements, the notes say so ("auto: AIMNet2 (ML, wB97M-D3) has no parameters for Sn; using
GFN2-xTB (dxtb + libcint)"), so a batch that mixes levels of theory is visible in `summary.csv`.

## The rank step: which level ranks the conformers (`--rank`, RANK-2)

After the refinement every refined conformer gets a single point at the **rank level**, at its refined geometry.
Those energies decide the lowest conformer, the rank window and the Boltzmann weights, so every descriptor taken from
the lowest conformer or the ensemble follows the rank level: `dipole_debye_best` and `_boltz`, the 3D `_best` and
`_boltz` descriptors, the `xtb_*` properties, the frequencies and the QM stage's `--qm-top` conformers. Before the
rank step the refined conformers are pruned only as RMSD duplicates (`--rmsd`), never by their refinement energy; the
rank window (`--rank-window`, default 30 kJ/mol, Settings: the Conformer ranking page, in the display unit) prunes
after it. Why: GFN2-xTB ranks polar molecules poorly and PFAS ions no better than a random pick, and its
6 kcal/mol window dropped DFT's lowest conformer in 6 of 17 PFAS ions (docs/VALIDATION.md, RANK-1 and RANK-1b).

| `--rank` | Energies | Engines |
|---|---|---|
| `auto` (default) | by phase: in a solvent `gxtb+cpcm`, else `aimnet2+cpcm`, else `refine`; in the gas phase `aimnet2` when its 14 elements, the charge and a closed shell take the molecule, else `gxtb`, else `refine` | as below |
| `refine` | the refinement method's, pruned with `--window` (QuantaBench before RANK-2) | the refinement's |
| `gxtb+cpcm` | g-xTB gas + ΔG_solv = E(GFN1-xTB CPCM) − E(GFN1-xTB gas) at the same geometry, in the run's solvent; in the gas phase `gxtb` | g-xTB, tblite (ddX) |
| `gxtb` | g-xTB in the gas phase | g-xTB |
| `aimnet2` | AIMNet2 in the gas phase (the refinement's own energies when it refined with AIMNet2) | AIMNet2 |
| `aimnet2+cpcm` | AIMNet2 + the same ΔG_solv; in the gas phase `aimnet2` | AIMNet2, tblite |
| `qm` | the QM stage's level (`--qm`) on every conformer; the QM stage then runs once, as the rank step | Psi4 |

- **Fallbacks.** A level that cannot run for a molecule (a program missing or not starting, elements outside its
  parameters, an open shell for AIMNet2, no `--qm` for `qm`) falls back: `auto` down its list, an explicit level to
  `refine`. The molecule's notes say why ("rank auto -> aimnet2+cpcm: g-xTB not found: ..."), and `summary.csv`
  `rank_level` gives the level each molecule used. A conformer whose single point fails is left out (noted); when
  every one fails, or the step raises, the molecule is ranked at the refinement level and goes on.
- **Outputs.** `summary.csv`: `rank_method` (asked), `rank_level` (used), `rank_energy_eV` (the pick's),
  `rank_pick_changed` (the pick differs from the refinement's lowest), `rank_n_pool`; `descriptors.csv`:
  `rank_method` (the level used). Per conformer (`<id>_summary.json`, the SDF's `QB_RankEnergy_eV`,
  `QB_RefineRelEnergy_kcal` and `QB_RankLevel`, the GUI's conformer table): `rank_energy_ev` and `refine_rel_kcal`;
  `rel_kcal` and the weight follow the rank level, `energy_ev` stays the refinement's. `<id>_summary.json` `rank`:
  the level asked and used, every pooled conformer with its refinement and rank energies and the terms (g-xTB, GFN1
  gas and CPCM, ΔG_solv), kept or not, the pick, whether it changed and where it sat in the refinement's order, the
  engines (g-xTB release, platform, SHA-256 and xtb version line), threads and seconds. Phase notes in a solvent run:
  `rank: g-xTB + CPCM(GFN1, water)`.
- **Run timings.** A `rank` stage in `telemetry_stages`, its engine naming the g-xTB build ("g-xTB 2.0.1 (sha256
  c2af5f3db917) + tblite 0.8.0 GFN1-xTB CPCM (ddX, water)"); `telemetry_runs.engines_json` records the build in
  full, and `config_json` the rank method and window.
- **Threads.** g-xTB runs with the molecule's threads (`OMP_NUM_THREADS`; a lane's, usually 1); the GFN1-xTB terms
  run in a helper process with the same threads (below); AIMNet2 on the run's device.
- **The CPCM helper process (FAIL-1).** tblite 0.8.0's ddX CPCM solver corrupts the heap at some geometries. The
  process then dies: on Windows with exit code 0xC0000374 (STATUS_HEAP_CORRUPTION), on Linux with glibc's
  "malloc(): invalid size". In the QSAR tranches it killed the lane, and six molecules were marked failed after two
  crashes each (b03, b10, b12, b15 water). So the GFN1-xTB gas and CPCM terms are computed in a helper process
  (`chem.cpcm_worker`): one per process (per lane), kept for the following molecules and started again after a crash.
  - A crash loses that conformer's term only. Its rank energy is left out with a note ("rank: conformer 6 has no
    aimnet2+cpcm energy (HelperCrashed: ...)"), and the molecule goes on.
  - The helper takes about 0.2 s to start on Linux and runs at the run's priority.
  - `QUANTABENCH_CPCM_IN_PROCESS=1` computes the terms in the process instead, as before FAIL-1.
- **Cost** (the workstation, 1-thread lanes at idle priority, RANK-2 integration check): g-xTB about 0.1 s per single point for
  20-40 atoms, the program's start included; the GFN1-xTB gas + CPCM pair 0.2-1.2 s (the ddX CPCM SCF is most of it;
  one calculator per molecule restarts from the previous conformer's wavefunction); AIMNet2 0.01 s, after 5-8 s to
  load its model once per process. For PFAS and other ions in water with up to 20 refined conformers that was 14 s
  per molecule (median of 8; 0.76 s per conformer), 0.7 times the GFN2-xTB/ALPB refinement's own time; in the gas
  phase 0.07 s (median of 10 neutrals), plus the model load once per lane.
- **Cache.** The g-xTB and tblite energies are cached per conformer (geometry rounded to 1e-6 Å, charge, spin,
  solvent and the engine's build) in `rank_singlepoints.sqlite` in the per-machine cache folder
  (`QUANTABENCH_CACHE_DIR`; never the run folder or the settings), so a molecule computed again after an
  interruption, a time limit or a crashed lane reuses them.
- **Resume.** `rank_method` and `rank_window_kj` are science settings: resuming with another value is refused unless
  forced. A run folder from before RANK-2 has no `rank_method` and resumes as `refine`, unchanged (`build --resume`
  and the GUI take it from the folder); the rank window does not count while both sides rank at `refine`.
- **Several machines.** `grid build` with `--rank auto` warns: a machine without g-xTB or AIMNet2 falls back to
  another level (`rank_level` shows it). Install the same rank engines everywhere, or pass `--rank` explicitly.

## g-xTB (`gxtb`, the rank step)

[g-xTB](https://github.com/grimme-lab/g-xtb) (Froitzheim, Müller, Hansen, Grimme, 2025) is a tight-binding method
fitted toward ωB97M-V/def2-TZVPPD for H to Lr. Release v2.0.1 (2026-05-14) is the official build of the xtb program
(a modified xtb 6.7.1 with a modified tblite) run with `--gxtb`; its release notes call it "a preliminary release for
testing purposes" whose parameters are still being optimized. QuantaBench uses it for the rank step only
(`chem/eng_gxtb.py`), not as a refinement engine.

- **Finding it.** Its executable is also called `xtb`, so it is its own program entry, `gxtb`: this machine's path
  in the settings (`quantabench-cli settings --engine-path gxtb=/path/to/bin/xtb`, which the installers run), else
  `QUANTABENCH_GXTB`, else a program named `gxtb` on PATH or in a conda environment. A plain `xtb` is never taken for
  it. `doctor` shows the build ("g-xTB 2.0.1 (sha256 ...)", or "unknown build").
- **The command.** `xtb calc.xyz --gxtb --chrg Q --norestart`, plus `--uhf N` only for open shells (any `--uhf`, even
  0, switches g-xTB to an unrestricted wavefunction); the energy is the `:: total energy` line (v2.0.1 exits with an
  error when the SCF does not converge, and writes no `xtbout.json`). `OMP_STACKSIZE` is capped at 1G (the Windows
  build's libgomp rejects 4G), and the executable's folder goes first on PATH (the Windows DLLs). This is RANK-1's
  command (`scratch/rank1/cands.py`), with `--norestart` so a cached energy does not depend on the conformer before.
- **Builds** (v2.0.1, all checked 2026-11-11; the installers pin the archive's SHA-256, `KNOWN_BUILDS` the
  executable's, which every molecule's `rank` record and the run's telemetry name):

  | Platform | Asset | Archive SHA-256 | Executable SHA-256 | Status |
  |---|---|---|---|---|
  | Windows x86-64 | `xtb-6.7.1-gxtb-140526-windows-x86_64.zip` | `fa6d6491…ca41830` | `c2af5f3d…e926cff6` | runs (the workstation; RANK-1's build) |
  | Linux x86-64 | `xtb-6.7.1-gxtb-140526-linux-x86_64.tar.xz` | `cdfb8116…6d9e5c` | `1b4e30b6…f8121cd26` | runs (statically linked; the cloud test VM) |
  | macOS arm64 | `xtb-6.7.1-gxtb-140526-macos-arm64.tar.gz` | `035a37f2…1e098af` | `874673d1…a7979bf` | runs once `lib/libgcc_s.1.1.dylib` is added (below) |
  | macOS x86-64 | `xtb-6.7.1-gxtb-140526-macos-x86_64.tar.gz` | `3f5f7ee8…e3b62` | `e0616f9b…593e62e` | not run (no Intel Mac) |

  The full hashes are in `scripts/fork-packages.json` and `chem/eng_gxtb.py`. The three builds that ran give the
  same energies to 1e-12 Eh (water −76.437513740591 Eh, acetate −228.551690416626 Eh).
- **macOS arm64.** The archive's `libgfortran.5.dylib` needs `@rpath/libgcc_s.1.1.dylib`, which the archive does not
  ship: on a Mac without Homebrew's gcc, dyld stops the program at once. `install_macos.sh --with-engines` copies
  conda-forge's `libgcc_s.1.1.dylib` from the `qb-tools` environment into the build's `lib` folder (or Homebrew's,
  `brew install gcc`). `DYLD_FALLBACK_LIBRARY_PATH` is no way around it: macOS drops `DYLD_*` variables when a
  protected program such as `nice` starts the next one. QuantaBench checks that the program starts (`xtb --version`,
  once per process) and otherwise treats g-xTB as missing, so `auto` falls back to AIMNet2 + CPCM, then the
  refinement, with a note.
- **License.** The grimme-lab/g-xtb repository is GPL-3.0; xtb itself is LGPL-3.0. QuantaBench (MIT) never bundles or
  links it: the installers download the official build to the user's programs folder, and QuantaBench runs it as the
  user's own separate program, as with Open Babel.
- **Installers.** `--with-engines` (`-WithEngines` on Windows) downloads the platform's build from
  `scripts/fork-packages.json` ("programs" > "gxtb"), checks its SHA-256, unpacks it under the per-user programs folder
  (`%LOCALAPPDATA%\QuantaBench\programs`, `~/Library/Application Support/QuantaBench/programs`,
  `~/.local/share/QuantaBench/programs`) and sets it as this machine's `gxtb` path.

## Elements, salts, metals, charge and spin

| Engine | Elements |
|---|---|
| AIMNet2 | H, B, C, N, O, F, Si, P, S, Cl, As, Se, Br, I |
| GFN1/GFN2-xTB (dxtb, tblite, xtb), GFN-FF | H to Rn (Z = 1-86) |
| MMFF94s | organic elements and common ions; **UFF** takes over for the rest (Sn, Hg, hypervalent iodine, B, radicals), noted in the results and in the `forcefield` column |

What the standardization does with research records (every step is in the molecule's notes):

- **Counter-ions.** The largest fragment is kept and the others are named in the notes and in the
  `removed_fragments` column (`[Na+]`, `2 x [Br-]`, a second copy of the parent, a co-crystallized acid).
  Bonds to alkali and alkaline-earth metals are ionic and are disconnected first (`CC(=O)O[Na]` is
  sodium acetate). Turn off *keep largest fragment* to compute the whole record instead.
- **Build filters** (Settings > Build defaults > Fragments, `build --strip`; Spartan's Import Filters): water, small
  neutral inorganic acids (HCl, HBr, HI, HF, ...) and counter-ions picked by name (`sodium`, `tetrabutylammonium`,
  `chloride`, ... in `standardize.NAMED_COUNTERIONS`; a name also matches the neutral form, triethylamine for
  triethylammonium) are removed before the largest-fragment rule, for every input. They matter where that rule would
  not remove the fragment: with *keep largest fragment* off (a hydrate's ion pair is computed without its water), or
  where the counter-ion is the larger ion (tetrabutylammonium trifluoroacetate computes the trifluoroacetate). The
  notes say "stripped before the largest-fragment rule (build filters): O (water), [Na+] (sodium)", and
  `removed_fragments` lists them first. Off by default; science settings (stored with the run, sent to workers).
- **Counter-ions as separate entries** (`counterion_entries`, `chem.salts`, off by default): the removed fragments
  that are ions or named counter-ions (never water, a copy of the kept ion or a neutral molecule) become molecules of
  the run, `<record>_<formula>` (`kpfos_K+`), named after the ion, with the record's posted fields and a
  `counterion_of` column listing every record of the run it came from; one per InChIKey, none for an ion the list
  already has. The list is expanded before a grid chunks it, so every machine agrees.
- **Metal salts.** A bondless Al³⁺, Zn²⁺, Fe²⁺/Fe³⁺ or Cu²⁺ cation (as well as Na⁺, K⁺, Ca²⁺, Mg²⁺,
  Ba²⁺, Sr²⁺) is a counter-ion when the rest of the record is an organic ion and counter-ions: fosetyl-Al
  (`[Al+3]` + 3 ethyl phosphonates) computes one ethyl phosphonate anion, and `removed_fragments` lists
  `[Al+3]` and the two other anions. "An organic ion" means its charge is not on carbon (carboxylate,
  phosphonate, sulfonate, phenolate, ammonium); the other fragments may be metal cations, copies of the
  kept ion, inorganic ions (halide, sulfate, ...), water of hydration or other such organic ions. Al, Fe,
  Cu and Zn bonds drawn in the record are never broken (`standardize.SALT_METALS`).
- **Metal complexes.** A removed fragment that holds any other metal, or a salt metal next to fragments
  that are not counter-ions, fails the molecule with `UnsupportedStructure: metal complex: keeping the
  largest fragment (...) would remove Co (...)`: a neutral ligand (CO, a phosphine, a corrin), a carbanion
  (cyclopentadienide, cyanide) or a neutral kept fragment. A carbonyl complex, a cobalamin or a ferrocene
  drawn as separate ions would otherwise be computed as CO, a bare corrin or cyclopentadiene. The batch
  continues.
- **Organometallics drawn with their bonds** (tributyltin chloride, phenylmercury acetate,
  bis(tributyltin) oxide) are computed whole: bonds to metals other than group 1/2 are kept as drawn
  (RDKit's default metal disconnector would turn R-Hg-OAc into R-Hg+ and TBTO into Bu3Sn+). Conformers
  come from ETKDG + UFF; `auto` refines them with GFN2-xTB.
- **Charge.** With protonation on, the parent is neutralized and protonated for the pH. When the charge
  differs from the record's (`input_charge` column), a note says so: `charge +0 as drawn, -1 computed
  (counter-ions removed, then neutralized and protonated for pH 7)`. Two basic sites within three bonds
  (piperazine, a 1,2-diamine, a guanidine's two NH₂) get one proton, not two; a 1,3-diamine gets two.
  With `--no-protonate` the charge of the kept fragment as drawn goes to the engine unchanged (a −2
  phosphonate is computed at −2, an ammonium at +1; `tests/test_phases.py` checks it from SD records to
  the calculator).
- **Structure keys.** Every row of summary.csv and descriptors.csv has `inchikey` and `canonical_smiles`
  of the computed species (after counter-ion removal and protonation) and `input_inchikey` of the record
  as drawn (all fragments), standard InChIKeys from RDKit. Charge states differ in the last letter
  (`-N` neutral, `-M` one proton removed, `-O` one added), so join on the first 14 characters to match
  an anion to its acid. When InChI cannot represent a species the key is empty and a note says why.
- **Ids from SD files.** `--id-col CAS_RN` uses that SD property; a record without it takes its title
  line as the id (then DTXSID/ID, then `<file>_<record>`), and its notes say so.
- **Spin.** The multiplicity (`multiplicity` column) is 1 for closed shells; radicals drawn in the
  record give the high-spin multiplicity (2 unpaired electrons: triplet) and an odd electron count
  without drawn radicals a doublet, both with a note (radicals in databases are often a missing H or
  charge). An explicit multiplicity that cannot fit the electron count fails the molecule.
- **Not a structure.** R groups, `*` and molfile atom lists (`M  ALS`) fail with "not a definite
  structure".
- **xTB polarizability** of a multiply charged anion in the gas phase can diverge (unbound HOMO); a value
  above 10 Å³ per heavy atom (or with negative eigenvalues) is discarded with a note.

dxtb's GFN2 and its field properties (xTB polarizability, IR intensities) need the libcint backend.
On Windows and macOS that is the dxtb fork with tad-libcint 0.4 (FORK-1; Linux can use either):

```bash
pip install "dxtb @ git+https://github.com/brandonbtm29/dxtb@qb-v0.4.0.post1" "tad-libcint>=0.4"
```

`engines.libcint_status()` (shown by `quantabench-cli doctor` and the GUI as the reason `gfn2-xtb` is
unavailable) tells a missing tad-libcint from an incompatible one, e.g. tad-libcint 0.4 next to PyPI's
dxtb 0.4 and tad-mctc 0.7. See [INSTALL.md](INSTALL.md#dxtbs-libcint-backend-gfn2-polarizability-ir-intensities).

## Memory guard for dxtb, and the per-molecule time limit

dxtb differentiates through its SCF with its default `scf_mode="full"`: autograd keeps the matrices of every
SCF iteration, so a step's memory grows as (SCF iterations) x nao², where nao is the number of basis functions.
The polarizability (autograd of the dipole with respect to the field) costs about 7x the energy + forces.
In the 325-molecule stress sample this killed four lane processes at 2-3.9 GB. Measured on 2026-11-05 (dxtb 0.4.0,
CPU float64, peak above the ~0.58 GB of a process with torch and dxtb loaded):

| molecule | atoms | nao | charge | GFN1 E+F | GFN1 polarizability | GFN2 E+F | tblite GFN1 polarizability |
|---|---|---|---|---|---|---|---|
| PFOA anion (C8) | 26 | 102 | -1 | 45 MB | 287 MB | | |
| C20 PFCA | 62 | 246 | 0 | 108 MB | 644 MB | | |
| C20 PFCA anion | 62 | 246 | -1 | 237 MB | 1508 MB | | 25 MB |
| Ala10 | 103 | 308 | 0 | 212 MB | 1480 MB | 567 MB | 35 MB |
| Ala10, NH3+ N-terminus | 105 | 312 | +1 | 217 MB | 1551 MB | | |
| Ala15 | 153 | 458 | 0 | 372 MB | | 1522 MB | |
| Ala25 | 253 | 758 | 0 | 920 MB | | | 153 MB |

The full table is in `chem/memory_guard.py`. Charges and the charge dipole without a gradient take 27-122 MB.
Batched refinement (`--batched on`, GPUs) holds B conformers: B x one. Before each dxtb step the pipeline estimates

    MB = k[step] x scf_factor x nao² x conformers + 30

The coefficients are k = 0.0025 for GFN1 energy + forces, 0.0075 for GFN2, 0.016 for the GFN1 polarizability
and 0.0003 for the charges and for tblite's polarizability. They are the upper envelope of the neutral
measurements. `scf_factor` is 1 for a neutral closed-shell molecule, 1.5 for a cation, 2.5 for an anion
(1.7-2.3x was measured), and 6 for an open-shell molecule or one with a transition metal (the SCF can run to
dxtb's 100 iterations). The estimate is compared with the **budget** of the process, minus what the process
already uses. The budget is `resources.memory_budget_gb` (`build --memory-budget GB`). The default 0 means the
memory available when the run starts divided by the number of lanes, and never less than 1.5 GB. A value
below 0 turns the guard off. The run log states the budget.

| step | estimate within the budget | over the budget |
|---|---|---|
| GFN1 charges + dipole (properties step) | dxtb | the whole xTB properties step is skipped, with a note; the molecule stays ok |
| GFN1 polarizability (properties step) | dxtb autograd | **tblite** GFN1-xTB finite field if tblite is installed: the same quantity (Ala10 39.1012 vs 39.1009 Å³). A note says so and `xtb_polarizability_method` = `tblite GFN1-xTB finite field`. Without tblite (or if tblite's estimate does not fit either) the polarizability is skipped, with a note. Charges and dipole stay dxtb's |
| dxtb refinement (GFN1/GFN2), sequential | runs | `MemoryGuardError: ... refinement not started by the memory guard: estimated X GB ...`. Method `auto` tries its next engine and notes why. An explicit method fails the molecule with that reason, and the batch goes on |
| dxtb refinement, batched | B conformers at once | batches small enough to fit (the results do not depend on the batch size), and the error above if not even one fits |
| frequencies: analytic dxtb Hessian | autograd Hessian | **central finite differences** of the analytic forces (also with `--freq-hessian analytic`): the same frequencies to ~1 cm-1, at the memory of one energy + forces. A note says so |
| frequencies: finite differences | runs, row by row | the frequencies are skipped with a note (`frequencies skipped (MemoryGuardError: ...)`); the molecule stays ok |
| frequencies: dxtb dipole derivatives (IR) | autograd | the IR intensities are skipped with a note; frequencies and thermochemistry are unaffected |

Every note is in `summary.csv`. dxtb's `scf_mode="implicit"` is not used as a cheaper path. It needs 4-5x less
memory for energy + forces, but its forces differed by 0.83 eV/Å from the full mode on the C20 PFCA anion, and
its polarizability came out 0.

**The frequencies stage** is the largest consumer. dxtb's analytic Hessian differentiates the autograd forces
once more for each of the 3N coordinates, so its memory grows as atoms x nao². Measured 2026-11-05 as above, one
experiment at a time with an RSS watchdog at 2 GB resident (`scratch/hessian_memory.py`; step peak above the
0.64 GB baseline):

| molecule | atoms | nao | charge | GFN1 analytic Hessian | GFN1 finite differences | GFN1 dipole derivatives |
|---|---|---|---|---|---|---|
| TFA anion (C2) | 7 | 28 | -1 | 353 MB, 3.1 s (GFN2: 700 MB) | 21 MB, 3.1 s | 27 MB |
| propane | 11 | 28 | 0 | 465 MB (GFN2: 934 MB) | | |
| C3F8 | 11 | 44 | 0 | 647 MB | | |
| PFBA (C4) | 14 | 54 | 0 | 1042 MB, 7.1 s | | |
| PFBA anion | 13 | 52 | -1 | 1214 MB, 7.1 s | 22 MB, ~7 s | 49 MB |
| Gly-Gly, Ala-Ala, PFPeA anion | 16-23 | 52-68 | | killed above 1.36 GB | | |
| PFOA anion (C8) | 25 | 100 | -1 | > 6.4 GB (killed at 7 GB) | 45 MB, ~21 s | 146 MB |
| PFDoA anion (C12) | 37 | 148 | -1 | | 74 MB, ~40 s | |
| Ala5 | 53 | 158 | 0 | | 135 MB, ~69 s | 240 MB |
| Ala10 | 103 | 308 | 0 | | 271 MB, ~445 s | |

The full table (CF4 to pentane, glycine, alanine, GFN2) is in `chem/memory_guard.py`. Finite differences took
about as long as the analytic Hessian where both ran (one thread), so the guard can be strict. The estimates:

    analytic Hessian   MB = h[method] x scf_factor x atoms x nao² + 250     h = 0.025 (GFN1), 0.08 (GFN2)
    finite differences MB = 2 x k[method] x scf_factor x nao² + 30          (one energy + forces, pool growth)
    dipole derivatives MB = d[method] x scf_factor x nao² + 30              d = 0.009 (GFN1), 0.014 (GFN2)

With a 5 GB lane the GFN1 analytic Hessian is kept up to about the C5 PFCA anion and neutral organics of ~20
atoms. Everything larger takes finite differences. `vibrations.analyze(max_analytic_memory_gb=)` still works as
a cap on the analytic estimate alone, and on a CUDA/ROCm device (dxtb GPU = on) half the free GPU memory is
that cap. The stages that are not handed the run's settings (the Hessian, the embedding) read them from
`resources.set_molecule_limits`, which the lanes, the CLI build, the GUI and grid workers call before the first
molecule.

**Time limit per molecule.** `resources.molecule_timeout_s` (`build --molecule-timeout S`, and `grid build --molecule-timeout S` for every machine's share) defaults to 1800 s;
0 turns it off. The slowest molecule of the stress sample that finished took 429 s (a Cr complex in `auto`), so
30 min only ends molecules that are stuck, and a stuck molecule costs at most 30 lane-minutes of a
14,000-molecule batch. QM stages and CREST can take longer per molecule: raise the limit for those runs. A
molecule past the limit is recorded failed with `time limit (1800 s) in <stage>`. This is not a crash, so it is
not tried again in the run; `--retry-failed` (with a higher limit, or 0) redoes it.
- **Lanes:** the parent knows when each lane got its molecule. Past the limit it kills the lane with the
  programs the lane started, records the molecule, and restarts the lane if work is left.
- **One process** (`--lanes 1`, the single-molecule GUI run): best effort. The molecule stops at the pipeline's
  next `should_stop` checkpoint: every optimizer step and conformer, every row of a finite-difference Hessian,
  between stages, and the polls of external programs. A step without a checkpoint (a single dxtb SCF, the xTB
  properties step, an analytic Hessian) runs to its end first. Use lanes when a hard limit matters.
- **Conformer embedding** (RDKit ETKDG has no checkpoint): it gets a quarter of the limit (450 s of 1800 s;
  `conformers.EMBED_TIME_FRACTION`), in one process and in lanes. One conformer is embedded first and timed;
  when the conformers asked for would not fit the time left, fewer are asked for. RDKit's
  `EmbedParameters.timeout` (whole seconds) is the hard stop of every call: a call stopped by it returns a
  single conformer, however many it had finished, hence the timing first. A note says so ("conformer embedding
  limited by the time limit: 120 of 300 conformers (one took 2.9 s, 450 s for the embedding)", or "... stopped
  by the time limit ... after 451 s: 1 of 300 conformers"), and the molecule goes on with what it has. A
  molecule that embeds within the limit gets the same conformers as without it (checked). Measured on a cyclic
  peptide of 102 heavy atoms (199 atoms): ~1.4 s per conformer on one core; with a 60-atom one, 20 conformers
  in 8.1 s, and a 5 s RDKit timeout returned 1 conformer.
- The external-program limit `engines.timeout_s` (one xtb/CREST/MOPAC/Psi4 run) is separate and still applies.

## AIMNet2 and dxtb on GPUs

- **AIMNet2.** aimnet 0.2 computes neighbor lists and D3 dispersion with NVIDIA Warp kernels, which
  run on CUDA and the CPU only. On ROCm (AMD) and MPS (Apple) QuantaBench uses `chem/aimnet_torch.py`
  instead: the same model with the dense neighbor path and D3(BJ) from `tad-dftd3` (the dxtb fork's vendored
  copy, else PyPI's) with aimnet's
  parameters and reference tables. It matches the stock calculator to < 1e-5 eV (CPU and an RX 9060 XT).
  `QUANTABENCH_AIMNET_BACKEND=stock|torch` overrides the choice.
- **"Warp CUDA warning: Could not find or load the NVIDIA CUDA driver".** Warp's C library prints this
  on every process start on machines without an NVIDIA driver, and no Warp setting turns it off.
  QuantaBench initializes Warp itself before aimnet does (`resources.init_warp_quietly`) and drops only
  that line; other Warp messages still show. Verified on Linux; on Windows it depends on Warp's DLL
  sharing Python's C runtime (if the line still shows there, it is harmless).
- **aimnet neighbor-list bug (fixed in QuantaBench, 2026-11-05).** aimnet 0.2's adaptive neighbor list
  shrinks after a small molecule and only grows again on an overflow error that nvalchemiops 0.5 never
  raises. In one process, a larger molecule evaluated after a small one silently lost neighbors (with the
  real weights on the workstation's CPU: PFOA 3.2 eV and PFOS 7.6 eV off). `aimnet_torch.guard_neighbor_lists` makes
  every stock calculator QuantaBench builds check and grow its lists. **Multi-molecule AIMNet2 runs on
  the CPU made before this fix should be re-run.** (The Warp-free GPU path does not use these lists.)
- **dxtb.** `chem/torch_compat.py` runs the dense linear algebra a GPU build lacks (Cholesky and solve
  on AMD's Windows ROCm wheel; everything, in float64, on MPS) on the CPU inside a dxtb call. Results
  match the CPU, but dxtb 0.4 is 5-8x slower on the workstation's GPU than on its CPU (host synchronizations in its
  overlap integrals), so `dxtb_device()` keeps dxtb on the CPU unless Settings > Compute > Expert > "dxtb on
  the GPU" (or `QUANTABENCH_DXTB_GPU`) is `on`. `QUANTABENCH_LINALG=auto|cpu|device` chooses what is routed.

## Finding programs

QuantaBench looks, in this order, at: Settings > Engines (a path, or `wsl:/full/path` on Windows),
the `QUANTABENCH_XTB` / `QUANTABENCH_CREST` / `QUANTABENCH_MOPAC` / `QUANTABENCH_PSI4_PYTHON`
environment variables, PATH, the running Python environment, the program's own app folder (LigParGen only), and
conda/mamba environments in the usual places (`~/miniforge3/envs/*`, `~/mambaforge`, `~/miniconda3`, `~/micromamba`, ...).

**Several conda environments with the program:** the newest version wins, read from each environment's
`conda-meta/<package>-<version>-<build>.json` record (nothing runs; the version cache for a program without one).
Equal versions, or no known version, keep the order above. `doctor` says so: `conda env qb-tools (newest of 3
environments: 6.7.1)`. Before ENG-3 (2026-11-22) the first environment in alphabetical order won.

**Version probes** (`xtb --version`, `python -c "import psi4"`, g-xTB's start check, `lmp -h`) write their output to
temporary files and end the whole process tree when they finish or time out, so a launcher's child that keeps the
output open (a conda `.bat`, a venv's `python.exe`, wsl.exe's own helpers) cannot make them wait past their timeout.
The versions are cached on disk by path, size and modification time. The GUI builds its window without probing: on
the first start (or after a program changed) a background worker probes and relabels the engine lists; until then a
program whose version is not known yet is not ruled out.

**Paths per machine.** The settings file is shared by every machine (SyncThing), but a program's path
usually belongs to one: the workstation runs CREST as `wsl:/home/<you>/micromamba/envs/qb-tools/bin/crest`, the Mac
its own build. Settings > Engines and `quantabench-cli settings --engine-path crest=PATH` therefore store
the path for this machine only (`engines.machine_paths`, keyed by the machine name as `dist.machine_lanes`
is); `--machine NAME` sets another machine's (`--machine` with no name is this machine), and `crest=` (empty)
goes back to finding it automatically there. `engines.paths` stays the default of every machine (a path that does not exist on a machine, or a
`wsl:` path off Windows, is skipped there). `doctor` names the source: "settings (this machine)" or
"settings". A machine's entry wins over the environment variable, as `engines.paths` always did; to try
another binary for one run, pass `QUANTABENCH_CREST` on a machine without an entry. Saving merges the
per-machine tables with the file as it is then, so a GUI left open on the workstation does not undo the Mac's entry. A QuantaBench from
before this change (0.3.0.dev3 and older) does not know `engines.machine_paths` and drops it when it saves the settings (its GUI saves them at
every Run and on closing): update every machine that shares the file before setting per-machine paths.

Ready-made environments are in [`envs/`](../envs): `tools.yml` (xtb, CREST, MOPAC; Linux/WSL),
`tools-windows.yml` (xtb, MOPAC; Windows) and `psi4.yml` (Psi4 with the pins below). Keep Psi4 in its
own environment.

Each external job gets a scratch folder (Settings > Engines > Scratch folder; default `%TEMP%\QuantaBench` or
`/tmp/QuantaBench`):
- **Success:** the folder is deleted.
- **Failure:** the folder is kept, and the error message gives its path. Its bulky files are deleted: Psi4's `psi.<pid>.*` and anything over 8 MB. The inputs and logs stay.
- **A killed process** (a lane past the time limit, a crash, a closed window) cannot clean up. Each folder therefore holds an owner record (`.qb_owner.json`: pid, start time, host).
  - The parent cleans a killed lane's folders at once, and every lane's when the run ends.
  - Every run, when it starts, cleans what ended processes left. The kept logs go after 3 days.
  - A folder of a process that is still running, or of another machine, is never touched.
  - A folder without an owner record (from 0.3.0.dev3 or older) counts as left behind after 12 hours without a change.
  - 2026-11-13: lanes killed at the 30-minute limit in b03's ESP pass left 59 Psi4 folders with 479 GB of DF integrals.
- **`quantabench-cli scratch`** shows the folder. `--clean [--dry-run] [--older-than DAYS]` does the same clean-up on demand.
- **Settings > Engines > Keep job folders** keeps everything: for debugging, it also turns the clean-up off.
- **CREST through WSL** runs in a folder inside WSL, not in this one (CREST, "Where CREST runs through WSL", below). Its Windows job folder holds the input, CREST's output and what comes back, and names the folder inside WSL, so the clean-up of a killed run removes that one too. On Windows, `quantabench-cli scratch` also lists and cleans the folders inside WSL.

Programs run at this machine's run priority (Run priority and free threads, below). Threads come from the
Compute settings; `OMP_STACKSIZE` (default 4G) avoids stack overflows in
xtb and CREST.

## Solvents

`--solvent water` (GUI: Refinement > Solvent) uses one name for every engine: ALPB/GBSA in xtb and
tblite, COSMO (ε) in MOPAC, PCM in Psi4. The 16 names are in `chem/solvents.py` (water, methanol,
ethanol, octanol, acetonitrile, acetone, DMSO, DMF, THF, dichloromethane, chloroform, toluene, benzene,
hexane, diethyl ether, ethyl acetate). Engines without a solvent model run in the gas phase with a note.

**Solvation model** (`build --solvation-model alpb|gbsa`, GUI: Refinement > Solvation model, setting
`build.solvation_model`; default ALPB): the model of the engines that have two, the xtb program and tblite. It is a
science setting, stored with the run (a resume with the other model is refused), and only matters in a solvent.
GBSA has fewer parameter sets than ALPB. The xtb program 6.7.1 stops with `solvent: 'ethanol' is not parametrized`
for GBSA ethanol, octanol and ethyl acetate, and with GFN1-xTB also for DMF and hexane (GFN-FF: ethanol). There
the run goes on with ALPB, as tblite does: the molecule's notes and the run log say
`GFN2-xTB (xtb program): no GBSA parameters for ethanol (xtb: not parametrized), used ALPB`, `solvation_model` in
summary.csv says `alpb` and `phase_notes` says `refine: ALPB(ethanol)`. A process remembers the solvents that
failed, so later molecules go straight to ALPB (with the same note). MOPAC (COSMO), Psi4 (PCM) and CREST (ALPB)
keep their one model whatever this says; the xTB properties (`xtb_*`, tblite GFN1-xTB) and the GFN2-xTB
polarizability of a solvent run follow it.

Which steps of a run use the solvent (the default model of each engine; summary.csv: `solvent`,
`solvation_model`, and `phase_notes` with one entry per step, e.g. `refine: ALPB(water); ...;
frequencies: ALPB(water)`, or the reason a step ran in the gas phase):

| Step | tblite-gfn2/gfn1 | xtb-gfn2/gfn1, gfnff | MOPAC | dxtb (gfn1/gfn2-xtb), AIMNet2, MMFF |
|---|---|---|---|---|
| Conformer search | RDKit MMFF94s: gas phase in every run (the same pool per phase); CREST: ALPB | same | same | same |
| Refinement | ALPB, or GBSA (Solvation model); CPCM through the engine options | ALPB, or GBSA (Solvation model) | COSMO | gas phase |
| Engine properties (dipole, charges, HOMO/LUMO, polarizability, `*_gsolv_kcal`) | ALPB, polarizability included | ALPB (polarizability is D4's α(0)) | COSMO | none |
| xTB properties (`xtb_*`: GFN1-xTB charges, dipole, polarizability) | tblite GFN1-xTB in ALPB | tblite GFN1-xTB in ALPB | tblite GFN1-xTB in ALPB | dxtb, gas phase |
| Frequencies, thermochemistry | ALPB (finite differences of the solvated forces) | ALPB | COSMO (approximate) | gas phase |
| QM stage (Psi4) | PCM where PCMSolver has the solvent | same | same | same |

Without tblite installed, a solvent run takes the xTB properties from dxtb in the gas phase and says so in
the notes and `phase_notes`. In the gas phase the `xtb_*` columns still come from dxtb; dxtb and tblite agree
for GFN1-xTB to 5e-5 e (charges), 1e-4 D and 5e-4 Å³, so gas/water differences are the solvent's.

## Phases: the same input in the gas phase and in water

```bash
quantabench-cli build --file cohorts.sdf --id-col CAS_RN --method tblite-gfn2 --no-protonate \
    --max-confs 50 --window 6 --refine-top 5 --freq --phases gas,water --run-dir RUN
quantabench-cli build --phases gas,water --resume RUN      # continue (or add a phase from a sibling's inputs)
quantabench-cli pair RUN/gas RUN/water --out paired.csv    # or `pair RUN`; works on unfinished runs too
```

`--phases` takes any list of solvent names (`gas` = none). Each phase is an ordinary run folder
(`RUN/gas`, `RUN/water`) with its own job table, run one after the other with `--solvent` set to the
phase, so `--resume`, `--retry-failed`, `--lanes`, `--chunk` and the memory guard work per phase, and
`grid build --solvent water` can compute one phase on other machines (then `merge` the chunks and
`pair` them: several folders of one phase are combined). The two phases may also run at the same time
as two plain builds into `RUN/gas` and `RUN/water` with the same settings. At the end `RUN/paired.csv`
is written.

**Pairing** joins molecules by id **and** `input_inchikey` (the input SMILES for older runs), never by row
order. A row whose id matches but whose input structure differs is not paired (`pair_status`: structure
mismatch). Columns: the identity columns once (`id`, `name`, `input_inchikey`, `inchikey`,
`canonical_smiles`, `input_smiles`, `smiles`, `input_charge`, `charge`, `multiplicity`,
`removed_fragments` and the 2D descriptors), `pair_status` (`ok`, or e.g. `water not computed`,
`gas failed`), `pair_notes`, then `dG_solv_kcal`, `dG_solv_G_kcal`, `dG_solv_vertical_kcal`, then for
every other column of summary.csv and descriptors.csv `gas_<col>`, `water_<col>` and, for numeric ones
where a difference means something, `delta_<col>` = water − gas (no delta for counts, timings and flags).
With three or more phases (or `--reference` other than gas) each phase `p` gets `delta_<p>_<col>` and
`dG_solv_<p>_kcal`, relative to the reference phase.

**ΔG_solv.** tblite and the xtb program report, in a named solvent, the total energy of the solute in the
ALPB continuum: the SCF energy of the polarized solute plus the solvation free energy terms (generalized-Born
polar term, a SASA-based cavity/dispersion/solvent-structure term and an empirical shift), in the `gsolv`
reference state (tblite's and xtb's default). That energy already **is** a free energy of solvation on top
of the gas-phase Hamiltonian, so:

- `dG_solv_kcal` = E_water(R_water) − E_gas(R_gas): each phase's best refined conformer at its own geometry
  (`best_energy_eV`), so it includes the conformer and geometry relaxation between the phases: it is the
  vertical value below plus the gas-phase distortion energy E_gas(R_water) − E_gas(R_gas) ≥ 0. Empty, with the
  reason in `pair_notes`, when the methods, charges, multiplicities or computed species differ, when a
  phase failed, or when the water run fell back to the gas phase.
- `dG_solv_G_kcal` = G_water − G_gas when both phases ran frequencies (`vib_gibbs_kcal`: E + ZPE + thermal
  enthalpy − T·S at each phase's own tightly re-optimized minimum; the water Hessian includes the continuum).
- `dG_solv_vertical_kcal` = the water run's `tblite_gfn2_gsolv_kcal` (or `gfn2_gsolv_kcal` for xtb):
  E_water − E_gas at the water geometry, both SCFs self-consistent; the number the xtb program prints as
  Gsolv plus the polarization cost.

All three are for the transfer from 1 mol/L ideal gas to 1 mol/L ideal solution (Ben-Naim's ΔG\*, the
`gsolv` state). The RRHO translational terms are computed at 1 atm in both phases and cancel. For the
1 atm gas → 1 mol/L solution convention add RT ln(24.46) = +1.89 kcal/mol at 298.15 K (tblite's
`bar1mol` state differs from `gsolv` by exactly this, checked numerically). GFN2-xTB/ALPB `dG_solv_kcal`
(vertical): methanol −4.6 (−4.6; experiment −5.1), acetate −67.4 (−68.0), methylammonium −74.4 (−74.5),
methylphosphonate(2−) −238.8 (−240.3) kcal/mol.

The **solvated polarizability** is the finite-field response with the field and ALPB in one SCF; tblite
supports both together, and the dipole-derivative value equals −d²E/dF² of the same calculations to
1e-4 Å³ (`tests/test_properties_solvent.py`). In water, at the same MMFF geometry, the GFN2 value rises
15-40 % (PFOA and PFOS anions 15 %, 6:2 FTOH 18 %, ethanol 27 %, piperazine 32 %, benzene 42 %) and the
GFN1 `xtb_*` value 8-16 %.

Note that the MMFF94s pre-screen keeps conformers within `--window` + 4 kcal/mol before the `--refine-top`
lowest are refined, and the refined ensemble is pruned to `--window`.

## xtb program (`xtb-gfn2`, `xtb-gfn1`, `gfnff`)

- **Install.** Linux/WSL: `conda install -c conda-forge "xtb>=6.7.1"` (or `envs/tools.yml`). Windows:
  `envs/tools-windows.yml`, or the zip from https://github.com/grimme-lab/xtb/releases; point
  Settings > Engines > xtb at `bin\xtb.exe` if it is not on PATH. xtb ≥ 6.5 is required; 6.7.1 is
  tested. 6.4.x is rejected.
- **Optimizer.** `--optimizer native` uses xtb's own optimizer, 4-10x faster than ASE stepping xtb (one
  extra single point at the end, because `xtbout.json` after `--opt` holds the start geometry's dipole). The
  level is the loosest xtb level whose threshold guarantees the requested fmax (0.03 eV/Å -> `vtight`).
- **Properties.** `gfn2_dipole_debye`, `gfn2_gap_ev`, `gfn2_d4_polarizability_A3` (the D4 dispersion
  model's molecular α(0), a good static-polarizability estimate: water 1.41 vs 1.45 Å³ experiment),
  and with a solvent `gfn2_gsolv_kcal` (E(solvent) − E(gas) at the same geometry) and
  `gfn2_gsolv_term_kcal` (xtb's printed Gsolv term).
- **Pitfalls.**
  - xtb reports an ion's dipole about its coordinate origin. QuantaBench reports it about the centre of
    mass, which matters for carboxylates and sulfonates at pH 7.
  - xtb writes `.xtboptok` and exits 0 even when an optimization ran out of cycles; QuantaBench reads
    the log instead.

## CREST (`--conformers crest`)

- **For whom (CONF-AUTO, 2026-11-16).** `--conformers auto` runs CREST only for neutral molecules with at least
  `--crest-min-rotors` rotatable bonds (default 9, RDKit's strict count on the heavy-atom graph). Ions, zwitterions
  (a nitro group's N+/O- pair counts as neutral) and smaller molecules get RDKit.
  - The decision is made per molecule on the prepared structure at the run's pH, so a carboxylic acid at pH 7 is an
    anion and gets RDKit. The log line says which and why; summary.csv's `conformer_search` records it.
  - Why: in the conformer checks (docs/VALIDATION.md, "Conformer checks and the CREST test") RDKit converged up to 8
    rotatable bonds. From 9 CREST found the lower conformer for most neutral molecules, and it was worse for ions.
  - `--crest-with-rdkit`: where CREST runs, RDKit's search runs too. The lowest `--refine-top` of each pool (CREST's
    by its own energies, RDKit's by MMFF94s's) are refined, after dropping RDKit conformers within `--rmsd` of a
    CREST one (aligned on the same atom order; symmetry-related copies go at the re-pruning after the refinement).
    The two energy scales are never compared before the refinement. Not with `--method mmff`, which takes the
    pool's own energies (a note says so). summary.csv: `crest+rdkit`.
  - Lane planning, dynamic CREST threads and the cost model treat "auto" like "crest" (a mixed batch is planned
    for its CREST molecules).

- **Install.**
  - Linux/WSL: `conda install -c conda-forge crest "xtb>=6.7.1"` in one environment (`envs/tools.yml`).
  - Windows: install it inside WSL2 and set the workstation's CREST path to
    `wsl:/home/<you>/miniforge3/envs/qb-tools/bin/crest` (Settings > Engines on the workstation, or
    `quantabench-cli settings --engine-path crest=wsl:/home/...` there: this machine only, see Finding
    programs; `--machine NAME` sets another machine's, `--machine` alone this one's). The full path is needed
    because WSL starts it without conda's PATH.
    It then runs in a folder inside WSL ("Where CREST runs through WSL", below).
  - macOS (Apple Silicon): **not conda-forge's crest.** Its osx-arm64 3.0.2 cannot optimize molecules of 19
    atoms or more (below). Use the fork's macOS build: `crest-macos-arm64.tar.gz` from `brandonbtm29/crest`
    (release [`qb-v3.0.2-macos1`](https://github.com/brandonbtm29/crest/releases/tag/qb-v3.0.2-macos1), branch
    `qb/macos`). Unpack it anywhere, keep `bin/` and `lib/` together, and set it as the Mac's path:
    `quantabench-cli settings --engine-path crest=<folder>/crest-macos-arm64/bin/crest`.
    `scripts/install_macos.sh --with-engines` does this by itself (`scripts/fork-packages.json`, `macos` >
    `programs` > `crest`; FORK-5). Keep conda-forge's xtb in
    qb-tools: `gfn2//gfnff` runs it.
- **Where CREST runs through WSL** (Windows, a `wsl:` path; since 2026-11-20, CREST-SCRATCH-1).
  - Before, CREST ran in its Windows job folder, which Linux reaches as `/mnt/c/Users/.../Temp/QuantaBench/crest_*`.
    Every file CREST wrote (MTD trajectories, the optimization of every snapshot, many small temporary files per
    thread, in every lane) crossed WSL's 9P bridge to NTFS. Just after a CREST batch started on the workstation that
    was about 20 MB/s of disk writes, some 70 GB an hour, and slow.
  - Now each job gets a folder of WSL's own file system:
    - `/dev/shm/quantabench/<job>` (memory) when /dev/shm and WSL's available memory both have at least
      `engines.crest_wsl_shm_min_gb` (default 2 GB) free plus twice the job's expected size (64 MiB + 4 MiB per atom,
      a generous guess). WSL's memory is capped (by default half the PC's), and several lanes run at once, so each
      job checks when it starts;
    - otherwise `~/.cache/quantabench/scratch/<job>` (`$XDG_CACHE_HOME` if set) on WSL's ext4 disk.
  - The input is copied in, and CREST runs there (`wsl.exe --cd <that folder>`). Its stdout and stderr go to
    `crest.out` there too, not through wsl.exe's pipe, which wrote them to NTFS as thousands of small writes a second
    (CREST-LOG-1, 2026-11-22). When CREST ends, `crest.log` in the Windows job folder gets a bounded copy: the first
    200 and the last 2,000 lines, 1 MiB at most, lines cut at 2,000 characters, each run of identical lines as one
    line and a count, and a line saying how much was left out. A CREST that writes more than 16 MB gets a WARNING
    in the run's log. What comes back:
    - success: `crest_conformers.xyz` (what the pipeline reads), `crest.energies` and `crest_best.xyz`;
    - a failure or the time limit: the folder's top-level files up to 8 MB (`crest.out` when it is that small,
      CREST's small logs, `crestopt.log`), next to `crest.log` in the kept Windows job folder; trajectories and
      subfolders stay behind;
    - Settings > Engines > Keep job folders: everything;
    - a cancel: nothing.
  - The folder inside WSL is removed in every case. A killed process cannot do that: the clean-up of left-behind job
    folders removes it (each Windows job folder names its folder inside WSL), and each new CREST job removes the folders
    inside WSL whose owner has ended (they have the same owner record, `.qb_owner.json`). WSL also empties /dev/shm
    when it shuts down.
  - A note on each molecule says which was used: `CREST scratch: WSL /dev/shm (/dev/shm 7.9 GB free, 15.2 GB of
    WSL's memory available, 2.4 GB wanted)`, or `WSL disk (ext4)` with the reason.
  - `engines.crest_wsl_scratch`: `auto` (the default, above), `shm`, `disk`, or `off` (the Windows job folder through
    `/mnt/c`, as before). Settings > Engines > CREST scratch through WSL, or `quantabench-cli settings
    --crest-wsl-scratch auto|shm|disk|off`. `engines.crest_wsl_shm_min_gb` is in the settings file only. When no
    folder can be made inside WSL, the job runs in the Windows folder, with a warning and a note.
  - Native CREST (Linux, macOS) is not affected: it runs in its job folder on a local disk, as always.
- **BLAS threads** (CREST-LOG-1, 2026-11-22). CREST gets `OPENBLAS_NUM_THREADS=1`, as CREST's install notes ask;
  its OpenMP threads stay as many as `-T` (the molecule's threads), with `OMP_MAX_ACTIVE_LEVELS=1` as for every
  program.
  - Why: CREST 3 runs its calculations in its own OpenMP threads. conda-forge's CREST links a pthreads OpenBLAS
    (`libopenblas-*-pthreads_*`, the workstation's WSL CREST), which, called inside them with more than one thread,
    prints `OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with
    USE_OPENMP=1 option.` on each call: 27,000 lines in 45 s at `-T 5`, a 368 MB log in 11 minutes in the CREST
    rebuild. One BLAS thread per CREST thread is the layout CREST wants anyway (the xtb that `--legacy` starts
    inherits it).
  - An OpenMP OpenBLAS (the fork's macOS build: `USE_OPENMP`) or Accelerate never warns, and inside CREST's threads
    it already uses one thread.
  - Other programs keep a BLAS thread per thread: xtb (`--opt`, `--grad`) and tblite call BLAS outside their OpenMP
    loops and print no such warning with 5 BLAS threads (checked with conda-forge's xtb 6.7.1 and tblite 0.6.0 in
    WSL), and xtb's documentation recommends `OPENBLAS_NUM_THREADS=<ncores>` for them.
- **Levels.** `--crest-method gfn2 | gfnff | gfn2//gfnff | gfn1`; `--quick` is the default
  (`--crest-full` for a full run). gfn2, gfn1 and gfnff run inside CREST 3. `gfn2//gfnff` needs
  CREST's `--legacy` mode (added automatically) and an `xtb` on the PATH CREST sees.
- **Timings, 1-2 threads.** Ethanol gfnff 2 s; CF3COOH gfn2 38 s; PFBA anion gfnff in water 9 s;
  PFBA gfn2 about 2 min. For C8+ PFAS use gfnff and refine with `xtb-gfn2`.
- Conformers whose bonds changed (CREST can find tautomers) are dropped and logged.
- **When CREST fails.** CREST missing, a crash, "Initial geometry optimization failed!", or a stage in which
  no optimization succeeded ("0 of N structures successfully optimized": CREST can print that and still
  exit 0, crest-lab/crest#412). By default (`--crest-fallback rdkit`) the molecule is built with RDKit's
  ETKDGv3 + MMFF94s conformers and flagged:
  - a note with CREST's own reason, the exit code and the kept job folder, also as a WARNING line in the log:
    `CREST conformer search failed (ExternalProgramError: Initial geometry optimization failed! (exit code 1;
    job files in /tmp/QuantaBench/crest_x1)); used RDKit ETKDGv3 + MMFF94s instead`;
  - `summary.csv`: `conformer_search` = `rdkit` and `conformer_fallback` = the reason (empty when the
    conformers are CREST's);
  - at the end of the batch, "WARNING: CREST failed for N of M molecule(s) ..." with the first ten; the
    count is also in `quantabench-cli status`, in the GUI's run summary ("N ok with RDKit conformers because
    CREST failed") and on its status bar.
  - `--crest-fallback fail` (GUI: untick "If CREST fails, use RDKit's conformers") marks those molecules
    failed instead (`ConformerSearchError: ...`), so `--retry-failed` redoes them once CREST works.
- **conda-forge's osx-arm64 CREST 3.0.2** (build `hb2118c8_1`, diagnosed 2026-11-06 on the M3 Max, macOS
  27.2; details in the fork's `docs/MACOS.md`):
  1. It links Apple's Accelerate directly instead of conda's OpenBLAS (CMake's FindBLAS takes Accelerate when
     no `BLA_VENDOR` is set). Accelerate's classic BLAS keeps the f2c convention: a REAL function returns a
     double, so CREST's `real(sp) :: sdot` reads garbage (3.7e19 for 569.8). ANCOPT's rational-function step
     uses that `sdot` in its Davidson solver when nvar + 1 >= 50, i.e. from 19 atoms. So every initial
     optimization of 19+ atoms fails, and smaller molecules pass. The same binary relinked to conda's
     OpenBLAS (`install_name_tool`) works.
  2. libgfortran 16 (in the same environment) rejects ANCOPT's format `'(1x,"("f7.2"%)")'` ("Missing comma
     between descriptors"), so `crest --opt` stops after cycle 0 with exit code 2. This hits any platform
     with a gfortran >= 15 runtime; the fork adds the commas (11 formats).
  The first Mac benchmark (2026-11-06) ran with it. 18 of 20 molecules fell back to RDKit, flagged only by a
  note at the time.
- **The fork's macOS build on the MacBook** (CI run 42295799792; table in the fork's `docs/MACOS.md`). On PFBA⁻,
  PFHxA and PFOA⁻ every mode runs: single point, `--opt`, iMTD-GC with `--gfn2`, `--gfnff` and `--alpb water`,
  `--quick`, `--gfn2//gfnff` (legacy, conda-forge's xtb 6.7.1), `--cregen`, `--protonate`, `--deprotonate`,
  `--tautomerize`, `--thermo`, `--entropy` and QCG with 3 waters. Energies match conda-forge's linux-64 3.0.2
  (the workstation's WSL build) to 1e-8 to 2e-5 Eh, and `--thermo` on the same frequencies is identical. That Linux
  build itself stops in `--opt` and QCG with the libgfortran 16 format error; QuantaBench's runs use neither.
  The Mac is 5-9x faster than 2 Linux cores in iMTD-GC (12 threads), but slower in legacy mode and
  `--tautomerize`.
- **The 20-molecule benchmark again, with the fork build** (2026-11-06, `Runs/crest-2026-11-06/mac-fixed`; the
  first run's flags `--method tblite-gfn2 --window 6 --refine-top 5 --no-protonate`, `--lanes auto` = 6 lanes x 2
  threads; against the workstation's WSL, conda-forge's linux-64 3.0.2 with 11 lanes x 2 threads):

  | GFN-FF | Mac, fork build | The workstation, WSL |
  |---|---|---|
  | gas: molecules with CREST conformers | 20/20 (conda-forge's Mac build: 2/20) | 20/20 |
  | gas: wall; CREST stage summed; slowest molecule | 3,108 s; 8,961 s; 3,079 s | 1,247 s; 5,038 s; 1,195 s |
  | water: molecules with CREST conformers; wall | 20/20; 5,222 s (4,337 s awake: the Mac slept 15 min) | 20/20; 5,982 s |

  - The searches agree as well as two CREST runs do: the same lowest conformer for 15 of 20 molecules in the gas
    phase (`conformers compare`, common level GFN2-xTB opt; the other 5 are sampling, missed both ways), best
    refined energies within 0.1 kcal/mol for 12 of 20 (median difference -0.005 kcal/mol). In water the large
    anions differ by -5 to +12 kcal/mol (Mac minus the workstation; sampling, lower on either side).
  - Wall time on the Mac is set by its slowest molecule on 2 threads (54950-05-9, 54 heavy atoms: 51 min in the
    gas phase) while the other lanes are idle. CREST per molecule took about 1.8x the workstation's time summed over the 20.
  - Water dipoles of CREST's lowest conformer against Spartan's (B3LYP/6-311+G** C-PCM at Spartan's lowest;
    the 10 ions with the largest errors of the 2026-11-06 validation): MAE 8.6 D (Mac) and 7.3 D (the workstation), against
    13.0 D with RDKit's conformers. Neither run has Spartan's lowest conformer of any of the 10: GFN2/ALPB at
    Spartan's geometry is 0.40 D from Spartan's dipole, so the conformer is 95 % of the gap. For 7 of the 10
    GFN2/ALPB itself puts Spartan's conformer above CREST's (the energy model ranks, not the search: VAL-3).
  - GFN2 on the Mac (CREST `--gfn2`, 6 lanes x 2 threads, 3 h limit per molecule; finished 2026-11-07): gas 16/20 in
    20,034 s, water 15/20 in 21,603 s. All 9 failures are the time limit, on the largest molecules (92340-26-6,
    54950-05-9, 67940-02-7, 61119-62-8, and 57589-85-2 in water). The workstation's 30 min limit had stopped all 10 ions in
    water. Their dipoles and conformers are not compared yet.
  - Lane timing, GFN-FF gas, same 20 molecules (2026-11-07, M3 Max: 10 performance + 4 efficiency cores):

    | Lanes x threads | 1 x 12 | 3 x 4 | 5 x 2 | 6 x 2 (`--lanes auto`) |
    |---|---|---|---|---|
    | wall | 1,727 s | **773 s** | 1,457 s | 3,108 s |

    3 x 4 is 4.0x faster than the auto plan of the time and faster than the workstation's WSL run (1,247 s, 11 x 2). Two
    threads per lane leave the largest molecule as the last one running, on 2 threads; 12 threads on one molecule
    scale poorly. One run each, so the ranking is clear but the exact factors are not.
  - Re-timed with the new auto plan (3 x 4, largest first; 2026-11-07 afternoon, `crest-gfnff-auto-new`):
    942 s, 20/20 with CREST conformers, 3.3x faster than the old auto plan. The 54-heavy-atom molecule
    (54950-05-9) started first and took 821 s of it on 4 threads; the other 19 finished on the other two
    lanes meanwhile. Slower than the earlier 3 x 4 run (773 s): CREST's sampling differs from run to run, and
    Excel, Messages and other apps were open (load average 5-7).
- **Lanes (`--lanes auto`, since 2026-11-07).**
  - Apple Silicon: 4 threads per lane, one lane per 4 performance cores, rounded half up (at least 1). The
    performance cores are `sysctl hw.perflevel0.physicalcpu`, or the physical cores when that cannot be read.
    The M3 Max (10 performance + 4 efficiency cores) gets 3 x 4. `doctor` shows "14 cores (10 performance)".
  - Other machines (no known performance cores), since 2026-11-18 (SCHED-2): a run with `--conformers crest` gets
    lanes of at least 4 threads on all threads, the threads left over given one per lane. The workstation (24
    threads, 23 used) gets 3 x 5 + 2 x 4; its 66 % budget of 15 threads gets 3 x 5. Until then these were 2-thread
    lanes (11 x 2), because a test of 4 large ions had shown little difference (756 s as 1 x 23, 769 s as 4 x 5). The
    CREST rebuild of Nov 17-18 showed otherwise: on 7 x 2 lanes, 37 of the 88 molecules with 17-19 rotatable bonds
    ran out of the 90-minute limit, and 59 of the workstation's 230 lane-hours went to molecules that then ran out
    of time; the MacBook's 4-thread lanes had no time-limit failures. A run with `--conformers auto` keeps 2-thread
    lanes: CREST runs only for its flexible neutral molecules, the rest gain nothing from more threads, and dynamic
    threads widen a CREST search that would set the end of the batch.
  - Lanes are planned once per run, not per stage. The refinement and properties after CREST (tblite, xtb)
    run in the same lanes, with the same threads. Only the CREST call itself can run wider (next bullet).
  - Every parallel run starts its largest molecules first (atoms with hydrogens), so no lane is left alone
    with a large molecule at the end. A CREST run whose machine has a fitted cost model with a rotor term (below)
    starts them in order of predicted cost instead, so the flexible molecules go first. Molecules that crashed a
    lane still go last.
- **Dynamic CREST threads (since 2026-11-07, on by default).** A CREST search may also use the threads of idle
  lanes (`dist/threads.py`). Turn it off with `build --no-dynamic-threads` or Settings > Compute "Dynamic CREST
  threads".
  - How: a running CREST cannot change its thread count, but each CREST call is a new program. The parent of
    the run owns the CPU lanes' threads. When it hands a lane a molecule it also sets that molecule's CREST
    `-T`: the lane's own threads, or whole lanes' worth more from idle lanes. The borrowed threads go back
    when the search ends; the refinement and properties after it run on the lane's own threads. A lane starts
    a molecule only when its own threads are free, so the threads in use never exceed the plan's. A run with
    fewer molecules than lanes lends the threads of the unused lanes; a run of one molecule gives its search
    all of them. The log says what happened: `[cpu1] 54950-05-9: CREST with 8 threads (borrowed 4 from idle
    lanes)`, and at the end how many searches borrowed threads.
  - Rule: a molecule is widened only when it would set the end of the batch on its own. Its predicted CREST
    time on its lane must be more than twice the rest of the work spread over the other threads. Then it takes
    the width that predicts the earliest end, in whole lanes, and a wider width only if it predicts an end at
    least 10 % earlier. The factor 2 covers the size model's scatter: without it, a molecule that only looks
    large could take lanes from the real straggler (up to 1.3x slower in the simulation).
  - Cost model, fitted to the Mac's five GFN-FF gas runs of the 20 PFAS (2, 4 and 13 threads): CREST time grows
    as atoms^3.9 (atoms with hydrogens; GFN2: atoms^4.5, from the molecules that finished), with a scatter of
    x1.8 per molecule (sampling and flexibility). Speedup per molecule: 2 -> 4 threads 1.86x, 4 -> 13 threads
    1.74x. The workstation (WSL), 54950-05-9: 2 -> 5 threads 1.67x, 5 -> 23 threads 1.89x. The rule uses atoms^4 and a
    speedup of (threads / lane threads)^0.6.
  - Simulated (a discrete-event model of the batch, with the measured CREST and refinement times):

    | Batch | Mac, 3 x 4 | The workstation, 11 x 2 |
    |---|---|---|
    | 20 PFAS, GFN-FF gas | 942 s, unchanged | 1,244 -> 819 s |
    | 20 PFAS, GFN2 gas (3 h limits extrapolated) | unchanged | not simulated |
    | 54950-05-9 + 61119-62-8 | 822 -> 622 s | not simulated |
    | the 4 large ions | not simulated | 1,244 -> 520 s |
    | 2,000 or 13,711 molecules with the PFAS list's sizes | unchanged | unchanged |

    In a large batch every lane is busy until the queue is nearly empty, so nothing is widened. With the CREST
    times scattered x1.8 around the size model, no simulated batch was slower than with fixed lanes.
  - Measured on the Mac (2026-11-07, GFN-FF gas, `--lanes auto` = 3 x 4, `mac-fixed/crest-gfnff-dyn-*` and
    `-fixed-2mol*`; Mail, Excel and a browser open, load average 8-20):

    | Batch | dynamic threads | fixed lanes |
    |---|---|---|
    | 20 PFAS | 842 s, nothing widened | 942 s (earlier run) |
    | 54950-05-9 + 61119-62-8, run 1 | 585 s | 1,309 s |
    | the same, run 2 | 555 s | 1,096 s |

    In the pairs, 54950-05-9's CREST took 466 and 325 s on 8 threads and 1,283 and 1,060 s on 4; with dynamic
    threads 61119-62-8 (on 4 threads, 519-551 s) set the end instead. Part of the 2x is sampling: CREST's own work for 54950-05-9
    varies run to run (2,200-4,600 CPU-seconds over six runs; on 4 threads it took 634 s and 775 s in the 3 x 4
    batches). Per unit of work, 8 threads kept 6.7 cores busy against 3.6 for 4 threads, a 1.86x speedup
    (the rule assumes 1.5x). The 20 PFAS differ from the earlier run by sampling and load only.
  - Not widened: in-process steps (tblite refinement stays on the lane's threads), the xtb program and Psi4
    (their thread count would be chosen in the middle of a molecule).
  - A machine's own constants (since 2026-11-08): `quantabench-cli timings --fit` refits the cost model on the
    CREST searches its runs recorded (next section). When a fit is saved, the rule uses that machine's exponents
    instead of atoms^4 and ^0.6, and the log says so ("cost model: fit bench-pc gfnff quick (...)").
  - Rotatable bonds (since 2026-11-18, SCHED-2): the fit also has a term (1 + rotatable bonds)^r when the runs
    recorded rotor counts. In the CREST rebuild (738 GFN-FF `--quick` searches that finished, 25-108 atoms, 9-34
    rotatable bonds, one thread width per machine) atoms and rotatable bonds explained the time about equally:
    the scatter per molecule was x2.91 with atoms alone and x2.76 with the rotor term (pooled over both machines,
    with the speedup fixed at ^0.6: atoms^2.4 x (1 + rotors)^2.3). The two are correlated (r = 0.74), so the split
    between them differs by machine (the MacBook atoms^3.3 x (1 + rotors)^1.2, the workstation atoms^1.5 x (1 +
    rotors)^2.9). Rotatable bonds, not size, picked the searches that ran out of time on the workstation: by
    strict rotatable bonds from 0 of 83 (9-11) to 37 of 88 (17-19), by heavy atoms 5-14 % in every bin. The
    built-in model keeps atoms^4 with no rotor term: the rebuild had no molecule under 9 rotatable bonds, so the
    term is not known for rigid molecules. The
    rotor count is RDKit's rotatable bonds of the structure with explicit hydrogens (O-H and N-H rotors count,
    methyl and CF3 rotors do not), as the timing rows record it.
- **Run priority and free threads** apply to every lane and to the CREST threads they borrow (next section).

## Programs never outlive QuantaBench (ENG-3)

A run's programs end with the QuantaBench process that started them, however it ends: a crash, End task, a lane
killed at its time limit, a closed terminal.

| | how | what ends them |
|---|---|---|
| Windows | every program `run_program` starts (xtb, CREST's wsl.exe, MOPAC, Psi4, g-xTB) and tblite's CPCM helper is created suspended, put in a job object of its own with `JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE`, then resumed; whatever it starts joins the job. The lanes are in one such job of their parent (the GUI or the CLI), and each lane's programs in jobs nested in it | Windows, when the last handle to the job closes: only QuantaBench holds it. A cancel or a time limit ends the whole job, also a child whose parent has already exited (which `taskkill /T` misses) |
| a `wsl:` program (CREST) | wsl.exe and its helpers (a second wsl.exe, wslhost.exe, conhost.exe) are in the job. Inside WSL the program runs under a guard script, with wsl.exe's stdin as its lifeline (a pipe QuantaBench holds open and never writes) | when wsl.exe ends, WSL hangs up the Linux session (SIGHUP), which ends an ordinary program. The guard's watchdog then kills the program's whole process group (SIGTERM, SIGKILL 2 s later): programs that ignore SIGHUP, CREST's xtb. It does the same when the lifeline reaches EOF (QuantaBench died but wsl.exe lived on). When the program ends, the guard sends SIGTERM to what it left in its group (CREST's xtb after a cancel) and exits with the program's code |
| Linux, macOS | every program runs in its own session under the same guard (`/bin/sh -c GUARD /bin/sh -c STACK_WRAPPER prog args`), with its stdin as the lifeline (since ENG-3b, 2026-11-22) | when the QuantaBench process dies, however (SIGKILL included), the kernel closes its end of the pipe and the watchdog kills the program's process group. A cancel or a time limit kills the process group; a lane's programs are recorded and killed by its parent when the lane dies |

- The job sets no other limit: priority, affinity and memory are as before (Run priority and free threads, below).
- Measured on the workstation (WSL 2, kernel 6.18): ending wsl.exe ends the Linux processes of its session; a process
  that ignores SIGHUP (`nohup`) or runs in another session (`setsid`) did not end before the guard. Through the guard,
  a program and its child that both ignore SIGHUP end when the GUI is killed outright, with the job and with only the
  lifeline (`tests/test_proctree.py`).
- On Linux and macOS the process `run_program` starts is the guard: the run's peak memory is the largest resident set
  among the guard's descendants (the program and what it starts, as `ru_maxrss` counts it), and its CPU time comes
  through the guard, which waits for the program. A program killed by a signal still comes back as that signal.
- **Limits.** A process that starts a session of its own (`setsid`, a daemon) is outside the guard's group, inside WSL
  and on Linux or macOS; neither CREST nor xtb does. A program given text on its stdin (`run_program(stdin_text=...)`,
  which no engine uses) runs without the guard.

## Run priority and free threads

A 5-lane x 4-thread run on the workstation (20 of 24 threads, below-normal CPU priority) made the PC hard to use, even for
deleting files. CPU priority alone did not help: its disk I/O (Psi4's scratch files) ran at normal I/O priority.
Since 2026-11-09 (PRIO-1, `quantabench/priority.py`) two settings decide how a run shares the machine:

- **Run priority** (`normal`, `low`, `background`; default `low`): the CPU and I/O priority of the work.
- **Free threads** (default 1): the logical threads the automatic thread budgets leave free for you.

Both are **per machine**, like the CREST path and the lanes: the settings file is shared (SyncThing), so
Settings > Compute ("Run priority", "Leave free") and `quantabench-cli settings --priority low --free-threads 2`
store them for this machine only (`resources.machine_priority`, `resources.machine_free_threads`, keyed by the machine
name as `dist.machine_lanes` is; `--machine NAME` sets another machine's, `default` goes back to the default).
`resources.priority` and `resources.free_threads` are only the default of a machine without its own value, and
QuantaBench never writes them. For one run: `build`, `grid build`, `worker` and `lanes` take `--priority` and
`--free-threads`. `doctor` prints this machine's values ("Run priority ..."); every run logs them and records them in
its timings (`telemetry_runs.config_json`: `priority`, `free_threads`, `free_threads_effective`,
`priority_effective`). A QuantaBench from before this change (0.3.0.dev3 and older) drops the two per-machine tables
when it saves the settings (its GUI saves at every Run): update every machine first.

**Why `low` by default.** A below-normal process gets an otherwise idle CPU and disk all the same: Windows, Linux
and macOS only put your programs first while they want the CPU or the disk. So a run at `low` should take about as
long as at `normal` when you are not using the PC (not measured yet), and gives way when you are. `normal` is the old behaviour (the work competed with the desktop as an
equal). `background` is for long runs while you work: idle-class CPU, very low I/O priority, and more threads left
free. A run can only go lower than the machine it runs on: a priority is never raised (POSIX cannot raise a nice
value without privileges). So `grid build --priority normal` on a worker started at `background` still runs at
`background`.

**What runs at the priority.** Never the GUI process:
- each lane process lowers itself as it starts, before it imports anything (`dist/lanes.py`);
- a CLI `build`, `grid build` (the local share) or `worker` process lowers itself, so its lanes and programs start
  lower;
- in the GUI, a run in one process (one molecule, or a batch with lanes = 1) works on the BuildWorker's thread,
  and only that thread is lowered (`priority.thread_lowered`);
- every program `external.run_program` starts (xtb, CREST, MOPAC, Psi4, also through WSL) is started at the
  priority, and what it starts inherits it (CREST's xtb, Psi4's threads). Checked on the workstation on 2026-11-09 for the
  program and its child.

| | Windows | Linux, and inside WSL | macOS |
|---|---|---|---|
| `low` | BELOW_NORMAL_PRIORITY_CLASS, I/O priority low | nice 10, I/O best effort level 7 (`ionice -c 2 -n 7`) | nice 10, disk I/O policy utility |
| `background` | IDLE_PRIORITY_CLASS, I/O priority very low | nice 19, I/O idle class (`ionice -c 3`) | nice 19, disk I/O policy throttle |
| a lane, CLI build or worker | `SetPriorityClass` and the I/O priority of the process (psutil) | every thread's nice and I/O priority | `setpriority`, `setiopolicy_np` |
| a program | the class as a creation flag, the I/O priority set just after it starts | `ionice`/`nice` in the `sh -c` wrapper before the `exec` | `nice` (and `taskpolicy -d` where it works) in the wrapper |
| a `wsl:` program | wsl.exe as above; Windows priorities do not reach the Linux VM, so the WSL wrapper runs `ionice` and `nice` | | |
| the GUI's build thread | thread priority LOWEST or IDLE (+ background I/O mode) | the thread's nice and I/O priority | utility QoS class, the thread's disk I/O policy |

Limits:
- **WSL.** Inside WSL the run is niced against other Linux processes. To Windows, the Linux VM is one process
  (vmmem), whose priority a normal user cannot even read (access denied on the workstation), let alone lower. So a CREST run through WSL still competes
  with Windows programs at normal priority. Fewer threads help there: free threads, or `background`, which leaves
  25 % of the threads free.
- **The GUI's in-process work.** On Windows and macOS only the build thread is lowered. Threads an engine started
  before keep their priority (PyTorch's and OpenMP's pools, e.g. tblite's). A long batch in the GUI is best run
  in lanes: each lane process is lowered as a whole. On Linux the thread's nice cannot be raised again afterwards,
  but the thread ends with the run.
- **Linux I/O priority** is honoured by the BFQ scheduler (and the old CFQ), not by `mq-deadline` or `none` (the
  usual choice for NVMe). There only the nice value acts.
- **macOS** does not get its own background policy (`taskpolicy -b`, `PRIO_DARWIN_BG`). On Apple Silicon that
  policy keeps a process on the efficiency cores, which would make a CREST run several times slower even on an
  idle Mac. The macOS path is written to Apple's documentation but not yet run on the MacBook.

**Per machine, from anywhere (DIST-7).** The Machines dock's *Processing budget* box and `quantabench-cli machines set
NAME --priority background --free-threads 6 --lanes auto` (or `--max-cpu 50`, which sets the free threads from the
machine's thread count: 12 of 24 on the workstation) store another machine's values the same way, with a fresh read and write
of the settings file. A worker reads its machine's values at job start and re-reads them every 15 s while a job
runs. A changed **run priority** is applied to the job's running lanes and the programs they started at once
(`priority.apply_to_pids`): lowering works everywhere, raising only on Windows (on macOS and Linux it applies from the
next worker start). macOS loses a nice value set while a process is inside exec() (a lane or a program that is just
starting), so on macOS and Linux the lowered processes are looked at again a quarter of a second later and lowered
once more if an exec put the old value back (FIX-6). **Lanes and free threads** apply with the machine's next job (a
pause and resume restarts the job's lanes too). A job that `grid build --priority` gave its own priority keeps it.
docs/WORKERS.md, "Pausing a machine, a closing laptop", has the rest.

**Free threads.** With CPU threads = Auto (0, the default), the run's thread budget is the logical threads minus the
free threads. The `auto` lane plan stays inside that budget, as do `1` (one process) and `N` lanes. Dynamic CREST
threads never borrow beyond it: whatever a lane borrows comes out of the budget, so the free threads stay free.
`background` leaves at least 25 % of the logical threads free (rounded up), and at least 2. An explicit CPU-thread
count or lane spec (`--lanes 5x4`) is used as given, as before.

The default, 1, is the old "all threads but one": every plan stays as it was.

| Plan (`--lanes auto`) | The workstation, 24 threads: default | The workstation: `background` (6 free) | M3 Max, 14 threads: default | M3 Max: `background` (4 free) |
|---|---|---|---|---|
| thread budget (one process) | 23 | 18 | 13 | 10 |
| CREST (`--conformers crest`) | 3 x 5 + 2 x 4 = 23 | 2 x 5 + 2 x 4 = 18 | 3 x 4 = 12 | 2 x 4 = 8 |
| CREST for some (`--conformers auto`) | 11 x 2 = 22 | 9 x 2 = 18 | 3 x 4 = 12 | 2 x 4 = 8 |
| xtb program, MOPAC, Psi4 | 11 x 2 = 22 | 9 x 2 = 18 | 6 x 2 = 12 | 5 x 2 = 10 |
| MMFF, tblite | 12 x 1 | 12 x 1 | 13 x 1 | 10 x 1 |
| dxtb, AIMNet2 on the CPU | 6 x 2 | 6 x 2 | 6 x 2 | 5 x 2 |

`--free-threads 4` on the workstation gives CREST 5 x 4 = 20 (`auto`: 10 x 2); 2 free threads give it 2 x 5 + 3 x 4 = 22
and leave the M3 Max's 3 x 4 as it is. Until 2026-11-18 the workstation's CREST row was 11 x 2 = 22 and 9 x 2 = 18
(SCHED-2).

## Run timings (`quantabench-cli timings`)

Every batch run records its timings in its own `jobs.sqlite` (since 2026-11-08, `chem/telemetry.py`), so each
run adds data for the lane plan and the dynamic CREST threads (SCHED-1). It is always on, needs nothing new, and
costs about 0.3 % of a run (below). Old run folders get the tables the next time a run opens them.

- **What is recorded.**
  - Per run (each call of a build or resume; each machine part of a grid has its own row): QuantaBench version
    and commit, machine, OS, CPU model, physical/logical/performance cores, RAM, the thread budget, the lane plan
    (text and lanes), dynamic threads on or off, the cost model in force, the engines and their versions (CREST
    path and version, xtb, tblite and the other packages, Psi4's Python), the settings that change the cost
    (method, conformer search and CREST level, solvent, max conformers, refine-top, frequencies, QM), start and
    end. The load at the start and every 60 s: load average (macOS, Linux), CPU percent of the machine and of
    the run's own processes (all OSes), memory in use. A busy machine shows as a high machine CPU percent next
    to a low own one.
  - Per molecule attempt: lane, its threads, CREST threads given and borrowed, queue wait, wall time, outcome
    (`ok`, `failed`, `timeout`, `crashed`, `cancelled`, `interrupted`), the attempt number (a resume or
    `--retry-failed` counts on), the cost model's prediction, and the molecule's features: atoms with H, heavy
    atoms, rotatable bonds, rings, formal charge, F/O/S/N counts.
  - Per attempt and stage (`prepare`, `conformers`, `refine`, `descriptors`, `properties`, `frequencies`, `qm`,
    `export`): engine, threads planned, borrowed and given (CREST's `-T`), wall start and end, CPU seconds of
    the process and of the programs it ran (CREST, xtb, Psi4), peak memory, conformers in and out.
    `properties` is the xTB-properties part of the `descriptors` time in summary.csv; `export` is the writing
    of the molecule's files.
- **How.** The process that computes a molecule (a lane, or the main process) measures its stages and sends
  the numbers with the result; the parent, already the only writer of the job table, writes them in the same
  transaction as the result. A lane that dies or is killed (the time limit) gets a row from what the parent
  saw: the molecule's features, read from its input when it was dispatched; and every stage the lane began, each
  ending when the next began, the last one at the kill with the attempt's outcome. A CREST search that finished
  before a later stage ran out of time therefore counts as a finished `conformers` stage. The killed stage itself
  is a lower bound (outcome `timeout`), and the cost fit leaves it out. CPU time and peak memory stay empty for such
  an attempt (2026-11-18). A program's CPU time comes from `getrusage` on macOS and Linux and from the process
  handle on Windows; it is empty for `wsl:` programs (the work runs in the Linux VM) and when two programs ran
  at once in one process. Recording can never fail a molecule or a run: an error is logged once and the run
  goes on. `QUANTABENCH_TELEMETRY=0` turns it off (only to measure what it costs).
- **Overhead.** 20 molecules with MMFF (50 conformers, 1 thread, a 2-vCPU cloud Linux VM): 35-46 ms of 13 s inside
  the recording calls (0.3 %), about 20 ms of it once per run (machine and package versions). An A/B of 13 and 8
  fresh runs each way: +1.5 % and -0.4 %, inside the ±3 % run-to-run spread.
- **`quantabench-cli timings [PATHS ...] [-o timings.csv]`** finds every `jobs.sqlite` under the folders
  (default: the output folder in the settings), grid parts included, and writes one CSV: one row per molecule
  attempt and stage, with the run's machine and settings and the nearest load sample joined in. A run found
  twice (a worker's synced folder and its downloaded copy) is read once. On screen: one line per machine,
  stage and engine with the molecules, the median seconds, the median s/atom^p (p = 4 for CREST, 1 for the
  rest; `--power` changes the CREST one) and the CPU efficiency (CPU s / (wall s x threads given)).
- **`timings --fit`** fits CREST time = A x atoms^p x (1 + rotatable bonds)^r x threads^-q to the CREST searches
  that ended ok, per machine and CREST level (method and `--quick`; gas and solvent runs are pooled), and prints it
  next to the built-in atoms^4 and ^0.6 with the scatter of both on the same data. The rotor term is fitted when
  every search has a rotor count (runs since TELEM-1 record them) with at least 3 different values, and kept
  when r comes out positive (r in 0-6); the atoms-only scatter is printed next to it. It saves the fit to
  `<settings>/machines/cost-models/<machine>.json` only with at least 30 molecules over at least 2 thread
  widths (`--min-molecules`, `--min-widths`) and with p in 1-8 and q in 0-1.2; otherwise it says what is
  missing (a run with fixed lanes has one width: dynamic threads or runs with other lane plans add more).
  `--no-save` only prints. Runs on that machine then use its exponents, and its scale for the predicted
  seconds in the attempt rows.
- **Machine sensors in the load samples** (since 2026-11-09, job table schema 5). Each 60 s load sample also holds
  the effective CPU clock (averaged over the minute on Windows), CPU temperature and package power, and GPU
  utilization, temperature and power, from the next section's sources (NULL where the machine has none; old job
  tables get the columns the next time a run opens them). `timings` then prints one line per run with the mean
  and max CPU temperature and clock, CPU power, GPU temperature and utilization, and a **throttling** flag:
  "LIKELY" when at least 2 samples taken at >= 50 % machine CPU ran below 85 % of the run's typical clock under
  the same load (the median clock of its samples in the same load band: 50-75, 75-90, 90-100 %) while the CPU
  was at >= 85 °C. A clock that drops at a lower load, or while the CPU is cool, is not throttling. The CSV gets
  the same six columns from the load sample nearest each stage.

## Live machine metrics (`quantabench-cli monitor`, the machine monitor strip)

What the machine is doing while a job runs: CPU utilization (total and per logical CPU), the **effective CPU clock**
(the "actual speed" Task Manager shows: average, and min-max over the cores), the base clock, CPU package
temperature and power, GPU utilization, temperature, clock, power and VRAM, RAM in use, and fan speed where it is
cheap (`quantabench/sensors.py`, MON-1). The same numbers appear in three places:

- **`quantabench-cli monitor [--interval 2] [--count N] [--per-cpu] [--json]`**: one line per sample, e.g.
  `14:02:11  CPU 37 % | 4.62 GHz avg (3.85-5.49) | 61 °C | 88 W  ||  GPU 9 % | 1.35 GHz | 36 °C | 16 W | VRAM
  2.0/15.9 GB  ||  RAM 16.8/31.2 GB (54 %)`. `--worker NAME` shows a worker's (its `GET /v1/sensors`).
  `quantabench-cli doctor` lists every metric with its source, or why it is missing and how to enable it.
- **The GUI's machine monitor strip**, in the Pipeline dock above Run all / Run selected / Cancel: this computer and
  every worker that answers, with 10-minute sparklines (UI_PLAN.md, job monitor).
- **Run timings**: the 60 s load samples of every batch (previous section).

| | CPU utilization, RAM | Effective clock | CPU temperature, power | GPU |
|---|---|---|---|---|
| **Windows** | psutil | performance counters (ctypes, PDH): `\Processor Information(_Total)\Processor Frequency` x `% Processor Performance` / 100; per logical CPU the `(0,N)` instances | LibreHardwareMonitor's web server (`Core (Tctl/Tdie)` or `CPU Package`; `Package` power) | LibreHardwareMonitor (`GPU Core` load, temperature and clock, `GPU Package` power, `GPU Memory Used/Total`); without it the counters' `GPU Engine` (Task Manager's rule: the busiest engine, summed over processes) and `GPU Adapter Memory` |
| **macOS (Apple Silicon)** | psutil | macmon: P and E cluster clocks, weighted by their cores | macmon (`temp.cpu_temp_avg`, `cpu_power`) | macmon (`gpu_usage`, `temp.gpu_temp_avg`, `gpu_power`); the GPU shares the RAM |
| **Linux** | psutil | psutil `cpu_freq(percpu=True)` (cpufreq); base from `base_frequency` | psutil `sensors_temperatures` (k10temp `Tctl`, zenpower `Tdie`, coretemp `Package id 0`); RAPL `energy_uj` (root only on most systems) | amdgpu sysfs (`gpu_busy_percent`, hwmon `temp1`, `power1_average`, `freq1`, `mem_info_vram_*`); `nvidia-smi` |
| **WSL2** | psutil (the VM's view) | not visible in the VM | on the Windows side: LibreHardwareMonitor's web server at the configured URL, when WSL can reach it | `nvidia-smi`; AMD GPUs only from Windows |

psutil's `cpu_freq()` gives only the nominal clock on Windows (4701 MHz on the workstation, idle or busy) and macOS (4056 on
the M3 Max), so it is not used there. `sensors.read()` never raises and returns within about a second; a source that
fails is retried after 30 s and its reason goes to the sample (`missing`), which `doctor`, the strip's tooltip and
`monitor`'s header show.

**LibreHardwareMonitor on Windows** (the one source of temperatures and power there; the workstation runs it). It
has to be running, with its web server on:

1. Options > Remote Web Server > **Run** (LibreHardwareMonitor 0.9.5 or later; default port 8085). Check it at
   http://127.0.0.1:8085/data.json in a browser.
2. Options > **Run On Windows Startup** and Start Minimized keep it there after a restart (it runs as administrator,
   which its CPU and motherboard sensors need).
3. Another port or machine: `quantabench-cli monitor --set lhm_url=http://127.0.0.1:8086` (this machine only). With
   its web server's authentication on, put the user name and password in that URL
   (`http://user:password@127.0.0.1:8085`); `monitor` and `doctor` print the URL without the password.

QuantaBench reads `/data.json` (about 80 KB, a few ms) at each sample, never through a proxy, with a 0.6 s timeout.
The WMI namespace (`root\LibreHardwareMonitor`) is not used: it is absent on the workstation (2026-11-09; only an empty
`root\OpenHardwareMonitor` exists there) and slower. Fans: LHM reports 0 RPM for every header of the workstation's ASUS B650E
(its NCT6701D chip), so the fan reading is left out there rather than shown as 0.

**macmon on macOS** (`brew install macmon`; MIT, no sudo, uses the same private IOReport interface as Activity
Monitor). The strip and `monitor` keep one `macmon pipe -i <ms>` running and use its newest JSON line; a single
`sensors.read()` (the run timings' 60 s samples) runs `macmon pipe -s 1 -i 250` once. A worker's monitor stops
sampling, and stops macmon, after 2 minutes without a `/v1/sensors` request. Without macmon the Mac reports
utilization and RAM, and every other metric says "install macmon for clocks and temperatures: brew install
macmon". The parser reads macmon 0.3-0.6's fields (`temp.cpu_temp_avg`, `gpu_temp_avg`, `ecpu_usage` /
`pcpu_usage` / `gpu_usage` as `[MHz, fraction]`, `cpu_power`, `gpu_power`, `memory.ram_usage` / `ram_total`) and
the `*_freq_mhz` / per-core list variants; check them against the Mac's macmon once it is installed (MON-1 in the
backlog).

**Settings** (`settings.json` > `sensors`, shared by every machine; per machine in `sensors.machine`, as with
`engines.machine_paths`): `enabled` (true: read temperatures, clocks and power; false: utilization and RAM only),
`interval_s` (2: the strip's and `monitor`'s sampling interval, 0.5-60 s; the run timings keep 60 s), `lhm_url`
(`http://127.0.0.1:8085`). The defaults need no configuration. `quantabench-cli monitor --set KEY=VALUE [--machine
NAME]` writes one machine's entry; `QUANTABENCH_SENSORS=0` turns the sensors off for one process.

**Workers.** `quantabench-cli worker` answers `GET /v1/sensors` (the latest sample; the first request after a quiet
spell waits up to 2 s) and adds the latest sample to `GET /v1/info` (`"sensors"`, without the per-CPU lists). An
older worker answers 404; the GUI then shows "older worker without sensors" and asks again after 10 minutes.
Clients that do not know the `sensors` key ignore it.

## Planning devices (`quantabench-cli jobs plan`, the job dialog; SCHED-3)

Brandon (2026-11-23): "The point of the scheduler is to compare what each job needs, then optimize and make one job go
faster by dedicating just GPU, CPU, or both." The device planner (`dist.scheduler`, SCHED-3 PR 1) does that from what
QuantaBench has measured, and says why. It plans only: nothing is started or changed.

```
quantabench-cli jobs plan JOB [JOB ...] [--machine NAME] [--threads N] [--timings [PATH ...]] [--slowdown 0.1] [--json]

quantabench-cli jobs plan Runs/md-pilot/c6f14_cutoff16                       # an MD run folder
quantabench-cli jobs plan "md:atoms=9780,ns=13,dispersion=cutoff16" "crest:molecules=1318,atoms=40,threads=10,running=yes"
quantabench-cli jobs plan "build:method=aimnet2,molecules=5000,atoms=30" --machine <another machine>
```

A JOB is an MD run folder (its atoms, the ns still to run, its dispersion, its engine once it has started, its
segments; a running one keeps its segment's threads and device) or a spec: `md:atoms=,ns=,dispersion=[,engine=lammps|openmm][,geometry=slab|bulk][,box=LXxLYxLZ]`,
`build:method=,molecules=[,solvent=][,atoms=]` (a batch through the pipeline) or
`crest:molecules=,atoms=[,rotors=][,method=gfnff|gfn2][,quick=yes|no]`. Each also takes `name=`, `threads=N` (it runs on
exactly N threads, as its lane spec says), `device=cpu|gpu` and `running=yes` (it runs already: one after the other it
comes first). `--machine` plans for another machine of the registry with its own benchmarks and thread budget.

**For each job**, three assignments and their time to finish:
- **CPU only** on the thread budget; **GPU only** with the host threads it needs (MD: 1; a build's GPU lane: 4);
  **GPU + threads**. Each line gives the numbers behind it and where they come from, and the fastest is marked. Of
  options within 3 % of each other the one with fewer threads wins.
- **MD**: the machine's MD benchmark (`machines --bench md`) for the job's dispersion, scaled to its atoms and box as
  `md estimate` does. The run's own segments on this machine replace the benchmark for their variant (they timed this
  very system). LAMMPS' GPU package runs the pair style on the GPU and PPPM and the bonded terms on OpenMP threads
  (75-86 % of the step in pilots B and C), so its time per step is g + (1 − g) x A(t)/A(t_bench): g the step's wait
  for the GPU (the benchmark's "Pair" share; 7 % without one), A Amdahl's law with a serial fraction of 0.35 (from the
  pilots' CPU use: 237 % of 600 % on 6 threads, 173 % of 400 % on 4). OpenMM's GPU platform needs one CPU thread.
  Threads beyond the physical cores add nothing to an MD run. Ewald dispersion has no LAMMPS GPU style (OpenMM's
  LJ-PME runs on GPUs).
- **Builds** run as lanes, so a batch's rate is its lanes' sum: the CPU lanes `--lanes auto` plans for the engine
  (MMFF one per physical core, PyTorch engines 2-thread lanes on the physical cores, external programs 2-thread lanes
  on all threads; no memory cap here), each at the benchmark's rate x (lane threads / benchmark threads)^q (q 0.48
  for MMFF and 0.31 for PyTorch engines from the workstation's lanes against one 12-thread process, 0.4 otherwise),
  plus a GPU lane at the GPU's benchmark rate. `--timings` learns per-lane rates from earlier runs of the method on
  that machine (`dist.timings`) and uses them first. Benchmark times are those of its short protocol (4 conformers,
  2 refined): a production run takes longer, the ranking does not change. dxtb (GFN1/GFN2) stays on the CPU unless its
  GPU rate was measured with dxtb GPU = on (5-8x slower on the workstation's GPU), and never GPU and CPU lanes in one
  run. MMFF, tblite, the xtb program and MOPAC are CPU only.
- **CREST** is CPU only (through WSL on Windows), in lanes of 4-5 threads, timed by the machine's fitted cost model
  (`timings --fit`) at the mean size; without a fit the time is unknown and the planner says how to get one.
- With the GPU, the **lean** assignment: the fewest threads within 10 % of the fastest. For GPU MD with LAMMPS that is
  the GPU plus a few threads (about 7 of 12 with the constants above), what the job takes beside another one.

**For two or more jobs**, every pair: one after the other (a running job first, else the shorter first; each on its
fastest assignment) against the best split of the machine (one job per GPU, threads within the budget). Threads that
share physical cores slow each other: a thread beyond the cores is worth 0.12 of a core (the workstation's tblite lanes:
24 x 1 ran 9 % faster than 12 x 1, 12 x 2 14 %), and side by side every busy thread runs at the machine's share. Each job
keeps its assignment to its end (lanes are planned once per run, an MD segment keeps its threads). Side by side is
advised only when neither job finishes later than in its turn one after the other, or the pair finishes at least 10 %
sooner; the text says which job finishes how much sooner or later. Running together has a cost that is not measured
yet (memory bandwidth, heat): `--slowdown 0.1` makes each job 10 % slower side by side.

What the planner says with the data of the two computers:
- **GPU MD and a CPU batch.** OpenMM on a GPU takes one thread, so beside a CREST batch neither finishes later: run
  them together. LAMMPS' GPU package needs PPPM threads, and a CPU batch on the same cores slows it: side by side it
  gets the GPU and a few threads, and the planner says how much later the MD run then finishes.
- **The MacBook**: AIMNet2 at 7,104 molecules/h on the CPU and 5,179/h on the Apple GPU (registry, 2026-11-28): CPU
  lanes. OpenMM on its GPU (single precision, no FP64: σ comes from a double-precision rerun of the frames) ran the
  3,800-atom slab at 189 ns/day against 24 for LAMMPS' 16 Å on 9 threads.
- **Two CPU batches** on the same cores finish no sooner side by side: one after the other.

In the GUI, the job dialog's Resources page shows the same comparison for the job on this computer (with the
molecules' mean size), under **Devices**. Not yet (SCHED-3 PR 2): the queue starting a job when its profile fits beside
the running ones (the ledger), the Jobs dock's shares, RAM and GPU memory (the machine monitor's samples), the measured
slowdown, an MD run's thread scaling learned from its own segments, and a job taking the threads the other one frees.

## tblite (`tblite-gfn2`, `tblite-gfn1`)

- **Install.** Linux/macOS: `pip install tblite` (part of the `xtb` extra). Windows: PyPI has no wheel,
  so the `xtb` extra skips tblite there. Install the wheels from Brandon's fork (FORK-2) into the venv:

  ```powershell
  pip install tblite --only-binary tblite --find-links https://github.com/brandonbtm29/tblite/releases/expanded_assets/qb-v0.8.0-win1
  ```

  They are tblite 0.8.0 for CPython 3.11-3.13 (win_amd64), built in GitHub Actions
  ([workflow](https://github.com/brandonbtm29/tblite/blob/qb/windows-wheels/.github/workflows/qb-windows-wheels.yml))
  with MSYS2's MinGW-w64 gfortran, OpenMP and ddX (CPCM). The only change to upstream is in a build file
  (`config/meson.build` also links the GFortran runtime on Windows). delvewheel bundles the GCC runtime
  and reference BLAS/LAPACK DLLs, the same BLAS as the PyPI Linux wheel. On the Windows workstation they reproduce
  the Linux wheel's water energies (GFN2, GFN1, ALPB, GBSA, CPCM) to 1e-14 Eh, and
  `tests/test_eng_tblite.py` passes. This is not an official tblite release: drop it once upstream
  ships Windows wheels. conda-forge's `tblite-python` works too, but only if QuantaBench runs in that
  conda environment, and its win-64 build has no ddX, so no CPCM.
- Matches the xtb program to 4e-9 Eh. Solvation: ALPB (default), GBSA (falls back to ALPB where GBSA
  lacks parameters), CPCM (ε).
- **Polarizability.** `tblite_gfn2_polarizability_iso_A3` is the electronic response from finite fields
  (6 SCFs), in the run's solvent when it has one (see Phases above). The minimal basis makes it about a
  third of experiment (water 0.37 vs 1.45 Å³): use it for trends.
- **Solvation energy.** With a solvent, `tblite_gfn2_gsolv_kcal` = E(solvent) − E(gas) at the best
  conformer (one more SCF) and `tblite_gfn2_solvation` names the model used (`ALPB(water)`).
- Threads: OpenMP reads `OMP_NUM_THREADS` when tblite is first imported. QuantaBench sets it at startup.

## MOPAC (`mopac-pm7`, `mopac-pm6`)

- **Install.** `conda install -c conda-forge mopac` (Windows: `Library\bin\mopac.exe`) or the
  installer from https://openmopac.net. MOPAC ≥ 22 (open source, no license key); 23.2.5 tested.
- **Energy is the heat of formation in eV**, because MOPAC's gradients are those of ΔHf. Compare
  energies only within one method. ΔHf already includes ZPE and 298 K thermal terms, so after frequencies
  use the corrections (`vib_zpe_kcal`, `vib_h_corr_kcal`, `vib_g_corr_kcal`), not the absolute H and G.
- `--optimizer native` (MOPAC's own optimizer) is 3-15x faster than ASE stepping MOPAC.
- **Properties.** `pm7_heat_of_formation_kcal`, dipole, HOMO/LUMO/gap, ionization energy,
  `pm7_polarizability_iso_A3` (POLAR, closed shell; water 1.35, methanol 3.22 Å³; a POLAR tensor more than 0.5 %
  off symmetric, as conda-forge's linux-64 MOPAC 23.2.5 prints, is replaced by MOPAC's finite-field STATIC value,
  with a note) and, with COSMO, `pm7_cosmo_area_A2` and `pm7_cosmo_volume_A3`.
- MOPAC exits with code 0 on errors; QuantaBench reads its error messages instead.
- **COSMO is not smooth:** energies and gradients jump as surface segments switch. Optimizations in COSMO
  can stop short of fmax, and COSMO frequencies are approximate (CF3COO⁻ in water: a −28 cm⁻¹ spurious
  mode). Run MOPAC frequencies in the gas phase.

## Psi4 (QM stage)

```
quantabench-cli build "OC(=O)C(F)(F)C(F)(F)C(F)(F)F PFBA" --method xtb-gfn2 --solvent water \
    --conformers crest --crest-method gfnff --qm wb97x-d/def2-svp --cubes
```

- **Install** in its own environment: `conda env create -f envs/psi4.yml`. Then set Settings > Engines
  > Psi4 Python to that environment's `python` (`QUANTABENCH_PSI4_PYTHON` works too). Without it,
  QuantaBench looks for a `psi4` launcher in the usual places.
- **Levels** are `method/basis`: `wb97x-d/def2-svp` (Spartan's ωB97X-D; dispersion built in),
  `b3lyp-d3bj/def2-tzvp`, `hf/6-31g*`. Use `def2-svpd` (diffuse functions) for anions where it matters.
- **What the stage does** for the `qm_top` lowest conformers: a single point or an optimization (optking).
  For the best one, optionally:
  - properties: dipole about the centre of mass, quadrupole, Mulliken/Löwdin/MBIS charges, HOMO/LUMO;
  - the static polarizability: analytic CPSCF for HF/LDA/GGA/hybrids including ωB97X-D; finite field for
    meta-GGAs, VV10, double hybrids and PCM;
  - density and ESP cubes with surface descriptors;
  - frequencies with IR intensities and qRRHO thermochemistry, computed with QuantaBench's own
    vibrational code.
- **Switches** (`build`, `grid build`; the QM page in the GUI):
  - `--no-qm-properties` skips the whole properties step.
  - `--no-qm-polarizability` skips only the polarizability, the slowest part of it with DFT. Dipoles, charges and orbitals stay.
  - `--cubes` makes the density and ESP cubes and the surface descriptors.
  - `--no-keep-cubes` deletes the two cube files (about 16 MB per molecule) once the surface descriptors and the ESP profile are saved. The Surfaces panel then has no QM surface to draw for that molecule.
  - For an ESP study of many molecules: `--qm wb97x-d/6-31g* --cubes --no-qm-polarizability --no-keep-cubes`.
  - `--qm-memory GB` sets the memory of each Psi4 job (default: Settings > Engines > QM memory, 4 GB). The lane plan then runs as many QM lanes as the memory holds, sharing the thread budget: three quarters of the RAM, and no more than the memory available when the run starts less 2 GB (MEM-1, 2026-11-22: the workstation's desktop uses about 20 of its 32 GB, and five 4 GB Psi4 lanes planned on the RAM alone left it under 1 GB). The plan says so: `capped by memory (11 GB free of 31 GB)`. Close other programs before a large QM run, or give the lanes explicitly (`--lanes`).
  - `--qm-memory`, `--keep-cubes`/`--no-keep-cubes` and `--molecule-timeout` belong to the run: `build --resume` (and Build > Resume run folder) keeps the values the run was started with and says so ("Run options kept from the run: ..."); give one again to change it (RESUME-1). Before RESUME-1 (2026-11-14) a resume took them from the settings.
  - `--lanes` is stored with the run too: the spec, whether it was chosen (`--lanes`) or the machine's setting, and the machine (RESUME-2). A resume on the machine that chose it, without `--lanes`, uses it again ("Lanes kept from the run: --lanes auto"); another machine uses its own setting and says so, and the run keeps its choice for a later resume where it was made. `status` prints the stored spec. Lane specs stay per machine on purpose: a GPU lane or a thread count does not carry over.
- **Memory and density fitting.** DF-SCF keeps its three-index integrals, naux · nbf(nbf+1)/2 · 8 bytes, in memory only when they fit (`MemDFJK`). Otherwise they go to disk (`DiskDFJK`): many times slower, and as large in scratch.
  - Example, ωB97X-D/6-31G*: 784 basis functions and 4,901 auxiliary for b03's 302-27-2 (45 heavy atoms) give 12.1 GB; its DiskDFJK file was 15 GB.
  - With 4 GB per job, 55 of 65 large molecules (median 40 heavy atoms) on the workstation hit the 30-minute limit (2026-11-13).
  - The driver says before the SCF when the integrals will not fit ("DF-SCF: ... give the QM stage more memory"). `qm["df"]` records `nbf`, `naux`, `tensor_gb` and `algorithm` (disk or memory).
  - Rough sizes with 6-31G*: under 20 heavy atoms, below 1 GB; about 35, 4-5 GB; about 60, 12-20 GB.
  - For a set with large molecules, run the large ones separately with a larger `--qm-memory` (fewer lanes, more threads each).
- **Imaginary modes at the QM level.** With `--qm-freq`, a mode below -20 cm⁻¹ left after the tight re-optimization is handled as in the pipeline's own frequency step (`--freq-imag-retries`, default 3):
  - the driver steps 0.15 Å (largest atom) along the mode both ways;
  - it re-optimizes both, keeps the lower one and computes a new Hessian.
  - `qm["vibrations"]` records what happened: `imag_found_cm1`, `imag_steps`, `imag_left_cm1`, `imag_energy_change_ev`, `imag_max_shift_A`.
- **Descriptors.** `qm_energy_ev`, `qm_dipole_debye`, `qm_homo_ev`, `qm_lumo_ev`, `qm_gap_ev`,
  `qm_polarizability_iso_A3`, `qm_mbis_*`, `qm_zpe_kcal`, ..., `qm_surf_*`.
- **Files.** `<id>_qm_log.out`, `<id>_qm_density.cube`, `<id>_qm_esp.cube`, `<id>_qm_geometry.xyz`
  and the QM IR spectrum, written next to the other results.
- **Timings, 2 CPU threads, ωB97X-D/def2-SVP.** Water 1 s. PFBA anion in PCM water: SCF 31 s,
  properties 21 s, cubes 23 s, finite-field polarizability 142 s (PCM forces finite fields).
- **Pitfalls.**
  - PCM solvents: PCMSolver has no DMF, n-hexane, diethyl ether, octanol or ethyl acetate; those QM stages
    run in the gas phase with a note.
  - libint 2.13 makes Psi4 1.9.1 segfault: pin `libint=2.9`.
  - Cubes need density fitting: with `scf_type pk` (exact integrals, a `psi4_options` override) Psi4 1.9.1's
    ESP cube fails ("Bad BraKet type in Libint2TwoElectronInt"). The driver's default `df` changes ωB97X-D/6-31G*
    energies by 0.03-0.3 kcal/mol and dipoles by under 0.001 D. For exact integrals use `direct`: `pk` keeps
    N⁴/8 integrals on disk when they do not fit in memory (about 12 GB at 330 basis functions).
  - pint ≥ 0.25 breaks qcelemental 0.30, so every optimization fails: pin `pint<0.25`. The driver
    patches this for its own process and warns.
  - `-d3bj`/`-d4` functionals need `dftd3-python` / `dftd4-python`.
  - `quantabench-cli doctor` checks both in the Psi4 environment (its `Psi4 units` and `Psi4 -D3` / `-D4` lines).
  - PCM has no analytic gradients in Psi4: optimizations and frequencies run in the gas phase;
    energies and properties are PCM single points (noted).
  - DFT frequencies by finite differences cost 2(3N−6)+1 gradients (≈145 for PFOA).

## Surfaces (Surfaces panel, `qm_surf_*` descriptors)

From the QM density and ESP cubes: the 0.002 au density isosurface (area, enclosed volume) with the ESP
mapped on it, and the Murray-Politzer GIPF statistics: V_min, V_max, means, σ²₊, σ²₋, σ²_tot, ν, Π.
Without QM cubes, the panel draws a vdW or solvent-accessible surface colored by the point-charge ESP
of the current conformer's charges. Colors follow Spartan and GaussView (red = negative). Water at
ωB97X-D/def2-SVP: 20.5 Å³ and 36.8 Å² at 0.002 au. The 3D view shows the colour scale at its right edge, labelled
in the energy unit of Settings > Display (the panel's "Color bar in the 3D view", on by default).

The descriptors use the 0.002 au surface (Spartan's), recorded as `qm_surf_iso_au`. Published
Murray-Politzer GIPF values are on 0.001 au, where the ESP is softer (water HF/6-31G*: σ²tot 345 vs 478
(kcal/mol)² at 0.002 au), so compare with the literature only at the same isovalue. For that, the GIPF quantities
are also computed on the 0.001 au surface, under the same names ending in `_iso001`: `qm_surf_area_A2_iso001`,
`qm_surf_volume_A3_iso001`, `qm_surf_esp_min_kcal_iso001` ... `qm_surf_esp_sigma2_tot_iso001`, `qm_surf_esp_nu_iso001`,
`qm_surf_esp_pi_iso001`, `qm_surf_esp_area_pos_A2_iso001`, `qm_surf_esp_area_neg_A2_iso001`, with the isovalue in
`qm_surf_iso_au_iso001`. The polar areas and the ESP distribution stay at 0.002 au only. The 0.001 au surface lies
farther out, so the cube's grid may not hold it (the driver widens the grid until the 0.002 au surface closes, not
the 0.001 au one): then these columns are left out and the QM notes say why. HF/def2-SVP water from the QM tests'
cubes: σ²tot 437 at 0.002 au and 315 at 0.001 au, the same 0.72 ratio as the HF/6-31G* values above.

The areas where V > 0 and V < 0 (`qm_surf_esp_area_pos_A2`, `qm_surf_esp_area_neg_A2`) cut each triangle at its
V = 0 line, with V linear inside the triangle (`surfaces.signed_areas`), so they no longer depend on which side of
V = 0 the vertices next to it fall. Before 2026-12-15 they were the summed vertex areas of each sign: HF/def2-SVP
water's A₊ was 0.2 % lower at 0.002 au (18.37 against 18.42 Å²) and 0.3 % higher at 0.001 au. On the same surface
decimated to a tenth of its vertices the cut A₊ moved by 0.1 %, the summed one by 0.7 %. The means and variances
still weight each vertex by its area.

![ESP on the 0.002 au density surface of trifluoroacetic acid](img/esp_surface.png)

## Importing other programs' results

`quantabench-cli import FILE...` and File > Import calculation output read Gaussian, ORCA, Psi4, xtb,
MOPAC and other outputs through cclib (`pip install cclib`, the `interop` extra). Geometries, energies,
charges, frequencies and IR intensities become a built molecule; the Spectra panel shows and animates
its modes. Experimental spectra (CSV, JCAMP-DX including compressed forms) can be overlaid.

### Spartan documents (`.spartan`)

Spartan '24 documents go through the same command and menu item, but all documents given become **one
table**: one row per molecule and document, keyed by the molecule label (the CAS number in the PFAS QSAR
batches), so a project split into many documents needs no manual recombination:

```bash
quantabench-cli import batches/*.spartan --table all.csv --sdf all.sdf     # --conformers all: one row each
quantabench-cli import cohorts/*/*.spartan --table all.csv --wide qsar.csv # + one row per label, all levels
```

- Documents from Spartan for Windows (gzipped `Input.gz`, `PropertyArchive.gz`) and for macOS (the same
  streams uncompressed) both read. A molecule that cannot be read is counted under a named reason (no Input
  stream, Input not readable, no geometry in Input) and listed; nothing is skipped silently.
- Every row has `source_file`, `molecule_index` (position in its document), `storage` (`M0001`), `label` and
  `duplicate_label` (1 when the molecule's own label occurs in more than one molecule; nothing is overwritten),
  then `label_resolved`, `label_source`, `label_note`, `structure_key`, `inchikey`, `canonical_smiles`,
  `structure_charge`, `charge_check`, the level of theory (`spartan_version`, `spartan_task`, `spartan_method`,
  `spartan_basis`, `spartan_solvent`, `spartan_solvent_raw`, `spartan_status`), `formula`, `smiles`,
  `n_atoms`, `charge`, `multiplicity`, `n_conformers`, and every scalar Spartan property as `spartan_<name>`.
- QuantaBench columns, from quantum-chemical calculations only (units checked against Spartan's output, its
  manual and identities between the archive's values): `homo_ev`, `lumo_ev`, `gap_ev` (Spartan: hartree),
  `dipole_debye`, `zpe_kcal`, `h_corr_kcal` (H - E), `g_corr_kcal` (G - E), `entropy_cal_molK`. CPK area and
  volume, ovality, the ESP areas, Spartan's estimated polarizability, hardness, electronegativity, logP and
  the energies (a heat of formation for PM6, a total energy for DFT) stay `spartan_*`; their units are in
  `chem/io_spartan.py`. In this long table a PM6 and a DFT HOMO are both `homo_ev`, told apart by
  `spartan_method` next to them.
- **Est. Density Functional single points** (`SOPT DLXD2XV`, e.g. the conformers a multi-step conformer search
  writes out) run a ωB97X-D/6-31G* SCF and then a neural-network energy (`POSTENERGY`). They have no
  `DIPOLE_MAG`: `dipole_debye` is the SCF's dipole (`QM_DIPOLE`, debye) and `qm_dipole_level` names the SCF
  (`WB97X-D/6-31G(d)`, Spartan's `SPENERGYAT`); `spartan_spenergy` is its total energy (hartree). Neutral
  molecules only; a conformer search's own `QM_DIPOLE` is not mapped (it belongs to the Input geometry).
- **Labels.** Spartan keeps a molecule's label (the CAS number in the PFAS QSAR batches) only in the document
  it was built in; extracted conformers and the PM6/DFT documents made from them say `M0003` or `M0001[2]`,
  the documents a multi-step conformer search writes its conformers to `Molecule1`, `Molecule41`, ...
  Those rows are joined to their base document (`C1B_P5_SemiEmp_PM6.spartan` -> `C1B_P5.spartan`, which must
  be among the inputs) by structure: elements, connectivity and charge must match exactly one label there.
  `label_source` is `input`, `structure`, `ambiguous` (several base labels share the structure, e.g. an anion
  under the CAS numbers of its salts; `label_note` lists them) or `unresolved` (no base document, or the
  structure is not in it). Nothing is guessed.
- **Structure keys** QuantaBench can match: `inchikey` and `canonical_smiles` of the structure as Spartan drew
  it (its bonds and bond orders, formal charges from each atom's bond-order sum: a one-bond carboxylate O is
  O⁻, a quaternary N is N⁺; R/S and E/Z from the geometry), computed by the same function as QuantaBench's own
  species (`chem.validate.species_keys`). `structure_charge` is the drawing's charge and `charge_check` says
  whether Spartan calculated with it (`ok`) or not (`mismatch`: e.g. a quaternary ammonium calculated as -1,
  a phosphate dianion as -1; their Spartan values are not the drawn ion's).
- `spartan_solvent` is QuantaBench's solvent name (`WASSER` -> `water`); `spartan_solvent_raw` and the level
  text keep Spartan's keyword.
- **`--wide`** writes one row per resolved label with each level of theory's best result (completed first,
  then lowest energy: the conformer energy, `E_KCAL`, `POSTENERGY` for Est. DFT jobs, `OPTENERGY`) as prefixed
  columns: `conf_*` (conformer search), `mm_*`, `pm6_*`, `dft_*`, ... plus
  `<prefix>_level`, `<prefix>_n_rows` (e.g. conformers at that level) and `<prefix>_n_failed`. The prefix
  comes from the method and task, not the document name; when a run has two levels with one prefix, each
  gets its level appended (`conf_dlff03`, `conf_mmff`), so a column never mixes levels. The command prints
  the prefixes it used. An **ambiguous structure** gets one row of its own keyed by its structure:
  `label_resolved` empty, `label_source` = ambiguous, `cas_candidates` = the CAS numbers it could be
  (`;`-separated). Comparing a QuantaBench run with this table: [VALIDATION.md](VALIDATION.md).
- Conformer libraries (conformer searches): `n_conformers` and the lowest-energy saved conformer's values
  (`spartan_conf_energy_kcal`, `spartan_conf_boltzmann_weight`, ...; Spartan's kcal/mol).
- Geometry: the `Input` coordinates. After a Spartan optimization (PM6 `OPT`) these are still the starting
  geometry (the optimized one is not read yet); such rows say so in `spartan_notes`.
- `--sdf` writes the reported geometries (bonds from Spartan) with the label and source columns, ready for a
  QuantaBench run; per-atom Spartan values (e.g. MMFF charges) are SDF atom properties.
- Documents are read molecule by molecule (olefile, pure Python), so memory stays flat (the staged sample of
  7 documents, 2,750 molecules, 102 MB: 10 s on 2 cores, under 200 MB).
- In the GUI, every molecule of a document becomes one result with its saved conformers ranked.

## PubChem (`quantabench-cli pubchem`)

`chem/pubchem.py` is a PUG REST + PUG View client; `pubchem enrich` runs it over a molecule list:

```
quantabench-cli pubchem enrich cas_list.csv --out enriched.csv                       # CAS and/or SMILES columns
quantabench-cli pubchem enrich RUN_DIR --validate --experimental --out enriched.csv --records experimental.csv
quantabench-cli pubchem enrich cas_list.csv --offline --out enriched.csv            # from the cache only
quantabench-cli pubchem lookup 335-67-1 --experimental                              # one identifier
```

- **Input:** a CSV/Excel table, an SD file, or a QuantaBench run folder or merged tables (`summary.csv`, or a
  phases folder's `paired.csv`). A molecule is looked up by its CID column, else its CAS RN (`--id-col`, a CAS
  column, or an id/name that is a valid CAS RN), else the InChIKey as drawn, the SMILES, the name or DTXSID. A
  CAS RN with several CIDs keeps the ones that list it as a registry number (xrefs RN).
- **Output:** one row per molecule, the input's columns then `pubchem_*`:
  - `pubchem_status` and `pubchem_query`;
  - `pubchem_cid` and `pubchem_cids`, plus the CID's title;
  - `pubchem_cas` (the first CAS RN among the synonyms, check digit verified), `pubchem_cas_all`, and
    `pubchem_cas_in_xrefs`;
  - formula, molecular weight and exact mass, SMILES and connectivity SMILES, InChI and InChIKey;
  - XLogP, TPSA, complexity, H-bond donor and acceptor counts, rotatable bonds, charge, heavy atoms.

  PubChem renamed CanonicalSMILES/IsomericSMILES to ConnectivitySMILES/SMILES in 2025, and a request for the
  old names now returns only the new ones; the client asks for the new names and reads the old ones too.
- **`--validate`** compares QuantaBench's structure with PubChem's for the molecule's CAS RN by standard InChIKey:
  - `match`;
  - `stereo_differs`;
  - `charge_or_protonation_differs` (same first block, or a salt and its parent);
  - `component_of_mixture` (PubChem's record has several components and QuantaBench's structure is one; the
    note names the others and says when QuantaBench kept a smaller component than the largest);
  - `different_structure`;
  - `cas_not_in_pubchem`;
  - `ambiguous_cas`;
  - `no_cas` or `no_structure` where there is nothing to compare.

  QuantaBench's structure is the input as drawn (`input_inchikey`) and the computed species (`inchikey`), and
  the better agreement counts.
- **`--experimental`** fetches each CID's PUG View "Experimental Properties" (one request) and keeps surface
  tension, density, boiling and melting points, vapor pressure, viscosity, solubility, logP, pKa, refractive
  index, heat of vaporization, critical constants and the physical description as records. Each record has:
  - the raw string and the parsed value (ranges, ±);
  - the unit and the value in a standard unit (surface tension in mN/m; dyn/cm = mN/m, N/m x 1000);
  - the temperature, the source and its id, the reference with its DOI, and the URL;
  - a condition class for the liquid properties: `pure_liquid`, `aqueous_solution` (with the concentration)
    or `unknown` (+ `needs_review`). The class comes from the text, the reference (CRC Handbook, Jasper, Yaws,
    DIPPR: pure; surfactant literature: likely aqueous) and the melting point: a compound that is solid at the
    temperature gives no pure-liquid value there.

  The row gets a summary: the best pure-liquid surface tension near 25 °C, the lowest aqueous one, a liquid
  density, mp, bp and the parachor M σ^¼/ρ. `--records FILE` writes every record in long form. Why the two
  kinds of surface tension must be kept apart, and the source survey, are in docs/SURFACE_TENSION.md.
- **Usage policy:** at most 5 requests/s and 400/min (`--rate`, default 4/s). The client reads
  `X-Throttling-Control` and spaces requests out when a status is Yellow (x2; x1.5 for the service status) or
  Red (x4; x2 for the service), and pauses 60 s on Black. It retries 503/504 with backoff (2-32 s). The
  User-Agent is `QuantaBench/<version> (+https://github.com/brandonbtm29/QuantaBench)`, with no email.
  Requests are batched where PUG REST allows: properties 100 CIDs a request, synonyms and registry numbers 50.
- **Cache:** every answer (200, 404, 400) goes into one SQLite file, by default the per-machine cache folder
  (`QUANTABENCH_CACHE_DIR/pubchem/pubchem_cache.sqlite`; Settings > Lookups > PubChem cache > Folder, or
  `--cache DIR`, elsewhere). An interrupted run (Ctrl+C, network loss: it stops after 10 failures in a row) resumes
  from where it stopped when run again, and `--offline` never touches the network. Keep the cache out of SyncThing
  unless only one machine writes it. Settings > Lookups > Maximum age (`lookups.pubchem_max_age_days`, 0 = no
  limit) makes an older answer a miss: it is asked again and replaced; `--offline` still reads it.
- **Requests for a list of N molecules** with an empty cache: about N lookups + N/100 + 2·N/50 batches, plus N
  PUG View records with `--experimental`. For 14,000 CAS RNs that is about 14,700 requests (1 h at 4/s) without
  `--experimental` and 28,700 (2 h) with it, while PubChem reports Green; up to 4x longer under Red.
- `chem.inputs.lookup_name` (names typed in the GUI or CLI) goes through the same client, so its lookups are
  rate-limited and cached too.

### One target value per molecule (`pubchem targets`)

```
quantabench-cli pubchem targets experimental.csv --out st25.csv                    # σ at 25 °C from 20-30 °C records
quantabench-cli pubchem targets experimental.csv --out st25.csv --window 20,25     # only 20-25 °C records
quantabench-cli pubchem targets experimental.csv --out rho25.csv --heading Density
```

`chem/pubchem_targets.py` turns the long-form records of `enrich --records` into a training table, one row per
molecule (docs/SURFACE_TENSION.md, "Data assembly", step 3):

- **Records used:** the heading (default Surface Tension), the condition classes (`--class`, default
  `pure_liquid`), a stated temperature within `--window` (default 20-30 °C). Left out and counted per molecule:
  `needs_review` records (`--include-review`), estimated, calculated or predicted values (`--include-estimated`),
  records without a temperature (`--allow-no-temperature` takes them as at the target, flagged), other classes,
  and implausible values.
- **Unit slips:** a surface tension outside 5-80 mN/m is repaired when a factor 1000 brings it inside and the text
  names N/m (HSDB prints CRC values as "38.00 N/m at 25 °C"; "43.55 dynes/cm; 0.04355 Newtons/meter" is read as
  0.04355 dyn/cm), flagged `unit_repaired`; otherwise it is left out (`excluded_implausible`).
- **To the target temperature** (`--t`, default 25 °C): value + slope x (target - T). The slope is the molecule's
  own when its usable records span at least 10 K within 75 K of the target and the fit lies in the plausible range
  (surface tension -0.3 to -0.02 mN/m per K; `--slope-range`), else the default (`--slope`; -0.1 mN/m per K,
  density -0.001 g/cm³ per K). `slope_source` says which.
- **One value per reference** (its record nearest the target), tiered by the reference text: `compilation` (CRC
  Handbook, Riddick's Organic Solvents, Jasper, Daubert & Danner/DIPPR, Lange, Yaws, TRC, Landolt-Börnstein),
  `other`, `chris` (the U.S. Coast Guard's CHRIS manual, whose values are rounded and sometimes estimated). The
  `value` is the median over the best tier present; `value_all_median`, `spread_all` and `references` keep every
  reference, and a spread above `--spread-flag` (2) is flagged.
- **Every molecule with a record of the heading gets a row:** `status` is `ok` or why there is no value; the raw
  value, its temperature and the correction stay in the row.

On the 2026-11-05 pull (391 molecules with a surface-tension record): 213 get a σ(25 °C) from 20-25 °C records
(80 from compilations, 81 other, 52 CHRIS), 25 of them with their own slope; 4 had a unit slip repaired, and 2 had
only implausible values.

## Liquid-slab MD and surface tension (`md liquid-slab`, `md surface-tension`; MD-2)

What the run does and how to read its result, for users: the "Surface tension from MD" chapter of the methods guide
(Help > Methods guide..., [METHODS.md](METHODS.md#st-overview)). This section is the reference for every option.

A pure liquid's surface tension σ from a liquid-vapour slab in LAMMPS, starting from a SMILES:

```
quantabench-cli md liquid-slab --smiles "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name c6f14 -o c6f14_ewald \
    [--ff oplsaa|oplsaa-pf|oplsaa-any|ligpargen-cm1a-lbcc|ligpargen-cm1a-lbcc-wjlj|openff|gaff2] [--fccf-torsion gromacs|wj2001] [--ether-torsions black2017|refit2026] \
    [--long-range auto|ewald|cutoff] [--cutoff RC] [--purpose screen|reference] \
    [--gpu auto|yes|no] [--size pilot|full] [--molecules N] [--refs measured] [--sigma-ref 12.23 --density-ref 1.67 --ref-note "..."]
cd c6f14_ewald && lmp -in in.bulk && lmp -in in.slab          # README.txt: OpenMP, MPI and GPU commands
quantabench-cli md surface-tension c6f14_ewald                 # sigma +- error, densities, checks (.json, .md)
quantabench-cli md liquid-slab --list-ff                       # which force fields are installed
```

The folder runs with the plain `lmp` executable (no Python at run time): `system.data` (atom_style full, the packed
box), `ff.params` (coefficients), `in.bulk`, `in.slab`, `in.run` (both), `README.txt` (the model, every parameter
with its source, the commands) and `liquid_setup.json` (every setting and parameter). Any `index` variable can be
changed at run time, e.g. `lmp -in in.slab -var production_ns 2`.

**Protocol.** The box (pilot: 4 x 4 nm lateral, full: 5 x 5 nm; a 10 nm liquid slab either way, about 490 and 760
molecules of C6F14) is packed at QuantaBench's density estimate (`chem.estimates`) by Packmol, or, without
Packmol, as a lattice that the bulk input compresses (NVT + `fix deform`, in as many runs along one straight path
as keep each run's shrink of a box edge within 5 %: PPPM sets its grid's margins when a run starts, and one run that
shrank a C6F14 box by 30 % put an atom out of its range; `md.liquid.compress_chunks`). `in.bulk`: minimization, a 10 ps
warm-up at 0.5 fs, 1 ns NPT at 298.15 K and 1 atm (Nosé-Hoover thermostat and barostat, 1 fs, isotropic),
`bulk_final.data`. `in.slab`: every molecule made whole across z (unwrapped coordinates, centres of mass back in
the bulk box), 5 nm of vacuum added on each side (still periodic in z), then NVT at 298.15 K, 2 ns to settle
plus 10 ns of production; the pressure tensor every 10 fs (`fix ave/time`), the mass density in 0.5 Å bins along z
averaged over 10 ps blocks (`compute chunk/atom bin/1d` + `fix ave/chunk`), `fix momentum` against drift.

**The start** (SLAB-START-1, Brandon 2026-11-29). Until then every lattice start copied one conformer (the lowest
MMFF94s of ≤ 30 ETKDG conformers) onto every site, all aligned on their principal axes, and OPLS-AA/PF slabs read σ
high against ThermoML (C6F14 +2 %, C7F16 +5 %, C8F18 +10 %, C7F14 +13.5 %, C6F6 +16 %), so the start was a suspect.
Three options, recorded in `liquid_setup.json` (`config` and `start`), `run.json` (`system.packing`: orientation,
conformers and their molecules, the start's S; the protocol's stages) and README.txt ("THE START"):

| option | what | default |
|---|---|---|
| `--orientation random\|aligned` | lattice start: `random` turns every molecule by its own rotation, uniform over SO(3), in cubic cells of the molecule's diameter (twice its largest atom distance from its centre) + the 2 Å tolerance, so no turn can bring two molecules closer than 2 Å; the start is isotropic but less dense (C8F18: 0.34 g/cm³ against 1.33 aligned, before the same 50 ps compression to 1.74). `aligned`: every molecule on its principal axes, as every build before SLAB-START-1 (the same positions and box, number for number). Packmol starts (where Packmol is found) are random anyway and unchanged | `random` |
| `--conformers auto\|N`, `--conformer-window KCAL` | up to N distinct low-energy conformers within the window (QuantaBench's own search, `chem.conformers`: the same 30 ETKDGv3 embeddings and seed as the single-conformer start, MMFF94s, RMSD 0.5 Å), Boltzmann-weighted at the run's temperature, the molecules per conformer rounded from the weights and assigned at random (`md.liquid.conformer_ensemble`). MMFF94s ranks them, not the liquid's force field: for perfluoroalkanes it favours gauche-rich chains, which OPLS-AA relaxes to ~6 % gauche within the bulk NPT (the C8F18 controls, 2026-11-29), so the ensemble diversifies the start (C8F18: helices of both hands, different gauche patterns) rather than fixing a population. A rigid molecule (C6F6) has one conformer | `auto` since 2026-12-24 (CONF-START-1, below: up to 8 with a backbone torsion, else 1); 1 = the lowest everywhere, the default before; 3 kcal/mol |
| `--conformers-from RUN_FOLDER` | the conformers and relative energies of a QuantaBench run folder's molecule with the same structure (`<id>_summary.json` + `<id>_conformers.sdf`, `QB_RelEnergy_kcal`, refined by that run's method, e.g. GFN2-xTB), matched to the typed molecule's atoms by their bonds (equivalent atoms may come back relabelled: the same geometry) | none |
| `--anneal-temperature K`, `--anneal-ps`, `--cool-ps` | melt-and-cool: after the warm-up (and a lattice start's compression), NVT at K at the liquid density for `--anneal-ps`, then a linear cool to the run's temperature over `--cool-ps`, then the bulk NPT as before. In both engines: `in.bulk`'s `fix nvt temp ${T_anneal} ${T}` with `run ... upto start ${anneal_end} stop ${cool_end}` (a resumed segment continues the ramp), and `md.openmm_run`'s `Cool` (the Langevin thermostat's temperature from the step); `run.json` has the stages `anneal` and `cool` (kind `nvt`), so pauses, resumes and the ETA know them | off; 200 ps + 200 ps |

**Conformers by default: `auto` (CONF-START-1, 2026-12-24).** Until then every liquid started from one conformer,
the lowest MMFF94s one of a search that used the run's seed. Two finished builds of perfluorodibutyl ether showed what
that can do. Their seeds gave different conformers: one had a C-C-C-O torsion near 53°, the other had both near 170°.
That torsion (`pfe OS-CF-CF-CF` in OPLS-AA/PF) did not change state in any of the 371 molecules over 13 ns at 298 K.
So the two "repeats" were two different liquids, and their densities differed. The C-C-C-C torsions did relax.

- **What `auto` does.** A molecule with a backbone torsion starts from up to 8 distinct conformers within the window,
  Boltzmann-weighted by their MMFF94s energies at the run's temperature and assigned at random. A molecule without
  one (propane, C3F8, a ring with CF3 groups) starts from one conformer, as before. A backbone torsion is a bond that
  is not in a ring, between two atoms that each carry another atom that is not a chain end. Hydrogens, fluorines and
  other atoms with one bond are chain ends.
- **The same conformers for every seed.** The search behind `auto` uses one fixed seed (42), so every build of a
  liquid starts from the same set. The seed of the run still decides where each molecule sits, how it is turned and
  which conformer it gets. Copies of one conformer that differ only by a turned CF3 or CH3 group are left out.
- **It is a hedge, not an equilibrium start.** MMFF94s energies are not the populations of the run's force field. For
  perfluoroalkanes MMFF94s favours gauche-rich chains that OPLS-AA relaxes. A torsion that cannot cross its barrier
  in the run keeps MMFF94s' mix instead. What the default buys is that two builds of a liquid no longer differ by
  the luck of one conformer, and that the report can see a stuck torsion (the check below).
- **What the earlier test says.** On C8F18, whose torsions relax, an 8-conformer start moved σ by +0.45 ± 0.80 mN/m,
  which is nothing, and cost about 8 % more run time. So liquids whose torsions relax should not change.
- **`--conformers 1`** gives the start from one conformer. `--conformers N` asks for up to N with the run's seed, as
  before. The choice and its reason are in `liquid_setup.json` (`start.conformers`: `requested`, `why`, the energies
  and the molecules per conformer), run.json and README.txt. Bulk-liquid and viscosity folders take the same options.
- **Folders that exist** keep their start. Ring puckers are not covered: an axial and an equatorial chair are not
  mixed on purpose, and the check does not look at ring bonds.

**Stereo the SMILES leaves open (STEREO-1, 2026-12-24).** The SMILES of perfluoro-4-isopropyl-1-methylcyclohexane
without `@` marks does not say whether the two groups are cis or trans. The conformer search then gave whichever
isomer its seed led to: of three finished builds two were trans and one was cis, and their surface tensions differed.
Now:

- **The build says so.** A stereocentre, a double bond or a ring's cis/trans that the SMILES leaves open gives a
  warning: in the command's output, as a pre-flight finding (`stereo`, so Simulate's Review shows it), in README.txt
  and in the folder's notes. It names the open centres (`C5, C13`) and the isomer that was built.
- **The isomer is the same for every seed.** Mirror images count as one. Of the others the one with the lowest
  MMFF94s energy is built, from a conformer search with a fixed seed. The warning lists the candidates and their
  energies. More than 8 distinct isomers are not compared: the first in SMILES order is built.
- **It is recorded.** `liquid_setup.json` has the isomeric SMILES of what was built (`start.stereo.built_smiles`, and
  `molecule.stereo`), also when nothing was open. run.json has it under `system.packing`.
- **Write the stereo to choose.** MMFF94s decides which isomer is built, not which one is in the bottle. A commercial
  liquid may be a mixture of isomers, which is not built. Put `@`, `@@`, `/` and `\` in the SMILES for the isomer you
  mean. `--stereo error` stops instead of warning.
- When only mirror images are open (one stereocentre), the finding is a note: either hand is the same liquid in
  these force fields.

**Did the backbone torsions move? (CONF-CHECK-1, 2026-12-24).** `md surface-tension` compares the state of every
backbone torsion in every molecule between the start (`system.data`) and the end of the slab (`slab_final.data`).
The states are cis (|angle| below 30°), gauche (30 to 120°) and trans (above 120°). One torsion is taken per central
bond. At a branch the widest of the bond's angles counts. It warns for a torsion when:

- every molecule started in one state that is not trans, and at least 99 % are still in it; or
- the molecules started in a mix of states, and fewer than 1 % changed theirs.

The warning names the torsion by its atom types and atoms, e.g. `pfe OS-CF-CF-CF (atoms 5-8-11-14)`, and says that
the run may not be at conformational equilibrium. `surface_tension.json` has the table (`torsion_states`).
`md bulk-properties` adds the same warning to its notes, from `bulk_final.data`. A torsion that sits in trans from
start to end does not warn, because a stiff torsion with one populated state looks the same. So no warning is not
proof: a build that started all trans and is stuck there passes. Compare a second build (`--conformers`), or melt
and cool (`--anneal-temperature`), when it matters.

**Which anneal temperature.** High enough that the liquid forgets its start in 200 ps, well below its critical
temperature so that the NVT box at liquid density stays one liquid phase (it is a compressed liquid there, at a
high pressure, which NVT allows). About 0.8 T_c: 400 K for C8F18 (T_c 502 K), C9F20 (higher still) and C6F6 (517 K),
about 360 K for C6F14 (448 K). A model that overbinds has a higher T_c than the measured one, so the margin errs on the
safe side. It costs 0.4 ns of NVT, about 3 % of a 13 ns run.

**Isotropy checks** (`md.isotropy`). The molecules' axes (the longest axis of a rod-like molecule, the normal of a
disc-like one such as C6F6's ring, from the mass-weighted gyration tensor; none for a near-spherical one) and the
nematic order parameter S, the largest eigenvalue of Q = ⟨(3 u⊗u − I)/2⟩:

- **after the bulk NPT**: the run supervisor writes `isotropy.json` once the bulk part is done (and logs an `ok`/`warn`
  line); `md surface-tension` reads it, or computes it from `system.data` and `bulk_final.data`. It reports S, the
  alignment with the lattice axes (⟨P2(u·x)⟩, ⟨P2(u·y)⟩, ⟨P2(u·z)⟩; an aligned start has +1, −0.5, −0.5) and the start's
  S for comparison;
- **per production block of the slab** (the σ blocks, from the saved frames: `slab.dcd` of an OpenMM run, at most 50
  per block, or LAMMPS' `slab.lammpstrj`): S and ⟨P2(cos θ)⟩ to the surface normal in the slab's centre (|z − zc| <
  z0 − 2d, md surface-tension's plateau) and in the two interfacial layers (z0 − 2d to z0 + 2d), next to each block's σ,
  in `surface_tension.md`'s "Isotropy" table and `surface_tension.json` (`isotropy_bulk`, `isotropy_slab`).

S is never compared with a fixed number: N randomly oriented molecules have S ≈ 0.8/√N (0.041 for 388, p99 0.080), so
each check computes the **isotropic baseline for that N** from 4000 sets of N random unit vectors (mean, standard
deviation, 99th percentile; seeded). A liquid is a little more ordered than random vectors because neighbours align
(G2 = 1 + ⟨Σ_{neighbours} P2(u_i·u_j)⟩ ≈ 1.3-1.5 within 1.5 times the cube root of the volume per molecule), which
raises an isotropic sample's S as N/G2 independent molecules would; G2 is measured in the same frame and the verdict
uses the baseline of N/G2 molecules (both baselines are reported). The original C8F18 slab: centre S 0.055-0.087 per
block against 0.060 ± 0.021 (p99 0.117; G2 1.49, 182 of 271 molecules independent), bulk S 0.058 against 0.049 (p99
0.096); C6F6 centre 0.034-0.041 against 0.037 (p99 0.073); interfacial layers ~0.13-0.15 (C8F18), with ⟨P2⟩ to the
normal near 0 (the coordinator's ordering analysis of the same runs, gauche 6-7 %, found no ordering either). The
checks:

| check | `warn` when |
|---|---|
| bulk isotropy after the NPT | S above the liquid baseline's 99th percentile, or a lattice-axis ⟨P2⟩ beyond ±3 √(G2/5N) |
| slab centre isotropic in every block | a block's mean S above the centre's liquid baseline 99th percentile |
| slab centre S has no trend | the slope of S over the blocks beyond 3 standard errors and its change over the production run larger than the baseline's standard deviation |

The interfacial layers are reported, never judged: a liquid-vapour interface may order molecules for real.
`md surface-tension --no-isotropy` skips the frames.

**Long-range interactions** (`md.long_range`, MD-LR). Two methods, a cutoff, and the k-space accuracies, each a
command-line option; without a choice the folder gets the recommendation for its setup (below), and the
recommendation is printed and written to README.txt and `liquid_setup.json` (`long_range`) either way:

| `--long-range` | pair and kspace styles | σ | runs on |
|---|---|---|---|
| `ewald`: full long-range dispersion | `lj/long/coul/long long long rc` (rc 12 Å) + `pppm/disp`: Coulomb 1e-6; dispersion G = 2.77/rc and a mesh no coarser than 0.52/G, from the box (the slab-safe rule below) | the r⁻⁶ sum is complete: no tail correction, the slab keeps the bulk density (in 't Veld et al. 2007; Isele-Holder et al. 2012) | CPU (OPENMP, INTEL, OPT; LAMMPS has no GPU styles for it) |
| `cutoff`: LJ cutoff + tail | `lj/cut/coul/long rc` (rc 16 Å) + `pppm 1e-6` (1e-5 until 2026-11-24) | raw σ biased low (up to 20 % for alkanes at 12 Å, Ismail et al. 2007); the analysis adds the tail (below), which does not restore the slab's density | CPU or GPU package |

| option | what | default |
|---|---|---|
| `--cutoff RC` | **LJ cutoff (screening length)**, Å (8-30): the real-space cutoff of the LJ and Coulomb terms; with `cutoff` the LJ ends there | `ewald` 12, `cutoff` 16 |
| `--purpose` | what the recommendation aims at: `screen` (σ to a few %, the fastest on the machine) or `reference` (numerically converged, no tail approximation) | `screen` |
| `--gpu` | can LAMMPS use a GPU on the machine that will run the folder? `auto`: this computer's (`lmp -h` lists the GPU package and a GPU, and the MD benchmark's CPU/GPU check, if run, passed) | `auto` |
| `--coulomb-accuracy A` | PPPM's relative force accuracy | 1e-6 (`cutoff` used 1e-5 until 2026-11-24, below) |
| `--disp-grid` | `ewald`'s dispersion k-space: `spacing` (the rule) or `accuracy` (LAMMPS picks G and the mesh) | `spacing` |
| `--disp-gewald G`, `--disp-spacing H` | the rule's G (1/Å) and largest mesh spacing (Å) | 2.77/rc, 0.52/G |
| `--disp-accuracy REAL KSPACE` | `force/disp/real`, `force/disp/kspace` (kcal/mol/Å) for `accuracy` | 1e-5 2e-5 |
| `--coulomb-mesh` | `cutoff`'s Coulomb k-space (plain `pppm`): `spacing` (G from `--coulomb-accuracy`, one mesh spacing h ≤ 0.47/G in all three directions, from the box; the rule below) or `accuracy` (LAMMPS picks the mesh, about 1.5 times coarser along a slab box's z) | `spacing` |
| `--dispersion` | the method and cutoff in one word, as before MD-LR: `ewald`, `cutoff12`, `cutoff16`, ... | |

The bulk NPT of the cutoff variants uses `pair_modify tail yes` (valid in a homogeneous liquid, so the bulk density
is right); the slab never does. With Lorentz-Berthelot mixing (openff, gaff2) the `ewald` variant adds
`kspace_modify mix/disp geom` (geometric mixing in k-space only; LAMMPS Howto_dispersion).

**Why `ewald`'s defaults changed (slab-safe pppm/disp).** Until MD-LR the inputs used LAMMPS Howto_dispersion's
accuracies, `force/disp/real 1e-4` and `force/disp/kspace 2e-3`, with Coulomb at 1e-5. LAMMPS turns accuracies into
G and a mesh with an error estimate for a uniform density; a slab is half vacuum, and for pilot A's C6F14 slab
(40.3 x 40.3 x 200.9 Å) it chose G 0.171 1/Å and a **2 x 2 x 8** dispersion mesh. Re-evaluating A's 101 production
frames with other settings (`Runs\md-pilot-2026-11-20\mesh_check_2026-11-22\mesh_check.md`, on the workstation;
the same frames, so the differences carry little noise):

| settings | dispersion G, grid | Coulomb grid | Δσ against A (mN/m) | ms/step (8 threads) |
|---|---|---|---|---|
| A (the old default) | 0.171, 2 x 2 x 8 | 1e-5: 15 x 15 x 72 | 0 | 9.3 |
| A's G, `mesh/disp 10 10 50` / `20 20 100` | 0.171, 10 x 10 x 50 / 20 x 20 x 100 | 1e-5 | +1.19 / +1.19 ± 0.02 | 9.3 / 10.0 |
| `force/disp/real 1e-5`, `force/disp/kspace 2e-5` | 0.231, 18 x 18 x 90 | 1e-5 | +1.49 ± 0.02 | 10.4 |
| the same, `mesh/disp 30 30 150` | 0.231, 30 x 30 x 150 | 1e-5 | +1.49 ± 0.02 | |
| **A-fine's: those + Coulomb 1e-6** | 0.231, 18 x 18 x 90 | 1e-6: 24 x 24 x 120 | **+1.33 ± 0.03** | 13.1 |
| `force/disp/real 1e-6`, `force/disp/kspace 2e-5`, Coulomb 1e-6 | 0.272, 24 x 24 x 120 | 1e-6 | +1.36 ± 0.03 | |
| Coulomb 1e-7 | 0.231, 18 x 18 x 90 | 1e-7: 40 x 40 x 200 | +1.34 ± 0.03 | 26.6 |

So A's 10.70 mN/m was 1.36 ± 0.03 low for numerical reasons: the dispersion mesh −1.19, the real-space truncation
of r⁻⁶ −0.30 (at G·rc = 2.05 the real-space part still carries 21 % of r⁻⁶ at rc and drops what lies beyond), Coulomb
PPPM at 1e-5 +0.15. A-fine's settings are converged to 0.02-0.03 mN/m and cost 40 % more than A's (6.6 against
9.3 ns/day in a 2,000-step benchmark on 8 threads). The defaults are those settings, written as a rule that does
not depend on LAMMPS' estimate:

- `kspace_modify gewald/disp G order/disp 5` with **G = 2.77 / rc** (A-fine's slab: 0.2305 at 12 Å); 1.8 % of r⁻⁶ is
  left at rc (G·rc 3.26 moved σ by only 0.02-0.03 more);
- `kspace_modify mesh/disp $(ceil(lx/v_disp_h)) ...` with **h = 0.52 / G** (2.25 Å at 12 Å), computed by LAMMPS from
  the box after `read_data` and again after the slab's box is opened; pppm/disp rounds each count up to a product of
  2, 3 and 5. For A's box that is A-fine's 18 x 18 x 90 exactly. In the mesh check h·G = 0.69 (at A's G) and 0.57
  (at G 0.28) were still converged, 1.17 lost 0.19 mN/m;
- Coulomb PPPM at 1e-6.

The rule is the default because it is the more robust of the two ways: the mesh follows the box whatever the vacuum
(an accuracy-based mesh shrinks as the vacuum grows), and the bulk and the slab get the same G (LAMMPS' estimate gave
A-fine 0.2375 in the bulk and 0.2305 in the slab). `--disp-grid accuracy` keeps LAMMPS' choice, with A-fine's
accuracies by default. The literature's explicit surface set (Isele-Holder et al. 2012: G 0.28, h ≈ 4.2 Å, rc 10 Å)
came out about 0.2 mN/m low for this slab with its 4.2 Å mesh and converged with a 2 Å one (mesh check). Folders
written before MD-LR keep their settings: nothing reads the defaults at run time.

**Why the `cutoff` runs' Coulomb mesh is set (MD-LR-2, 2026-11-24).** Plain `pppm` estimates its error separately
along x, y and z for a uniform density, and lets a five times longer edge have a coarser spacing: for the pilots'
40 x 40 x 200 Å slab boxes it chose meshes about 1.5 times coarser along z than along x and y. In a slab, half of the
box is vacuum and that error goes into Pzz. Re-evaluating pilot C's 101 production frames (C6F14, 12 Å; the
workstation's runs in `Runs\md-pilot-2026-11-20\followup_checks_2026-11-23\`, the rule's in the cloud with the
same frames; LAMMPS builds that agree to 1e-8 mN/m per frame):

| Coulomb settings | G (1/Å), grid | h·G x / z | Δσ against C's run (mN/m) | against converged |
|---|---|---|---|---|
| C's run: PPPM 1e-5, LAMMPS' mesh | 0.2115, 18 x 18 x 60 | 0.47 / 0.71 | 0 | +2.37 |
| PPPM 1e-6, LAMMPS' mesh | 0.2399, 27 x 27 x 90 | 0.36 / 0.54 | −2.04 ± 0.03 | +0.32 |
| PPPM 1e-7 / 1e-8, LAMMPS' mesh (converged) | 0.2712 / 0.2998, 45 x 45 x 150 / 80 x 80 x 240 | ≤ 0.36 | −2.37 ± 0.03 | 0 |
| C's G, isotropic 18 x 18 x 90 | 0.2115 | 0.475 | −2.36 ± 0.03 | +0.007 |
| **the rule at 1e-5** | 0.2014, 18 x 18 x 90 | 0.45 | −2.35 ± 0.03 | +0.02 ± 0.03 |
| **the rule at 1e-6** | 0.2378, 24 x 24 x 108 | 0.40 / 0.44 | −2.35 ± 0.03 | **+0.013 ± 0.004** |

Pilot B (16 Å, where most of the Coulomb sum stays in real space) read 0.30 ± 0.02 high the same way, 0.025 at 1e-6
with LAMMPS' 20 x 20 x 72; the rule at 1e-6 (G 0.1768, 16 x 16 x 80) is within 0.002 ± 0.004 of converged. So the
inputs of the `cutoff` variants set the mesh themselves (`--coulomb-mesh spacing`, the default):

- `kspace_modify gewald G` with **G LAMMPS' own first estimate for the accuracy**, sqrt(−ln(acc·√(N·rc·V) / (2 Σq²)))
  / rc (the real-space error at rc equal to the accuracy; LAMMPS then shifts G a little for its own mesh), computed
  in the input from the box it runs in and pinned, so h·G is what the rule says (`md.long_range.coulomb_gewald`);
- `kspace_modify mesh $(ceil(lx/v_coul_h)) ...` with **h = 0.47 / G** in all three directions, after `read_data`
  and again after the slab's box is opened; PPPM rounds each count up to a product of 2, 3 and 5.

It costs nothing: 24 x 24 x 108 has fewer points than LAMMPS' 27 x 27 x 90 for pilot C at 1e-6, and pilot B's box at
1e-6 gets 16 x 16 x 80 against LAMMPS' 20 x 20 x 72. `pppm/disp` (`ewald`) is not affected: it already picks an
isotropic Coulomb mesh (A-fine's 24 x 24 x 120). `--coulomb-mesh accuracy` keeps LAMMPS' choice, with a warning for a
slab. Folders written before MD-LR-2 keep LAMMPS' mesh, also when a segment is resumed.

**The recommendation** (`md.long_range.recommend_long_range`). From the setup (slab or bulk, the box, the molecules
and atoms, whether LAMMPS can use a GPU on the machine, the purpose) it picks the method, cutoff, accelerator and
accuracies, says why in one line, and gives a speed. The speed is this computer's own MD benchmark when it has a
record of the recommended accelerator and dispersion (`machines --bench md`, MD-BENCH-2; preferring the setup's
geometry, slab or bulk), else the pilots' (C6F14, OPLS-AA W&J, 9,780 atoms, the workstation); either is scaled to the
setup's atoms like `md estimate` (docs/WORKERS.md, "The MD benchmark": with the box known, the k-space share by the
box volume). The line names its source: `(this machine's MD benchmark: gpu-cutoff16@slab ...)` or `(pilot table:
pilot B, GPU + 6 CPU threads)`. The benchmark is used only with `--gpu auto` (this computer), and an unverified GPU
record never is:

| setup | recommended | because | pilot speed |
|---|---|---|---|
| slab, OpenMM engine with a GPU that has FP64 (screen or reference) | `ewald` as LJ-PME on the GPU, σ samples in double precision every 40 fs | **the GPU σ screen** (GPU-SCREEN-2): it reproduced A-fine's converged σ (12.52 ± 0.39 mN/m against 12.62 ± 0.40, and 12.46 ± 0.23 pooled over four LAMMPS runs; on the fly − a double-precision rerun of its frames +0.006 ± 0.001) with no tail and the slab at the bulk density | 57 ns/day (GPU + 1 thread) |
| slab, GPU usable (LAMMPS' GPU package, or OpenMM on a GPU without FP64), lateral box > 33 Å, screen | 16 Å cutoff + tail, on the GPU | pilot B reproduced Tsige & Grest: 11.41 ± 0.30 (Coulomb-corrected) against 11.25 mN/m; as a screen it reads 9.6 % below A-fine's 12.62 | 21.0 ns/day (GPU + 6 threads) |
| slab, CPU only | `ewald`, the defaults above | a cutoff's speed comes from the GPU (16 Å: 3.9 ns/day on 4 threads); no tail, and the slab stays within 0.5 % of the bulk density (A-fine: −0.44 %) | 5.85 (8 threads) |
| slab, GPU, lateral box ≤ 33 Å | `ewald` | 16 Å does not fit (`plan_box` needs > 2 rc + 1), and shorter cutoffs bias a slab | 5.85 (8 threads) |
| a reference value | `ewald`, the defaults above | converged to ~0.03 mN/m, no tail approximation; A-fine: 12.62 ± 0.40 mN/m for C6F14 | 5.85 (8 threads) |
| bulk liquid | 12 Å cutoff + LAMMPS' homogeneous tail | valid in a uniform liquid: C 1.6714, B 1.6719 and A-fine 1.6716 g/cm³ | 13.4 (GPU + 4 threads) |

Warnings (never blocking): a cutoff under 16 Å in a slab (pilot C at 12 Å: plateau 4.7 % below its bulk, σ + tail
8.76 mN/m, Coulomb-corrected, 31 % below A-fine's 12.62: the tail does not restore the density), LAMMPS' own Coulomb
mesh for a cutoff run in a slab (`--coulomb-mesh accuracy`: pilot C read 2.37 mN/m high), a cutoff + tail for a
reference value (a residual low bias: B's 11.41 against A-fine's 12.62, −9.6 %; −5 % for hexane at 16 Å,
Isele-Holder et al. 2012), pppm/disp looser than the converged settings, a mesh or G outside what the mesh check
validated, Coulomb looser than 1e-6 (at 1e-5 σ is +0.15 to +0.25 mN/m high), a box too narrow for the cutoff. The user's choice always wins; when it differs,
both are printed and recorded. The numbers live in one table, `md.long_range.PILOT_TABLE` (with each row's
source). They were provisional until the A-fine run (pilot A with these settings): it measured 12.62 ± 0.40 mN/m on
2026-11-24, on Freire 2006's 12.23 ± 0.14 (the 298.15 K point as NIST TRC's ThermoML archive holds it; the project used
12.33 until 2026-11-28) within its error bar, +3.2 % (`Runs\md-pilot-2026-11-20\pilot_A_fine_report.md`).
Caveat: the CPU speeds compare 4 threads (16 Å) with 8 (pppm/disp); `machines --bench md` measures both on one machine,
and its numbers then replace the pilots' speeds on that machine.

For the Simulate panel (SIM-1): `md.long_range.options()` (choices, labels, defaults, ranges),
`recommend_long_range(...)`, `settings(...)` / `config_kwargs(...)` (to `LiquidSlabConfig`), `check_settings(...)`,
`notes_for(...)`, `differences(...)` and `detect_machine()`. The module is pure Python.

**Force fields** (`--ff`, `md.forcefield`; for users: the methods guide's chapter
[MD force fields](METHODS.md#mdff-overview), and [MD basics](METHODS.md#md-ensembles) for the settings every run makes):

| key | what | charges | mixing, 1-4 LJ / Coulomb | covers | runs |
|---|---|---|---|---|---|
| `oplsaa` (default) | OPLS-AA with Watkins & Jorgensen's 2001 perfluoroalkane types (opls_961-965) | the force field's | geometric, 0.5 / 0.5 | alkanes, perfluoroalkanes (CF4, branched, cyclic), benzene and fluorobenzenes (GROMACS' ring C-F types: 718/719, 727/728 next to one ring F, 720/721 between two); everything else is refused with a pointer to the others | in process, core install |
| `oplsaa-pf` | OPLS-AA/PF (FF-1, `md.oplsaa_pf`): `oplsaa` plus published fluorinated-group parameters (GROMACS' other fluorine types, Pádua 2002's fluorocarbon/hydrocarbon junction torsions, Silva et al. 2016's 1H,1H-perfluoroalcohols, Black et al. 2017's perfluoroethers, CL&P's sulfonate and trifluoroacetate heads) | the published group charges, never redistributed | geometric, 0.5 / 0.5 | everything `oplsaa` covers (same model), plus semifluorinated chains, ring F/CF3/CH3/Br, monoalkyl fluorides, alcohols, TFE and n:1 FTOHs, dialkyl ethers, hydrofluoroethers (HFE-7000 to -7500), open-chain perfluoroethers (with the published torsions written with `dihedral_style fourier`); anions and Li+/Na+/K+ typed but not run as liquids | in process, core install |
| `oplsaa-any` | OPLS-AA/any (FF-PIPE, `md.ff_any`): `oplsaa-pf` where it types the molecule, else published OPLS-AA types and terms (foyer's oplsaa.xml, CL&P's alkylsulfates and alkylsulfonates) with labelled fallbacks; every molecule gets a grade. Never chosen automatically | published where all atoms have one, else computed (0.65 × CM5 from GFN1-xTB; `--ff-charges`) | geometric, 0.5 / 0.5 | any organic molecule or anion of H, C, N, O, F, P, S, Cl, Br, I | in process; xtb for the charges |
| `ligpargen-cm1a-lbcc` | LigParGen's values, for comparison (FF-2, `md.ligpargen`): OPLS-AA atom types, Lennard-Jones and bonded terms from LigParGen 3 (BOSS 5.1), the Jorgensen group's program. Not validated for fluorinated liquids; never chosen automatically | 1.14·CM1A-LBCC from LigParGen | geometric, 0.5 / 0.5 | neutral organic molecules LigParGen types | the user's own LigParGen (below) |
| `gaff2` | GAFF2 (AmberTools' gaff2.dat + parmchk2) | AM1-BCC (antechamber, sqm) | Lorentz-Berthelot, 0.5 / 0.8333 | any organic molecule | AmberTools' Python (below) |
| `openff` | OpenFF Sage, `openff-2.3.0.offxml` (`--offxml` for another) | AM1-BCC (AmberTools sqm through the OpenFF toolkit) | Lorentz-Berthelot, 0.5 / 0.8333 | any organic molecule Sage covers | AmberTools' Python, exported by OpenFF Interchange |

- **Which force field to pick.** For every molecule `oplsaa` types, `oplsaa` and `oplsaa-pf` give the same model
  (the pilots' C6F14; since FF-1b also the fluorinated benzenes, hexafluorobenzene with its own opls_720/721).
  Without `--ff`, a molecule `oplsaa` refuses but `oplsaa-pf` types gets `oplsaa-pf` automatically: `md liquid-slab`
  prints a NOTE (why, and that `--ff oplsaa` keeps the strict behaviour), and the force field asked for, the one used
  and the reason are in README.txt, liquid_setup.json (`forcefield`), run.json (the parameterization's component)
  and ff.params' header. An explicit `--ff oplsaa` still refuses. `oplsaa-pf` either types the molecule from
  published tables or refuses with the atom and the reason (an ester O next to CF2, a CHF2 group, chlorine, ...);
  then the default says why both refused. `oplsaa-any` types such a molecule all the same, with fallbacks and a grade
  (`quantabench-cli ff build`): not a validated force field, but a start for a fit (docs/FORCEFIELDS.md, "Parameters for any molecule"). Each typed molecule is labelled in README.txt and liquid_setup.json with
  the published recipe it follows, or as `composed` (published groups in a combination no paper validated) or
  `transferred` (one labelled transfer); check its bulk density against a measured one before a slab. `openff` and
  `gaff2` cover any organic molecule but are cross-checks only: GAFF2 put C6F14's density 10 % and its σ 2.6x too
  high. Why, the sources, the coverage of the project's σ and PFAS sets and the validation: docs/FORCEFIELDS.md.
- **The F-C-C-F torsion** (`--fccf-torsion`, both OPLS-AA backends). `gromacs` (the default) is GROMACS' 1,2-difluoride
  term (V1 -2.5, V3 0 kcal/mol), what the validated C6F14 pilots ran; `wj2001` is Watkins & Jorgensen's own term
  (Table 5: V3 0.25 kcal/mol). The choice is in ff.params (a header line, and the term's label `F-CT-CT-F W&J 2001`),
  liquid_setup.json and run.json (`options`). C6F14's bulk density with either: docs/FORCEFIELDS.md, caveat 2.
- **The torsions beside a perfluoroether's O** (`--ether-torsions`, `oplsaa-pf` and `oplsaa-any`; every `md` command that takes `--fccf-torsion`, and
  Simulate > Set up). `black2017` is Black et al.'s set as published, `refit2026` our refit of five of its torsions to quantum chemistry. With the published
  set these bonds do not turn at room temperature, so a liquid keeps the conformers it was built with. Without the option the molecule decides: a
  perfluoroether, that is carbon, fluorine and open-chain ether O only, gets the refit, and any other molecule the published set
  (`md.oplsaa_pf.default_pfe_torsions`). The choice also matters for the fluorinated side of a hydrofluoroether when it has two carbons or more
  (CH3OCF3 has none of these torsions), and never for a molecule without a fluorinated carbon on an ether O. It is in ff.params, liquid_setup.json and
  run.json (`options`) and in the methods paragraph. A run folder keeps what it was built with, whatever the default is when it goes on. Why, and the
  checks: docs/FORCEFIELDS.md.
- **LigParGen's OPLS-AA, for comparison** (FF-2, `--ff ligpargen-cm1a-lbcc`, `md.ligpargen`). A choice beside QuantaBench's own force fields, never the
  default and never picked for you. The values are LigParGen's output, not validated for fluorinated liquids: compute the density or the heat of
  vaporization first (`md bulk-liquid --ff ligpargen-cm1a-lbcc`) and compare it with a measured value. Every run says so in its README.txt and ff.params.
  QuantaBench runs the user's own LigParGen 3 (https://jorgensenresearch.com/ligpargen/; BOSS inside, the Jorgensen
  group's terms, never bundled) once per molecule: `ligpargen batch in.csv -o out -j 1 -f lammps,openmm,gromacs`
  with the molecule's canonical SMILES (a file, so cmd.exe never reads a SMILES), then reads LigParGen's LAMMPS data
  file (every parameter, in the styles QuantaBench writes: harmonic, harmonic, `opls`, `cvff`), its PDB (elements and
  bonds) and its .itp (the OPLS-AA type names CT, CF, F, HC ... used as labels), and maps LigParGen's atoms onto the
  molecule by graph isomorphism (elements and bonds, hydrogens explicit), never by index. Atoms with the same type
  name and Lennard-Jones parameters share a LAMMPS atom type (`lpg_CF`, `lpg_F`, ...); charges stay per atom, as
  LigParGen gives them. Atoms that are equivalent by symmetry can have slightly different ones, for example in the two halves of a chain
  (0.007 e at most in the test molecules): the notes say so. `--ligpargen-charges symmetric` (`md liquid-slab`, `md bulk-liquid` and
  `md transport`) gives each symmetry class, from RDKit's canonical ranks without tie-breaking, its mean charge, keeps the net charge
  and records it; `raw` is the default.
  - *With W&J's fluorine:* `--ff ligpargen-cm1a-lbcc-wjlj` gives the perfluoroalkyl C and F the Lennard-Jones `oplsaa-pf` has (docs/FORCEFIELDS.md) and
    keeps the rest. A comparison set too, but a mix made here and not LigParGen's output as it stands.
  - *Finding it:* Settings > Engines or `quantabench-cli settings --engine-path ligpargen=PATH`,
    `QUANTABENCH_LIGPARGEN`, PATH, then inside the app (Windows `...\LigParGen\resources\bin\ligpargen.cmd` under
    Program Files or AppData\Local\Programs; macOS `/Applications/LigParGen.app/Contents/Resources/bin/ligpargen`), so
    the app's About > "Set up the ligpargen command" is needed only for a Linux AppImage.
  - *The cache* keeps each result, with LigParGen's files unedited and their header in place, in
    `<cache>/<InChIKey>/lpg<version>-boss<version>_<cgen>_q<charge>/`
    (`QUANTABENCH_LIGPARGEN_CACHE`, else `ligpargen/` in QuantaBench's per-machine cache folder): a new LigParGen
    version makes a new entry, a computer without LigParGen uses the newest cached one (with a note), and a cached
    graph that does not match (a tautomer under the same standard InChIKey) is skipped.
  - *Provenance* (LigParGen and BOSS
    versions, the charge model, when LigParGen made the parameters, LigParGen's header line, the
    cache entry) is in README.txt, ff.params, liquid_setup.json and run.json (`options.ligpargen`). BOSS's own label for the charge
    model, "CM1L x1.14", is in all of them but ff.params.
  - *Ions:* LigParGen allows 1.14·CM1A-LBCC for neutral molecules only and offers CM1A for ions (its output: "CM1Ax1.00", no
    1.14 scale); QuantaBench refuses ions with this force field, and `md.ligpargen.typed_molecule(...,
    cgen="CM1A")` types one for later work.
  - *Checked:* QuantaBench's files for C6F14, 3:1 FTOH and methyl
    trifluoroacetate at LigParGen's geometry give LigParGen's own LAMMPS energy term by term
    (tests/test_md_ligpargen.py). That checks the reading and the writing, not the force field.
  - *Cite* with any result: the server (Nucleic Acids Res. 2017, 45, W331), the charges (J. Phys. Chem. B 2017, 121, 3864), BOSS (J. Comput.
    Chem. 2005, 26, 1689) and OPLS-AA (J. Am. Chem. Soc. 1996, 118, 11225); README.txt lists them in full.
- **Where the OPLS-AA/PF numbers come from.** `md/oplsaa_pf.py` keeps each value as GROMACS' oplsaa.ff or CL&P's
  il.ff (github.com/paduagroup/clandp, commit 898c19d5a4, MIT) or Black et al.'s PFE.xml
  (github.com/mosdef-hub/forcefield_perfluoroethers, commit f8fa0aff6c) writes it, with its line;
  `scripts/check_oplsaa_pf_params.py --gromacs DIR --clp il.ff --pfe PFE.xml` re-reads all three: 204 entries, no
  mismatch on 2026-11-28.
- **Where the OPLS-AA numbers come from.** `md/oplsaa.py` stores each value as written in GROMACS' `oplsaa.ff`
  (`ffnonbonded.itp`, `ffbonded.itp`, commit bc88adaf4e) with its line number, and converts to LAMMPS units in
  one place (bonds and angles K = k/2; Ryckaert-Bellemans to OPLS V1-V4 by the GROMACS manual's relations).
  `scripts/check_oplsaa_params.py --gromacs DIR --foyer oplsaa.xml` compares every entry with both GROMACS and
  foyer's `oplsaa.xml` (MIT, commit 89b7fa867d): 97 checks (with FF-1b's ring C-F types), no difference on
  2026-11-28.
- **Two deliberate differences from foyer.** (1) Watkins & Jorgensen fitted their own C-C-C-C torsion for
  perfluoroalkanes (V1..V4 = 6.622, 0.948, -1.388, -2.118 kcal/mol). Its carbons share the bond type `CT` with
  alkanes, so GROMACS keeps it as `#define dih_perfluoroalkane_CT_CT_CT_CT` for a topology to apply by hand, and
  foyer, which looks up by class, gives the hydrocarbon torsion instead. QuantaBench applies the perfluoro torsion
  to every C-C-C-C dihedral of four perfluoroalkyl carbons. (2) foyer's XML has no impropers; GROMACS'
  `improper_Z_CA_X_Y` (1.1 kcal/mol, n = 2) keeps aromatic carbons planar here.
- **What the OPLS-AA table is.** GROMACS' OPLS-AA carries revisions made after the 1996 paper (its hydrocarbon
  H-C-C-H torsion is marked "new 11/99"); these are the parameters GROMACS and foyer users run. They were not
  checked against the 1996 paper's tables here.
- **Cross-check environment.** OpenFF and AmberTools are conda-forge packages without PyPI wheels, and AmberTools
  has no native Windows build, so `gaff2` and `openff` run in their own environment through `md/ff_driver.py`
  (like Psi4): QuantaBench finds its Python next to `antechamber` (settings key `antechamber`,
  `QUANTABENCH_ANTECHAMBER`, PATH, conda environments). On Windows, write those setups in WSL, Linux or macOS;
  the folders then run anywhere. Install:

  ```
  conda create -n qbmd -c conda-forge python=3.12 ambertools packmol openff-toolkit-base \
      openff-interchange-base openff-forcefields
  ```
- **AM1-BCC** is computed on the one conformer QuantaBench embeds (ETKDGv3 + MMFF94s), so it can differ slightly
  from a multi-conformer (ELF10) charge set. Rounded antechamber charges (±0.002 e on C6F14) are spread evenly
  so the molecule is exactly neutral, with a note.
- **Hook for refits and scans.** `--overrides FILE.json` replaces parameters of the typed molecule and records the
  old value and the source in ff.params, README.txt, liquid_setup.json and run.json:

  ```json
  {"source": "charge arm 1.2x",
   "lj": {"opls_956": {"epsilon": 0.0915, "sigma": 2.94}},
   "charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"},
   "dihedrals": {"F-CT-CT-F": [-2.5, 0, 0.25, 0]}}
  ```

  `lj` goes by atom type (kcal/mol, Å; leave out what stays). `charges` goes by atom type, with `balance` naming the
  type that takes up the difference so the molecule stays neutral, or lists every atom in the molecule's order
  (`"atoms": [...]`, for example CM5 charges; a rounding miss up to 0.01 e is spread evenly, with a note).
  `dihedrals` goes by the torsion's label in ff.params, either way round, with V1 to V4 for the OPLS force fields or
  `[[K, n, phase], ...]` for the molecules written with `dihedral_style fourier` (GAFF2, OpenFF, and what has a published torsion of Black et al.:
  hydrofluoroethers, perfluoroethers with O-CF2-O or with `black2017`; ff.params names the style); all terms of that label are replaced.
  `"ether_torsions": "black2017"` or `"refit2026"` says which perfluoroether torsions the values belong to: the molecule gets that set, and
  `--ether-torsions` with the other one is refused. An unknown section, type or label, or charges that do not add up to the formal
  charge, refuse the folder. Träg & Zahn's GAFF2 fluorocarbon refit (J. Mol. Model. 2019, 25, 39) is such a torsion
  refit; its numbers are not shipped (BACKLOG FF-1c).

**Analysis** (`md.surface_tension`): σ = (Lz/2)·⟨Pzz − (Pxx + Pyy)/2⟩ over the production samples (Lz the whole
box; 1 atm·Å = 0.0101325 mN/m), its standard error from 1 ns blocks (at least 4; shorter runs get 4 equal blocks
and a note), with the statistical inefficiency and the Flyvbjerg-Petersen blocking curve as checks. The 10 ps
density profiles are centred on the slab (a circular mean, so drift and boundary crossings are handled),
averaged, and fitted with a tanh profile: plateau density (also directly over the slab's middle), vapour
density, Gibbs dividing surface, 10-90 % width. Checks: production ≥ 7 ns (Tsige & Grest 2008), the plateau within
1 % of the bulk NPT density, slab drift under 5 Å, the two halves of the production run agreeing. The speed of
each stage (ns/day) comes from the logs.

**Cutoff variants: the LJ tail.** A plain LJ cutoff misses the dispersion beyond rc, and LAMMPS' tail correction
assumes a uniform density, so `in.slab` runs without it and σ comes out low (pilot C, C6F14 at 12 Å: 5.60 with its
Coulomb mesh corrected, 7.96 as run, against 12.62 for converged full long-range dispersion). For `cutoff*` folders the analysis adds the mean-field tail for a tanh
profile, as Tsige & Grest (2008) did (Blokhuis et al. 1995; Chapela et al. 1977):
σ_tail = 12π Σᵢⱼ εᵢⱼσᵢⱼ⁶ ΔρᵢΔρⱼ ∫₀¹ds ∫_rc^∞ dr coth(rs/w)(3s³ − s) r⁻³. The site types, ε and σ come from `ff.params`,
the mixing rule from `in.slab` and the counts and masses from `bulk_final.data`; Δρ and w (half the fitted d) come
from the slab's own profile. The report shows the raw σ, σ + tail (C6F14 at 12 Å, corrected: 5.60 + 3.16 = 8.76) and the
sharp-interface upper bound of the tail. The tail does not undo the slab's lower density (a truncated slab liquid
is less cohesive than the bulk run, which had the uniform tail: −4.7 % for C6F14 at 12 Å), so treat a corrected cutoff
σ as a check against the `ewald` variant (for C6F14 it reads 9.6 % low at 16 Å and 31 % low at 12 Å, against A-fine). Other pair styles (exp-6, Buckingham) and the sixthpower mixing rule get
no correction, only the note.

**Windows.** Prefer the LAMMPS installer's `lmp.exe` over PyPI's wheel for these runs (MD-1: the Windows wheel
failed 5-10 % of identical SMD runs). `--run` (the Python module, blocking) is for short checks only. QuantaBench
finds `lmp` like the other programs (Settings > Engines > LAMMPS, `quantabench-cli settings --engine-path
lammps=PATH`, `QUANTABENCH_LAMMPS`, PATH, conda environments); with the wheel in the venv, point it at the
installer's `lmp.exe`, which has the GPU package.

**How long it takes** (MD-BENCH-1). `quantabench-cli machines --bench md` measures this machine's ns/day for each
variant on a liquid C6F14 box (docs/WORKERS.md, "The MD benchmark"). With that in the registry, `md liquid-slab`
prints the hours of bulk + slab on each machine and adds them to README.txt, and `quantabench-cli md estimate DIR`
(or `--atoms N --ns NS --dispersion ewald [--geometry slab|bulk]`) repeats it later. The default benchmark is a
3,800-atom slab with vacuum (MD-BENCH-2), so its k-space grids are a slab's; the hours scale its ns/day by the atom
ratio, and the k-space share by the box volume when the folder's box differs in shape. A machine that has only a
bulk-box benchmark (`--md-size small|pilot`, or one from before MD-BENCH-2) is used with a note: its hours leave out
the slab's vacuum mesh and are a lower bound. A GPU variant that failed the benchmark's CPU/GPU pressure check is left
out unless `--include-unverified`.

## MD runs as jobs (`md run`, `md status`, `md pause`, `md resume`; SIM-1)

A folder written by `md liquid-slab`, `md smd` or the Surface builder runs under QuantaBench's **run supervisor**
(`md.supervisor`), one LAMMPS process (a *segment*) at a time:

```
quantabench-cli md run c6f14_cutoff16 [--variant auto|cpu|gpu|gpu-cutoff16] [--threads 6] [--priority low] [--detach]
quantabench-cli md status c6f14_cutoff16            # state, ns done, ns/day, ETA, alerts, segments (--json)
quantabench-cli md pause c6f14_cutoff16 [--now]     # at the next pause point, with a checkpoint
quantabench-cli md resume c6f14_cutoff16 [--variant gpu] [--threads 6] [--detach]
```

In the GUI, Simulate > **Run MD folder...** does the same as a job: the Jobs dock shows its ns, ns/day and ETA, Cancel
becomes **Pause**, and **Resume** queues the folder again. An MD job runs in a process of its own beside the window's
builds (one MD job at a time on this computer until SCHED-3's scheduler), and closing the window leaves it running.
The next window follows it again: a few seconds after the start it looks in the output folder for runs whose
supervisor runs on this computer and puts each in the Jobs dock (design §5, re-attach).

### The Simulate panel (SIM-1 PR 2)

The Simulate dock sets up a liquid slab step by step and writes the folder `md liquid-slab` writes for the same
choices (`md.simulate`, no Qt: `SlabChoices` keeps the CLI's defaults, and the CLI's long-range step is
`md.simulate.apply_long_range`). A molecule on a surface goes through the Surface builder, as before. Six collapsible
steps, one open at a time, each with a one-line summary:

1. **System:** the molecule selected in the Molecules dock, the lateral box (40 Å pilot, 50 Å full, or a custom
   edge), the slab's thickness or number of molecules, the vacuum, the temperature, the packing density (the estimate
   or a measured one), the packing and the start's orientations.
2. **Force field** (the parameterization builder's v1, design §9.1): one component node (the force field, with
   OpenFF and GAFF2 in their conda environment; the F-C-C-F torsion option of the OPLS-AA force fields; **Check
   typing**, which types the molecule on a worker thread and shows the force field used, or why it refuses the
   molecule) and the physics nodes: the long-range treatment (Recommended, full long-range dispersion, or LJ cutoff +
   tail), the LJ cutoff (screening length), the purpose (screen or reference), the Coulomb PPPM accuracy, and the
   combining rule and 1-4 scaling read-only. After a check it shows the recommendation for this setup and how the
   choice differs from it (`md.long_range`).
3. **Protocol:** the template (the liquid slab) and its stages as the writer will write them
   (`md.liquid.protocol_for`), the bulk, settle and production lengths, the time step and the seed.
4. **Engine:** LAMMPS or OpenMM (with the note on what each gives; empty = Settings > Engines > MD engine), the
   accelerator and CPU threads of the job, **Run on: this computer** (workers in v2), and **Find LAMMPS**: this
   computer's LAMMPS and which of the benchmark's variants its build can run (`md.bench.can_run`).
5. **Review and write:** **Check** types the molecule, applies the long-range settings and runs the pre-flight checks
   (SIM-3) without writing anything; the findings are listed like the build review (errors block **Write folder**
   and **Write and run**, warnings and notes explain; **Apply** makes the change a finding's fix names where it is a
   value of the form: the vacuum, the slab's thickness, the lateral edge, a 1 fs time step), with the run time from
   each machine's MD benchmark. The folder is a new `md-<name>-<date>` in the output folder unless one is chosen.
   Writing runs the checks again and refuses an error; **Write and run** submits the folder as an MD job.
6. **Runs:** the MD run folders under the output folder (two levels), the selected run's state, ns, ns/day and ETA,
   a plot of its temperature, potential energy, density or pressure over the simulated time from the engine's logs
   (`md.simulate.thermo_series`; refreshed every 5 s while the step is open), **Run**/**Resume**, **Add to queue** (the run queue below),
   **Pause**, **Stop now**, **Open folder** and **Surface tension** (`md surface-tension` on a worker thread: σ ± error in the panel,
   `surface_tension.md` in the folder).

Not in the panel yet: the frames on the playback bar, Open in OVITO for a run, Add to table (σ_md into the Analyze
table), several components, and workers for MD (design §12, v2).

### Setup templates (`md templates`, `md setup`; SIM-2)

A setup template is a named starting point: a geometry, a protocol and values for the panel's choices, with help that
says what it measures, where its values come from and what each trade-off costs (`md.templates`; design §15.1). It
only fills in choices (every value stays editable), and the folder is an ordinary `md liquid-slab` folder with the
pre-flight checks. **No template changes a default**: `md liquid-slab` without options, and the "Liquid slab"
template, are as before.

```
quantabench-cli md templates                          # the list (planned ones marked)
quantabench-cli md templates liquid-slab-2fs [--json] # what it sets and why
quantabench-cli md setup --template liquid-slab-validated --smiles "FC(F)(F)..." --name C6F14 [-o DIR] [--check]
```

| Template | Sets | Notes |
|---|---|---|
| `liquid-slab` | nothing: `md liquid-slab`'s defaults (the recommendation picks the long range, Settings the engine) | |
| `liquid-slab-validated` | OPLS-AA/PF, OpenMM, LJ-PME (full long-range dispersion) 12 Å, lattice start with random orientations, 40 Å lateral, 50 Å vacuum, 1 + 2 + 10 ns, 1 fs | The recipe of the surface-tension runs since FF-1: σ samples in double precision and a test-area σ every 200 fs on GPUs with FP64; on Apple GPUs single precision, so the frame check matters |
| `liquid-slab-2fs` | the same at 2 fs, every step-counted interval halved (`md.liquid.at_timestep`) | Molecules without hydrogen only (refused otherwise): C-F's period is 30.8 fs, 15.4 steps at 2 fs; the pre-flight check asks for 10. In the 2 fs comparison σ agreed with 1 fs (C8F18 −0.12 ± 0.44, C6F14 +0.32 ± 0.60 mN/m) and a run was 1.19x faster on the workstation, 1.62x on the MacBook. An option, not the default |
| `liquid-slab-reference` | LAMMPS, converged pppm/disp on the CPU, purpose reference | The pilots' reference protocol (A-fine); slow, no tail approximation |
| `rigid-pull` | (the Surface builder) | The rigid pull off graphite, as before |
| `bulk-liquid` | a bulk liquid with its gas phase: 0.5 + 5 ns of NPT, 64 gas copies x 1 ns, LJ-PME on OpenMM, 12 Å + tail on LAMMPS | Density, ΔHvap, solubility parameter, thermal expansion, compressibility: "The bulk liquid", below |
| `water-slab`, `water-liquid` | a film on water, or water beside another liquid: 2 + 8 ns at 2 fs, OpenMM, LJ-PME | "A film on water" and "Water beside another liquid", below |
| `solvation-box`, `polymer-melt`, `liquid-liquid` | planned | Listed with what they will measure; not selectable yet |

The slab templates' help describes the **box-size trade-off** without choosing: in the C8F18 controls the 40 Å box
read about 1 mN/m above the infinite-box fit (16.15 ± 0.28 against 15.07 ± 0.33 mN/m), while 2x, 3x and 4x the area
cost about 2.1x, 3.4x and 4.8x the GPU hours per run and were no more precise per GPU-day than 1x replicas. The
templates keep the 40 Å box the recipe was validated with; a custom lateral edge is one field in the System step. In
the panel the templates are the Protocol step's list (the 2 fs one says why when the molecule has hydrogen; the rigid
pull switches to the surface kind), and the Protocol step's time step offers 2 fs as well, labelled for molecules
without hydrogen.

**What the folder holds.** Besides the inputs, `run.json` (`md.sim.Run`): the system, the parameterization (the force
field as applied, the long-range "physics"), the protocol as parts (`bulk` = `in.bulk`, `slab` = `in.slab`; `smd` =
`in.smd`), each a list of stages with their step ranges and time steps, the files each part appends to, and the
segments that ran: machine, LAMMPS build (version, path, packages), variant, threads, the checkpoint each started
from and the one it ended with, first and last step, ns/day, exit. While a supervisor runs, `progress.json` holds
its heartbeat (part, stage, step, ns done, ns/day over the last minutes, ETA, alerts) and `supervisor.lock` its pid.

**The variant.** `auto` takes the GPU package where LAMMPS has it and the folder's dispersion has GPU styles (a
cutoff; not `ewald`), unless the machine's MD benchmark failed the CPU/GPU pressure check; else the CPU (OpenMP).
The switches are `md.bench`'s (`-sf hybrid gpu omp ... device_type generic pair/only on -pk omp N` on OpenCL). The
threads default to the machine's thread budget, the priority to the settings'.

**Pause.** Every input written since SIM-1 has

```
variable        qb_stop equal is_file(STOP)
fix             qb_halt all halt ${pause_every} v_qb_stop != 0 error soft
```

and after every `run ... upto` a check: a run that stopped before its end step was halted, so the input writes
`<part>.pause.restart` (binary) and `<part>.pause.data` (`write_data`, with velocities), prints
`QB_PAUSED <part> step N` and quits. `pause_every` is the least common multiple of the output periods (10 ps with
the defaults: the pressure tensor's 10 fs, the density profile's 10 ps blocks, the bulk density's 1 ps), so a pause
never splits an averaging block. `md pause --now` also stops LAMMPS if it has not paused within 30 s; the next segment
then starts from the newest periodic restart file (`restart_every`, now 100 ps). Without QuantaBench, creating a file
named `STOP` in the folder pauses a plain `lmp -in in.slab` the same way.

**Resume** (`md.supervisor.choose_checkpoint`) continues from the furthest checkpoint this machine may use: a binary
restart (the pause one or a periodic one) only when the part's last segment ran here with the same LAMMPS build
(LAMMPS reads restart files only with the same executable on the same platform), else the pause data file, which any
build reads (positions, image flags and velocities exact; the thermostat and barostat start again, so the run
continues statistically, not bitwise, the same, as the split test plan has it). The step of a restart file is read
from its header (`md.sim.restart_step`), that of a data file from its first line. Before the segment starts, every
output the part appends to is cut at that step (`md.sim.cut_at`): an `ave/time` with one sample per row and a dump
lose the step itself too, because the resumed run writes them again at its first step; `ave/chunk` blocks averaged
before it keep it. The segment's input (`in.<part>.seg<N>`, `md.liquid.resume_input`) reads the checkpoint, sets the
pair style, the force field and k-space again (so a GPU segment can follow a CPU one, as pilot B did), skips the
stages that ended before the step (`jump`), and runs the current one `upto` its end with every output in `append`
mode. Logs are per segment (`log.slab`, then `log.slab.seg3`, ...); `md surface-tension` reads the outputs as one
series (its readers also merge by step) and lists each segment's speed. The steered pull is short and its rigid
bodies are not worth a checkpoint: a paused pull runs again from its start.

**Folders written before SIM-1** run too: `md run` builds their `run.json` from `liquid_setup.json` or
`smd_setup.json`. Their inputs have no STOP lines, so only `md pause --now` stops them, and a resume starts from the
last periodic restart file.

**Where runs live.** Run folders stay in the output folder (`Runs/`), synced by SyncThing; the shared ignore file
keeps binary restart files and trajectory dumps on the machine that wrote them (they are of no use to another
build), while logs, data files (`*.pause.data`, `bulk_final.data`), the pressure tensor, the profiles and `run.json`
sync, so a run can be analyzed, and resumed from its data file, on another machine.

### The bulk liquid: density and heat of vaporization (`md bulk-liquid`, `md bulk-properties`; SIM-2)

The cheapest test of a force field on a liquid: minutes to an hour where a slab takes hours, and the two properties
most force fields are fitted to.

```
quantabench-cli md bulk-liquid --smiles CCCCCC --name hexane -o hexane_bulk \
    [--equil-ns 0.5] [--production-ns 5] [--gas-ns 1] [--overrides arm.json] \
    [--conformers 1 --conformers-from RUN_FOLDER] \
    [--refs measured, or --density-ref 0.6548 --dhvap-ref 31.56 --ref-note "where they are from"]
quantabench-cli md run hexane_bulk                      # or Simulate > Set up > Bulk liquid
quantabench-cli md bulk-properties hexane_bulk [more folders for a table] [--skip-ns NS] [--json]
```

**The run** (`md.bulk`) has two parts on the supervisor's machinery (pause, resume, the Jobs dock, the blow-up guard):

- `bulk`: the liquid slab's own bulk stages (`in.bulk`) in a cube of at least 300 molecules whose edge clears twice the
  cutoff by 6 Å, so the NPT may shrink it.
- `gas`: 64 copies of the molecule, 60 Å or more apart, that do not see each other. LAMMPS leaves the pairs between
  molecules out of the neighbour list (`neigh_modify exclude molecule/inter`) and runs the part on the CPU (`suffix
  off`: the GPU package's neighbour lists cannot exclude); OpenMM gets each molecule's own pairs as bonds and nothing
  else (`openmm_engine._gas_nonbonded`). Every pair inside a molecule counts in full, whatever its length. Langevin at
  the liquid's temperature. A paused gas part starts again on LAMMPS (it takes minutes) and continues on OpenMM.

**The start** (BULK-START-1). The liquid starts as a slab's does: from this build's lowest MMFF94s conformer, or from up to
8 where the molecule has a backbone torsion. The gas copies start from the lowest. `--conformers-from RUN_FOLDER` takes the
conformers of a QuantaBench run folder instead, for the liquid and for the gas in the same shares, and `--conformers 1` its
lowest alone. This is for rings above all: a ring may keep the shape it starts in for the whole run, MMFF94s does not
always put the right one lowest, and with one shape in the liquid and another in the gas ΔHvap would hold the energy
between them. `quantabench-cli build SMILES --method gfn2-xtb --ring-conformers thorough --window 15` also looks for twisted
six-membered rings: `--window` widens the force field's pool, and the ranking then keeps what lies within `--rank-window`
(30 kJ/mol) of its lowest conformer. The energies are those of the level that ranked them (`--rank`). A conformer that is
another stereoisomer than the liquid's is left out, and the notes say so; the liquid slab does the same. A mirror image
is reflected instead, because it has the same energy and is the same liquid.

**Long range** (`--long-range auto`): LJ-PME on OpenMM, as the slabs run, so the density is that of a slab of the same
model; an LJ cutoff with the homogeneous tail in the energy and the pressure on LAMMPS, which is sound in a uniform
liquid and several times faster than `pppm/disp` on a CPU.

**The analysis** (`md.bulk_analysis`): the density and the potential energy over the production, ΔHvap = ⟨U⟩gas −
⟨U⟩liquid/N + RT, the cohesive energy density (ΔHvap − RT)/Vm and its root (the Hildebrand solubility parameter), and
from the NPT's fluctuations the isothermal compressibility, (⟨V²⟩ − ⟨V⟩²)/(kT⟨V⟩), and the thermal expansion, cov(V, U +
PV)/(kT²⟨V⟩). The equilibration time is dropped, and more when the density or the energy settled later (the report says
so). Errors are the larger of ten blocks' and the statistical inefficiency's; the fluctuation properties take a
jackknife. ΔHvap has no corrections for polarization, quantum vibrations or the vapour's non-ideality.

**Both parts must come from the same engine and time step** (they do: a folder has one of each). At 1 fs velocity
Verlet, LAMMPS' integrator, samples stiff bonds too wide: by 1/(1 − (ωΔt/2)²), 8 % more potential energy in each C-H
stretch, about 2 kJ/mol in a hexane. OpenMM's `LangevinMiddleIntegrator` samples positions nearly without that error.
It is the same in the gas and in the liquid, so ΔHvap does not see it, but a LAMMPS gas with an OpenMM liquid would.

**Checked** (2026-12-24): the gas-phase energy of the same coordinates agrees between the engines to 2e-6 kcal/mol (64
hexanes), and with the sum over the pairs. The gas's mean energy at 1 fs is 84.45 ± 0.11 kJ/mol on LAMMPS and 82.56 ± 0.27 on
OpenMM; LAMMPS at 0.5 fs gives 82.93 ± 0.07, which leaves a quarter of the 1 fs error, as the formula says. Propane at 231 K (160 molecules, 60 ps, LAMMPS, 9 Å) ran end to end.

### Viscosity and self-diffusion (`md transport`, `md transport-properties`; SIM-5)

```
quantabench-cli md transport --smiles CCCCCC --name hexane -o hexane_flow \
    [--accelerations 0.01,0.015,0.02] [--flow-ns 2] [--width 30] [--length 84] \
    [--viscosity-ref ... --diffusion-ref ... --ref-note "where they are from"]
quantabench-cli md run hexane_flow                      # or Simulate > Set up > Bulk liquid (viscosity, self-diffusion)
quantabench-cli md transport-properties hexane_flow [more folders for a table] [--json]
```

**The method** (`md.transport`; Gosling, McDonald and Singer 1973; Hess 2002): the acceleration a_x = A cos(2πz/Lz) keeps
the liquid flowing with u_x = V cos(2πz/Lz), and η = Aρ/(Vk²), k = 2π/Lz. It needs no pressure tensor, so both engines run
the same method, and a few ns are enough.

- `bulk`: the slab's own bulk stages in a box 2.79 times longer than wide. Its last `--volume-ns` give the mean volume.
- Between the parts the supervisor writes `flow_start.data` (`transport.write_flow_start`): the bulk's last configuration
  at that volume. The last frame's own volume is off by half a percent or so, and the viscosity by ten times that.
- `flow`: NVT at each acceleration in turn, 0.1 ns to settle and `--flow-ns` of production. `flow.txt` has V and the
  temperature without the flow every 100 steps, `molecule_yz.txt` the molecules' unwrapped centres along y and z every 2 ps.

| | LAMMPS | OpenMM |
|---|---|---|
| The force | `fix accelerate/cos` | in the integrator (`openmm_engine.flow_integrator`) |
| V and the temperature | `compute viscosity/cos` | sums inside the integrator, every 10 steps |
| Thermostat | Nosé-Hoover, on the velocities without the flow (`fix_modify temp`) | velocity rescaling without the flow (Bussi, Donadio and Parrinello 2007), 0.2 ps |
| Needs | the MISC package (conda-forge's build has it; the engine review says when it is missing) | nothing more |

A Langevin thermostat would brake the flow and slow the molecules, so OpenMM's flow part does not use one.

**The analysis** (`md.transport_analysis`). The viscosities at the three accelerations are averaged when they agree;
when they change with A by more than two standard errors, a straight line against A² gives the value at A = 0. The
self-diffusion coefficient is the slope of the mean square displacement along y and z from the lag where the molecules have
moved by their own diameter, and its error comes from the spread between the molecules. The periodic images' effect is
added back with the viscosity just found (`transport.image_correction`: the Ewald sum of the Oseen tensor, Yeh and
Hummer's 2.8373 in a cube); at Lz/Lx = 2.793 it is zero along y (Vögele and Hummer 2016).

**Checked** (2026-12-24):

- The Lennard-Jones liquid at its triple point (ρ* = 0.8442, T* = 0.722, 2016 atoms, cut at 2.5 σ), 2 ns at 0.004 nm/ps²
  in argon's units: η* = 3.19 ± 0.04 with OpenMM's integrator and 3.22 ± 0.03 with LAMMPS. Green-Kubo gives 3.24 ± 0.04
  (Phys. Rev. A 1991, 44, 6936).
- Five times the force thins it to 2.31 ± 0.01 (OpenMM) and 2.30 ± 0.01 (LAMMPS): the engines agree there too, and that is
  what the extrapolation is for.
- The box correction: 2.837297/L in a cube, and zero at the ratio 2.7933596.
- LAMMPS and OpenMM folders ran end to end, and a LAMMPS flow paused and resumed without a gap.
- **Not yet:** a real liquid against its measured viscosity on a GPU (BACKLOG SIM-5).

### A film on water (`md water-slab`, `md water-slab-properties`; MD-WATER-1)

```
quantabench-cli md water-slab -o clean                                     # clean TIP4P/2005 water
quantabench-cli md water-slab --smiles '[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F' --name PFBS --area 60 -o pfbs-60 \
    [--water spce] [--cation K] [--lateral 40] [--thickness 50]
quantabench-cli md run pfbs-60                          # or Simulate > Set up > Film on water
quantabench-cli md water-slab-properties clean pfbs-60 [--csv isotherm.csv] [--json]
```

**The system** (`md.water_slab`). A layer of rigid water with vacuum above and below; the same number of molecules on each
surface, heads in, tails out, on a lattice with random turns about their axes; for an anion, counter-ions in the water near the
heads. The number of molecules is the lateral area over `--area`, rounded. `md.water` has the models: TIP4P/2005 (default),
OPC, SPC/E and TIP3P. A film at equilibrium needs a water model whose own surface tension is right (Tempra, Ollila and
Javanainen 2022, J. Chem. Theory Comput. 18, 1862), which rules out TIP3P and SPC/E for more than a comparison.

**The engine.** OpenMM only. The four-site models' charge sits on a massless virtual site; the waters' and the film's X-H bonds are
constraints, so 2 fs. Dispersion is LJ-PME, always. NVT: minimize, warm up, `--settle-ns` 2, `--production-ns` 8.

**The surface tension** comes from the test area alone (every 200 fs, strain ±2e-4, in double precision where the GPU has
it), with molecules moved as wholes and their virtual sites placed again. The pressure-tensor sampler of the pure liquids
scales atoms, which is wrong for a rigid molecule: it would leave out what the constraints carry.

**The analysis** (`md.water_slab_analysis`): σ with its block error and halves; Π = σ(clean) − σ(film), the clean slab being
found among the folders by water model and temperature; from the frames, the Gibbs dividing surface of the water, the density
profiles, the molecules whose head is less than 6 Å below that surface, the area of each and the surface excess, the tilt of
the chains and the order parameter.

**Checked** (2026-12-24):

- OpenMM against LAMMPS, the energy of the same coordinates (PFBS, Na⁺ and water, both with full long-range dispersion):
  −8206.78 against −8207.10 kcal/mol with SPC/E and −8056.28 against −8056.63 with TIP4P/2005. The bonded terms are identical and the
  rest is within the Ewald tolerance.
- The models' dipoles are the published ones (2.305, 2.48, 2.351 and 2.347 D) and the M sites those of OpenMM's own files.
- Synthetic runs with a known σ, a known Π, a known coverage and molecules moved into the water come back as they went in.
- A small PFBS film ran end to end on a CPU, with the temperature at its target.
- **Not yet:** clean water against each model's published surface tension, and a film against a measured isotherm, on a GPU
  (BACKLOG MD-WATER-1).

### Water beside another liquid (`md water-slab --oil`; SIM-6)

```
quantabench-cli md water-slab --oil CCCCCC --oil-name hexane --refs measured -o hexane-water [--oil-thickness 40] [--pressure 1]
quantabench-cli md water-slab --oil CCCCCC --smiles 'OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F' --name 4:2-FTOH --area 60 -o film-between
quantabench-cli md water-slab-properties hexane-water film-between
```

The same layer of rigid water, with another liquid beyond both surfaces instead of a vacuum. The kind of folder is still
`water-slab`; `liquid_setup.json` has an `oil` record, and the component's role is `oil`.

- **The start.** The other liquid's molecules stand on a square grid, turned at random and half of them upside down, which is
  much looser than the liquid. The number of molecules fills `--oil-thickness` at `--oil-density` (an estimate without it).
- **The pressure.** `MonteCarloAnisotropicBarostat` on z alone, with molecules moved as wholes: the area of the interface stays.
  500 atm during the warm-up (3 ps per Å of the liquid) closes the gaps of the start (water shrinks by about 2 %), then 1 atm. At 1 atm alone
  the gaps would close by diffusion of the box length, over a nanosecond.
- **The interfacial tension** is σ from the test area over the two interfaces, as for a film.
- **The profiles** are averaged from the middle of the water out, up to half of the shortest box. The report's density of the other
  liquid is that of its outer half.
- **The mixing rule** is the other liquid's, and a film has to follow the same one.
- **Refused:** a liquid with O-H or N-H groups.

**Checked** (2026-12-24): a small box (390 waters and 43 hexanes, 25.5 Å wide) on a CPU. The start closed from 54 to 32.5 Å in 40 ps at
500 atm and then held at 33.6 Å at 1 atm, against 32.4 Å from the two liquids' measured densities, at 298.4 ± 1.5 K. Runs made up
with a known tension and known densities come back as they went in. **Not yet:** a full run against the measured values, on a GPU.

Measured values to test with: hexane 50.0 ± 0.3 and heptane 50.6 ± 0.3 mN/m at 298.15 K (capillary rise; Ghatee and Ghazipour, Fluid
Phase Equilib. 2014, 377, 76, from ThermoML; the literature's mean for hexane is 50.6, Peychev et al., Molecules 2024, 29, 1421),
perfluorohexane 55.1 mN/m at 25 °C (pendant drop; Kashimoto et al., Phys. Rev. Lett.
2008, 101, 076102).

### How a liquid and its surface are built (`md structure`; MD-STRUCT-1)

```
quantabench-cli md structure RUN [RUN...] [--frames 200] [--r-max 15] [--json]      # or Simulate > Runs > Structure...
```

`md.liquid_structure` reads the frames a liquid slab saved (`slab.dcd` of OpenMM, `slab.lammpstrj` of LAMMPS), at most `--frames`
of them spread over the production, and runs nothing. It writes `liquid_structure.md`, `.json` and the curves as CSV files.

**Definitions.** The dividing surfaces stand where the liquid's density inside, times their distance, makes the slab's mass.
*Inside* is more than 10 Å under them; the g(r) take reference atoms so deep that the sphere of `--r-max` stays inside.

- **g(r)** between molecules' centres of mass and between atoms by element, the molecule's own atoms left out. First peak, first
  minimum and the neighbours up to it are read from a curve smoothed over 0.7 Å; no peak over 1, no numbers.
- **Touching:** two molecules touch when any two of their atoms are closer than their van der Waals radii plus 0.6 Å.
- **Gauche:** |φ| < 120° of a torsion between non-hydrogen atoms along the backbone, as in the isotropy check.
- **What the vapour sees:** a probe of no size falls along the normal on a 1 Å grid; the group (CF3, CF2, CH2, OH, ...) of the
  first van der Waals sphere it meets counts. The same from the middle plane of the slab gives the reference; the ratio is the
  enrichment.
- **How the molecules lie:** P2 of the angle between the end-to-end vector and the normal, for molecules within 5 Å of a surface.
- Errors: standard errors from five blocks of frames.

**Checked** (2026-12-24):

- Molecules at random places and angles come back with g(r) = 1, the gauche share they were given and an enrichment of 1.
- Perfluorohexane with OPLS-AA/PF at 298 K: 7.1 % gauche; Borodin, Smith and Bedrov 2002 (J. Phys. Chem. B 106, 9912) report
  7.2 % for the same force field, and 15 to 18 % for their own.
- Octane with OPLS-AA at 298 K: 19.8 % gauche (23, 18 and 18 % from the end to the middle). Thomas, Christakis and Jorgensen
  2006 (J. Phys. Chem. B 110, 21198) had 16 to 27 % in heptane and decane. Measured, by X-ray scattering of heptane to
  eicosane: 45 ± 8 % (Habenschuss and Narten 1990, J. Chem. Phys. 92, 5692). OPLS-AA's chains are too straight, which its
  later versions correct (L-OPLS, OPLS/2020).

### Many runs, one after another (`md queue`; RUN-QUEUE-1)

```
quantabench-cli md queue add DIR [DIR...] [--first] [--variant V] [--priority P] [--no-analysis] [--code DIR|none] [--start]
quantabench-cli md queue                      # the list; also: list [--json] [--log]
quantabench-cli md queue start [--stay] | pause [--now] | resume | on-failure continue|stop
quantabench-cli md queue pause --at TIME | resume --at TIME | hours HH:MM-HH:MM|machine|any [--finish-first|--checkpoint]
quantabench-cli md queue move RUN PLACE | remove RUN... | retry RUN | clear
```

`md.run_queue` works through run folders on one computer, one at a time, in a process of its own (`md queue work`). The window's side is the
Run queue dock (`gui.run_queue_panel`). It starts each run as `md run` does, or as `md resume` when the folder has segments, and afterwards
makes the analysis that Simulate's Runs step makes for that kind of run.

**Files**, in `run_queue/<computer>/` of the settings folder:

| File | Written by | Holds |
|---|---|---|
| `queue.json` | the window and `md queue`, on any computer that shares the settings folder | the runs in order with their options, `paused`, `on_failure`, the times (below), and `resumes`, a count that goes up with each Resume |
| `state.json` | only the queue's process | per run: state, start, end, starts, error, the result in a line, and its speed; what the process waits for; its pid and heartbeat |
| `queue.log`, `queue.out` | only the queue's process | what happened when; the output of the process |

No file is written from both sides, so a synced folder makes no conflict unless two people change one queue at the same moment. The dock
says so when SyncThing has left a conflict copy. Folders are kept relative to the home folder (`~/...`).

**When it waits.** While `md run`, `md resume` or an OpenMM part of another run goes on this computer (`campaign.gpu_busy`, two free looks 10 s
apart before the next start), also when that is a run of its own list that somebody else has started or resumed; while it is paused; and when it
holds. It holds after a run that somebody paused by itself, also when it was not the queue that had started it, and after a failed one with `on-failure stop`. Resume
ends a hold.

**The pause of the computer** (PAUSE-1; `run_queue.computer_pause`, docs/WORKERS.md) holds the queue together with the computer's worker and its
campaigns, and never changes `queue.json`: the queue's own pause, times and hours are as they were when it is lifted. The current run finishes, or is asked
to stop with a checkpoint when that pause says "now"; such a stop does not count against the 6 starts either. `state.json` holds what the process has seen
of it (`computer_pause`), so other computers can tell a queue that follows from one that was started before this existed.

**By the clock** (RUN-QUEUE-2; `run_queue.blocked`). `queue.json` holds `hours` ("machine": the computer's time window from Machines, `dist.control`,
which its worker keeps to as well; "any"; or "HH:MM-HH:MM"), `pause_at` and `resume_at` (each once, in seconds since 1970), `finish_first`, and
`set_at`, when somebody last pressed Pause or Resume. Whether the queue rests follows from these and the clock alone, so every side sees the same. When a rest
begins, the queue's process asks the current run to stop at its next pause point (`finish_first`: it lets it end), and resumes it when the rest is over.
Such a stop does not count against the 6 starts. A Resume that is newer than the last end of the hours holds until they end again; a Pause by hand is never
lifted by the hours. Hours are in the time of the queue's computer: its process writes `utc_offset` into `state.json` for the others. The expected times count
the rests.

**What ends a run's turn.** `done`: the analysis, then the next run. `paused`: it keeps its place and is continued first. Cut off (the computer
restarted, the process was killed): resumed, up to 6 starts, or 2 that ended within 3 minutes. `failed`: marked with the reason and never started
again by itself. `retry` lets it wait again, except after a blow-up: that needs a new folder with another seed.

**The expected times** come from the runs this queue has finished in one go: atoms times steps per hour, the median of the last seven, with
everything a run needs, also its analysis. The run that goes on now uses its own ETA. Without a finished run there is no estimate.

**A frozen version.** A folder `code` with a `quantabench` package in it, in the run folder, beside it, or beside its parent, is put first on the
run's `PYTHONPATH`. The queue's own process and the analysis use the installed version.

The process ends when nothing waits. `--stay` keeps it for runs that are added later, for example as a log-in task. On Windows, a queue started
over SSH can end with the SSH session. Start it from the window or as a scheduled task there.

### Do the repeats agree? (`md compare`; MD-REPEATS-1)

```
quantabench-cli md compare RUN [RUN...] [--json | --markdown] [-o FILE] [--no-structure]      # or Simulate > Runs > Compare repeats...
```

`md.repeats` reads liquid-slab folders, or folders that hold them, and writes nothing into them. Runs are **repeats** when they share
the molecule (the InChIKey of the SMILES as given), the force field, the temperature, the lateral edge that was asked for, and the
number of molecules within 2 %. A build sets that number from its own density estimate, so two repeats often end one or two
molecules apart. Each group gets a table with one row per run: seed, σ ± error, the test-area σ, the density of the slab's plateau
± error, the 10-90 width of the interface from the tanh fit, the slab's ns/day, and how it started.

**What is flagged**, always between two runs of a group:

| Flag | Rule | Read from |
|---|---|---|
| density | the plateau densities differ by more than 0.3 % and by more than 4 combined standard errors | `surface_tension.json`: `density.plateau_g_cm3`, `plateau_sem_g_cm3` (the bulk stage's when a run has no plateau) |
| sigma | σ differs by more than 3 combined standard errors | `sigma` (for single-precision samples `sigma_corrected`, as a campaign pools them) |
| isomer | the boxes hold different stereoisomers (more than 5 % of the molecules) | the geometry in `system.data`; without that file `start.stereo.built_smiles` in `liquid_setup.json` |
| torsion | a backbone torsion's shares of cis, gauche and trans at the end differ by more than 0.3 in total variation; not between two runs with different isomers | `slab_final.data`; the start's shares from `system.data` |
| seed | two runs have the same seed | `liquid_setup.json` |

The combined standard error of two values is the root of the sum of their squares. Under each table stands the pooled σ with its Birge
ratio, the same number a campaign's summary gives (`dist.campaign.pool`): above 1 the runs scatter more than their own errors say.

**Torsions.** The backbone torsions are those of `md structure`: one per acyclic single bond between heavy atoms, alike ones by
symmetry counted together. A state is cis under 30°, gauche from 30 to 120° and trans above, of |φ|. The total variation is half the
sum of the differences of the three shares: 0 for the same mixture, 1 for all trans against all gauche. The flag names the torsion
by the force field's atom classes and by its atoms in the SMILES, for example `CT-CT-CT-OS (C2-C3-C4-O5)`. It also says whether the two
runs started in different conformers there. If so, the torsion did not mix in the run, and the two runs are two liquids. Build such a
liquid from several conformers (`--conformers 5`) or melt and cool it (`--anneal-temperature`).

**Isomers.** A SMILES without stereo marks, such as a ring with two substituents, is built as whichever isomer the conformer search
finds first. `md compare` reads the stereo of every molecule from the start structure and compares the boxes. Mirror images count as
the same liquid. The cure is to write the isomer into the SMILES.

**Settings that differ** between the runs of a group are listed under the table: time step, multiple time stepping, dispersion and
cutoff, Coulomb accuracy, engine and its version, platform and precision, where the σ samples were evaluated, the QuantaBench versions
that built and analyzed the folder, the lengths of the stages, and how the box was started.

Reading the two structure files takes about 0.3 s each for a 10,000-atom box (measured in the cloud container that this was written
in, 2026-12-25). `--no-structure` leaves them out and with them the isomer and torsion flags.

### Gradients, reweighting and fit steps from saved frames (`md ff-gradients`, `md ff-reweight`, `md ff-step`; FF-3)

```
quantabench-cli md bulk-liquid --smiles CCF --name etf -o etf --engine openmm --frames-ps 5 --temperature 235.5 \
    --density-ref 0.8175 --dhvap-ref 20.10
quantabench-cli md run etf
quantabench-cli md ff-gradients etf [--params 'epsilon:*' 'charge:*'] [--best 10] [--json]
quantabench-cli md ff-reweight etf --set epsilon:opls_956=+1% charge:opls_956/opls_957=-0.01
quantabench-cli md ff-step etf butane-f pentane-f --params 'epsilon:opls_956' 'sigma:opls_956' -o step1
quantabench-cli md bulk-liquid --smiles CCF ... --overrides step1/etf.overrides.json
```

**The frames.** `--frames-ps` saves the liquid's production in `bulk.dcd` and the gas's in `gas.dcd` (12 bytes per atom and
frame: 5 ns of 6,000 atoms every 5 ps are 72 MB). A frame falls on a row of the log, so its energy can be checked.

**The sums** (`md.basis_sums`, kept in `basis_sums.npz`). Everything a refit changes enters the energy through a few sums per
frame: Σr⁻¹² and Σr⁻⁶ for each pair of atom types, the Ewald sum with unit charges for each pair of charge classes, Σcos(nφ)
for each torsion. Any ε, σ, charge or torsion coefficient then takes a few products. Lennard-Jones counts within the run's
cutoff and the rest as the homogeneous tail; an LJ-PME run differs from that by a constant, which drops out. The energies
with the run's own parameters are compared with the log's before anything else: they must follow it to within 5 % of its
fluctuation.

**Parameters**: `epsilon:TYPE`, `sigma:TYPE`, `V1:LABEL` to `V4:LABEL` (`K1` to `K6` for Fourier torsions), and `charge:A/B`,
which moves charge from every B atom to every A atom bonded to it: the molecule stays neutral, and so does each CF3 or CH2F
group.

**The statistics** (`md.reweight`). d⟨A⟩/dλ = ⟨∂A/∂λ⟩ − β cov(A, ∂U/∂λ) in the NPT ensemble, for the density and for the
energies of ΔHvap; for finite changes the weights exp(−βΔU), with Kish's effective number of frames. The properties at the
run's parameters come from all of its samples and only the change from the frames. Errors are jackknifes over 20 blocks of
time. `ff-step` minimizes Σ((y + JΔ − measured)/s)² + Σ(Δ/prior)², s² = tolerance² + error² (0.5 % of the density and 0.5
kJ/mol by default), and tightens the priors together when a parameter would move by more than `--max-move` of its width.
"Decided by the data" is one less the ratio of the parameter's variance after and before.

**Checked** (2026-12-24):

- The energies from the sums against OpenMM's, for a box of fluoroethane and its gas copies, with the force field as it is and
  with an ε, a σ, a charge and two torsion coefficients changed: within 0.05 kcal/mol for the box, 0.001 for the gas.
- Ensembles whose answer is known exactly (Gaussian sums, a torsion by quadrature): gradients, reweighting and the step come
  back within their errors.
- Liquid argon (500 atoms, 87 K, 1 atm, 2.6 ns per run, LAMMPS): the gradients of two runs at one force field against four
  more runs with ε ± 2 % and σ ± 0.5 %. (A first version of this table came from a crystal that had never melted; these runs were melted at 300 K first, and the atoms diffuse.)

| | From the frames of 2 runs | From 4 more runs |
|---|---|---|
| dρ/dε (g/cm³ per kcal/mol) | 2.17 ± 0.04 | 2.19 ± 0.06 |
| dρ/dσ (g/cm³ per Å) | −1.21 ± 0.03 | −1.232 ± 0.012 |
| dΔHvap/dε (kJ/mol per kcal/mol) | 36.6 ± 0.2 | 36.8 ± 0.3 |
| dΔHvap/dσ (kJ/mol per Å) | −0.02 ± 0.14 | 0.07 ± 0.06 |

  Reweighted to ε + 2 % (1,410 of 2,601 frames effective) one run gives 1.6067 ± 0.0003 g/cm³, and the run there gave
  1.6061 ± 0.0001; to σ + 0.5 % only 31 frames are left, and the report says to read the straight line.
- **Not yet:** a real liquid on a GPU with frames, and a step tested by the runs it proposes (BACKLOG FF-3).

### All the runs of a refit together (`md ff-surrogate`; FF-3)

```
quantabench-cli md ff-surrogate RUN RUN ... [--params 'epsilon:*' ...] [--next 3] [-o round3] [--at epsilon:opls_956=0.09] [--json]
```

`md.ff_surrogate` reads every bulk-liquid folder of a refit, with or without frames, and finds by itself in which parameters they differ from the
force field: ε, σ and torsion coefficients by their values, charges as a move along up to three kinds of bond. What all runs share is kept and not searched.

**The surrogate.** For each liquid (molecule and temperature) and each property a Gaussian process over the parameters, counted in prior widths from the
force field: k(x, x') = 30² + 10² x·x' + a² exp(−|x − x'|²/2ℓ²) in units of 1 % of the density and 1 kJ/mol. Values and gradients are observations alike, each with its
error (at least 0.05 % and 0.05 kJ/mol, because the blocks of a short run see too little of it). a and ℓ maximize the evidence times log-normal priors around 1 unit and 4 widths.

**The cross-check.** Each run is predicted from the others of its liquid. Beyond twice the fit's tolerance (root mean square) the report starts with "Not to be used yet".

**The search.** The smallest Σ[(μ − measured)² + s²]/tolerance² + Σx² over all liquids, μ ± s being the surrogate's prediction, by L-BFGS-B from the force field, every run and
twelve random points; at most three prior widths away, or as far as a run has been. The ± of a parameter is from the curvature there. `--next N` adds sets with the smallest
Σ max(0, |μ − measured| − 1.5 s)²/tolerance², each after adding the one before with its expected values, and at least 0.4 widths from every run.

**Checked** (2026-12-24): two made-up liquids, curved in an ε and a moved charge, four noisy runs each: the parameters behind the "measured" values come back within their
errors, and the left-out runs within theirs (tests). And real simulations: liquid argon (500 atoms, 87 K, 2.6 ns a run, LAMMPS) at four sets of ε and σ up to 10 % and 1.5 % apart, and
the surrogate's predictions for four other sets, one of them 15 % away in ε:

| | with the slopes of the four runs | from their values alone |
|---|---|---|
| density, mean and largest miss (g/cm³) | 0.0009, 0.0019 | 0.0038, 0.0059 |
| heat of vaporization, mean and largest miss (kJ/mol) | 0.001, 0.003 | 0.004, 0.011 |

So the slopes are worth about a factor of four. Without them the density's own ± was too small too (0.0005 to 0.0015): four runs do not show how curved a density is. The best set for argon's
measured density and heat of vaporization (1.395 g/cm³, 6.43 kJ/mol) is −2 ± 4 % in ε and −0.1 ± 0.6 % in σ from the usual ones (0.238 kcal/mol, 3.405 Å).

### Pre-flight checks (`md check`; SIM-3)

Before an MD setup runs, `md.preflight` checks it for the usual reasons a run fails or gives wrong numbers
(docs/SIMULATE_DESIGN.md §15.2). Each finding is an **error** (the run is refused), a **warning** (shown; the GUI
asks first), a **note**, or **ok** (passed: the folder records what was checked).

```
quantabench-cli md check DIR [--all] [--json] [--no-after] [--lammps EXE]   # exit 1 when there is an error
quantabench-cli md liquid-slab ... [--force]      # refuses to write a setup with an error; --force writes it
quantabench-cli md smd ... [--force]
quantabench-cli md run DIR [--ignore-preflight]   # refuses to start a folder with an error
```

| Check | Error | Warning |
|---|---|---|
| Force-field coverage | an atom type without Lennard-Jones parameters, a bonded term without parameters | |
| Missing or guessed parameters | | a term transferred by analogy (OPLS-AA/PF's `TRANSFER`), marked guessed (parmchk2's ATTN), or matched by a fully generic SMIRKS; a composed recipe or an automatic force-field switch is a note |
| Force field for comparison | | LigParGen's values (`ligpargen-cm1a-lbcc`) or the mix made here from them (`ligpargen-cm1a-lbcc-wjlj`): not validated for fluorinated liquids |
| Charges and net charge | a molecule whose charges do not sum to its formal charge (1e-4 e); a charged liquid; a rigid-pull cell without an integral charge | a charged rigid-pull cell (PPPM's neutralizing background) |
| Symmetry-equivalent charges | | equivalent atoms (same element and environment) more than 0.01 e apart |
| Cutoff against half the box | rc not below half the bulk box's smallest width; a slab's lateral edge not over 2 rc + 1 Å | rc + the 2 Å skin reaching half the box; the box the barostat may reach (25 % denser, the blow-up guard's limit); a molecule longer than half the box; for the rigid pull, a surface cell under 2 rc (the adsorbate meets its images) |
| Overlaps after packing | a contact below 0.8 Å | below 0.75 x the packing tolerance (1.5 Å at 2 Å) |
| k-space accuracy and mesh | a charged `p p f` cell without `kspace_modify slab` | MD-LR's `check_settings` (a 12 Å cutoff slab, loose pppm/disp, Coulomb looser than 1e-6, ...) |
| Time step against bond vibrations | fewer than 7 steps per period of the fastest free bond (2 fs with free C-H: 5.7) | fewer than 10 (1 fs with free O-H: 9) |
| Vacuum and slab thickness | | vacuum under max(3 rc, 40 Å), a slab under 50 Å, a lateral edge under 40 Å |
| Thermostat and barostat | a barostat on a liquid-vapour slab | Nosé-Hoover Tdamp outside 20-1000 steps or Pdamp outside 200-10,000 (LAMMPS advises ~100 and ~1000); OpenMM friction outside 0.1-10/ps; Berendsen or rescale |
| Combining rule and 1-4 scaling | two mixing rules or two 1-4 scalings in one system | |
| Units | an input not in `real` units | |
| Cutoff and its tail correction | LAMMPS' homogeneous tail in the slab | a cutoff run without it in the bulk |
| Disk space | outputs larger than the free space | outputs over half of it |
| Engine review (`md run`) | | the LAMMPS build lacks a package the inputs' styles need |

The writers run the checks before anything is written (and again after packing) and store every finding in
`run.json` (`parameterization.checks`, with `overridden: true` for an error run past) and in README.txt. `md run`
checks the folder again before its first segment, then reviews the LAMMPS build it found. After the fact, never
stopping a run: when the bulk part ends, its NPT density (`bulk_density.txt`: the halves within 3 standard errors
unless under 0.2 % apart, and the equilibrated start that keeps the most uncorrelated samples, Chodera 2016, in the
first half); during a LAMMPS slab, the meshes LAMMPS printed in its log once the production run has set up (an error
when the largest spacing x G is over 0.47 for Coulomb, MD-LR-2's rule, or 0.6 for dispersion, the mesh check's
validated range: pilot A's 2 x 2 x 8); after `md surface-tension`, its failed checks and whether σ's blocking curve
levelled off. These go into `progress.json`'s alerts (the Jobs dock, `md status`) and `run.json`. Simulate > **Run MD
folder...** runs the setup checks before it submits a run that has not started: an error stops it (the dialog lists
the errors and their fixes), warnings ask (Run anyway / Cancel). A check that cannot run gives a note, never a stop.

## OpenMM, the second MD engine (`--engine openmm`; OPENMM-1)

A liquid-slab folder runs on **LAMMPS** (the reference engine) or on **OpenMM**. OpenMM runs much faster on GPUs, at
reduced arithmetic precision: single precision on Apple GPUs (they have no FP64; "mixed" fails there), mixed on most
others (NVIDIA, AMD). On a GPU with FP64 its σ samples are evaluated in double precision (a second context on the
same GPU; GPU-SCREEN-2, below); elsewhere at the run's precision. A double-precision rerun of the saved frames checks
them afterwards. LAMMPS stays the reference.

```
conda env create -f envs/openmm.yml                     # the qb-openmm environment: openmm and numpy only
quantabench-cli doctor                                   # "OpenMM (MD engine)": its platforms and precisions
quantabench-cli md liquid-slab --smiles ... -o DIR --engine openmm [--kb-every 20] [--frame-every 1000] [--ta-every 0]
                                 [--frame-keep-every 10] [--sigma-precision auto|double|run] [--kb-every-double 40]
quantabench-cli md run DIR [--variant auto|gpu|cpu|opencl|opencl-mixed|cuda|hip] [--detach]
quantabench-cli md run DIR --engine openmm               # switch a folder that has not started
quantabench-cli md surface-tension DIR [--rerun auto|lammps|openmm|openmm-reference|none] [--threads 4] [--keep-frames]
```

Settings > Engines > **MD engine** sets the default for new folders **on this computer** (`engines.machine_md_engine`,
one entry per computer; Decided (Brandon, 2026-11-24)). **Automatic**, the default, is OpenMM where OpenMM finds a
usable GPU platform here (CUDA, HIP or OpenCL: the Mac's GPU, the workstation's Radeon), else LAMMPS;
`quantabench-cli doctor` prints which one and why ("MD engine for new folders"); `quantabench-cli settings
--md-engine auto|lammps|openmm|default [--machine NAME]` sets it from the command line. `engines.md_engine` stays the
shared default, "auto", for every computer without its own choice. **OpenMM Python** gives the environment's
interpreter (blank: QuantaBench finds `qb-openmm` in the usual conda folders). Simulate > Run MD folder... asks which
engine runs a liquid-slab folder that has not started, with the same note.

**The same model.** `md.openmm_engine` builds the OpenMM `System` from the folder's own LAMMPS files (`system.data`,
`ff.params`, the styles and 1-4 scaling in `liquid_setup.json`): harmonic bonds and angles (k = 2K), `opls`,
`fourier` and `harmonic` dihedrals and `cvff` impropers as periodic torsions, `special_bonds 0 0 f`, Lorentz-Berthelot
mixing natively and geometric mixing (and any explicit `pair_coeff i j`) through a `CustomNonbondedForce` table,
Coulomb PME, the LJ cut at rc (with the homogeneous tail in the bulk NPT) or LJ-PME for full long-range dispersion
(`ewald`; for geometric force fields a short-range table makes both halves geometric, as LAMMPS' pppm/disp). Anything
it cannot translate is refused by name. `tests/test_md_openmm.py` compares every bonded term and the nonbonded total
with LAMMPS `run 0` on the same minimized box, for OPLS-AA (geometric; `opls` dihedrals; `cvff` impropers of C6F6) and
a GAFF2-like model (`fourier` dihedrals, Lorentz-Berthelot, Coulomb 1-4 × 1/1.2), with a cutoff, with the tail, and
with LJ-PME: bonded terms agree to 1e-6, the nonbonded total within 2e-4 of its terms. On pilot B's slab
(9,780 atoms) OpenMM's energy, 497.80 kcal/mol, is LAMMPS' at a Coulomb accuracy of 1e-7 (497.79); at pilot B's
1e-5 LAMMPS gives 497.40 (its PPPM error, not OpenMM's). So OpenMM's PME tolerance is 1e-5 even where the folder asks
LAMMPS for 1e-6 (`OPENMM_EWALD_TOLERANCE`; never tighter, which would only slow it down).

**The run** (`md.openmm_run`, started by the run supervisor in the OpenMM environment with QuantaBench's source on
PYTHONPATH; `caffeinate -i -s` on macOS) has the stages of `in.bulk` and `in.slab` and writes the same files, so
`md status`, the Jobs dock and `md surface-tension` read it like a LAMMPS run: `bulk_density.txt`, `bulk_final.data`,
`slab_box.txt`, `density_profile.txt`, `slab_final.data`, and a LAMMPS-shaped log (thermo rows, `Performance:` lines,
the `QB_*` tags). Thermostat: Langevin (1/ps; 20/ps during the warm-up and a lattice start's compression); barostat:
Monte Carlo every 25 steps, isotropic; `CMMotionRemover` every 1000 steps. Checkpoints are OpenMM state XML files
(`<part>.pause.xml` when STOP pauses it, `<part>.state.a/b.xml` every `restart_every` steps), which any machine,
platform or OpenMM build reads, so a run can move between the Mac and the workstation; the supervisor cuts the outputs
at the checkpoint's step before a resume, the frames (`slab.dcd`, kind "dcd") included. Platform and precision:
`auto` is the fastest GPU platform at mixed precision where it has it, else single (Apple), else the CPU; or
`--variant opencl-mixed`, `cuda`, `cpu`, ... per segment. Without a GPU, use LAMMPS: OpenMM's CPU platform
evaluates the geometric-mixing table (a `CustomNonbondedForce`) without SIMD and ran a 3,000-atom C6F14 box at
0.3 ns/day on one thread where LAMMPS ran 8.4 (the cloud test machine; the MD benchmark's `openmm-cpu-*` variants
measure it). Its CPU platform is still the fallback for the σ rerun where LAMMPS is missing.

**The blow-up guard** (2026-11-29; both engines, on by default). A 40,352-atom C8F18 bulk (the `l4x` control) jumped
from 298 K and 6,394 kcal/mol to 2.8e14 K and 4.8e20 kcal/mol within one ps of its NPT; the energies stayed finite, so
the run went on for 6.5 GPU-hours, wrote a `bulk_final.data` at 1.98 g/cm³ and started the slab from it. Now:

| option (`md liquid-slab`) | what | default |
|---|---|---|
| `--guard-temperature LO HI` | every thermo row (every 1000 steps): the temperature within LO-HI times the thermostat's target (the anneal's and the cool's ramp included; no lower bound in the warm-up, where a minimized box takes up kinetic energy) | 0.5 2 |
| `--guard-energy KT` | the potential energy within KT kT per atom of the row before (a jump; 6e5 kcal/mol for 10,000 atoms at 298 K, a blow-up is orders of magnitude beyond it). OpenMM checks it itself; for LAMMPS the run supervisor checks it in the log as it is written (GUARD-2; SLAB-START-1 bounded LAMMPS' energy in size, which would stop a liquid whose energy is large; the input keeps a loose backstop, \|pe\| within 1e4 kT per atom at the run's highest temperature, for a run started by hand) | 100 |
| `--guard-bulk-temperature LO HI`, `--guard-bulk-density LO HI` | the bulk's end: the temperature within LO-HI times T and the density within LO-HI times the packing density, or no `bulk_final.data` and no slab | 0.8 1.2, 0.75 1.25 |
| `--guard-bulk-plateau TOL` | before the slab starts (the run supervisor, both engines; OPENMM-2): the mean density of the NPT's last tenth of `bulk_density.txt` blocks within TOL of the NPT's own plateau (the median of its second half before that), or the segment fails and `bulk_final.data` is renamed `bulk_final.rejected.data` | 0.05 |
| `--no-guard` | none of it | |

OpenMM (`md.openmm_run.thermo_problem`, `bulk_end_problem`) writes the row to the log and stops with `QB_ERROR:
RunFailed: ... (blow-up guard)`. LAMMPS (`md.liquid.guard_lines`): `fix halt ${thermo_every} v_qb_bad > 0.5 error soft`
on an equal-style variable of `temp` against the stage's `v_qb_target`, defined after the minimization; after each
`run` a check prints `QB_ERROR: blow-up guard: T ... K against a thermostat target of ... K, pe ...` and quits with exit
code 3 before the pause check (which would take the early end for a pause); the bulk's end is an `if` before
`write_data bulk_final.data`. The run supervisor (`md.guard`) reads each LAMMPS thermo row as the log grows
(`ThermoGuard`, through `md.telemetry.LogTail`'s `on_row`): a temperature or energy that is not finite, or a potential
energy that moved by more than KT kT per atom (at the thermostat's temperature, the melt-and-cool's ramp included)
since the row before, stops LAMMPS within a poll (2 s) and fails the segment with `QB_ERROR: blow-up guard: ... (the run
supervisor, from the log)`, which is appended to the log. Rows without dynamics (the minimization, a `run 0` before the
velocities: temperature 0) are passed over, and a step counter that starts again starts the comparison again. On the
healthy runs of 2026-11-27 to 2026-11-30 (FF-1's 2,000-atom LAMMPS bulks, the OpenMM C8F18 controls and chain slabs,
read-only) the largest jump was 1.3-1.6 kT per atom (the warm-up's first ps) and every other one below 0.11; the last
tenth's mean density was within 1.2 % of the plateau. On `l4x`'s log (an OpenMM run, whose runner has the same
check) the jump check trips at step 248,000 (~2e16 kT per atom), and the plateau check would have refused its bulk's
end (0.865 x). The supervisor reports the QB_ERROR line as the
segment's error, and after any blow-up (the guard's, or OpenMM's non-finite energy) it says to start the run over
from a new folder rather than `md resume` it (`md.guard.START_OVER`; `md status` says it too): a resume continues
from the last checkpoint, and `l4x`'s were all past its blow-up. The settings are in `liquid_setup.json` (`guard`,
`guard_t_band`, `guard_pe_kt`, `guard_bulk_t_band`, `guard_bulk_rho_band`, `guard_bulk_plateau`), in run.json
(`protocol.guard`, with `energy_check: jump` and `bulk_end_plateau_tolerance`) and README.txt; folders written before
the guard get the defaults in OpenMM and none in LAMMPS (inputs or supervisor), and SLAB-START-1's LAMMPS folders keep
their inputs' energy bound and get the supervisor's checks too. MD run defaults do not live in Settings (only the MD engine does), so there is no Settings entry.
With the LAMMPS Python module (`md.liquid.run_liquid_slab`, for short checks) the guard's `quit 3`, like the pair-energy
guard's, ends or hangs the calling Python process (seen on Windows); `lmp` and the run supervisor are not affected.
Use `guard=False` for deliberately violent test protocols (the smoke tests' 0.2 ps compression heats a box to ~670 K).

**σ in double precision.** The pressure tensor σ comes from is not taken from a single-precision GPU (one sample's σ
was 19 mN/m off there: Runs/mac-gpu-2026-11-23). Two series are written instead:

- **On the fly** (`sigma_kb.txt`, every `kb_every` = 20 steps, or `kb_every_double` = 40 in double precision,
  below): σ_inst = [U(+ε) − U(−ε)] / (2ε · 2A), the energy at
  two boxes whose area is scaled by 1 ± ε at constant volume with every atom moved with the box, which is the
  Kirkwood-Buff virial σ of that configuration. Two energy evaluations per sample cost about 20 % (pilot B's slab on
  the M3 Max: 84 → 67 ns/day). Two details make it the same number as LAMMPS' virial: a force group that is never
  integrated adds −U_ij(rc) for each pair within the LJ cutoff, so a pair crossing rc under the strain does not add
  an "impulsive" jump (without it +1 to +2 mN/m on a small hexane slab at 8 Å); and ε = 1e-4, because the LJ force
  jumps at rc and a central difference across that kink is biased in proportion to ε (−0.16 mN/m at 1e-3, −0.04 at
  2e-4 on that slab).
- **The frames** (`slab.dcd`, every `frame_every` = 1000 steps, from the production's first step: OPENMM-2, since the
  check and the frame analyses skip the settle part; `--frames-in-settle` saves those too, for viewing, and folders
  written before 2026-12-05 keep them) are evaluated again on the CPU in double precision by
  `md surface-tension` (`md.openmm_sigma.rerun`): a LAMMPS `rerun` with the folder's own model (`compute pressure NULL
  virial`) where QuantaBench finds LAMMPS, else OpenMM's CPU platform (or `openmm-reference`, double throughout), into
  `pressure_tensor.txt` (the equipartition kinetic part added). The rerun's Coulomb k-space accuracy is at least 1e-6:
  at pilot B's 1e-5, LAMMPS' PPPM virial was off by +0.36 mN/m in σ on a frame of pilot B and +0.9 on the
  small hexane slab, against 1e-6 and 1e-7 (which agree within 0.01) and OpenMM's PME.

Why both: σ's samples decorrelate in ~20 fs (bond vibrations dominate the virial), so the error bar shrinks with the
number of samples, and frames are big (117 KB each for 9,780 atoms). Pilot B's own 10-fs pressure series, thinned,
gives a block error of 0.30 mN/m every 10 fs, 0.30 every 20 fs, 0.38 every 50 fs, 0.81 every 100 fs, 2.9 every 1 ps
over 10 ns: 1-ps frames alone are ten times less precise than pilot B. So `md surface-tension` compares the on-the-fly
samples with the rerun at the frames both have; when the mean difference is within 0.1 mN/m plus twice its standard
error, σ is the on-the-fly series (its error bar), and the rerun's own value is reported beside it. Decided (Brandon,
2026-11-24): σ is reported from the run's own 20-fs samples when they pass this check, as above.

**The frame check is reported beside σ, never added to it** (SLAB-START-1; Brandon, 2026-11-29: "I don't want to be
flippantly adding a constant to the surface tension"). The headline σ of an OpenMM run is the on-the-fly mean with its
statistical error, as measured. The check's offset (on the fly − double-precision rerun, on the same frames) is a
separate systematic term with its own error and its meaning: the precision bias of single- or mixed-precision samples,
or an OpenMM-vs-LAMMPS implementation difference when both evaluations are double precision (C6F6's +0.117 ± 0.001,
like C6F14's +0.006). The report says `σ = 23.97 ± 1.06 mN/m (stat; on-the-fly); frame check: on the fly − rerun =
+0.117 ± 0.001 (+0.5 %)`; the check line is `ok` when the offset is below half the statistical error or 1 % of σ
(`FRAME_CHECK_STAT`, `FRAME_CHECK_REL`), else `warn`, with the advice to compare σ with the rerun's. The rerun's own σ
(25-50 times fewer samples: C6F6 25.63 ± 4.18) stays a secondary line, and the corrected value (on the fly − offset,
the errors combined: 23.85 ± 1.06) is computed and stored in `surface_tension.json` (`sigma_frame_check`,
`sigma_corrected`). `md surface-tension --sigma-estimator on-the-fly|corrected|rerun` (default `on-the-fly`) picks
which one leads the report; `sigma_estimator` records it. Before 2026-11-29 a check that failed its 0.1 mN/m + 2 SE
test put the rerun's σ in the headline; the frames are still thinned only when that stricter test passes. Each of these
σ values also carries three error bars (SIGMA-ERR-1): 1-ns blocks, 0.5-ns blocks and the blocking curve's plateau;
`--sigma-error blocks|half-blocks|plateau` (default blocks, or the setting `engines.md_sigma_error`) picks the one in
`sem_mN_m` and the headline, `sigma_error` records it (docs/SURFACE_TENSION.md, "Which error bar goes with σ").

**The frames after the check.** Decided (Brandon, 2026-11-24): once the slab part has finished, every frame is in
`pressure_tensor.txt` and the check has passed, `md surface-tension` keeps every `frame_keep_every`-th frame of
`slab.dcd` (10 by default: one per 10 ps) and deletes the rest (`md.openmm_sigma.thin_frames`; the validation run's
12,001 frames, 1.45 GB, would become 1,201, 0.15 GB). It never deletes before that: a running slab, frames not yet rerun or a failed
check leave every frame. `pressure_tensor.txt` keeps all its rows, so the analysis gives the same σ afterwards;
`slab_frames_thinned.json` records what was done, and the report says so. `--keep-frames` keeps them all this time,
`--frame-keep-every 0` (or `frame_keep_every` 0 in `liquid_setup.json`) for good. A folder whose frames were thinned
cannot be continued with more frames. The frames are not synced: `*.dcd` is in the synced `.stglobalignore` of
QuantaBench's SyncThing folder, so each stays on the computer that ran it.

With `ta_every` the run also samples the test-area method (Gloor et al.
2005; ΔU(±ε) of the nonbonded energy with molecules moved as wholes; ε = `ta_strain`, 2e-4 since 2026-11-30, 5e-4
before), a second estimate in the report. Since TA-DEFAULT (2026-12-01) it does so by default every 200 fs wherever
the σ samples go to the double-precision context of a GPU with FP64 (about +14 % wall time on a 10,000-atom slab), and
not by default on GPUs without FP64 or the CPU platform; `--ta-every N` and `--ta-every 0` always win, and each slab
segment's `build` in `run.json` records what it used (`ta_every`, `ta_source`, `ta_why`; docs/SURFACE_TENSION.md, "On
the fly by default on a GPU with FP64"). For a precise test area this beats keeping every frame. The LJ tail
for a cutoff is added afterwards as for LAMMPS runs. The same estimator on the saved frames, in double precision and
for any run (no `ta_every` needed): `quantabench-cli md test-area DIR` (SIGMA-TA; docs/SURFACE_TENSION.md, "Surface
tension by the test-area method").

**σ samples in double precision on a GPU with FP64** (GPU-SCREEN-2; Decided (Brandon, 2026-11-27): GPU-SCREEN-1's
option 2). With LJ-PME, mixed precision reads σ ~0.3 mN/m high (GPU-SCREEN-1, below). `sigma_precision` (in
`liquid_setup.json`; `--sigma-precision`) says where the samples are evaluated:

- `auto` (the default): where the run's GPU platform has **verified FP64**, every sample (and every test-area sample)
  is evaluated in a **second context of the full System in double precision on the same GPU**, every
  `kb_every_double` = 40 steps; the dynamics stay in mixed precision and the run's own context is not touched.
  Elsewhere (Apple GPUs: no FP64; the CPU platform; a run that is already double) the samples are taken in the run's
  own context every `kb_every` = 20 steps, as before.
- `double`: the same, refused on a GPU without FP64 (on the CPU platform it means OpenMM's slow Reference platform).
- `run`: the run's own context and precision, as before GPU-SCREEN-2.

**FP64 is verified, not assumed** (`md.openmm_engine.fp64_check`, in `describe_platforms`, `doctor` and the machine
profile): a GPU platform counts only if a double-precision context opens *and* gets the energy of two bonds stretched
by 1e-6 and 5e-6 nm at 10 and 100 nm from the origin within 2 % (single and mixed precision, which round the positions
to ~1e-6 nm there: 49-78 % off; the RX 9060 XT's OpenCL double: 0.3 %, its square root not a full double one, which
does not matter for σ: OpenCL double equals the Reference platform on a C6F14 frame to 0.001 mN/m). Apple's OpenCL
refuses a double context. The run supervisor decides it per segment from that probe (`choose_sigma_precision`),
passes `--sigma-precision` to `md.openmm_run`, which checks again in its own process, and records it in the segment's
`build` (`sigma_precision`, `sigma_context`, `sigma_every`) in `run.json`; `sigma_kb.txt` and `test_area.txt` carry a
`# sigma_precision double (...); every 40 steps` line at the top and at each resumed segment's start, the log a
`QB_SIGMA` line, and `md surface-tension` puts it in `surface_tension.json` (`sigma.sigma_precision`, per segment) and
in the report's engine row ("on the fly in double precision"); a run resumed on a machine without FP64 is noted.

**σ samples below double precision: the strain is matched to float32** (SIGMA-F32-1, 2026-12-06;
`Runs\sigma-single-2026-12-06\`). Where the samples stay at the run's precision (Apple GPUs; a GPU without verified
FP64; `sigma_precision run`; the CPU platform), each run's samples were off the double-precision rerun of its frames
by a constant of its own: −0.50 to +0.51 mN/m over 16 single- and mixed-precision runs, SD 0.28 between runs, the
same in both halves of each run, with Gaussian per-frame differences (rms 5.7-8.8 mN/m) and no outliers. The constant
comes from the float32 rounding of the strained boxes. OpenMM's GPU kernels get a box twice, as float(L) (the direct
space's minimum image) and as float(1/L) (PME and LJ-PME: fractional coordinates, k vectors, volume). Their rounding
errors differ between the +ε and −ε boxes by up to ~1e-7, and that difference multiplies large box derivatives of the
direct and reciprocal energies. In an NVT slab the box is fixed, so the error is the same in every sample of a run
and changes sign from one box to the next. Across the 16 runs, the offset against the boxes' lateral rounding
difference has a correlation of −0.82 (weighted R² 0.75); the double-precision runs' offsets are +0.003 to +0.034.
GPU-SCREEN-1's mixed-precision offset for C6F14 (+0.30 ± 0.08 mN/m, in both the direct space and the meshes) fits
it too: the fit predicts +0.40 for that run's box, and the CPU platform with that box and strain gives +0.42 (below).
The samples of such runs now take a strain within 5 % of `kb_strain` (1e-4) at which the two strained boxes round to
float32 alike, to ~1e-9 (`md.openmm_run.float32_matched_strain`). It is still a symmetric central difference at
constant volume, at the same cost; `sigma_kb.txt` notes it (`# strain ... (SIGMA-F32-1)`), and samples in double
precision keep 1e-4. On the CPU platform, whose float kernels show the same effect, 400 frames of each slab against
its double-precision rerun (mN/m):

| strain of the samples | C9F20 (box 39.75 Å) | C6F14 (box 40.45 Å) |
|---|---:|---:|
| 1e-4, as before | +0.54 ± 0.04 | +0.42 ± 0.04 |
| matched to float32 (now) | +0.03 ± 0.04 | +0.01 ± 0.04 |
| within 5 % of 1e-4, the rounding difference at its largest (either sign) | −0.63 / +0.77 | −1.91 / +1.84 |

The MacBook's GPU (OpenCL single) re-evaluated all 10,001 frames of two of its own C8F18 runs, the two most off,
against their double-precision reruns (mN/m). "With force correction" adds Σ F·(x_float32 − x) to each energy, from
the forces of the same evaluation. That removes the per-frame noise of rounding the strained positions to float32
(rms 7.5 → 0.6 mN/m) and shows each strain's own offset precisely:

| strain of the samples | c8f18_2fs_mac_b's box (the run read −0.50 ± 0.09) | r1_vel's box (the run read +0.51 ± 0.09) |
|---|---:|---:|
| 1e-4, as before | −0.43 ± 0.08 (with force correction −0.395 ± 0.006) | +0.39 ± 0.08 (+0.343 ± 0.006) |
| matched to float32 (now) | −0.01 ± 0.08 (−0.032 ± 0.006) | −0.05 ± 0.07 (+0.061 ± 0.006) |
| the rounding difference at its largest, either sign | −0.55 / +0.67 | −0.51 / +0.49 |

Matching the strain removes ~90 % of each run's offset, leaving ±0.03-0.06 mN/m: the size of the FP64 samples'
agreement with LAMMPS (+0.01 to +0.03). The per-frame noise itself (rms ~8.5 mN/m in the runs) is unbiased and averages
out; the force correction is not used in runs. Test-area samples at single precision keep the box term (they are off by
default there; the saved frames give the test area).

How the design was chosen (on the workstation's RX 9060 XT, OpenCL, A-fine's 9,780-atom C6F14 slab with LJ-PME;
`Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_fp64_report.md`):

| way to get double-precision σ samples | ns/day (the run's own loop, frames every 1 ps) | σ error per ns vs 20-fs samples |
|---|---:|---:|
| mixed-precision samples in the run's context every 20 fs (biased +0.3; before this change) | 89 | 1 |
| no samples (the dynamics alone) | 115 | — |
| the whole run in double precision, samples every 20 fs | 7.2 | 1 |
| a second double context of the full System, every 20 fs | 38 | 1 |
| **the same every 40 fs (the default)** | **55** | **1.02-1.05** |
| the same every 60 fs | 65 | 1.14-1.19 |

- A double-precision MD step costs 11.1 ms here against 0.80 mixed (14 times; consumer GPUs have little FP64), so a
  whole double run is out. One strained energy of the full System costs 17.2 ms in double (2.25 mixed), the
  `NonbondedForce` alone 16.0 (its direct space 8.5, its meshes 3.8), so evaluating only the `NonbondedForce` in
  double (and the rest in the run's context) saves almost nothing (39.7 against 37.8 ms per sample, measured): the
  second context holds the full System, which also removes the mixed bonded noise (rms 8.7 mN/m per sample).
- Both halves of the `NonbondedForce` carry the bias (6,000 samples of a continuation, mixed − double on identical
  configurations): the meshes (dispersion and Coulomb) +0.122 ± 0.002 mN/m (rms 0.21), the direct space +0.092 ±
  0.017 (rms 1.3); the bonded terms +0.15 ± 0.11 (rms 8.7) and the LB table +0.0008 are not significant. So no cheaper
  part can be left in mixed precision.
- Sampling less often: σ's noise is the bonds' vibrations, and its autocorrelation oscillates (A-fine's 10-fs series:
  +0.34 at 10 and 20 fs, −0.48 at 40 fs, −0.45 at 60 fs), so thinning is not monotonic. Block errors (100 blocks of
  100 ps) of A-fine's 10-fs LAMMPS series thinned: 0.393 every 10 fs, 0.391 every 20, 0.385 every 30, 0.412 every 40,
  0.679 every 50, 0.464 every 60, 0.712 every 80, 0.986 every 100 fs; of GPU-SCREEN-1's 20-fs OpenMM series: 0.518,
  0.529 (40), 0.591 (60), 0.961 (80), 0.957 (100). Every 40 fs loses 2-5 % of the precision per ns for half the
  double-precision evaluations, the best precision per hour of the intervals that divide the frames' 1000 steps (30
  fs is as precise, but would match only every third frame in the rerun check); 50 and 80 fs alias with the
  vibrations and lose 70-80 %. For a molecule with other vibrations the interval is worth checking
  (`md.openmm_sigma.thinning_table` on a 10-fs series); `--kb-every-double` sets it.

**Benchmark and estimates.** `quantabench-cli machines --bench md --md-variants default,openmm` adds
`openmm-gpu-ewald` and `openmm-gpu-cutoff16` (any `openmm-gpu-<dispersion>` or `openmm-cpu-<dispersion>` works): the
same box timed by OpenMM, its run-0 energy checked against LAMMPS' CPU run. A slab box also times 30 σ samples as a
run takes them (in double precision every 40 steps where the GPU has FP64, else in the run's context every 20), so the
record's `ns_per_day` is a slab run's speed with its samples (`ns_per_day_md` without; `sigma_samples` says how; a
record from before GPU-SCREEN-2 has the dynamics alone). `md estimate`, the run-time line of `md liquid-slab` and the
long-range recommendation use those records.

**The GPU σ screen** (GPU-SCREEN-2): on OpenMM with a GPU that has FP64 (the workstation's Radeon, NVIDIA), a slab's
recommendation is full long-range dispersion as LJ-PME on the GPU with double-precision σ samples, for a screen and a
reference value alike (the reference protocol stays A-fine's LAMMPS settings on the CPU). Without FP64 (Apple GPUs)
the OpenMM screen stays 16 Å + tail (−9.6 % for C6F14); LJ-PME there is a choice, with its note that its samples at
the run's precision read ~0.3 mN/m high, so `md surface-tension` falls back to the frames' rerun. Validated against
A-fine below.

**Validation against pilot B** (2026-11-23; C6F14, OPLS-AA, 16 Å cutoff, from pilot B's own packing, bulk 1 ns +
slab 2 + 10 ns on the M3 Max's GPU in single precision, 4.6 h; `Runs\openmm-validation-2026-11-23\report.md`):

| | OpenMM (Mac GPU, single) | pilot B (LAMMPS) |
|---|---:|---:|
| σ raw, on the fly every 20 fs (mN/m) | 8.95 ± 0.53 | 9.60 ± 0.30 |
| σ + LJ tail beyond 16 Å | 11.09 | 11.71 as run; 11.41 Coulomb-corrected (MD-LR-2) |
| σ by test-area / by the 1-ps frames' rerun | 9.39 ± 0.49 / 9.52 ± 2.05 | |
| bulk NPT density (g/cm³) | 1.6693 ± 0.0014 | 1.6719 ± 0.0016 |
| slab plateau (g/cm³) | 1.6431 | 1.6386 |

The difference in σ is −0.65 ± 0.61 mN/m (1.1 σ); B's own Coulomb PPPM at 1e-5 puts it 0.252 ± 0.004 mN/m too high
(2,501 of the run's frames at 1e-5 and 1e-6), which leaves −0.40 ± 0.61; MD-LR-2's full correction of B's Coulomb
mesh (0.30 mN/m: 9.30 raw, 11.41 with the tail) leaves −0.35 ± 0.61 (0.6 σ). The on-the-fly samples of the Apple GPU minus
the double-precision rerun of the same 10,001 frames: −0.10 ± 0.09 mN/m, so single precision did not bias σ in this
run's box (others' boxes put their samples off by up to ±0.5 mN/m until SIGMA-F32-1 matched the strain to float32). The
error bar (0.53) is above B's 0.30 for the same number of samples (white noise 0.45 in both): B's ten 1-ns blocks
scattered less than this run's; a run ~2.5 times longer, or samples every 10 fs, would make sure of 0.30.

**LJ-PME against A-fine** (GPU-SCREEN-1, 2026-11-25; `Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_report.md`). A-fine's
C6F14 slab (OPLS-AA W&J, geometric mixing) from A-fine's own bulk end state and box, 2 + 10 ns on the workstation's
RX 9060 XT (OpenCL, mixed precision, one CPU thread) with LJ-PME at the spacing rule (G 2.77/rc = 0.2308 1/Å, A-fine's
18 x 18 x 90 dispersion mesh), PME Coulomb at OpenMM's 1e-5, rc 12 Å:

| | OpenMM LJ-PME (GPU, mixed) | A-fine (LAMMPS `pppm/disp`, CPU) |
|---|---:|---:|
| σ, on-the-fly samples every 20 fs (mN/m) | 13.31 ± 0.63 | 12.62 ± 0.40 |
| σ, the same corrected by its mean difference from the double-precision rerun (below) | 13.02 ± 0.63 | |
| on the fly − LAMMPS rerun (A-fine's settings), 10,000 production frames | +0.30 ± 0.08 mN/m (rms 8.2 per frame) | |
| slab plateau vs bulk (A-fine's bulk NPT, 1.6716 g/cm³) | −0.26 % | −0.44 % |
| 10-90 interface width | 9.8 Å | 9.8 Å |
| speed (σ samples, test-area samples, frames) | 74 ns/day, 1 CPU thread | 5.85 ns/day, 8 threads |

- **The model is A-fine's.** In double precision (OpenCL double, = the Reference platform here) the run's own
  central-difference σ of A-fine's 101 production frames equals LAMMPS at A-fine's settings to −0.001 ± 0.007 mN/m per
  frame (rms 0.07), and on 10,000 of this run's frames to +0.006 ± 0.001. The settings are converged: a dispersion mesh
  twice as fine −0.023, G·rc 3.26 +0.040 (−0.001 with a mesh twice as fine), Coulomb 1e-6 +0.006 ± 0.007; the
  geometric-minus-LB table's jump at rc, left in by the σ samples, −0.011 ± 0.003. OpenMM shifts its LJ-PME pair energy
  within rc so that it is continuous at rc (checked on a pair), so the samples need no cutoff shift for it.
- **The on-the-fly samples are biased in mixed precision with LJ-PME.** They read 0.30 ± 0.08 mN/m above the
  double-precision rerun of the same frames, which fails the check (`md surface-tension` then reports the 1-ps frames'
  rerun σ: 15.61 ± 2.55 mN/m here). The same frames in mixed precision read +0.20 ± 0.07 above
  double, and a continuation from a state file with the run's own Engine, sampling every 20 fs four ways,
  gave mixed minus double on identical configurations +0.30 ± 0.08 (10,000 samples). By force group on 3,688 frames:
  the `NonbondedForce` with LJ-PME +0.181 ± 0.018 (rms 1.1), the bonded terms −0.07 ± 0.12 (they carry the rms 7.3
  mN/m of single-precision noise per sample), the table +0.001; with the LJ cut at 12 Å instead the `NonbondedForce`
  (Coulomb PME only) gives +0.024 ± 0.012 and the LJ table −0.010 ± 0.011, so the cutoff runs (OPENMM-1's validation)
  are not affected. Double-precision samples would remove it but cost about 17 ms per energy on this GPU against
  ~7 ms mixed (an estimate: about 2.5 times the run's time at 20-fs samples), and sampling less often loses precision
  (10-block error 0.63 mN/m at 20 fs, 1.10 at 100 fs). The test-area estimate, also mixed precision: 13.05 ± 0.62.

### Multiple time stepping (`--mts`; MTS-1, the default without hydrogen at 2 fs: MTS-2)

```
quantabench-cli md setup --template liquid-slab-2fs --smiles ... -o DIR                 # no hydrogen, 2 fs: 4/2 by default
quantabench-cli md setup --template liquid-slab-2fs --smiles ... -o DIR --mts off       # every force every step
quantabench-cli md setup --template liquid-slab-2fs --smiles ... -o DIR --mts 4/2 [--mts-split nonbonded|reciprocal]
quantabench-cli md liquid-slab --smiles ... -o DIR --engine openmm --mts 2/1             # its folders are at 1 fs
```

With multiple time stepping the slab's NVT evaluates the slow forces every OUTER fs and the other forces and the
Langevin thermostat every INNER fs, which must be the folder's time step (1 fs from `md liquid-slab`, 2 fs from the
`liquid-slab-2fs` template, for molecules without hydrogen). The slow forces (`--mts-split`): **nonbonded** (the
default: the `NonbondedForce`, direct and reciprocal space with the 1-4 pairs, and the geometric LJ table; the bonded
terms are fast) or **reciprocal** (only the `NonbondedForce`'s reciprocal space, the Coulomb PME and LJ-PME meshes, put
in force group 7; everything else is fast). The bulk runs without it.

**The default (MTS-2, 2026-12-24).** When a liquid-slab folder is written without `--mts`, the writer decides
(`md.liquid.default_mts`):

- **4/2 fs, nonbonded split** when all of these hold: the engine is OpenMM, the molecule has no hydrogen, the time
  step is 2 fs, the 4 fs outer step is at most a quarter of the fastest bond's period (the pre-flight check's own
  limit), and every interval of the slab counted in steps is a multiple of two.
- **Off** in every other case: a molecule with hydrogen (1 fs, every force every step, as before), a 1 fs folder
  (`md liquid-slab` writes those, so this command's folders stay as they were), LAMMPS.
- `--mts off` turns it off, and `--mts OUTER/INNER` sets another. A choice that is set always wins. In Simulate the
  Protocol step has a Multiple time stepping row (Default or Off), and the Review says what the folder will use.
- The choice and its reason are recorded as the test-area default records its own: `mts_every`, `mts_split`,
  `mts_source` (`default` or `set`) and `mts_why` in `liquid_setup.json`'s `config`, in run.json
  (`physics.engine`, and each slab segment's `build`), in README.txt and in the build's printout.
- **Folders that exist do not change.** The choice is made once, when a folder is written. A folder written before
  MTS-2 has no `mts_source`, and a run or a resume reads its `mts_every` as it is, so a folder built without MTS
  resumes without it. `md run --engine` on a folder that has not started decides again only where the writer had
  decided (a `default`), never for an older folder.
- **Campaigns** (docs/CAMPAIGNS.md) follow the default. A liquid that already has a run built without MTS in the
  same campaign keeps its later runs without it, so the replicas of one liquid stay one method. `"mts": "off"` in
  campaign.json turns it off for every run.

- **The integrator** (`md.openmm_engine.mts_integrator`): two-level BAOAB-RESPA, the scheme of OpenMM's
  `MTSLangevinIntegrator` (Tuckerman et al. 1992; Lagardère et al. 2019), B(slow, Δt/2) [B(fast, h/2) A(h/2) O(h)
  A(h/2) B(fast, h/2)]ᵏ B(slow, Δt/2) with h = Δt/k, as a `CustomIntegrator` that keeps both forces in per-DOF
  variables between steps. Without that, OpenMM's CPU platform evaluates a force group again after another group was
  evaluated at the same positions, and the "nonbonded" split at 4/2 fs ran no faster than a plain 2 fs step there
  (1.6 times faster with the forces kept). The kept forces are evaluated again after anything sets the positions from
  outside (a checkpoint); a σ sample's `restore` puts them back exactly and keeps them. Its temperature, friction and
  step can be changed while it runs (OpenMM's own class fixes them when it is made).
- **Counts of steps stay in the time step.** Every interval of the slab counted in steps (thermo, profile, frames, σ
  and test-area samples, momentum, pauses, restarts, the NVT's length) must be a multiple of OUTER/INNER: `md
  liquid-slab` refuses one that is not (at 1 fs, `--mts 2/1` and `4/1` fit the defaults; `8/1` does not: the σ
  samples every 20 steps). Checkpoints, resumes and `md surface-tension` are unchanged; a state file holds on-step
  velocities (LangevinMiddleIntegrator's lag half a step), which a run on either integrator takes.
- **The σ and test-area samples see the whole energy**: the run's energy groups name the reciprocal group, and the
  double-precision σ context (GPU-SCREEN-2) is built without the split. The thermostat is at every inner step.
- **Pre-flight** (`mts`): the slow forces' step against the fastest free bond's period: half of it or more is an error
  (resonance), over a quarter a warning (what was measured, below: 4 and 8 fs against C-F's 30.8 fs). The inner step
  is the time step, which the `timestep` check covers.
- **Recorded** in `liquid_setup.json` (`mts_every`: OUTER/INNER, `mts_split`, and since MTS-2 `mts_source` and
  `mts_why`), run.json (`physics.engine.mts`, and each segment's `build`), README.txt and the slab's log
  (`QB_MTS ...`).

**Measured** (2026-12-06, `Runs\mts-bench-2026-12-06`). The 10,088-atom C8F18 slab (OPLS-AA/PF, LJ-PME, rc 12 Å)
from the end state of a 12-ns run. Every variant started from the same state and ran 20 ps of dynamics alone,
50 ps with the slab's production outputs, 100 ps with each force group's energy every 100 fs, and 20 ps without
friction (NVE). On the MacBook's M3 Max (OpenCL single precision), production means the σ samples in the run's own
context every ~20 fs and no test area, as on any GPU without FP64. On the workstation's RX 9060 XT (OpenCL mixed),
production means the σ samples in a second double-precision context every 40 fs and the test area every 200 fs, as
on any GPU with FP64 (the second table).

| slow forces every / the rest every (fs) | dynamics alone, ns/day | production, ns/day |
|---|---:|---:|
| plain 2 fs | 150.5 | 107.8 |
| reciprocal 4 / 2 | 195.3 (1.30 x) | 129.7 (1.20 x) |
| nonbonded 4 / 2 | 215.9 (1.43 x) | 142.8 (1.32 x) |
| plain 3 fs | 210.2 (1.40 x) | 142.0 (1.32 x) |
| nonbonded 6 / 3 | 330.8 (2.20 x) | 171.8 (1.59 x) |
| reciprocal 8 / 2 | 241.3 (1.60 x) | 132.0 (1.22 x) |
| plain 1 fs | 72.7 | 60.5 |
| reciprocal 2 / 1 | 97.5 (1.34 x 1 fs) | 76.8 (1.27 x 1 fs) |
| nonbonded 4 / 1 | 191.1 (2.63 x 1 fs) | 125.9 (2.08 x 1 fs) |

The workstation's RX 9060 XT, same slab and script (OpenCL mixed; production with the double-precision σ samples
every 40 fs and the test area every 200 fs):

| slow forces every / the rest every (fs) | dynamics alone, ns/day | production, ns/day |
|---|---:|---:|
| plain 2 fs | 258.7 | 76.3 |
| reciprocal 4 / 2 | 315.7 (1.22 x) | 80.8 (1.06 x) |
| nonbonded 4 / 2 | 373.7 (1.44 x) | 84.1 (1.10 x) |
| plain 3 fs | 384.2 (1.49 x) | 83.2 (1.09 x) |
| nonbonded 6 / 3 | 553.2 (2.14 x) | 94.0 (1.23 x) |
| reciprocal 8 / 2 | 383.3 (1.48 x) | 85.0 (1.11 x) |
| plain 1 fs | 129.0 | 58.3 |
| reciprocal 2 / 1 | 160.6 (1.25 x 1 fs) | 64.5 (1.11 x 1 fs) |
| nonbonded 4 / 1 | 340.4 (2.64 x 1 fs) | 82.8 (1.42 x 1 fs) |

- **Where the time goes.** One force evaluation of this slab took 1.59 ms on the Mac's GPU, 0.93 ms of it in the
  reciprocal space (the Coulomb and dispersion meshes), so on the Mac the meshes are the expensive part. On a
  40,352-atom slab the production gain is the same or larger: 1.27 x for reciprocal 4 / 2 and 1.39 x for nonbonded
  4 / 2 (28.0, 35.6 and 39.0 ns/day). On the workstation one force evaluation takes 1.01 ms (0.61 ms reciprocal), but
  one double-precision σ energy takes 12.4 ms. Two of those every 40 fs, plus the test area, are most of a
  production step, and MTS cannot shorten them. So the dynamics gain as on the Mac (1.44 x), but production gains
  only 1.10 x (nonbonded 4 / 2) and 1.23 x (6 / 3). The 40,352-atom slab there: 17.0, 19.2 and 19.6 ns/day (1.13 x
  and 1.16 x).
- **The GPU keeps a group's forces** (OpenCL: reciprocal 4 / 2 ran at 191 ns/day without kept forces and 195 with
  them). The custom integrator costs 5 % against LangevinMiddleIntegrator (plain BAOAB at 2 fs: 142.4 against
  150.5 ns/day).
- **Energy drift** (NVE, 20 ps): on the Mac in single precision every variant drifted by less than ±130 kcal/mol/ns.
  Plain 1 fs drifted +103 ± 7, so that is single precision's own floor, and MTS adds nothing visible above it. On
  the CPU platform over 10 ps, no variant's drift (plain 2 fs; reciprocal 4 / 2 and 8 / 2; nonbonded 4 / 2 and
  4 / 1) differs from zero (±60 kcal/mol/ns). The total energy's fluctuation grows 10-16 % with the slow forces at
  the same inner step. On the workstation in mixed precision (kcal/mol/ns):
  - with a 2 fs inner step: plain 2 fs +44 ± 21; reciprocal 4 / 2 −53 ± 22; nonbonded 4 / 2 −35 ± 24; reciprocal
    8 / 2 +9 ± 19.
  - with a 1 fs inner step: plain 1 fs −19 ± 5; reciprocal 2 / 1 −13 ± 5; nonbonded 4 / 1 +11 ± 7.
  - with a 3 fs inner step (plain 3 fs and nonbonded 6 / 3): −111 ± 49 and −197 ± 50. That drift comes with the 3 fs
    step itself, not with MTS; the 3 fs study decides that step.
- **Configurations**: over 100 ps the bond and angle energies of every MTS variant agree with plain 2 fs within
  0.4 % (13 kcal/mol of 3,488 and 4,633), which bounds the configurational temperature within ~1 K. On the workstation
  they agree within 6 kcal/mol, inside their errors.
- **Temperature**: BAOAB's on-step velocities read the temperature low by O(dt²): 292 K for 298 with any 2 fs inner
  step (plain BAOAB too) and 285 K at 3 fs. The integrator reports the velocities after its last O step, as
  LangevinMiddleIntegrator does. On the CPU platform over 4 ps those read 299.7 ± 0.6 K for nonbonded 4 / 2,
  against 298.3 ± 0.7 K for plain 2 fs.
- **σ, validated 2026-12-07.** 150 ps per variant gives σ only to ±5-6 mN/m, so the benchmark cannot see a bias of
  0.5 mN/m; the σ estimator itself is unchanged (the same configuration gives the same double-precision sample with
  any variant). A validation set repeated the 2 fs study's design at nonbonded 4 / 2 (BACKLOG MTS-1): three 1x C8F18
  slabs, two on the MacBook and one on the workstation, 1 + 2 + 10 ns each, pooled 16.46 ± 0.49 mN/m against
  16.11 ± 0.27 at 1 fs and 16.13 ± 0.34 at plain 2 fs. In production the MacBook ran 1.36 x faster than plain
  2 fs and the workstation about 1.15 x.

MTS 4 / 2 pays most where the dynamics take most of the time, as on the Mac (nonbonded 4 / 2 at a 2 fs step: as fast
as plain 3 fs, which read σ about 5 % low and is not offered). On a GPU whose σ samples go to the double-precision
context (the workstation), it gains 10-15 %.

**Two more liquids, and the default (2026-12-24).** MTS 4 / 2 against plain 2 fs on the workstation (OpenCL mixed
precision), two 1x slabs each way, the means of each pair:

| liquid | σ, 4 / 2 minus plain 2 fs, mN/m | slab-centre density, 4 / 2 minus plain 2 fs |
|---|---:|---:|
| perfluorodecalin | −1.7 ± 1.8 | +0.02 % |
| perfluorodibutyl ether | −0.4 ± 1.2 | +0.04 % |

The slabs ran 1.08 to 1.11 times faster. With the C8F18 set above that makes three liquids on which σ at 4 / 2 agrees
with plain 2 fs within the errors, a ring compound and an ether among them, so 4 / 2 became the default for molecules
without hydrogen at 2 fs (MTS-2).

What these tests can and cannot show: with two runs each way the difference in σ is known to about ±1.2 to ±1.8 mN/m,
so a shift of σ under about 2 mN/m would not show in them. The C8F18 set is tighter (+0.33 ± 0.60 against plain
2 fs). The density is the sharp check: it agrees within 0.04 %. If a result hangs on less than 2 mN/m, run the liquid
both ways (`--mts off`) or compare its density.

## Not available yet

- NMR shieldings (Psi4 has none; planned through PySCF).
- Orbital isosurfaces (cubes of selected MOs) and local ionization potential maps.
- CREST on native Windows without WSL.
