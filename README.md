# QuantaBench

**An open, GPU-aware molecular modeling workbench.** Type a name or a SMILES, or load a list of thousands of compounds, and get
conformers, charge states, energies, spectra and descriptors; then partition coefficients, pKa values, bond strengths and binding
energies; then the density, the viscosity and the surface tension of the liquid from molecular dynamics. One desktop app and one
command line, on open engines, with every number traceable to its method and, where somebody measured it, to the measured value.

![The Calculate workspace: molecules, the pipeline and a fluorotelomer alcohol in the 2D and 3D views](src/quantabench/user_guide/img/calculate.png)

> **Status: pre-1.0.** The last release is 0.5.0; `main` moves ahead of it and is what the installers follow. It runs on Windows 11, Linux and
> macOS (Apple Silicon), the test suite runs on all three, and the GPU paths are in daily use on an AMD Radeon and on Apple GPUs. What comes
> next: [docs/ROADMAP.md](docs/ROADMAP.md). Why it exists: [docs/VISION.md](docs/VISION.md).

It grew out of work on PFAS, so fluorinated molecules, their acids and their ions get particular care: charge states, force fields and
the tests of every recipe. Nothing in it is limited to them.

## What it does

| | |
|---|---|
| **Molecules in** | names, CAS numbers, SMILES, InChI, InChIKeys; SDF, MOL2, PDB, XYZ, ChemDraw, CIF, Gaussian and ORCA files; CSV and Excel lists; paste and drag and drop; a sketcher and a 3D builder |
| **Structure and conformers** | charge state at a pH, salts and hydrates, RDKit or CREST conformers, refinement with AIMNet2, GFN2-xTB, g-xTB ranking, PM7 or a density functional; Boltzmann weights; frequencies, infrared spectra and thermochemistry; electrostatic potential surfaces |
| **Properties of a molecule** | free energy of solvation, log Kaw, log Kow and log D; pKa of every acid and basic group; the strength of every bond; binding to a functional group or a host molecule |
| **Properties of a liquid** (molecular dynamics) | density, heat of vaporization, expansion and compressibility; viscosity and self-diffusion; surface tension; the interfacial tension with water; a surfactant film on water and its surface pressure; the adsorption of one molecule to the surface of water; the liquid's structure; the free energy of a molecule in it |
| **Measured values beside them** | NIST's ThermoML archive, Sander's Henry's law constants, IUPAC's pKa tables (not for commercial use), PubChem's experimental records and handbook values, each with its source |
| **Tables and models** | descriptors for a whole list, formula columns, plots, cross-validated property models, export to CSV and Excel |
| **Many jobs, several computers** | a queue, resumable batches, workers on other computers through a synced folder, live progress and results |
| **Assistants** | `quantabench-cli mcp` lets Claude and other assistants read results and start runs (Model Context Protocol) |

**Not sure where to start?** Tools > Find a property... (Ctrl+Shift+F), or `quantabench-cli find "heat of vaporization"`, lists the ways to get a
property with how good each one is and how long it takes, and opens the right place.

![Find a property: the three ways to a liquid's density](src/quantabench/user_guide/img/finder.png)

## Quick start

One script per OS installs everything (Python 3.12 and git are the only prerequisites). It is safe to
rerun, and `--dry-run` / `-DryRun` shows the steps first. Details and options:
[docs/INSTALL.md](docs/INSTALL.md).

```bash
# macOS (Apple Silicon)
mkdir -p ~/GitHub\ Projects && cd ~/GitHub\ Projects && git clone https://github.com/brandonbtm29/QuantaBench.git && cd QuantaBench && bash scripts/install_macos.sh --with-engines --settings-dir ~/SyncThing/QuantaBench/Settings

# Linux / WSL2
mkdir -p ~/GitHub\ Projects && cd ~/GitHub\ Projects && git clone https://github.com/brandonbtm29/QuantaBench.git && cd QuantaBench && bash scripts/install_linux.sh --with-engines --settings-dir ~/SyncThing/QuantaBench/Settings
```

```powershell
# Windows 11 (PowerShell, in an existing checkout)
cd "$HOME\GitHub Projects\QuantaBench"; git pull; powershell -ExecutionPolicy Bypass -File scripts\install_windows.ps1 -WithEngines -SettingsDir "$HOME\SyncThing\QuantaBench\Settings"
```

Each script installs PyTorch first (Windows and Linux default to the CPU build; `--gpu` / `-Gpu` picks
another), then `pip install -e ".[all,dev]"`. With `--with-engines` it also sets up xtb, CREST, MOPAC and
Psi4 in conda environments. It ends with `quantabench-cli doctor`. Start the app from the Start Menu,
`~/Applications/QuantaBench.app` or the application menu; none of them opens a terminal window, and each has the
QuantaBench icon (`quantabench-cli shortcuts` makes them for an existing checkout). To update, use Help > Check for
updates... or `quantabench-cli update`: it shows what is new from the CHANGELOG, pulls (fast-forward only),
installs changed dependencies and offers to restart the app and this computer's worker.

```bash
quantabench                       # the desktop app (from an activated .venv)
quantabench-cli doctor --bench    # what hardware and engines QuantaBench sees, and how fast they are
```

A few commands, on a small fluorotelomer alcohol and some acids:

```bash
# conformers, charges, dipole, descriptors of one molecule; then a whole list on the GPU, resumable
quantabench-cli build "OCCC(F)(F)C(F)(F)F ftoh"
quantabench-cli build --file cohort.csv --id-col DTXSID --gpu on --threads 12
quantabench-cli build --resume "<run folder>"

# properties of a molecule, with the measured value beside the computed one
quantabench-cli pka "OC(=O)C(F)(F)C(F)(F)C(F)(F)F" --measured
quantabench-cli partition "OCCC(F)(F)C(F)(F)F" --measured
quantabench-cli measured perfluorohexane

# pKa and partition coefficients as columns for every molecule of a run
quantabench-cli columns "<run folder>" --add pka,partition

# a liquid from molecular dynamics: set up a folder, run it, read the report
quantabench-cli md bulk-liquid --smiles "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name C6F14 -o c6f14
quantabench-cli md run c6f14
quantabench-cli md bulk-properties c6f14
```

## Reading on

- **User guide:** Help > User guide... in the app, `quantabench-cli guide`, or the files in
  [src/quantabench/user_guide](src/quantabench/user_guide). Its chapter
  ["How do I calculate ...?"](src/quantabench/user_guide/25-how-do-i-calculate.md) has a recipe for every property: the button, the command,
  the column the number lands in and what to watch out for.
- **Methods guide:** Help > Methods guide... (F1) or [docs/METHODS.md](docs/METHODS.md): what each engine, functional, basis set, solvent
  model and force field is good and bad at, and what it costs. [docs/CHOOSING_METHODS.md](docs/CHOOSING_METHODS.md): how the app picks for a batch.
- **How good are the numbers?** Each recipe has a page with its tests: [conformers and energies](docs/VALIDATION.md),
  [partition coefficients](docs/PARTITION.md), [pKa](docs/PKA.md), [bond strengths](docs/BOND_STRENGTHS.md), [binding](docs/BINDING.md),
  [surface tension](docs/SURFACE_TENSION.md), [force fields](docs/FORCEFIELDS.md), [solvation in a liquid](docs/SOLVATION_MD.md),
  [adsorption to the surface of water](docs/WATER_SURFACE.md).
- **Setup:** [installing](docs/INSTALL.md), [engines](docs/ENGINES.md), [platforms](docs/PLATFORMS.md), [several computers](docs/WORKERS.md),
  [keys and mouse](docs/CONTROLS.md) (with keymaps modelled on Avogadro 2, VMD and Spartan).

## Engines

| Engine | Package or program | GPU | Used for |
|---|---|---|---|
| MMFF94s, UFF | RDKit | no | first conformers, always there |
| AIMNet2 | aimnet, or a port without NVIDIA Warp | NVIDIA, AMD, Apple | conformers and energies of molecules with H, B, C, N, O, F, Si, P, S, Cl, As, Se, Br, I |
| GFN2-xTB, GFN1-xTB, GFN-FF | tblite, dxtb, the xtb program | dxtb | geometries, charges, frequencies, implicit solvents |
| g-xTB | its own build of xtb | no | conformer ranking, bond strengths, binding |
| CPCM-X | the xtb program | no | solvation and partition coefficients |
| PM7, PM6 | MOPAC | no | heats of formation, COSMO |
| CREST | crest | no | conformers of flexible molecules (through WSL on Windows) |
| Density functionals, Hartree-Fock | Psi4 | no | single points, optimizations, surfaces, bond strengths |
| OPLS-AA with published fluorinated groups, GAFF2, OpenFF Sage | OpenMM or LAMMPS | NVIDIA, AMD, Apple | molecular dynamics of liquids and surfaces |

The external programs are optional and install with conda from [`envs/`](envs). Without any of them the app still builds conformers, refines them and
computes descriptors.

## Good to know

- **Several computers.** Settings and run folders can lie in a synced folder; each run folder is written by one computer. Point every computer at the
  same settings with `quantabench-cli settings --set-dir "~/SyncThing/QuantaBench/Settings"`, or Settings > Folders. SQLite's transient files should stay
  out of the sync ([files and formats](src/quantabench/user_guide/70-files-and-formats.md)).
- **Updating.** Help > Check for updates... or `quantabench-cli update` shows what is new, pulls and installs. To stay on a release, check out its tag
  (`git checkout v0.5.0`) and run the install command again; updates then wait until you are back on `main`. Computers that share work need the same
  version. Installers without git are planned ([docs/DISTRIBUTION.md](docs/DISTRIBUTION.md)).
- **What changed:** [CHANGELOG.md](CHANGELOG.md).

## Built on

[RDKit](https://www.rdkit.org) · [ASE](https://wiki.fysik.dtu.dk/ase/) · [PyTorch](https://pytorch.org) ·
[dxtb](https://github.com/grimme-lab/dxtb) · [AIMNet2](https://github.com/isayevlab/aimnetcentral) ·
[xtb](https://github.com/grimme-lab/xtb) · [CREST](https://github.com/crest-lab/crest) · [tblite](https://github.com/tblite/tblite) ·
[MOPAC](https://github.com/openmopac/mopac) · [Psi4](https://psicode.org) · [OpenMM](https://openmm.org) · [cclib](https://cclib.github.io) · [pyqtgraph](https://www.pyqtgraph.org) ·
[PySide6](https://doc.qt.io/qtforpython-6/) · [PyVista](https://pyvista.org) · optional [OVITO](https://www.ovito.org),
[LAMMPS](https://www.lammps.org) and [Schrödinger's Sketcher](https://github.com/schrodinger/sketcher)

Please cite the methods and programs behind a result when you publish it. A finished MD run writes its own methods paragraph with the references
(`quantabench-cli md write-up`), and every entry of the methods guide names its papers.

## License

MIT. See [LICENSE](LICENSE). Model weights downloaded at run time carry their own licenses. The files in
[tests/data/ligpargen](tests/data/ligpargen/README.md) are LigParGen's output, included with the authors' permission: LigParGen's terms apply to them, not this license.

Third-party code downloaded at run time keeps its own license too: the optional Sketch dock's editor,
Schrödinger's Sketcher, is BSD-3-Clause ("Copyright (c) 2024, Schrodinger, LLC"; copy in
[src/quantabench/licenses](src/quantabench/licenses/schrodinger-sketcher-LICENSE.txt), and written next to the
downloaded files). Its download also holds Qt for WebAssembly files under Qt's licenses and RDKit (BSD-3).
