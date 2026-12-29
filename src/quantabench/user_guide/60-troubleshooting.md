---
title: Troubleshooting
order: 60
keywords: doctor, error, log, crash, GPU, CREST, WSL, Psi4, xtb, tblite, LAMMPS, OpenMM, slow, memory
---

# Troubleshooting

When something does not work, start with `quantabench-cli doctor`. It shows what QuantaBench finds on this
computer, and most problems below show up there first. This chapter covers:

- `quantabench-cli doctor`: what it checks and how to read it;
- where the logs and run folders are, and what to send when you report a problem;
- problems by symptom, each with its cause and fix:
  - QuantaBench does not start, or a library fails to load;
  - an engine or program is "not found", or its version is rejected;
  - CREST through WSL on Windows;
  - the Psi4 (QM) environment;
  - tblite and dxtb's GFN2 on Windows;
  - a solvent run that ran in the gas phase;
  - the GPU is not used;
  - MD runs: a failed segment, a run that blew up, the σ check;
  - the memory guard and lanes;
  - a job that will not cancel, a paused machine;
  - slow runs;
  - the 3D view (remote desktop, no OpenGL);
  - updates;
  - messages you can ignore.

## Start here: `quantabench-cli doctor`

Run it in a terminal, from the QuantaBench folder:

```powershell
.venv\Scripts\quantabench-cli doctor          # Windows
```

```bash
.venv/bin/quantabench-cli doctor              # macOS, Linux
```

It only looks: it changes no settings and starts no run. It takes a few seconds to a minute: it asks each program
for its version (the answers are cached until the program changes), and on Windows it starts WSL to ask CREST.

- `doctor --json` prints the same report as one JSON document, for a script or a bug report.
- `doctor --bench` also times matrix products and every engine on the CPU and the GPU, and saves the result to this
  computer's machine profile. It takes several minutes and uses the GPU: don't run it while an MD run or a batch is
  using the machine.

The exit code is 1 when one of the core or installed optional libraries fails to import (the Libraries section),
else 0.

### What it checks

| Section | What it tells you |
|---|---|
| OS, CPU, PyTorch, GPU | the Python version, cores and RAM, the installed PyTorch and its backend (`cpu`, `cuda`, `rocm`, `mps`), and each GPU PyTorch can see |
| GPU use | what GPU each engine can use: ML potentials (this environment's PyTorch, and which launcher has a GPU build), OpenMM (the GPU, its platform and FP64) and LAMMPS (the GPU package and its precision, as `machines --bench md` recorded it) |
| Libraries | that RDKit, ASE, Qt, VTK (and PyTorch, dxtb, AIMNet2 when installed) import. A failure prints the error and, for blocked or missing DLLs, a hint |
| Engines | every built-in method and plugin: `OK`, or why it is not available (with the install line) |
| GPU engines | for each GPU: which AIMNet2 path it gets, and where dxtb runs |
| External programs | xtb, CREST, g-xTB, MOPAC, Psi4, Open Babel, Packmol, AmberTools, LAMMPS, LigParGen: the version, the path and where it was found (`settings (this machine)`, `settings`, `environment variable`, `PATH`, `this environment`, `its app's folder`, `conda env <name>`), or the install hint |
| psi4 Python | the Python that runs the QM stage, and under it its environment: whether qcelemental can convert units with the installed pint (`Psi4 units`), and whether the -D3 and -D4 dispersion modules load (`Psi4 -D3`, `Psi4 -D4`). See [The Psi4 (QM) environment](#the-psi4-qm-environment) |
| OpenMM (MD engine) | the OpenMM environment, each platform (CUDA, HIP, OpenCL, CPU, Reference) with the precisions it allows and whether FP64 was verified, and which one MD runs use |
| MD engine for new folders | LAMMPS or OpenMM, and why |
| Optional | which optional packages are installed |
| Sketch dock | whether the 2D editor's files and Qt WebEngine are installed |
| Settings, Logs, Machine | the settings file in use, the app's log folder on this computer (the job log `jobs.log`: [Logs](#logs-run-folders-and-what-to-send)), and this computer's name in the machine registry |
| Run priority | this computer's run priority and free threads, and what they mean here |
| Sensors | which live readings (load, clocks, temperatures, power) are available, and how to enable a missing one |
| note: | what is worth fixing first: no PyTorch, a CPU-only PyTorch (and which launcher has the GPU build), no GPU found, WSL2 without a GPU |

### How to read it

- `OK` works.
- `--` is not available. The rest of the line says why, usually with the command that installs it.
- `!!` is a problem to act on: a plugin that failed to load, a CREST build known to be broken (conda-forge's macOS
  build), a g-xTB that is not the pinned build, a Psi4 environment whose pint breaks qcelemental.

An excerpt from a Windows PC (user names in paths replaced by `<you>`):

```
QuantaBench 0.3.0
  OS            Windows 11, Python 3.12.10
  CPU           AMD Ryzen 9 7900X 12-Core Processor, 12 cores / 24 threads, 31 GB RAM
  PyTorch       2.15.0 (backend: cpu)
  Libraries
    OK  RDKit
    OK  ASE
    OK  Qt (PySide6)
    OK  VTK rendering
    OK  PyTorch
    OK  dxtb
    OK  AIMNet2
  Engines
    OK  MMFF94s (force field)
    OK  GFN1-xTB (dxtb)
    OK  GFN2-xTB (dxtb + libcint)
    OK  AIMNet2 (ML, wB97M-D3)
    OK  GFN2-xTB (tblite)
    OK  GFN2-xTB (xtb program)
    OK  PM7 (MOPAC)
  External programs
    OK  xtb 6.7.1                      C:\Users\<you>\miniforge3\envs\qb-tools\Library\bin\xtb.exe (conda env qb-tools)
    OK  crest 3.0.2                    wsl:/home/<you>/micromamba/envs/qb-tools/bin/crest (settings (this machine))
    OK  mopac 23.2.5                   C:\Users\<you>\miniforge3\envs\qb-tools\Library\bin\mopac.exe (conda env qb-tools)
    OK  psi4 1.9.1                     C:\Users\<you>\miniforge3\envs\qb-psi4\Scripts\psi4.exe (conda env qb-psi4)
    --  obabel                         not found: conda install -c conda-forge openbabel (GPL-2.0: QuantaBench runs it as a separate program)
    --  packmol                        not found: conda install -c conda-forge packmol (or a build from https://github.com/m3g/packmol)
    OK  lammps 4 Jul 2026              C:\Users\<you>\AppData\Local\LAMMPS\bin\lmp.exe (PATH)
    OK  psi4 Python                    C:\Users\<you>\miniforge3\envs\qb-psi4\python.exe
    OK  Psi4 units (qcelemental)       qcelemental 0.51.4, pint 0.24.4
    OK  Psi4 -D3 (dftd3)               dftd3 1.6.0
    OK  Psi4 -D4 (dftd4)               dftd4 4.2.0
  Run priority  priority background (set for this machine); free threads 9 (set for this machine): ...
```

Here Open Babel and Packmol are missing. That is fine unless you need them: Open Babel only for file formats
QuantaBench does not read itself, Packmol only to pack liquid boxes (without it a lattice start is used).

## Logs, run folders, and what to send

Every run leaves files you can read afterwards:

| What | Where |
|---|---|
| A batch (`build` with several molecules, or `--run-dir`) | its run folder: `summary.csv` (one row per molecule, with `status`, `error` and the notes), `descriptors.csv`, `jobs.sqlite` (the job table that lets `--resume` continue), one folder per molecule. `quantabench-cli status RUN_DIR` lists what failed and why |
| A job the app ran in its window | the **Jobs** dock: select the job to see its log (the last 2,000 lines). Every line also goes to `jobs.log` in the app's log folder, with the time and the job's number and name, and stays there after the window closes: `%LOCALAPPDATA%\QuantaBench\Logs` on Windows, `~/Library/Logs/QuantaBench` on macOS, `~/.local/state/QuantaBench/log` on Linux (`quantabench-cli doctor` prints it on its `Logs` line). The file rotates at 5 MB (`jobs.log.1` to `.3` are the older ones) |
| A job on a worker | `worker.log` in that job's run folder |
| An external program (xtb, CREST, MOPAC, Psi4, g-xTB) | its job folder in the scratch folder (Settings > Engines > Scratch folder; default `%TEMP%\QuantaBench` on Windows, `/tmp/QuantaBench` elsewhere). A failed job keeps its inputs and logs there for 3 days, and the error message gives the folder. `quantabench-cli scratch` lists the folder |
| An MD run folder | `supervisor.log` (what the supervisor did), the engine's logs (`log.bulk`, `log.slab`, then `log.slab.seg2`, ... per segment), each segment's screen output (`screen.slab.seg2.txt`), `run.json` (every segment: machine, engine build, variant, threads, exit, error) and `progress.json`. `quantabench-cli md status DIR` sums them up |
| An error in the app | a window that says what went wrong, with **Show Details...** for the Python traceback and **Copy details**. Every such error also goes to `errors.log` in the app's log folder (the row above), with the time; the window does not come back for the same error within a minute. The Start Menu shortcut and `QuantaBench.bat` start the app without a console, so to see what it prints, start it from a terminal in the QuantaBench folder: `.venv\Scripts\python -m quantabench` (macOS, Linux: `.venv/bin/python -m quantabench`) |

The error window looks like this. Its first line is what to read; **Copy details** puts the whole traceback on the
clipboard for a report:

![The window an error in the app gets](img/error-box.png)

To keep everything an external program wrote, tick Settings > Engines > **Keep job folders** and run the molecule
again. This also turns the scratch clean-up off, so untick it afterwards.

**When you report a problem**, send:

1. what you did: the command line, or the menu and the options you chose;
2. the error message, in full (**Copy details** in the error window, `errors.log`, or the end of the log);
3. the output of `quantabench-cli doctor`;
4. the version: `quantabench-cli --version`, and for a checkout `git rev-parse --short HEAD`;
5. the log that belongs to it (table above): the failed molecule's line from `summary.csv`, the job folder's log, or
   for MD `quantabench-cli md status DIR --json` and the failing segment's log.

Report it as a GitHub issue: [github.com/brandonbtm29/QuantaBench/issues](https://github.com/brandonbtm29/QuantaBench/issues). QuantaBench's repository is
public, so before you post logs there, replace your user name, computer names and private paths, and leave out
data you cannot share.

**Going deeper.** These chapters cover what you see; the documents in the repository explain how it works:
[docs/INSTALL.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/INSTALL.md) (installing and repairing),
[docs/PLATFORMS.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/PLATFORMS.md) (what runs on which computer),
[docs/ENGINES.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/ENGINES.md) (the engines, MD runs and the blow-up guard),
[docs/SURFACE_TENSION.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/SURFACE_TENSION.md) (σ from MD and its checks) and
[docs/WORKERS.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/WORKERS.md) (workers and the grid).

## QuantaBench does not start, or a library fails to load

**"A required library failed to load" at start, or `-- RDKit ... DLL load failed` in `doctor`.**

- `An Application Control policy has blocked this file` (Windows): Windows 11's Smart App Control blocks new,
  unsigned DLLs of scientific packages. Turn it off (Windows Security > App & browser control > Smart App Control
  settings > Off), or install an older release Microsoft already knows (for example `pip install "rdkit==2026.3.6"`).
  On a PC your organization manages, ask IT to allow the Python environment.
- Another `DLL load failed`: install the latest Microsoft Visual C++ Redistributable (x64) and reinstall the package.

**The app closes at start in `initializeGL` (Windows, AMD).** pyvistaqt 0.13 crashes with the AMD driver, so
QuantaBench pins it below 0.13. If you upgraded it by hand: `pip install "pyvistaqt==0.12.0"`.

**Linux: Qt cannot start.** On Debian and Ubuntu the app needs `libxcb-cursor0` (`sudo apt install
libxcb-cursor0`).

To repair an install, run the install script again: it skips what is done and redoes the rest
([Getting started](10-getting-started.md)).

## An engine or program is "not found", or its version is rejected

QuantaBench looks for a program in this order:

1. this computer's path in Settings > Engines (shown as `settings (this machine)`), else the shared path
   (`settings`);
2. the environment variable `QUANTABENCH_<NAME>` (`QUANTABENCH_XTB`, `QUANTABENCH_CREST`, `QUANTABENCH_MOPAC`,
   `QUANTABENCH_PSI4_PYTHON`, ...);
3. PATH, then the Python environment QuantaBench runs in, then LigParGen's own app;
4. conda and mamba environments in the usual places (`~/miniforge3/envs/*`, `~/micromamba`, ...). When several have
   the program, the newest version wins.

**"xtb not found (...)", "MOPAC not found: ...", "Psi4 not found ...".** Install the program as the hint says, or
let the installer do it (`install_windows.ps1 -WithEngines`, `install_macos.sh --with-engines`,
`install_linux.sh --with-engines`, which create the `qb-tools` and `qb-psi4` conda environments). If it is installed
somewhere else, set its path: Settings > Engines, or

```powershell
quantabench-cli settings --engine-path xtb=C:\path\to\xtb.exe
```

`--engine-path` takes `xtb`, `crest`, `gxtb`, `mopac`, `psi4`, `obabel`, `packmol`, `antechamber`, `lammps`,
`ligpargen`, `psi4_python` and `openmm_python`. It sets the path for this computer only, because the settings file
is shared between computers; `NAME=` (empty) goes back to finding it automatically. Settings > Engines > **Detect
now** looks again after you install something; the command line looks every time.

**A path you set is ignored.** A path that does not exist on this computer is skipped and the search goes on. The
`doctor` line then says so in brackets after the source, for example `(settings (this machine): ... not found)`.
A `wsl:` path only works on Windows. A path in the shared settings may be another computer's: set this computer's
own.

**"xtb 6.4.1 at ... is too old: QuantaBench needs xtb >= 6.5".** Install xtb 6.7.1 (`conda install -c conda-forge
"xtb>=6.7.1"`, or `envs/tools-windows.yml` on Windows).

**"could not read the version of ... (MOPAC >= 22 prints it with --version)".** MOPAC2016 and older are not
supported. Install the open-source MOPAC 22 or newer.

**A program shows no version.** The version probe runs each program once with `--version` (`lmp -h` for LAMMPS)
and caches the answer by the program's path, size and modification time. A probe that does not answer in time
gives no version. The app builds its window without waiting for probes and fills the versions in shortly after;
until then a program with no known version is not ruled out.

## CREST through WSL on Windows

CREST has no Windows build, so on Windows it runs inside WSL2.

**Setup.** Install CREST and xtb in one conda environment inside WSL (`envs/tools.yml`), then give this computer
the full path:

```powershell
quantabench-cli settings --engine-path crest=wsl:/home/<you>/miniforge3/envs/qb-tools/bin/crest
```

The full path is needed because WSL starts CREST without conda's PATH. `doctor` should then show
`OK  crest 3.0.2  wsl:/home/... (settings (this machine))`. `--crest-method gfn2//gfnff` also needs an `xtb` on
the PATH that WSL's default shell has.

**"CREST conformer search failed (...); used RDKit ETKDGv3 + MMFF94s instead".** CREST crashed, stopped with
"Initial geometry optimization failed!", or optimized none of its structures. By default the molecule is built
with RDKit's conformers and flagged: the note gives CREST's reason and the kept job folder, `summary.csv` has
`conformer_search` = `rdkit` and the reason in `conformer_fallback`, and `quantabench-cli status RUN_DIR` lists
these molecules. To have them fail instead, so `--retry-failed` redoes them once CREST works, use
`--crest-fallback fail` (in the app: untick "If CREST fails, use RDKit's conformers").

**"time limit (1800 s) in ...".** A large flexible molecule can take longer than the default 30 minutes per
molecule. Raise the limit for CREST runs (`--molecule-timeout 10800`, or 0 for none), then redo them with
`build --resume RUN_DIR --retry-failed`.

**Where CREST runs, and its files.** Each CREST job runs in a folder inside WSL, not in the Windows job folder:
`/dev/shm/quantabench/<job>` (memory) when WSL has enough free memory, else `~/.cache/quantabench/scratch/<job>` on
WSL's disk. A note on each molecule says which. CREST's own output goes to `crest.out` in that folder; the Windows
job folder's `crest.log` gets a shortened copy (the first 200 and last 2,000 lines, repeated lines collapsed) when
CREST ends. After a failure the small files of the WSL folder come back next to `crest.log`; the folder inside WSL
is then removed. To keep everything, use **Keep job folders** (above).

- Settings > Engines > **CREST scratch through WSL** (`quantabench-cli settings --crest-wsl-scratch
  auto|shm|disk|off`) chooses memory, WSL's disk, or the old way (`off`: the Windows job folder through `/mnt/c`,
  which is much slower and writes a lot to the Windows disk).
- When no folder can be made inside WSL, the job runs in the Windows folder, with a warning and a note.
- Folders left by a killed run are removed by the next CREST job and by `quantabench-cli scratch --clean`, which on
  Windows also lists and cleans the folders inside WSL. WSL empties `/dev/shm` when it shuts down.

**WSL runs out of memory, or takes too much.** WSL's virtual machine gets half the PC's memory by default, and
CREST's `/dev/shm` folders count against it. To cap it, write `%UserProfile%\.wslconfig` with a `[wsl2]` section and
`memory=12GB` (and `swap=4GB`). It takes effect after `wsl --shutdown`, which stops everything running in WSL and
Docker: wait until no CREST job runs.

**The PC is slow while CREST runs.** Windows sees WSL as one process (`vmmem`), and QuantaBench cannot lower its
priority from Windows; inside WSL the run is lowered. So CREST competes with your programs at normal priority. Leave
more threads free, or use the `background` priority, which leaves at least a quarter of the threads free (see Slow
runs, below).

**A log full of "OpenBLAS Warning : Detect OpenMP Loop".** QuantaBench gives CREST one BLAS thread
(`OPENBLAS_NUM_THREADS=1`), which stops this. If you run CREST yourself, set the same.

**macOS: CREST fails on every molecule of 19 atoms or more.** conda-forge's macOS CREST 3.0.2 links Apple's
Accelerate and its optimizer breaks; `doctor` flags it with `!!`. `install_macos.sh --with-engines` downloads a
working build and sets it as the Mac's path.

## The Psi4 (QM) environment

Psi4 runs in its own conda environment, `qb-psi4`, made from `envs/psi4.yml`. That file pins what Psi4 1.9.1 needs.
Most Psi4 problems come from an environment made another way.

**"Psi4 not found: ..., then set its Python in Settings > Engines (psi4_python)".** `doctor`'s `psi4 Python` line
shows `no interpreter that can import psi4`. Create the environment (`conda env create -f envs/psi4.yml`, or the
installer's engines option), or point QuantaBench at its Python:
`quantabench-cli settings --engine-path psi4_python=C:\Users\<you>\miniforge3\envs\qb-psi4\python.exe`.

**`QM: pint ... is incompatible with qcelemental ...` in the run's log.** pint 0.25 and newer break qcelemental
0.30, and every optimization would fail. QuantaBench patches it for the run and warns; fix the environment with
`conda install "pint<0.25"` in `qb-psi4`. `doctor` shows it before a run: its `Psi4 units (qcelemental)` line is
`!!` with the same message.

**A `-d3bj` or `-d4` method fails with "(the -D3 dispersion correction needs simple-dftd3: conda install -c
conda-forge dftd3-python ...)"** (or the same for `dftd4-python`). Install it in the Psi4 environment.
`envs/psi4.yml` includes both. `doctor`'s `Psi4 -D3 (dftd3)` and `Psi4 -D4 (dftd4)` lines show `--` with this message
when the module is missing, and the error in brackets when it is there but does not load.

**Psi4 crashes in its first SCF, or `import psi4` fails.** libint 2.13 makes Psi4 1.9.1 crash, and libxc 7 dropped
functionals Psi4 1.9.1 needs at import. The environment file pins `libint=2.9` and `libxc-c<7`: update the
environment from it (`conda env update -f envs/psi4.yml`).

**The QM stage is very slow, or hits the time limit.** Look for `DF-SCF kept its integrals on disk` in the log. The
density-fitting integrals did not fit the memory of the Psi4 job and went to disk, which is many times slower. Give
the QM stage more memory (`--qm-memory GB`, or Settings > Engines > QM memory; default 4 GB). Rough sizes with
6-31G*: under 20 heavy atoms below 1 GB, about 35 heavy atoms 4-5 GB, about 60 heavy atoms 12-20 GB. Run large
molecules separately, with more memory and fewer lanes.

**`PCMSolver has no parameters for ...: QM in the gas phase`.** PCMSolver has no DMF, n-hexane, diethyl ether,
octanol or ethyl acetate. Psi4's PCM also has no analytic gradients, so QM optimizations and frequencies run in the
gas phase; energies and properties are PCM single points. The notes say so.

## tblite and dxtb's GFN2 on Windows

**`-- GFN2-xTB (tblite)  pip install tblite --only-binary tblite --find-links ...`.** PyPI has no Windows build of
tblite. The Windows installer adds builds from QuantaBench's fork; to add them by hand, run the line `doctor` prints
with the environment's pip. conda-forge's `tblite-python` works only when QuantaBench itself runs in that conda
environment, and its Windows build has no CPCM.

**`GFN2 needs dxtb's libcint backend: ...`.** dxtb's GFN2-xTB, the xTB polarizability and IR intensities need the
dxtb fork with tad-libcint 0.4 on Windows and macOS. The installers add it; by hand, use the install line `doctor`
prints. Without it GFN1-xTB still works, and GFN2-xTB is available through tblite and the xtb program.

**macOS: tblite unavailable, "tblite and PyTorch each bundle libomp.dylib".** A process that loads both copies
aborts (`OMP: Error #15`). Rerun `scripts/install_macos.sh`, or run the two commands `doctor` prints.

## A solvent run that ran in the gas phase

Not every engine has a solvent model for every solvent. Such a step runs in the gas phase and says so: a note
`<engine> has no implicit solvent model for <solvent>: gas phase`, and `phase_notes` in `summary.csv` lists each
step's model, for example `refine: ALPB(water); ...`. dxtb, AIMNet2 and MMFF have no solvent model. For a solvent
refinement, use `tblite-gfn2`, `xtb-gfn2` or MOPAC.

## The GPU is not used

**Settings or the status bar say "ML potentials on the CPU" although MD runs on the GPU.** That is right: each engine
reaches the GPU its own way, and the labels say so per engine (Settings > Compute > GPU, the status bar's tooltip,
`doctor`'s "GPU use" lines). The MD engines run in their own processes and use the GPU whichever launcher started
QuantaBench. ML potentials and dxtb use the PyTorch of the launcher's environment, or the GPU environment's through a
helper (Settings > Compute > GPU environment: Auto); the "ML potentials (PyTorch)" line says which, and names the GPU
environment when it is off. An MD line that says "not checked yet" needs `quantabench-cli
machines --refresh` (OpenMM) or `machines --bench md` (LAMMPS) once on that computer, outside an MD run.

**`doctor` says `PyTorch ... (backend: cpu)`, and a note says it is a CPU-only build.** On Windows this is
intentional in the normal environment, `.venv`: PyPI's CPU PyTorch is much faster for CPU work (MMFF, dxtb, xtb)
than AMD's ROCm build, whose CPU math library is slow. GPU work runs in the GPU environment, `.venv-rocm`, which has
no launcher of its own: QuantaBench sends its ML stages there by itself, in a helper process (Settings > Compute >
GPU environment: Auto), and the note says so when it is installed:

- install it with `scripts\install_windows.ps1 -Gpu rocm`;
- `doctor` (from "QuantaBench") has a "GPU env" line that starts the helper for a moment and names your Radeon;
- `.venv-rocm\Scripts\quantabench-cli doctor` should list your Radeon under GPU 0, via ROCM.

Start the normal "QuantaBench" for everything; the "QuantaBench (AMD GPU)" Start Menu entry of earlier versions is
gone (`quantabench-cli shortcuts` removes it). On Linux and NVIDIA,
install the PyTorch build for your GPU first ([Getting started](10-getting-started.md)); on a Mac, PyPI's PyTorch
uses the Apple GPU (`mps`).

**A note `PyTorch found no GPU`.** Check the GPU driver (on Windows, AMD Software: Adrenalin Edition 26.2.2 or
newer). Under WSL2, GPU pass-through on consumer Radeons has been unreliable: use native Windows for GPU work.

**The GPU is there, but a build runs on the CPU.** Only some engines use the GPU:

- **AIMNet2** runs on GPUs. On AMD and Apple GPUs it uses QuantaBench's own path instead of NVIDIA Warp; `doctor`'s
  GPU engines section shows which path each device gets.
- **dxtb (GFN1/GFN2-xTB)** stays on the CPU by default, because it measured 5-8 times slower on the GPU. Settings >
  Compute > Expert > "dxtb on the GPU" uses the GPU anyway.
- **MMFF, tblite, the xtb program, MOPAC, CREST and Psi4** run on the CPU only.
- `--lanes auto` gives CPU lanes where the machine's benchmark says the CPU is faster (for AIMNet2 on Apple
  Silicon, for example).

`quantabench-cli jobs plan` compares CPU only, GPU only and both for a job from the machine's benchmarks and says
which is fastest and why ([Your computers](40-your-computers.md)).

**An MD run with LAMMPS runs on the CPU.** `md run --variant auto` takes LAMMPS's GPU package only when:

- the LAMMPS it finds has the GPU package. On Windows, that is the LAMMPS installer's `lmp.exe` (OpenCL); the PyPI
  wheel has no GPU package.
- the folder's dispersion has GPU styles. `ewald` has none: only cutoff variants run on LAMMPS's GPU.
- this machine's MD benchmark did not fail its CPU/GPU pressure check.

`supervisor.log` gives the reason in its `Run ...` line (`..., cpu (CPU: <why>), N threads, ...`). `--variant gpu`
stops with the reason instead.

**An MD run with OpenMM runs on the CPU, or stops with "gpu: OpenMM sees no usable GPU platform here".** Check the
`OpenMM (MD engine)` lines of `doctor`:

- `no Python with OpenMM`: create the environment (`conda env create -f envs/openmm.yml`), or set Settings >
  Engines > OpenMM Python.
- `OpenCL: not usable (...)`: OpenMM could not open the GPU; the message says why (usually the driver).
- `MD runs use CPU (...)`: there is no GPU platform. OpenMM's CPU platform is much slower than LAMMPS for these
  force fields: switch a folder that has not started with `md run DIR --engine lammps`.

**FP64: Radeon and NVIDIA vs Apple GPUs.** On a GPU platform, `doctor` says whether double precision (FP64) works:

- `FP64 verified: σ samples in double precision`: the dynamics run in mixed precision, and each surface-tension
  sample is taken again in double precision on the same GPU (every 40 fs). An AMD Radeon RX 9060 XT, for example,
  gets this by default.
- `no mixed or double: this GPU has no FP64, as Apple GPUs; σ samples at the run's precision`: Apple GPUs run in
  single precision. `md surface-tension` checks the samples against a double-precision rerun of the saved frames.
  `--sigma-precision double` is refused there.

## MD runs

`quantabench-cli md status DIR` shows a run's state, ns done, speed, ETA, alerts and every segment, with the error
of a failed one.

**"WARNING: the SMILES leaves 2 stereocentres open (C5, C13; in a ring: cis or trans)".** The SMILES does not say
which stereoisomer you mean, for example whether two groups on a ring are cis or trans. QuantaBench builds one isomer,
the same for every seed, names it in the warning and writes its SMILES into `liquid_setup.json`
(`start.stereo.built_smiles`). The isomers are different liquids. If you know which one you have, write it into the
SMILES with `@` and `@@` (copy the built one from the warning and change it). A commercial liquid may be a mixture of
isomers, which is not built. `--stereo error` stops instead of warning. When only mirror images are open the finding
is a note, because either hand is the same liquid here.

**`md liquid-slab --ff ligpargen-cm1a-lbcc` says "LigParGen not found".** This choice gives LigParGen's values for
comparison: OPLS-AA parameters and 1.14*CM1A-LBCC charges from your own copy of
LigParGen 3, the Jorgensen group's desktop app (https://jorgensenresearch.com/ligpargen/). After installing it,
QuantaBench finds its command inside the app on Windows and macOS, so nothing else is needed there;
`quantabench-cli doctor`, or *Detect now* in Settings > Engines, shows the version it found. On Linux, or if the app is somewhere else, either use the app's About > *Set
up the ligpargen command* or point QuantaBench at it in Settings > Engines or with `quantabench-cli settings --engine-path
ligpargen=/path/to/ligpargen`. A molecule LigParGen has typed before is kept in QuantaBench's cache (the
`QUANTABENCH_LIGPARGEN_CACHE` variable moves it, for example to a folder two computers share), so it types even where
LigParGen is not installed. Ions are refused: LigParGen's 1.14*CM1A-LBCC charges are for neutral molecules. The
values are not validated for fluorinated liquids, so compare a density or a heat of vaporization with a measured one
first (`md bulk-liquid`); the methods guide's [LigParGen entry](methods:ligpargen) says more and names the papers to cite.

**A segment failed.** The supervisor marks a segment failed when the engine's log has an `ERROR` or `QB_ERROR` line,
the engine exits with a non-zero code, or its input ends without the part's done tag. `supervisor.log` ends with
`Segment N (part) failed: <reason>; continue with: quantabench-cli md resume DIR` (a run that blew up says to start
it over instead: see "A run blew up" below). Fix the cause, then resume:

```powershell
quantabench-cli md resume DIR [--variant cpu] [--threads 6]
```

It continues from the furthest checkpoint this computer can use (a binary restart file written by the same LAMMPS
here, else the pause data file, which any LAMMPS reads; OpenMM's state files work on any computer), after cutting the
outputs back to that step. `--variant` can change the device for the next segment (a GPU segment can follow a CPU
one).

Causes seen so far:

- **`QB_ERROR: the pair style returned no energy; nonbonded forces are missing (GPU neighbor-list failure?)`.**
  LAMMPS's GPU package built empty neighbor lists. QuantaBench's GPU switches include `device_type generic`, which
  prevents this on OpenCL; if you run `lmp` yourself, use the commands in the folder's `README.txt`. Resume with
  `--variant cpu` to go on without the GPU.
- **`Out of range atoms - cannot compute PPPM`** in a steered pull on Windows with the PyPI LAMMPS wheel: some runs
  of identical inputs fail. Use the LAMMPS installer's `lmp.exe` (or WSL) for production pulls.
- **macOS: every LAMMPS run ends with exit code -15** after "OFI poll failed": the PyPI wheel's MPI. Point the Mac's
  LAMMPS path at a conda `lmp` (`quantabench-cli settings --engine-path lammps=...`).

**"a supervisor already runs it here (pid ...)".** Only one supervisor runs a folder. If its process is gone, the
lock is stale and the next `md run` or `md resume` takes it over. A lock from another computer counts while that
supervisor's heartbeat in `progress.json` is less than 5 minutes old. "this run was started before (...); continue it
with quantabench-cli md resume": use `md resume`, not `md run`, for a folder that has run.

**A run blew up.** Liquid-slab folders have a blow-up guard, on by default in both engines (LAMMPS and OpenMM).
Every thermo row (every 1,000 steps) must have its temperature within 0.5-2 times the thermostat's target (no lower
bound during the warm-up, when a minimized box takes up kinetic energy) and its potential energy within 100 kT per
atom of the row before (a jump; OpenMM checks it itself, and for LAMMPS the run supervisor checks it in the log as
LAMMPS writes it, since a LAMMPS input cannot keep the previous row). At the end of the bulk NPT the temperature must
be within 0.8-1.2 times the run's temperature and the density within 0.75-1.25 times the packing density, or no
`bulk_final.data` is written and the slab does not start; and before the slab starts the supervisor checks that the
mean density of the NPT's last tenth lies within 5 % of the NPT's own plateau (the median of its second half), or it
renames `bulk_final.data` to `bulk_final.rejected.data`. A trip stops the run with a `QB_ERROR` line, which `md
status` and `supervisor.log` show as the segment's error:

- OpenMM: `QB_ERROR: RunFailed: temperature ... K, outside 0.5-2 x the thermostat's ... K at step N: the run blew up
  (blow-up guard)` (or the potential-energy jump, or `the bulk's end: ...; not handed to the slab`);
- LAMMPS: `QB_ERROR: blow-up guard: T ... K against a thermostat target of ... K, pe ... kcal/mol at step N`, and
  `lmp` exits with code 3; or, from the supervisor, `QB_ERROR: blow-up guard: potential energy ... -> ... kcal/mol
  between steps N and M (more than 100 kT per atom) (the run supervisor, from the log)`, and LAMMPS is stopped;
- either engine: `QB_ERROR: blow-up guard: the bulk's end: its density over the NPT's last ... density blocks averaged
  ... g/cm3, ... x the NPT's own plateau ...; not handed to the slab (bulk_final.data renamed bulk_final.rejected.data)`.

The thresholds are options of `md liquid-slab`: `--guard-temperature LO HI` (0.5 2), `--guard-energy KT` (100),
`--guard-bulk-temperature LO HI` (0.8 1.2), `--guard-bulk-density LO HI` (0.75 1.25) and `--guard-bulk-plateau TOL`
(0.05); `--no-guard` turns the guard off. The folder records the setting (`liquid_setup.json`, `run.json`'s
`protocol.guard`, README.txt). LAMMPS folders written before the guard have none, and OpenMM ones get the defaults;
an OpenMM run also stops when its energy is no longer finite (`QB_ERROR: RunFailed: the energy is not finite at step
N (the run blew up)`), and a LAMMPS run when the supervisor reads a temperature or energy that is not finite. A run
you start with `lmp -in in.bulk` yourself has only the input's own checks (the temperature, and the bulk's end
against the packing density): the energy jump and the plateau are the supervisor's.

**Start a run that blew up over; don't resume it.** After a blow-up `supervisor.log` and `md status` say `the run blew
up: start it over from a new folder (quantabench-cli md liquid-slab ... -o NEWDIR), not with md resume, ...`: `md
resume` continues from the last checkpoint, and that can already hold the blow-up (in the run that prompted the
guard, every checkpoint after the blow-up did), so `md resume` refuses such a run, and the Jobs dock's Resume asks
first; `md resume --after-blowup` (Resume anyway) continues it all the same. Write the folder again
(`md liquid-slab ... -o NEWDIR`), after looking for the cause (the thermo rows in the log, the force field, the
time step). Watch `md status` for `alert:
temperature off target: ...` (shown in the NPT and production stages), and `alert: the log has not grown for N min
while LAMMPS runs` for a run that hangs; pause such a run (`md pause DIR --now`) and look at the thermo rows in its
log.

**Pause and stop.** `md pause DIR` stops at the next pause point (every 10 ps of simulated time with the defaults)
and writes a checkpoint. `md pause DIR --now` gives the run 30 s to reach one, then stops the engine; the next
segment starts from the newest periodic restart file. Folders written before MD runs became jobs have no pause
points: only `--now` stops them.

**The σ line and the checks in `md surface-tension`.** For an OpenMM run the report's σ is the mean of the run's
own on-the-fly samples with its statistical error, in the form `σ = <mean> ± <error> mN/m (stat; on-the-fly);
frame check: on the fly − rerun = <offset> ± <its error> (<percent of σ>)`. The frame check (the same frames evaluated again in double
precision) is reported beside σ as a separate systematic term with its own error and meaning, and never added to it.
The rerun's σ and the corrected value (on the fly − the offset) are secondary lines; `md surface-tension
--sigma-estimator corrected` or `--sigma-estimator rerun` makes one of them the headline (the default is
`on-the-fly`), and `surface_tension.json`'s `sigma_estimator` says which. The report lists checks; a failed one
shows as `**warn**` or `**check**`:

| Check | What a failure means |
|---|---|
| on-the-fly sigma vs the double-precision rerun | `warn`: the frame check's offset is more than half of σ's statistical error and more than 1 % of σ: the on-the-fly samples are biased (single or mixed precision) or the two engines differ. σ is still the on-the-fly mean; compare it with the rerun's line, or report the corrected value (`--sigma-estimator corrected`). The frames are then all kept. Seen with LJ-PME in mixed precision; on a GPU with verified FP64 the samples are taken in double precision |
| bulk isotropy after the NPT, slab centre isotropic in every block, slab centre S has no trend | `warn`: the molecules' axes are more ordered than randomly turned molecules would be (after the bulk NPT, or in the slab's centre), or the order drifts during production: the liquid may still remember its lattice start. Try a melt-and-cool (`md liquid-slab --anneal-temperature K`). The "Isotropy" table lists S per block; the interfacial layers are shown, never judged. `--no-isotropy` skips these checks |
| sigma drift | the two halves of production differ by more than 3√2 times the standard error: not equilibrated or not converged. Run longer |
| production length | less than 7 ns of production |
| slab drift | the slab's centre moved more than 5 Å |
| slab centre at the bulk density | the slab's plateau is more than 1 % from the bulk NPT density |
| backbone torsions moved | `warn`: a torsion of the molecule's backbone is in the same state at the end of the slab as at the start, in at least 99 % of the molecules. Either every molecule started gauche or cis and stayed, or the start was a mix and fewer than 1 % changed. The line names the torsion by its atom types. The liquid may have kept the conformers it started from: the density and the surface tension then depend on the start. Build a second folder from other conformers (`--conformers 1` against the default, or another number) and compare the densities, or melt and cool (`--anneal-temperature K`). A torsion that started trans everywhere and stayed trans is not warned about, so `ok` is not proof |

- "fewer than 8 σ samples after the first ... ns: the production run has not started (or use --skip-ns)": the run
  is still settling. Wait, or average earlier with `--skip-ns`.
- A note that the samples "were evaluated at different precisions in different segments" means the run was resumed
  on a computer with or without FP64.
- Once the check has passed (its stricter old test: within 0.1 mN/m plus twice the standard error), `md
  surface-tension` keeps every 10th frame of `slab.dcd` and deletes the rest (`--keep-frames` keeps them all). A
  folder whose frames were thinned cannot be continued with more frames.

**σ by the test-area method.** `quantabench-cli md test-area DIR` computes σ a second way, from the free energy of a
small change of the surface area, on the frames a run saved (no new MD; LAMMPS or OpenMM runs). It writes
`test_area.md` and `test_area.json`, and `md surface-tension`'s report then shows that σ beside its own with the
difference. Its checks: the +ΔA and −ΔA estimates agree, the spread of ΔU stays below kT, σ does not change with ε
below the main ε (`--epsilon 2e-4 1e-4` runs the test), and the test area agrees with the pressure tensor. Its error
bar comes from the number of independent frames: on frames thinned to every 10 ps it is 2-3 mN/m, a check rather
than a second precise value. A LAMMPS rerun writes temporary files to `test_area.tmp/` in the folder (deleted
afterwards); `--threads` and `--max-frames` keep a first look short.

**The test area on the fly.** An OpenMM slab on a GPU with FP64 samples the test area during the run by default, every
200 fs, in the same double-precision context as its other σ samples: `md surface-tension`'s report then has a row "σ
by test-area (second estimate; every 200 fs, the default on a GPU with FP64)", about as precise as the run's own σ, for
about 14 % more run time (about 36 ms a sample on a 10,000-atom slab). On a GPU without FP64 (Apple's) and on the CPU
platform it is off by default; there, keep the 1-ps frames (`md liquid-slab --frame-keep-every 0`) and run `md
test-area` afterwards. `md liquid-slab --ta-every N` samples every N steps on any computer, and `--ta-every 0` turns it
off, for example when the run time matters more than the second estimate. Which one a run used is in `run.json` (each
slab segment's `ta_every`, `ta_source` and `ta_why`), at the top of `test_area.txt` and in `supervisor.log`. A slab
that moves to a computer without FP64 stops sampling there; the samples taken until then still count.

## The memory guard and lanes

dxtb's steps can need a lot of memory, and a lane process that runs out is killed by the system. Before each dxtb
step QuantaBench estimates its memory and compares it with the lane's budget.

**`... refinement not started by the memory guard: estimated X GB for N atoms (...) on top of Y GB in use, budget Z
GB per lane`.** With method `auto` the next engine is tried, with a note; with an explicit dxtb method the molecule
fails with this reason and the batch goes on. Over the budget, other steps take a cheaper path or are skipped, with a
note: the polarizability goes to tblite, the analytic Hessian to finite differences, the IR intensities are skipped.

- The budget is the memory available when the run starts divided by the lanes, at least 1.5 GB. The run's log
  states it: `Memory guard: 4.2 GB per process for the dxtb steps (auto: available memory / 5 lane(s); ...)`.
- Close other programs, use fewer lanes (`--lanes 3`), or set the budget: `build --memory-budget 8`. A value below
  0 turns the guard off.
- For large molecules, `tblite-gfn2` needs far less memory than dxtb.

**Fewer lanes than you expected: `capped by memory (11 GB free of 31 GB)`.** `--lanes auto` plans no more lanes than
three quarters of the RAM and the memory free when the run starts, less 2 GB, hold. Close other programs before a
large run, or give the lanes yourself (`--lanes 5x4`).

**`crashed the process 2 times; marked failed`.** A molecule that killed its lane process twice (a crash in a native
library, the system killing it for memory) is marked failed, and the batch goes on. `--retry-failed` tries it again,
for example with fewer lanes.

## A job that will not cancel, a paused machine

**Cancel seems to do nothing.** A build stops at its next checkpoint: every optimizer step and conformer, every row
of a finite-difference Hessian, between stages, and while waiting for an external program (which is then ended with
everything it started). A step without a checkpoint (a single dxtb SCF, the xTB properties step, an analytic
Hessian) runs to its end first. The Jobs dock says `Cancelling after the current step...`. In a run with lanes,
each lane stops its molecule the same way; those molecules are recorded as cancelled and run again on the next
resume. A molecule past the time limit is different: its lane is killed with its programs.

**An MD job: Cancel pauses it.** For an MD job the Jobs dock's Cancel becomes Pause, at the next pause point (above).
Closing the window leaves an MD job running: it runs in a process of its own.

**Programs left running after a crash.** They should not be: on Windows every program runs in a job object that
Windows ends with QuantaBench, and CREST inside WSL and every program on macOS and Linux runs under a guard that ends
it when QuantaBench's process dies. If a program does stay, say so in a report, with what was running.

**A machine takes no work.** It may be paused. A pause lasts until it is resumed, also across restarts:

- `quantabench-cli machines paused` shows which computers are paused, from where and since when, and what of their own the worker, the
  MD queue and the campaigns have paused. `machines resume`, `machines resume NAME` and `machines resume --all` lift it, as does Resume
  in the Machines dock;
- the worker alone: `quantabench-cli worker resume` (this computer) or `worker resume NAME`;
- a laptop's worker pauses itself on battery and resumes on power (unless `pause_on_battery` is off);
- a machine with a time window works only inside it.

**A paused computer works on.** It may not have the pause yet, or its worker, MD queue or campaign may be from before the
update: `machines paused` says which, with the command that stops it.

A paused or queued job on a worker can be cancelled. [Your computers](40-your-computers.md) has pausing, the time
window and what happens to the molecules.

## Slow runs

**The PC is hard to use while a run goes.** Two settings per computer decide how a run shares it:

- **Run priority**: `low` (the default) gives way to what you do; `background` gives way more and leaves at least a
  quarter of the threads free; `normal` competes as an equal.
- **Free threads**: the threads automatic budgets leave free (default 1).

Set them in Settings > Compute, the Machines dock, or `quantabench-cli settings --priority background
--free-threads 4`; `doctor`'s Run priority line shows what is in force. In the app, a run of one molecule (or lanes
= 1) lowers only its own thread; run long batches in lanes.

**A run is slower than expected.**

- **The wrong environment on Windows**: CPU work (MMFF, dxtb, xtb, tblite) in the AMD GPU environment uses AMD's slow
  CPU math library. Start the normal "QuantaBench" (`.venv`): it uses the GPU environment for the ML stages by itself.
- **dxtb on the GPU** is 5-8 times slower than on the CPU here. Leave "dxtb on the GPU" off.
- **Psi4 with too little memory** (DF integrals on disk): see the Psi4 section.
- **Background priority on an idle PC** costs little, but it leaves threads free. Use `low` when you are not
  working on the PC.
- **CREST** runs best in lanes of 4-5 threads, which `--lanes auto` plans for `--conformers crest`; leave dynamic
  CREST threads on (Settings > Compute), so a large molecule at the end can borrow the threads of idle lanes.
- **MD**: `quantabench-cli md estimate DIR` predicts the hours on each computer from its MD benchmark. LAMMPS's GPU
  package still runs PPPM and the bonded terms on CPU threads, so a CPU batch on the same cores slows it. OpenMM on
  a GPU needs one CPU thread and runs well beside a CPU batch.
- `quantabench-cli jobs plan JOB [JOB ...]` compares CPU, GPU and both for each job, and whether two jobs should run
  side by side or one after the other. It plans only; it starts nothing ([Your computers](40-your-computers.md)).

## The 3D view

**"3D view unavailable: ..." where the molecule should be.** The 3D view needs OpenGL, and the session has none
that VTK can use (some remote desktop sessions, a computer without a display). The rest of the app works: lists,
tables, runs. Use the computer's own display or a remote session with GPU-accelerated OpenGL.

**The 3D view is slow.** Under software OpenGL (Mesa's llvmpipe: a VM, WSL without a GPU) each frame of a large
system takes long, about 0.4 s for a 20,000-atom slab. Use a GPU-backed display for large systems.

**Scripts and tests on Windows**: with Qt's offscreen platform (`QT_QPA_PLATFORM=offscreen`) alone, creating the 3D
view crashes the process in pyvistaqt; set `PYVISTA_OFF_SCREEN=true` as well. Even then, what needs a rendered view
does not work. Don't use the offscreen platform for the app itself.

**The Sketch dock says Qt WebEngine is not installed.** Install it with `pip install -e ".[editor]"` in the
environment. The editor's files are downloaded the first time the dock opens; offline, use `quantabench-cli sketcher
--install --from-zip FILE` (`quantabench-cli sketcher` prints the URL).

## Updates

Help > Check for updates... (or `quantabench-cli update`) pulls the newest QuantaBench and reinstalls the packages
when they changed.

**It refuses**, and says why, when:

- tracked files have local changes: commit or stash them;
- the checkout is on another branch: switch back to `main`;
- it has commits of its own that GitHub's `main` lacks.

**It waits** while work runs on this computer from this checkout: local jobs in the queue (**Update when they
finish**), or this computer's worker running or about to run a job. Pause the machine to let it finish its molecules.

**pip failed.** The checkout goes back to the commit it was on, so QuantaBench keeps working, and the message says
why. On Windows, Windows locks the files of running programs: close the other QuantaBench windows and any
`quantabench-cli worker`, then run `quantabench-cli update --upgrade-packages` (or `update` again) in a terminal.
Folders named `~...` that pip leaves in `.venv\Lib\site-packages` can be deleted after a restart.

**After an update** the app offers to restart. A running worker keeps the old code until it restarts: the app offers
to restart this computer's worker when the system keeps it (the macOS LaunchAgent, the Windows scheduled task), and
`quantabench-cli update --restart-worker` does the same. A worker you started by hand needs a restart by hand.
Machines that share a batch should run the same commit; `grid build` warns when they differ.

**After a `git pull` by hand**, run `quantabench-cli update --reinstall` (or the install script) so the packages
match the code.

## Messages you can ignore

- **"Warp CUDA warning: Could not find or load the NVIDIA CUDA driver"**: printed by NVIDIA Warp (used by AIMNet2) on
  computers without an NVIDIA driver. QuantaBench hides it where it can; it is harmless.
- **"Unknown command line argument ...offload-arch.exe"** from AMD's ROCm PyTorch when the folder path has a space
  ("GitHub Projects"): harmless.
- **Spaces in paths** are fine for QuantaBench. Only Miniforge must not be installed in a folder with spaces.

A process that used an AMD GPU on Windows can hang at exit inside AMD's runtime. QuantaBench's own programs (the app,
`quantabench-cli`, lane processes) exit at once to avoid it; `QUANTABENCH_HARD_EXIT=0` turns that off. If a Python
script of your own that used the GPU does not end, end it in Task Manager.
