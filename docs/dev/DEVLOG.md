# Development log

Newest entries at the bottom. One entry per working session or nightly run.

## 2026-10-22: 0.1.0 scaffold
- Geometry builder pipeline, PySide6 GUI (OVITO-style docks), CLI (`doctor`, `build`, `slab`,
  `settings`), resource manager, graphite surface builder. 35 tests.

## 2026-10-23: 0.2.0.dev0 (multi-agent build)
- Six parallel tracks: 3D viewer, 2D viewer, resumable batches + CompTox/Excel input, frequencies +
  thermochemistry + IR, batched conformer refinement, LAMMPS rigid-adsorbate steered-MD bridge.
- Integrated into the GUI (2D|3D split with shared selection, Rotate/Select/Move modes, surface builder
  move mode + LAMMPS export) and CLI (`build --run-dir/--resume/--chunk/--freq/--batched`, `status`,
  `merge`, `freq`, `md smd`, `md parse`).
- Three independent reviews (science, GUI/threading, robustness): 24 findings (0 critical, 4 high),
  all confirmed and fixed. 176 tests, ruff clean (Linux, CPU only).
- Not verified: anything on a GPU, Windows, or with real AIMNet2 weights (see ROADMAP 0.2 "Still open").
- Planning: `docs/UI_PLAN.md` (task-oriented workspaces, job model) and `docs/dev/BACKLOG.md`.
- Next: UI-1 app shell.

## 2026-10-27: first native Windows run on the Windows workstation
- Pushed 0.2.0.dev0 to GitHub from the Windows workstation (fast-forward from a git bundle; the cloud session has no
  push access to the repo yet).
- Native Windows test run (Python 3.12.10, CPU PyTorch 2.14.1, Radeon RX 9060 XT OpenGL 4.6):
  - pyvistaqt 0.13 crashed (access violation in `initializeGL`) on the first 3D viewer → pinned
    `pyvistaqt<0.13`; with 0.12 all 31 GUI/3D tests pass.
  - dxtb dipole integrals need libcint, which has no compatible Windows build → polarizability and IR
    intensities now degrade gracefully (GFN1 frequencies/thermo still work); new backlog item WIN-1.
  - A dark-mode test assumed a light desktop → fixed.
  - LAMMPS counter-ion test lost atoms on Windows (3/6 seeds; Linux 0/12): Na+ collapsed onto the
    carboxylate with UFF LJ → Joung-Cheatham ion parameters, nve/limit and 20 fs Langevin for ions.
    Remaining: the Windows LAMMPS wheel fails ~5-10% of *identical* counter-ion runs (not threading:
    1/20 with OMP_NUM_THREADS=1); those two tests are xfail on Windows. Backlog MD-1.
  - Full suite natively on Windows: 177 passed.
- Smart App Control no longer blocks RDKit. ROCm PyTorch still to install (HW-1).

## 2026-10-28: ROCm PyTorch on the Windows workstation
- Installed AMD's ROCm 7.2.1 SDK + PyTorch 2.9.1 (Windows): `torch.cuda.is_available()` True, RX 9060 XT,
  6.1 TFLOP/s fp32 matmul. The ROCm SDK calls `offload-arch.exe` with an unquoted path, which the space in
  "GitHub Projects" splits (harmless warning so far).
- Engines on the GPU: GFN1-xTB fails (no MAGMA: `torch.linalg.cholesky` on GPU), AIMNet2 fails (NVIDIA Warp
  D3 rejects the ROCm device). CPU: GFN1 0.30 s and AIMNet2 0.28 s per energy+forces for the PFOA anion.
- AMD's wheel has a slow CPU BLAS (52 GFLOP/s vs 881 with PyPI's CPU torch); `doctor --bench` ran > 50 min.
- New backlog items GPU-1 (AIMNet2 D3 via tad-dftd3), GPU-2 (dxtb linear algebra), PERF-1 (two venvs).

## 2026-11-01: original plan's engines (multi-agent build)
- Compared the first QuantaBench plan (PyQt6, CREST, GFN2/GFN-FF, MOPAC, Psi4 + cubes, PyQtGraph spectra,
  cclib, one conda env) with the roadmap; built the missing pieces on a new shared contract
  (`chem/external.py`, engine plugins, `chem/solvents.py`, CREST/QM/panel hooks), then five parallel
  builders: xtb program + CREST, tblite + MOPAC, Psi4 QM stage, cubes/surfaces/ESP panel, spectra panel +
  cclib/JCAMP import. 366 tests pass on Linux with the real programs.
- Environment findings: Psi4 1.9.1 segfaults with libint 2.13 (pin 2.9); pint 0.26 breaks qcelemental
  0.30 (pin <0.25); conda's xtb 6.7.1 and tblite-python 0.8 cannot share an env (solver drops xtb to
  6.4.1); tblite's PyPI wheel works. (Correction 2026-11-04: xtb 6.7.1, CREST 3.0.2, MOPAC 23.2.5 and
  Psi4 1.9.1 with the pins all solve for osx-arm64; the first dry run lacked CONDA_OVERRIDE_OSX.)
- Science notes: xtb reports ion dipoles about its own origin (fixed: centre of mass, and a fresh single
  point after `--opt`); xtb's "Mol. α(0)" is the D4 model value (now `gfn2_d4_polarizability_A3`), not
  the electronic response that tblite/dxtb/Psi4 give; MOPAC energies are ΔHf.
- Follow-ups: ENG-1 (Windows), ENG-2 (CREST via WSL), ENG-3 (refactors), VAL-2 (Spartan comparison).
  Suggested `vibrations.from_hessian(hessian_ev_A2, numbers, positions, energy_ev, *, method, charge,
  multiplicity, dipole_derivative, ir_source, hessian_method, temperature, ...)` for ENG-3.

## 2026-11-04: cross-platform and two-machine plan
- New `docs/PLATFORMS.md`: platform matrix for Windows 11 / WSL2-Linux / macOS (Apple Silicon), roles for
  the Windows workstation (GPU, always on) and the MacBook (CPU QM, native CREST), a phased worker design over Tailscale +
  SyncThing (M0 to M4), and the fork/upstream plan (FORK-1 to FORK-9). ROADMAP gained a platform track
  (P1 to P3); BACKLOG gained PLAT-1/2, DIST-1 to DIST-4, FORK-1, FORK-2, FORK-5, FORK-7 to FORK-9
  (FORK-3 = GPU-1, FORK-4 = GPU-2, FORK-6 needs no work). CI runs on macos-14 (non-blocking for now).
- Facts checked: MPS has no float64; Warp is CUDA-only, CPU-only on macOS; tad-libcint 0.4.0 (2026-10-20)
  ships Windows and macOS-arm64 wheels but dxtb 0.4 pins tad-mctc 0.7; PySCF has no native Windows
  support; Ray multi-node on Windows is experimental.

## 2026-11-05: work splitting (lanes, machine registry, workers) and the platform forks
- Eight parallel builders (all on branches from the `quantabench.dist` contract commit), merged with
  integration fixes: `JobStore.record_crash`, science fields for solvent/CREST/QM, thread caps that no
  longer import torch, one `--weights` rule set for `build --chunk-weights` and `grid build`
  (`plan.parse_weights`), shared CLI argument groups, float64 AIMNet2 energies in batched refinement,
  `resources.linalg`/`dxtb_gpu` settings (also carried to lanes and workers), Machines dock.
- Measured on the Windows workstation: lanes MMFF 43.4 -> 11.7 s (24 PFAS), GFN1-xTB 172 -> 49.9 s (12 PFAS, 6 x 2);
  AIMNet2 on the RX 9060 XT through the Warp-free path, 8 PFOA conformers 5.7 s vs 59.8 s on the CPU;
  dxtb on the GPU with routed Cholesky matches the CPU but is 5-8x slower (host syncs in dxtb's overlap
  integrals), so it stays on the CPU by default.
- Found a stock aimnet 0.2 bug: `AdaptiveNeighborList` shrinks after small molecules and waits for an
  overflow error nvalchemiops 0.5 never raises, so larger molecules later in the same process lost
  neighbors (PFOA 3.2 eV, PFOS 7.6 eV off on the workstation's CPU). Fixed by `aimnet_torch.guard_neighbor_lists`.
  Earlier multi-molecule AIMNet2 CPU runs should be redone. Upstream issue/PR drafted, not posted.
- Forks: `brandonbtm29/dxtb` (tad-mctc 0.11 + tad-libcint 0.4; CI green on Linux, Windows, macOS) and
  `brandonbtm29/tblite` (Windows wheels, release `qb-v0.8.0-win1`). Upstream PR texts drafted, not posted.
- Left for Brandon: first MacBook install and a workstation + MacBook `grid build` over Tailscale; disable the
  upstream workflows that run in the tblite fork; approve the upstream PRs.
- Integration on the workstation (2026-11-05, after two review-fix rounds): 587 passed, 41 skipped, 2 xfailed, 2 xpassed
  in the `.venv` (ROCm torch, PyPI dxtb, no tad-libcint or tblite). Found there: AMD's Windows ROCm runtime
  hangs at process exit after GPU use (pytest printed its summary, then spun a core); fixed with a hard exit
  at QuantaBench's entry points (FORK-11). Also two host-dependent tests and a third Windows-flaky LAMMPS run.
  End-to-end checks: `doctor` shows AIMNet2 on the Warp-free path and dxtb on the CPU for cuda:0; 8 PFAS with
  MMFF 14.6 s (1 lane) vs 9.0 s (`--lanes auto`, 12 lanes, mostly start-up); PFBA + PFOA with AIMNet2 on the
  GPU in 15.5 s including model load.

## 2026-11-12: UI-1 app shell (branch `feat/app-shell`)
- Task workspaces with an activity bar, one Appearance dock, a conformer playback bar, a status line with the
  selected molecule and conformer, and a first Library of run folders. Each workspace keeps its own dock layout.
- Qt notes: `QMainWindow.saveState` records only the docks that are in the layout, and `restoreState` leaves an
  unrecorded dock as it is. A workspace's default therefore takes every managed dock out, adds its own docks
  (tabbed per area) and puts the others back hidden in their home areas, so every saved state names every dock.
  Qt retires a broken-up tab group's tab bar with `deleteLater`: a script or test that spins with
  `processEvents()` outside `exec()` never deletes it and sees stale tab strips; `sendPostedEvents(None,
  QEvent.DeferredDelete)` in the wait loop (the tests do this) shows the real layout.
- `jobs.open_run` on a run folder leaves an empty `jobs.sqlite-wal` and `-shm` (SQLite's read-only WAL open); the
  Library ignores an empty -wal for "Changed", and the README's `.stignore` lines keep both out of the sync.

## 2026-11-12: QM-ESP options (afternoon task, branch `afternoon/2026-11-12-qm-esp`)
- `qm_polarizability` and `qm_keep_cubes` (BuildConfig, CLI, the GUI's QM page) for an ESP pass over many molecules,
  and the imaginary-mode steps in `psi4_driver.frequencies` (NumPy normal modes with translations and rotations
  projected out, `projected_modes`, since the driver runs in Psi4's Python without QuantaBench).
- Tested on a model triatomic held linear by symmetry (a saddle like a planar NH2 on a ring): one step along the bend
  finds the 150° minimum; and the water HF Hessian's frequencies match Psi4's to 1.5 cm-1. No Psi4 run here.

## 2026-11-13: SCRATCH-1 scratch cleanup and Psi4 memory (branch `fix/scratch-cleanup`)
- The workstation's `%TEMP%\QuantaBench` held 479 GB after b03's ESP pass: 59 `psi4_<id>_*` folders, each with a 13-21 GB `psi.<pid>.97`.
  - That file is DiskDFJK's three-index integrals: the output shows `Memory [MiB]: 2574`, `Algorithm: Disk`, and "-281 MiB Core".
  - The 4 GB per job was too little for 784 basis functions and 4,901 auxiliary.
  - The lane was killed at the time limit, so `work_dir` never ran its cleanup, and its except branch kept failed folders whole anyway.
- Owner records (pid + process start time + host) make "left behind" decidable without guessing from ages. A pid reused after a reboot has another start time.
- The test suite now points the scratch root at a temp folder (`QUANTABENCH_SCRATCH_DIR` in conftest). Otherwise the sweep at run start would have reached the real scratch folder of the machine running the tests.

## 2026-11-13: conformer checks pilot; `conformers compare` reads grid shares (afternoon task, branch `afternoon/2026-11-13-compare-grid-shares`)
- The pilot (10 tranche molecules) compared the tranches' conformers with a 200-embedding rebuild and with Spartan's MMFF search. Results are in `Runs\conformer-checks-2026-11-13\report.md`, not here.
- Pointed at a tranche's gas phase folder, `conformers compare` would have missed 4 of the 10: the MacBook ran them, and its shares (78 to 547 molecules of a tranche's ~1,000) are in the grid folder's `parts/bench-mac[-<job id>]/<run folder>` (downloaded) and synced into `Runs\`. The pilot worked around it by copying the molecule folders; `read_sources` now follows `grid.json`.

## 2026-11-13: DESC-3 feature builder (branch `feat/feature-builder`)
- Brandon's question was whether ratios of α, μ and V, made dimensionless, would predict σ better. In his QSAR study (results in `Runs\qsar-2026-11-13\report.md`, not here), the groups of `chem.liquid` plus the *reduced target* σ* = σ·v_m^⅔/kT were what helped: the target more than the features.
- The Lorentz-Lorenz group needs an optical-like polarizability: GFN2-xTB's α pushes (4π/3)α/v_m towards 1. Bosque's α gives n_D within 0.02 for hexane (1.380 vs 1.375), perfluorohexane (1.251 vs 1.252) and benzene (1.518 vs 1.501).
- The table's presets are formula columns, not hidden code, so the user can read and edit them. `tests/test_liquid.py` checks them against `chem.liquid` on random inputs, so the two cannot drift apart.

## 2026-11-13: UI-2 project documents (branch `feat/project-documents`, stacked on `feat/feature-builder`)
- A project is a folder, not a single file: its run folders (job tables, per-molecule results) are the bulk, and they already live in folders. `project.json` and `molecules.jsonl` are the index. `molecules.jsonl` is one line per molecule so a 14,000-molecule list is a few MB and reads in about a second.
- Opening restores only the light rows, as File > Open run folder does. Statuses come from the saved rows at once; the job tables are read after, off the GUI thread, because a command-line resume may have moved them on since the save.
- The table model is lazy (it refreshes only while the Table or Plot is in view): a test that adds a formula column must show Analyze first.
- Quit asks about unsaved changes only with a project open. Asking for every untitled list would have changed every existing test, and the habit of closing a session whose results are in run folders.

## 2026-11-13: QSAR-4 Model... in the Analyze table (branch `feat/model-builder`)
- The σ study of the afternoon ran as a script; the dialog makes its best setup (the liquid groups and σ*, k-fold and leave-class-out) a few clicks on any table. Its numbers stay in `Runs\qsar-2026-11-13\`, not here.
- Ridge needs no scikit-learn: with the SVD of the standardized features, the leave-one-out residual of every α on the grid is closed form (residual / (1 − leverage), the intercept's 1/n included). It picks the same α as scikit-learn's RidgeCV to 1e-15 on a test set. scikit-learn stays optional (CI runs without it; those tests skip).
- Predictions come back as a joined CSV rather than formula columns: a random forest has no formula, and a file in the project's `models/` keeps the out-of-fold predictions that the 1:1 plot needs, stored relative to the project like any join.
- The evening's machines: the MacBook took the large (> 35 heavy atoms) and iodine parts of b03's ESP pass, one molecule at a time; the workstation kept the small ones.

## 2026-11-14: RESUME-1, a resume keeps the run's options (branch `fix/resume-run-options`)
- b03's ESP pass is done on both machines. The workstation: small part, 795 ok and 54 failed. MacBook: large 56/56 and iodine 25/25 (def2-SVP).
  - The workstation's resumed segment ran at 2 threads and 4 GB per Psi4 job. The first segment had run at 4 threads and 6 GB.
  - Its log shows why: `build --resume` restored only the science fields. `qm_memory_gb`, `qm_keep_cubes` and `molecule_timeout_s` are not science (they change no number), so they came from the settings.
  - Treating them as science would make a changed value refuse the resume. Instead they are run options: kept unless given again, and never a mismatch.
- The 54 failures (53 time-outs at 1,800 s, 1 SCF failure) split 29 in the first segment and 24 + 1 in the resumed one.
  - The first segment ran the largest molecules first, at 6 GB, so the limit caused the failures more than the resume did.
  - They run again on the MacBook with the large part's settings (`Runs\2026-11-14_b03-esp-retry-mac`).

## 2026-11-14: UI-8 collapsible sections and pop-outs (branch `feat/ui-declutter`)
- The Pipeline dock's long part was the help text, not the fields: each choice had a two- to five-line note from the method guide under it. The notes now sit behind an ⓘ next to the field. The field's row stays one line, and a note that warns (an engine not installed) shows as ⚠, so it is not lost by being hidden.
- The stage list and the page stack were two widgets for one thing. An accordion of sections keeps the stage names, statuses and a summary of each stage's settings on screen at once, with one stage's form open.
- Docks could always float (Qt's title-bar button), but nobody finds that button. View > Pop out panel lists them, and the Plot has its own ⧉. Floating docks are part of `saveState`, so each workspace keeps its own pop-outs.

## 2026-11-15: FIX-2 flaky CI tests (branch `fix/flaky-ci-tests`)
- The sampler's sensor check was `if self.sensors and not self._halt.is_set()`. A stop between the wait and that line kept a sample with the load columns but no sensor columns. On a slow macOS runner the 0.35 s test saw it. Dropping the cut sample keeps every sample's columns consistent.
- The Linux hang could not be reproduced. pytest-timeout's default signal method needs the interpreter to run a signal handler, which never happens while Qt's C++ event loop blocks (a modal dialog, a nested `exec`). The thread method dumps the stacks and exits, so the next occurrence costs 5 minutes and names the test.

## 2026-11-15: UI-5 job dialog, recipes and the Jobs dock (branch `feat/job-dialog`)
- **Every build is a job.** A queue that only the dialog used would let two builds race for `MainWindow.worker`. So `run_build`, `resume_run` and the dialog all hand a `Job` to one queue, which runs it through the window's existing `_start_worker`. The run folders, resume, cancel and the molecule list behave as before.
- **The run folder is made when a job starts, not when it is queued.** `prepare_run` returns a callable for it, so a queued job that is cancelled leaves no empty folder, and the folder's timestamp is the start.
- **The queue follows the worker through `attach`, connected before the thread starts.** A signal emitted before the connection would be lost: the queue's per-job log and counts come from the same `log`, `progress` and `molecule_done` signals as the window's.
- **Tasks are `BuildConfig` changes on top of the recipe.** Optimize and single point are one structure (`max_conformers=1`, `refine_top=1`, rank `refine`); single point adds `max_steps=0`, which is ASE's energy and forces at the start geometry. The pipeline MMFF-relaxes every embedded or seeded structure, so the single point is at that geometry: a follow-up for a geometry used unchanged.
- **Recipes use the "gfn2" alias**, the first installed of dxtb, tblite and the xtb program, so one recipe works on the workstation (tblite) and on the MacBook alike. A user recipe stores every recipe field, not the difference from the defaults, so a later change of a default does not change a saved recipe.
- **The workspace state version is now 3:** a new dock is not in an older saved state, and `restoreState` leaves it wherever it was. The saved arrangements are reset once.
- **A cancelled job is "cancelled" only if a molecule was left undone.** macOS CI runs a batch in several lanes, and the molecules in flight finish after a cancel. There, all 7 of the test's molecules finished, so the job ends "done".

## 2026-11-16: RESUME-2 a resume keeps the run's `--lanes` (branch `fix/resume-lanes`)
- **Unlike the run options, a lane spec is machine-specific.** A GPU lane on the workstation (`gpu:1x4,cpu:5x2`) means nothing on the MacBook, and a thread count fits one CPU. So the record names the machine, and only a resume there reuses it. Elsewhere the machine's own setting applies, as before.
- **Only a chosen spec is kept.** A run that used the machine's setting resumes with the setting as it is now. Someone who changed the setting in between wants the new one.
- **A choice is never overwritten by a setting.** A resume on the MacBook with its own setting leaves the workstation's `--lanes` in the record, so a later resume on the workstation gets it back.
- The column is added with `ALTER TABLE` when a table is opened for writing (as `accepted` was). Read-only opens of older tables return no record. The schema version stays 5: an older QuantaBench ignores the extra column.

## 2026-11-16: `grid build --molecule-timeout` (branch `fix/grid-molecule-timeout`)
- Found while preparing the CREST rebuild of the 1,674 flexible neutrals. `run_tranche.py` passes the CREST options to `grid build`, which stopped at `--molecule-timeout` as an unknown argument.
- The option moved from `build`'s parser into `add_build_science_args`, which `build`, `grid build` and `review` share. `config_from_args` already read it. A worker takes `molecule_timeout_s` from the job's config (it is not a resource field), so every share gets the client's value.
- **The flaky worker test on Windows (seen on #15 and #20).** The worker folds the WAL into jobs.sqlite when a job ends. SQLite deletes `-wal` only when the last connection closes, and on Windows not while another handle is open. A `GET /v1/jobs/<id>` poll that read the counts at that moment kept it. `_checkpoint` now opens and closes the store again, every 0.2 s for up to 3 s, until the file is gone. The new test holds a second connection for 0.4 s; it fails with the old single attempt.

## 2026-11-16: FIX-3 native stacks of a hung test (branch `fix/ci-hang-dump`)
- **Why the hang ran into the 30 min limit despite `--timeout=300`.** pytest-timeout's thread method is a Python thread: it needs the GIL to print the stacks and call `os._exit`. A main thread stuck in Qt's C++ code with the GIL held never gives it back. faulthandler's timer is C and still printed the Python stack, which ends at the call into Qt.
- **What the watchdog found, the first time it fired (#17's Linux run): a lock-order deadlock between Qt and the GIL.**
  - The GUI thread held the GIL inside `setVisible` → `QLayout::activate` → `QObject::connect`, waiting for a signal-slot mutex.
  - A worker's thread was ending: its `deleteLater` ran `~QObject` there, which holds that mutex while it disconnects. PySide, dropping the Python callable of a connection, waited for the GIL.
  - The fix moves the destruction to the GUI thread. `QThread.started` is connected to a `_Runner` that lives in the new thread (a closure would run in the GUI thread, where the QThread object lives: the first try did, and the new test caught it). When `run` returns, the runner moves the worker and itself home.
- **So the watchdog is another process.** It has its own interpreter and GIL, and gets "start"/"end" lines from a pytest hook over a pipe, plus end of input when pytest goes away. py-spy reads the hung process from outside: every thread's native frames, the Python frames, and which thread is "active+gil".
- **`sudo -n` on Linux and macOS.** On Linux, Yama's ptrace_scope 1 lets a process read only its descendants, and the watchdog is pytest's child. On macOS, reading another process needs root. GitHub's runners allow passwordless sudo; Windows needs neither.
- **The test hangs a process for real.** It uses catastrophic backtracking in `re` (C code that never releases the GIL), then checks the dump and the kill.
- `test_lanes.lane_processes` skips the watchdog, as it skips multiprocessing's resource tracker.
- **macOS: `sample`, not `py-spy --native`.** py-spy has no native mode on macOS ("not supported on your platform", the first CI run). There the watchdog runs py-spy for the Python frames and the GIL, then macOS's own `sample <pid> 2` for every thread's native call graph, both with `sudo -n`.

## 2026-11-16: FAIL-1 the failed molecules of the QSAR tranches (branch `fix/failed-molecules`)
- **"Bad Conformer Id" was RDKit's timeout id.**
  - `EmbedMultipleConfs` stopped by `params.timeout` before its first conformer returns `[-1]`.
  - The embedding's timing call took the whole 450 s (a quarter of the 1,800 s limit). It came back with `[-1]` and that was used as a conformer.
  - The glycosides fail only with RDKit 2026.09's small-ring torsions: without them ETKDG embeds one in about a second, and with them none in minutes, with or without random coordinates.
- **The water crashes were a tblite bug at specific geometries.**
  - They are not about threads or lanes. With 2 threads per lane the refined geometries differ in the last digits, and the crash did not happen.
  - 2447-54-3's GFN2-xTB/ALPB minimum crashes a fresh Python process in one GFN1-xTB (or GFN2-xTB) CPCM single point, on Windows and on Linux. A crash cannot be caught in the process, so the terms moved to a helper process.
  - A helper per call to `compute` would cost a Python start per molecule. One kept per process costs about 0.2 s once.
  - Lanes are daemonic `multiprocessing` processes, which may not start their own: the helper is a `subprocess`. A killed lane takes it along, since the lane kill takes the process tree.
- **SCF: damping rather than temperature.** For 1423-20-7, 1,000 cycles at tblite's default damping do not converge, and damping 0.2 does. A higher electronic temperature would change the energy; the damping only changes the path. The geometry is from an optimization step of a molecule without force-field parameters.

## 2026-11-16: CONF-AUTO CREST for flexible neutral molecules (branch `feat/crest-auto`)
- **One rule, three users.** The pipeline decides per molecule (`search_rule.decide` on the prepared structure). The
  advisor estimates per molecule from its own profile (`advisor.uses_crest`, with the same charge class and strict
  rotor count). Run-level code (lanes, dynamic threads, the cost model, telemetry) only asks whether CREST can run
  at all (`may_use_crest`).
- **The charge class is the advisor's, not the conformer checks' net charge.** The checks counted a zwitterion as
  neutral (net 0). Charged chains are what GFN-FF got wrong, so a zwitterion gets RDKit. A nitro group's N+/O- is a
  bonded pair and stays neutral.
- **Rotatable bonds: RDKit's strict count on the heavy-atom graph**, as the conformer checks (`analyze_conf.py`) and
  the advisor counted them. On the prepared molecule with explicit hydrogens every methyl would count.
- **The merged pool never compares energies across the two searches.** CREST's are GFN-FF (or GFN2) energies and
  RDKit's are MMFF94s.
  - So the refinement takes each pool's lowest `refine_top` (`ConformerSet.refine_count` = all of them) and ranks them
    at its own level.
  - With the refinement "mmff" there is no such level (it uses the pool's energies), so the merge is skipped with a
    note.
  - Duplicates against CREST's conformers are found by an RMSD on the same atom order (`AlignMol`: fast). The
    symmetry-aware `GetBestRMS` on 20 x 20 pairs of a perfluorinated chain could take minutes. A symmetric
    duplicate is refined twice and removed by the re-pruning after the refinement.
- **The Careful preset and recipe now use "auto" + merge** instead of CREST for every molecule. CREST for ions was
  the part the gas test found worse.
- **The crest-ions finding** (CREST for flexible ions in water, from the DFT conformer test) now fires only under the
  RDKit search. Under "auto" ions stay on RDKit by design, until a water test of ions says otherwise (BACKLOG).

## 2026-11-16: UI-8b the UI-8 follow-ups (branch `feat/ui-declutter-2`)
- **The ⧉ needed a title bar of our own.** Qt draws a dock's title bar with its own float and close buttons, and has no hook for adding one. `DockTitleBar` replaces it with a title, ⧉ and ✕. The title label is transparent for mouse events and the bar leaves the rest to `QDockWidget`, so dragging, docking and double-click floating work as before. Tabified docks still show it above their content.
- **The colour legend's sentence went behind the ⓘ next to Color, but the colour bar stays visible.** The bar with its −/0/+ ticks shows which colour is which, and it is the part that matters while a surface is on screen.
- **Folding the Normal modes pane has to move the splitter.** A folded section in a horizontal splitter only hides its body, so the pane would stay as wide. `_on_modes_toggled` gives the pane the header's width and restores the old sizes on opening.
- **The Results fold resizes the dock only when the Conformers tab is in front** and the dock is docked, visible and not behind another tab. It undoes the fold only if the height is still the folded one: a hand-made height is kept. `resizeDocks` takes effect after the event, so the folded height is read back on the next turn of the event loop.
- **Signals from the table's model now go to a method of the folder (a QObject), not a lambda.** A lambda outlived the window in the tests and fired on a deleted timer.

## 2026-11-16: UI-5b run a job on a worker (branch `feat/run-on-worker`)
- **One worker job per GUI job, sent the way `grid build` sends a share.** The worker API, its validation, the run
  folder and the archive are the same, so a job from the dialog is resumable on the worker. It can also be opened
  there like any other, and `grid status` tools work on it.
- **A job on a worker does not wait in the local queue.** It uses another machine, so holding it behind a local build
  would waste that machine. "Auto" decides on the follower's thread (it needs every worker's queue, a network call).
  When it picks this computer, the job is handed back to the local queue as an ordinary local job.
- **Everything that touches the network runs on a thread:** the dialog's `discover`, the submit, the polls, the
  download, and reading the run folder's rows. The GUI thread only applies the updates (`JobQueue._relay`, a queued
  signal).
- **Results:** the synced copy is used only when its `worker.json` vouches for its tables, as in `grid merge`. A
  folder that SyncThing is still filling would give a partial list. Otherwise the archive is downloaded into
  `from_workers/<worker>/`, so it never lands where SyncThing writes the worker's folder.
- **Auto weighs speed by waiting jobs:** score = the `grid build --weights auto` weight / (1 + jobs running or queued).
  A fast machine with three jobs ahead loses to a free one a third as fast. Ties go to this computer.

## 2026-11-16: FIX-4 the run lock at the end of a run (branch `fix/run-lock-release`)
- **Found from main's Windows CI after #18:** a worker job ended "failed" right after its last molecule. The job's
  error was not in the output, so the likely causes were checked one by one. The job table's checkpoint cannot raise
  (#16). The release of `jobs.lock` can: it is the last thing `run_resumable` does, and every status poll reads that
  file. On Windows a file that is open cannot be deleted.
- **Shown before fixing:** a scratch script on the workstation released the lock 3,000 times while a thread read it; 1,592
  releases raised `PermissionError`. The CI test itself passed 40 times on the workstation: the poll has to land in the moment
  of the removal, which a slow CI runner (and its antivirus) makes likelier.
- **Retry, then empty the file:** a reader holds the lock for microseconds, so trying again for up to 2 s is plenty.
  If it still fails, rewriting it as `{}` (a write is allowed while others read) makes it name no process, so neither
  this process nor another one sees a live lock. Leaving the old content would make another process on the same
  machine refuse the folder for as long as the worker runs.
- The retry runs under `_held_guard`, so no other run in this process can take the lock between the release and the
  removal and lose its own lock file to it.

## 2026-11-16: FIX-5 garbage collection in the tests' main thread (branch `fix/ci-abort-gc`)
- **What the abort showed:** a pure virtual call in `~QObject` while the GUI thread processed a DeferredDelete. That
  means an object was destroyed from two places at once. The other place was most likely Python's cyclic collector in
  a sensors thread, which was allocating hard (loading Windows' certificate store) when the main thread aborted.
- **#22's Windows CI crashed too** (heap corruption, 0xc0000374, found while the main thread collected garbage), with
  the same two sensors threads. The common thread is FIX-3's worker/runner cycle. After `_Keeper.release`, only the
  collector frees those two wrappers. PySide owns their C++ objects, so a collection in a sensors thread deletes them
  there, while their `deleteLater` events wait in the GUI thread's queue. Delivering one to an object that the other
  thread is destroying gives exactly crash 1.
- **The app already guards against this.** `gui/app.py` turns automatic collection off and collects on a GUI timer,
  for the same reason (a closed dialog destroyed in a batch thread). The tests only collected at module ends, so
  inside a module the collector could still run in any thread. Now it is off for the session, and generation 1 is
  collected after each test. The full suite took 7 min in the cloud (1,714 passed).
- **The worker/runner cycle from FIX-3** was a new way to leave Qt objects to the collector. `_Keeper` now holds both
  wrappers, so they are freed by reference counting in the GUI thread.
- **Why the job hung after the abort:** CRT `abort` → process exit → DLL detach → VTK's
  `vtkMatplotlibMathTextUtilities` destructor → `PyGILState_Ensure`. The GIL belonged to a thread that process exit
  had already ended, so this can never finish. A scratch check on the workstation (`scratch/wd_inside.py`) showed that the old
  `taskkill /F /T` kills a stuck process that started the watchdog. So the kill most likely failed because the process
  was already exiting. psutil's kill plus a "still there" log will tell next time.

## 2026-11-17: a conformer batch stopped by the time limit (branch `fix/embed-batch-stopped`)
- **Reproduced in the cloud** with gitoxin's SMILES and the run's limits (`embed(mol, 50, timeout_s=450)`): the first
  conformer took 8.9 s, the note said 39 of 50, and 451 s later "ran out of time". Without small-ring torsions one
  conformer takes 0.5 s; with them a batch can stall on a few hard seeds.
- **Why a share of the time and not a second try at the end:** RDKit's timeout stops a whole
  `EmbedMultipleConfs` call and keeps at most one conformer. The only way to have time for a top-up is to give the
  batch less than all of it.
  - 80 % leaves enough time for the fast way, and changes nothing for a batch that finishes in time.
  - The timed conformer is copied before the batch, because the batch call clears the molecule's conformers.
  - The top-up uses `clearConfs = False`, so what is there stays.
- Molecules that never hit the limit get the same conformers: `test_a_limit_that_is_not_reached_changes_nothing`
  still passes.

## 2026-11-18: telemetry of killed attempts (branch `fix/telemetry-killed-attempts`)
- **Found in the CREST rebuild's job table:** the workstation's first share had 366 ok and 26 timeout attempts.
  - Every ok attempt had its features, CPU time and 8 stage rows.
  - Every timeout had none of the features and a single stage row. Two of them timed out in `refine` and one in
    `frequencies`, so their CREST searches (over an hour each) were not recorded at all.
- **Why:** features and stage timings come from the lane's process with its result, and a killed lane sends
  nothing.
  - The parent already knows the input: the features are computed at dispatch, with the same function as the lane.
  - The parent sees every stage begin (the lane's stage messages): `RunTelemetry.stage_seen` keeps that history
    until the attempt ends, and a killed attempt's stages are built from it.
  - An attempt that ends normally still uses the lane's own stage rows (CPU, memory, conformers in and out).
- **For the cost model:** CREST stages that finished in an attempt killed later now count. The killed stage
  (outcome `timeout`, wall = the limit) is censored data, kept out of the fit as before; a censored fit could use
  it later.

## 2026-11-18: CREST lanes of 4 threads or more, rotatable bonds in the CREST cost model (SCHED-2, branch `feat/crest-lanes`, PR #29)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- **Why:** in the CREST rebuild of Nov 17-18 the workstation ran 7 x 2 lanes through WSL with a 90-minute limit. 37 of
  the 88 molecules with 17-19 rotatable bonds ran out of time, and 59 of its 230 lane-hours went to molecules that then
  ran out of time. The MacBook's 4-thread lanes had none.
- **Lanes:** `--conformers crest` on a machine with no known performance cores plans lanes of at least 4 threads (23
  threads: 3 x 5 + 2 x 4). `--conformers auto` and the other external programs keep 2-thread lanes; Apple Silicon keeps
  3 x 4.
- **The fit:** `timings --fit` fits CREST time = A x atoms^p x (1 + rotatable bonds)^r x threads^-q when the timing rows
  have rotor counts. A saved rotor term feeds the dynamic CREST threads, the predicted seconds and the review's
  estimate, and a CREST run with it hands out its most expensive molecules first. The built-in model is unchanged
  (atoms^4): the rebuild had no molecule under 9 rotatable bonds.
- **Evidence** (the rebuild's 738 finished GFN-FF --quick searches, 25-108 atoms, 9-34 rotatable bonds): scatter x2.91
  with atoms alone, x2.76 with the rotor term. Atoms and rotors correlate (r = 0.74), so the split differs by machine;
  rotatable bonds, not size, picked the searches that ran out of time.
- Tests: `tests/test_telemetry.py`, `tests/test_lanes.py`, `tests/test_priority.py`.

## 2026-11-18: a time window per machine (BATCH-1, branch `feat/machine-window`, PR #30)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- `machines set NAME --window 02:00-08:00` (or `none`) and the Machines dock's "Time window" field. The worker checks
  every 30 s (`JobManager._check_window`): it pauses with drain at the end of its window and resumes at its start. A
  window may wrap midnight and is the machine's local time; a worker started outside its window starts paused. Only a
  pause the window made is lifted by the window (a pause by hand or the battery stays).
- It replaces the workstation's scratch script that paused and resumed the MacBook's worker over the worker commands.
- Tests: `tests/test_machine_control.py`, `tests/test_gui_machines.py` (94 related tests passed).

## 2026-11-18: staged batches from the CLI (BATCH-1, branch `feat/batch-runner`, PR #31)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- `quantabench-cli batch run` / `batch status` (`dist/batch.py`) replace the workstation's untested scratch scripts
  `run_tranche.py` and `qb_grid.py`. Phases (`--phases gas,water`) run as attempts over what no run folder of the
  phase has finished, up to `--max-attempts` (4); the machines are asked before each attempt (`auto` or named;
  `--include-paused`); `--deadline` stops the batch (exit 5) and the same command resumes it.
- Snapshots: what other machines finished in their synced run folders is copied in, from every unmerged `grid.json`
  of the phase. On Nov 18 a killed attempt of the script had left 337 finished molecules uncounted.
- `--list FILE` runs one input file per line; the end writes `paired.csv` and `report.md`. Not ported: the
  QSAR-specific `analyze_tranche.py` step and the budget setter (`machines set --max-cpu` covers it).
- Tests: `tests/test_batch.py`. Full suite in the cloud: 1,704 passed, 40 skipped.

## 2026-11-19: the conformer-pool merge line logged once (branch `fix/duplicate-pool-log`, PR #32)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- A molecule whose CREST and RDKit pools were merged (`--crest-with-rdkit`, the Careful recipe) logged "conformer pools
  merged: ..." twice (seen in the CREST rebuild's logs). The first log call in `chem/pipeline.py` is gone; the note
  stays in the pool's notes and `summary.json`. `tests/test_crest.py::test_the_merged_pool_refines_both_sources` checks
  that the line appears once.

## 2026-11-20: liquid-slab MD and surface tension (MD-2, branch `feat/md-surface-tension`, PR #33)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- `md/oplsaa.py`: OPLS-AA typing traced to GROMACS `oplsaa.ff` and cross-checked against foyer's `oplsaa.xml` (85
  checks, no difference): alkanes, perfluoroalkanes with the Watkins & Jorgensen 2001 types, benzene and
  fluorobenzenes; anything else is refused. `md/forcefield.py`, `md/ff_driver.py`: GAFF2 and OpenFF Sage 2.3.0 with
  AM1-BCC as cross-checks, in their own conda env.
- `md/liquid.py` writes the packed box, the bulk NPT and slab NVT inputs and a README; dispersion variants `ewald`
  (pppm/disp), `cutoff12`, `cutoff16`, `cutoff18`. `md/surface_tension.py`: σ from the pressure tensor with 1-ns block
  errors, statistical inefficiency, Flyvbjerg-Petersen blocking and density-profile checks. CLI: `md liquid-slab`,
  `md surface-tension`.
- Checked on the workstation: a short C6F14 run on the CPU (ewald) and the GPU (cutoff16). With the GPU package
  `in.run` hung after the bulk stage; `in.bulk` and `in.slab` as two processes work.
- Tests: `tests/test_md_liquid.py` (25). Full suite in the cloud: 1,757 passed, 36 skipped.

## 2026-11-20: CREST through WSL in a folder inside WSL (CREST-SCRATCH-1, branch `fix/crest-wsl-scratch`)
- **The problem:** the workstation runs CREST as `wsl:.../bin/crest`, in its Windows job folder through `/mnt/c`. Every
  file CREST writes crossed WSL's 9P bridge to NTFS: about 20 MB/s of disk writes right after a CREST batch started.
- **The design** (`chem.wsl_scratch`):
  - Each job gets `/dev/shm/quantabench/<job>` when /dev/shm and WSL's MemAvailable both have 2 GB
    (`engines.crest_wsl_shm_min_gb`) plus twice the job's expected size free (64 MiB + 4 MiB per atom, generous: a
    CREST folder of a 100-atom molecule holds tens of MB at a time); else `~/.cache/quantabench/scratch/<job>`.
    Both checks matter: /dev/shm's tmpfs is half of WSL's memory, and the lanes' CREST processes use the same memory.
  - Every step is one shell script through `wsl.exe -e sh -c` (probe, prepare, fetch, remove), written as one line
    like the existing WSL wrapper. Probe and prepare are two calls before each search; WSL is running anyway.
  - `run_program(program_cwd=...)` puts the Linux folder after `--cd`. CREST's stdout still goes to the Windows log
    through the pipe, which is not 9P. The cancel and a dead lane's clean-up (`kill_recorded_programs`) kill the
    process through the `.qb_pid` in the Linux folder.
  - Clean-up: a `finally` removes the folder (success, failure, cancel, time limit). A killed process leaves a
    Windows job folder that names its twin (`.qb_wsl_dir`), so `sweep_scratch` removes the twin too. Without
    starting WSL for runs that never used it, every new CREST job removes the Linux folders whose owner (the
    Windows process, the same `.qb_owner.json`) has ended.
  - A note per molecule ("CREST scratch: WSL /dev/shm (...)"), not a telemetry column: no schema change.
- **Tests:** `tests/test_wsl_scratch.py` (23) runs the real scripts through a stand-in `wsl.exe` and `df` on
  Linux (dash, as on Ubuntu). Not verified: a real WSL. The disk writes with `auto` on the workstation are the
  check (BACKLOG CREST-SCRATCH-1).

## 2026-11-20: the flaky speed-aware lanes test (branch `fix/flaky-lanes-test`, PR #36)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- `tests/test_lanes.py::test_speed_aware_slow_lane_leaves_the_batch_to_the_fast_lane` failed about 1 run in 6: the
  fast lane (no test delay) finished all 4 molecules before the slow lane's process was ready, so the slow lane was
  never asked and no hold line was logged. The fast lane now takes 1 s per molecule
  (`QUANTABENCH_TEST_LANE_DELAY=cpu1=1.0,cpu2=2.0`); the decision under test is unchanged. After: 25 sequential and 12
  parallel runs passed. Test only, no CHANGELOG entry.

## 2026-11-20: an MD benchmark of each machine, and the AMD OpenCL fix (MD-BENCH-1, branch `feat/md-bench`, PR #35)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- **The GPU fix:** on the workstation's RX 9060 XT the GPU package's default "AMD_GPU" OpenCL tuning built empty
  neighbor lists without an error, so the pair style and PPPM returned no force, energy or virial (an NPT box of C6F14
  expanded to half its density; `clear` hung). `device_type generic` fixes it (forces match the CPU to 1e-6).
  `md.liquid.gpu_switches()` gives `-sf hybrid gpu omp -pk gpu 1 device_type generic pair/only on -pk omp N` (15.2
  ns/day for 9,780 atoms, against 10.2 with everything on the GPU), and `in.bulk` / `in.slab` stop with `QB_ERROR`
  (exit 3) when the pair style returns no energy.
- **The benchmark:** `machines --bench md` (opt-in), liquid C6F14 OPLS-AA (`small` 3,000 or `pilot` 9,780 atoms); CPU
  `ewald`, `cutoff12`, `cutoff16` and GPU `cutoff12`, `cutoff16`. Each GPU variant repeats the CPU's `run 0` and is
  marked `mismatch` when pressure or energy differ; results go to `md_throughput` in the machine's registry file.
- Tests: `tests/test_md_bench.py`.

## 2026-11-21: the LJ tail beyond the cutoff in `md surface-tension` (MD-2, branch `feat/md-tail-correction`, PR #37)
Written 2026-11-28 from the PR (DOCS-1); the PR had no DEVLOG entry.
- Pilot C (C6F14, OPLS-AA, plain 12 Å cutoff, 2 + 10 ns on the GPU) read 7.96 ± 0.32 mN/m raw, against 11.25 for
  Tsige & Grest's 16 Å + tail and 12.33 measured (Freire 2006). A slab can't use `pair_modify tail yes`.
- The mean-field tail for a tanh profile (Blokhuis et al. 1995): `tail_integral` (Gauss-Legendre; checked against
  SciPy's `dblquad` and the sharp-interface limit), `lj_tail_sigma` (site densities, geometric or arithmetic mixing,
  explicit pair coefficients), `read_lj_types` (the folder's `ff.params`, `in.slab` and data file; None for non-LJ
  styles). `analyze` uses the slab's own tanh fit (w = d/2, checked numerically). Pilot C + tail: 11.12 (tail +3.16;
  a hand calculation gave 3.20). Raw σ stays the headline: a corrected cutoff σ is a check against `ewald`.
- Tests: `tests/test_md_liquid.py`.

## 2026-11-22: FIX-6, the flaky macOS test of run priority (branch `fix/fix-6-macos-priority-test`)
- **CI's failure** (#25's macOS run, 2026-11-17): `apply_to_pids([child], "low")` changed 1 process and the next
  read gave 10; the following `apply_to_pids(..., "normal")` found the child at -10 ("already there"). Nothing in the
  test can make a nice value smaller, so -10 had to be the value before the change: inherited from pytest, which
  therefore runs at -10 on the runner (inferred; the test's message now says this process's nice).
- **The race, shown on the MacBook (macOS 27, M3 Max):** a scratch script forks, execs a target and calls
  setpriority(10) once at a delay swept over 0-6 ms; 80 ms later it reads the child's nice. 297 of 1,200 changes were
  lost: those that landed 0.25-3 ms after the fork (the exec), and with a re-exec launcher also those at 4-6 ms (its
  second exec). The read right after the change gave 10 in every case but one. So macOS drops a nice value set while
  the process is inside exec(), and it reports the new value until the exec ends. Probably the exec builds the new
  image's process from a copy taken when the exec starts (not checked in XNU's source).
- **Why only CI showed it:** the failing child was named "Python". python.org's framework `bin/python3.12` (what
  setup-python installs) starts and then re-execs `Python.app/Contents/MacOS/Python` with posix_spawn(SETEXEC).
  `Popen` returns after the first exec, so the test's change could land in the second. Homebrew's python3.12 and
  python.org's 3.13 on the MacBook do not re-exec, and a change right after `Popen` held in 60 of 60 tries with each.
- **The CI failure reproduced:** a C copy of that launcher (posix_spawn with SETEXEC into Homebrew's Python.app) set
  as `sys.executable` by a scratch plugin, its re-exec delayed 6-9 ms (a slower machine). pytest ran at `nice -n 5`,
  so that a lost change shows. 6 of 1,000 runs failed with CI's message, 5 in place of -10.
- **Fix:** the test waits for its child's "up" line before changing its priority. `apply_to_pids` looks again after
  0.25 s (POSIX only: Windows has no exec) and lowers again the processes an exec put back. A live priority change can
  reach a lane or a program that is just starting, and the `sh -c` wrappers of `external.run_program` exec two or
  three times. psutil keeps the same process across an exec (same pid and start time), so lowering again works.
- **After:** 0 of 500 runs failed in the same setup. The old test (no wait) with the new `apply_to_pids` failed 0 of
  300 times, so the second look fixes it in the product too. A new test with a fake process covers the second look and
  Windows' single set.
- Found on the way: `apply_to_pids` on Linux lowers only the main thread of each process (PRIO-2).

## 2026-11-22: FIX-7, the Windows worker test that leaves jobs.sqlite-wal behind (branch `fix/fix-7-windows-worker-wal`)
- **CI:** `test_archive_manifest_sync_temp_files_and_failed_streams` failed on #34's Windows run (2026-11-20), as
  before on #15, #20 and #21. The job said "done" and its run folder still had `jobs.sqlite-wal`.
- **Reproduced on the workstation:** the test alone, 1,200 runs in a worktree: 16 failed (1 of 200, then 15 of 1,000),
  all on -wal (and -shm).
- **Found with a logging copy of the test** (scratch, not in the repo; 14 of 800 failed). It records every
  `JobStore` open and close with its thread and whether -wal exists, `_checkpoint`'s start and end, and each status
  poll's `finishing` check. When -wal is found it also lists every open connection (`gc.get_objects`), the process's
  file handles and its threads. Every failure looked the same:
  - an HTTP poll checks `finishing` (False) and opens the table read-only while the job runs, 8-13 ms before the
    checkpoint;
  - the run closes its store, the worker writes the final counts and tables, and `_checkpoint`'s writable close
    removes -wal (it is gone at the checkpoint's end);
  - the poll closes its connection 2-18 ms later, and -wal and -shm are back.
  No connection was left open afterwards and no handle was on the files, so it was not a leaked connection, a
  background thread or Windows locking a temp folder. The poll's read took 12-33 ms because it shared the GIL with
  the worker's thread, which was writing the final tables.
- **Why FIX-2's `finishing` was not enough:** it stops polls that start after it is set. A poll that checked it just
  before, and was still reading, kept its connection open across the checkpoint. A read-only connection recreates
  -wal (DEVLOG 2026-11-12) and cannot remove it. On Linux the writer's close leaves -wal while another connection is
  open and `_checkpoint` tries again; on Windows the close removed it under the open reader, so nothing was left to
  retry.
- **Fix:** `Job.table_lock`. The poll's check and read are one step under it (`JobManager._live_counts`), and the
  end of the run sets `finishing` under it, so the end waits for a read in progress. Polls only wait on each other for
  the few ms a read takes.
- **After:** 0 of 1,000 runs failed, and 0 of 800 for the logging copy. The new test passed 30 of 30 times on the
  workstation.
- **Test:** `test_the_end_of_a_run_waits_for_a_status_poll_reading_the_job_table`. It holds a poll inside `open_run`'s
  last query after the run ended and checks that the checkpoint does not begin until the poll lets go. Without the
  lock it fails on Linux too.

## 2026-11-22: CREST through WSL: one BLAS thread and a bounded log (CREST-LOG-1, branch `fix/crest-log-1-openblas`)
- **The problem** (the ops agent, ~02:50 at the resume of CREST-RUN-1 with 2 lanes x 5 threads): the workstation's
  disk writes went back to 14-24 MB/s though CREST now runs inside WSL. WSL's disks wrote 6 KB/s; one lane's
  `crest.log` in the Windows job folder reached 368 MB in 11 minutes, nearly all one line: "OpenBLAS Warning : Detect
  OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option."
- **The cause, confirmed:** conda-forge's CREST 3.0.2 in WSL links libgomp and `libopenblas-0.3.34-pthreads` (its
  `conda-meta`, `ldd`). `program_env` set `OPENBLAS_NUM_THREADS` to the molecule's threads. CREST 3 runs its
  calculations in its own OpenMP threads, and a pthreads OpenBLAS called inside an OpenMP region with more than one
  thread prints that warning on every call. 45 s of CREST at `-T 5` on 544-63-8: 27,192 warning lines (3.3 MB) with
  `OPENBLAS_NUM_THREADS=5`, none (240 lines, 11 KB) with 1. CREST's install notes ask for `OPENBLAS_NUM_THREADS=1`
  "as there may be an ugly warning in the concurrent (nested) parallel code parts otherwise".
  - xtb 6.7.1 (`--opt`, `--grad --alpb water`) and tblite 0.6.0 (`run --grad`) from the same environment print no
    warning with 5 BLAS threads: their BLAS runs outside their OpenMP loops, and xtb's docs recommend
    `OPENBLAS_NUM_THREADS=<ncores>`. They keep their thread caps.
  - The Mac's CREST (the fork's build) links an OpenBLAS built with `USE_OPENMP`: no warning, and inside CREST's
    threads it already runs one thread.
- **The fix:**
  - `crest.child_env` adds `BLAS_ENV` = `OPENBLAS_NUM_THREADS=1` (natively and through WSL; `WSLENV` forwards it).
    `OMP_MAX_ACTIVE_LEVELS=1` was already set. `GOTO_NUM_THREADS` is not needed: OpenBLAS reads
    `OPENBLAS_NUM_THREADS` first.
  - The WSL wrapper sends stdout and stderr to `$QUANTABENCH_WSL_LOG` when it is set (`exec >file 2>&1` before the
    final exec, so the PID, the priority wrapper and `.qb_pid` are unchanged). `run_program(program_log=...)` sets it
    for a program in a folder inside WSL; CREST passes `crest.out`. When the program ends or is killed at the time
    limit, `wsl_scratch.output_tail` (one awk pass inside WSL) appends to the Windows log: the first 200 and the last
    2,000 lines, 1 MiB at most (a quarter for the head), lines cut at 2,000 characters, runs of identical lines as one
    line and "[QuantaBench: the line above repeated N more times]", and one line saying how much was left out.
    Above 16 MB of output the run's log gets a WARNING. A failure brings `crest.out` back whole when it is under 8 MB
    (the existing rule for small files); keep_scratch brings everything.
  - Through WSL with `crest_wsl_scratch = off`, or natively, the output still goes through the pipe (the BLAS fix
    alone stops the flood there).
- **On the workstation** (544-63-8, tetradecanoic acid, 12 rotatable bonds; GFN-FF `--quick`, `-T 5`, nice 19; other
  agents were using the machine, so single timings scatter):
  - Two lanes at once, as in the batch, same start geometry, main's way (5 BLAS threads, output through wsl.exe to
    NTFS) next to the branch's, twice: 272 s vs 184 s and 157 s vs 123 s. Main's CREST had 9 threads and kept about
    8.5 cores busy on a 5-thread lane (1,144 CPU-s vs about 500 in round 2): OpenBLAS's own threads on top of CREST's.
    Its log grew at 0.6 MB/s (165 MB and 98 MB), through about 3,500 writes a second by wsl.exe (177 bytes each).
    The branch's lane: no write by wsl.exe while CREST ran, `crest.log` 0 bytes until the end; CREST's whole output
    74-120 KB.
  - Best GFN-FF energy of the ensemble: -4150.225 / -4150.226 kcal/mol (main) and -4150.225 / -4149.484 (branch); one
    lane at a time, 5 BLAS threads -4149.592 / -4150.082, 1 thread -4150.084 / -4150.225. The batch (2026-11-20)
    found -4150.225. Same spread either way: single-threaded BLAS does not slow CREST or change what it finds.
  - The smoke job through QuantaBench with the branch (one lane of 5 threads, the batch's protocol, background
    priority): CREST 107 s (the batch: 140 s with a second lane running), 1,130 conformers, `crest.log` 0 bytes while
    CREST ran (`crest.out` inside WSL: 23 KB, 527 lines, no warning, at the last look before CREST ended), the note
    "CREST scratch: WSL /dev/shm". The lowest GFN2 conformer: -1426.75296 eV, 0.17 kcal/mol below the batch's
    (-1426.74561).
  - The machine's total disk writes could not isolate CREST: other work wrote 2-400 MB/s while these ran. One lane at a time:
    4.9 MB/s on average with the flood through NTFS, 4.3 with the same flood inside WSL, 2-4 idle; during the smoke
    job 4.1 MB/s (317 writes/s). The per-process numbers above are the clean measure.
- **Tests:** `tests/test_crest.py` (the env natively and through WSL, xtb's unchanged, `program_log` passed),
  `tests/test_wsl_scratch.py` (CREST writes `crest.out` in its WSL folder and gets one BLAS thread; the same line
  1e6 times; 1e6 numbered lines; long lines and the byte bound; the time limit; no folder inside WSL; a CREST that
  prints the warning 1e6 times (123 MB) and fails: the kept `crest.log` has 4 lines and `crest.out` stays behind).
  The scripts ran against the real WSL too (mawk; 122 MB summarized in 0.3 s).

## 2026-11-22: programs never outlive QuantaBench; probes can't hang (ENG-3, branch `feat/eng-3-process-robustness`)
- **The problem** (the 2026-11-01 review's leftovers): a GUI or CLI that crashed or was ended in Task Manager left
  xtb, CREST, MOPAC or Psi4 running, with nobody to stop them; on Windows `subprocess.run(timeout=...)` in the version
  probes could block past its timeout when a launcher's child kept the pipe open; the conda scan took the first
  environment in alphabetical order, not the newest program; the GUI's first start ran the `--version` probes on the
  GUI thread.
- **Windows** (`quantabench.proctree`, ctypes, no new dependency): `start` creates the program suspended, puts it in a
  job object of its own with `JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE`, then resumes it (`NtResumeProcess`), so nothing it
  starts escapes the job. `run_program` and tblite's CPCM helper start their programs this way; `release` closes the
  job when the program has ended (ending what it left behind), `_kill_tree` terminates the job first (it also reaches
  a child whose parent has exited, which `taskkill /T` misses). The usage meter reads the same job's accounting instead
  of making one of its own. Lanes are adopted into one kill-on-close job of their parent (`Job.adopt`; each lane's
  programs are in jobs nested in it). No other limit is set: the run priority is untouched.
- **What WSL does** (measured on the workstation, WSL 2, kernel 6.18, `scratch/eng3/wsl_probe*.py`):
  - wsl.exe starts helpers of its own: a second wsl.exe, wslhost.exe and two conhost.exe, all its children, so all in
    the job (and the "launcher's child holds the pipe" case of the probes).
  - When wsl.exe is ended, WSL hangs up the Linux session (SIGHUP): an ordinary program ends within a second or two;
    one that ignores SIGHUP (`nohup`) or runs in another session (`setsid`) does not. So the old note that killing
    wsl.exe never reaches the Linux side no longer holds, but it is not enough on its own.
  - Closing wsl.exe's stdin pipe reaches the Linux side as EOF.
- **The guard** (`external.WSL_GUARD`): a `wsl:` program runs as `sh -c WSL_GUARD sh -c WSL_WRAPPER prog args`, with
  wsl.exe's stdin a pipe QuantaBench holds open and never writes. The program runs in the background in the guard's
  process group; a watchdog subshell (ignoring INT/TERM) kills the whole group, SIGTERM then SIGKILL 2 s later, on
  WSL's hang-up or at the lifeline's EOF (QuantaBench died but wsl.exe lived on: no job). When the program ends, the
  guard stops the watchdog, sends SIGTERM to what is left in its group (CREST's xtb after a cancel: ENG-2's note) and
  exits with the program's code. `kill -TERM -$$` can only reach the guard's own group. `.qb_pid`, the cancel through
  it and the run priority's `nice`/`ionice` (in `WSL_WRAPPER`) are unchanged. `stdin_text` programs get no guard.
- **Probes** (`proctree.run_probe`): output to temporary files (no pipe to wait for), the program started like
  `start` (job on Windows, its own session on POSIX), the whole tree killed when it exits or times out. Used by
  `_probe_version`, `python_module_version`, g-xTB's start check, `md.bench`'s `lmp -h` and the WSL cancel helper.
  A program that prints its version and then hangs now gives its version.
- **Conda scan:** every environment that has the program is a candidate; the newest version wins, read from
  `conda-meta/<package>-<version>-<build>.json` (nothing runs; `ProgramSpec.conda_package` when the package name is not
  the program's: openbabel, ambertools), else the version cache; the first in the old order among equals.
- **GUI first start:** `MainWindow.__init__` builds the window inside `external.deferred_probes()` (no probe on this
  thread; an uncached version comes back as "" and MOPAC/g-xTB treat it as available for now), then `_probe_programs`
  runs `external.probe_versions` in a worker for xtb, CREST, g-xTB and MOPAC and relabels the engine lists. Every later
  start has the versions on disk and runs nothing.
- **Not done (POSIX):** no job objects there. Cancels, time limits and dead lanes were already covered (sessions, the
  lanes' program registry); a GUI or CLI killed outright still leaves a running native program until it ends. A
  lifeline guard like WSL's would work there too, but it changes which PID the usage meter samples; not needed now.
- **Tests** (`tests/test_proctree.py`, `test_external.py`, `test_gui_engines.py`): probes bounded with a child that keeps
  stdout open (all OSes); Windows: the job, a kill that reaches an orphan, a stand-in GUI killed outright with its
  engine and grandchild ending, an adopted lane, and through the real WSL a program and child that ignore SIGHUP
  ending when the GUI is killed, with the job and with only the lifeline; Linux: the guard's lifeline through a
  stand-in wsl.exe, its exit code and leftovers; the conda scan; deferred probes and the GUI's start-up worker.
- **On the workstation:** `tests/test_proctree.py` 10 passed (both real-WSL cases included); the real xtb tests (5)
  and the real CREST GFN-FF search through WSL pass. A real CREST search through WSL (decanol, GFN-FF, 2 threads)
  cancelled after 12 s, and again in a process killed outright after 12 s: nothing left running in its folder inside
  WSL (5 s after the kill). With the job switched off (the stand-in GUI's `QBTEST_NO_JOB=1`, the behaviour before),
  the stand-in engine and its grandchild outlive the killed GUI and the test fails. The full suite (offscreen Qt and VTK): 1,811 passed; the 22 failures also fail on `main` or
  pass alone (BACKLOG TEST-WIN-1).
- **Merged after CREST-LOG-1** (#47): a `wsl:` program now runs as `sh -c WSL_GUARD sh -c WSL_WRAPPER prog args`
  where `WSL_WRAPPER` also sends the output to `$QUANTABENCH_WSL_LOG` when it is set; the guard's stdout and stderr
  stay on wsl.exe's pipe. The guard's `wait` printed "Terminated" into the run's Windows log when a program was
  stopped (cancel, time limit); CREST-LOG-1's time-limit test caught it. `wait $p 2>/dev/null` keeps that line out;
  the exit code is unchanged.

## 2026-11-22: Settings > Compute, Spartan's Jobs tab (SETTINGS-1, branch `feat/settings-1-compute`)
- **What Spartan's Jobs tab has that the Compute tab lacked:** the "12 cores detected (24 logical)" line, and a short
  front page. The tab now opens with "This computer: N cores, M logical" (`settings_dialog.cores_line`: the
  detection report's `cores_text`, so Apple Silicon shows its performance cores; psutil before the report arrives).
- **The Expert box** (a folding section, closed by default and remembered per machine like the others) holds the lane
  spec, GPU linear algebra and dxtb on the GPU. Its header counts the ones not at their defaults ("2 changed", the
  tooltip names them), so a hidden non-default is still visible.
- **Lanes without the spec syntax:** *Molecules at once* lists Automatic, one at a time and 2 to the physical cores;
  any other spec (GPU lanes, threads per lane, more lanes than cores) shows as *Custom*, and choosing Custom opens the
  Expert box. Both controls edit the one value, this machine's `dist.machine_lanes` entry.
- **Same values as the job dialog and the Machines dock** (checked): the job dialog starts from
  `BuildConfig.from_settings` (`priority_for`, `free_threads_for`), the Machines dock and `machines set` from
  `priority_for(machine)` / `lanes_for(machine)` and save through `update_machine`, which stamps each change in
  `dist.machine_updated` for the SyncThing conflict merge. The dialog did not stamp, and it wrote the lane spec back
  on every OK: a lane change the Machines dock saved while the dialog was open was lost. Now the dialog writes the
  spec only when it changed, and stamps its per-machine changes the way `update_machine` does.
- The job dialog's note pointed at "Settings > Resources" (the tab's old name).
- Tests: `tests/test_gui_settings_compute.py` (5: the cores line, the Expert box and its count, the two lane
  controls as one value, a round trip read back through `BuildConfig`, `control.machine_lines` and a new dialog, and
  the Machines dock's newer values kept). Screenshots: `docs/dev/screenshots/SETTINGS-1/compute_*.png`.

## 2026-11-22: Settings > Controls, key bindings with presets (UI-9, branch `feat/ui-9-controls`)
- **Why:** Brandon asked to reconsider every key binding (without copying Spartan's for IP reasons) and to add
  Controls to Settings: a QuantaBench default, keymaps from other programs and Spartan's as options, reset and rebind.
- **The registry** (`gui/keymap.py`): every command with a key is a named `QAction` (`objectName` = its name in
  `SPECS`: title, category, default keys as `StandardKey` or portable text, scope). Scopes (window, views, 3D view,
  2D view, Molecules dock, table, Methods guide) give where a key works and which keys conflict (`scopes_overlap`).
  The modules that set keys (main window, workspaces, project, review, jobs, clipboard, pop-out, the views, the table,
  the Methods guide) bind named actions; the 3D view's VTK keys became actions with a `KeyDispatcher` on the VTK
  widget, and `dispatch_key` runs a view's keys when Qt's shortcut map did not (an inactive window, as in tests).
- **Default keymap** chosen from Qt's standard keys, Apple's HIG and Microsoft's keyboard guidelines plus
  QuantaBench's logic; written up with a full table in docs/CONTROLS.md. Changes: Open project Ctrl+Shift+O (no
  Ctrl+Alt: AltGr), Open run folder Ctrl+Shift+R, Close project Ctrl+W, Help = the platform's key, workspaces ⌥⌘1-5 on
  macOS, ⌘. cancels on macOS, plain keys only in the structure views (arrows step conformers and molecules, Space
  plays, + - zoom, Ctrl+arrows turn the 3D view, Esc / Ctrl+A on atoms), Edit > Find a molecule.
- **Presets** (key assignments only, from public docs): Avogadro 2 (avogadro.cc), VMD (User's Guide, Hot Keys),
  Spartan (the Spartan'26 manual's text: PgUp/PgDn/Home/End, Ctrl+V; its menu accelerators are only in pictures).
  PyMOL, GaussView and Maestro considered, not built.
- **Settings > Controls** (`gui/controls_page.py`, Tools > Keyboard controls...): preset with sources, searchable table,
  key capture, conflict question (Swap / Clear the other / Cancel), Clear, Reset this action, Reset to QuantaBench
  defaults, Export/Import JSON; applied on OK. Kept per computer in the window settings (modifiers differ by OS).
- **Tests:** `tests/test_gui_controls.py` (16); workspaces, viewer3d and methods-guide key tests moved to the actions.
  Windows full suite (offscreen Qt, `PYVISTA_OFF_SCREEN=true`): 1,818 passed, 20 failed: 14 `test_lanes`, 2 real-MOPAC
  and 3 GUI tests that also fail on `main` there (TEST-WIN-1), and ENG-3's Settings tab list, fixed here; the GUI files
  again after main's merges: 157 passed, the same 3. Screenshots: `docs/dev/screenshots/UI-9/`.
- **Open:** after #39 (UI-4) and #44 (UI-7) merge, bind their actions through `keymap.bind` (names reserved in
  `SPECS`); the mouse is not rebindable. Next: whichever of UI-4/UI-7 lands, then the follow-up binding.

## 2026-11-22: Settings > Build defaults, Spartan's Import Filters and Conformer Rules (SETTINGS-1, branch `feat/settings-1-build-defaults`)
- **Spartan's two settings** (from its manual): the Import Filters remove water from PDB and SD files and HCl from SD
  files; the Conformer Rules are Normal, Skeletal or Thorough, and Thorough "considers twist-boat conformers of
  six-membered rings (in addition to chair conformers)". The Import tab (UI-4) already filters files; these are the
  build's own, for every input, and science settings.
- **Build filters** (`standardize.FragmentStrip`, `standardize(strip=...)`): after the cleanup (ionic metal bonds
  disconnected, reionized), before the largest-fragment rule. Water and acids are the import filters' own
  categories (`import_options.fragment_kind`). Counter-ions are named (`NAMED_COUNTERIONS`, 34: alkali and
  alkaline-earth cations, ammonium and alkylammoniums, ethanolammoniums, halides, oxyanions, BF4-, PF6-, acetate,
  formate, trifluoroacetate, mesylate, tosylate) and match by the neutral parent, so triethylamine drawn neutral next
  to an acid is triethylammonium. Other metals are left to the metal-complex rule. The last fragment is never stripped.
- **Where they change a result:** with *Keep largest fragment* on, sodium PFOA hydrate gives the PFOA anion either
  way (only the notes differ); off, the build computes O + PFOA- + Na+ without filters, PFOA- + Na+ with water
  stripped, PFOA- with water and sodium stripped (`tests/test_build_filters.py`). With it on, a named counter-ion
  that is the larger ion is still removed: tetrabutylammonium trifluoroacetate computes the trifluoroacetate.
- **Twist-boats** (`conformers.twist_boats`): each saturated six-membered ring of the 5 lowest MMFF94s conformers is
  held at the twist-boat torsions (30, -65, 30, 30, -65, 30; three rotations and their mirror images) and optimized,
  then optimized freely. Cyclohexane: +5.9 kcal/mol (MMFF94s). ETKDG already makes some twist-boats at random
  (methylcyclohexane: three within 10 kcal/mol); on trans-decalin-1-ol the thorough pool has 17 conformers against 16
  and more non-chair rings; PFECHS keeps the same five conformers (its twist-boats fall back to chairs or lie
  above the window). Max conformers caps the thorough pool; an acyclic molecule's pool is unchanged.
- **Science fields** `strip_water`, `strip_acids`, `strip_counterions`, `ring_conformers`: defaults are the old
  behaviour, so a run stored before them resumes without a difference (`config_differences` compares a missing field
  with the default). `strip_counterions` is one sorted string ("potassium,sodium"): `BuildConfig.from_settings`
  sorts it and drops unknown names, the worker refuses unknown or unsorted ones, so two machines never differ by
  spelling. A worker from before this change refuses the fields as unknown rather than computing without them.
- The review (advisor) prepares molecules with the same filters (its cache key includes them) and lists them.
- Tests: `tests/test_build_filters.py` (12), `tests/test_gui_settings_build.py`, and
  `test_worker.py::test_build_filters_travel_to_a_worker` (a worker over HTTP). Screenshot:
  `docs/dev/screenshots/SETTINGS-1/build_defaults_tab.png`.

## 2026-11-22: Settings > Lookups, Spartan's URLs and Databases (SETTINGS-1, branch `feat/settings-1-lookups`)
- **Templates** (`quantabench.lookups`): `%inchikey`, `%inchi`, `%cas`, `%smiles`, `%name`, replaced longest first
  (`%inchikey` before `%inchi`) and percent-encoded. The structure keys are of the record as drawn, all fragments
  (potassium PFOS has its own InChIKey), which is what the databases index. The CAS RN comes from a posted field named
  like CAS, then any field, the id or the name that is a CAS RN as a whole (`pubchem.cas_numbers`, check digit).
- **Defaults**, checked where the site allowed it: NIST `cbook.cgi?ID=335-67-1` shows PFOA; CompTox
  `dsstoxdb/results?search=` is the dashboard's own search link; PubChem `#query=` is its search page. nmrshiftdb2
  documents InChI only for its data export (`exportcmlbyinchi`, 13C, `format/jcamp`), and its site refuses robots,
  so that template (in Turbine's query form) is unverified: Spartan's own NMR template would settle it.
- **Menu** (`gui.lookup_menu`): the molecule list's right-click menu has *Look up* with one action per template
  (the URL as tooltip), greyed out with "(no CAS RN)" where a value is missing, and *Edit lookups...*.
- **PubChem cache:** `ResponseCache.max_age_s` makes an answer older than the maximum age a miss (fetched again and
  replaced); offline mode reads it anyway (`stale_ok`). `default_cache_path` takes Settings > Lookups' folder after
  `QUANTABENCH_CACHE_DIR` (the tests' own) and before the platform's. A client made with its own `ResponseCache`
  keeps that cache's age unless given one.
- Tests: `tests/test_lookups.py` (6), `tests/test_gui_settings_lookups.py` (2). Screenshots:
  `docs/dev/screenshots/SETTINGS-1/lookups_tab.png`, `lookup_menu_*.png`.

## 2026-11-22: the Simulate workspace design (RES-1, branch `feat/res-1-simulate-design`)
- **Survey** of LAMMPS-GUI, VMD + QwikMD, CHARMM-GUI, OpenMM-Setup, Materials Studio (Forcite, Amorphous Cell),
  MAPS, SAMSON, Packmol/moltemplate and OVITO, plus OpenFF Interchange/NAGL and RadonPy, over system building,
  force fields, protocols, run control, live monitoring and analysis. Sources are the tools' own pages, fetched on
  2026-11-22. The commercial tools' vendor pages give feature lists only.
- **The design** (`docs/SIMULATE_DESIGN.md`) keeps the runnable folder as the product and makes MD runs jobs of
  their own kind, made of segments: one engine process each, ended by a pause, a time window, a move to the GPU or a
  crash. Pilot B's hand-written resume and the MacBook's deadline stop were the reason. LAMMPS first, OpenMM with
  OpenMM-ML in v2/v3. The lessons table uses the final reports of pilots A, B and C (2026-11-22).
- **Found on the way:**
  - LAMMPS' `fix halt` with `is_file()` and `error soft` stops a run cleanly when a file appears, so a pause can
    write a restart file without killing the process.
  - LAMMPS marks `fix smd` as unmaintained and recommends `fix colvars` or `fix plumed`: the flexible steered MD
    should be written on Colvars.
  - Binary restart files are meant for the same executable and platform only, so moving a run between machines
    needs a data file.
- **Open:** 12 questions for Brandon in the doc (DEC-1). SIM-1 stays blocked until he approves.
- **Brandon's first answers (same day), now in the doc:**
  - Splitting across machines (§6): replicas, hand-offs through data files, or GPU + CPU in one machine, with the
    trade-offs. It is v2, gated on a consistency test with pilot A; v1 stays on this computer.
  - A resource-aware scheduler (§7, SCHED-3). The pilots' LAMMPS timing breakdowns show GPU MD is not GPU-only:
    PPPM and the bonded terms on the CPU took 75-86 % of the loop time.
  - A COMSOL-like parameterization builder (§9.1): nodes per component with a resolution, global physics nodes
    with the cutoff as the "screening length", compatibility checks (combining rules, 1-4 scaling, units, a
    cutoff without a tail). Its minimal version goes into SIM-1 v1.
  - LigParGen allowed; σ by default 16 Å + tail on the GPU, with the C6F14 target Freire 2006 and no offsets.
  - Where MD runs live stays open, with the facts: run folders of 131-182 MB, and `.stignore` lines for restart
    files, the STOP file and frames.
  - New BACKLOG items BUILD-CLEAN (a "Clean up" for 2D and 3D) and SCHED-3.

## 2026-11-22: paste, drag-and-drop and Copy as (UI-4, branch `feat/ui-4-clipboard-dnd`)
- **Starting point:** the backlog said "clipboard, drag-and-drop and Copy as: another branch". That branch
  (`feat/clipboard`) was merged on 2026-11-07 (`fa9c962`): ChemDraw CDX/CDXML/MOL/MDLCT paste, Copy as SMILES /
  MOL / CDXML, drops of files and text. This branch builds on it; nothing was started over.
- **Paste takes File > Open's path.** Pasted molecules used to go straight into the list. Now `read_candidates`
  (worker thread) gives `read_raw`-style inputs (`meta` with the reader, 2D/3D and data fields as text), then
  `import_options.choose` and `MainWindow._import_inputs` (worker thread), as for a file. Consequences:
  - A ChemDraw drawing is 2D, so it is converted to 3D on paste (default on), and the Import Options dialog shows
    on such a paste until "Don't ask again". Same as opening a `.cdx` file; a question for Brandon in the PR.
  - A table's other columns can be posted to the molecule list (screenshot `paste_table.png`).
- **New text kinds** (`chem.interchange.detect_format` order: CDXML, MRV, SD, MOL, XYZ, table, lines):
  - XYZ: standard frames (several in a row) or bare `element x y z` lines (an ORCA `* xyz` block), atomic numbers
    allowed, extra columns ignored. Bonds by `rdDetermineBonds` for charge 0 (a radical or ion fails with a
    message); stereo from the 3D coordinates. The id is the comment's first word unless it is a number.
  - Tables: a first line with a SMILES column name (`inputs.SMILES_COLUMNS` or the Pipeline dock's SMILES column)
    split by tab, comma or semicolon; one column with a `SMILES` header works too. `_rows_to_inputs` does the
    rest, so the ID column, the SMILES preference (QSAR-ready, MS-ready) and skipped-row reports match CSV files.
- **Copy as** has seven kinds. "SMILES" is the list's own text (as entered), so it needs no structure: 14,000 rows
  copy in 0.25 s including the selection. The others read structures (`gather_inputs`: inputs in memory, else one
  job-table query per run folder) and run on a worker thread above 200 molecules. Measured for 14,000 PFOA rows
  on the cloud VM: canonical SMILES 1.8 s, SDF 3.8 s (29 MB), InChI 4.8 s, InChIKey 5.6 s.
  - XYZ: the conformer the views show for the current molecule (the conformer table's row), the best conformer
    of other built molecules (read from their folders on the worker), else the input's 3D coordinates, else the
    same ETKDG + MMFF preview the 3D view shows (said in the comment line).
  - Copy as gives extra MIME types where they exist (`chemical/x-daylight-smiles`, `-inchi`, `-xyz`, ...).
- **Right-click menu:** `MoleculeListView.menu_hooks`, a list of callables that fill the menu, so the 3D build
  mode (UI-7) or others can add entries without touching the same lines. Main window untouched.
- **Drops:** the list's viewport now takes drops itself (a `QTableView` takes none by default; the window got
  them through the parent chain before). A folder is a run folder (`jobs.sqlite` or `summary.csv`), a project
  (`.qbproj`), or else the readable files directly in it. Unknown file types go to `open_files`, whose worker
  gives the "Unsupported file type" message (or Open Babel reads them).
- **Tests:** `tests/test_gui_clipboard.py` (29) and `tests/test_interchange.py` (+6). A `_FakeClipboard` stands in
  for the system clipboard (`gui.clipboard._clipboard`), so the copy tests also run where a Windows session has no
  clipboard; the two tests on the real clipboard still skip there.
- **Brandon's answers (same day, second commit):**
  - A ChemDraw paste keeps asking (Import Options) until "Don't ask again". The dialog has a note next to that
    box and the paste log line ends with where to change it: **Tools > Settings > Import** (the Settings action is
    in the Tools menu; its tab is "Import"), one constant `gui.import_options.SETTINGS_PATH`.
  - **Copy molecules** (Ctrl+Shift+C): the selected rows as a tab-separated table (ID, SMILES as entered, Name, the
    posted field columns the list shows), as text and as `application/x-quantabench-molecules`. Paste tries that
    format first and reads it with ID and SMILES as the id and structure columns (a plain table would take a
    posted DTXSID column as the id: `inputs.ID_COLUMNS` puts it first). A copy that went through Excel is text
    only and reads as any table.
  - The key: the Analyze table already uses Ctrl+Shift+C (copy with column titles, in `SheetView.keyPressEvent`).
    A window-wide action would take the key from it, so Copy molecules is a `WidgetWithChildrenShortcut` on the
    Molecules dock. Checked under xvfb with QTest key clicks: Ctrl+Shift+C in the list copies molecules, in the
    Analyze table it still copies cells with titles, Ctrl+C in the list is still Qt's cell copy.
  - For UI-9's keymap: every action is a QAction with an `objectName` (`edit.paste`, `edit.copy_molecules`,
    `edit.copy_as.<kind>`), in `win.actions_by_name`, default keys in `clipboard.DEFAULT_KEYS` only. The Molecules
    box's Ctrl+V check now compares the key with the paste action's current shortcuts, so a rebinding moves it too.
- **Merged after SETTINGS-1's Lookups tab** (#46): `test_ctrl_shift_c_in_the_list_and_in_the_analyze_table` left Shift
  in `QGuiApplication.keyboardModifiers()` (QTest's Ctrl+Shift clicks), so `test_lookups_tab_round_trip`'s
  `selectRow` extended a selection instead of making one and removed nothing. The clipboard test now releases Shift
  and Control before it closes its window.

## 2026-11-22: the model kit's Build mode (UI-7, branch `feat/ui-7-build-mode`)
- **Built as `MODEL_KIT_GUI.md` designed it**, with the differences listed at the top of that note. The view stays a
  view: `MoleculeViewer3D` gained `set_stubs` and `buildClicked`, and `gui/model_kit.py` owns the
  `EditableMolecule`, its `QUndoStack` and the palette. The handlers are plain methods (`click_stub`, `click_atom`,
  `click_space`, `choose`, the tools); the tests call them directly, plus one test that goes through the view's
  VTK-free mouse methods to a projected stub tip, in perspective and orthographic.
- **Undo:** `UndoAdaptor.push` applies the command first and pushes only when it succeeded; the pushed
  `QUndoCommand` skips the `redo()` that `QUndoStack.push` calls at once. A `chem.edit.Command` replays its stored
  snapshot on redo, so undo/redo round trips give exactly the same coordinates (the test compares arrays with
  `np.array_equal`). The stack emits `cleanChanged` while it is destroyed with the window, after its panel's buttons
  are gone: the slot checks `shiboken6.isValid` first.
- **Stub or atom:** the design said stubs first. A stub pointing away from the viewer projects onto its own atom,
  so a click meant to replace the atom attached at the far side; the nearer hit along the ray wins now.
- **Who owns the views:** an open edit, like the Surface Builder. `MainWindow.kit_owns_view()` guards
  `_on_molecule_selected`, `_show_conformer` and `_preview_input`, so the list, the conformer table and the playback
  bar leave the model alone; `end()` gives the views back and shows the selected (or new) molecule.
- **Screenshots:** `QWidget.grab()` cannot read the VTK OpenGL widget offscreen (black). `scripts/model_kit_smoke.py`
  builds PFBA atom by atom and GenX from groups in the real window and pastes the view's own VTK screenshot into the
  window grab; `docs/dev/screenshots/UI-7/`.
- **Seen on the way, also on `main`:** a "Pipeline / Surfaces" tab bar left at the right edge of the 3D view after
  the start-up switch to Build (BACKLOG UI-1b); `test_gui_declutter.py::test_results_dock_folds_for_one_conformer`
  fails in the cloud container under xvfb on `main` as well (dock heights).

## 2026-11-22 (later): the Model Kit as QuantaBench's own design, metals, two layout findings (UI-7, PR #44)
- **Own design.** Brandon asked for the kit not to mirror another program's for IP reasons. It no longer has a fixed
  palette of hybridized atom types:
  - *element*: a common-element row, plus a compact periodic table under "Inorganic and other elements";
  - *geometry*: `edit.geometry_options` lists what the element can take at the chosen charge. VSEPR shapes come from
    the same lone-pair arithmetic as the edit model; for metals, every coordination geometry RDKit accepts that many
    bonds for. The icons are schematics drawn here: dots for bond sites, dashed rings for lone pairs, faint polyhedron
    edges.
  - *Charge* and *Bond to it*: "=O" is now O, terminal, Double.
  - The fragment menus have new names.
  - The named types stay as an API (`edit.atom_type`, short names in the geometry list), but the 19-type list and
    its order are gone.
- **Metals.**
  - `COORDINATION` geometries with `IDEAL_SITES`. Sites are fitted to existing bonds by Kabsch over all assignments
    (at most 720 for an octahedron with five bonds).
  - Metals have no lone pairs and no hydrogens on open sites. They are perceived by degree when a molecule is
    loaded (four neighbours with one pair opposite: square planar).
  - Under UFF, RDKit leaves a six-coordinate metal's hybridization unspecified, and UFF typing then fails.
    `_set_metal_hybridization` sets it from the geometry, and `_uff_fallback` tries the metal's other types when UFF
    has none for the chosen one (square-planar Cu, trigonal-bipyramidal Fe).
  - **The square-planar bug:** UFF's angle parameter for Pt is 90°, but RDKit special-cases only octahedral centres.
    The general cosine term for θ₀ = 90° is K/4 (1 + cos 2θ), whose maximum is at 180°, so trans ligands sat on an
    unstable point. A symmetric NiCl4 stayed put, while cis-PtCl2(NH3)2 folded to 49-108°. Trans pairs are now held
    at 179-180° (`UFFAddAngleConstraint`), and the result is 90° and 179°. Test: mixed-ligand Pt, with and without
    the relax.
- **UI-1b is not a bug in the app.** The stale tab bars showed only when a script pumps `processEvents()` without
  `DeferredDelete`; a real event loop shows none. Hiding the bars by hand crashed Qt (gdb: `QWidget::ensurePolished`
  under `QMainWindowLayout::animationFinished`, reached from a deleted widget's animation), so that fix was dropped
  and the smoke script now pumps events as the tests do.
- **The declutter test was a real race.** `ResultsFolder._record` runs from `singleShot(0)` and stored whatever height
  the dock had then. On a slow loop, the test's resize to 360 px came first, so unfolding restored 190 px over the
  user's height. A traced run showed `[record] height=360 folded_to=360`, then `[unfold]`. It now records only a
  height below the one before the fold.
- **Shortcuts.** `gui/action_ids.py` names the actions (`view.mode_*`, `edit.undo`, `edit.redo`, `build.model_kit`)
  and holds their default keys. Undo and Redo are the platform's standard keys (plus Ctrl+Y). None of the keys were
  chosen to match another program; Ctrl+4 continues QuantaBench's Ctrl+1 to Ctrl+3 mouse modes.
- **Merged after UI-4** (#39): Edit > Undo / Redo now come before UI-4's Paste, Copy molecules and Copy as, so
  `test_molecule_list_context_menu_and_edit_menu` expects them first.
- **macOS CI after that merge:** `test_pipeline.py`'s tests with a stand-in gfn1-xtb failed twice at the memory guard
  (2.4 GB in use against a 2.4 GB budget, the runner's free memory: more GUI tests run before them in one process).
  They test conformer failures and the CPU fallback, not the guard, so they now run with it off (`NO_GUARD`).

## 2026-11-22: UI-9 with UI-4 and UI-7 merged (branch `feat/ui-9-controls`, PR #50)
- After #39 (UI-4) and #44 (UI-7) merged, `main` was merged into the branch and their actions moved onto the keymap:
  `clipboard._named_action` binds through `keymap.bind` (Copy molecules in the Molecules dock's scope; `DEFAULT_KEYS`
  removed, `default_shortcuts` reads `SPECS`, which gained the canonical-SMILES Copy as); UI-7's `gui/action_ids.py` is
  gone (its names were the registry's already); Build > Minimize is the action `kit.minimize` and the Minimize
  button's tooltip shows its key. No literal shortcut is left outside `keymap.py`.
- A crash found on the way: with the Model Kit's dock, `test_gui_workspaces` crashed in Qt after other GUI modules
  (gdb: a dock tab bar retired with deleteLater was destroyed under its running move animation, whose end shows the
  half-deleted widget). `WorkspaceManager` now restores and applies layouts with `QMainWindow` animations off.
- Tests: cloud (xvfb) the GUI files, viewers and `test_edit`: 317 passed. Windows full suite (offscreen Qt,
  `PYVISTA_OFF_SCREEN=true`): 1,899 passed, 23 failed, all TEST-WIN-1: 14 `test_lanes`, 2 real-MOPAC, 3 GUI (also on
  `main`), and the memory guard late in a full run (`test_vibrations` x3, `test_pipeline::test_gfn1_xtb_real`; alone
  they pass, 23 of 23).

## 2026-11-22: the lifeline guard for native programs on macOS and Linux (ENG-3b, branch `feat/eng-3b-posix-lifeline`)
- **Why:** Brandon asked for the same watchdog on the MacBook. Until now a GUI or CLI killed outright there (SIGKILL,
  a crash) left its xtb, CREST, MOPAC or Psi4 running until they ended; only cancels, time limits and dead lanes were
  covered.
- **How:** `run_program` starts every native POSIX program as `/bin/sh -c GUARD /bin/sh -c STACK_WRAPPER prog args`
  in its own session, with stdin a pipe it holds open: the guard `wsl:` programs got in ENG-3 (`WSL_GUARD` is now an
  alias of `GUARD`). When the process holding the pipe dies, the kernel closes it, the watchdog reads EOF and kills the
  program's process group (SIGTERM, SIGKILL 2 s later).
- **What changes for the caller:** `proc.pid` is the guard's (the group's leader, so cancels and the lane registry's
  `killpg` work as before). The guard ends as the program did: its exit code, or the same signal re-raised (`-9`,
  `-11` still reach `ProgramRun.returncode`). The program's stdin is /dev/null, as before. The usage meter samples the
  largest resident set among the guard's descendants (the program and what it starts, `ru_maxrss`'s meaning); the CPU
  time comes through the guard, which waits for the program. A program given `stdin_text` runs without the guard.
- **Tests:** the hard-kill test (a stand-in GUI SIGKILLed, its engine and grandchild end) now runs on POSIX too, and
  fails with the guard switched off; exit codes and signals; the meter's sampled peak (a larger child first, so
  `ru_maxrss` cannot set it). The fake CREST in `test_telemetry.py` killed `os.getppid()` to stand in for a dying lane;
  under the guard its parent is a shell, so it walks up to the lane. On the MacBook (a temporary clone): the targeted
  tests pass (the load sampler test fails there on `main` too, under load), and a real xtb MD run and a real CREST
  search in a child process killed with SIGKILL ended 2 s later, guard and all.

## 2026-11-22: SETTINGS-1 follow-ups (branch `feat/settings-1-followups`)
Brandon's answers on PRs #40, #45 and #46: keep a salt's counter-ion as a separate entry; cap Automatic lanes at the
physical cores; check whether Thorough ring conformers should seed from more than 5 conformers.
- **Salts** (`chem.salts`, `BuildConfig.counterion_entries`):
  - The input list is expanded once, before `jobs.run_resumable` takes its chunk and in `pipeline.run`, so the
    entries depend only on the list and the settings: every machine of a grid makes the same ones, and a resume with
    the same list adds none.
  - Counter-ions are the fragments the build removes (`standardize(info=...)`, after the build filters) that are
    ions or named counter-ions. Water, a copy of the kept ion and neutral molecules are left out. HCl counts, as
    chloride.
  - Entries are de-duplicated by the InChIKey of the fragment as drawn, also against the list's own single-fragment
    inputs.
  - Each entry's id is `<first record>_<formula>`, cut to the worker's 60 characters. Its `counterion_of` lists every
    record it came from (`;`), and it copies the posted fields of the first record.
  - The GUI gives an entry a row when its result arrives.
  - No new counter-ion names ("keep what we have for now").
- **Lanes:** `plan_auto` already gave one lane per physical core for most engines. The 2-thread lanes of external
  programs could exceed the physical cores on a machine with more than two threads per core; now every automatic plan
  stops at the physical cores. `parse_lanes` already refused more lanes than logical threads; `plan_text` now
  adds a note when a typed spec runs more lanes than physical cores. The coordinator relayed the workstation's MD and CREST
  measurements: flat scaling past ~6-8 threads per job.
- **Twist-boat seeds**:
  - **What the sources say.** Spartan's manual: Thorough "considers twist-boat conformers of six-membered rings (in
    addition to chair conformers)". Wavefunction's conformer FAQ: twist-boats "are unlikely by default", and its
    FINDBOATS keyword samples them. Wang, Witek, Landrum and Riniker (J. Chem. Inf. Model. 2020) add small-ring torsion
    potentials to ETKDG. None says how many conformers to start twist-boats from.
  - **The check.** 45 molecules with a saturated six-membered ring, sampled from the QSAR table (seed 7; 38 with one
    such ring, 7 with 2-4; at most 40 heavy atoms). Each ran gas MMFF94s (normal, thorough with 5 seeds, thorough with
    20), then AIMNet2 on the 20 lowest of each thorough pool, ranked by the refinement. On the workstation, 12
    processes at below-normal priority, about 45 min.
  - **Results:**
    - 20 seeds gave a larger force-field pool for 30 of 45 molecules, with new conformers among the 20 lowest for 27.
    - The lowest force-field energy dropped for 6, by 0.07-4.85 kcal/mol.
    - After the refinement the best conformer changed for 6 of 45, always to a lower one: 0.11-2.83 kcal/mol lower,
      heavy-atom RMSD 0.47-2.59 Å. These were mestranol, progesterone, medroxyprogesterone, a hydroxy-keto
      steroid (53-05-4), hydroquinine and cinchonamine: all fused polycyclics. No monocyclic molecule changed.
    - Cost per molecule: force field median 6.3 s with 5 seeds against 15.6 s with 20 (2.6x in total), refinement
      +20 %.
  - **Decision.** The default is now 20 (`TWIST_BOAT_SEEDS`, `twist_boat_seeds`, Build defaults > *Twist-boat
    seeds*, `--twist-boat-seeds`), as an advanced science setting.
    - It matters only with Thorough (`_ONLY_WITH`).
    - A Thorough run stored before it ran with 5 (`LEGACY_DEFAULTS`).
    - Not tested: more than 20.
- Tests: `tests/test_salts.py`, plus additions to `test_build_filters.py`, `test_gui_settings_build.py` and
  `test_lanes.py`.

## 2026-11-22: lane plans fit the free memory (MEM-1, branch `fix/mem-1-lane-plan-free-memory`)
- **Why:** the workstation ran short of memory during batch runs. Its hardware monitor's log (one sample a minute,
  2026-11-08 to 11-22) shows the lowest free memory, under 1 GB, during the Psi4 tranche batches of 11-12/13 (five 4 GB
  Psi4 lanes). Other programs use about 20 of its 31.2 GB, while the lane plan sized the lanes on 0.75 x 31.2 GB = 23 GB.
- **The change:** `lanes.plan_auto` caps the lanes by `min(0.75 x RAM, available - 2 GB)` (`lane_memory_gb`; the
  available memory at the plan is `HardwareReport.ram_available_gb` and `cpu_report()`'s). With 11 GB free, that batch
  plans one 4 GB Psi4 lane, not five. A report without the field plans as before. The reason says
  `capped by memory (11 GB free of 31 GB)`.
- **WSL** (measured on the workstation): the VM's default cap is half the RAM (15.2 GB there), with 4 GB of swap, and
  it shuts down when idle (`vmIdleTimeout`, 60 s). A GFN-FF CREST search through WSL took about 0.05 GB of WSL's
  available memory and under 100 MB of /dev/shm. Microsoft documents `autoMemoryReclaim` (`[experimental]`, default
  `dropCache`). /dev/shm is not cache: it is freed when QuantaBench removes the job folder.

## 2026-11-22: FIX-8, a cancel reaches a paused job (branch `fix/fix-8-cancel-paused`)
- **Found** when CREST-RUN-1's water phase was restarted on the workstation alone: `grid cancel` on the old grid
  printed "job d348feda1d4b paused" for the MacBook's share and "cancelled" for the other one. `JobManager.cancel`
  changed queued and interrupted jobs to cancelled and asked running ones to stop; a paused job (DIST-7: its batch
  stopped by a pause with drain, molecules left) matched neither branch, so the call only logged "cancel requested".
  `set_paused(False)` requeues every paused job, and the MacBook's pause was its time window's, which lifts itself at
  02:00: the old share would have started again there.
- **Fix:** `cancel` treats "paused" like "queued" (state, finish time, `cancel_requested`, inputs dropped, job list
  saved), then, outside the lock, `_finish_run_folder`: the job's batch is not running, and its worker.json still said
  "paused" from the end of that batch. That is the same step a job cancelled while the worker was down gets at start.
- **Test:** `test_a_paused_job_can_be_cancelled` (stand-in molecules of 0.25 s, a real worker over HTTP): pause with
  drain, the job becomes paused, cancel returns "cancelled" with a finish time, `paused_jobs` is empty, the run
  folder's worker.json and the saved job list say "cancelled", and after a resume nothing starts in a second. Without
  the fix it fails at the first check. `test_machine_control.py`, `test_worker.py` and `test_work_sharing.py`: 74
  passed (Linux).

## 2026-11-23: long-range settings for slabs (MD-LR, branch `feat/md-lr-slab-defaults`)
- **The ask** (Brandon, 2026-11-22): options for the long-range method, the grid and the "screening length" (the LJ
  cutoff), and recommendations based on the setup. Background read first: the pilot A/B/C reports and summary, the
  mesh check (2026-11-22), A-fine's README and logs, the split-test plan and the literature review (2026-11-22).
- **Slab-safe pppm/disp, by rule rather than by accuracy.** Two ways were possible: A-fine's accuracies
  (`force/disp/real 1e-5`, `force/disp/kspace 2e-5`) or an explicit G and mesh. The explicit rule won: LAMMPS'
  estimate assumes a uniform density (a slab's vacuum dilutes it, which is how A got 2 x 2 x 8), it gave A-fine a
  different G in the bulk (0.2375) and the slab (0.2305), and a rule can be checked before a run. G·rc = 2.77 and
  h·G = 0.52 are A-fine's slab values; with A's box they give A-fine's 18 x 18 x 90 exactly. The mesh is computed in
  the input (`mesh/disp $(ceil(lx/v_disp_h):%.0f) ...`) after `read_data` and again after `change_box`, so it follows
  the real box (lattice or Packmol start, NPT, `-var vacuum`). Checked with the PyPI LAMMPS (22 Jul 2025): pppm/disp
  accepts `gewald/disp` + `mesh/disp` without the two accuracies, rounds a requested 53 up to 54 (products of 2, 3, 5;
  `disp_mesh` does the same), re-reads the mesh after the box opens (hexane smoke slab: 12 x 12 x 9 in the bulk box,
  12 x 12 x 54 after), and `in.run` (bulk, `clear`, slab) runs with the index variables defined in both.
- **Recommendations from the pilots, checked against the reports:** GPU → 16 Å + tail (B: 11.71 ± 0.30 vs Tsige &
  Grest 11.25; 21.0 ns/day on GPU + 6 threads); CPU only → converged pppm/disp (6.6 ns/day on 8 threads in the mesh
  check's benchmark; 16 Å on the CPU ran at 3.9 on 4 threads); reference values → converged pppm/disp; a warning for
  12 Å slabs (C: plateau −4.7 %). Bulk → 12 Å with LAMMPS' homogeneous tail: A-fine's finished 1 ns NPT averages
  1.6720 ± 0.0013 g/cm³ (last 0.8 ns, 10 blocks, computed here from its `bulk_density.txt`), the same as B's 1.6719
  and C's 1.6714 with the tail, so A's 1.6645 was the coarse mesh.
- **Two numbers in the brief that the reports don't back:** B's GPU + CPU speed is 21.0 ns/day in its report (20.98),
  not 24; and the CPU comparison (6.6 vs 3.9 ns/day) is 8 threads against 4. The table uses the reports' numbers
  and says the thread counts.
- **The CLI's default is now the recommendation** (`--long-range auto`). On a machine whose LAMMPS has the GPU
  package (the workstation's installer `lmp.exe`), a plain `md liquid-slab` writes a 16 Å cutoff folder; on the Mac
  or in CI, pppm/disp. `--gpu yes|no` states the machine that will run the folder when it is not this one. The
  Python default (`LiquidSlabConfig()`) stays `ewald` with the slab-safe settings.
- Nothing on the workstation or the Mac was touched (A-fine, the GAFF2 slab and the GPU check kept running); A-fine's
  logs and `bulk_density.txt` were only read.

## 2026-11-23: a small slab MD benchmark (MD-BENCH-2, branch `feat/md-bench-2-small-slab`)
- **The ask** (Brandon, 2026-11-23): a benchmark for the MD section, with a smaller simulation. After MD-LR (#52) the
  cost of `ewald` depends on the slab box (pppm/disp's mesh follows the box, vacuum and all), so the bulk cubes of
  MD-BENCH-1 no longer time what a σ run does.
- **The box.** 190 C6F14 (3,800 atoms) in the pilot's 40 x 40 Å lateral box, ~39 Å of liquid and half that of vacuum
  on each side. Why those proportions: every `md liquid-slab` size has box / liquid = 2 (40 or 50 Å lateral, 100 Å
  of liquid, 2 x 50 Å of vacuum), so with the same ratio the dispersion mesh per atom is the pilot's (18 x 18 x 36
  for 3,800 atoms against 18 x 18 x 90 for 9,780: 3.07 against 2.98 points per atom) and ns/day scales by the atoms.
  50 Å of vacuum on a 39 Å slab would have given 1.8 x the pilot's mesh per atom. The lateral edge keeps 16 Å
  cutoffs legal (> 33 Å). What it does not match: a 39 Å slab has more of its atoms near a surface than a 100 Å one,
  so its pair work per atom is somewhat lower; `--md-size pilot-slab` is there to measure that once.
- **The slab's records** carry the k-space grids LAMMPS reported and its timing breakdown. Cloud smoke run (PyPI LAMMPS
  22 Jul 2025, 1 thread, 30 s per variant): cpu-ewald 3.96, cpu-cutoff12 5.57, cpu-cutoff16 3.07 ns/day; Coulomb grid
  24 x 24 x 48 and dispersion 18 x 18 x 36 for `ewald` (k-space 29 % of the time), 16 x 16 x 25 for `cutoff12`
  (12 %); box built in 100 s, 207 s in all. Hence `scaled_rate`: the k-space share scales with the box volume when
  the job's box differs in shape (a thinner slab in 2 x 50 Å of vacuum), the rest with the atoms.
- **The MacBook's failure (2026-11-21), what the records show.** Its registry file names the LAMMPS source as "this
  environment (environment variable: C:Users<name>/miniforge3/envs/qb-lammps/bin/lmp not found)": the variable was
  set in a command sent from PowerShell on the workstation, where `$HOME` expanded to the Windows home folder, and the
  Mac's shell dropped the unquoted backslashes. No LAMMPS path for the Mac was in the settings. `find_program` skipped
  the bad value and took the next hit, the venv's PyPI wheel (`.venv/bin/lmp`, a `#!/bin/sh` launcher for a Python
  script that runs the real binary), whose macOS build has "OPENMP package API: Serial": the pilot box's set-up ran on
  one thread. Reproduced here: with such a value in `QUANTABENCH_LAMMPS`, main's `find_lammps` returns the venv's
  `lmp` with the same source string; the branch refuses it.
- **The exit 143** came about 2 minutes after the start (the run's output file on the Mac, read only). 143 is how a
  shell reports a child killed by SIGTERM. QuantaBench was not the sender: it stops LAMMPS only on a cancel (the record
  then says `cancelled`) or at its 3,600 s limit (`timed out`). LAMMPS crashes give SIGSEGV/SIGABRT, memory kills
  SIGKILL. The same session wrote the GAFF2 start script 24 s after the benchmark began and, after it died, looked for
  the benchmark's `log.prep` and for time limits in `bench.py`, so the stop was not its plan. Which process sent the
  signal is not known: the benchmark deleted its set-up folder, logs and all. Here the same LAMMPS version (the Linux
  wheel) on one thread builds that pilot box without error in 273 s, and PyPI's wrapper does not explain 143 on
  its own (on Linux a SIGTERM to the wrapper gives -15, to the binary 241, and the binary is orphaned when only the
  wrapper is killed). Now a failed set-up keeps its inputs and logs, and the reason names the signal (`exit_reason`).
- Nothing was run on the workstation or the Mac besides read-only checks (the Mac's run output, its `.venv/bin/lmp`
  launcher, `/bin/sh` → bash, its conda envs) and the Windows test suite.

## 2026-11-23: MD runs as jobs, SIM-1 PR 1 (branch `feat/sim-1-md-run-jobs`)
- **The ask** (Brandon, 2026-11-23): start building the Simulate workspace; later, default geometries and common
  setups. The design's v1 is two PRs; this is the first: segments, pause and resume, live telemetry, the CLI, MD jobs
  in the queue. Read first: SIMULATE_DESIGN.md §5/§7/§12/§14, MD-LR (#52), and the split test plan (portable
  checkpoints are a data file plus the step; binary restarts only for the same machine and build).
- **LAMMPS facts checked with the PyPI build (22 Jul 2025) before building on them:**
  - `fix halt ... error soft` ends the current run but not the input: the later runs are skipped (the timer is set to
    time out) and the input goes on, so a plain `in.bulk` would have written `bulk_final.data` after a skipped NPT.
    Hence a check after every `run ... upto`: a run that stopped short of its end step writes the pause checkpoint and
    quits. A halt that lands exactly on a stage's end is caught by the next stage's (skipped) run.
  - On a resume, `fix ave/time` with one sample per row writes the start step again at its setup, as does a dump;
    `fix ave/chunk` with 100 samples per block does not (its window would start before the step). So the cut before a
    resume removes the step itself for the first two and keeps it for the third; and pauses land on multiples of the
    output periods (`pause_every`, the least common multiple), else a profile block would be lost.
  - The restart header's flag numbering is not what the source I remembered had: 22 Jul 2025 writes VERSION 0,
    SMALLINT 1, IMAGEINT 48, TAGINT 2, BIGINT 3, UNITS 4, NTIMESTEP 5. The first parser (UNITS 5, NTIMESTEP 6)
    returned None for every file, and the supervisor quietly fell back to the data file: caught in the manual
    end-to-end run. `restart_step` now finds the units string by its content and takes the bigint after it.
  - `write_data` puts "timestep = N" in its first line, so a data checkpoint describes itself too.
  - `jump SELF label` inside `if` works for skipping finished stages in a segment input (`-in file`).
- **End-to-end in the cloud** (540-atom hexane slab, 1 thread): a straight run (two segments), a pause in the slab at
  3,000 and a resume (one pressure-tensor series 0-31,000 every 10 steps, profiles every 100, frames every 500, the
  thermo row at 3,000 identical in both logs), a stop during the slab and a resume from the periodic restart at 3,000
  (83 rows cut, then appended), a pause at the compress/NPT boundary in the bulk and its resume through the `jump`s.
- **GUI:** an MD job starts `quantabench-cli md run|resume DIR` detached (Windows: no console, its own process group,
  out of the caller's job where allowed) and follows `run.json` and `progress.json` every 2 s. It runs beside builds;
  one MD job at a time here, as the design's per-resource rule until SCHED-3. A supervisor started this way logs only
  to `supervisor.log` (its stdout is that file, so it does not echo too). Scripted smoke test under xvfb with
  screenshots: running (0.0074 / 0.207 ns · 62.4 ns/day · ETA 5 min), pausing, paused with Resume enabled.
- **Not changed:** the liquid slab's default dispersion (the design said `cutoff16`; MD-LR's recommendation decides
  it now), `md/bench.py` (MD-BENCH-2 is changing it; only its `find_lammps`, `can_run`, `accelerator_args` and
  `default_threads` are used).
- **Docs:** SIMULATE_DESIGN.md (status approved, §5 as built, §7 Brandon's scheduler clarification, §12 PR 1 as built,
  §14 the recommendations PR 1 takes, §15 setup templates and pre-flight checks), ENGINES.md ("MD runs as jobs"),
  ARCHITECTURE.md, UI_PLAN.md; BACKLOG SIM-1, new SIM-2 and SIM-3, SCHED-3.
- **Windows (the workstation, the installer's `lmp.exe` 4 Jul 2026 on PATH):** the full suite on 38b8953: 19 failed,
  1945 passed, 95 skipped, 2 xfailed, 2 xpassed in 20 min 37 s. The 19 are the ones MD-BENCH-2's run on the same
  machine had this night (14 in `test_lanes.py`, 2 MOPAC, 2 in `test_gui.py`, `test_gui_workspaces.py`'s switching
  test; TEST-WIN-1), none in SIM-1's files. SIM-1's tests with `test_md_liquid.py` and `test_lammps.py`: 66 passed,
  3 skipped (AmberTools; the GPU test), in 2 min 48 s; the supervisor tests ran with the real `lmp.exe`, and the GUI
  test started a detached supervisor from the offscreen window. With `QB_TEST_MD_GPU=1` the CPU-then-GPU test passed
  on the RX 9060 XT (OpenCL, `device_type generic`, 2 threads, below normal, 32 s): one series across the join, the
  potential energy at the join within 1e-4.
- Nothing on the workstation or the Mac was started or stopped (A-fine, CREST's water phase and the GAFF2 slab kept
  running). The tests above ran 540-atom LAMMPS jobs there on 1-2 threads at below-normal priority, behind the
  pytest lock.

## 2026-11-23: OpenMM as a second MD engine, with the Apple GPU (OPENMM-1, branch `feat/openmm-1-openmm-engine`)

Brandon approved keeping both engines and writing the Apple-GPU code for OpenMM, with a note in the engine choice
("OpenMM runs much faster at reduced accuracy"). Built on SIM-1's supervisor (#55) and MD-BENCH-2 (#54), from the
MAC-GPU report's prototype converter (`Runs\mac-gpu-2026-11-23\scripts\bench_c6f14.py`).

- **Converter** (`md.openmm_engine`). Parity with LAMMPS `run 0` on minimized boxes (`tests/test_md_openmm.py`,
  run here with LAMMPS 22 Jul 2025 and OpenMM 8.6.1 from PyPI): C6F14 OPLS-AA at 12 Å (slab, bulk + tail, LJ-PME),
  C6F6 (cvff impropers), GAFF2-like C6F6 and C6F14 (fourier, LB, 1-4 Coulomb 1/1.2; bulk + tail, LJ-PME) and an
  explicit `pair_coeff 1 2`: bonded terms to 1e-6, nonbonded within 2e-4 of its terms, all on the first try. On pilot
  B's slab OpenMM gives 497.80 kcal/mol; LAMMPS 497.40 at its PPPM 1e-5, 497.76 at 1e-6, 497.79 at 1e-7: the
  prototype's 0.4 kcal/mol "mismatch" was LAMMPS' k-space error.
- **σ: what the frames can and cannot do.** Thinning pilot B's own 10-fs pressure series: block error 0.30 mN/m every
  10 or 20 fs, 0.38 every 50 fs, 0.81 every 100 fs, 2.9 every 1 ps, 7.3 every 5 ps (10 ns). The virial decorrelates
  in ~20 fs (g = 2.1 at 10 fs; bond vibrations), so 1-ps frames (the MAC-GPU plan) are ten times less precise than
  pilot B, and dense frames are too big (117 KB each). So the run samples σ itself every 20 steps: two energies at
  the area strained by ±ε at constant volume (atoms moved with the box), a central difference that is the
  Kirkwood-Buff virial. Measured cost on pilot B's slab: M3 Max 84 → 67 ns/day, RX 9060 XT 137 → 90 (mixed).
- **Making the on-the-fly σ equal LAMMPS' virial** (small hexane slab at 8 Å, 101 frames, LAMMPS rerun as reference):
  - Without anything: +1.0 mN/m. Split on one frame (Reference platform, ε = 1e-6): the LJ part agreed to 0.0005; the
    Coulomb part was −0.91 against LAMMPS at PPPM 1e-5, but 1e-6 and 1e-7 gave 23.71 and 23.70 and OpenMM 23.69: the
    LAMMPS side was off. On pilot B's frame LAMMPS' σ at 1e-5 is +0.36 above 1e-6/1e-7 (−239.74 vs −240.09/−240.10),
    and OpenMM's finite difference gives −240.04.
  - A truncated LJ also jumps at rc: pairs crossing it under the strain add an "impulsive" term the force virial does
    not have (+2 mN/m here). A force group that is never integrated adds −U_ij(rc) per pair within rc (zero force),
    which cancels the jumps. The LJ force still jumps at rc, so a central difference is biased in proportion to ε:
    −0.16 mN/m at 1e-3, −0.04 at 2e-4, −0.03 ± 0.04 at 5e-5 (Reference platform: −0.15/−0.03/−0.02). Default ε = 1e-4.
  - So the rerun uses Coulomb k-space at least 1e-6, and the check in `md surface-tension` compares like with like.
    The real-run test (540-atom hexane on OpenMM's CPU platform, paused and resumed) passes with |mean difference| <
    0.3 mN/m over its frames.
- **Runner** (`md.openmm_run`): bulk (minimize, warm-up at 0.5 fs with a 50-fs Langevin, NPT with the Monte Carlo
  barostat) and slab (opened in Python like `in.slab`, `slab_start.data` for the rerun), LAMMPS-shaped logs, the same
  output files, state-XML checkpoints (`stepCount` inside), pause at `pause_every` (now also a multiple of the frame,
  σ-sample and test-area intervals), periodic `state.a/b.xml`, cut and resume through SIM-1's supervisor (DCD frames
  cut by `md.dcd.truncate`). Found on the way: `md run --detach` dropped `--priority` (the detached supervisor ran at
  the settings' priority): fixed.
- **The workstation** (RX 9060 XT, OpenCL, below normal, beside A-fine and CREST): OpenMM sees single, mixed and double; pilot B's
  slab 135 (single), 137 (mixed), 121 (LJ-PME 12 Å, mixed) ns/day; with σ samples every 20 fs 97 / 90. The
  `qb-openmm` environment was created there from `envs/openmm.yml` (and on the MacBook).
- **Validation: pilot B on the MacBook's GPU** (`Runs\openmm-validation-2026-11-23\report.md`): pilot B's own files,
  bulk 1 ns + slab 2 + 10 ns, OpenCL single precision, σ samples every 20 fs, test-area every 200 fs, frames every
  1 ps; `md run --detach` with this branch's code from a scratch copy, 4.6 h (bulk 77.6, slab 67.8 ns/day), ~35 % of
  one core at nice 19 beside the GAFF2 LAMMPS slab. σ raw 8.95 ± 0.53 mN/m (B 9.60 ± 0.30), with the 16 Å tail 11.09
  (B 11.71): −0.65 ± 0.61. Test-area 9.39 ± 0.49, the 1-ps frames' rerun 9.52 ± 2.05. On the fly minus the
  double-precision rerun, same 10,001 frames: −0.10 ± 0.09 (rms 9.1 per frame: the GPU's single-precision noise).
  Every 4th production frame rerun at B's PPPM 1e-5: +0.252 ± 0.004 mN/m above 1e-6, so B itself is ~0.25 high
  (−0.40 ± 0.61 against B corrected). Bulk 1.6693 ± 0.0014 (B 1.6719 ± 0.0016), plateau 1.6431 (B 1.6386),
  10-90 width 9.9 Å (B 10.2). The error bar is 0.53, not 0.30, for the same sample count (white noise 0.45 in both).
  The frames' rerun ran 3,237 frames on the MacBook (2 threads, nice 19) and 8,764 on the workstation (4 threads,
  below normal, ~18 min) after the frames were copied there (outside SyncThing).
- **Found:** the MacBook's LAMMPS for QuantaBench is the `.venv`'s PyPI wheel (MPICH), which exits −15 after every
  run ("OFI poll failed (default nic=en0)" at MPI_Finalize); the rerun now judges a chunk by its rows and "Total wall
  time". SIM-1's supervisor would mark finished LAMMPS segments failed on the Mac (BACKLOG OPENMM-2).

### 2026-11-24: Brandon's decisions on OPENMM-1, in the same PR

Brandon: "I agree with PR 59 to commit and your suggestions". Each suggestion, as built:

- **Frames thinned after the check.** `md surface-tension` keeps every `frame_keep_every`-th frame of `slab.dcd` (10,
  on by default) once the slab part has finished, every frame has its row in `pressure_tensor.txt` and the on-the-fly
  σ has passed its check (`md.openmm_sigma.thin_frames`, `md.dcd.thin`: the file is rewritten beside itself and then
  replaces it). The rows stay, so the analysis is unchanged afterwards; `slab_frames_thinned.json` records it, and the
  rerun no longer cuts rows past the last frame when that frame was thinned away. `--keep-frames` and
  `--frame-keep-every 0` keep them all. `*.dcd` was already in the synced `.stglobalignore` (now with a comment), so
  frames stay on the computer that ran them.
- **σ** from the run's own 20-fs samples when they pass the check: as built; ENGINES.md says it is decided.
- **Coulomb 1e-6 for LAMMPS cutoff runs** (`long_range.COULOMB_ACCURACY`; the check warns at 1e-5 with the +0.15 to
  +0.25 mN/m it costs). OpenMM's PME tolerance stays 1e-5 (`OPENMM_EWALD_TOLERANCE`: at 1e-5 OpenMM already equals
  LAMMPS at 1e-7 on pilot B's slab), so a folder asking LAMMPS for 1e-6 does not slow OpenMM down. The MD benchmark's
  cutoff variants change with it: `MD_BENCH_VERSION` 3, so MD-BENCH-3 asks each machine whether to run it again.
- **The engine per computer.** `engines.md_engine` is now "auto" (the shared default) and Settings > Engines > MD
  engine writes `engines.machine_md_engine` for this computer only (merged entry by entry on save, like the other
  per-machine tables). Automatic is OpenMM where OpenMM finds CUDA, HIP or OpenCL with a device, else LAMMPS
  (`openmm_engine.usable_gpu`); `doctor` prints the engine and the reason, and `quantabench-cli settings --md-engine`
  sets it for this computer or `--machine NAME`.
- **The MacBook's LAMMPS** for QuantaBench is now its `qb-lammps` conda `lmp` (its own entry in the settings, set with
  `quantabench-cli settings --engine-path lammps=...` on the MacBook), so SIM-1's supervisor no longer meets the PyPI wheel's exit −15 there.

## 2026-11-23: Update button and launchers on all three OSes; the installer design (DIST-1, branch `feat/dist-1-update-launchers`)
- **The ask** (Brandon, 2026-11-23): installers and an Update button on every OS, plus his standing rule for his apps
  (an update button, a launcher that hides the terminal). PR 1 finishes the Update button and the launchers for
  today's git checkouts; the installers wait for his OK on docs/DISTRIBUTION.md.
- **Looked at his other apps first.** The Porometry Analyzer and Kalends update to the newest release tag,
  fast-forward only, and go back (`git reset --keep`) when pip fails. Kalends finishes in a helper process. The lab
  apps make icons with an AppUserModelID through IShellLink + IPropertyStore, because WScript.Shell cannot set it.
  - Taken over: the rollback, `GCM_INTERACTIVE=never` / `PIP_NO_INPUT`, the shortcut writer, and the
    CHANGELOG-based notes.
  - Not taken over: following releases. QuantaBench's machines run main, where fixes land daily and shared batches
    need one commit. The dialog says so and shows how far main is past v0.3.0 (112 commits today). The helper
    process is planned for the installed builds.
- **What's new** comes from CHANGELOG.md itself: `###` sections of origin/main's file that HEAD's lacks, or whose text
  changed, in file order. A release that is cut only moves sections, so it is not news. A throwaway clone 38 commits
  behind main listed exactly the six sections those commits added (MD-LR ... ENG-3b).
- **Waiting for work.** The window's build and queued local jobs, and this computer's worker (`local_worker.find`).
  - Reading the worker: its lock, psutil (cwd, the venv launcher in `__PYVENV_LAUNCHER__`, the parent's exe, so a
    venv's base-interpreter child on Windows still counts), `jobs.json` and `pause.json`.
  - Queued jobs on a paused machine do not count.
  - Restart: `launchctl kickstart -k`, or `schtasks /End` then `/Run` (Task Scheduler kills at once, so only when
    idle). Then it waits for a new lock.
- **Other environments.** `.venv-rocm` imports the same checkout, so a dependency change that only reached `.venv`
  would break the GPU app and a worker restarted from it. Each other environment gets the same pip line, with its
  own extras (from its `pip list`) and its own torch pin. `editable_project_location` skips another checkout's.
- **Launchers** (`quantabench.launchers`), one per environment:
  - Windows: a `.lnk` to `pythonw.exe -m quantabench` with the icon and AppUserModelID
    `io.github.brandonbtm29.QuantaBench[.rocm]`, which the app sets too.
  - macOS: the installer's `QuantaBench.app`, now made from Python, with the icon.
  - Linux: a `.desktop` file with Desktop Entry quoting and `StartupWMClass`; the app sets `desktopFileName`.
  - The installers call `python -m quantabench shortcuts` instead of writing their own launchers.
- **Icon:** a benzene-like ring with one amber atom on a blue-to-teal rounded square, drawn by Qt's SVG renderer into
  PNG/ICO/ICNS (`scripts/make_icons.py`; the macOS icon keeps Apple's margin).
- **Tests:** tests/test_update.py 84, test_launchers.py 13 (the Windows .lnk round trip runs on Windows),
  test_local_worker.py 14, test_install_scripts.py 26 (Linux: 2 PowerShell tests skipped). GUI smoke run on a
  throwaway clone behind main, with screenshots of the dialog, the busy-worker state, the wait question and the
  result with the worker restart offer.
- **The cross-machine update script** (Brandon, 2026-11-23: some apps should update "across the board" from one list;
  another worker builds that into his hub script). The script and the app share their rules (fast-forward only, skip
  or refuse local changes, report or install dependency changes). One gap: a clone the script fast-forwarded has the
  new code but the old dependencies, and the app's next check sees nothing to pull. `update --reinstall` (the
  installers' pip line in every environment, with nothing to pull) and `--restart-worker` (also with nothing to
  pull) close it: they are the command QuantaBench's entry in the script's list should run. DISTRIBUTION.md has the
  comparison.
- Nothing on the workstation, the MacBook or the lab PC was updated, restarted or installed into; the Update flow ran
  only on throwaway clones. On the Mac, a read-only check built `QuantaBench.app` in /tmp and saw the real worker
  as "LaunchAgent, idle, machine paused"; nothing was restarted.

## 2026-11-23: ask before re-running a changed MD benchmark (MD-BENCH-3, branch `feat/md-bench-3-rerun-prompt`)
- **Why:** Brandon, when #54 and #55 were released: "just ask the user if they would like to rerun the new benchmark
  if a future release changes the benchmarking process." MD-BENCH-2 already raised `MD_BENCH_VERSION` to 2 (the slab
  box), so every machine's stored MD numbers (version 1, bulk boxes) are now from an older benchmark.
- **What decides "older":** a machine's `md_throughput["bench_version"]` (the last run's; `merge` keeps the previous
  record, version included, when a re-run measured nothing), else the newest of its measured variants'. Only machines
  with measured variants are asked; a record without any version (none was written that way) is not.
  `VERSION_CHANGES` holds one line per version, shown in the question.
- **Where it asks:** `quantabench-cli machines` (a `note:` under the machine, naming it when it is not this one;
  `--json` `md_bench_rerun`), the Machines dock (a notice above the table with Run MD benchmark and Not now; other
  machines' MD cells end in "older benchmark (version N)"; one status-bar line at start). Run MD benchmark calls
  `profile.local_profile(bench=True, methods=["md"])` off the GUI thread, like "Benchmark this computer", so the
  engines' numbers stay and closing the window stops it without saving.
- **The worker** logs the note at start and leaves the benchmark alone: `md_measured` is unchanged, so auto mode with
  `--bench-methods ...,md` still measures only a machine that has no MD numbers. `--bench always` re-runs it because
  that was asked for.
- Screenshots: `docs/dev/screenshots/MD-BENCH-3/` (the notice; after a run). Tests: `tests/test_md_bench_rerun.py`.

## 2026-11-24: MD-BENCH-3's two follow-ups, before the merge (PR #58)
- **Brandon (2026-11-24):** "I agree with your PR56 suggestions. Go with your suggestions and merge #56-#58." For #58
  that is both of its questions, yes.
- **Not now is remembered** for that machine and benchmark version: `md_bench_not_now` joins `MACHINE_CONTROL_KEYS`
  (an int, 0 = never), written with `settings.update_machine` like the dock's other per-machine values.
  `md.bench.notice_due(md, not_now, version)` decides: an older record, and Not now not clicked for `version` (this
  QuantaBench's, or another machine's worker's). A later release that raises `MD_BENCH_VERSION` brings it back. If the
  settings cannot be written, it is hidden until the next start, as before. The status-bar line at start follows the
  same rule. The CLI note and the "older benchmark" marks stay: they inform, they do not nag.
- **Run it any time:** a "Run MD benchmark" button under the table, for the selected machine (this computer when
  none is selected), so a machine whose notice was put off can still be measured.
- **Workers report it:** `GET /v1/info` has `md_bench` (`md.bench.status` + `running` + `last`). `POST /v1/bench`
  `{"methods": ["md"]}` runs `local_profile(bench=True, methods=["md"])` in the worker's benchmark thread with new
  jobs held ("benchmarking" in the dock's Status), publishes the profile and records `last` (`done`, or `failed`
  with the reason, e.g. "LAMMPS not found; the older numbers stay"). It refuses (409) while paused (a machine paused by
  hand may be doing something else), while a job runs (the hold is taken first, then the running list checked, so
  nothing starts in between) and while a benchmark runs. Only `["md"]` can be asked for. `WorkerClient.bench`.
- **The dock:** after Check workers, one notice per other machine whose worker reports an older benchmark and is
  not running it, with "Run on <machine>" and "Not now" (remembered for that machine and the worker's version). A
  refusal shows its reason in the note and keeps the notice. A worker from before MD-BENCH-3 has no `md_bench`, so no
  notice; the button under the table then names the command to run there.
- Tests (`tests/test_md_bench_rerun.py`, 13): `notice_due` and `status`; the setting; a real worker over HTTP (info,
  400 for other benchmarks, 409 paused / job running / already running, the hold, a failed and a done run, the
  engines' numbers kept); the dock: Not now saved and kept at the next start until the version changes, the button
  under the table, a remote notice with a refusal, a run, an older worker, Not now for a remote machine and a newer
  worker version. Linux: these plus test_gui_machines, test_md_bench, test_settings, test_worker and test_gui_workers
  pass.
- Screenshots (a scripted offscreen run, placeholder names): `docs/dev/screenshots/MD-BENCH-3/machines_remote_notice.png`
  (this computer's notice and another machine's), `machines_not_now.png` (after Run on the other machine, which then
  shows "benchmarking", and Not now here).

## 2026-11-24: FIX-9, no user name in the tests' example paths (branch `fix/fix-9-test-user-paths`, PR #57)
- **What:** `tests/test_eng_xtb.py` (the xtbout "program call" string) and `tests/test_project.py` (`from_stored` with an
  absolute Windows path) held a real Windows user name. Both now use `me`, like `test_external.py` and
  `test_priority.py`. The xtbout test still feeds invalid JSON (the raw `\U` escape) and still finds `Users` in the
  program call.
- **Held back until #54-#56 merged**, since they all edit BACKLOG, DEVLOG and CHANGELOG: the BACKLOG item, this entry, the
  CHANGELOG line, and the 2026-11-22 SETTINGS-1 follow-ups entry, which named one of the maintainer's machines (now "the
  workstation"). Merged with main (#54, #55) first.
- **Tests:** the two changed tests; CI on all three OSes.

## 2026-11-24: DIST-1's design decided, before the merge (PR #56)
- Brandon: "I agree with your PR56 suggestions. Go with your suggestions and merge #56-#58." docs/DISTRIBUTION.md gets a
  "Decided (Brandon, 2026-11-24)" section: option C (a bootstrap installer), per-user installs without admin rights,
  the GPU wizard recommends ROCm on a supported Radeon on Windows but asks each time and keeps the CPU variant,
  engines from an in-app "Install engines..." offered on first run, no code signing yet (the docs explain SmartScreen
  and Gatekeeper), a release every 1-2 weeks once installers exist, a hidden tester option for installed builds to
  follow main, and the maintainer's git checkouts keep following main. The design text and PR 2's plan now say the
  same; BACKLOG DIST-1's PR 2 is ready. Main (#57, #58) merged in first.

## 2026-11-24: MD-LR-2, A-fine in the pilot table and an isotropic Coulomb mesh for plain pppm (branch `feat/md-lr-2-a-fine-coulomb-mesh`)
- **A-fine** (pilot A's C6F14 slab with converged `pppm/disp` from the start: Coulomb 1e-6, `force/disp/real 1e-5`,
  `force/disp/kspace 2e-5`; 1 ns NPT + 2 + 10 ns on 8 CPU threads, 53.5 h) finished 2026-11-24 19:44 EST. `md
  surface-tension`: **σ 12.62 ± 0.40 mN/m** (10 blocks of 1 ns; the halves 13.68 / 11.55, a step at 7 ns in the
  tangential pressures only, so ± 0.65 allowing for the blocks' correlation), bulk 1.6716 g/cm³ (+0.43 % on A's, as the
  mesh check predicted; equal to B's and C's tail-corrected bulks), plateau −0.44 % vs its bulk, 10-90 width 9.8 Å.
  It confirms the mesh check's estimate on A's frames (10.70 + 1.36 = 12.06 ± 0.70) within 0.7 σ and sits on Freire
  2006 (12.33 fit, 12.23 ± 0.14 point: +2.3 % / +3.1 %, under 1 σ). Report: `Runs\md-pilot-2026-11-20\pilot_A_fine_report.md`.
- **`PILOT_TABLE`**: A-fine measured (σ, plateau, bulk, production 5.85 ns/day), B and C Coulomb-corrected (OPS-5's
  frame reruns: 9.30 / 11.41 and 5.60 / 8.76; the runs' own numbers kept in `source`), `PROVISIONAL = False`, Freire's
  measured point in `REFERENCES`, `pilot_gap()`. Reasons and warnings now say what A-fine shows: 16 Å + tail reads
  9.6 % low, 12 Å + tail 31 %. The rules (who gets what) are unchanged.
- **The Coulomb mesh rule (`coul_grid`, `--coulomb-mesh`)**: plain `pppm` estimates its error per direction for a
  uniform density and lets a slab box's long z edge have a ~1.5 times coarser spacing (C at 1e-5: 18 x 18 x 60, h·G
  0.47 / 0.71), which put C's σ 2.37 high and B's 0.30. The cutoff inputs now pin G at LAMMPS' own first estimate for
  the accuracy, sqrt(−ln(acc·√(N rc V)/(2Σq²)))/rc, computed in the input from the box (`vol`, `atoms` and the
  molecule's mean q²), and set `kspace_modify mesh` with one spacing h = 0.47 / G, after `read_data` and again after
  the slab's box opens (`md.liquid.coul_mesh_vars`/`coul_mesh_lines`; `md.long_range.coulomb_gewald`/`coulomb_mesh`
  do the same in Python for the README and the tests). `pppm/disp` already picks isotropic Coulomb meshes. Old folders
  (no `coul_grid` in their config) keep LAMMPS' mesh when resumed.
- **Validation** (`Runs\md-pilot-2026-11-20\coulomb_mesh_rule_check_2026-11-24\`): the pilots' 101 production frames
  rerun in the cloud (PyPI LAMMPS 22 Jul 2025; its C5/B5 equal the workstation's to 1e-8 mN/m per frame) with the
  generated lines, against the workstation's converged reruns: C (12 Å) at 1e-6 24 x 24 x 108, **+0.013 ± 0.004** mN/m
  from converged (LAMMPS' own 1e-6 mesh 27 x 27 x 90: +0.32); at 1e-5 18 x 18 x 90, +0.02 ± 0.03 (LAMMPS': +2.37). B
  (16 Å) at 1e-6 16 x 16 x 80, +0.002 ± 0.004 (LAMMPS' 20 x 20 x 72: +0.025). Fewer mesh points than LAMMPS' in both.
- **#59 (OPENMM-1)**: written to merge after it. It changes the cutoff default to Coulomb 1e-6 and edits nearby lines;
  this branch keeps clear of them (`settings()` adds `coul_grid` only when it is not the default, so #59's exact-dict
  tests hold). After both: #59's OpenMM reason quotes B's 11.71 (now 11.41), and `MD_BENCH_VERSION` (3 in #59) may go
  to 4 since the cutoff benchmark inputs get the rule.
- Tests: `tests/test_md_long_range.py`, `tests/test_md_liquid.py` (incl. the LAMMPS smoke run: the slab's G and grid in
  the log equal `coulomb_gewald` / `coulomb_mesh`).

## 2026-11-24: PRIO-2, a live priority change on Linux lowers every thread (branch `fix/prio-2-linux-thread-priority`, PR #60)
Written 2026-11-28 from the PR (DOCS-1); the PR left its BACKLOG, DEVLOG and CHANGELOG lines until #56, #58 and #59 merged.
- Linux keeps a nice value and an I/O priority per thread, and `setpriority(PRIO_PROCESS, pid)` changes only the thread
  whose id is the pid. `apply_to_process` already walked `/proc/self/task`; `apply_to_pids` (a live change: the
  Machines dock, `machines set`) did not, so a lane's running threads (PyTorch's and OpenMP's pools) kept the old
  priority.
- `_linux_tasks(pid)` and `_linux_lower_tasks(pid, level)` lower every thread's nice value and I/O priority, never
  raising one (a thread that ended is skipped; a process that ended or can't be lowered counts as "left as they
  are"). `_pid_level`: a process is at a level only when all its threads are. macOS and Windows are unchanged.
- Test: `tests/test_priority.py::test_apply_to_pids_lowers_every_thread_of_a_running_process` (on `main` the second
  thread stayed at 0). Cloud: `tests/test_priority.py` 26 passed; full suite 2,044 passed, 35 skipped, and one
  memory-guard failure late in the run that passes alone (as TEST-WIN-1's).

## 2026-11-25: MD-LR-2 follow-up after #59 and #61 merged (branch `fix/md-lr-2-followup-bench-v4`)
- **`MD_BENCH_VERSION` 4** (`VERSION_CHANGES[4]`): `md.bench.bench_input` builds its k-space lines with
  `md.liquid._kspace`, so since #61 the benchmark's cutoff variants carry MD-LR-2's Coulomb mesh rule (G pinned, one
  spacing h ≤ 0.47 / G from the box) instead of LAMMPS' own mesh, and their timings are not comparable with version
  3's (#58's rule: raise the version when the benchmark changes). MD-BENCH-3 asks each machine whether to run it again.
  The benchmark's docstring and docs/WORKERS.md say so; the MD-BENCH-3 CHANGELOG line no longer says "now 2".
- **The OpenMM reason** (`recommend_long_range` with `engine="openmm"` and a GPU) quoted pilot B's σ as run (11.71): it
  now takes B's Coulomb-corrected 11.41 ± 0.30 from `PILOT_TABLE` and, like LAMMPS' reason since #61, adds that 16 Å +
  tail reads 9.6 % below A-fine (12.62) as a screen. The OpenMM validation's comparison with B (docs/ENGINES.md table
  and text, docs/PLATFORMS.md, OPENMM-1's CHANGELOG line) gives B's corrected value beside the as-run one: 8.95 − 9.30
  = −0.35 ± 0.61 mN/m (0.6 σ; −0.65 as run, −0.40 with OPENMM-1's 1e-5 → 1e-6 estimate alone). Left as they are, being
  records of the time: DEVLOG entries, OPENMM-1's done list in the BACKLOG, `PILOT_TABLE['B'].source` and the
  dispersion row (4) of docs/SIMULATE_DESIGN.md, which already carries MD-LR-2's correction.
- Tests: `tests/test_md_bench_slab.py` (version 4 and its line; the cutoff variants' slab and bulk inputs have the
  mesh rule, `ewald` does not), `tests/test_md_openmm.py` (the OpenMM reason quotes 11.41, not 11.71, and the screen
  gap).

## 2026-11-25: GPU-SCREEN-1, OpenMM LJ-PME against A-fine (branch `feat/gpu-screen-1-openmm-ljpme-default`)
- **The run** (Brandon approved, 2026-11-25): A-fine's C6F14 slab (489 molecules, OPLS-AA W&J) from A-fine's bulk end
  state and box, 2 + 10 ns on the workstation's RX 9060 XT with QuantaBench's OpenMM engine (main a576434): LJ-PME at the
  spacing rule (A-fine's 18 x 18 x 90, G 0.2308), PME Coulomb 1e-5, rc 12 Å, OpenCL mixed, one CPU thread, WMI at
  below-normal priority beside CREST and a LAMMPS replica (neither slowed). 74 ns/day with σ samples every 20 fs,
  test-area every 200 fs and frames every 1 ps. Folder `Runs\md-pilot-2026-11-20\c6f14_oplsaa_openmm_ljpme\`.
- **σ**: 13.31 ± 0.63 mN/m from the on-the-fly samples; 13.02 ± 0.63 corrected by their mean difference from the
  double-precision LAMMPS rerun of the run's 10,000 production frames with A-fine's exact settings (cloud, PyPI LAMMPS);
  A-fine 12.62 ± 0.40: +0.40 ± 0.75 (0.5 combined SE).
- **Model check** (OpenCL double on the GPU, = Reference): A-fine's 101 frames −0.001 ± 0.007 mN/m against LAMMPS at
  A-fine's settings; the run's frames +0.006 ± 0.001. Converged: dispersion mesh x2 −0.023, G·rc 3.26 +0.040 (−0.001
  with mesh x2), Coulomb 1e-6 +0.006; the geometric-minus-LB table's jump at rc −0.011. OpenMM's LJ-PME pair energy
  is continuous at rc (it shifts it), checked on a pair.
- **The on-the-fly check fails**: +0.30 ± 0.08 mN/m (mixed minus double). Located: the `NonbondedForce` with LJ-PME in
  mixed precision (+0.181 ± 0.018 on 3,688 frames; Coulomb PME alone +0.024 ± 0.012, bonded −0.07 ± 0.12 with the
  rms 7.3 noise, table +0.001); a continuation from a state file sampling both precisions on identical
  configurations: +0.30 ± 0.08. So no default change; the options are in BACKLOG GPU-SCREEN-1 for Brandon.
- **Fixed**: `setLJPMEParameters(G, 0, 0, 0)` (no spacing in the folder) gives −inf on the CPU platform and a segfault
  on Reference: `ljpme_parameters` always gives the rule's mesh. Test: `test_ljpme_mesh_is_always_given`.
- Found on the way: `getPMEParametersInContext` raises "not using PME" on OpenCL for an LJPME context (works on the
  CPU platform); `ruff check` (0.17.6) flags two existing lines in `dist/profile.py` (F401, S607), not touched here.

## 2026-11-26: TEST-WIN-1, lane leftover checks leave out this process's own CPCM helper (branch `fix/test-win-1-cpcm-helper-in-lane-checks`, PR #64)
Written 2026-11-28 from the PR (DOCS-1); the PR left its BACKLOG and DEVLOG lines until #63 merged.
- On the workstation 14 tests in `tests/test_lanes.py` failed after `test_eng_mopac.py::test_real_pipeline_native_cosmo`
  whenever the real MOPAC is installed. `chem.cpcm_worker` keeps one CPCM helper per process until the process exits
  (by design, FAIL-1), and that test ranks in water, so the test process's own helper (a venv launcher, its
  interpreter and a third process) was still running at the leftover checks.
- `lane_processes()` leaves out the processes of this process's own helpers (from the `cpcm_worker` registry, with
  their children); any other process running the helper still counts. New test
  `test_lane_processes_leaves_out_only_this_process_s_own_cpcm_helper`. Only `tests/test_lanes.py` changes.
- Cloud (Linux, xvfb): ruff clean, `tests/test_lanes.py` 191 passed. The workstation, real MOPAC, the MOPAC test then
  `tests/test_lanes.py`: `main` af571d2 15 failed (the 14 lane tests and the MOPAC test), 174 passed; the branch 1
  failed (the MOPAC test, 3.22 vs 3.0 ± 0.2), 188 passed. TEST-WIN-1's other bullets stay open.

## 2026-11-28: Clean up for 2D and 3D (BUILD-CLEAN, branch `feat/build-clean`)
- **One check for both.** A clean-up is accepted only when the result still says the same molecule. 2D: the new layout
  is written as a MOL block (wedges worked out for the new coordinates; a read drawing's old wedge properties dropped)
  and read back with RDKit, then compared atom by atom with the original (`chem.clean.connectivity_changes`:
  element, charge, isotope, H count, radicals, bonds and orders) and by stereo (`stereo_changes`: the original's
  defined centres and double bonds only, R/S and E/Z from the new CIP labeler for the message, an isomeric-SMILES
  comparison for what has no label). 3D: the stereo `to_mol` reads from the coordinates before and after, plus
  `geometry_bond_problems` (a bond over 1.6 times the covalent radii, non-bonded atoms within 1.1 times), because
  xTB and CREST take bonds from the coordinates.
- **2D layouts in order:** the view's rule (`layout_2d`: CoordGen, or the pinned zig-zag from 6 acyclic heavy atoms),
  CoordGen alone, RDKit's depictor; a layout that changes the structure is passed over (`Clean2D.notes`), one that
  keeps it but draws squashed bonds only when nothing better comes. RDKit 2026.09 re-wedges from the chiral tags when
  it writes a MOL block (checked: mirrored coordinates keep `[C@H]`); the read-back check does not rely on it.
- **The zig-zag rule's squashed bonds:** GenX's longest acyclic path is pinned, and RDKit's depictor then put the
  carbonyl O and one F 0.80 units from their carbons (1.5 is standard). `layout_2d` takes CoordGen's layout when it
  has fewer `layout_problems` (bonds outside 0.7-1.4 x, atoms within 0.4 x). PFOA, PFOS and 6:2 FTOH keep the zig-zag.
- **3D through the Model Kit.** Clean up 3D from the list opens the molecule as Edit selected does and runs there, so
  it is one QUndoStack step ("Clean up") and Replace / Add to list hand it back; a listed molecule's results are not
  changed behind the user's back. The atoms selected in the views keep their indices in the edit (a built molecule's
  conformer has explicit H; a pending one's input gets them appended by AddHs in the same order), so "holding the
  selected atoms fixed" re-selects them after the edit opens. Minimize rounds: 5 x 2000 steps until converged.
- **Sketch dock:** Clean up exports MOL V3000, runs `clean_molblock` and imports the result with `clear=True`. With
  the real sketcher (Qt WebEngine under xvfb, cloud): the cleaned drawing exports as the same molecule with even
  bonds (`test_real_sketcher_in_child`, `QB_TEST_SKETCHER=1`), and Ctrl+Z in the sketcher takes it back in two steps
  (the import, then the clear: an empty canvas in between), so the status line says "Ctrl+Z twice". Module exposes
  no undo function, so QuantaBench cannot make it one step. The sketcher exports a centre's enhanced stereo group
  (STEABS, STERAC, STEREL collections); RDKit keeps them through the clean-up, and `stereo_changes` compares them
  too. (A block without a group and with chiral flag 0, as RDKit writes one, shows as "and1" in the sketcher.)
- **Keys:** none by default for `build.clean_2d` and `build.clean_3d`. docs/CONTROLS.md: QuantaBench's defaults do
  not copy another program's (ChemDraw's Clean Up Structure is Ctrl+Shift+K), and rare commands get none.
- Tests: `tests/test_clean.py` (messy 2D drawings with wedges and E/Z, the zig-zag kept, refusals through a stand-in
  layout or a mirroring minimizer, held atoms, undo/redo exact, UFF, a flat centre), `tests/test_gui_clean_up.py`
  (the kit's button, the right-click entries, the 2D view, the Sketch dock's block hand-off, the keymap).
  Screenshots: `docs/dev/screenshots/BUILD-CLEAN/` from `scripts/clean_up_smoke.py` (xvfb, the cloud).

## 2026-11-28: SCHED-3 PR 1, the device planner (branch `feat/sched-3-device-planner`)
- **What** (Brandon approved starting SCHED-3 on 2026-11-27): `dist.scheduler`, the planning core of SCHED-3, and two
  surfaces. For a job (an MD run folder, or an `md:` / `build:` / `crest:` spec) on a machine of the registry it
  predicts the time of the CPU only, the GPU only (its host threads) and the GPU + threads, marks the fastest, gives the
  lean assignment (the fewest threads within 10 %) and says why; for two or more jobs it checks every pair side by side
  against one after the other. `quantabench-cli jobs plan JOB ... [--machine] [--threads] [--timings] [--slowdown]
  [--json]`; the job dialog's Resources page shows the comparison for a build on this computer (Devices, with the
  molecules' mean size). It plans only: the queue still runs one build and one MD job at a time (PR 2: the ledger).
- **The data it uses:** the MD benchmark scaled by `md.bench.estimate_hours`, replaced by the run's own segments on that
  machine (of the part with most ns left); the molecule benchmarks per lane, replaced by `--timings`' learned per-lane
  rates; the fitted CREST cost model (none fitted yet on either computer: CREST times are "unknown" until `timings --fit`).
- **The models, each a stated constant with its source:** LAMMPS' GPU package as g + (1 − g) x A(t)/A(t_bench) (g the
  benchmark's "Pair" share, else 0.07 from pilots B/C; A Amdahl with serial fraction 0.35 from B/C's CPU use: 237 % of
  600 % and 173 % of 400 %); OpenMM's GPU platform one thread; MD threads at most the physical cores. Builds: the lanes
  `--lanes auto` plans per engine kind, each lane at the benchmark's rate x (threads / benchmark threads)^q (q 0.48 MMFF,
  0.31 PyTorch engines, from the 2026-11-05 lane measurements, 0.4 otherwise). Side by side, physical cores are the
  shared resource: an SMT thread is worth 0.12 of a core (the workstation's tblite lanes: 24 x 1 +9 %, 12 x 2 +14 % over
  12 x 1). Without that, two CPU batches on the workstation's 12 cores looked 45 % faster together in the first draft.
- **Decisions in the code:** each job keeps its assignment to its end (lanes are planned once; an MD segment keeps its
  threads), so no "take the freed threads" credit; side by side only when neither job finishes later than in its turn
  (a running job goes first) or the pair 10 % sooner; within 3 %, fewer threads win. dxtb never gets GPU + CPU lanes
  (one precision per run) and no GPU option without a measured GPU rate.
- **With the real registry** (read-only on the workstation, 2026-11-28): the MacBook's fresh profile gives the 9,780-atom
  C6F14 slab (13 ns, 16 Å) ~4.3 h on OpenMM's GPU (single precision) against ~33 h on 9 CPU threads, and AIMNet2 on CPU
  lanes (7,104/h vs 5,179/h on MPS); beside each other they fit its 9-thread budget. The workstation's entry (2026-11-06)
  has no MD benchmark and no GPU (a CPU-only PyTorch then), so its MD jobs get "no prediction" until tonight's refresh;
  its AIMNet2 GPU ratio (~10x in docs/PLATFORMS.md) is not in the registry, so the tests cover a faster and a slower GPU.
- **Tests:** `tests/test_scheduler.py` (29: choices, lean, shared cores, learned segments and timings, pairs, a running
  job, slowdown, specs, run folders, the CLI with a registry, the dialog text) and `test_the_dialog_shows_the_device_planner`
  in `tests/test_gui_jobs.py`. Workstation (Windows, its `.venv`): test_scheduler, test_gui_jobs, test_cli, test_profile
  70 passed. Cloud (Linux, core deps only as in CI, xvfb): the full suite 2,005 passed, 111 skipped.
- **Questions for Brandon** (BACKLOG SCHED-3): pin the GPU MD constants with a `gpu-cutoff16` thread sweep on the
  workstation (~10 min, when the GPU is free)? Use the planner's GPU-lane rule in `--lanes auto` (PR 2)?
- **Next:** SCHED-3 PR 2 (the ledger in the queue, the Jobs dock's shares, RAM/VRAM, the measured slowdown).

## 2026-11-28: FF-1, a force field for PFAS in MD: OPLS-AA/PF (branch `feat/ff-1-pfas-forcefield`)
- **Asked** (Brandon, 2026-11-27): "building a force field for PFAS in MD". Worked from the 2026-11-22 literature review,
  the MD pilots and Brandon's σ and PFAS sets; design note docs/FORCEFIELDS.md.
- **Route**: OPLS-AA extended only with published OPLS-AA-compatible group parameters (the pilots' C6F14 model is
  OPLS-AA + W&J: σ +1 % of Freire). GAFF2 is out for fluorinated liquids (pilot σ 2.6x, density +10 %); OpenFF Sage a
  cross-check; LigParGen (1.14·CM1A-LBCC) or 1.2·CM5 charges are the way to fill the remaining groups, with OPLS-AA
  LJ and bonded terms, after a density check.
- **Built**: `md/oplsaa_pf.py` and the `oplsaa-pf` backend (`md.forcefield.type_oplsaa_pf`; `--ff oplsaa-pf`). Types
  from GROMACS oplsaa.ff (ring F/CF3/Br types 720-730, alkyl fluorides 956-960 "tentative", TFE 160-165, alcohols,
  alkylbenzenes, Li+/Na+/K+), Pádua 2002's junction torsions, CL&P's sulfonate / trifluoroacetate heads (il.ff
  898c19d5a4) and Black et al. 2017's perfluoroether groups (the authors' PFE.xml, f8fa0aff6c). Every value with its
  line; `scripts/check_oplsaa_pf_params.py` re-read GROMACS, CL&P and PFE.xml: 204 entries, 0 mismatches (and found
  three planted errors). Perfluoroether torsions have phase angles: such molecules are written with
  `dihedral_style fourier` (`md.liquid` now writes multi-term fourier coefficients), every OPLS torsion converted
  exactly. No charge redistribution; one derived charge (Silva et al. 2016's rule, +0.326 e) and one labelled
  transfer (the n:1 FTOH C-C-C-O torsion, from GROMACS' hydrocarbon alcohol term). Molecules carry `recipe` and `tier`
  (published / composed / transferred), in README.txt and liquid_setup.json.
- **Same model as `oplsaa`** for every molecule `oplsaa` types except C6F6 (term by term in the tests; the pilots' own
  C6F14 ff.params files are identical line for line to what `oplsaa-pf` writes, checked on the workstation). C6F6 takes its own
  opls_720/721 (q ±0.13) instead of fluorobenzene's 718/719 (±0.22).
- **Found**: W&J 2001's Table 5 F-C-C-F torsion has V3 = 0.25 kcal/mol (CL&P and Black et al.'s PFE.xml carry it);
  GROMACS' oplsaa.ff and foyer use their 1,2-difluoride term with V3 = 0, and so did the pilots. Kept as is (C6F14
  unchanged); a question for Brandon.
- **Coverage** (the workstation, `Runs\ff-1-2026-11-27\`): fluorinated σ liquids 29 of 93 (`oplsaa` 19); PFAS QSAR set 384 of
  3,857 (`oplsaa` 75). First refusals in the PFAS set: N 1,153, ether/ester/carbonyl/acid O 827, I 234, S outside a
  sulfonate 231, Cl 212, sp2 C 200, CHF2 138.
- **Tests**: `tests/test_md_oplsaa_pf.py`, 61 (types, charges, tiers, refusals, provenance of every term, unit
  conversions, C6F14 unchanged, the exact fourier conversion, three LAMMPS smoke runs). On the workstation (behind `scratch\pytest.lock`, below normal): ruff
  clean, the MD tests 152 passed, 3 skipped (the PyPI LAMMPS wheel's "Windows fatal exception 0xc0000139" lines at
  `lammps()` start are printed by faulthandler and do not fail anything).
- **Validation** (cloud container, `Runs\ff-1-2026-11-27\validation\`): bulk NPT density and ΔHvap of six liquids,
  ~2,000 atoms, 0.2-0.25 ns. Against measured: C6F14 -0.5 % / +0.3 kJ/mol, C6F6 with 720/721 -1.9 % / +0.9 (with
  718/719 +7.6 % / +21), 3:1 FTOH -0.7 % / +5.6 (as in Silva et al.'s own MD), 4-fluorotoluene -1.2 % / +0.4,
  1-fluoroheptane -2.5 % / +0.5. OPLS-AA method checks: toluene -0.3 % / +1.4, n-hexane -1.0 % / +0.9. The
  gas-phase energy needed a third try: a single molecule under Langevin with its angular momentum removed and 64
  copies under one Nosé-Hoover thermostat (not ergodic) both gave wrong energies; Langevin on 64 non-interacting
  copies matches the harmonic estimate for the rigid molecules.
  Container restarts cut two runs short (marked in the table); two others were resumed from their restart files.

## 2026-11-28: GPU-SCREEN-2, double-precision σ samples on FP64 GPUs (branch `feat/gpu-screen-2-fp64-sigma-samples`)
- **Why:** GPU-SCREEN-1 found OpenMM's LJ-PME σ samples in mixed precision 0.30 mN/m high; Brandon chose option 2
  (2026-11-27): σ samples in double precision on GPUs with FP64, and OpenMM LJ-PME the GPU σ screen there.
- **Design, measured on the RX 9060 XT** (`scratch\gpu-screen-2\bench_fp64.*`): a double MD step costs 14 times a mixed one
  (11.1 vs 0.80 ms), so the dynamics stay mixed and each σ sample goes to a second double-precision context of the full
  System (37.8 ms a sample); the `NonbondedForce` alone in double saves almost nothing, and both its halves carry the bias.
  Every 40 fs is as precise per ns as every 20 fs within 2-5 % for C6F14 (50 and 80 fs alias with the bond vibrations).
- **Validation run** (2 + 10 ns, the workstation's GPU through the supervisor, WMI below normal, one CPU thread, beside CREST):
  σ 12.52 ± 0.39 mN/m (halves 12.51 / 12.53) against A-fine's 12.62 ± 0.40 and 12.46 ± 0.23 pooled; on the fly −
  double-precision LAMMPS rerun of 10,001 frames +0.006 ± 0.001 (rms 0.08); plateau −0.41 %; 57 ns/day.
- The worker stopped at a server restart on 2026-11-28 after its run had finished; the QuantaBench chat ran the analysis
  (`md surface-tension --rerun lammps --keep-frames` from this branch), filled the pilot-table row and the docs' placeholders,
  merged main and opened the PR. Report: `Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_fp64_report.md`.
- Tests: `tests/test_md_openmm.py` (the FP64 check, the double context, the recommendation with and without FP64, a
  resumed segment's interval). The workstation's full suite on the branch before main moved: 22 failed, all failing on
  main too (TEST-WIN-1's lane tests, now fixed by #64, MOPAC, GUI); 5 left when re-run, the same 5 as on main.

## 2026-11-28: vibrations.from_hessian (ENG-3, branch `nightly/2026-11-28-eng-3-from-hessian`)
- `vibrations.analyze`'s second half is public as `vibrations.from_hessian`; `analyze` and the Psi4 frequencies
  (`qm.vibrations_from_hessian`) share it instead of keeping two copies.
- Old vs new on 15 cases (Psi4, MMFF, a custom calculator, dxtb): identical field by field (dxtb: its own run-to-run
  noise at 1e-13). Psi4 results gain `timings["thermo"]`.
- 172 passed in the affected test files on the workstation. Next ENG-3 bullet: QM charges for the exported conformer
  charges.

## 2026-11-28: planning after #65-#70: FF-1's decisions, FF-3 and FF-PIPE (branch `docs/ff-plan-2026-11-28`)
- BACKLOG and ROADMAP: #66-#70 marked done; Brandon's answers to FF-1's open questions (FF-1b); the CREST water phase
  paused for the FF-1 σ slabs; FF-3 (tune a fluorine force field) and FF-PIPE (force-field development as a pipeline
  in the app, its own workspace proposed) added. First slab: C8F18, σ 15.98 ± 0.86 mN/m against 14.50 (+10 %).
- Brandon's answers the same day, after the literature review: a Force Fields workspace of its own; ThermoML reference
  values (C6F14 12.23); alkane + perfluoroalkane mixtures as FF-3 targets; LigParGen charges for FF-2 with local CM5
  as the fallback.

## 2026-11-28: FF-1b, FF-1's follow-ups (branch `feat/ff-1b-followups`, PR #72; follows #71)
- **Why:** Brandon's answers to FF-1's questions (2026-11-28, recorded in #71): keep V3 = 0 for F-C-C-F with W&J's 0.25 as
  an option, give `oplsaa` hexafluorobenzene's own types, let the default force field fall back to `oplsaa-pf`, accept
  the FTOH ΔHvap excess, and take the reference σ from ThermoML.
- **The default `--ff`:** `type_molecule(ff=None)` tries `oplsaa`, then `oplsaa-pf` with a note; `ff_choice` (requested,
  used, automatic, reason) goes to README.txt, liquid_setup.json (`forcefield`), run.json (the component's
  `forcefield_requested/_automatic/_reason`) and ff.params. Any molecule `oplsaa-pf` types qualifies, not only
  fluorinated ones (ethanol, toluene). No GUI path writes liquid slabs yet (the Simulate panel will call the same
  function).
- **Ring C-F types in `oplsaa`:** 718 / 727 / 720 by the number of fluorinated ring neighbours, as `oplsaa-pf` and
  GROMACS; the two backends now agree on every molecule `oplsaa` types (test over 9 molecules x both F-C-C-F options).
  `scripts/check_oplsaa_params.py`: 97 checks against GROMACS and foyer, 0 differences; `check_oplsaa_pf_params.py`:
  204 entries, 0 mismatches (both re-run on the workstation with the source files).
- **The C6F6 pilot folder** `Runs\md-pilot-2026-11-20\c6f6_oplsaa_ewald\` written again with its original command
  (`--dispersion ewald`, defaults; plus `--engine lammps --gpu no`, ThermoML's 22.02 as `--sigma-ref`): 803 molecules,
  opls_720/721, lattice start (no Packmol on the workstation). The 2026-11-20 version is in `_superseded_2026-11-28\`.
- **F-C-C-F option** `--fccf-torsion wj2001`: W&J 2001 Table 5's V1 -2.5, V3 0.25 kcal/mol (= CL&P il.ff line 463) on every
  F-CT-CT-F; GROMACS' V3 = 0 stays the default. C6F14 bulk NPT on the workstation (100 molecules, 12 Å + tail, PPPM 1e-5,
  0.25 ns, the first 0.1 ns dropped, lmp.exe 2 OpenMP threads; `Runs\ff-1b-2026-11-28\c6f14_fccf\`): V3 = 0
  1.668 ± 0.007 g/cm³ (-0.4 %), V3 = 0.25 1.687 ± 0.006 (+0.7 %), against the measured 1.675 (FF-1's run with V3 = 0:
  1.667): +1.1 % with W&J's term, about two standard errors.
- **ThermoML** (TRC's file for doi:10.1021/je060199g, fetched 2026-11-28): C6F14 12.23 ± 0.14 mN/m at 298.15 K, C8F18
  14.47 ± 0.18 at 298.35 K, C6F6 22.02 ± 0.18 at 298.45 K, C7F14 15.10 ± 0.15 at 298.35 K (95 % expanded). 12.33 replaced
  in `md.long_range`, the tests and the current docs; DEVLOG entries and Runs reports keep theirs.
- Tests: ruff clean; on the workstation `test_md_oplsaa_pf`, `test_md_liquid`, `test_md_long_range`, `test_md_openmm`,
  `test_md_bench`, `test_md_bench_slab`, `test_md_sim`: 188 passed, 4 skipped (the full suite is CI's, TEST-WIN-1).

## 2026-11-29: TEST-WIN-1, the memory guard in a full run on the workstation (branch `nightly/2026-11-29-test-win-1-memory-guard`, PR #76)
- **Why:** the workstation's full runs (2026-11-22, -24, -27) lost 6-8 tests to the memory guard that pass alone:
  `test_vibrations.py` (3), `test_properties_solvent.py` (2), `test_pipeline.py::test_gfn1_xtb_real`,
  `test_spectra_panel.py::test_pipeline_frequencies_and_qm_trace`. The auto budget is the machine's available memory
  (at least 1.5 GB), which was 1.5-3.3 GB with the workstation's other work running, while the pytest process held
  3.4-4.0 GB late in the run ("finite differences estimated 0.0 GB for 3 atoms on top of 3.4 GB in use, budget 3.3 GB").
- **Change (tests only):** `tests/conftest.py`'s autouse `_memory_guard_sees_a_fixed_machine` makes
  `memory_guard.available_gb` return `TEST_AVAILABLE_GB` (64 GB) in every test. The guard's logic is unchanged and
  explicit budgets are still judged against the real resident memory; the guard's own tests set budgets, `available=`
  or `current_mb=` (one already patches `available_gb` itself, which still wins). New test
  `test_memory_guard.py::test_a_busy_machine_does_not_stop_the_dxtb_tests` (1 GB available, a 3.4 GB process).
- **Reproduced on the workstation** with a pytest plugin that reports 1 GB available and a 3.4 GB process, on the four
  files above: `main` 6 failed / 26 passed, the branch 32 passed.
- Tests: ruff clean; on the workstation `test_memory_guard`, `test_vibrations`, `test_properties_solvent`,
  `test_pipeline`, `test_spectra_panel`, `test_libcint_compat`, `test_conformers`, `test_lanes`: see the PR (the full
  suite is CI's).
- Also found (not fixed, BACKLOG OPENMM-2): an OpenMM run that blows up with finite energies runs on until NaN.

## 2026-11-29: SLAB-START-1, the liquid slab's start and its isotropy (branch `feat/slab-start-1`)
- **Why:** Brandon (2026-11-29): "Let's make those improvements and do a few reruns to see how the answer compares."
  Every lattice start so far copied one conformer onto aligned sites, and the OPLS-AA/PF slabs read σ high against
  ThermoML (C6F14 +2 %, C7F16 +5 %, C8F18 +10 %, C7F14 +13.5 %, C6F6 +16 %).
- **Random orientations** (`--orientation random`, the new default; `aligned` = the old start, checked number for
  number against main's `pack_lattice`): uniform rotations (quaternions from normal deviates) in cubic cells of the
  molecule's diameter + 2 Å. C8F18 (388 molecules) starts at 0.34 g/cm³ instead of 1.33 and is compressed in the same
  50 ps; a 60-molecule C8F18 box on OpenMM's CPU platform went through warm-up, compression (0.26 → 1.73 g/cm³), a
  10 ps anneal at 400 K, a 10 ps cool and the NPT without trouble. The tiny test protocol (0.5 ps compression) blew up
  with random orientations and keeps `aligned`.
- **Conformer ensemble** (`--conformers`, `--conformer-window`, `--conformers-from`): C8F18's own search gives 8
  conformers within 1 kcal/mol (MMFF94s; 64/64/64/60/48/48/28/12 molecules of 388), the first the single-conformer
  start's; C6F6 has one. A run folder's refined conformers are matched to the typed atoms by graph (equivalent atoms
  may come back relabelled).
- **Melt-and-cool** (`--anneal-temperature`): stages `anneal` and `cool` (kind `nvt`) between the compression and the
  NPT in `in.bulk` (with `run ... start stop`, so a resumed segment keeps the ramp), the OpenMM runner (`Cool`) and
  run.json.
- **`md.isotropy`**: S of the molecules' axes against the baseline of N random unit vectors corrected for the liquid's
  neighbour alignment (G2), after the bulk (`isotropy.json`, written by the supervisor) and per production block in the
  slab's centre and interfacial layers, plus the backbone gauche fraction. On the original slabs (read-only): C8F18
  centre S 0.055-0.087 per block (liquid baseline 0.060, p99 0.117; slope −0.002 ± 0.001 per block, no warn), bulk S
  0.058 (p99 0.096); C6F6 centre 0.034-0.041 (0.037, p99 0.073). The coordinator's ordering analysis of the same runs
  agrees (gauche 6-7 %, S ~0.07 vs ~0.05 for random vectors at N ≈ 400).
- **The frame check beside σ** (the coordinator's add-on, revised after Brandon's review: "I don't want to be
  flippantly adding a constant to the surface tension"): σ is the on-the-fly mean with its statistical error; the
  offset is a systematic term beside it (ok below half the statistical error or 1 % of σ); corrected and rerun values are
  stored and lead only with `--sigma-estimator`. C6F6: 23.97 ± 1.06 (stat), frame check +0.117 ± 0.001 (+0.5 %, an
  OpenMM-vs-LAMMPS difference, both double), ok (was reported as the rerun's 25.63 ± 4.18); C9F20 15.81 ± 0.97, frame
  check +0.29 ± 0.08 (+1.8 %, single-precision bias), ok (0.30 x the statistical error).
- **Blow-up guard** (the coordinator's second add-on, after the `l4x` control's bulk ran 6.5 GPU-hours at 2.8e14 K; made
  an option in both engines after Brandon's review): a thermo row outside 0.5-2 x the thermostat's temperature (no lower
  bound in the warm-up) or with a potential energy beyond 100 kT per atom (OpenMM: a jump from the row before; LAMMPS:
  in size, `fix halt`) stops the run with QB_ERROR; the bulk's end refuses a bulk outside 0.8-1.2 x T or 0.75-1.25 x the
  packing density. `--no-guard` and `--guard-*` flags; in liquid_setup.json, run.json and README.txt. Checked with
  lmp.exe on the workstation: a tiny hexane bulk with a melt-and-cool passes; a tight energy bound stops it at step 100
  (exit 3, QB_ERROR), a tight density band at the bulk's end leaves no bulk_final.data.
- Reruns: `Runs/slab-start-2026-11-29/` (README.md there), queued after the C8F18 controls on both machines.

## 2026-11-29: SIGMA-TA, σ by the test-area method on the saved frames (branch `feat/sigma-ta`)
- `md.test_area` and `quantabench-cli md test-area DIR` (registered from `cli_test_area.py`, so `md surface-tension`'s
  code, which SLAB-START-1 (#77) edits, is untouched): σ(±) = −kT ln⟨exp(−ΔU(±)/kT)⟩ / ΔA(±) and their mean (Gloor et
  al. 2005) on an OpenMM run's `slab.dcd` or a LAMMPS run's `slab.lammpstrj`, in double precision: a LAMMPS rerun of the
  strained copies with the run's own model (`in.slab` for a LAMMPS run, since A-fine's `liquid_setup.json` does not
  hold the settings it ran with; the LAMMPS form of an OpenMM run's model), or OpenMM's Reference platform.
- OpenMM runs could already sample the test area on the fly (`--ta-every`, OPENMM-1; the item's text missed it). The
  post-hoc version uses its deformation (`md.openmm_run.strained`, `molecule_com`: each interface's area × (1 ± ε),
  molecules rigid) and the same estimator: `md.openmm_sigma.test_area_sigma` now calls `md.test_area.estimate` (same
  numbers on its samples; `test_md_openmm.py` passes). On GPU-SCREEN-1's run (on the fly in OpenCL mixed precision,
  ε 5e-4) the two agree on the 5,001 frames both have: +0.029 ± 0.009 mN/m (on the fly − post hoc).
- The ε test on the double-precision C6F14 run, 2,001 frames: σ the same at 1e-4 and 2e-4 (−0.012 ± 0.016) and equal to
  the first-order (molecular-virial) value; +0.11 at 5e-4, +0.52 at 1e-3, +2.1 at 2e-3 (on A-fine's 101 frames the same
  terms have the other sign): the default is 2e-4. σ(+) and σ(−) agree at every ε, so the ± check is weak; the window
  check (smaller ε give the same σ) is in the report.
- Validation (ε 2e-4): C6F14 12.27 ± 0.87 (10,001 frames) and 13.24 ± 1.05 (GPU-SCREEN-1, 5,001) against 12.52 ± 0.39
  and 13.02 ± 0.63 from the pressure tensor; A-fine's 101 frames give 12.29 ± 9.36. FF-1 / chain slabs: C7F14 17.99 ±
  2.61 (PT 17.14), C8F18 16.04 ± 2.74 (15.98), C6F6 21.20 ± 1.79 (23.85), C7F16 14.48 ± 2.13 (14.17), C9F20 13.55 ± 1.10
  (15.52); all within 1.3 SE. `Runs/ff-chain-2026-11-29/test_area_summary.md`.
- Found on the way: the dump must carry positions to 1e-9 Å (rounding each configuration to 1e-7 Å put 6e-5 kcal/mol of
  noise into an atom-strained ΔU at ε 1e-5); unshifted real-space terms make a tiny ε noisy on a small box (atom strain
  at 1e-5 on 940 atoms: 10 % off LAMMPS' virial; at 1e-3: 0.2-0.7 %); a LAMMPS rerun keeps G and the meshes across
  strained boxes (the same configuration gives the same energy anywhere in a rerun).
- Tests: `tests/test_md_test_area.py` (11: 6 numpy-only, 4 with LAMMPS, 1 with LAMMPS and OpenMM) and
  `tests/test_md_openmm.py` (19 passed, 2 skipped) on the workstation; ruff clean.
- Next: the line in `md surface-tension`'s report after #77; whether to lower `ta_strain` to 2e-4 (Brandon).

## 2026-11-29: UI-10, search from the Help menu on every OS (branch `feat/ui-10-help-search`, PR #80)
- **Why:** Brandon (2026-11-29): "One thing I really like about Mac apps, is that on the Help tab, it's possible to
  search settings. Can we add something similar to the Windows/Linux versions?" macOS's own Help search finds menu
  items only; this also finds Settings fields and pages, the key bindings and the Methods guide.
- **Built:** `gui/help_search.py`: a search field at the top of the Help menu on Windows and Linux (it hands over to
  the search window at the first key, where the menu was); Help > Search menus and settings... (`help.search`,
  Ctrl+Shift+P, ⇧⌘P; rebindable) on every system, a menu item on native menu bars, under macOS's own search. The
  search window: results as you type, keyboard only, palette colours. Enter runs a menu command (a disabled one only
  says so), opens Settings at a page, section or field (focused, outlined for 1.6 s), opens Settings > Controls at a
  key binding, or the Methods guide at an entry.
- **The Settings index** is read from a Settings dialog built once for it and never shown (0.16 s on the workstation
  for the whole index: 79 menu commands, 9 pages, 22 sections, 89 fields, 94 key bindings, 62 guide entries). Labels
  come from the dialog's form rows, own texts, accessible names, captions and group boxes; the test fails on a field
  none of them names. Settings > Controls' table and key field got accessible names, the only fields without one.
- **Ranking:** exact > prefix > words > place/choices > tooltip; typos and letters-in-order only when fewer than 3
  results match otherwise (they had put "Strip these counter-ions" under "theme"), synonyms for a few words.
- Main window: `help_search` is one more panel of `_install_panels`; `open_settings(tab, field=, key=)` reveals a
  field or a key. `keymap.SPECS` has `help.search`; docs/CONTROLS.md lists it and why Ctrl+Shift+P.
- **Tests:** `tests/test_gui_help_search.py` (16). On the workstation (offscreen, below-normal priority): it with
  `test_gui_controls`, `test_gui_method_guide`, `test_gui_settings_compute`, `test_gui_settings_display`,
  `test_gui_declutter` and `test_gui_clipboard`: 82 passed, 1 skipped (no 3D view offscreen); ruff clean. Not the
  full suite.
- Screenshots: `docs/dev/screenshots/UI-10/` (offscreen, Fusion style: the Help menu's field, searches, a disabled
  command, a typo, Settings opened at a field and at a key, a dark palette).
- **CI on the first push:** ubuntu and windows green; macOS failed one test: the stand-in Help field's popup (macOS's
  real menu has no field) was closed by the time the Settings index arrived, so its results were not refreshed. Now
  the results refresh whether or not the window is still open, and the test checks visibility only off macOS.
- **The User guide's hook** (the coordinator, after a server restart): `help_search.register(provider)`, items with an
  `opener`, kind "user_guide"; USER-GUIDE-1 registers its chapters with one call, UI-10 does not import it.
- Open: the hand checks on Windows (the real menu's focus and hand-over), macOS and a Linux global menu bar; the
  key (Ctrl+Shift+P); whether the docks' own fields (Pipeline, Appearance) should be indexed too.

## 2026-11-29: USER-GUIDE-1, the User guide's format, viewer and first chapter (branch `feat/user-guide-1`, PR #84)
- **Why:** Brandon agreed to a task-oriented User guide beside the Methods guide; two other workers write chapters in
  parallel (40 your computers: PR #81; 60 troubleshooting), so the chapter format came first and is checked by tests.
- **Format and loader:** `src/quantabench/user_guide/NN-slug.md` with a `title` / `order` / `keywords` header;
  `quantabench.user_guide` reads them (`list_chapters`, `get`, `search`, `resolve`, `links`, `problems`, `text`).
  Heading anchors follow GitHub's rule, so a link like `../../../docs/INSTALL.md#updating` works in the app (opened on
  GitHub) and when the chapter is read on GitHub. A chapter whose body repeats its title as `# Title` (PR #81's) is
  shown as it is. hatch's wheel takes every file under `src/quantabench`, so the chapters ship without a packaging
  change.
- **Viewer:** Help > User guide... (`gui/user_guide_window.py`), the keymap action `help.user_guide` (no default key),
  Find in page on Ctrl+F through `help.guide_find`, which both guide windows now share (one action, so no key
  conflict). `MainWindow.show_user_guide(chapter, anchor)` for Help search (UI-10). `quantabench-cli guide`.
- **Chapters:** 00 (what the guide is, how it differs from the Methods guide) and 10 Getting started (what QuantaBench
  is, installing in short with links to docs/INSTALL.md, the launchers and Python environments, a first molecule
  with MMFF94s, the five workspaces, updating, where files live), each statement checked against the code and docs.
  OpenMM runs in its own conda environment; LAMMPS is the user's `lmp` program, not a conda environment as the brief
  had it: both run as separate processes whatever launcher started the app.
- **Checked with PR #81's chapter:** it loads and passes every check except its link to `60-troubleshooting.md`,
  which needs chapter 60 merged first.
- Tests: `tests/test_user_guide.py` (12: headers and links of every chapter, the checks on a synthetic folder, get,
  search ranking, the terminal text, the CLI, the window offscreen, the Help menu); with `test_gui_controls`,
  `test_gui_method_guide` and `test_method_guide`: 88 passed on the workstation; ruff clean.

## 2026-11-30: the merge train (#77, #78, #82, #85, #80, #84, #83, #81) and the small fixes (branch `fix/small-fixes-2026-11-30`)
- Brandon (2026-11-29/30): "Merge them all. Please do the small fix PR." The eight PRs were merged in order, each
  after `main` was merged into its branch (signed merge commits; CHANGELOG sections and DEVLOG/BACKLOG entries all
  kept) and its questions' answers were made as small commits (the PRs' bodies list them), with CI green on ubuntu,
  windows and macOS.
- The small fixes (this branch, BACKLOG FIX-10): the job dialog's Background label (a name in the UI, and "half
  capacity" where `priority.py` leaves a quarter of the threads free); a resumable `batch run` default folder
  (`dist.batch.default_run_dir`, `inputs_key` in `batch.json`); the job log written to `jobs.log` in the app's log
  folder (`quantabench.app_log`, `gui.job_queue.JobLog`; `doctor` prints the folder); Help > Search finds the User
  guide's chapters and sections (`gui.user_guide_window.help_search_items`, installed as a panel); Pádua 2002's title;
  FORCEFIELDS.md's ethers; INSTALL.md's `.venv`; the GAFF2 `--overrides` text; BACKLOG items FF-1c, MD-WATER-1,
  GUARD-2, DOCTOR-1.
- `batch run`: the default folder keeps its date (existing folders and `--list` batches are unchanged); only an
  unfinished folder of an earlier day with the same molecules, phases and method is continued, and the command says
  which folder it uses. Considered and not done: a date-free name (it would merge unrelated batches of the same file
  run months apart).
- The job log: `platformdirs.user_log_dir`, this computer's own (never the synced settings folder); the tests point
  `QUANTABENCH_LOG_DIR` at their temporary folder (conftest), so no test writes the real one.

## 2026-11-30: GPU-LABEL-1, what GPU each engine can use (branch `fix/gpu-label-1`, PR #87)
- **Why:** Brandon asked why Settings > Compute ("No GPU visible to PyTorch") and the status bar ("no GPU (CPU only)")
  said there was no GPU on the workstation while MD runs were using its Radeon. Both reported PyTorch's device only, and
  the "QuantaBench" launcher's `.venv` has PyPI's CPU build; OpenMM and LAMMPS reach the GPU in their own processes.
- **`quantabench.gpu_use`:** three `EngineUse` lines (ML potentials, OpenMM, LAMMPS) with a state (gpu, cpu, off, none,
  unknown), the GPU's name, the platform, FP64 and a tooltip; `status_text` makes the one-line summary. Sources, none of
  which opens a GPU context: the hardware report (the GUI's isolated probe), the checkout's environments
  (`launchers.find_variants`) with their PyTorch read from `torch/version.py` (`torch.version.cuda` / `.hip` say the
  build; PyPI's Windows wheel's metadata has no "+cpu"), this machine's profile (OpenMM's platforms, with
  `fp64_check`'s verdict or, for an older record, "FP64 yes (not verified yet)"; LAMMPS's `lmp -h` packages and
  accelerators from the MD benchmark), and the GPU's name from the Windows registry (`sensors.windows_gpu_registry`;
  AMD's OpenCL names the device "gfx1200", shown as "AMD Radeon RX 9060 XT (gfx1200)", or "AMD GPU (gfx1200)" from
  another computer's older profile).
- **Where:** Settings > Compute > GPU (three lines; "GPU" and "Device" are now "PyTorch GPU" and "PyTorch device";
  the folded summary is the status line), the status bar and its tooltip, Tools > Hardware report, the job dialog's
  note under GPU (hidden when the job runs on a worker), the Machines dock's Hardware column (with the lines as its
  tooltip), `doctor` and `doctor --json`, `machines`. The status bar change is only the GPU text (JOBS-PROGRESS-1 works
  on the status bar's progress at the same time).
- **Profiles:** `torch_environments` (name, launcher label, torch version, build, current) and `gpu_adapter`; folder
  names only, no paths. A profile written before shows the ML line without the launcher hint and the GPU as "AMD GPU
  (gfx1200)" until `machines --refresh` runs there.
- **The CPU-build note** (`resources.cpu_build_note`) told Windows users to install AMD's ROCm wheels over `.venv`,
  which would undo PERF-1; it now names the GPU launcher, else `install_windows.ps1 -Gpu rocm`.
- What the workstation shows (its real profile and environments, read only): status bar "GPU: AMD Radeon RX 9060 XT
  for MD · ML potentials on the CPU"; from "QuantaBench (AMD GPU)": "GPU: AMD Radeon RX 9060 XT for ML potentials and
  MD". The MacBook: "GPU: Apple M3 Max for ML potentials and MD" (OpenMM: "Apple M3 Max via OpenCL, FP64 no"; LAMMPS:
  "CPU only: this LAMMPS has no GPU package").
- Tests: `tests/test_gpu_use.py` (five computers as stand-ins: CPU PyTorch with an OpenCL FP64 GPU, ROCm, CUDA, Apple
  MPS with OpenCL without FP64, no GPU; unknown and missing states; `torch/version.py` parsing; the profile fields; the
  CPU-build note; `doctor`; Settings, the status bar, the job dialog and the Machines dock offscreen): 25 tests. With
  the affected files (`test_resources`, `test_gui_settings_compute`, `test_gui_machines`, `test_gui_run_on`,
  `test_public_text`, `test_user_guide`, two job-dialog tests and the profile/MD-benchmark `describe` tests): 72 passed
  on the workstation, offscreen at below-normal priority; ruff clean. CI then found `test_gui_declutter`'s check of the
  old GPU summary (fixed; it, `test_gui_help_search` and `test_gui_settings_display` pass). `test_profile`'s
  `local_profile` and `machines --refresh` tests were not run there: they run the real OpenMM probe. So does
  `test_gui_engines`' Detect now, which was started by mistake: its OpenMM probe ran for about 20 s beside an MD run on
  the GPU before it was stopped (the MD run went on; BACKLOG TEST-WIN-1 has the note).
  Screenshot: `docs/dev/screenshots/GPU-LABEL-1/settings-compute-gpu.png`.

## 2026-11-30: JOBS-PROGRESS-1, progress bars and ETAs for every job (PR #88, branch `feat/jobs-progress-1`)
- Brandon (2026-11-30) approved the plan (progress bars, ETAs from recorded data, runs started outside the app, one
  progress file, optional notifications and machine bars). Built as one PR.
- **The record** (`quantabench.job_progress`, pure Python): schema 1 (kind, state, stage, done/total/unit,
  rate/rate_unit, eta_s/eta_text/eta_note, started/updated/heartbeat/heartbeat_s, pid/host, message/error, stages,
  items). `progress.<kind>.json` for a job that shares its folder (the rerun and test-area beside the MD run's
  record): two writers never share a file. The OpenMM child processes of the rerun and of test-area write the record
  themselves while the parent's writer has no heartbeat, so the two do not overwrite each other.
- **ETAs:** `BatchEta` weighs by the CREST cost model only when every molecule of the call runs CREST (a mixed "auto"
  batch counts molecules: CREST and RDKit costs are not in one unit); before 3 molecules and a minute it uses
  `telemetry_runs`' throughput of the folder's earlier calls (rough), else "estimating...". The lanes start the
  largest molecules first, so a count-based ETA errs long, never short.
- **Outside runs:** `job_progress.scan` walks the output folder 3 levels down, stops at run folders (`run.json`,
  `jobs.sqlite`), skips hidden and `_` folders, and gives up after 4,000 folders or 4 s; a held job table without a
  record (an older QuantaBench) is read with `jobs.open_run` (read-only). Stalled: no heartbeat for 5 minutes (or 5
  heartbeat intervals); stopped: the record is from this computer and its pid is gone; an MD record left "running"
  by a dead supervisor takes `run.json`'s end state; a chain's `run_status.txt` exit code tells a dead run's end. The
  GUI scans every 15 s while the dock is shown (every minute otherwise) on a worker thread, and asks the workers every
  30 s while it is shown; its own jobs' folders and remote ids are left out.
- Checked against the Runs folder's chains (read only): both `run_status.txt` formats ("start TIME / exit CODE TIME"
  and "start NAME TIME ... / exit NAME TIME CODE", a UTF-8 BOM, an empty exit code) and an MD `progress.json` from
  before the shared fields (a scrubbed copy is `tests/data/progress/md_running_old`). `python -m
  quantabench.job_progress` over the workstation's whole Runs folder took 1.3 s and found the two MD runs going (one
  there at 62 ns/day, one on the other machine through SyncThing), the ended chains of the last days, and an old chain
  with a start line and no exit line, which is now hidden once its folder is older than the window (24 h).
- Not touched: `gui/settings_dialog.py` and the status bar's GPU text in `gui/main_window.py` (GPU-LABEL-1 changes
  them); the options live in the Jobs dock's Options menu. The User guide has no chapter 30 yet (BACKLOG).
- Tests: `tests/test_progress.py` (20) and `tests/test_gui_job_progress.py` (5, offscreen), with the touched files'
  tests (jobs, batch, md_sim, md_supervisor, md_test_area, md_openmm, md_bench*, profile, local_worker, gui_jobs,
  gui_md_jobs, gui_machines, gui_run_on, gui_machine_monitor, settings, public_text); ruff clean.

## 2026-11-30: JOBS-PROGRESS-2, the Settings page, stall notifications, User guide chapter 30 (branch `feat/jobs-progress-2`)
- Brandon (2026-11-30) accepted the suggested answers to the questions of #87 and #88 and asked for the Tools >
  Settings page and chapter 30. What that changed: #88 Q2 (a Settings page) and Q5 (notify when a run stalls), #87 Q3
  (refuse "On (require it)" without a PyTorch GPU). Q1, Q3, Q4 and Q6 of #88 and Q1, Q2 of #87 keep the code as it is;
  #87 Q4 (`machines --refresh` on the workstation after the MD runs) is an action, scheduled there for when the GPU
  is free.
- **Settings > Jobs** (`SettingsDialog._jobs_tab`, the second page): the three Options menu items with the dock's
  own labels (`job_monitor.NOTIFY_LABEL`, `OUTSIDE_LABEL`, `MACHINE_BARS_LABEL`), and `outside_hours` (a spin box,
  1-336 h, greyed out while the outside runs are off). `result_settings` writes `Settings.jobs`;
  `MainWindow.open_settings` calls `JobMonitor.apply_settings` after OK (`set_option` uses it too), which rescans
  the outside runs when they are on and clears them when off. Help > Search indexes the page (the label test passes).
- **Stall notifications** (`JobMonitor._notify_change`): running -> stalled notifies ("... stalled", the reason, "it
  may still be running ...; nothing was stopped", the information icon); running or stalled -> an ended state
  notifies as before (an end after a stall used to give none). A run first seen in a state gives none, so opening the
  app over old stalled runs is quiet. The Options item is now "Notify me when a job ends or fails, or a run stalls".
- **"On (require it)"** (`gpu_use.require_gpu_problem`, `JobDialog.gpu_problem`): only for Run on = this computer,
  from the window's hardware report (no probe); "unknown" or no report yet is not refused (the run's own
  `select_device` still stops it). It is added to the dialog's problems, so Submit is disabled with the reason, as
  for the other problems. The method is not looked at: `pipeline.run` calls `select_device` before any molecule.
- **Chapter 30** (`user_guide/30-running-jobs.md`): written from the code (job dialog, queue, monitor, review,
  `job_progress`), not from the plan; links checked by `test_user_guide`.
- Tests: `test_gui_job_progress` (+2: stall notifications, the Settings page and `apply_settings`), `test_gpu_use`
  (+2: the refusal's text and when the dialog refuses), `test_gui_engines`' tab list. On the workstation, offscreen
  at below-normal priority: `test_gpu_use`, `test_gui_job_progress`, `test_progress`, `test_settings`,
  `test_public_text`, `test_gui_help_search`, `test_gui_settings_*`, `test_gui_jobs`, `test_gui_controls`,
  `test_gui_declutter`, `test_user_guide`: 142 passed, 1 skipped (no 3D view offscreen); ruff clean. `test_gui_engines` was not run there (its Detect now runs the real OpenMM probe while MD uses the GPU:
  TEST-WIN-1); CI runs it. Screenshots checked by eye (scratch, not committed): the Settings page and the job
  dialog's refusal in the CPU environment.

## 2026-11-30: ENV-1 PR 1, ML refinements in the GPU environment by themselves (branch `feat/env-1-one-launcher`)
- Brandon (2026-11-30) asked for ENV-1 (the backlog item of 2026-11-29). PR 1 does the helper and the runs that go
  through one process (`pipeline.run`, `jobs.run_resumable`'s loop, the GUI's builds); GPU lanes are PR 2. Stacked on
  JOBS-PROGRESS-2 (#89: `gpu_use.require_gpu_problem`).
- **Where the device comes from** (`gpu_env.device_for`): `select_device` as before; when that is the CPU only because
  this environment's PyTorch has no GPU (GPU auto or on, GPU environment auto) and the checkout has another `.venv-*`
  with a ROCm or CUDA build, "gpuenv:cuda:N". `run_molecule` splits it at once (`gpu_env.split`): every step computes
  with "cpu" as before, and only the refinement with an ML potential goes to the helper (`wants_helper`: AIMNet2;
  dxtb only with dxtb GPU = on, since `torch_compat.dxtb_device` keeps dxtb on the CPU on cards that need routing).
  The engine fallback order (auto) is kept: an engine error from the helper tries the next engine, as in-process.
- **The helper** (`chem.gpu_worker`): `python -m quantabench.chem.gpu_worker THREADS PRIORITY DEVICE` with the GPU
  environment's console Python, PYTHONPATH = this process's `src` first (so a worktree's code runs there too),
  `proctree.start` (kill-on-close job on Windows), stderr to `gpu_worker.log` in the app's log folder. Length-prefixed
  pickles; hello with Python, RDKit, QuantaBench versions (it is refused when one differs), device and GPU name.
  `refine_here` is the in-process refinement (batched where `use_batched` says so) on its device; log lines stream
  back. The caller polls `should_stop` while waiting (a cancel or time limit kills the helper and raises
  `Cancelled`). One helper per process and (Python, device), closed at the end of `pipeline.run` /
  `run_resumable`, after 15 idle minutes, at exit; `hard_exit_if_needed` at its end (ROCm's teardown can hang).
  On Windows a venv's `python.exe` is a launcher that starts the real interpreter as its child: the helper's own pid is
  the hello's, not `Popen.pid` (the job takes both).
- **Fallbacks** (`pipeline._refine_in_gpu_env` returns None, the refinement runs here, a note says why): no GPU
  environment; an MD engine running on this computer (`gpu_env.md_on_gpu`: an `openmm_run` process, or `lmp` with
  `-sf gpu`/`kk`; checked at most every 30 s) — no GPU sharing until SCHED-3 PR 2's ledger; a helper that did not
  start (cached for the run) or crashed. GPU "On (require it)" with no usable GPU environment: the molecule fails.
- **Records:** `result.device` is the helper's device after a refinement there (the summary's `device` column and the
  telemetry's GPU class are right for the step that used the GPU), with a note "aimnet2 refinement on cuda:0 (GPU) in
  the GPU environment .venv-rocm (PyTorch ...) (ENV-1); the other steps on the CPU here"; the refine stage's engine
  label names the helper's device.
- **Settings and labels:** `ResourceSettings.gpu_env` / `BuildConfig.gpu_env` ("auto" | "off"; a resource field: in
  `worker.RESOURCE_FIELDS`, so a worker uses its own; in telemetry's `COST_FIELDS`), Settings > Compute > GPU
  environment, `build --gpu-env`. `gpu_use.ml_use(gpu_env=...)` (default "off", so other callers and the old tests
  keep their lines): the ML line names the GPU environment and has state "gpu", so the status bar says "... for ML
  potentials and MD". `doctor`'s "GPU env" line (`cli.doctor_gpu_env`, JSON `gpu_env`) starts the helper for a moment
  unless an MD run is on the GPU. The job dialog no longer refuses "On (require it)" when the GPU environment will run
  the ML refinements.
- **Checked on the workstation without the GPU** (the C8F18 MD study is on it): the real `.venv-rocm` as the GPU
  environment with its helper on device "cpu" (no GPU context): hello in 11.3 s (Python 3.12, RDKit 2026.09.1, torch
  2.9.1+rocm7.2.1, aimnet 0.2.0 there vs 0.2.6 here); PFBA with AIMNet2, 3 conformers: energies equal to the
  in-process ones within 2 µeV, the note, no helper left after the run. A refinement on the Radeon itself waits for
  the GPU to be free (a hand check).
- Tests: `test_gpu_env` (finding the environment from stand-in venvs, the override, `device_for`, `split`,
  `wants_helper`, `md_on_gpu`, the ML line and the dialog's rule), `test_gpu_worker` (frames; a helper with this
  interpreter on "cpu": start, ping, kept alive, cancel, an MMFF refinement both ways, the fallbacks, a run on
  "gpuenv:cpu" without an ML method; with AIMNet2 installed, a refinement there equal to here), `test_gpu_use`
  (Settings > Compute's GPU environment row, the status bar and `doctor` with Auto and Off). With `test_pipeline`,
  `test_jobs`, `test_lanes`, `test_worker`, `test_cli` (not its full `doctor`: it opens OpenMM's GPU context),
  `test_telemetry`, `test_settings`, `test_gui_settings_compute`, `test_gui_help_search`, `test_resources`,
  `test_local_worker`: 411 passed, 3 skipped (POSIX-only) on the workstation, offscreen at below-normal priority; ruff
  clean.

## 2026-11-30: PRs #89 and #90 merged; the Jobs dock on every submit; the GPU helper ends beside MD
- Brandon approved #89 (JOBS-PROGRESS-2) and #90 (ENV-1 PR 1); both merged (main 46ee5c8).
- **The Jobs dock on every submit** (his answer to the Settings question: "if someone submits a job, have the jobs
  page stay open"): `JobMonitor.show_dock` from `_on_added`, so Run (F5), Run selected, Resume run folder and Run MD
  folder show it too, in any workspace; before, only the job dialog's Submit did. Test
  `test_a_submitted_job_brings_the_jobs_dock_into_view` (Build workspace, a job ends, the dock closed by hand).
- **ENV-1, beside MD:** `pipeline._refine_in_gpu_env` now also ends a helper left from earlier molecules when it finds
  an MD run on the GPU (`gpu_worker.close_all`), so the helper does not keep its GPU context through the MD run.
  `test_gpu_worker`'s fallback test checks it.
- **ENV-1 decisions recorded:** one app as the goal (the second launcher goes in PR 2; `.venv-rocm` stays only as the
  helper's environment); PR 2 order GPU lanes, then the rank step and frequencies.

## 2026-11-30: PRs #91 and #92 merged; TEST-WIN-1 (PR #76) brought up to date with `main`
- Brandon (2026-11-30): "You can merge those PRs now." #91 (the Jobs dock on every submit; the GPU helper ends
  beside MD) and #92 (User guide chapter 70, files and formats) merged after CI passed on all three OSes.
- #76 was 78 commits behind `main`, so `main` was merged into its branch. Conflicts only in BACKLOG and this file:
  TEST-WIN-1's memory-guard bullet kept beside GPU-LABEL-1's OpenMM-probe bullet, and this branch's 2026-11-29 entry
  kept before `main`'s. `main` has no memory-guard fixture of its own, so the change still applies; CI reruns it.

## 2026-11-30: USER-GUIDE-1 chapter 70's follow-up, and #76 merged (branch `docs/user-guide-ch70-followup`)
- Brandon (2026-11-30): "Merge 76 please." #76 (TEST-WIN-1) merged after its CI passed on all three OSes with `main`
  merged in.
- #92 (chapter 70) left BACKLOG, DEVLOG and CHANGELOG alone while #76 and #91 edited them. Here: USER-GUIDE-1 lists
  chapters 30 (PR #89), 60 (PR #83) and 70 (PR #92) as done; a CHANGELOG entry for chapter 70.
- #92's questions, Brandon's answers: (1) the synced-folder ignore list: "I'm not sure. I don't want the exact paths of
  my system in the guide." Chapter 70 has none: its folders are each OS's standard locations written with `%APPDATA%`
  and `~`, and the ignore list is file patterns (`*.sqlite-wal`, `*.restart`, ...) that any synced results folder
  needs, so the list stays. New `test_public_text.py::test_no_home_folder_paths_in_the_user_guide` fails on a home
  folder with a name in it (`C:\Users\NAME`, `/Users/NAME`, `/home/NAME`; `<...>` and `...` stand-ins pass) or a
  Tailscale address in any chapter; today's chapters pass (chapter 60's `wsl:/home/...` is a stand-in).
  (2) "Sure": chapter 10's Where files live ends with a link to chapter 70.

## 2026-12-02: USER-GUIDE-1, chapters 20 (a tour of the workspaces) and 50 (the settings reference)
- **Chapter 20** (`20-workspaces.md`): the activity bar, what every workspace shares (views, playback bar, mouse modes,
  the views' keys, the Molecules and Results docks, menus, toolbars, status bar), the five workspaces with their docks
  and commands, arranging the docks, and a typical task through them. Checked against a dump of an offscreen
  `MainWindow` (every menu item with its key, every toolbar, every dock with its buttons and tabs, each workspace's
  docks; no event loop, so no hardware probe), `gui/keymap.py`, `gui/workspaces.py` and the panels' docstrings. The
  workspace keys on macOS are ⌥⌘1 to ⌥⌘5 (`keymap._ws`: "Ctrl+Alt+N", Ctrl being Command), as chapter 10 says.
- **Chapter 50** (`50-settings-reference.md`) is written by `scripts/write_settings_doc.py` (`--check` as
  `write_methods_doc.py`). It builds `SettingsDialog(Settings(), None)` offscreen with the settings, cache and
  window-state folders in a temporary folder, walks it with `help_search.settings_index` (so it sees what Help > Search
  sees, in the dialog's order) and writes each page, section and field: label, tooltip and ⓘ text (Qt rich text to
  Markdown), choices, default, where it is stored and the command line. `FIELDS` says what a field stores
  (shared / this computer's entry in a `PER_MACHINE_TABLES` table / window settings / `settings_location.json`), the
  commands, and a text where a tooltip is missing or names the computer (the PyTorch device, the GPU environment's
  "Found:", the MD engine's "Saved for <name> only", the notification tooltip's no-tray line). `ELSEWHERE` says where
  the settings.py values the dialog does not set are set (the Pipeline dock, the Machines dock, `machines set`,
  `monitor --set`, `worker`, `grid build`, or settings.json only). The text down to the marker line is hand-written
  and kept.
- **The checks** (`tests/test_settings_doc.py`): the chapter equals what the script writes; a dialog field that
  `FIELDS` does not describe, a settings.py value in neither table, a `FIELDS` widget the dialog lacks and a command or
  option `quantabench-cli` lacks are each reported (the test adds one of each); the chapter never names the computer
  it was written on; `--check` from the command line.
- Found on the way (not changed here): `build --twist-boat-seeds`' help says "default 5" while Settings and
  `BuildDefaults` say 20; `Settings.recent_files` is not used (Open recent project keeps its list in the window
  settings); `quantabench-cli settings` prints the whole file, the worker token included (the chapter says so).

## 2026-12-01: TA-DEFAULT: the test-area σ on the fly by default on GPUs with FP64 (branch `feat/ta-default-fp64`)
- Brandon (2026-12-01), after TA-TIMING (`Runs/ta-timing-2026-12-01/summary.md`: C8F18, 10,088 atoms, OpenCL mixed on
  the RX 9060 XT with double-precision σ samples; one test-area sample ~36 ms, +13.9 % wall time every 200 fs, +28.3 %
  every 100 fs, +2.8 % every 1 ps by the same cost; thinned on one trajectory, every 200 fs within 10 % of every 100 fs
  in error per ns, every 1 ps 25-65 % worse): "Yes, please make that default". The study's own 10 % rule had called
  14 % not modest; the docs say so.
- **The rule** (`md.openmm_engine.resolve_ta_every`, `TA_DEFAULT_FS` = 200): `LiquidSlabConfig.ta_every` is now
  `int | None`, None = auto (`--ta-every auto`, the default; "auto" in a JSON becomes None). Auto = every
  round(200 fs / dt) steps where the slab segment's σ samples go to the second double-precision context on a GPU
  platform (`sigma_precision` "double", i.e. GPU-SCREEN-2's `fp64_check` passed), else 0: GPUs without FP64 (Apple),
  `sigma_precision run`, a run already in double precision on the GPU (not measured: conservative), the CPU and
  Reference platforms. An explicit number, 0 included, is used as given on any platform. Folders written before keep
  their `ta_every` 0.
- **Per segment, two places, one function:** the supervisor (`choose_ta_every`, from the probe's `has_fp64` through
  `choose_sigma_precision`) records it in the slab segment's `build` (`ta_every`, `ta_every_fs`, `ta_source`
  "default"/"set", `ta_why`) and `supervisor.log`; `md.openmm_run.Runner.ta_setting` decides the same from the same
  inputs (the supervisor passes `--sigma-precision` already resolved; `sigma_mode` runs `fp64_check` once and keeps
  it), so no new command-line argument. Resumed slab segments: the default continues only where `test_area.txt`
  exists (the slab started with samples) and the machine qualifies; it never starts them mid-run, and a move to a
  machine without FP64 stops them (the file keeps the samples so far). The cutoff-shift group is added whenever KB or
  TA samples are taken, as before.
- **Recorded:** `test_area.txt` gets `# ta_every N steps (F fs); default|set; why` after its `# sigma_precision` line
  (ASCII only: `np.loadtxt` reads the file), and a resumed segment now writes `# segment from step S` plus both tags
  like `sigma_kb.txt` does; `md.openmm_sigma.read_ta_setting` reads them; `test_area_sigma` puts them in
  `sigma_test_area.setting`; the report's row says "every 200 fs, the default on a GPU with FP64" or "as set";
  `surface_tension._ta_every_fs` takes the interval from that line (the folder's `ta_every` for older files; before, an
  auto folder would have read None as 1 step). The log gets a `QB_TA` line. At build time: README.txt's line,
  `run.json`'s `parameterization.physics.engine` (`ta_every` "auto" or the number, `test_area` in words), the
  build's printout, `ENGINE_NOTE`, and `md liquid-slab --help`.
- **Protocol:** `test_area.txt` is in the OpenMM slab part's outputs whenever it may be written (auto or N > 0), so a
  resume cuts it; `pause_every` counts the default interval (200 divides the 1000-step block, so nothing changes at
  1 fs).
- Docs: docs/SURFACE_TENSION.md ("On the fly by default on a GPU with FP64": the rule, the records, the timing table
  and why 200 fs), docs/ENGINES.md, the methods guide's test-area entry (docs/METHODS.md regenerated), User guide
  chapters 60 and 70, CHANGELOG, BACKLOG (SIGMA-TA).
- Tests: `tests/test_md_ta_default.py` (the resolver on an FP64 GPU, Apple, CPU/Reference, explicit values incl. 0,
  resumes; the config, protocol outputs and README; `--help` and `--ta-every` parsing; the supervisor from mocked
  probe records; `Runner.ta_setting` with `fp64_check` mocked; `run.json` per slab segment through the real
  supervisor with a stand-in for the OpenMM process, five cases; `test_area.txt`'s header, `read_ta_setting`, the
  analysis and the report row); `test_method_guide` (the default is None, 200 fs) and `test_md_openmm`'s
  `set_engine` test (the auto folder lists `test_area.txt`). On the workstation, with nothing opening a GPU context
  (the OpenMM-process tests of `test_md_openmm` and `test_md_test_area` deselected while MD runs on the GPU):
  `test_md_ta_default`, `test_method_guide`, `test_md_openmm`, `test_md_test_area`, `test_md_sim`, `test_md_liquid`,
  `test_md_supervisor`: 149 passed, 5 skipped. Ruff clean.
- Hand checks for Brandon (they need the GPU): a short OpenMM slab with no `--ta-every` on the workstation (expect
  `ta_source` "default", `ta_every` 200 in run.json and a `test_area.txt`), the same on a Mac (expect none), and
  `test_md_openmm.py` in full when the GPU is free.

## 2026-12-02: GUARD-2 + OPENMM-2, the blow-up guard's checks in the run supervisor (branch `fix/guard-2-openmm-2`, PR #97)
- **Why:** Brandon picked GUARD-2 and OPENMM-2 (2026-12-01). SLAB-START-1 (#77) had put the guard into both engines:
  OpenMM's runner checks every thermo row itself (the temperature band and the potential energy's jump); LAMMPS' `fix
  halt` bounded the energy's size (|PE| within 100 kT per atom), which stops a liquid whose energy is large, not one
  whose energy jumps. Still open: LAMMPS' jump check, the bulk's end against the NPT's own plateau (it was checked
  against the packing density only: l4x's 1.98 g/cm3 bulk was 1.12 x it, inside 0.75-1.25), and the supervisor's
  message after a blow-up, which still said `continue with: md resume` (l4x's FAILED note: don't).
- **`md.guard`** (new, pure Python, as `md.supervisor`): `ThermoGuard` checks each LAMMPS thermo row as
  `md.telemetry.LogTail` reads it (new `on_row` hook, with the row's own block header): a temperature or energy that is
  not finite, or a potential energy that moved by more than the folder's `guard_pe_kt` (100) kT per atom at the
  thermostat's temperature (`thermostat_T`: the anneal's and the cool's ramp) since the row before. Rows without
  dynamics (minimization, a `run 0` before the velocities: T 0) are passed over; a step counter that goes back
  (`reset_timestep`, the slab's start) starts the comparison again. The supervisor polls every 2 s; on a trip it stops
  LAMMPS (`should_stop`), fails the segment with `QB_ERROR: blow-up guard: ... (the run supervisor, from the log)` and
  appends that line to the log; rows read after LAMMPS ended are checked too. LAMMPS only: OpenMM's runner has the
  same check in-process. `md.openmm_run` is untouched (another branch edits it).
- **LAMMPS inputs:** `guard_lines` keeps `fix halt` on the temperature and drops the size term (`qb_g_pe`,
  `qb_g_tmax`, `abs(pe)`); the comment names the supervisor's jump check. `lmp -in in.bulk` by hand has the input's
  own checks only (T, the bulk's end against the packing density). SLAB-START-1's LAMMPS folders keep their inputs'
  size term and get the supervisor's checks on top.
- **The bulk's end against its plateau** (`plateau_problem`, OPENMM-2): after a liquid slab's bulk part (both engines,
  before the slab), the mean density of the NPT's last tenth of `bulk_density.txt` blocks against the median of its
  second half before that; more than `guard_bulk_plateau` (0.05) off fails the segment and renames
  `bulk_final.data` to `bulk_final.rejected.data` (so neither the slab nor `md resume`'s next part starts from it; the
  bulk part is not done). Fewer than 50 blocks (test protocols): not checked, and the log says so.
- **Start over, don't resume:** after a blow-up (`md.guard.is_blowup`: the guard's errors in either engine and
  OpenMM's "the energy is not finite ... (the run blew up)"), `supervisor.log` and `md status` say `the run blew up:
  start it over from a new folder (... -o NEWDIR), not with md resume, which continues from the last checkpoint, and
  that can already hold the blow-up`, instead of `continue with: md resume`. `md resume` itself is not refused
  (question in the PR).
- **Thresholds:** `LiquidSlabConfig.guard_bulk_plateau` (0.05, validated 0-1), `md liquid-slab --guard-bulk-plateau
  TOL`; run.json's `protocol.guard` gains `energy_check: "jump"` and `bulk_end_plateau_tolerance`; README.txt and the
  build's printout say the jump is checked by the supervisor for LAMMPS. Folders without a record: OpenMM gets the
  defaults (as its runner does), LAMMPS none (as its inputs have none).
- **Calibrated on the real runs** (read-only; a scratch script ran the branch's `ThermoGuard` and `plateau_problem` on
  their logs and `bulk_density.txt`): FF-1/FF-1b's ten LAMMPS bulks (2,000-2,100 atoms; hexane and toluene with a
  resumed `log.bulk.seg2`) and the OpenMM C8F18 controls, chain and slab-start runs (10,005-40,352 atoms; bulks and 12-ns slabs): no trip anywhere. Largest
  jump 1.33-1.55 kT per atom (the warm-up's first ps), everything else below 0.11; the NPT's last tenth within 0.989-
  1.012 x its plateau. l4x: the jump check trips at step 248,000 (6,394 -> 4.8e20 kcal/mol, ~2e16 kT per atom), and its
  slab's first rows too; its plateau check gives 0.865 x (refused). The 0.05 tolerance is 4x the healthy worst; the
  1-ps blocks' scatter (rel. SD 0.3-1.8 %) is averaged over the last tenth.
- **Also from OPENMM-2 (small):** a segment whose LAMMPS ends with a signal (negative return code, POSIX only) after
  its done tag and "Total wall time" is done, as `md.openmm_sigma`'s rerun already decides (the PyPI wheel's MPICH
  on macOS: exit -15 in MPI_Finalize); `LogState.wall_time` keeps the line.
- Docs: User guide ch. 60 ("A run blew up", "Start a run that blew up over"), ENGINES.md (the guard's table and text),
  the Methods guide's `st-slab-build` (METHODS.md rewritten), `md/__init__`'s module list.
- **Tests:** `tests/test_md_guard.py` (13: the rows of a real hexane LAMMPS log and of l4x's blow-up as fixtures, the
  plateau on synthetic series, the settings, and the supervisor with a stand-in LAMMPS that writes its log in chunks:
  a jump stops it, a jump in the last rows, a bulk off its plateau, a healthy run, the guard off, an OpenMM bulk, a
  signal after the input's end); `test_md_slab_start.py` updated (the inputs' guard, the record, the CLI option; the
  real-LAMMPS test now trips on a tight T band and checks that the energy is the supervisor's). On the workstation,
  offscreen at below-normal priority: `test_md_guard`, `test_md_slab_start`, `test_md_sim`, `test_progress` 64 passed;
  `test_method_guide`, `test_user_guide`, `test_gui_md_jobs`, `test_gui_job_progress`, `test_gui_method_guide` 90
  passed; with the `.venv`'s PyPI `lmp` (CPU only, `QUANTABENCH_LAMMPS`): the real-LAMMPS guard test, the four
  `test_md_supervisor` runs (not the GPU one) and `test_lammps`'s steered pull as a job, all passed. Not run there:
  `test_md_openmm` (its OpenMM probes open GPU contexts while the workstation's GPU runs MD). Ruff clean.
- **Left (OPENMM-2):** the GAFF2 LJ-PME comparison and the Metal platform (runs, upstream); frames only in the
  production part (touches `openmm_run`/`openmm_sigma`, which another branch edits); the cost of Coulomb 1e-6 on the
  GPU package (a GPU measurement); MPICH's netmod in the PyPI wheel; the on-the-fly σ error bar (a decision).

## 2026-12-02: SIM-3 PR 1, pre-flight checks for MD setups (PR #98, branch `feat/sim-3-preflight`)
Brandon picked SIM-3 on 2026-12-01. Design: `docs/SIMULATE_DESIGN.md` §15.2; built as `md.preflight`.
- **The module:** `check(system, parameterization, protocol, molecules=, config=, setup=, inputs=, folder=) ->
  [Finding]` over 14 setup checks (ids in `SETUP_CHECKS`), `check_liquid` / `check_smd` for the writers,
  `check_folder` for a run folder (the setup checks from `run.json` and the setup JSON, the engine review with a
  LAMMPS build, and the after-the-fact checks of whatever outputs exist). A check that raises gives a note, never a
  stop. Pure Python but the bulk-density statistics (numpy, lazily).
- **Where it runs:** the two writers before writing (and again after packing); `md run` before the first segment
  (refuses on an error; `--ignore-preflight`), the LAMMPS build's packages against the inputs' styles, each part's
  outputs when it ends, a LAMMPS slab's k-space meshes from its log once the production run has set up (alerts in
  `progress.json`); `md check`; `md status`; Simulate > Run MD folder... (`job_monitor.preflight_box`: an error has
  Close only, warnings Run anyway / Cancel); the Surface builder's status line. `md.bench` builds its boxes with
  `force=True`.
- **Choices made where the design did not settle them** (questions in the PR):
  - rc + the neighbour skin over half the box is a warning, not an error (LAMMPS handles several images; OpenMM's
    own limit, rc < L/2, is the error);
  - the rigid pull's cutoff against its surface cell is a warning (the adsorbate meets its images; LAMMPS runs it),
    and a charged cell with an integral charge a warning (PPPM's background), as the writer's note was;
  - the overlap warning is below 0.75 x the packing tolerance, not below it (Packmol meets its 2 Å only
    approximately: 1.97-2.06 Å in the pilots; a lattice start left C7F14 at 1.88 Å and ran fine);
  - the time step: an error below 7 steps per period of the fastest free bond (2 fs with free C-H: 5.7), a warning
    below 10 (1 fs with free O-H: 9.0);
  - after-the-fact errors (the log's k-space mesh) never stop a run;
  - the GUI cannot run past an error (only `md run --ignore-preflight` can).
- **The real run folders** (`check_folder` over every liquid-slab and SMD folder in the Runs folder on the
  workstation, read-only, `scratch/check_runs.py`):
  - **no setup error in any folder**; the current ones (slab-start, ff-chain, ff1-slabs, the C8F18 controls,
    ta-timing: OpenMM LJ-PME) have no setup warning either;
  - setup warnings where expected: the legacy pilots' pre-MD-LR k-space records, the 12 Å cutoff and Coulomb 1e-5 of
    FF-1's bulk-only validation folders (and their 28-32 Å boxes as slabs), FTOH 3:1's transferred torsion and its
    9.0 steps per O-H period at 1 fs;
  - the log check flags the known-biased pilots and nothing else: A (dispersion 2 x 2 x 8, h·G 4.29; Coulomb 0.58),
    B (Coulomb 12 x 12 x 45, 0.69), C (18 x 18 x 60, 0.71) and the GAFF2 pilot (dispersion 4 x 4 x 24, 1.82); A-fine
    passes (18 x 18 x 90, 0.52);
  - the bulk check finds the NPT density still falling in 7 C8F18/C9F20/C7F16 runs (-0.6 to -1.2 % between the
    halves, 3-6 standard errors: lattice starts compressed to an estimated density above the force field's) and an
    equilibrated start past the middle of the NPT in 11 runs (4 of them FF-1's 200 ps validation NPTs); the
    SLAB-START-1 starts (melt-and-cool, conformer ensemble) pass.
- Tests: `tests/test_md_preflight.py` (28), `tests/test_gui_md_jobs.py` (the dialog). Fifteen tests that write toy
  slabs (a cutoff over half the bulk box) now pass `force=True` / `--force`. `python -m quantabench` now makes its
  console streams safe as `quantabench-cli` does (the supervisor's log lines carry σ and Å).
- Left: the Simulate panel's review (SIM-1 PR 2), SIM-2's templates, ring spearing and the force after the
  minimization, the run time against a time window (BACKLOG SIM-3).

## 2026-12-02: ENV-1 PR 2a, GPU lanes in the GPU environment
- **What:** from the "QuantaBench" launcher (`.venv`, PyPI's CPU PyTorch) a lane spec's "gpu"/"gpuK" items and
  `plan_auto`'s GPU lane were refused or dropped ("no usable GPU"). Now, when this environment's PyTorch has no GPU,
  the GPU environment is on Auto and one exists, such a lane gets the device "gpuenv:cuda:N"
  (`gpu_env.lane_device`), which `pipeline.run_molecule` already understood (PR 1): the lane computes on the CPU and
  sends its ML refinements to a helper of its own. The lane ends its helper when its work ends
  (`lanes._close_gpu_helpers`), since a lane process may leave through `resources.hard_exit_if_needed`, which skips
  atexit. Lane names stay "gpu0"; `describe` and the plan's reason say "cuda:0 in the GPU environment".
- **The verdict:** `gpu_benchmark_verdict` reads `profile.device_keys`: for "gpuenv:cuda:0", first
  `<method>@gpuenv:cuda:0`, then `<method>@cuda:0` (the GPU environment's own number, from when it was benchmarked
  from its own launcher); `throughput_for`, `throughput_key` and `speed.registry_seeds` use the same keys.
  `profile.bench_devices` adds "gpuenv:cuda:N" when this environment has no GPU and the method's refinement would go
  to the helper (AIMNet2; dxtb only with dxtb GPU = on); the measurement compares the result's device with the
  helper's ("cuda:0") and ends the helper after it. A run that fell back to the CPU (an MD run on the GPU) gives no
  number, with the note as the reason.
- **dxtb:** a "gpuenv" device with dxtb and dxtb GPU not on gets CPU lanes with its own reason (dxtb never goes to the
  helper then); with dxtb GPU = on, one lane as before.
- **Kept as it was:** "GPU not detected yet" (a report from `cpu_report`, the settings dialog before detection) stays an
  error for a GPU item; the GPU index of a "gpuenv" lane is not checked here (the helper takes GPU 0 for one it does
  not have, `resources.select_device`); the GPU memory fraction is not passed to the helper.
- **Tests never use a real GPU environment:** conftest sets `QUANTABENCH_GPU_ENV_PYTHON=off` for the session and every
  test (`gpu_env.find` returns None for "off"); before, a test run from a checkout with a `.venv-rocm` beside its
  `.venv` (the workstation's main checkout) could have started the helper on the Radeon from any AIMNet2 test with
  GPU auto. Tests that want one patch `gpu_env.find` or set the variable to a stand-in interpreter.
- Tests: `test_gpu_env` (`lane_device`, `label`, "off"), `test_lanes` (GPU items in the GPU environment and the
  errors; `plan_auto` with the GPU environment's benchmark: `@cuda:0`, `@gpuenv:cuda:0` winning, none, dxtb, off; two
  "gpuenv:cpu" lanes end to end with this interpreter as the helper, no process left), `test_profile` (the keys,
  `bench_devices`, a benchmark through a stand-in helper and its fallback). On the workstation, offscreen at
  below-normal priority: `test_gpu_env`, `test_gpu_worker`, `test_profile` (not its `local_profile`, `machines` and
  `doctor` tests: they open GPU contexts), `test_speed`, `test_lanes` 249 passed, 1 skipped (POSIX); `test_gpu_use`,
  `test_jobs`, `test_priority`, `test_scheduler`, `test_worker`, `test_telemetry` 163 passed, 10 skipped (POSIX).
  Nothing ran on the Radeon: MD runs had it.

## 2026-12-02: ENV-1 PR 2b, the rank step and frequencies in the GPU environment; one app
- **The rank step:** `_rank_step` gets the run's helper device; for an AIMNet2 level (gas `aimnet2`, or
  `aimnet2+cpcm`'s gas part) after a refinement that was not AIMNet2, `rank.compute` takes `remote_energies`
  (`pipeline._rank_energies_in_gpu_env`): one "energies" request with every pooled geometry, one calculator for all
  of them in the helper (`gpu_worker.energies_here`), energies or a per-geometry error back. A failed geometry is
  noted and left out as before (`rank.RemoteSinglePointError`); an answer that does not fit, or no answer, means the
  single points run here. The CPCM term stays in this process (tblite). The engine record takes the helper's `aimnet`
  version.
- **The frequencies:** `_frequencies` gets the helper device; an engine without a plugin whose work goes to the helper
  (`gpu_env.wants_helper`: AIMNet2; dxtb with dxtb GPU = on) sends the atoms, the RDKit molecule and the same
  `vibrations.analyze` options ("frequencies" request, `gpu_worker.frequencies_here`); the `VibrationalResult` comes
  back pickled and is recorded by `_keep_frequencies` (split out of `_frequencies`, so both paths record the same).
- **`pipeline._in_gpu_env`** (both steps): no GPU environment (silent), an MD run on the GPU (`close_all`, a note), a
  helper that cannot start, crashed, or failed the step (a note): None, and the step runs here on the CPU. Unlike the
  refinement, "On (require it)" falls back too: in-process these steps fall back to the CPU when the GPU fails.
- **One app (Brandon, 2026-11-30):** `launchers.gpu_environments` / `app_variants`: a `.venv-*` whose PyTorch is a ROCm
  or CUDA build (read from `torch/version.py`) beside an environment that is not one gets no launcher; `plan()`
  defaults to the app variants. `quantabench-cli shortcuts` lists the GPU environment as "no launcher" and removes
  launchers made for it before (Start menu and Desktop, a second PowerShell call), so the setup script's next run
  takes "QuantaBench (AMD GPU)" away. `QuantaBench.bat rocm` is gone; `-Gpu rocm` still makes `.venv-rocm`. When every
  environment is a GPU one, none is left out. The ML line's hint, `resources.cpu_build_note` and the "On (require
  it)" message now name "the GPU environment (.venv-rocm) ... (Settings > Compute > GPU environment: Auto)" instead
  of a launcher (an MPS `.venv-*`, not a helper's, keeps the launcher wording). User guide ch. 10, 30, 60 and INSTALL
  follow.
- **Found on the way:** the Windows shortcut script checked `remove` before `dryrun`, so `shortcuts --remove
  --dry-run` removed the shortcuts; it now only lists them (the new stale removal runs in dry runs too).
- Tests: `test_gpu_worker` (frequencies in the helper equal in-process, MMFF; the energies request's error; `rank.compute`
  with a stand-in `remote_energies`; `_in_gpu_env`'s fallbacks and notes; with AIMNet2 installed, a run on
  "gpuenv:cpu" whose AIMNet2 rank energies and AIMNet2 frequencies equal in-process: 1e-6 eV and ~0.01 cm-1 apart,
  float noise of another process), `test_launchers` (no launcher for a ROCm `.venv-rocm`; the CLI removes the old one;
  a Windows dry-run removal keeps the shortcut), `test_gpu_use` (the new hint and note texts), `test_rank` (a stand-in
  `_frequencies` takes the new arguments). On the workstation, offscreen at below-normal priority, nothing on the
  Radeon: `test_gpu_worker`, `test_rank`, `test_launchers`, `test_gpu_use`, `test_gpu_env`, `test_install_scripts` 98
  passed, 16 skipped (POSIX); `test_pipeline`, `test_vibrations`, `test_user_guide`, `test_gui_help_search`,
  `test_cli` (not its `doctor`) 86 passed.

## 2026-12-02: follow-ups to #94-#99 (Brandon's answers), branch `fix/followups-2026-12-02`
- **#95 Q1 yes:** `resolve_ta_every(..., precision=)`: a GPU run in double precision samples the test area every
  200 fs by default (its own σ samples are double); the supervisor passes its accel string's precision,
  `md.openmm_run` its own. Q2 (single precision) answered in chat: only mixed was measured for the test area
  (+0.029 ± 0.009 mN/m, GPU-SCREEN-1); single was not, so the default stays off on Apple GPUs. Q3 keep, Q4 accept.
- **#96 Q7-9:** the twist-boat help says 20; `Settings.recent_files` removed (`from_dict` ignores unknown keys);
  `settings` prints `dist.worker_token` as `<hidden: N characters; --show-token prints it>` (`cli.shown_settings`).
  Q5 the code's ⌥⌘1-5 stay, Q6 the list stays.
- **#97 Q10-11:** `liquid.GUARD_PE_BACKSTOP_KT` = 1e4 kT per atom at the highest temperature back in the inputs'
  `fix halt` (recorded as `lammps_energy_backstop_kt_per_atom`); `supervisor.blowup_error` is the one check for
  `md status`, `md resume` (refuses without `--after-blowup`, which logs that it continued) and the Jobs dock
  (`job_monitor.confirm_resume_after_blowup`: Cancel the default, Resume anyway passes the flag through
  `Job.md_after_blowup`). A bulk rejected off its plateau counts as a blow-up here too. Q12-14 as built.
- **#98 Q19/24:** `STEPS_PER_PERIOD_NOTE` = 9: 9-10 steps is a note. **Q20:** `Supervisor._after_part` returns why
  the run stops: an error after the bulk stops a liquid slab before its slab (state stopped; `md resume` continues
  with the slab; `--ignore-preflight` logs them as overridden). Q15-18, 21-22 as built; Q23 (longer bulk NPT or
  melt-and-cool by default) waits for the C9F20 and box-size runs.
- **#94/#99 Q26:** `profile.measured_in(device)` → `benchmarks[key]["env"]`. **Q28:** `pipeline.GpuRequired`, raised
  by the refinement, the rank step's single points and the frequencies under "On (require it)" when the GPU
  environment cannot be used; the rank step's fallback re-raises it. Q25, 27, 29 as built; Q30-31 explained.
- **#81-#84:** chapter 60 links GitHub issues and five developer documents; screenshots for chapters 20 and 40 in
  BACKLOG USER-GUIDE-1; the rest as built.
- Tests on the workstation used `QUANTABENCH_LAMMPS` = the .venv's CPU-only lmp (an MD run had its GPU).

## 2026-12-05: TEST-WIN-1, the real-MOPAC references, offscreen GUI tests, the test_gui flake (branch `fix/test-win-1-mopac-refs-gui`)
- **MOPAC's polarizability:** every build is 23.2.5, the input is the same; the linux-64 build (h8876d29_0, the one
  the references came from) prints a lopsided TDHF tensor (water in its principal axes: 0.3851 a.u. above the
  diagonal, 0 below) whose average is low, with MKL or OpenBLAS alike; win-64 (the workstation) and osx-arm64 (CI)
  print a symmetric one. MOPAC's finite-field STATIC (36 SCF runs in a field) agrees with the symmetric builds in
  linux-64 and win-64: water 1.347, PFOA 16.798, C8F18 16.125, benzene 10.353 Å³ (linux-64 POLAR: 1.259, 15.07,
  14.38, 10.02). `eng_mopac.polarizability_checked`: POLAR's tensor (`polarizability_tensor_from_out`) more than
  `POLAR_ASYMMETRY_MAX` (0.5 %) off symmetric (`polar_asymmetry`; linux-64 1.9-14 %, the others < 0.02 %) means a
  gas-phase STATIC job (`keywords(static=True)`) and a note; an output without a tensor is taken as it is. STATIC cost
  2-7x POLAR (PFOA: 0.05 → 0.38 s on Linux). References: water 1.347 ± 0.001, methanol pipeline 3.22 ± 0.03.
  Not reported upstream yet (openmopac/mopac has no issue on it).
- **Offscreen GUI tests:** conftest sets `PYVISTA_OFF_SCREEN=true` under `QT_QPA_PLATFORM=offscreen`; in
  `test_gui.py` the Esc test skips without a 3D view and the measurement check runs only with one (the other 5
  passed offscreen). The two failures had left their windows open, and the process then ended with 0xC0000409;
  now exit 0. RUNBOOK: "Tests on the Windows workstation".
- **The flake** (`assert 57 != 57`, Windows CI on #94's merge run): only the selected molecule's result is kept in
  memory, so closing the Surface Builder with "eth" selected reads eth's result off the GUI thread and the view keeps
  the slab until it arrives; the test now waits. Checked with a throwaway test that slows eth's read by 1.5 s: the old
  single `processEvents()` failed (xfail strict), the wait passed.
- Tests on the workstation (offscreen, below-normal priority, real MOPAC 23.2.5 win-64): `test_eng_mopac.py` +
  `test_gui.py`: 29 passed, 1 skipped (the Esc test: no 3D view); ruff clean.
- Open in TEST-WIN-1: the GPU-probing tests (stub `openmm_engine.probe_platforms`); not done here, as checking it
  means running those tests while an MD run has the workstation's GPU.

## 2026-12-05: DOCTOR-1, `doctor` checks the Psi4 environment (branch `fix/doctor-1-psi4-env`)
- `qm.ENV_PROBE` (stdlib only) runs in the Psi4 Python as `-I -c` and prints one JSON line: pint's and qcelemental's
  versions, whether `qcelemental.constants.conversion_factor("bohr", "angstrom")` works (the break
  `psi4_driver.pint_compat` patches at run time), and whether `dftd3` / `dftd4` import (the modules QCEngine's
  s-dftd3 and dftd4 harnesses look for). `qm.environment_check` runs it (60 s timeout; a failed probe is reported, not
  raised); `qm.environment_lines` turns it into doctor's lines with the QM stage's own texts (`DFTD3_HINT`,
  `DFTD4_HINT`, the pint message with `conda install "pint<0.25"`). `doctor` prints them under `psi4 Python`;
  `doctor --json` has `psi4_env`. Not a reason for exit code 1 (as CREST's broken-build `!!`).
- On the workstation's `qb-psi4` (pint 0.24.4, qcelemental 0.51.4, dftd3 1.6.0, dftd4 4.2.0): three OK lines, 0.7 s.
- Tests: `test_qm.py` (the probe against stand-in pint/qcelemental/dftd3/dftd4 modules: the break, a dftd3 that does
  not load; the lines; the probe's failures; the real `qb-psi4`, marked external): 5 passed on the workstation with
  `test_missing_psi4`; ruff clean. Chapter 60 (the table, the excerpt, the Psi4 section) and ENGINES.md updated.
  Not run there: a full `doctor` (it probes the GPU, which an MD run had).

## 2026-12-05: OPENMM-2's CPU follow-up, slab frames from the production on (branch `fix/openmm-2-cpu-followups`)
- `md.openmm_run.Frames(first=)` writes nothing before `first`; `first_frame_step(cfg)` is the production's first step
  (`settle_steps(cfg)`, the same number `slab_box.txt` records) unless `frames_in_settle`. `LiquidSlabConfig.frames_in_settle`
  (default False; `md liquid-slab --frames-in-settle`) is written into every new `liquid_setup.json`; a folder written
  before has no such key, and both `load_folder` (setdefault True) and the runner (`cfg.get(..., True)`) keep its frames
  from step 0, so a resumed old run's `slab.dcd` stays one series (`DCDWriter` refuses a gap). README's OpenMM section
  says which. Every user of the frames already skipped the settle part: `openmm_sigma`'s check (`compare_series`
  after `skip_steps`), `surface_tension`'s rerun σ, `test_area` and `isotropy` (`after=skip_steps - 1`).
- Not changed: pre-flight's disk estimate still counts the settle part's frames (an over-estimate by 1/6).
- Tests (workstation, CPU, `QUANTABENCH_OPENMM_PYTHON` pointed at a Python without OpenMM so nothing probes the GPU an
  MD run had): `test_frames_start_with_the_production` (Frames with a stand-in engine: production start, a resume in the
  production and one in the settle part, the old behaviour) and `test_new_folders_save_frames_from_the_production`
  (config, README, legacy folders, the CLI flag); with `test_md_openmm` (no real OpenMM), `test_md_liquid`,
  `test_md_ta_default`, `test_md_test_area`, `test_md_sim`, `test_md_preflight`, `test_md_supervisor`,
  `test_md_slab_start`: 134 passed, 1 failed only because of that stand-in (`test_md_test_area`'s OpenMM Reference
  test needs the real environment). `test_openmm_run_pauses_resumes_and_gives_sigma`'s frame steps are updated
  (from step 500, its settle) but not run: it runs OpenMM, which waits for a free GPU.
- OPENMM-2's other open bullets need the GPU or a decision (BACKLOG).

## 2026-12-05: SIM-1 PR 2, the Simulate panel, branch `feat/sim-1-pr2`
- **The Simulate dock is a stepper** (`gui.simulate_panel`, design §4 and §12): a "Set up" choice (a liquid slab, or a
  molecule on a surface, which opens the Surface builder), then six `collapsible.Section`s in an exclusive
  `Accordion` (the open one remembered): System, Force field, Protocol, Engine, Review and write, Runs. Each folds
  to a one-line summary with a ✓/⚠/✗ status. The window keeps `simulate_info` (the intro with the Methods guide
  links) and `run_md_btn`; the dock's default width in Simulate is 460.
- **The model is Qt-free** (`md.simulate`): `SlabChoices` (every default is `md liquid-slab`'s, checked against its
  argparse defaults), `type_choices`, `apply_long_range` (moved from the CLI, which now calls it: the panel and the CLI
  write the same folder, checked file by file), `build_config`, `review` (typing, the long-range record, the stage
  list from `protocol_for`, the SIM-3 findings of `check_liquid` before anything is written, the run time from
  `bench.estimate_lines`), `fix_for` (Apply: vacuum, slab thickness, lateral edge, 1 fs), `write`, `default_folder`,
  `find_runs`, `attachable`, `thermo_series` (the parts' logs one after another; a later segment's rows replace an
  earlier one's at the same step), `status_line`, `sigma_line`, `analyze_sigma`.
- `md.liquid.at_timestep(cfg, dt)` scales every interval counted in steps (`STEP_INTERVALS`, the 2 fs runs' list) so
  samples stay at the same fs; the panel offers only 1 fs here (SIM-2 adds the 2 fs option). No default changed.
- **Re-attach:** `simulate_panel.install` (in `_install_panels` after the Jobs dock) scans the output folder 3 s after
  the start on a worker thread and follows each run whose supervisor lock is this computer's and alive
  (`JobQueue.attach_md`); a closing window starts no scan. All the panel's workers are owned by the window, whose
  close waits for them (a QThread destroyed while running aborts).
- Tests: `tests/test_md_simulate.py` (8: defaults, review, the same folder as the CLI, an error refused and fixed,
  Apply's fixes, `at_timestep`, runs/attach/thermo series, folder names), `tests/test_gui_simulate_panel.py` (4,
  screenshots of the steps into the test folder: Check typing, Check with a warning and Apply, Write and run as an MD
  job with a stand-in supervisor, an error that blocks the folder, the Runs step's plot, Resume and Pause, the surface
  kind, re-attach). Full suite in the cloud under xvfb: 2353 passed, 125 skipped; two failures in `test_plan.py` are
  on main too (profiles dated 2026-11-04 are now over 30 days old; another worker's `fix/test-plan-stale-date`).
- Left (BACKLOG SIM-1): frames on the playback bar, Open in OVITO for a run, Add to table, the minimize/NVT/NPT
  templates on their own (SIM-2's bulk liquid), several components, the choices remembered between sessions.

## 2026-12-05: SIM-2 PR 1, setup templates, branch `feat/sim-2-templates` (on `feat/sim-1-pr2`)
- `md.templates`: `SetupTemplate` (key, title, kind, summary, measures, help, values for `SlabChoices`, status,
  hydrogen_free), `TEMPLATES` in the panel's order, `applies` (planned ones refused; the 2 fs one refused for a
  molecule with hydrogen, by RDKit's H count), `apply` (the molecule, temperature, seed and references stay),
  `describe`. Ready: `liquid-slab`, `liquid-slab-validated`, `liquid-slab-2fs`, `liquid-slab-reference`,
  `rigid-pull`; planned: `bulk-liquid`, `solvation-box`, `polymer-melt`, `liquid-liquid`.
- The help texts quote the runs: the setup-effects table (box size: 40 Å 16.15 ± 0.28 against the infinite-box fit
  15.07 ± 0.33 mN/m, GPU hours 2.1x/3.4x/4.8x, error per GPU-day; 2 fs: C8F18 −0.12 ± 0.44, C6F14 +0.32 ± 0.60,
  1.19x/1.62x faster; the start changes did nothing and cost 8-15 %) and the 2 fs README (C-F 30.8 fs, 15.4 steps).
  They describe the box size and 2 fs without choosing; no default changed. The texts avoid the words that turn an ⓘ
  into a ⚠ (`collapsible.WARN_WORDS`).
- CLI: `md templates [NAME] [--json]`, `md setup --template NAME --smiles ... [-o DIR] [--lateral] [--molecules]
  [--thickness] [--temperature] [--production-ns] [--engine] [--gpu] [--seed] [--check] [--force]` (through
  `md.simulate.review` and `write`). The validated template's folder equals `md liquid-slab --ff oplsaa-pf --engine
  openmm --long-range ewald --cutoff 12 --packing lattice` (test).
- Panel: the Protocol step's template list (planned ones disabled) with the help behind an ⓘ, the 2 fs time step
  (a warning at once with hydrogen; the review's time-step error and Apply → 1 fs), the rigid pull switching to the
  surface kind; the System step's ⓘ carries the box-size trade-off.
- Tests: `tests/test_md_templates.py` (4), `tests/test_gui_simulate_panel.py::test_setup_templates_fill_the_form`.
- Left (BACKLOG SIM-2): the bulk liquid, solvation box, polymer melt and liquid-liquid interface themselves, and a
  smoke run per template under `md run`.
