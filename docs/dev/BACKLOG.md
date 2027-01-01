# Backlog

Ordered by priority. Nightly runs take the first `ready` item with no open PR and whose dependencies
are merged (see `RUNBOOK.md`). Status: `ready` · `in-PR` · `done` · `blocked` · `needs-Brandon`
(hardware, Windows, or a decision: never picked by nightly runs).

Design reference: `docs/UI_PLAN.md`. Keep QuantaBench its own app: borrow features, not layouts.

---

## CAMPAIGN-2: A Campaigns dock with pause, stop and resume per machine: in-PR (branch `feat/campaigns-panel`)
Brandon (2026-12-19): "I would like a Campaigns panel to be made yes please and make it a priority", after asking
whether the UI shows the campaign's jobs and can pause them (the Jobs dock lists them read-only, and a run paused
there is resumed by its agent). `gui/campaigns_panel.py`, `campaign.overview / machine_views / pause_machine /
stop_after_run / resume_machine / start_agent / find_campaigns`, `quantabench-cli campaign pause|stop|resume`,
`docs/CAMPAIGNS.md` (Pausing, stopping and resuming a machine), `tests/test_gui_campaigns_panel.py`.
- **Open:** start another computer's agent from the dock (through its worker, DIST-7's `POST` routes, or SSH);
  a Pause all / Resume all for the global `STOP`; the job board filled from the dock.

## CAMPAIGN-1: MD campaigns over several machines: code done 2026-12-13 (branch `feat/campaign-runner`); set 2a is its first campaign
Brandon (2026-12-13): "create the campaign runner" (plan doc item D1: molecules x replicas queued over the workstation and the
Mac, a third run when two disagree, one summary row per molecule). `quantabench.dist.campaign`, `quantabench-cli
campaign check|work|status`, `docs/CAMPAIGNS.md`, `tests/test_campaign.py`.
- One spec (`campaign.json`) in a synced folder; one agent per machine claims, builds (the validated templates, 2 fs
  without hydrogen), runs and frame-reruns slots; every file has one writer; the plan is worked out from the files.
- Machine rules: the workstation 1x only (`max_area` 1.5; its 2x runs blew up, 2026-12-13), the Mac takes slots in reverse.
- Retries with new seeds after blow-ups (and a 150-600 K watchdog), a third replica at k = 1.645, abandoned runs of
  another machine reopen after 48 h.
- Summary: pooled sigma per size, box-corrected sigma (Gate 0's b = 0.95 +- 0.33, box error apart), MAE raw and
  corrected, bulk density.
- **Open:** the force-corrected Mac offset (D3) in the summary; filling the job board from `summary.csv` (a check-in
  does it by hand for now). Campaigns in the app: CAMPAIGN-2's dock.

## CREST-RUN-1: CREST rebuild of the flexible neutral molecules · started 2026-11-17; gas phase done 2026-11-22; water phase on the workstation since 2026-11-25, paused 2026-11-28 for the FF-1 σ slabs (resumes when Brandon says)
Brandon (2026-11-17): run CREST for the flexible neutral molecules, gas then water, without the 173 with 20 or more
rotatable bonds. 1,501 molecules with 9 to 19 rotatable bonds, `--conformers crest --crest-method gfnff
--crest-fallback rdkit --molecule-timeout 5400`, refine top 20, `--freq`, `--rank auto`, background priority; the
workstation around the clock and the MacBook from 2 to 8 am, both at a 66 % budget. Scripts in `scratch/batches/`
on the workstation (not in the repository).
- **State at the pause (gas phase):** 776 of 1,501 done. The workstation: 400 ok, 39 failed, all at the time limit
  (32 in the CREST search, 5 in refine, 2 in frequencies). The MacBook: 337 ok, none failed. 22 molecules got RDKit
  conformers because CREST failed (the fallback). Water has not started.
- **Median CREST search of the molecules that finished, by strict rotatable bonds** (the workstation: 7 lanes x 2
  threads through WSL; the MacBook: 2 lanes x 4 threads; the two machines did not run the same molecules):

  | rotatable bonds | workstation | MacBook | workstation, out of time |
  |---|---|---|---|
  | 9-11 | 319 s | 55 s | 0 of 83 |
  | 12-14 | 701 s | 176 s | 1 of 174 |
  | 15-16 | 1,982 s | 547 s | 1 of 94 |
  | 17-19 | 3,088 s | 1,991 s | 37 of 88 |

  The workstation used 230 lane-hours, 59 of them on molecules that then ran out of time; the MacBook 24.
- **The MacBook's window** worked on both transitions: a pause with drain at 08:00 moved its unstarted molecules to
  the workstation (DIST-7), and work sharing gave it molecules again after the resume at 02:00.
- **To resume** (needs-Brandon): `quantabench-cli worker resume` on the workstation, then the run script (it resumes
  only unfinished molecules) and the window script. Recommended first: SCHED-2's wider lanes, and TELEM-1 merged, so
  the rest of the run records full timings for killed attempts.
- **After the gas phase:** rerun the molecules that ran out of time with wider lanes and a 3 h limit; then water;
  then a decision on the 173 molecules left out.
- **2026-11-22 resume (2 lanes x 5 threads), paused again at ~02:50:** the workstation's disk writes went back to
  14-24 MB/s although CREST ran inside WSL (CREST-SCRATCH-1). The cause was CREST's own output: one lane's `crest.log`
  reached 368 MB in 11 minutes, almost all one repeated line, "OpenBLAS Warning : Detect OpenMP Loop and this
  application may hang". The WSL CREST links a pthreads OpenBLAS and got `OPENBLAS_NUM_THREADS=5`, and wsl.exe wrote
  its stdout to NTFS. Fixed in CREST-LOG-1 (one BLAS thread per CREST thread; the output stays inside WSL). Resume
  with that merged.
- **2026-11-28 (DOCS-1, from the run folder):** with CREST-LOG-1 merged (#47), the gas phase finished 2026-11-22
  07:48. The water phase runs on the workstation alone since 2026-11-25 17:42 (60 min per molecule), still through
  the scratch scripts (BATCH-1's acceptance run is open).

## CREST-LOG-1: CREST through WSL: one BLAS thread and a bounded log · done 2026-11-22 (PR #47)
Found by the ops agent at the 2026-11-22 resume of CREST-RUN-1 (above): one lane's `crest.log` grew to 368 MB in 11
minutes, nearly all "OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library
with USE_OPENMP=1 option.", written by wsl.exe to the Windows job folder as thousands of small writes a second.
- Cause, confirmed on the workstation: conda-forge's CREST 3.0.2 in WSL links libgomp and
  `libopenblas-0.3.34-pthreads`; `program_env` gave it `OPENBLAS_NUM_THREADS` = the molecule's threads. A pthreads
  OpenBLAS called inside CREST's OpenMP threads with more than one thread warns on every call. 45 s of CREST at
  `-T 5`: 27,192 warning lines (3.3 MB) with 5 BLAS threads, none (11 KB of output) with 1. xtb `--opt`/`--grad` and
  tblite with 5 BLAS threads print none (their BLAS runs outside their OpenMP loops). The Mac's CREST (the fork's
  build) links an OpenBLAS built with `USE_OPENMP`, which never warns.
- Done: `crest.child_env` sets `OPENBLAS_NUM_THREADS=1` (CREST's install notes ask for it; `OMP_MAX_ACTIVE_LEVELS=1`
  was already set; `GOTO_NUM_THREADS` is not needed, `OPENBLAS_NUM_THREADS` comes first). Other programs are
  unchanged. Through WSL, CREST's stdout and stderr go to `crest.out` in its folder inside WSL (the WSL wrapper,
  `QUANTABENCH_WSL_LOG`; `run_program(program_log=...)`), and `crest.log` gets a bounded copy when CREST ends or is
  killed at the time limit (`wsl_scratch.output_tail`: the first 200 and last 2,000 lines, 1 MiB, lines cut at 2,000
  characters, repeated lines collapsed to one line and a count); more than 16 MB gets a WARNING in the run's log.
  Tests: `tests/test_crest.py`, `tests/test_wsl_scratch.py` (the same line 1e6 times, 1e6 numbered lines, long lines,
  the time limit, a chatty CREST that fails).
- Measured on the workstation (544-63-8, 12 rotatable bonds; DEVLOG 2026-11-22): two lanes at once, main's way vs
  the branch's, 272 vs 184 s and 157 vs 123 s; main's 5-thread lane kept about 8.5 cores busy (OpenBLAS's threads on
  top of CREST's) and wrote its log at 0.6 MB/s in about 3,500 writes a second; the branch's wrote nothing to NTFS
  while CREST ran. Same best energies. The smoke job through QuantaBench: CREST 107 s, `crest.log` 0 bytes while CREST
  ran (no warning in `crest.out`), the lowest GFN2 conformer 0.17 kcal/mol below the batch's.
- Later: switch the WSL environment to conda-forge's OpenMP OpenBLAS (`libopenblas=*=openmp*`) as well, if a profile
  ever shows CREST's serial BLAS calls matter (not needed for the warning).

## CREST-SCRATCH-1: CREST through WSL in a folder inside WSL · done 2026-11-20 (PR #34)
On the workstation CREST runs as `wsl:.../bin/crest` and used to run in its Windows job folder through `/mnt/c`: every
file it wrote crossed WSL's 9P bridge to NTFS, about 20 MB/s of disk writes (some 70 GB an hour) just after a CREST
batch started.
- Done: `chem.wsl_scratch`. Each job runs in `/dev/shm/quantabench/<job>` when /dev/shm and WSL's memory have
  `engines.crest_wsl_shm_min_gb` (2 GB) plus twice the job's expected size free, else in
  `~/.cache/quantabench/scratch/<job>`; only the conformers and CREST's two summaries come back (small files on a
  failure, everything with keep_scratch); the folder is removed in a `finally`; killed runs' folders go through
  `sweep_scratch` (the Windows job folder names its twin) and at the next job (owner records). A note per molecule
  says which scratch was used. `engines.crest_wsl_scratch` = auto | shm | disk | off; Settings > Engines; `settings
  --crest-wsl-scratch`. Tests: `tests/test_wsl_scratch.py` (the real shell steps through a stand-in `wsl.exe`).
- Next (needs-Brandon): on the workstation, a CREST batch with `auto`. Check the disk writes in Task Manager or
  Resource Monitor against the 20 MB/s before (vmmem's writes should be near zero), the notes (/dev/shm or disk),
  `free -h` inside WSL while the lanes run, and that nothing is left in `/dev/shm/quantabench` afterwards. Then compare
  CREST times per molecule with CREST-RUN-1's.
- Later: telemetry columns for the scratch kind (today the note only), so the cost fit can tell the runs apart; an
  opt-in /dev/shm for native Linux CREST (off by default: it already runs on a local disk); the same folder inside WSL
  for other `wsl:` programs (xtb, if it is ever run that way).

## TELEM-1: Timings of killed attempts keep the molecule's features and finished stages · done 2026-11-18 (PR #26)
Brandon (2026-11-18): "double check and see if we are recording the metadata for failed molecules, so we can continue
to improve the simulation load and thread allocation." A lane killed by the time limit sent no telemetry, so its
attempt had no features and only the stage it was killed in. The fix computes the features at dispatch and keeps
the stages the parent saw begin (`RunTelemetry.stage_seen`). Details in the PR and its CHANGELOG entry.

## SCHED-2: CREST lanes and the cost model by rotatable bonds · partly done (lanes and the fit: 2026-11-19, PR #29); routing, the time limit and the replay are open
From CREST-RUN-1's timings: atoms and rotatable bonds explain the cost of a CREST search about equally (scatter x2.91
with atoms alone, x2.76 with log(1 + rotors)), rotatable bonds, not atom count, decide which searches run out of
time, and 2 threads per search are too few from about 17 rotatable bonds.
- **Done (2026-11-18, Brandon's item 6 of the Nov 18 review):** `--conformers crest` on a machine with no known
  performance cores plans lanes of at least 4 threads (the workstation 3 x 5 + 2 x 4; the run resumed that day by
  hand with 3 x 5); `timings --fit` fits a (1 + rotors)^r term, runs use it for the dynamic threads and the
  predicted seconds, and a CREST run with such a fit hands out its molecules by predicted cost. The built-in
  model keeps atoms^4 (the rebuild had no molecule under 9 rotors). Still open: routing, the time limit, and the
  replay below.
- **Lane plan:** for a batch of flexible molecules, fewer and wider CREST searches on a machine with many threads
  (for example 3 or 4 searches of 4 to 6 threads in place of 7 of 2); the launch-time rule of `dist/threads.py`
  should widen by predicted cost, not only when one molecule dominates the batch.
- **Cost model:** add strict rotatable bonds (and rings) to the CREST cost fit (`timings --fit`), which uses
  atoms^3.9 today; judge it by makespan and by time-limit failures, as SCHED-1 says. TELEM-1 supplies the features
  of the killed attempts.
- **Routing:** in a grid, send the molecules with the highest predicted cost to the machine with the widest lanes
  first (a first step toward DIST-4).
- **Time limit:** a per-molecule limit that scales with predicted cost, or a retry pass with a longer limit, so a
  fixed 90 minutes does not burn lane-hours on searches that cannot finish.
- Acceptance: a rerun of CREST-RUN-1's time-limit failures finishes, and a simulated replay of its gas phase
  shows fewer lane-hours lost.

## BATCH-1: The staged-batch scripts as features · code done 2026-11-19 (time window: PR #30; `batch run`: PR #31); the acceptance run is open
The QSAR runs depend on scripts outside the repository (`scratch/batches/` on the workstation): the tranche runner
with its deadline and resume, the budget setter, and the time window for one machine. They have no tests.
- **A time window per machine** in the settings (for example 02:00 to 08:00): the worker pauses with drain at the
  end of its window and resumes at its start; the Machines dock shows the window. Today a script on the client
  machine does this over the worker commands.
- **A deadline and resume for `grid build`:** stop at a given time (cancel the remote shares, stop the local share
  at its next molecule), and `--resume` for a phase folder that runs only what no part has finished.
- **Batches as a list:** run gas, then water, then `pair`, for a list of input files, each to its own run folder,
  with a short report per batch. `--include-paused` already exists in the script: a paused machine still joins.
- Acceptance: CREST-RUN-1's water phase runs from the CLI without the scratch scripts.
- 2026-11-18 (branch `feat/machine-window`): the time window is done. `machine_control` "window", `machines set
  --window`, the dock's "Time window"; the worker pauses with drain when it closes and resumes when it opens, only at
  the edges (`dist.control.parse_window`, `in_window`; `JobManager._check_window`). Left: the deadline and resume for
  `grid build`, and batch lists.
- 2026-11-18 (branch `feat/batch-runner`, on top of the time window): `quantabench-cli batch run` / `batch status`
  (`dist/batch.py`): phases, attempts over what no run folder of the phase has finished, the deadline (remote
  shares cancelled, the local share stopped at its next molecule, exit 5), snapshots of the remote shares from every
  unmerged `grid.json` of the phase, `--include-paused`, `--list` of input files, `paired.csv` and `report.md`. The
  deadline lives in `batch run`, not `grid build`. Not ported: the QSAR-specific `analyze_tranche.py` step, and the
  budget setter (`machines set --max-cpu` covers it). Left: run CREST-RUN-1's water phase with it (acceptance).
- 2026-11-28 (DOCS-1): #30 and #31 merged 2026-11-19. Not accepted yet: CREST-RUN-1's water phase (since
  2026-11-25) still runs through the workstation's scratch scripts (`run_tranche.py`), not `batch run`.

## JOBS-PROGRESS-2: Tools > Settings > Jobs, a notification when a run stalls, User guide chapter 30 · done 2026-11-30 (PR #89; the follow-up in-PR, branch `feat/jobs-dock-on-submit`)
Brandon (2026-11-30) accepted the suggested answers to #88's questions (and #87's), and asked for the Settings page
and chapter 30 next:
- **Tools > Settings > Jobs** (`SettingsDialog._jobs_tab`): the Jobs dock's Options menu with the same words
  (`job_monitor.NOTIFY_LABEL`, ...), and how long an ended or stalled outside run stays listed (`outside_hours`,
  1-336 h; only here). After OK the dock shows the change at once (`JobMonitor.apply_settings`).
- **Notify when a run stalls** (#88 Q5): a run started outside that turns stalled while running gives a notification
  (`JobMonitor._notify_change`), and so does its end after a stall; one first seen stalled or ended gives none.
- **The numbers stay** (#88 Q4): stalled after 5 minutes without an update (or 5 heartbeat intervals), ended runs
  listed 24 h. Per-machine bars stay off (Q1), a mixed CREST/RDKit batch's ETA stays a count (Q3), only the output
  folder is scanned (Q6).
- **"On (require it)" refused without a GPU** (#87 Q3): the job dialog lists it as a problem (Submit disabled) for a
  job on this computer when the hardware report says this environment's PyTorch sees no GPU
  (`gpu_use.require_gpu_problem`, `JobDialog.gpu_problem`), naming the launcher that can use the GPU. A worker's job
  and a report not in yet are not refused. ENV-1 changes it once a GPU helper can run the stage.
- **User guide chapter 30, Running jobs**: Run and the review, the job dialog, MD runs, the queue and the Jobs dock,
  the bars and ETAs ("~", "estimating..."), cancelling and resuming, the outside runs and their states, the options,
  the command line.
- **Follow-up (Brandon 2026-11-30: "if someone submits a job, have the jobs page stay open"):** every job added to
  the queue (Run, Run selected, the job dialog, Resume run folder, Run MD folder) brings the Jobs dock into view and in
  front of the docks in its area, in any workspace (`JobMonitor.show_dock`, from `_on_added`); before, only the job
  dialog did, and Run (F5) in Build left it hidden. It stays open after the job ends, and a workspace switched away
  from keeps it in its saved layout. The Jobs tab stays second in Tools > Settings, after Compute.

## JOBS-PROGRESS-1: Progress bars and ETAs for every kind of job, including runs started outside the app · done 2026-11-30 (PR #88)
Brandon (2026-11-30) approved the plan: real progress bars in the Jobs dock for every job kind; ETAs from data already
recorded, "estimating..." until there is enough; runs started outside the app shown read-only; one shared progress
file; optional notifications and per-machine bars.
- **Done in the PR:** `quantabench.job_progress` (the record's schema, `Writer`, `RateEta`, `BatchEta`, `scan`,
  `poll_workers`); writers in `chem.jobs.run_resumable` (GUI builds, `build`, worker jobs, grid shares),
  `dist.batch.run_batch` (phases as stages), `md.supervisor` (its fields kept; stages bulk / settle / production),
  `md.openmm_sigma.rerun`, `md.test_area.compute` (and their OpenMM child processes), `md.bench.run_md_benchmark`,
  `dist.profile.benchmark`; a worker's `GET /v1/jobs[/<id>]` adds `progress_record`. The Jobs dock: bars, ETAs, stage
  rows, the outside runs, the Options menu, notifications; the status bar's jobs bar; the Machines dock's Progress
  column (an option). `Settings.jobs`.
- The User guide's chapter 30 (running jobs) and a Tools > Settings page for the options were left open here; both are
  JOBS-PROGRESS-2. Still so: `batch run`'s own record is updated at each attempt's start and end (its share's run
  folder and the workers' jobs have the live counts); molecules moved to another machine by work sharing still count
  in a batch's ETA until it ends.

## FIX-18: The thorough ring search can turn one stereoisomer into another · in-PR 2026-12-29
Found 2026-12-28. `build --ring-conformers thorough` (`chem.conformers.twist_boats`) held a ring at twist-boat torsions with
a stiff restraint, and that could turn a ring's stereocentre over. The result stayed in the molecule's conformers, although it was
another isomer. With MMFF94s, the default seeds and a pool of 10 kcal/mol (the default window of 6, plus 4): cis-decalin gave
2 of 6 conformers that are trans-decalin, one of them the lowest of all. Menthol 17 of 33, trans-1,4-dimethylcyclohexane 3 of 6,
trans-1,3-dimethylcyclohexane 1 of 5. The normal search, the default, gives none in these molecules.
- **Now:** the isomer of every twist-boat is read from its coordinates (`chem.conformers.isomer_from_3d`) and compared with its seed's. One that
  differs is made again from the seed, with the ring turned in 8 small steps under a softer restraint. One that
  still differs is left out before the pruning. The note counts both. Tests in `tests/test_build_filters.py`.
- **Checked** on 89 made-up molecules with two substituents on a saturated six-membered ring, fused and bridged ones too: 79 kept a conformer of another isomer
  before, and for 15 it was the lowest. Every shape of the right isomer that the old search kept is still found, and 720 are kept instead of 569: the wrong isomers had
  taken places among the 12 kept per molecule in this check, raised the bar of the energy window, and made others count as duplicates. The search takes about
  1.4 times as long.
- **Older thorough builds need a check.** This lists the conformers of another isomer than the SMILES in a run folder `RUN`. It needs the run's SDF files, which are
  written by default. A SMILES that marks a neutral nitrogen (`[N@]`) is always listed, because that mark cannot be read from coordinates.

  ```python
  import json
  from pathlib import Path
  from rdkit import Chem
  from quantabench.chem.conformers import isomer_from_3d

  for p in sorted(Path("RUN").rglob("*_summary.json")):
      sdf = p.with_name(p.name.replace("_summary.json", "_conformers.sdf"))
      asked = Chem.MolFromSmiles(json.loads(p.read_text(encoding="utf-8")).get("smiles") or "")
      if not sdf.is_file() or not asked:
          print(p.parent.name, "not checked: no conformers.sdf or no SMILES")
          continue
      for m in Chem.SDMolSupplier(str(sdf), removeHs=False):
          found = isomer_from_3d(m)
          if not Chem.MolFromSmiles(found).HasSubstructMatch(asked, useChirality=True):
              print(p.parent.name, m.GetProp("QB_RelEnergy_kcal"), "kcal/mol is", found)
  ```
- **The comparison behind `TWIST_BOAT_SEEDS` = 20, repeated** for the six polycyclics whose refined conformer was lower with 20 seeds than with 5 (gas, MMFF94s, then AIMNet2 on the
  20 lowest). The old code's best conformer was another isomer for four: mestranol by 2.8 kcal/mol, hydroquinine by 2.7, cinchonamine by 0.9, progesterone by 0.1.
  With the right isomers 20 seeds and 5 lead to the same best conformer for all six (within 0.05 kcal/mol). The force-field step takes 2 to 3.3 times as long with 20.
- **Open:** whether the default goes back to 5 seeds (a science setting, so Brandon's decision). The other 39 molecules of the first comparison were not repeated.
- **Open:** in 2 of 115 molecules MMFF94s itself turned a stereocentre over when it relaxed the embedded conformers, so the normal search does it too. Both are made-up
  polyene rings, too strained to exist. No ordinary molecule did it, so the normal search has no check.
- **Open:** `md.forcefield.smiles_from_3d`, which `--conformers-from` uses, does not see the pyramid of trivalent phosphorus. `isomer_from_3d` does.
- **Limit:** a spiro atom that is a stereocentre only through groups further along its rings. RDKit drops it from the SMILES, so every search mixes those isomers.

## FIX-14: Three faults found on 2026-12-24 · in-PR 2026-12-25 (branch `fix/resume-doi-reference`)
1. **A run with results but no segment in `run.json`.** `supervisor.choose_checkpoint` and `choose_openmm_checkpoint` returned "start" whenever the part had no
   segment, so `md resume` began at step 0 over what was there. It happened to a solvation run whose engine had been started by hand and was stopped by a restart
   of the machine. Now `supervisor.unrecorded_results` finds a part's outputs and checkpoints, `fits_outputs` tells whether a checkpoint can belong to the outputs
   (each output must reach the checkpoint, give or take one of its own intervals), and `Supervisor._unrecorded_start` decides before anything is touched:
   `md run` refuses, `md resume` continues from the newest checkpoint that fits or refuses. The segment's `start` gets `"unrecorded": true`. A LAMMPS binary restart
   is tried in this case although nothing says which build wrote it. A part that always starts again (`resume: "rerun"`, the pull) is left alone.
   Tests: `tests/test_md_unrecorded.py`, one folder of each kind with made-up results, and a real OpenMM run that is killed and resumed.
   `md run --engine` no longer rewrites such a folder for the other engine either.
   Open: `md run --start-over` for a user who does want to begin again in the same folder. Today that takes a new folder.
   Open: a campaign starts such a folder with `md run`, which refuses it, up to `MAX_STARTS` times. It takes a `md resume` by hand.
   Limit: a checkpoint is matched to the outputs by steps only. An output file that is missing altogether does not count against it, because some files begin late.
2. **DOIs with brackets.** `quantabench.doi` makes the links: the address percent-encoded, the DOI shown as printed. `md.write_up` and the Measured properties
   window use it; the Methods guide did it rightly already and now shares the code. `write_up.recorded_reference` cut a DOI at a semicolon.
   The molecule sheet and the user guide build no links from DOIs.
3. **"Measured" for a typed-in number.** `chem.measured.looked_up` reads from a folder's reference note whether a value came from the look-up
   (`references` writes "looked up: PROPERTY VALUE, SOURCE"). The reports ask it. Folders written before keep working: their notes have the same words.
   Open: the fits `md ff-step` and `md ff-surrogate` take any value to compare with as their target and do not say when it was typed in.
   Open: the options' help texts still say "measured density" and the like, which is what they are meant for.

## FIX-15: The window and a worker thread wait for each other (Windows) · in-PR 2026-12-25
CI, windows-latest, `test_gui_table.py::test_a_failing_panel_does_not_stop_the_window`, 2026-12-25: hung for 7 minutes, native stacks from
`tests/hang_watchdog.py`. The GUI thread: a dock tab bar's deferred delete -> `~QAbstractAnimation` -> `~QObject`, which holds one of Qt's signal-slot
locks -> `Sbk_GetPyOverride` -> waiting for the GIL. The worker thread: `workers._Runner.run` -> `QObject::moveToThread`, called with the GIL held ->
waiting for that lock. `gui.workers.start` no longer moves the worker: `_Thread.run` calls `worker.run()`, and the worker lives in the GUI thread. A test
refuses `moveToThread` anywhere in `gui/`.

## FIX-13: A dialog destroyed while its worker thread is ending · in-PR 2026-12-24 (branch `fix/worker-teardown`)
macOS CI aborted once in 25 runs, in the garbage collection after `tests/test_gui_measured.py`. A worker reports its result, the dialog is closed and collected, and its
QThread, a child of the dialog, has not ended yet: Qt aborts the process. `gui.workers` now keeps the running threads of an owner and waits for them (5 s at most) when the
owner is destroyed. A test does it on purpose with a thread that ends half a second late.

## FIX-12: Small fixes 2026-12-24 · in-PR (branch `fix/small-ui-2026-12-24`)
Found while taking the User guide's pictures: ΔE of identical conformers (`units.EnergyDisplay.text`: a relative energy
below a hundredth of the last decimal is 0), `gui.elided_label.ElidedLabel` (playback bar, Simulate's molecule), the
Machines table's height, and `cli.run_quietly` (a closed pipe). Tests: `tests/test_small_ui_fixes.py`.

## FIX-11: Small fixes 2026-12-15 · in-PR (branch `fix/small-fixes-2026-12-15`)
Found 2026-12-08 to 12-14 (the project notes):
- `quantabench-cli update --restart-worker` on the MacBook said no worker from this checkout ran, while the
  LaunchAgent's worker did. `local_worker.find` followed links: a venv's `bin/python` links to the base interpreter,
  and Homebrew's framework Python re-executes itself as `.../Python.app/Contents/MacOS/Python`, which the command line
  then shows. **Fixed:** `local_worker.runs_checkout` matches the checkout, not the interpreter: the working folder,
  the venv interpreter it was started as (`__PYVENV_LAUNCHER__` as given, or `VIRTUAL_ENV`) or a path on the command
  line, such as `.venv/bin/quantabench-cli`. A worker that runs QuantaBench from a place it cannot read counts as this
  checkout's. Tests with synthetic command lines for Windows, macOS and Linux.
- Two GUI tests failed on the workstation only, both from its environment, not the code:
  `test_gui_simulate_panel.py::test_stepper_check_apply_and_write_and_run` expected Apply to offer 40 Å of vacuum
  and got 48. The long-range recommendation follows the machine: the workstation's LAMMPS has the GPU package and a
  GPU, so 16 Å + tail and max(3 x 16, 40) = 48 Å; CI has no LAMMPS, so 12 Å and 40 Å. The test now states a CPU-only
  machine, which also keeps it from probing the GPU.
  `test_gui_workspaces.py::test_switching_shows_each_workspaces_docks` expected the Molecules dock 270 px wide and got
  354: under Qt's offscreen platform on Windows a generic fallback font ("Sans Serif") makes the dock's contents need
  354 px, and `resizeDocks` cannot go below that. It failed the same way on 2026-11-30, so it is older than c760780.
  The test now expects the larger of 270 px and the dock's minimum.
- The Windows flake at `test_gui.py:224` (main's CI on 2026-12-02, `assert 57 != 57`) is the one TEST-WIN-1 fixed in
  PR #102 (merged 2026-12-06): the test waits for the other molecule's result. Main's CI has passed on all three OSes
  in the 8 merge runs since, so nothing is left to do there.

## FIX-10: Small fixes after the 2026-11-30 merge train · in-PR (PR #86, branch `fix/small-fixes-2026-11-30`)
Brandon (2026-11-30): "Please do the small fix PR." From the questions of #81, #82 and #84 and the merge train:
- The job dialog's priority "Background (Brandon's runs: half capacity)": a name in the public UI, and wrong
  (`priority.py` leaves at least 25 % of the logical threads, at least 2, free). Now "Background (idle; a quarter of
  the threads stay free)", with `priority.DESCRIPTIONS` as each item's tooltip; `tests/test_public_text.py` keeps
  personal names out of the app's text (string literals outside docstrings, the User guide's chapters).
- `batch run`'s default run folder `<output folder>/<date>_<label>` started over on another day: now
  `dist.batch.default_run_dir` continues the newest unfinished `<date>_<label>` folder of the same molecules
  (`inputs_key` in `batch.json`; older folders: the molecule count), phases and method.
- The job log only in the Jobs dock (2,000 lines): now also `jobs.log` in the app's log folder (`quantabench.app_log`;
  `doctor` prints it; chapter 60 says so).
- Help > Search finds the User guide's chapters and `##` sections (`gui.user_guide_window.help_search_items`).
- Docs: Pádua 2002's title, FORCEFIELDS.md's ethers, INSTALL.md's `.venv` (PERF-1), the GAFF2 `--overrides` text.

## DESC-4: Projected areas and a monolayer calculator · in-PR 2026-12-15 (branch `feat/projected-area-monolayer`)
Every build writes `proj_area_{min,max,mean,axis1,axis2,axis3}_A2` (`_best`, `_boltz`): the exact area of the van der
Waals shadow (union of discs, Green's theorem), min and max by a 128-direction lattice plus a local search, with the
run's radii (`chem.projected_area`). `chem.monolayer`, `quantabench-cli monolayer` (SMILES, `--run`, `--area`) and
Tools > Monolayer calculator... turn an orientation's area and a packing fraction (hexagonal 0.9069 by default) into
area per molecule, Γmax, the area an amount covers and the amount a surface holds. Open for Brandon: whether the
areas should be a setting that can be turned off or sampled more coarsely in big QSAR batches (about 0.05-0.1 s per
PFAS conformer), and whether the calculator should remember its last choices.

## FF-1c: Torsion and charge overrides, for Träg & Zahn's GAFF2 fluorocarbon refit and the C-F charge arm · overrides in-PR 2026-12-23 (branch `feat/ff-overrides`); the refit's numbers and its check are open
Träg & Zahn 2019 (J. Mol. Model. 25, 39) refit GAFF2's torsions for fluorinated alkanes (tested on fluorinated
monolayers, not liquid densities). `--overrides FILE.json` (`TypedMolecule.apply_overrides`) replaced only
Lennard-Jones parameters, so it could not carry that refit, nor the C-F charge scan that the monofluoroalkanes' low
densities ask for (set 2a: doubling the fluorine's epsilon closes only half the gap).
- **Done (in-PR 2026-12-23):** `charges` (by atom type with a `balance` type, or per atom) and `dihedrals` (by label,
  every Fourier term of it) beside `lj`; unknown sections, types and labels refuse, and nothing changes when one part
  is wrong; the records reach ff.params, README.txt, liquid_setup.json, run.json and the pre-flight note.
- **Left:** the refit's numbers taken from the paper (not from memory), then a C6F14 bulk density check before any slab;
  bond and angle overrides if a refit needs them.


## FF-1f: Hydrofluoroethers and dialkyl ethers · in-PR 2026-12-24 (branch `feat/hfe-ethers`)
- **Done:** `oplsaa-pf` types HFE-7000, -7100, -7200, -7300, -7500 and every other open-chain R-O-CFn ether with an alkyl CH3 or CH2 on one side, and
  dialkyl ethers up to glymes. A hydrofluoroether is OPLS-AA's ether on one side of the O and Black et al.'s perfluoroether on the other: both give the O
  -0.40 e and each side +0.20, so no charge is made up. The torsions about its two bonds are fitted to quantum chemistry (docs/FORCEFIELDS.md).
- **Checked:** HFE-7000's density, 1.402 ± 0.005 against 1.4043 g/cm³ (a short CPU run).
- **Left:** on a GPU, density, heat of vaporization and surface tension of HFE-7000, -7300 and -7500 against Rausch et al. 2015
  (10.1021/acs.jced.5b00691), which would add a class to the surface tension test set; HFE-7100 and -7200 are sold as mixtures of two isomers.
- **Next groups of the same kind:** CHF2 (18 of the 64 fluorinated surface tension liquids that nothing types yet) and the ester O next to a CF2 (23 with the
  ketone and the acid).

## FF-1g: Perfluoroether torsions that turn · refit done 2026-12-25 (PR #172); the default for perfluoroethers in-PR 2026-12-28 (branch `claude/ether-default`)
Black et al.'s torsions beside the O give barriers of 9 to 13 kcal/mol in the whole force field, 3 to 5 in quantum chemistry. Their single terms carry the
whole profile of the rotation (Supporting Information, Figures S1 to S4), so the other terms on the bond come on top (docs/FORCEFIELDS.md).
- **Done:** `--ether-torsions black2017|refit2026` and the same choice in Simulate; five torsions refitted to DFT energies on xTB scans.
- **Decided by Brandon, 2026-12-28:** the refit is the default for perfluoroethers only (`md.oplsaa_pf.default_pfe_torsions`: carbon, fluorine and open-chain
  ether O). Every other molecule keeps the published set, and both are selectable by name. Runs and campaigns under way keep the set they have.
- **Left, on a GPU:** perfluorodibutyl ether with the refit from an all-trans and an all-gauche start, at least 3 ns each, until both have the same gauche
  share and density; perfluorodiglyme against the paper's measured densities (Table S8).
- **Open:** the O-CF2-O and -CF2CH2OH torsions (not refitted, still handed); C-C-O-C near 90 and 180 degrees; geometries at the DFT level (one barrier checked,
  0.2 kcal/mol higher); the C-C-C-O barrier beside a gauche C-C-C-C (5.7 kcal/mol in the refit, no DFT value); a sourced
  density of perfluorodibutyl ether.

## FF-1h: Perfluorinated rings · atom types in-PR 2026-12-31 (branch `claude/ring-atom-types`); the fit is left
Rings and chains share Watkins and Jorgensen's types, which were fitted to linear chains.
- **Done:** `md.ring_types`: `ring6_C`, `ring6_F` and the same for other ring sizes, given by an overrides file that names one and by the `md ff-*` commands for
  finished runs. They start from the chain's numbers, and no default changes.
- **Left:** the fit itself to measured liquids of six-membered rings, with other rings held back; whether rings of five need values of their own; then, on
  Brandon's word, the fitted values as a named option or the default for rings.

## FF-1d: FF-1's perfluorodiglyme reads 5 % dense and 18 % over-bound · explained 2026-12-24; a test run and a decision are left
**The cause: a protocol, not a typing error (2026-12-24, from the paper's methods).** Black et al. fitted the ether O's Lennard-Jones parameters with
"a truncated/shifted form of the Lennard-Jones potential" at 12 Å (their eq 4) and name no tail correction. Our runs add the long-range part, as
OPLS-AA and W&J do. For perfluorodiglyme at its measured density that part is worth −1.5 kJ/mol per molecule beyond 12 Å and another −1.5 for the shift, and it
pulls with 13 MPa, which is about 3 % in density for a perfluorinated liquid. With the closer packing, about 5 of the 6 kJ/mol and most of the 5 % are explained.
Their own table says the same from the other side: OPLS-AA's ether O (2.90 Å, 0.140 kcal/mol; model #2) gives 25.2 ± 3.8 kJ/mol in their protocol, against
34.6 measured, and their O (2.79 Å, 0.152; model #3) 34.6. With the long-range part, the first would come out near 31 and the second is our 40.7. So the O that
fits runs with a tail lies between the two. Hydrofluoroethers take the mean (FF-1f).
- **Left:** (1) one bulk run of perfluorodiglyme with the potential cut and shifted at 12 Å and no tail, which should give 1.61-1.64 g/cm³; (2) two with the tail, with
  OPLS-AA's O and with the mean of the two; (3) Brandon's decision whether `oplsaa-pf` keeps Black et al.'s O as published. In perfluorodibutyl ether, with
  one O among 27 atoms, the effect is small.

**What was found on 2026-12-06:**
FF-1 (`oplsaa-pf`, Black et al. 2017's perfluoroether groups) gave perfluorodiglyme (CF3O(CF2CF2O)2CF3) a density of
1.6869 ± 0.0068 g/cm³ and a ΔHvap of 40.73 ± 0.21 kJ/mol in the FF-2 gate (298.15 K, ~2,000 atoms, 0.5 ns NPT,
12 Å + tail). Measured: 1.60878 g/cm³ (Black et al. 2017, Table 3, 298.146 K) and 34.60 kJ/mol (8.27 kcal/mol,
Table 7), so +4.9 % and +6.12 kJ/mol (+17.7 %). Black et al.'s own MD with the same parameters matched (1.614 g/cm³,
8.26 kcal/mol). The other gate liquids are within 1.1 % in density. FF-2's diagnostic (2026-12-08) swapped in
LigParGen's charges on FF-1's LJ and bonded terms and changed nothing, so the miss is
probably in the LJ or bonded terms of the ether groups, in the typing, or in the protocol. Data:
`Runs\ff-2-2026-12-06\gate\` (`gate_report.md`, `pfdiglyme_ff1\`) and `diag-2026-12-08\`.
The comparison with PFE.xml term by term (`scripts/check_oplsaa_pf_params.py`) finds no mismatch.

## FF-2c: One LigParGen cache in SyncThing for both computers · planned (after FF-2, PR #108)
On PR #108's branch, `md.ligpargen.cache_root()` is `QUANTABENCH_LIGPARGEN_CACHE` or else `ligpargen/` in each
computer's own cache folder. On the workstation the variable points inside one study's folder. A computer without the `ligpargen`
command can reuse those typings only if the same variable is set there.
- One shared folder in the synced QuantaBench folder, beside `Settings/` (for example `Cache/ligpargen/`), as the
  default when the settings live there; the variable still wins, and the per-computer cache stays the fallback.
  Move today's entries there once and point the workstation's variable at it.
- Sharing is safe as built: an entry is one folder per InChIKey, LigParGen and BOSS version, charge model and charge,
  written once. Write each entry under a temporary name ignored by `.stglobalignore` and rename it when complete, so
  a half-written one never syncs; skip `*.sync-conflict-*` files when two computers type the same molecule at once.
- Questions for Brandon: the folder's name and place, and whether it gets a field in Settings.

## MD-WATER-1: Water models and ions in the MD code, for PFAS in water · in-PR 2026-12-24 (branch `feat/water-slab`)
- **Films on water (in-PR, on `feat/ff-reweight`):** `md.water` (TIP4P/2005, OPC, SPC/E, TIP3P, rigid), `md.water_slab`,
  `md.water_slab_analysis`, rigid water and virtual sites in the OpenMM engine, `md water-slab` / `md water-slab-properties`,
  the panel's kind "Film on water", its template, the live σ, the write-up. Tests: `tests/test_md_water_slab.py`.
- **Left, in this order:**
  1. Validation on a GPU: clean TIP4P/2005 and SPC/E against their published surface tensions; PFBS, PFHxS and 6:2 FTOH at
     four or five areas against Lemay and Bourg 2025 (Environ. Sci. Technol. 59, 2201) and a measured isotherm.
  2. The perfluorocarboxylate head (PFOA): OPLS-AA/PF refuses it, because its alpha-CF2 has no published type.
  3. Ions fitted with the water in use (Joung-Cheatham for SPC/E, Madrid for TIP4P/2005) beside Åqvist's; added salt; NH4⁺ and Ca²⁺.
  4. Cationic and zwitterionic molecules (OPLS-AA/PF has no ammonium heads); two components in one film.
  5. The solvation box (one molecule in water, NPT) with Packmol; SIMULATE_DESIGN.md §9 and §15.1.
  6. The same on LAMMPS (`fix rigid/small` or SHAKE, `pppm/disp/tip4p`).

## PARITY-1: What the command line can do, the window can do · audit and first gaps in-PR 2026-12-25; the ranked gaps are open
Brandon (2026-12-24): "I want to make sure features available via command line are also on the GUI." `docs/dev/CLI_GUI_PARITY.md`
has every command and option with where it is in the window, from `docs/dev/cli_gui_parity.toml`; `tests/test_cli_gui_parity.py`
walks the real parser and fails on a command or option without a line. Closed in the first PR: the overrides file in the Simulate
set-up, and one option each in Bond strengths, Binding energy, pKa, Molecule sheet, Surface tension isotherm and Structure
(`gui.collapsible.more_options`: one closed "More options" section per window).
- **Rule:** a new command or option adds its line to the TOML file in the same PR, and a control unless there is a reason.
- **Left:** the ranked list in the document, 16 rows. First: more options of the MD set-up, measured values typed by hand,
  several runs in one table, how σ is analysed, a force-field fitting window (design note in the document).
- **needs-Brandon:** which rows to build next.

## FIND-1: Find a property: from a question to the way to answer it · in-PR 2026-12-24 (branch `feat/property-finder`)
`finder.PROPERTIES` (one row per property with its routes) and `finder.MISSING`; `gui.finder_dialog`, `quantabench-cli find`, the
assistants' `find_property`, Help > Search. Tests run every command through the parser and every button in a window
(`tests/test_finder.py`, `tests/test_gui_finder.py`).
- **Rule:** a new recipe adds its row here in the same PR.
- **Left:** the measured value of the selected molecule shown in the window when the cache has it; the page as the start of
  an empty window.

## MCP-1: QuantaBench's tools for Claude and other assistants · in-PR 2026-12-24 (branch `feat/mcp-server`)
Item 6 of the scoping review of 2026-12-24. `mcp_server` (the protocol), `mcp_tools` (20 tools), `quantabench-cli mcp`,
the User guide's chapter 30, `tests/test_mcp.py`.
- Two generations of the protocol: 2026-07-28 (the version in every request) and the `initialize` handshake of 2024-11-05 to
  2025-11-25. Clients of the older kind stay common for a while. Tried with the official Python SDK 2.4.1, both ways.
- **Left:** one try in Claude Desktop on each of Brandon's computers; pictures of a structure or a report's plot in the
  answers; progress notifications while a tool works; the campaign commands; a `--folder` list in the settings.

## GUARD-2: LAMMPS' blow-up guard checks the energy's size, not its jumps · done 2026-12-02 (PR #97, with OPENMM-2's blow-up bullet)
SLAB-START-1 (#77) bounds LAMMPS' potential energy in size (|PE| within `guard_pe_kt` kT per atom), because a LAMMPS
input cannot keep the previous thermo row; OpenMM bounds the jump between rows. A liquid with more than 100 kT per atom
of potential energy would trip LAMMPS' guard. Brandon (2026-11-30) accepted it as it is; a jump check would be the run
supervisor's, from `log.bulk` / `log.slab` thermo rows as they are written, stopping the engine with a QB_ERROR.
- **Done (Brandon picked it, 2026-12-01):** `md.guard.ThermoGuard` checks each LAMMPS thermo row as the supervisor
  reads the log (`LogTail`'s `on_row`): a potential energy that moves by more than `guard_pe_kt` kT per atom (at the
  thermostat's temperature) from the row before, or a temperature or energy that is not finite, stops LAMMPS and fails
  the segment with `QB_ERROR: blow-up guard: ... (the run supervisor, from the log)`. The inputs' size term is gone;
  their `fix halt` keeps the temperature band (temperatures far from the target were already LAMMPS' own check).
  No false trip on the real LAMMPS and OpenMM logs of 2026-11-27 to 11-30 (largest healthy jump 1.6 kT per atom); l4x
  trips at its step 248,000. DEVLOG 2026-12-02.

## DOCTOR-1: `doctor` does not check the Psi4 environment's pint/qcelemental break or dftd3/dftd4 · in-PR 2026-12-05
`quantabench-cli doctor` does not probe the Psi4 environment for the pint >= 0.25 / qcelemental break or for missing
dftd3/dftd4, which the User guide's Troubleshooting chapter (60) describes by their messages at run time. The work is
ENG-3's bullet "`doctor`: probe the Psi4 environment for the pint/qcelemental break and missing dftd3/dftd4".
- **Done (2026-12-05, branch `fix/doctor-1-psi4-env`):** under its `psi4 Python` line, `doctor` runs
  `qm.ENV_PROBE` in that Python (`-I`, ~1 s): `Psi4 units (qcelemental)` is `!!` when qcelemental cannot convert
  units with the installed pint, with the QM stage's own text and `conda install "pint<0.25"`; `Psi4 -D3 (dftd3)`
  and `Psi4 -D4 (dftd4)` are `--` with the driver's `DFTD3_HINT` / `DFTD4_HINT` when the module is missing (and the
  import error when it is there but does not load). `doctor --json` has it as `psi4_env`. Chapter 60 says so.

## FIX-9: No user name in the tests' example paths · done 2026-11-24 (PR #57)
Found 2026-11-23: two tests held a real Windows user name in example paths (`tests/test_eng_xtb.py`, the xtbout
"program call" string; `tests/test_project.py`, `from_stored` with an absolute Windows path), against the public-repo
rule (#24: no machine names, user names or personal paths in tracked files).
- **Fix:** both use the placeholder `me`, as `tests/test_external.py` and `tests/test_priority.py` already do. The
  xtbout test still feeds invalid JSON (the raw `\U` escape) and still finds `Users` in the program call.
- Also: a DEVLOG entry (2026-11-22, SETTINGS-1 follow-ups) named one of the maintainer's machines; it now says "the
  workstation". A search of the tracked files finds no other real user or machine name.

## FIX-8: Cancel reaches a paused job (a grid share on a paused machine) · done 2026-11-23 (PR #53)
Found at the CREST-RUN-1 restart (2026-11-22): `grid cancel` on the old water grid cancelled the MacBook's queued
share, but its paused share (2 molecules done, 821 not started) stayed "paused". `JobManager.cancel` handled queued,
interrupted and running jobs only. A paused job is in none of those states: its batch has stopped and it is requeued
at the machine's next resume, so the MacBook would have gone on with the old share when its time window opened at
02:00 (its pause was the window's).
- **Fix:** a paused job is cancelled like a queued one (state "cancelled", inputs dropped, the job list saved), and its
  run folder is finished as a job cancelled while the worker was down is (`_finish_run_folder`: final tables and a
  worker.json that says "cancelled"), so a grid client that reads the synced folder sees the end too. A resume no
  longer requeues it. A finished job is still left alone.
- **Test:** `tests/test_machine_control.py::test_a_paused_job_can_be_cancelled` (the worker over HTTP: pause with
  drain, cancel, resume; nothing starts again). It fails without the fix ("paused" where "cancelled" is expected).
- **Left for after the merge** (needs-Brandon): deploy it to the MacBook, then cancel the old CREST water share
  `d348feda1d4b` (`grid cancel 2026-11-22_075005_grid_crest-flex-lt20_water`) before the MacBook is resumed by hand.

## FIX-6: A flaky macOS test of run priority · done 2026-11-22 (PR #42)
`tests/test_machine_control.py::test_priority_applied_to_running_processes` fails now and then on macOS CI (a
process is left at nice -10); it passes on a rerun. Seen on #17 and #25. Find the race or make the test wait for
the priority change.
- **Cause: macOS loses a nice value set while the process is inside exec().** The image that comes out of the exec
  keeps the value from before, although getpriority() shows the new one until the exec ends. The test lowered its
  child right after `Popen`. On GitHub's runners `sys.executable` is python.org's framework python, which re-execs
  itself into `Python.app` a few ms after it starts (the failing child was named "Python"). A change that landed in
  that second exec was lost: the test read 10 at once, then the value the child inherited from pytest (-10 there).
- **Shown on the MacBook** (fork, exec, one setpriority at a delay swept over 0-6 ms, a read 80 ms later): 297 of
  1,200 changes were lost, all of them landing inside an exec (Homebrew's python: one; a copy of python.org's re-exec
  launcher: two). The CI failure itself, with that launcher as `sys.executable`, its re-exec
  delayed 6-9 ms and pytest at nice 5: 6 of 1,000 runs (`... or 5 == 0`, CI's message with 5 for -10).
- **Fix:** the test waits until the child's Python runs. `apply_to_pids` (POSIX) looks at the processes it
  lowered again after `RECHECK_S` (0.25 s) and lowers once more those an exec put back: lanes and programs that are
  just starting (the `sh -c` wrappers of `external.run_program` exec two or three times) could keep the old
  priority. After: 0 of 500 runs, and 0 of 300 for the old test with the new `apply_to_pids`. Test:
  `test_a_priority_lost_in_an_exec_is_set_again`.
- Found on the way: PRIO-2 below.

## PRIO-2: A live priority change on Linux lowers only each lane's main thread · done 2026-11-27 (PR #60)
Found with FIX-6 (2026-11-22). Linux keeps a nice value (and an I/O priority) per thread, and `setpriority(PRIO_PROCESS,
pid)`, which psutil's `nice()` calls, changes only the thread whose id is the pid. `priority.apply_to_process` walks
`/proc/self/task`; `apply_to_pids`, used when the priority changes while a batch runs (DIST-7), does not, so a lane's
threads that already run (PyTorch's and OpenMP's pools, a dxtb or AIMNet2 refine) keep the old priority; programs the
lane starts later inherit the new one from the main thread. Checked in the cloud: after `psutil.Process(pid).nice(10)`
the main thread is at 10 and the child's other thread at 0. Fix: walk `/proc/<pid>/task` for each process (nice and
ionice), with a test that a lane's second thread is lowered too.
- **Done 2026-11-27 (PR #60):** `apply_to_pids` lowers every thread under `/proc/<pid>/task` (nice value and I/O
  priority, never raising one; a thread that ended meanwhile is skipped), and on Linux a process is at a level only
  when all its threads are. macOS and Windows are unchanged. Test:
  `tests/test_priority.py::test_apply_to_pids_lowers_every_thread_of_a_running_process`.

## REL-2: Tag 0.4.0 · done 2026-12-27 (tag `v0.4.0`, the first with a release page on GitHub)
Everything since 0.3.0 (99 merged pull requests) in one release: the version, the CHANGELOG's section with a summary and what behaves differently, the README
and the roadmap.

## REL-1: Tag 0.3.0 · done 2026-11-18 (Brandon: "complete item 8"; tag `v0.3.0`)
0.1, 0.2 and 0.3 are all unreleased and nothing is tagged. After TELEM-1 and this status update: set the version,
date the CHANGELOG's sections, tag, and say in the README what a release means for a project with a fork-based
install. Brandon decides when.

## CONF-AUTO: CREST for flexible neutral molecules · done 2026-11-16 (PR #17)
Brandon (2026-11-16), after the CREST gas and water tests: "Let's do it all". That means CREST (GFN-FF, quick) for
neutral molecules with 9 or more rotatable bonds, not for ions, optionally with the RDKit pool merged in. The evidence
is in docs/VALIDATION.md, "Conformer checks and the CREST test".
Done in the branch:
- `chem/search_rule.py`:
  - `decide` / `crest_for` / `may_use_crest`;
  - the charge class (zwitterions are not neutral; a nitro +/- pair is) and the strict rotatable-bond count, the
    same as the advisor's and the conformer checks';
  - `merge_pools` and `ConformerSet.refine_count` / `refine_ids`.
- `BuildConfig.conformer_search = "auto"`, `crest_min_rotors` (9), `crest_with_rdkit` (False):
  - in `jobs.SCIENCE_FIELDS`, idle where they cannot act (`_ONLY_WITH` takes several values now);
  - in the settings' BuildDefaults, the recipes' fields and the worker's choices.
- Pipeline:
  - the decision per molecule on the prepared structure, with a log line;
  - `conformer_search` in summary.csv is "crest", "rdkit" or "crest+rdkit";
  - the merged pool is not used with the refinement "mmff" (a note).
- CLI: `--conformers auto`, `--crest-min-rotors N`, `--crest-with-rdkit/--no-crest-with-rdkit`.
- GUI: Search > Auto, "CREST from N rotatable bonds" and "Add RDKit's conformers to CREST's pool" in the Pipeline dock
  and the job dialog; the review's Apply sets them.
- Advisor:
  - the per-molecule CREST cost (and the RDKit pool's with the merge);
  - a "search.flexible-neutrals" warning under the RDKit search;
  - the crest-ions finding only under the RDKit search;
  - the steps text;
  - the Careful preset and the Careful recipe use "auto" with the merge.
- Run-level checks use `may_use_crest`: lanes, dynamic threads, the cost model, telemetry and the time-limit note.
  A merged pool's conformer stage is left out of the CREST cost-model fit (`timings._is_crest`).
- Tests: `tests/test_search_rule.py`, `tests/test_crest.py` (auto with a fake CREST, the merged pool),
  `tests/test_gui_jobs.py::test_conformer_search_auto_in_the_pipeline_dock_and_the_dialog`; `test_advisor.py` and
  `test_recipes.py` updated for Careful.
Follow-ups (ready):
- Dynamic CREST threads per molecule: with "auto", idle lanes' threads may be lent to a molecule that turns out to get
  RDKit (harmless at the end of a batch, where lending happens; a prediction from the input would avoid it).
- The cost model and lane planning of a mixed "auto" batch: plan for the CREST share instead of all-CREST.
- Ions: a test of CREST in ALPB water for flexible anions (the gas test covered 7 ions; the DFT test suggested
  folded and extended pools in water). Until then "auto" keeps them on RDKit.
- The full run: started 2026-11-17 as CREST-RUN-1 (1,501 molecules with 9 to 19 rotatable bonds; CREST's pool
  alone, without the RDKit merge).

## FAIL-1: The failed molecules of the QSAR tranches · done 2026-11-16 (PR #20; rerun 2026-11-17: 14 of 15 build)
b01-b15 (13,206 molecules): 8 failed in gas and 13 in water (`Runs\failed-molecules-2026-11-16\report.md`).
Done in the branch:
- `conformers.embed`:
  - RDKit's timeout id -1 is not a conformer;
  - `FIRST_CONFORMER_S` (60 s) per ETKDG start, then the next start (without small-ring torsions, random
    coordinates);
  - the 5 glycosides ("Bad Conformer Id").
- `chem/cpcm_worker.py`: the rank step's GFN1-xTB gas/CPCM terms in a helper process. `rank.CpcmTerm` uses it
  (`in_process=`, `QUANTABENCH_CPCM_IN_PROCESS`). This fixes the 6 water crashes (tblite 0.8.0 ddX heap corruption at
  some geometries; reproduced on Windows and Linux with 2447-54-3's water minimum).
- `eng_tblite.TBLiteCalculator`: a failed SCF gets a last try with mixer damping 0.2 and up to 1,000 cycles
  (`n_damped`).
- `pipeline._refine`: a conformer whose optimization fails is dropped (noted); the molecule fails only if all do.
  This fixes the 5 SCF failures.
- Tests:
  - `test_conformers.py::test_an_etkdg_start_that_finds_no_conformer_gives_way`,
    `::test_no_way_of_embedding_finds_one_is_a_clear_error`;
  - `test_rank.py::test_the_cpcm_helper_survives_a_crash`, `::test_the_cpcm_helper_gives_the_in_process_terms`,
    `::test_a_crashed_cpcm_term_costs_that_conformer_only`;
  - `test_eng_tblite.py::test_an_scf_that_fails_gets_a_gentler_last_try`;
  - `test_pipeline.py::test_one_conformers_failure_drops_that_conformer`.
Follow-ups:
- Report the ddX crash upstream (tblite 0.8.0, CPCM, with 2447-54-3's geometry).
- Rerun the 15 molecules (21 molecule-phases) with `--retry-failed` once this is merged (the report lists the commands).
  - Done 2026-11-17 on main 79213ea: 14 of the 15 build in both phases, and the tranches are paired again.
  - Gitoxin (4562-36-1) failed again in both phases: "conformer embedding ran out of time (450 s)". Its first
    conformer took 9 s with small-ring torsions, so 39 of 50 were asked for in the 441 s left. RDKit's timeout
    stopped that batch before its first conformer, and no time was left for another way. Fixed in
    `fix/embed-batch-stopped`: the batch gets `EMBED_BATCH_SHARE` (80 %) of the time left. A stopped batch
    keeps the timed conformer, and the rest are embedded without small-ring torsions (about 0.5 s each).
- 1423-20-7 (C6F13-SF5) has no force-field parameters. Its refinements start from raw ETKDG geometries, and some end
  about 11 eV higher (bonds broken). A check that the refined bonds match the input would flag such conformers.

## FIX-7: The flaky Windows worker test that leaves jobs.sqlite-wal behind · done 2026-11-22 (PR #43)
`tests/test_worker.py::test_archive_manifest_sync_temp_files_and_failed_streams` failed again on #34's Windows CI
(2026-11-20): the run folder still had `jobs.sqlite-wal` when the job reported "done". FIX-2 (#16, #21) had made the
checkpoint retry and the polls after the final counts use them (`Job.finishing`); the test had failed on #15, #20, #21.
- **Cause: a status poll that was already reading the job table when the run ended.** `JobManager.public` checked
  `finishing`, then opened the table read-only: two steps. A poll that passed the check just before the end (the
  client polls every 0.1 s) could still be reading when `_checkpoint` ran: its read-only connection stayed open across
  the checkpoint, which removed -wal, and when it closed, -wal and -shm were back. A read-only connection cannot
  remove them. On Windows the writer's close removes -wal even while a read-only connection is open; on Linux it waits
  for that connection, so `_checkpoint`'s retries cover it there.
- **Shown on the workstation:** a scratch copy of the test that logs every open and close of the job table, the
  checkpoint and the polls failed 14 of 800 times. In every failure an HTTP poll opened the table read-only while the
  job ran, 8-13 ms before the checkpoint, and closed it 2-18 ms after the checkpoint had removed -wal; -wal and -shm
  were there after that close. No other connection was open (`gc.get_objects`), the process had no handle on the
  files, and no thread but the worker's own ran: not a connection left open, not a background thread, not Windows
  locking a temp folder.
- **Fix:** `Job.table_lock`. A poll checks `finishing` and reads the table under it (`JobManager._live_counts`), and
  the end of the run sets `finishing` under it, so the end waits for a read in progress before the final tables and
  the checkpoint. Test: `test_the_end_of_a_run_waits_for_a_status_poll_reading_the_job_table` holds a poll inside its
  read at the end of a run; without the lock the checkpoint begins while the poll has the table open (on every OS).
- **Before / after** (1,000 runs of the test each, in a worktree on the workstation): 15 / 0 failed; the
  logging copy 14 of 800 / 0 of 800. The new test passed 30 of 30 times there.
- Not changed: `molecule_states` (`GET .../molecules`, the grid client's sync) still reads the table without the
  lock, so a read that overlaps the checkpoint can leave the two files (an empty -wal; `.stignore` lists both, and the
  next writable open removes them). Any read-only open after the end recreates them too (DEVLOG 2026-11-12).

## FIX-5: Crashes in the GUI tests (Windows CI) · done 2026-11-17 (PR #23)
Main's Windows CI for 486e332 (#19's merge, with #21) aborted in
`test_gui_declutter.py::test_table_toolbar_menus_and_popout`, in the first `_wait` after a new window opened.
- **faulthandler:** "Fatal Python error: Aborted" in the main thread (`_wait` → `processEvents`). Two
  "quantabench-sensors" threads were running, one inside `ssl._load_windows_store_certs` (allocating a lot).
- **py-spy's native stack** of the main thread: `sendPostedEvents` → `QApplication::notify` → `QObject::event`
  (DeferredDelete) → a PySide wrapper's destructor → `QObject::~QObject` → `_purecall` → `abort`. A pure virtual call
  inside `~QObject` means something touched an object that was already being destroyed.
- **A second crash, on #22's Windows CI** (main + FIX-4): "Windows fatal exception: code 0xc0000374" (heap
  corruption), in the main thread while it collected garbage, in `test_gui_table.py`'s `_wait` after a new window
  opened. Again two sensors threads were running, one inside `_load_windows_store_certs`.
- **Likely cause: FIX-3's worker/runner cycle, collected in a sensors thread.**
  - The worker and its runner referred to each other, so once `_Keeper` let go of them, only the cyclic collector could
    free them. At that moment their `deleteLater` events are posted to the GUI thread.
  - The collector runs in whichever thread allocates. In a sensors thread (allocating hard while loading the
    certificate store) it freed the wrappers. PySide owns these objects, so it deleted the C++ objects right there,
    outside the GUI thread.
  - Meanwhile the GUI thread delivered the posted DeferredDelete to the same object: a pure virtual call in `~QObject`
    (crash 1), or a corrupted heap found later (crash 2).
  - Before FIX-3 no cycle held a worker. The app collects only in its GUI thread (`a717844`, `gui/app.py`), so this
    can happen only in the tests, which collected automatically in any thread, plus once per module.
- **Fix:**
  - `tests/conftest.py`: automatic collection off for the session; `gc.collect(1)` after every test and a full
    collection after each module, in the main thread.
  - `gui.workers.start`: the worker and its runner (FIX-3) referred to each other, so only the collector could free
    them. Now `_Keeper` holds both and lets go of them in the GUI thread, and the runner drops its worker when `run`
    ends.
- **The process then hung in Windows' process exit.** VTK's matplotlib text module, torn down with its DLL, called
  `PyGILState_Ensure`, and the GIL was held by a thread that `ExitProcess` had already ended. The watchdog printed
  "killing pid 496" (`taskkill /F /T`) at 7 min, but the job ran into its 30 min limit. On the workstation the old kill does end
  a stuck process that started the watchdog, so the exit state is the likely reason.
  - The watchdog now kills with psutil (the test process first, then its other children, never itself) and logs if
    the process is still there 15 s later.
  - Test: `test_hang_watchdog.py::test_the_watchdog_kills_the_process_it_is_a_child_of`.
- **Not reproduced:** Linux (xvfb), every GUI and project test with `gc.set_threshold(20, 1, 1)`: 166 passed; the
  two GUI modules 3 times: passed. Linux has no sensors thread loading certificates. The GUI tests were not run on
  the workstation: they open windows on Brandon's desktop.
- **Check:** the full suite with the change (cloud, Linux): 1,714 passed, 40 skipped, 7 min. Watch Windows CI for
  another "Fatal Python error: Aborted".

## FIX-4: A run failed by a status poll at its end (Windows) · done 2026-11-17 (PR #22)
Main's Windows CI after #18 failed once in `test_worker.py::test_partial_merge_and_per_share_errors`: the job ended
"failed" instead of "done" after its last molecule (the job's error is not in the test's output).
- **Likely cause** (the CI log has no job error; the test now prints it): `_RunLock.__exit__` removes `jobs.lock` at the end of every run, and status polls read that file
  (`open_run` → `_read_lock`: the worker's job status, polled every 0.1 s by the test; the GUI; `status`). On Windows
  a file cannot be deleted while it is open, so the removal raised `PermissionError` (WinError 32) out of
  `run_resumable`, and `JobManager._execute` marked the job failed. Antivirus opening the freshly written file can do
  the same.
- **Shown on the workstation** (`scratch/lock_race.py`): with one thread reading the lock without pause, 1,592 of 3,000 lock
  releases failed. 40 runs of the CI test itself on the workstation passed (the poll must land within the removal's moment).
- **Fix:** `_remove_lock_file` tries again for up to 2 s (100 x 20 ms). Should it still fail, the run does not fail:
  the file is emptied (`{}` names no process, so the next run takes it over without a word) and the failure logged.
- Tests (`tests/test_jobs.py`): three refused removals, then success; a removal that never succeeds (the run ends,
  the lock is emptied and taken over); 300 lock releases while a thread reads the lock (the race itself, with real
  files; it fails on Windows without the fix).
- Not changed: the worker's own files (`worker.json`, the state) are written with `_atomic_write`, which already
  retries a refused rename.

## FIX-3: The CI hang inside Qt · done 2026-11-16 (PR #21; the cause: a deadlock, fixed)
The hang seen since Nov 13 (Linux, before UI-8) now has two stacks, both from a project load in the tests' `_wait`
loop: a worker's `done` → `MainWindow._on_loaded` → `_after_load` → `_on_molecule_selected` → `_show_info` →
`collapsible.Notes.set_notes` → `self.setVisible(...)`, inside Qt.
- Windows CI of #15: `test_project.py::test_save_and_reopen_a_built_project`.
- macOS CI of #18: `test_project.py::test_resume_a_half_finished_project`.
Not reproduced: 65 runs of those tests on Linux (xvfb) passed. pytest-timeout (`--timeout=300`) never fired, so the
main thread holds the GIL inside Qt; the other Python threads (the machine monitor's, the sensors') were idle.
**Found (the watchdog's first catch, #17's Linux run) and fixed in the branch: a deadlock.**
- The GUI thread holds the GIL: `Notes.set_notes` → `QWidgetPrivate::setVisible` → `QLayout::activate` →
  `QObject::connect` → `QBasicMutex::lockInternal`.
- A worker's thread, ending, ran its `deleteLater`: `QObject::~QObject`, holding a signal-slot lock, called into PySide,
  which waits for the GIL to drop the Python callables connected to the worker.
- Fix: `gui.workers.start` runs the worker through a `_Runner` in the new thread. When `run` returns, the runner moves
  the worker and itself back to the GUI thread, so both are destroyed there; `_Keeper` releases the Python wrapper
  there too. Test: `tests/test_gui_workers.py` (where the worker is when it reports and where it is destroyed; 60
  workers ending while widgets are shown and hidden).
Done in the branch: `tests/hang_watchdog.py`, a separate process started by `tests/conftest.py` when
`QB_HANG_WATCHDOG=1` (CI). After 200 s it runs `py-spy dump --native` on the test process (every thread, native
frames, which thread holds the GIL; `sudo -n` on Linux and macOS; on macOS py-spy's Python frames plus `sample`), and
at 420 s it kills the process.
Tests: `tests/test_hang_watchdog.py` (a process stuck in the regex engine, holding the GIL).
Next: the watchdog stays in CI for whatever hangs next. Other QObjects created in Python and destroyed in a non-GUI
thread would deadlock the same way: `gui.workers.start` is the only place that moves one to another thread today.

## FIX-2: Flaky CI tests · done 2026-11-15 (PR #13)
- macOS (PR #11's first run): `tests/test_telemetry.py::test_the_load_sampler_records_sensors_or_skips_them`,
  KeyError `cpu_temp_c`. `LoadSampler.run` checked `_halt` before the sensor read and appended the sample anyway;
  it now drops a sample that `stop()` cut short. Test: `test_a_sample_cut_short_by_stop_is_dropped` (fails on main).
- Linux (PR #7's first run, 2026-11-13): a hang after 64 % (tests 1081-1152 in the collection order), killed at
  the 30 min job limit; the rerun passed. Not reproduced in the cloud (test_project.py 8 of 8). The Linux job now
  uses `--timeout-method=thread` and the suite `faulthandler_timeout = 240`, so the next hang names its test and
  shows every thread's stack.
Follow-up: when it shows up, fix the hanging test itself (a modal dialog at window close is the first suspect).
- 2026-11-16, the first stack (Windows CI of #15): `test_project.py::test_save_and_reopen_a_built_project` hung in
  `MainWindow._show_info` → `collapsible.Notes.set_notes` → `self.setVisible(...)`, inside Qt, during the test's
  `_wait` loop (a worker's `done` → `_on_loaded` → `_after_load` → `_on_molecule_selected`). 25 runs of the test on
  Linux (xvfb) did not hang. Next: a layout loop of the word-wrapped labels in the Molecules dock's Details is the
  suspect (the Nov 13 Linux hang, before UI-8, was in the same tests).
- 2026-11-16: the flaky `test_worker.py::test_archive_manifest_sync_temp_files_and_failed_streams` (Windows, a
  `jobs.sqlite-wal` left behind). First try (#16): `JobManager._checkpoint` retries until a status poll lets go; it
  failed again on #21's Windows run. The cause: a poll that came after the checkpoint and before "done" opened the
  table read-only, which recreates `-wal` and cannot remove it. Fixed (#21): from the final counts on, `Job.finishing`
  makes polls report the stored counts without opening the table.

## UI-10: Search from the Help menu on every OS · done 2026-11-30 (PR #80); the User guide in it: FIX-10
Brandon (2026-11-29): "One thing I really like about Mac apps, is that on the Help tab, it's possible to search
settings. Can we add something similar to the Windows/Linux versions?"
Done in the branch:
- `gui/help_search.py`. **Windows and Linux:** a search field at the top of the Help menu (a `QWidgetAction`; it has
  the keyboard when the menu opens, and the first key typed opens the search window where the menu was, with the
  text). **Every system:** Help > Search menus and settings... (`help.search`, Ctrl+Shift+P, ⇧⌘P on macOS, in
  `keymap.SPECS`, so Settings > Controls rebinds it). On a native menu bar (macOS, Linux global menus) it is a menu
  item and macOS keeps its own Help search above it.
- **The search window** (a popup): results as you type, Up/Down/Page Up/Page Down, Enter, Esc, a click; each row the
  label, its key, and what and where it is; the palette's colours (light and dark).
- **What it finds:** every menu-bar command (menu path, key, on/off; disabled ones greyed, Enter only says so;
  menus that fill themselves on opening are read as they would open; on macOS About, Settings and Quit are shown in
  the application menu), every Settings page, section and field (label, tooltip, a combo box's choices: Enter opens
  Settings at the page, opens the folded section, scrolls, focuses the field and outlines it for 1.6 s), every key
  binding (Enter: Settings > Controls with the action selected and outlined) and every Methods guide entry (Enter:
  the guide at that entry).
- **Ranking:** exact label > prefix > every word (starts of words, any order) > place, choices or keywords >
  tooltip; typos (one edit, two from 8 letters, words of 6+ letters) and letters in order from the first word
  ("opnprj") only when fewer than 3 results match otherwise; cheap synonyms ("theme" → Appearance, style, color;
  "shortcut" → keys; "preferences" → Settings; "cpu" → threads...). Within a rank: menus, Settings, keys, the guide;
  enabled before disabled.
- **The Settings index is read from the dialog** (`settings_index`: a Settings dialog built for it once, never
  shown): form row labels, check box and button texts, accessible names, a caption label ending in ":", a
  placeholder that is not a path, or the group box whose one unnamed field it is. `tests/test_gui_help_search.py`
  fails on a field none of these names (`SettingsIndex.unlabeled`). Settings > Controls' table and key field got
  accessible names. `MainWindow.open_settings(tab, field=..., key=...)` reveals a field or a key.
- **A hook for other indexes:** `help_search.register(provider)`; `provider(win)` returns `Item`s with an `opener`
  (what Enter does), kind `"user_guide"` labelled "User guide". Wired for USER-GUIDE-1 on 2026-11-30 (FIX-10):
  `gui.user_guide_window.help_search_items` (each chapter and `##` section; Enter: `MainWindow.show_user_guide`),
  registered by `user_guide_window.install` with the window's panels.
- Tests: `tests/test_gui_help_search.py`. Screenshots: `docs/dev/screenshots/UI-10/`.

## UI-14: The window fits a 13-inch screen · in-PR 2026-12-30

Brandon on whether the Pipeline, the Jobs dock and the playback bar should shrink or scroll: shrink them, and scroll only what can't get
smaller. `gui.fit` has the pieces: `WrapRow` (buttons that go on in a second row), `ShortScroll` (a part that scrolls where there is no
room for it), `Column` (a scrolling dock never narrower than its widest section), `Body`, `StatusTexts`, `first_size`. The smallest
window went from 1476 x 781 points to 1005 x 617 on Linux, over all six workspaces with molecules, two more computers and a job in it
(up to 660 high where a dock's buttons stand on two rows).
`tests/test_gui_small_screen.py` keeps it so: a new bar or dock that makes the window need more than 1200 x 720 fails there (1200 x 780 on
macOS, whose widgets are larger). **A new row of buttons goes into a `WrapRow`; a new panel in the bottom area must not need more than
150 points of height.**

## UI-13: The windows of 2026-12-24 looked at on macOS · in-PR 2026-12-24

A script opened every window and dock merged on 2026-12-24 on the MacBook and under xvfb, saved each as a picture and listed text that
does not fit, fields without a tooltip, the tab order and the menus with their keys. Fixed in the PR: the workspace icons at 2x, form
fields that stay small on macOS (`gui.forms.grow`), the Machines dock as the widest thing in the window, the doubled text in its Split
list, the black plots of the Structure window. Tests: `tests/test_gui_walk_fixes.py`.
**Left** (needs-Brandon, in the PR text): `gui.forms.grow` is not yet on Settings, the job dialog and the older table
windows; where the main button goes (Compute beside the fields, Look up left of Close); whether the tick boxes of a list are drawn in the
dark mode of macOS (in the pictures only the first row's is, in a bare Qt list too).

## UI-11: The View and Tools menus in groups · in-PR 2026-12-24 (branch `feat/menu-order`)

`gui.menu_order` sorts what the panels added. **Left:** the Build menu, and the molecule list's right-click menu with the calculators.
- Brandon's answers (2026-11-30): keep Ctrl+Shift+P; the docks' own fields later (below); Settings buttons stay in
  the results, but destructive ones (`help_search.is_destructive`: Reset..., Remove, Clear, Use default) only open their
  page, never focused or pressed from the search; on macOS the Methods guide moved off ⌘? (the system's Help search)
  to ⌥⌘/, with F1 kept.
Left for later:
- The docks' own fields (the Pipeline dock's stages, Appearance's Style / Labels / Color, the Model Kit) and
  right-click or toolbar-only commands are not indexed: only the menu bar, Settings, keys and the guide. Brandon
  (2026-11-30): later. Enter on one would show its dock and focus the field.
- A screen reader hears the search field; the highlighted row is its accessible description, not checked with
  Narrator, VoiceOver or Orca.
- No recent searches or "most used" ordering.
- Hand checks (needs-Brandon): Windows (the PR's list), macOS (the native Help search next to the item, the
  application menu paths), a Linux desktop with a global menu bar.

## UI-9: Settings > Controls: key bindings with presets and rebinding · done 2026-11-22 (PR #50)
Brandon (2026-11-22): "Let's reconsider keyboard bindings for all. Like I said, I want to be careful about copying
Spartan too closely for IP reasons. Second, maybe we could add Controls as a submenu in Settings? ... There are a
couple of layouts (QuantaBench, others from other software, Spartan) with the option to reset to the default
QuantaBench or rebind keys for the user."
Done in the branch:
- `gui/keymap.py`: the registry. Every user command with a key is a named `QAction` (`objectName` "file.open",
  "view.mode_rotate", "view3d.along_x", ...; `SPECS`: title, category, default keys as `QKeySequence.StandardKey` or
  portable text, scope). Scopes (window, views, 3D view, 2D view, Molecules dock, table, Methods guide) decide where a
  key works and which keys conflict. `PRESETS`: QuantaBench (default), Avogadro 2, VMD, Spartan, each built from the
  program's public documentation (URLs in docs/CONTROLS.md). `KeymapState` (preset + the user's overrides, JSON),
  `Keymap` (the window's: binds, applies, keeps it per computer in the window settings), `local_action` and
  `dispatch_key` for the views' own keys (the VTK view's keys are actions now; pyvista's and VTK's stay off).
- Every module that set a key now binds a named action: main window, workspaces, project, review, jobs, clipboard,
  pop-out, the 3D and 2D views, Analyze's table, the Methods guide. No `setShortcut`/`QShortcut` with a key is left
  outside `keymap.py` (a test checks).
- The default keymap was redesigned from platform conventions (see docs/CONTROLS.md): Open project Ctrl+Shift+O (no
  Ctrl+Alt: AltGr), Open run folder Ctrl+Shift+R, Close project Ctrl+W, Help the platform's key, workspaces ⌥⌘1-5 on
  macOS, ⌘. cancels on macOS; new keys in the structure views (arrows step conformers and molecules, Home/End, Space
  plays, + - zoom and Ctrl+arrows turn the 3D view, Esc / Ctrl+A clear / select the atoms) and Edit > Find a molecule.
- Settings > Controls (`gui/controls_page.py`, also Tools > Keyboard controls...): keymap chooser with its sources,
  searchable table, key capture, conflict warning with Swap / Clear the other / Cancel, Clear, Reset this action,
  Reset to QuantaBench defaults, Export... / Import... (JSON). Applied on OK.
- Tests: `tests/test_gui_controls.py`; existing key tests moved to the actions. Screenshots: `docs/dev/screenshots/UI-9/`.
- **With UI-4 (#39) and UI-7 (#44) merged** (same PR): UI-4's Paste, Copy molecules (Molecules dock scope) and Copy
  as actions bind through `keymap.bind` (its `DEFAULT_KEYS` is gone); UI-7's `gui/action_ids.py` is replaced by the
  keymap (Undo / Redo with Ctrl+Y, Build mode Ctrl+4, Build > Model kit) and Minimize became the action
  `kit.minimize` (Build menu; Avogadro's Ctrl+Alt+O). Workspace switches now re-arrange the docks without Qt's dock
  animations: with the Model Kit's dock the GUI tests crashed in Qt on a tab bar deleted mid-animation.
Left for later:
- Avogadro's Draw tool keys and Spartan's Insert/Delete clicks, if the Model Kit gets such commands.
- The mouse (buttons and modifiers) is not rebindable yet.

## UI-8: Collapsible sections and pop-out panels · done 2026-11-15 (PR #12)
Brandon (2026-11-14): "At the moment it's kind of crowded. I think more collapsible menus / pop outs would be helpful";
he chose all four parts: the Pipeline dock, the molecule details, the Table toolbar, pop-out panels.
Done in the branch:
- `gui/collapsible.py` (`Section`, `Accordion`, `InfoLabel`, `InfoButton`, `with_info`, `Notes`) and
  `gui/popout.py` (View > Pop out panel, Dock all panels; `pop_out`, `dock_all`).
- The Pipeline dock's stage list and page stack became an accordion of stage sections. Each has a one-line summary
  (`MainWindow.stage_summary`), a status, and an ⓘ for the stage's description; the method guide's labels sit behind
  an ⓘ next to their field (⚠ when they say something is missing). `stage_items` maps a stage to its `Section`.
- The Molecules dock's Details section and folded notes; the Table toolbar's Columns / Features / Models / Export
  menus; the Plot's ⧉ pop-out button.
- Tests: `tests/test_gui_declutter.py`. Screenshots: `docs/dev/screenshots/UI-8/`.
Follow-ups: done in UI-8b (below).

## UI-8b: The UI-8 follow-ups · done 2026-11-16 (PR #19)
Brandon (2026-11-16): "Do the backlog items." The three UI-8 follow-ups:
- **Surfaces panel** (`gui/surface_panel.py`):
  - Surface / Color / Descriptors sections (`surface_section`, `color_section`, `descriptors_section`) with summaries;
    the colour bar outside them;
  - `legend_text` is an `InfoLabel` behind the ⓘ next to Color; `source_info` and `iso_info` hold the other ⓘ texts;
  - the HTML escaping of "Area V < 0".
- **Spectra panel** (`gui/spectra_panel.py`):
  - the Spectrum menu: `spectrum_btn`, with the actions `a_load`, `a_clear`, `a_export` (`load_btn`, `clear_btn`,
    `export_btn` name them);
  - `broadening_info`;
  - the Normal modes section (`modes_section`), which folds the splitter's right pane to its header.
- **Settings dialog** (`gui/settings_dialog.py`):
  - Compute in sections (`sections`: `compute_threads`, `compute_gpu`, `compute_lanes`, `compute_limits`,
    `compute_hardware`) with summaries;
  - the notes of the other tabs, and `priority_info`, behind ⓘ.
- **Dock title bars** (`gui/popout.py`): `DockTitleBar` (title, ⧉, ✕) on every dock at start (`add_title_bar` for
  later ones). It leaves drags and double-clicks to Qt.
- **Results fold** (`gui/results_fold.py`): `ResultsFolder` and View > Fold Results for one conformer.
- Tests: five more in `tests/test_gui_declutter.py`. Screenshots: `docs/dev/screenshots/UI-8b/`.
Follow-ups:
- An OVITO viewport dock opened later still has Qt's own title bar (`popout.add_title_bar` can give it the ⧉ bar).
- The Results fold stops at the dock's minimum height (about 120 px with the tab bar); a smaller minimum for the
  table would fold it further.

## RESUME-1: A resume keeps the run's memory, cube and time-limit options · done 2026-11-14 (PR #11)
Found in the b03 ESP pass (2026-11-13/14). The controller resumed the small part with a bare `build --resume`. That ran
at the settings' 4 GB per Psi4 job (the run was started with `--qm-memory 6`), so the lane plan gave 5 × 2 instead
of 3 × 4, and 14.5 GB of cubes were kept (`--no-keep-cubes` was lost). Of the 54 failures, 29 came before the resume
(the largest molecules run first) and 24 + 1 after it: the 1,800 s limit, more than the resume, caused them.
Done in the branch:
- `jobs.RUN_OPTION_FIELDS` (`qm_memory_gb`, `qm_keep_cubes`, `molecule_timeout_s`), `stored_run_options`,
  `run_options_note`.
- The CLI resume, `stored_config` (Build > Resume run folder, a new phase) and the note line.
- Tests: `tests/test_cli.py::test_resume_keeps_the_runs_options`,
  `tests/test_jobs.py::test_stored_config_keeps_the_run_options_and_old_runs_take_the_settings`.
Follow-ups:
- Done (RESUME-2, below): store the `--lanes` spec with the run.
- `--priority` and `--free-threads` stay per machine on purpose.

## RESUME-2: A resume keeps the run's `--lanes` on the machine that chose it · done 2026-11-16 (PR #15)
RESUME-1's follow-up. Before this, a resume without `--lanes` used the machine's lane setting, whatever the run had been
started with.
Done in the branch:
- `run.lanes` in the job table: `{"spec", "source": "option" | "settings", "machine"}` (`jobs.lanes_record`). The
  column is added to older tables when they are opened for writing.
  - `JobStore.set_lanes` never replaces a chosen spec with a machine's setting.
  - `run_resumable(lanes_spec=...)`, `RunStatus.lanes`.
- `jobs.resume_lanes`: `--lanes` given now wins. Otherwise the run's chosen spec is used on the machine that chose it
  (with a note). Otherwise this machine's setting is used, with a note when the run chose one elsewhere.
- The CLI `build --resume`, `status`, and the GUI's `BuildWorker` (a resume reads the stored spec; a new batch stores
  the machine's setting).
- Tests: `tests/test_jobs.py::test_the_run_stores_its_lanes_and_a_resume_on_that_machine_reuses_a_chosen_spec`,
  `::test_the_gui_resume_takes_the_runs_lanes`, `tests/test_cli.py::test_resume_keeps_the_runs_lanes_on_the_same_machine`.
Not stored: lanes of a grid worker's job (the worker plans its own) and of `grid build`'s local share.

## SCRATCH-1: Scratch cleanup and Psi4 memory · done 2026-11-13 (PR #5)
Brandon (2026-11-13): "The hard drive was nearly filled last night. Can you make it so that the scratch files are
deleted after we extract the information we need?"

What happened: killed lanes left 59 Psi4 job folders in `%TEMP%\QuantaBench`, holding 479 GB of DF integrals.

Done:
- owner records in scratch folders;
- failed jobs keep only their inputs and logs;
- `external.sweep_scratch` after lane kills, at pool close and at run start;
- `quantabench-cli scratch [--clean]`;
- `--qm-memory`, with QM lanes sized by memory and sharing the thread budget;
- the DF-on-disk notice from the driver and in `qm["df"]`.

Follow-ups:
- QM memory per molecule within one run (lanes with different memory, or a size-aware queue) instead of one value per run.
- Why the workstation's native Windows Psi4 looked slower than the Mac's (both ran DiskDF at 4 GB; disk speed or Defender scanning `%TEMP%`?). Measure one molecule on both with enough memory.

## UI-1: App shell with task workspaces · done 2026-11-12 (PR #1)
Done in the PR: the five workspaces (`gui.workspaces`), the Appearance dock, the playback bar (`gui.playback`),
the status line, a first Library (run folders under the output folder, `gui.library_panel`), per-workspace
layouts in QSettings with View > Reset layout, tests (`tests/test_gui_workspaces.py`) and screenshots
(`docs/dev/screenshots/UI-1/`). Left for later items: the Simulate workspace proper (SIM-1), the Library's
project database and search (UI-2), point group in the status bar, a properties inspector, the playback bar
for trajectory frames and molecules. Needs-Brandon: a look on Windows and macOS (HiDPI icons, the dock
layout at his window sizes).
Depends on: none (everything else in the UI plugs into this, so it goes first).

## UI-1b: A dock tab bar left over the view after a workspace switch · not a bug in the app (2026-11-22)
Seen 2026-11-22 (UI-7), on `main` too: after the start-up switch from Calculate to Build, a `QTabBar` of the main
window with the tabs "Pipeline" and "Surfaces" stayed visible at the right edge of the 3D view, and more stale bars
appeared after a restored arrangement (a "Model Kit | Appearance" bar in Calculate).
- **Only in scripted runs.** The bars showed in scripts that pump `processEvents()` without delivering
  `DeferredDelete` (the UI-7 smoke script did). Qt retires a tab group's old bar with `deleteLater`, and a real event
  loop (`app.exec()`, checked 2026-11-22 through Build, Calculate, Analyze, Build, Library, Calculate, Build) shows
  none. The workspace tests' `_wait` delivers deferred deletes and already checks for stale bars. The smoke script now
  does the same.
- **Don't hide them by hand.** Hiding Qt's tab bars ourselves crashed Qt in 5 of 6 runs
  (`QWidget::ensurePolished` from `QMainWindowLayout::animationFinished`, which shows every bar it counts as in use,
  one of them already deleted). Re-applying the state with `restoreState(saveState())` does not retire them.
- Fixed on the way, in the same branch: `test_gui_declutter.py::test_results_dock_folds_for_one_conformer`, which
  failed under xvfb in the cloud container. It was a real race in `ResultsFolder._record`: on a slow event loop the
  fold recorded the user's resize as its own height, and unfolding then undid the resize.

- Left activity bar switching workspaces: **Build, Calculate, Simulate, Analyze, Library**. Each is a
  page/dock set. Map the existing panels: molecule list + inputs → Build; pipeline stages → Calculate;
  surface builder / LAMMPS export → Simulate (stub page with what exists); conformer table, descriptors
  → Analyze; run folders/jobs → Library (stub).
- One **Appearance** panel (style, labels, color mode, hydrogens, show 2D) replacing the scattered view
  toolbar widgets; keep keyboard shortcuts.
- **Playback bar** under the viewport stepping through conformers now (frames/molecules later): first /
  prev / play / next / last + slider + label.
- **Status bar**: molecule count, current molecule/conformer, CPU threads, GPU name and, when on GPU,
  allocated VRAM (refresh ≤ 1 Hz, off the GUI thread if it costs anything).
- Persist workspace/dock layout per machine (QSettings), with "Reset layout" in View.
- Acceptance: all existing features reachable, existing tests pass, new tests for workspace switching
  and playback stepping, screenshots of each workspace committed in the PR.

## UI-2: Project document model · done 2026-11-13 (PR #9)
Brandon (2026-11-13): "I'd like you to also move onto the other UI-2 as well".
Done in the branch:
- `quantabench/project.py`: the `.qbproj` folder: `project.json` (format, version, name, times, the build settings,
  the table's state, workspace, selected molecule; keys of a newer version are kept), `molecules.jsonl` (light rows
  and inputs), `runs/` and `results/`. Relative paths with "/" inside the project, atomic writes, `ProjectError`
  for a newer version or a damaged file.
- `gui/project_actions.py`: File > New project (Ctrl+N), Open project... (Ctrl+Alt+O), Open recent project, Save
  project (Ctrl+S), Save project as... (Ctrl+Shift+S), Close project. It also handles:
  - the `[*]` title mark and the unsaved-changes question (New, Open, Close, and Quit with a project open);
  - pinned results written to `results/` on save;
  - builds into the project's `runs/` (every build through a run folder);
  - on open, statuses that changed in the job tables since the save, and the Analyze table's values read off the
    GUI thread (`TablePanel.read_tables`);
  - Resume (the newest run folder with unfinished molecules).
- The playback bar's Conformers / Molecules box: it steps (and plays) through the list in its order and filter.
- Tests: `tests/test_project.py` (the format, a moved project, Windows separators, versions; the window: save and
  reopen with results and the table, pinned results, a half-finished project resumed, the question, the playback
  Molecules mode). Screenshots: `docs/dev/screenshots/UI-2/`.
Left for later: Save as copies the run folders (now they stay where they are and are referenced); the Library
workspace listing projects; a project's own settings beyond the build settings (Display units, radii).
Depends on: UI-1.
- A project (`*.qbproj` folder: `project.json` + the existing per-run `jobs.sqlite` + result folders)
  holding many molecules, their inputs, results and the build settings used. New / Open / Save /
  Save As / recent projects. Unsaved-changes prompt.
- Opening a project restores the molecule list and built results (reads `summary.json` +
  `_conformers.sdf`); "Resume" continues unfinished molecules via `jobs.run_resumable`.
- The playback bar can step through molecules as well as conformers.
- Acceptance: round-trip save/open test with built results; resume of a half-finished project;
  Windows-safe paths (no absolute paths stored for files inside the project).

## UI-3: Spreadsheet, plots and formula columns · done 2026-11-12 (PR #2)
Done in the branch (stacked on `feat/app-shell`, UI-1's PR #1): the Table dock (`gui.table_panel`: one row per
molecule of the Molecules dock, row fields, posted fields, summary and descriptor values from results in memory or a
run folder's CSVs and job table read off the GUI thread, column chooser with each column's formula name, numeric
sort, filter, selection synced both ways, Ctrl+C / Ctrl+Shift+C as TSV, CSV and XLSX export), the Plot dock
(`gui.plot_panel`: two columns, colour by a third, fit line with R², click a point to select), formula columns and
the fit helper (`analysis.formula`: `ast` whitelist, NumPy tree walk, `least_squares` with standard errors, n, MAE,
RMSE, R²), the state (column choices, formulas, plot) in the window settings (`analyze/table`), Analyze's new
default (table at the bottom in front of Results/Spectra, plot on the right in front of Surfaces/Appearance;
`workspaces.STATE_VERSION` 2), tests (`tests/test_gui_table.py`) and screenshots (`docs/dev/screenshots/UI-3/`).
Left: move the state into the project document with UI-2 (`TablePanel.state()` / `restore()`); join columns from a
CSV by id (experimental targets that are not posted fields of the input, e.g. `pubchem targets` output); a line plot
and a parity view (fitted vs target with the 1:1 line); column order by drag; per-column number formats; plots of
several y columns. Needs-Brandon: a look on Windows and macOS (dock sizes at his window sizes, Excel paste of the
TSV with his locale's decimal separator).
Depends on: UI-1 (UI-2 nice to have).
- Analyze workspace: sortable/filterable table of molecules × properties (descriptors, energies,
  thermo), column chooser, copy/paste to Excel, CSV/XLSX export; selecting a row selects the molecule.
- Plot panel (pyqtgraph or matplotlib QtAgg): scatter/line of any two columns, color by a third,
  point click → select molecule, linear fit with R².
- **Formula columns**: safe expression evaluator (no `eval` of arbitrary Python; e.g. `asteval` or a
  small AST whitelist) over column names, plus a "fit coefficients" helper that fits parameters
  (scipy least squares) to a target column, e.g. the quantum parachor
  `γ = ((a·α + b·μ + c) / V)^4`. Saved with the project.
- Acceptance: tests for the evaluator (rejects attribute access/imports), fitting recovers known
  coefficients on synthetic data, GUI smoke screenshot.

## Structure input track (UI-4, UI-6, UI-7): plan 2026-11-07
Brandon asked (2026-11-07) for a ChemDraw-like editor, or at least text → 3D, and Spartan-style import
from many formats (his reference: Spartan's Model Kit and its SDF Import Options dialog). What exists
today: the Molecules box takes SMILES, names and CAS (names and CAS through PubChem) and builds 3D in
the pipeline; File > Open reads SDF/MOL, XYZ, PDB, SMILES lists and CSV/XLSX tables; File > Import
calculation output reads cclib outputs and `.spartan` documents; the 2D view (RDKit SVG) and the 3D view
(PyVista/VTK, select and move modes) display and pick but do not edit.
- **Order:** UI-4 first (small, no GUI-shell dependency, most of the day-to-day value), then the UI-6
  spike, then UI-6 and UI-7 in parallel. A full ChemDraw (publication drawing, reactions, text,
  name ↔ structure, NMR prediction) is not the goal: the goal is getting structures into calculations.
- **Facts checked 2026-11-07:** RDKit 2026.09 reads ChemDraw `.cdx` and `.cdxml` and writes CDXML
  (`rdkit.Chem.rdChemDraw`), reads MOL2 and Marvin MRV, and InChI. Ketcher (EPAM, Apache-2.0, v3.18.0,
  Sep 2026) has a standalone mode that runs in a browser with no server. Schrödinger's Sketcher
  (BSD-3-Clause, built on RDKit and Qt 6, release v2026-4 on 2026-10-30) has a WebAssembly build.
  Kekule.js is MIT. Open Babel is GPL-2.0, so it is only ever run as a separate program the user
  installed, never bundled or imported. The embedded editors need QtWebEngine, which is in
  `PySide6-Addons`, not the `PySide6-Essentials` QuantaBench depends on: an optional `[editor]` extra.

## UI-4: Import from many formats, with Spartan-style import options · done 2026-11-22 (formats and options 2026-11-07; paste, drag-and-drop and Copy as: PR #39); the ChemDraw hand checks needs-Brandon
Depends on: none (goes into today's File menu and Molecules box; UI-1 later moves it into Build).
- **Done 2026-11-07 (branch `feat/import-formats`):** the formats, the Open Babel fallback, the Import Options
  dialog with Settings > Import and `Settings.import_`, the text box (InChI, InChIKey), the CLI flags
  (`--keep-coords`, `--filter`, `--label-order`, `--same-structures`, `--import-options`, ...), posted fields as
  molecule-list and `summary.csv` columns, and *keep coordinates* in the pipeline (seeds RDKit's conformer
  search). Code: `chem/formats.py`, `chem/import_options.py`, `gui/import_options.py`; tests:
  `tests/test_import_formats.py`, `tests/test_import_options.py`, `tests/test_gui_import_options.py`.
  Screenshot: `docs/img/import_options_dialog.png`.
- **Paste, drag-and-drop and Copy as · done 2026-11-22 (PR #39):** built on the
  2026-11-07 clipboard work (`feat/clipboard`, merged; bullet below).
  - Paste now goes through File > Open's path: read on a worker thread, then the Import Options (dialog when the
    paste has choices and Settings > Import says to ask; filters, 2D → 3D, posted fields as list columns). Text
    adds XYZ (frames or bare `element x y z` lines, bonds by `rdDetermineBonds`, stereo from 3D), tables with a
    SMILES column (CSV, `;`, or tab-separated cells copied from a spreadsheet; the Pipeline dock's SMILES/ID
    column and SMILES preference apply), and InChI / InChIKeys (already in `parse_text`). Nothing readable → a
    message naming the formats found and what QuantaBench reads.
  - Drops on the window and the molecule list: any number of files through `open_files` (every `read_file`
    format; unknown types get File > Open's message, or Open Babel), outputs through Import calculation output,
    a run folder, a `.qbproj` project, any other folder as the files directly in it.
  - Copy as (Edit menu and the molecule list's right-click menu, `MoleculeListView.menu_hooks`): SMILES as
    entered, canonical SMILES, InChI, InChIKey, MOL/SDF, XYZ (the conformer shown; best conformer of other built
    molecules; input 3D or the preview geometry otherwise), CDXML. SMILES of 14,000 rows copies at once (0.25 s
    with the selection, cloud VM); other formats above 200 molecules run on a worker thread (14,000: canonical
    SMILES 1.8 s, SDF 3.8 s, InChI 4.8 s; the window blocks ~0.2 s).
  - Brandon's answers (2026-11-22): a ChemDraw paste keeps asking until "Don't ask again"; the dialog and the
    paste log line name **Tools > Settings > Import**. **Copy molecules** (Ctrl+Shift+C in the Molecules dock, Edit
    menu, right-click menu): the selected rows as a TSV table (ID, SMILES, Name, the posted fields shown) for
    Excel and back (`application/x-quantabench-molecules` keeps the ID column the id). Ctrl+C stays Qt's cell
    copy; the Analyze table keeps its own Ctrl+Shift+C. Actions are named QActions (`edit.paste`,
    `edit.copy_molecules`, `edit.copy_as.<kind>`) with their default keys in `gui.clipboard.DEFAULT_KEYS`, in
    `win.actions_by_name`, for UI-9's keymap; no `QShortcut`.
  - Tests: `tests/test_gui_clipboard.py`, `tests/test_interchange.py`. Screenshots: `docs/dev/screenshots/UI-4/`.
- **Left:** Needs-Brandon: open a few real
  ChemDraw `.cdx` files (the CDX reader is tested on hand-built files only; RDKit's own Python reader takes
  every file as CDXML). Follow-ups: *keep coordinates* is not used with CREST (it makes its own start
  geometry); posted fields show for molecules opened in this session, not for rows of an opened run folder;
  ORCA `%coords` and Z-matrix blocks and CIF disorder are not read; `.xyz` files (File > Open) do not take stereo
  from the 3D coordinates as pasted XYZ now does; a spreadsheet copy of Copy molecules (text only) posts its ID and
  Name columns as data fields, as File > Open does for a table's columns; XYZ text of a charged structure needs a MOL block or SMILES (bonds are
  assigned for charge 0).
- **Formats** (all through `chem.inputs.read_file`, so the CLI gets them too): SDF/MOL V2000 and V3000,
  MOL2, PDB, XYZ (bonds by `rdDetermineBonds`), SMILES lists, CSV/XLSX, InChI lists (`.inchi`, one per
  line), ChemDraw `.cdx` / `.cdxml` (RDKit), Marvin `.mrv`, CML (small reader, or Open Babel), CIF of
  molecular crystals and Gaussian/ORCA inputs (`.gjf`, `.com`, `.inp`, through ASE, already a dependency;
  molecules split by connectivity). The cclib outputs and `.spartan` reader stay under Import calculation
  output, but File > Open should accept them too.
- **Open Babel fallback:** when `obabel` is on PATH (or set in Settings > Engines), any other format it
  reads is converted to SDF in a temporary file first. Report which reader was used.
- **Import Options dialog** (shown when a file has choices; "Don't ask again" stores the choices in a new
  `Settings.import_` section, editable in Settings):
  - Fixup: *Convert 2D structures to 3D* (all z = 0, or a 2D flag in the MOL header → embed);
    *Grow hydrogens* (add explicit H with coordinates); *Keep the file's 3D coordinates* as the first
    conformer instead of re-embedding.
  - Additional data: *Post SD / table fields to the molecule table* as columns (numbers parsed, units
    kept in the header); choose the ID and name fields.
  - Filters: remove water, remove HCl / HBr / small inorganic fragments, strip counter-ions (today's salt
    stripping, now visible), keep the largest fragment; each removal reported per molecule.
  - Labeling: atoms in read order (default, matches the file) or in a standard order (RDKit canonical
    ranks), so atom numbers line up with another program's when needed.
  - Several structures of one constitution in a file: separate molecules, or conformers of one molecule
    (Spartan's documents work this way).
- **Text box:** also accept InChI (`InChI=1S/...`, parsed locally) and InChIKey (PubChem).
- **Clipboard and drag-and-drop:** · done 2026-11-07 (`chem.interchange`, `gui.clipboard`), needs a hand
  check. Edit > Paste (Ctrl+V) reads, in order: ChemDraw CDX (Windows "ChemDraw Interchange Format", which
  Qt names `application/x-qt-windows-mime;value="ChemDraw Interchange Format"`; macOS
  `com.cambridgesoft.chemdraw.cdx`, read straight from NSPasteboard because Qt hides unknown pasteboard
  types; `chemical/x-cdx`), CDXML (`chemical/x-cdxml`, `com.cambridgesoft.chemdraw.cdxml`, a "CDXML"
  format), MDL molfile (`chemical/x-mdl-molfile` / `-sdfile`, Windows "MDLCT"), file URLs, text (MOL/SD,
  CDXML, MRV, SMILES, names, CAS; InChI once `parse_text` takes it). Names are compared ignoring case; the
  log names the format used, and on macOS the pasteboard types are logged. RDKit 2026.09 cannot read CDX
  bytes from Python, so `cdx_to_cdxml` translates CDX for its CDXML reader (checked on ChemDraw-written
  test files from RDKit; the fixtures here are written by hand). Edit > Copy as SMILES / MOL / CDXML goes
  the other way (text always; also `chemical/x-mdl-molfile`, Windows "MDLCT", `chemical/x-cdxml`). Drops:
  files open (File > Open path, outputs through Import calculation output, a folder as a run folder), text
  is parsed.
  - **Needs Brandon (hand check, Windows and macOS):** in ChemDraw draw PFOA, K-PFOS (salt) and GenX (one
    stereocenter), plus a label such as CF3 or CO2H; Ctrl+C; in QuantaBench click the molecule list and
    press Ctrl+V. Check the SMILES and stereo, and read the log line ("Paste: N molecule(s) from ..."). On
    the Mac the log also lists the pasteboard types: send them if the paste fails. Then Edit > Copy as
    MOL / CDXML / SMILES and paste into ChemDraw (Ctrl+V, or Edit > Paste Special > MOL Text / CDXML Text /
    SMILES). Also drag a `.sdf` file and a ChemDraw selection onto the window.
  - Not done: writing binary CDX for the clipboard (so a plain Ctrl+V in ChemDraw gets ChemDraw's own
    format), and macOS drags from ChemDraw that carry only the CDX pasteboard type (Qt hides it).
- Acceptance: one small fixture per format (made by RDKit or written by hand, never from Brandon's data)
  round-trips to the same canonical SMILES; the options each have a test (2D → 3D gives non-zero z,
  filters drop water and HCl, SD fields become columns, standard vs read order); clipboard parsing
  tested on recorded CDX/CDXML bytes; screenshot of the dialog. Mac and Windows clipboard checked by
  hand (needs-Brandon for the ChemDraw copy, since only he has ChemDraw).

## UI-6: 2D sketcher (embedded open-source editor) · done on Linux; Windows/macOS check needs-Brandon
Depends on: UI-4 for the MOL/CDXML plumbing; the spike can start any time.
- **Choice (Brandon, 2026-11-07): Schrödinger's Sketcher**, so no Ketcher spike. WebAssembly build of
  release `v2026-4` (BSD-3-Clause, built on RDKit and Qt 6), in a `QWebEngineView`.
- **Done (branch `feat/sketcher`, 2026-11-07):**
  - Files: `sketcher_assets.py` downloads `sketcher-2026-4-wasm.zip` (17.5 MB) on first use into the programs
    folder (`.../QuantaBench/programs/schrodinger-sketcher-2026-4-wasm/`), checks the pinned sha256, unpacks
    it and writes Schrödinger's licence next to it (copy in `src/quantabench/licenses/`). Offline: the error
    gives the URL and `quantabench-cli sketcher --install --from-zip FILE`. Overrides for a self-built
    version: `QUANTABENCH_SKETCHER_DIR`, or `quantabench-cli sketcher --use DIR` (this machine only).
  - Serving (`gui/sketcher_web.py`, `gui/sketcher_view.py`): a custom scheme `qb-sketcher://app/`
    registered before the QApplication (`gui/app.py`), not a local HTTP server. It needs the
    `FetchApiAllowed` flag (Emscripten fetches the wasm). No COOP/COEP: the build has no threads.
    `.wasm` goes out as `application/wasm`. The view uses Qt Quick's software renderer: with Qt's
    default GPU composition the web view and VTK's OpenGL 3D view spoiled each other under Linux/Mesa
    (black sketcher, clipped 3D view); `QUANTABENCH_SKETCHER_GPU=1` turns it back on to try.
    PySide6 6.12 returns JavaScript objects from `runJavaScript` as `''`, so the scripts answer in JSON.
  - Dock (`gui/sketcher_dock.py`, Build > Sketch a molecule..., View > Sketch): New, Edit selected (the
    input as MOL V3000 with 2D coordinates), Add to list, Replace selected (keeps id, name and place), and
    Insert fragment (CF3, (CF2)n, COOH, COO-, SO3H, SO3-, SO2NH2, CH2CH2, ether O, phosphate; added next to
    the drawing, joined by drawing a bond). The hand-off (`chem/sketch.py`) reads the MOL V3000 export
    with RDKit and reports valence, kekulization and query-atom problems in words before anything is
    added. Without Qt WebEngine the dock says `pip install "quantabench[editor]"`.
  - Tests: `tests/test_sketcher_assets.py`, `tests/test_sketch.py`, `tests/test_gui_sketcher.py`; with
    `QB_TEST_SKETCHER=1` the last one drives the real sketcher (PFOA, PFOS, GenX and 6:2 FTS round trip
    to the same canonical SMILES, an error message, a fragment, Edit selected, Add to list). It passed under
    xvfb on Linux (sketcher ready in about 3 s).
- **Left:**
  - Brandon: open the dock on Windows (the workstation, AMD) and the MacBook, with `pip install -e ".[editor]"` and
    `quantabench-cli sketcher --install`; check drawing, the 3D view next to it, and screenshots. Check
    whether `QUANTABENCH_SKETCHER_GPU=1` draws correctly there (faster, if it does).
  - Keep the coordinates of unchanged atoms on Replace selected (RDKit `coordMap` embedding), with UI-7's
    shared edit model.
  - Fragments joined at the selected atom, not added as a separate piece (needs the sketcher's selection,
    which its JavaScript API does not expose). Unify the list with `chem/fragments.py` (UI-7).
  - Copy as / paste from the sketcher's other formats (CDXML, MRV) once UI-4's clipboard plumbing is in.
  - The installers could run `quantabench-cli sketcher --install` with `--with-engines`.
- **Original spike plan (not needed after the choice):** load Ketcher (standalone) and Schrödinger's
  Sketcher (WASM) in a `QWebEngineView` dock and compare: MOL V3000 round trip through RDKit (charges,
  stereo, isotopes, explicit H), PFAS drawing speed (long CF2 chains, sulfonates), templates (custom PFAS
  fragments), start-up time, download size, offline use, Windows / macOS / Linux. Fallback if neither
  works: our own editor on the RDKit 2D view (QGraphicsScene: change element, add/delete atom, bond order
  cycle, charge ±, clean 2D).
- **Integration:** a Sketch dock in Build. "New" opens a blank canvas; "Edit" loads the selected
  molecule. *Add to list* and *Replace selected* hand a MOL V3000 block to `chem.inputs`, which builds 3D
  as usual; the 3D view updates, keeping the coordinates of unchanged atoms where it can (RDKit
  `coordMap` embedding). Structure problems (valence, unknown atoms) are reported before the hand-off.
- **PFAS fragment templates:** CF3, (CF2)n chain builder, ether O, carboxylic acid / carboxylate,
  sulfonic acid / sulfonate, sulfonamide, fluorotelomer CH2CH2 linker, phosphate, common rings.
- **Packaging:** the editor's files are downloaded on first use into the programs folder, pinned by
  sha256 (like the CREST and tblite builds), with their licence and NOTICE files; nothing large goes in
  the repository. `pip install quantabench[editor]` adds Qt WebEngine (the `PySide6` package: its WebEngine
  is in PySide6-Addons up to 6.11 and in PySide6-WebEngine from 6.12); without it the dock says what to
  install and everything else still works.
- Acceptance: tests that drive the editor through its JavaScript API (draw PFOA, PFOS, GenX and 6:2 FTS
  from SMILES and templates; the hand-off matches canonical SMILES); works offline; screenshots on
  Windows and macOS.

## UI-7: 3D model kit (a builder in the 3D view) · core done 2026-11-07; build mode done 2026-11-22 (PR #44)
Depends on: none to start (the 3D view exists); UI-1 places it in Build.
- **Done (core, branch `feat/model-kit-core`):** `chem/edit.py` (the edit model, commands, `History`) and
  `chem/fragments.py` (the fragment library). Every operation below is a plain function with tests;
  PFOA, PFOS, GenX and 6:2 FTS build with kit operations and match MMFF94 within 0.03 Å.
- **Done in PR #44 (merged 2026-11-22):** the GUI build mode, as `docs/dev/MODEL_KIT_GUI.md` now describes it.
  - **Build mode and undo.**
    - Build mode is in `gui/viewer3d.py` (`set_stubs`, `buildClicked`; a stub and an atom under the cursor: the
      nearer wins), with the dock and controller in `gui/model_kit.py`.
    - Edit > Undo / Redo: `UndoAdaptor` puts each `chem.edit.Command` on a `QUndoStack`.
    - The dock is in the Build workspace (`workspaces.STATE_VERSION` 4).
  - **QuantaBench's own design** (Brandon, 2026-11-22: not too close to another program, for IP reasons):
    - element first: common elements, plus a compact periodic table in *Inorganic and other elements*;
    - then a geometry, drawn as schematics and named by shape;
    - then *Charge* and *Bond to it*;
    - or a fragment, from Functional groups, Ring systems, Small substituents or PFAS pieces (n box for (CF2)n
      and CnF2n+1), or a SMILES or InChI.
  - **Metals** are coordination centres: terminal, linear, trigonal, tetrahedral, square planar, trigonal
    bipyramidal or octahedral. Minimize and the relax use UFF, and the dock says so.
    - UFF types the metal by its geometry, with a note when it has no type for that geometry.
    - Trans ligands are held at 179-180°, since UFF's general angle term folded square-planar centres.
  - **Edit tools:**
    - Delete (atoms or the whole piece), bond order cycle, charge ±, make and break a bond.
    - A value box that sets the selected distance / angle / dihedral.
    - Add H, Minimize (Freeze selected), Relax after each edit.
    - A Move-mode drag is one undoable step (`set_positions`).
  - **Hand-off:** Add to list / Replace <id> send the structure with its 3D coordinates.
  - **Named actions:** `view.mode_*`, `edit.undo`, `edit.redo` and `build.model_kit` take their default keys from
    `gui/action_ids.py` (for UI-9's rebinding page;
    UI-9 moved them into `gui/keymap.py`).
  - **Tests:** `tests/test_gui_model_kit.py`, `tests/test_edit.py`. Smoke script: `scripts/model_kit_smoke.py`.
    Screenshots: `docs/dev/screenshots/UI-7/`.
- **Left:**
  - the Clipboard button (UI-4's parser);
  - peptide and nucleotide builders;
  - sharing the fragment list with the UI-6 sketcher;
  - dragging a dihedral in the view (today: type the value);
  - a hover highlight on stubs (needs a mouse-move observer outside a gesture);
  - a Delete key in the 3D view;
  - dative bonds to metals (today: formal charges, cisplatin as Pt2- with two N+).
  - Needs-Brandon: the hand checks on Windows and macOS listed in PR #44.
- Acceptance (met in PR #44):
  - PFOA built through the Build-mode handlers matches canonical SMILES;
  - bond lengths are within 0.05 Å of MMFF after Minimize;
  - undo/redo round-trips;
  - screenshots.

## ADV-1: Model advisor, a review of the molecules before a run · done 2026-11-09 (branch `feat/advisor`); follow-ups ready
Brandon (2026-11-09): "Maybe as part of the job submission process, there can also be a review checking what types
of atoms and groups are present in the molecules about to be submitted, and which makes recommendations of which
models to choose from. That's another reason I found Spartan often difficult to use. I didn't know how to choose
models or what they were intended to correct."
- Done:
  - `chem/advisor.py`: `review(inputs, cfg) -> Review`.
    - The profile, each count with its first 25 molecule ids: elements; charge class at the run's pH; net charges;
      open shells; PFAS by the OECD 2021 definition and the perfluoroalkyl chain length; 16 functional groups by
      SMARTS; pure hydrocarbons; heavy atoms and rotatable bonds; macrocycles; undefined stereo; fragments and what
      the run removes; isotopes; metals and unusual elements.
    - Findings (`level`, `topic`, ids, message, `changes` as BuildConfig fields, why, guide entries, evidence), each
      tied to the DFT conformer test, RANK-1, RANK-1b or a method's documentation. `rank_verdict` is the measured
      ranking table by method family, molecule class and phase.
    - Three presets (Fast screen, Recommended, Careful), each a valid BuildConfig with a rationale and a cost
      estimate. They never use a method outside a molecule's elements, charge or spin.
    - Speed: 14,000 molecules (median 34 heavy atoms) in about 7 s cold on a 2-vCPU cloud VM, 0.3 s warm. The
      fast path skips RDKit's normalization for neutral single-fragment records and gives the same species. The
      protonation rules' SMARTS are compiled once, and their distance matrix is built only near an N+.
  - `method_guide.py`:
    - `COVERAGE`: element, charge and spin coverage of every method, basis set and CREST level, with its source
      and how it was checked. MMFF94 was checked with RDKit, tblite's Z ≤ 86 by running it, and AIMNet2 and MOPAC
      against the engines.
    - New entries g-xTB, r2SCAN-3c and the -3c composites, BSSE and gCP, conformer ranking, protonation (54
      entries).
    - `corrects` / `use_for` / `avoid_for` on 35 entries.
    - The coverage table in docs/METHODS.md.
  - CLI: `quantabench-cli review` (build's inputs and options, `--phase gas|water`, `--json`). `build` and
    `grid build` print a short review header; `--no-review` skips it.
  - GUI: `gui/review_panel.py`: the Review window before a run (Run anyway / Cancel run) and on demand (Review...,
    F6), with the profile (click-through to the molecules), findings with icons, Apply, Explain and the presets.
    `MainWindow.request_run` is the Run buttons' entry; `run_build` never asks.
  - User guide: docs/CHOOSING_METHODS.md.
- Open:
  - Done 2026-11-11 (RANK-2): `rank_method` in the rules and the presets. The ranking rules judge the level that ranks
    each molecule (`advisor.rank_level`); in water the rank step (g-xTB + GFN1-xTB CPCM) replaces the DFT re-rank as
    the recommendation, in the gas phase AIMNet2 single points replace switching the refinement method; every preset
    sets `--rank auto`, and Careful checks the rank step's lowest 8 with DFT. Where no rank engine is installed the
    old DFT re-rank stays the recommendation.
  - r2SCAN-3c in the QM stage. Psi4 runs -3c methods with an empty basis (`energy('r2scan3c/')`); the stage takes
    'functional/basis'. Then the Careful preset uses it, the level RANK-1b recommends for DFT checks.
  - UI-5's job dialog: the review as its last page before Submit.
  - Cost: fit the refinement and QM stages from the run telemetry too (today only CREST has a fitted model; the
    rest is anchored on measured PFAS timings and scaled by size). Detect a GPU for the AIMNet2 estimate.
  - Measured rankings for transition-metal and main-group-element compounds: the review checks their coverage only.
  - Process-parallel profiling for very large lists (only needed if lists grow well past 14,000).

## UI-5b: Run on a worker from the job dialog · done 2026-11-16 (PR #18)
Brandon (2026-11-16): "Do the backlog items." UI-5's first follow-up, and the "Run on" part of DIST-3.
Done in the branch:
- `dist/remote_job.py`:
  - `RemoteJob` (one thread per job): submit as one share (`client.job_body`), follow `GET /v1/jobs/<id>`,
    cancel, then the run folder (`client.final_tables` of the synced copy, else `download_archive` into
    `from_workers/<worker>/`);
  - `choose_machine` ("auto": `client.resolve_weights` "auto" per waiting job);
  - `worker_choices` (reachable, same version), `label_for`.
- `gui/job_queue.py`: a job with `run_on` other than "local" goes to `make_follower` at once and never waits in the
  local queue; `_relay` brings the thread's updates to the GUI thread; `remote_rows` / `remote_marked` for the
  Molecules list; `stop_remote` when the window closes; "auto" that picks this computer becomes a local job.
- `gui/job_monitor.py`: the Machine column, Cancel for jobs on workers, `make_follower`, `apply_remote_rows`; a
  usage line that counts the jobs on workers.
- `gui/job_dialog.py`: Run on with Auto and the workers, a threaded `client.discover` that enables the reachable ones;
  threads, priority and GPU greyed out for a worker. `chem/recipes.py`: `JobSpec` takes a worker or "auto".
- Tests: `tests/test_gui_run_on.py` (localhost workers: synced and archive results, cancel, an unreachable worker,
  auto). Screenshots: `docs/dev/screenshots/UI-5b/`.
Follow-ups (ready):
- Split one job over several machines from the dialog (a grid build with its shares in the Jobs dock), with work
  sharing and DIST-7's moves while the window follows it.
- Follow a worker job again after the window was closed and reopened (the job's id and worker are not saved yet; its
  run folder can be opened by hand).
- The worker's lanes for the job (today the worker's own setting).

## UI-5: Job dialog (level of theory × task × resources) and job monitor · done 2026-11-16 (PR #14)
Depends on: UI-1.
Done in the branch (Brandon, 2026-11-15: "merge #12, then start UI-5 as the next UI piece"):
- `chem/recipes.py` (UI-agnostic):
  - `Task` and `TASKS`: conformer distribution, optimize, single point, frequencies; scan listed, not available;
  - `Recipe`, `BUILTIN` (Screen, Standard, Careful), the "gfn2" alias, `levels()` by family;
  - user recipes in `Settings.recipes` (`save_recipe`, `user_recipes`; bad entries skipped);
  - `JobSpec` (`config`, `problems`, `summary`) and `job_inputs` (charge and multiplicity overrides, a file's
    coordinates for the single-structure tasks).
- `gui/job_dialog.py`: the Job / Level of theory / Resources / Review pages, Save as recipe..., Submit
  (`submit_spec`).
- `gui/job_queue.py`: `Job`, `JobQueue`.
  - Every build is a job: `MainWindow.run_build`, `resume_run` and the dialog call `submit_job`.
  - The queue starts a job through `_start_job` and follows the worker's signals (`attach`).
  - `_on_finished` / `_on_failed` end the job and start the next.
- `gui/job_monitor.py`: the Jobs dock (Calculate, next to Results; workspace state version 3), Build > New job...
  (Ctrl+J), and the New job... button.
- Tests: `tests/test_recipes.py`, `tests/test_gui_jobs.py`. Screenshots: `docs/dev/screenshots/UI-5/`.
Follow-ups (ready):
- Done (UI-5b, below): Run on a worker (DIST-3), and "auto".
- Scan: constrained optimizations in the refinement (a bond, angle or dihedral), then the task.
- Single point on the file's geometry unchanged: today the structure is MMFF94s-relaxed first.
- Parallel lanes per job in Resources (today: Settings > Resources > Parallel lanes).
- The job monitor's MON-1 extras: per-job markers on the sparklines, the run's own CPU share, a throttling banner.
- Run all / Run selected while a build runs: queue it instead of the buttons being disabled.
- Recipes with more than one level: a refinement chain (MMFF → GFN2 → AIMNet2 as separate stages).

- Calculate workspace: one dialog to submit selected molecules. **Level of theory** grouped by family
  (force field / tight binding / ML potential / DFT (disabled until available)), each with charge,
  multiplicity, solvent (where supported); **task** (single point, optimize, conformer distribution,
  frequencies + thermo, scan (stub)); **resources** (threads, GPU on/off/device, memory cap; leave room
  for "Run on: machine", DIST-3).
- **Recipes**: named multi-level protocols saved in settings (e.g. "Screen: MMFF conformers → GFN2 →
  AIMNet2"), mapped onto `BuildConfig`. Ship 3 sensible presets.
- **Job monitor** dock: queued/running/done jobs, per-job progress and log, cancel, open output folder,
  CPU threads and GPU memory in use. The live machine metrics exist since MON-1 (the machine monitor strip in the
  Pipeline dock, `sensors.Monitor`): move or mirror them into this dock.
- Acceptance: tests that each preset produces the right `BuildConfig`; queue runs jobs in order with
  cancellation; screenshot.

## RES-1: MD front-end survey and Simulate workspace design · done 2026-11-22 (PR #38; the design approved 2026-11-23, SIM-1)
Depends on: none (research only; can run any night).
- 2026-11-22: `docs/SIMULATE_DESIGN.md`: the survey of 9 tools plus OpenFF Interchange/NAGL and RadonPy (a table over
  the six aspects, what to borrow and avoid), the workspace flow as text mockups, the data model (System,
  Parameterization, Protocol/Stage, Run/Segment, Telemetry, Trajectory, Analysis) and how it fits UI-2, UI-5 and
  the workers, engines with GPU support on AMD, Apple and NVIDIA, the force-field routes, protocol templates,
  monitoring and analysis, v1/v2/v3, risks and 12 open questions. Grounded in the MD pilots' lessons.
- 2026-11-22, Brandon's answers added to the doc (marked "(Brandon, 2026-11-22)"):
  - v1 stays on this computer; splitting across machines (replicas, hand-offs through data files, GPU + CPU in one
    machine) is v2, gated on a consistency test with pilot A (§6).
  - A COMSOL-like parameterization builder: a force-field node and a resolution per component, global physics nodes
    (the LJ cutoff or "screening length", long-range dispersion with the automatic tail, electrostatics),
    compatibility checks, benchmark-backed defaults (§9.1).
  - LigParGen is allowed.
  - σ by default: 16 Å + tail on the GPU; the C6F14 target stays Freire 2006 with no offsets.
  - A resource-aware scheduler (§7, SCHED-3).
  - Where MD runs live is still open; the facts and a recommendation are in §5.
- Survey how LAMMPS-GUI, VMD + QwikMD, CHARMM-GUI, OpenMM-Setup, Materials Studio Forcite/Amorphous
  Cell, MAPS, SAMSON, Packmol/moltemplate and OVITO handle: system building, force-field assignment,
  protocol setup, run control, live monitoring, trajectory analysis.
- Deliver `docs/SIMULATE_DESIGN.md`: proposed Simulate workspace flow, data model (System, ForceField,
  Protocol, Run), engines (OpenMM, LAMMPS), what to build in which order, open questions for Brandon.
  No code. Cite sources.

## SIM-1: Simulate workspace v1 · PR 1 done 2026-11-23 (PR #55); PR 2 in-PR 2026-12-05 (branch `feat/sim-1-pr2`)
Brandon (2026-11-23): "Yes you can start building out the simulate workspace. For the MD, I would like to eventually
have some default geometries and common set ups." Design: `docs/SIMULATE_DESIGN.md` (approved; §12 the two PRs, §15
the setups he asked for). Docs: docs/ENGINES.md, "MD runs as jobs".
- **PR 1, MD runs as jobs (done 2026-11-23):**
  - `md.sim`: `run.json` (System, Parameterization, Protocol of parts and stages, Run, Segment), restart-header and
    data-file steps, output cuts, merge by step.
  - `md.supervisor`: one LAMMPS process per segment at the run priority, `progress.json` (part, stage, step, ns,
    ns/day, ETA, alerts), pause through a STOP file (`fix halt` every `pause_every` steps, on output-block
    boundaries; a pause writes a binary and a data checkpoint), stop now, resume from the furthest checkpoint this
    machine and build may read, a lock per folder, `start_detached`. `md.telemetry`: the live log reader.
  - `quantabench-cli md run/status/pause/resume`; folders written before SIM-1 run too.
  - The liquid slab's inputs: STOP lines, `run ... upto` stage ends, restart files every 100 ps (was 1 ns),
    `run.json`, and the segment inputs (`md.liquid.resume_input`). The rigid pull: STOP lines and `run.json` (a
    "rerun" part). `md surface-tension` merges by step and lists each segment's speed.
  - GUI: kind-"md" jobs in the job queue (the supervisor as its own process, beside builds, one MD job at a time
    here), ns / ns/day / ETA in the Jobs dock, Pause and Resume, Simulate > Run MD folder..., the Jobs dock in the
    Simulate workspace.
  - Tests: `tests/test_md_sim.py`, `tests/test_md_supervisor.py` (a 540-atom hexane slab with `lmp`: pause and
    resume give one series with the same energy at the join; a stopped segment resumes from its restart file; a moved
    run from the data file; `QB_TEST_MD_GPU=1` for CPU then GPU), `tests/test_gui_md_jobs.py`, a job test in
    `tests/test_lammps.py`.
  - Not changed: the liquid slab's default dispersion (MD-LR's recommendation decides it, #52).
- **PR 2, the Simulate panel (in-PR 2026-12-05):** `gui.simulate_panel` (the stepper: System, Force field,
  Protocol, Engine, Review and write, Runs; the surface kind opens the Surface builder) over `md.simulate` (no Qt:
  `SlabChoices` with `md liquid-slab`'s defaults, typing, `apply_long_range` shared with the CLI, `review` with the
  SIM-3 pre-flight findings, `fix_for` for Apply, `write`, `find_runs`, `attachable`, `thermo_series`), and
  `md.liquid.at_timestep` (step intervals kept in fs; used by SIM-2's 2 fs option). Re-attach: the window follows
  the runs a supervisor on this computer runs (`simulate_panel.install`). Tests: `tests/test_md_simulate.py`,
  `tests/test_gui_simulate_panel.py`. Docs: ENGINES.md "The Simulate panel", User guide ch. 20.
  - Left for later: frames on the playback bar and Open in OVITO for a run; Add to table (σ_md); the minimize, NVT
    and NPT templates on their own (they need a bulk-only folder: SIM-2's bulk liquid); several components; the
    panel's choices remembered between sessions.
- **Next:**
  - Learned rates: each finished segment's ns/day into the machine's record next to the MD benchmark (design §5).
  - `STOP` and `supervisor.lock` in the SyncThing folder's `.stglobalignore` (needs-Brandon: his folder).
  - Done 2026-11-23: the CPU-then-GPU segment test passed on the workstation's RX 9060 XT
    (`QB_TEST_MD_GPU=1 pytest tests/test_md_supervisor.py -k gpu`).

## SIM-2: Setup templates (default geometries and common setups) · PR 1 done 2026-12-05 (branch `feat/sim-2-templates`); PR 2, the bulk liquid, in-PR 2026-12-24 (branch `feat/bulk-liquid`); the other geometries planned
Brandon (2026-11-23): "For the MD, I would like to eventually have some default geometries and common set ups." Design:
`docs/SIMULATE_DESIGN.md` §15.1 (inputs, defaults, stages and what each measures).
- Templates, each writing a SIM-1 run folder (`run.json`, inputs with the STOP lines, README with every source):
  - liquid slab (surface tension): built;
  - bulk liquid: density and ΔHvap (the bulk stages plus a gas-phase molecule), optional α_P and κ_T;
  - solvation box: a solute in water (TIP3P + Joung-Cheatham ions) or another solvent, counter-ions;
  - rigid pull or adsorption on a surface: the rigid pull is built; repeated and flexible pulls (Colvars) in v2;
  - polymer melt: chains packed at low density, compressed and annealed; density, Tg, Rg, CED;
  - liquid-liquid interface: two liquids, z-only NPT at fixed area; interfacial tension, profiles.
- CLI first (`md bulk`, `md solvate`, ... or `md setup --template NAME`), then the panel's template list (PR 2).
- Acceptance per template: a folder that runs under `md run` in the cloud (tiny smoke run) and its analysis; the
  bulk liquid against the measured density and ΔHvap of hexane and C6F14 and the force field's published values.
- **PR 1 (in-PR 2026-12-05):** `md.templates` (`SetupTemplate`, `TEMPLATES`, `applies`, `apply`, `describe`, the
  box-size and 2 fs help); ready: `liquid-slab` (the CLI's defaults), `liquid-slab-validated` (OPLS-AA/PF, OpenMM
  LJ-PME 12 Å, lattice, 1 + 2 + 10 ns), `liquid-slab-2fs` (the same at 2 fs, refused for molecules with hydrogen;
  `md.liquid.at_timestep` halves the step-counted intervals), `liquid-slab-reference` (LAMMPS pppm/disp, CPU),
  `rigid-pull` (the Surface builder); planned and listed: bulk liquid, solvation box, polymer melt, liquid-liquid.
  CLI `md templates [NAME] [--json]`, `md setup --template NAME --smiles ... [-o] [--check] [--force]`; the panel's
  Protocol step lists them (planned ones disabled) and offers 2 fs. No default changed (Brandon has not decided the
  box size or 2 fs for production; the help texts describe both trade-offs). Tests: `tests/test_md_templates.py`,
  `tests/test_gui_simulate_panel.py`.
- **PR 2 (in-PR 2026-12-24, branch `feat/bulk-liquid`, on `feat/ff-overrides`):** the bulk liquid: `md.bulk` (the bulk
  stages in a cube and a gas part of copies that do not interact, on both engines), `md.bulk_analysis` (density, ΔHvap,
  cohesive energy density, solubility parameter, αP, κT), `md bulk-liquid` / `md bulk-properties`, the panel's third
  kind and the template. Tests: `tests/test_md_bulk.py`. Its validation runs (hexane, C6F14 against FF-2's gate) wait for the GPU.
  - **Left:** those validation runs; ΔHvap's corrections as an option; the solvation box (MD-WATER-1, item 5), the polymer melt (a polymer builder); the smoke runs under `md run` per template; SIM-3's checks for those
    geometries (counter-ions, water models with their ion sets, the z-only barostat).
- **PR 3 (in-PR 2026-12-24, branch `feat/liquid-liquid`):** water beside another liquid (`md water-slab --oil`,
  template `water-liquid`, a kind in the panel): the z-only barostat (`openmm_run.Engine`, `z_only`), the interfacial tension from
  the test area, profiles and densities of both liquids; `measured --property interfacial_tension_water` and `--refs measured`.
  - **Left:** hexane and perfluorohexane against 50.0 and 55.1 mN/m on a GPU; two liquids that are both not water; the write-up.

## SIM-4: What a run has measured so far, live · in-PR 2026-12-24 (branch `feat/live-results`)
- `md.live.Reader`: σ in 0.25-ns blocks (OpenMM's `sigma_kb.txt` or LAMMPS' `pressure_tensor.txt`), the running mean and
  its standard error after the settling time, the measured value; the bulk NPT's density; a pull's force and work. New
  lines only; a file cut back by a resume is read again. `gui.simulate_panel`: the Runs step's plot, which starts with
  what the run is for. Checked on a finished 12-ns slab: the running mean ends at `md surface-tension`'s σ to 0.01 mN/m.
- Left for later: the same numbers in the Jobs dock's row and in the campaigns' table; frames on the playback bar.

## SIM-5: Viscosity and self-diffusion of a liquid · in-PR 2026-12-24 (branch `feat/liquid-transport`)
Brandon (2026-12-23): "more computational recipes to calculate different properties"; build 1 of the review of 2026-12-24.
`md.transport`, `md.transport_analysis`, `openmm_engine.flow_integrator`, `md transport` / `md transport-properties`, the
panel's fourth kind and the `liquid-transport` template, the live plot, the write-up, the Methods guide's `md-transport`;
`tests/test_md_transport.py`. Checked on the Lennard-Jones liquid at its triple point against Green-Kubo, on both engines
(docs/ENGINES.md).
- **Left:** hexane and perfluorohexane on a GPU against their measured viscosities and self-diffusion coefficients; the
  dependence on the box's length (one run at twice the length); campaigns of such runs; temperatures other than one per
  folder (an Arrhenius line).

## PAUSE-1: One pause for a computer, one for every computer · in-PR 2026-12-29
Brandon, 2026-12-29, asked whether one pause per computer should hold all its work: "Please code and write this up. Maybe a per machine pause and global pause".
`dist.pause` (two kinds of synced files), read by the worker, `md.run_queue`, `campaign.Agent`, `control.pause_gate` and `gui.computer_pause` as a second layer
above their own pauses, which keep their files and meaning; `machines pause|resume [NAME|--all]`, `machines paused`; Pause in the Machines dock, Tools > Pause
work, the status bar's button. docs/WORKERS.md has what happens to running work and to a computer that cannot be reached.
- **Left:** a pause that ends by itself (`machines pause --until 18:00`); the time window for campaigns and for all of a computer's work; `md run` and `build`
  typed in a terminal are not held.

## RUN-QUEUE-2: The run queue keeps to the clock · in-PR 2026-12-25
Brandon, 2026-12-25: "Did we build a job scheduler on QuantaBench? One that lets us pause when a machine/worker is running jobs and when it starts up again?" The
worker had it for molecule jobs (DIST-7: a time window per machine, pause and resume); the MD queue had only Pause and Resume by hand.
`run_queue.blocked`, `Hours`, `plan`, `when_done`; `md queue pause --at`, `resume --at`, `hours`; **Times...** in the dock.
- **Left:** `worker pause --at`; campaigns do not keep to the time window; "idle" as a condition (nobody at the keyboard) beside the clock. One switch per
  computer for all its work: PAUSE-1.

## RUN-QUEUE-1: A run queue for MD that goes on when the window is closed · in-PR 2026-12-25
Brandon approved it on 2026-12-24 ("yes you can do all the above items you recommended"). Until now a night of runs needed a hand-written script per set.
`md/run_queue.py`, `cli_md_queue.py`, `gui/run_queue_panel.py`, `tests/test_md_run_queue.py`, `tests/test_gui_run_queue_panel.py`.
- **Left:** the frame rerun in double precision after a single-precision run (`md surface-tension --rerun`) as an option per run; a start on another
  computer through its worker; a watchdog on the temperature like the campaign's (the engine's own guards stop a blow-up); a Write and queue button in
  Simulate's Review step; the assistants' tools (`mcp_tools`); **Run** in Simulate waiting for the queue instead of sharing the GPU.

## MD-REPEATS-1: Compare the repeats of a liquid and flag the ones that are not repeats · in-PR 2026-12-25
Found by hand on 2026-12-25 in a campaign of slab runs: two liquids had repeats that were not repeats. One ether was built twice from
different conformers, and a C-C-C-O torsion never changed state in the whole run, so the two runs differ in density by several times
what the other liquids' repeats do. A ring compound whose SMILES leaves cis and trans open was built as trans twice and as cis once.
The app should catch both without a person looking.
`md.repeats` (`read`, `compare`, `pair_flags`, `pooled_flags`, `Cache`), `quantabench-cli md compare`, `gui.repeats_dialog` (Simulate >
Runs > Compare repeats..., Tools > Compare MD repeats..., the key map's `tools.compare_repeats`), `campaign.repeat_flags` with the
Repeats column of `status.md` and `summary.csv`. The torsions are `md.liquid_structure`'s. Tests: `tests/test_md_repeats.py`.
- **Left:** bulk-liquid, transport and water-slab folders; words for an isomer (cis, trans) beside its SMILES; the Campaigns dock does not
  show the column yet; the assistants' tools (`mcp_tools`) have no entry for it; the torsion states are read from the last structure only,
  not from the frames, so a run without `slab_final.data` gets no torsion flag; a build does not write down the isomer it made yet
  (`md compare` reads `start.isomers` or `isomeric_smiles` from `liquid_setup.json` when a build does).
- **Seen on the way:** pyqtgraph 0.14 ignores `enableAutoSIPrefix(False)` for values under 1, so an axis of densities near 0.6 g/cm³ reads
  "620". The repeats window sets the ranges empty as well; the isotherm, measured-properties and structure windows and the Runs plot
  ("x0.001") still have it.

## MD-STRUCT-1: How a simulated liquid and its surface are built · in-PR 2026-12-24 (branch `feat/liquid-structure`)
Brandon (2026-12-23): "more computational recipes to calculate different properties". `md.liquid_structure`, `md structure`,
`gui.liquid_structure_dialog` (Simulate > Runs > Structure...), the Methods guide's `md-structure`, Find a property; the assistants'
`analyze_md_run` with `structure`. Tests: `tests/test_md_liquid_structure.py`. Its gauche shares agree with the published ones for the
same force fields (docs/ENGINES.md).
- **Left:** bulk boxes (`bulk.dcd`) and water slabs; the X-ray structure factor S(q), which is what scattering measures; the
  intrinsic surface (capillary waves taken out); a table over a whole campaign beside its σ.

## WRITE-UP-1: Methods paragraph, references, table and checklist from run folders · in-PR 2026-12-24 (branch `feat/methods-write-up`)
From the review of 2026-12-24 (build 5): every tool records settings, none writes them up. `md.write_up`,
`quantabench-cli md write-up`, `gui.write_up_dialog` (Simulate > Runs > Write up...), `tests/test_md_write_up.py`. Tried
on the 53 folders of set 2a: 23 liquids, one page of text, 15 references, 0.1 s.
- Only liquid slabs and bulk liquids. **Left:** steered pulls; the QM side (optimizations, conformer searches, descriptors)
  from a project's records; the box correction as an option (a campaign's `summary.csv` has it); a table of changed
  parameters with old and new values for the supporting information; a Word file.

## SIM-3: Pre-flight checks for MD setups · PR 1 built 2026-12-02 (PR #98, branch `feat/sim-3-preflight`); the rest waits for SIM-1 PR 2 and SIM-2
- **Brandon, 2026-12-02 (#98's questions):** a 9-10-step time step is a note; an error after the bulk stops
  the run before the slab (both done, the 2026-12-02 follow-ups). Open: a longer bulk NPT or melt-and-cool by
  default (seven runs' bulk density was still drifting): decide after the C9F20 and box-size runs.
Design: `docs/SIMULATE_DESIGN.md` §15.2. `md.preflight.check(system, parameterization, protocol) -> [Finding(id,
severity, message, fix)]`, run by the writers (refuse on an error, `--force`), by the supervisor between parts (the
after-the-fact checks, into `progress.json`) and by the Simulate panel's review (ADV-1 style). Findings stored in
`run.json`.
- Missing or guessed parameters and the typing of unusual groups; charges and net charge; cutoff against half the box
  (also under NPT); overlaps after packing (and ring spearing for polymers); k-space accuracy and the mesh for slabs
  (MD-LR's rule, and the grid LAMMPS printed read back from the log); time step against constraints; vacuum and slab
  thickness; thermostat and barostat damping; equilibration length and drift (automated equilibration detection);
  error bars from block averages (blocking curve levelled off, replicas).
- With the checks §9.1 lists (combining rule, 1-4 scaling, units, a cutoff without its tail), the engine review
  (styles in the build, GPU switches), disk space and run time against the time window.
- Acceptance: a test per check with a deliberately broken setup; the C6F14 pilots' folders pass.
- **PR 1 (2026-12-02, Brandon picked it 2026-12-01):** `md.preflight` (pure Python but the after-the-fact checks):
  `check(system, parameterization, protocol, ...) -> [Finding(id, severity, message, fix, title, when, values)]`,
  severities error / warning / note / ok, `check_liquid`, `check_smd`, `check_folder`.
  - *Checks:* force-field coverage; guessed parameters (OPLS-AA/PF's TRANSFER, parmchk2's ATTN, generic SMIRKS;
    composed recipes and the automatic switch as notes); charges per molecule and net (the rigid pull: an integral
    charge, a charged cell a warning); symmetry-equivalent charges; rc against half the bulk box (also the skin, the
    box at the guard's 1.25 x density, a molecule's length); overlaps (0.8 Å, 0.75 x the tolerance); MD-LR's
    `check_settings`, the slab correction of a charged `p p f` cell; the time step against the fastest free bond (7 and
    10 steps per period); vacuum, slab thickness, lateral edge; Nosé-Hoover damping, OpenMM's friction and barostat,
    no barostat on the slab, weak coupling; one mixing rule and one 1-4 scaling; real units; the tail (in the bulk,
    never in the slab); disk space for the outputs; the LAMMPS build's packages against the inputs' styles.
  - *After the fact (never stop a run):* the bulk NPT density's halves and the equilibrated start (Chodera 2016);
    a LAMMPS slab's Coulomb and dispersion meshes read back from its log (h·G over 0.47 / 0.6 is an error); after
    `md surface-tension`, its failed checks and whether σ's blocking curve levelled off.
  - *Where:* `md liquid-slab` and `md smd` refuse an error (`--force`, recorded as overridden; `md.bench`'s boxes
    pass `force=True`); `md run` checks before the first segment and refuses (`--ignore-preflight`), reviews the
    LAMMPS build, checks each part's outputs and the slab's log, and puts them in `progress.json`'s alerts; `md
    check DIR`; `md status` prints the summary; findings in `run.json` (`parameterization.checks`) and README.txt;
    Simulate > Run MD folder... shows a dialog before submitting an unstarted run (an error: Close only; warnings:
    Run anyway / Cancel); the Surface builder's status line has the summary.
  - Tests: `tests/test_md_preflight.py` (a broken setup per check, the C6F14 pilot setups, the writers, `md check`,
    `md run`, the after-the-fact checks, the supervisor's record), `tests/test_gui_md_jobs.py` (the dialog). Fifteen
    tests that write toy slabs (a cutoff over half the bulk box) now pass `force=True` / `--force`.
  - **Left:** the checks in the Simulate panel's review (SIM-1 PR 2, ADV-1 style, with Apply for a fix); SIM-2's
    templates calling `check` (the solvation box's counter-ions, water models with their ion sets, the
    liquid-liquid interface's z-only barostat); ring spearing and the largest force after the minimization (no
    polymer builder yet); the run time against a time window (no window setting yet; `md estimate` has the hours);
    the slab's plateau and drift stay in `md surface-tension` (the `analysis` check reads its report).

## BUILD-CLEAN: "Clean up" for a molecule's 2D layout and 3D structure · done 2026-11-28 (PR #66)
Brandon (2026-11-22): "When a molecule is built, do we currently have an option where we can 'clean up' the structure
like ChemDraw?"
- Before:
  - 3D: the model kit's edit model has Minimize (MMFF; `chem.edit.Minimize`, UI-7), and its GUI button comes with the
    model kit's build mode (PR #44).
  - 2D: the 2D view lays every molecule out automatically (CoordGen, or a pinned zig-zag for long chains;
    `gui.viewer2d`), but no command redoes the layout of the molecule shown. The Schrödinger sketcher has its own
    Clean Up (`chem.sketch` refers to it).
- Add **Clean up** in three places:
  - the Molecules dock's context menu;
  - the model kit;
  - next to the Sketch dock's buttons.

  It offers 2D (re-run the layout with RDKit's CoordGen, the zig-zag rule kept) and 3D (MMFF minimize, UFF where MMFF
  has no parameters, as one undoable command). Selected atoms can be held fixed.
- Acceptance: tests that a messy 2D drawing and a distorted 3D geometry come back clean with the connectivity and
  stereo unchanged; screenshot.
- **Built (2026-11-28):**
  - *Where:* the Molecules dock's right-click menu (Clean up > 2D layout, 3D structure (in the Model Kit), 3D
    structure holding the selected atoms fixed); the Model Kit's Clean up button next to Minimize (Freeze selected
    holds the selection); a Clean up button in the Sketch dock's row; Build > Clean up the 2D layout / the 3D
    structure (`build.clean_2d`, `build.clean_3d`; no default keys, as `kit.minimize`). `gui/clean_up.py`.
  - *2D* (`chem.clean.clean_2d`; the Sketch dock: `clean_molblock`): the 2D view's rule (`layout_2d`, moved from
    `gui.viewer2d`), then CoordGen alone, then RDKit's depictor; the first whose drawing, written as a MOL block with
    wedges for the new coordinates and read back, has the same atoms and bonds and keeps every configuration the
    original defines. Stereo the original leaves open is not compared.
  - *3D* (`chem.edit.CleanUp`, `EditableMolecule.clean_up`): MMFF94 (UFF where it has no parameters), up to 5 rounds
    of 2000 steps, held atoms fixed, one undoable command; refused, nothing changed, when the stereo read from the
    coordinates would change or the geometry would read as other bonds (`chem.clean.geometry_bond_problems`). From
    the list it opens the molecule in the Model Kit first (as Edit selected); Replace or Add to list hands it back.
  - *Found on the way:* the zig-zag rule drew GenX's C=O and one C-F at half length (RDKit's depictor around the
    pinned chain). `layout_2d` now takes CoordGen's layout when the zig-zag one has bonds outside 0.7-1.4 times the
    standard length or atoms on top of each other; this changes the 2D view's drawing of such molecules too.
  - Tests: `tests/test_clean.py`, `tests/test_gui_clean_up.py`. Screenshots: `docs/dev/screenshots/BUILD-CLEAN/`
    (`scripts/clean_up_smoke.py`).
  - Sketch dock: the sketcher's own Ctrl+Z takes a clean-up back in two steps (clear and import; checked under xvfb).
  - For Brandon (PR body): default keys; Clean up 3D from the list through the Model Kit, or in place; the 2D view's
    CoordGen fallback; the two-step undo in the sketcher.

## SCHED-3: A scheduler that gives each job its fastest device assignment, and runs jobs side by side when that helps · PR 1 done 2026-11-28 (PR #67: the planner, `jobs plan`, the job dialog's Devices note; PR 2, next: the ledger in the queue; design: SIMULATE_DESIGN.md §7)
Brandon (2026-11-22): "Maybe we can include a job queue or scheduler? If one type of job is better suited for the CPU
and another for a GPU, then we can tell the user that both jobs can run efficiently at the same time."
Brandon (2026-11-23): "The point of the scheduler is to compare what each job needs, then optimize and make one job go
faster by dedicating just GPU, CPU, or both."
- **The aim:** compare what each job needs (from the run timings, MON-1's samples and the MD-BENCH data) and pick the
  device assignment, GPU only, CPU only or both, that makes a given job finish fastest; run jobs side by side when
  that helps (and say so), not as the goal in itself. For GPU MD that is the GPU plus the 4-6 threads its PPPM needs
  (below); for an AIMNet2 batch the GPU; for CREST or xTB lanes the CPU.
- SIM-1 PR 1 gives MD jobs their own slot in the GUI queue (one MD job at a time beside builds) and records each
  segment's variant, threads and ns/day in `run.json`: the data this scheduler compares.
- **A resource profile per job:** CPU threads and how busy they are, the GPU and its memory, RAM, disk I/O. It comes
  from the run timings, MON-1's samples, MD-BENCH-1's ns/day and the method.
- **A ledger per machine** (threads within the budget, one GPU-heavy job per GPU, RAM headroom, one heavy-disk job).
  The queue starts a job when its profile fits beside the running ones, and says so ("can run side by side"), with
  the measured slowdown once there is one.
- **GPU MD is not GPU-only:** in the pilots' GPU runs, PPPM and the bonded terms on the CPU took 75-86 % of the loop
  time (pilot B, 6 threads; pilot C, 4 threads), so its profile is the GPU plus 4-6 threads.
- Acceptance: for a job, the scheduler picks the fastest of GPU only, CPU only and both from its measured profile
  (an MD job: from `md_throughput` and its earlier segments' ns/day), and says why; a GPU job (AIMNet2 batch or GPU MD)
  and a CPU job (CREST or xTB lanes) start together on one machine within its budget when that helps; the Jobs dock
  shows each one's share and the note; tests of the choice and of the ledger with stand-in profiles.
- **PR 1 (2026-11-28, branch `feat/sched-3-device-planner`): the planning core.** `dist.scheduler`:
  - per job and machine, the time of the CPU only, the GPU only (its host threads) and the GPU + threads: MD from
    `md_throughput` (scaled by `md.bench.estimate_hours`) or the run's own segments on that machine; LAMMPS' GPU package
    as g + (1 − g) x A(t) (the benchmark's "Pair" share, Amdahl with serial fraction 0.35 from pilots B/C's CPU use);
    builds as `--lanes auto`'s lanes at the benchmark's (or `--timings`' learned) per-lane rate; CREST from the fitted
    cost model; the fastest, and the lean assignment (the fewest threads within 10 %), with the reasons in words;
  - pairs side by side against one after the other, with physical cores as the shared resource (SMT 0.12 of a core),
    each job keeping its assignment; advised when neither finishes later (a running job first) or the pair 10 % sooner;
  - `quantabench-cli jobs plan JOB ... [--machine] [--threads] [--timings] [--slowdown] [--json]` (JOB: an MD run folder
    or `md:` / `build:` / `crest:` specs), and the job dialog's Resources page shows the note for a build here;
  - tests with stand-in profiles shaped like the two computers (`tests/test_scheduler.py`, one GUI test).
- **PR 2:** the ledger in the GUI queue (start a job when its lean profile fits beside the running ones and say so;
  more than two jobs), the Jobs dock's shares, RAM and GPU memory from MON-1's samples, the measured slowdown of two
  jobs together, an MD run's thread scaling learned from its segments (two thread counts), and a job taking the threads
  the other one frees (an MD job at its next segment; a batch by a resume).
- Questions for Brandon (PR 1): the constants (`GPU_WAIT_SHARE` 0.07, `MD_SERIAL_FRACTION` 0.35, `SMT_GAIN` 0.12, `TIE`
  3 %, `LEAN` 10 %, `SIDE_MARGIN` 10 %) are from the pilots and the lane measurements, not a dedicated benchmark: a
  thread sweep of `gpu-cutoff16` on the workstation (1, 2, 4, 6, 8, 12 threads, ~10 min) would pin the GPU MD ones.
  `--lanes auto` puts a GPU lane in when one GPU lane beats one CPU lane at the benchmark's threads; the planner
  compares the GPU lane with the CPU lanes its threads would otherwise run: use the planner's rule in `plan_auto` (PR 2)?

## FIX-1: Windows CI green · done 2026-11-05
- 2026-11-05: first green CI on Windows, Linux and macOS (PLAT-2). The failures since then were separate bugs,
  each with its own item: FIX-2 to FIX-5.
- Make sure `.github/workflows/ci.yml` passes on `windows-latest` and `ubuntu-latest` with core deps
  (check the first CI runs after 0.2 is pushed; Mesa OpenGL on Windows).

---

## WIN-1 (see FORK-1): xTB dipole integrals on native Windows · done 2026-11-05 (FORK-1)
- Native Windows has no compatible dxtb `libcint` backend (tad-libcint 0.4 needs tad-mctc ≥ 0.11, dxtb 0.4
  pins 0.7), so GFN2-xTB, xTB polarizability and xTB IR intensities are unavailable there (they degrade
  with a note). Investigate: a newer dxtb release, building tad-libcint 0.3 for Windows (CI wheel), or
  a charge-response/finite-field fallback. Acceptance: GFN2 and IR intensities on Windows, or a
  documented decision why not.
- 2026-11-01: GFN2-xTB is now available on Windows through the xtb program (`xtb-gfn2`, finite-difference
  IR intensities from its dipoles). What remains is dxtb's GPU/batched GFN2 path; lower priority.
- 2026-11-05: done through FORK-1: the dxtb fork with tad-libcint 0.4 gives GFN2, polarizability and IR
  intensities natively on Windows (the workstation: matches Linux to ~1e-15 to 4e-9).

## MD-2: Liquid-slab surface tension · done 2026-11-20 (PR #33; the GPU fix PR #35, the LJ tail PR #37); the C6F14 OPLS-AA pilots are done (MD-LR, MD-LR-2)
- 2026-11-20, GPU: on the workstation's RX 9060 XT (OpenCL), LAMMPS' default AMD tuning gave empty neighbor lists, so there were no nonbonded forces (NPT expanded; `clear` hung). Fixed by `device_type generic` in `md.liquid.gpu_switches()`, plus a `QB_ERROR` guard in the inputs (PR with MD-BENCH-1). Other AMD/OpenCL cards untested.
Plan: the Claude Doc "Plan: first MD surface-tension tests in QuantaBench"; methods: docs/ENGINES.md, "Liquid-slab MD
and surface tension"; why: docs/SURFACE_TENSION.md, "Surface tension by molecular dynamics".
- Done (2026-11-20):
  - `md liquid-slab` and `md surface-tension`; `md.oplsaa`, `md.forcefield`, `md.liquid`, `md.surface_tension`,
    `md/ff_driver.py`; tests in `tests/test_md_liquid.py`, with a LAMMPS smoke test of both dispersion styles.
  - OPLS-AA with Watkins-Jorgensen perfluoroalkanes (85 checks against GROMACS and foyer, no difference). GAFF2
    and OpenFF Sage 2.3.0 with AM1-BCC in a conda env (`qbmd`: ambertools 23.3, openff-toolkit 0.19.0,
    interchange 0.5.5, packmol 21.2.1).
  - Pilot folders written on 2026-11-20, each at pilot size (4 x 4 nm lateral, 10 nm slab), 1 ns bulk, 2 ns settle
    and 10 ns production:
    - C6F14 OPLS-AA: ewald, cutoff12 and cutoff16 (489 molecules);
    - n-hexane OPLS-AA ewald (753);
    - C6F6 OPLS-AA ewald (803);
    - C6F14 GAFF2 ewald and C6F14 OpenFF ewald.
- Next:
  - Before the pilots: `quantabench-cli machines --bench md --md-size pilot` on the workstation (MD-BENCH-1) gives
    the ns/day of each variant and checks the GPU package's pressure at `run 0`.
  - Run the pilots on the workstation (installer `lmp.exe`, OpenMP; the cutoff16 one also on the GPU package).
    Compare σ and density with the measured values, and ewald against cutoff12/16.
  - Check that the slab plateau matches the bulk density, and that 10 ns gives an error bar under about
    0.5 mN/m. If not, use the full size (5 x 5 nm) and longer production.
  - Decide the default force field for PFAS after the pilots. OPLS-AA typing covers only alkanes,
    perfluoroalkanes and (fluoro)benzenes. Functional PFAS (acids, alcohols, ethers, sulfonyl groups) need GAFF2
    or OpenFF, or more OPLS-AA types (LigParGen-style 1.14·CM1A-LBCC charges).
  - The Träg & Zahn 2019 GAFF2 fluorocarbon refit, once its parameters are taken from the paper (not typed from
    memory): a torsion refit, so it needs torsion overrides first (FF-1c; `--overrides` replaces only LJ terms).
  - Semifluorinated chains need Pierce et al. 2008's modified OPLS-AA (extra H-F terms), which is not in the table.
  - A tail correction for the cutoff variants' σ (Blokhuis et al. 1995), so the GPU-friendly runs can be
    corrected rather than only compared.
  - The test-area method as a second σ estimator.
  - A GUI page (the Simulate workspace, SIM-1) and runs through the job queue.
- Open: the C6F14 reference. Freire et al. 2006 measured 12.33 mN/m at 298.15 K; Jasper's compilation (Stiles &
  Cady 1952) gives 11.44. The plan uses 12.33; both are recorded in the pilot READMEs. **Decided (Brandon,
  2026-11-28; FF-1b):** ThermoML's value for Freire et al. 2006, 12.23 ± 0.14 mN/m at 298.15 K.
- **Done since (DOCS-1, 2026-11-28):** the LJ tail for the cutoff variants (PR #37, 2026-11-21); the C6F14 OPLS-AA
  pilots A, B and C, then A-fine, in `md.long_range.PILOT_TABLE` (MD-LR #52, MD-LR-2 #61); MD runs as jobs (SIM-1 PR 1,
  #55); OpenMM as a second engine (OPENMM-1, #59). Still open from the list above: the default force field for PFAS,
  the Träg & Zahn refit, semifluorinated chains, the test-area method as an estimator, and the Simulate panel (SIM-1 PR 2).

## MD-LR: Long-range settings for slabs: options and recommendations · done 2026-11-23 (PR #52); follow-up MD-LR-2 done 2026-11-25 (PRs #61, #62)
Brandon (2026-11-22): "I like giving the users options to decide on the grid method and screening length, but I like
the idea of giving them recommendations based on their setup." Earlier: the screening length (the LJ cutoff) as an
option when a force field is set up. Code: `md/long_range.py`; docs: docs/ENGINES.md, "Liquid-slab MD and surface
tension".
- Done (2026-11-23):
  - Slab-safe pppm/disp defaults: `gewald/disp` = 2.77 / rc and `mesh/disp` from the box (h ≤ 0.52 / G, computed by
    LAMMPS after `read_data` and again after the slab's box opens), Coulomb 1e-6. They reproduce A-fine's converged
    grid (18 x 18 x 90, G 0.2305) for pilot A's box. The old defaults gave A a 2 x 2 x 8 mesh, σ 1.36 mN/m low.
  - Options in `LiquidSlabConfig` and on the command line (`--long-range`, `--cutoff`, `--coulomb-accuracy`,
    `--disp-grid`, `--disp-gewald`, `--disp-spacing`, `--disp-accuracy`; `--dispersion` kept).
  - `md.recommend_long_range` (geometry, box, molecules/atoms, machine, purpose → method, cutoff, accelerator,
    accuracies, reason, speed), `check_settings` (warnings), `differences`, `detect_machine` (`--gpu auto`). The
    CLI uses the recommendation when nothing is chosen and prints both when a choice differs; README.txt and
    `liquid_setup.json` record both. One table of pilot numbers, `PILOT_TABLE`, provisional until A-fine.
  - Tests: `tests/test_md_long_range.py`; `tests/test_md_liquid.py` (inputs, config, CLI, a LAMMPS smoke run that
    checks G and the slab's mesh in the log).
- Next:
  - When A-fine finishes (`Runs\md-pilot-2026-11-20\c6f14_oplsaa_ewald_finemesh`): put its σ, plateau and production
    ns/day in `PILOT_TABLE["A-fine"]`, check that the recommendations still hold, and set `PROVISIONAL = False`.
    Done in MD-LR-2 (below).
  - Measure `cpu-cutoff16` and `cpu-ewald` at the same thread count on the workstation (`machines --bench md
    --md-size pilot --md-threads 8`): the CPU comparison behind "CPU only → pppm/disp" is 3.9 ns/day on 4 threads
    against 6.6 on 8.
  - The same mesh check on the GAFF2 slab's frames (Lorentz-Berthelot with `mix/disp geom`) when it is done: the
    rule was validated on OPLS-AA (geometric mixing) only.
  - SIM-1: the Simulate panel's Van der Waals node calls `md.long_range.options()`, `recommend_long_range()` and
    `check_settings()`.
  - Old `cpu-ewald` benchmark records (without `long_range`) timed the coarse settings; rerun `machines --bench md`.

## MD-LR-2: A-fine in the pilot table, B and C corrected, an isotropic Coulomb mesh for plain pppm · done 2026-11-25 (PR #61; follow-up PR #62)
Brandon approved this follow-up of MD-LR (relayed 2026-11-24). Reports: `Runs\md-pilot-2026-11-20\pilot_A_fine_report.md`,
`pilots_summary.md`, `followup_checks_2026-11-23\`, `coulomb_mesh_rule_check_2026-11-24\`. Meant to merge after #59 (OPENMM-1).
- Done (2026-11-24):
  - `PILOT_TABLE`: A-fine's measured σ 12.62 ± 0.40 mN/m (10 blocks of 1 ns; ± 0.65 allowing for their correlation),
    plateau −0.44 % vs its bulk, bulk 1.6716 g/cm³, production 5.85 ns/day on 8 threads; B and C with their Coulomb
    PPPM correction (B 9.30 / 11.41, C 5.60 / 8.76; the runs' own values in `source`); `PROVISIONAL = False`;
    `REFERENCES` gets Freire's measured point (12.23); `pilot_gap()`. Reasons and warnings quote the new numbers (16 Å +
    tail −9.6 %, 12 Å + tail −31 % against A-fine); the rules are unchanged.
  - The Coulomb mesh rule for the cutoff variants (plain `pppm`): `coul_grid` "spacing" (default) pins G at LAMMPS' own
    first estimate for the accuracy (`coulomb_gewald`) and sets one mesh spacing h ≤ 0.47 / G in every direction, in the
    input from the box (after `read_data` and again after the slab's box opens: `md.liquid.coul_mesh_lines`);
    "accuracy" keeps LAMMPS' mesh (`--coulomb-mesh accuracy`), with a `check_settings` warning for a slab. Folders
    written before MD-LR-2 (no `coul_grid` in their config) keep LAMMPS' mesh when resumed. Validated on pilot C's and
    B's 101 production frames: within 0.013 ± 0.004 and 0.002 ± 0.004 mN/m of converged at 1e-6.
  - Tests: `tests/test_md_long_range.py` (the table, the rule's G and meshes for the pilots' boxes, warnings,
    differences), `tests/test_md_liquid.py` (inputs, old folders, the CLI option, the LAMMPS smoke run's G and mesh).
- Done (2026-11-25, after #59 and #61 merged; branch `fix/md-lr-2-followup-bench-v4`):
  - `md.bench`: the cutoff variants' inputs get the rule too (`bench_input` uses `md.liquid._kspace`), so
    `MD_BENCH_VERSION` 4 (`VERSION_CHANGES[4]`): each machine is asked whether to run it again (MD-BENCH-3).
  - #59's OpenMM recommendation text quoted B's 11.71 (as run): now B's corrected 11.41 from `PILOT_TABLE`, and
    the 9.6 % screen gap against A-fine, as LAMMPS' reason has it. The OpenMM validation's comparison with B in
    docs/ENGINES.md, docs/PLATFORMS.md and the CHANGELOG gives the corrected value beside the as-run one
    (−0.35 ± 0.61 mN/m). DEVLOG entries, OPENMM-1's done list and `PILOT_TABLE['B'].source` keep 11.71 as run.
- Next:
  - The recommendation for GPU screens stays 16 Å + tail (Brandon's 2026-11-22 default); it reads 9.6 % low for
    C6F14. Whether screens should say so in the GUI or move to another default is Brandon's call.

## FF-1: A force field for PFAS in MD (OPLS-AA/PF, `--ff oplsaa-pf`) · done 2026-11-28 (PR #68); follow-ups FF-1b done 2026-11-28 (PR #72)
Brandon (2026-11-27): "building a force field for PFAS in MD". Design note: docs/FORCEFIELDS.md; how to pick it:
docs/ENGINES.md, "Liquid-slab MD and surface tension"; code: `md/oplsaa_pf.py`, `md/forcefield.py` (`oplsaa-pf`,
`type_oplsaa_pf`); data and runs: `Runs\ff-1-2026-11-27\`.
- Done (2026-11-28):
  - Route: stay in OPLS-AA (the pilots' validated C6F14 model, σ +1 % of Freire) and extend it only with published
    OPLS-AA-compatible groups; GAFF2 out (pilot), OpenFF a cross-check; the gap (esters, ethers, amides,
    sulfonamides, CHF2 ...) needs a per-molecule OPLS-AA charge route (LigParGen-style 1.14·CM1A-LBCC or 1.2·CM5).
  - `md.oplsaa_pf`: GROMACS oplsaa.ff's other fluorine types (opls_720-730 ring types, 956-960 alkyl fluorides,
    160-165 TFE), OPLS-AA alcohols and alkylbenzenes, Pádua 2002's junction torsions and CL&P's sulfonate /
    trifluoroacetate heads (il.ff commit 898c19d5a4), Black et al. 2017's perfluoroether groups (PFE.xml, commit
    f8fa0aff6c; written with `dihedral_style fourier`), OPLS-AA Li+/Na+/K+. Every value with its source line;
    `scripts/check_oplsaa_pf_params.py`: 204 entries, 0 mismatches. No charge redistribution (one derived charge,
    by Silva et al. 2016's rule); one labelled transfer (the n:1 FTOH C-C-C-O torsion). Each molecule gets a tier
    (published / composed / transferred) and its recipe.
  - The same model as `oplsaa` for every molecule `oplsaa` types except C6F6 (tests compare them term by term and
    C6F14's ff.params line by line). `oplsaa` stays the default.
  - Coverage (the workstation, `Runs\ff-1-2026-11-27\coverage_summary.md`): fluorinated σ liquids 29 of 93 (`oplsaa` 19);
    PFAS QSAR set 384 of 3,857 (`oplsaa` 75): 298 published, 66 composed, 20 transferred.
  - Validation (cloud container; bulk NPT 0.2-0.25 ns, ~2,000 atoms, 12 Å + tail; ΔHvap from Langevin gas copies;
    `Runs\ff-1-2026-11-27\validation\`), density / ΔHvap against measured: C6F14 -0.5 % / +0.3 kJ/mol, C6F6
    (720/721) -1.9 % / +0.9, 3:1 FTOH -0.7 % / +5.6 (Silva et al.'s own MD: +0.5 % / +4.9), 4-fluorotoluene
    -1.2 % / +0.4, 1-fluoroheptane -2.5 % / +0.5; C6F6 with 718/719 +7.6 % / +21. Method checks (plain OPLS-AA):
    toluene -0.3 % / +1.4, n-hexane -1.0 % / +0.9.
  - Tests: `tests/test_md_oplsaa_pf.py` (61, incl. three LAMMPS smoke runs).
- Decided (Brandon, 2026-11-28); FF-1b builds the code parts (**FF-1b: done in PR #72**, branch
  `feat/ff-1b-followups`; data `Runs\ff-1b-2026-11-28\`):
  - σ slabs: C8F18, C6F6 (opls_720/721) and perfluoromethylcyclohexane (C7F14) with `oplsaa-pf` on the workstation's
    GPU (OpenMM LJ-PME with FP64 σ samples, 2 + 10 ns, then the LAMMPS frame rerun), one after another from 2026-11-28
    with the CREST water phase paused; `Runs\ff1-slabs-2026-11-28\`. C8F18: σ 15.98 ± 0.86 mN/m against Freire et
    al. 2006's 14.47 ± 0.18 at 298.35 K as ThermoML has it (+10 %; the project had 14.50); on the fly − rerun
    +0.014 ± 0.001; slab plateau 1.754 g/cm³ (bulk NPT 1.755).
  - F-C-C-F torsion: keep GROMACS' V3 = 0 (the pilots') as the default; W&J's V3 = 0.25 kcal/mol as an option, with
    C6F14's density rechecked under it. **Done (PR #72):** `--fccf-torsion gromacs|wj2001` (`fccf_torsion=`), recorded
    in ff.params, liquid_setup.json and run.json. C6F14 bulk density (the workstation, FF-1's protocol, 0.25 ns): V3 = 0
    1.668 ± 0.007 g/cm³ (-0.4 %), V3 = 0.25 1.687 ± 0.006 (+0.7 %), against the measured 1.675 (FF-1's run with
    V3 = 0: 1.667): +1.1 % with W&J's term, about two standard errors.
  - Hexafluorobenzene: `oplsaa` gets opls_720/721 as well, and the never-run C6F6 pilot folder is rewritten. **Done
    (PR #72):** `oplsaa` types a ring C-F as `oplsaa-pf` does (718 / 727 / 720 by the fluorinated ring neighbours),
    so the two agree on every molecule `oplsaa` types; this also changes 6 other benzenes with neighbouring ring F in
    `oplsaa` (none in the σ set). `Runs\md-pilot-2026-11-20\c6f6_oplsaa_ewald\` written again (803 molecules,
    720/721, today's ewald settings, ThermoML's 22.02 as reference); the 2026-11-20 version in `_superseded_2026-11-28\`.
  - The default `--ff`: when `oplsaa` refuses a fluorinated molecule, `oplsaa-pf` is picked, with a visible note and
    the choice recorded in `run.json`. **Done (PR #72):** without `--ff` any molecule `oplsaa` refuses and `oplsaa-pf`
    types gets `oplsaa-pf` (also the non-fluorinated ones it covers: alcohols, alkylbenzenes); a NOTE on stdout and
    stderr; requested / used / reason in README.txt, liquid_setup.json, run.json and ff.params; `--ff oplsaa` still
    refuses. No GUI path sets up liquid slabs yet; a future one gets it through `md.forcefield.type_molecule(ff=None)`.
  - FORCEFIELDS.md notes the fluorotelomer alcohol's ΔHvap excess (+5.6 kJ/mol; Silva et al.'s own MD: +4.9).
    **Done (PR #72).**
  - Reference σ values from ThermoML (Brandon, 2026-11-28): C6F14 12.23 ± 0.14 mN/m at 298.15 K (Freire et al. 2006 as
    archived there; the project used 12.33), and the other Freire references from ThermoML where it has them. **Done
    (PR #72):** checked against the TRC file itself (trc.nist.gov/ThermoML/10.1021/je060199g.xml): C6F14 12.23 ±
    0.14 at 298.15 K; C8F18 14.47 ± 0.18 at 298.35 K (was 14.50); C6F6 22.02 ± 0.18 at 298.45 K (was 22.11); C7F14
    15.10 ± 0.15 at 298.35 K (unchanged). `md.long_range.REFERENCES` / `FREIRE_C6F14`, the tests and the current docs
    use 12.23; dated records keep what they used.
  - The charge method for groups no paper covers is `oplsaa-any`'s (FF-PIPE); FF-2 (below) was meant for it until 2026-12-29 and is a comparison set now.
- Next (the charge route is `oplsaa-any`'s since 2026-12-25; LigParGen, FF-2, is a comparison set since 2026-12-29):
  - A charge route for groups without published charges, with OPLS-AA LJ and bonded terms by bond type, gated by the
    bulk density of the σ set's esters and ethers before any slab.
    Charges (Brandon, 2026-11-28, after the literature review): 1.14·CM1A-LBCC through LigParGen (its web server
    receives the structure; allowed), with a local 1.2·CM5 as the fallback. Both are validated with OPLS-AA LJ on neat
    liquids but not yet on fluorinated ones, so FF-2's charges are first checked on C6F14, C6F6, 3:1 FTOH and
    perfluorodiglyme against FF-1's published-charge results. No extra charge sites on F.
  - CHF2 / HFC / HFE groups from class-specific force fields where they fit OPLS-AA's forms; the H-F cross term
    for semifluorinated molecules (`pair_coeff i j` in the writers and OpenMM).
  - Aqueous PFAS: a water model matched to the ions; PFCA anion heads beyond TFA.

## BULK-START-1: A bulk liquid that starts from a run folder's conformers · in-PR 2026-12-28
- **Built:** `md bulk-liquid --conformers-from RUN_FOLDER` and `--conformer-window`, as `md liquid-slab` has them; the gas copies
  start from the same conformers in the same shares (`start.conformers.gas_copies` in liquid_setup.json). `read_run_conformers` leaves
  out conformers of another stereoisomer, for slabs too, reflects those of the mirror image, and names the level that ranked
  the rest; `md write-up` follows.
- **Open:** without a run folder the gas copies all start from the lowest conformer, also where the liquid starts from up to 8.
  That matters only for a torsion that does not turn in the gas's 100 ps of equilibration. A control for a run folder in the
  Simulate dock (PARITY-1, gap 1).

## CONF-START-1: A flexible molecule's liquid starts from several conformers · in-PR 2026-12-24
Found 2026-12-24 in finished runs: two builds of perfluorodibutyl ether had started from different single conformers
(a C-C-C-O torsion near 53° in one, near 170° in the other), and that torsion (`pfe OS-CF-CF-CF`) never changed state
in 371 molecules over 13 ns at 298 K. The repeats were different liquids.
- **Built:** `conformers` "auto" is the default (`md.liquid.conformers_auto`): up to 8 distinct conformers within
  `conformer_window` when the molecule has a backbone torsion, Boltzmann-weighted by MMFF94s at T, from a search with
  a fixed seed, with turned-end-group copies left out; one conformer otherwise. `--conformers 1` is the old start.
  Slabs, bulk liquids, viscosity runs, `md setup`, campaigns (`conformers` in campaign.json). Recorded with its reason.
- **Honest limits:** MMFF94s energies are not the run's force field's populations. For the ether, MMFF94s puts part of
  the molecules in gauche C-C-O-C states that the finished builds never had; whether those relax is not tested.
  Ring puckers are not mixed. SLAB-START-1's test (+0.45 ± 0.80 mN/m on C8F18) was on a liquid whose torsions relax.
- **Open:** rebuild the two affected liquids or not (Brandon). Equal weights instead of MMFF94s Boltzmann weights. A
  short high-temperature stage for liquids the check flags (the melt-and-cool exists: `--anneal-temperature`). Weights
  from the run's own force field (a gas-phase run of the typed molecule) would make the start closer to equilibrium.

## STEREO-1: Stereo that the SMILES leaves open is named and built the same for every seed · in-PR 2026-12-24
Found 2026-12-24: perfluoro-4-isopropyl-1-methylcyclohexane's SMILES had no stereo marks, and of three builds two
were trans and one cis, by the luck of the conformer search.
- **Built:** `forcefield.choose_stereoisomer` (RDKit's `FindPotentialStereo`, which also finds a ring's cis/trans):
  mirror images count as one, the lowest MMFF94s energy of the others wins (fixed seed), more than 8 go by SMILES
  order. `TypedMolecule.stereo`, `start.stereo.built_smiles` in liquid_setup.json, a pre-flight finding (`stereo`), a
  warning in the CLI and README.txt, `--stereo warn|error`. The conformer ensemble is of the built isomer only.
- **Open:** a mixture of isomers in one box (the isomers share their topology and types, so the conformer machinery
  could place them); the same warning in the `build` pipeline for QSAR runs; check the SMILES of the liquids already
  run (a decalin written without marks is cis or trans by the same luck).

## CONF-CHECK-1: The report says when a backbone torsion never moved · in-PR 2026-12-24
- **Built:** `md.torsion_states`: one torsion per central bond that is not in a ring, between atoms that are not chain
  ends; trans, gauche or cis by |angle| (120° and 30°); `system.data` against `slab_final.data` in
  `md surface-tension`'s checks ("backbone torsions moved") and against `bulk_final.data` in `md bulk-properties`'
  notes. Warns when every molecule started in one state that is not trans and 99 % stayed, or a mixed start changed in
  fewer than 1 % of the molecules.
- **Open:** a start that is all trans and stuck passes, since it looks like a stiff torsion (only a second build or a
  barrier estimate can tell). The check runs on finished slabs only; a running slab's last frame could be used. A
  transition rate from the frames would be a better measure than two snapshots. Ring puckers.

## SLAB-START-1: The liquid slab's start: random orientations, a conformer ensemble, melt-and-cool, isotropy checks · done 2026-11-30 (PR #77)
Brandon (2026-11-29): "Let's make those improvements and do a few reruns to see how the answer compares." Why: every
lattice start copied one conformer (the lowest MMFF94s of ≤ 30) onto aligned sites (no Packmol on the workstation or
the MacBook), and OPLS-AA/PF slabs read σ high against ThermoML (C6F14 +2 %, C7F16 +5 %, C8F18 +10 %, C7F14 +13.5 %,
C6F6 +16 % with a large block scatter; C8F18's running σ climbed after ~6 ns). Leftover alignment was a suspect.
- In the PR (branch `feat/slab-start-1`): `--orientation random|aligned` (random by default for new builds; aligned
  reproduces earlier builds exactly; the MD benchmark's box stays aligned), `--conformers N` / `--conformer-window` /
  `--conformers-from RUN_FOLDER` (`md.liquid.conformer_ensemble`), `--anneal-temperature K` / `--anneal-ps` /
  `--cool-ps` (both engines; stages `anneal` and `cool` in run.json), `md.isotropy` (S after the bulk NPT in
  `isotropy.json`, written by the supervisor; S per production block in the slab's centre and interfacial layers in
  `md surface-tension`, against the isotropic baseline for that N corrected for the liquid's neighbour alignment).
  Also (the coordinator, 2026-11-29; revised after Brandon's review): the frame check's offset is reported beside the
  on-the-fly σ as a systematic term, never added unless asked (`--sigma-estimator on-the-fly|corrected|rerun`,
  `sigma_estimator`); and a blow-up guard in both engines, on by default, with `--no-guard` and `--guard-*` thresholds
  (thermo rows outside 0.5-2 x T or a PE beyond 100 kT per atom stop the run; the bulk's end refuses a far-off bulk).
  Docs: ENGINES.md ("The start", "Isotropy checks", "The frame check is reported beside σ", "The blow-up guard"),
  SURFACE_TENSION.md.
- Reruns with the branch's code (`Runs/slab-start-2026-11-29/`, README there): C8F18 random + melt-and-cool and C6F6
  random + melt-and-cool (workstation), C8F18 random + conformer ensemble and C9F20 random + melt-and-cool (MacBook),
  otherwise as the originals, queued after the C8F18 controls.
- Next: compare with the originals (σ, block means, S per block, gauche fraction); if the start explains none of the
  excess, the force field does (FF-3).

## FF-2: LigParGen's OPLS-AA parameters and charges, for comparison (`--ff ligpargen-cm1a-lbcc`) · in review (PR #108)
Decided 2026-12-29: LigParGen stays a choice anyone can make and never a default, and its values are a comparison set, not values validated for fluorinated
liquids. The route for molecules `oplsaa-pf` refuses is `oplsaa-any` (FF-PIPE). What it does and says: docs/FORCEFIELDS.md, "LigParGen's values, for
comparison"; how it runs: docs/ENGINES.md.
- Built: `md/ligpargen.py` runs the user's own LigParGen 3, reads its files, maps its atoms by the bond graph, caches by InChIKey with the files unedited, and
  records versions, charge model, header line and the four papers. Ions are refused for liquids; `typed_molecule(..., cgen="CM1A")` types one for later work.
- Tests: `tests/test_md_ligpargen.py` and `tests/test_md_ligpargen_wjlj.py`, on LigParGen 3.0.1's own output for eight small molecules
  (`tests/data/ligpargen/`, with the authors' permission).
- `--ff ligpargen-cm1a-lbcc-wjlj` (PR #118): the same with W&J's Lennard-Jones on the perfluoroalkyl C and F (`md.ligpargen.wj_lj_atoms`, FF-1's rules atom
  by atom; `tests/test_md_ligpargen_wjlj.py` checks them against FF-1's typing). A comparison set too.
- Next: one cache for several computers (FF-2c).

## FF-3: Our own fluorine force field, tuned to measured liquid properties · planned (Brandon, 2026-11-28)
Brandon (2026-11-28) liked the plan to tune a force field for fluorine and asked for a literature review first (started
2026-11-28: published fluorinated force fields and how well they do, charge models, fitting methods).
- Goal: OPLS-AA/PF's fluorinated atom types refit so that density, ΔHvap and surface tension of many fluorinated
  liquids come out right together, starting with the covered σ liquids (29 of 93) and growing with `oplsaa-any`.
- Parameters: mainly the LJ σ and ε of the fluorinated types, perhaps the junction torsions and the F-C-C-F term;
  charges fixed by `oplsaa-any`'s method; each parameter with its published value as a prior, and bounds.
- Targets: measured density and ΔHvap (bulk NPT and gas runs) and σ (slabs, on the GPU σ screen), with ThermoML as the
  first source; alkane + perfluoroalkane mixtures as well (Brandon, 2026-11-28); QM torsion scans and dimers where the
  liquid data cannot fix a term. Training and held-out sets split by class and chain length. One fit with σ as a
  target and one without (σ is correlated with ΔHvap).
- Method (the review's recommendation): CombiFF-style family fitting (sensitivity matrix, trust region, calibration
  and validation split by size) with a Gaussian-process surrogate for the slabs; full long-range dispersion in every
  run. LJ of the fluorinated types first, testing whether F needs more than one type; perfluoroalkyl torsions second,
  only if the chain-length σ trend remains (C8F18 with LJ-PME: +10 %). The cost on the machines estimated first.
- Review: "Fluorinated force fields for MD", 2026-11-28 (not in the repository).
- Output: a new, versioned force field with its training data, objective history and validation table, next to
  `oplsaa-pf` (never replacing it silently).
- Depends on FF-1b; `oplsaa-any` (FF-PIPE) for the classes beyond the 29; SCHED-3 PR 2 for many runs across machines.
- **The sensitivity matrix and the step · in-PR 2026-12-24 (branch `feat/ff-reweight`):** `md bulk-liquid --frames-ps`,
  `md.basis_sums`, `md.reweight`, `md ff-gradients` / `ff-reweight` / `ff-step`, `tests/test_md_reweight.py`. One run per
  liquid gives the gradients of its density and ΔHvap by every parameter, instead of one run per parameter.
  **Left:** the same for σ (the strained slab's energy taken apart, with the long-range dispersion of the slab); frames
  from LAMMPS runs; temperatures other than one per folder; the loop itself (runs, step, runs) as a campaign.
- **The surrogate · in-PR 2026-12-24 (branch `feat/ff-surrogate`):** `md.ff_surrogate`, `md ff-surrogate`, `tests/test_md_ff_surrogate.py`: a Gaussian process per
  liquid and property from every run of the refit, values and gradients, cross-checked by leaving runs out; the best set and the runs to do next with their
  overrides. **Left:** σ as a third property once its gradients are there; first use on the C-F charge and ring runs of Dec 24.

## FF-PIPE: Force-field development as a feature: a pipeline in the app, in its own Force Fields workspace · planned 2026-11-28 · the per-molecule step in-PR 2026-12-25
Brandon (2026-11-28): "As part of the development plan for QuantaBench, I think developing custom force fields
should be a feature that has pipeline. Do you think that should go on the MD/Simulate tab or somewhere else?"
- What FF-3 does by hand becomes a pipeline for any class of molecules:
  1. Training set: molecules (from the Molecules dock or a list) with target data per molecule and condition
     (density, ΔHvap, σ; more later), imported from a table with their sources, and a held-out set.
  2. Starting point: a force field's typing (coverage first, Simulate's rule), charges by `oplsaa-any`'s method, the
     parameters to fit with priors and bounds.
  3. QM targets (optional): torsion scans and dimer energies as Calculate jobs.
  4. Runs: each iteration's bulk, gas and slab runs as MD jobs (SIM-1's supervisor, SCHED-3's planner, every machine).
  5. Objective and optimizer: weighted residuals; reweighting or a surrogate between full runs; every iteration's
     parameters, objective and residuals by molecule kept.
  6. Validation and output: the held-out set, then a versioned force field with its provenance that Simulate's
     parameterization builder (SIMULATE_DESIGN.md §9.1) offers like the shipped ones.
- Its own workspace (Brandon, 2026-11-28: "let's give Force Fields its own workspace") on the activity bar, beside Build, Calculate, Simulate,
  Analyze and Library. Simulate works on one system and its runs; a fit works on a force field across tens of
  molecules and hundreds of runs, with its own views (training-set table, parameter table, objective plot, residuals,
  held-out check). It reuses Simulate's engines, protocols and jobs, Calculate's QM jobs and Analyze's table and
  plots. Simulate keeps the per-molecule step (type one molecule, give it charges) as a node of the
  parameterization builder, with a link that opens a fit.
- Order: after FF-3 has been done once from the CLI, so the pipeline follows a protocol that worked.
- **The per-molecule step · in-PR 2026-12-25 (branch `feat/ff-any`):** `md.ff_any`, `md.ff_charges`, `quantabench-cli ff build` / `ff report`, `--ff oplsaa-any`, `--ff-charges`,
  `scripts/ff_census.py` (which groups a list of molecules needs, and the best order to add them), `scripts/check_charge_scale.py`, `tests/test_md_ff_any.py`. foyer's general table is fetched on first use (`md.ff_table`, `ff table`; Brandon, 2026-12-25), not shipped.
  Any organic molecule gets parameters with their sources and a grade. It types the 61 fluorinated σ liquids `oplsaa-pf` refuses: 40 with some fallbacks, 21 with mostly fallbacks.
- **Left:** (1) the validation plan of docs/FORCEFIELDS.md on a GPU, the charge scheme first; (2) a command for the relaxed torsion scan and the fit, which is done by hand now;
  (3) charges that keep the published values of the atoms that have them and compute only the rest, because one scale for all of a molecule makes perfluoroalkyl charges too large;
  (4) CM5 from a real Hirshfeld analysis, for which no installed program has the numbers; (5) silicon, 103 molecules of the PFAS list.
- **The workspace, reading side · in-PR 2026-12-29 (branch `claude/project-thread-5jejg4`):** Force fields on the activity bar: coverage, one molecule's parameters with sources,
  comparison, torsion curves over a scan, fits to liquids, published values; `ff list`, `ff coverage`, `ff compare`, `ff torsion`, `ff fits`; `md.ff_compare`, `md.ff_census` (from the script),
  `md.ff_catalog`, `md.torsion_profile`, `md.ff_fits`; a chapter in the user guide. **Left:** the relaxed scan as a Calculate task with the torsion fit behind it, and the Validate view
  (docs/FORCE_FIELD_WORKSPACE.md).
- **Found on the way, not changed (2026-12-29):** (a) `oplsaa-any` can take a C=C torsion for a single bond beside it: methyl acrylate's HC-CM-C_2-OS gets X-CM-CM-X and
  turns over 62 kJ/mol, so it needs a rule against double-bond terms on single bonds; (b) `oplsaa-any` with `--ff-charges mmff`, `cm5` or `gfn2` also takes stand-ins for
  Lennard-Jones and bonded terms of molecules `oplsaa-pf` types, so runs that differ in the charge scheme differ in more than charges; (c) `type_oplsaa_pf` does not mark the
  fitted C-O-C angle of a hydrofluoroether as a transfer in `ff.params` (the grade counts it since this change); (d) `md ff-surrogate` slows down badly when other programs
  keep the cores busy, because numpy's threaded linear algebra waits for them; `md.torsion_profile` avoids it and says how; (e) `ff_surrogate.json` lacks what the
  surrogate expects of the unchanged force field, which `md.ff_fits` reads from the report instead; (f) `ff report` on the folder of a mixture prints its main
  molecule twice; (g) docs/FORCEFIELDS.md gives the barriers from the search of `scripts/ether_torsions.py`, and the fuller one behind `ff torsion` finds lower ones where the chain has
  more than one conformer; (h) the tests of the window keep every window they closed in memory: about 195 of them and 7.6 GB after the GUI test files
  (Linux, with torch), which GitHub's macOS runner with its 7 GB does not hold. Its job runs 30 test files per process now. Deleting each closed window after its test
  (`deleteLater()` from conftest) halves the memory, but crashes in `~QObject` of a posted deletion, about 30 tests after test_gui_job_progress.py starts; find that first.
- **Open questions (in the PR):** the default charge scheme, and which group is validated first.

## SIGMA-ERR-1: σ's error bar from 0.5-ns blocks and the blocking plateau · in-PR 2026-12-15 (branch `feat/sigma-block-errors`); the headline is needs-Brandon
The Dec 10-11 error checks (no correlations past ~100 ps; 20 blocks of 0.5 ns give ±16 % on the error bar instead of
±24 %; with 0.5-ns errors the C8F18 box fit needs no Birge factor) asked for the shorter blocks beside the 1-ns ones.
- Done: `md surface-tension` stores three error bars for each σ (on the fly, rerun, corrected, the on-the-fly test
  area): 1-ns blocks (`sem_blocks_mN_m`), blocks half as long (`sem_half_blocks_mN_m`) and the Flyvbjerg-Petersen
  plateau by a documented rule (`sem_plateau_mN_m`, `blocking_plateau`; `md.surface_tension.blocking_plateau`). The
  test area's plateau comes from its samples linearized by the delta method (`md.test_area.linearized`).
- Done: the headline is a choice, `--sigma-error blocks|half-blocks|plateau` and the setting `engines.md_sigma_error`
  (`settings --md-sigma-error`), default blocks as before; `sem_mN_m` stays the headline error, `error_bar` and
  `sigma_error` record the choice, no key renamed. A finished run is re-analysed without MD by `md surface-tension DIR
  --rerun none --keep-frames`. Tests `tests/test_md_sigma_errors.py`; docs/SURFACE_TENSION.md, "Which error bar goes
  with σ", with 17 set 2a runs.
- Open (needs-Brandon): which error leads. Five set 2a perfluoroalkylcyclohexanes on the workstation have no plateau within ~300
  ps blocks and the largest errors; worth a look before the plateau leads.
- Seen, not changed: the statistical inefficiency g is clipped to 1 on these runs (the σ samples' first zero crossing
  comes within a few samples), so its SEM line reads the per-sample scatter only.

## SIGMA-TA: The test-area method, a third σ estimator · done 2026-11-30 (PR #85)
Brandon (2026-11-29): "let's add the test-area method as a third method." σ came from the Kirkwood-Buff pressure tensor
sampled on the fly, checked against a double-precision LAMMPS rerun of the frames. The test-area method (Gloor, Jackson,
Blas & de Miguel 2005, J. Chem. Phys. 123, 134703) gets σ from the free-energy change of a small change of the interface
area at constant volume: σ = −(kT/ΔA) ln⟨exp(−ΔU/kT)⟩, from both a small increase and a small decrease of the area.
- Already there before this item (OPENMM-1; this item's first text missed it): OpenMM runs can sample the test area as
  they go (`--ta-every N`, off by default; `md.openmm_run.TestArea` writes `test_area.txt`, each interface's area ×
  (1 ± ε) with x, y by √(1 ± ε) and z by 1/(1 ± ε), molecules moved as wholes, ε = `ta_strain` 5e-4), and
  `md surface-tension` reports it as "σ by test-area (second estimate)" (`md.openmm_sigma.test_area_sigma`). Those samples
  are at the run's precision unless the run takes its σ samples in double precision (GPU-SCREEN-2).
- Done (2026-11-29): `md.test_area` and `quantabench-cli md test-area DIR`: the post-hoc version on the saved frames
  (no new MD), for LAMMPS and OpenMM runs, in double precision (a LAMMPS rerun with the run's own model and long-range
  treatment: its `in.slab` for a LAMMPS run, the LAMMPS form of an OpenMM run's model; or OpenMM's Reference platform),
  with the on-the-fly sampler's deformation (`md.openmm_run.strained`, `molecule_com`), the same meaning of ε and one
  estimator for both (`md.test_area.estimate`, which `test_area_sigma` now calls). Reports σ(+ΔA), σ(−ΔA), their mean
  with 1-ns block errors, the ε window, the on-the-fly samples on the same frames, and the pressure-tensor σ of
  `surface_tension.json`; checks: ± agree, ΔU spread < kT, σ independent of ε below the main ε, test area vs pressure
  tensor. The ε test chose ε = 2e-4 (σ the same at 1e-4 and 2e-4; +0.11 mN/m at 5e-4, +0.52 at 1e-3). Results and the
  table of the slabs: docs/SURFACE_TENSION.md, "Surface tension by the test-area method";
  `Runs/ff-chain-2026-11-29/test_area_summary.md`.
- Next:
  - Done (2026-11-30, after #77): the line in `md surface-tension`'s report (σ by test area on the saved frames from
    `test_area.json`, its error, the ± check and the difference from the headline; `sigma_test_area_frames`).
  - Decided (Brandon, 2026-11-30): the on-the-fly sampler's `ta_strain` default is 2e-4 (was 5e-4, ~1 % high on
    C6F14's slab); folders written before keep theirs.
  - Decided (Brandon, 2026-11-30): for a precise test area, sample it on the fly in double precision on a GPU with FP64
    (`--ta-every 200`) rather than keeping every frame (`--frame-keep-every 0`); docs/SURFACE_TENSION.md says so.
  - Done (2026-12-01, TA-TIMING then TA-DEFAULT, branch `feat/ta-default-fp64`): the cost was timed on the
    workstation's GPU (`Runs/ta-timing-2026-12-01`: C8F18, 10,088 atoms; one sample ~36 ms, +14 % wall time every
    200 fs, +28 % every 100 fs, +2.8 % every 1 ps; every 200 fs within 10 % of every 100 fs in error per ns, every 1 ps
    25-65 % worse), and Brandon made it the default ("Yes, please make that default"): `ta_every` None (`--ta-every
    auto`) = every 200 fs where the slab segment's σ samples go to the double-precision context of a GPU with FP64,
    else off (Apple GPUs, the CPU platform); an explicit value, 0 included, always wins.
    `md.openmm_engine.resolve_ta_every` decides per slab segment (the supervisor's `choose_ta_every`,
    `md.openmm_run.Runner.ta_setting`), and the segment's `build` in `run.json` (`ta_every`, `ta_every_fs`,
    `ta_source`, `ta_why`), `test_area.txt`'s `# ta_every` line and the report record it. Folders written before keep
    0. docs/SURFACE_TENSION.md, "On the fly by default on a GPU with FP64"; tests `tests/test_md_ta_default.py`.
  - The real-space terms that LAMMPS cannot shift at rc (the Coulomb erfc term, `lj/long`'s 1.8 % of r⁻⁶) add an
    impulsive part; measure it on a slab against OpenMM's Reference platform (its LJ-PME is shifted) if it matters.

## MD-BENCH-1: An MD benchmark of each machine (ns/day) · done 2026-11-20 (PR #35); the workstation run needs-Brandon (see MD-BENCH-2)
Brandon (2026-11-20): "Maybe the worker benchmarking could include a short MD run?" Docs: docs/WORKERS.md, "The MD
benchmark"; code: `md/bench.py`.
- Done (2026-11-20):
  - `machines --bench md` and `worker --bench-methods ...,md` (never in the default list). Liquid C6F14 OPLS-AA:
    `small` has 3,000 atoms, `pilot` 9,780. The box is cached per QuantaBench version.
  - One LAMMPS process per variant: `cpu-ewald`, `cpu-cutoff12` and `cpu-cutoff16` (OpenMP), plus `gpu-cutoff12`
    and `gpu-cutoff16` (GPU package) where `lmp -h` lists it; `kokkos-*` when asked for.
  - The `run 0` CPU/GPU check of pressure and energy: `ok`, `mismatch` (unverified) or `skipped`.
  - Results in the registry key `md_throughput`; old files load. Shown in `machines` and in the Machines dock's
    "MD (ns/day)" column.
  - `md estimate` (hours from ns/day scaled by atoms), also printed by `md liquid-slab` and written into its
    README.txt. LAMMPS is now in `chem.external` (`lammps`).
  - Tests: `tests/test_md_bench.py`. A real 800-atom run checks the parsing and both outcomes of the check; it
    skips without LAMMPS.
  - Cloud container: 2 slow cores, the PyPI wheel (no GPU package), 1 thread by the default budget. The small box
    was built in 63 s with Packmol. cpu-ewald 5.5, cpu-cutoff12 6.9 and cpu-cutoff16 3.6 ns/day; 161 s in all at
    30 s per variant.
- Next:
  - Run it on the workstation with the installer's `lmp.exe`:
    `quantabench-cli machines --bench md --md-size pilot --md-threads 6`. cpu-ewald should come out near the
    6.5 ns/day of the pilot runs, and it shows whether the GPU package passes the pressure check (the half-density
    NPT). If the venv's PyPI wheel is found first (`machines` shows the LAMMPS version), set
    `quantabench-cli settings --engine-path lammps=<installer lmp.exe>`; the wheel has no GPU package.
  - The KOKKOS variants are written but have not run (no KOKKOS build here).
  - MPI ranks (`mpirun -np N lmp`) next to OpenMP threads; often faster for LAMMPS on a CPU.
  - If the slab turns out much slower than the bulk benchmark, add a slab-shaped variant (with vacuum).
  - A "Benchmark MD" button in the Machines dock. Use ns/day for splitting MD jobs across machines once MD runs as
    worker jobs (SIM-1).

## MD-BENCH-2: A small slab benchmark that matches the surface-tension runs · done 2026-11-23 (PR #54); the real runs: the MacBook 2026-11-27, the workstation not yet
Brandon (2026-11-23): "I would like to have a Benchmark for the MD section, but maybe we could use a smaller
simulation?" Code: `md/bench.py`, `md/long_range.py`; docs: docs/WORKERS.md, "The MD benchmark".
- Done (2026-11-23):
  - `--md-size slab` (the default): 190 C6F14 (3,800 atoms), 40 x 40 Å, ~39 Å of liquid with half that of vacuum on
    each side (box / liquid = 2, like every `md liquid-slab` size), opened as `in.slab` does it
    (`md.liquid.open_box_lines`, shared) and relaxed 1 ps; slab styles, the slab box's pppm/disp mesh (18 x 18 x 36),
    the pressure tensor and the density profile in the timed run. `pilot-slab` (9,780 atoms) to check the scaling.
  - Records keyed `<variant>@slab` beside the bulk ones; each names geometry, box, threads, accelerator,
    `lammps_build`, `long_range` + `long_range_settings`, `kspace` (grids and G from the log) and `breakdown`.
  - `scaled_rate`: atoms, with the k-space share by the box volume when both boxes are known. `estimate_hours`,
    `md estimate --geometry`, `md liquid-slab`'s estimate prefer the job's geometry.
  - `recommend_long_range`: `MachineInfo.benchmark` (this computer's, from `detect_machine`) replaces the pilot
    table's speed when it has a verified matching record; `speed_source` and the summary line name the source.
  - The MacBook's 2026-11-21 failure: a mangled `QUANTABENCH_LAMMPS` (`$HOME` expanded by PowerShell, backslashes
    dropped by the Mac's shell) was skipped silently and the venv's PyPI wheel (OPENMP "Serial") was timed. Now refused
    (`external.configured_problems`), `--md-lammps PATH`, serial OpenMP detected, failed set-ups kept with
    `exit_reason`. The exit 143 itself: a SIGTERM from outside QuantaBench; which process sent it is not known (DEVLOG).
  - Tests: `tests/test_md_bench_slab.py` (unit tests and an 800-atom real slab run), `tests/test_md_bench.py`
    updated. Cloud smoke run of the default slab: built in 100 s, 207 s in all (1 thread, 30 s per variant).
- Next:
  - The real runs, when the machines are quiet: on the workstation `quantabench-cli machines --bench md
    --md-threads 8` (the slab, five variants) and once `--md-size pilot-slab` to check the atom scaling against the
    pilots; on the MacBook `--md-lammps ~/miniforge3/envs/qb-lammps/bin/lmp`.
  - A worker in auto mode with `--bench-methods ...,md` does not re-measure a machine that has only bulk records.
  - After A-fine: its numbers into `PILOT_TABLE` (MD-LR's follow-up); the benchmark then only replaces speeds.
    Done in MD-LR-2 (#61).
- 2026-11-28 (DOCS-1, from the machine registry): the MacBook's slab benchmark ran 2026-11-27 (version 4):
  cpu-ewald 19.5, cpu-cutoff12 31.0, cpu-cutoff16 24.2 and openmm-gpu-cutoff16 189 ns/day (check ok). The
  workstation has no MD record yet.

## MD-BENCH-3: Ask before re-running a changed MD benchmark · done 2026-11-24 (PR #58)
Brandon (2026-11-23, on re-running MD benchmarks): "just ask the user if they would like to rerun the new benchmark
if a future release changes the benchmarking process." Code: `md/bench.py` (`VERSION_CHANGES`, `stored_version`,
`outdated`, `rerun_note`), `dist/profile.py` (`machines` note, `--json` `md_bench_rerun`), `dist/worker.py` (logs it,
never re-runs it), `gui/machines_panel.py` (notice with Run MD benchmark / Not now, "older benchmark" marks); docs:
docs/WORKERS.md, "The MD benchmark", docs/UI_PLAN.md (Machines dock).
- Done (2026-11-23): the prompt in the CLI and the Machines dock, the worker's note, tests
  (`tests/test_md_bench_rerun.py`).
- Done (2026-11-24, Brandon: "Go with your suggestions"): Not now is remembered per machine for that benchmark
  version (`settings` `md_bench_not_now`, `md.bench.notice_due`), and a Run MD benchmark button under the table runs it
  any time; workers report their MD benchmark in `/v1/info` (`md_bench`) and run it on `POST /v1/bench`, so the
  Machines dock offers the re-run for other machines too (Run on <machine> / Not now).

## MD-1: Counter-ions in vacuum SMD (Windows LAMMPS non-determinism + ion-pair heating) · ready
- On the Windows workstation, PyPI's Windows LAMMPS wheel (2025.7.22.4) fails ~5-10% of *identical* runs of a
  TFA⁻ + Na⁺ on graphite setup with "Out of range atoms - cannot compute PPPM" (also with
  `OMP_NUM_THREADS=1`: 1/20); Linux is deterministic and passes 12/12 seeds. Reproducer:
  `scratch/ionrepro.py` (in git history of docs/dev; regenerate from tests/test_lammps.py setup).
- Physics side: a free Na⁺ falls onto the carboxylate in vacuum and releases tens of kcal/mol; even with
  Joung-Cheatham ion LJ and 20 fs ion friction the adsorbate runs at 1000+ K in short protocols.
  Options: start the counter-ion pre-paired at the head group, longer soft start, freeze spectator ions,
  or recommend no counter-ion (PPPM neutralizing background) for adsorption SMD in vacuum.
- Acceptance: a documented protocol that keeps T within ±20% of target after the soft start, and a
  minimal upstream LAMMPS issue (or a confirmed local cause) for the Windows failures.
- 2026-11-01: not only counter-ions: `test_smd_run_with_lammps_module` (TFA⁻ alone on graphite, PPPM)
  failed 2 of 6 identical runs on the Windows workstation with the same error; now also marked flaky on Windows.
  Compare with `lmp.exe` from the LAMMPS Windows installer to tell a wheel problem from an input problem.
- 2026-11-05: a third test fails the same way on the workstation, 1 of 6 identical runs: the LAMMPS run of the periodic-boundary test (TFA alone, 2-layer slab, now `test_molecule_across_periodic_boundary_runs`); marked flaky on Windows too.

## GPU-1 (= FORK-3): AIMNet2 on AMD and Apple GPUs (replace NVIDIA Warp D3) · done (ROCm 2026-11-05; the Mac's MPS 2026-11-23)
- 2026-11-23 (MAC-GPU report, `Runs\mac-gpu-2026-11-23\report.md`): the Warp-free `AIMNet2TorchCalculator` runs on the
  M3 Max's `mps` in float32 within 2.6e-5 eV and 1.1e-5 eV/Å of the stock CPU calculator, 7 PFAS. It pays only with
  large batches (4.6-6.9x two CPU threads at 64-256 conformers, 1.3x for one molecule's refinement), so `lanes auto`
  keeps planning CPU lanes; cross-molecule batching would be a new item.
- 2026-11-04: Warp is CPU-only on macOS too, so the same adapter enables AIMNet2 on the MacBook's GPU (MPS,
  float32). Test the adapter on `mps` as well (needs-Brandon), and offer the change upstream to `aimnet`.
- `aimnet` 0.2 computes DFT-D3 (and neighbor lists) through `nvalchemi-toolkit-ops` / NVIDIA Warp, which
  rejects ROCm devices ("Invalid device identifier: cuda:0" on the Windows workstation). The NN itself is plain PyTorch.
- Load the model with dispersion disabled (`needs_dispersion=False`) and add D3(BJ) for ωB97M from
  `tad-dftd3` (pure PyTorch, already installed with dxtb) with AIMNet2's D3 parameters; keep the dense
  neighbor path (< `nb_threshold` atoms). Verify on CPU against the stock calculator to ~1e-5 eV and
  forces, then on GPU (needs-Brandon to run). Acceptance: AIMNet2 single + batched on a ROCm device.
- 2026-11-05: `chem/aimnet_torch.py` (Warp-free calculator: dense neighbor path, tad-dftd3 D3(BJ) with
  aimnet's parameters and reference tables). The workstation, real weights: CPU < 3.3e-6 eV and RX 9060 XT < 7.5e-6 eV
  from the stock calculator over 6 PFAS x 4 conformers; batched refinement of 8 PFOA conformers 5.7 s on
  the GPU vs 59.8 s on the CPU. Picked automatically on ROCm and MPS (`QUANTABENCH_AIMNET_BACKEND`).
  Found and fixed a stock aimnet bug on the way (`guard_neighbor_lists`, see DEVLOG). Left: a run on the
  Mac's MPS, and the upstream PR making Warp optional (text drafted; post only with Brandon's OK).

## GPU-2 (= FORK-4): dxtb on AMD and Apple GPUs · done 2026-11-05 (runs, but slower than the CPU)
- 2026-11-04: MPS has no float64 and unverified linalg coverage: the device-split wrapper (dense
  eigh/cholesky on the CPU) must cover `mps` too; then propose a configurable linalg device upstream.
- AMD's Windows ROCm PyTorch has no MAGMA/hipSOLVER linear algebra on the GPU
  (`torch.linalg.cholesky` / `eigh` raise). Options: route dxtb's small dense linear algebra to the CPU
  inside an otherwise-GPU calculation (tensors are ~100x100 for PFAS-size molecules), or document
  WSL2/Linux ROCm wheels (which include MAGMA). Measure whether GPU dxtb beats CPU at all for these sizes;
  batched conformers are where it should.
- 2026-11-05: `chem/torch_compat.py` routes Cholesky/solve (and everything on MPS) to the CPU inside dxtb
  calls; GFN1 on the RX 9060 XT matches CPU float64 to 8.6e-6 Eh. Measured 5-8x *slower* than the workstation's CPU at
  every size and batch size (host synchronizations in dxtb 0.4's overlap integrals, not the routed ops), so
  `dxtb_device()` keeps dxtb on the CPU there by default (Settings > Compute > dxtb on the GPU,
  `QUANTABENCH_DXTB_GPU`). Follow-up (later): profile/upstream the overlap-integral syncs in dxtb.

## PERF-1: Separate CPU and GPU environments on Windows · done 2026-11-06 (keep the CPU torch in `.venv`)
- Measured on the workstation (24 PFAS, 7-54 heavy atoms; `Runs/perf-2026-11-06/`, `timings.csv`). `.venv`: torch
  2.15.0+cpu with MKL (GEMM 912 GFLOP/s f32 at 12 threads). `.venv-rocm` (new, kept for GPU experiments):
  torch 2.9.1+rocm7.2.1 with OpenBLAS (49.5 GFLOP/s), and its threads oversubscribe (a 2-thread lane used
  ~2.8 cores), which likely explains the slow `doctor --bench` under ROCm.
- Wall times, CPU build vs ROCm build: MMFF 33.8 vs 39-42 s; dxtb GFN1 on the CPU 322 vs 1854 s (5.7x slower);
  AIMNet2 `auto` 76 vs 116 s (the GPU lane is 6.4 s per molecule, a CPU-build lane 14.3 s, so one GPU lane
  with 4 threads does not beat 4 CPU lanes once embedding, MMFF and the dxtb GFN1 polarizability are counted);
  tblite GFN2 126 vs 133 s; the validation protocol 241 vs 241 s (gas) and ~239 vs 257 s (water).
- So the "AIMNet2 ~10x on the GPU" of GPU-1 holds for the refinement step alone, not for the pipeline. FORK-11
  (exit hang) did not reproduce in 10 ROCm runs. Left: `doctor --bench` GFLOP/s with a warning (optional).

## ENG-1: External engines on native Windows · needs-Brandon
- Install `envs/tools-windows.yml` and `envs/psi4.yml` on the Windows workstation, run `quantabench-cli doctor`, then
  `pytest -m external` with `QUANTABENCH_XTB`, `QUANTABENCH_MOPAC`, `QUANTABENCH_PSI4_PYTHON` set (or the
  paths in Settings > Engines). Check: conda's `Library\bin` discovery, process-tree cancellation
  (`taskkill /T`), paths with spaces ("GitHub Projects"), Psi4's PCMSolver on win-64, GUI Engines tab.

## ENG-2: CREST through WSL · done 2026-11-16 for batch runs (the GUI checks below need-Brandon)
- 2026-11-20: CREST runs in a folder inside WSL (/dev/shm or WSL's disk), not in the Windows job folder through
  `/mnt/c` (CREST-SCRATCH-1).
- 2026-11-16: the workstation's path is set for that machine only, `doctor` shows it, and a 3-molecule gas test
  built: about 1.8x slower per molecule than the MacBook, conformers as low or lower. Since 2026-11-17 the
  workstation runs CREST this way in CREST-RUN-1.
- 2026-11-06: Brandon's decision: Windows runs CREST through WSL (conda-forge linux-64 3.0.2 in the workstation's Ubuntu ran
  the 20-molecule benchmark through QuantaBench). Set the workstation's path for that machine only, so the Mac keeps its own in the
  shared settings file: `quantabench-cli settings --engine-path crest=wsl:/home/<you>/micromamba/envs/qb-tools/bin/crest`
  on the workstation (or Settings > Engines there; `engines.machine_paths`). The CLI batch path is proven; the GUI checks
  below are still open.
- `wsl:/home/<user>/miniforge3/envs/qb-tools/bin/crest` from the Windows GUI on a PFAS: `--cd` path
  translation, `WSLENV` thread variables, cancellation of the WSL process, and gfn2//gfnff (needs `xtb` on
  WSL's default PATH). Only covered by mocked tests so far (a fake `wsl.exe` on Linux runs the real wrapper).
- The wrapper (`external.WSL_WRAPPER`) raises `ulimit -s` and writes the Linux PID to `.qb_pid`; cancel
  kills that PID through `wsl.exe` before `taskkill`. Children of CREST's legacy mode (xtb) may survive a
  cancel: if they do, start the program with `setsid -w` and kill the process group.

## DOC-1: Methods guide (what the methods mean) · done 2026-11-07 (branch `feat/method-guide`)
Brandon (2026-11-07): an explanation of the models in each pipeline (ωB97X / B3LYP / GFN2 ...), for a chemist
who is not a computational chemist; many of his Spartan runs had no dispersion correction, and QuantaBench should
not try to match Spartan exactly.
- Done: `chem/method_guide.py` (49 entries, references checked against Crossref), the info text and tooltips under
  each pipeline choice, Help > Methods guide... (F1), `quantabench-cli methods [NAME]`, `docs/METHODS.md` from
  `scripts/write_methods_doc.py`. Tests fail when a GUI choice or a registered engine has no entry, or the doc is
  stale.
- Follow-ups: an entry for each new engine or QM list item (the tests ask for it); entries for the frequency and
  thermochemistry choices (qRRHO, symmetry number) and the Properties page if those raise questions.

## DOCS-ST-1: A methods-guide chapter on surface tension from MD · done 2026-11-30 (PR #78); its numbers in-PR 2026-12-05 (branch `docs/methods-guide-numbers`; the second 2x-thick and 3x-area runs pending)
Brandon (2026-11-29), after a discussion of how the liquid-slab σ runs work: "I think these would be great points to
include in QuantaBench help guide."
- In the PR (branch `docs/surface-tension-guide`): a new family of the methods guide, "Surface tension from MD"
  (`chem/method_guide.py`, 9 entries: `st-overview`, `st-slab-build`, `st-slab-size`, `st-pressure-tensor`,
  `st-long-range`, `st-slab-vs-droplet`, `st-other-routes`, `st-error-bars`, `st-vs-experiment`), shown in Help >
  Methods guide... (F1), `quantabench-cli methods st-overview` and docs/METHODS.md. An entry can carry a plain-text
  `figure` (the slab box); a search also matches family names ("surface tension" lists the chapter); the Simulate dock
  links to the chapter; pointers from SURFACE_TENSION.md, ENGINES.md and the README. References checked against
  Crossref on 2026-11-29. Tests: `tests/test_method_guide.py` (the chapter, its numbers against `md.liquid`'s
  defaults, the figure in all three outputs), `tests/test_gui_method_guide.py` (the Simulate dock's link).
- Where the chapter's numbers come from: the code (`md.liquid`, `md.forcefield`, `md.surface_tension`,
  `md.openmm_sigma`: defaults, stages, checks, estimators); docs/ENGINES.md (the C6F14 pilots, long-range settings,
  OpenMM and its σ samples); `Runs/ff-chain-2026-11-29/report.md` (the OPLS-AA/PF slabs of 2026-11-28/29 against
  ThermoML: C6F14 +2.4 %, the C6-C9 chains +4.1 ± 1.9 %, C7F14 +13.5 %, C6F6 +8.3 %; block SDs, blocking curves and
  the ordering check); `Runs/md-pilot-2026-11-20/hexane_oplsaa_ewald/` (753 molecules, 15,060 atoms).
- Found while checking the points against the code: (1) the default slab is a fixed liquid volume (40 x 40 x 100 Å
  at the estimated density), not a fixed number of atoms: about 10,000 atoms for the perfluorocarbons, 15,060 for
  n-hexane; (2) OpenMM runs can already sample the test-area σ on the fly (`--ta-every N`, off by default, reported
  beside the pressure-tensor σ), which SIGMA-TA's text does not mention; (3) ThermoML holds the published measurements
  with their uncertainties, not critically evaluated values (those are TRC's Web Thermo Tables and DIPPR).
- Brandon's answers (2026-11-30): keep the fixed liquid volume as the default slab; `--ta-every` stays off by
  default; don't quote the 2026-11-29 OPLS-AA/PF numbers yet (the chapter's σ-against-ThermoML percentages and C8F18's
  block scatter are out until the SLAB-START-1 reruns and the C8F18 controls are in).
- Updated to SLAB-START-1 as merged (#77): `st-slab-build` (random orientations by default, `--conformers`,
  melt-and-cool, the isotropy checks, the blow-up guard), `st-pressure-tensor` (the on-the-fly σ leads; the frame check
  is a separate systematic term; `--sigma-estimator`), `st-error-bars` and `st-vs-experiment`; the test pins those
  defaults too.
- `st-other-routes` follows SIGMA-TA as merged (`md test-area`, PR #85, 2026-11-30).
- Numbers (2026-12-05, branch `docs/methods-guide-numbers`): σ against ThermoML for the six OPLS-AA/PF liquids in
  `st-overview` and `st-vs-experiment` (C9F20 as the mean of the three runs that agree); the C8F18 box fit and costs
  in `st-slab-size`; the seven replicas and the C9F20 outlier in `st-error-bars`; the start reruns in
  `st-slab-build`; the reviewer checks' answers in `st-vs-experiment`. Next: the second 2x-thick and 3x-area C8F18
  runs (both running on 2026-12-05) in `st-slab-size` and `st-vs-experiment`.

## DOCS-MD-1: Methods-guide chapters on MD force fields and MD basics · done 2026-11-30 (PR #82); its numbers in-PR 2026-12-05 (branch `docs/methods-guide-numbers`)
Brandon (2026-11-29) agreed to extend the methods guide with the MD force fields and the MD basics. Follows DOCS-ST-1
(PR #78; this branch is based on it).
- In the PR (branch `docs/methods-md-forcefields`): two new families of `chem/method_guide.py`, before "Surface
  tension from MD". **MD force fields** (7 entries): `mdff-overview` (choosing one; the per-system rules: coverage
  before writing, one force field per system, one mixing rule and 1-4 scaling, defaults per class from benchmarks),
  `oplsaa`, `oplsaa-pf` (W&J types, the published groups, coverage 29/93 σ liquids and 384/3,857 PFAS-set molecules,
  the refusals and why, the default's fallback, `--fccf-torsion`), `openff-sage` (AM1-BCC; NAGL planned),
  `gaff2` (out for perfluorinated chains), `md-rigid-uff` (the steered pull), `md-water-ions`. **MD basics**
  (7 entries): `md-ensembles`, `md-thermostats`, `md-timestep`, `md-equilibration`, `md-long-range`,
  `md-precision`, `md-block-averaging`. Use-for / avoid-for lines for the force fields (`DECISIONS`); see-also links
  from the surface-tension entries and `uff`; a link in the Simulate dock; pointers from ENGINES.md and
  FORCEFIELDS.md. 29 new references, checked against Crossref on 2026-11-29. Tests: `tests/test_method_guide.py`
  (the families, lookups, links, CLI width; the stated defaults against `md.forcefield`, `md.liquid`,
  `md.long_range`, `md.openmm_*`, `md.lammps`), `tests/test_gui_method_guide.py` (the Simulate dock's link).
- Found while checking the text against the code and the papers (not fixed here):
  1. **Träg & Zahn's GAFF2 refit is a torsion refit** (their abstract: torsions, tested on fluorinated monolayers, no
     liquid density), but SIMULATE_DESIGN.md (§9 table, lesson 7), `md/forcefield.py`'s docstring and ENGINES.md
     ("Hook for refits") say it goes through `--overrides`, which replaces only Lennard-Jones parameters. The guide
     says the hook could carry an LJ refit, not theirs.
  2. **Pádua 2002's title is wrong** in FORCEFIELDS.md (ref. 8) and `md/oplsaa_pf.py` (`REFERENCES["padua2002"]`,
     written into README.txt): Crossref has "... Hydrocarbon-Fluorocarbon Diblocks and Perfluoroalkylbromides", not
     "... and perfluorinated n-alkanes".
  3. **The 19-24 % gauche from Raman is not C6F14's.** Borodin, Smith & Bedrov 2002 (abstract) give 7.2 % gauche
     for C6F14 with OPLS-AA and 15-18 % with their own force field for C5F12-C7F16; the 19-24 % comes from D-LAM
     Raman bands of liquid C9F20-C20F42. `Runs/ff-chain-2026-11-29/report.md` and the brief compare 7 % with 19-24 %
     for C6F14 as if measured on it. The guide states it as the abstract does.
  4. FORCEFIELDS.md's first paragraph says `oplsaa-pf` does not cover ethers; it covers open-chain perfluoroethers
     (Black et al. 2017) and refuses the others (hydrofluoroethers, ring ethers).
  5. No water model exists in QuantaBench's MD yet (pure-liquid slabs; pulls in vacuum); the guide's water entry
     says so and gives the ions that are typed. NAGL charges are design only (SIMULATE_DESIGN.md §9, v2).
- Brandon's answers (2026-11-30): as for DOCS-ST-1, the 2026-11-29 σ-against-ThermoML numbers are not quoted yet
  (`oplsaa`, `oplsaa-pf`, `md-block-averaging` say it qualitatively); findings 1 (the GAFF2 `--overrides` text) and 2
  (Pádua's title) go to the small fix PR of 2026-11-30. Updated to SLAB-START-1 as merged (#77): `md-equilibration`
  (the melt-and-cool stage, the isotropy check, the guard), `md-precision` (the frame check beside σ); the test pins
  the anneal stage lengths, the random orientation and the guard.
- Numbers (2026-12-05, branch `docs/methods-guide-numbers`): `oplsaa` and `oplsaa-pf` (σ against ThermoML, the box,
  the `wj2001` C8F18 slab), `md-timestep` (the 2 fs runs; the pre-flight thresholds, pinned by the test),
  `md-equilibration` (the start reruns), `md-precision` (single-precision frame-check offsets), `md-block-averaging`
  (the replicas). Next: `md-water-ions` when an aqueous setup lands.

## USER-GUIDE-1: A task-oriented User guide in Help · in progress (the format, the viewer and chapters 00 and 10: PR #84; chapter 60: PR #83; chapter 40: PR #81; chapter 30: PR #89; chapter 70: PR #92; all merged 2026-11-30; chapters 20 and 50: PR #96, 2026-12-02; chapters 25 (recipes) and 35 (molecular dynamics) and the pictures: in-PR 2026-12-24, branch `docs/user-guide-recipes`)
- **Brandon, 2026-12-02:** screenshots in chapters 20 and 40, once the app's windows settle (#81 Q4, #84 Q3): done
  2026-12-24, by a script (`scripts/user_guide_shots.py`; run it again when a dock changes and look at every picture);
  chapter 60 names GitHub issues and links the developer documents (done, the 2026-12-02 follow-ups).
- **2026-12-25, an audit after the 36 merges of 2026-12-24:** every feature of that day against the guide (a recipe with the
  window and the command, a picture, the menu paths, an entry in Find a property). The menu paths were read from the built
  window's actions and all matched; the Tools and View lists of chapter 20 were the old ones. Added: two recipes (a force field
  that fits, the methods section), six pictures, the Tools windows' table, the hydrofluoroethers, the solvation and
  water-surface folders' files; one wrong command fixed (`columns --with`). FIND-1: three entries more, two stale "not in
  QuantaBench" lines gone. **Open:** six pictures have no method in the script (binding, bonds, isotherm, pka, structure,
  surface-activity); no picture yet of the viscosity plot, of Look up measured values (it needs the network) or of the
  solvation and water-surface set-ups.
Brandon (2026-11-29) agreed to a User guide beside the Methods guide (DOC-1): the Methods guide says what the methods
are, the User guide how to use the app.
- **Format** (fixed, so chapters can be written in parallel): one Markdown file per chapter in
  `src/quantabench/user_guide/`, `NN-slug.md` with NN = its `order`, starting with a `---` header of `title`, `order`
  and `keywords`. Links: other chapters by file name (`40-your-computers.md#section`), `#section`, `methods:KEY` for a
  Methods guide entry, repository files relative to the folder (`../../../docs/INSTALL.md#updating`, opened on
  GitHub), web pages, pictures in `img/`. One link per line. `quantabench.user_guide`'s docstring has the rules.
- **Loader** (`quantabench.user_guide`, no Qt): `list_chapters()`, `get(name)`, `search(text)` (title > keywords >
  section heading > text, one hit per section, with a snippet), `resolve`/`links`, `problems()` (what the tests
  check), `text()` (the CLI). Help search (UI-10) indexes the chapters through `list_chapters()` / `search()` and opens
  a hit with `MainWindow.show_user_guide(chapter, anchor)`.
- **Viewer:** Help > User guide... (`gui/user_guide_window.py`; keymap action `help.user_guide`, no default key):
  table of contents with each chapter's sections, search box, the chapter rendered by `QTextBrowser.setMarkdown`, links
  followed in the window or opened in the Methods guide or the web browser, Find in page with every match highlighted
  (Ctrl+F: `help.guide_find`, now shared by both guide windows). `quantabench-cli guide [CHAPTER] [--search TEXT]`.
- **Chapters planned:**
  - 00 about this guide (done) and 10 getting started (done in this PR);
  - 20 a tour of the workspaces (done, PR #96);
  - 30 running jobs (the job dialog, the queue, resuming, the review; JOBS-PROGRESS-2; done, PR #89);
  - 40 your computers: machines, workers, budgets (PR #81);
  - 50 settings reference, generated from the Settings dialog and `settings.py` (a script and a staleness test, as
    `scripts/write_methods_doc.py`; done, PR #96: `scripts/write_settings_doc.py`, `tests/test_settings_doc.py`);
  - 60 troubleshooting (done, PR #83);
  - 70 files and formats (what QuantaBench reads and writes, the run folder and project layouts; done, PR #92).
    Follow-up (2026-11-30): chapter 10's Where files live links to it, and `test_public_text.py` keeps home folders
    with a name in them and Tailscale addresses out of every chapter (Brandon: no exact paths of his system in the
    guide; the chapters give each OS's own locations, `%APPDATA%` and `~`).
- Left for later: a default key for Help > User
  guide... (needs-Brandon: F1 stays the Methods guide's).

## ENG-3: Engine follow-ups · ready (the robustness part done 2026-11-22: PR #41, and ENG-3b PR #49)
- `vibrations.from_hessian(...)`: make the second half of `analyze()` public so `qm.vibrations_from_hessian`
  stops duplicating it (see the QM builder's suggested signature in DEVLOG 2026-11-01) · done 2026-11-28 (PR #69).
- QM charges (MBIS/Löwdin) as an option for the exported conformer charges (extxyz, LAMMPS data).
- Surfaces: a color bar in the 3D view; split A₊/A₋ at the V = 0 line instead of per vertex · done 2026-12-15
  (branch `feat/eng-3-followups-2`: `surfaces.signed_areas`; the panel's "Color bar in the 3D view").
- `doctor`: probe the Psi4 environment for the pint/qcelemental break and missing dftd3/dftd4 · in-PR 2026-12-05
  (DOCTOR-1).
- tblite on Windows: document or support running QuantaBench inside the conda env that has tblite-python.
- GBSA as a user choice (factories accept `solvation_model`; BuildConfig always uses ALPB). The xtb program
  stops with "not parametrized" for GBSA ethanol/octanol/ethyl acetate (GFN1 also DMF, hexane): fall back to
  ALPB with a note, as tblite does. · done 2026-12-15 (branch `feat/eng-3-followups-2`: `BuildConfig.solvation_model`,
  `build --solvation-model`, Refinement > Solvation model and the job dialog; the xtb program's fallback is noted
  per molecule).
- GIPF statistics at 0.001 au as well (the Murray-Politzer literature convention; `qm_surf_*` is at 0.002 au,
  Spartan's surface, recorded as `qm_surf_iso_au`). Water HF/6-31G*: σ²tot 478 (0.002) vs 345 (0.001). · done 2026-12-15
  (branch `feat/eng-3-followups-2`: `*_iso001` columns, `surfaces.gipf_at_literature_iso`; HF/def2-SVP water from
  the QM tests' cubes: 437 vs 315, the same 0.72 ratio).
- Psi4 log: write the MBIS free-atom and finite-field SCFs to a second output file, so cclib can re-import
  `<id>_qm_log.out` (today it stops at the free-atom UKS "Beta Occupied" block).
- Review 2026-11-01 leftovers (robustness) · done 2026-11-22 (PR #41;
  `quantabench.proctree`, docs/ENGINES.md "Programs never outlive QuantaBench"):
  - Windows: every program `run_program` starts (and tblite's CPCM helper) is created suspended, put in a
    kill-on-close job object of its own, then resumed; lanes are in a kill-on-close job of their parent. A hard GUI
    or CLI crash ends them all; a cancel ends the whole job (also children whose parent has exited).
  - `wsl:` programs: wsl.exe (and its helpers) are in the job; inside WSL a guard script kills the program's process
    group on WSL's hang-up or when wsl.exe's stdin (the lifeline) reaches EOF, and what the program left in its group
    when it ends (CREST's xtb after a cancel; ENG-2's note).
  - Version probes (`--version`, `python -c "import psi4"`, g-xTB's start check, `lmp -h`) write to temporary files and
    kill the whole tree: bounded by their timeout whatever a launcher's child does with the output.
  - The conda scan takes the newest version (conda-meta, nothing runs), not the first environment alphabetically.
  - The GUI builds its window without probing (`external.deferred_probes`); a worker probes the versions not cached
    on disk yet and relabels the engine lists.
  - Already done by SCRATCH-1 (2026-11-13): failed-run scratch folders go 3 days after their process ended.
  - ENG-3b · done 2026-11-22 (PR #49; Brandon, 2026-11-22: "Please also build this
    watchdog for MacBook"): native programs on Linux and macOS run under the same lifeline guard, so a GUI or CLI
    killed outright (SIGKILL, a crash) takes them along; the usage meter samples the guard's largest descendant.
  - Still open: a process that starts its own session (setsid, a daemon) is outside the guard's group (neither CREST
    nor xtb does).
- MOPAC COSMO: energies step as surface segments switch (CF3COO⁻ in water: finite-difference forces off by
  0.3 eV/Å at h = 1 mÅ); consider running MOPAC frequencies in the gas phase automatically.

## GPU-LABEL-1: Say what GPU each engine can actually use · done 2026-11-30 (PR #87; the refusal of "On (require it)" without a GPU: JOBS-PROGRESS-2)
Brandon (2026-11-30) asked why Settings and the status bar said there was no GPU on the Windows workstation while MD
runs were using its Radeon. They reported only PyTorch's device, and the "QuantaBench" launcher's `.venv` has PyPI's
CPU build of PyTorch ("QuantaBench (AMD GPU)"'s `.venv-rocm` has AMD's ROCm build). The MD engines reach the GPU in
their own processes: OpenMM through its conda environment (OpenCL, CUDA, HIP), LAMMPS through its GPU package.
Brandon approved honest labels, one per engine:
- **ML potentials (PyTorch):** the GPU PyTorch sees in this environment, or "CPU in this environment (PyTorch
  2.15.0+cpu, a CPU build); the "QuantaBench (AMD GPU)" launcher can use the AMD Radeon RX 9060 XT" (the other
  environments are found through `launchers.find_variants`, their PyTorch read from `torch/version.py`: nothing is
  imported). The tooltip points to ENV-1.
- **MD (OpenMM)** and **MD (LAMMPS):** the GPU, the platform (OpenCL, CUDA, HIP, Metal) and the precision (FP64 yes or
  no; for LAMMPS the GPU package's precision), from this machine's profile (`machines --refresh` records OpenMM's
  platforms, `machines --bench md` the `lmp -h` packages). No GPU context is opened for a label. The GPU's name comes
  from the Windows registry (OpenMM's AMD OpenCL device is "gfx1200").
- Done: `quantabench.gpu_use` (the lines and a one-line summary); Settings > Compute > GPU (three lines, then "PyTorch
  GPU" and "PyTorch device", whose empty list says why), the status bar ("GPU: AMD Radeon RX 9060 XT for MD · ML
  potentials on the CPU"), Tools > Hardware report, the job dialog (a note under its GPU choice), the Machines dock's
  Hardware column, `doctor` ("GPU use" under PyTorch; `--json` has `gpu_use`), `machines`. The CPU-build note no longer
  says to install AMD's wheels over `.venv`; it names the GPU launcher when there is one. The machine profile records
  `torch_environments` and `gpu_adapter` (older files load without them).

## ENV-1: One launcher; GPU machine-learning stages run in the GPU environment by themselves · in progress (PR 1 done 2026-11-30, PR #90; PR 2a, GPU lanes, and PR 2b, the rank step, frequencies and one app, in review 2026-12-02; Brandon 2026-11-29, asked to build it 2026-11-30)
- **Brandon, 2026-12-02 (#94/#99's questions):** benchmarks record their environment and "On (require it)"
  fails the rank step and frequencies too (done, the 2026-12-02 follow-ups). Hand check: re-measure
  `aimnet2@cpu` on the workstation from `.venv` once no MD run has its GPU (the stored one may be `.venv-rocm`'s).
Brandon (2026-11-29) agreed that having to choose between the "QuantaBench" and "QuantaBench (AMD GPU)" launchers is
awkward, and asked for this item.
- Today, on the Windows workstation: `.venv` holds PyPI's CPU build of PyTorch (faster for CPU work: MMFF, xTB, dxtb;
  PERF-1) and `.venv-rocm` AMD's ROCm build for machine-learning potentials on the Radeon GPU, each with its own
  launcher (`launchers.py`, `cli_shortcuts.py`). A job uses the PyTorch of the process it runs in, so the user picks
  the environment by picking the launcher. MD's GPU engines already run in their own conda environments, whichever
  launcher started the app.
- Plan: one launcher (the `.venv` one). A stage that wants a GPU PyTorch (AIMNet2, MACE, dxtb on the GPU, when the
  device planner, SCHED-3, chooses the GPU for it) runs in a helper process started with the GPU environment's
  interpreter, with the same inputs, run folder and result format; one helper per batch, kept alive across molecules
  (importing PyTorch per molecule would cost more than the work), as the tblite CPCM helper does. The environment is
  found and probed once and shown by `doctor` and the Machines dock; without it, the stage runs on the CPU with a note.
- The same on Linux (a CUDA or ROCm environment beside the CPU one); macOS needs one environment (MPS is in the
  standard build).
- To decide when it is built: whether to keep the second Start-menu entry for a release or two; how a GPU helper
  shares the GPU with MD runs (the planner's device ledger, SCHED-3 PR 2).
- **PR 1 (2026-11-30):** `quantabench.gpu_env` finds the GPU environment (another `.venv-*` of the checkout with a ROCm
  or CUDA build, read from `torch/version.py`; or `QUANTABENCH_GPU_ENV_PYTHON`) and gives a run the device
  "gpuenv:cuda:N" when this environment's PyTorch has no GPU (`device_for`: `pipeline.run`, `jobs.run_resumable`'s
  one-process loop, a lane whose device is "auto"). `run_molecule` then computes on the CPU and sends the refinement
  with an ML potential (AIMNet2; dxtb only with dxtb GPU = on) to `chem.gpu_worker`: a helper process started with the
  GPU environment's Python, this checkout's code first on its path, kept for the run's molecules and ended with the
  run (or after 15 idle minutes, or with this process: a kill-on-close job on Windows). Pickled frames on its
  stdin/stdout; it refuses to start when its Python, RDKit or QuantaBench version differs. The refined positions,
  conformers and notes come back; the result's `device` is the helper's, and a note names the GPU environment.
  Fallbacks to the CPU here, with a note: no GPU environment, an MD run (OpenMM, LAMMPS on the GPU) on this computer,
  a helper that did not start or crashed ("On (require it)": an error instead). Settings > Compute > GPU environment
  (Auto / Off), `ResourceSettings.gpu_env` / `BuildConfig.gpu_env` (a resource field: a worker uses its own),
  `build --gpu-env`. The ML line says so ("AMD Radeon RX 9060 XT through the GPU environment (.venv-rocm, ...)";
  the status bar "... for ML potentials and MD"); `doctor` has a "GPU env" line that starts the helper for a moment;
  the job dialog no longer refuses "On (require it)" when the GPU environment will run it.
  Decisions taken for Brandon to confirm: both Start-menu entries stay for now; the helper is not used beside an MD
  run on this computer (no sharing until the ledger).
- **Brandon's answers (2026-11-30):** the second Start-menu entry stays for now, but the goal is one app, not the
  QuantaBench environment split across two versions of it: PR 2 ends with "QuantaBench (AMD GPU)" gone and
  `.venv-rocm` kept only as the helper's environment (made by the setup script, no launcher, no Start-menu entry).
  Under the hood there stay two environments, because PyPI's CPU build of PyTorch is about 17 times faster for CPU
  math than the ROCm build (PERF-1). PR 2's order: GPU lanes first, then the rank step and frequencies in the helper.
  Beside an MD run: the helper is not used, and (with JOBS-PROGRESS-2's follow-up) a helper left from earlier
  molecules ends as soon as an MD run is found, so its GPU context and memory go back to the MD run.
- **PR 2a (2026-12-02, GPU lanes):** when this environment's PyTorch has no GPU, a lane spec's "gpu"/"gpuK" items
  and `plan_auto`'s GPU lane are lanes in the GPU environment (device "gpuenv:cuda:N", `gpu_env.lane_device`): the
  lane computes on the CPU and sends its ML refinements to a helper of its own, which ends with the lane's work
  (`lanes._close_gpu_helpers`; a lane may end with a hard exit, which skips atexit). Lane texts say "cuda:0 in the
  GPU environment". With the GPU environment off (or none) a "gpu" item is still an error, now saying why; "not
  detected yet" is unchanged. dxtb gets CPU lanes unless dxtb GPU = on (then one lane, as before). The GPU lane's
  verdict reads the GPU environment's benchmark: `<method>@gpuenv:cuda:N` (new: `machines --bench` in an
  environment without a GPU times the GPU environment's GPU through the helper, `profile.bench_devices`), else
  `<method>@cuda:N` (measured in `.venv-rocm` from its own launcher), against `<method>@cpu`
  (`profile.device_keys`/`throughput_key`; the speed-aware lanes' seeds read the same keys). The test suite sets
  `QUANTABENCH_GPU_ENV_PYTHON=off` (conftest), so no test starts a helper on a real GPU from a checkout with a
  `.venv-rocm`.
- **PR 2b (2026-12-02, stacked on 2a; the rank step, frequencies, one app):** on a "gpuenv:" run the rank step's
  AIMNet2 single points (`rank.compute`'s `remote_energies`: all the pool's geometries in one request, the helper's
  `aimnet` version in the engine record; not when the refinement was AIMNet2, whose energies are the ranks) and the
  vibrational analysis of an engine without a plugin (AIMNet2; dxtb with dxtb GPU = on: `vibrations.analyze` with the
  same options, its `VibrationalResult` back, `pipeline._keep_frequencies`) go to the same helper (requests
  "energies" and "frequencies", `gpu_worker.energies_here`/`frequencies_here`). `pipeline._in_gpu_env`: no GPU
  environment, an MD run on the GPU (the helper ends too), a helper that cannot start or crashed, or a step that
  failed there: a note naming the step, and it runs here on the CPU (also with "On (require it)", as these steps fall
  back in-process when the GPU fails). One app: `launchers.app_variants` leaves out the GPU environment (a `.venv-*`
  with a ROCm or CUDA build beside one without), so `quantabench-cli shortcuts` (and so the setup script) makes no
  "QuantaBench (AMD GPU)" launcher and removes the one an earlier version made (Start menu and Desktop);
  `QuantaBench.bat rocm` is gone. The texts that named that launcher (the ML line's hint, `resources.cpu_build_note`,
  the install script, the user guide, INSTALL) name the GPU environment and its setting instead. Also fixed: the
  Windows shortcut script removed shortcuts on `shortcuts --remove --dry-run`.
- **Not yet:** the device planner (SCHED-3) and the job dialog's device times with the GPU environment; Linux (a
  CUDA/ROCm env beside the CPU one) untested. Open from PR 2a: `aimnet2@cpu` in the workstation's registry may have
  been measured in `.venv-rocm`, whose CPU math is ~17x slower (PERF-1); re-run `machines --refresh --bench aimnet2`
  from "QuantaBench" (when no MD run is on the GPU) so both numbers come from the one launcher.

## TEST-WIN-1: The full suite on the workstation: failures that are not the code's · ready (the first bullet done 2026-11-27, PR #64; the memory-guard bullet done 2026-11-30, PR #76; the MOPAC and offscreen-GUI bullets and the test_gui flake in-PR 2026-12-05; open: the GPU-probing tests)
Found 2026-11-22 (ENG-3), each also on `main`:
- `test_eng_mopac.py::test_real_pipeline_native_cosmo` leaves this process's tblite CPCM helper running (it lives
  until exit, `chem.cpcm_worker`), so the 14 `test_lanes.py` tests that check for no child processes fail after it
  when the real MOPAC is installed. Close the helpers at the end of that test, or count them out in `lane_processes`.
  **Fixed (PR #64):** `lane_processes` leaves out this process's own CPCM helpers.
- The same two real-MOPAC tests miss their reference values with MOPAC 23.2.5 (water polarizability 1.347 vs
  1.259 Å³; the COSMO pipeline's 3.22 vs 3.0 ± 0.2).
  **Fixed (2026-12-05, branch `fix/test-win-1-mopac-refs-gui`):** not a version change (every build is 23.2.5) nor
  the input: the references came from conda-forge's linux-64 build, whose TDHF POLAR prints a lopsided tensor (water
  in its principal axes: 0.385 a.u. above the diagonal, 0 below) with a low average: water 1.259, methanol 2.99,
  benzene 10.02, PFOA 15.07, C8F18 14.38 Å³, against 1.347, 3.218, 10.354, 16.798, 16.125 from win-64's and
  osx-arm64's symmetric tensors. MOPAC's finite-field `STATIC` gives the latter in both linux-64 and win-64 (to
  1e-4; BLAS is not the cause: linux-64 with MKL or OpenBLAS prints the same). `eng_mopac` now checks the tensor:
  more than 0.5 % off symmetric (linux-64: 1.9-14 %; the others < 0.02 %) and the polarizability comes from a
  STATIC job, with a note. The references are 1.347 and 3.22 ± 0.03 on every OS. Values from Windows and macOS
  are unchanged; any table made on Linux before this has polarizabilities 3-11 % low.
- With `QT_QPA_PLATFORM=offscreen`, `tests/test_gui.py` crashes the process (access violation in pyvistaqt's
  `QtInteractor` initialize); with `PYVISTA_OFF_SCREEN=true` as well, 3 tests that need a rendered view fail. RUNBOOK
  or conftest could say how to run the suite there.
  **Fixed (2026-12-05, same branch):** conftest sets `PYVISTA_OFF_SCREEN=true` when `QT_QPA_PLATFORM=offscreen`;
  `test_gui.py`'s Esc test skips without a 3D view and the measurement check is left out there (now 2 tests needed
  it; their windows were left open on failure, and the process then ended with 0xC0000409). RUNBOOK says how to
  run the suite on the workstation. Also the Windows CI flake in
  `test_surface_preview_survives_list_selection_and_selection_resets_on_build` (`assert 57 != 57`, #94's merge run):
  timing. Only the selected molecule's result stays in memory, so after the Surface Builder closes, the other
  molecule's result is read off the GUI thread and the view keeps the slab until then; the test now waits for it
  (with a 1.5 s read the old single `processEvents()` failed every time, the wait passed).
- `test_vibrations.py` (3) stop at the memory guard late in a full run (2.9 GB in use against a 2.8 GB budget); alone
  they pass. Also `test_properties_solvent.py` (2), `test_pipeline.py::test_gfn1_xtb_real` and
  `test_spectra_panel.py::test_pipeline_frequencies_and_qm_trace` (the full runs of 2026-11-24 and -27: budgets
  1.5-3.3 GB, the auto budget being the workstation's available memory, against 3.4-4.0 GB in the pytest process).
  **Done (PR #76, 2026-11-30):** conftest's autouse `_memory_guard_sees_a_fixed_machine` pins what the auto budget sees
  (`memory_guard.available_gb` -> `TEST_AVAILABLE_GB`, 64 GB); explicit budgets are still judged against the real
  resident memory. Reproduced on the workstation with a plugin that reports 1 GB available and a 3.4 GB process: 6 of
  these tests fail on `main`, none on the branch.
- Found 2026-11-30 (GPU-LABEL-1): with the `qb-openmm` environment installed, three tests run the real OpenMM platform
  probe, which opens GPU contexts (it ran for some seconds beside an MD run before it was stopped):
  `test_gui_engines.py::test_settings_engines_tab_round_trip_and_detection` (Detect now), and `test_profile.py`'s
  `local_profile` and `machines --refresh` tests. Stub `openmm_engine.probe_platforms` in them (or in conftest, with an
  opt-in for `test_md_openmm.py`'s real runs) so the suite never touches a busy GPU.
- `test_gui_workspaces.py::test_switching_shows_each_workspaces_docks` ended the process with an access violation when all
  the GUI test files ran before it in one offscreen process on the workstation; alone, or after half of the files, it
  passed. **Fixed (in-PR 2026-12-24, branch `fix/dock-tab-crash`):** a native stack (`SetUnhandledExceptionFilter` and
  `RtlCaptureStackBackTrace` through ctypes) showed `QWidget::ensurePolished` reading a null child inside
  `QMainWindowTabBar`'s destructor. Qt 6.12's `QWidgetAnimator` makes its geometry animations children of the tab bar and
  reacts to their `destroyed` signal by showing the other tab bars, so a bar that is deleted before its animations walks
  through its own half-deleted children. The animations are there with dock animations off too (with no duration), so
  UI-1's `setAnimated(False)` was only half of it. `gui.workspaces.TabBarGuard` deletes a bar's animations when its
  deferred delete arrives. It can happen in the app itself, not only in the tests.

## MEM-1: Memory on the workstation · done 2026-11-22 (PR #48); the `.wslconfig` written on the workstation 2026-11-23
- Done (PR #48): `auto` lane plans are capped by the memory available at the plan less 2 GB, not only 0.75 x the RAM
  (DEVLOG 2026-11-22).
- needs-Brandon: a `.wslconfig` (`%UserProfile%\.wslconfig`; it takes effect after `wsl --shutdown`, which stops every
  WSL and Docker job), so the WSL VM (CREST lanes, their /dev/shm folders, Docker) never takes more than 12 GB:
  `[wsl2]` `memory=12GB`, `swap=4GB`; `[experimental]` `autoMemoryReclaim=dropCache` (the documented default, written
  out so a later WSL does not change it unseen). Written on the workstation 2026-11-23.
- Ideas, not done: CREST's /dev/shm choice could also require Windows' own free memory (it checks WSL's MemAvailable,
  which counts up to the VM's cap); a Psi4 job's memory could be capped at the lane's share when it starts.

## VAL-1: Validation tooling against Spartan · done 2026-11-05 (the 300-molecule run is done; three data questions need-Brandon)
Done (docs/VALIDATION.md):
- Spartan wide table: `inchikey`, `canonical_smiles` of the structure as Spartan drew it (formal charges from
  its bond orders), `structure_charge` + `charge_check`, `spartan_solvent` as QuantaBench's name
  (`spartan_solvent_raw` keeps `WASSER`), and one row per ambiguous structure (`label_resolved` empty,
  `label_source` = ambiguous, `cas_candidates`).
- `quantabench-cli sample`: reproducible validation set stratified by cohort x charge class (300, seed
  20261105), DFT-water first within a stratum, spread over size bins, AIMNet2's elements, <= 60 heavy atoms.
- `quantabench-cli validate`: joins by InChIKey / canonical SMILES / stereo-free InChIKey with a CAS
  cross-check; gas vs PM6, water vs DFT-water, solvation shifts flagged as mixed levels; N, MAE, RMSE, MSE, r,
  ρ, fit and outliers per pair, cohort and charge class; validation.csv, join.csv, summary.csv, report.md,
  parity plots.
Open (needs-Brandon):
- Re-import the 1,067 documents (`import --wide`) so every row has its keys, the ambiguous structures their
  rows and the charge check (the staged table predates them: 504 rows have no key from their `smiles`).
- Spartan's charge does not fit the drawn structure for some ions (C3A sample: 12 of 47, cations calculated as
  -1, phosphate dianions as -1); recalculate them or leave them out (the sampler does).
- The default sample has 237 molecules with PM6 and 64 with DFT-water but only 1 with both: DFT-water exists
  almost only for the charged cohorts, which have no PM6. Decide whether to add PM6 (or gas DFT) for those, or
  sample `--require dft` separately for the water comparison.
- Run the 300 in the gas phase and in ALPB water at GFN2-xTB (and AIMNet2), then `validate`. **Done
  2026-11-05:** grid workstation + MacBook, gas 18 min, water 21 min, 298/300 ok in both phases. Findings and fixes are
  in VAL-3.

## VAL-3: Follow-ups from the 300-molecule validation run · in progress
- Done:
  - Ion dipoles about the centre of mass in the Spartan import (Spartan's are about its frame origin; up to
    10.5 D off).
  - tblite's electronic dipole stored for every conformer.
  - At Spartan's own geometries, GFN2/ALPB matches B3LYP/C-PCM water dipoles to 0.41 D for anions
    (r 0.997) and 1.9 D for cations (`scratch/dipole_fixed_geom.py` on the workstation). The remaining 4.2 D MAE comes
    from the conformer each program picks.
  - 2026-11-06 (branch `feat/conformer-compare`; docs/VALIDATION.md, "VAL-3"): `quantabench-cli conformers compare`
    matches two programs' conformers. It reads Spartan documents or imports and QuantaBench run folders, uses a
    symmetric RMSD with the PFAS sibling-group factorization, torsions and stereo, and a GFN2 common level for
    search vs ranking. Results are in `Runs/conformers-compare-2026-11-06`.
    - C3A/C3B water ions: the conformer explains 88 % of the 4.35 D gap (GFN2 at Spartan's lowest geometry: 0.52 D).
      The cause is mostly ranking (38 of 55): GFN2/ALPB puts Spartan's B3LYP-lowest 11th of about 33.
    - QuantaBench's search is also short at its own level: Spartan's pool has a GFN2-lower conformer in 49 of 61
      ions, 14.8 kJ/mol lower on average. That conformer's dipole is 6.2 D from Spartan's.
    - Essential 76 (gas, 63; a new QuantaBench run with `--refine-top 5`): 8 have the same lowest conformer; the
      cause is mostly search (35 of 55). The 1.28 D gap is 37 % conformer; GFN2 is +0.76 D above ωB97X-D.
- Open:
  - Spartan's Est. DFT documents of TFA and PFPrA hold one conformer each, an anti acid (17-19 kJ/mol above syn at
    GFN2). Recompute them, or leave them out of the VAL-2 pairs; the VAL-2 pilot used these geometries.
  - Conformers, from `conformers compare`:
    - Refine more than 5 MMFF94s conformers for ions in water. The gas-phase force field ranks the pool, and the
      GFN2-lower conformers Spartan has are lost there. Try `--refine-top 20`, CREST in ALPB, and MMFF ranking with
      a solvent term, then rerun the comparison.
    - Done 2026-11-07: which level ranks the conformers for the QSAR descriptors. Brandon (2026-11-07): don't try to
      match Spartan exactly; many of his Spartan runs used methods without a dispersion correction (plain B3LYP,
      PM6), so Spartan's ranking is a reference, not the target.
      - The DFT conformer test (docs/VALIDATION.md, "DFT conformer test"; `Runs/dft-test-2026-11-07`):
        - Ions: the 10 worst. Pool: Spartan's, QuantaBench's and CREST's lowest 3 plus GFN2's best of Spartan's
          pool, 7-10 conformers per ion at common GFN2/ALPB geometries.
        - Levels: ωB97X-D, B3LYP-D3(BJ) and B3LYP with def2-SVP in PCM water; 168 + 22 Psi4 single points, 7.7 h
          on the workstation.
      - Dispersion does not explain it. D3(BJ) moves dE(Spartan's pick − GFN2's pick) by +10 kJ/mol of 68.
        ωB97X-D prefers Spartan's pick in 7 of 9 ions (B3LYP-D3(BJ) 6, plus 3 ties). No DFT level puts GFN2's pick
        lowest in any ion.
      - The GFN2 − DFT gap: Hamiltonian +39 kJ/mol, ALPB vs PCM +20. GFN2's picks pack anionic O against chain F
        (O···F < 2.6 Å) in 7 of 9 ions.
      - Decision: for ions in water, re-rank a diverse pool with DFT in PCM; GFN2's ranking and GFN2 Boltzmann
        averages are not defensible. DFT's lowest sits at GFN2 rank 2-6 (median 5), so the pool must not be
        GFN2's lowest few.
    - For the QSAR run's ions, build the DFT re-ranking:
      - A pool step that keeps folded and extended conformers from RDKit and CREST, 6-10 per ion. Then
        `--qm wb97x-d/def2-svp` (or `b3lyp-d3bj/def2-svp`, 30 % cheaper, same ranking to 2.6 kJ/mol) with
        `--qm-top N` in water.
      - Every descriptor from the QM-lowest conformer: today only `qm_*` follows it, and the xTB descriptors stay at
        GFN2's lowest.
      - Cost: 4-27 min per conformer on a 4-thread lane on the workstation (30-54 heavy atoms). The QSAR list has about 590
        molecules that are charged as drawn (largest fragment; median 26 heavy atoms, 90th percentile 46): at ~8
        conformers and ~5 min each that is roughly 400 lane-hours, a few days on the workstation + MacBook.
    - RANK-1 (done 2026-11-08, branch `feat/rank1`; docs/VALIDATION.md, "RANK-1"; `Runs/rank1-2026-11-08`): a
      cheap ranker against the DFT references, as single points at the references' geometries.
      - Sets: the DFT test's 9 ions (79 conformers), a holdout of 8 smaller ions (52 conformers, new ωB97X-D/PCM
        single points on the MacBook), and Spartan's 962 conformers of the Essential 76 neutrals (gas, ωB97X-D/6-31G*).
      - Candidates: GFN2 (gas, ALPB, CPCM, GBSA, CPCM-X), GFN1, GFN-FF, g-xTB (official v2.0.1 build), AIMNet2, PM7,
        PM6-D3H4X, MMFF94s, gas + ΔG_solv composites, HF-3c and r2SCAN-3c in PCM.
      - Ions: no cheap method reproduces ωB97X-D/PCM. The closest: g-xTB gas + a GFN1/GFN2 CPCM (ddX) solvation
        term, within 4 kJ/mol of DFT's pick in 13-14 of 17 ions (holdout 7/8), mean regret 2-3 kJ/mol, ~0.1 % of the
        DFT cost. GFN2 in any solvent model is no better than a random pick (4/17), and its 6 kcal/mol window drops
        DFT's lowest in 6 of 17 ions.
      - Neutrals (gas): AIMNet2 is the best cheap ranker (45/53 within 4 kJ/mol; GFN2 36, random 25); their dipoles
        barely depend on the conformer (0.3-0.4 D).
      - O···F: GFN2, PM7 and PM6-D3H4X put conformers with short anionic O···F contacts 15-21 kJ/mol per contact too
        low (Rg held fixed; holdout 10-16); g-xTB + CPCM and B3LYP-D3(BJ) do not.
      - Reference check: r2SCAN-3c (5 test ions) and ωB97X-D/def2-SVPD (2) in PCM agree with each other better
        than with ωB97X-D/def2-SVP. The def2-SVP levels favour compact conformers (+12 to +16 kJ/mol per Å of Rg
        relative to r2SCAN-3c). Against r2SCAN-3c, g-xTB + GFN1-xTB CPCM picks within 4 kJ/mol in 5 of 5 ions
        (ωB97X-D/def2-SVP 4 of 5, GFN2/ALPB 0 of 5). Recommended ranker for ions: g-xTB gas + GFN1-xTB CPCM ΔG_solv.
    - RANK-1b (done 2026-11-08, branch `feat/rank1b`; docs/VALIDATION.md, "RANK-1b"; `Runs/rank1b-2026-11-08`):
      RANK-1's rankers on Brandon's non-fluorinated handbook molecules and a matched PFAS control, one protocol
      (QuantaBench + Spartan pools, GFN2 re-optimized in the phase, 7 diverse conformers), r2SCAN-3c references in
      the gas phase and IEF-PCM water.
      - Sets: 12 hydrocarbons, 28 polar organics (C4A/C4B/C5A) and 20 matched C1A PFAS, gas and water; 2 usable
        C6A ions + 6 derived baseline ions (C4A carboxylates and ammoniums), water. RANK-1's PFAS ions (5 test + 8
        holdout, 52 new r2SCAN-3c points) for context. 1,079 Psi4 single points, ~31 lane-hours, 4.4 h on the workstation +
        MacBook; 10,218 cheap single points.
      - GFN2's failure is not fluorine-specific for neutrals but its size is for ions. Neutrals: GFN2/ALPB picks
        within 4 kJ/mol in 12/12 hydrocarbons, 16/28 polar organics and 14/20 PFAS in water (polar − PFAS: −0.13
        [−0.40, +0.15]). PFAS ions: 0/13, regret 36 kJ/mol, 1.6x a random pick's (O···F −17 ± 2 kJ/mol per contact
        at r2SCAN-3c). Baseline ions: 4/8, regret 4.5 kJ/mol, about a random pick's.
      - The rankers generalize to neutrals: gas, g-xTB 40/40 and AIMNet2 39/40 baseline (18/20 PFAS); water,
        g-xTB + CPCM(GFN1) 38/40 (19/20). On the 8 baseline ions g-xTB + CPCM(GFN1) picks 5/8 (PFAS ions 12/13):
        flat pools, and the electrostatics-only PCM reference favours extended chains (MMFF94s 7/8).
      - r2SCAN-3c agrees with ωB97X-D/def2-TZVP on 8 neutrals (ρ 0.98, MAE 1.1 kJ/mol). def2-SVP favours compact
        conformers without fluorine too: +7.8 ± 1.0 kJ/mol per Å of Rg for baseline ions against +15.0 ± 2.4 for PFAS
        ions (PCM), +3.7 ± 1.9 for neutrals in the gas phase (against def2-TZVP).
    - Follow-up of RANK-1b: a reference with non-electrostatic solvation (SMD, or IEF-PCM + cavitation/dispersion) for
      surfactant-like hydrocarbon ions, whose pools are flat; until then no cheap ranker is judged on them.
    - RANK-2 (done 2026-11-11, branch `feat/rank2`; docs/ENGINES.md "The rank step" and "g-xTB"; docs/VALIDATION.md,
      "RANK-2 integration check"): the rank step in the pipeline (`chem/rank.py`, `pipeline._rank_step`).
      - `rank_method` (BuildConfig, settings `build.rank_method`, `build --rank`, `grid build`, worker configs, the
        GUI's Conformer ranking page): `auto` (default), `refine`, `gxtb+cpcm`, `gxtb`, `aimnet2`, `aimnet2+cpcm`,
        `qm`. After refinement (RMSD pruning only), single points of every refined conformer at the rank level; the
        rank window (`rank_window_kj`, 30), order, Boltzmann weights and `kept[0]` use them, so every descriptor
        follows the rank level. `auto`: in water `gxtb+cpcm` > `aimnet2+cpcm` > `refine`; in the gas phase `aimnet2`
        (its elements, charge, closed shell) > `gxtb` > `refine`; explicit levels fall back to `refine`; all noted.
      - The default is `auto`; old run folders resume unchanged as `refine` (`jobs.LEGACY_DEFAULTS`), and a change of
        either rank field is a config mismatch.
      - g-xTB (`chem/eng_gxtb.py`): program entry `gxtb`, v2.0.1 builds pinned by SHA-256 (Windows, Linux, macOS
        arm64 and x86-64), the build recorded per molecule and in telemetry; the installers fetch it.
      - Checked: the rank code path reproduces RANK-1b's g-xTB + CPCM(GFN1), g-xTB and AIMNet2 picks in 196 of 196
        molecule-levels (relative energies to 2e-9 kJ/mol).
      - Open:
        - The macOS arm64 build of g-xTB v2.0.1 lacks `libgcc_s.1.1.dylib`: `install_macos.sh` now copies
          conda-forge's; report it upstream (Brandon) or wait for a fixed release. Until a machine has it, `auto`
          there ranks water runs with AIMNet2 + CPCM.
        - The CPCM term is most of the rank step's cost (about 0.5-0.9 s per conformer on one thread for 20-40
          atoms, about the GFN2-xTB/ALPB refinement's own time for PFAS ions). Options: fewer conformers into the
          rank step (the refinement window as a loose pre-filter, e.g. 60 kJ/mol), the gas-phase wavefunction as
          the CPCM SCF's guess, or more threads per lane for tblite.
        - A two-level rank: DFT (r2SCAN-3c in PCM, once the QM stage runs -3c methods) on the conformers within the
          cheap ranker's window only; `qm` today ranks every pooled conformer.
        - g-xTB as a refinement engine (v2.0.1 has analytic gradients); not needed for ranking.
        - Settle the cost estimate of the rank step in the review (`advisor.RANK_SP_S`) from run telemetry.
      - For the QSAR ions: g-xTB + CPCM ranks all. Where DFT quality is needed, DFT re-ranks the conformers within
        20-30 kJ/mol of its lowest, in PCM at r2SCAN-3c or with a diffuse basis, not at def2-SVP. First, a random
        ~10 % check subset (~80 lane-hours at r2SCAN-3c) measures the agreement on the real list.
    - Settle the conformer reference for PFAS ions (from RANK-1): ωB97X-D/def2-TZVPD or DLPNO-CCSD(T) PCM single
      points on 29811-19-6, 61119-62-8 and 75032-81-4, where ωB97X-D/def2-SVP and r2SCAN-3c disagree. That is about
      40-60 lane-hours; ask before starting.
    - Follow-ups of the DFT test:
      - Done in part 2026-11-08 (RANK-1): def2-SVPD on 2 test ions (3793-74-6, 29811-19-6). It moves ωB97X-D toward
        r2SCAN-3c (MAE 16 to 8 kJ/mol on 29811-19-6).
      - DFT optimizations of a few GFN2 picks, to see how much of their penalty is geometry.
      - Done 2026-11-08 (RANK-1): GFN2 overbinds anionic O···F-C contacts, −18 ± 2 kJ/mol per contact with
        compactness held fixed (test ions; holdout −10 ± 3). Open: DFT optimizations of a few contact-rich GFN2
        picks, to separate overbinding from the strain DFT single points see at GFN2 geometries.
      - 67940-02-7: Spartan computed the drawn sulfonamide-NH2⁺ tautomer, 183 kJ/mol above the amine-protonated one
        (ωB97X-D/PCM). Leave it out of the dipole comparison or re-protonate it; its 11.5 D gap is the proton, not
        the conformer.
    - Run the comparison on the CREST runs (`Runs/crest-2026-11-06`) once CREST works there. In the first MacBook
      runs, 18 of 20 molecules fell back to RDKit (`crest` exited with code 1).
  - `validate --boltzmann`: compare `dipole_debye_boltz` with a Boltzmann average over Spartan's DFT conformers
    (the `*_DFT_Top5` documents hold 5 per molecule).
  - The same fixed-geometry test for the gas phase against PM6 (r 0.62-0.67; C1B 0.18). It should show whether
    PM6 or the conformer is the cause.
  - GFN2's LUMO sits about 5.5 eV below PM6's and its HOMO 1.1 eV below, so its gap is 4.4 eV smaller
    (r 0.80-0.88). Document this as a systematic offset for QSAR: use the values as correlated descriptors,
    not as absolute values.
  - The Psi4 B3LYP subset on QuantaBench geometries (VAL-2) closes the loop on method vs geometry.
- Done 2026-11-06: the 300 rebuilt with 0.3.0.dev3 (`Runs/validation-2026-11-06`, the workstation OpenBLAS tblite 12x1 +
  MacBook, work sharing on): gas 7.1 min, water 7.2 min (Nov 5: 18 and 21); the machines finished within 1 s and
  12 s of each other; 298/300 ok in both phases. Validated against the v6 Spartan import (14,150 wide rows; the
  771 `MoleculeN` rows of v5 are gone):
  - CPK, like with like: gas vs PM6 area MAE 13.7 Å² (r 0.982), volume 6.7 Å³ (r 0.985); water vs B3LYP/C-PCM
    (MMFF geometry) area 7.9 Å² (r 0.996), volume 2.0 Å³ (r 1.000, slope 0.998). What is left is geometry.
  - `sasa_A2` (now the real solvent-accessible area) vs CPK area: correlation r 0.960 gas, 0.978 water (it is a
    larger surface, MAE ~200 Å² by design).
  - Dipoles, HOMO/LUMO/gap and polarizabilities are identical to Nov 5 to the reported digits (deterministic across
    lane layouts and the BLAS change); `dipole_debye_best` is now the GFN2 dipole: gas vs PM6 MAE 1.41 D (r 0.65),
    water vs B3LYP 4.35 D (r 0.84).
- Done 2026-11-06 (areas and volumes, from Brandon's screenshots of Spartan's Preferences):
  - Spartan's CPK area and volume are the union of spheres with its VDW Radii table (carbon 1.92 Å vs Bondi's
    1.70). `cpk_area_A2` / `cpk_volume_A3` reproduce CPKAREA to 0.5 % and CPKVOLUME to 0.1 % (60 C3A B3LYP
    documents); Bondi radii give −6.8 % volume, RDKit's `volume_A3` −4.1 %.
  - `sasa_A2` used FreeSASA's ProtOr radii, 0 for non-protein atoms: fixed (Bondi + 1.4 Å probe).

## VAL-2: ωB97X-D/def2-SVP vs Spartan for the 76 PFAS · tooling merged 2026-11-06 (branch `feat/val2-essential76`); the runs needs-Brandon
- The QM stage reproduces Spartan's level (Spartan used 6-31G*: run `wb97x-d/6-31g*` too). Compare
  dipoles, polarizabilities, 0.002 au volumes/areas and ESP extrema with Spartan's exports; recommend a
  default level for the 4,700-PFAS descriptor run with timings (PFBA anion: ~4.5 min on 2 threads with
  PCM, cubes and finite-field α).
- Done 2026-11-06 (docs/VALIDATION.md, "VAL-2"):
  - The Essential 76 documents are a multi-step conformer search (MMFF -> DLFF03 -> Spartan's neural-network
    ωB97X-D/6-31G* geometry DLFFG1 -> ωB97X-D/6-31G* single points -> DLXD2XV ranking): 63 of 76 completed
    (1,006 conformers); 13 failed (I, Si, P, a Na salt: outside Spartan's neural networks; PFOS drawn as the
    anion, calculated as neutral). Spartan's ωB97X-D/6-31G* values are gas-phase energies and dipoles per
    conformer. HOMO/LUMO, ESP extrema, density-surface area/volume and EST_POLARIZ at that level exist for one
    molecule (perfluorooctane, a C-PCM water optimization), in all 1,067 documents.
  - Import fixes: `MoleculeN` labels resolved by structure (76 wide rows, not 847); the Est. DFT rows'
    ωB97X-D/6-31G* SCF dipole (`QM_DIPOLE`) as `dipole_debye` + `qm_dipole_level`; their best row by
    `POSTENERGY`; `validate` pairs `qm_dipole_debye` with that level (`gas_dipole_qm_vs_dlxd2xv`).
  - Pilot at Spartan's geometry (TFA, PFPrA, triflic acid, PFHpA): Psi4 = Spartan to 5e-5 Eh (exact integrals)
    or 4e-4 Eh (density fitting) and 0.001 D. Timings scale as nbf^2.5. In PCM water, the finite-field α is three
    quarters of the cost.
  - QM stage fixes found on the way: scratch cleaned after a failed free-atom SCF; `run_driver` stops a driver
    that hangs after writing its result.
- Open (needs-Brandon): run the stages in `scratch/val2/run_val2_<windows machine>.ps1` (and `run_val2_mac.sh`) when the workstation is
  free, then pick the default level from the report.
- Open (code): an option to compute the QM polarizability in the gas phase (analytic) when the SCF is PCM, or to
  skip it. Under PCM it is about 70 % of the QM stage, which takes the 4,700 run from about 1-2 weeks on the workstation in
  water to about the gas-phase cost.
- Open: the full import's wide table (`spartan-qsar-v5`) has 771 `MoleculeN` rows from the Essential 76
  conformer documents. Re-import with this branch. Spartan reference values for HOMO/LUMO, ESP and areas at
  a DFT level exist only at B3LYP/6-311+G** C-PCM (the charged cohorts); a Psi4 B3LYP/6-311+G** PCM run at
  Spartan's geometries would compare those (needs ESP/density-surface pairs in `validate`: QSAR_ELPOT_MIN/MAX,
  QSAR_ELPOT_AREA/VOLUME, polar areas vs `qm_surf_*`).

## SETTINGS-1: A settings dialog as detailed as Spartan's Preferences · in progress (Surfaces & radii, Display 2026-11-06; Compute, Build defaults, Lookups, the follow-ups and Controls (UI-9) done 2026-11-22: PRs #40, #45, #46, #51, #50); the Machines tab in-PR 2026-12-15
Review of Spartan '24's eleven tabs: Brandon's Claude Doc "Spartan Preferences review and QuantaBench settings plan".
Rule: a setting that changes a computed value is a science setting (`jobs.SCIENCE_FIELDS`, sent to grid
workers by `dist.worker.validate_config`); display settings never rename or rescale exported columns.
- Done: **Surfaces & radii** (Spartan's Settings > Surface and VDW Radii): radii set, 111-element table with
  per-element values, SASA probe (`settings.surfaces`).
- Done: **Display** (Document), 2026-11-06: energy and relative-energy units (kJ/mol by default, kcal/mol, eV,
  hartree), significant digits and number style (`settings.display`, `quantabench.units`). Applied to the conformer
  table, the molecule list, the info and thermochemistry text, the energy windows (stored in kcal/mol, exact until
  edited: `gui.energy_widgets.EnergySpinBox`) and the Surfaces panel. Exports keep `_kcal`, `_eV` columns. Left:
  reaction-energy units (nothing computes reaction energies yet); the CLI's printouts and the Properties page's
  raw descriptor list keep the column units; orbital energies stay in eV.
- Next, one tab per change, each with a GUI test like `tests/test_gui_settings_surfaces.py`:
  - **Compute** (Spartan's Jobs): an Expert box hiding the lane spec, GPU linear algebra and dxtb-on-GPU; a
    "N cores, M logical" line. Done 2026-11-22 (PR #40): *Molecules at once* (Automatic, one at
    a time, N) and the Expert box's lane spec edit this machine's one spec (`Settings.lanes_for`, as the Machines dock
    and the job dialog); the tab's per-machine changes are stamped for the SyncThing merge. Not science settings.
  - **Build defaults** (Settings > Import Filters, Conformer Rules): strip water, HCl and named counter-ions
    before the largest-fragment rule (science settings); a ring-conformer option for the RDKit search. Done
    2026-11-22 (PR #45): `strip_water`, `strip_acids`, `strip_counterions` (names of
    `standardize.NAMED_COUNTERIONS`) and `ring_conformers` ("normal" | "thorough": twist-boats of six-membered rings,
    Spartan's "Thorough"), all science fields, off/normal by default; `build --strip`, `--ring-conformers`. Open:
    whether salts should keep their counter-ion as a separate entry (the settings plan's question).
  - **Lookups** (Databases, URLs): URL templates with `%inchikey`, `%inchi`, `%cas`, `%smiles`, `%name`
    (PubChem, NIST WebBook by CAS, nmrshiftdb, EPA CompTox), opened from the molecule list; PubChem cache folder
    and maximum age; a folder of reference tables with experimental values. Done 2026-11-22
    (PR #46): the templates (`settings.lookups.urls`, `quantabench.lookups`), the molecule list's right-click
    *Look up* menu, the cache folder and maximum age (`lookups.pubchem_cache_dir`, `pubchem_max_age_days`). Left: the
    folder of reference tables; the nmrshiftdb2 template (its documented 13C JCAMP export) is not checked against
    the site.
  - **Follow-ups** (Brandon, 2026-11-22; done 2026-11-22, PR #51): salts as separate entries
    (`counterion_entries`, `chem.salts`: K-PFOS gives PFOS⁻ and K⁺, linked by `counterion_of`; no new counter-ion
    names); Automatic lanes never above the physical cores, typed specs up to the logical threads with a note;
    `twist_boat_seeds` (Thorough ring conformers, default 20 after a 45-molecule check, an advanced science setting).
    Waiting for Brandon: Spartan's NMR URL template for the nmrshiftdb2 lookup.
  - **Machines** (Available Servers, Embedded Server): the `dist` settings (workers, port, bind, token), now
    only in settings.json. In-PR 2026-12-15 (`feat/settings-machines-tab`, `gui.settings_machines`): *Known
    computers*, read only, from the registry, the workers' status files and the typed addresses (no worker asked, no
    probe; this computer's row follows Compute's lanes and priority before OK); *Worker addresses* (`dist.workers`,
    a red row is not saved); *Listen on* and *Port*; the shared token, hidden until *Show the token* (*New token...*
    asks first, saved on OK); the away times (`dist.away_after_s`, `away_running_after_s`, `rejoin_wait_s`). All
    shared values: nothing per machine, nothing stamped. Questions for Brandon: should the page also edit other
    computers' split and budget (the Machines dock's today); should *Listen on* take a typed address (shared, so it
    would apply to every computer; one per computer needs a new per-machine table); should *New token...* also
    restart this computer's worker, as Check for updates does; a Copy button for the token?
- Later: **Molecule display** (default 3D style, atom labels such as charges and exposed area, surface style; the
  radii set for space-filling and the charge-ESP surfaces, which use Bondi now), **Toolbar** (after UI-1),
  **Miscellaneous** (CSV decimal separator and line endings for Excel, an HTTP proxy for lookups).

## Platform and multi-machine track (plan: docs/PLATFORMS.md)

### WIN-2: xtb and MOPAC on Windows disagree with the Linux reference values · in-PR 2026-12-05 (xtb fixed 2026-11-05; MOPAC with TEST-WIN-1)
- First full run of the external-engine tests on the workstation (2026-11-05, conda envs `qb-tools`/`qb-psi4` from
  `install_windows.ps1 -WithEngines`): 4 failures, all values the program prints, not QuantaBench's math:
  - xtb 6.7.1 (conda-forge win-64 build of 2026-06-10): water GFN2 dipole z -0.332 e·Å instead of -0.474
    (`test_eng_xtb.py::test_real_singlepoints_match_xtb_printout`); water in water `gfn2_dipole_debye` 2.032
    instead of 2.546 (`test_real_properties_water_in_water`). Energies and forces passed.
  - MOPAC 23.2.5: PM7 water `pm7_polarizability_iso_A3` 1.347 instead of 1.259, methanol 3.22 instead of
    3.0 ± 0.2 (`test_eng_mopac.py`); heat of formation, dipole, HOMO/LUMO and COSMO area/volume passed.
- xtb: **fixed 2026-11-05.** xtb writes `"program call"` with raw Windows backslashes, so `xtbout.json`
  was invalid JSON. Dipoles and gaps fell back to the charge-only values. `eng_xtb.read_xtbout` now escapes
  them, and the xtb tests pass on the workstation.
- MOPAC: open. On the workstation, MOPAC 23.2.5 prints `ISOTROPIC AVERAGE ALPHA = 9.09001 A.U.` for the test's water,
  where the reference output has 8.49573: a version difference in TDHF POLAR, not a parsing problem. Record
  the version that produced the reference and make the test version-aware. Until then, don't mix MOPAC
  polarizabilities from different versions in one QSAR table.
  **Resolved 2026-12-05 (TEST-WIN-1):** a build difference, not a version one; linux-64's POLAR was the wrong one
  (finite-field STATIC agrees with win-64 and osx-arm64), and `eng_mopac` replaces a lopsided POLAR tensor by STATIC.

### PLAT-1: First run on the MacBook · done 2026-11-06 (the GUI by hand needs-Brandon)
- INSTALL.md's macOS steps on the MacBook: `doctor --bench`, full suite, `pytest -m external` with
  `envs/tools.yml` + `envs/psi4.yml`, GUI by hand (HiDPI picking, trackpad pinch/rotate, dark mode).
  Record chip, cores and RAM in PLATFORMS.md section 2, and anything that breaks as new items.
- 2026-11-06: full suite and `-m external` done over SSH (PLATFORMS.md section 5: 841 passed; the real failures
  were fixed on `fix/macos-checks`, except LAMMPS, which needs `pip install mpich` on the MacBook, and MOPAC's
  polarizability, WIN-2). AIMNet2 on `mps` checked against the CPU. Left for Brandon: the GUI by hand.

### PLAT-2: macOS in CI · done 2026-11-06 (green on all three OSes; MOPAC's polarizability is WIN-2)
- `macos-14` is in the CI matrix as non-blocking (2026-11-04). Make it green, then required. Add a second
  workflow job: micromamba `envs/tools.yml` + `envs/psi4.yml` on ubuntu-latest and macos-14, then
  `pytest -m external`.
- 2026-11-05: `.github/workflows/external-engines.yml` does the second part (weekly, manual, and on pushes
  touching engine code). Left: watch the first runs and make macos-14 required in `ci.yml`.
- 2026-11-05: first green CI on all three OSes (also fixed: Qt xcb libraries on Ubuntu, `Get-FileHash` under
  pwsh-launched Windows PowerShell, long runner hostnames, Psi4 needs `libxc-c<7`). External engines: Ubuntu
  green; on macos-14 two MOPAC checks fail: the PM7 polarizability is 1.347 Å³ for water (1.259 on Linux,
  from MOPAC's own .out) and 3.22 for methanol (3.0 ± 0.2), while heats of formation, dipoles and orbital
  energies match. Compare the osx-arm64 MOPAC build/version and its POLAR output before relaxing the tests.
- 2026-11-06: GitHub stopped running `macos-14` after 2026-11-05 19:15 UTC (jobs cancelled in 2 s,
  "configuration 'macos-14-arm64-us-default' is not supported"); both workflows now use `macos-15`. The GUI
  tests now run on macOS too (they had always been skipped there for want of `$DISPLAY`). MOPAC: the
  MacBook (OpenBLAS) and the workstation (MKL) both print 1.347, the cloud's Linux build (MKL) 1.259, all 23.2.5 build 0,
  so BLAS is not the cause: the Linux build differs from the macOS and Windows builds.

### DIST-1: Machine capability report and weighted chunks · done 2026-11-05
- `doctor --json` gains engines, external programs (versions), and `--bench` throughput per engine
  (molecules/hour for a fixed PFAS set). Write it to `machines/<hostname>.json` in the settings folder
  (synced, so every machine sees the others).
- `build --chunk-weights auto` (and the GUI) splits a list in proportion to those throughputs.
- Acceptance: tests for the report schema and the weighted split (deterministic, stable when the list grows).
- 2026-11-05: `dist.profile` (registry in `<settings>/machines/`, `quantabench-cli machines [--refresh]
  [--bench METHODS]`), `dist.plan` (`--chunk-weights 3,1 | name=3,... | auto`), weights stored with the run.
  Same-machine parallelism too: `dist.lanes` (`build --lanes auto | N | gpu:1x4,cpu:5x2`); the workstation: MMFF 3.7x,
  GFN1-xTB 3.45x with lanes.

### DIST-2: `quantabench-cli worker` over Tailscale · done 2026-11-05 (the workstation + MacBook run needs-Brandon)
- Small HTTP/JSON service (stdlib or one light dependency) bound to the Tailscale interface only, with a
  token from settings: submit, status, cancel, list. Each job runs through `jobs.run_resumable` into the
  worker's own run folder under the synced Runs folder (one writer per run folder). Version/commit check;
  environment fingerprint in `summary.json`.
- Windows firewall rule for the Tailscale interface; `caffeinate -i` on macOS while busy; pause switch.
- Acceptance: two workers on one Linux box in tests (localhost), submit/cancel/resume; a manual
  the workstation + MacBook run (needs-Brandon).
- 2026-11-05: `dist.worker` + `dist.client` (`grid machines|build|status|cancel|merge`), docs/WORKERS.md
  (firewall rule, Task Scheduler and LaunchAgent autostart). Left: the two-machine run over Tailscale.

### DIST-3: Machines dock and "Run on" routing · done 2026-11-16 (the dock; Run on: UI-5b, PR #18)
- Machines dock (status, load, engines). The job dialog's resources get "Run on: this machine / <worker> /
  auto"; auto picks by engine availability and throughput.
- 2026-11-05: minimal Machines dock (registry, worker status on demand, this computer's lane plan). Left:
  the "Run on" choice, which belongs in UI-5's job dialog.
- 2026-11-16: Run on in the job dialog (UI-5b): this computer, Auto, or a worker; see UI-5b.

### MON-1: Live machine metrics while jobs run · done 2026-11-09 (branch `feat/machine-monitor`; the Mac's temperatures need-Brandon: `brew install macmon`)
Brandon (2026-11-09): "during the submit job page, we could monitor other PC metrics like what the current actual
thread speed is and the temperature of the PC."
- Done: `quantabench/sensors.py` (`read()` never raises, about a second at most; `Monitor` samples in a thread),
  per OS: Windows performance counters through ctypes (Task Manager's effective clock, per logical CPU; GPU Engine
  and Adapter Memory) + LibreHardwareMonitor's web server (`/data.json`: CPU Tctl/Tdie and package power, GPU
  temperature, clock, power, VRAM); macOS macmon (a kept-running `macmon pipe`); Linux cpufreq, hwmon, RAPL, amdgpu
  sysfs, nvidia-smi; WSL2 says the sensors are on the Windows side. `quantabench-cli monitor` (`--per-cpu`, `--json`,
  `--worker`, `--set`), a Sensors section in `doctor`, the GUI's machine monitor strip in the Pipeline dock (this
  computer and the workers, sparklines, colours by threshold), `GET /v1/sensors` on workers (and `sensors` in
  `/v1/info`; older peers answer 404 and are left alone), `settings.sensors` with per-machine entries. Run timings:
  job table schema 5 adds the clock, CPU temperature and power, and GPU utilization, temperature and power to the
  60 s load samples; `timings` prints them per run with a likely-throttling flag (docs/ENGINES.md, Live machine
  metrics; UI_PLAN.md, job monitor).
- Checked on the workstation (2026-11-09, from a scratch copy, LHM's web server already on): every metric but the fans
  (LHM reads 0 RPM on all of the ASUS B650E's headers); effective clock 4.9-5.0 GHz at idle against a 4,701 MHz
  base, CPU 52-58 °C, 62-83 W, RX 9060 XT 36 °C, VRAM 2.0/15.9 GB; a read takes 25-50 ms (the first 0.3 s). The
  WMI namespace `root\LibreHardwareMonitor` is absent there, so only the web server is used.
- Left:
  - needs-Brandon: `brew install macmon` on the MacBook (not installed on 2026-11-09; the Mac reports utilization
    and RAM until then), then check the parser against its real JSON (`macmon pipe -s 1`; the fields the parser
    expects are in docs/ENGINES.md) and restart the worker so `/v1/sensors` includes temperatures.
  - Fans on the workstation: the board's fan headers read 0 RPM in LHM; HWiNFO may read them, LHM may need a newer version.
  - With UI-5's job monitor dock: per-job markers on the sparklines, the run's own CPU share next to the machine's,
    a throttling banner during a run (UI_PLAN.md).
  - Use the sensor columns in the CREST cost-model fit (SCHED-1): leave out or down-weight runs flagged as
    throttling or busy.
  - Intel hybrid CPUs (P- and E-cores) and multi-GPU machines: the strip shows the GPU with the most memory only.

### DIST-5: Speed-aware lanes at the end of a batch · done 2026-11-05 (the workstation measurement needs-Brandon)
- `lanes auto` for AIMNet2 on the workstation gives 1 GPU lane + 4 CPU lanes, and the GPU is ~10x faster per molecule.
  Lanes pull molecules first-come, so near the end of a batch a CPU lane can start a molecule the GPU lane
  would have finished long before; for a small batch the run can end up slower than the GPU lane alone.
  Use each lane's measured time per molecule: when the queue is shorter than (slow lane's time / fast lane's
  time), leave the rest to the fast lanes. Measure on the workstation with 8, 50 and 500 PFAS.
- 2026-11-05: `dist.speed` + `run_parallel`. A free lane leaves the next molecule when the lanes >= 1.5x
  faster, simulated taking the queue in order (each molecule to the one that finishes it first, from when
  each is free), would finish all of it before this lane finished that one. Speeds are seconds per atom per
  (device, threads), measured, else the registry benchmark scaled to the run, else unknown (no holding).
  Only ready lanes (or first starts, <= 60 s) are counted on. On by default (`resources.speed_aware_lanes`,
  `build --[no-]speed-aware-lanes`, Settings > Compute). Simulated (tests/test_speed.py, GPU 5 s and CPU 50 s
  per 20-atom molecule, lanes ready after 4-6 s, benchmark-seeded), makespan with / without / GPU lane alone:
  8 PFAS 46 / 54 / 46 s, 50 PFAS 196 / 204 / 256 s, 500 PFAS 1804 / 1804 / 2506 s. With 10-40-atom molecules
  and 10 % scatter it never ended later than either; with the benchmark ratio 10 % off and 20 % scatter it
  lost up to ~25 % against the GPU lane alone on single 8-molecule runs, never on average.
- Left (needs-Brandon): the real measurement on the workstation. In PowerShell, from the repo with this branch, with a
  PFAS CSV (`pfas.csv`, a SMILES column; add `--smiles-col` if needed) and an empty folder for the runs:
  ```
  quantabench-cli machines --refresh --bench aimnet2          # seeds: aimnet2@cpu and aimnet2@cuda:0
  quantabench-cli lanes auto --method aimnet2                 # expect gpu0 + 4 CPU lanes, speed-aware on
  foreach ($n in 8, 50, 500) {
    Get-Content pfas.csv -TotalCount ($n + 1) | Set-Content "pfas_$n.csv"
    foreach ($run in @(@("on", "--lanes", "auto", "--speed-aware-lanes"),
                       @("off", "--lanes", "auto", "--no-speed-aware-lanes"),
                       @("gpu", "--lanes", "gpu:1x4"))) {
      $t = Measure-Command { quantabench-cli build --file "pfas_$n.csv" --method aimnet2 --out dist5 $run[1..($run.Count - 1)] |
                             Tee-Object -FilePath "dist5_${n}_$($run[0]).log" | Out-Host }
      "$n $($run[0]) $([math]::Round($t.TotalSeconds, 1)) s" | Add-Content dist5_times.txt
    }
  }
  Get-Content dist5_times.txt
  Select-String -Path dist5_*.log -Pattern "Speed-aware lanes|Lane speeds|Molecules per lane"
  ```
  Record the 9 wall times here. If `on` is slower than `gpu` at 8 PFAS, compare the `Lane speeds` line
  (measured) with the benchmark ratio `aimnet2@cuda:0` / `aimnet2@cpu` in `quantabench-cli machines`: the
  8-molecule case relies on that ratio, since the CPU lanes never run a molecule there.

### SCALE-1: The GUI at 14,000 molecules · done 2026-11-05 (batch memory: one follow-up)
- From the PFAS QSAR project (2026-11-05): Spartan could not take 14,000 molecules in one document, so the
  work was cut into 200-molecule batches (1,067 `.spartan` files) that now have to be recombined by hand.
  QuantaBench's engine side already runs any number in one run folder (one job table, one `summary.csv` and
  `descriptors.csv`, per-molecule folders, resumable) and, since 2026-11-05, does not keep the ensembles in
  memory. The GUI still keeps every finished molecule's full result in memory and builds one list item per
  molecule.
- To do: a virtualized molecule list (QListView + model), results kept as summary rows with the full result
  loaded from the molecule's folder on selection (small LRU cache), the conformer table and descriptors from
  `summary.csv`/the job table, and "Open run folder..." (also the 0.2 item "resume a run folder from the GUI").
- Acceptance: open a 14,000-molecule run folder in under 5 s and under 500 MB, scroll, search and select
  any molecule; a GUI batch of 14,000 runs with flat memory.
- 2026-11-05: `gui.molecule_list` (table model of light rows, search/status filter, LRU `ResultStore` of 12
  read back with `export.read_molecule`/`jobs.load_result` off the GUI thread), File > Open run folder...,
  Build > Resume run folder (stored settings, `jobs.stored_config`). Measured under xvfb on 2 shared cores
  with a synthetic 14,000-molecule folder (`scratch/make_synthetic_run.py`: real MMFF templates written with
  the engine's own writers): listed in 0.56 s, first molecule shown at 0.98 s, **+31 MB** RSS (+41 MB after
  browsing 60 molecules); search 40 ms, sort 60 ms, reading one result ~5 ms. The window itself is ~1.1 GB
  RSS before any molecule: torch (~500 MB, imported at startup by the GFN2 availability check,
  `engines.libcint_status` -> dxtb) and VTK under software OpenGL. Selecting a molecule takes ~0.4 s
  there, almost all VTK renders (~65 ms each, 3-4 per selection) under llvmpipe.
- Follow-ups: (1) a 400-molecule MMFF batch from the GUI grew RSS by 8 MB (~20-29 KB/molecule) with the
  list keeping rows only; ~5 KB/molecule of that is the light results `run_resumable` still returns.
  Let a GUI batch keep no per-molecule results at all (touches `dist/lanes.py`, after DIST-5). (2) Do not
  import torch at startup just to label GFN2. (3) One VTK render per selection instead of 3-4.
- 2026-11-05 (branch `perf/gui-startup`), same synthetic folder and machine:
  - (2) done: no torch/dxtb/tad-libcint/aimnet/ovito in the GUI process at start-up. Labels use
    `engines.available(key, quick=True)` (versions and files, `libcint_status_from_versions`); GPU list and
    the full libcint check run in a child process (`resources.detect_isolated`) whose verdict relabels GFN2.
    Idle RSS with the 14,000-molecule folder open: **1,133 -> 634 MB** (window alone 1,102 -> 602 MB). VTK
    is ~355 MB of that (libraries ~155 MB, llvmpipe context and buffers ~200 MB); without VTK ~280 MB. So
    the 500 MB target holds only without VTK under software OpenGL; on a GPU the buffers leave RSS. Check
    the number on the workstation and the Mac before deciding on more.
  - (3) done: one render per selection (was 3-9: `Plotter.reset_camera` renders even with `render=False`,
    the selection clear rendered, and pyvistaqt's `auto_update` re-rendered 5x/s while idle). Selection
    median **557 -> 224 ms**; scrolling 14,000 rows in 200 steps 10.0 -> 2.5 s. What is left of a selection
    is one render with SSAA: ~150 ms under llvmpipe, ~40 ms with FXAA (RSS about the same). Possible next
    step: FXAA when the OpenGL renderer is software (llvmpipe, WSL without GPU).
  - (1) attributed: a Log line costs ~7 KB RSS (laid-out text block, shown or not) and a GUI MMFF batch logs
    ~3 lines per molecule (~21 KB/molecule), so the log grew until its 20,000-line cap (~140 MB). Cap now
    5,000 lines (~35 MB). Still open: the light results above, and an MMFF batch imports torch at its start
    (`jobs.run_resumable` and `pipeline.run` call `resources.select_device` before knowing whether the
    method needs torch: +~500 MB for the rest of the session). Select the device lazily, or only for
    torch engines (chem/jobs.py, chem/pipeline.py).
- 2026-11-05 (branch `fix/runtime-guards`), for the 14,223-molecule split across the workstation and the MacBook:
  - `lanes auto` plans a GPU lane only where this machine's benchmark (`<method>@<gpu>` vs `<method>@cpu`)
    says the GPU is the faster lane; MacBook AIMNet2 (6,387/h CPU, 2,978/h MPS): CPU lanes only (6 x 2 with
    the default 13 threads). Without a benchmark the GPU lane as before, and the reason says so. Still to check: a lanes benchmark on the Mac
    (`machines --bench aimnet2` with `--lanes`), since 1 MPS lane + 4 CPU lanes might still beat 6 CPU lanes
    if MPS and the CPU do not contend (the rule compares one lane with one lane).
  - Benchmarks in water (`machines --solvent water`: `<method>+water@<device>`) and `--bench-set mixed`;
    readers of the keys (speed-aware lanes, `lanes auto`, grid and chunk weights) use the run's solvent.
  - Settings > Compute: memory per lane and time limit per molecule.

### IMPORT-2: Read Spartan '24 `.spartan` documents · on main since 2026-11-05 (branches `feat/spartan-import`, `feat/spartan-qsar`); acceptance pending
- A `.spartan` file is an OLE compound document with one storage per molecule (`Molecules/M0001/...`):
  `Input.gz` holds the keywords, the label (CAS number in Brandon's files), charge and multiplicity and the
  Cartesian coordinates; `PropertyArchive.gz` holds about 50 scalar properties (`PROP VALUE NAME = value`:
  energies, dipole, HOMO/LUMO, CPK area/volume, ovality, QSAR ESP areas, polarizability) and per-atom blocks
  (Mulliken/NAO/ESP charges, atomic CPK areas). Checked on the PFAS QSAR files with `olefile` (pure Python).
- To do: `chem/io_spartan.py` + `quantabench-cli import *.spartan --table out.csv` (and the GUI import),
  property names mapped to QuantaBench's columns where they match; one row per molecule and file, keyed by
  label, so all 1,067 batch files become one table.
- Acceptance: one batch's values equal Spartan's own spreadsheet export; the 76-PFAS document imports whole.
- 2026-11-05: `chem/io_spartan.py`, `import *.spartan --table/--sdf/--conformers`, GUI routing. Checked on a
  100-molecule MMFF/DLFF03 conformer-search batch (labels match its input SDF), its extracted-conformers
  document and one small conformer document. Still open: (1) a Spartan spreadsheet export with values (the
  staged `.xlsx` was empty) to compare; (2) the 570 MB 76-PFAS document; (3) a document with the QSAR
  (quantum-chemical) properties, to confirm their Spartan names/units and fill `io_spartan.COLUMN_MAP`
  (HOMO/LUMO, dipole); (4) Spartan's own rule for the atoms its conformer libraries leave out (placed here
  by a rigid fit, typically ~0.5 Å from Spartan's placement).
- 2026-11-05 (`feat/spartan-qsar`): the 129,164 molecules a full run logged as "no Input.gz" (All_Conformers,
  SemiEmp_PM6 and base documents) come from Spartan for macOS, which writes the same streams uncompressed
  (`Input`, `PropertyArchive`); both are read now and anything still unreadable is counted by reason. Rows
  carry the level of theory (`Commands`/`Calculations`) and the job status (`JobLog`); PM6/DFT HOMO/LUMO
  (hartree -> eV), dipole, ZPE, H/G corrections and entropy fill `COLUMN_MAP` (units checked against the
  output, the manual and the archive's own identities). Labels Spartan made up (`M0003`, `M0018[1]`) are
  joined to the base document by structure (`label_source` input/structure/ambiguous/unresolved); `--wide`
  writes one row per label with each level's best result under a level prefix. Staged sets: 2,750 of 2,750
  molecules read; derived rows 2,480 resolved, 120 ambiguous (6 anions of C3A_P4 under two CAS numbers each),
  0 unresolved. Still open: (5) the optimized geometry of Spartan OPT jobs (Input keeps the starting one;
  probably in `Archive.carc`); (6) ambiguous structures (an anion under the CAS numbers of its salts): share
  the result with all its labels in the wide table, or leave it out (now); (7) a full-run timing on the workstation.

### QSAR-1: The PFAS QSAR cohorts in staged batches · all 15 batches run 2026-11-11 to 14; failed molecules rerun 2026-11-17 (FAIL-1); CREST rebuild: CREST-RUN-1
Decided 2026-11-11 (Brandon): no single run over all 14,223 molecules (`data_engineering/Cohort */*.sdf`: C4A 9,052,
C1A 2,492, C5A 930, C1B 409, C4B 376, C3A 341, C2A 331, C2B 193, C3B 80, C6A 19). Batches, each analysed before
the next. Inputs and selections in `Runs/batches/<batch>/` (input.csv, selection.csv, selection.md, design.json);
scripts in `scratch/batches/` on the workstation (not in the repository).
- **Protocol** (`run_batch.ps1`, per batch `run_b01.ps1`, `run_b02.ps1`): scratch/full_run.ps1's settings (RDKit
  ETKDG 50 + MMFF94s, the 5 lowest refined with GFN2-xTB/tblite, 6 kcal/mol window, `--freq`, `--no-protonate`)
  plus `--rank auto`; gas, then ALPB water, then `pair`; `grid build --wait --machines bench-mac,local
  --priority background` (work sharing on). Each run goes to `Runs/<date>_<batch>/` with timing.txt, run.json and
  the grid logs, and ends with the batch's analysis (`analysis/report.md`). The script stops before starting when
  the installed QuantaBench has no `--rank` (exit 3) or a remote worker is unreachable or on another commit (exit
  4); `-NoRank` runs without the rank step (smoke tests), `-First N -Phases gas -Machines local` a smoke test.
- **b01-essential76** (76): every Essential 76 PFAS, as Spartan drew them (its import's canonical SMILES and R/S;
  CompTox's salt SMILES for 2806-15-7, which has no Spartan structure). Charges drawn: 75 neutral, PFOS
  (45298-90-6) as the anion; QuantaBench computes 74 neutral and 2 anions (Na removed from 2806-15-7). At pH 7
  QuantaBench's rules give 27 others charged (`charge_ph7`, a record only; notes where the rules are off:
  phosphonic acids -1/-2, fluorinated beta-diketones are enolates, the amidine is likely neutral). Flags: 13
  without a Spartan ωB97X-D reference (6 iodides, 3 silanes, 2 phosphonic acids, the Na salt, PFOS), TFA and PFPrA
  (Spartan's anti acid), 10 with R/S from Spartan's geometry, 6 that hydrolyze in water.
  `analyze_b01.py`: `validate` against the E76 import and the v6 table, `conformers compare` against Spartan's
  ωB97X-D/6-31G* conformers (gas; the 2026-11-06 common-level cache, so only QuantaBench's conformers are
  computed), the rank step's pick changes, run timings and machine sensors, flagged molecules.
- **b02-st100** (100, 20 holdout): non-fluorinated, neutral, single-component organics (H C N O S P Cl Br I Si,
  <= 40 heavy atoms) with a pure-liquid σ at 20-25 °C from PubChem/HSDB (`pubchem targets --window 20,25`, moved
  to 25 °C), liquid at 1 atm at the record's temperature, within 30 % of the Sugden parachor estimate with a
  measured density and below 65 mN/m. 199 eligible; 16 functional classes by priority, equal quotas (water
  filling), compilation-tier values first, a seeded max-min spread over σ and size (seed 20261111); 65 values from
  compilations, 22 other, 13 CHRIS. Left out: 5 suspect values (water's range, or > 30 % from the Sugden
  estimate) and 5 compounds that are gases at 1 atm (selection.md lists them). `analyze_b02.py`: σ against α, V,
  μ, area, polar area (TPSA: the protocol has no QM surfaces) and ratios; Sugden parachor and volume parachor
  (measured density); the quantum parachor σ = ((a·α + b·μ + c)/V)^4 with and without a polar-area term; 5-fold
  and leave-class-out CV on the training set, the holdout once; parity plots.
- The `gamma_25` column of the data_engineering CRC extraction (`Cohort4_Merged_Extraction.csv`) is not usable as a
  target: a text scrape of the CRC surface-tension pages matched by name prefix, which mixes γ at other
  temperatures and of other compounds, water's σ and molecular weights (not parachors). `Runs/batches/
  gamma25_check.md` has the breakdown; b02 uses QuantaBench's PubChem pull instead.
- **b01 and b02 ran** 2026-11-11 (both machines, `--rank auto`): 76/76 and 100/100 ok in both phases, 4 and 3 min
  per phase. The E76 again with 20 refined conformers (`_rt20`, the workstation alone, 12 lanes): 3.7 min gas, 4.6 min water;
  the same lowest conformer as Spartan 11/63 (10/63 with 5), search misses 18 (37), conformer dipole MAE 1.21 D (1.39).
- **Decided 2026-11-11** (Brandon): "a stratified batch of 1000", batches scheduled for the evenings.
- **The partition** (`b03_select.py`; `Runs/batches/partition/`: records.csv with every record and where it went,
  excluded.csv, partition.md): all 14,223 SD records (C6A_P1.sdf as fixed on 2026-11-11), the structure as drawn
  (canonical isomeric SMILES, R/S and E/Z from the record's 3D geometry, charges as drawn: `--no-protonate`), CAS
  ids (the title in cohorts 1-3, CAS_RN in 4-6). Left out, first reason: more than one fragment 459, elements
  outside AIMNet2's (the gas rank level) 85, unpaired electrons 11, more than 60 heavy atoms 152, refused by
  `standardize` 3, unreadable or no InChIKey 4; the same structure as a kept record 266 (computed once); already in
  b01 86 and b02 100 records (by InChIKey). Eligible: 13,057. Could still run later (a decision, in no tranche): 405
  multi-fragment records as their largest fragment, 78 with elements outside AIMNet2 only, 152 above 60 heavy atoms
  only. Seed 20261111.
  - **b03-strat1000** (1,000): proportional to cohort x charge class x size bin (<= 10, 11-20, 21-35, > 35 heavy
    atoms) with a floor of 20 per cohort x charge class (C2B, C3A and C3B anions and cations, C6A at the floor or
    whole), the rest shared in proportion, then over the size bins; a seeded shuffle per stratum. 41 anions, 44
    cations; 102 above 35 heavy atoms (flag `large_gt35`; the floors of the long cohorts push it above the ~80 of a
    proportional sample), 64 above 60 atoms, 4 above 100 (155 at most); 833 with PM6 and 50 with DFT-water values
    in the v6 table. Input order: size bin ascending, the groups interleaved, so `-First 5` is a cheap mixed smoke
    test.
  - **b04-tranche1 ... b08-tranche5** (2,411-2,412 each): the other 12,057 dealt stratum by stratum (seeded), so
    every tranche has the same mix within one molecule per stratum (C3B 4-5 each; C6A is all in b03).
  - C6A: the v6 table has no C6A rows (no Spartan document), and none of the six records fixed on 2026-11-11 joins
    a v6 row by the old or the new structure, CAS or title; b03 has all six with the fixed structures.
  - 49 records of the PFAS cohorts have no fluorine (C3A cations 32, C1A 8, C2A 8, C3B 1): fixed 2026-11-12, below.
- **Evening runs** (`scratch/batches/run_tranche.ps1` + `run_tranche.py`, `run_b03.ps1`, `start_tranche.ps1`): the
  protocol above; before each attempt the MacBook is asked and joins when its worker answers, is idle and on this
  commit, else the workstation runs alone. A deadline (default 07:00) cancels the remote shares and stops the workstation's at its next
  molecule; `-Resume` (or the same command the same day) runs only the molecules no run folder of the phase has
  finished, as a new grid in the same phase folder. Exit 0 done, 5 stopped (deadline or Ctrl+C, resumable).
  `qb_grid.py` wraps `grid build` for the deadline and the watch below. `analyze_tranche.py` (generic) writes
  `analysis/report.md` and a short `summary.md`: coverage and failures per cohort x charge class (errors grouped),
  molecule and stage times per machine and size bin from the run telemetry, machine sensors and throttling, the
  rank step's pick changes by phase and charge class, `validate` against v6 by cohort, outliers (imaginary
  frequencies, dipoles > 30 D, CPK > 15 % off Spartan or between phases, solvation energies out of range), and
  drift against b01/b02 and the earlier tranches (KS tests within fluorinated/non-F x charge class). Tested on the
  b01, b02 and E76-rt20 runs (rt20 against b01: the descriptors agree, p ~ 1; the time per molecule differs).
- **`grid build --wait` hangs when a worker goes away** (main, 27a73bd): `follow` waits for an unreachable worker
  ("may come back"). Tested with a throwaway local worker frozen mid-share (SIGSTOP, like a sleeping MacBook):
  the local share finished, the frozen share stayed `running` at 0/17, "cannot reach ... (retrying)", no return;
  work sharing cannot help (the frozen worker cannot release its molecules, and it has no rate before 3 are done).
  DIST-7 (`feat/machine-control`) handles it in the client. Until that is on the workstation and the Mac, `qb_grid.py` stops
  following once the workstation has nothing left and the remote worker has not answered for 10 min, copies what the remote
  share finished from its synced run folder (a private copy of its job table), and the next attempt runs the
  rest; the orphaned job is cancelled when its worker answers again. Tested with the throwaway worker (frozen:
  rescue on the workstation; deadline: stop and resume; Ctrl+C: stop and resume), all 30 molecules paired each time.
  Related: `grid merge --partial` and `grid status` look for a remote share's synced copy beside the grid folder
  (`<grid folder>/../<run folder>`), so with `--out <run root>/<phase>` (the batch scripts) they miss the Mac's
  folder in `Runs/` (for DIST-7).
- **Lanes:** the workstation's `auto` (`dist.machine_lanes`) gives 12 CPU lanes x 1 thread for tblite-gfn2 at every priority
  on 27a73bd (not 6 x 2); the Mac runs 10 x 1.
- **Time estimate for b03** (per-stage power laws in atoms from the b01/b02 telemetry, the Mac at 10 lanes and
  refine top 5, and the E76-rt20 telemetry, the workstation at 12 lanes; refine and rank scaled by the conformers refined;
  the 64 molecules above 60 atoms extrapolated): gas + water about 0.6 h on both machines or 1.5-1.7 h on the workstation
  alone with refine top 5; 1.2 h or 3.1-3.3 h with refine top 20. A tranche: 1.2 h or 3.1-3.3 h (top 5), 2.4 h or
  6.4-6.6 h (top 20). The slowest molecule on a workstation lane: 14-27 min (top 5), 23-40 min (top 20, near the 1800 s
  molecule time limit). b03 measures it.
- **Smoke test** 2026-11-11 (the first 5 of b03, gas, the workstation alone, background, `--rank auto`): 5/5 ok in 0.5 min
  (12 lanes; the AIMNet2 load is about 14 s per lane), the report in 0.1 min.
- Open (needs-Brandon): TFA and PFPrA (recompute Spartan's conformers or leave them out, VAL-2); whether b02's σ
  should include values of gases above their boiling point (left out now; DESC-2: Sugden reproduces them within
  0-3 mN/m and adding them moves the CV error by < 0.1 mN/m, so leaving them out costs nothing); b02's holdout
  (looked at twice: freeze the model or draw a new one); whether the excluded salts (405), the elements outside
  AIMNet2 (78) and the molecules above 60 heavy atoms (152) get a batch of their own.
- **b03 ran** 2026-11-11 19:02-19:45 (`Runs/2026-11-11_b03-strat1000_rt20`; both machines on e29f93e, refine top 20,
  rank auto, as drawn, background): gas 998/1000 in 19 min, water 997/1000 in 22 min (the estimate was 1.2 h); the
  Mac did 726 gas and 438 water molecules. Failures: 1423-20-7 (tblite SCF not converged, both phases), 94200-46-1
  (SCF, gas), 447-41-6 and 2447-54-3 (water: the process crashed twice). Against PM6 (v6, 850 molecules): dipole MAE
  0.84 D (r 0.80), CPK volume 2.2 A3 (r 1.00), area 4.6 A2 (r 0.998), HOMO 1.05 eV below (r 0.91); water dipoles
  of 25 ions against B3LYP/C-PCM 5.94 D (origin-dependent). The rank step changed the pick for 44 % (gas, AIMNet2)
  and 43 % (water, g-xTB + CPCM), anions 65-76 %. Outliers: imaginary frequencies 75 per phase (7.5 %; 60 of them
  C4A), dipoles > 30 D 49 (all ions but one), solvation energies out of range 10, best conformer not converged 3
  (C3 anions). The drift flags against b01/b02 come from their different selections. No throttling (CPU peaks 94 °C
  Mac, 90 °C the workstation). Left before the tranches: the imaginary frequencies and the four failures.
- **Structure fixes 2026-11-12** (Brandon: "Draw the PFAS part"; `scratch/batches/pfas_part_fix.py`,
  `apply_structure_fixes.py`, `verify_fixes.py`; `Runs/batches/structure-fixes-2026-11-12/`): the 49 fluorine-free
  PFAS-cohort records were PFAS salts, adducts or blends drawn as the non-fluorinated partner only (a counter-ion,
  an amine, a phosphonite); PubChem's record for each CAS gives the whole compound. In the source SD files (a
  `.bak-2026-11-12` beside each of the 14 changed files, byte-identical to the original; a `Structure_Fix` field per
  record; every other record unchanged): 44 records now carry the PFAS part (the anion of a salt, the PFAS acid's
  anion where the record was drawn as an ion, C3F7I of an adduct; 25628-08-4: PubChem's structure joins the ions into
  an ester, so the nonaflate from its title), plus the three PubChem flagged earlier: 93894-66-7 (PubChem's
  perfluoro-isooctyl structure), 165951-17-7 (GenX with dipropylamine: the GenX acid), 218462-19-2 (HFE-7000 in a
  1:1 blend with trans-1,2-dichloroethylene: drawing unchanged, a note). Left out: four UVCB records with no PubChem
  structure (68187-25-7, 160336-21-0, 65530-63-4, 65530-74-7); the copper complex 29763-53-9 stays excluded. In the
  batches (no re-deal): 41 fixed records are now the same compound as a kept record (PFBS, PFOS, PFOA and GenX
  anions, C3F7I, ...; for a stereocentre PubChem leaves open, the same constitution and protonation) and are computed
  once there; 4 rows are rewritten in place (231301-26-1 b06, 2266-82-2 b05, 93894-66-7 b04, 332350-93-3 b07); the
  tranches now hold 2,410, 2,407, 2,403, 2,408 and 2,406. b03's results for 13 of its molecules describe the old
  drawings (`b03-strat1000/superseded.csv`): the QSAR table takes them from the kept records.
- **Decided 2026-11-12** (Brandon): ids of the baseline cohorts = CAS RN (b02 ran with Spartan labels; its
  selection maps each to its CAS); keep frequencies; the packing-density coefficients stay in the public code; a
  Psi4 pass for ESP polar areas on b02, keeping TPSA too; b02 keeps the 20 % holdout (5-fold CV on the 80), the
  5 gases stay out and the 13 CHRIS values in; the excluded salts, elements outside AIMNet2 and molecules above 60
  heavy atoms get batches of their own later; the imaginary frequencies first, before the tranches.
- **b02 ESP pass** 2026-11-11 (`Runs/2026-11-11_b02-st100_esp`, `scratch/batches/run_b02_esp.ps1`; gas, the b02
  protocol plus `--qm wb97x-d/6-31g* --cubes`, both machines, 31 min; the QM stage's CPSCF polarizability was most
  of it): `analyze_b02_esp.py`, 74 training molecules, 5-fold CV / leave-class-out MAE (mN/m): Sugden (measured ρ)
  1.66; quantum parachor (Bosque α, measured ρ) 1.65 without a polar area, 1.66 with TPSA, 1.63 / 1.63 / 1.68 with
  the ESP areas at 75 / 100 / 125 kJ/mol; with the packing density 2.90, 2.87 (TPSA), 2.83-3.03 (ESP); the
  density-free ln σ regression 3.24 with TPSA, 3.09-3.25 with ESP. A polar area adds nothing measurable for these
  non-fluorinated liquids. TPSA and ESP 75/100/125 correlate at r 0.73/0.77/0.68; 29 of 74 have TPSA 0, 7/20/27
  have ESP area 0. Brandon then asked for the whole ESP distribution instead of three thresholds (2026-11-12:
  `qm_surf_esp_area_*`, `<id>_esp_profile.csv`).
- **QM-ESP options** · done 2026-11-12 (PR #3): `--no-qm-polarizability`, `--qm-properties/--no-qm-properties`,
  `--keep-cubes/--no-keep-cubes`, and the imaginary-mode steps in the Psi4 frequency path. Then the staged ESP pass over b03 (gas, `--qm
  wb97x-d/6-31g* --cubes --no-qm-polarizability --no-keep-cubes`; `scratch/batches/run_b03_esp.ps1` on the workstation) for the ESP PCA substudy,
  appended to a night's chain once this is merged.
- **b03's imaginary frequencies** (`scratch/batches/imag_look.py`, `imag_test.py`, `imag_summary.py`;
  `analysis/imag_test_{gas,water}.csv`): recomputed at the stored geometries, all 150 come back (not noise). Gas:
  55 at -20..-50 cm-1, 12 at -50..-100, 8 below -100 (water 60/11/4). The small ones sit at a residual force
  (median 0.009 eV/Å at the Hessian, the pre-optimization's fmax 0.01): tightening to 0.002 fixes about half.
  The large ones are saddles (planar NH2 on aromatic rings: 1072-67-9 -431, 634-93-5 -281, 360-97-4, 131-14-6,
  134-58-7; an aldehyde and methyl rotors): tightening leaves them, one step along the mode fixes them. Both
  (tighten, then up to 3 steps): 73 of 75 per phase become minima; the energy falls by a median 6.7 meV (gas) /
  3.0 meV (water), more than 1 kcal/mol for 12 / 6 (those moved on to a lower nearby geometry, median largest atom
  shift 0.5 Å); about 2 s per affected molecule. Left: 1121-07-9, 2809-69-0 (gas), 2101-86-2, 3862-12-2 (water),
  -22 to -36 cm-1 (near-free rotors). Now the default of the frequency step (`freq_imag_retries` 3).
- **All batches done** (2026-11-14): the five tranches of about 2,400 were re-dealt on 2026-11-12 into twelve of
  about 1,003 (b04-b15), run one or more a night on both machines, 41 to 51 min each for both phases. The merged
  table has 13,206 molecules; after FAIL-1's rerun (2026-11-17) 13,205 are ok in both phases, and the last one
  (a glycoside, fixed in PR #25) waits for its rerun. Still in no batch: the multi-fragment records, the
  elements outside AIMNet2 and the molecules above 60 heavy atoms.
- Acceptance (unchanged): one merged table for all 14,223 molecules, no manual recombination, and the overlap with
  the Spartan results compared.

### QSAR-2: Follow-ups from the 325-molecule stress sample (2026-11-05) · ready (decisions: needs-Brandon)
Fixed on `fix/stress-sample`: metal complexes refused instead of computed without their metal, Hg/Sn bonds
kept, counter-ions/charge/multiplicity/force field in the notes and `summary.csv`, SDF record errors,
`--id-col` for SD files, placeholder atoms, unphysical xTB polarizabilities, the Warp CUDA-driver line.
Still open:
- **Protonation rules on polyamines and phosphonates** (chemistry): every aliphatic amine is protonated
  independently, so piperazines and 1,4-dimethylpiperazine come out +2 at pH 7 (pKa2 about 5.3 and 3.8:
  should be +1); every P-OH is deprotonated with the 1st-pKa rule (alkylphosphonic acids pKa2 about 7.5).
  Needs a site-interaction rule (no second protonation within 2-3 bonds of a charged site) or dimorphite-dl
  as default; 77 of 325 records change charge at pH 7, most of them correctly.
- **Al3+/Zn2+ salts** (needs-Brandon): monoatomic Al3+ or Zn2+ next to organic anions (fosetyl-Al) now
  fails as a metal complex. If Brandon treats them as counter-ions like Na+, add them to
  `standardize.COUNTERION_METALS` (one line; the anion is then computed).
- **Metal complexes that need a 3D builder**: Cr(III) azo dyes have no UFF parameters (method `mmff`
  fails; xTB methods refine unoptimized ETKDG geometries). Cobalamins, carbonyls and Rh/PPh3 complexes
  drawn as ions fail by design. A route: GFN-FF pre-optimization (xtb `--gfnff`) instead of UFF, or a
  coordination-geometry builder.
- **Per-molecule time limit**: done on `fix/memory-time-guards` (2026-11-05). `resources.molecule_timeout_s` /
  `build --molecule-timeout`, default 1800 s. Lanes are killed and restarted past it. One process stops the
  molecule at its next checkpoint (best effort). The molecule is failed `time limit (N s) in <stage>`, and
  `--retry-failed` redoes it. Still open: RDKit embedding has no checkpoint (ETKDG `EmbedParameters.timeout`
  since RDKit 2024.03 would bound it in one process too).
  Done on `fix/runtime-guards` (2026-11-05): the embedding gets `conformers.EMBED_TIME_FRACTION` (1/4) of the
  limit, in one process and in lanes. RDKit's timeout ends a call with a single conformer however many it had
  finished, so one conformer is timed first and fewer are asked for when they would not fit; the timeout is
  the hard stop. Notes say when it ran out and with how many conformers. Still open: the MMFF optimization of
  hundreds of conformers of such a molecule has no checkpoint either; the pipeline could pass
  `timeout_s=confs.embed_time_limit(cfg.molecule_timeout_s)` explicitly (today: `resources.set_molecule_limits`).
- **Ids of the baseline cohorts** (needs-Brandon): cohorts 1-3 are titled by CAS number, cohorts 4-6 by a
  name that is sometimes cut off after a word, with the CAS in `CAS_RN`. `--id-col CAS_RN`
  now gives CAS ids for those; decide which the merged QSAR table uses.
- **Transition-metal spin states**: an odd-electron complex without drawn radicals is computed as a
  doublet (Cr(III) is d3, usually a quartet), with a note. Tables need optional `charge`/`multiplicity`
  columns (MoleculeInput has the fields; the CSV/Excel readers do not read them) so such records can be
  given their spin state. dxtb on that complex from unoptimized ETKDG geometries (no UFF parameters)
  ran for many minutes.
- **Broken records with radicals**: an amine-borane record is stored with a bare B (2 unpaired electrons,
  +1); it is now computed as a triplet cation with a "check the record" note. A heuristic for
  hydrogen-deficient B/N/C could fail such records instead.
- **Memory of dxtb on large molecules** (highest priority for 14,000 molecules with lanes): four processes
  were killed by the memory cgroup at 2-3.9 GB resident: the MMFF run at a 90-heavy-atom cyclic peptide and
  a +2 alkaloid in the GFN1-xTB properties step (dxtb charges/polarizability, autograd field response),
  the gfn1-xtb run on a Cr(III) azo complex, and the tblite run in that properties step. The job table recovered (crash counted, molecule
  moved last), but on the workstation with many lanes this can kill lanes repeatedly. Measure memory vs atom count and
  skip (with a note) or chunk the polarizability above a size; or use tblite's finite-field polarizability.
  Done on `fix/memory-time-guards` (2026-11-05): `chem/memory_guard.py`. The cause is dxtb's `scf_mode="full"`
  (memory goes as SCF iterations x nao²). An estimate per step is checked against a per-lane budget
  (`--memory-budget`, default available / lanes, at least 1.5 GB). Over budget, the polarizability comes from
  tblite (the same value), or is skipped with a note; a refinement that does not fit fails with the reason, or
  `auto` moves on to its next engine. Measurements are in docs/ENGINES.md. Still open: the rule under-estimates
  hard SCF cases it cannot see (closed shell with near-degenerate levels: 5.8x the neutral run for a peptide
  with two electrons removed); calibrate on the workstation's ROCm torch and on the MacBook, whose allocators may differ.
  Done on `fix/runtime-guards` (2026-11-05): the frequencies stage (`memory_guard.frequencies_plan`, one call at
  the start of `vibrations.analyze`'s Hessian step). The analytic Hessian grows as atoms x nao² (TFA anion
  353 MB, PFBA anion 1.2 GB, PFOA anion > 6 GB); over the budget it becomes finite differences (one energy +
  forces of memory, about the same time), and finite differences or IR dipole derivatives that do not fit are
  skipped with a note. Measured only up to 2 GB resident here (other agents on an 8 GB VM); the GFN2 and the
  larger points of the rule are extrapolated: check a few on the workstation and the Mac. The pipeline could pass
  `memory_budget_gb=memory_budget(cfg)` to `vibrations.analyze` explicitly (today: the lane's share through
  `resources.set_molecule_limits`, auto in one process).
- **The xTB properties step on dications** (a piperazine, +2 at pH 7) took minutes of GFN1-xTB SCF in the
  MMFF run; measure and cap its SCF iterations.
- Settings isolation: during this work `~/.config/QuantaBench/settings.json` (and `QuantaBench.conf`) were
  rewritten with test-like values (pH 0, 1 conformer, 1 K) by another process on the machine; check
  that no test or GUI path writes there when `QUANTABENCH_SETTINGS_DIR` is set.

### QSAR-3: Surface tension model on QuantaBench descriptors · first models 2026-11-13; fluorinated σ data ready (needs-Brandon: the next target)
Plan: docs/SURFACE_TENSION.md. Two targets, never pooled: pure-liquid σ at 25 °C for compounds that are liquid
there, and γ_CMC/CMC of PFAS surfactants in water.
- Data: `build --phases gas,water` on the QSAR cohorts, then on the workstation (PubChem is blocked in the cloud
  environment) `pubchem enrich RUN --validate --experimental --records experimental.csv`. Add Jasper (1972)
  coefficients (via the MIT `chemicals` package) and NIST ThermoML (free bulk download) for pure liquids, and
  curated literature γ(c) data for PFAS (Brusseau 2019 Table S1 sources), each with the same provenance columns
  as the PubChem records.
  - Done 2026-11-11: the PubChem pull is in `Runs/pubchem-2026-11-05`; `pubchem targets` makes the σ(25 °C) table
    (step 3 of the data assembly). Its first use is batch b02 of QSAR-1 (100 non-fluorinated organics, 20
    holdout), whose analysis script fits the parachor baselines and the quantum parachor.
- Baselines: group-contribution parachor and a parachor fitted on QuantaBench volumes, σ = (Pρ/M)⁴; TEST
  predictions from CompTox.
- QSPR: α, α/V, vdW volume, SASA, μ, μ²/V, ESP (GIPF) descriptors, polar surface, F/C and fluorinated surface
  fraction, dG_solv. Ridge/PLS first, then GPR/boosting.
- Validation: leave-cohort-out, leave-class-out, leave-chain-length-out; applicability domain by leverage,
  kNN distance and F/C range; flag compounds solid at 25 °C.
- Acceptance: a training table with provenance per value, and a model report (MAE/RMSE vs the baselines per
  split).
- Needs Brandon: the target choice (pure-liquid σ vs γ_CMC first), 20 or 25 °C, and access to DIPPR/TRC for
  validation.
- Done 2026-11-11 (DESC-2, below): b02's analysis redone with estimated densities and better polarizabilities
  (`Runs/2026-11-11_b02-st100/analysis/report_v2.md`), and the target tiers compared: train on tiers 1 + 2 after
  the screens, keep CHRIS as a check set, keep the 20 → 25 °C correction (docs/SURFACE_TENSION.md, "Which surface
  tension values to train on"). Next: Jasper's coefficients (the `chemicals` package) as a second, independent
  value per molecule; ThermoML.
- 2026-11-13, on all 15 batches (377 non-fluorinated training liquids, 5-fold CV, MAE in mN/m): ridge on 26
  descriptors 2.03; with the dimensionless groups and the reduced target σ* (DESC-3) 1.81, and 2.40 leaving a
  functional class out. The learning curve is flat from about 200 molecules. The DFT ESP descriptors of b03
  (2026-11-15) did not improve it.
- **The gap is fluorinated data:** 9 fluorinated liquids have a usable σ, none with more than three fluorine
  atoms, and most fluorinated molecules of the list lie outside the training set's descriptor domain. Next: an
  importer for Jasper and ThermoML values of perfluoroalkanes, fluorotelomer alcohols, hydrofluoroethers and
  short perfluoro acids, then the leave-chain-length-out validation above. The holdout is still unused.

### QSAR-4: Property models in the Analyze table (Model...) · done 2026-11-14 (PR #10)
Brandon (2026-11-13 evening): "Could you continue further work on the UI?" The DESC-3 follow-up: the σ model of the
QSAR-3 scripts (dimensionless groups, the reduced target σ*, k-fold and leave-class-out CV) inside the table.
Done in the branch:
- `analysis/models.py`: ridge regression in NumPy (standardized features, α by efficient leave-one-out, as
  RidgeCV), elastic net / random forest / histogram gradient boosting through scikit-learn (the new `qsar` extra);
  median imputation inside each fold; k-fold out-of-fold predictions (seeded), leave one group out, a holdout
  column; the reduced target y/scale multiplied back; `write` (CSV for the join, JSON report).
- `gui/model_dialog.py`: Table > Model... (non-modal): target guess (a joined or imported σ), feature presets
  (Liquid groups, α μ V), σ*, folds, seed, group and holdout columns; the fit on a worker thread; Add to table
  writes `models/<name>.csv/.json` in the project (or the output folder) and joins `<name>_pred`, `<name>_oof`;
  Plot 1:1. `project.MODELS_DIR`.
- Tests: `tests/test_models.py` (ridge against the closed form, the scores, σ*, errors, scikit-learn models when
  installed, the files); `tests/test_gui_table.py::test_model_dialog_fits_joins_and_plots`. Screenshot:
  `docs/dev/screenshots/QSAR-4/`.
Follow-ups (ready):
- Applicability domain in the dialog: leverage and the kNN distance to the training rows as two more joined
  columns, and a flag beyond the 95th percentile (the PCA check of 2026-11-13 found most fluorinated molecules
  outside the non-fluorinated training domain).
- Gaussian-process regression (scikit-learn) with its predictive σ as an uncertainty column.
- Apply a saved model (its JSON) to another project's table: the JSON needs the coefficients and the
  standardization (ridge), or a pickled estimator (the others).

### DESC-3: Feature builder (dimensionless groups, joined targets, parity plot) · done 2026-11-13 (PR #8)
Brandon (2026-11-13): "Maybe certain combinations of those three terms (polarizability, dipole, and molecular
volume) or ratios would be useful for predictions? Maybe we could do some unit dimensionalization?" and "integrating
a feature building into QuantaBench would be a great idea".
Done in the branch:
- `chem/liquid.py`: the Lorentz-Lorenz function with Bosque's α and the refractive index it implies, the dipole
  orientation ratio, packing fraction, sphericity, the Lifshitz Hamaker constant and σ, and kT/v_m^⅔, the unit of the
  reduced surface tension. Written in every phase by the descriptors step.
- The Analyze table: **Features** (the same groups as formula columns for older runs, ratios of α, μ, V and A, the
  reduced target σ* of any column; `analysis/features.py`), **Join...** (columns of a CSV by id, kept in the
  table's state), and the Plot dock's **1:1** parity view (MAE, RMSE, bias, R² about y = x).
- The method guide entry `liquid-groups`, docs/SURFACE_TENSION.md "Dimensionless groups and the reduced target".
- Tests: `tests/test_liquid.py`, `tests/test_gui_table.py::test_feature_builder_join_and_parity_persist`; screenshots in
  `docs/dev/screenshots/DESC-3/` (`scratch/shot_desc3.py`, not committed).
Follow-ups (ready):
- A Model dock: ridge / elastic net / random forest with k-fold and leave-class-out CV, the reduced-target switch,
  coefficients and the parity plot, on the table's columns: QSAR-4 (below).
- Join on an imported field (CAS, InChIKey) as well as the id; a join by InChIKey would match across id schemes.
- An Onsager static dielectric in place of Debye's for polar liquids (the zero-frequency Hamaker term).

### DESC-2: Density and polarizability estimates · done 2026-11-11 (branch `feat/density-polarizability`)
Why: b02's quantum parachor failed because V_vdW is not the molar volume and the minimal-basis xTB polarizability
is half of DFT's. `chem/estimates.py` adds, for every molecule and phase: Girolami and packing-coefficient densities
and molar volumes, Bosque-Sales, Crippen and D4 polarizabilities, Sugden's parachor; the properties step adds
GFN2-xTB's polarizability where the refinement engine gave none. Validation in docs/VALIDATION.md (DESC-2); the
options in docs/SURFACE_TENSION.md. Scripts in `scratch/desc2/` and `scratch/batches/analyze_b02_v2.py` on the workstation.
Follow-ups (ready):
- **GCVOL** (Elbro 1991, Ihmels & Gmehling 2003): type in and check the group tables, test the CF2/CF3 groups on the
  fluorinated liquids of `Runs/desc2-2026-11-11/liquids.csv`, and compare with the packing model.
- **Miller's ahp table** (J. Am. Chem. Soc. 1990, 112, 8533): not checked in this session; add it only if it beats
  Bosque-Sales and Crippen on the DFT set.
- **D4 for PFAS:** 11 % above DFT for perfluorinated molecules (1.01 for the others); a per-element rescale fitted on
  the DFT set, or leave D4 for elements the additive tables lack.
- **More fluorinated densities:** the packing model saw 37 fluorinated liquids (29 in training). The ITRC table's
  densities (66 PFAS, with temperatures), CRC values for perfluoroalkanes and FTOHs, and Jasper's density column
  would test it on PFAS properly; refit with them if they move the F coefficient.
- **COSMO volume:** parse MOPAC's COSMO cavity volume and area into descriptors (a second volume for the packing fit).
- **MD densities** (OpenMM + OpenFF Sage/GAFF2): for a check set of PFAS liquids, with the Simulate track.
- **A DFT polarizability subset of each batch:** `--qm wb97x-d/def2-svpd` on about 50 molecules per batch gives the
  reference α at about 1-5 min per molecule (8 threads), anions included (diffuse basis; finite field in PCM).

### PART-1: Partition coefficients from quantum chemistry · in-PR 2026-12-24 (branch `feat/partition`)
The review of 2026-12-24 ranked PFAS partitioning first in value: the free tools miss it by 1.3 to 2.2 log units in log
Kaw, the good one (COSMOtherm, 0.4) is commercial.
- `chem.partition`, `quantabench-cli partition`, Tools > Partition coefficients...: GFN2-xTB conformers, CPCM-X in water,
  octanol and 20 other solvents, constants for aliphatic OH and iodine from FreeSolv, relatives, pH, lists.
  docs/PARTITION.md: RMSE 0.42 in log Kaw for 21 PFAS outside the fit, 1.2 over FreeSolv, 1.0 in log Kow for 12 PFAS.
- **PART-1b, the rest of the error from FreeSolv itself · idea, needs-Brandon:** a Gaussian process on Tanimoto similarity
  over the 642 residuals takes the cross-validated RMSE from 1.19 to 0.70-0.77 without hurting the PFAS (0.44) when the
  similarity is squared, and would give each answer its own error bar. It means shipping FreeSolv's values (CC BY 4.0, about
  40 kB) and a number that is part measurement.
- **PART-1c, a blind test on PFAS · ready:** the two groups were picked after seeing the 21 PFAS. Candidates: the ether and
  thioether alcohols of Licul-Kucera et al. 2025 (10.1021/acs.est.4c11447, log Kaw -2.6 to -1.0; their SMILES are in the
  SI) and the hexadecane/air values of 64 PFAS (Hammer and Endo 2022, 10.1021/acs.est.2c05804).
- PART-1d: log Kow of PFAS alcohols is 1 to 2 too low (octanol's acceptor strength for an acidic OH); columns in the
  Analyze table (`log_kaw`, ...) for a built list.

### BDE-1: Bond strengths · in-PR 2026-12-24 (branch `feat/bond-strengths`)
- `chem.bond_strength`, `quantabench-cli bond-strengths`, Tools > Bond strengths..., the assistants' tool `bond_strengths`:
  every acyclic single bond, neutral molecules and singly charged anions, GFN2-xTB geometries and frequencies, energies from
  Psi4 or g-xTB. docs/BOND_STRENGTHS.md, `scripts/benchmark_bonds.py`.
- **BDE-1b, a cheap correction · idea:** g-xTB's error belongs to the radical more than to the bond (about +4.7 kcal/mol per
  CF3 radical, +1.8 per CF2 radical, near 0 for alkyl radicals), so a constant per radical centre, fitted to DFT values, would
  give a list of PFAS their weakest bonds in a minute each. Needs a set of a few hundred DFT strengths.
- **BDE-1c, bonds after an electron is added · idea:** the same machinery with a radical anion as the parent, for the
  reductive routes (hydrated electron, plasma). GFN2-xTB geometries of radical anions need checking first.
- BDE-1d: the conformers of the radicals (they keep the one they are cut from), ring bonds, columns in a build's table.

### BIND-1: Binding free energies of 1:1 pairs · in-PR 2026-12-24 (branch `feat/binding`)
- Done: the first step of the roadmap's sorbent binding screens (docs/ROADMAP.md, Eventual add-ins, 3): `quantabench-cli binding`,
  Tools > Binding energy...: any two molecules or the built-in groups, in a solvent (docs/BINDING.md).
- BIND-1b: explicit water: the pair with its first few waters (as CENSO users do for ions), or a water molecule that may bridge.
- BIND-1c: CREST's NCI mode or `xtb dock` for large hosts, where 60 rigid starts are few. α-, β- and γ-cyclodextrin have their open
  ring and starts through it since 2026-12-24.
- BIND-1e: `scripts/binding_benchmark.py` with g-xTB and CPCM-X on the workstation: nine PFAS on a benzyltributylammonium site (Wahman et al. 2023), six quaternary
  ammoniums (Jiang et al. 2025), PFBA to PFOA in β-cyclodextrin, two ion pairs. A site with one or two styrene units beside it is the next model. With GFN2-xTB
  all four sets have run (docs/BINDING.md).
- **BIND-1f, a molecule alone searched as hard as the pair · code in-PR 2026-12-25, the full test is open:** the β-cyclodextrin set came out in the reverse order (rank
  correlation −0.90, n = 5). The ring used alone was 11.4 kcal/mol above the lowest ring known. Now `binding._improve` cuts both molecules out of the poses, relaxes them alone, takes a lower
  shape as the reference (`_adopt`) and lays it into the poses; `screen` shares the molecules alone, sets earlier pairs against a shape found later (`Binding.rebase`) and searches them
  again (`_search_again`). The stored rings are new. In the search energy, on the old poses, the rank correlation goes from −0.60 to 0.30 and a CF2 from +0.9 to −0.2 kcal/mol, where
  −1.3 is measured (docs/BINDING.md). Open: the whole set with `scripts/binding_benchmark.py` on the workstation, into a new results file, and the other three sets, which are from the old recipe.
- BIND-1g: weigh the shapes of a molecule alone by their free energies, as the poses are (at most RT ln 3 = 0.65 kcal/mol today).
- BIND-1h: the lowest β ring has its CH2OH arms at 115 degrees. Check it with g-xTB or a density functional. If it is an artefact of GFN2-xTB with ALPB, the search needs another level.
- BIND-1i, a warning when a related molecule's pose is better than the pair's own · in-PR 2026-12-29: `chem/pose_check.py`, docs/BINDING.md. Open: the check with cyclodextrins, g-xTB and CPCM-X.
- BIND-1d: a build's list as guests from the table, and the result as a column.

### ISO-1: Surface tension against concentration · in-PR 2026-12-24 (branch `feat/isotherm`)
- Done: `quantabench-cli isotherm`, Tools > Surface tension isotherm...: surface excess, area per molecule and CMC from measured
  points, and the concentration that makes a simulated film's coverage (docs/ISOTHERMS.md).
- ISO-1b, idea: added salt through the mean ionic activity (Wang and Niven 2021), so curves at several salt levels fit together; it
  needs a column for the salt and an activity model.
- ISO-1c, idea: a check of the film recipe that does not rest on an equation: 9 mmol/L ammonium perfluorooctanoate has 33.5 mN/m of
  pressure and 47 ± 2 Å² by neutrons (Ottewill and Ottewill 1998); it needs the carboxylate's head group in the force field.

### DATA-1: Measured properties from outside databases · in-PR 2026-12-24
- Done: NIST's ThermoML Archive and the compiled tables of `thermo`/`chemicals`: `quantabench-cli measured`, Tools >
  Measured properties..., `--list` for molecule lists (docs/MEASURED_DATA.md).
- **DATA-1b, fill the reference fields · in-PR 2026-12-24 (branch `feat/measured-refs`):** `--refs measured` on `md setup`,
  `md liquid-slab`, `md bulk-liquid` and `md transport`, and the box "Look up measured values to compare with" in the Simulate
  dock's Protocol step (`chem.measured.references`, `simulate.with_references`).
- **DATA-1c, into the Analyze table · in-PR 2026-12-24 (branch `feat/measured-columns`):** Columns > Look up measured values...
  (`gui.measured_columns_dialog`): the values of the molecules shown, written to measured/ and joined, so a QSAR target can come
  from here.
- **HENRY-1, Henry's law constants · in-PR 2026-12-24 (branch `feat/henry`):** Sander's compilation (henrys-law.org) as the property
  `log_kaw`, in `measured`, `partition --measured`, `--like SMILES` without a value, and the Partition window. Next: the whole
  compilation as one download (henry_5.0.0_f90.zip) for lists of thousands, and a test of `partition` against every neutral
  molecule in it with an L or M value.
- **DATA-3, PubChem's experimental records · in-PR 2026-12-24 (branch `feat/pubchem-measured`):** `chem.pubchem_measured`: log Kow, the
  solubility in water and pKa as measured properties, and the vapour pressure, boiling and melting point where the others have none.
  Tests: `tests/test_pubchem_measured.py`. **Left:** log Koc and bioconcentration (PubChem's environmental sections); EPA's PHYSPROP data as
  its own source; the pKa found there offered in the Partition window's "Ionizes" fields.
- **MD-PMF-1, adsorption to the surface of water from a simulation · in-PR 2026-12-24 (branch `feat/water-surface-energy`):** `md.water_surface`,
  `md.water_surface_analysis`, `md water-surface`, `md surface-energy`, the Simulate dock's kind (docs/WATER_SURFACE.md). **Left:** a validation set on a GPU (PFBS, PFHxS, PFOS and
  two fluorotelomer alcohols against Brusseau 2019, `--window-ns 5`); the ns/day of `--per-side 4` against 1 (several molecules at both surfaces were Brandon's
  idea of 2026-11-29), and with it the default; salt in the water; the same springs between a molecule and a sorbent group in water.
- **SURF-1, adsorption to the surface of water, estimated · in-PR 2026-12-24 (branch `feat/surface-activity`):** `chem.surface_activity`, `quantabench-cli
  surface-activity`, the Estimate field of the isotherm window (docs/SURFACE_ACTIVITY.md). **Left:** the critical micelle concentration (Brusseau's line has
  r² 0.79); more measured neutral molecules (the fluorotelomer alcohols lie apart from the ethoxylates).
- **SHEET-1, one page about a molecule · in-PR 2026-12-24 (branch `feat/molecule-sheet`):** `chem.sheet`, `quantabench-cli sheet`, Tools > Molecule sheet...
  **Left:** the results of finished builds of the same molecule on the page (dipole, polarizability); one document for a list of molecules.
- **COL-1, more columns for a table · in-PR 2026-12-24 (branch `feat/computed-columns`):** `chem.extra_columns`, `quantabench-cli columns`, Columns > Compute more
  columns.... **Left:** the binding free energy to a chosen group as a column (minutes a molecule); the machines of `workers` for a long list.
- **MD-FEP-1, free energy of solvation from a simulation · in-PR 2026-12-24 (branch `feat/solvation`):** `md.solvation`, `md.alchemy`, `md.solvation_analysis`,
  `md solvation`, `md solvation-energy`, the Simulate dock's kind (docs/SOLVATION_MD.md). Methane in TIP4P, two short CPU runs: 2.23 ± 0.14 and 2.40 ± 0.10
  kcal/mol, measured 1.99 (2026-12-25). **Left:** methane with the default settings on a GPU, and a published value for the 1996 parameters in TIP4P to
  compare it with (Jorgensen 2024's 2.60 is for the latest OPLS-AA, whose methane was changed in 2022); a polar molecule for the charge leg; a validation set of about ten molecules on a GPU (FreeSolv's
  fluorinated ones, 6:2 FTOH, hexafluoropropanol) in TIP4P/2005 against TIP4P; the methods paragraph (`md write-up`) for this kind; a live plot of
  the windows; replica exchange between windows; ions with their finite-size corrections; LJ-PME for the liquid.
- **PKA-1, computed pKa · in-PR 2026-12-24 (branch `feat/pka`):** `chem.pka`, `quantabench-cli pka`, Tools > pKa... (docs/PKA.md). **Left:** the macroscopic
  pKa values and the species of a molecule with several groups at a pH; amidines and guanidines, phosphonic acids and hydroperoxides (no usable line yet: few or
  scattered values); the sulfonamide line, whose IUPAC values include doubtful ones and which reads N-aryl trifluoromethanesulfonamides 1.2 to 2.1 too high;
  the build's protonation rule (`chem.standardize`) asking this instead of a typical pKa near the pH; `docs/VALIDATION.md` entry.
- **DATA-4, IUPAC's pKa tables · in-PR 2026-12-24 (branch `feat/iupac-pka`):** `chem.iupac_pka`: the properties `pka` and `pkah`. Tests:
  `tests/test_iupac_pka.py`. **Left:** second and third dissociations; the standard state of values at an ionic strength (now the books' own).
- **DATA-1d, more sources:** the whole archive as one download (data.nist.gov, mds2-2422, a .tgz) read locally, for lists
  of thousands of molecules; CompTox by DTXSID (PUBCHEM-1; needs a free key), the CCCBDB for gas-phase geometries and
  heats of formation (no API: a bundled table if its terms allow), the COD for crystal structures (has an API).
- **The holdout.** σ values looked up here for the campaign's holdout liquids would open it early: `score_holdout_once.py`
  stays the only way to score them.

### PUBCHEM-1: PubChem follow-ups · ready
- **`build --pubchem-validate`** (not done: it would touch the pipeline's summary row, which other branches are
  changing). Add `pubchem_cid`/`pubchem_match` to each molecule's summary row when online, never failing a
  molecule when PubChem is unreachable. Today: `pubchem enrich RUN --validate` after the build gives the same
  columns.
- **Annotation index:** `pug_view/annotations/heading/Surface%20Tension/JSON?page=N` lists every compound with a
  surface-tension annotation in a few requests (paged). Use it to fetch PUG View only for CIDs that have one,
  and to find surface-tension data for compounds outside the input list. Capture one page as a fixture first:
  the format is not covered by the current fixtures.
- **Refetch policy:** 404s are cached forever; add `--refresh-missing DAYS` for records PubChem adds later.
- **Parent CIDs:** `/compound/cid/X/cids/JSON?cids_type=parent` would tell a salt's CAS RN from its parent's
  without RDKit's largest-fragment rule.
- **Condition classes:** check the classifier on the full pull. List every `needs_review` surface-tension
  record, and extend the reference rules (pure-liquid tables vs surfactant literature) from what is there.
- **Trial findings (validation300, first 50, 2026-11-05):** 40 match, 1 stereo, 6 CAS not in PubChem (found
  by InChIKey), 3 different. Of the 3:
  - 93894-66-7: drawn with one F per chain carbon. The name says heptadecafluoro, so it is a structure error
    in the source.
  - 165951-17-7: PubChem's record is the dipropylammonium salt of HFPO-DA; the table has only the amine.
  - 218462-19-2: a mixture with dichloroethylene.

  The last two are now `component_of_mixture`. Feed `different_structure` and smaller-component cases back
  to the cohort curation before the QSAR fit.
- **Full pull (finished 2026-11-06 03:55, `Runs/pubchem-2026-11-05`, 4.7 h, 28,290 requests):** 14,921
  molecules: 14,044 found, 705 ambiguous, 106 not found, 66 errors; looked up by InChIKey 10,834, CAS RN 3,759,
  SMILES 185, name 77. Structure check (molecules with a CAS RN): 2,373 match, 836 stereo differs, 436 different
  structure, 123 CAS RN not in PubChem, 72 ambiguous CAS RN, 1 charge or protonation, 3 errors; 11,077 have no
  CAS RN. Experimental: 72,635 records for 6,116 molecules; surface tension for 369 (299 pure liquid, 8
  aqueous, 68 unclassified, to review).
  - Next: a list of the 436 `different_structure` molecules by cohort for Brandon (curation decision), the 68
    unclassified surface tensions, and a look at whether the 836 stereo differences matter (most PFAS
    descriptors here are stereo-blind).
- **Parser slips seen while building the b02 targets (2026-11-11): fixed in `chem.pubchem.parse_values`, in-PR 2026-12-24
  (DATA-1):** a value repeated in another unit counts once, "Relative density (water = 1): x" is x, and a Density
  string's heat capacities, vapour densities and conductivities are left out. Left: a refractive index (1.515) filed
  under Density without a word saying so, and HSDB's CRC values printed as "N/m" for mN/m, which `pubchem targets`
  still repairs. Tables enriched before this keep their old numbers until they are rebuilt from the cache (`--offline`).
- **CompTox (CTX API):** the same enrichment by DTXSID (batch POSTs of 1,000; free key): TEST's predicted
  surface tension and the experimental physchem values. Check the property names on the workstation first
  (api-ccte.epa.gov is blocked in the cloud environment).

### DIST-7: Machine control: split, budget, pause, a closing laptop · done 2026-11-11 (branch `feat/machine-control`; LaunchAgent on the Mac needs-Brandon)
Brandon (2026-11-11): "Can we make it a feature about how we balance the machine split and also how many processors /
much processing is used? ... I'm often opening and closing my laptop throughout the day. Is there a way we include a
pause button on a machine and the work is redistributed?"
- Done (docs/WORKERS.md, "Pausing a machine, a closing laptop"; `dist/control.py`, `jobs.BatchControl`,
  `worker.JobManager`, `client.MachineWatch`):
  - **Split:** per machine Auto (measured) / Manual / Off in the dock and `machines set --split`; `grid build
    --weights auto|measured|equal|benchmark|NAME=W`, `--exclude`; learned molecules/hour per protocol in
    `grid.json` `rates` (the DIST-6 "learned weights"); per-machine counts at the end of a grid and in `timings`.
  - **Budget:** priority, free threads, max CPU %, lanes, pause on battery per machine from the dock or
    `machines set`; the priority applied live to running lanes.
  - **Pause:** drain / now, persisted, CLI, HTTP, dock, this machine's GUI batch and local share; a grid moves the
    paused machine's unstarted molecules.
  - **Away and back:** 2 min away, 10 min for the running ones, `--wait` never hangs; sync on return, wake
    detection (clock jump, missed polls), the synced `grid.json` fallback; first-done merge and deduplicated timings.
  - **Settings:** three-way merge on save, no-op saves skipped, stamps and SyncThing conflict recovery; workers write
    their state only to `pause.json` and `machines/status/<name>.json`.
- Tested: tests/test_machine_control.py (batch hold/drain/now, sequential and lanes; worker pause, restart, sync,
  wake and lost-contact holds, battery; MachineWatch; end to end: a paused worker and a worker that goes dark mid-run,
  with duplicates merged once and counted once in the timings; weights; settings merge, conflict recovery; the CLI;
  live priority), tests/test_gui_machines.py (the dock). On the workstation (2026-11-11, scratch settings, two throwaway
  workers on localhost, 40 MMFF molecules): pausing tower-t1 after 4 molecules moved its 17 unstarted molecules to
  tower-t2 (40/40 merged in 57 s); freezing tower-t1's process for 55 s (what a sleep looks like from outside) made it
  away after 20 s (the test's setting), its 20 unfinished molecules went to tower-t2, it noticed the gap when thawed,
  the client told it 20 had moved (17 dropped there, 3 it had finished), and the merge kept each of the 3 duplicates
  once (40/40, 76 s).
- Left:
  - The Mac's LaunchAgent (docs/WORKERS.md, Setup on the MacBook, step 3) replaced the `nohup` start on 2026-11-12
    (Brandon asked for it): a restart or logout no longer ends the worker (found gone on 2026-11-09: a clean stop at
    20:10, the Mac rebooted at 20:14, nothing started it again). Left: close the lid during a grid and check the
    away/back log lines on both sides.
  - A real lid close: the freeze test stands in for it; check that macOS's monotonic clock stops during sleep on the
    M3 (the watcher works either way) and that Tailscale is back before the first poll.
  - A running lane pool is not resized when its lanes or free threads change; they apply with the next job. A
    "restart lanes now" (drain, then requeue the job) is a small step on top of the pause.
  - Raising a run priority live works on Windows only (POSIX cannot lower a nice value without privileges).
  - A machine named in `--machines` that is already asleep when `grid build` starts is still an error ("not
    reachable"); leaving it out with a note (as if it were away from the start) would be friendlier. Without
    `--machines` only the reachable workers are used, as before.
  - With UI-5: "Run on" picks machines from the dock's rows; a tray icon with Pause / Resume on the laptop.

### DIST-6: Grid weights from measured throughput · done 2026-11-06 (work sharing; learned weights optional)
- 2026-11-06: **work sharing** instead of learned weights: while `grid build` follows a grid, a machine that
  has finished takes molecules another has not started (`client.WorkSharing`, `POST /v1/jobs/<id>/release`,
  `jobs.Handoff`; docs/WORKERS.md), and every share runs its largest molecules first. In the 2026-11-05 water
  run the MacBook was idle for 8 of 21 minutes; with sharing that tail is about one molecule per lane. Left
  (optional): record molecules/hour per protocol from finished grids and use it for `--weights auto`, so
  fewer molecules move; measure the first real grid with sharing on the workstation + MacBook.
- Validation run (tblite GFN2, 50 conformers, top 5, frequencies), water phase: the MacBook finished its 169
  molecules in 12.5 min (811/h); the workstation took 20.8 min for its 131 (378/h). `--weights auto` had split them
  2680:2240 from the single-molecule benchmark. For the full run pass measured weights (about 2:1), and
  have `grid build` learn: record each machine's molecules/hour per protocol from finished grids, and
  prefer that over the benchmark in `--weights auto`. Work stealing (a machine that finishes early takes
  the other's pending molecules) would make this unnecessary.
- Lane layouts: both machines ran 6 lanes x 2 threads. Timed on 49 molecules (`scratch/lanes_test` on
  each machine, 2026-11-05):
  - Mac 6x2 181 s, 14x1 141 s.
  - The workstation 6x2 427 s, 12x1 363 s, 24x1 331 s, 12x2 318 s.

  `lanes auto` now gives tblite one lane per physical core with the threads shared out (c0427d9). On the same
  49 molecules the Mac is 2.3x the workstation, so pass `--weights bench-mac=2.3,local=1` until grids
  learn their weights.

### UPD-1: Update button gaps · merged 2026-11-06 (branch `feat/update-packages`); worker updates: 3c for this computer's worker done in DIST-1 (PR #56), a and b open
Brandon asked whether Help > Check for updates pulls "the latest packages and GitHub version". It pulled
the code, but three things never arrived through it.

1. **Installed packages were never upgraded.** pip reinstalled only when `pyproject.toml` changed, and kept
   every package that still fit. Done: `quantabench-cli update --upgrade-packages [--upgrade-strategy
   eager|only-if-needed]` and, in the app, "Also upgrade the installed packages" or "Upgrade packages...".
   - It works with or without new commits, keeps the installed PyTorch with a constraints file and keeps the
     fork packages on pip's command line.
   - It lists `pip list` before/after, and the app asks before restarting.
2. **Windows fork pins lived only in `install_windows.ps1`**, so a new tblite build (win2, PERF-2) could
   never arrive through Update. Done: `scripts/fork-packages.json`.
   - Per platform: `packages`, `only_binary`, `find_links` as {package: URL}. All three installers read it,
     with the same pip lines and stamps as before (checked by dry runs, the stamp files, and the workstation's
     PowerShell 5.1 parser).
   - `update` reinstalls when this platform's entry changes in a pull. It then force-reinstalls
     (`--no-deps`) a git-tag or release-page package whose requirement or link changed.
   - `--upgrade-packages` force-reinstalls those packages too.
   - Tests: tests/test_update.py, tests/test_install_scripts.py.
3. **Workers keep the old code.** A running `quantabench-cli worker` imported the code it started with. An
   update on that machine changes the files under it: new modules can load next to old ones in the middle
   of a job. A grid then mixes commits; `grid build` already warns about that. Not changed yet:
   docs/WORKERS.md says to restart workers after an update. Options, roughly in order of preference:
   - **a. `quantabench-cli worker --update-when-idle` / `POST /v1/update`** (token, Tailscale bind as
     today). The worker pauses (like `POST /v1/pause`) and lets the running job finish. It runs
     `update.update()` (fast-forward only; `upgrade_packages` only if the request asks), then restarts
     itself. POSIX re-execs with the same argv. Windows starts a new detached process and exits, because the
     Task Scheduler restart is unverified (WORKERS.md). The queue resumes, since jobs are resumable already.
     It refuses while a job runs unless asked to wait, and reports the new commit in `/v1/info`.
   - **b. `quantabench-cli grid update [--machines ...] [--upgrade-packages]`** calls (a) on each worker
     and waits until each reports `origin/main`'s commit. `grid build` could offer it when commits differ,
     instead of only warning, and the Machines dock could show "N workers run another commit".
   - **c. Minimal, no API:** `quantabench-cli worker restart` for the local machine. It sends SIGINT
     (worker already stops after the current molecule), waits for the port to free, and starts the worker
     again with the arguments saved in its state folder. launchd's KeepAlive already restarts a stopped
     worker on the Mac.
   - Either way, `update.update()` should first check for a running worker from the same checkout and
     venv (via `psutil`, or a pid file in the worker's state folder) and say so. Upgrading packages under a
     running worker on Windows also hits the locked-file problem below.
- Left:
  - **Windows in-app upgrades** run pip while the GUI has PySide6, numpy, VTK and the rest loaded. pip
    usually manages by moving the files aside, leaving `~...` folders in site-packages, but it can fail on a
    locked DLL. The message then says to close the app and use the CLI. A sturdier route is to finish the
    upgrade in a helper process after the GUI exits: a console window shows pip, then the GUI starts again.
    Try `--upgrade-packages` from the app on the workstation first (needs-Brandon), and clean up `~...` leftovers on
    the next start if they appear.
  - `--check --upgrade-packages` could preview the upgrade with `pip install --dry-run --report -`.
  - The worker update (3).

### DIST-1 (0.5): Update button and terminal-free launchers on all three OSes · PR 1 done 2026-11-24 (PR #56); installers: PR 2 ready (decided 2026-11-24)
Not the done DIST-1 of 2026-11-05 (machine capability report): the coordinator's id for the 0.5 distribution work.
Brandon (2026-11-23): "Let's prioritize making installers and Update button on the different OS." His standing
requirement for every app: an update button, and a launcher that hides the terminal.
- **Done (PR 1), for git checkouts:**
  - Help > Check for updates...: What's new from CHANGELOG.md (new and changed `###` sections between HEAD and
    origin/main), the commits, why main, the newest release. Restart is offered after the update.
  - It waits while the window has work (a build, local jobs), and while this computer's worker runs or is about to
    run a job from this checkout (`local_worker.find`: the worker lock, psutil, `jobs.json`, `pause.json`).
  - It reinstalls into the checkout's other environments, and goes back to the old commit when pip fails.
  - It restarts an idle worker kept by the LaunchAgent or the scheduled task (UPD-1 3c, locally). The CLI does the
    same: `--restart-worker`; a busy worker refuses the update.
  - Launchers with the icon and the Windows taskbar ID (`quantabench.launchers`, `quantabench-cli shortcuts`,
    Help > Create app shortcuts...). The installers call it.
  - docs/DISTRIBUTION.md: the installer design, and how the in-app update and the cross-machine update script
    share their rules. `update --reinstall [--restart-worker]` is the command that finishes a computer the script
    fast-forwarded.
  - Tests: tests/test_update.py, tests/test_launchers.py (a real .lnk made and read back on Windows),
    tests/test_local_worker.py, tests/test_install_scripts.py.
- **PR 2 (ready; Brandon decided the design 2026-11-24, docs/DISTRIBUTION.md "Decided"):** installers built in CI on
  `v*` tags (option C, a bootstrap installer; per-user, no admin rights; unsigned for now, the docs explain the
  warnings), a release channel for installed builds with a hidden tester option to follow main, the first-run GPU
  wizard (ROCm recommended on a supported Radeon, asked each time, CPU kept), "Install engines..." offered on first
  run, and the upgrade in a helper process after the window closes on Windows. Then a release every 1-2 weeks.
- Follow-ups:
  - A second QuantaBench window from the same checkout is not detected (the update changes the code under it).
  - The scheduled task's state is read in English (`"Running"`). On a Windows in another language the worker counts
    as started by hand, and the app only explains.
  - A worker started with `--state-dir` elsewhere is not found.
  - Linux has no worker service to restart (no systemd unit is documented).
  - Run `quantabench-cli shortcuts` once on the workstation and the MacBook after the merge (QuantaBench is no
    longer kept on the lab PC).

### PERF-2: tblite Windows wheel with OpenBLAS · in progress 2026-11-06 (wheel built and verified; release needs a runner)
- 2026-11-06: built in CI on QuantaBench's branch `ci/tblite-wheels` (run 42181668274; Actions refuses to run
  on the fork, HTTP 422 "Actions has been disabled", though the permissions API says enabled). Fixes: dftd4,
  multicharge and ddX need their own `-D<sub>:lapack=openblas` (the top-level `python/` project has no lapack
  option to yield to). MSYS2's `-omp` is libgomp in UCRT64, so there is one OpenMP runtime; the workflow fails
  if libopenblas.dll ever imports LLVM's libomp. Fork branch `qb/windows-wheels-openblas` (c6887e8) matches.
- vs win1: 72 calculations (12 molecules; GFN2/GFN1; gas, ALPB, GBSA) agree to 1.4e-13 Eh, gradients 3.7e-15.
  Per energy+gradient at 31/62/110 atoms: 1 thread 1.41/1.70/2.20x faster; 12 processes x 1 thread
  1.43/1.63/1.88x. With OpenBLAS, 2 threads per process are slower than 1: keep tblite lanes at 1 thread.
  Validation protocol, 24 molecules, 12 lanes: gas 241 -> 150 s (1.61x), water ~239 -> 148 s; results
  identical but one conformer minimum (largest molecule, optimizer path).
- Left: a release with 3.11-3.13 wheels (enable Actions on the fork, or add the matrix and a release job on
  the CI branch), then the rollout below.
- One GFN2/ALPB energy+gradient (`scratch/tblite_scf_bench.py`, 1 thread): MacBook 13.5 / 32.5 / 81 ms
  for 31 / 62 / 110 atoms, the workstation 24.8 / 66.8 / 212 ms. The gap grows with size (1.8x to 2.6x). The macOS
  wheel links OpenBLAS; the fork's Windows wheel bundles reference BLAS/LAPACK.
- To rebuild with MSYS2's `mingw-w64-ucrt-x86_64-openblas` (`-Dtblite:lapack=openblas`), check first:
  - That package depends on LLVM's OpenMP (`-omp`), while tblite links libgomp, so two OpenMP runtimes
    would sit in one process.
  - It ships `openblas.pc` but no `lapack.pc`, which dftd4 and multicharge may look for.
  - Energies must match win1 to 1e-10 Eh.
- Expected gain: the workstation 1.5-2x on mid-size and large molecules, about 15 % off a two-machine full run.
- Rolling it out (UPD-1): point `windows.find_links.tblite` in `scripts/fork-packages.json` at the
  `qb-v0.8.0-win2` release, and change `chem/eng_tblite.py` `WINDOWS_WHEELS` to match
  (`tests/test_install_scripts.py` checks both). Help > Check for updates then reinstalls tblite on the workstation,
  even under the same version number. Give the wheel a new version (e.g. `0.8.0.post1`, pinned as
  `tblite==0.8.0.post1`) so rerunning the installer picks it up too. Its pip run does not replace a
  version that still fits.

### DIST-4: Per-stage routing · later
- Different stages of one molecule on different machines (CREST + Psi4 on the Mac, GPU refinement +
  LAMMPS on the workstation), handed over through run-folder artifacts.
- 2026-11-06: CREST on the Mac needs the fork build (FORK-5); conda-forge's fails from 19 atoms. The machines'
  CREST paths can differ now (`engines.machine_paths`), which routing will rely on.
- Shared-settings race, fixed for the per-machine tables (2026-11-06): the GUI saves the settings it loaded at
  start on every Run and on closing, so a GUI open on one machine wrote back its old copy of the other machines'
  `engines.machine_paths` and `dist.machine_lanes` entries. `settings.save` now re-reads the file and writes only
  the entries this process changed. Still open: every other setting is last-writer-wins, and a QuantaBench
  without `machine_paths` (0.3.0.dev3 and older) drops that table when it saves.

### FORK-1: dxtb with tad-libcint 0.4 (GFN2 on Windows and macOS) · done 2026-11-05 (upstream PR pending Brandon's OK)
- tad-libcint 0.4.0 (2026-10-20) has Windows and macOS-arm64 wheels but needs tad-mctc ≥ 0.11; dxtb 0.4
  pins 0.7. First: open an issue/PR at dxtb. If it stalls: fork `brandonbtm29/dxtb` from v0.4.0 (branch
  `qb/tad-mctc-0.11`), adapt to the tad-mctc API changes, run dxtb's tests on all three OSes, and document
  `pip install "dxtb @ git+https://github.com/brandonbtm29/dxtb@<tag>"`. Supersedes WIN-1 when done.
- 2026-11-05: fork `brandonbtm29/dxtb`, branch `qb/tad-mctc-0.11`, tag `qb-v0.4.0.post1`; its CI is green on
  Ubuntu, Windows and macOS. Matches PyPI's stack to ~1e-8 relative. Install line in INSTALL.md;
  `engines.libcint_status()` names it when tad-libcint is missing or incompatible.

### FORK-2: tblite Windows wheels · done 2026-11-05 (upstream PR pending Brandon's OK)
- Upstream PR adding Windows wheels (cibuildwheel, MinGW-w64 gfortran); interim builds in
  `brandonbtm29/quantabench-wheels` attached to GitHub releases (`pip install tblite --find-links ...`).
- 2026-11-05: built in the fork itself instead (`brandonbtm29/tblite`, branch `qb/windows-wheels`, release
  `qb-v0.8.0-win1`, CPython 3.11-3.13 win_amd64, MSYS2 gfortran). The workstation reproduces the Linux energies to
  1e-14 Eh. tblite's own CI, docs and wheel workflows are disabled in the fork (2026-11-05); only `qb-windows-wheels` runs.

### FORK-11: ROCm runtime hangs at process exit on Windows · ready (workaround in place)
- On the workstation (torch 2.9.1+rocm7.2.1), a Python process that used the GPU often never exits: `main()` returns
  and pytest prints its summary, then the process spins one core in the HIP runtime's teardown until it is
  killed (5 such processes on 2026-11-04/05). Workaround: `resources.hard_exit_if_needed` (`os._exit` after
  flushing) in `quantabench-cli`, the GUI, lane processes and pytest's `conftest.py`
  (`QUANTABENCH_HARD_EXIT=0|1` overrides). To do: a minimal repro (`import torch; torch.ones(1,
  device="cuda")`, then exit) and a report to ROCm/PyTorch; drop the workaround once fixed.

### FORK-10: ROCm SDK warning about paths with spaces · later
- On the workstation, AMD's Windows ROCm SDK prints "Unknown command line argument ...offload-arch.exe" when the venv
  path has a space ("GitHub Projects"): an unquoted path in its device-detection call. Harmless so far;
  reproduce outside QuantaBench and report to ROCm.

### FORK-5: CREST builds outside conda-forge · macOS done in CI 2026-11-06 (release needs-Brandon); Windows later
- **macOS arm64.** conda-forge's osx-arm64 crest 3.0.2 links Apple's Accelerate and fails every optimization of
  19+ atoms (docs/ENGINES.md, CREST). The fork builds it right: `brandonbtm29/crest` branch `qb/macos`
  (= `qb/windows` + workflow `qb-macos.yml`, docs/MACOS.md there): conda-forge's compilers, OpenBLAS instead of
  Accelerate, one OpenMP runtime, a folder that runs from anywhere. Run 42295799792 (commit `12eb61d`):
  artifact `crest-macos-arm64.tar.gz`, sha256 `47ba7883...4a33`; smoke cases match the Linux build of the
  same commit to 1e-10 Eh (single points, optimizations), and the MacBook's PFAS run modes match conda-forge's
  Linux 3.0.2 to 1e-8 to 2e-5 Eh.
  - Released 2026-11-07 (Brandon's OK): [`qb-v3.0.2-macos1`](https://github.com/brandonbtm29/crest/releases/tag/qb-v3.0.2-macos1),
    the run 42295799792 tarball unchanged (the downloaded asset has the pinned sha256). `scripts/fork-packages.json`
    points at it, so `install_macos.sh --with-engines` installs it and sets the Mac's CREST path. The MacBook
    already runs the same build, set as its path for that machine only (2026-11-07).
  - `quantabench-cli update` does not reinstall `programs` entries yet: add that when the first release exists.
  - Reported 2026-11-07 (Brandon's OK): conda-forge/crest-feedstock#22 (the fix is one CMake flag,
    `-DBLA_VENDOR=Generic`, plus the format commas or a libgfortran < 15 pin), and a comment on
    crest-lab/crest#412 with the diagnosis. Watch both; when a fixed conda-forge build ships, check it and
    consider going back to it.
  - The 20-molecule benchmark with the fork build (docs/ENGINES.md, CREST): GFN-FF gas and water 20/20 CREST,
    searches as close to the workstation's as two CREST runs are. Since 2026-11-07 the MacBook's own CREST path
    (`engines.machine_paths`, that machine only) is
    `~/Library/Application Support/QuantaBench/programs/crest-qb-v3.0.2-macos1/crest-macos-arm64/bin/crest`, so the
    GUI, the worker and the CLI use the fork build there (`doctor`: "settings (this machine)").
  - CREST lanes on the Mac (done 2026-11-07, branch `fix/crest-lanes`; re-time needs the Mac): the old
    `--lanes auto` gave 6 x 2 threads on the 14 cores (10 performance, 4 efficiency), and the batch waited for
    its slowest molecule on 2 threads. Lane timing on GFN-FF gas (2026-11-07, docs/ENGINES.md): 1 x 12 1,727 s,
    **3 x 4 773 s**, 5 x 2 1,457 s, auto 6 x 2 3,108 s.
    - Done: on Apple Silicon the CREST auto plan is 4 threads per lane, one lane per 4 performance cores
      (`hw.perflevel0.physicalcpu`), so 3 x 4 on the M3 Max. Other machines keep 2-thread lanes on all threads:
      on the workstation's 24 threads the code plans 11 x 2. The workstation's 2026-11-06 run was 11 x 2 too (its job table: 11
      molecules started at once), not "20 x 2" as the docs said; fixed. Every parallel run now starts its largest
      molecules first.
    - Done 2026-11-07 (branch `feat/dynamic-threads`): dynamic CREST threads. A running CREST cannot take more
      threads, but each CREST call's `-T` is set when it starts: a molecule that would set the end of the batch
      on its own gets whole lanes' worth of idle threads, and a run with fewer molecules than lanes lends the
      unused lanes' threads (docs/ENGINES.md, CREST). Simulated: no change for the Mac's 3 x 4 on the 20 PFAS or
      for large batches; the workstation's 11 x 2 on the 20 PFAS 1,244 -> 819 s. Measured on the Mac: the 20 PFAS 842 s
      (nothing widened); two large PFAS 585 and 555 s vs 1,309 and 1,096 s (part of it CREST's sampling).
    - Left: time it on the workstation (11 x 2, where the simulation predicts the gain; the workstation was busy with DFT on
      2026-11-07). Widening for the time limit (the GFN2 failures: 54950-05-9 needs about 3.7 h on 4 threads)
      needs the cost model in seconds before the first CREST call ends (a machine's `timings --fit` has that
      scale since 2026-11-08, SCHED-1; the policy does not use it for the limit yet). The xtb program and Psi4 could borrow
      threads the same way, but their thread count is set mid-molecule, so the lane would have to ask the parent.
    - Re-timed 2026-11-07 after the merge: `--lanes auto` gave 3 x 4 and started 54950-05-9 first; GFN-FF gas
      took 942 s (20/20), 3.3x faster than the old auto plan (the earlier hand-set 3 x 4 run: 773 s; sampling
      and the Mac's other load vary). Left: one GFN2 batch with the new plan.
  - GFN2 CREST on the Mac finished 2026-11-07: gas 16/20, water 15/20; the 9 failures are all the 3 h limit on
    the largest molecules. Compare their dipoles and conformers with the GFN-FF runs and Spartan (VAL-3).
- **Windows:** `qb/windows` has a native build (docs/WINDOWS.md there), but Brandon decided on WSL (ENG-2).
  Look at it again only if WSL becomes a problem.

### PRIO-1: Runs that keep the PC responsive · done 2026-11-09 (branch `feat/prio1`)
Brandon (2026-11-09): a 5-lane x 4-thread run on the workstation (below-normal CPU priority) made the PC hard to use, even
deleting files; Psi4's scratch I/O probably made it worse. QuantaBench had no priority or reserved-threads setting.
- Done: `quantabench/priority.py`; docs/ENGINES.md, "Run priority and free threads".
  - Two per-machine settings (`resources.machine_priority`, `resources.machine_free_threads`; the shared
    `resources.priority`/`free_threads` are only defaults):
    - run priority `normal` | `low` (default) | `background`: Windows below-normal or idle class plus low or very
      low I/O priority, POSIX nice 10/19 plus ionice best-effort 7 or idle, macOS disk I/O utility/throttle;
    - free threads (default 1 = the old "all but one", so every plan is unchanged; `background` leaves at least
      25 %, at least 2).
  - Applied to the lane processes, a CLI `build`/`grid build`/`worker` process, the GUI's build thread (in-process
    work only; never the GUI process), and every program `run_program` starts, through WSL too (`nice`/`ionice`
    in the wrapper). Never raised.
  - The auto thread budget, the lane plan and dynamic CREST threads leave the free threads alone.
  - Surfaces: `--priority`/`--free-threads` on `build`, `grid build`, `worker` and `lanes`; `settings --priority
    --free-threads [--machine]`; Settings > Compute "Run priority" and "Leave free"; `doctor`; run timings
    (`config_json`).
- Checked on the workstation (2026-11-09, a throwaway copy): a program started through `run_program` at `low` got
  BELOW_NORMAL_PRIORITY_CLASS and low I/O priority, at `background` IDLE_PRIORITY_CLASS and very low I/O, and the
  process it started inherited both.
- Left (needs-Brandon):
  - Time one CREST or Psi4 batch at `low` while using the workstation, against `normal`: is it fast enough when idle and
    light enough while working? If not, try `background` or more free threads.
  - WSL's VM (vmmem) runs at normal priority on Windows: niceness inside WSL does not make a CREST run through
    WSL give way to Windows programs; only fewer threads do.
  - Run the macOS path on the MacBook (`setiopolicy_np`, `taskpolicy -d`, the build thread's QoS class); it is
    written to Apple's documentation but not run yet.

### SCHED-1: Runtime-aware scheduling of conformer searches (study) · proposed 2026-11-08
Brandon (2026-11-08): choosing size-aware thread allocation could be a study in itself; also try moving small
molecules up the queue when only a few threads are free and the next molecule is large (it would do better on more
threads). This is moldable-job scheduling with backfilling, as HPC batch schedulers do it (EASY backfilling: a
small job may start in a gap if it does not delay the reserved start of the big one).
- What exists (2026-11-07, `dist/threads.py`, docs/ENGINES.md): a cost model (CREST time ~ atoms^3.9 with a x1.8
  scatter; speedup 2->4 threads 1.86x, 4->13 threads 1.74x), a discrete-event simulator (scratch, not in the repo),
  and a launch-time rule that widens a molecule only when it would dominate the batch.
- Study plan:
  1. Record every molecule's stage times, threads and CPU time in the job table, so each run adds training data.
     **Done 2026-11-08** (branch `feat/run-telemetry`; docs/ENGINES.md, Run timings): `telemetry_*` tables in
     every run's jobs.sqlite (run, load every 60 s, attempt, stage; partial rows for lost lanes),
     `quantabench-cli timings` (one CSV over run folders and grid parts) and `timings --fit` (per machine and CREST
     level, saved to `<settings>/machines/cost-models/<machine>.json` with >= 30 molecules over >= 2 widths; the
     dynamic threads use it). Overhead about 0.3 % (20 MMFF molecules). Left: run `timings --fit` on the workstation and the
     Mac once they have recorded runs (fixed lanes give one width: the fit needs dynamic-thread runs or other
     lane plans); leave out samples from a busy machine (own vs machine CPU percent) in the fit; the xtb program
     and Psi4 stages are recorded but have no cost model yet; Windows CPU time of `wsl:` CREST is not
     measurable from Windows (would need the Linux side's times).
  2. Move the simulator into the repo (`dist/simulate.py`) with policies as plug-ins: fixed lanes, largest first,
     launch-time width, reservations with backfilling (Brandon's idea), and online calibration of the cost model
     from the molecules already finished in the same run.
  3. Better runtime prediction: atoms, rotatable bonds, rings, charge and engine as features; a power law vs a
     small gradient-boosted model, judged by makespan, not by fit.
  4. Measure on the MacBook (performance + efficiency cores) and the workstation (SMT), batches of 20, 300 and 2,000, and on
     the GFN2 CREST tail, where widening could also avoid the 3 h time limit.
- Expectations: for thousands of molecules every policy ties (the queue empties evenly); the gains are in small
  batches, narrow lanes, a few dominant molecules and expensive stages (CREST GFN2, DFT re-ranking). Could become a
  short technical note.

### FORK-7: pyvistaqt 0.13 crash upstream · ready
- Minimal repro of the `initializeGL` access violation with the AMD driver, filed upstream; re-check the
  `<0.13` pin on each pyvistaqt release (and test 0.13 on macOS).

### FORK-8: LAMMPS reliability on Windows and a Mac GPU build · Mac GPU build deferred 2026-11-23
- With MD-1: the same SMD input 20 times with the Windows installer's `lmp.exe` vs the PyPI wheel.
- **The Mac GPU build is deferred** (MAC-GPU report 2026-11-23): LAMMPS' GPU package accumulates in double on the
  device for mixed and double precision, and `lal_device.cpp` refuses a GPU without FP64 (Apple's), so "mixed mode
  keeps double accumulation" does not hold there: it would be single precision, and only the pair style moves to the
  GPU (PPPM and the bonded terms were 75 % of the workstation's GPU run). Estimated ~2x the Mac's CPU. OpenMM covers
  the Mac's GPU instead (FORK-9 / OPENMM-1).

### FORK-9 → OPENMM-1: OpenMM as a second MD engine, with the Apple GPU · done 2026-11-25 (PR #59)
Re-scoped from "OpenMM on the Mac's GPU (benchmark openmm-metal)". Brandon (2026-11-23): "I agree to keep OpenMM and
LAMMPS, and I approve writing the code for Apple GPU for OpenMM. I think we can just add a note as a part of the
selection process (MD Engine: OpenMM, LAMMPS etc) and explain that OpenMM runs much faster at reduced accuracy."
- `envs/openmm.yml` (conda-forge OpenMM 8.6; the plugin is moot: OpenMM's own Metal platform is an open upstream PR,
  single precision, about OpenCL's speed); `doctor`, `machines` and Settings > Engines show OpenMM's platforms and
  the precisions each allows.
- `md.openmm_engine`: the folder's LAMMPS model as an OpenMM System (harmonic, opls, fourier, cvff; special bonds;
  LB natively, geometric and pair_ij through a table; PME, LJ-PME, cutoff with the tail), parity tests against LAMMPS
  `run 0` per style for OPLS-AA and a GAFF2-like model.
- `md.openmm_run` inside SIM-1's supervisor: the liquid slab's stages, the same output files, state-XML checkpoints,
  pause/resume, frames (`slab.dcd`), on-the-fly Kirkwood-Buff σ samples (with a cutoff shift and a 1e-4 strain, so they
  equal LAMMPS' virial), optional test-area samples; `caffeinate` on the Mac.
- σ in double precision (`md.openmm_sigma`): `md surface-tension` reruns the frames (LAMMPS `rerun` at Coulomb 1e-6,
  else OpenMM's CPU platform) and checks the on-the-fly samples against them.
- The engine choice: `md liquid-slab --engine`, `md run --engine`, Settings > Engines > MD engine, Simulate > Run MD
  folder... asks for a folder that has not started, each with the note; the recommender and `machines --bench md`
  (`--md-variants default,openmm`: `openmm-gpu-cutoff16`) know it.
- Validation (done): pilot B on the Mac's GPU, σ 11.09 vs 11.71 ± 0.30 mN/m with the tail (−0.65 ± 0.61), densities
  within 0.3 %, single precision unbiased against a double-precision rerun; `Runs\openmm-validation-2026-11-23\report.md`.
- Decided (Brandon, 2026-11-24: "I agree with PR 59 to commit and your suggestions"), in this PR:
  - frames: once the slab has finished, the frames are rerun and the check passed, `md surface-tension` keeps every
    10th frame and deletes the rest (`frame_keep_every`, on by default; `--keep-frames`); `*.dcd` is in the synced
    `.stglobalignore`;
  - σ is the run's own 20-fs samples when they pass the check against the double-precision rerun (as built);
  - LAMMPS cutoff runs default to Coulomb 1e-6 (the isotropic-mesh rule comes later);
  - the engine default is per computer: Automatic (OpenMM where a usable GPU is detected, else LAMMPS), saved in
    `engines.machine_md_engine`; Brandon's note stays;
  - the Mac's own LAMMPS path points at the `qb-lammps` conda `lmp` (set with `quantabench-cli`, on the Mac).
- Follow-ups: OPENMM-2 (below).

### OPENMM-2: OpenMM follow-ups · ready (OPENMM-1 merged 2026-11-25; the frames bullet in-PR 2026-12-05)
- GAFF2 with LJ-PME on OpenMM against the Mac's GAFF2 `pppm/disp` LAMMPS run; OpenMM's LJ-PME (OPLS-AA, geometric
  correction table) against A-fine (done 2026-11-25: GPU-SCREEN-1, below).
- The upstream Metal platform (OpenMM PR #5488) when it ships: add it to the platform order and measure it.
- Frames (done in OPENMM-1, Brandon 2026-11-24): every 10th kept after a passing check. Left: save them only in the
  production part (the settle part's frames are rerun too). **In-PR 2026-12-05** (branch `fix/openmm-2-cpu-followups`):
  `slab.dcd` starts at the production's first step (`openmm_run.first_frame_step`; the rerun, its check, test area
  and isotropy skip the settle part anyway): 1/6 less disk and rerun time at 2 + 10 ns. `frames_in_settle`
  (`md liquid-slab --frames-in-settle`) keeps them for viewing; folders written before have no such key and keep
  theirs (`load_folder`, the runner), so a resumed run's frames stay one series. Not checked on a real OpenMM run
  yet (`tests/test_md_openmm.py::test_openmm_run_pauses_resumes_and_gives_sigma` updated, to run when the GPU is free).
- Left, needing the GPU or a decision: the 1e-6 Coulomb cost on the GPU package; GAFF2 LJ-PME against the Mac's
  `pppm/disp` run; the Metal platform (not shipped upstream); longer production or 10-fs samples for a 0.3 mN/m error
  bar (a run choice); MPICH's netmod in the PyPI wheel (upstream packaging).
- Coulomb accuracy (done in OPENMM-1, Brandon 2026-11-24: 1e-6 for cutoff runs). At PPPM 1e-5 the virial σ was
  **+0.252 ± 0.004 mN/m** high on pilot B's system (2,501 frames of the OPENMM-1 validation run at 1e-5 vs 1e-6; +0.9
  on a small hexane slab at 8 Å); pilots B and C carry it. Left: measure what 1e-6 costs on the GPU package (PPPM on
  the CPU threads); the isotropic-mesh rule (MD-LR) comes later.
- The MacBook's LAMMPS for QuantaBench was the `.venv`'s PyPI wheel (MPICH): every run ends with SIGTERM after "OFI
  poll failed (default nic=en0)" in MPI_Finalize (exit −15, even for a one-line input), and SIM-1's supervisor marks a
  segment done only on exit 0. Done 2026-11-24: the Mac's own LAMMPS path is the `qb-lammps` conda `lmp`. Left: fix
  MPICH's netmod in the wheel, and/or let the supervisor accept a complete log (done tag + "Total wall time") with a
  signal exit, as `md.openmm_sigma`'s rerun does. Done 2026-12-02 (PR #97): the supervisor accepts it (a
  negative return code, POSIX only, after the done tag and "Total wall time"; the log says so). Left: the netmod.
- The on-the-fly σ error bar of the validation run was 0.53 mN/m against pilot B's 0.30 for the same number of
  samples (white noise 0.45 in both): longer production or 10-fs samples if 0.3 is the target.
- **A run that blows up with finite energies runs on (found 2026-11-29).** A 40,352-atom C8F18 bulk NPT (OpenCL mixed,
  the workstation's GPU) went from 298 K to 2.8e14 K within 1,000 steps at step 248,000; `openmm_run` stops only on a
  non-finite energy, so the bulk ran to its end, wrote a bulk at 1.98 g/cm³ and ~3e14 K, and the slab ran 499 ps from
  it before the energy became NaN (~6.5 GPU-hours), and the supervisor's message then suggested `md resume`, which
  would continue the garbage. Wanted: stop at a thermo row whose temperature is far from the target (e.g. > 2x) or whose
  energy jumps by orders of magnitude, with a message that says to start over rather than resume; and a bulk-end check
  (temperature, density against the NPT's own plateau) before the slab starts. Touches `md/openmm_run.py` and
  `md/supervisor.py`, which SLAB-START-1 has open (2026-11-29). Details: the run folder's `FAILED_2026-11-29.md`.
  **Done:** SLAB-START-1 (#77) gave OpenMM's runner the thermo-row checks (temperature outside 0.5-2 x the
  thermostat's, a potential-energy jump over 100 kT per atom) and the bulk's end against T and the packing density;
  2026-12-02 (PR #97, `md.guard`): the run supervisor checks the bulk NPT's last tenth against its own
  density plateau before the slab starts (both engines; `--guard-bulk-plateau`, 0.05; a bulk off it fails the segment
  and its `bulk_final.data` is renamed `bulk_final.rejected.data`; l4x's would have been 0.865 x), and after a blow-up
  `supervisor.log` and `md status` say to start the run over from a new folder instead of `md resume`.

### GPU-SCREEN-1: OpenMM LJ-PME on the GPU as the σ screen? · done (PR #63, merged 2026-11-27); Brandon chose option 2 (2026-11-27): GPU-SCREEN-2
Brandon approved (2026-11-25) the check: make OpenMM LJ-PME (full long-range dispersion) + PME Coulomb on the GPU the
GPU σ-screen default if it reproduces A-fine (12.62 ± 0.40 mN/m) and the frame-rerun check passes. Report:
`Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_report.md`; the run: `c6f14_oplsaa_openmm_ljpme\`.
- The run: A-fine's model, bulk end state and box on the workstation's RX 9060 XT (OpenCL mixed, one CPU thread),
  2 + 10 ns at 74 ns/day: σ 13.31 ± 0.63 on the fly, 13.02 ± 0.63 corrected (below), against A-fine's 12.62 ±
  0.40: +0.40 ± 0.75 (0.5 combined SE).
- The model matches A-fine's exactly (double precision, frame by frame: −0.001 ± 0.007 mN/m on A-fine's frames,
  +0.006 ± 0.001 on the run's), and OpenMM's LJ-PME settings are converged (≤ 0.04 mN/m).
- **The frame-rerun check fails:** the mixed-precision on-the-fly samples read 0.30 ± 0.08 mN/m above the
  double-precision LAMMPS rerun of the same 10,000 frames (A-fine's settings). The bias is the `NonbondedForce` with
  LJ-PME in mixed precision (+0.18 ± 0.02 on the same frames; Coulomb PME alone +0.02, the bonded terms none), so
  the 16 Å cutoff runs are not affected. So the recommendation was **not** changed (16 Å + tail stays the OpenMM GPU
  screen); its OpenMM LJ-PME note now says what was found.
- Fixed here: an LJ-PME folder without a mesh spacing (`disp_grid accuracy`, or written before MD-LR) asked OpenMM
  for G with a zero mesh, which gives −inf on the CPU platform and a crash on Reference: the mesh now always follows
  the spacing rule (`openmm_engine.ljpme_parameters`).
- **Needs Brandon** (then the default change is a small PR; a draft of it is on the workstation,
  `scratch\gpu-screen-1\gpu-screen-1-default-flip-draft.patch`):
  1. correct the on-the-fly σ by its measured mean difference from the double-precision rerun of the frames (free;
     the rerun is done anyway; error √(SE² + SE_diff²): 0.628 → 0.633 here), instead of falling back to the 1-ps frames'
     σ when the check fails; or
  2. σ samples of the `NonbondedForce` in double precision where the GPU has FP64 (~17 ms per energy on the RX 9060
     XT: about 2.5 times the run time at 20-fs samples; Apple GPUs have no FP64, so they would still need 1.); or
  3. keep 16 Å + tail as the screen.
- Follow-ups: a GPU double-precision frame rerun (`--rerun openmm-gpu`: 10,001 frames in ~6 min on the RX 9060 XT
  against ~50 min of one LAMMPS CPU thread); OpenMM's own bulk NPT density with LJ-PME (this run used A-fine's).
- Decided (Brandon, 2026-11-27): option 2, σ samples in double precision on GPUs with FP64, and OpenMM LJ-PME the GPU
  σ screen there; done in GPU-SCREEN-2 (below).

### SIGMA-F32-1: single-precision σ samples off by a constant per run: the strained boxes' float32 rounding ✅ fixed 2026-12-06
Brandon (2026-12-06): find where the MacBook's single-precision σ error comes from. Report: `Runs\sigma-single-2026-12-06\`
(README; scripts and results there).
- **Found:** in 16 single- and mixed-precision runs, the on-the-fly samples minus the double-precision rerun of the same
  frames is a constant per run, −0.50 to +0.51 mN/m. The SD between runs is 0.28. Within each run the two halves agree,
  and the per-frame differences are Gaussian (rms 5.7-8.8) with no outliers. The constant comes from the strained
  boxes' float32 rounding: OpenMM's kernels take float(L) for the direct space and float(1/L) for PME and LJ-PME, and
  the rounding errors of the +ε and −ε boxes differ. That difference is fixed for a whole NVT run and multiplies large
  box derivatives of the energy. Offset against the lateral rounding difference: correlation −0.82, weighted R² 0.75
  (`results\box_rounding.txt`). GPU-SCREEN-1's mixed-precision +0.30 for C6F14 is the same term for that box.
- **Fixed:** below double precision the samples' strain moves by at most 5 % from `kb_strain` to where the two strained
  boxes round to float32 alike (`openmm_run.float32_matched_strain`; `sigma_kb.txt` notes it). On the CPU platform,
  400 frames each: C9F20 +0.54 ± 0.04 → +0.03 ± 0.04, C6F14 +0.42 ± 0.04 → +0.01 ± 0.04 against the double-precision
  rerun. At the worst strain within 5 % they read −0.63 / +0.77 and −1.91 / +1.84.
- **The MacBook's GPU** (OpenCL single; all 10,001 frames of its two most-off C8F18 runs, 6 min): the old strain
  −0.43 ± 0.08 and +0.39 ± 0.08 (the runs read −0.50 and +0.51); matched −0.01 ± 0.08 and −0.05 ± 0.07. With the
  force correction below (per-frame rms 7.5 → 0.6): old −0.395 / +0.343 ± 0.006, matched −0.032 / +0.061 ± 0.006.
  So ~90 % of the offset goes.
- Not changed: test-area samples at single precision keep the box term (off by default there). The per-frame noise
  (rms ~8.5 on the MacBook) comes from rounding the strained positions to float32. It averages out; a force
  correction, Σ F·(x_f32 − x) from the same evaluation's forces, removes it (measured above). It could make the frame
  check of single-precision runs ~13 times more precise if that ever matters.

### GPU-SCREEN-2: double-precision σ samples on FP64 GPUs; OpenMM LJ-PME the GPU σ screen there · done 2026-11-28 (PR #70)
Brandon's choice of GPU-SCREEN-1's option 2 (2026-11-27). Report: `Runs\md-pilot-2026-11-20\pilot_openmm_ljpme_fp64_report.md`;
the run: `c6f14_oplsaa_openmm_ljpme_fp64\`.
- **Design** (measured on the RX 9060 XT, A-fine's slab with LJ-PME, the run's own loop): the dynamics stay in mixed
  precision and every σ sample is evaluated in a second context of the full System in double precision on the same
  GPU, every 40 fs (`sigma_precision` auto, `kb_every_double` 40): 55 ns/day, against 89 with the biased mixed samples
  every 20 fs, 38 with double ones every 20 fs and 7.2 with the whole run in double (a double MD step costs 14 times a
  mixed one there). Only the `NonbondedForce` in double saves almost nothing (39.7 vs 37.8 ms per sample), and both its
  halves carry the bias (meshes +0.122 ± 0.002, direct space +0.092 ± 0.017 mN/m). Every 40 fs is as precise per ns as
  every 20 fs within 2-5 % (σ's autocorrelation is negative at 40 fs); 50 and 80 fs alias with the bond vibrations.
- FP64 is verified (`openmm_engine.fp64_check`: a double context that gets two stretched bonds' energies right, which
  single and mixed precision cannot); recorded in `doctor`, the machine profile, the segment's `build` in `run.json`,
  `sigma_kb.txt` (`# sigma_precision ...` per segment), the log (`QB_SIGMA`) and `surface_tension.json`.
- The recommendation: on OpenMM with a GPU that has FP64, a slab gets LJ-PME on the GPU (screen and reference); without
  FP64 (Apple) 16 Å + tail stays the OpenMM screen; LAMMPS' GPU package keeps 16 Å + tail. Pilot-table row
  `openmm-ljpme-fp64` (engine "openmm"); `--md-variants openmm` times `openmm-gpu-ewald` too, and OpenMM's slab
  benchmark includes its σ samples' cost.
- **Validation** (2 + 10 ns, the workstation's GPU, the supervisor, WMI below normal, one CPU thread; 2026-11-27 20:12 to 2026-11-28 01:16; analysed 2026-11-28 by the QuantaBench chat after the worker stopped at a
  server restart): **σ 12.52 ± 0.39 mN/m** (10 x 1 ns blocks; halves 12.51 / 12.53) against A-fine's 12.62 ± 0.40 (−0.8 %) and the four
  LAMMPS runs pooled 12.46 ± 0.23 (+0.5 %); Freire's fit +1.6 %. **The frame-rerun check passes:** on the fly − a double-precision LAMMPS
  rerun with A-fine's settings = +0.006 ± 0.001 mN/m over 10,001 frames (rms 0.08; GPU-SCREEN-1's mixed samples: +0.30 ± 0.08; the
  criterion 0.26), the same +0.006 OpenMM-vs-LAMMPS model offset GPU-SCREEN-1 measured. Plateau −0.41 % against the bulk, drift +0.3 Å,
  57 ns/day beside CREST (A-fine: 5.9 on 8 CPU threads). Pilot-table row filled; report `pilot_openmm_ljpme_fp64_report.md`.
- Follow-ups: the sample interval for other molecules (40 fs was checked for C6F14 only: `thinning_table` on a 10-fs
  series of the new molecule); the `--rerun openmm-gpu` idea from GPU-SCREEN-1 (the double context could rerun the
  frames on the GPU); with double samples the frame rerun is a confirmation only (per frame within 0.07 mN/m of LAMMPS
  here), so fewer saved frames would do.

### MTS-2: MTS 4/2 fs is the default for liquids without hydrogen · in-PR 2026-12-24
Brandon approved it on 2026-12-24 after two more liquids (perfluorodecalin, perfluorodibutyl ether) agreed with plain
2 fs: docs/ENGINES.md, "Multiple time stepping".
- **Built:** `md.liquid.default_mts` decides when a liquid-slab folder is written without `--mts`: 4/2 fs (nonbonded
  split) on OpenMM for a molecule without hydrogen at 2 fs, when the outer step is within a quarter of the fastest
  bond's period and the slab's intervals are even; else off. `--mts off` and Simulate's Multiple time stepping row turn
  it off. Recorded as `mts_source` and `mts_why`. Campaigns follow it (`mts` in campaign.json; a liquid with a run built
  without MTS keeps its runs alike). The methods text names the films that ran with it. Existing folders are untouched.
- **Limits, said in the docs:** two runs each way cannot show a shift of σ under about 2 mN/m; the density (within
  0.04 %) is the sharp check. Plain 3 fs reads about 5 % low and is not offered.
- **Open:** `md liquid-slab` itself has no time-step option, so its folders stay at 1 fs without MTS (a `--timestep 2`
  there would make the default reachable from that command). MTS in the bulk NPT and in the bulk-liquid recipe (MTS-1's
  follow-up) is still not built. A third liquid with a polar group (a perfluoro ketone or nitrile has a faster bond;
  the writer turns MTS off where the fastest bond is too fast for 4 fs) has not been run both ways.

### MTS-1: Multiple time stepping for OpenMM slabs · done 2026-12-08: the opt-in option, validated 2026-12-07
From the QuantaBench chat (2026-12-06): does evaluating the expensive forces less often speed up the OpenMM slabs
without changing σ? Report: `Runs\mts-bench-2026-12-06\README.md`.
- **Built** (opt-in, default off): `md liquid-slab --mts OUTER/INNER [--mts-split nonbonded|reciprocal]` and
  `md setup --template liquid-slab-2fs --mts 4/2`; `openmm_engine.mts_integrator` (BAOAB-RESPA with the forces kept
  between steps and the temperature reported from the mid-step velocities), the slab's NVT only, every count of
  steps unchanged, a pre-flight check (`mts`). docs/ENGINES.md, "Multiple time stepping".
- **Measured** (the 10,088-atom C8F18 slab, 170 ps per variant): on the MacBook's GPU, production at 2 fs went from
  107.8 ns/day to 142.8 with the nonbonded forces every 4 fs (1.32 x, the same as plain 3 fs) and 171.8 at 6/3
  (1.59 x). On the workstation (OpenCL mixed, with the double-precision σ samples every 40 fs and the test area,
  which MTS does not shorten): the dynamics 1.44 x at 4/2 as on the Mac, but production only 76.3 → 84.1 ns/day
  (1.10 x), and 94.0 at 6/3 (1.23 x); one double-precision σ energy there takes 12.4 ms against 1.0 ms for a force
  evaluation. The energy drift stayed at the plain runs' own level (mixed precision: 2 fs inner step −53 to +44
  ± ~22 kcal/mol/ns, plain 2 fs included; a 3 fs inner step drifts −111 to −197 with or without MTS). The bond and
  angle energies agreed within 0.4 %. σ cannot be judged from 170 ps (±5-6 mN/m).
- **Validated (2026-12-07, `Runs\mts-validation-2026-12-06\`, code 8766592):** 4/2 fs, nonbonded split. MacBook
  c8f18_mts_mac_a 16.04 ± 0.71 and _b 17.16 ± 0.91 (σ corrected by each run's FP64 frame check: this code predates
  SIGMA-F32-1), workstation c8f18_mts_a 16.45 ± 0.99 (FP64 samples; test area 16.68 ± 0.81). The three pooled
  (inverse-variance) 16.46 ± 0.49 against the 1 fs pool 16.11 ± 0.27 (+0.35 ± 0.56, z 0.6) and the four 2 fs runs
  16.13 ± 0.34 (+0.33 ± 0.60). Slab speed: MacBook 137.3 ns/day against 100.5-101.3 at plain 2 fs (1.36 x);
  workstation 85.5 against 72.4 and 76.6 (about 1.15 x). The second workstation run and the C6F14 run were not run.
  Brandon OK'd the merge 2026-12-08.
- **The validation set as planned** (2026-12-06). It follows the 2 fs study (`Runs\timestep-2fs-2026-12-02`). The
  C8F18 1x box gets 1 ns bulk + 2 ns settle + 10 ns production with `md setup --template liquid-slab-2fs --mts 4/2`
  (the nonbonded split) and new seeds: 2 runs on the MacBook and 2 on the workstation, plus 1 C6F14 run on the
  workstation, each with its FP64 frame rerun. It compares against the 1 fs pool (16.15 ± 0.28), the four 2 fs runs
  (16.02 ± 0.34) and C6F14's 12.52 ± 0.39. The four C8F18 runs pooled give about ±0.38, so the difference from the
  1 fs pool is known to about ±0.47 mN/m (as in the 2 fs study). Built 2026-12-06 (`Runs\mts-validation-2026-12-06`,
  this PR's code frozen; the 2 fs runs' recipe and intervals with `mts_every` 2). GPU time, from the 2 fs runs'
  own timings: about 2.6 h per MacBook run (1.32 x) and 3.5-3.9 h per workstation run (1.10 x): about 5.2 MacBook
  hours and 11 workstation hours, plus a frame rerun per run on the CPU. If the 3 fs study passes, the same set runs
  with `--mts 6/3` instead.
- Follow-ups: MTS in the bulk NPT (the kept forces would have to be evaluated again after each barostat move);
  the Simulate panel's Protocol step (`md setup --template liquid-slab-2fs --mts 4/2` and `md liquid-slab --mts`
  have it; the panel does not offer it yet).

## Needs Brandon (hardware / Windows / decisions)

- **HW-1 · done 2026-10-28:** ROCm 7.2.1 PyTorch 2.9.1 on the Windows workstation sees the RX 9060 XT (matmul
  6.1 TFLOP/s fp32). But: no QuantaBench engine runs on it yet (see GPU-1, GPU-2), and AMD's Windows
  wheel ships a slow CPU BLAS (52 vs 881 GFLOP/s for PyPI's CPU torch), so CPU work got ~17x slower.
- **HW-2 · done 2026-11-05:** dxtb and AIMNet2 on the RX 9060 XT (single + batched), energies CPU vs GPU:
  see GPU-1 (AIMNet2 ~10x faster on the GPU) and GPU-2 (dxtb works but is 5-8x slower there).
- **HW-3 · needs-Brandon:** GUI on Windows 11. Done 2026-10-27: the full suite including all GUI tests
  passes natively on the Windows workstation (Radeon RX 9060 XT, OpenGL 4.6) with pyvistaqt 0.12; pyvistaqt 0.13
  crashed (now pinned `<0.13`). Still to check by hand: HiDPI picking feel, 20k-atom slab frame rate.
- **HW-4 · needs-Brandon:** LAMMPS `in.smd` with the GPU (OpenCL) build on Windows.
- **DEC-1 · done 2026-11-23:** approve `docs/SIMULATE_DESIGN.md` (after RES-1). Approved (SIM-1).
- **VAL-1 · done 2026-11-05:** tooling merged from `feat/validate` (see VAL-1 above); the Spartan wide table of
  the PFAS QSAR run is the reference. Still needs-Brandon: a re-import for the new key columns and the charge
  mismatches (the 300-molecule gas/water run is done). The Essential 76 ωB97X-D comparison is VAL-2.

## Later (from ROADMAP)
Orbital isosurfaces, NMR (PySCF), properties inspector,
align/overlay, constraints/scans/TS, isomer/tautomer enumeration (branched vs linear PFAS),
substructure search over results, force-field assignment (OpenFF/GAFF2/OPLS), cross-molecule GPU
batching, process-pool CPU stage.
