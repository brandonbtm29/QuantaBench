---
title: Running jobs
order: 30
keywords: job, jobs dock, queue, new job, run, F5, review, cancel, resume, progress bar, ETA, estimating, stalled, stopped, notification, outside runs, assistant, Claude, MCP, Model Context Protocol, MD run, run queue, overnight, one after another, status bar, Ctrl+J
---

# Running jobs

Every build QuantaBench runs is a **job**: a list of molecules, the settings to build them with, and a run folder
that keeps the results. This chapter covers:

- starting a job: Run (F5) with the review before it, and Build > New job... (Ctrl+J);
- MD runs as jobs, and many of them one after another;
- the queue and the **Jobs** dock;
- progress bars and ETAs, and what "~" and "estimating..." mean;
- cancelling and resuming;
- runs started outside this window: what "stalled" and "stopped" mean;
- notifications and the other options;
- the same from the command line.

Where a job runs (this computer or another one) and how much of a computer it may use is in
[Your computers](40-your-computers.md).

## Starting a job

### Run (F5): the Pipeline dock's settings

**Run all** and **Run selected** in the Pipeline dock (Build > Run, F5) build every molecule of the Molecules list,
or the selected ones, with the Pipeline dock's settings. The job is called "Run all: 40 molecules" or "Run selected:
3 molecules" in the Jobs dock.

Before it starts, the **review** looks at the molecules with those settings: the batch's profile (each part with its
counts, the methods that can take the batch, and where each step runs: in the gas phase or a solvent model), the
findings, most severe first, each with **Apply** (it changes the Pipeline dock's settings and reviews again) and
**Explain** (the Methods guide), and three presets (Fast screen, Recommended, Careful). **Run** starts the job when
there is nothing to warn about, **Run anyway** when there is, and **Cancel run** drops it. The review never blocks a
run: one that fails says so, and the run can go ahead.

- Build > Review before each run turns the review before a run off and on (on by default).
- Build > Review molecules... (F6) opens it at any time, without starting anything.

### Build > New job... (Ctrl+J): a job with its own settings

The job dialog (also the **New job...** button next to Run, and in the Jobs dock) sets up one job without changing the
Pipeline dock: the job carries its own settings. It starts filled from the Pipeline dock and has four pages:

| Page | What it sets |
|---|---|
| Job | the name, which molecules (selected or all), a recipe (Screen, Standard, Careful, or one of your own) and the task: conformer distribution, optimize, single point or frequencies |
| Level | the level of theory by family (force field, tight binding, semi-empirical, ML potential; engines that are not installed are listed, greyed out, with why), the solvent and its model (ALPB or GBSA, for the xtb program and tblite), charge and multiplicity, the conformer search, the rank step and the DFT (QM) stage |
| Resources | where it runs (**Run on**: this computer, a worker, or Auto), threads, priority, GPU, the memory per DFT job and the time limit per molecule; for this computer, the device planner's times for CPU only, GPU only and GPU + threads, and the fastest |
| Review | the same review as before a run, for this job's molecules and settings; Apply sets the dialog's fields |

**Submit** puts the job in the queue; it starts at once when nothing runs. **Save as recipe...** keeps the dialog's
level, task and conformer settings as a recipe of your own, offered on the Job page from then on.

The **GPU** choice is for the engines that run on PyTorch: ML potentials (AIMNet2, MACE) and dxtb. Auto uses a GPU
when PyTorch sees one, Off keeps them on the CPU, and **On (require it)** stops the job if there is none. The line
under the choice says what PyTorch can use in the environment the app was started from, and whether the GPU
environment runs the ML stages on the GPU instead ([the launchers](10-getting-started.md#starting-quantabench-the-launchers-and-the-python-environments)).
For a job on this computer the dialog refuses On (require it) when this environment's PyTorch sees no GPU, instead of
letting the job fail at its start; a job for a worker uses that worker's GPU. The MD engines (OpenMM, LAMMPS) find the
GPU on their own, whatever this choice says.

How Run on, workers and the device planner choose a computer:
[Run on](40-your-computers.md#run-on-one-job-on-one-machine-app) and
[the device planner](40-your-computers.md#cpu-gpu-or-both-the-device-planner).

### MD runs

**Run MD folder...** in the Simulate dock runs a folder that the dock or one of the `quantabench-cli md` set-up commands
wrote (`md liquid-slab`, `md bulk-liquid`, `md transport`, `md water-slab`, `md solvation`, `md water-surface`, `md smd`). The run
is a job of its own, run by a supervisor process beside the window: its progress is in ns, with ns/day and the time
left, and it lists its stages (the bulk liquid, the slab's settle time, the production). One MD job runs at a time on
this computer, beside the window's builds. Closing the window leaves an MD run going; Run MD folder... on a folder
that is already running follows it instead of starting it again.

### Many MD runs, one after another

The Jobs dock forgets its waiting runs when the window closes. For a night or a week of runs use the **Run queue** dock
(View > Run queue, a tab beside Jobs in the Simulate workspace):

1. Write the run folders first, with **Write** in the Simulate dock or an `md` set-up command.
2. **Add to queue** in Simulate's Runs step puts the selected one at the end of the queue. **Add runs...** in the dock lists all
   that are written and not finished.
3. **Start**. The queue is a process of its own: close the window, and it goes on.

![The Run queue dock: one run done, one failed, one running and two that wait, on made-up runs](img/run-queue.png)

After each run it makes the analysis, for a slab the surface tension, and puts the result into the last column. The start and
end times with a ~ are estimates from the runs this queue has finished, so the first run has none.

- **Pause after this run** lets the current run finish and starts no other. **Pause now** stops the current one at its next
  pause point with a checkpoint. **Resume** goes on.
- **Times...** lets the queue keep to the clock. It works in the hours you give it, at first the computer's time window from
  View > Machines, and it can pause once at a time and go on once at a time: "the computer is mine from 11:00". When it is time,
  the current run stops with a checkpoint and later goes on from there. **Resume** outside the hours lets it work until they end
  the next time.
- A run that fails or blows up is marked with the reason, and the next one starts. Choose "wait for Resume" beside **After a
  failed run** to look first. Right-click > **Try again** lets a failed run wait again, but not one that blew up: write that one
  again with another seed.
- A run that was cut off, by a restart for example, continues from its last checkpoint. After a restart press **Start** once more.
- If you pause the running one by itself, in the Jobs dock or with `md pause`, the queue waits for Resume.
- While the whole computer is paused, or every computer ([Pausing](40-your-computers.md#pausing-and-resuming-by-hand)), a line at
  the top says so, and the queue waits. It goes on by itself afterwards, unless it is paused by itself as well.
- One MD run at a time: the queue waits while another run goes on this computer. The other way round nothing waits: **Run** in the
  Simulate dock starts at once, also beside a run of the queue.
- Runs that belong together can keep one version of QuantaBench. Put a copy of the `quantabench` package into a folder `code`
  beside them, and the queue runs them with that copy.

Computers that share the settings folder see each other's queues: choose the computer at the top left. You can add, move and
pause there. Only Start has to be pressed on the computer itself. The run folders must be at the same place under the home folder
of both, as in a synced folder.

Runs of one liquid with replicas, seeds and a summary table are better off as a
[campaign](35-molecular-dynamics.md#running-it).

## The queue and the Jobs dock

The window's builds run **one at a time, in the order you submit them**. A job for a worker does not wait in this
queue: it is sent at once and followed from here. MD jobs run beside the builds (one at a time).

The **Jobs** dock (View > Jobs; in the Calculate workspace it sits next to Results) lists every job of this window.
Every job you submit (Run, the job dialog, Resume run folder, Run MD folder...) brings it into view, in any workspace,
and it stays open after the job ends:

| Column | What it shows |
|---|---|
| # | the job's number in this window |
| Job | its name: "Run all: 40 molecules", the name you gave in the job dialog, "MD: ..." |
| Machine | this computer, or the worker it runs on |
| Status | queued, running, cancelling, paused (an MD job at a pause point), done, failed, cancelled |
| Progress | a bar, the count, the rate and the ETA (below) |
| Time | how long it has run |

Under a running job its parts are listed: an MD job's stages, a build's molecules that are running now with their
step (conformers, refine, ...) and how long they have been at it. Below the list:

- **Cancel**: a queued job never starts; the running build stops after its current step (as Build > Cancel,
  Shift+Esc) and the next job starts; a job on a worker is cancelled there; an MD job pauses (below).
- **Up** and **Down** move a queued job; **Resume** continues a paused MD job; **Open output folder**; **Clear
  finished** removes the finished jobs from the list (their run folders stay).
- The selected job's settings, run folder and log (its last 2,000 lines; every line also goes to `jobs.log` in the
  app's log folder: [Logs](60-troubleshooting.md#logs-run-folders-and-what-to-send)).
- A line of what the running job uses: its threads, GPU and memory settings, and this computer's live load,
  temperatures and memory.

A small bar in the status bar, at the bottom of the window, sums up every running job (and the runs started outside
this window, below); click it to show the Jobs dock.

## Progress bars and ETAs

A job's Progress cell draws a bar whenever its fraction is known, then the count, the rate and the ETA:
`12 / 40 · 9.5 molecules/h · ETA ~2 h 10 min`, or for an MD run `3 / 13 ns · 20 ns/day · ETA 12 h`.
Each job writes its progress into a small file in its run folder (`progress.json`), which is also what the Jobs dock
reads for runs started elsewhere.

How the ETA is made:

- **An MD run:** the ns left at the run's current ns/day.
- **A build or a batch:** the molecules left, weighed by what each will cost where every molecule runs CREST (the
  CREST cost model, from the molecule's atoms and rotatable bonds), else counted; until enough molecules of this run
  have finished, the speed of the earlier runs of the same run folder. A running molecule's line says how long CREST
  is expected to take, where this computer has a fitted cost model.
- **Frame reruns, test-area runs, benchmarks:** the rate over the last minutes.

What the ETA's form tells you:

| It says | It means |
|---|---|
| `estimating...` | not enough data yet for any number: no ETA is better than an invented one |
| `~25 min` | a rough estimate from few data points, rounded coarser |
| `12 min`, `3 h 40 min`, `2.5 days` | an estimate rounded to what the data can say |
| `< 1 min` | nearly done |

ETAs assume the job keeps its speed. A computer that gets busier, sleeps, or (for a batch) reaches the slower
molecules of its list makes them grow; molecules that work sharing moved to another computer still count in a
batch's ETA until the batch ends.

## Cancelling and resuming

- **A build** stops after its current step when you cancel it. The molecules it finished are kept in its run folder,
  and **Build > Resume run folder** continues the unfinished ones with the settings stored in the folder (the folder
  opened with File > Open run folder..., or the last one). The run folder's job table (`jobs.sqlite`) is what makes
  this work, also after a crash or a restart.
- **An MD run** pauses at its next pause point when you cancel it: it writes a checkpoint and its status becomes
  paused. **Resume** (in the Jobs dock) queues the folder again and the run continues from the checkpoint.
- A job that will not stop, or a computer that was paused: [Troubleshooting](60-troubleshooting.md#a-job-that-will-not-cancel-a-paused-machine).

## Runs started outside this window

Under the queue, the Jobs dock lists the runs this window did not start: MD runs, batches (`batch run`), frame reruns
and test-area runs started from a terminal or a script, command chains (a script's folder with a `run_status.txt`),
this computer's benchmarks, and the jobs of every worker that answers. It finds them in the output folder (every few
seconds, in the background; the other computers' runs arrive there through the synced folder), and asks the workers
while the dock is shown. **Refresh** looks again now.

They are **read-only**: the list shows each run's machine, kind, state, progress and ETA, and **Open folder** opens its
folder, but nothing here pauses, cancels or resumes them. Do that where they run (`quantabench-cli md pause`, the
worker's own job list, the script).

Their states:

| State | Meaning |
|---|---|
| running | its progress record is fresh |
| stalled | its record has had **no update for 5 minutes** (or five of its writer's update intervals, if longer; for a command chain, no file of its folder changed for 30 minutes). It may still be running on a computer that is asleep, offline or not synced yet, or it may have hung; nothing was stopped |
| stopped | it ran on this computer and its process is gone: the window or terminal was closed, it crashed, or the computer restarted |
| done, failed, cancelled, paused, interrupted | as its record says, with the reason when it failed |
| ended | a command chain that wrote its exit line without an exit code |

A run that has ended or stalled stays listed for **24 hours** after its last update (Tools > Settings > Jobs changes
how long); a running one always is.

## Notifications and the other options

The Jobs dock's **Options** menu, and **Tools > Settings > Jobs** with the same choices:

- **Notify me when a job ends or fails, or a run stalls** (on): a desktop notification (Windows' notification centre,
  macOS' Notification Centre, a Linux desktop's tray) when a job of this window ends or fails, and when a run started
  outside ends, or turns stalled while it was running. A run already stalled or ended when the window opens gives
  none. Clicking a notification shows the Jobs dock. Where the system has no tray the choice is greyed out in the
  menu; the setting is kept.
- **Show runs started outside this window** (on), and on the Settings page how long an ended one stays listed
  (24 h).
- **Progress bar per machine in the Machines dock** (off): a Progress column there, one bar per computer for the jobs
  running on it.

These change only what the window shows; no job runs differently.

## On the command line

| To | Run |
|---|---|
| build a list of molecules | `quantabench-cli build ...` (`--resume RUN_DIR` continues a run folder) |
| run a long batch in phases, resumable | `quantabench-cli batch run ...` |
| run, pause or resume an MD folder | `quantabench-cli md run DIR`, `md pause DIR`, `md resume DIR` |
| run many MD folders one after another | `quantabench-cli md queue add DIR... --start`, then `md queue`, `md queue pause`, `md queue resume` |
| see where every run in a folder is | `python -m quantabench.job_progress FOLDER` (`--hours 48`, `--json`) |
| see this computer's load live | `quantabench-cli monitor` |

The progress records are plain JSON, so a run started on the command line shows its bar in the Jobs dock of any
window whose output folder holds it, on any computer the folder is synced to.

## From Claude or another assistant

QuantaBench can hand its tools to an assistant that speaks the Model Context Protocol, such as Claude Desktop or Claude
Code. You ask in words ("Which of these ten molecules has the largest dipole?", "How far is the hexane slab?", "Set up
PFBS on water at 60 Å² per molecule"), and the assistant looks things up, starts the work and reads the results here.

```
quantabench-cli mcp --config
```

prints what to put in the assistant's settings on this computer. After that the assistant starts the server by itself.

| It can | With |
|---|---|
| read both guides, the engines of this computer, the MD templates | `methods_guide`, `user_guide`, `doctor`, `md_templates` |
| look up measured values and PubChem | `measured_properties`, `pubchem_lookup` |
| draw a molecule, put everything known about it on one page, review a list before a build, estimate partition coefficients, pKa, bond strengths, binding energies and the area of a molecule, fit a surface tension isotherm | `draw_molecule`, `molecule_sheet`, `review_molecules`, `partition_coefficients`, `pka`, `bond_strengths`, `binding_energy`, `monolayer`, `surface_tension_isotherm` |
| see the runs, how far they are, their reports and tables | `list_runs`, `run_status`, `read_report`, `read_table` |
| start a build; check, write, start, pause and analyse an MD run | `build_molecules`, `check_md_setup`, `set_up_md`, `start_md_run`, `pause_md_run`, `analyze_md_run` |

What it cannot do: reach a folder outside the output folder (unless you add one with `--folder DIR`), change the settings,
overwrite or delete a run, or run a program of its own choice. The tools that start or write something are marked, so the
assistant can ask you before each; `--read-only` leaves them out altogether. What a tool returns goes to the assistant and
so to the company that runs it: leave out folders whose results must stay with you. A build or an MD run that an assistant
started goes on when you close the assistant, and shows in the Jobs dock like any other.

An assistant can still pick a wrong method or misread a number. The reports it reads have errors and notes in them; ask for
those, and check a result that matters in the window.
