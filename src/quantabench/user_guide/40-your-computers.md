---
title: Your computers
order: 40
keywords: machines, workers, budget, priority, pause, pause all, resume, time window, battery, grid, benchmark, Tailscale
---

# Your computers

QuantaBench can use more than one computer. A laptop and a workstation can share one batch of molecules, a job set
up on the laptop can run on the workstation, and you decide for each computer how much of it QuantaBench may use and
when. This chapter covers:

- workers, and why you would add a second computer;
- adding a computer: what it needs, Tailscale, the shared Settings folder and its token;
- the Machines dock and `quantabench-cli machines`;
- benchmarks: what they measure, when to run them again, "Not now";
- budgets: run priority, free threads, Max CPU, lanes;
- when a computer may work: a time window, pausing on battery;
- pausing one computer or all of them, and what happens to the work;
- running work elsewhere: Run on, grid runs, work sharing, long batches;
- a computer that closes its lid or goes offline;
- CPU, GPU or both: the device planner;
- recipes.

Part of this is in the app (the **Machines** dock, **Run on** in the job dialog) and part only on the command line
(`quantabench-cli ...`). Each section says which, and the table at the end sums it up.

## Workers: why add a second computer

A **worker** is QuantaBench running as a small service on a computer: `quantabench-cli worker`. It waits for jobs from
your other computers, runs them with that computer's own engines, threads and GPU, and writes the results into a run
folder of its own. The app alone is not a worker: a computer helps the others only while its worker runs.

Reasons to add one:

- **More molecules per hour.** A batch split over two computers finishes sooner, and the split follows each
  computer's measured speed.
- **The right hardware for the job.** A job can go to the computer with the GPU, the engine it needs (CREST has no
  native Windows build, for example) or the free cores.
- **Idle time.** A laptop can take work only at night, or only while plugged in, and give back what it has not
  started when you close the lid.
- **Your own computer stays free.** Send the job to another computer and keep working.

Words used in this chapter:

- **Machine:** one computer, known by its name (its host name in lower case; inside WSL, with `-wsl` added). The
  examples use `workstation` and `laptop`. On the command line, `local` means this computer.
- **Lane:** one process that works on one molecule at a time. A batch with 6 lanes works on 6 molecules at once.
- **Share:** the part of a batch that one machine runs.

## Adding a computer

### What every computer needs

| What | Why |
|---|---|
| QuantaBench, the **same version** on every computer | A worker refuses jobs from another version. Installing: [Getting started](10-getting-started.md). |
| The engines your jobs use (xtb, CREST, MOPAC, Psi4, LAMMPS, ...) | A worker refuses a job whose method it does not have. |
| **Tailscale**, signed in to the same tailnet on every computer | All traffic between the computers goes over Tailscale, which encrypts it. A worker listens only on its Tailscale address. |
| The **Settings folder**, synced between the computers (QuantaBench is set up for SyncThing) | It holds the worker token, the list of machines and each machine's own settings. |
| Best also the **output folder**, synced the same way | Results are then read where SyncThing put them; otherwise they are downloaded from the worker as a zip. |

### The shared Settings folder and the token

QuantaBench keeps its settings in one file, `settings.json`, in its Settings folder. Point every computer at the same
synced folder, for example `~/SyncThing/QuantaBench/Settings`:

- in the app: Settings > Folders > Settings folder > **Change...**;
- on the command line: `quantabench-cli settings --set-dir "~/SyncThing/QuantaBench/Settings"`;
- while installing: the install script's `--settings-dir` (`-SettingsDir` on Windows).

The file is shared, but what belongs to one machine (its lanes, run priority, free threads, time window, program
paths) is stored under that machine's name, so each computer keeps its own values.

The Settings folder also holds `machines/<name>.json`, each machine's profile (hardware, engines, benchmarks, and the
address of its worker while one runs). That is how the computers find each other.

**The token.** The first time a worker starts, it creates a shared secret, the worker token, and saves it in
`settings.json`. Every request from one computer to another carries it. Keep it private: don't paste `settings.json`
into an issue, a chat or a screenshot. The token never appears in machine profiles, logs or the workers' answers, and
QuantaBench sends it only to Tailscale or local addresses (unless you override that with `--allow-any-host`, which
sends it unencrypted).

Start the first worker on one computer and wait until `settings.json` has synced to the others before you start the
next one. Two first starts at the same time make two tokens, and SyncThing reports a conflict.

**Settings > Machines** lists every computer the Settings folder knows, as last stored (nothing there asks a worker),
and holds what the workers share: addresses typed by hand for computers the registry has none for, where a worker
listens and on which port, the token (hidden until *Show the token*; *New token...* replaces it, and every worker then
needs a restart once the settings have synced) and how long a grid run waits for a computer that went quiet.

### Step by step

1. Install QuantaBench on the new computer, the same version as on the others, and point it at the shared Settings
   folder. Wait until SyncThing has brought `settings.json` over.
2. Install Tailscale and sign in.
3. Let the worker's port through the firewall.
   - **Windows**, once, before the first start, in PowerShell as administrator:

     ```powershell
     New-NetFirewallRule -DisplayName "QuantaBench worker (Tailscale)" -Direction Inbound -Action Allow `
       -Protocol TCP -LocalPort 8765 -InterfaceAlias "Tailscale" -RemoteAddress 100.64.0.0/10 -Profile Any
     ```

     If Windows still asks whether Python may accept connections, choose **Allow**. Cancel creates block rules,
     and block rules win over the allow rule.
   - **macOS**: if the firewall is on, the first start asks whether Python may accept incoming connections. Choose
     **Allow**.
4. Start the worker from a terminal in the QuantaBench folder:

   ```
   .venv\Scripts\quantabench-cli worker      (Windows)
   .venv/bin/quantabench-cli worker          (macOS, Linux)
   ```

   It prints `QuantaBench <version> worker '<name>' at http://<its Tailscale address>:8765; ...`. On a Mac, start it
   in your own session (Terminal, or the LaunchAgent below), not over SSH: a worker started over SSH was not
   reachable.
5. On its first start the worker **benchmarks the computer** (a few minutes; see Benchmarks below) before it takes
   jobs. Meanwhile the Machines dock shows it as *benchmarking*.
6. Check from another computer: View > Machines > **Check workers**, or `quantabench-cli grid machines`. The new
   machine should show as *idle*.
7. Make the worker start at login: a scheduled task on Windows, a LaunchAgent on macOS. The commands are in the
   setup sections of [docs/WORKERS.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/WORKERS.md).
   QuantaBench does not install these services itself.

Ctrl+C stops a worker after the molecule in progress; its next start resumes the jobs it had not finished. At login
the worker waits up to 2 minutes for Tailscale to come up.

Options you may want (`quantabench-cli worker --help` lists them all): `--name NAME` (another machine name),
`--lanes SPEC`, `--priority normal|low|background`, `--free-threads N`, `--bench always|never` and
`--bench-methods default,md` (benchmarks at start), `--port` (default 8765).

### After an update

Every computer has to run the same QuantaBench version. Update them all (Help > Check for updates, or
`quantabench-cli update`), then restart each worker while it is idle: a running worker keeps the code it started
with.

- On this computer, Help > Check for updates waits while its worker runs a job. Afterwards it offers **Restart this
  computer's worker too** when the worker is kept running by the scheduled task or the LaunchAgent;
  `quantabench-cli update --restart-worker` does the same. A worker you started by hand: Ctrl+C, then start it again.
- On Windows, stop the worker before an update that upgrades packages (`quantabench-cli update --upgrade-packages`):
  Windows locks the files of a running program.
- The Machines dock shows a version difference in its Status column ("version X (here Y)"), and Run on lists a
  worker of another version as unavailable.

## The Machines dock

View > **Machines** opens it, as a tab beside the Pipeline dock. At its top, a line about this computer: its lane
setting and what it means for the current method. Below it, **Pause every computer**, and one row per machine, this
computer first.

![The Machines dock with a laptop and a workstation](img/machines.png)

| Column | What it shows |
|---|---|
| Machine | Its name, with "(this computer)" for yours. |
| Status | *idle*, *busy*, *benchmarking*, *paused (drain)* or *paused (now)*, "N queued", *unreachable*, *no worker*, or *worker (not checked)* until you click Check workers. *All its work* or *every computer* says which pause holds. *Not confirmed* means that its worker or its MD queue is at work and has not said yet that it has read the pause, or its end. A paused laptop that is asleep shows *paused (last said)*. After it, a recent worker adds its live CPU load, clock, temperature and GPU load. |
| Split | Its part of a grid run: *Auto (measured speed)*, *Manual weight* (with the weight beside it) or *Off*. Saved as soon as you change it (see Grid runs). |
| Share | How many molecules of the current list it would get in a grid run with the Pipeline dock's method. Choose a method other than auto to see it. |
| Run | **Pause** or **Resume**, for all the work of that computer. The arrow beside Pause has **Pause now** and **Pause its molecule jobs only**. |
| Hardware | Operating system, CPU, cores and threads, memory, GPUs. |
| Throughput (molecules/h) | Its throughput benchmark, per engine and device. |
| MD (ns/day) | Its MD benchmark; the tooltip has the whole record. |
| Updated | How old its profile is. |

The buttons under the table:

- **Check workers** asks every known worker for its status (a few seconds). The Status column, **Pause its molecule
  jobs only** of the other machines and their MD benchmark notices need it.
- **Benchmark this computer** runs the throughput benchmark here.
- **Run MD benchmark** runs the MD benchmark on the selected machine (this computer when no row is selected).
- **Open registry folder** opens the `machines` folder of the Settings folder.

Select a row to see and change that machine's **Processing budget** (see Budgets below).

The **Machine monitor** strip in the Pipeline dock, above Run all, shows the live CPU and GPU load, clock,
temperatures and memory of this computer and of every worker that answers, with the last 10 minutes as small charts.
`quantabench-cli monitor` prints this computer's numbers, one line per sample (`--worker NAME`: a worker's).

### On the command line

```
quantabench-cli machines             # every machine: hardware, engines, benchmarks, worker address
quantabench-cli machines --json      # the same as JSON
quantabench-cli grid machines        # which workers answer now: version, queue, paused or not
quantabench-cli machines set NAME    # with no other option: that machine's budget, split, window
```

`quantabench-cli machines` adds a note under a machine whose profile is more than 30 days old, that runs another
QuantaBench version, or whose MD benchmark comes from an older benchmark version. `quantabench-cli machines --refresh`
writes this computer's profile again (hardware, engines, programs) and keeps its benchmark numbers.

## Benchmarks

QuantaBench measures each computer instead of guessing from its specifications.

### Throughput: molecules per hour

The throughput benchmark times each installed engine (by default MMFF, GFN1-xTB, GFN2-xTB and AIMNet2, where they
are installed) on a fixed set of five PFAS anions, on the CPU and on each GPU the engine can use, for up to 60 s per
engine and device: a few minutes in all, on all cores. The result is molecules/hour per engine and device, such as
`aimnet2@cpu` and `aimnet2@cuda:0`. It uses a short protocol: a production run takes longer, but the ranking of
machines and devices holds.

It is used for:

- the split of a grid run, until a grid of the same protocol has measured the real speeds;
- **Run on: Auto**;
- automatic lanes: an engine gets a GPU lane only where the benchmark says the GPU beats a CPU lane (without
  numbers for both, it gets one);
- the device planner.

It runs:

- **once by itself**, when a computer's worker starts for the first time (jobs wait meanwhile);
- with **Benchmark this computer** in the Machines dock;
- with `quantabench-cli machines --bench default`, or a list such as `--bench mmff,aimnet2`. `--solvent water` times
  the engines with their water model (kept apart from the gas-phase numbers); `--bench-set mixed` adds a few neutral
  organic molecules and a larger one to the set;
- with `quantabench-cli worker --bench always` at a worker's start.

### MD: ns per day

The MD benchmark times LAMMPS on a liquid C6F14 slab of 3,800 atoms, the kind of box a surface-tension run uses. By
default it runs five variants: on the CPU (OpenMP threads) with Ewald dispersion and with a 12 and a 16 Å cutoff, and,
where LAMMPS has its GPU package, on the GPU with the two cutoffs. Each variant runs for up to 60 s; the whole
benchmark takes at most about 6 minutes, plus a one-time set-up of the box. The result is ns/day per variant.
`quantabench-cli machines --bench md --md-variants default,openmm` adds OpenMM on the GPU.

A GPU number is checked against the CPU: both start from the same configuration, and their pressure and energy must
agree. A variant that fails the check shows as *unverified* and is left out of estimates.

It is used by `quantabench-cli md estimate` (how long an MD run will take), by the long-range recommendation of
`md liquid-slab` and by the device planner. Without LAMMPS it is skipped, with the reason.

It never runs by itself. Run it with:

- **Run MD benchmark** in the Machines dock (this computer, or the selected machine through its worker);
- `quantabench-cli machines --bench md`, or `--bench default,md` for both benchmarks;
- `quantabench-cli worker --bench-methods default,md` at a worker's start (it then measures only what is missing).

Run it while the computer is otherwise idle: other work slows it down, and the numbers come out low.

### When to run them again, and "Not now"

Run the throughput benchmark again after a change of hardware or of PyTorch: **Benchmark this computer**,
`quantabench-cli machines --bench default`, or `quantabench-cli worker --bench always`. The dock's button measures
only this computer; for another computer, run it there.

When a QuantaBench release changes how the MD benchmark measures, the stored numbers no longer compare with new ones.
QuantaBench then asks, and never runs it again on its own:

- The Machines dock shows a notice for this computer at its top, with **Run MD benchmark** and **Not now**. When the
  app starts, the status bar says once that the Machines dock is asking.
- After **Check workers**, it shows a notice for each other machine whose worker reports an older MD benchmark, with
  **Run on \<machine\>** and **Not now**. That machine's worker then runs it while new jobs wait. It refuses while it
  runs a job or is paused.
- **Not now** is remembered for that machine and that benchmark version: the notice comes back only when a later
  release changes the benchmark again. The **Run MD benchmark** button under the table runs it at any time.
- Until it runs again, a machine's MD numbers end in "older benchmark (version N)", and `quantabench-cli machines`
  prints a note with the command to run.

## Budgets: how much of a computer QuantaBench uses

Each computer has its own processing budget. Set it:

- for any machine: select its row in the Machines dock, fill in the **Processing budget** box and click **Save for
  this machine**, or `quantabench-cli machines set NAME ...`;
- for this computer, also in Settings > Compute (Run priority, Leave free, Parallel lanes).

Both write the same values, for that machine only; the other machines' values stay as they are.

### Run priority: normal, low, background

| Level | What it does | When to use it |
|---|---|---|
| normal | Normal CPU and disk priority: the run competes with your programs as an equal. | The computer does nothing else. |
| low (the default) | Below-normal CPU and low disk priority: the run gives way to what you do. | Nearly always. On an otherwise idle computer it should run about as fast as normal (not measured yet). |
| background | Idle CPU and very low disk priority, and at least a quarter of the threads (at least 2) stay free. | Long runs on a computer you are working on. |

The priority applies to the work (the lanes and the programs they start: xtb, CREST, MOPAC, Psi4), never to the
app's window. A job never runs above its worker's own priority. The Processing budget's *default* means the shared
default for machines without a value of their own.

Two limits: raising the priority of a running job works only on Windows (on macOS and Linux it applies from the
worker's next start), and a CREST run through WSL competes with Windows programs at normal priority whatever the
setting. Leave threads free for that.

### Free threads and Max CPU

**Free threads** (Settings > Compute > *Leave free*; default 1, all threads but one) are logical threads that the
automatic budgets never use: with CPU threads on Auto, the thread budget, the automatic lane plan and the threads
CREST may borrow from idle lanes all stay out of them. **Max CPU** says the same as a share: 50 % on a 24-thread
computer leaves 12 threads free. A thread count or lane spec that you type in yourself is used as given.

### Lanes

Lanes set how many molecules of a batch run at once: Settings > Compute > Parallel lanes (*Molecules at once*), the
budget box's *Lanes*, or `machines set NAME --lanes SPEC`.

- `auto`: from the cores, the GPU and the method, never more lanes than physical cores;
- `1`: one process with all the threads;
- `N`: N CPU lanes sharing the threads;
- a full spec such as `gpu:1x4,cpu:5x2`: one GPU lane with 4 threads and five CPU lanes with 2 threads each.

A GPU lane works from the "QuantaBench" launcher too, whose PyTorch is a CPU build: when a GPU environment
(`.venv-rocm`) is beside it and Settings > Compute > GPU environment is Auto, the lane runs on the CPU and sends its ML
refinements to a helper with that environment's PyTorch. The plan then says "cuda:0 in the GPU environment". `auto`
judges such a lane by the GPU environment's benchmark: `aimnet2@gpuenv:cuda:0` (Benchmark this computer measures it
through the helper), else `aimnet2@cuda:0` (measured from that environment itself).

### When a change takes effect

A running worker reads its machine's values every 15 s, once SyncThing has brought the settings file to that
computer.

| Setting | A running worker applies it |
|---|---|
| Run priority | at once, to the lanes and programs that are running |
| Free threads, Max CPU, lanes | with its next job, or after a pause and resume (which restarts the job's lanes) |
| Time window, pause on battery | within about a minute |

## When a computer may work

Both settings below are carried out by QuantaBench on that computer: by its worker, or by a `grid build` running
there. On a computer where neither runs, they do nothing. When they pause the computer, every molecule batch
QuantaBench runs there pauses, one in the app's window included. The MD run queue keeps to the time window by itself
([Many MD runs](30-running-jobs.md#many-md-runs-one-after-another)); other MD runs and campaigns do not.

### A time window

With a time window, a machine works only in those hours of its own local time: in its Processing budget, **Time
window** (for example `02:00-08:00`; `22:00-06:00` runs past midnight; empty means any hour), or
`quantabench-cli machines set laptop --window 02:00-08:00` (`--window none` removes it).

- When the window closes, the worker pauses with drain: the molecules in progress finish and no new one starts. A
  grid run moves the machine's unstarted molecules to the other machines. When the window opens, it resumes, and work
  sharing gives it molecules again.
- It acts only when the window opens or closes. A pause by hand inside the window stays. A resume by hand outside the
  window lasts until the window next closes.
- A worker that starts outside its window starts paused.

### Pausing on battery

A laptop's worker pauses itself (drain) while the laptop runs on battery, and resumes when it is plugged in again; it
checks every 30 s. This is on by default. To let a laptop work on battery, untick **Pause its worker while it runs on
battery** in its Processing budget, or `quantabench-cli machines set laptop --no-pause-on-battery`. A desktop has no
battery and never pauses this way, and plugging in never lifts a pause you made by hand.

On a Mac, the worker keeps the Mac from going to sleep on its own while a job runs, but closing the lid still puts it
to sleep (unless it is on power with an external display). See "When a computer closes its lid or goes offline".

## Pausing and resuming by hand

Pause a computer when you need it for something else, or before you take a laptop away. One pause holds all its work:
molecule jobs, the MD run queue and campaigns. Another holds every computer at once.

| | In the app | Command line |
|---|---|---|
| This computer | **Tools > Pause work > Pause this computer**, or **Pause** in its row of the Machines dock | `quantabench-cli machines pause` |
| Another computer | **Pause** in its row | `quantabench-cli machines pause workstation` |
| Every computer | **Pause every computer** above the table, or in Tools > Pause work | `quantabench-cli machines pause --all` |
| Go on | **Resume** in the same places, or the button in the status bar | `quantabench-cli machines resume`, `resume workstation`, `resume --all` |
| What is paused, and what still runs | the Status column | `quantabench-cli machines paused` |

**Pause** lets what runs finish: the molecules in progress and the current MD run, which can take hours. **Pause now**
(`--now`) stops it at the next checkpoint. A molecule starts again from the beginning later, on this computer or another.
An MD run goes on from where it stopped. You can change a pause into **Pause now** while you wait.

A pause lasts until you resume it, also when the computer restarts.

- **The two are separate.** Resume every computer leaves one that you paused by itself paused. While every computer is
  paused, resuming one of them does not start it.
- **A computer that is off or offline** needs no answer to be paused. The pause waits in the shared settings folder, and
  the computer follows when it is back and the folder has synced. It may work for that moment, so pause it on its own
  keyboard if it must not. *Not confirmed* in the Status column means that its worker or MD queue has not said yet that
  it has read the pause.
- **Not held:** a command that you type in a terminal, such as `build` or `md run`, also when the window shows that run;
  a benchmark that you start on the computer itself; and an MD run of the window once you have closed that window.
  `machines paused` lists these MD runs with the command that stops each, when they are in the output folder, in a
  campaign or on the MD queue's list.
- **WSL2** uses the processor and the GPU of its Windows computer, so the pause of the Windows computer holds it too.
- **A campaign** gives the unfinished runs of a computer that is paused by itself for more than two days to the others. A pause
  of every computer does not do that.
- **After an update,** restart the worker and the MD queue once: programs that were started before this pause existed do
  not follow it. `machines paused` names them, and also a campaign that keeps an older copy of QuantaBench in its folder.

### Only the molecule jobs

The worker, the MD queue and each campaign also have a pause of their own, for one kind of work at a time. These stay as
they are when a computer or every computer is paused and resumed.

- **Molecule jobs:** the arrow beside **Pause** > **Pause its molecule jobs only**, or `quantabench-cli worker pause [NAME]
  [--drain | --now]` and `worker resume [NAME]`. For another computer its worker has to answer. It also holds a batch that
  runs in the window on that computer.
- **The MD queue:** the Run queue dock, or `md queue pause` and `md queue resume`.
- **A campaign:** the Campaigns dock, or `campaign pause` and `campaign resume`.

### What happens to the work

| The work | While the machine is paused | At resume |
|---|---|---|
| A job of its worker | Once its running molecules are done, the job stops and frees its lanes, memory and GPU. The molecules it has not started stay in its job list. | Paused jobs go first and continue from where they stopped, with new lanes, so new lane settings apply. |
| A grid run that is being followed | Within about 5 s the grid sees the pause and gives the machine's unstarted molecules to the other machines, by their speed in this grid. With no other machine to take them, they wait for the resume. | Work sharing gives the machine molecules again. |
| A job sent there with Run on | It waits there (the Jobs dock says "paused on \<machine\>"); nothing moves it elsewhere. | It goes on. |
| Molecules in the app's window on that computer | No new one starts. The batch holds, and keeps its lanes, memory and GPU. It is never moved to another machine. **Pause its molecule jobs only** does not hold a single molecule that you build. | It goes on. |
| The MD run queue | The current run finishes, or stops with a checkpoint after **Pause now**. The next one waits. | It goes on by itself, a stopped run first. |
| A campaign | The same. | The same. |
| An MD run you started in the window | It finishes, or stops with a checkpoint after **Pause now**. Queued ones wait. | The window resumes it first, if it is still open and you have not paused or cancelled that run by itself. |

With **Pause its molecule jobs only** the last three rows do not apply. A single MD run has `quantabench-cli md pause DIR` and
`md resume DIR`. While every computer is paused, a grid run moves nothing, because the others are stopping as well.

## Running work on another computer

### Run on: one job on one machine (app)

Build > **New job...** (Ctrl+J), **Resources** page, **Run on**:

- **This computer** (the default).
- **A worker** by name. The dialog asks every known worker whether it answers. A worker that answers and runs the same
  QuantaBench version can be chosen ("idle", or "N job(s) there"); the others are listed as unavailable, with the
  reason in their tooltip.
- **Auto (the fastest free machine for this job)**, chosen when the job is sent among this computer and the workers
  that answer: the highest speed for the job's method (the speeds the Split column uses), shared by the jobs the
  machine already has. This computer wins a tie.

A job on a worker uses that computer's threads, GPU, priority and lanes, so those fields are greyed out; the memory
per DFT job and the time limit per molecule go with the job. The job is sent at once and runs there as one piece.
The **Jobs** dock follows it every few seconds (state, counts, the molecule running, the worker's log), and Cancel
there stops it after the current molecule. When it ends, its run folder comes back (the synced copy in your output
folder, or a download into `<output folder>/from_workers/<worker>/`) and its results go into the Molecules list.

Closing the app only stops following: the job goes on on the worker, and you can open its run folder later.

Run on never splits a job. To split a batch over several machines, use a grid run.

### Grid runs: one batch split over several machines (command line)

`quantabench-cli grid build` splits a molecule list over several machines, runs every share, follows them and merges
the tables into one folder. It takes the same inputs and science options as `quantabench-cli build`.

```
quantabench-cli grid machines
quantabench-cli grid build --file pfas.csv --method gfn2-xtb --machines workstation,local --wait
```

- **Give `--method`.** `auto` could pick a different engine on each machine and mix levels of theory in one table,
  so `grid build` refuses it (unless `--allow-auto-method`).
- **Which machines:** `--machines` takes worker names and `local` (this computer, which then runs its share inside
  this command). Without it: every worker that answers, but not this computer. `--exclude NAME` leaves one out.
- **The split** (`--weights`, default `auto`) follows each machine's Split column:
  - *Auto*: its measured speed, its molecules/hour in the newest grid of the same protocol that ran on all these
    machines, else its benchmark;
  - *Manual weight*: 1 is an average Auto machine, 2 twice that;
  - *Off*: left out, even when named in `--machines`.

  Other choices: `measured`, `benchmark`, `equal`, one number per machine in the order of `--machines` (`3,1`), or
  named (`workstation=3,laptop=1`).
- **Repeatable:** the split is fixed by each molecule's id, so the same list on the same machines with the same
  weights puts every molecule on the same machine again. Each share starts with its largest molecules.
- **Resources:** each machine runs its share with its own threads, GPU, run priority and lanes. `--threads`, `--gpu`,
  `--priority` and `--free-threads` set them for all machines, but a job never runs above its worker's own priority.
- **Results:** the merged `summary.csv` and `descriptors.csv` go into `<output folder>/<date>_grid_<label>/`; each
  share keeps its own run folder. At the end the command lists how many molecules each machine contributed, what moved
  and why, and each machine's measured rate.
- **Following:** `--wait` follows until every share is done, then merges. Ctrl+C stops following; the other
  machines' shares keep running. Afterwards: `grid status [GRID_ID]` (progress; without an id, the recent grid runs),
  `grid merge GRID_ID` (`--partial` merges what is finished so far) and `grid cancel GRID_ID` (each remote share stops
  after its current molecule).

**Work sharing** is on by default. While the grid is followed, a machine that has finished its shares takes molecules
that another machine has not started yet: as many as let both finish together, and only when that ends the other
machine's part at least a minute sooner. The speeds are measured in this grid, once 3 molecules have finished. The
other machine hands the molecules over between molecules. `--no-share-work` keeps the first split.

"Followed" means `grid build --wait`, or `grid build` while its local share runs. Without that, nothing moves: no work
sharing, and a paused or sleeping machine keeps its molecules.

### Long batches with a deadline (command line)

`quantabench-cli batch run` runs one list on the machines that answer, in phases (`--phases gas,water`), into one run
folder, and can stop at a deadline:

```
quantabench-cli batch run --file pfas.csv --method gfn2-xtb --phases gas,water --deadline 07:00 --run-dir DIR
```

- Each phase runs as attempts, each a grid run over the molecules not finished yet. If a machine went away with
  molecules, the next attempt runs them (`--max-attempts`, default 4).
- `--machines auto` (the default): every worker that answers, is not busy with a benchmark, is not paused and runs
  this computer's QuantaBench version and commit, plus this computer. `--include-paused` keeps a paused machine in,
  so a machine with a time window joins when its hours begin.
- `--deadline 07:00` means the next 07:00. At the deadline the shares stop after their current molecule.
- The same command again resumes: only molecules without a result run. Without `--run-dir` the run folder is
  `<output folder>/<date>_<label>`; on another day the same command finds the newest unfinished folder of the same
  molecules, phases and method and goes on there (it prints `Run folder: ... (resuming the unfinished batch in
  ...)`). A finished batch is not reopened on another day. `--run-dir DIR` chooses the folder yourself.
- `quantabench-cli batch status RUN_DIR` shows the phases; the run folder's `report.md` lists every attempt.

## When a computer closes its lid or goes offline

Nothing has to be pressed. When a laptop sleeps, its worker stops answering, and a grid run that is being followed
treats it as **away**:

1. After **2 minutes** without an answer (`grid build --away-after S` changes it), the molecules the laptop had not
   started go to the other machines.
2. After **10 minutes**, the molecules it was running go too.
3. `--wait` does not hang on it. Once its molecules have gone elsewhere (or, with no other machine to take them,
   after the 10 minutes, when they are listed as missing), the grid merges what it has, including what the laptop
   finished before it slept, read from the synced copy of its run folder. `grid merge GRID_ID --partial` adds the
   rest later.

When the laptop wakes up:

- Its worker notices the sleep. In a job that a grid run follows, it starts no new molecule until it has asked the
  grid which molecules are still its own. It drops the ones that were given away and goes on with the rest. If the
  grid has ended, it reads that from the synced output folder; if neither answers within 10 minutes, it goes on.
- A molecule that both machines finished is merged once, from the machine that finished it first.

A **Run on** job is not moved: the Jobs dock shows its machine as unreachable ("unreachable since HH:MM
(retrying)"), and the job goes on when the machine is back. The same holds for a machine that is offline for another
reason: no network, Tailscale stopped, or its worker stopped.

To take a laptop away mid-batch without the 2-minute wait, **Pause** it first: a followed grid moves its unstarted
molecules within seconds. If a worker stays unreachable, see [Troubleshooting](60-troubleshooting.md).

## CPU, GPU or both: the device planner

Some jobs run fastest on the GPU and some on the CPU, and GPU molecular dynamics still needs CPU threads: with
LAMMPS' GPU package only the pair forces run on the GPU, while the long-range part (PPPM) and the bonded terms run on
CPU threads. Such a job needs the GPU plus several threads (4 to 6 in the pilot runs), not the GPU alone. The
**device planner** compares, for each
job, the time on the CPU only, on the GPU only (with the host threads it needs) and on the GPU plus threads, from this
machine's benchmarks, and names the fastest. It plans and explains; it starts nothing.

**In the app**, the job dialog's Resources page shows a **Devices** line for a build on this computer, for example
"Devices here (23 threads): fastest CPU only, 12 threads, ~38 min for 500 molecules (all: ...)". It does not change
how the job runs; that is Settings > Compute > Parallel lanes. A computer without a benchmark gets a note saying so.

**On the command line** (MD jobs, other machines and pairs of jobs are only here):

```
quantabench-cli jobs plan RUN_FOLDER
quantabench-cli jobs plan md:atoms=9780,ns=10,dispersion=cutoff16 build:method=gfn2-xtb,molecules=500,atoms=30
```

A JOB is an MD run folder or one of:

- `md:atoms=N,ns=NS,dispersion=cutoff16[,engine=lammps|openmm][,geometry=slab|bulk]`
- `build:method=M,molecules=N[,solvent=water][,atoms=A]`
- `crest:molecules=N,atoms=A[,rotors=R]`

each with an optional `name=...`. For each job it prints every option with its time and where the number comes from,
and the fastest. With a GPU it also gives the **lean** choice: the fewest threads within 10 % of the fastest, which is
what the job should take when it shares the computer. For two or more jobs it says whether a pair finishes sooner
side by side (GPU MD beside a CPU batch, for example) or one after the other, and by how much.

- `--machine NAME` plans for another machine in the registry; `--threads N` sets the thread budget.
- `--timings` learns build speeds from the timings of earlier runs.
- `--slowdown 0.1` assumes each job runs 10 % slower side by side; the real slowdown is not measured yet.

Good to know:

- dxtb (GFN1-xTB, GFN2-xTB) stays on the CPU unless its GPU speed has been measured: on AMD's Windows ROCm build and
  on Apple GPUs it was 5 to 8 times slower than the CPU.
- CREST runs on the CPU only.
- OpenMM on the GPU needs one CPU thread and leaves the others free.
- It does not yet start a queued job by itself when that job would fit beside the running one.

## Recipes

### Let the laptop help only at night

1. Machines dock: select the laptop, set **Time window** to `22:00-07:00`, **Save for this machine**. Or:
   `quantabench-cli machines set laptop --window 22:00-07:00`.
2. Leave it plugged in. Keep *Pause its worker while it runs on battery* on, so it stops if you unplug it.
3. Keep it awake: on a Mac, keep the lid open (or use an external display) and turn on *Prevent automatic sleeping on
   power adapter when the display is off* (System Settings > Battery > Options).
4. A grid started during the day can include it: `grid build --wait` moves its share to the other machines at once,
   and work sharing gives it molecules when its window opens. With `batch run`, add `--include-paused`.

### Keep the workstation responsive while a batch runs

- Set its run priority to **background**, in its Processing budget or Settings > Compute > Run priority. That also
  leaves a quarter of its threads free.
- Or keep **low** and set **Max CPU** to 75 %, or leave more threads free.
- Need all of it for an hour? Tools > Pause work > **Pause this computer now**, and **Resume** afterwards. In a grid, its
  unstarted molecules move to the other machines meanwhile.
- For GPU MD beside a CPU batch, `quantabench-cli jobs plan` says whether they finish sooner side by side.

### Take the laptop away in the middle of a grid run

Click **Pause** for the laptop, or `quantabench-cli machines pause laptop`, and wait until its running molecules are
done (*Pause now* stops them at their next checkpoint instead; they run again elsewhere). Then close the lid. Back at
your desk: **Resume**. If you forget to pause, the grid moves its work after 2 and 10 minutes.

### Send one big job to the workstation

Build > New job..., Resources, **Run on** the workstation, Submit. Keep the app open and the results come into the
Molecules list when the job ends. If you close it, the job goes on there, and you can open its run folder later (with
a synced output folder, it arrives there by itself).

### Leave a machine out for now

Set its **Split** to *Off* in the Machines dock (every grid run leaves it out until you change it back), or give one
grid run `--exclude NAME`.

### Run a list overnight and stop by morning

`quantabench-cli batch run --file list.csv --method gfn2-xtb --deadline 07:00`. To go on the next night, run the
same command again: it continues the unfinished batch, and only the molecules without a result run (with
`--run-dir DIR`, give the same folder each time).

### Let a laptop work on battery

`quantabench-cli machines set laptop --no-pause-on-battery`, or untick the box in its Processing budget.

## In the app or on the command line

| Task | In the app | Command line |
|---|---|---|
| Start a worker | no | `quantabench-cli worker` |
| See the machines and their status | Machines dock, Check workers | `machines`, `grid machines` |
| Throughput benchmark | this computer: Benchmark this computer | `machines --bench default`, `worker --bench always` |
| MD benchmark | Run MD benchmark (this computer, or another one through its worker) | `machines --bench md` |
| Budget: priority, free threads, Max CPU, lanes | Processing budget; Settings > Compute for this computer | `machines set NAME ...` |
| Time window, pause on battery | Processing budget | `machines set NAME --window ...`, `--[no-]pause-on-battery` |
| Split: Auto, Manual weight, Off | Split column | `machines set NAME --split ... --weight W` |
| Pause or resume a computer | Run column; Tools > Pause work | `machines pause [NAME] [--now]`, `machines resume [NAME]` |
| Pause or resume every computer | above the table; Tools > Pause work | `machines pause --all [--now]`, `machines resume --all` |
| See what is paused and what still runs | Status column | `machines paused` |
| Pause its molecule jobs only | the arrow beside Pause | `worker pause [NAME] [--now]`, `worker resume [NAME]` |
| One job on another machine | Run on (job dialog) | `grid build --machines NAME` |
| Split a batch over machines | no (the dock's Share column shows the split) | `grid build`, `grid status`, `grid merge`, `grid cancel` |
| Phases, deadline, resume | no | `batch run`, `batch status` |
| Device planner | Devices line, for a build on this computer | `jobs plan` (also MD, pairs, other machines) |
| Live load and temperatures | Machine monitor strip | `monitor` |

For the details behind this chapter (the worker API, security, the exact rules), see
[docs/WORKERS.md](https://github.com/brandonbtm29/QuantaBench/blob/main/docs/WORKERS.md).
