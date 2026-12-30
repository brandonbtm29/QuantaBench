# MD campaigns (CAMPAIGN-1)

A campaign runs many liquid-slab surface-tension runs from one spec on every machine that syncs the campaign
folder (SyncThing): each liquid's replicas at each box size, a new attempt after a blow-up, a third replica when
two disagree, and a summary with one row per liquid. It replaces the hand-written chain scripts of the box-size
and validation checks (December 2026).

```
quantabench-cli campaign check  DIR [--type]          the spec, and what each machine would do next
quantabench-cli campaign work   DIR [--machine NAME] [--keep-going] [--once] [--dry-run] [--poll S]
quantabench-cli campaign status DIR [--write] [--json]
```

## The folder

| Path | Written by | What |
|---|---|---|
| `campaign.json` | you (or a script) | the spec (below) |
| `code/` | you, once | a frozen copy of `src/quantabench`, so every machine runs the same code (`PYTHONPATH=code`) |
| `runs/<slot>[_t<n>]__<machine>/` | that machine | one `md liquid-slab` folder per run, with `campaign_run.json` (what its agent did) |
| `claims/<same name>.json` | that machine | its claim on the slot, written before it builds |
| `log/<machine>.log` | that machine | what its agent did; `log/<machine>.agent.json` is its lock |
| `status.md`, `summary.csv`, `runs.csv` | the machine whose rule has `writes_status` | the summary |
| `log/repeats_<machine>.json` | that machine | what it read from the runs' structure files for the Repeats column, so the next status reads only new runs |
| `STOP`, `STOP_<machine>` | you, `campaign pause/stop`, the Campaigns dock | let the current run finish, start no new one |

Every file has one writer, so SyncThing never has to merge two machines' changes. The plan is not stored: each
machine works it out from the spec and the synced files, and two machines with the same files see the same plan.

## campaign.json

```json
{
  "name": "set2a-2026-12-13",
  "seed": 20261300,
  "replicas": {"1x": 2},
  "sizes": {"1x": 40.0, "2x": 56.5685},
  "max_attempts": 3,
  "third": {"k": 1.645, "max_replicas": 3},
  "box_correction": {"b": 0.95, "b_se": 0.33, "note": "Gate 0 common b, 2026-12-13"},
  "claim_wait_s": 120,
  "stale_claim_h": 48,
  "liquids": [
    {"key": "pfdecalin", "name": "perfluorodecalin", "smiles": "...", "class": "perfluorinated",
     "sigma_ref": 19.42, "ref_note": "...", "density_ref": 1.93, "sizes": {"1x": 2, "2x": 1}},
    {"key": "fpentane", "name": "1-fluoropentane", "smiles": "CCCCCF", "sigma_ref": 19.58, "vacuum": 75}
  ],
  "machines": {
    "bench-pc": {"max_area": 1.5, "variant": "opencl-mixed", "priority": "normal", "rerun_threads": 6,
                 "writes_status": true},
    "bench-mac": {"variant": "opencl-single", "priority": "background", "order": "reverse"}
  }
}
```

- **Liquids.** `key`: lower-case letters, digits and hyphens (it names the folders: keep it short). `sizes`: replicas
  per box size; without it, the spec's `replicas`. `timestep`: `auto` (the default: 2 fs for a molecule without
  hydrogen, 1 fs otherwise), 1 or 2. `vacuum`: a wider vacuum in A for a liquid that boils near room temperature.
- **The recipe** is the validated template (`md templates`): `liquid-slab-validated` at 1 fs, `liquid-slab-2fs` at 2 fs
  (OPLS-AA/PF, LJ-PME, 1 ns bulk, 2 ns settle, 10 ns production), with the size's box edge and the slot's seed.
  `production_ns` changes the production for every run.
- **Multiple time stepping** (`mts`, MTS-2): `auto` (the default) follows `md setup`: 4/2 fs for a molecule without
  hydrogen at 2 fs, off otherwise. A liquid that already has a run built without it in this campaign keeps its later
  runs without it, so a campaign that was under way when the default changed does not mix the two within one liquid.
  `"mts": "off"` turns it off for every run. Each run's `liquid_setup.json` says what it used and why.
- **Perfluoroether torsions** (`ether_torsions`, FF-1g): `auto` (the default) follows `md setup`: the refitted set for a perfluoroether, the
  published one for any other molecule. A campaign that was under way when the default changed (2026-12-28) does not mix the two: a liquid
  that has a run keeps that run's set, and where a perfluoroether has a run with the published set, the other liquids get it too.
  `"black2017"` or `"refit2026"` names one set for every run (docs/FORCEFIELDS.md). **Update every machine of a campaign first**, and its
  frozen code if it has any: QuantaBench 0.4.0 gives a perfluoroether the published set and stops at a `campaign.json` that has this field.
- **Conformers** (`conformers`, CONF-START-1): `auto` (the default) starts a molecule with a backbone torsion from up
  to 8 conformers, the same set for every seed, and any other molecule from one. A number is used as given, and 1 is
  the start from one conformer that campaigns before 2026-12-24 had. Runs built before keep their start, so a campaign
  that was under way has runs of both kinds: their `liquid_setup.json` says which (`start.conformers`).
- **Stereo.** A liquid whose SMILES leaves a stereocentre or a ring's cis/trans open is built as one isomer, the same
  in every run, with a warning. Write the stereo in the SMILES to choose the isomer (docs/ENGINES.md, "The start").
- **Seeds.** `seed + 1000 x the liquid's place + 100 x the size's place + 10 x (replica - 1) + (attempt - 1)`: every
  run of the campaign has its own.
- **Machines** are named as `quantabench-cli machines` names them (`supervisor.machine_name()`). `max_area` (in
  40 x 40 A boxes) keeps a machine to small boxes: the workstation runs only 1x since its 2x runs blew up (2026-12-13).
  `order: reverse` takes slots from the end, so two machines rarely reach for the same one. A machine without a
  rule does not work on the campaign.

## How a slot fills

A **slot** is one replica of one liquid at one size, `<liquid>_<size>_r<k>`. Slots go in replica order: every
liquid's first replica, then every liquid's second, so a first pass over all the liquids comes early. A slot is:

- **filled** by its first run that finished with a sigma (the workstation: the double-precision on-the-fly sigma; the Mac: the
  Mac rule, the on-the-fly sigma minus the frame-check offset, so a Mac run fills its slot only after its frame
  rerun). A second run that finishes later is listed as a duplicate.
- **active** while a run is under way, stopped (its machine continues it), or waiting for its frame rerun. A run of
  another machine that has not changed for `stale_claim_h` is treated as abandoned and the slot opens again.
- **claimed** while a machine builds it.
- **open**, or **exhausted** after `max_attempts` failures (blow-ups, failed runs, failed builds). Each new attempt
  is `_t2`, `_t3`, with a new seed, on whichever machine takes it.

A liquid gets one more replica at a size (up to `third.max_replicas`) when all its replicas there are filled and two
differ by more than `third.k` combined standard errors (1.645: about one liquid in ten when the runs agree).

## The agent

`campaign work DIR --keep-going` on each machine:

1. continues its own stopped runs and starts its own folders that were built but never started;
2. takes the next open slot it may run, writes a claim, waits `claim_wait_s` for the other machines' claims to sync,
   and withdraws if another machine claimed the slot earlier;
3. builds the folder in-process (`md setup`'s typing and pre-flight checks), waits until no other MD run uses the GPU,
   runs `md run` (`--threads 1`, the rule's variant and priority) with a temperature watchdog (outside 150-600 K:
   stopped and counted as a blow-up), then `md surface-tension --rerun lammps` in the background while the next run
   starts;
4. gives up on a run that ends within minutes twice, is started six times, or whose frame rerun fails twice
   (a double-precision run is then analysed without the rerun), and counts it as a failed attempt.

Without `--keep-going` it stops when nothing is left for it; with it, it checks again every `--poll` seconds (thirds
and other machines' failures can open slots later) until a `STOP` file. One agent per machine: a second one exits.

### Starting it

On Windows, console-free from Task Scheduler (no console window that a desktop tool can close):

```powershell
$py = "$HOME\GitHub Projects\QuantaBench\.venv\Scripts\pythonw.exe"; $dir = "$HOME\SyncThing\QuantaBench\Runs\set2a"
# action: $py -m quantabench campaign work $dir --keep-going, working folder $dir,
# environment: PYTHONPATH=$dir\code, QUANTABENCH_SETTINGS_DIR=...\Settings (a small .pyw launcher can set them)
```

On the Mac, under `caffeinate` so it does not sleep mid-run:

```sh
cd ~/SyncThing/QuantaBench/Runs/set2a && PYTHONPATH="$PWD/code" nohup nice -n 19 caffeinate -i \
  ~/GitHub\ Projects/QuantaBench/.venv/bin/python -m quantabench campaign work . --keep-going > log/mac.out 2>&1 &
```

A closed laptop sleeps with its run suspended, and the run goes on when it wakes. After a reboot (or a run that did
not survive the sleep), start the agent again: it continues its stopped run from the last checkpoint first.

## Pausing, stopping and resuming a machine (CAMPAIGN-2)

From the app, View > Campaigns (in the Simulate workspace beside Results and Jobs), or from the command line:

```sh
quantabench-cli campaign pause DIR [--machine NAME]     # its stop file, and its running run paused at its next
                                                        # pause point (a checkpoint is written there)
quantabench-cli campaign stop DIR [--machine NAME]      # its stop file only: the current run finishes, then nothing
quantabench-cli campaign resume DIR [--machine NAME] [--no-start]
```

`--machine` defaults to this computer. These write files only: `STOP_<machine>` in the campaign folder and, for
pause, the run's own pause request in its folder. SyncThing carries both to the machine that runs it (seconds to a
minute), so the Mac can be paused from the workstation and the other way round. `resume` removes the stop file; on this
computer it also starts the machine's agent (with the campaign's frozen `code/` on PYTHONPATH when there is one),
which continues the paused run from its checkpoint first. For another computer it removes the stop file and prints
the command that starts the agent there (or use the campaign's own launcher).

Pause the machine, not the run: a run paused by itself (Jobs dock, Simulate, `md pause`) is taken up again by its
machine's agent within a minute, and each start counts toward the agent's limit of six. An agent waits
`PAUSE_GRACE_S` (60 s) before resuming a run that paused on request, so a stop file that SyncThing brings a little
after the run's pause still holds it.

**The pause of the whole computer** (`machines pause [NAME|--all]`, the Machines dock; docs/WORKERS.md) holds the agent together with that
computer's worker and MD queue. The agent is not ended, as by a stop file: it waits, looks every 30 s, and goes on by itself. Its current run
finishes, or stops with a checkpoint for `--now`, and such a stop does not count toward the limit of six. A campaign that runs a frozen `code/`
from before that pause existed does not know it, and the dock says so: use Pause or Stop here for that one. Resume starts no such agent while
the pause holds. An agent that rests because every computer is paused notes every now and then in its unfinished runs that they are still its own
(`_keep_mine`), so a pause of more than `stale_claim_h` opens no slot. Every hour it writes into its `agent.json` that it lives, because it logs
nothing while it waits. A computer that is paused by itself for that long hands them over.

The **Campaigns** dock lists the campaigns under the output folder (two levels down; Open folder... adds one from
elsewhere) and reads the chosen one every 30 s while it is shown: the slot counts and MAE, one row per machine
(working, stopping, paused, stopped or idle, what it runs now with ns done and the ETA, done and failed runs, its
stop file), and tabs for the liquids (the summary table), the runs, and the selected machine's log. Pause now, Stop
after this run and Resume act on the selected machine as above.

## The summary

`status.md`: slots by state, what each machine runs now, one row per liquid, the failures. `summary.csv`, per
liquid: each size's sigma (inverse-variance pool of its replicas; the SE grows by the Birge ratio when they scatter
more than their SEs say), the box-corrected sigma (`sigma - b/area` for each size with the runs' own areas, pooled;
its statistical error and the box error from b's SE kept apart), the differences from the reference, and the bulk
density against its reference. `runs.csv`: one row per run folder. The mean absolute error is given raw (1x) and
box-corrected.

**The Repeats column** (MD-REPEATS-1) says whether the runs that a liquid's pooled values are made of agree: empty with fewer than
two runs, `ok`, or the kinds of flags, for example `density, torsion`. The flags are those of
[`md compare`](ENGINES.md#do-the-repeats-agree-md-compare-md-repeats-1): densities or surface tensions too far apart, another isomer
built, a backbone torsion that ends in different states. `status.md` lists each one under "Repeats that disagree". It is a warning
only. The pooled numbers include the flagged runs as before, and no replica is added because of a flag.
`quantabench-cli md compare DIR/runs` gives the tables behind it.

## Limits

- The Mac rule uses the frame check of each run (`sigma_corrected`). The force-corrected offset (`kb_variants.py`,
  2026-12-12) is not in the summary yet.
- The claim protocol relies on SyncThing syncing within `claim_wait_s`. When it does not (a laptop offline), two
  machines can run the same slot; the summary keeps the first to finish.
- Runs started by hand or by the app's queue are not part of a campaign; the agent only waits for them to free the
  GPU.
