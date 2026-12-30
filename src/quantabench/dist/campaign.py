"""MD campaigns (CAMPAIGN-1): many liquid-slab runs on several machines from one spec, with replicas, retries,
third replicas when two disagree, and one summary row per liquid.

    quantabench-cli campaign check DIR                   the spec, and what runs next on each machine
    quantabench-cli campaign work DIR [--machine NAME] [--keep-going] [--once] [--dry-run]
    quantabench-cli campaign status DIR [--write] [--json]

A campaign is a folder that every machine syncs (SyncThing), holding:

    campaign.json                 the spec: liquids, box sizes and replicas, the rules per machine (written by hand
                                  or a script; ``Spec``)
    runs/<slot>[_t<n>]__<machine>/   one ``md liquid-slab`` folder per run, built and run by the machine named in it
    claims/<same name>.json       that machine's claim on the slot, written before it builds the folder
    log/<machine>.log             what the machine's agent did
    status.md, summary.csv, runs.csv   the summary (``campaign status --write``, or the agent of the machine whose
                                  rule has ``writes_status``)
    log/repeats_<machine>.json    what that machine read from the runs' structure files for the summary's Repeats
                                  column (``repeat_flags``)

A **slot** is one replica of one liquid at one box size: ``<liquid>_<size>_r<k>`` (``perfluorodecalin_1x_r2``). A
slot is filled by its first run that finished with a usable sigma. A run that blows up or fails leaves the slot
open for the next **attempt** (``_t2``, ``_t3``, with a new seed), up to ``max_attempts``. When a liquid's replicas
at one size disagree by more than ``third.k`` combined standard errors, the plan adds one more replica, up to
``third.max_replicas``.

Each machine runs its own **agent** (``campaign work``). Every file has one writer, so two machines never write the
same file: a run folder and a claim carry the name of the machine that writes them, and the plan is worked out
from the synced files on each machine rather than stored. The agent:

1. continues its own runs that stopped (a reboot, a closed laptop) and starts its own folders that were built but
   never started;
2. takes the next open slot it may run (``MachineRule.max_area``: a machine can be kept to 1x boxes), preferring slots that no
   other machine may run, then in the spec's order (``order: reverse`` takes them from the end, so two machines
   rarely reach for the same slot);
3. writes a claim, waits ``claim_wait_s`` for the other machines' claims to sync, and backs off if another machine
   claimed the same slot first;
4. builds the folder with the slot's seed (``md setup``'s templates: the validated recipe, at 2 fs for molecules
   without hydrogen), runs ``md run`` in a process of its own, then ``md surface-tension --rerun lammps`` (the FP64
   frame check; the MacBook's single-precision sigma needs it) in the background while the next run starts.

A ``STOP`` file in the campaign folder (or ``STOP_<machine>``) lets the current run finish and starts no new one; the
agent ends. The pause of a computer, or of every computer (``dist.pause``), holds its agent beside its worker and its MD
queue: the agent stays, waits, and goes on by itself. An agent that runs the campaign's own frozen code from before that
pause existed does not know it.
Two machines that claim the same slot during a network gap both run it under their own names; the summary uses the
run that finished first and lists the other as a duplicate.

The summary pools each liquid's replicas by inverse variance, raw and with the spec's box correction
(``box_correction``: sigma - b/area, Gate 0's common b, Dec 13), and gives each against its reference. Mac
(single-precision) runs use the Mac rule: the on-the-fly sigma minus the frame-check offset.
"""

from __future__ import annotations

import contextlib
import csv
import json
import math
import os
import re
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Iterator, Mapping
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path

SPEC_FILE = "campaign.json"
ETHER_TORSIONS = ("auto", "black2017", "refit2026")        # Spec.ether_torsions: "auto" or one of md.oplsaa_pf.PFE_TORSION_SETS
RUNS_DIR = "runs"
CLAIMS_DIR = "claims"
LOG_DIR = "log"
KEY_RE = re.compile(r"^[a-z0-9][a-z0-9-]*$")
NAME_RE = re.compile(r"^(?P<slot>(?P<liquid>[a-z0-9][a-z0-9-]*)_(?P<size>[0-9.]+x)_r(?P<rep>[0-9]+))"
                     r"(?:_t(?P<attempt>[0-9]+))?__(?P<machine>[A-Za-z0-9._-]+)$")
SIZES = {"1x": 40.0, "2x": 56.5685, "3x": 69.282, "4x": 80.0}
BOX_EDGE_1X = 40.0
TEMPLATE_BY_TIMESTEP = {1.0: "liquid-slab-validated", 2.0: "liquid-slab-2fs"}
RUN_NOTE = "campaign_run.json"       # in a run folder: what its machine's agent did with it (that machine writes it)
ACTIVE_STATES = ("building", "written", "running", "pausing", "stopped", "paused", "needs-rerun", "rerunning")
FAILED_STATES = ("blowup", "failed", "build-failed")
WATCHDOG_K = (150.0, 600.0)           # a slab or bulk temperature outside this range stops the run (a blow-up)
MAX_RERUNS = 2                        # frame reruns per run before its machine gives up on it
MAX_STARTS = 6                        # md run / resume launches per run before its machine gives up on it
PAUSE_GRACE_S = 60.0                  # wait before resuming a run that paused on request (its STOP file may follow)
REST_POLL_S = 30.0                    # how often an agent looks again while its computer is paused (``dist.pause``)
KEEP_POLL_S = 600.0                   # how often it then looks whether its unfinished runs begin to look abandoned
AGENT_FRESH_S = 24 * 3600.0           # another computer's agent counts as alive when it was heard from within this time, or runs something
AGENT_BEAT_S = 3600.0                 # an agent that only waits logs nothing: it writes the time into its agent.json this often
STOP_GLOBAL = ("STOP", "STOP.txt")    # in the campaign folder: every machine finishes its run and starts no new one


class CampaignError(ValueError):
    pass


def now_iso() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_iso(text: str) -> float:
    try:
        return datetime.strptime(text, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=UTC).timestamp()
    except (TypeError, ValueError):
        return 0.0


def area_of(size: str, lateral: float | None = None) -> float:
    """The lateral area in units of the 40 x 40 A box."""
    edge = float(lateral if lateral is not None else SIZES[size])
    return (edge / BOX_EDGE_1X) ** 2


# ------------------------------------------------------------------------------------------------ the spec
@dataclass
class Liquid:
    """One liquid of the campaign. ``sizes``: replicas per box size ({"1x": 2, "2x": 1}); empty = the spec's
    ``replicas``. ``timestep``: "auto" (2 fs without hydrogen, else 1 fs), 1 or 2."""

    key: str
    smiles: str
    name: str = ""
    cls: str = ""
    sigma_ref: float | None = None
    ref_note: str = ""
    density_ref: float | None = None
    sizes: dict = field(default_factory=dict)
    vacuum: float | None = None
    timestep: str | float = "auto"
    note: str = ""


@dataclass
class MachineRule:
    """What one machine runs: ``max_area`` (in 40 x 40 A boxes; None = any), the ``md run`` variant and priority,
    ``order`` ("forward" or "reverse" through the spec's slots), the frame rerun's threads (0 = half the cores
    minus one), and whether its agent writes the campaign's status files (one machine should)."""

    max_area: float | None = None
    variant: str = "auto"
    priority: str = "normal"
    order: str = "forward"
    rerun_threads: int = 0
    writes_status: bool = False


@dataclass
class Spec:
    name: str
    liquids: list[Liquid]
    machines: dict[str, MachineRule]
    seed: int = 20261300
    replicas: dict = field(default_factory=lambda: {"1x": 2})
    sizes: dict = field(default_factory=lambda: dict(SIZES))
    max_attempts: int = 3
    third: dict = field(default_factory=lambda: {"k": 1.645, "max_replicas": 3})
    box_correction: dict | None = None       # {"b": 0.95, "b_se": 0.33, "note": "..."}: sigma - b/area
    claim_wait_s: float = 120.0
    stale_claim_h: float = 48.0
    production_ns: float | None = None
    # MTS-2: the slab's multiple time stepping. "auto" = md setup's default (4/2 fs for a molecule without hydrogen
    # at 2 fs), except that a liquid with a run built without it in this campaign keeps its runs alike (``mts_for``);
    # "off" = every force every step in every run
    mts: str = "auto"
    # FF-1g: the torsions beside a perfluoroether O, as md setup --ether-torsions. "auto" = the molecule's default (the
    # refit for a perfluoroether, the published set for any other), except that a campaign with runs from before that
    # default keeps the set they have (``ether_for``); "black2017" or "refit2026" = that set in every run
    ether_torsions: str = "auto"
    # CONF-START-1: the conformers every run starts from, as md setup --conformers: "auto" (up to 8 for a molecule with
    # a backbone torsion, else one) or a number; 1 = one conformer in every molecule, the start before 2026-12-24
    conformers: int | str = "auto"
    note: str = ""

    # -------------------------------------------------------------------------------------- read and check
    @classmethod
    def from_dict(cls, d: Mapping) -> Spec:
        known_l = {f for f in Liquid.__dataclass_fields__}
        known_m = {f for f in MachineRule.__dataclass_fields__}
        liquids = []
        for row in d.get("liquids") or []:
            row = dict(row)
            if "class" in row and "cls" not in row:
                row["cls"] = row.pop("class")
            extra = set(row) - known_l
            if extra:
                raise CampaignError(f"liquid {row.get('key')!r}: unknown field(s) {', '.join(sorted(extra))}")
            liquids.append(Liquid(**row))
        machines = {}
        for name, rule in (d.get("machines") or {}).items():
            extra = set(rule or {}) - known_m
            if extra:
                raise CampaignError(f"machine {name!r}: unknown field(s) {', '.join(sorted(extra))}")
            machines[name] = MachineRule(**(rule or {}))
        top = {k: v for k, v in d.items() if k not in ("liquids", "machines")}
        known_s = set(cls.__dataclass_fields__) - {"liquids", "machines"}
        extra = set(top) - known_s - {"created", "comment"}
        if extra:
            raise CampaignError(f"campaign.json: unknown field(s) {', '.join(sorted(extra))}")
        spec = cls(liquids=liquids, machines=machines, **{k: v for k, v in top.items() if k in known_s})
        spec.check()
        return spec

    @classmethod
    def load(cls, folder: str | Path) -> Spec:
        path = Path(folder) / SPEC_FILE
        try:
            d = json.loads(path.read_text(encoding="utf-8"))
        except FileNotFoundError:
            raise CampaignError(f"{path}: no campaign.json") from None
        except json.JSONDecodeError as exc:
            raise CampaignError(f"{path}: not valid JSON ({exc})") from None
        return cls.from_dict(d)

    def to_dict(self) -> dict:
        d = asdict(self)
        for row in d["liquids"]:
            row["class"] = row.pop("cls")
        return d

    def check(self) -> None:
        if not self.name or not KEY_RE.match(self.name.lower().replace("_", "-")):
            raise CampaignError(f"campaign name {self.name!r}: letters, digits and hyphens")
        if not self.liquids:
            raise CampaignError("campaign.json: no liquids")
        if not self.machines:
            raise CampaignError("campaign.json: no machines (each machine that runs it needs a rule)")
        seen = set()
        for liq in self.liquids:
            if not KEY_RE.match(liq.key or ""):
                raise CampaignError(f"liquid key {liq.key!r}: lower-case letters, digits and hyphens only")
            if liq.key in seen:
                raise CampaignError(f"liquid key {liq.key!r} twice")
            seen.add(liq.key)
            if not liq.smiles:
                raise CampaignError(f"liquid {liq.key}: no SMILES")
            for size, n in self.sizes_of(liq).items():
                if size not in self.sizes:
                    raise CampaignError(f"liquid {liq.key}: size {size!r} is not in the spec's sizes "
                                        f"({', '.join(self.sizes)})")
                if int(n) < 1:
                    raise CampaignError(f"liquid {liq.key}: {size} needs at least one replica")
            if str(liq.timestep) not in ("auto", "1", "2", "1.0", "2.0"):
                raise CampaignError(f"liquid {liq.key}: timestep {liq.timestep!r} (auto, 1 or 2)")
        if int(self.max_attempts) < 1:
            raise CampaignError("max_attempts: at least 1")
        if str(self.mts) not in ("auto", "off"):
            raise CampaignError(f"mts {self.mts!r} (auto or off)")
        if str(self.ether_torsions) not in ETHER_TORSIONS:
            raise CampaignError(f"ether_torsions {self.ether_torsions!r} ({', '.join(ETHER_TORSIONS)})")
        if str(self.conformers) != "auto" and not (str(self.conformers).isdigit() and int(self.conformers) >= 1):
            raise CampaignError(f"conformers {self.conformers!r} (auto, or 1 or more)")
        bc = self.box_correction
        if bc is not None and not {"b", "b_se"} <= set(bc):
            raise CampaignError("box_correction needs b and b_se")
        for name, rule in self.machines.items():
            if rule.order not in ("forward", "reverse"):
                raise CampaignError(f"machine {name}: order {rule.order!r} (forward or reverse)")

    # -------------------------------------------------------------------------------------- slots
    def sizes_of(self, liq: Liquid) -> dict:
        return {str(k): int(v) for k, v in (liq.sizes or self.replicas).items()}

    def liquid(self, key: str) -> Liquid:
        for liq in self.liquids:
            if liq.key == key:
                return liq
        raise CampaignError(f"no liquid {key!r} in the campaign")

    def lateral(self, size: str) -> float:
        return float(self.sizes[size])

    def area(self, size: str) -> float:
        return area_of(size, self.lateral(size))

    def seed_for(self, key: str, size: str, rep: int, attempt: int = 1) -> int:
        """seed + 1000 x the liquid's place + 100 x the size's place + 10 x (replica - 1) + (attempt - 1)."""
        li = [x.key for x in self.liquids].index(key)
        si = list(self.sizes).index(size)
        return int(self.seed) + 1000 * li + 100 * si + 10 * (int(rep) - 1) + (int(attempt) - 1)

    def allowed(self, machine: str, size: str) -> bool:
        rule = self.machines.get(machine)
        if rule is None:
            return False
        return rule.max_area is None or self.area(size) <= float(rule.max_area) + 1e-9

    def machines_for(self, size: str) -> list[str]:
        return [m for m in self.machines if self.allowed(m, size)]


def slot_name(key: str, size: str, rep: int) -> str:
    return f"{key}_{size}_r{int(rep)}"


def run_name(slot: str, attempt: int, machine: str) -> str:
    return f"{slot}{'' if int(attempt) == 1 else f'_t{int(attempt)}'}__{machine}"


def parse_run_name(name: str) -> dict | None:
    m = NAME_RE.match(name)
    if not m:
        return None
    return {"slot": m["slot"], "liquid": m["liquid"], "size": m["size"], "rep": int(m["rep"]),
            "attempt": int(m["attempt"] or 1), "machine": m["machine"]}


def timestep_for(liq: Liquid) -> float:
    """2 fs for a molecule without hydrogen, else 1 fs (``timestep`` "auto"); or the liquid's own."""
    if str(liq.timestep) != "auto":
        return float(liq.timestep)
    from ..md import templates as T

    h = T.has_hydrogen(liq.smiles)
    if h is None:
        raise CampaignError(f"liquid {liq.key}: the SMILES does not parse")
    return 1.0 if h else 2.0



# ------------------------------------------------------------------------------------------------ what is there
@dataclass
class RunObs:
    """One run folder as found. ``state``: building (no run folder yet, changed lately), written (built, never
    started), running / pausing, stopped / paused (its machine continues it), needs-rerun (MD done, sigma not ready),
    rerunning, done (sigma ready), blowup, failed, build-failed. ``changed``: the newest change to its progress files
    (SyncThing keeps file times), which tells another machine whether a run was abandoned."""

    name: str
    slot: str
    liquid: str
    size: str
    rep: int
    attempt: int
    machine: str
    state: str
    sigma: float | None = None
    se: float | None = None
    area: float | None = None
    precision: str = ""
    on_the_fly: float | None = None
    offset: float | None = None
    offset_se: float | None = None
    density: float | None = None
    finished: float = 0.0
    changed: float = 0.0
    reruns: int = 0
    error: str = ""
    folder: str = ""


def sigma_of(d: Mapping) -> tuple[float | None, float | None, str]:
    """(sigma, SE, precision) from a ``surface_tension.json``: the on-the-fly value for double-precision samples, the
    frame-check-corrected one (the Mac rule) for single precision; (None, None, p) while single precision lacks it."""
    s = d.get("sigma") or {}
    prec = str(s.get("sigma_precision") or "")
    if prec == "single":
        c = d.get("sigma_corrected") or {}
        if c.get("mean_mN_m") is None:
            return None, None, prec
        return float(c["mean_mN_m"]), float(c["sem_mN_m"]), prec
    if s.get("mean_mN_m") is None:
        return None, None, prec
    return float(s["mean_mN_m"]), float(s["sem_mN_m"]), prec


def _read_json(path: Path) -> dict:
    try:
        d = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return d if isinstance(d, dict) else {}


def _changed(folder: Path) -> float:
    names = ("progress.json", "run.json", "progress.rerun.json", "surface_tension.json", RUN_NOTE, "log.slab",
             "log.bulk", "liquid_setup.json")
    times = [folder.stat().st_mtime]
    for n in names:
        with contextlib.suppress(OSError):
            times.append((folder / n).stat().st_mtime)
    return max(times)


def inspect_folder(folder: Path, now: float | None = None) -> dict:
    """The state of one run folder (``RunObs``'s fields after those from its name)."""
    folder = Path(folder)
    now = time.time() if now is None else now
    changed = _changed(folder)
    note = _read_json(folder / RUN_NOTE)
    out: dict = {"folder": str(folder), "changed": changed, "reruns": int(note.get("reruns") or 0)}
    if note.get("outcome") in FAILED_STATES:
        return {**out, "state": note["outcome"], "error": str(note.get("error", ""))}
    from ..md import sim
    from ..md import supervisor as SV

    if not sim.is_run_folder(folder):
        if now - changed < 2 * 3600:
            return {**out, "state": "building"}
        return {**out, "state": "build-failed", "error": "no run folder after 2 h (the build died)"}
    st = SV.read_status(folder)
    state = st.get("state") or "unknown"
    if state == "failed":
        err = SV.blowup_error(st)
        if err:
            return {**out, "state": "blowup", "error": err}
        segs = st.get("segments") or []
        msg = next((s.get("error") for s in reversed(segs) if s.get("status") == "failed"), "") or "failed"
        return {**out, "state": "failed", "error": str(msg)}
    if state in ("running", "pausing", "stopped", "paused"):
        return {**out, "state": state}
    if state != "done":
        return {**out, "state": "written"}
    stj = folder / "surface_tension.json"
    d = _read_json(stj) if stj.is_file() else {}
    sigma, se, prec = sigma_of(d) if d else (None, None, "")
    if sigma is None or (prec == "single" and not d.get("sigma_frame_check")):
        rr = _read_json(folder / "progress.rerun.json")
        beat = float(rr.get("heartbeat") or 0)
        fresh = rr.get("state") == "running" and now - beat < max(600.0, 3 * float(rr.get("heartbeat_s") or 60))
        return {**out, "state": "rerunning" if fresh else "needs-rerun", "precision": prec}
    fc = d.get("sigma_frame_check") or {}
    box = d.get("box_A") or [BOX_EDGE_1X, BOX_EDGE_1X]
    return {**out, "state": "done", "sigma": sigma, "se": se, "precision": prec,
            "area": float(box[0]) * float(box[1]) / BOX_EDGE_1X ** 2,
            "on_the_fly": (d.get("sigma") or {}).get("mean_mN_m"), "offset": fc.get("offset_mN_m"),
            "offset_se": fc.get("offset_sem_mN_m"), "density": (d.get("bulk") or {}).get("density_g_cm3"),
            "finished": stj.stat().st_mtime}


def observe(folder: str | Path, inspect: Callable[[Path], dict] | None = None) -> list[RunObs]:
    """Every run folder of the campaign with a campaign name (``<slot>[_t<n>]__<machine>``)."""
    inspect = inspect or inspect_folder
    root = Path(folder) / RUNS_DIR
    out = []
    if not root.is_dir():
        return out
    for p in sorted(root.iterdir()):
        info = parse_run_name(p.name) if p.is_dir() else None
        if info is None:
            continue
        found = inspect(p)
        out.append(RunObs(name=p.name, **info, **{k: v for k, v in found.items()
                                                  if k in RunObs.__dataclass_fields__ and k not in info}))
    return out


@dataclass
class Claim:
    name: str
    slot: str
    attempt: int
    machine: str
    time: str
    state: str = "claimed"          # claimed | withdrawn | build-failed
    note: str = ""

    @property
    def t(self) -> float:
        return parse_iso(self.time)


def read_claims(folder: str | Path) -> list[Claim]:
    root = Path(folder) / CLAIMS_DIR
    out = []
    if not root.is_dir():
        return out
    for p in sorted(root.glob("*.json")):
        d = _read_json(p)
        info = parse_run_name(p.stem)
        if not d or info is None:
            continue
        out.append(Claim(name=p.stem, slot=info["slot"], attempt=info["attempt"], machine=info["machine"],
                         time=str(d.get("time", "")), state=str(d.get("state", "claimed")), note=str(d.get("note", ""))))
    return out


def write_json(path: Path, body: Mapping) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(body, indent=1), encoding="utf-8")
    os.replace(tmp, path)
    return path


def write_claim(folder: str | Path, name: str, state: str = "claimed", note: str = "", when: str | None = None) -> Path:
    info = parse_run_name(name)
    if info is None:
        raise CampaignError(f"{name}: not a campaign run name")
    body = {"slot": info["slot"], "attempt": info["attempt"], "machine": info["machine"], "time": when or now_iso(),
            "state": state, "note": note}
    return write_json(Path(folder) / CLAIMS_DIR / f"{name}.json", body)


# ------------------------------------------------------------------------------------------------ the plan
@dataclass
class SlotPlan:
    """One slot and where it stands: filled (a run finished with a sigma), active (a run is under way), claimed (a
    machine claimed it and is building), open, or exhausted (``max_attempts`` failures)."""

    slot: str
    liquid: str
    size: str
    rep: int
    order: int
    third: bool = False
    state: str = "open"
    machine: str = ""
    runs: list = field(default_factory=list)
    claims: list = field(default_factory=list)
    filled_by: RunObs | None = None
    next_attempt: int = 1
    failures: int = 0
    note: str = ""


def base_slots(spec: Spec) -> list[tuple[str, str, int]]:
    """(liquid, size, replica) in the order machines take them: every liquid's first replica, then the second, ...;
    within one replica the liquids in the spec's order and each liquid's sizes in the spec's order."""
    out = []
    reps = max(n for liq in spec.liquids for n in spec.sizes_of(liq).values())
    for rep in range(1, reps + 1):
        for liq in spec.liquids:
            have = spec.sizes_of(liq)
            for size in spec.sizes:
                if rep <= have.get(size, 0):
                    out.append((liq.key, size, rep))
    return out


def disagree(values: Iterable[tuple[float, float]], k: float) -> bool:
    """True when two of the (sigma, SE) values differ by more than k combined standard errors."""
    vals = list(values)
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            (a, sa), (b, sb) = vals[i], vals[j]
            if abs(a - b) > k * math.hypot(sa or 0.0, sb or 0.0):
                return True
    return False


def _slot_plan(spec: Spec, key: str, size: str, rep: int, order: int, third: bool, runs: list[RunObs],
               claims: list[Claim], now: float) -> SlotPlan:
    name = slot_name(key, size, rep)
    sp = SlotPlan(name, key, size, rep, order, third, runs=[r for r in runs if r.slot == name],
                  claims=[c for c in claims if c.slot == name])
    stale = float(spec.stale_claim_h) * 3600.0
    have = {r.name for r in sp.runs}
    done = sorted((r for r in sp.runs if r.state == "done"), key=lambda r: (r.finished, r.name))
    active = sorted((r for r in sp.runs if r.state in ACTIVE_STATES and now - r.changed < stale),
                    key=lambda r: (r.attempt, r.machine))
    abandoned = [r for r in sp.runs if r.state in ACTIVE_STATES and now - r.changed >= stale]
    live = sorted((c for c in sp.claims if c.state == "claimed" and c.name not in have and now - c.t < stale),
                  key=lambda c: (c.t, c.machine))
    sp.failures = (sum(r.state in FAILED_STATES for r in sp.runs)
                   + sum(c.state == "build-failed" and c.name not in have for c in sp.claims))
    sp.next_attempt = max([r.attempt for r in sp.runs] + [c.attempt for c in sp.claims], default=0) + 1
    if done:
        sp.state, sp.filled_by, sp.machine = "filled", done[0], done[0].machine
        if len(done) > 1:
            sp.note = "duplicates: " + ", ".join(r.name for r in done[1:])
    elif active:
        sp.state, sp.machine = "active", active[0].machine
    elif live:
        sp.state, sp.machine = "claimed", live[0].machine
    elif sp.failures >= int(spec.max_attempts):
        sp.state = "exhausted"
        sp.note = "; ".join(f"{r.name}: {r.state} {r.error}".strip() for r in sp.runs if r.state in FAILED_STATES)
    if abandoned and sp.state != "filled":
        sp.note = (sp.note + "; " if sp.note else "") + "abandoned: " + ", ".join(r.name for r in abandoned)
    return sp


def plan(spec: Spec, runs: list[RunObs], claims: list[Claim], now: float | None = None) -> list[SlotPlan]:
    """Every slot of the campaign with its state, worked out from the spec and what the machines wrote (nothing is
    stored, so every machine works out the same plan from the same synced files). A liquid's next replica at a size
    joins once its replicas there are all filled and two disagree (``third``)."""
    now = time.time() if now is None else now
    base = base_slots(spec)
    order = {s: i for i, s in enumerate(base)}
    known = {liq.key for liq in spec.liquids}
    out = []
    for li, liq in enumerate(spec.liquids):
        for si, size in enumerate(spec.sizes):
            n = spec.sizes_of(liq).get(size, 0)
            seen = max([r.rep for r in runs if r.liquid == liq.key and r.size == size]
                       + [i["rep"] for i in map(parse_run_name, (c.name for c in claims))
                          if i and i["liquid"] == liq.key and i["size"] == size], default=0)
            if n == 0 and seen == 0:
                continue
            k = float(spec.third.get("k", 1.645))
            cap = max(n, int(spec.third.get("max_replicas", n)))
            reps, rows = n, []
            while n:
                rows = [_slot_plan(spec, liq.key, size, r, order.get((liq.key, size, r),
                                                                     len(base) + 10 * li + si),
                                   r > n, runs, claims, now) for r in range(1, reps + 1)]
                filled = [p.filled_by for p in rows if p.state == "filled"]
                if reps < cap and len(filled) == reps and disagree([(f.sigma, f.se) for f in filled], k):
                    reps += 1
                    continue
                break
            if seen > reps:            # runs of replicas the rule no longer asks for: shown, not run again
                for r in range(reps + 1, seen + 1):
                    p = _slot_plan(spec, liq.key, size, r, len(base) + 10 * li + si, True, runs, claims, now)
                    if p.runs:
                        p.note = (p.note + "; " if p.note else "") + "not needed now"
                        rows.append(p)
            out.extend(rows)
    stray = sorted({r.name for r in runs if r.liquid not in known or r.size not in spec.sizes})
    if stray:
        out.append(SlotPlan("(stray)", "", "", 0, 10 ** 9, state="stray", note=", ".join(stray)))
    return sorted(out, key=lambda p: (p.order, p.rep))


@dataclass
class Job:
    kind: str                       # resume | start | build | claim
    name: str                       # the run folder's name
    slot: SlotPlan
    attempt: int
    run: RunObs | None = None

    def describe(self) -> str:
        what = {"resume": "continue", "start": "start", "build": "build and run", "claim": "claim, build and run"}
        return f"{what.get(self.kind, self.kind)} {self.name}"


def next_job(spec: Spec, plans: list[SlotPlan], machine: str, now: float | None = None) -> Job | None:
    """What ``machine`` does next: its own stopped run (unless another machine filled the slot), its own run that was
    built and never started, its own claim that has no folder yet, else the next open slot it may run (in its order).
    None when it has nothing to do (its own runs under way or nothing open for it)."""
    now = time.time() if now is None else now
    real = [p for p in plans if p.state != "stray"]
    for kind, states in (("resume", ("stopped", "paused")), ("start", ("written",))):
        for p in real:
            for r in p.runs:
                if r.machine == machine and r.state in states and p.state != "filled":
                    return Job(kind, r.name, p, r.attempt, r)
    for p in real:
        if p.state == "claimed" and p.machine == machine:
            c = next(c for c in p.claims if c.machine == machine and c.state == "claimed"
                     and c.name not in {r.name for r in p.runs})
            return Job("build", c.name, p, c.attempt)
    if any(r.machine == machine and r.state in ("running", "pausing", "building")
           for p in real for r in p.runs):
        return None                 # one of its own runs is under way
    rule = spec.machines.get(machine)
    if rule is None:
        return None
    open_ = [p for p in real if p.state == "open" and spec.allowed(machine, p.size)]
    if rule.order == "reverse":
        open_ = open_[::-1]
    if not open_:
        return None
    p = open_[0]
    return Job("claim", run_name(p.slot, p.next_attempt, machine), p, p.next_attempt)


def claim_lost(spec: Spec, claims: list[Claim], runs: list[RunObs], mine: str, now: float | None = None) -> str:
    """Why the claim ``mine`` lost its slot ("" if it holds): another machine's run on the slot that finished or is
    under way (not abandoned), or another machine's live claim on it (no folder yet) made earlier (time, then
    machine name)."""
    now = time.time() if now is None else now
    stale = float(spec.stale_claim_h) * 3600.0
    me = next((c for c in claims if c.name == mine and c.state == "claimed"), None)
    info = parse_run_name(mine)
    if me is None or info is None:
        return "my claim is gone"
    have = {r.name for r in runs}
    for r in runs:
        if r.slot != info["slot"] or r.machine == info["machine"]:
            continue
        if r.state == "done" or (r.state in ACTIVE_STATES and now - r.changed < stale):
            return f"{r.name} is {r.state}"
    for c in claims:
        if (c.slot == info["slot"] and c.machine != info["machine"] and c.state == "claimed" and c.name not in have
                and now - c.t < stale and (c.t, c.machine) < (me.t, me.machine)):
            return f"{c.machine} claimed it first ({c.time})"
    return ""


# ------------------------------------------------------------------------------------------------ building a run
def _other_setups(folder: str | Path) -> Iterator[tuple[str, Path, dict]]:
    """The campaign's other runs (the folders beside ``folder``), by name: each one's liquid, folder and ``liquid_setup.json``."""
    for other in sorted(Path(folder).parent.iterdir()):
        info = parse_run_name(other.name)
        if info is None or other.name == Path(folder).name:
            continue
        try:
            meta = json.loads((other / "liquid_setup.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(meta, dict):
            yield info["liquid"], other, meta


def mts_for(spec: Spec, liq: Liquid, folder: str | Path | None = None) -> dict:
    """The ``SlabChoices`` fields of a run's multiple time stepping (MTS-2). ``mts`` "off": off. "auto": nothing, so
    ``md setup``'s default decides (4/2 fs for a molecule without hydrogen at 2 fs on OpenMM), unless another run of
    this liquid in the campaign (a folder beside ``folder``) was built without it at the same time step: then this
    one is too, so that the replicas of one liquid stay one method."""
    if str(spec.mts) == "off":
        return {"mts_every": 1, "mts_source": "set", "mts_why": "the campaign's mts is off"}
    if folder is None or not Path(folder).parent.is_dir():
        return {}
    dt = timestep_for(liq)
    for key, other, meta in _other_setups(folder):
        if key != liq.key:
            continue
        cfg = meta.get("config") or {}
        if (int(cfg.get("mts_every") or 1) == 1 and cfg.get("mts_source") != "default"
                and abs(float(cfg.get("timestep") or 1.0) - dt) < 1e-9):
            return {"mts_every": 1, "mts_source": "set",
                    "mts_why": f"as {other.name}, a run of this liquid built without it in the same campaign"}
    return {}


def ether_for(spec: Spec, liq: Liquid, folder: str | Path | None = None) -> dict:
    """The ``SlabChoices`` field of a run's perfluoroether torsions (FF-1g). A named set: that one. "auto": nothing, so
    the molecule's default decides, except in a campaign that was under way when the default changed. There a liquid with
    a run (a folder beside ``folder``) keeps that run's set, and once a perfluoroether has a run with the published set,
    the campaign's other liquids get it too: one campaign, one force field."""
    from ..md.forcefield import recorded_ether_torsions
    from ..md.oplsaa_pf import PFE_TORSIONS_PUBLISHED, default_pfe_torsions

    if str(spec.ether_torsions) != "auto":
        return {"ether_torsions": str(spec.ether_torsions)}
    if folder is None or not Path(folder).parent.is_dir():
        return {}
    out = {}
    for key, _other, meta in _other_setups(folder):
        mol = meta.get("molecule") or {}
        got = recorded_ether_torsions(mol)
        if got and key == liq.key:
            return {"ether_torsions": got}
        if got == PFE_TORSIONS_PUBLISHED != default_pfe_torsions(mol.get("atom_types") or ()):
            out = {"ether_torsions": got}                       # a perfluoroether from before the change, or set by hand
    return out


def choices_for(spec: Spec, liq: Liquid, size: str, rep: int, attempt: int, folder: str | Path | None = None):
    """The ``md setup`` choices of one run: the validated template at the liquid's time step (2 fs without hydrogen),
    the size's box edge, the slot's seed, the liquid's references and vacuum, ``mts_for``'s multiple time stepping and
    ``ether_for``'s perfluoroether torsions (``folder``: where the run will be written)."""
    from dataclasses import replace

    from ..md import simulate as SIM
    from ..md import templates as T

    dt = timestep_for(liq)
    ch = T.apply(TEMPLATE_BY_TIMESTEP[dt], SIM.SlabChoices(smiles=liq.smiles, name=liq.key))
    upd: dict = {"lateral": spec.lateral(size), "seed": spec.seed_for(liq.key, size, rep, attempt)}
    if liq.sigma_ref is not None:
        upd.update(sigma_ref=float(liq.sigma_ref), ref_note=liq.ref_note)
    if liq.density_ref is not None:
        upd["density_ref"] = float(liq.density_ref)
    if liq.vacuum:
        upd["vacuum"] = float(liq.vacuum)
    if spec.production_ns:
        upd["production_ns"] = float(spec.production_ns)
    upd.update(mts_for(spec, liq, folder))
    upd.update(ether_for(spec, liq, folder))
    upd["conformers"] = "auto" if str(spec.conformers) == "auto" else int(spec.conformers)
    return replace(ch, **upd)


def build_run(spec: Spec, liq: Liquid, size: str, rep: int, attempt: int, folder: Path) -> None:
    """Type the molecule, check the setup (a pre-flight error stops it) and write the run folder."""
    from ..md import simulate as SIM

    ch = choices_for(spec, liq, size, rep, attempt, folder)
    typed = SIM.type_choices(ch)
    rv = SIM.review(ch, typed, folder=folder, estimate=False)
    if rv.errors:
        raise CampaignError("pre-flight: " + "; ".join(getattr(e, "message", None) or str(e) for e in rv.errors))
    SIM.write(ch, folder, typed)


def last_temperature(folder: Path) -> float | None:
    """The temperature on the last data line of the newest slab or bulk log (``Step Time Temp ...``)."""
    logs = sorted((p for pat in ("log.slab*", "log.bulk*") for p in Path(folder).glob(pat) if p.is_file()),
                  key=lambda p: p.stat().st_mtime)
    if not logs:
        return None
    try:
        with open(logs[-1], "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 4096))
            tail = fh.read().decode("utf-8", "replace").splitlines()
    except OSError:
        return None
    for line in reversed(tail):
        parts = line.split()
        if len(parts) > 2 and parts[0].isdigit():
            try:
                return float(parts[2])
            except ValueError:
                return None
    return None


def child_python() -> str:
    """The interpreter for the agent's runs: python.exe beside a pythonw.exe (a scheduled task's console-free agent)."""
    exe = Path(sys.executable)
    if exe.name.lower() == "pythonw.exe" and (exe.parent / "python.exe").is_file():
        return str(exe.parent / "python.exe")
    return str(exe)


def code_version() -> str:
    import quantabench

    pkg = Path(quantabench.__file__).resolve().parent
    for p in (pkg.parent / "VERSION.txt", pkg.parent.parent / "VERSION.txt"):
        if p.is_file():
            with contextlib.suppress(OSError):
                return p.read_text(encoding="utf-8-sig").strip().splitlines()[0][:80]
    return f"quantabench {getattr(quantabench, '__version__', '?')} from {pkg}"


def gpu_busy() -> bool:
    """True while any MD engine or supervisor runs on this machine (another campaign, the GUI's queue, a chain)."""
    import psutil

    me = os.getpid()
    for p in psutil.process_iter(["pid", "cmdline"]):
        if p.info["pid"] == me:
            continue
        cmd = " ".join(p.info.get("cmdline") or [])
        if "quantabench.md.openmm_run" in cmd or re.search(r"quantabench(\.cli|-cli(\.exe)?)? md (run|resume) ", cmd):
            return True
    return False


def kill_tree(pid: int) -> None:
    import psutil

    with contextlib.suppress(psutil.Error):
        parent = psutil.Process(pid)
        for c in parent.children(recursive=True):
            with contextlib.suppress(psutil.Error):
                c.kill()
        parent.kill()


def _popen_flags() -> dict:
    if sys.platform == "win32":
        return {"creationflags": getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)}
    return {}


# ------------------------------------------------------------------------------------------------ the agent
class Agent:
    """One machine's worker for a campaign (``campaign work``). ``builder`` and ``runner`` stand in for the real
    build and ``md run`` in tests; ``rerunner`` for the frame rerun."""

    def __init__(self, folder: str | Path, machine: str | None = None, *, keep_going: bool = False,
                 once: bool = False, poll_s: float = 600.0, claim_wait_s: float | None = None,
                 echo: Callable[[str], None] | None = print, builder: Callable | None = None,
                 runner: Callable | None = None, rerunner: Callable | None = None,
                 busy: Callable[[], bool] = gpu_busy, clock: Callable[[], float] = time.time,
                 sleep: Callable[[float], None] = time.sleep, pause_grace_s: float = PAUSE_GRACE_S):
        from ..md import supervisor as SV

        self.folder = Path(folder).resolve()
        self.machine = machine or SV.machine_name()
        self.keep_going, self.once, self.poll_s = keep_going, once, float(poll_s)
        self.pause_grace_s = float(pause_grace_s)
        self.claim_wait_s = claim_wait_s
        self.echo, self.clock, self.sleep, self.busy = echo, clock, sleep, busy
        self.builder = builder or build_run
        self.runner = runner or self._run_md
        self.rerunner = rerunner or self._start_rerun
        self.reruns: dict[str, tuple] = {}
        self.building: str = ""
        self.status_written = 0.0
        self._spec: Spec | None = None
        self._seen: dict | None = None         # the computer's pause as ``agent.json`` has it
        self._asked = False                    # the run that goes on was asked to stop, because the computer is paused "now"
        self._kept = 0.0                       # when it last looked at its unfinished runs during a pause (``_keep_mine``)
        self._beat = 0.0                       # when it last wrote into ``agent.json`` that it lives
        self.env = {**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8", "QUANTABENCH_MD_DETACHED": "1",
                    "QUANTABENCH_MD_STARTED_BY": "campaign", "OMP_NUM_THREADS": "1"}

    # ---------------------------------------------------------------------------------- small helpers
    def log(self, text: str) -> None:
        line = f"{datetime.now().astimezone().strftime('%Y-%m-%dT%H:%M:%S%z')} {text}"
        path = self.folder / LOG_DIR / f"{self.machine}.log"
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
        if self.echo is not None:
            with contextlib.suppress(Exception):
                self.echo(line)

    def stop_requested(self) -> str:
        return stop_reason(self.folder, self.machine)

    def computer(self) -> dict:
        """The pause of this computer, or of every computer (``dist.pause``), as it is now. Unlike a stop file it does not end the agent,
        which waits and goes on by itself. ``agent.json`` says that the agent has seen it, and every hour that it lives."""
        from . import pause as P

        st = P.state(None, self.machine)
        if P.seen(st) != self._seen or not 0.0 <= self.clock() - self._beat < AGENT_BEAT_S:
            path = self.folder / LOG_DIR / f"{self.machine}.agent.json"
            d = _read_json(path)
            if d.get("pid") == os.getpid():
                with contextlib.suppress(OSError):
                    write_json(path, {**d, "beat": now_iso(), P.SEEN: P.seen(st)})
                    self._seen, self._beat = P.seen(st), self.clock()
        return st

    def note(self, name: str, **upd) -> None:
        """Update the run folder's campaign_run.json (only this machine writes its runs' notes)."""
        path = self.folder / RUNS_DIR / name / RUN_NOTE
        d = _read_json(path)
        events = d.get("events") or []
        if "event" in upd:
            events.append({"time": now_iso(), **upd.pop("event")})
        d.update(upd, events=events[-50:])
        write_json(path, d)

    def lock(self) -> str:
        """Take this machine's agent lock (log/<machine>.agent.json); "" when taken, else who holds it."""
        import psutil

        from . import pause as P

        path = self.folder / LOG_DIR / f"{self.machine}.agent.json"
        d = _read_json(path)
        pid, ct = d.get("pid"), d.get("create_time")
        if pid and int(pid) != os.getpid():
            with contextlib.suppress(psutil.Error):
                p = psutil.Process(int(pid))
                if ct is None or abs(p.create_time() - float(ct)) < 1.0:
                    return f"pid {pid} since {d.get('started', '?')}"
        self._seen = P.seen(P.state(None, self.machine))
        write_json(path, {"pid": os.getpid(), "create_time": psutil.Process().create_time(), "started": now_iso(),
                          "code": code_version(), "python": sys.executable, "computer": P.key(), P.SEEN: self._seen})
        return ""

    def unlock(self) -> None:
        path = self.folder / LOG_DIR / f"{self.machine}.agent.json"
        d = _read_json(path)
        if d.get("pid") == os.getpid():
            write_json(path, {**d, "pid": None, "ended": now_iso()})

    def rule(self, spec: Spec) -> MachineRule:
        return spec.machines.get(self.machine) or MachineRule()

    def state(self, spec: Spec):
        runs, claims = observe(self.folder), read_claims(self.folder)
        return runs, claims, plan(spec, runs, claims, self.clock())

    # ---------------------------------------------------------------------------------- the loop
    def work(self) -> int:
        spec = Spec.load(self.folder)
        if self.machine not in spec.machines:
            self.log(f"{self.machine} has no rule in campaign.json ({', '.join(spec.machines)}): not working")
            return 2
        held = self.lock()
        if held:
            if self.echo:
                self.echo(f"another agent works here for {self.machine} ({held})")
            return 3
        self.log(f"agent started for {spec.name}: machine {self.machine}, pid {os.getpid()}, code {code_version()}"
                 f"{', keep going' if self.keep_going else ''}")
        try:
            return self._loop()
        finally:
            self._finish_reruns()
            with contextlib.suppress(Exception):
                spec = Spec.load(self.folder)
                if self.rule(spec).writes_status:
                    write_status(self.folder, spec, *self.state(spec)[:2])
            self.unlock()
            self.log("agent done")

    def _loop(self) -> int:
        idle_logged, rests = False, ()
        asked: set[str] = set()                 # runs of an earlier agent that this one has asked to stop
        while True:
            self.poll_reruns()
            stop = self.stop_requested()
            if stop:
                self.log(f"{stop} present: no new run")
                return 0
            over = self.computer()
            if over["paused"]:
                if rests != (over["scope"], over["mode"]):
                    rests = (over["scope"], over["mode"])
                    self.log(f"{over['why']}: no new run until it goes on")
                if over["mode"] == "now":
                    self._stop_earlier(over, asked)
                if over["scope"] == "every" and self.clock() - self._kept > KEEP_POLL_S:
                    self._keep_mine()
                self.tick()
                self.sleep(min(self.poll_s, REST_POLL_S))
                continue
            if rests:
                rests = ()
                asked.clear()
                self.log("the computer goes on")
                self._keep_mine()
            spec = self._spec = Spec.load(self.folder)
            runs, claims, plans = self.state(spec)
            if self._mark_dead_builds(runs):
                runs, claims, plans = self.state(spec)
            self.start_reruns(spec, plans)
            self.maybe_status(spec, runs, claims)
            job = next_job(spec, plans, self.machine, self.clock())
            if job is None:
                waiting = bool(self.reruns) or any(r.machine == self.machine and r.state in ("running", "pausing")
                                                   for r in runs)
                if self.keep_going or waiting:
                    if not idle_logged:
                        self.log("nothing to start now: " + ("waiting for my runs" if waiting else
                                                             f"checking again every {self.poll_s:.0f} s"))
                        idle_logged = True
                    self.sleep(self.poll_s if not waiting else min(self.poll_s, 60.0))
                    continue
                self.log("nothing left for this machine")
                return 0
            idle_logged = False
            cut = self.do(spec, job)
            if self.once and not cut:
                return 0

    def _stop_earlier(self, over: Mapping, asked: set[str]) -> None:
        """Ask a run of this machine to stop that an earlier agent has started and that went on when that one ended, as ``_run_md`` asks its
        own (the computer is paused "now"). One that somebody has taken up in a terminal is left alone."""
        from ..md import sim
        from ..md import supervisor as SV

        for r in observe(self.folder):
            if r.machine != self.machine or r.state != "running" or r.name in asked or SV.run_by(r.folder) not in ("campaign", "?"):
                continue
            with contextlib.suppress(sim.RunError, OSError):
                if SV.read_stop(r.folder) is None:
                    SV.request_pause(r.folder)
                asked.add(r.name)
                starts = int(_read_json(Path(r.folder) / RUN_NOTE).get("starts") or 1)
                self.note(r.name, starts=max(0, starts - 1), event={"what": "asked to stop", "why": over["why"]})
                self.log(f"{r.name}: asked to stop with a checkpoint: {over['why']}")

    def _keep_mine(self) -> None:
        """Note in this machine's unfinished runs that they are still its own, once a quarter of ``stale_claim_h`` has gone by without a
        change. Else a pause of a few days makes them look abandoned, and when every computer goes on at once another one (or this agent
        itself) starts the same slot anew. A slot that another machine has taken over is left alone."""
        self._kept = now = self.clock()
        with contextlib.suppress(CampaignError, OSError, ValueError):
            spec = Spec.load(self.folder)
            runs, claims = observe(self.folder), read_claims(self.folder)
            for p in plan(spec, runs, claims, now):
                if p.state in ("active", "claimed", "filled") and p.machine != self.machine:
                    continue
                for r in p.runs:
                    if r.machine == self.machine and r.state in ACTIVE_STATES and now - r.changed > 900.0 * float(spec.stale_claim_h):
                        self.note(r.name, event={"what": "kept", "why": "the computer was paused"})

    def _mark_dead_builds(self, runs: list[RunObs]) -> bool:
        dead = [r for r in runs if r.machine == self.machine and r.state == "building" and r.name != self.building]
        for r in dead:
            self.note(r.name, outcome="build-failed", error="the build stopped before it finished (agent restarted)",
                      event={"what": "build-failed", "why": "no build running"})
            self.log(f"{r.name}: build had stopped: counted as a failed attempt")
        return bool(dead)

    def maybe_status(self, spec: Spec, runs: list[RunObs] | None = None, claims: list[Claim] | None = None,
                     force: bool = False) -> None:
        """Write the status files if this machine writes them and the last write is 10 min old (during a run
        too: ``tick``)."""
        if not self.rule(spec).writes_status:
            return
        if force or self.clock() - self.status_written > 600:
            with contextlib.suppress(Exception):
                if runs is None or claims is None:
                    runs, claims = observe(self.folder), read_claims(self.folder)
                write_status(self.folder, spec, runs, claims)
                self.status_written = self.clock()

    def tick(self) -> None:
        """What the agent does while it waits: notes finished frame reruns, looks at the computer's pause, writes the status files."""
        self.poll_reruns()
        self.computer()
        if self._spec is not None:
            self.maybe_status(self._spec)

    # ---------------------------------------------------------------------------------- one job
    def do(self, spec: Spec, job: Job) -> bool:
        """One job. True when the pause of the computer cut it short: it is taken up again when the computer goes on."""
        liq = spec.liquid(job.slot.liquid)
        name, folder = job.name, self.folder / RUNS_DIR / job.name
        if job.kind == "claim":
            write_claim(self.folder, name)
            wait = float(self.claim_wait_s if self.claim_wait_s is not None else spec.claim_wait_s)
            self.log(f"{name}: claimed; waiting {wait:.0f} s for other machines' claims")
            self.sleep(wait)
            runs, claims = observe(self.folder), read_claims(self.folder)
            lost = claim_lost(spec, claims, runs, name, self.clock())
            if lost:
                write_claim(self.folder, name, state="withdrawn", note=lost)
                self.log(f"{name}: withdrawn ({lost})")
                return False
            over = self.computer()
            if over["paused"]:
                self.log(f"{name}: {over['why']}: claimed, built when it goes on")
                return True
        if job.kind in ("claim", "build"):
            self.building = name
            seed = spec.seed_for(liq.key, job.slot.size, job.slot.rep, job.attempt)
            self.log(f"{name}: building ({liq.name or liq.key}, {job.slot.size}, {timestep_for(liq):g} fs, seed {seed})")
            try:
                self.builder(spec, liq, job.slot.size, job.slot.rep, job.attempt, folder)
            except Exception as exc:  # noqa: BLE001 - a failed build is one failed attempt, recorded
                self.building = ""
                msg = f"{type(exc).__name__}: {exc}"
                folder.mkdir(parents=True, exist_ok=True)
                self.note(name, outcome="build-failed", error=msg[:500], event={"what": "build-failed", "error": msg[:500]})
                write_claim(self.folder, name, state="build-failed", note=msg[:300])
                self.log(f"{name}: build failed: {msg}")
                return False
            self.building = ""
            self.note(name, campaign=spec.name, slot=job.slot.slot, attempt=job.attempt, machine=self.machine,
                      seed=seed, timestep_fs=timestep_for(liq), code=code_version(),
                      event={"what": "built"})
            self.log(f"{name}: built")
        if job.kind == "resume" and job.run is not None and job.run.state == "paused" and self.pause_grace_s > 0:
            # A pause asked on another machine (the Campaigns panel, ``pause_machine``) writes this machine's STOP
            # file with the run's pause request; SyncThing may bring the pause first. Wait before taking it up again.
            self.sleep(self.pause_grace_s)
        self.wait_gpu()
        over = self.computer()
        if self.stop_requested() or over["paused"]:
            what = "not resumed" if job.kind == "resume" else "built but not started"
            self.log(f"{name}: " + (f"{self.stop_requested()} present" if self.stop_requested() else over["why"]) + f": {what}")
            return not self.stop_requested()
        d = _read_json(folder / RUN_NOTE)
        starts, quick = int(d.get("starts") or 0), int(d.get("quick_fails") or 0)
        if starts >= MAX_STARTS or quick >= 2:
            why = (f"md ended within minutes {quick} times" if quick >= 2 else
                   f"started {starts} times without finishing") + f" (see {name}/supervisor.err)"
            self.note(name, outcome="failed", error=why, event={"what": "gave up", "why": why})
            self.log(f"{name}: {why}: counted as a failed attempt")
            return False
        resume = job.kind == "resume"
        cmd = md_command(child_python(), folder, self.rule(spec), resume=resume)
        self.note(name, starts=starts + 1, event={"what": "resume" if resume else "start", "cmd": " ".join(cmd[3:])})
        self.log(f"{name}: md {'resume' if resume else 'run'} ({self.rule(spec).variant}, {self.rule(spec).priority})")
        t0, self._asked = self.clock(), False
        rc, killed = self.runner(cmd, folder)
        hours = (self.clock() - t0) / 3600.0
        if killed:
            self.note(name, outcome="blowup", error=killed, event={"what": "stopped", "why": killed})
            self.log(f"{name}: {killed}: stopped after {hours:.1f} h (counted as a blow-up)")
            return False
        upd = {"quick_fails": quick + 1} if rc != 0 and hours < 0.05 else {}
        if self._asked and rc == 0:
            upd["starts"] = starts                  # stopped for the computer's pause: not a run that keeps ending
        self.note(name, **upd, event={"what": "md exit", "rc": rc, "hours": round(hours, 2)})
        self.log(f"{name}: md exit {rc} after {hours:.1f} h")
        return self._asked and inspect_folder(folder).get("state") in ("paused", "stopped")

    def wait_gpu(self) -> None:
        ok, said = 0, False
        while ok < 2:
            if self.busy():
                ok = 0
                if not said:
                    self.log("waiting for the GPU (another MD run is going on this machine)")
                    said = True
            else:
                ok += 1
            if ok < 2:
                self.tick()
                self.sleep(60.0)

    def _run_md(self, cmd: list[str], folder: Path) -> tuple[int, str]:
        lo, hi = WATCHDOG_K
        with open(folder / "supervisor.out", "a", encoding="utf-8") as out, \
                open(folder / "supervisor.err", "a", encoding="utf-8") as err:
            p = subprocess.Popen(cmd, cwd=str(folder), stdin=subprocess.DEVNULL, stdout=out, stderr=err,  # noqa: S603
                                 env=self.env, **_popen_flags())
            killed = ""
            while p.poll() is None:
                self.sleep(60.0)
                self.tick()
                self._stop_for_pause(folder)
                t = last_temperature(folder)
                if t is not None and not lo <= t <= hi:
                    killed = f"watchdog: T = {t:.0f} K"
                    kill_tree(p.pid)
                    break
            return p.wait(), killed

    def _stop_for_pause(self, folder: Path) -> None:
        """Ask the run to stop at its next pause point once the computer is paused "now" (``md pause``); it is resumed first when the
        computer goes on."""
        from ..md import sim
        from ..md import supervisor as SV

        over = self.computer()
        if self._asked or not over["paused"] or over["mode"] != "now":
            return
        with contextlib.suppress(sim.RunError, OSError):          # not running yet, or no more: looked at again
            if SV.read_stop(folder) is None:                      # else somebody has asked already, perhaps with "now"
                SV.request_pause(folder)
            self._asked = True
            self.log(f"{folder.name}: asked to stop with a checkpoint: {over['why']}")

    # ---------------------------------------------------------------------------------- frame reruns
    def start_reruns(self, spec: Spec, plans: list[SlotPlan]) -> None:
        rule = self.rule(spec)
        single = "single" in (rule.variant or "")
        for p in plans:
            for r in p.runs:
                if r.machine != self.machine or r.state != "needs-rerun" or r.name in self.reruns:
                    continue
                if len(self.reruns) >= 2:
                    return
                prec_single = r.precision == "single" or (not r.precision and single)
                if r.reruns >= MAX_RERUNS + (0 if prec_single else 1):
                    why = f"the frame rerun failed {r.reruns} times"
                    self.note(r.name, outcome="failed", error=why, event={"what": "gave up", "why": why})
                    self.log(f"{r.name}: {why}: counted as a failed attempt")
                    continue
                rerun = r.reruns < MAX_RERUNS       # after two failed reruns, a double-precision run is analysed plainly
                self.reruns[r.name] = self.rerunner(Path(r.folder), rule, rerun)
                self.log(f"{r.name}: md surface-tension {'--rerun lammps ' if rerun else ''}started")

    def _start_rerun(self, folder: Path, rule: MachineRule, rerun: bool = True):
        threads = int(rule.rerun_threads) or max(1, (os.cpu_count() or 2) // 2 - 1)
        cmd = [child_python(), "-m", "quantabench", "md", "surface-tension", str(folder)]
        if rerun:
            cmd += ["--rerun", "lammps", "--threads", str(threads)]
        out = open(folder / "surface_tension_run.out", "w", encoding="utf-8")  # noqa: SIM115 - closed in poll_reruns
        err = open(folder / "surface_tension_run.err", "w", encoding="utf-8")  # noqa: SIM115
        p = subprocess.Popen(cmd, cwd=str(folder), stdin=subprocess.DEVNULL, stdout=out, stderr=err,  # noqa: S603
                             env=self.env, **_popen_flags())
        return p, (out, err), self.clock()

    def poll_reruns(self) -> None:
        for name, (p, files, t0) in list(self.reruns.items()):
            rc = p.poll()
            if rc is None:
                continue
            for fh in files:
                with contextlib.suppress(Exception):
                    fh.close()
            del self.reruns[name]
            d = _read_json(self.folder / RUNS_DIR / name / RUN_NOTE)
            n = int(d.get("reruns") or 0) + 1
            self.note(name, reruns=n, event={"what": "surface-tension exit", "rc": rc,
                                             "minutes": round((self.clock() - t0) / 60.0, 1)})
            self.log(f"{name}: md surface-tension exit {rc}")

    def _finish_reruns(self) -> None:
        while self.reruns:
            self.poll_reruns()
            if self.reruns:
                self.sleep(30.0)


def md_command(python: str, folder: Path, rule: MachineRule, resume: bool = False) -> list[str]:
    cmd = [python, "-m", "quantabench", "md", "resume" if resume else "run", str(folder), "--threads", "1"]
    if rule.variant and rule.variant != "auto":
        cmd += ["--variant", rule.variant]
    if rule.priority:
        cmd += ["--priority", rule.priority]
    return cmd


# ------------------------------------------------------------------------------------------------ the summary
def pool(values: Iterable[tuple[float | None, float | None]]) -> dict | None:
    """Inverse-variance mean of (value, SE) pairs; the SE grows by the Birge ratio when the values scatter more than
    their SEs say (never shrinks)."""
    vals = [(float(x), float(s)) for x, s in values if x is not None and s is not None and s > 0]
    if not vals:
        return None
    w = [1.0 / s ** 2 for _, s in vals]
    sw = sum(w)
    m = sum(wi * x for wi, (x, _) in zip(w, vals)) / sw
    birge = 1.0
    if len(vals) > 1:
        chi2 = sum(wi * (x - m) ** 2 for wi, (x, _) in zip(w, vals))
        birge = math.sqrt(chi2 / (len(vals) - 1))
    return {"mean": m, "se": sw ** -0.5 * max(1.0, birge), "n": len(vals), "birge": birge}


def summarize(spec: Spec, plans: list[SlotPlan]) -> dict:
    """One row per liquid: each size's pooled sigma, the box-corrected sigma (sigma - b/area for each size, pooled;
    the box error from b's SE kept apart from the statistical one), the differences from the reference, the bulk
    density; and the mean absolute errors over the liquids that have them."""
    bc = spec.box_correction or {}
    b, b_se = float(bc.get("b", 0.0)), float(bc.get("b_se", 0.0))
    rows = []
    for liq in spec.liquids:
        ps = [p for p in plans if p.liquid == liq.key and p.state != "stray"]
        counts = {s: sum(p.state == s for p in ps) for s in ("filled", "active", "claimed", "open", "exhausted")}
        row: dict = {"key": liq.key, "name": liq.name or liq.key, "class": liq.cls, "sigma_ref": liq.sigma_ref,
                     "density_ref": liq.density_ref, "slots": len(ps), **counts, "sizes": {}}
        with contextlib.suppress(Exception):
            row["timestep_fs"] = timestep_for(liq)
        dens = []
        for size in spec.sizes:
            got = [p.filled_by for p in ps if p.size == size and p.state == "filled"]
            pl = pool((r.sigma, r.se) for r in got)
            if pl:
                areas = [r.area for r in got if r.area]          # the runs' own boxes, after the bulk stage
                area = sum(areas) / len(areas) if areas else spec.area(size)
                row["sizes"][size] = {**pl, "area": area, "runs": [r.name for r in got]}
            dens += [r.density for r in got if r.density]
        if dens:
            m = sum(dens) / len(dens)
            sd = math.sqrt(sum((x - m) ** 2 for x in dens) / (len(dens) - 1)) if len(dens) > 1 else 0.0
            row["density"] = {"mean": m, "se": sd / math.sqrt(len(dens)), "n": len(dens)}
            if liq.density_ref:
                row["density"]["rel"] = m / float(liq.density_ref) - 1.0
        sz = row["sizes"]
        first = next(iter(spec.sizes))
        if first in sz and liq.sigma_ref is not None:
            row["diff_raw"] = sz[first]["mean"] - float(liq.sigma_ref)
        if sz and bc:
            ws = {s: 1.0 / v["se"] ** 2 for s, v in sz.items()}
            sw = sum(ws.values())
            mean = sum(ws[s] * (v["mean"] - b / v["area"]) for s, v in sz.items()) / sw
            se_box = b_se * sum(ws[s] / v["area"] for s, v in sz.items()) / sw
            row["corrected"] = {"mean": mean, "se_stat": sw ** -0.5, "se_box": se_box,
                                "se": math.hypot(sw ** -0.5, se_box)}
            if liq.sigma_ref is not None:
                row["diff_corrected"] = mean - float(liq.sigma_ref)
        row["complete"] = bool(ps) and counts["filled"] + counts["exhausted"] == len(ps)
        rows.append(row)

    def stats(key: str) -> dict | None:
        d = [r[key] for r in rows if key in r]
        if not d:
            return None
        return {"mae": sum(abs(x) for x in d) / len(d), "mean": sum(d) / len(d), "max": max(d, key=abs), "n": len(d)}

    dens = [r["density"]["rel"] for r in rows if "rel" in (r.get("density") or {})]
    return {"campaign": spec.name, "liquids": rows, "raw": stats("diff_raw"), "corrected": stats("diff_corrected"),
            "box_correction": bc or None, "first_size": next(iter(spec.sizes)),
            "density_within_2pct": (sum(abs(x) <= 0.02 for x in dens), len(dens))}


def _f(x, nd: int = 2) -> str:
    return "" if x is None else f"{x:.{nd}f}"


def repeat_flags(spec: Spec, plans: list[SlotPlan], folder: str | Path | None = None, save: bool = False) -> dict[str, list[dict]]:
    """{liquid: the flags between the runs its pooled values are made of} (``md.repeats``, MD-REPEATS-1): densities or
    sigmas too far apart, another isomer built, a backbone torsion that ends in different states. A warning beside the
    pooled numbers; it changes none of them. Only liquids with two or more filled slots whose folders are here have an
    entry. What the structure files said is read from every machine's ``log/repeats_<machine>.json`` and, with
    ``save`` (``write_status``), written to this machine's own, so the next status reads only new runs."""
    try:
        from ..md import repeats as R
        from ..md import supervisor as SV

        cache = None
        if folder:
            log = Path(folder) / LOG_DIR
            mine = log / ("repeats_" + re.sub(r"[^A-Za-z0-9._-]", "_", SV.machine_name()) + ".json")
            cache = R.Cache(mine if save else None)
            for other in sorted(log.glob("repeats_*.json")) if log.is_dir() else []:
                if other != mine:
                    cache.data = {**R.Cache(other).data, **cache.data}
            if not save:
                cache.data = {**R.Cache(mine).data, **cache.data} if mine.is_file() else cache.data
        pools = {liq.key: [p.filled_by.folder for p in plans if p.liquid == liq.key and p.state == "filled" and p.filled_by
                           and p.filled_by.folder] for liq in spec.liquids}
        return R.pooled_flags(pools, cache)
    except Exception:  # noqa: BLE001 - a warning column must never stop the status from being written
        return {}


def repeat_cell(flags: list[dict] | None, sep: str = ", ") -> str:
    """A liquid's entry in the status table and summary.csv: "" (fewer than two runs to compare), "ok", or the kinds of
    its flags ("density, torsion")."""
    if flags is None:
        return ""
    return sep.join(dict.fromkeys(f["kind"] for f in flags)) or "ok"


def status_lines(spec: Spec, runs: list[RunObs], claims: list[Claim], plans: list[SlotPlan] | None = None,
                 now: float | None = None, folder: str | Path | None = None,
                 flags: Mapping[str, list[dict]] | None = None) -> list[str]:
    """status.md: where the campaign stands, per machine and per liquid, with the summary. ``flags``:
    ``repeat_flags``' result when the caller has it already."""
    now = time.time() if now is None else now
    plans = plan(spec, runs, claims, now) if plans is None else plans
    flags = repeat_flags(spec, plans, folder) if flags is None else flags
    real = [p for p in plans if p.state != "stray"]
    sm = summarize(spec, plans)
    by = {s: sum(p.state == s for p in real) for s in ("filled", "active", "claimed", "open", "exhausted")}
    out = [f"# Campaign {spec.name}", "",
           f"Updated {datetime.now().astimezone().strftime('%Y-%m-%d %H:%M %Z')}. "
           f"{by['filled']} of {len(real)} slots filled, {by['active']} under way, {by['claimed']} claimed, "
           f"{by['open']} open, {by['exhausted']} given up.", ""]
    stops = sorted(n for n in os.listdir(folder) if n.startswith("STOP")) if folder else []
    if stops:
        out += [f"Stop files present: {', '.join(stops)}.", ""]
    out += ["## Machines", ""]
    rests = _paused_computers(spec, folder) if folder else {}
    for m in spec.machines:
        mine = [r for r in runs if r.machine == m]
        now_on = [r for r in mine if r.state in ("running", "pausing", "rerunning", "building")]
        done = sum(r.state == "done" for r in mine)
        bad = sum(r.state in FAILED_STATES for r in mine)
        last = max((r.changed for r in mine), default=0.0)
        seen = datetime.fromtimestamp(last).astimezone().strftime("%m-%d %H:%M") if last else "never"
        out.append(f"- {m}: {done} done, {bad} failed; now: "
                   + (", ".join(f"{r.name} ({r.state})" for r in now_on) or "nothing") + f"; last change {seen}"
                   + (f"; {rests[m]}" if m in rests else ""))
    out += ["", "## Liquids", "",
            "| Liquid | Ref | " + " | ".join(f"{s} sigma (n)" for s in spec.sizes) + " | Box-corrected | Diff raw | "
            "Diff corr. | Density rel. | Slots | Repeats |",
            "|---|---|" + "---|" * len(spec.sizes) + "---|---|---|---|---|---|"]
    for r in sm["liquids"]:
        cells = []
        for s in spec.sizes:
            v = r["sizes"].get(s)
            cells.append(f"{v['mean']:.2f} ± {v['se']:.2f} ({v['n']})" if v else "")
        c = r.get("corrected")
        corr = f"{c['mean']:.2f} ± {c['se_stat']:.2f} ± {c['se_box']:.2f}" if c else ""
        rel = (r.get("density") or {}).get("rel")
        slots = f"{r['filled']}/{r['slots']}" + (f", {r['active']} running" if r["active"] else "") + \
                (f", {r['exhausted']} given up" if r["exhausted"] else "")
        out.append(f"| {r['name']} | {_f(r['sigma_ref'])} | " + " | ".join(cells) + f" | {corr} | "
                   f"{_f(r.get('diff_raw'))} | {_f(r.get('diff_corrected'))} | "
                   f"{'' if rel is None else f'{100 * rel:+.1f} %'} | {slots} | {repeat_cell(flags.get(r['key']))} |")
    out += ["", "## Summary", ""]
    if sm["raw"]:
        out.append(f"- Raw ({sm['first_size']} boxes): MAE {sm['raw']['mae']:.2f} mN/m over {sm['raw']['n']} liquids, "
                   f"mean signed {sm['raw']['mean']:+.2f}, largest {sm['raw']['max']:+.2f}.")
    if sm["corrected"]:
        bc = sm["box_correction"]
        out.append(f"- Box-corrected (b = {bc['b']} ± {bc['b_se']}): MAE {sm['corrected']['mae']:.2f} mN/m over "
                   f"{sm['corrected']['n']} liquids, mean signed {sm['corrected']['mean']:+.2f}, largest "
                   f"{sm['corrected']['max']:+.2f}.")
    k, n = sm["density_within_2pct"]
    if n:
        out.append(f"- Bulk density within 2 % of the reference: {k} of {n} liquids.")
    out.append("- Mac (single-precision) runs use the Mac rule: on-the-fly sigma minus the frame-check offset. "
               "Corrected sigma: ± statistical ± box error.")
    warned = [(r["name"], f) for r in sm["liquids"] for f in flags.get(r["key"]) or []]
    if warned:
        out += ["", "## Repeats that disagree", "",
                "The pooled values above include these runs as they are. Look before you use them "
                "(`quantabench-cli md compare` on the campaign's runs folder gives the tables).", ""]
        out += [f"- {name}: " + f["text"].replace("[", "\\[").replace("]", "\\]") for name, f in warned]   # a SMILES is no link
    notes = [p for p in plans if p.note]
    if notes:
        out += ["", "## Notes", ""] + [f"- {p.slot}: {p.note}" for p in notes]
    fails = [r for r in runs if r.state in FAILED_STATES]
    if fails:
        out += ["", "## Failed runs", ""] + [f"- {r.name}: {r.state}: {r.error[:200]}" for r in fails]
    return out


def _paused_computers(spec: Spec, folder: str | Path | None = None) -> dict[str, str]:
    """{machine: why} of the campaign's machines whose computer is paused (``dist.pause``)."""
    from . import pause as P

    got = {m: P.state(computer_of(agent_record(folder, m), m) if folder else m, m) for m in spec.machines}
    return {m: st["why"] for m, st in got.items() if st["paused"]}


RUN_COLUMNS = ("name", "slot", "liquid", "size", "rep", "attempt", "machine", "state", "sigma", "se", "precision",
               "on_the_fly", "offset", "offset_se", "density", "finished", "changed", "reruns", "error")


def write_status(folder: str | Path, spec: Spec, runs: list[RunObs], claims: list[Claim]) -> list[Path]:
    """status.md, summary.csv (one row per liquid) and runs.csv (one row per run folder)."""
    folder = Path(folder)
    plans = plan(spec, runs, claims)
    flags = repeat_flags(spec, plans, folder, save=True)
    lines = status_lines(spec, runs, claims, plans, folder=folder, flags=flags)
    sm = summarize(spec, plans)
    written = []

    def put(name: str, text: str) -> None:
        p = folder / name
        tmp = p.with_name(p.name + ".tmp")
        tmp.write_text(text, encoding="utf-8", newline="")
        os.replace(tmp, p)
        written.append(p)

    put("status.md", "\n".join(lines) + "\n")
    buf = _csv_text([[getattr(r, c) if c not in ("finished", "changed") else
                      (datetime.fromtimestamp(getattr(r, c)).astimezone().isoformat(timespec="minutes")
                       if getattr(r, c) else "") for c in RUN_COLUMNS] for r in runs], RUN_COLUMNS)
    put("runs.csv", buf)
    head = ["key", "name", "class", "timestep_fs", "sigma_ref"]
    for s in spec.sizes:
        head += [f"sigma_{s}", f"se_{s}", f"n_{s}"]
    head += ["sigma_corrected", "se_stat", "se_box", "diff_raw", "diff_corrected", "density", "density_ref",
             "density_rel", "slots", "filled", "exhausted", "repeat_flags"]
    rows = []
    for r in sm["liquids"]:
        row = [r["key"], r["name"], r["class"], r.get("timestep_fs"), r["sigma_ref"]]
        for s in spec.sizes:
            v = r["sizes"].get(s) or {}
            row += [v.get("mean"), v.get("se"), v.get("n")]
        c, d = r.get("corrected") or {}, r.get("density") or {}
        row += [c.get("mean"), c.get("se_stat"), c.get("se_box"), r.get("diff_raw"), r.get("diff_corrected"),
                d.get("mean"), r["density_ref"], d.get("rel"), r["slots"], r["filled"], r["exhausted"],
                repeat_cell(flags.get(r["key"]), "; ")]
        rows.append(row)
    put("summary.csv", _csv_text(rows, head))
    return written


def _csv_text(rows: list[list], head: Iterable[str]) -> str:
    import io

    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(list(head))
    for row in rows:
        w.writerow(["" if x is None else (f"{x:.6g}" if isinstance(x, float) else x) for x in row])
    return buf.getvalue()


# ------------------------------------------------------------------------------------------------ control (CAMPAIGN-2)
# What the Campaigns panel and ``campaign pause|stop|resume`` use. Everything here writes files only: a machine's
# stop file in the campaign folder, a pause request in a run folder (the run's own ``md pause``), and both reach the
# machine that runs it through SyncThing. Only Resume on this computer starts a process: this machine's agent.
def stop_reason(folder: str | Path, machine: str) -> str:
    """The stop file that keeps ``machine``'s agent from starting a run ("" when there is none)."""
    folder = Path(folder)
    for n in (*STOP_GLOBAL, f"STOP_{machine}", f"STOP_{machine}.txt"):
        if (folder / n).exists():
            return n
    return ""


def stop_files(folder: str | Path) -> list[str]:
    """Every stop file in the campaign folder (``STOP``, ``STOP_<machine>``, with or without .txt)."""
    try:
        names = os.listdir(folder)
    except OSError:
        return []
    return sorted(n for n in names if n in STOP_GLOBAL or n.startswith("STOP_"))


def find_campaigns(root: str | Path, depth: int = 2, max_dirs: int = 3000) -> list[Path]:
    """Campaign folders (with a ``campaign.json``) at ``root`` and up to ``depth`` levels under it, the most recently
    changed first. A campaign's own folders, hidden ones and ``_`` ones are not searched."""
    root = Path(root).expanduser()
    found: list[Path] = []
    todo = [(root, 0)]
    seen = 0
    while todo and seen < max_dirs:
        folder, d = todo.pop()
        seen += 1
        try:
            with os.scandir(folder) as it:
                entries = [(e.name, e.path, e.is_dir(follow_symlinks=False)) for e in it]
        except OSError:
            continue
        if any(n == SPEC_FILE and not is_dir for n, _p, is_dir in entries):
            found.append(Path(folder))
            continue
        if d < depth:
            todo += [(Path(p), d + 1) for n, p, is_dir in entries if is_dir and not n.startswith((".", "_"))]

    def changed(p: Path) -> float:
        times = [0.0]
        for n in ("status.md", SPEC_FILE, LOG_DIR):
            with contextlib.suppress(OSError):
                times.append((p / n).stat().st_mtime)
        return max(times)

    return sorted(found, key=lambda p: (-changed(p), str(p)))


def agent_record(folder: str | Path, machine: str) -> dict:
    """``log/<machine>.agent.json`` (the agent's lock: pid, started, ended, code, and the computer it runs on, which is not ``machine``
    for ``campaign work --machine NAME``) and ``alive``: True or False when that is this computer (its process is checked), None for
    another one."""
    from ..md import supervisor as SV
    from . import pause as P

    d = _read_json(Path(folder) / LOG_DIR / f"{machine}.agent.json")
    alive = None
    if machine == SV.machine_name() or d.get("computer") == P.key():
        alive = False
        pid, ct = d.get("pid"), d.get("create_time")
        if pid:
            with contextlib.suppress(Exception):
                import psutil

                p = psutil.Process(int(pid))
                alive = ct is None or abs(p.create_time() - float(ct)) < 1.0
    return {**d, "alive": alive}


def agent_works(folder: str | Path, machine: str, rec: Mapping, going: bool) -> bool:
    """Whether the agent of ``rec`` (``agent_record``) is at work. One of another computer cannot be asked: its record stays as it was when
    that computer was switched off, so it counts while a run of it is under way (``going``) or it was heard from lately (``agent_heard``)."""
    if not rec.get("pid") or rec.get("alive") is not None:
        return bool(rec.get("alive"))
    return going or time.time() - agent_heard(folder, machine, rec) < AGENT_FRESH_S


def agent_heard(folder: str | Path, machine: str, rec: Mapping) -> float:
    """When the agent of ``rec`` last said something: a line in its log, or the ``beat`` in its record. 0.0 for never."""
    heard = 0.0
    with contextlib.suppress(OSError):
        heard = (Path(folder) / LOG_DIR / f"{machine}.log").stat().st_mtime
    with contextlib.suppress(ValueError):
        heard = max(heard, datetime.fromisoformat(str(rec.get("beat") or "")).timestamp())
    return heard


def agent_silent(folder: str | Path, machine: str, rec: Mapping) -> str:
    """For an agent that does not count as at work: "its agent is not running", or for one of another computer that has not said so when it
    was last heard from."""
    from ..md.run_queue import clock_text

    if not rec.get("pid") or rec.get("alive") is not None:
        return "its agent is not running"
    return f"its agent was last heard from {clock_text(agent_heard(folder, machine, rec)) or 'at an unknown time'}"


def by_hand(runs: Iterable[RunObs]) -> list[RunObs]:
    """The runs that somebody has started or resumed in a terminal of their computer: a computer's pause does not hold them."""
    from ..md import supervisor as SV

    return [r for r in runs if r.state == "running" and r.folder and SV.started_by(r.folder) == "hand"]


def computer_of(rec: Mapping, machine: str) -> str:
    """The computer (``pause.key``) on which the agent of ``rec`` works."""
    from . import pause as P

    with contextlib.suppress(P.PauseError):
        return P.key(str(rec.get("computer") or machine))
    return machine


def log_tail(folder: str | Path, machine: str, n: int = 30) -> list[str]:
    """The last ``n`` lines of ``log/<machine>.log`` (read from its end)."""
    path = Path(folder) / LOG_DIR / f"{machine}.log"
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - 64 * 1024))
            text = fh.read().decode("utf-8", errors="replace")
    except OSError:
        return []
    return text.splitlines()[-n:]


def run_progress(r: RunObs) -> str:
    """A run under way in a few words: its state, ns done of the total (``md status``'s count: a paused run's
    ``progress.json`` counts only its finished parts) and, from ``progress.json``, the ETA."""
    from ..md import supervisor as SV

    d = _read_json(Path(r.folder) / "progress.json") if r.folder else {}
    st: dict = {}
    if r.folder and (Path(r.folder) / "run.json").is_file():
        with contextlib.suppress(Exception):
            st = SV.read_status(r.folder) or {}
    done = st.get("ns_done") if st.get("ns_done") is not None else d.get("ns_done")
    total = st.get("ns_total") or d.get("ns_total")
    bits = [r.state]
    if done is not None and total:
        bits.append(f"{float(done):.1f} / {float(total):.1f} ns")
    if r.state == "running" and d.get("eta_text"):
        bits.append(f"ETA {d['eta_text']}")
    return ", ".join(bits)


@dataclass
class MachineView:
    """One machine of a campaign as the Campaigns panel shows it. ``state``: working (a run under way), stopping (a
    stop file, its run still going), paused (a stop file and a paused run), stopped (a stop file, nothing under way),
    idle (no stop file, nothing under way: its agent waits for a slot, or is not running; ``detail`` says which when
    it can tell). ``computer``: the pause of that computer or of every computer (``dist.pause``), which makes it
    stopping or paused without a stop file; an agent whose frozen code does not know it goes on, and ``detail`` says so."""

    machine: str
    rule: MachineRule
    done: int = 0
    failed: int = 0
    active: list = field(default_factory=list)
    now: str = ""
    stop: str = ""
    last_change: float = 0.0
    last_log: float = 0.0
    agent: dict = field(default_factory=dict)
    computer: dict = field(default_factory=dict)
    state: str = "idle"
    detail: str = ""

    @property
    def this_computer(self) -> bool:
        return self.agent.get("alive") is not None


def machine_views(folder: str | Path, spec: Spec, runs: list[RunObs]) -> list[MachineView]:
    from . import pause as P

    out = []
    for m, rule in spec.machines.items():
        mine = [r for r in runs if r.machine == m]
        active = [r for r in mine if r.state in ("running", "pausing", "paused", "stopped", "building", "rerunning")]
        going = [r for r in active if r.state in ("running", "pausing", "building")]
        paused = [r for r in active if r.state in ("paused", "stopped")]
        v = MachineView(m, rule, done=sum(r.state == "done" for r in mine),
                        failed=sum(r.state in FAILED_STATES for r in mine), active=active,
                        now="; ".join(f"{r.name} ({run_progress(r)})" for r in active),
                        stop=stop_reason(folder, m), last_change=max((r.changed for r in mine), default=0.0),
                        agent=agent_record(folder, m))
        with contextlib.suppress(OSError):
            v.last_log = (Path(folder) / LOG_DIR / f"{m}.log").stat().st_mtime
        alive = v.agent.get("alive")
        v.computer = P.state(computer_of(v.agent, m), m)
        works = agent_works(folder, m, v.agent, bool(going))
        ignores = v.computer["paused"] and works and P.SEEN not in v.agent
        if v.computer["paused"] and not v.stop and not ignores:
            v.state = "stopping" if going else "paused"
            v.detail = v.computer["why"] + (": " + ("its run was started in a terminal, and goes on" if by_hand(going) else
                                                    "its run goes on, because its agent is not running" if not works else
                                                    "its run stops at its next checkpoint" if v.computer["mode"] == "now" else
                                                    "its run finishes") if going else ": it goes on with the computer" if works else
                                            f"; {agent_silent(folder, m, v.agent)}")
            if not works and v.agent.get("pid") and P.SEEN not in v.agent and alive is None:
                v.detail += ", and its older code does not know that pause"
        elif v.stop:
            v.state = "stopping" if going else "paused" if paused else "stopped"
            v.detail = {"stopping": f"{v.stop}: its run finishes, then its agent stops",
                        "paused": f"{v.stop}: paused; Resume continues it from its checkpoint",
                        "stopped": f"{v.stop}: starts no new run"}[v.state]
        elif going:
            v.state = "working"
        elif paused:
            v.state = "paused"
            v.detail = ("its agent is not running: Resume starts it, and it continues the run" if alive is False else
                        "no stop file: its agent continues the run when it next looks")
        else:
            v.state = "idle"
            v.detail = ("its agent is not running" if alive is False else "its agent is running and waits for a slot"
                        if alive else "nothing under way")
        if ignores and not v.stop:
            v.detail = (f"{v.computer['why']}, but its agent runs this campaign's own older code, which does not know that pause: "
                        "stop it here")
        out.append(v)
    return out


def overview(folder: str | Path, now: float | None = None) -> dict:
    """Everything the Campaigns panel shows for one campaign, read from its files (no writes): the spec, runs, claims,
    plan and summary, slot counts, the machines (``machine_views``), stop files and the plan's notes."""
    folder = Path(folder)
    spec = Spec.load(folder)
    runs, claims = observe(folder), read_claims(folder)
    plans = plan(spec, runs, claims, now)
    real = [p for p in plans if p.state != "stray"]
    counts = {s: sum(p.state == s for p in real) for s in ("filled", "active", "claimed", "open", "exhausted")}
    return {"folder": str(folder), "name": spec.name, "spec": spec, "runs": runs, "claims": claims, "plans": plans,
            "summary": summarize(spec, plans), "counts": counts, "slots": len(real),
            "machines": machine_views(folder, spec, runs), "stops": stop_files(folder),
            "notes": [(p.slot, p.note) for p in plans if p.note]}


def _check_machine(spec: Spec, machine: str) -> None:
    if machine not in spec.machines:
        raise CampaignError(f"{machine} has no rule in campaign.json ({', '.join(spec.machines)})")


def stop_after_run(folder: str | Path, machine: str, note: str = "") -> str:
    """Write ``STOP_<machine>``: that machine's agent finishes its current run and starts no new one."""
    folder = Path(folder)
    _check_machine(Spec.load(folder), machine)
    from ..md import supervisor as SV

    (folder / f"STOP_{machine}").write_text(f"{now_iso()} from {SV.machine_name()}: {note or 'stop after this run'}\n",
                                            encoding="utf-8")
    return f"STOP_{machine} written: {machine} finishes its current run and starts no new one"


def pause_machine(folder: str | Path, machine: str, note: str = "") -> list[str]:
    """Pause ``machine`` now: its stop file, then a pause request for each of its running runs (``md pause``: the run
    stops at its next pause point with a checkpoint). A frame rerun under way finishes."""
    from ..md import sim
    from ..md import supervisor as SV

    msgs = [stop_after_run(folder, machine, note or "pause")]
    going = [r for r in observe(folder) if r.machine == machine and r.state == "running"]
    for r in going:
        try:
            msgs.append(f"{r.name}: {SV.request_pause(r.folder)}")
        except sim.RunError as exc:
            msgs.append(f"{r.name}: {exc}")
    if not going:
        msgs.append(f"no run of {machine} is running")
    return msgs


def agent_command(folder: str | Path, machine: str, python: str | None = None) -> tuple[list[str], dict]:
    """The command that starts ``machine``'s agent for this campaign, and the environment it needs: the campaign's
    frozen code (``code/``, when the campaign has one) on PYTHONPATH."""
    folder = Path(folder).resolve()
    env: dict = {}
    if (folder / "code" / "quantabench" / "__init__.py").is_file():
        env = {"PYTHONPATH": str(folder / "code"), "PYTHONDONTWRITEBYTECODE": "1"}
    cmd = [python or sys.executable, "-m", "quantabench", "campaign", "work", str(folder), "--keep-going",
           "--machine", machine]
    return cmd, env


def follows_pause(folder: str | Path) -> bool:
    """Whether the code this campaign's agent runs knows the pause of a computer: a frozen ``code/`` from before does not."""
    code = Path(folder) / "code" / "quantabench"
    return not (code / "__init__.py").is_file() or (code / "dist" / "pause.py").is_file()


def start_agent(folder: str | Path, machine: str) -> subprocess.Popen:
    """Start this computer's agent in a process of its own (it outlives the window), its output in log/<machine>.out."""
    folder = Path(folder)
    cmd, env = agent_command(folder, machine)
    out = folder / LOG_DIR / f"{machine}.out"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "a", encoding="utf-8") as fh:
        return subprocess.Popen(cmd, cwd=str(folder), stdout=fh, stderr=subprocess.STDOUT,  # noqa: S603
                                stdin=subprocess.DEVNULL,
                                env={**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8", **env},
                                start_new_session=sys.platform != "win32", **_popen_flags())


def resume_machine(folder: str | Path, machine: str, start: bool = True) -> list[str]:
    """Remove ``machine``'s stop file. On this computer, also start its agent unless one runs (``start``); it
    continues a paused run first. For another machine, say the command that starts its agent there."""
    from ..md import supervisor as SV

    folder = Path(folder)
    _check_machine(Spec.load(folder), machine)
    gone = []
    for n in (f"STOP_{machine}", f"STOP_{machine}.txt"):
        p = folder / n
        if p.exists():
            p.unlink()
            gone.append(n)
    msgs = [f"removed {', '.join(gone)}" if gone else f"no stop file for {machine}"]
    still = [n for n in STOP_GLOBAL if (folder / n).exists()]
    if still:
        msgs.append(f"{' and '.join(still)} still stops every machine: remove it to resume all")
    from . import pause as P

    rec = agent_record(folder, machine)
    here = machine == SV.machine_name() or rec["alive"] is not None          # also an agent of this computer with a name of its own
    over = P.state(None, machine) if here else P.state(machine)
    older = over["paused"] and not follows_pause(folder)
    if older:
        msgs.append(f"{over['why']}, and this campaign's own older code (code/) does not know that pause: start its agent once the pause is "
                    f"lifted ({P.resume_command(over, None if here else machine)})")
    elif over["paused"]:
        msgs.append(f"it starts no run yet: {over['why']} ({P.resume_command(over, None if here else machine)})")
    if not here:
        cmd, env = agent_command(folder, machine, python="python")
        pre = " ".join(f"{k}={v}" for k, v in env.items())
        msgs.append(f"{machine} is another computer: start its agent there if it is not running "
                    f"({(pre + ' ') if pre else ''}{' '.join(cmd)}, or the campaign's own launcher)")
        return msgs
    if not start:
        return msgs
    if rec["alive"]:
        msgs.append("its agent is running: it goes on")
    elif older:
        msgs.append("agent not started")
    else:
        p = start_agent(folder, machine)
        msgs.append(f"agent started (pid {p.pid}): it continues a paused run first; log/{machine}.log")
    return msgs


# ------------------------------------------------------------------------------------------------ command line
def register_cli(subparsers) -> None:
    p = subparsers.add_parser("campaign", help="MD campaigns over several machines (CAMPAIGN-1)",
                              description="Run many liquid-slab sigma runs from one campaign.json on every machine "
                                          "that syncs the campaign folder: replicas, retries after blow-ups, a third "
                                          "replica when two disagree, and a summary. See docs/CAMPAIGNS.md.")
    cs = p.add_subparsers(dest="campaign_command", required=True)
    c = cs.add_parser("check", help="check campaign.json and show what each machine would do next")
    c.add_argument("folder", type=_folder)
    c.add_argument("--type", action="store_true", help="also type every molecule with its force field (slow)")
    c.set_defaults(func=_cli_check)
    w = cs.add_parser("work", help="this machine's agent: claim, build and run slots until none is left")
    w.add_argument("folder", type=_folder)
    w.add_argument("--machine", help="this machine's name in campaign.json (default: this machine's name)")
    w.add_argument("--keep-going", action="store_true",
                   help="when nothing is open, keep checking (new thirds, other machines' failures) until a STOP file")
    w.add_argument("--once", action="store_true", help="do one job and stop")
    w.add_argument("--dry-run", action="store_true", help="say what it would do next and stop")
    w.add_argument("--poll", type=float, default=600.0, help="seconds between checks while idle (default 600)")
    w.add_argument("--claim-wait", type=float, help="seconds to wait after a claim (default: the spec's claim_wait_s)")
    w.set_defaults(func=_cli_work)
    s = cs.add_parser("status", help="where the campaign stands, per machine and per liquid")
    s.add_argument("folder", type=_folder)
    s.add_argument("--write", action="store_true", help="also write status.md, summary.csv and runs.csv")
    s.add_argument("--json", action="store_true", help="the summary as JSON")
    s.set_defaults(func=_cli_status)
    for name, text, fn in (
            ("pause", "pause a machine now: its stop file, and its running run paused at the next pause point (a "
                      "checkpoint); resume continues it", _cli_pause),
            ("stop", "let a machine finish its current run, then start no new one (its stop file)", _cli_stop),
            ("resume", "remove a machine's stop file; on this computer also start its agent", _cli_resume)):
        q = cs.add_parser(name, help=text)
        q.add_argument("folder", type=_folder)
        q.add_argument("--machine", help="the machine in campaign.json (default: this computer)")
        if name == "resume":
            q.add_argument("--no-start", action="store_true", help="only remove the stop file")
        q.set_defaults(func=fn)


def _folder(text: str) -> str:
    """A folder as typed; a shell of Windows does not expand ``~``."""
    return str(Path(text).expanduser())


def _load(folder: str) -> Spec | None:
    try:
        return Spec.load(folder)
    except CampaignError as exc:
        print(f"campaign: {exc}", file=sys.stderr)
        return None


def _cli_check(args) -> int:
    from ..md import supervisor as SV
    from ..md import templates as T

    spec = _load(args.folder)
    if spec is None:
        return 2
    bad = 0
    for dt, key in TEMPLATE_BY_TIMESTEP.items():
        if not T.get(key).ready:
            print(f"template {key} ({dt:g} fs) is not ready")
            bad += 1
    print(f"{spec.name}: {len(spec.liquids)} liquids, machines {', '.join(spec.machines)} (this one: "
          f"{SV.machine_name()})")
    for liq in spec.liquids:
        try:
            dt = f"{timestep_for(liq):g} fs"
        except CampaignError as exc:
            dt, bad = f"ERROR {exc}", bad + 1
        reps = ", ".join(f"{s} x{n}" for s, n in spec.sizes_of(liq).items())
        line = f"  {liq.key:<26} {dt:<6} {reps:<14} ref {_f(liq.sigma_ref)}"
        if liq.vacuum:
            line += f", vacuum {liq.vacuum:g} A"
        if args.type:
            from ..md import simulate as SIM

            try:
                t = SIM.type_choices(choices_for(spec, liq, next(iter(spec.sizes_of(liq))), 1, 1))
                line += f", typed ({t.tm.n_atoms} atoms)"
            except Exception as exc:  # noqa: BLE001 - reported per liquid
                line += f", TYPING FAILED: {exc}"
                bad += 1
        print(line)
    runs, claims = observe(args.folder), read_claims(args.folder)
    plans = plan(spec, runs, claims)
    by: dict = {}
    for p in plans:
        by[p.state] = by.get(p.state, 0) + 1
    print("slots: " + ", ".join(f"{v} {k}" for k, v in by.items()))
    for m in spec.machines:
        job = next_job(spec, plans, m)
        print(f"  next on {m}: {job.describe() if job else 'nothing'}")
    return 1 if bad else 0


def _cli_work(args) -> int:
    if args.dry_run:
        spec = _load(args.folder)
        if spec is None:
            return 2
        from ..md import supervisor as SV

        m = args.machine or SV.machine_name()
        runs, claims = observe(args.folder), read_claims(args.folder)
        job = next_job(spec, plan(spec, runs, claims), m)
        print(f"{m}: {job.describe() if job else 'nothing to do'}")
        return 0
    if _load(args.folder) is None:
        return 2
    agent = Agent(args.folder, args.machine, keep_going=args.keep_going, once=args.once, poll_s=args.poll,
                  claim_wait_s=args.claim_wait, echo=print if sys.stdout else None)
    return agent.work()


def _cli_status(args) -> int:
    spec = _load(args.folder)
    if spec is None:
        return 2
    runs, claims = observe(args.folder), read_claims(args.folder)
    if args.write:
        for p in write_status(args.folder, spec, runs, claims):
            print(f"wrote {p}")
    if args.json:
        plans = plan(spec, runs, claims)
        print(json.dumps({**summarize(spec, plans), "repeat_flags": repeat_flags(spec, plans, args.folder)}, indent=1, default=str))
    elif not args.write:
        print("\n".join(status_lines(spec, runs, claims, folder=args.folder)))
    return 0

def _control(args, fn) -> int:
    from ..md import supervisor as SV

    machine = args.machine or SV.machine_name()
    try:
        out = fn(machine)
    except CampaignError as exc:
        print(f"campaign: {exc}", file=sys.stderr)
        return 2
    for line in [out] if isinstance(out, str) else out:
        print(line)
    return 0


def _cli_pause(args) -> int:
    return _control(args, lambda m: pause_machine(args.folder, m))


def _cli_stop(args) -> int:
    return _control(args, lambda m: stop_after_run(args.folder, m))


def _cli_resume(args) -> int:
    return _control(args, lambda m: resume_machine(args.folder, m, start=not args.no_start))
