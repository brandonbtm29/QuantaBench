"""Pre-flight checks for MD setups (SIM-3; design: docs/SIMULATE_DESIGN.md §15.2).

A pre-flight check catches one of the usual reasons an MD setup fails or gives wrong numbers, before the run spends
hours on it (or, for the after-the-fact ones, as soon as the outputs show it). Each check gives one or more
``Finding``\\ s::

    Finding(id, severity, message, fix, title, when, values)

``severity`` is ``error`` (the run is refused: the writers refuse to write the folder, ``md run`` refuses to start
it, the GUI's Run MD folder... cannot run it), ``warning`` (shown; the CLI goes on, the GUI asks before it runs),
``note`` (worth knowing, never in the way) or ``ok`` (the check ran and passed: the folder records what was checked).
An error can be overridden by an expert: ``md liquid-slab --force``, ``md smd --force``, ``md run --ignore-preflight``;
the finding is then stored with ``overridden: true``.

Where they run:

* **the writers** (``md.liquid.write_liquid_slab``, ``md.lammps.write_smd_setup``): ``check_liquid`` / ``check_smd``
  before anything is written, again after packing, and the findings go into ``run.json``
  (``parameterization.checks``) so a result carries what was checked;
* **the supervisor** (``md run``): ``check_folder`` before the first segment of a run (with the engine found, so the
  LAMMPS build's packages are checked against the inputs' styles), the after-the-fact checks of a part when it ends
  (``after_part``: the bulk density's drift and equilibration), and, for a LAMMPS slab, the k-space meshes LAMMPS
  printed in the log (``kspace_log``) as soon as the production run has set up; these go into ``progress.json``'s
  alerts and ``run.json`` and never stop a run;
* ``quantabench-cli md check DIR`` (every check, including the after-the-fact ones on whatever outputs exist, and
  ``md surface-tension``'s results when it has run) and the GUI's Simulate > Run MD folder... (a dialog before the
  job is submitted).

The checks (``id``: what it looks at; severity):

``forcefield-coverage``  every atom type has Lennard-Jones parameters and every bonded term has parameters (error)
``guessed-parameters``   parameters a backend transferred by analogy, marked guessed (parmchk2's ATTN) or matched by a
                         fully generic SMIRKS (warning); a composed OPLS-AA/PF recipe or an automatic force-field
                         switch (note)
``comparison-set``       LigParGen's values (``--ff ligpargen-cm1a-lbcc``) or the mix made here from them (``-wjlj``): a
                         comparison set, not validated for fluorinated liquids (warning)
``stereo``               stereo the SMILES leaves open (STEREO-1): isomers that are different liquids (warning; an
                         error with ``stereo`` "error"), only mirror images (note). The isomer built is named
``net-charge``           each molecule's charges sum to its formal charge within 1e-4 e; a liquid is neutral; the
                         rigid pull's cell has an integral charge (error), a charged cell (warning)
``charge-symmetry``      symmetry-equivalent atoms (same element and environment) within 0.01 e (warning)
``cutoff-box``           rc below half the smallest periodic width of the bulk box, and the slab's lateral edge over
                         2 rc + 1 Å (error for a liquid, warning for the rigid pull); rc + the neighbour skin, the box
                         the barostat may reach, a molecule longer than half the box (warning)
``overlap``              the closest intermolecular contact after packing: below 0.8 Å (error), below 0.75 x the
                         packing tolerance (warning); the rigid pull's adsorbate-surface gap
``kspace``               MD-LR's ``check_settings`` (warnings); the slab correction of a charged ``p p f`` cell (error)
``timestep``             the fastest free bond's period over the time step: fewer than 7 steps (2 fs with free X-H
                         bonds; error), fewer than 9 (warning), fewer than 10 (a note: O-H at 1 fs is 9.0;
                         Brandon, 2026-12-02)
``mts``                  OpenMM's opt-in multiple time stepping (MTS-1): the slow forces' step against the fastest free
                         bond's period: half of it or more (error), over a quarter (warning); MTS with LAMMPS (error)
``slab-geometry``        vacuum at least max(3 rc, 40 Å) per side, the slab at least 50 Å thick, the lateral edge at
                         least 40 Å (warnings)
``thermostat``           Nosé-Hoover Tdamp ~100 and Pdamp ~1000 steps (LAMMPS' advice), OpenMM's friction and
                         barostat interval (warnings); a barostat on a liquid-vapour slab (error); weak coupling
                         (Berendsen, rescale) (warning)
``combining-rules``      one mixing rule and one 1-4 scaling for the system (error)
``units``                every LAMMPS input in ``real`` units (error)
``cutoff-tail``          a cutoff run has LAMMPS' homogeneous tail in the bulk (warning if not) and none in the slab
                         (error); full long-range dispersion has no LAMMPS GPU style (note)
``disk-space``           the outputs the run will write against the free space (error if they do not fit, warning
                         above half of it)
``engine``               the LAMMPS packages the inputs' styles need against the build's (warning; the supervisor)
``bulk-equilibration``   after the bulk part: the NPT density's halves within their errors, and the equilibrated start
                         found by Chodera's method (2016) in the first half (warnings)
``kspace-log``           a LAMMPS slab's Coulomb and dispersion meshes as LAMMPS printed them, against MD-LR's rules
                         (h·G <= 0.47 Coulomb, <= 0.6 dispersion): error when coarser (pilot A: 2 x 2 x 8)
``analysis``             after ``md surface-tension``: its failed checks, and whether σ's blocking curve levelled off
                         (warnings)

Light: the setup checks need only the JSON written next to the inputs (numpy for the after-the-fact ones).
"""

from __future__ import annotations

import contextlib
import json
import math
import re
import shutil
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from types import SimpleNamespace

from . import sim

SEVERITIES = ("error", "warning", "note", "ok")
#: when a finding is made
PHASES = ("before", "engine", "bulk", "slab", "analysis")
TITLES = {
    "forcefield-coverage": "Force-field coverage",
    "guessed-parameters": "Missing or guessed parameters",
    "comparison-set": "Force field for comparison",
    "net-charge": "Charges and net charge",
    "charge-symmetry": "Symmetry-equivalent charges",
    "cutoff-box": "Cutoff against half the box",
    "overlap": "Overlaps after packing",
    "kspace": "k-space accuracy and mesh",
    "timestep": "Time step against bond vibrations",
    "mts": "Multiple time stepping",
    "stereo": "Stereoisomer",
    "slab-geometry": "Vacuum and slab thickness",
    "thermostat": "Thermostat and barostat",
    "combining-rules": "Combining rule and 1-4 scaling",
    "units": "Units",
    "cutoff-tail": "Cutoff and its tail correction",
    "disk-space": "Disk space for the outputs",
    "engine": "Engine review",
    "bulk-equilibration": "Equilibration and drift (bulk)",
    "kspace-log": "k-space meshes LAMMPS used",
    "analysis": "Error bars and the σ analysis",
}

# thresholds (each with its reason in the module docstring and the finding's text)
CHARGE_TOL = 1.0e-4                 # e, a molecule's charges against its formal charge
CELL_CHARGE_TOL = 0.01              # e, the rigid pull's cell: an integral charge
SYMMETRY_TOL = 0.01                 # e, symmetry-equivalent atoms
OVERLAP_ERROR_A = 0.8               # Å: md.liquid refuses below this too
OVERLAP_WARN_FACTOR = 0.75          # x the packing tolerance (Packmol meets its 2 Å only approximately: 1.97-2.06 Å)
NEIGHBOR_SKIN_A = 2.0               # Å, the inputs' "neighbor 2.0 bin"
NPT_DENSITY_LIMIT = 1.25            # the blow-up guard's default upper density band (the box may shrink that far)
STEPS_PER_PERIOD_ERROR = 7.0        # 2 fs with free C-H bonds is 5.7 steps per period, O-H 4.5
STEPS_PER_PERIOD_WARN = 10.0        # ~10 steps per period of the fastest vibration
STEPS_PER_PERIOD_NOTE = 9.0         # 9-10 steps: a note (an alcohol's O-H at 1 fs is 9.0; Brandon, 2026-12-02)
MTS_OUTER_FRACTION = 0.25           # MTS-1: the slow forces' step at most this fraction of the fastest bond's period
                                    # (half a period resonates; C-F's 30.8 fs: 4 and 8 fs were measured, 2026-12-06)
VACUUM_MIN_A = 40.0
VACUUM_RC_FACTOR = 3.0
INTERFACE_WIDTH_A = 10.0            # a typical upper bound of a liquid's 10-90 interface width well below Tc
PLATEAU_A = 30.0                    # Å of bulk-like plateau between the two interfaces
LATERAL_MIN_A = 40.0                # the pilots' 40 x 40 Å: smaller edges shift σ (capillary waves, finite size)
TDAMP_STEPS = (20.0, 1000.0)        # LAMMPS' advice ~100 steps, a factor 5 below and 10 above
PDAMP_STEPS = (200.0, 10000.0)      # ~1000 steps
FRICTION_PER_PS = (0.1, 10.0)       # OpenMM Langevin
BAROSTAT_EVERY = (5, 500)           # OpenMM Monte Carlo barostat, steps between moves
DISK_WARN_FRACTION = 0.5
COUL_HG_TOL = 1.05                  # the log check: 5 % over MD-LR-2's h·G <= 0.47 (rounding of G in the log)
DRIFT_REL_MIN = 0.002               # a bulk density drift must also be 0.2 % to count
AKMA_FS = 48.88821291               # √(g/mol · Å² / (kcal/mol)) in fs: LAMMPS real units' time conversion
#: a parameter source that says it is not the force field's own value for this group
GUESS_RE = re.compile(r"TRANSFER:|\banalog(?:y|ue|ous)?\b|\bgeneric\b|\bguess(?:ed)?\b|\bplaceholder\b|\bATTN\b", re.I)
PARMCHK_RE = re.compile(r"parmchk2 marked (\d+) parameter")
#: LAMMPS packages of the styles the inputs use (only the sure ones; an unknown style is not reported)
STYLE_PACKAGES = (
    (re.compile(r"^\s*kspace_style\s+(pppm|ewald)", re.M), "KSPACE"),
    (re.compile(r"^\s*pair_style\s+\S*coul/long", re.M), "KSPACE"),
    (re.compile(r"^\s*pair_style\s+lj/long", re.M), "KSPACE"),
    (re.compile(r"^\s*atom_style\s+full", re.M), "MOLECULE"),
    (re.compile(r"^\s*(bond|angle)_style\s+harmonic", re.M), "MOLECULE"),
    (re.compile(r"^\s*dihedral_style\s+opls", re.M), "MOLECULE"),
    (re.compile(r"^\s*improper_style\s+cvff", re.M), "MOLECULE"),
    (re.compile(r"^\s*dihedral_style\s+fourier", re.M), "EXTRA-MOLECULE"),
    (re.compile(r"^\s*fix\s+\S+\s+\S+\s+rigid/small", re.M), "RIGID"),
    (re.compile(r"^\s*(?:fix\s+\S+\s+\S+\s+accelerate/cos|compute\s+\S+\s+\S+\s+viscosity/cos)", re.M), "MISC"),
    (re.compile(r"^\s*package\s+gpu", re.M), "GPU"),
)


@dataclass
class Finding:
    """One result of a pre-flight check."""

    id: str                             # the check (TITLES)
    severity: str                       # error | warning | note | ok
    message: str
    fix: str = ""
    title: str = ""
    when: str = "before"                # PHASES
    values: dict = field(default_factory=dict)
    overridden: bool = False            # an error run past (--force, --ignore-preflight)

    def __post_init__(self) -> None:
        if self.severity not in SEVERITIES:
            raise ValueError(f"severity {self.severity!r}: {', '.join(SEVERITIES)}")
        self.title = self.title or TITLES.get(self.id, self.id)

    @property
    def blocking(self) -> bool:
        return self.severity == "error" and not self.overridden

    def to_dict(self) -> dict:
        """As ``run.json`` stores it; ``check`` and ``ok`` as the records written before SIM-3 had them."""
        d = asdict(self)
        d.update(check=self.title, ok=self.severity in ("ok", "note"))
        return d

    @classmethod
    def from_dict(cls, d: Mapping) -> Finding:
        names = {f.name for f in fields(cls)}
        kw = {k: v for k, v in d.items() if k in names}
        kw.setdefault("id", str(d.get("check", "?")))
        kw.setdefault("severity", "ok" if d.get("ok", True) else "warning")
        kw.setdefault("message", str(d.get("detail", d.get("check", ""))))
        if kw["severity"] not in SEVERITIES:
            kw["severity"] = "note"
        return cls(**kw)


class PreflightError(ValueError):
    """A setup with pre-flight errors (``findings``); its text lists them and how to go past them."""

    def __init__(self, findings: Sequence[Finding], how: str = "--force writes it anyway"):
        self.findings = list(findings)
        errs = [f for f in self.findings if f.blocking]
        lines = [f"pre-flight check: {_count(len(errs), 'error')}"]
        lines += [f"  {f.title}: {f.message}" + (f" Fix: {f.fix}" if f.fix else "") for f in errs]
        if how:
            lines.append(f"  ({how})")
        super().__init__("\n".join(lines))


# ------------------------------------------------------------------------------------------- results
def _count(n: int, word: str) -> str:
    return f"{n} {word}{'' if n == 1 else 's'}"


def errors(findings: Iterable[Finding]) -> list[Finding]:
    """The findings that block (errors not overridden)."""
    return [f for f in findings if f.blocking]


def warnings(findings: Iterable[Finding]) -> list[Finding]:
    return [f for f in findings if f.severity == "warning"]


def summary(findings: Sequence[Finding]) -> str:
    """'1 error, 2 warnings, 1 note, 12 passed' (an overridden error counts as an error, marked)."""
    n = {s: sum(1 for f in findings if f.severity == s) for s in SEVERITIES}
    over = sum(1 for f in findings if f.overridden)
    parts = [_count(n["error"], "error") + (f" ({over} overridden)" if over else ""), _count(n["warning"], "warning")]
    if n["note"]:
        parts.append(_count(n["note"], "note"))
    parts.append(f"{n['ok']} passed")
    return ", ".join(parts)


def format_findings(findings: Sequence[Finding], *, passed: bool = False, indent: str = "  ",
                    skip: Sequence[str] = ()) -> list[str]:
    """Lines for a terminal: the summary, then errors, warnings and notes (and the passed checks with ``passed``)."""
    order = {s: i for i, s in enumerate(SEVERITIES)}
    out = [f"Pre-flight checks: {summary(findings)}"]
    for f in sorted(findings, key=lambda f: order[f.severity]):
        if f.id in skip or (f.severity == "ok" and not passed):
            continue
        tag = {"error": "ERROR", "warning": "warning", "note": "note", "ok": "ok"}[f.severity]
        if f.overridden:
            tag += " (overridden)"
        line = f"{indent}{tag}: {f.title}: {f.message}"
        if f.fix and f.severity in ("error", "warning"):
            line += f" Fix: {f.fix}"
        out.append(line)
    return out


def alert_lines(findings: Iterable[Finding]) -> list[str]:
    """Errors and warnings as ``progress.json`` alerts ("pre-flight: ...")."""
    return [f"pre-flight {f.severity}: {f.title}: {f.message}" for f in findings if f.severity in ("error", "warning")]


def store(run: sim.Run, findings: Sequence[Finding], *, overridden: bool = False) -> sim.Run:
    """Put ``findings`` into ``run.parameterization.checks``: they replace the earlier findings of their phases (and
    the plain checks written before SIM-3, for the "before" phase). ``overridden``: mark their errors run past."""
    if overridden:
        for f in findings:
            if f.severity == "error":
                f.overridden = True
    phases = {f.when for f in findings}
    keep = []
    for c in run.parameterization.checks or []:
        when = c.get("when") if isinstance(c, Mapping) else None
        if when is None and "before" in phases:
            continue                        # the writers' plain checks before SIM-3: superseded
        if when in phases:
            continue
        keep.append(c)
    run.parameterization.checks = keep + [f.to_dict() for f in findings]
    return run


def stored(run: sim.Run) -> list[Finding]:
    """The findings stored in ``run.json`` (the checks written before SIM-3 come back as ok / warning findings)."""
    out = []
    for c in run.parameterization.checks or []:
        if isinstance(c, Mapping) and "severity" in c:
            with contextlib.suppress(TypeError, ValueError):
                out.append(Finding.from_dict(c))
    return out


def refuse(findings: Sequence[Finding], force: bool = False, how: str = "--force writes it anyway") -> None:
    """Raise ``PreflightError`` when ``findings`` have errors, unless ``force`` (they are then marked overridden)."""
    errs = [f for f in findings if f.severity == "error"]
    if not errs:
        return
    if force:
        for f in errs:
            f.overridden = True
        return
    raise PreflightError(findings, how)


# ------------------------------------------------------------------------------------------- the setup
@dataclass
class _Ctx:
    template: str                       # "liquid-slab" | "smd" | ...
    engine: str
    system: sim.System
    par: sim.Parameterization
    protocol: sim.Protocol
    molecules: list[tuple[dict, int]]   # (TypedMolecule.to_dict(), count)
    config: dict
    setup: dict
    inputs: dict[str, str]
    folder: Path | None
    disk_free: int | None = None

    @property
    def cfg(self) -> SimpleNamespace:
        return SimpleNamespace(**self.config)

    def c(self, key: str, default=None):
        v = self.config.get(key)
        return default if v is None else v

    @property
    def liquid(self) -> bool:
        return self.template == "liquid-slab" or self.system.kind in ("liquid-slab", "bulk")

    @property
    def cutoff(self) -> float | None:
        rc = self.config.get("cutoff")
        if rc is None:
            disp = str(self.config.get("dispersion") or self.protocol.dispersion or "")
            m = re.fullmatch(r"cutoff(\d+(?:\.\d+)?)", disp.strip().lower())
            rc = float(m.group(1)) if m else (12.0 if disp else None)
        if rc is None:
            rc = (self.par.physics.get("vdw") or {}).get("cutoff_A")
        return float(rc) if rc is not None else None

    @property
    def target_box(self) -> list[float] | None:
        b = self.setup.get("box_target_A") or (self.system.box or {}).get("target_A")
        return [float(x) for x in b] if b and len(b) == 3 else None

    def timestep(self) -> float:
        """The largest time step of the stages that run (fs)."""
        dts = [float(s.timestep_fs) for p in self.protocol.parts for s in p.stages if s.steps]
        if dts:
            return max(dts)
        return float(self.config.get("timestep") or 1.0)


def _mol_dict(tm) -> dict:
    return tm if isinstance(tm, Mapping) else tm.to_dict()


def check(system: sim.System, parameterization: sim.Parameterization, protocol: sim.Protocol, *,
          molecules: Sequence = (), config: Mapping | None = None, setup: Mapping | None = None,
          engine: str = "lammps", inputs: Mapping[str, str] | None = None, folder: str | Path | None = None,
          template: str = "", disk_free: int | None = None) -> list[Finding]:
    """The setup checks of an MD run before it starts: ``system``, ``parameterization`` and ``protocol`` as
    ``run.json`` has them (``md.sim``), with what the writer knows besides: ``molecules`` (``TypedMolecule`` or its
    ``to_dict()``, one per component in ``system.components`` order), ``config`` (the writer's config as a dict:
    ``LiquidSlabConfig`` or ``SMDConfig``), ``setup`` (``liquid_setup.json`` / ``smd_setup.json``), ``inputs`` ({file
    name: text} of the LAMMPS inputs), ``folder`` (for the free disk space; need not exist yet). A check that cannot
    run gives a note, never an exception."""
    counts = [int(c.get("count") or 1) for c in (system.components or [])]
    mols = [(_mol_dict(m), counts[i] if i < len(counts) else 1) for i, m in enumerate(molecules)]
    ctx = _Ctx(template or protocol.template or "", engine or "lammps", system, parameterization, protocol, mols,
               dict(config or {}), dict(setup or {}), dict(inputs or {}), Path(folder) if folder else None, disk_free)
    out: list[Finding] = []
    for fid, name in SETUP_CHECKS:
        try:
            out += globals()[name](ctx)
        except Exception as exc:  # noqa: BLE001 - a check that breaks never blocks a run
            out.append(Finding(fid, "note", f"this check could not run ({type(exc).__name__}: {exc})"))
    return out


#: the setup checks ``check`` runs, in order: (finding id, function)
SETUP_CHECKS = (("forcefield-coverage", "_coverage"), ("guessed-parameters", "_guessed"),
                ("comparison-set", "_comparison_set"), ("stereo", "_stereo"), ("net-charge", "_net_charge"),
                ("charge-symmetry", "_charge_symmetry"), ("cutoff-box", "_cutoff_box"), ("overlap", "_overlap"),
                ("kspace", "_kspace"), ("timestep", "_timestep"), ("mts", "_mts"), ("slab-geometry", "_slab_geometry"),
                ("thermostat", "_thermostat"), ("combining-rules", "_combining"), ("units", "_units"),
                ("cutoff-tail", "_cutoff_tail"), ("disk-space", "_disk_space"))


def check_liquid(tm, cfg, meta: Mapping, *, inputs: Mapping[str, str] | None = None, run: sim.Run | None = None,
                 folder: str | Path | None = None, disk_free: int | None = None) -> list[Finding]:
    """``check`` for a liquid slab (``md.liquid``) or a bulk liquid (``md.bulk``, which passes its ``run``): ``tm`` a ``TypedMolecule`` (or its dict), ``cfg`` a resolved
    ``LiquidSlabConfig`` (or its dict), ``meta`` what ``liquid_setup.json`` holds so far (at least ``n_molecules``
    and ``box_target_A``)."""
    from . import liquid as L

    config = cfg if isinstance(cfg, Mapping) else asdict(cfg)
    if run is None:
        conf = L.LiquidSlabConfig(**{k: v for k, v in config.items()
                                     if k in {f.name for f in fields(L.LiquidSlabConfig)}})
        tmo = tm if not isinstance(tm, Mapping) else _typed(tm)
        run = L.run_record(tmo, conf, meta)
    return check(run.system, run.parameterization, run.protocol, molecules=[tm], config=config, setup=meta,
                 engine=run.engine, inputs=inputs, folder=folder, template=run.template or "liquid-slab",
                 disk_free=disk_free)


def check_smd(run: sim.Run, config: Mapping, setup: Mapping, *, inputs: Mapping[str, str] | None = None,
              folder: str | Path | None = None, disk_free: int | None = None) -> list[Finding]:
    """``check`` for a rigid steered pull (``md.lammps``): its run record, ``SMDConfig`` as a dict, and what
    ``smd_setup.json`` holds."""
    return check(run.system, run.parameterization, run.protocol, config=config, setup=setup, engine="lammps",
                 inputs=inputs, folder=folder, template="smd", disk_free=disk_free)


def _typed(d: Mapping):
    from .forcefield import TypedMolecule

    return TypedMolecule.from_dict(dict(d))


# ------------------------------------------------------------------------------------------- the folder
def _read(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def folder_inputs(folder: str | Path, run: sim.Run | None = None) -> dict[str, str]:
    """{name: text} of a folder's LAMMPS inputs (in.bulk, in.slab, in.gas, in.smd and the parts' inputs)."""
    folder = Path(folder)
    names = ["in.bulk", "in.slab", "in.gas", "in.smd"]
    if run is not None:
        names += [p.input for p in run.protocol.parts if p.input.startswith("in.")]
    out = {}
    for n in dict.fromkeys(names):
        text = _read(folder / n)
        if text:
            out[n] = text
    return out


def check_folder(folder: str | Path, *, run: sim.Run | None = None, engine_info=None, after: bool = True,
                 disk_free: int | None = None) -> list[Finding]:
    """Every check of a run folder (``md check``): the setup checks from its ``run.json`` and setup JSON, the engine
    review with ``engine_info`` (``md.bench.LammpsInfo``), and with ``after`` the after-the-fact checks of whatever
    outputs exist (the bulk density, a LAMMPS slab's log, ``surface_tension.json``)."""
    from . import supervisor as SV

    folder = Path(folder)
    if run is None:
        run = SV.load_run(folder, save=False)
    inputs = folder_inputs(folder, run)
    liquid = sim.read_json(folder / "liquid_setup.json")
    smd = sim.read_json(folder / "smd_setup.json")
    if liquid is not None:
        mol = liquid.get("molecule")
        out = check(run.system, run.parameterization, run.protocol, molecules=[mol] if mol else [],
                    config=liquid.get("config") or {}, setup=liquid, engine=run.engine, inputs=inputs, folder=folder,
                    template=run.template or "liquid-slab", disk_free=disk_free)
    elif smd is not None:
        out = check_smd(run, smd.get("config") or {}, smd, inputs=inputs, folder=folder, disk_free=disk_free)
    else:
        out = check(run.system, run.parameterization, run.protocol, engine=run.engine, inputs=inputs, folder=folder,
                    disk_free=disk_free)
    if engine_info is not None and run.engine != "openmm":
        out += check_engine(run, engine_info, inputs)
    if after:
        for part in run.protocol.parts:
            out += after_part(folder, run, part)
        out += check_analysis(folder)
    return out


# ------------------------------------------------------------------------------------------- the checks
def _molname(m: Mapping) -> str:
    return str(m.get("name") or m.get("smiles") or "the molecule")


def _coverage(ctx: _Ctx) -> list[Finding]:
    fid = "forcefield-coverage"
    if not ctx.molecules:
        types = (ctx.par.physics or {}).get("types") or [
            {"type": k, **v} for k, v in (ctx.setup.get("types") or {}).items()]
        if not types:
            return []
        bad = [str(t.get("type") or t.get("element")) for t in types
               if not _finite_nonneg(t.get("epsilon_kcal_mol", t.get("epsilon")))
               or not _finite_nonneg(t.get("sigma_A", t.get("sigma")))]
        if bad:
            return [Finding(fid, "error", f"no usable Lennard-Jones parameters for type(s) {', '.join(bad)}",
                            "give ε and σ for every type (params=...)")]
        return [Finding(fid, "ok", f"{len(types)} atom types, each with Lennard-Jones parameters (rigid bodies: no "
                        "bonded terms)", values={"types": len(types)})]
    out = []
    for m, _n in ctx.molecules:
        name = _molname(m)
        lj = m.get("lj_types") or {}
        types = list(dict.fromkeys(m.get("atom_types") or []))
        missing = [t for t in types if t not in lj]
        badlj = [t for t in types if t in lj and not (_finite_nonneg(lj[t].get("epsilon"))
                                                      and _finite_nonneg(lj[t].get("sigma")))]
        terms = {}
        for kind, key, k in (("bond", "bond_types", 2), ("angle", "angle_types", 3), ("dihedral", "dihedral_types", 4),
                             ("improper", "improper_types", 4)):
            defined = m.get(key) or {}
            lst = m.get(kind + "s") or []
            no = sorted({str(t[k]) for t in lst if str(t[k]) not in defined})
            if lst and not (m.get("styles") or {}).get(kind):
                no.append(f"(no {kind} style)")
            terms[kind] = (len(lst), no)
        problems = []
        if missing:
            problems.append(f"atom type(s) without Lennard-Jones parameters: {', '.join(missing)}")
        if badlj:
            problems.append(f"atom type(s) with a negative or missing ε or σ: {', '.join(badlj)}")
        for kind, (_n_terms, no) in terms.items():
            if no:
                problems.append(f"{kind}s without parameters: {', '.join(no[:6])}" + (" ..." if len(no) > 6 else ""))
        if problems:
            out.append(Finding(fid, "error", f"{name} ({m.get('forcefield', '?')}): " + "; ".join(problems),
                               "type the molecule with a force field that covers every group "
                               "(md liquid-slab --list-ff; docs/FORCEFIELDS.md)",
                               values={"molecule": name, "missing_types": missing}))
        else:
            counts = ", ".join(f"{n} {k}s" for k, (n, _no) in terms.items() if n)
            out.append(Finding(fid, "ok", f"{name}: {m.get('forcefield', '?')} types every atom ({len(types)} "
                               f"types) and has parameters for every term ({counts or 'no bonded terms'})",
                               values={"molecule": name, "types": len(types)}))
    return out


def _finite_nonneg(x) -> bool:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return False
    return math.isfinite(v) and v >= 0.0


def _generic_smirks(source: str) -> bool:
    m = re.search(r"\(([^()]*\[[^()]*:\d\][^()]*)\)\s*$", source)
    if not m:
        return False
    atoms = re.findall(r"\[([^\]]*?):\d+\]", m.group(1))
    return bool(atoms) and all(a.strip() in ("*", "#*") for a in atoms)


def _stereo(ctx: _Ctx) -> list[Finding]:
    """STEREO-1: a molecule whose SMILES leaves a stereocentre, a double bond or a ring's cis/trans open. One isomer
    was built (``forcefield.choose_stereoisomer``: the same for every seed); the finding names the open centres and
    the isomer. Different liquids: a warning. Only mirror images: a note. ``stereo`` "error" in the config refuses
    either."""
    from .forcefield import stereo_text

    fid = "stereo"
    out = []
    for m, _n in ctx.molecules:
        st = m.get("stereo") or {}
        if not st.get("open"):
            continue
        distinct = int(st.get("distinct") or 1) > 1
        sev = "error" if str(ctx.c("stereo", "warn")) == "error" else "warning" if distinct else "note"
        fix = (f"write the stereo in the SMILES, e.g. the isomer built: {st.get('built_smiles', '')}"
               + ("" if sev != "error" else "; or build with --stereo warn"))
        out.append(Finding(fid, sev, f"{_molname(m)}: {stereo_text(st)}", fix,
                           values={"molecule": _molname(m), "open": [f.get("label") for f in st["open"]],
                                   "built_smiles": st.get("built_smiles", ""), "isomers": st.get("isomers"),
                                   "distinct": st.get("distinct")}))
    return out


def _guessed(ctx: _Ctx) -> list[Finding]:
    fid = "guessed-parameters"
    out = []
    for m, _n in ctx.molecules:
        name = _molname(m)
        hits = []
        for kind, key in (("LJ type", "lj_types"), ("bond", "bond_types"), ("angle", "angle_types"),
                          ("dihedral", "dihedral_types"), ("improper", "improper_types")):
            for label, t in (m.get(key) or {}).items():
                src = str((t or {}).get("source", ""))
                if GUESS_RE.search(src) or _generic_smirks(src):
                    why = src.split("TRANSFER:", 1)[1].strip() if "TRANSFER:" in src else src
                    hits.append(f"{kind} {label.split(':')[0]} ({why[:200]})")
        for n in m.get("notes") or []:
            pm = PARMCHK_RE.search(str(n))
            if pm:
                hits.append(str(n)[:300])
        if hits:
            out.append(Finding(fid, "warning", f"{name} ({m.get('forcefield', '?')}): {_count(len(hits), 'parameter')} "
                               "not the force field's own value for this group: " + "; ".join(hits[:5])
                               + (" ..." if len(hits) > 5 else ""),
                               "check the transferred terms against data (a benchmark of the liquid's density and "
                               "ΔHvap), or type the group with a route that has it (docs/FORCEFIELDS.md)",
                               values={"molecule": name, "guessed": hits}))
        tier = str(m.get("tier") or "")
        if tier == "composed":
            out.append(Finding(fid, "note", f"{name}: OPLS-AA/PF composed this molecule from published groups that no "
                               f"paper combined ({m.get('recipe', '')}); every term has a source, the combination "
                               "is not validated", values={"molecule": name, "tier": tier}))
        if m.get("forcefield") == "oplsaa-any" and tier and tier != "all published":     # FF-PIPE's grade
            out.append(Finding(fid, "warning", f"{name}: parameter grade {tier.upper()} ({m.get('recipe', '')}): this is not a "
                               "validated force field",
                               "read the parameters with their sources (quantabench-cli ff report FOLDER, or the Force fields workspace), "
                               "fit the listed torsions, and check the liquid's "
                               "density and heat of vaporization against measured values before trusting other results",
                               values={"molecule": name, "grade": tier}))
        choice = m.get("ff_choice") or {}
        if choice.get("automatic"):
            out.append(Finding(fid, "note", f"{name}: force field {choice.get('used')} instead of the default "
                               f"{choice.get('default')}: {choice.get('reason', '')}", values={"molecule": name}))
        if m.get("overrides"):
            out.append(Finding(fid, "note", f"{name}: overridden parameters: "
                               + ", ".join(f"{k} ({v.get('source', '')})" for k, v in m["overrides"].items()),
                               values={"molecule": name}))
        if not hits:
            out.append(Finding(fid, "ok", f"{name}: no parameter marked transferred, generic or guessed "
                               f"({m.get('forcefield', '?')}" + (f", {tier}" if tier else "") + ")",
                               values={"molecule": name}))
    return out


def _comparison_set(ctx: _Ctx) -> list[Finding]:
    """LigParGen's values are there for comparison, whatever the molecule (``md.ligpargen.comparison_note``)."""
    from .ligpargen import comparison_note

    out = []
    for m, _n in ctx.molecules:
        if not (note := comparison_note(m)):
            continue
        fix = (f"compare this run's density{' and heat of vaporization' if ctx.setup.get('gas') else ''} with measured values before "
               "using these parameters for anything else" if ctx.template == "bulk-liquid" else
               f"run the liquid's density and heat of vaporization first (quantabench-cli md bulk-liquid --ff {m.get('forcefield', '')}) "
               "and compare them with measured values")
        out.append(Finding("comparison-set", "warning", f"{_molname(m)}: {note}", fix,
                           values={"molecule": _molname(m), "ligpargen": m["options"]["ligpargen"].get("version", "")}))
    return out


def _net_charge(ctx: _Ctx) -> list[Finding]:
    fid = "net-charge"
    out = []
    if ctx.molecules:
        total = 0.0
        bad = []
        for m, n in ctx.molecules:
            q = sum(float(x) for x in m.get("charges") or [])
            formal = int(m.get("formal_charge") or 0)
            total += q * n
            if abs(q - formal) > CHARGE_TOL:
                bad.append(f"{_molname(m)}: charges sum to {q:+.5f} e, its formal charge is {formal:+d}")
        if bad:
            out.append(Finding(fid, "error", "; ".join(bad),
                               "charges from one method for the whole molecule, summing to its formal charge"))
        if ctx.liquid and abs(total) > CHARGE_TOL:
            out.append(Finding(fid, "error", f"the liquid's net charge is {total:+.4f} e: a pure liquid of charged "
                               "molecules has no counter-ions (PPPM would add a uniform background)",
                               "neutral molecules, or a solution with counter-ions (SIM-2's solvation box)",
                               values={"net_charge": total}))
        if not out:
            out.append(Finding(fid, "ok", "every molecule's charges sum to its formal charge (within "
                               f"{CHARGE_TOL:g} e); net charge {total:+.4f} e", values={"net_charge": total}))
        return out
    net = ctx.setup.get("net_charge")
    if net is None:
        net = next((c.get("value") for c in ctx.par.checks or [] if isinstance(c, Mapping)
                    and c.get("check") == "net charge"), None)
    if net is None:
        return []
    net = float(net)
    coul = str(((ctx.par.physics or {}).get("coulomb") or {}).get("method", ""))
    if coul.startswith("none"):
        return [Finding(fid, "ok", "no charges (Lennard-Jones only)", values={"net_charge": net})]
    if abs(net - round(net)) > CELL_CHARGE_TOL:
        return [Finding(fid, "error", f"the cell's net charge is {net:+.4f} e, not an integral charge: the partial "
                        "charges do not add up", "charges that sum to the molecules' formal charges",
                        values={"net_charge": net})]
    if round(net) != 0:
        return [Finding(fid, "warning", f"the cell's net charge is {round(net):+d} e: PPPM adds a uniform "
                        "neutralizing background", "add a counter-ion (the Surface builder's ion) for a neutral cell",
                        values={"net_charge": net})]
    return [Finding(fid, "ok", f"the cell is neutral ({net:+.4f} e)", values={"net_charge": net})]


def symmetry_classes(elements: Sequence[str], bonds: Sequence[Sequence]) -> list[int]:
    """A class per atom: atoms with the same element and the same environment to any depth (Weisfeiler-Lehman
    refinement of the bond graph; stereo is not seen, so diastereotopic atoms share a class)."""
    n = len(elements)
    nb: list[list[int]] = [[] for _ in range(n)]
    for b in bonds:
        i, j = int(b[0]), int(b[1])
        nb[i].append(j)
        nb[j].append(i)
    label = [hash((e, len(nb[i]))) for i, e in enumerate(elements)]
    classes = len(set(label))
    for _ in range(n):
        label = [hash((label[i], tuple(sorted(label[j] for j in nb[i])))) for i in range(n)]
        k = len(set(label))
        if k == classes:
            break
        classes = k
    ids: dict[int, int] = {}
    return [ids.setdefault(x, len(ids)) for x in label]


def _charge_symmetry(ctx: _Ctx) -> list[Finding]:
    fid = "charge-symmetry"
    out = []
    for m, _n in ctx.molecules:
        q = [float(x) for x in m.get("charges") or []]
        el = list(m.get("elements") or [])
        if not q or len(q) != len(el):
            continue
        cls = symmetry_classes(el, m.get("bonds") or [])
        groups: dict[int, list[int]] = {}
        for i, c in enumerate(cls):
            groups.setdefault(c, []).append(i)
        worst = []
        for idx in groups.values():
            if len(idx) > 1:
                spread = max(q[i] for i in idx) - min(q[i] for i in idx)
                if spread > SYMMETRY_TOL:
                    worst.append((spread, idx))
        worst.sort(reverse=True)
        if worst:
            text = "; ".join(f"{el[idx[0]]} atoms {', '.join(str(i) for i in idx[:6])}{' ...' if len(idx) > 6 else ''} "
                             f"differ by {s:.3f} e" for s, idx in worst[:3])
            out.append(Finding(fid, "warning", f"{_molname(m)}: symmetry-equivalent atoms carry different charges "
                               f"({text})", "average the charges of equivalent atoms (AM1-BCC on one conformer can "
                               "break the molecule's symmetry)", values={"molecule": _molname(m),
                                                                         "max_spread_e": worst[0][0]}))
        else:
            out.append(Finding(fid, "ok", f"{_molname(m)}: symmetry-equivalent atoms carry the same charge (within "
                               f"{SYMMETRY_TOL:g} e)", values={"molecule": _molname(m)}))
    return out


def _extent(m: Mapping) -> float:
    pos = m.get("positions") or []
    best = 0.0
    for i in range(len(pos)):
        xi = pos[i]
        for j in range(i + 1, len(pos)):
            d = math.dist(xi, pos[j])
            best = max(best, d)
    return best


def _cutoff_box(ctx: _Ctx) -> list[Finding]:
    fid = "cutoff-box"
    rc = ctx.cutoff
    if rc is None:
        return []
    out = []
    if ctx.liquid:
        box = ctx.target_box
        wider = ("more molecules (--molecules)" if ctx.template == "bulk-liquid" else
                 "a wider box (--width)" if ctx.template == "liquid-transport" else
                 "a thicker slab (--thickness, --molecules) or a wider box")
        lat = float(ctx.c("lateral", (box or [0])[0] or 0.0))
        if box is None:
            return []
        half = 0.5 * min(box)
        vals = {"cutoff_A": rc, "box_A": [round(x, 3) for x in box], "half_width_A": round(half, 3)}
        if rc >= half:
            out.append(Finding(fid, "error", f"the {rc:g} Å cutoff is not below half the bulk box's smallest width "
                               f"({half:.2f} Å of {' x '.join(f'{x:.1f}' for x in box)} Å): a pair would see two "
                               "images of each other (OpenMM refuses such a box)",
                               f"{wider}, or a shorter cutoff", values=vals))
        if ctx.template == "liquid-slab" and lat and lat <= 2.0 * rc + 1.0:
            out.append(Finding(fid, "error", f"the slab's lateral edge {lat:.1f} Å is not over 2 x the cutoff + 1 Å "
                               f"({2 * rc + 1:g} Å)", "--lateral or --size full, or a shorter cutoff", values=vals))
        if not out:
            limit = _npt_limit(ctx)
            low = min(box) * limit ** (-1.0 / 3.0)
            if rc >= 0.5 * low:
                out.append(Finding(fid, "warning", f"under NPT the bulk box may shrink to {low:.1f} Å (a "
                                   f"{limit:g} x denser box, where the blow-up guard stops), and the {rc:g} Å cutoff "
                                   "would then reach half of it", wider,
                                   values={**vals, "npt_min_width_A": round(low, 3)}))
            if rc + NEIGHBOR_SKIN_A >= half:
                out.append(Finding(fid, "warning", f"the cutoff plus the neighbour skin ({rc:g} + {NEIGHBOR_SKIN_A:g} Å) "
                                   f"reaches half the bulk box's smallest width ({half:.2f} Å): LAMMPS' neighbour "
                                   "lists then hold several images of an atom (slower; fine for the physics)",
                                   wider, values=vals))
            for m, _n in ctx.molecules:
                ext = _extent(m)
                if ext >= half:
                    out.append(Finding(fid, "warning", f"{_molname(m)} is {ext:.1f} Å long, over half the bulk box's "
                                       f"smallest width ({half:.2f} Å): a molecule can reach its own periodic image",
                                       "a larger box", values={**vals, "molecule_extent_A": round(ext, 2)}))
        if not out:
            out.append(Finding(fid, "ok", f"the {rc:g} Å cutoff is below half the bulk box's smallest width "
                               f"({half:.2f} Å)" + (f"; lateral edge {lat:.1f} Å > {2 * rc + 1:g} Å" if lat else ""),
                               values=vals))
        return out
    cell = (ctx.system.box or {}).get("cell_A") or ctx.setup.get("box")
    if not cell:
        return []
    lx, ly = (float(hi) - float(lo) for lo, hi in cell[:2])
    half = 0.5 * min(lx, ly)
    vals = {"cutoff_A": rc, "lateral_A": [round(lx, 3), round(ly, 3)], "half_width_A": round(half, 3)}
    if rc >= half:
        return [Finding(fid, "warning", f"the {rc:g} Å cutoff reaches half the surface cell's shorter edge ({half:.2f} "
                        f"Å of {lx:.1f} x {ly:.1f} Å): the adsorbate interacts with its own periodic images (a dense "
                        "monolayer, not one molecule)", "a larger slab (more repeats in x and y)", values=vals)]
    return [Finding(fid, "ok", f"the {rc:g} Å cutoff is below half the surface cell's shorter edge ({half:.2f} Å)",
                    values=vals)]


def _npt_limit(ctx: _Ctx) -> float:
    band = ctx.config.get("guard_bulk_rho_band") if ctx.config.get("guard", True) else None
    try:
        return float(band[1]) if band else NPT_DENSITY_LIMIT
    except (TypeError, ValueError, IndexError):
        return NPT_DENSITY_LIMIT


def _overlap(ctx: _Ctx) -> list[Finding]:
    fid = "overlap"
    if ctx.liquid:
        contact = ctx.setup.get("min_intermolecular_contact_A")
        if contact is None:
            contact = (ctx.system.packing or {}).get("min_contact_A")
        if contact is None:
            return []                                   # not packed yet
        contact = float(contact)
        tol = float(ctx.c("pack_tolerance", 2.0))
        vals = {"min_contact_A": round(contact, 3), "tolerance_A": tol}
        if contact < OVERLAP_ERROR_A:
            return [Finding(fid, "error", f"atoms of different molecules are {contact:.2f} Å apart after packing "
                            f"(below {OVERLAP_ERROR_A:g} Å): the first steps would explode",
                            "pack again with another seed or at a lower density", values=vals)]
        if contact < OVERLAP_WARN_FACTOR * tol:
            return [Finding(fid, "warning", f"the closest intermolecular contact after packing is {contact:.2f} Å, "
                            f"below {OVERLAP_WARN_FACTOR:g} x the {tol:g} Å packing tolerance (the minimization "
                            "usually removes it)", "pack again with another seed or at a lower density", values=vals)]
        return [Finding(fid, "ok", f"closest intermolecular contact {contact:.2f} Å (packing tolerance {tol:g} Å)",
                        values=vals)]
    gap = None
    for n in ctx.setup.get("notes") or []:
        m = re.search(r"closest adsorbate-surface contact ([0-9.]+)", str(n))
        if m:
            gap = float(m.group(1))
    if gap is None:
        return []
    need = float(ctx.c("min_gap", 1.5))
    if gap < need:
        return [Finding(fid, "error", f"the adsorbate is {gap:.2f} Å from the surface (below {need:g} Å): overlapping "
                        "atoms blow up the first steps", "place the molecule higher", values={"gap_A": gap})]
    return [Finding(fid, "ok", f"closest adsorbate-surface contact {gap:.2f} Å (at least {need:g} Å)",
                    values={"gap_A": gap})]


def liquid_lr_settings(config: Mapping) -> dict:
    """``md.long_range.settings`` of a liquid-slab config dict, with the defaults of folders written before MD-LR and
    MD-LR-2 as ``md.liquid.load_folder`` reads them (no ``coul_grid``: LAMMPS' Coulomb mesh)."""
    from . import long_range as LR

    c = dict(config)
    c.setdefault("coul_grid", "accuracy")
    if "disp_grid" not in c:
        c["disp_grid"] = "accuracy"
        c.setdefault("disp_real_accuracy", 1.0e-4)          # LAMMPS Howto_dispersion's values (pilot A)
        c.setdefault("disp_kspace_accuracy", 2.0e-3)
    return LR.settings_of(SimpleNamespace(**{k: v for k, v in c.items() if v is not None}))


def _kspace(ctx: _Ctx) -> list[Finding]:
    fid = "kspace"
    if ctx.liquid and ctx.config:
        from . import long_range as LR

        s = liquid_lr_settings(ctx.config)
        box = ctx.target_box
        slab_box = None
        if box and ctx.template == "liquid-slab":
            slab_box = (box[0], box[1], box[2] + 2.0 * float(ctx.c("vacuum", 0.0)))
        purpose = str(((ctx.setup.get("long_range") or {}).get("recommendation") or {}).get("purpose") or "screen")
        geo = "slab" if ctx.template == "liquid-slab" else "bulk"
        warns = [w for w in LR.check_settings(s, geo, slab_box, None, purpose if purpose in LR.PURPOSES else "screen")
                 if not w.startswith("the lateral box")]          # the cutoff-box check says that
        out = [Finding(fid, "warning", w, "the slab-safe defaults (md.long_range; docs/ENGINES.md)",
                       values={"method": s["method"]}) for w in warns]
        if not out:
            out.append(Finding(fid, "ok", LR.describe(s, slab_box), values={"method": s["method"]}))
        return out
    text = ctx.inputs.get("in.smd", "")
    coul = str(((ctx.par.physics or {}).get("coulomb") or {}).get("method", ""))
    if not text or coul.startswith("none"):
        return []
    if re.search(r"^\s*boundary\s+p\s+p\s+f", text, re.M) and re.search(r"^\s*kspace_style", text, re.M):
        if not re.search(r"^\s*kspace_modify\s+.*\bslab\b", text, re.M):
            return [Finding(fid, "error", "a charged cell with a non-periodic z (boundary p p f) has no slab "
                            "correction: PPPM needs kspace_modify slab", "kspace_modify slab 3.0 (md.lammps writes it)")]
        return [Finding(fid, "ok", "PPPM with the Yeh-Berkowitz slab correction for the p p f cell")]
    return []


def bond_period_fs(k_kcal: float, m1: float, m2: float) -> float:
    """The period (fs) of a harmonic bond E = K (r - r0)² (LAMMPS ``bond_style harmonic``: the spring constant is 2K)
    between masses m1 and m2 (g/mol)."""
    mu = m1 * m2 / (m1 + m2)
    return 2.0 * math.pi * AKMA_FS * math.sqrt(mu / (2.0 * float(k_kcal)))


def _constrained(inputs: Mapping[str, str]) -> bool:
    return any(re.search(r"^\s*fix\s+\S+\s+\S+\s+(shake|rattle)\b", t, re.M) for t in inputs.values())


def _timestep(ctx: _Ctx) -> list[Finding]:
    fid = "timestep"
    dt = ctx.timestep()
    if not ctx.molecules:
        if ctx.template == "smd":
            return [Finding(fid, "ok", f"rigid bodies (no bond vibrations to resolve) at {dt:g} fs",
                            values={"timestep_fs": dt})]
        return []
    constrained = _constrained(ctx.inputs) or bool(ctx.setup.get("rigid"))          # md.water_slab: X-H bonds, OpenMM
    best = _fastest_bond(ctx, constrained)
    if best is None:
        return []
    period, label, has_h, name = best
    steps = period / dt
    vals = {"timestep_fs": dt, "fastest_bond": label, "period_fs": round(period, 2), "steps_per_period": round(steps, 2),
            "constraints": constrained}
    what = f"the fastest free bond ({label} in {name}, period {period:.1f} fs) gets {steps:.1f} steps at {dt:g} fs"
    if int(ctx.c("mts_every", 1) or 1) > 1:
        what += " (the inner step of the slab's multiple time stepping)"
    if steps < STEPS_PER_PERIOD_ERROR:
        return [Finding(fid, "error", what + (": X-H bonds need constraints at this time step" if has_h else ""),
                        "1 fs (the default), or SHAKE on the X-H bonds", values=vals)]
    if steps < STEPS_PER_PERIOD_NOTE:
        return [Finding(fid, "warning", what + f" (fewer than {STEPS_PER_PERIOD_NOTE:g}: energy drift)",
                        "a shorter time step (0.5 fs), or SHAKE on the X-H bonds", values=vals)]
    if steps < STEPS_PER_PERIOD_WARN:
        return [Finding(fid, "note", what + f" ({STEPS_PER_PERIOD_NOTE:g}-{STEPS_PER_PERIOD_WARN:g}: a little "
                        "below the usual 10; watch the energy drift)",
                        "nothing needed; 0.5 fs or SHAKE on the X-H bonds for a long run", values=vals)]
    return [Finding(fid, "ok", what + f" (at least {STEPS_PER_PERIOD_WARN:g})"
                    + ("; X-H bonds constrained" if constrained else ""), values=vals)]


def _mts(ctx: _Ctx) -> list[Finding]:
    """MTS-1 (OpenMM, opt-in): the slow forces' step (``mts_every`` x the time step) against the fastest free bond's
    period. The inner step is the time step, which ``_timestep`` checks. An impulse every half period resonates
    (Tuckerman et al. 1992); below a quarter of it is what the benchmark measured (MTS_OUTER_FRACTION)."""
    fid = "mts"
    k = int(ctx.c("mts_every", 1) or 1)
    if k <= 1 or ctx.template != "liquid-slab":
        return []
    dt = ctx.timestep()
    outer = k * dt
    split = str(ctx.c("mts_split", "nonbonded") or "nonbonded")
    vals: dict = {"mts_every": k, "mts_split": split, "inner_fs": dt, "outer_fs": outer}
    head = (f"multiple time stepping ({split}) in the slab: the slow forces every {outer:g} fs, the rest every "
            f"{dt:g} fs")
    if str(ctx.c("engine", "lammps")) != "openmm":
        return [Finding(fid, "error", head + ", but the engine is LAMMPS (MTS is an OpenMM option)",
                        "md run --engine openmm, or a folder without --mts", values=vals)]
    best = _fastest_bond(ctx, _constrained(ctx.inputs)) if ctx.molecules else None
    if best is None:
        return [Finding(fid, "note", head + " (no bond period to check it against)", values=vals)]
    period, label, _has_h, name = best
    vals.update(fastest_bond=label, period_fs=round(period, 2), outer_over_period=round(outer / period, 3))
    what = head + f"; the fastest free bond ({label} in {name}) has a period of {period:.1f} fs"
    if outer >= 0.5 * period:
        return [Finding(fid, "error", what + ": the slow kicks come every half period or less often (resonance)",
                        f"--mts {2 * dt:g}/{dt:g}", values=vals)]
    if outer > MTS_OUTER_FRACTION * period:
        return [Finding(fid, "warning", what + f": the outer step is over {MTS_OUTER_FRACTION:g} of it, beyond what "
                        "was measured (resonance and energy drift)", f"--mts {2 * dt:g}/{dt:g}", values=vals)]
    return [Finding(fid, "ok", what + f" (outer step at most {MTS_OUTER_FRACTION:g} of it)", values=vals)]


def fastest_free_bond(tm, constrained: bool = False):
    """(period fs, bond label, has H, molecule) of the fastest free harmonic bond of a typed molecule (or its dict),
    or None: what the ``timestep`` and ``mts`` checks compare the steps with (``md.liquid.default_mts`` asks too)."""
    return _fastest_bond(SimpleNamespace(molecules=[(_mol_dict(tm), 1)]), constrained)


def _fastest_bond(ctx: _Ctx, constrained: bool):
    """(period fs, bond label, has H, molecule) of the fastest free harmonic bond, or None."""
    best = None                                       # (period, label, has_h, molecule)
    for m, _n in ctx.molecules:
        lj = m.get("lj_types") or {}
        types = m.get("atom_types") or []
        el = m.get("elements") or []
        btypes = m.get("bond_types") or {}
        seen = set()
        for b in m.get("bonds") or []:
            i, j, label = int(b[0]), int(b[1]), str(b[2])
            has_h = "H" in (el[i] if i < len(el) else "", el[j] if j < len(el) else "")
            if (label, has_h) in seen or (has_h and constrained):
                continue
            seen.add((label, has_h))
            t = btypes.get(label) or {}
            if t.get("style", "harmonic") != "harmonic" or not t.get("coeffs"):
                continue
            if any(float((lj.get(types[a]) or {}).get("mass") or 0.0) == 0.0 for a in (i, j)):
                continue                                        # a massless charge site is placed, not integrated
            try:
                p = bond_period_fs(float(t["coeffs"][0]), float(lj[types[i]]["mass"]), float(lj[types[j]]["mass"]))
            except (KeyError, IndexError, TypeError, ValueError, ZeroDivisionError):
                continue
            if best is None or p < best[0]:
                best = (p, label.split(":")[0], has_h, _molname(m))
    return best


def _slab_geometry(ctx: _Ctx) -> list[Finding]:
    fid = "slab-geometry"
    if ctx.template != "liquid-slab" or not ctx.config:
        return []
    rc = ctx.cutoff or 12.0
    vac = float(ctx.c("vacuum", 0.0))
    box = ctx.target_box
    lat = float(ctx.c("lateral", box[0] if box else 0.0))
    thick = box[2] if box else float(ctx.c("slab_thickness", 0.0))
    need_vac = max(VACUUM_RC_FACTOR * rc, VACUUM_MIN_A)
    need_thick = 2.0 * INTERFACE_WIDTH_A + PLATEAU_A
    vals = {"vacuum_A": vac, "slab_thickness_A": round(thick, 2), "lateral_A": lat}
    out = []
    if vac < need_vac:
        out.append(Finding(fid, "warning", f"{vac:g} Å of vacuum on each side, less than max({VACUUM_RC_FACTOR:g} x the "
                           f"cutoff, {VACUUM_MIN_A:g} Å) = {need_vac:g} Å: the slab can interact with its images "
                           "across the vacuum", f"--vacuum {need_vac:g}", values=vals))
    if thick and thick < need_thick:
        out.append(Finding(fid, "warning", f"the slab is {thick:.1f} Å thick, less than two interfaces "
                           f"(~{INTERFACE_WIDTH_A:g} Å each) and {PLATEAU_A:g} Å of bulk-like plateau ({need_thick:g} Å): "
                           "its centre may never reach the bulk density", "--thickness 100 (the default)", values=vals))
    if lat and lat < LATERAL_MIN_A:
        out.append(Finding(fid, "warning", f"the lateral edge is {lat:.1f} Å, less than the pilots' {LATERAL_MIN_A:g} Å: "
                           "a small interface shifts σ (capillary waves, finite size)", "--size pilot (40 Å) or full",
                           values=vals))
    if not out:
        out.append(Finding(fid, "ok", f"{vac:g} Å of vacuum per side, a {thick:.1f} Å slab, a {lat:.1f} Å lateral edge",
                           values=vals))
    return out


def _thermostat(ctx: _Ctx) -> list[Finding]:
    fid = "thermostat"
    out = []
    for part in ctx.protocol.parts:
        if part.name == "slab" and any(s.kind == "npt" for s in part.stages):
            out.append(Finding(fid, "error", "the liquid-vapour slab has an NPT stage: a barostat closes the vacuum",
                               "NVT for the slab (a liquid-liquid interface takes NPT on z only)"))
    slab_in = ctx.inputs.get("in.slab", "")
    if re.search(r"^\s*fix\s+\S+\s+\S+\s+(npt|nph|press/berendsen)\b", slab_in, re.M):
        out.append(Finding(fid, "error", "in.slab has a barostat (fix npt/nph/press/berendsen): it closes the vacuum",
                           "NVT for the slab"))
    weak = sorted({m.group(1) for t in ctx.inputs.values()
                   for m in re.finditer(r"^\s*fix\s+\S+\s+\S+\s+(temp/berendsen|press/berendsen|temp/rescale)\b", t,
                                        re.M)})
    if weak:
        out.append(Finding(fid, "warning", f"weak-coupling scheme(s) {', '.join(weak)}: they give the wrong fluctuations "
                           "(no canonical ensemble)", "Nosé-Hoover (fix nvt/npt) or Langevin"))
    if ctx.liquid and ctx.config:
        dt = float(ctx.c("timestep", 1.0))
        if ctx.engine == "openmm":
            fr = float(ctx.c("friction", 1.0))
            every = int(ctx.c("barostat_every", 25))
            if not FRICTION_PER_PS[0] <= fr <= FRICTION_PER_PS[1]:
                out.append(Finding(fid, "warning", f"Langevin friction {fr:g}/ps is outside {FRICTION_PER_PS[0]:g}-"
                                   f"{FRICTION_PER_PS[1]:g}/ps: too weak to hold T, or so strong it slows the dynamics",
                                   "1/ps (the default)", values={"friction_per_ps": fr}))
            if not BAROSTAT_EVERY[0] <= every <= BAROSTAT_EVERY[1]:
                out.append(Finding(fid, "warning", f"the Monte Carlo barostat moves every {every} steps (outside "
                                   f"{BAROSTAT_EVERY[0]}-{BAROSTAT_EVERY[1]})", "25 (the default)",
                                   values={"barostat_every": every}))
            if not out:
                out.append(Finding(fid, "ok", f"OpenMM: Langevin {fr:g}/ps, Monte Carlo barostat every {every} steps "
                                   "(isotropic) for the bulk, none for the slab", values={"friction_per_ps": fr}))
        else:
            td, pd = float(ctx.c("tdamp", 100.0)), float(ctx.c("pdamp", 1000.0))
            vals = {"tdamp_steps": td / dt, "pdamp_steps": pd / dt}
            if not TDAMP_STEPS[0] <= td / dt <= TDAMP_STEPS[1]:
                out.append(Finding(fid, "warning", f"Nosé-Hoover Tdamp {td:g} fs is {td / dt:.0f} steps (LAMMPS advises "
                                   "about 100): too small and T fluctuates wildly, too large and it equilibrates slowly",
                                   f"Tdamp {100 * dt:g} fs", values=vals))
            if not PDAMP_STEPS[0] <= pd / dt <= PDAMP_STEPS[1]:
                out.append(Finding(fid, "warning", f"Nosé-Hoover Pdamp {pd:g} fs is {pd / dt:.0f} steps (LAMMPS advises "
                                   "about 1000)", f"Pdamp {1000 * dt:g} fs", values=vals))
            if not out:
                out.append(Finding(fid, "ok", f"Nosé-Hoover: Tdamp {td / dt:.0f} and Pdamp {pd / dt:.0f} steps, an "
                                   "isotropic barostat for the bulk, none for the slab", values=vals))
    elif ctx.template == "smd" and not out:
        out.append(Finding(fid, "ok", "Langevin for the rigid bodies (a deterministic thermostat is not ergodic for a "
                           "few rigid bodies), no barostat"))
    return out


def _combining(ctx: _Ctx) -> list[Finding]:
    fid = "combining-rules"
    if ctx.molecules:
        mix = {str(m.get("mixing") or "?") for m, _n in ctx.molecules}
        lj = {tuple(round(float(x), 6) for x in m.get("special_lj") or ()) for m, _n in ctx.molecules}
        coul = {tuple(round(float(x), 6) for x in m.get("special_coul") or ()) for m, _n in ctx.molecules}
        out = []
        if len(mix) > 1:
            out.append(Finding(fid, "error", f"the molecules mix Lennard-Jones by different rules ({', '.join(sorted(mix))}):"
                               " LAMMPS mixes every unlisted pair by one rule", "one rule, or explicit cross terms"))
        if len(lj) > 1 or len(coul) > 1:
            out.append(Finding(fid, "error", "the molecules scale 1-4 pairs differently: LAMMPS sets special_bonds once "
                               "for the system", "molecules from force fields with the same 1-4 scaling"))
        if not out:
            m = ctx.molecules[0][0]
            sl, sc = list(m.get("special_lj") or [0, 0, 0]), list(m.get("special_coul") or [0, 0, 0])
            out.append(Finding(fid, "ok", f"{next(iter(mix))} mixing, 1-4 scaling LJ {float(sl[-1]):g} / Coulomb "
                               f"{float(sc[-1]):.4g}"))
        return out
    mixing = ((ctx.par.physics or {}).get("vdw") or {}).get("mixing")
    if mixing:
        return [Finding(fid, "ok", f"{mixing} mixing for every pair (rigid bodies: no 1-4 pairs)")]
    return []


def _units(ctx: _Ctx) -> list[Finding]:
    fid = "units"
    lammps = {n: t for n, t in ctx.inputs.items() if re.search(r"^\s*(read_data|read_restart)\b", t, re.M)}
    if not lammps:
        return []
    bad = [n for n, t in lammps.items() if not re.search(r"^\s*units\s+real\b", t, re.M)]
    if bad:
        return [Finding(fid, "error", f"{', '.join(bad)}: not in LAMMPS real units (Å, fs, kcal/mol, e), which every "
                        "parameter here is in", "units real")]
    return [Finding(fid, "ok", f"real units in {', '.join(sorted(lammps))}")]


def _cutoff_tail(ctx: _Ctx) -> list[Finding]:
    fid = "cutoff-tail"
    if not ctx.liquid or not ctx.config:
        return []
    from . import long_range as LR

    method = LR.method_of(str(ctx.c("dispersion", ctx.protocol.dispersion or "ewald")))
    out = []
    bulk, slab = ctx.inputs.get("in.bulk", ""), ctx.inputs.get("in.slab", "")
    tail = re.compile(r"^\s*pair_modify\s+.*\btail\s+yes", re.M)
    if method == "cutoff":
        if bulk and not tail.search(bulk):
            out.append(Finding(fid, "warning", "a cutoff run without LAMMPS' homogeneous tail correction in the bulk "
                               "NPT: its density comes out low", "pair_modify tail yes in in.bulk (md.liquid writes it)"))
        if slab and tail.search(slab):
            out.append(Finding(fid, "error", "in.slab has LAMMPS' tail correction, which assumes a uniform density: "
                               "wrong for a slab", "no tail in the slab; md surface-tension adds the planar tail to σ"))
        if not out:
            out.append(Finding(fid, "ok", f"{ctx.cutoff or 0:g} Å cutoff: the homogeneous tail in the bulk NPT, none in "
                               "the slab, the planar tail added to σ by md surface-tension"))
        return out
    if ctx.engine == "openmm":
        return [Finding(fid, "ok", "full long-range dispersion (LJ-PME on OpenMM): no cutoff to correct")]
    return [Finding(fid, "note", "full long-range dispersion (pppm/disp) runs on the CPU in LAMMPS: its GPU package "
                    "has no lj/long/coul/long or pppm/disp (OpenMM runs it as LJ-PME on a GPU)")]


# ------------------------------------------------------------------------------------------- disk space
def estimate_output_bytes(ctx_or_protocol, n_atoms: int, config: Mapping | None = None) -> dict[str, int]:
    """Bytes the run's outputs will take, per file (rough: text rows ~50 bytes, profile rows ~40, a dump frame ~50
    bytes per atom, a DCD frame 12 bytes per atom, checkpoints ~250 bytes per atom each)."""
    protocol = ctx_or_protocol.protocol if isinstance(ctx_or_protocol, _Ctx) else ctx_or_protocol
    cfg = dict(config or {})
    out: dict[str, int] = {}
    bins = 400
    if cfg.get("profile_bin"):
        with contextlib.suppress(TypeError, ValueError, ZeroDivisionError):
            lz = float(cfg.get("slab_thickness") or 100.0) + 2.0 * float(cfg.get("vacuum") or 50.0)
            bins = int(lz / float(cfg["profile_bin"])) + 1
    for part in protocol.parts:
        steps = max(1, part.steps)
        for o in part.outputs:
            every = max(1, int(o.every or 1000))
            rows = steps // every + 1
            if o.kind == "dump":
                size = rows * (n_atoms * 50 + 200)
            elif o.kind == "dcd":
                size = rows * (n_atoms * 12 + 100)
            elif o.kind == "ave/chunk":
                size = rows * (bins * 40 + 40)
            else:
                size = rows * 50
            out[o.name] = out.get(o.name, 0) + int(size)
        thermo = int(cfg.get("thermo_every") or 1000)
        out[part.log] = out.get(part.log, 0) + (steps // max(1, thermo) + 1) * 120 + 20_000
        out[f"{part.name} checkpoints"] = (len(part.restart_files) + 3) * n_atoms * 250
    return out


def _free_bytes(folder: Path | None) -> int | None:
    p = folder
    while p is not None and not p.exists():
        if p.parent == p:
            return None
        p = p.parent
    if p is None:
        return None
    try:
        return int(shutil.disk_usage(p).free)
    except OSError:
        return None


def _gb(n: float) -> str:
    return f"{n / 1e9:.2f} GB" if n >= 1e8 else f"{n / 1e6:.0f} MB"


def _disk_space(ctx: _Ctx) -> list[Finding]:
    fid = "disk-space"
    n_atoms = int(ctx.system.n_atoms or ctx.setup.get("n_atoms") or 0)
    if not n_atoms and ctx.molecules:
        n_atoms = sum(len(m.get("elements") or []) * n for m, n in ctx.molecules)
    if not n_atoms or not ctx.protocol.parts:
        return []
    est = estimate_output_bytes(ctx, n_atoms, ctx.config)
    need = sum(est.values())
    free = ctx.disk_free if ctx.disk_free is not None else _free_bytes(ctx.folder)
    big = max(est.items(), key=lambda kv: kv[1])
    vals = {"estimate_bytes": need, "free_bytes": free, "largest": big[0]}
    if free is None:
        return [Finding(fid, "note", f"the outputs take about {_gb(need)} (largest: {big[0]}, {_gb(big[1])}); the free "
                        "space was not found", values=vals)]
    if need > free:
        return [Finding(fid, "error", f"the outputs take about {_gb(need)} (largest: {big[0]}, {_gb(big[1])}), more than "
                        f"the {_gb(free)} free on that disk", "free space, another folder, or fewer frames "
                        "(--frame-every, --dump-every 0)", values=vals)]
    if need > DISK_WARN_FRACTION * free:
        return [Finding(fid, "warning", f"the outputs take about {_gb(need)} (largest: {big[0]}, {_gb(big[1])}), over "
                        f"half the {_gb(free)} free on that disk", "free space, or fewer frames", values=vals)]
    return [Finding(fid, "ok", f"the outputs take about {_gb(need)}; {_gb(free)} free", values=vals)]


# ------------------------------------------------------------------------------------------- the engine
def check_engine(run: sim.Run, info, inputs: Mapping[str, str] | None = None) -> list[Finding]:
    """The LAMMPS build (``md.bench.LammpsInfo``: its packages from ``lmp -h``) against the packages the inputs'
    styles need. Unknown packages (an empty list): nothing is said."""
    fid = "engine"
    pk = {p.upper() for p in (getattr(info, "packages", None) or [])}
    if not pk or not inputs:
        return []
    need: dict[str, list[str]] = {}
    for name, text in inputs.items():
        for rx, package in STYLE_PACKAGES:
            if package == "GPU":
                continue                            # the GPU package is the accelerator's choice (choose_accelerator)
            if rx.search(text):
                need.setdefault(package, []).append(name)
    missing = {p: sorted(set(v)) for p, v in need.items() if p not in pk}
    version = getattr(info, "version", "") or "?"
    if missing:
        return [Finding(fid, "warning", f"LAMMPS {version} ({getattr(info, 'path', '')}) lacks the package(s) "
                        + ", ".join(f"{p} (for {', '.join(v)})" for p, v in missing.items())
                        + ": LAMMPS will stop at the first such style", "a LAMMPS build with these packages "
                        "(docs/ENGINES.md; conda-forge's lammps has them)", when="engine",
                        values={"missing": sorted(missing)})]
    return [Finding(fid, "ok", f"LAMMPS {version} has every package the inputs' styles need ({', '.join(sorted(need))})",
                    when="engine", values={"packages": sorted(need)})]


# ------------------------------------------------------------------------------------------- after the fact
def after_part(folder: str | Path, run: sim.Run, part: sim.Part) -> list[Finding]:
    """The checks of a part's outputs (when it has ended, or as far as they go): the bulk's density drift and
    equilibration; a LAMMPS slab's k-space meshes from its log."""
    folder = Path(folder)
    out: list[Finding] = []
    try:
        if part.name == "bulk" and (folder / "bulk_density.txt").is_file():
            out += bulk_equilibration(folder, run, part)
        if part.name == "slab" and run.engine != "openmm":
            out += kspace_log(folder, run, part)
    except Exception as exc:  # noqa: BLE001 - a check never stops a run
        out.append(Finding("bulk-equilibration" if part.name == "bulk" else "kspace-log", "note",
                           f"not checked ({type(exc).__name__}: {exc})", when=part.name))
    return out


def equilibration_start(x, step: int | None = None) -> tuple[int, float, float]:
    """(t0, g, N_eff): the start that maximizes the number of uncorrelated samples after it, N_eff = (N - t0) / g(t0)
    (Chodera, J. Chem. Theory Comput. 2016, 12, 1799), t0 tried every ``step`` samples over the first 3/4."""
    import numpy as np

    from .surface_tension import statistical_inefficiency

    x = np.asarray(x, dtype=float)
    n = len(x)
    step = step or max(1, n // 40)
    best = (0, 1.0, 0.0)
    for t0 in range(0, max(1, (3 * n) // 4), step):
        g = statistical_inefficiency(x[t0:])
        if not math.isfinite(g):
            continue
        neff = (n - t0) / g
        if neff > best[2]:
            best = (t0, g, neff)
    return best


def bulk_equilibration(folder: str | Path, run: sim.Run, part: sim.Part | None = None) -> list[Finding]:
    """The bulk NPT's density (``bulk_density.txt``): its two halves within 3 combined standard errors (block averages,
    5 blocks each) or less than 0.2 % apart, and the equilibrated start (``equilibration_start``) in the first half."""
    from .surface_tension import block_average, read_bulk_density

    fid = "bulk-equilibration"
    b = read_bulk_density(Path(folder) / "bulk_density.txt")
    if b.ndim != 2 or len(b) < 20:
        return [Finding(fid, "note", f"only {len(b) if b.ndim == 2 else 0} density rows: too few to check the drift",
                        when="bulk")]
    part = part or run.protocol.part("bulk")
    npt = next((s for s in part.stages if s.kind == "npt"), None)
    dt = float(npt.timestep_fs) if npt else 1.0
    steps, rho = b[:, 0], b[:, 1]
    n = len(rho)
    h = n // 2
    a1, a2 = block_average(rho[:h], max(1, h // 5)), block_average(rho[h:], max(1, (n - h) // 5))
    diff = a2.mean - a1.mean
    err = math.sqrt((a1.sem if math.isfinite(a1.sem) else 0.0) ** 2 + (a2.sem if math.isfinite(a2.sem) else 0.0) ** 2)
    t0, g, neff = equilibration_start(rho)
    ps = (steps[-1] - steps[0]) * dt / 1000.0
    t0_ps = (steps[t0] - steps[0]) * dt / 1000.0
    vals = {"first_half_g_cm3": round(a1.mean, 5), "second_half_g_cm3": round(a2.mean, 5), "sem_g_cm3": round(err, 6),
            "equilibrated_after_ps": round(t0_ps, 1), "npt_ps": round(ps, 1), "statistical_inefficiency": round(g, 2),
            "n_eff": round(neff, 1)}
    out = []
    if abs(diff) > 3.0 * err and abs(diff) > DRIFT_REL_MIN * abs(a2.mean):
        out.append(Finding(fid, "warning", f"the bulk density was still drifting: first half {a1.mean:.4f}, second "
                           f"half {a2.mean:.4f} g/cm³ ({diff / a2.mean:+.2%}, {abs(diff) / max(err, 1e-12):.1f} "
                           "standard errors)", "a longer bulk NPT (--bulk-ns)", when="bulk", values=vals))
    if t0 > n // 2:
        out.append(Finding(fid, "warning", f"the density settled only after {t0_ps:.0f} of the NPT's {ps:.0f} ps "
                           "(the equilibrated start that keeps the most uncorrelated samples, Chodera 2016)",
                           "a longer bulk NPT (--bulk-ns)", when="bulk", values=vals))
    if not out:
        out.append(Finding(fid, "ok", f"bulk density {a2.mean:.4f} g/cm³, halves within their errors "
                           f"({diff:+.4f} ± {err:.4f}); equilibrated after {t0_ps:.0f} of {ps:.0f} ps", when="bulk",
                           values=vals))
    return out


_BOX_RE = re.compile(r"orthogonal box = \(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\) to "
                     r"\(([-0-9.eE+]+) ([-0-9.eE+]+) ([-0-9.eE+]+)\)")
_G_RE = re.compile(r"^\s*(Coulomb |Dispersion )?G vector \(1/distance\)\s*=\s*([0-9.eE+-]+)")
_GRID_RE = re.compile(r"^\s*(Coulomb |Dispersion )?grid\s*=\s*(\d+)\s+(\d+)\s+(\d+)")


def read_kspace_log(path: str | Path) -> list[dict]:
    """The k-space set-ups in a LAMMPS log, in order: {"box": (lx, ly, lz), "coulomb": {"g", "grid"}, "dispersion":
    {"g", "grid"}} (PPPM prints "G vector (1/distance) = g" and "grid = a b c"; PPPMDisp prefixes "Coulomb " and
    "Dispersion "). The box is the last one printed before the set-up."""
    out: list[dict] = []
    box = None
    cur = None
    try:
        fh = open(path, encoding="utf-8", errors="replace")
    except OSError:
        return out
    with fh:
        for line in fh:
            m = _BOX_RE.search(line)
            if m:
                v = [float(x) for x in m.groups()]
                box = (v[3] - v[0], v[4] - v[1], v[5] - v[2])
                continue
            if "PPPM initialization" in line or "PPPMDisp initialization" in line:
                cur = {"box": box}
                out.append(cur)
                continue
            if cur is None:
                continue
            m = _G_RE.match(line)
            if m:
                cur.setdefault((m.group(1) or "Coulomb ").strip().lower(), {})["g"] = float(m.group(2))
                continue
            m = _GRID_RE.match(line)
            if m:
                cur.setdefault((m.group(1) or "Coulomb ").strip().lower(), {})["grid"] = tuple(int(x) for x in m.groups()[1:])
    return [k for k in out if k.get("box")]


def _hg(box, block: Mapping) -> float | None:
    g, grid = block.get("g"), block.get("grid")
    if not g or not grid:
        return None
    return max(float(L) / n * float(g) for L, n in zip(box, grid))


def kspace_log(folder: str | Path, run: sim.Run, part: sim.Part, log_name: str | None = None) -> list[Finding]:
    """A LAMMPS slab's k-space meshes as LAMMPS printed them (the last set-up in the part's newest log, the production
    run's): the largest spacing x G against MD-LR's rules, Coulomb h·G <= 0.47 (MD-LR-2) and dispersion h·G <= 0.6
    (the mesh check's validated range). Coarser is an error: σ is off (pilot A's 2 x 2 x 8 dispersion mesh, 1.36 mN/m
    low; pilot C's Coulomb mesh along z, 2.37 high)."""
    from . import long_range as LR

    fid = "kspace-log"
    folder = Path(folder)
    logs = [log_name] if log_name else [s.log for s in run.part_segments(part.name) if s.log] or [part.log]
    blocks = []
    used = ""
    for name in reversed(logs):
        blocks = read_kspace_log(folder / name)
        if blocks:
            used = name
            break
    if not blocks:
        return []
    k = blocks[-1]
    box = k["box"]
    out = []
    vals: dict = {"log": used, "box_A": [round(x, 2) for x in box]}
    for what, rule, tol in (("coulomb", LR.COUL_H_G, COUL_HG_TOL), ("dispersion", LR.VALIDATED_HG, 1.02)):
        if what not in k:
            continue
        hg = _hg(box, k[what])
        if hg is None:
            continue
        vals[what] = {"g": k[what]["g"], "grid": list(k[what]["grid"]), "max_hG": round(hg, 3)}
        grid = " x ".join(str(x) for x in k[what]["grid"])
        if hg > rule * tol:
            out.append(Finding(fid, "error", f"{used}: LAMMPS used a {grid} {what} mesh at G {k[what]['g']:.4g} 1/Å "
                               f"for the {' x '.join(f'{x:.1f}' for x in box)} Å box: its largest spacing x G is "
                               f"{hg:.2f}, coarser than {rule:g} ({'MD-LR-2' if what == 'coulomb' else 'the mesh check'}"
                               "): σ is biased", "rewrite the folder with the slab-safe mesh rules (md liquid-slab: "
                               "--coulomb-mesh spacing, --disp-grid spacing, the defaults)", when="slab", values=vals))
    if not out and len(vals) > 2:
        out.append(Finding(fid, "ok", f"{used}: " + "; ".join(
            f"{w} {' x '.join(str(x) for x in vals[w]['grid'])}, h·G {vals[w]['max_hG']:.2f}"
            for w in ("coulomb", "dispersion") if w in vals) + " (within the rules)", when="slab", values=vals))
    return out


def check_analysis(folder: str | Path) -> list[Finding]:
    """After ``md surface-tension`` (``surface_tension.json``): its failed checks, and whether σ's Flyvbjerg-Petersen
    blocking curve levelled off (the last three points with at least 16 blocks within 2 of their errors)."""
    fid = "analysis"
    rep = sim.read_json(Path(folder) / "surface_tension.json")
    if not rep:
        return []
    out = []
    for c in rep.get("checks") or []:
        if isinstance(c, Mapping) and c.get("ok") is False:
            out.append(Finding(fid, "warning", f"md surface-tension: {c.get('check')}: {c.get('detail', '')}".rstrip(": "),
                               "see surface_tension.md", when="analysis"))
    sig = rep.get("sigma") or {}
    curve = sig.get("blocking_curve") or []
    n = int(sig.get("n_samples") or 0)
    every_fs = float(sig.get("sample_every_fs") or 0.0)
    if curve and n and every_fs:
        good = [p for p in curve if p.get("sem_mN_m") and n / max(1.0, float(p["block_ps"]) * 1000.0 / every_fs) >= 16]
        if len(good) >= 3:
            a, b = good[-3], good[-1]
            rise = float(b["sem_mN_m"]) - float(a["sem_mN_m"])
            if rise > 2.0 * float(b.get("sem_err") or 0.0):
                out.append(Finding(fid, "warning", f"σ's blocking curve has not levelled off (its standard error rose "
                                   f"from {a['sem_mN_m']:.3f} to {b['sem_mN_m']:.3f} mN/m over the last blocks): the "
                                   "error bar is likely too small", "a longer production, or independent replicas",
                                   when="analysis", values={"sem_mN_m": b["sem_mN_m"]}))
            elif not out:
                out.append(Finding(fid, "ok", f"σ {sig.get('mean_mN_m', float('nan')):.2f} ± "
                                   f"{sig.get('sem_mN_m', float('nan')):.2f} mN/m; its blocking curve levelled off",
                                   when="analysis"))
    return out


def findings_json(findings: Sequence[Finding]) -> str:
    return json.dumps({"summary": summary(findings), "errors": len(errors(findings)),
                       "findings": [f.to_dict() for f in findings]}, indent=1, default=str)
