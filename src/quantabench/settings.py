"""User settings and where they live.

Settings are one JSON file, ``settings.json``. Its folder is chosen in this order:

1. ``QUANTABENCH_SETTINGS_DIR`` environment variable.
2. A pointer file ``settings_location.json`` (``{"settings_dir": "..."}``), looked up first in the
   repository root when running from a source checkout (gitignored), then in the per-user config
   folder. This is how a machine points QuantaBench at a synced folder, e.g.
   ``~/SyncThing/QuantaBench/Settings``.
3. The per-user config folder (``%APPDATA%\\QuantaBench`` on Windows, ``~/.config/QuantaBench`` on Linux).

Paths inside settings may use ``~``; they are stored portably so the same file works on every machine.
"""

from __future__ import annotations

import contextlib
import copy
import json
import os
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

from platformdirs import user_config_dir, user_documents_dir

APP_NAME = "QuantaBench"
SETTINGS_FILE = "settings.json"
POINTER_FILE = "settings_location.json"
ENV_SETTINGS_DIR = "QUANTABENCH_SETTINGS_DIR"


@dataclass
class ResourceSettings:
    threads: int = 0                 # 0 = all logical cores minus one (keeps the GUI responsive)
    gpu: str = "auto"                # "auto" | "on" | "off"
    gpu_index: int = 0
    gpu_memory_fraction: float = 0.9  # cap for PyTorch's caching allocator
    parallel_molecules: int = 0      # batch jobs: molecules in flight at once (0 = auto)
    linalg: str = "auto"             # dxtb dense linear algebra a GPU lacks: "auto" | "cpu" | "device" (torch_compat)
    dxtb_gpu: str = "auto"           # dxtb on a GPU: "auto" (only where faster) | "on" | "off" (torch_compat)
    # ENV-1 (quantabench.gpu_env): "auto" = when this environment's PyTorch has no GPU, ML refinements run in a helper
    # process with the checkout's GPU environment (.venv-rocm, .venv-cuda); "off" = only this environment's PyTorch
    gpu_env: str = "auto"
    speed_aware_lanes: bool = True   # lanes: slower lanes leave the last molecules to faster ones (dist.speed)
    dynamic_threads: bool = True     # lanes: a CREST search may also use idle lanes' threads (dist.threads)
    # memory budget per process for the dxtb steps (chem.memory_guard), GB: 0 = available memory / lanes
    # (at least 1.5 GB), < 0 = no guard
    memory_budget_gb: float = 0.0
    # wall-clock limit per molecule in a batch, s (0 = none): a lane past it is killed and restarted, one
    # process stops the molecule at its next checkpoint; the molecule is marked failed "time limit (N s)"
    molecule_timeout_s: float = 1800.0
    # Run priority and free threads (quantabench.priority, docs/ENGINES.md). Per machine: ``machine_priority`` and
    # ``machine_free_threads`` hold each machine's own value (keyed like dist.machine_lanes); ``priority`` and
    # ``free_threads`` are only the default of a machine without one. Use ``Settings.priority_for`` /
    # ``free_threads_for`` and the ``set_*_for`` methods; QuantaBench never writes the two defaults.
    priority: str = "low"            # "normal" | "low" | "background": CPU and I/O priority of the work, never the GUI
    free_threads: int = 1            # logical threads the automatic budgets leave free (1 = all but one, as before)
    machine_priority: dict[str, str] = field(default_factory=dict)
    machine_free_threads: dict[str, int] = field(default_factory=dict)


@dataclass
class BuildDefaults:
    ph: float = 7.0
    protonate: bool = True
    keep_largest_fragment: bool = True
    # build filters (science settings, SETTINGS-1; Spartan's Import Filters): removed before the largest-fragment rule
    strip_water: bool = False
    strip_acids: bool = False         # HCl, HBr, HI, HF and other small neutral inorganic fragments
    strip_counterions: str = ""       # names of chem.standardize.NAMED_COUNTERIONS, comma-separated: "sodium,potassium"
    counterion_entries: bool = False  # the counter-ions removed become entries of their own (chem.salts)
    max_conformers: int = 50
    # ring conformers of the RDKit search (Spartan's Conformer Rules): "normal" | "thorough" (also twist-boats of
    # saturated six-membered rings; chem.conformers.twist_boats)
    ring_conformers: str = "normal"
    twist_boat_seeds: int = 20        # "thorough": twist-boats from this many of the lowest conformers (advanced)
    energy_window_kcal: float = 6.0
    rmsd_threshold: float = 0.5
    refine_method: str = "auto"       # "none" | "mmff" | "gfn1-xtb" | "gfn2-xtb" | "aimnet2" | "auto"
    # the conformer rank step (chem.rank): "auto" (by phase) | "refine" | "gxtb+cpcm" | "gxtb" | "aimnet2" |
    # "aimnet2+cpcm" | "qm"; its window in kJ/mol (shown in the display unit)
    rank_method: str = "auto"
    rank_window_kj: float = 30.0
    fmax: float = 0.03                # eV/Å convergence for the refinement optimizer
    max_steps: int = 500
    temperature_k: float = 298.15
    random_seed: int = 42
    batched: str = "auto"             # batched conformer refinement: "auto" (GPU only) | "on" | "off"
    frequencies: bool = False         # frequencies + thermochemistry of the best conformer
    # "rdkit" (ETKDGv3 + MMFF) | "crest" (iMTD-GC, external) | "auto" (CREST for neutral molecules with at least
    # crest_min_rotors rotatable bonds, RDKit for the rest; chem.search_rule)
    conformer_search: str = "rdkit"
    crest_min_rotors: int = 9
    crest_with_rdkit: bool = False    # where CREST runs, also refine RDKit's pool (search_rule.merge_pools)
    solvent: str = ""                 # implicit solvent for engines that support one ("" = gas phase)
    solvation_model: str = "alpb"     # xtb program and tblite: "alpb" | "gbsa" (ALPB where GBSA has no parameters)
    qm_method: str = ""               # final QM level, e.g. "wb97x-d/def2-svp" ("" = no QM stage)


@dataclass
class EngineSettings:
    """External programs (see ``chem/external.py``). Paths may use ``~``; ``wsl:<command>`` runs a
    Linux program inside WSL on Windows (e.g. ``wsl:crest``).

    The settings file is shared by every machine (synced folder), but a program's path usually belongs to one
    machine (the workstation's ``wsl:/home/.../crest``, the Mac's own build): ``machine_paths`` holds each machine's paths
    (keyed by ``machine_key`` of its name, like ``dist.machine_lanes``), and ``paths`` is the default for every
    machine. Use ``Settings.engine_paths_for`` / ``set_engine_path_for``."""
    paths: dict[str, str] = field(default_factory=dict)  # {"xtb": ..., "crest": ..., "mopac": ..., "psi4_python": ...}
    # machine name -> {program: path} of that machine only; wins over ``paths`` there ("" = find it automatically
    # on that machine, even when ``paths`` names one)
    machine_paths: dict[str, dict[str, str]] = field(default_factory=dict)
    scratch_dir: str = ""             # "" = <system temp>/QuantaBench
    keep_scratch: bool = False        # keep job folders of successful external runs
    omp_stacksize: str = "4G"         # OMP_STACKSIZE for xtb/CREST/MOPAC/Psi4 child processes
    qm_memory_gb: float = 4.0         # memory per Psi4 job
    timeout_s: float = 0.0            # 0 = no limit per external run
    # where CREST through WSL (a wsl: path on Windows) runs (chem.wsl_scratch, CREST-SCRATCH-1): "auto" = /dev/shm
    # inside WSL when it has room, else WSL's own disk; "shm"; "disk"; "off" = the Windows scratch folder through
    # /mnt/c (before 2026-11-20: every file CREST writes crosses to the Windows disk). Native CREST is not affected.
    crest_wsl_scratch: str = "auto"
    crest_wsl_shm_min_gb: float = 2.0  # "auto": /dev/shm and WSL's free memory keep this much, plus 2x the job's size
    # the engine new MD folders are written for (OPENMM-1): "auto" (OpenMM on a computer where OpenMM has a usable
    # GPU, else LAMMPS), "lammps" (the reference) or "openmm" (fast on GPUs at reduced arithmetic precision; σ is
    # computed afterwards in double precision: md.openmm_sigma). ``machine_md_engine``: each machine's own choice
    # (Settings > Engines saves it there), which wins over ``md_engine`` (Brandon, 2026-11-24: per computer)
    md_engine: str = "auto"
    machine_md_engine: dict[str, str] = field(default_factory=dict)
    # the error bar `md surface-tension` reports σ with (SIGMA-ERR-1, md.surface_tension.ERROR_BARS): "blocks" (1-ns
    # blocks, as before), "half-blocks" (0.5-ns blocks) or "plateau" (the blocking curve's plateau); all three are in
    # surface_tension.json whichever leads
    md_sigma_error: str = "blocks"


@dataclass
class DistSettings:
    """Splitting work across lanes and machines (``quantabench.dist``, docs/PLATFORMS.md).

    The settings file is shared by every machine (synced folder), but a lane spec describes one machine's
    hardware: ``machine_lanes`` holds each machine's own spec (keyed by ``machine_key`` of its name), and
    ``lanes`` is only the default for a machine without an entry. Use ``Settings.lanes_for``."""
    lanes: str = "1"                  # default lane spec: "1" (one process), "auto", "N", "gpu:1x4,cpu:5x2"
    machine_lanes: dict[str, str] = field(default_factory=dict)   # machine name -> that machine's lane spec
    worker_port: int = 8765
    worker_bind: str = "tailscale"    # "tailscale" (this machine's 100.x address) | "localhost" | an address
    worker_token: str = ""            # shared secret for workers; generated on first `worker` start
    workers: dict[str, str] = field(default_factory=dict)   # machine name -> URL override
    # DIST-7, machine control (docs/WORKERS.md, "Pausing a machine, a closing laptop"): each machine's own entry
    # (keys in MACHINE_CONTROL_KEYS): its part of a grid split ("auto" = measured speed, "manual" with "weight",
    # "off"), "pause_on_battery" (a laptop's worker pauses itself while it runs on battery; on by default) and "max_cpu" (the
    # Machines dock's percent, kept as the free threads it set), "window" and "md_bench_not_now" (the MD benchmark
    # version whose re-run notice "Not now" hid, MD-BENCH-3). Use ``Settings.machine_control_for`` and
    # ``update_machine``.
    machine_control: dict[str, dict] = field(default_factory=dict)
    # when each machine's per-machine values were last set (machine -> {"section.field": ISO time}): a SyncThing
    # conflict copy of settings.json whose entry is newer is merged back on load (``load``, ``conflict_copies``)
    machine_updated: dict[str, dict] = field(default_factory=dict)
    # a worker that stops answering (a closed laptop) is "away" after away_after_s: the grid client gives its
    # molecules that have not started to the other machines, and after away_running_after_s also the ones it was
    # running. A worker that wakes up holds its next molecules for up to rejoin_wait_s, until its grid client has
    # said which of them are still its own.
    away_after_s: float = 120.0
    away_running_after_s: float = 600.0
    rejoin_wait_s: float = 600.0


@dataclass
class SurfaceSettings:
    """Areas, volumes and surfaces (``chem.radii``, ``chem.descriptors``), as Spartan's Preferences > VDW Radii and
    the Surface box of its Settings tab."""
    radii_set: str = "bondi"          # radii for sasa_A2 / vdw_area_A2 / vdw_volume_A3: "bondi" | "spartan"
    radii_overrides: dict[str, float] = field(default_factory=dict)   # element symbol -> Å (edited table rows)
    sasa_probe_A: float = 1.4         # solvent probe radius for sasa_A2 (water 1.4 Å; Spartan's accessible area 1.0)
    # The ESP polar areas (esp_polar_area_{75,100,125}_A2) use Spartan's three fixed |ESP| thresholds, so their
    # columns are the same in every run; no setting.


@dataclass
class DisplaySettings:
    """How the GUI shows energies (``quantabench.units``), as Spartan's Preferences > Document. Display only: not
    a science setting (``jobs.SCIENCE_FIELDS``), never sent to grid workers, and exported files keep their columns
    and units (``_kcal``, ``_eV``)."""
    energy_unit: str = "kJ/mol"           # total energies (conformer E, best E, QM E, H, G): kJ/mol | kcal/mol | eV | hartree
    relative_energy_unit: str = "kJ/mol"  # differences (ΔE, energy window, ZPE, H − E, G − E) and the ESP on surfaces
    significant_digits: int = 0           # 0 = automatic (QuantaBench's precision per value), else 1-15
    number_style: str = "auto"            # "auto" | "decimal" | "scientific"


@dataclass
class ImportSettings:
    """Stored choices of the Import Options dialog (File > Open; ``chem.import_options.ImportOptions`` has the same
    fields and says what each does), also the defaults of the command line's ``--file`` inputs. ``ask``: show the
    dialog when a file has choices (its "Don't ask again" box clears it; Tools > Settings > Import sets it back)."""
    ask: bool = True
    convert_2d: bool = True           # 2D structures (MOL/SDF 2D flag or every z = 0, ChemDraw) get 3D coordinates
    grow_hydrogens: bool = True       # explicit hydrogens with coordinates
    keep_coords: bool = False         # the file's 3D coordinates are the first conformer of the build
    post_fields: bool = False         # SD properties / table columns become molecule-table and summary.csv columns
    parse_fields: bool = True         # numbers in those fields are parsed (a unit goes into the column name)
    id_field: str = ""                # SD property / column for the id ("" = automatic: DTXSID, ID, the title)
    name_field: str = ""              # ... for the name ("" = the title)
    remove_water: bool = True
    remove_acids: bool = True         # HCl, HBr, HI and other small neutral inorganic fragments
    strip_counterions: bool = False   # Na+, K+, Cl-, SO4 2-, ... (the build's keep-largest-fragment does it anyway)
    keep_largest: bool = False        # only the largest fragment, chosen as the build chooses it
    label_order: str = "read"         # "read" (the file's atom order) | "standard" (RDKit canonical ranks)
    same_constitution: str = "molecules"   # several structures of one constitution: "molecules" | "conformers"


@dataclass
class SensorSettings:
    """Live machine metrics (``quantabench.sensors``, MON-1): ``quantabench-cli monitor``, the GUI's machine strip,
    a worker's ``/v1/sensors`` and the load samples of run timings. The defaults need no configuration.

    The settings file is shared by every machine, but LibreHardwareMonitor's URL belongs to one machine:
    ``machine`` holds each machine's own values (keyed by ``machine_key`` of its name; keys ``enabled``,
    ``interval_s``, ``lhm_url``), which win over the shared ones there. Use ``Settings.sensors_for`` /
    ``set_sensors_for``."""
    enabled: bool = True              # read temperatures, clocks and power (utilization and RAM always)
    interval_s: float = 2.0           # live sampling interval of the monitor and the GUI strip, s (0.5-60)
    lhm_url: str = "http://127.0.0.1:8085"   # LibreHardwareMonitor's web server (Windows; http://user:pw@... = auth)
    machine: dict[str, dict] = field(default_factory=dict)   # machine name -> {enabled, interval_s, lhm_url}


@dataclass
class JobsSettings:
    """The Jobs dock's progress view (JOBS-PROGRESS-1, ``gui.job_monitor``): its Options menu and Tools > Settings >
    Jobs (JOBS-PROGRESS-2) set them. Display only: not science settings, never sent to workers."""
    notify: bool = True               # a desktop notification when a job ends, fails or stalls (where there is a tray)
    outside_runs: bool = True         # list runs started outside the app: command chains, other machines' workers
    outside_hours: float = 24.0       # an outside run that has ended stays listed this long after its last update
    machine_bars: bool = False        # a progress bar per machine in the Machines dock


#: The web lookups a new settings file has (Settings > Lookups; ``quantabench.lookups`` expands the placeholders)
DEFAULT_LOOKUP_URLS: tuple[dict[str, str], ...] = (
    {"name": "PubChem", "url": "https://pubchem.ncbi.nlm.nih.gov/#query=%inchikey"},
    {"name": "NIST WebBook", "url": "https://webbook.nist.gov/cgi/cbook.cgi?ID=%cas&Units=SI"},
    {"name": "nmrshiftdb2 (13C spectrum, JCAMP-DX)",
     "url": "https://www.nmrshiftdb.org/NmrshiftdbServlet?nmrshiftdbaction=exportcmlbyinchi&inchi=%inchi"
            "&spectrumtype=13C&format=jcamp"},
    {"name": "EPA CompTox", "url": "https://comptox.epa.gov/dashboard/dsstoxdb/results?search=%inchikey"},
)


@dataclass
class LookupSettings:
    """Web lookups (Spartan's Preferences > URLs and Databases; ``quantabench.lookups``): the URL templates of the
    molecule list's *Look up* menu, with ``%inchikey``, ``%inchi``, ``%cas``, ``%smiles`` and ``%name``, and PubChem's
    response cache (``chem.pubchem``). Not science settings: they change no computed value."""
    urls: list[dict] = field(default_factory=lambda: [dict(u) for u in DEFAULT_LOOKUP_URLS])   # [{"name", "url"}]
    # PubChem's response cache: "" = this machine's cache folder (QUANTABENCH_CACHE_DIR, else the platform's); a path
    # under ~ works on every machine. SQLite: keep it out of a synced folder
    pubchem_cache_dir: str = ""
    pubchem_max_age_days: float = 0.0     # a cached response older than this is fetched again (0 = kept for ever)


#: per-machine sensor keys and their types (``SensorSettings.machine`` entries)
SENSOR_KEYS: dict[str, type] = {"enabled": bool, "interval_s": float, "lhm_url": str}
#: per-machine machine-control keys (``DistSettings.machine_control`` entries, DIST-7) and their types
MACHINE_CONTROL_KEYS: dict[str, type] = {"split": str, "weight": float, "pause_on_battery": bool, "max_cpu": float,
                                         "window": str, "md_bench_not_now": int}
SPLIT_MODES = ("auto", "manual", "off")


@dataclass
class Settings:
    output_dir: str = ""              # "" = Documents/QuantaBench/Runs
    resources: ResourceSettings = field(default_factory=ResourceSettings)
    build: BuildDefaults = field(default_factory=BuildDefaults)
    engines: EngineSettings = field(default_factory=EngineSettings)
    dist: DistSettings = field(default_factory=DistSettings)
    surfaces: SurfaceSettings = field(default_factory=SurfaceSettings)
    display: DisplaySettings = field(default_factory=DisplaySettings)
    import_: ImportSettings = field(default_factory=ImportSettings)     # "import" is a Python keyword
    sensors: SensorSettings = field(default_factory=SensorSettings)
    lookups: LookupSettings = field(default_factory=LookupSettings)
    jobs: JobsSettings = field(default_factory=JobsSettings)
    # the job dialog's own recipes (UI-5, chem.recipes): {"name", "description", "task", "changes": {BuildConfig field:
    # value}}; entries that are not recipes are skipped when read
    recipes: list[dict] = field(default_factory=list)

    # ---------------------------------------------------------------- paths
    def output_path(self) -> Path:
        if self.output_dir:
            return Path(os.path.expanduser(self.output_dir))
        return Path(user_documents_dir()) / APP_NAME / "Runs"

    # ---------------------------------------------------------------- io
    @classmethod
    def from_dict(cls, data: dict) -> Settings:
        """Settings from JSON. Unknown keys are ignored, and a value of the wrong type (a hand-edited or
        corrupted file: ``"paths": null``) falls back to the default instead of breaking the app."""
        s = cls()
        if not isinstance(data, dict):
            return s
        for f in fields(cls):
            if f.name not in data:
                continue
            value = data[f.name]
            current = getattr(s, f.name)
            if hasattr(current, "__dataclass_fields__"):
                if not isinstance(value, dict):
                    continue
                merged = asdict(current)
                for k, v in value.items():
                    if k in merged:
                        ok, v = _coerce(merged[k], v, tables=NESTED_TABLES.get((f.name, k)))
                        if ok:
                            merged[k] = v
                setattr(s, f.name, type(current)(**merged))
            else:
                ok, value = _coerce(current, value)
                if ok:
                    setattr(s, f.name, value)
        return s

    def to_dict(self) -> dict:
        return asdict(self)

    # ---------------------------------------------------------------- per-machine values
    def lanes_for(self, machine: str | None = None) -> str:
        """The lane spec of ``machine`` (default: this one): its ``dist.machine_lanes`` entry, else
        ``dist.lanes``. Resolve it into lanes with ``dist.profile.resolve_lanes``."""
        key = machine_key(machine if machine is not None else _this_machine())
        for name, spec in self.dist.machine_lanes.items():
            if machine_key(name) == key and str(spec).strip():
                return str(spec).strip()
        return (self.dist.lanes or "1").strip() or "1"

    def set_lanes_for(self, spec: str, machine: str | None = None) -> None:
        """Store ``spec`` as the lane spec of ``machine`` (default: this one) only."""
        key = machine_key(machine if machine is not None else _this_machine())
        lanes = {k: v for k, v in self.dist.machine_lanes.items() if machine_key(k) != key}
        lanes[key] = spec
        self.dist.machine_lanes = lanes

    def engine_paths_for(self, machine: str | None = None) -> dict[str, tuple[str, str]]:
        """Program -> (path, scope) on ``machine`` (default: this one), scope "this machine" for its
        ``engines.machine_paths`` entry and "all machines" for ``engines.paths``. A program the machine set to ""
        (find it automatically) is left out, as is any blank path."""
        out = {k: (str(v).strip(), "all machines") for k, v in self.engines.paths.items() if isinstance(v, str)}
        own = self._machine_paths(machine)
        out.update({k: (str(v).strip(), "this machine") for k, v in own.items() if isinstance(v, str)})
        return {k: v for k, v in out.items() if v[0]}

    def set_engine_path_for(self, program: str, path: str, machine: str | None = None) -> None:
        """Set ``program``'s path on ``machine`` (default: this one) only; ``""`` = find it automatically there.
        A value equal to ``engines.paths`` (the default of every machine) is not stored again for the machine."""
        key = machine_key(machine if machine is not None else _this_machine())
        path = str(path or "").strip()
        entry = dict(self._machine_paths(machine))
        shared = str(self.engines.paths.get(program, "") or "").strip()
        if path == shared:
            entry.pop(program, None)
        else:
            entry[program] = path
        table = {k: v for k, v in self.engines.machine_paths.items() if machine_key(k) != key}
        if entry:
            table[key] = entry
        self.engines.machine_paths = table

    def md_engine_for(self, machine: str | None = None, *, scope: bool = False):
        """The MD engine setting of ``machine`` (default: this one): "auto", "lammps" or "openmm", from its
        ``engines.machine_md_engine`` entry, else ``engines.md_engine``. ``scope=True`` returns (value, "this machine" |
        "all machines"). "auto" is resolved by ``cli_md.default_engine`` (OpenMM where it has a usable GPU)."""
        own = _machine_entry(self.engines.machine_md_engine, machine)
        if isinstance(own, str) and own.strip().lower() in MD_ENGINES:
            value, where = own.strip().lower(), "this machine"
        else:
            shared = str(self.engines.md_engine or "auto").strip().lower()
            value, where = (shared if shared in MD_ENGINES else "auto"), "all machines"
        return (value, where) if scope else value

    def set_md_engine_for(self, engine: str | None, machine: str | None = None) -> None:
        """Set ``machine``'s (default: this one) MD engine only; None or "" = back to the default of every machine."""
        key = machine_key(machine if machine is not None else _this_machine())
        table = {k: v for k, v in self.engines.machine_md_engine.items() if machine_key(k) != key}
        text = str(engine or "").strip().lower()
        if text:
            if text not in MD_ENGINES:
                raise ValueError(f"MD engine {engine!r}: {', '.join(MD_ENGINES)}")
            table[key] = text
        self.engines.machine_md_engine = table

    def priority_for(self, machine: str | None = None, *, scope: bool = False):
        """The run priority of ``machine`` (default: this one): its ``resources.machine_priority`` entry, else
        ``resources.priority`` (a value that is not a priority counts as unset). ``scope=True`` returns
        (priority, "this machine" | "all machines")."""
        from .priority import DEFAULT_PRIORITY, normalize

        own = _machine_entry(self.resources.machine_priority, machine)
        if own is not None and normalize(own, "") in ("normal", "low", "background"):
            value, where = normalize(own), "this machine"
        else:
            value, where = normalize(self.resources.priority, DEFAULT_PRIORITY), "all machines"
        return (value, where) if scope else value

    def set_priority_for(self, level: str | None, machine: str | None = None) -> None:
        """Set ``machine``'s (default: this one) run priority only; None, "" or "default" = back to the default of
        every machine (``resources.priority``), as is a value equal to it."""
        from .priority import check, normalize

        key = machine_key(machine if machine is not None else _this_machine())
        table = {k: v for k, v in self.resources.machine_priority.items() if machine_key(k) != key}
        text = str(level or "").strip().lower()
        if text not in ("", "default"):
            text = check(text)
            if text != normalize(self.resources.priority):
                table[key] = text
        self.resources.machine_priority = table

    def free_threads_for(self, machine: str | None = None, *, scope: bool = False):
        """The free threads of ``machine`` (default: this one): its ``resources.machine_free_threads`` entry, else
        ``resources.free_threads``. ``scope=True`` returns (count, "this machine" | "all machines")."""
        from .priority import DEFAULT_FREE_THREADS

        own = _machine_entry(self.resources.machine_free_threads, machine)
        value, where = self.resources.free_threads, "all machines"
        if isinstance(own, (int, float)) and not isinstance(own, bool) and own >= 0:
            value, where = own, "this machine"
        try:
            value = int(value)
        except (TypeError, ValueError):
            value = DEFAULT_FREE_THREADS
        value = value if value >= 0 else DEFAULT_FREE_THREADS
        return (value, where) if scope else value

    def set_free_threads_for(self, n: int | str | None, machine: str | None = None) -> None:
        """Set ``machine``'s (default: this one) free threads only; None, "" or "default" = back to the default of
        every machine (``resources.free_threads``), as is a value equal to it."""
        key = machine_key(machine if machine is not None else _this_machine())
        table = {k: v for k, v in self.resources.machine_free_threads.items() if machine_key(k) != key}
        if str(n if n is not None else "").strip().lower() not in ("", "default"):
            value = int(n)
            if value < 0:
                raise ValueError(f"free threads must be 0 or more, not {n!r}")
            if value != self.resources.free_threads:
                table[key] = value
        self.resources.machine_free_threads = table

    def thread_budget_for(self, machine: str | None = None, logical: int | None = None) -> int:
        """CPU threads of in-process work on ``machine`` (default: this one): ``resources.threads``, where 0 (auto) is
        the logical threads minus the machine's free threads (``priority.thread_budget``)."""
        from .priority import thread_budget

        return thread_budget(self.resources.threads, self.free_threads_for(machine), self.priority_for(machine),
                             logical)

    def sensors_for(self, machine: str | None = None) -> SensorSettings:
        """The sensor settings of ``machine`` (default: this one): ``sensors`` with its ``sensors.machine`` entry
        applied (values of the wrong type are ignored), the interval kept in 0.5-60 s. ``machine`` is empty."""
        key = machine_key(machine if machine is not None else _this_machine())
        out = SensorSettings(enabled=self.sensors.enabled, interval_s=self.sensors.interval_s,
                             lhm_url=self.sensors.lhm_url)
        for name, entry in self.sensors.machine.items():
            if machine_key(name) != key or not isinstance(entry, dict):
                continue
            for k, v in entry.items():
                kind = SENSOR_KEYS.get(k)
                if kind is bool and isinstance(v, bool):
                    out.enabled = v
                elif kind is float and isinstance(v, (int, float)) and not isinstance(v, bool):
                    out.interval_s = float(v)
                elif kind is str and isinstance(v, str) and v.strip():
                    out.lhm_url = v.strip()
        try:
            out.interval_s = min(60.0, max(0.5, float(out.interval_s)))
        except (TypeError, ValueError):
            out.interval_s = 2.0
        return out

    def set_sensors_for(self, key: str, value, machine: str | None = None) -> None:
        """Set one sensor setting (``SENSOR_KEYS``) for ``machine`` (default: this one) only; ``None`` removes it
        (the shared value applies again)."""
        if key not in SENSOR_KEYS:
            raise ValueError(f"unknown sensor setting {key!r} (one of {', '.join(SENSOR_KEYS)})")
        mkey = machine_key(machine if machine is not None else _this_machine())
        entry: dict = {}
        for name, e in self.sensors.machine.items():
            if machine_key(name) == mkey and isinstance(e, dict):
                entry.update(e)
        if value is None:
            entry.pop(key, None)
        else:
            kind = SENSOR_KEYS[key]
            if kind is bool and not isinstance(value, bool):
                raise ValueError(f"{key} must be true or false")
            if kind is float:
                value = float(value)
            if kind is str:
                value = str(value).strip()
            entry[key] = value
        table = {k: v for k, v in self.sensors.machine.items() if machine_key(k) != mkey}
        if entry:
            table[mkey] = entry
        self.sensors.machine = table

    def machine_control_for(self, machine: str | None = None) -> dict:
        """``machine``'s (default: this one) DIST-7 controls: ``split`` ("auto" | "manual" | "off"), ``weight`` (the
        manual weight, 1 by default), ``pause_on_battery`` (True: a laptop's worker takes no work on battery; it
        never matters on a machine without one), ``max_cpu`` (percent, 0 = not set) and ``window`` (the hours it may
        work, "HH:MM-HH:MM" in its local time, "" = any hour; ``dist.control.parse_window``) and ``md_bench_not_now``
        (the MD benchmark version for which the Machines dock's "Not now" hid the re-run notice, 0 = never; MD-BENCH-3);
        values of the wrong type or form are ignored."""
        from .dist.control import parse_window, window_text

        out = {"split": "auto", "weight": 1.0, "pause_on_battery": True, "max_cpu": 0.0, "window": "",
               "md_bench_not_now": 0}
        entry = _machine_entry(self.dist.machine_control, machine)
        if isinstance(entry, dict):
            for k, kind in MACHINE_CONTROL_KEYS.items():
                v = entry.get(k)
                if kind is bool and isinstance(v, bool):
                    out[k] = v
                elif kind is int and isinstance(v, int) and not isinstance(v, bool) and v >= 0:
                    out[k] = v
                elif kind is float and isinstance(v, (int, float)) and not isinstance(v, bool) and v == v and v >= 0:
                    out[k] = float(v)
                elif k == "window" and isinstance(v, str):
                    with contextlib.suppress(ValueError):
                        out[k] = window_text(parse_window(v))
                elif kind is str and isinstance(v, str) and v.strip().lower() in SPLIT_MODES:
                    out[k] = v.strip().lower()
        return out

    def set_machine_control_for(self, key: str, value, machine: str | None = None) -> None:
        """Set one DIST-7 control (``MACHINE_CONTROL_KEYS``) for ``machine`` (default: this one); ``None`` removes it."""
        if key not in MACHINE_CONTROL_KEYS:
            raise ValueError(f"unknown machine control {key!r} (one of {', '.join(MACHINE_CONTROL_KEYS)})")
        kind = MACHINE_CONTROL_KEYS[key]
        if value is not None:
            if kind is bool and not isinstance(value, bool):
                raise ValueError(f"{key} must be true or false")
            if kind is int and (isinstance(value, bool) or not isinstance(value, int) or value < 0):
                raise ValueError(f"{key} must be a whole number, 0 or more")
            if kind is float:
                value = float(value)
                if not value >= 0:
                    raise ValueError(f"{key} must be 0 or more")
            if key == "window":
                from .dist.control import parse_window, window_text

                value = window_text(parse_window(value)) or None      # "none" removes the window
            elif kind is str:
                value = str(value).strip().lower()
                if value not in SPLIT_MODES:
                    raise ValueError(f"split must be one of {', '.join(SPLIT_MODES)}, not {value!r}")
        mkey = machine_key(machine if machine is not None else _this_machine())
        entry: dict = {}
        for name, e in self.dist.machine_control.items():
            if machine_key(name) == mkey and isinstance(e, dict):
                entry.update(e)
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
        table = {k: v for k, v in self.dist.machine_control.items() if machine_key(k) != mkey}
        if entry:
            table[mkey] = entry
        self.dist.machine_control = table

    def stamp_machine(self, machine: str | None, fields_changed, when: str | None = None) -> None:
        """Record that ``machine``'s entries of the per-machine tables ``fields_changed`` ("section.field") were set now
        (``dist.machine_updated``; ``load`` uses it to merge a newer entry back from a SyncThing conflict copy)."""
        from datetime import UTC, datetime

        when = when or datetime.now(UTC).isoformat(timespec="seconds")
        mkey = machine_key(machine if machine is not None else _this_machine())
        entry: dict = {}
        for name, e in self.dist.machine_updated.items():
            if machine_key(name) == mkey and isinstance(e, dict):
                entry.update(e)
        for f in fields_changed:
            entry[str(f)] = when
        table = {k: v for k, v in self.dist.machine_updated.items() if machine_key(k) != mkey}
        table[mkey] = entry
        self.dist.machine_updated = table

    def _machine_paths(self, machine: str | None = None) -> dict[str, str]:
        key = machine_key(machine if machine is not None else _this_machine())
        merged: dict[str, str] = {}
        for name, entry in self.engines.machine_paths.items():
            if machine_key(name) == key and isinstance(entry, dict):
                merged.update({str(k): str(v) for k, v in entry.items() if isinstance(v, str)})
        return merged


def _machine_entry(table: dict, machine: str | None):
    """``table``'s value for ``machine`` (default: this one), names compared by ``machine_key``; None if absent."""
    key = machine_key(machine if machine is not None else _this_machine())
    for name, value in table.items():
        if machine_key(name) == key:
            return value
    return None


#: the MD engine settings (OPENMM-1): "auto" = OpenMM where it has a usable GPU, else LAMMPS
MD_ENGINES = ("auto", "lammps", "openmm")


def machine_key(name: str) -> str:
    """Machine names compared like Tailscale MagicDNS names (lowercase, spaces and underscores as '-'): the
    same rule as ``dist.plan.norm_name``."""
    return "-".join(str(name).strip().lower().replace("_", " ").split())


def this_machine() -> str:
    """This machine's key in the per-machine settings (``machine_key`` of ``dist.profile.machine_name``)."""
    return machine_key(_this_machine())


def _this_machine() -> str:
    from .dist.profile import machine_name

    return machine_name()


#: (section, field) of the settings whose values are tables of tables (machine -> {name: value}), with the value
#: types an inner table keeps (engines: program paths; sensors: enabled, interval_s, lhm_url)
NESTED_TABLES: dict[tuple[str, str], tuple[type, ...]] = {("engines", "machine_paths"): (str,),
                                                          ("sensors", "machine"): (str, bool, int, float),
                                                          ("dist", "machine_control"): (str, bool, int, float),
                                                          ("dist", "machine_updated"): (str,)}


def _coerce(default, value, tables: tuple[type, ...] | None = None) -> tuple[bool, object]:
    """(accepted, value) for a JSON value replacing ``default``: same type, or an int where a float goes.
    ``tables``: a dict of tables (``NESTED_TABLES``) whose inner values must be of these types, instead of a dict
    of strings and numbers."""
    if isinstance(default, bool):
        return isinstance(value, bool), value
    if isinstance(default, float):
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return True, float(value)
        return False, value
    if isinstance(default, int):
        return isinstance(value, int) and not isinstance(value, bool), value
    for kind in (str, dict, list):
        if isinstance(default, kind):
            if kind is dict and isinstance(value, dict) and tables:
                return True, {str(k): {str(a): b for a, b in v.items() if isinstance(b, tables)
                                       and not (isinstance(b, float) and b != b)}
                              for k, v in value.items() if isinstance(v, dict)}
            if kind is dict and isinstance(value, dict):
                # string values (paths, lane specs, URLs) and numbers (per-element radii); nothing else
                return True, {str(k): v for k, v in value.items()
                              if isinstance(v, str) or (isinstance(v, (int, float)) and not isinstance(v, bool))}
            return isinstance(value, kind), value
    return True, value


# -------------------------------------------------------------------- location
def repo_root() -> Path | None:
    """The source checkout this module runs from, if any (has pyproject.toml and src/quantabench)."""
    here = Path(__file__).resolve()
    for parent in here.parents[:4]:
        if (parent / "pyproject.toml").is_file() and (parent / "src" / "quantabench").is_dir():
            return parent
    return None


def default_settings_dir() -> Path:
    return Path(user_config_dir(APP_NAME, appauthor=False, roaming=True))


def _read_pointer(folder: Path) -> str:
    try:
        data = json.loads((folder / POINTER_FILE).read_text(encoding="utf-8"))
        return str(data.get("settings_dir") or "").strip()
    except (OSError, ValueError, AttributeError):
        return ""


def pointer_locations() -> list[Path]:
    places = []
    root = repo_root()
    if root is not None:
        places.append(root)
    places.append(default_settings_dir())
    return places


def settings_dir() -> Path:
    env = os.environ.get(ENV_SETTINGS_DIR, "").strip()
    if env:
        return Path(os.path.expanduser(env))
    for place in pointer_locations():
        value = _read_pointer(place)
        if value:
            return Path(os.path.expanduser(value))
    return default_settings_dir()


def portable(path: str | Path) -> str:
    """Store a path with ``~`` when it is under the home folder, so it works on every machine."""
    p = Path(path).expanduser().resolve()
    home = Path.home().resolve()
    try:
        return "~/" + p.relative_to(home).as_posix()
    except ValueError:
        return str(p)


def set_settings_dir(new_dir: str | Path | None, pointer_place: Path | None = None) -> Path:
    """Point QuantaBench at ``new_dir`` ('' or None = back to the default). Copies settings.json
    into the new folder if it has none, never deletes anything. Returns the folder now in use."""
    old = settings_dir()
    place = pointer_place or (repo_root() or default_settings_dir())
    place.mkdir(parents=True, exist_ok=True)
    value = portable(new_dir) if new_dir else ""
    (place / POINTER_FILE).write_text(json.dumps({"settings_dir": value}, indent=2) + "\n", encoding="utf-8")
    new = settings_dir()
    new.mkdir(parents=True, exist_ok=True)
    if (old / SETTINGS_FILE).is_file() and not (new / SETTINGS_FILE).exists():
        (new / SETTINGS_FILE).write_text((old / SETTINGS_FILE).read_text(encoding="utf-8"), encoding="utf-8")
    return new


#: (section, field) of the settings that hold one entry per machine (machine name -> value). The file is shared
#: by every machine, so ``save`` writes only the entries this process changed and keeps the others' from disk.
PER_MACHINE_TABLES = (("engines", "machine_paths"), ("dist", "machine_lanes"), ("resources", "machine_priority"),
                      ("resources", "machine_free_threads"), ("sensors", "machine"), ("dist", "machine_control"),
                      ("dist", "machine_updated"), ("engines", "machine_md_engine"))
_AS_LOADED = "_per_machine_as_loaded"     # attribute (not a dataclass field: never written) set by load/save
_ALL_AS_LOADED = "_all_as_loaded"         # the whole file as loaded (the base of the merge on save)
#: per-machine values that ``update_machine`` sets, as "section.field" (``Settings.stamp_machine``)
MACHINE_VALUE_FIELDS = {"priority": "resources.machine_priority", "free_threads": "resources.machine_free_threads",
                        "lanes": "dist.machine_lanes", **dict.fromkeys(MACHINE_CONTROL_KEYS, "dist.machine_control")}
#: SyncThing's copy of a file two machines changed at about the same time (the other machine's change)
CONFLICT_GLOB = "settings.sync-conflict-*.json"


def _machine_tables(s: Settings) -> dict[tuple[str, str], dict]:
    return {(sec, name): {machine_key(k): copy.deepcopy(v) for k, v in getattr(getattr(s, sec), name).items()}
            for sec, name in PER_MACHINE_TABLES}


def _merge_machine_table(disk: dict, before: dict, mine: dict) -> dict:
    """The table to write: the file's entries, with the machines whose entry this process changed (``before`` is
    the table as loaded, ``mine`` as it is now; added, changed or removed) taken from ``mine``."""
    out = {machine_key(k): v for k, v in disk.items()}
    mine = {machine_key(k): v for k, v in mine.items()}
    for key in set(before) | set(mine):
        if before.get(key) != mine.get(key):
            if key in mine:
                out[key] = mine[key]
            else:
                out.pop(key, None)
    return out


def conflict_copies(folder: Path | None = None) -> list[Path]:
    """SyncThing conflict copies of settings.json in the settings folder (``settings.sync-conflict-<date>-<time>-
    <device>.json``): what one machine wrote while the other machine's change had not arrived yet."""
    folder = settings_dir() if folder is None else Path(folder)
    try:
        return sorted(folder.glob(CONFLICT_GLOB))
    except OSError:
        return []


def _stamp(s: Settings, machine: str, field_name: str) -> str:
    entry = _machine_entry(s.dist.machine_updated, machine)
    value = entry.get(field_name) if isinstance(entry, dict) else None
    return value if isinstance(value, str) else ""


def _recover_conflicts(s: Settings, folder: Path) -> list[str]:
    """Merge into ``s`` the per-machine entries of SyncThing conflict copies that were set later than ``s``'s
    (``dist.machine_updated``): the change of the machine that lost the conflict is kept, not dropped. Returns one
    line per recovered entry ("bench-pc resources.machine_priority from settings.sync-conflict-...json")."""
    out: list[str] = []
    for copy_path in conflict_copies(folder):
        try:
            other = Settings.from_dict(json.loads(copy_path.read_text(encoding="utf-8")))
        except (OSError, ValueError):
            continue
        for machine, stamps in other.dist.machine_updated.items():
            if not isinstance(stamps, dict):
                continue
            for field_name, when in stamps.items():
                if not isinstance(when, str) or when <= _stamp(s, machine, field_name):
                    continue
                sec, _, name = field_name.partition(".")
                if (sec, name) not in PER_MACHINE_TABLES:
                    continue
                theirs = getattr(getattr(other, sec), name)
                mkey = machine_key(machine)
                table = {k: v for k, v in getattr(getattr(s, sec), name).items() if machine_key(k) != mkey}
                value = _machine_entry(theirs, machine)
                if value is not None:
                    table[mkey] = copy.deepcopy(value)
                setattr(getattr(s, sec), name, table)
                s.stamp_machine(machine, [field_name], when)
                out.append(f"{machine} {field_name} from {copy_path.name}")
    return out


def load() -> Settings:
    """The settings (defaults where the file has none). Per-machine values that a SyncThing conflict copy holds in a
    newer version (``_recover_conflicts``) are merged in; ``recovered_conflicts`` on the result lists them, and the
    next ``save`` writes them into settings.json."""
    folder = settings_dir()
    path = folder / SETTINGS_FILE
    try:
        s = Settings.from_dict(json.loads(path.read_text(encoding="utf-8")))
    except (OSError, ValueError):   # FileNotFoundError included: defaults
        s = Settings()
    setattr(s, _AS_LOADED, _machine_tables(s))
    setattr(s, _ALL_AS_LOADED, copy.deepcopy(s.to_dict()))
    s.recovered_conflicts = _recover_conflicts(s, folder) if path.is_file() else []   # not a field: never written
    return s


_MISSING = object()


def _merge3(base, mine, disk):
    """Three-way merge of one value: what this process changed since it loaded (``mine`` != ``base``) wins, the rest
    comes from the file as it is now (``disk``). Dicts merge key by key, other values whole."""
    if mine == base:
        return disk
    if isinstance(mine, dict) and isinstance(base, dict) and isinstance(disk, dict):
        out = dict(disk)
        for k in set(base) | set(mine):
            if k not in mine:
                out.pop(k, None)
                continue
            got = _merge3(base.get(k, _MISSING), mine[k], disk.get(k, _MISSING))
            if got is _MISSING:
                out.pop(k, None)
            else:
                out[k] = got
        return out
    return mine


def save(settings: Settings) -> Path:
    """Write ``settings``, merged with the file as it is now, and only when that changes the file.

    Settings that came from ``load`` write only what this process changed since: the per-machine tables
    (``PER_MACHINE_TABLES``) entry by entry (an entry this process did not change is taken from the file, so a GUI
    that stayed open for hours does not write back its old copy of another machine's CREST path or lanes), every
    other value key by key (``_merge3``). A save that would leave the file as it is does not write it: the GUI saves
    at every Run, and two machines writing the synced file within a minute make SyncThing keep only one version.
    Settings made in code (no ``load``) are written as they are."""
    folder = settings_dir()
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / SETTINGS_FILE
    before = getattr(settings, _AS_LOADED, None)
    base_all = getattr(settings, _ALL_AS_LOADED, None)
    disk_text = None
    if path.is_file():
        try:
            disk_text = path.read_text(encoding="utf-8")
        except OSError:
            disk_text = None
    if before is not None and disk_text is not None:
        try:
            disk_settings = Settings.from_dict(json.loads(disk_text))
        except ValueError:
            disk_settings = None
        if disk_settings is not None:
            disk = _machine_tables(disk_settings)
            tables = {(sec, name): getattr(getattr(settings, sec), name) for sec, name in PER_MACHINE_TABLES}
            if base_all is not None:
                fresh = Settings.from_dict(_merge3(base_all, settings.to_dict(), disk_settings.to_dict()))
                for f in fields(Settings):
                    setattr(settings, f.name, getattr(fresh, f.name))
            for (sec, name), mine in tables.items():
                setattr(getattr(settings, sec), name,
                        _merge_machine_table(disk[(sec, name)], before.get((sec, name), {}), mine))
    text = json.dumps(settings.to_dict(), indent=2) + "\n"
    if text != disk_text:
        tmp = path.with_suffix(".json.tmp")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)
    setattr(settings, _AS_LOADED, _machine_tables(settings))
    setattr(settings, _ALL_AS_LOADED, copy.deepcopy(settings.to_dict()))
    return path


def update_machine(machine: str | None = None, **values) -> Settings:
    """Set per-machine values of ``machine`` (default: this one) in the settings file right away: a fresh ``load``,
    the change, ``save`` (milliseconds between the read and the write), each change stamped for the SyncThing
    conflict merge. Keys: ``priority``, ``free_threads`` (None or "default" = back to the shared default),
    ``lanes`` ("" or None = the shared default) and the ``MACHINE_CONTROL_KEYS`` (None removes one). Returns the
    settings as saved. The Machines dock and ``quantabench-cli machines set`` use it; a running worker reads the new
    values at its next check (``dist.control``)."""
    unknown = sorted(set(values) - set(MACHINE_VALUE_FIELDS))
    if unknown:
        raise ValueError(f"unknown machine value(s) {', '.join(unknown)} (known: {', '.join(MACHINE_VALUE_FIELDS)})")
    name = machine_key(machine if machine is not None else _this_machine())
    s = load()
    changed: list[str] = []
    for key, value in values.items():
        if key == "priority":
            s.set_priority_for(value, name)
        elif key == "free_threads":
            s.set_free_threads_for(value, name)
        elif key == "lanes":
            spec = str(value or "").strip()
            if spec:
                s.set_lanes_for(spec, name)
            else:
                s.dist.machine_lanes = {k: v for k, v in s.dist.machine_lanes.items() if machine_key(k) != name}
        else:
            s.set_machine_control_for(key, value, name)
        changed.append(MACHINE_VALUE_FIELDS[key])
    if changed:
        s.stamp_machine(name, sorted(set(changed)))
        save(s)
    return s
