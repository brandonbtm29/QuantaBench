"""Do the repeats of a liquid agree? (MD-REPEATS-1) The runs of the same liquid side by side, and what differs between them.

    c = compare(["runs/ether_r1", "runs/ether_r2"])     # or folders that hold runs (a campaign's ``runs``)
    print(format_text(c))                                # format_markdown(c), to_json(c)

Runs are **repeats** when they share the molecule (the InChIKey of the SMILES as given), the force field, the temperature and the
box (lateral edge, and molecules within ``MOLECULES_REL``: a build that sets the count from its own density estimate often ends one
or two molecules away from its twin). Each group gets one table: every run's σ, density, interface width, speed and seed. Then the
flags, each between two runs:

* **density**: the slab's plateau densities differ by more than ``DENSITY_REL`` (0.3 %) and by more than ``DENSITY_K`` (4) combined
  standard errors, whichever is larger.
* **sigma**: σ differs by more than ``SIGMA_K`` (3) combined standard errors. σ and its error are the ones a campaign pools
  (``dist.campaign.sigma_of``); the group's pooled value with its Birge ratio (``dist.campaign.pool``) stands under the table.
* **isomer**: the molecules that were built are not the same stereoisomers. Read from the geometry of the start structure
  (``system.data``), so a SMILES that leaves cis/trans open is caught when one build came out cis and another trans. Mirror images
  count as the same liquid.
* **torsion**: a backbone torsion (``md.liquid_structure.torsions``: heavy atoms, one per central bond, not in a ring) whose states
  at the END (``slab_final.data``; cis under 30°, gauche 30 to 120°, trans over 120°) differ between two runs by more than
  ``TORSION_TV`` (0.3) in total variation. The text says whether the two runs also started in different conformers there, which is
  the usual cause: a torsion that never changed state in the whole run. Not compared between two runs with the isomer flag.
* **seed**: two runs with the same seed are one run twice.

Settings that differ between the runs of a group (time step, multiple time stepping, cutoff, precision, versions, lengths) are
listed apart, so that a difference that was meant is seen as one.

Nothing is written into the run folders. Reading the two structure files takes about 0.3 s per file for 10,000 atoms; ``Cache``
keeps what they said (a campaign's status uses one per machine).
"""

from __future__ import annotations

import json
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import sim

DENSITY_REL = 0.003                 # two densities may differ by this share ...
DENSITY_K = 4.0                     # ... or by this many combined standard errors, whichever is larger
SIGMA_K = 3.0                       # combined standard errors between two σ
TORSION_TV = 0.3                    # total variation between two runs' torsion states
ISOMER_TV = 0.05                    # ... and between the isomers their boxes hold
MOLECULES_REL = 0.02                # boxes whose molecule counts are this close are one size
STATES = ("cis", "gauche", "trans")
STATE_EDGES = (30.0, 120.0)         # degrees of |φ| between them
START_FILE, END_FILE = "system.data", "slab_final.data"
KINDS = {"density": "Density", "sigma": "Surface tension", "isomer": "Isomer", "torsion": "Torsion", "seed": "Seed", "group": "Not repeats"}


class RepeatsError(ValueError):
    """A folder that is not a liquid slab."""


# ------------------------------------------------------------------------------------------------ one run
@dataclass
class Run:
    """What one run folder says about itself."""

    folder: str
    name: str
    liquid: str
    smiles: str
    key: str                                   # the molecule's InChIKey (the SMILES when it has none)
    forcefield: str
    temperature_K: float | None
    n_molecules: int | None
    lateral_A: float | None
    seed: int | None
    finished: bool
    sigma: float | None = None
    sigma_se: float | None = None
    sigma_source: str = ""
    sigma_test_area: float | None = None
    density: float | None = None               # the slab's plateau
    density_se: float | None = None
    bulk_density: float | None = None
    bulk_density_se: float | None = None
    width_10_90_A: float | None = None
    ns_day: float | None = None
    production_ns: float | None = None
    conformers: int = 1
    isomers: dict[str, int] | None = None      # isomeric SMILES -> molecules; None when the molecule has no stereo
    isomer_source: str = ""
    torsions: list[dict] = field(default_factory=list)
    settings: dict[str, str] = field(default_factory=dict)
    failed_checks: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def group(self) -> tuple:
        """What repeats share exactly; the molecule count is compared in ``_groups``."""
        return (self.key, self.forcefield, None if self.temperature_K is None else round(self.temperature_K, 2),
                None if self.lateral_A is None else round(self.lateral_A, 1))


def _num(x) -> float | None:
    return float(x) if isinstance(x, int | float) and not isinstance(x, bool) and math.isfinite(x) else None


def _g(x) -> str:
    return "" if x is None else f"{x:g}" if isinstance(x, float) else str(x)


def _ff_options(meta: Mapping) -> dict:
    """The force field's options of a folder, without when a LigParGen result was made, its header line and where it was kept: the same result read from the cache on
    one computer and made on another is the same model."""
    out = dict((meta.get("forcefield") or {}).get("options") or {})
    if isinstance(out.get("ligpargen"), dict):
        out["ligpargen"] = {k: v for k, v in out["ligpargen"].items() if k not in ("cache", "cache_entry", "stored", "stored_by", "generated", "header")}
        if not out.get("wj_lj"):                          # no atom took W&J's Lennard-Jones: LigParGen's model as it is
            out.pop("wj_lj", None)
    return out


def _settings(f, result: Mapping) -> dict[str, str]:
    """The settings worth a line when they differ, as text."""
    cfg, meta = f.cfg, f.meta
    builds = [b for b in f.builds() if b]

    def of(key: str) -> str:
        return ", ".join(dict.fromkeys(str(b[key]) for b in builds if b.get(key)))

    mts = int(cfg.get("mts_every") or 1)
    start = meta.get("start") or {}
    anneal = cfg.get("anneal_temperature")
    out = {
        "Time step (fs)": _g(_num(result.get("timestep_fs")) or _num(cfg.get("timestep"))),
        "Multiple time stepping": f"slow forces every {mts} steps ({cfg.get('mts_split') or 'nonbonded'})" if mts > 1 else "off",
        "Dispersion": str(cfg.get("dispersion") or ""),
        "Cutoff (Å)": _g(_num(result.get("cutoff_A")) or _num(cfg.get("cutoff"))),
        "Coulomb accuracy": _g(_num(cfg.get("kspace_accuracy"))),
        "Engine": " ".join(x for x in (f.engine, of("version")) if x),
        "Platform": of("platform"),
        "Precision": of("precision"),
        "σ samples' precision": str((result.get("sigma") or {}).get("sigma_precision") or ""),
        "σ estimator": str(result.get("sigma_estimator") or ""),
        "Built with": str(meta.get("generator") or ""),
        "Analyzed with": str(result.get("generator") or ""),
        "Code (campaign)": str((sim.read_json(Path(f.folder) / "campaign_run.json") or {}).get("code") or ""),
        "Bulk (ns)": _g(_num(cfg.get("bulk_ns"))),
        "Settle (ns)": _g(_num(cfg.get("settle_ns"))),
        "Production (ns)": _g(_num(cfg.get("production_ns"))),
        "Vacuum (Å)": _g(_num(cfg.get("vacuum"))),
        "Thermostat": (f"Langevin, {_g(_num(cfg.get('friction')))} per ps" if f.engine == "openmm" else
                       f"Nosé-Hoover, {_g(_num(cfg.get('tdamp')))} fs"),
        "Packing": str(meta.get("packing") or ""),
        "Orientation at the start": str(cfg.get("orientation") or ""),
        "Conformers at the start": str((start.get("conformers") or {}).get("n") or cfg.get("conformers") or 1),
        "Conformers from": str(cfg.get("conformers_from") or ""),
        "Melt and cool (K)": _g(_num(anneal)) if anneal else "off",
        "Force field changes": json.dumps((f.molecule.get("overrides") or {}), sort_keys=True) if f.molecule.get("overrides") else "",
        "Force field options": json.dumps(_ff_options(meta), sort_keys=True),
    }
    return {k: v for k, v in out.items() if v not in ("", "{}")}


def read(folder: str | Path, cache: Cache | None = None, structure: bool = True) -> Run:
    """The facts of one liquid-slab folder; ``RepeatsError`` for anything else. ``structure``: also read the start and end
    structures (the isomers and the torsions' states)."""
    from ..dist.campaign import sigma_of
    from . import write_up as W
    from .forcefield import short_label
    from .own_runs import _key

    folder = Path(folder)
    try:
        f = W.read(folder)
    except W.WriteUpError as exc:
        raise RepeatsError(str(exc)) from exc
    if f.kind != W.SLAB:
        raise RepeatsError(f"{folder}: a {f.kind} run; repeats are compared for liquid slabs")
    r = f.result or {}
    cfg = f.cfg
    box = r.get("box_A") or []
    lateral = math.sqrt(float(box[0]) * float(box[1])) if len(box) >= 2 and box[0] and box[1] else None
    asked = _num(cfg.get("lateral"))
    start = (f.meta.get("start") or {}).get("conformers") or {}
    run = Run(folder=str(folder), name=folder.name, liquid=f.name, smiles=f.smiles, key=_key(f.smiles) or f.smiles or f.name,
              forcefield=short_label(f.molecule), temperature_K=_num(cfg.get("temperature")),
              n_molecules=int(f.meta["n_molecules"]) if f.meta.get("n_molecules") else None,
              # the edge that was asked for tells boxes apart; the edge as it ran moves by a fraction of an Å between repeats
              lateral_A=asked if asked else (round(lateral) if lateral else None),
              seed=int(cfg["seed"]) if cfg.get("seed") is not None else None, finished=W.finished(folder),
              conformers=int(start.get("n") or cfg.get("conformers") or 1))
    if r:
        main = r.get("sigma") or {}
        try:
            s, se, prec = sigma_of(r)
        except (TypeError, ValueError):              # a σ without its error
            s, se, prec = None, None, str(main.get("sigma_precision") or "")
        if s is None and _num(main.get("mean_mN_m")) is not None:
            s, se = _num(main.get("mean_mN_m")), _num(main.get("sem_mN_m"))
            if prec == "single":
                run.notes.append("σ is the single-precision samples' mean: the frame check has not run yet")
            run.sigma_source = "on the fly, unchecked" if prec == "single" else str(r.get("sigma_estimator") or "")
        else:
            run.sigma_source = "on the fly minus the frame check's offset" if prec == "single" else str(r.get("sigma_estimator") or "")
        run.sigma, run.sigma_se = s, se
        run.sigma_test_area = _num((r.get("sigma_test_area") or {}).get("mean_mN_m"))
        dens, bulk = r.get("density") or {}, r.get("bulk") or {}
        run.density, run.density_se = _num(dens.get("plateau_g_cm3")), _num(dens.get("plateau_sem_g_cm3"))
        run.bulk_density, run.bulk_density_se = _num(bulk.get("density_g_cm3")), _num(bulk.get("sem_g_cm3"))
        run.width_10_90_A = _num((dens.get("tanh_fit") or {}).get("width_10_90"))
        run.ns_day = _num((r.get("performance_ns_day") or {}).get("slab"))
        run.production_ns = _num(main.get("production_ns"))
        run.failed_checks = [str(c.get("check")) for c in r.get("checks") or [] if c.get("ok") is False and not c.get("warn")]
    else:
        run.notes.append("no surface_tension.json yet (md surface-tension writes it)")
    run.settings = _settings(f, r)
    if structure:
        s = cache.get(folder) if cache is not None else None
        if s is None:
            s = read_structure(folder, f.meta)
            if cache is not None:
                cache.put(folder, s)
        run.isomers, run.isomer_source, run.torsions = s.get("isomers"), s.get("isomer_source", ""), s.get("torsions") or []
        run.notes += s.get("notes") or []
    return run


# ------------------------------------------------------------------------------------------------ the structures
def whole(x: np.ndarray, bonds: Iterable[Sequence], box: np.ndarray) -> np.ndarray:
    """``x`` (molecules, atoms, 3) with every molecule in one piece: each atom the nearest image of its bonded neighbour."""
    x = np.array(x, dtype=float)
    nb: dict[int, list[int]] = {}
    for b in bonds:
        nb.setdefault(int(b[0]), []).append(int(b[1]))
        nb.setdefault(int(b[1]), []).append(int(b[0]))
    seen: set[int] = set()
    for first in range(x.shape[1]):
        if first in seen:
            continue
        seen.add(first)
        todo = [first]
        while todo:
            i = todo.pop()
            for j in nb.get(i, ()):
                if j not in seen:
                    d = x[:, j] - x[:, i]
                    x[:, j] = x[:, i] + d - box * np.round(d / box)
                    seen.add(j)
                    todo.append(j)
    return x


def molecules(path: str | Path, tm, n_mol: int) -> np.ndarray:
    """The coordinates in a LAMMPS data file of ``n_mol`` copies of ``tm`` as (molecules, atoms, 3), every molecule whole."""
    from . import openmm_engine as OE
    from .isotropy import _equal_molecules

    model = OE.load_model(path)
    na = len(tm.elements)
    if _equal_molecules(model.mol) != n_mol or model.n_atoms != n_mol * na:
        raise RepeatsError(f"{Path(path).name}: not {n_mol} molecules of {na} atoms")
    return whole(model.positions.reshape(n_mol, na, 3), tm.bonds, model.box_len)


def states(x: np.ndarray, alike: Sequence[Sequence[int]]) -> list[float]:
    """The shares of cis, gauche and trans of one torsion over every molecule of ``x`` and every copy of it in the molecule."""
    from .liquid_structure import dihedral

    phi = np.abs(np.concatenate([dihedral(x, t) for t in alike]))
    count = np.histogram(phi, [0.0, *STATE_EDGES, 180.0 + 1e-9])[0]
    return [float(c) / max(1, len(phi)) for c in count]


def torsion_types(tm, atoms: Sequence[int]) -> str:
    """The torsion by the force field's atom classes ("CT-CT-CT-OS"), as its dihedral term names them; by element without one."""
    want = tuple(int(a) for a in atoms)
    for d in tm.dihedrals:
        if tuple(d[:4]) == want:
            return str(d[4])
        if tuple(d[:4]) == want[::-1]:
            head, _, core = str(d[4]).rpartition(" ")              # "pfe OS-CF-CF-CF": the words before the classes stay in front
            return (head + " " if head else "") + "-".join(reversed(core.split("-")))
    return "-".join(tm.elements[a] for a in want)


def has_stereo(smiles: str) -> bool:
    """Whether the molecule can be built as more than one stereoisomer or is written as one of several."""
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles or "")
        return mol is not None and bool(Chem.FindPotentialStereo(mol))
    finally:
        del quiet


def built_isomers(tm, x: np.ndarray) -> dict[str, int] | None:
    """{isomeric SMILES: molecules} of the molecules in ``x``, their stereo read from the coordinates; None when the typed
    molecule's atoms are not in its SMILES' order."""
    from rdkit import Chem, rdBase

    from .liquid_structure import _rd

    mol = _rd(tm)
    if mol is None:
        return None
    mol.RemoveAllConformers()
    mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()), assignId=True)
    conf = mol.GetConformer()
    out: dict[str, int] = {}
    quiet = rdBase.BlockLogs()
    try:
        for one in x:
            conf.SetPositions(np.ascontiguousarray(one, dtype=float))
            Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
            smi = Chem.MolToSmiles(Chem.RemoveHs(mol))
            out[smi] = out.get(smi, 0) + 1
    finally:
        del quiet
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def canonical(isomers: Mapping[str, int]) -> dict[str, int]:
    """The same isomers under RDKit's canonical SMILES, so that two ways of writing one isomer are one key."""
    from rdkit import Chem

    out: dict[str, int] = {}
    for smi, n in isomers.items():
        mol = Chem.MolFromSmiles(smi)
        key = Chem.MolToSmiles(mol) if mol is not None else smi
        out[key] = out.get(key, 0) + int(n)
    return out


def mirrored(isomers: Mapping[str, int]) -> dict[str, int]:
    """The same box in a mirror: every stereocentre inverted (double bonds stay)."""
    from rdkit import Chem

    out: dict[str, int] = {}
    for smi, n in isomers.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            out[smi] = out.get(smi, 0) + n
            continue
        for a in mol.GetAtoms():
            a.InvertChirality()
        key = Chem.MolToSmiles(mol)
        out[key] = out.get(key, 0) + n
    return out


def isomer_distance(a: Mapping[str, int], b: Mapping[str, int]) -> float:
    """Total variation between the isomers of two boxes, the smaller of ``b`` as it is and in a mirror."""
    def tv(p: Mapping[str, int], q: Mapping[str, int]) -> float:
        np_, nq = max(1, sum(p.values())), max(1, sum(q.values()))
        return 0.5 * sum(abs(p.get(k, 0) / np_ - q.get(k, 0) / nq) for k in {*p, *q})

    a = canonical(a)
    return min(tv(a, canonical(b)), tv(a, mirrored(b)))


def _recorded_isomers(meta: Mapping, n_mol: int) -> dict[str, int] | None:
    """Isomeric SMILES a build wrote down: ``start.stereo.built_smiles`` (STEREO-1: every molecule is that isomer), or
    ``start.isomers`` ({SMILES: molecules})."""
    start, mol = meta.get("start") or {}, meta.get("molecule") or {}
    many = start.get("isomers")
    if isinstance(many, Mapping) and many:
        return {str(k): int(v) for k, v in many.items()}
    one = (start.get("stereo") or mol.get("stereo") or {}).get("built_smiles")
    return {str(one): int(n_mol)} if isinstance(one, str) and one else None


def read_structure(folder: str | Path, meta: Mapping | None = None) -> dict:
    """{"isomers", "isomer_source", "torsions": [{"torsion", "types", "alike", "start": [cis, gauche, trans], "end": the same or
    None}], "notes"} of a liquid-slab folder, from its start and end structures."""
    from .forcefield import TypedMolecule
    from .liquid_structure import torsions

    folder = Path(folder)
    meta = meta if meta is not None else (sim.read_json(folder / "liquid_setup.json") or {})
    out: dict = {"isomers": None, "isomer_source": "", "torsions": [], "notes": []}
    if not meta.get("molecule") or not meta.get("n_molecules"):
        raise RepeatsError(f"{folder}: not a liquid slab folder")
    tm = TypedMolecule.from_dict(meta["molecule"])
    n_mol = int(meta["n_molecules"])
    stereo = has_stereo(tm.smiles)
    recorded = _recorded_isomers(meta, n_mol) if stereo else None
    tors = torsions(tm)
    if not tors and not stereo:
        return out
    x = {}
    for which, name in (("start", START_FILE), ("end", END_FILE)):
        path = folder / name
        if not path.is_file():
            if which == "start":
                out["notes"].append(f"no {name}: the start's torsions are unknown" + ("" if recorded or not stereo else ", and the built isomer"))
            continue
        try:
            x[which] = molecules(path, tm, n_mol)
        except (RepeatsError, OSError, ValueError, KeyError, IndexError) as exc:
            out["notes"].append(f"{name} cannot be read ({str(exc)[:120]})")
    if stereo:
        if "start" in x:                        # what the box holds; the record is what the build meant to make
            out["isomers"] = built_isomers(tm, x["start"])
            out["isomer_source"] = f"the geometry in {START_FILE}"
            if out["isomers"] is None and not recorded:
                out["notes"].append("the built isomer is unknown: the atoms are not in the SMILES' order")
        if out["isomers"] is None and recorded:
            out["isomers"], out["isomer_source"] = recorded, "liquid_setup.json"
    for label, alike in tors:
        out["torsions"].append({"torsion": label, "types": torsion_types(tm, alike[0]), "alike": len(alike),
                                "start": states(x["start"], alike) if "start" in x else None,
                                "end": states(x["end"], alike) if "end" in x else None})
    return out


class Cache:
    """What ``read_structure`` said about each folder, kept in one JSON file and used again while the folder's structure files are
    unchanged. One writer per file: a campaign keeps one per machine."""

    FILES = (START_FILE, END_FILE, "liquid_setup.json")

    def __init__(self, path: str | Path | None = None):
        self.path = Path(path) if path else None
        self.data: dict[str, dict] = {}
        self.changed = False
        if self.path is not None and self.path.is_file():
            d = sim.read_json(self.path) or {}
            self.data = {k: v for k, v in d.items() if isinstance(v, dict) and "stamp" in v and "structure" in v}

    @classmethod
    def stamp(cls, folder: Path) -> list:
        out = []
        for n in cls.FILES:
            try:
                st = (folder / n).stat()
                out.append([st.st_size, int(st.st_mtime)])
            except OSError:
                out.append(None)
        return out

    def get(self, folder: Path) -> dict | None:
        hit = self.data.get(Path(folder).name)
        return hit["structure"] if hit and hit["stamp"] == self.stamp(Path(folder)) else None

    def put(self, folder: Path, structure: dict) -> None:
        self.data[Path(folder).name] = {"stamp": self.stamp(Path(folder)), "structure": structure}
        self.changed = True

    def save(self) -> None:
        if self.path is not None and self.changed:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            sim.write_json_atomic(self.path, self.data)
            self.changed = False


# ------------------------------------------------------------------------------------------------ the comparison
def _pct(x: float) -> str:
    return f"{100 * x:.0f} %"


def _states_text(p: Sequence[float]) -> str:
    """"97 % trans, 3 % gauche": the states that hold anything, the largest first."""
    return ", ".join(f"{_pct(v)} {s}" for v, s in sorted(zip(p, STATES, strict=True), reverse=True) if v >= 0.005) or "nothing"


def _tv(p: Sequence[float], q: Sequence[float]) -> float:
    return 0.5 * sum(abs(a - b) for a, b in zip(p, q, strict=True))


def _isomers_text(iso: Mapping[str, int]) -> str:
    if len(iso) == 1:
        return next(iter(iso))
    return ", ".join(f"{n} x {s}" for s, n in iso.items())


def density_of(r: Run, plateau: bool) -> tuple[float | None, float | None]:
    return (r.density, r.density_se) if plateau else (r.bulk_density, r.bulk_density_se)


def pair_flags(a: Run, b: Run, plateau: bool = True) -> list[dict]:
    """What differs between two repeats (see the module's docstring). ``plateau``: compare the slabs' plateau densities, else
    the bulk stage's."""
    out = []

    def flag(kind: str, text: str, **more) -> None:
        out.append({"kind": kind, "runs": [a.name, b.name], "text": text, **more})

    (da, sa), (db, sb) = density_of(a, plateau), density_of(b, plateau)
    if da and db:
        diff, mean = abs(da - db), 0.5 * (da + db)
        se = math.hypot(sa or 0.0, sb or 0.0)
        limit = max(DENSITY_REL * mean, DENSITY_K * se)
        if diff > limit:
            flag("density", f"The density differs by {100 * diff / mean:.2f} % between {a.name} and {b.name} ({da:.4f} and {db:.4f} "
                            f"g/cm³). Repeats may differ by {100 * limit / mean:.2f} %.", relative=diff / mean, limit=limit / mean)
    if a.sigma is not None and b.sigma is not None:
        se = math.hypot(a.sigma_se or 0.0, b.sigma_se or 0.0)
        diff = abs(a.sigma - b.sigma)
        if diff > SIGMA_K * se:
            times = f"{diff / se:.1f} combined standard errors" if se > 0 else "with no error bars to judge it by"
            flag("sigma", f"The surface tension differs by {diff:.2f} mN/m between {a.name} and {b.name} ({a.sigma:.2f} and "
                          f"{b.sigma:.2f}): {times}. Repeats may differ by {SIGMA_K:g}.", difference=diff, combined_se=se)
    if a.isomers and b.isomers:
        d = isomer_distance(a.isomers, b.isomers)
        if d > ISOMER_TV:
            flag("isomer", f"{a.name} and {b.name} hold different isomers: {_isomers_text(a.isomers)} against {_isomers_text(b.isomers)}. "
                           "The SMILES leaves the stereo open, so each build chose one. Write the isomer into the SMILES.", distance=d)
    # two isomers are two molecules: that a side chain sits differently on each says nothing about the runs
    tb = {t["torsion"]: t for t in b.torsions} if not any(f["kind"] == "isomer" for f in out) else {}
    for t in a.torsions:
        u = tb.get(t["torsion"])
        if u is None or t.get("end") is None or u.get("end") is None:
            continue
        end = _tv(t["end"], u["end"])
        if end <= TORSION_TV:
            continue
        began = _tv(t["start"], u["start"]) if t.get("start") and u.get("start") else None
        name = f"{t['types']} ({t['torsion']})"
        if began is not None and began > TORSION_TV:
            why = (f"The two runs started in different conformers ({_states_text(t['start'])} against {_states_text(u['start'])}) and "
                   "this torsion did not mix in the run. They are two liquids, not two samples of one.")
        elif began is not None:
            why = "The two runs started alike there, so one of them changed: look at its frames."
        else:
            why = "The start structures were not read."
        flag("torsion", f"Torsion {name} ends differently in {a.name} and {b.name}: {_states_text(t['end'])} against "
                        f"{_states_text(u['end'])}. {why}", torsion=t["torsion"], types=t["types"], end_tv=end, start_tv=began)
    if a.seed is not None and a.seed == b.seed:
        flag("seed", f"{a.name} and {b.name} have the same seed ({a.seed}): they are not independent.")
    return out


def _isomer_letters(runs: Sequence[Run]) -> dict[str, tuple[dict[str, int], list[str]]]:
    """{"A": (its isomers, the runs that hold them), "B": ...} when the runs of a group do not all hold the same isomers; a box is
    "the same" within ``ISOMER_TV``, mirror images included."""
    kinds: list[tuple[dict[str, int], list[str]]] = []
    for r in runs:
        if not r.isomers:
            continue
        for iso, names in kinds:
            if isomer_distance(iso, r.isomers) <= ISOMER_TV:
                names.append(r.name)
                break
        else:
            kinds.append((r.isomers, [r.name]))
    return {chr(ord("A") + i): k for i, k in enumerate(kinds[:26])} if len(kinds) > 1 else {}


def differences(runs: Sequence[Run]) -> list[dict]:
    """[{"setting", "values": {run: text}}] for the settings that are not the same in every run."""
    names = list(dict.fromkeys(k for r in runs for k in r.settings))
    out = []
    for k in names:
        values = {r.name: r.settings.get(k, "") for r in runs}
        if len(set(values.values())) > 1:
            out.append({"setting": k, "values": values})
    return out


def _unique_names(runs: Sequence[Run]) -> None:
    """Folder names tell the runs apart; two with one name get their parent folder in front."""
    seen: dict[str, int] = {}
    for r in runs:
        seen[r.name] = seen.get(r.name, 0) + 1
    for r in runs:
        if seen[r.name] > 1:
            r.name = f"{Path(r.folder).parent.name}/{r.name}"


def _groups(runs: Sequence[Run]) -> list[list[Run]]:
    """The runs that are repeats of each other. Within one liquid, state and edge the counts are taken in order, and a new group
    starts where a count is more than ``MOLECULES_REL`` above the group's smallest."""
    same: dict[tuple, list[Run]] = {}
    for r in runs:
        same.setdefault(r.group, []).append(r)
    out: list[list[Run]] = []
    for members in same.values():
        sizes: list[list[Run]] = []
        for r in sorted(members, key=lambda r: r.n_molecules or 0):
            if sizes and (r.n_molecules or 0) <= (sizes[-1][0].n_molecules or 0) * (1 + MOLECULES_REL):
                sizes[-1].append(r)
            else:
                sizes.append([r])
        out += sizes
    return out


def compare_runs(runs: Sequence[Run]) -> dict:
    """The groups of repeats among ``runs`` with their flags (``compare`` reads the folders first)."""
    from ..dist.campaign import pool

    runs = list(runs)
    _unique_names(runs)
    out = []
    for members in _groups(runs):
        members.sort(key=lambda r: r.name)
        plateau = all(r.density is not None for r in members if r.sigma is not None or r.bulk_density is not None)
        flags = [f for i, a in enumerate(members) for b in members[i + 1:] for f in pair_flags(a, b, plateau)]
        first = members[0]
        counts = [r.n_molecules for r in members if r.n_molecules]
        g = {"liquid": first.liquid, "smiles": first.smiles, "forcefield": first.forcefield, "temperature_K": first.temperature_K,
             "n_molecules": min(counts, default=None), "n_molecules_max": max(counts, default=None), "lateral_A": first.lateral_A,
             "density_from": "plateau" if plateau else "bulk",
             "runs": [asdict(r) for r in members], "flags": flags, "differences": differences(members),
             "pooled": pool((r.sigma, r.sigma_se) for r in members), "flagged_runs": sorted({n for f in flags for n in f["runs"]})}
        letters = _isomer_letters(members)
        if letters:
            g["isomers"] = {k: _isomers_text(v) for k, (v, _names) in letters.items()}
            for r in g["runs"]:
                r["isomer_label"] = next((k for k, (_v, names) in letters.items() if r["name"] in names), "")
        dens = [density_of(r, plateau)[0] for r in members]
        dens = [d for d in dens if d]
        if len(dens) > 1:
            g["density_spread"] = (max(dens) - min(dens)) / (sum(dens) / len(dens))
        out.append(g)
    out.sort(key=lambda g: (g["liquid"].lower(), g["n_molecules"] or 0))
    return {"groups": out, "runs": len(runs), "flags": sum(len(g["flags"]) for g in out),
            "limits": {"molecules_relative": MOLECULES_REL, "density_relative": DENSITY_REL, "density_combined_se": DENSITY_K, "sigma_combined_se": SIGMA_K,
                       "torsion_total_variation": TORSION_TV, "states_deg": {"cis": [0, STATE_EDGES[0]], "gauche": list(STATE_EDGES),
                                                                            "trans": [STATE_EDGES[1], 180]}}}


def find_runs(paths: Iterable[str | Path]) -> list[Path]:
    """The liquid folders named by ``paths``: each one itself, or the runs one or two levels below it."""
    from . import write_up as W

    out: list[Path] = []
    for p in paths:
        out += [f for f in W.find_runs(Path(p).expanduser()) if f not in out]
    return out


def compare(paths: Iterable[str | Path], *, cache: Cache | None = None, structure: bool = True, progress=None, should_stop=None) -> dict:
    """Read the run folders under ``paths`` and compare the repeats among them. Folders that are not liquid slabs are listed
    under "skipped". ``progress(i, n)`` is called before each folder is read."""
    folders = find_runs(paths)
    runs, skipped = [], []
    for i, d in enumerate(folders):
        if should_stop is not None and should_stop():
            raise RepeatsError("stopped")
        if progress is not None:
            progress(i, len(folders))
        try:
            runs.append(read(d, cache, structure))
        except RepeatsError as exc:
            skipped.append({"folder": str(d), "why": str(exc)})
    if progress is not None:
        progress(len(folders), len(folders))
    if cache is not None:
        cache.save()
    out = compare_runs(runs)
    out["skipped"] = skipped
    return out


# ------------------------------------------------------------------------------------------------ the report
def _pm(value: float | None, se: float | None, nd: int) -> str:
    if value is None:
        return ""
    return f"{value:.{nd}f}" + (f" ± {se:.{nd}f}" if se is not None and math.isfinite(se) else "")


COLUMNS = ("Run", "Seed", "σ (mN/m)", "Test-area σ", "Density (g/cm³)", "Width 10-90 (Å)", "ns/day", "Start", "Flags")


def start_text(r: Mapping) -> str:
    """"1 conformer" or "5 conformers", and the isomer's letter when the runs of the group hold different ones."""
    n = int(r.get("conformers") or 1)
    text = f"{n} conformer" + ("s" if n != 1 else "")
    return text + (f", isomer {r['isomer_label']}" if r.get("isomer_label") else "")


def table_rows(group: Mapping) -> list[list[str]]:
    """One row of text per run, in ``COLUMNS``' order."""
    plateau = group.get("density_from") != "bulk"
    rows = []
    for r in group["runs"]:
        kinds = list(dict.fromkeys(f["kind"] for f in group["flags"] if r["name"] in f["runs"]))
        d, e = (r["density"], r["density_se"]) if plateau else (r["bulk_density"], r["bulk_density_se"])
        rows.append([r["name"] + ("" if r["finished"] else " (not finished)"), _g(r["seed"]), _pm(r["sigma"], r["sigma_se"], 2),
                     _pm(r["sigma_test_area"], None, 2), _pm(d, e, 4), _pm(r["width_10_90_A"], None, 1), _pm(r["ns_day"], None, 0),
                     start_text(r), ", ".join(kinds) or ("ok" if len(group["runs"]) > 1 else "")])
    return rows


def _molecules(group: Mapping) -> str:
    low, high = group["n_molecules"], group.get("n_molecules_max")
    return f"{low}" + (f" to {high}" if high and high != low else "") + " molecules" if low else ""


def heading(group: Mapping) -> str:
    n = len(group["runs"])
    parts = [group["liquid"], group["forcefield"], f"{group['temperature_K']:g} K" if group["temperature_K"] is not None else "",
             _molecules(group), f"{n} run" + ("s" if n != 1 else "")]
    return ", ".join(p for p in parts if p)


def verdict(group: Mapping) -> str:
    """One line on the group."""
    n = len(group["runs"])
    if n < 2:
        return "A single run: nothing to compare it with."
    if group["flags"]:
        kinds = list(dict.fromkeys(KINDS[f["kind"]].lower() for f in group["flags"]))
        return f"The runs disagree: {', '.join(kinds)}."
    have = sum(r["sigma"] is not None for r in group["runs"])
    return "The runs agree." if have == n else f"No disagreement found; {n - have} of {n} runs have no result yet."


def _pooled_text(group: Mapping) -> str:
    p = group.get("pooled")
    if not p or p["n"] < 2:
        return ""
    text = f"Pooled σ {p['mean']:.2f} ± {p['se']:.2f} mN/m from {p['n']} runs (Birge ratio {p['birge']:.2f}"
    text += ": the error is widened, the runs scatter more than their own errors say)" if p["birge"] > 1 else ")"
    if group.get("density_spread") is not None:
        text += f". Densities within {100 * group['density_spread']:.2f} %"
    return text + "."


def _notes(group: Mapping) -> list[str]:
    out = []
    if group.get("density_from") == "bulk":
        out.append("Densities are the bulk stage's: not every run has a slab plateau.")
    for r in group["runs"]:
        out += [f"{r['name']}: {n}" for n in r["notes"]]
        if r["failed_checks"]:
            out.append(f"{r['name']}: its own report fails {', '.join(r['failed_checks'])}")
    return out


def _difference_lines(group: Mapping) -> list[str]:
    out = []
    for d in group["differences"]:
        by: dict[str, list[str]] = {}
        for run, v in d["values"].items():
            by.setdefault(v or "not recorded", []).append(run)
        out.append(f"{d['setting']}: " + "; ".join(f"{v} ({', '.join(runs)})" for v, runs in by.items()))
    return out


def _limits_text() -> str:
    return (f"Flagged between two runs: densities more than {100 * DENSITY_REL:g} % and {DENSITY_K:g} combined standard errors apart, "
            f"σ more than {SIGMA_K:g} combined standard errors apart, different isomers, a backbone torsion whose states at the end "
            f"differ by more than {TORSION_TV:g} (cis under {STATE_EDGES[0]:g}°, gauche to {STATE_EDGES[1]:g}°, trans above), the same seed.")


def markdown_escape(text: str) -> str:
    """``text`` safe in Markdown: a SMILES' ``[C@](F)`` is a link otherwise."""
    return text.replace("\\", "\\\\").replace("[", "\\[").replace("]", "\\]")


def format_markdown(c: Mapping) -> str:
    out = ["# Repeats compared", "", f"{c['runs']} run" + ("s" if c["runs"] != 1 else "") + f" in {len(c['groups'])} group"
           + ("s" if len(c["groups"]) != 1 else "") + f", {c['flags']} flag" + ("s" if c["flags"] != 1 else "") + ".", ""]
    for g in c["groups"]:
        out += [f"## {heading(g)}", "", verdict(g), "", "| " + " | ".join(COLUMNS) + " |", "|" + "---|" * len(COLUMNS)]
        out += ["| " + " | ".join(cell.replace("|", "\\|") for cell in row) + " |" for row in table_rows(g)]
        out.append("")
        if g.get("isomers"):
            out += ["Isomers as built: " + "; ".join(f"{k} = `{v}`" for k, v in g["isomers"].items()) + ".", ""]
        if _pooled_text(g):
            out += [_pooled_text(g), ""]
        if g["flags"]:
            out += [f"- **{KINDS[f['kind']]}.** {markdown_escape(f['text'])}" for f in g["flags"]] + [""]
        diff = _difference_lines(g)
        if diff:
            out += ["Settings that differ:", ""] + [f"- {markdown_escape(line)}" for line in diff] + [""]
        notes = _notes(g)
        if notes:
            out += [f"- Note: {markdown_escape(n)}" for n in notes] + [""]
    if c.get("skipped"):
        out += ["## Left out", ""] + [f"- {markdown_escape(s['why'])}" for s in c["skipped"]] + [""]
    out.append(_limits_text())
    return "\n".join(out) + "\n"


def format_text(c: Mapping) -> str:
    """The same as plain text with aligned columns, for a terminal."""
    out = [f"{c['runs']} run" + ("s" if c["runs"] != 1 else "") + f" in {len(c['groups'])} group" + ("s" if len(c["groups"]) != 1 else "")
           + f", {c['flags']} flag" + ("s" if c["flags"] != 1 else ""), ""]
    for g in c["groups"]:
        rows = [list(COLUMNS), *table_rows(g)]
        widths = [max(len(r[k]) for r in rows) for k in range(len(COLUMNS))]
        out += [heading(g), "=" * len(heading(g)), verdict(g), ""]
        for i, r in enumerate(rows):
            out.append("  ".join(cell.ljust(w) for cell, w in zip(r, widths, strict=True)).rstrip())
            if i == 0:
                out.append("  ".join("-" * w for w in widths))
        out.append("")
        if g.get("isomers"):
            out += ["Isomers as built: " + "; ".join(f"{k} = {v}" for k, v in g["isomers"].items()), ""]
        if _pooled_text(g):
            out += [_pooled_text(g), ""]
        if g["flags"]:
            out += [f"! {KINDS[f['kind']]}: {f['text']}" for f in g["flags"]] + [""]
        diff = _difference_lines(g)
        if diff:
            out += ["Settings that differ:"] + [f"  {line}" for line in diff] + [""]
        notes = _notes(g)
        if notes:
            out += [f"Note: {n}" for n in notes] + [""]
    if c.get("skipped"):
        out += ["Left out:"] + [f"  {s['why']}" for s in c["skipped"]] + [""]
    out.append(_limits_text())
    return "\n".join(out) + "\n"


def to_json(c: Mapping) -> str:
    return json.dumps(c, indent=1, default=str)


def flag_summary(c: Mapping) -> dict[str, list[dict]]:
    """{run name: the flags it is part of}, over every group."""
    out: dict[str, list[dict]] = {}
    for g in c["groups"]:
        for f in g["flags"]:
            for n in f["runs"]:
                out.setdefault(n, []).append(f)
    return out


def pooled_flags(pools: Mapping[str, Sequence[str | Path]], cache: Cache | None = None) -> dict[str, list[dict]]:
    """For a campaign's summary: {key: the flags between the runs that are pooled under it}. ``pools``: {key: run folders}. Runs
    that a pool holds but that are not repeats of each other by this module's rule (another box, force field or molecule) get a
    flag of the kind "group". Folders that do not exist are left out."""
    out: dict[str, list[dict]] = {}
    for key, folders in pools.items():
        folders = [Path(f) for f in folders if f and Path(f).is_dir()]
        if len(folders) < 2:
            continue
        runs = []
        for f in folders:
            try:
                runs.append(read(f, cache))
            except (RepeatsError, OSError, ValueError, KeyError, TypeError):
                continue
        c = compare_runs(runs)
        flags = [f for g in c["groups"] for f in g["flags"]]
        if len(c["groups"]) > 1:
            flags.append({"kind": "group", "runs": [r.name for r in runs],
                          "text": "The pooled runs are not repeats of one system: " + "; ".join(
                              f"{', '.join(r['name'] for r in g['runs'])}: {heading(g)}" for g in c["groups"]) + "."})
        out[key] = flags
    if cache is not None:
        cache.save()
    return out
