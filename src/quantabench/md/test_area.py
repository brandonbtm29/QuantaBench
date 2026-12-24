"""σ by the test-area method on the saved frames of a liquid-slab run (SIGMA-TA): the post-hoc estimator.

    quantabench-cli md test-area DIR [--epsilon 2e-4 [E ...]] [--engine lammps|openmm] [--threads N] [--stride K]

Beside the Kirkwood-Buff pressure tensor (on the fly, and its double-precision rerun of the frames:
``md.surface_tension``, ``md.openmm_sigma``), the surface tension is taken here from its definition as a free energy
per area (Gloor, Jackson, Blas & de Miguel, J. Chem. Phys. 2005, 123, 134703, "TA"): for a small change ΔA of the
interface area at constant N, V and T,

    σ(±) = ΔF(±) / ΔA(±),   ΔF(±) = −kT ln⟨exp(−ΔU(±)/kT)⟩,

where ΔU(±) is the energy change of a configuration when the box, with the molecules in it, is deformed to the larger
(+) or the smaller (−) area. σ is the mean of the two (Gloor et al.'s central difference, their Eq. 64: the terms of
first order in ε cancel), and the two must agree within the error bar (a check line).

**Two ways to sample it, one convention.** An OpenMM run can sample it as it goes (``ta_every``; by default every
200 fs where the run's GPU has FP64 and takes its σ samples in double precision, else off: TA-DEFAULT,
``md.openmm_engine.resolve_ta_every``; ``md.openmm_run.TestArea`` writes ``test_area.txt``, and ``md surface-tension``
reports it as "σ by test-area" through ``md.openmm_sigma.test_area_sigma``). This module evaluates it afterwards on
the frames the run saved (``slab.dcd`` of an OpenMM run, ``slab.lammpstrj`` of a LAMMPS run), with no new MD, in
double precision, for any run. Both use the same
deformation (``md.openmm_run.strained`` and ``molecule_com``), the same meaning of ε and the same estimator
(``estimate`` here, which ``test_area_sigma`` calls), so at the same ε on the steps both have they must agree
(``analyze`` compares them when a folder has both: on the GPU-SCREEN-1 run the on-the-fly samples were in mixed
precision).

**The deformation.** ε is the relative change of each interface's area (as the run's ``ta_strain``, whose default is
2e-4 like this module's since 2026-11-30; before, 5e-4, Gloor et al.'s ΔA* = ±5e-4 for their Lennard-Jones fluid): x and y are scaled by √(1 ± ε) and z by 1/(1 ± ε), so
the volume stays the same, A = Lx·Ly becomes A(1 ± ε) and ΔA(±) = ±ε·2A for the slab's two interfaces. **Molecules are
moved as rigid bodies:** each molecule's centre of mass is scaled with the box (its reduced coordinates are kept, as
Gloor et al. keep the atoms') and its atoms are translated with it. Intramolecular distances do not change, so neither
do the bonded energies or the intramolecular pairs, and ΔU is the change of the nonbonded energy alone (LAMMPS
``compute pe pair kspace``; OpenMM's nonbonded force groups, as the on-the-fly sampler). The map has Jacobian 1
(constant volume), so there is no ideal-gas term; molecules that cross the periodic boundary are made whole first.

**Energies: double precision, the run's own model.** LAMMPS (the default, ``engine="lammps"``) reruns the strained
copies of each frame in the folder's own model: for a LAMMPS run the styles, cutoff and k-space lines of its ``in.slab``
(what ran, also where ``liquid_setup.json`` was edited by hand, as A-fine's was), for an OpenMM run the LAMMPS form of
its model from ``liquid_setup.json`` (as ``md.openmm_sigma``'s rerun does: LJ-PME as ``lj/long/coul/long`` +
``pppm/disp`` at the same G and mesh rule), with the Coulomb k-space at least as accurate as 1e-6. A rerun keeps
LAMMPS' k-space splitting and meshes from the first snapshot (it sets up the k-space for each new box but does not
re-estimate G), so the reference and the strained energies are values of one Hamiltonian. A plain LJ cutoff
(``lj/cut``) gets ``pair_modify shift yes`` so that a pair crossing rc under the strain adds no jump (the forces, and so
the dynamics and the pressure tensor, are those of the shifted potential; the on-the-fly sampler adds
``md.openmm_engine.add_cutoff_shift`` for the same reason). ``lj/long/coul/long`` cannot be shifted in LAMMPS: its
real-space dispersion keeps 1.8 % of r⁻⁶ at rc (G·rc = 2.77); docs/SURFACE_TENSION.md says what that does to σ.
``engine="openmm"`` evaluates the nonbonded force groups (with the cutoff shift group for a plain cutoff) in the OpenMM
environment, on the Reference platform (double precision) or the CPU platform (single precision with double
accumulation: recorded as such).

**Choice of ε** (docs/SURFACE_TENSION.md, "Surface tension by the test-area method"): small enough that the spread of
ΔU stays below kT (the exponential average then rests on no single frame, and σ(+) and σ(−) agree), large enough that
ΔU stands out of the energies' numerical noise, which in double precision is far below any ε tried. ``WINDOW`` holds
the values of the ε test. On the C6F14 slab σ is the same at ε = 1e-4 and 2e-4 and equals the first-order
(molecular-virial) value; above that it moves as ε² (+0.11 mN/m at 5e-4, +0.52 at 1e-3, +2.1 at 2e-3 on 2,001 frames;
on A-fine's 101 frames −0.13, −0.71 and −3.0), with σ(+) and σ(−) still agreeing: the exponential average of a skewed
ΔU distribution over a finite number of frames. ``EPSILON`` = 2e-4 is the largest value inside that window; the
on-the-fly sampler's former default, 5e-4, read 0.11 mN/m (1 %) high there, so its ``ta_strain`` is 2e-4 too now.

**Errors.** Each 1-ns block of frames (at least four blocks, as ``md.surface_tension``) gives its own σ(+), σ(−) and
mean; the standard errors are those of the block values; the value is the estimate over all production frames. A frame
carries the molecular-virial noise (about 70 mN/m per frame for C6F14) without the bond vibrations of the atomic
virial, so the error bar is set by how many independent frames there are (every 1 ps in an OpenMM run, every 10 ps once
``md surface-tension`` has thinned them, every 100 ps in the LAMMPS pilots), not by ε.

Files (in the run folder): ``test_area_frames_<engine>.txt`` (per frame and ε: step, ε, A, ΔU(+), ΔU(−) in kcal/mol;
the computation resumes from it and other ε values add to it), ``test_area.json`` and ``test_area.md`` (the report).
LAMMPS works in ``test_area.tmp/`` (deleted afterwards; ``*.tmp`` is not synced).

Only numpy, ``md.dcd``, ``md.openmm_run``'s helpers and (for the engines) ``md.liquid`` / ``md.openmm_engine`` are
imported, so the OpenMM engine runs this module in the OpenMM environment (``python -m quantabench.md.test_area
openmm ...``).
"""

from __future__ import annotations

import contextlib
import json
import math
import os
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Iterator, Sequence
from pathlib import Path

import numpy as np

from . import dcd
from . import openmm_run as OR

BOLTZ_KCAL = 0.0019872043                                  # kcal/mol/K
KCAL_MOL_A2_TO_MN_M = 4184.0 / 6.02214076e23 / 1e-20 * 1e3  # 1 kcal/mol/Å² in mN/m
KCAL = 4.184                                               # kJ per kcal
#: the default ε, the relative change of each interface's area (x, y by √(1 ± ε), z by 1/(1 ± ε)), from the ε test on
#: C6F14's slab (docs/SURFACE_TENSION.md): σ is the same at 1e-4 and 2e-4 (and equals the first-order, molecular-virial
#: value), and moves as ε² above (+0.11 mN/m at 5e-4, the on-the-fly sampler's former ``ta_strain`` and Gloor et al.'s
#: ΔA* for LJ; +0.52 at 1e-3). ``md.liquid``'s ``ta_strain`` (the on-the-fly sampler's) is the same since 2026-11-30.
EPSILON = 2.0e-4
#: the ε test (``--epsilon`` with several values): σ for each on the same frames
WINDOW = (1.0e-4, 2.0e-4, 5.0e-4, 1.0e-3, 2.0e-3, 4.0e-3)
ENGINES = ("lammps", "openmm")
OPENMM_PLATFORMS = ("Reference", "CPU")
#: the Coulomb k-space accuracy of the LAMMPS energies: never coarser (as ``md.openmm_sigma.RERUN_KSPACE_ACCURACY``)
KSPACE_ACCURACY = 1e-6
#: configurations per LAMMPS process (frames × (1 + 2 ε values)): a process takes ~12 s to start on a 10,000-atom
#: slab with pppm/disp and ~70 ms per configuration (6 threads), so chunks are long (the dump: ~0.4 MB each)
CHUNK_SNAPSHOTS = 1500
REPORT_JSON = "test_area.json"
REPORT_MD = "test_area.md"
WORK = "test_area.tmp"
#: the ± check: |σ(+) − σ(−)| within this many standard errors of σ
PM_SIGMAS = 2.0
#: the spread check: the standard deviation of ΔU(+) in kT at most this
SPREAD_MAX_KT = 1.0
#: commands of a LAMMPS input that define the model (``model_lines`` keeps them from ``in.slab``)
MODEL_COMMANDS = ("units", "atom_style", "boundary", "bond_style", "angle_style", "dihedral_style", "improper_style",
                  "special_bonds", "pair_style", "pair_modify", "pair_coeff", "kspace_style", "kspace_modify")


def _noop(_msg: str) -> None:
    pass


# ------------------------------------------------------------------------------------------- the deformation
def area_change(area: float, eps: float) -> float:
    """ΔA of the slab's two interfaces (Å²) when each one's area A changes by the factor (1 + ε): 2Aε."""
    return 2.0 * float(area) * float(eps)


def strained(x: np.ndarray, box: np.ndarray, eps: float, com: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    """Positions and box lengths (box origin at 0) with the area scaled by (1 + ε) at constant volume: x, y by
    √(1 + ε), z by 1/(1 + ε) (``md.openmm_run.strained``, the on-the-fly sampler's). ``com``: each atom's molecular
    centre of mass (molecules translated as rigid bodies with their scaled centres); None scales every atom (the
    atomic strain of the Kirkwood-Buff virial, for checks)."""
    return OR.strained(np.asarray(x, dtype=float), np.asarray(box, dtype=float), float(eps), com)


class Molecules:
    """Which atoms make each molecule: for making molecules whole and for their centres of mass
    (``md.openmm_run.molecule_com``)."""

    def __init__(self, mol: Sequence[int], masses: Sequence[float]):
        mol = np.asarray(mol)
        _ids, index = np.unique(mol, return_inverse=True)
        self.index = index.ravel()
        self.masses = np.asarray(masses, dtype=float)
        self.n = int(self.index.max()) + 1 if len(self.index) else 0
        order = np.argsort(self.index, kind="stable")
        starts = np.searchsorted(self.index[order], np.arange(self.n))
        self.mols = [order[s:e] for s, e in zip(starts, [*starts[1:], len(order)])]
        first = np.full(self.n, len(self.index), dtype=int)
        np.minimum.at(first, self.index, np.arange(len(self.index)))   # the lowest atom index of each molecule
        self.first = first

    @classmethod
    def atoms(cls, n: int, masses: Sequence[float] | None = None) -> Molecules:
        """Every atom a molecule of its own (the atomic test area)."""
        return cls(np.arange(n), np.ones(n) if masses is None else masses)

    def whole(self, x: np.ndarray, box: np.ndarray) -> np.ndarray:
        """Each molecule's atoms moved by whole box lengths to the image nearest its first atom."""
        box = np.asarray(box, dtype=float)
        ref = x[self.first[self.index]]
        d = x - ref
        d -= box * np.round(d / box)
        return ref + d

    def com(self, x: np.ndarray) -> np.ndarray:
        """Each atom's molecular centre of mass (molecules whole in ``x``), shape (n, 3)."""
        return OR.molecule_com(x, self.masses, self.mols)


# ------------------------------------------------------------------------------------------- the frames
def frame_file(folder: str | Path) -> Path | None:
    """The run's saved slab frames: ``slab.dcd`` (OpenMM runs) or ``slab.lammpstrj`` (LAMMPS runs), or None."""
    folder = Path(folder)
    for name in ("slab.dcd", "slab.lammpstrj"):
        if (folder / name).is_file():
            return folder / name
    return None


def read_lammpstrj(path: str | Path, ids: np.ndarray) -> Iterator[tuple[int, np.ndarray, np.ndarray]]:
    """(step, positions (n, 3) Å in the order of ``ids``, unwrapped with the image flags and moved to a box that
    starts at 0, box lengths (3,)) per snapshot of a LAMMPS text dump with ``id`` and ``x y z`` (or ``xu yu zu``)
    columns and optionally ``ix iy iz``."""
    ids = np.asarray(ids)
    order = np.argsort(ids)
    with open(path, encoding="utf-8", errors="replace") as fh:
        while True:
            line = fh.readline()
            if not line:
                return
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            try:
                step = int(fh.readline().split()[0])
                fh.readline()                                       # ITEM: NUMBER OF ATOMS
                n = int(fh.readline().split()[0])
                fh.readline()                                       # ITEM: BOX BOUNDS ...
                lo, hi = np.empty(3), np.empty(3)
                for k in range(3):
                    w = fh.readline().split()
                    lo[k], hi[k] = float(w[0]), float(w[1])
                cols = fh.readline().split()[2:]
                rows = [fh.readline() for _ in range(n)]
                if not cols or len(rows[-1].split()) < len(cols):
                    return
            except (IndexError, ValueError):
                return                                              # a snapshot still being written
            col = {c: i for i, c in enumerate(cols)}
            pos = ("x", "y", "z") if "x" in col else ("xu", "yu", "zu")
            use = [col["id"], *(col[c] for c in pos)] + ([col["ix"], col["iy"], col["iz"]] if "ix" in col else [])
            a = np.loadtxt(rows, usecols=use, ndmin=2)
            box = hi - lo
            x = a[:, 1:4] - lo
            if a.shape[1] >= 7 and pos[0] == "x":
                x = x + a[:, 4:7] * box
            got = a[:, 0].astype(int)
            where = np.searchsorted(ids, got, sorter=order)
            out = np.empty((len(ids), 3))
            out[order[where]] = x
            yield step, out, box


def iter_frames(folder: str | Path, ids: np.ndarray, steps: set[int] | None = None
                ) -> Iterator[tuple[int, np.ndarray, np.ndarray]]:
    """The run's frames (step, positions, box) whose step is in ``steps`` (all when None)."""
    path = frame_file(folder)
    if path is None:
        raise FileNotFoundError(f"{folder}: no saved slab frames (slab.dcd or slab.lammpstrj)")
    if path.suffix == ".dcd":
        h = dcd.read_header(path)
        for k in range(h.n_frames):
            if steps is not None and h.step(k) not in steps:
                continue
            for step, x, box in dcd.read_frames(path, start=k, stride=h.n_frames + 1):
                yield step, x, box
    else:
        for step, x, box in read_lammpstrj(path, ids):
            if steps is None or step in steps:
                yield step, x, box


def frame_steps(folder: str | Path) -> list[int]:
    """Steps of the saved frames."""
    path = frame_file(folder)
    if path is None:
        return []
    if path.suffix == ".dcd":
        return dcd.frame_steps(path)
    out = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        prev = ""
        for line in fh:
            if prev.startswith("ITEM: TIMESTEP"):
                with contextlib.suppress(ValueError, IndexError):
                    out.append(int(line.split()[0]))
            prev = line
    return out


def data_file(folder: str | Path) -> Path:
    """The data file with the slab's topology: ``slab_start.data`` (OpenMM runs), else ``slab_final.data``, else
    ``bulk_final.data`` (its box is replaced by the frames' for the rerun)."""
    folder = Path(folder)
    for name in ("slab_start.data", "slab_final.data", "bulk_final.data"):
        if (folder / name).is_file():
            return folder / name
    raise FileNotFoundError(f"{folder}: no slab_start.data, slab_final.data or bulk_final.data")


def load_topology(folder: str | Path):
    """(ids, Molecules, the data file) of the folder's slab."""
    from . import openmm_engine as OE

    path = data_file(folder)
    params = Path(folder) / "ff.params"
    model = OE.load_model(path, params if params.is_file() else None)
    return model.ids, Molecules(model.mol, model.masses), path


def configurations(x: np.ndarray, box: np.ndarray, mols: Molecules, eps_list: Sequence[float], rigid: bool = True
                   ) -> list[tuple[float, np.ndarray, np.ndarray]]:
    """[(0, reference), (+ε, ...), (−ε, ...) for each ε]: (ε, positions, box), molecules made whole first."""
    x = mols.whole(np.asarray(x, dtype=float), box)
    com = mols.com(x) if rigid else None
    out = [(0.0, x, np.asarray(box, dtype=float))]
    for e in eps_list:
        for sgn in (1.0, -1.0):
            xs, bs = strained(x, box, sgn * e, com)
            out.append((sgn * e, xs, bs))
    return out


# ------------------------------------------------------------------------------------------- LAMMPS energies
def model_lines(folder: str | Path) -> tuple[list[str], list[str], str]:
    """(LAMMPS lines before ``read_data``, lines after it, where they come from): the slab's styles, variables,
    ``include ff.params`` and k-space. A LAMMPS run: its own ``in.slab``; otherwise (an OpenMM run, or no in.slab):
    built from ``liquid_setup.json`` as ``md.openmm_sigma.rerun_input`` does."""
    folder = Path(folder)
    engine = "lammps"
    with contextlib.suppress(OSError, ValueError):
        engine = json.loads((folder / "run.json").read_text(encoding="utf-8")).get("engine") or "lammps"
    if engine == "lammps" and (folder / "in.slab").is_file():
        pre, post, seen = [], [], False
        for raw in (folder / "in.slab").read_text(encoding="utf-8", errors="replace").splitlines():
            line = raw.split("#", 1)[0].rstrip() if not raw.lstrip().startswith("print") else ""
            w = line.split()
            if not w:
                continue
            if w[0] == "read_data":
                seen = True
                continue
            keep = (w[0] in MODEL_COMMANDS or (w[0] == "variable" and len(w) > 2 and w[2] in ("index", "equal"))
                    or (w[0] == "include" and len(w) > 1 and w[1] == "ff.params"))
            if keep:
                (post if seen else pre).append(line)
        return pre, post, "in.slab (the run's own input)"
    from . import liquid as L

    tm, cfg, _meta = L.load_folder(folder)
    pre = [*L._variables(cfg), *L._styles(tm, cfg, "slab")]
    post = ["include         ff.params", *L._kspace(tm, cfg)]
    return pre, post, "liquid_setup.json (the run's model in LAMMPS form)"


def lammps_input(folder: str | Path, data_name: str, dump_name: str, *, terms: str = "pair kspace",
                 pressure: bool = False) -> tuple[str, dict]:
    """The rerun input that prints ``compute pe <terms>`` of every snapshot in ``dump_name`` (and the virial pressure
    tensor with ``pressure``), and a description of the model."""
    pre, post, source = model_lines(folder)
    pair = next((x for x in pre if x.split()[0] == "pair_style"), "")
    kspace = next((x for x in post if x.split()[0] == "kspace_style"), "")
    cut = "lj/cut" in pair
    lines = ["# QuantaBench SIGMA-TA: energies of strained copies of the saved slab frames (md.test_area)", *pre]
    if cut:
        lines.append("pair_modify     shift yes    # continuous at rc: the forces' potential (no jump when a pair "
                     "crosses rc under the strain)")
    lines += [f"read_data       {data_name}", *post,
              "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
              f"compute         qb_pe all pe {terms}"]
    cols = "step c_qb_pe"
    if pressure:
        lines.append("compute         qb_p all pressure NULL virial")
        cols += " c_qb_p[1] c_qb_p[2] c_qb_p[3]"
    lines += [f"thermo_style    custom {cols}", "thermo_modify   format float %.15g norm no", "thermo          1",
              f"rerun           {dump_name} dump x y z box yes"]
    var = {w[1]: w[3] for w in (x.split() for x in pre + post)
           if len(w) > 3 and w[0] == "variable" and w[2] == "index" and w[1] != "kacc"}   # kacc: set on the command line

    def sub(text: str) -> str:
        for k, v in var.items():
            text = text.replace("${" + k + "}", v)
        return text

    desc = {"model_from": source, "pair_style": sub(" ".join(pair.split()[1:])),
            "kspace_style": sub(" ".join(kspace.split()[1:])), "cutoff_shift": cut, "energy_terms": terms}
    return "\n".join(lines) + "\n", desc


def _write_data_with_box(src: Path, dst: Path, box: np.ndarray) -> None:
    """A copy of a LAMMPS data file with its box set to [0, box): the k-space mesh lines are evaluated at it."""
    out = []
    for line in src.read_text(encoding="utf-8", errors="replace").splitlines():
        w = line.split()
        if len(w) >= 4 and w[2:4] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
            k = "xyz".index(w[2][0])
            line = f"0 {box[k]:.10f} {w[2]} {w[3]}"
        out.append(line)
    dst.write_text("\n".join(out) + "\n", encoding="utf-8")


def _write_dump(fh, snaps: Sequence[tuple[np.ndarray, np.ndarray]], prefix: list[str], start: int) -> None:
    """Snapshots as a LAMMPS text dump, positions to 1e-9 Å: rounding each configuration on its own adds noise of
    order Σ F·δ to ΔU (at 1e-7 Å and the forces of a frame with its bonds stretched, 6e-5 kcal/mol, 10 % of an
    atom-strained ΔU at ε = 1e-5 on a 940-atom box; ``tests/test_md_test_area.py``)."""
    for k, (x, box) in enumerate(snaps):
        fh.write(f"ITEM: TIMESTEP\n{start + k}\nITEM: NUMBER OF ATOMS\n{len(prefix)}\nITEM: BOX BOUNDS pp pp pp\n"
                 f"0 {box[0]:.10f}\n0 {box[1]:.10f}\n0 {box[2]:.10f}\nITEM: ATOMS id x y z\n")
        fh.write("\n".join([f"{p}{a:.9f} {b:.9f} {c:.9f}" for p, (a, b, c) in zip(prefix, x.tolist())]))
        fh.write("\n")


def _thermo(log: Path, ncol: int) -> dict[int, list[float]]:
    rows: dict[int, list[float]] = {}
    on = False
    for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
        w = line.split()
        if w[:1] == ["Step"]:
            on = True
            continue
        if line.startswith("Loop time"):
            on = False
        if on and len(w) == ncol and w[0].isdigit():
            with contextlib.suppress(ValueError):
                rows[int(w[0])] = [float(v) for v in w[1:]]
    return rows


class LammpsEngine:
    """Energies of many configurations of one folder's slab by ``rerun`` in LAMMPS (double precision), in chunks of
    ``CHUNK_SNAPSHOTS``, in ``work`` (deleted by ``close``)."""

    def __init__(self, folder: str | Path, ids: np.ndarray, box: np.ndarray, *, threads: int | None = None,
                 lammps: str | None = None, terms: str = "pair kspace", pressure: bool = False,
                 kspace_accuracy: float | None = None, work: str | Path | None = None,
                 echo: Callable[[str], None] = _noop):
        from . import bench

        self.folder = Path(folder)
        info = bench.find_lammps()[0] if lammps is None else None
        self.exe = lammps or (info.path if info else None)
        if not self.exe:
            raise RuntimeError("no LAMMPS found for the test-area energies (or use --engine openmm)")
        self.n = max(1, int(threads or 2))
        self.args = ["-sf", "omp", "-pk", "omp", str(self.n)] if info is not None and info.has("OPENMP") else []
        self.prefix = [f"{int(i)} " for i in ids]
        self.ncol = 5 if pressure else 2
        self.work = Path(work) if work else self.folder / WORK
        self.work.mkdir(parents=True, exist_ok=True)
        cfg = {}
        with contextlib.suppress(OSError, ValueError):
            cfg = json.loads((self.folder / "liquid_setup.json").read_text(encoding="utf-8")).get("config") or {}
        self.kacc = float(kspace_accuracy) if kspace_accuracy else min(float(cfg.get("kspace_accuracy") or
                                                                             KSPACE_ACCURACY), KSPACE_ACCURACY)
        text, self.desc = lammps_input(self.folder, "slab.data", "frames.lammpstrj", terms=terms, pressure=pressure)
        (self.work / "in.ta").write_text(text, encoding="utf-8")
        _write_data_with_box(data_file(self.folder), self.work / "slab.data", np.asarray(box, dtype=float))
        if (self.folder / "ff.params").is_file():
            (self.work / "ff.params").write_bytes((self.folder / "ff.params").read_bytes())
        self.desc["kspace_style"] = self.desc["kspace_style"].replace("${kacc}", f"{self.kacc:g}")
        self.desc.update(engine="LAMMPS rerun", precision="double", coulomb_kspace_accuracy=self.kacc,
                         threads=self.n, executable=Path(self.exe).name)
        self.echo = echo

    def energies(self, snaps: Sequence[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
        """Rows (pe in kcal/mol [, Pxx, Pyy, Pzz in atm]) per snapshot (positions Å, box lengths from 0)."""
        from ..chem import external

        dump = self.work / "frames.lammpstrj"
        with open(dump, "w", encoding="ascii") as fh:
            _write_dump(fh, snaps, self.prefix, 0)
        res = external.run_program([self.exe, "-nocite", "-log", "log.ta", "-screen", "none", *self.args,
                                    "-var", "kacc", f"{self.kacc:g}", "-in", "in.ta"], self.work, threads=self.n,
                                   log_name="screen.ta.txt", check=False, timeout=24 * 3600.0)
        log = self.work / "log.ta"
        text = log.read_text(encoding="utf-8", errors="replace") if log.is_file() else ""
        rows = _thermo(log, self.ncol) if log.is_file() else {}
        if len(rows) < len(snaps) or (res.returncode != 0 and "Total wall time" not in text):
            tail = (text or (self.work / "screen.ta.txt").read_text(encoding="utf-8", errors="replace")).splitlines()
            raise RuntimeError(f"LAMMPS test-area rerun failed (exit {res.returncode}): {' | '.join(tail[-6:])}")
        if not self.desc.get("kspace"):
            self.desc["kspace"] = [x.strip() for x in text.splitlines()
                                   if x.strip().startswith(("G vector", "Coulomb G vector", "Dispersion G vector",
                                                            "grid =", "Coulomb grid", "Dispersion grid"))][:6]
        return np.array([rows[k] for k in range(len(snaps))])

    def close(self) -> None:
        for p in sorted(self.work.glob("*")):
            with contextlib.suppress(OSError):
                p.unlink()
        with contextlib.suppress(OSError):
            self.work.rmdir()


# ------------------------------------------------------------------------------------------- the energies file
def energies_path(folder: str | Path, engine: str) -> Path:
    return Path(folder) / f"test_area_frames_{engine}.txt"


def engine_label(engine: str, platform: str = "Reference") -> str:
    """"lammps", "openmm-reference" or "openmm-cpu": the energies file's name and the report's engine."""
    return "lammps" if engine == "lammps" else f"openmm-{platform.lower()}"


def read_energies(path: str | Path) -> dict[float, np.ndarray]:
    """{ε: rows (step, A, ΔU(+), ΔU(−)) sorted by step, one per step (the last wins)}."""
    p = Path(path)
    if not p.is_file():
        return {}
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        a = np.loadtxt(p, comments="#", ndmin=2)
    out: dict[float, np.ndarray] = {}
    if a.size == 0:
        return out
    for e in sorted({round(float(v), 12) for v in a[:, 1]}):
        r = a[np.isclose(a[:, 1], e, rtol=1e-9, atol=0.0)][:, [0, 2, 3, 4]]
        _u, last = np.unique(r[::-1, 0], return_index=True)
        out[e] = r[::-1][last]
    return out


def read_on_the_fly(folder: str | Path) -> tuple[float, np.ndarray] | None:
    """(ε, rows (step, A, ΔU(+), ΔU(−)) sorted and one per step) of the on-the-fly samples ``test_area.txt`` that an
    OpenMM run that samples the test area writes (``md.openmm_run.TestArea``: step, ΔU(+), ΔU(−), A), or None."""
    p = Path(folder) / "test_area.txt"
    if not p.is_file():
        return None
    eps = None
    with open(p, encoding="utf-8", errors="replace") as fh:
        for _ in range(4):
            line = fh.readline()
            if "eps = +-" in line:
                with contextlib.suppress(ValueError):
                    eps = float(line.split("eps = +-")[1].split(";")[0])
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        a = np.loadtxt(p, comments="#", ndmin=2)
    if eps is None or a.size == 0 or a.shape[1] < 4:
        return None
    a = a[:, [0, 3, 1, 2]]
    _u, last = np.unique(a[::-1, 0], return_index=True)        # a resumed segment's rows replace the cut ones
    return eps, a[::-1][last]


def read_header(path: str | Path) -> dict:
    """The ``# key: value`` lines at the top of an energies file."""
    out: dict = {}
    p = Path(path)
    if not p.is_file():
        return out
    with open(p, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if ": " in line:
                k, v = line[1:].strip().split(": ", 1)
                with contextlib.suppress(ValueError):
                    v = json.loads(v)
                out[k] = v
    return out


def _start_file(path: Path, desc: dict) -> None:
    if path.is_file() and path.stat().st_size > 0:
        return
    head = ["# Test-area energies of the saved slab frames (QuantaBench SIGMA-TA, md.test_area): per frame and eps, "
            "the change of the nonbonded energy when each interface's area grows (dU_plus) or shrinks (dU_minus) by "
            "the factor (1 +- eps) at constant volume (x, y by sqrt(1 +- eps), z by 1/(1 +- eps)), molecules moved as "
            "rigid bodies with their centres of mass",
            *(f"# {k}: {json.dumps(v)}" for k, v in desc.items()),
            "# step eps area_A2 (Lx*Ly, one interface) dU_plus_kcal dU_minus_kcal"]
    path.write_text("\n".join(head) + "\n", encoding="utf-8")


# ------------------------------------------------------------------------------------------- computing
def _slab_box(folder: Path) -> dict:
    from .surface_tension import read_slab_box

    try:
        return read_slab_box(folder / "slab_box.txt")
    except (OSError, ValueError, KeyError):
        return {}


def production_steps(folder: str | Path, skip_ns: float | None = None) -> tuple[list[int], int]:
    """(the saved frames' steps after the settle time or ``skip_ns``, the first production step)."""
    folder = Path(folder)
    box = _slab_box(folder)
    dt = float(box.get("dt") or 1.0)
    settle = int(box.get("settle_steps") or 0)
    skip = settle if skip_ns is None else int(round(float(skip_ns) * 1e6 / dt))
    return [s for s in frame_steps(folder) if s >= skip], skip


def compute(folder: str | Path, eps_list: Sequence[float] = (EPSILON,), *, engine: str = "lammps",
            platform: str = "Reference", threads: int | None = None, stride: int = 1, skip_ns: float | None = None,
            max_frames: int | None = None, lammps: str | None = None, echo: Callable[[str], None] = _noop) -> dict:
    """Evaluate ΔU(±ε) for the production frames (every ``stride``-th) that the energies file does not have yet, and
    append them. Returns {"engine", "file", "frames", "done", "seconds"}."""
    folder = Path(folder)
    if engine not in ENGINES:
        raise ValueError(f"engine {engine!r}: {', '.join(ENGINES)}")
    eps_list = [float(e) for e in eps_list]
    if not eps_list or any(not (0.0 < e < 0.05) for e in eps_list):
        raise ValueError("epsilon: one or more values between 0 and 0.05")
    label = engine_label(engine, platform)
    path = energies_path(folder, label)
    steps, _skip = production_steps(folder, skip_ns)
    steps = steps[::max(1, int(stride))]
    if max_frames:
        steps = steps[:int(max_frames)]
    have = read_energies(path)
    done = {e: set(have.get(round(e, 12), np.empty((0, 4)))[:, 0].astype(int).tolist()) for e in eps_list}
    todo = [s for s in steps if any(s not in done[e] for e in eps_list)]
    t0 = time.time()
    if not todo:
        return {"engine": label, "file": path.name, "frames": 0, "done": len(steps), "seconds": 0.0}
    from .. import job_progress as JP

    # the progress record (JOBS-PROGRESS-1): progress.test-area.json beside the MD run's own progress.json; the
    # OpenMM energies run in a process of their own, which writes it while it runs (no heartbeat from here)
    n_before, child = len(steps) - len(todo), engine == "openmm"
    writer = JP.Writer(JP.path_for(folder, "test-area"), "test-area", name=folder.name, unit="frames",
                       total=len(steps), done=n_before, rate_unit="frames/min", stage=f"ΔU(±ε), {label}",
                       heartbeat_s=0 if child else JP.HEARTBEAT_S).start()
    counter = JP.CountProgress(writer, len(steps), n_before)
    try:
        if engine == "openmm":
            _openmm_process(folder, todo, eps_list, platform, threads, path, echo,
                            progress=(len(steps), n_before))
        else:
            _compute_lammps(folder, todo, eps_list, done, path, threads=threads, lammps=lammps, echo=echo,
                            on_frames=lambda n: counter.step(n_before + n))
    except BaseException as exc:
        writer.finish("stopped" if isinstance(exc, KeyboardInterrupt) else "failed",
                      error=f"{type(exc).__name__}: {exc}")
        raise
    writer.finish("done", done=len(steps), message=f"{len(todo)} frames in {time.time() - t0:.0f} s")
    return {"engine": label, "file": path.name, "frames": len(todo), "done": len(steps),
            "seconds": time.time() - t0}


def _compute_lammps(folder: Path, todo: list[int], eps_list: list[float], done: dict, path: Path, *,
                    threads: int | None, lammps: str | None, echo,
                    on_frames: Callable[[int], None] | None = None) -> None:
    ids, mols, _data = load_topology(folder)
    want = set(todo)
    frames = iter_frames(folder, ids, want)
    first = next(frames, None)
    if first is None:
        raise RuntimeError(f"{folder}: none of the {len(todo)} frames could be read")
    eng = LammpsEngine(folder, ids, first[2], threads=threads, lammps=lammps, echo=echo)
    per = max(1, CHUNK_SNAPSHOTS // (1 + 2 * len(eps_list)))
    n_done, t0 = 0, time.time()

    def chunks() -> Iterator[list]:
        buf = [first]
        for f in frames:
            buf.append(f)
            if len(buf) >= per:
                yield buf
                buf = []
        if buf:
            yield buf

    try:
        for chunk in chunks():
            snaps, keys = [], []
            for step, x, box in chunk:
                es = [e for e in eps_list if step not in done[e]]
                for e, xs, bs in configurations(x, box, mols, es):
                    snaps.append((xs, bs))
                    keys.append((step, e, float(box[0] * box[1])))
            pe = eng.energies(snaps)[:, 0]
            _start_file(path, {"engine": eng.desc, "rigid_molecules": True, "units": "kcal/mol, A^2"})
            ref = {k[0]: pe[i] for i, k in enumerate(keys) if k[1] == 0.0}
            out = {}
            for i, (step, e, area) in enumerate(keys):
                if e != 0.0:
                    out.setdefault((step, abs(e)), [area, None, None])[1 if e > 0 else 2] = pe[i] - ref[step]
            with open(path, "a", encoding="utf-8") as fh:
                for (step, e), (area, up, um) in sorted(out.items()):
                    fh.write(f"{step} {e:.6g} {area:.6f} {up:.10g} {um:.10g}\n")
            n_done += len(chunk)
            rate = n_done / max(1e-9, time.time() - t0)
            echo(f"  test area: {n_done} / {len(todo)} frames ({rate:.2f} frames/s, LAMMPS {eng.n} threads)")
            if on_frames is not None:
                on_frames(n_done)
    finally:
        eng.close()


# ------------------------------------------------------------------------------------------- OpenMM energies
def _openmm_process(folder: Path, steps: list[int], eps_list: list[float], platform: str, threads: int | None,
                    path: Path, echo, progress: tuple[int, int] | None = None) -> None:
    from . import openmm_engine as OE

    if platform not in OPENMM_PLATFORMS:
        raise ValueError(f"OpenMM platform {platform!r}: {', '.join(OPENMM_PLATFORMS)}")
    py, why = OE.find_openmm_python()
    if py is None:
        raise RuntimeError(why)
    n = max(1, int(threads or 2))
    work = folder / WORK
    work.mkdir(exist_ok=True)
    lst = work / "steps.txt"
    lst.write_text("\n".join(str(s) for s in steps) + "\n", encoding="utf-8")
    cmd = [py, "-m", "quantabench.md.test_area", "openmm", str(folder), "--platform", platform, "--threads", str(n),
           "--steps", str(lst), "--out", str(path), "--epsilon", *(f"{e:g}" for e in eps_list)]
    if progress is not None:          # the child keeps progress.test-area.json: all frames, and those done before
        cmd += ["--progress-total", str(int(progress[0])), "--progress-done", str(int(progress[1]))]
    echo(f"  test area: OpenMM {platform} platform, {n} threads, {len(steps)} frames ({py})")
    try:
        out = subprocess.run(cmd, env=OE.openmm_env(py, n), capture_output=True, text=True,  # noqa: S603
                             timeout=20 * 86400)       # poll() takes no more than 24 days
    finally:
        with contextlib.suppress(OSError):
            lst.unlink()
        with contextlib.suppress(OSError):
            work.rmdir()
    if out.returncode != 0:
        raise RuntimeError(f"OpenMM test-area energies failed: {(out.stderr or out.stdout).strip().splitlines()[-3:]}")


def openmm_energies(folder: str | Path, steps: Iterable[int], eps_list: Sequence[float], out_path: str | Path, *,
                    platform: str = "Reference", threads: int = 2, echo: Callable[[str], None] = print,
                    progress: tuple[int, int] | None = None) -> int:
    """In the OpenMM environment: ΔU(±ε) of the nonbonded force groups (and the cutoff shift group of a plain LJ
    cutoff) for the frames at ``steps``, appended to ``out_path``. Returns the frames done. ``progress``: (all frames,
    frames done before) to keep the folder's ``progress.test-area.json`` (``job_progress``) while it runs."""
    import openmm as mm

    from . import openmm_engine as OE

    folder = Path(folder)
    data = data_file(folder)
    model = OE.load_model(data, folder / "ff.params")
    meta = OE.read_setup(folder)
    phys = OE.physics_from_setup(meta, "slab")
    system = OE.build_system(model, phys)
    shift = OE.add_cutoff_shift(system, model, phys)
    present = {system.getForce(i).getForceGroup() for i in range(system.getNumForces())}
    groups = (OE.NONBONDED & present) | ({shift} if shift is not None else set())
    precision = "double" if platform == "Reference" else "single precision, double accumulation"
    ctx = OE.make_context(system, mm.VerletIntegrator(0.001), platform, threads=threads)
    _start_file(Path(out_path), {"engine": {"engine": f"OpenMM {platform} platform", "precision": precision,
                                            "model_from": "liquid_setup.json (OpenMM's own model)",
                                            "lj": phys.lj, "cutoff_A": phys.cutoff_A,
                                            "ewald_tolerance": phys.ewald_tolerance, "cutoff_shift": shift is not None,
                                            "energy_terms": "nonbonded force groups", "threads": threads},
                                 "rigid_molecules": True, "units": "kcal/mol, A^2"})
    mols = Molecules(model.mol, model.masses)

    def energy(x: np.ndarray, box: np.ndarray) -> float:
        b = box / 10.0
        ctx.setPeriodicBoxVectors(mm.Vec3(b[0], 0, 0), mm.Vec3(0, b[1], 0), mm.Vec3(0, 0, b[2]))
        ctx.setPositions(x / 10.0)
        return ctx.getState(getEnergy=True, groups=groups).getPotentialEnergy()._value / KCAL

    n, t0 = 0, time.time()
    counter = None
    if progress is not None:
        from .. import job_progress as JP

        writer = JP.Writer(JP.path_for(folder, "test-area"), "test-area", name=folder.name, unit="frames",
                           total=int(progress[0]), done=int(progress[1]), rate_unit="frames/min",
                           stage=f"ΔU(±ε), OpenMM {platform}").start()
        counter = JP.CountProgress(writer, int(progress[0]), int(progress[1]))
    with open(out_path, "a", encoding="utf-8") as fh:
        for step, x, box in iter_frames(folder, model.ids, set(int(s) for s in steps)):
            confs = configurations(x, box, mols, eps_list)
            e = [energy(xs, bs) for _e, xs, bs in confs]
            for k, eps in enumerate(eps_list):
                fh.write(f"{step} {eps:.6g} {box[0] * box[1]:.6f} {e[1 + 2 * k] - e[0]:.10g} "
                         f"{e[2 + 2 * k] - e[0]:.10g}\n")
            n += 1
            if counter is not None:
                counter.step(int(progress[1]) + n)
            if n % 20 == 0:
                fh.flush()
                echo(f"  test area: {n} frames (OpenMM {platform}, {n / (time.time() - t0):.2f} frames/s)")
    if counter is not None:
        counter.writer.finish("done", done=int(progress[1]) + n)
    return n


# ------------------------------------------------------------------------------------------- the estimator
def free_energy(du: np.ndarray, kT: float) -> float:
    """−kT ln⟨exp(−ΔU/kT)⟩ (kcal/mol), computed without overflow."""
    du = np.asarray(du, dtype=float)
    m = float(du.min())
    return m - kT * math.log(float(np.mean(np.exp(-(du - m) / kT))))


def sigma_pm(du_plus: np.ndarray, du_minus: np.ndarray, area: float, eps: float, kT: float) -> tuple[float, float]:
    """(σ(+ΔA), σ(−ΔA)) in mN/m."""
    return (free_energy(du_plus, kT) / area_change(area, eps) * KCAL_MOL_A2_TO_MN_M,
            free_energy(du_minus, kT) / area_change(area, -eps) * KCAL_MOL_A2_TO_MN_M)


def linearized(rows: np.ndarray, eps: float, T: float) -> np.ndarray:
    """Per-sample terms (mN/m, in step order) whose mean fluctuates as σ = ½(σ+ + σ−) does, to first order (the delta
    method): ψᵢ = ½ Σ± −kT (wᵢ±/⟨w±⟩ − 1) / ΔA±, with w = exp(−ΔU/kT). σ is a log of an average, so blocks of it are
    not plain means; these terms are, and their blocking curve gives σ's error (SIGMA-ERR-1). Rows as ``estimate``."""
    rows = rows[np.argsort(rows[:, 0])]
    kT = BOLTZ_KCAL * float(T)
    a = float(rows[:, 1].mean())
    psi = np.zeros(len(rows))
    for col, e in ((2, eps), (3, -eps)):
        du = rows[:, col]
        w = np.exp(-(du - du.min()) / kT)
        psi += 0.5 * (-kT) * (w / w.mean() - 1.0) / area_change(a, e) * KCAL_MOL_A2_TO_MN_M
    return psi


def _blocks(n: int, every_ns: float, block_ns: float, min_blocks: int, notes: list[str] | None = None) -> int:
    """Frames per block: ``block_ns`` of frames, or n / ``min_blocks`` when that gives fewer than ``min_blocks``."""
    per = max(1, int(round(block_ns / every_ns))) if every_ns > 0 else max(1, n // min_blocks)
    if n // per < min_blocks:
        per = max(1, n // min_blocks)
        if notes is not None:
            notes.append(f"{n} frames over {n * every_ns:.3g} ns: fewer than {min_blocks} blocks of {block_ns:g} ns, "
                         f"so {min_blocks} blocks of {per * every_ns:.3g} ns were used (a rough error bar)")
    return per


def _sem(v: Sequence[float]) -> float:
    v = np.asarray(v, dtype=float)
    return float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else math.nan


def estimate(rows: np.ndarray, eps: float, T: float, dt_fs: float, *, block_ns: float = 1.0, min_blocks: int = 4,
             n_blocks: int | None = None, notes: list[str] | None = None) -> dict:
    """σ(+), σ(−), their mean, block errors and diagnostics from rows (step, A, ΔU(+), ΔU(−)) of saved frames
    (``compute``) or of the on-the-fly samples (``read_on_the_fly``). Blocks: ``block_ns`` of consecutive rows (at least
    ``min_blocks``; a trailing partial block counts in the value, not in the error), or ``n_blocks`` equal parts (what
    ``md.openmm_sigma.test_area_sigma`` asks for)."""
    rows = rows[np.argsort(rows[:, 0])]
    steps, area, dup, dum = rows[:, 0], rows[:, 1], rows[:, 2], rows[:, 3]
    kT = BOLTZ_KCAL * float(T)
    a = float(area.mean())
    n = len(rows)
    every = float(np.median(np.diff(steps))) if n > 1 else 1.0
    every_ns = every * dt_fs / 1e6
    sp, sm = sigma_pm(dup, dum, a, eps, kT)
    if n_blocks:
        parts = np.array_split(np.arange(n), min(int(n_blocks), n))
        per = n / len(parts)
    else:
        per = _blocks(n, every_ns, block_ns, min_blocks, notes)
        parts = [np.arange(k * per, (k + 1) * per) for k in range(n // per)]
    nb = len(parts)
    bp, bm = [], []
    for idx in parts:
        p, m = sigma_pm(dup[idx], dum[idx], a, eps, kT)
        bp.append(p)
        bm.append(m)
    bp_, bm_ = np.array(bp), np.array(bm)
    half = n // 2
    first_order = (dup - dum) / (area_change(a, eps) - area_change(a, -eps)) * KCAL_MOL_A2_TO_MN_M
    return {"epsilon": float(eps), "area_A2": a,
            "dA_plus_A2": area_change(a, eps), "dA_minus_A2": area_change(a, -eps),
            "n_frames": int(n), "frame_every_ps": every * dt_fs / 1e3,
            "production_ns": (steps[-1] - steps[0] + every) * dt_fs / 1e6 if n else 0.0,
            "sigma_plus_mN_m": sp, "sigma_minus_mN_m": sm, "mean_mN_m": 0.5 * (sp + sm),
            "sem_mN_m": _sem(0.5 * (bp_ + bm_)), "sem_plus_mN_m": _sem(bp_), "sem_minus_mN_m": _sem(bm_),
            "diff_mN_m": sp - sm, "diff_sem_mN_m": _sem(bp_ - bm_), "n_blocks": int(nb),
            "block_ns": per * every_ns, "block_means_mN_m": [float(x) for x in 0.5 * (bp_ + bm_)],
            "first_order_mN_m": float(first_order.mean()),
            "first_half_mN_m": float(np.mean(sigma_pm(dup[:half], dum[:half], a, eps, kT))) if half > 1 else math.nan,
            "second_half_mN_m": float(np.mean(sigma_pm(dup[half:], dum[half:], a, eps, kT))) if half > 1 else math.nan,
            "du_sd_kT": float(dup.std() / kT), "du_plus_mean_kcal": float(dup.mean()),
            "du_minus_mean_kcal": float(dum.mean()), "per_frame_sd_mN_m": float(first_order.std())}


def paired_difference(rows: np.ndarray, ref: np.ndarray, eps: float, eps_ref: float, T: float, dt_fs: float, *,
                      block_ns: float = 1.0, min_blocks: int = 4) -> dict | None:
    """σ(ε) − σ(ε_ref) on the frames both have, with the error of the paired block differences."""
    common = np.intersect1d(rows[:, 0], ref[:, 0])
    if len(common) < 2 * min_blocks:
        return None
    a = rows[np.isin(rows[:, 0], common)]
    b = ref[np.isin(ref[:, 0], common)]
    a, b = a[np.argsort(a[:, 0])], b[np.argsort(b[:, 0])]
    kT = BOLTZ_KCAL * float(T)
    area = float(a[:, 1].mean())
    every_ns = float(np.median(np.diff(common))) * dt_fs / 1e6
    per = _blocks(len(common), every_ns, block_ns, min_blocks)
    d = []
    for k in range(len(common) // per):
        s = slice(k * per, (k + 1) * per)
        d.append(np.mean(sigma_pm(a[s, 2], a[s, 3], area, eps, kT)) - np.mean(sigma_pm(b[s, 2], b[s, 3], area,
                                                                                         eps_ref, kT)))
    whole = np.mean(sigma_pm(a[:, 2], a[:, 3], area, eps, kT)) - np.mean(sigma_pm(b[:, 2], b[:, 3], area, eps_ref, kT))
    return {"n_frames": int(len(common)), "diff_mN_m": float(whole), "sem_mN_m": _sem(d)}


# ------------------------------------------------------------------------------------------- the report
def _pressure_tensor(folder: Path) -> dict | None:
    """The pressure-tensor σ of ``surface_tension.json`` (``md surface-tension``), if there is one."""
    p = folder / "surface_tension.json"
    try:
        r = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    s = r.get("sigma") or {}
    if "mean_mN_m" not in s:
        return None
    out = {"mean_mN_m": s["mean_mN_m"], "sem_mN_m": s.get("sem_mN_m"),
           "source": s.get("source") or ("LAMMPS pressure tensor (pressure_tensor.txt)" if r.get("engine") != "openmm"
                                         else "pressure tensor"),
           "estimator": r.get("sigma_estimator") or s.get("estimator"), "analyzed": r.get("analyzed")}
    otf = r.get("sigma_on_the_fly")
    if otf and "mean_mN_m" in otf:
        out["on_the_fly"] = {"mean_mN_m": otf["mean_mN_m"], "sem_mN_m": otf.get("sem_mN_m"),
                             "check": otf.get("check"), "source": otf.get("source")}
    return out


def _on_the_fly(folder: Path, out: dict, data: dict, checks: list, *, skip: int, T: float, dt: float, block_ns: float,
                min_blocks: int) -> None:
    """The run's own on-the-fly test-area samples beside the post-hoc ones: their σ over all samples, and both on the
    steps they share (same ε), which must agree."""
    got = read_on_the_fly(folder)
    if got is None:
        return
    e, rows = got
    rows = rows[rows[:, 0] >= skip]
    if len(rows) < 2 * min_blocks:
        return
    est = estimate(rows, e, T, dt, block_ns=block_ns, min_blocks=min_blocks)
    from .openmm_sigma import read_kb_precision

    prec = read_kb_precision(folder, "test_area.txt")
    if not prec:                     # a file from before GPU-SCREEN-2: the run's platform and precision, from its header
        with contextlib.suppress(OSError, IndexError):
            head = (folder / "test_area.txt").read_text(encoding="utf-8", errors="replace").split("\n", 1)[0]
            prec = {"precision": head.split("OpenMM engine, ", 1)[1].split(")", 1)[0] + " (the run's own context)"}
    rec = {"epsilon": e, "n_samples": est["n_frames"], "sample_every_fs": est["frame_every_ps"] * 1e3,
           "mean_mN_m": est["mean_mN_m"], "sem_mN_m": est["sem_mN_m"], "sigma_plus_mN_m": est["sigma_plus_mN_m"],
           "sigma_minus_mN_m": est["sigma_minus_mN_m"], "n_blocks": est["n_blocks"],
           "precision": (prec or {}).get("precision") or "the run's precision"}
    key = round(e, 12)
    if key in data:
        ph = data[key]
        common = np.intersect1d(rows[:, 0], ph[:, 0])
        if len(common) >= 2 * min_blocks:
            a = rows[np.isin(rows[:, 0], common)]
            b = ph[np.isin(ph[:, 0], common)]
            same_a = estimate(a, e, T, dt, block_ns=block_ns, min_blocks=min_blocks)
            same_b = estimate(b, e, T, dt, block_ns=block_ns, min_blocks=min_blocks)
            pd = paired_difference(a, b, e, e, T, dt, block_ns=block_ns, min_blocks=min_blocks)
            du = np.concatenate([a[:, 2] - b[:, 2], a[:, 3] - b[:, 3]])
            rec["same_frames"] = {"n_frames": int(len(common)), "on_the_fly_mN_m": same_a["mean_mN_m"],
                                  "post_hoc_mN_m": same_b["mean_mN_m"], "diff_mN_m": pd["diff_mN_m"] if pd else math.nan,
                                  "sem_mN_m": pd["sem_mN_m"] if pd else math.nan,
                                  "du_diff_mean_kcal": float(du.mean()), "du_diff_rms_kcal": float(np.sqrt((du * du).mean()))}
            if pd and math.isfinite(pd["sem_mN_m"]):
                ok = abs(pd["diff_mN_m"]) <= 0.1 + 2.0 * pd["sem_mN_m"]
                checks.append({"check": "on-the-fly test area vs this one, same frames", "ok": bool(ok),
                               "detail": f"{pd['diff_mN_m']:+.3f} ± {pd['sem_mN_m']:.3f} mN/m over {len(common)} frames "
                                         f"(on the fly at {rec['precision']}; dU differs by "
                                         f"{rec['same_frames']['du_diff_rms_kcal']:.2g} kcal/mol rms)"})
    out["on_the_fly"] = rec


def analyze(folder: str | Path, *, engine: str = "lammps", platform: str = "Reference", eps: float | None = None,
            skip_ns: float | None = None, block_ns: float = 1.0, min_blocks: int = 4) -> dict:
    """The test-area σ of a folder from its energies file: the main ε (``eps``, else ``EPSILON`` if computed, else the
    smallest), every other ε computed on the same frames, the checks and the pressure-tensor σ beside it."""
    from datetime import datetime

    from .. import __version__

    folder = Path(folder)
    label = engine_label(engine, platform)
    path = energies_path(folder, label)
    data = read_energies(path)
    if not data:
        raise FileNotFoundError(f"{path}: no test-area energies yet (quantabench-cli md test-area computes them)")
    box = _slab_box(folder)
    setup = {}
    with contextlib.suppress(OSError, ValueError):
        setup = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    cfg = setup.get("config") or {}
    T = float(box.get("T") or cfg.get("temperature") or 298.15)
    dt = float(box.get("dt") or cfg.get("timestep") or 1.0)
    _steps, skip = production_steps(folder, skip_ns)
    data = {e: r[r[:, 0] >= skip] for e, r in data.items()}
    data = {e: r for e, r in data.items() if len(r) >= 2 * min_blocks}
    if not data:
        raise ValueError(f"fewer than {2 * min_blocks} production frames with test-area energies after the first "
                         f"{skip * dt / 1e6:g} ns")
    main_eps = round(float(eps), 12) if eps is not None else (round(EPSILON, 12) if round(EPSILON, 12) in data
                                                             else min(data))
    if main_eps not in data:
        raise ValueError(f"no energies for epsilon {main_eps:g} (have {', '.join(f'{e:g}' for e in data)})")
    notes: list[str] = []
    checks: list[dict] = []
    main = estimate(data[main_eps], main_eps, T, dt, block_ns=block_ns, min_blocks=min_blocks, notes=notes)
    window = []
    for e in sorted(data):
        est = main if e == main_eps else estimate(data[e], e, T, dt, block_ns=block_ns, min_blocks=min_blocks)
        row = {k: est[k] for k in ("epsilon", "n_frames", "sigma_plus_mN_m", "sigma_minus_mN_m",
                                   "mean_mN_m", "sem_mN_m", "diff_mN_m", "diff_sem_mN_m", "du_sd_kT",
                                   "first_order_mN_m")}
        if e != main_eps:
            row["vs_main"] = paired_difference(data[e], data[main_eps], e, main_eps, T, dt, block_ns=block_ns,
                                               min_blocks=min_blocks)
        window.append(row)
    head = read_header(path)
    frames = frame_file(folder)
    out = {"folder": str(folder), "generator": f"QuantaBench {__version__}",
           "analyzed": datetime.now().isoformat(timespec="seconds"),
           "method": "test-area (Gloor, Jackson, Blas & de Miguel 2005, J. Chem. Phys. 123, 134703), central "
                     "difference of the +eps and -eps free energies, molecules rigid",
           "molecule": (setup.get("molecule") or {}).get("name"), "forcefield": (setup.get("molecule") or {}).get("label"),
           "dispersion": cfg.get("dispersion"), "n_molecules": setup.get("n_molecules"),
           "temperature_K": T, "timestep_fs": dt, "box_A": [box.get("lx"), box.get("ly"), box.get("lz")],
           "skip_ns": skip * dt / 1e6, "frames_file": frames.name if frames else None,
           "frames_thinned": (folder / "slab_frames_thinned.json").is_file(),
           "engine": label, "energy": head.get("engine") or {}, "epsilon": main_eps,
           "scaling": "each interface's area by (1 +- eps): x, y by sqrt(1 +- eps), z by 1/(1 +- eps); dA = +-eps*2A for both "
               "interfaces (md.openmm_run.strained, as the on-the-fly sampler)",
           "sigma": main, "epsilon_window": window}
    # --- checks ---
    ok_pm = abs(main["diff_mN_m"]) <= PM_SIGMAS * main["sem_mN_m"] if math.isfinite(main["sem_mN_m"]) else False
    checks.append({"check": "the +dA and -dA estimates agree", "ok": bool(ok_pm),
                   "detail": f"sigma(+) {main['sigma_plus_mN_m']:.2f}, sigma(-) {main['sigma_minus_mN_m']:.2f}: "
                             f"difference {main['diff_mN_m']:+.3f} ± {main['diff_sem_mN_m']:.3f} mN/m (paired), "
                             f"within {PM_SIGMAS:g} x sigma's error {main['sem_mN_m']:.2f}" if ok_pm else
                             f"sigma(+) {main['sigma_plus_mN_m']:.2f}, sigma(-) {main['sigma_minus_mN_m']:.2f}: "
                             f"difference {main['diff_mN_m']:+.3f} ± {main['diff_sem_mN_m']:.3f} mN/m, more than "
                             f"{PM_SIGMAS:g} x sigma's error {main['sem_mN_m']:.2f}: eps too large?"})
    checks.append({"check": "spread of dU below kT", "ok": bool(main["du_sd_kT"] <= SPREAD_MAX_KT),
                   "detail": f"sd(dU+) = {main['du_sd_kT']:.2f} kT at eps {main_eps:g}"
                             + ("" if main["du_sd_kT"] <= SPREAD_MAX_KT else
                                ": the exponential average rests on few frames; use a smaller eps")})
    paired = [w for w in window if w.get("vs_main") and math.isfinite(w["vs_main"]["sem_mN_m"])]
    smaller = [w for w in paired if w["epsilon"] < main_eps]
    if smaller:              # the main ε is inside the window if the smaller ones give the same σ (larger ones may not)
        flat = [w for w in smaller if abs(w["vs_main"]["diff_mN_m"]) <= 2.0 * w["vs_main"]["sem_mN_m"] + 0.05]
        checks.append({"check": "sigma independent of eps", "ok": bool(len(flat) == len(smaller)),
                       "detail": "; ".join(f"eps {w['epsilon']:g}: {w['vs_main']['diff_mN_m']:+.3f} ± "
                                           f"{w['vs_main']['sem_mN_m']:.3f}" for w in paired)
                                 + f" mN/m against eps {main_eps:g} on the same frames (the smaller eps decide)"
                                 + ("" if len(flat) == len(smaller) else ": eps too large, sigma still changes")})
    _on_the_fly(folder, out, data, checks, skip=skip, T=T, dt=dt, block_ns=block_ns, min_blocks=min_blocks)
    pt = _pressure_tensor(folder)
    if pt is not None:
        out["pressure_tensor"] = pt
        if pt.get("sem_mN_m") is not None and math.isfinite(main["sem_mN_m"]):
            d = main["mean_mN_m"] - float(pt["mean_mN_m"])
            e = math.hypot(main["sem_mN_m"], float(pt["sem_mN_m"]))
            out["vs_pressure_tensor"] = {"diff_mN_m": d, "sem_mN_m": e}
            checks.append({"check": "test area vs the pressure tensor", "ok": bool(abs(d) <= 2.0 * e),
                           "detail": f"{main['mean_mN_m']:.2f} ± {main['sem_mN_m']:.2f} against "
                                     f"{float(pt['mean_mN_m']):.2f} ± {float(pt['sem_mN_m']):.2f} "
                                     f"({pt.get('source')}): {d:+.2f} ± {e:.2f} mN/m"})
    if out["frames_thinned"]:
        notes.append("the frames were thinned after md surface-tension's check (every 10th kept): the error bar is "
                     "that of the frames that are left")
    if main["n_frames"] < 1000:
        notes.append(f"{main['n_frames']} production frames: the error bar is set by the number of independent frames "
                     f"(about {main['per_frame_sd_mN_m']:.0f} mN/m per frame here)")
    if cfg.get("dispersion") and str(cfg.get("dispersion")).lower() != "ewald":
        notes.append("a plain LJ cutoff: this is the raw sigma of the truncated (shifted) potential; the LJ tail "
                     "beyond rc is added in md surface-tension's report, not here")
    out["checks"] = checks
    out["notes"] = notes
    return out


def write_report(folder: str | Path, result: dict) -> tuple[Path, Path]:
    folder = Path(folder)
    js = folder / REPORT_JSON
    md = folder / REPORT_MD
    js.write_text(json.dumps(result, indent=1, default=float) + "\n", encoding="utf-8")
    md.write_text(format_report(result) + "\n", encoding="utf-8")
    return js, md


def _f(x, fmt: str = ".2f") -> str:
    return "n/a" if x is None or (isinstance(x, float) and not math.isfinite(x)) else format(x, fmt)


def format_report(r: dict) -> str:
    s = r["sigma"]
    en = r.get("energy") or {}
    box = r.get("box_A") or [None, None, None]
    boxs = " x ".join(_f(b, ".2f") for b in box) if all(b is not None for b in box) else "n/a"
    L = [f"# Surface tension by the test-area method: {r.get('molecule') or '?'} ({r.get('dispersion') or '?'})", "",
         f"- {r.get('forcefield') or ''}".rstrip(),
         f"- {r.get('n_molecules') or '?'} molecules, T = {r['temperature_K']:g} K, box {boxs} Å",
         f"- Frames: {s['n_frames']} production frames every {s['frame_every_ps']:g} ps ({r.get('frames_file')}"
         + (", thinned" if r.get("frames_thinned") else "") + f"), {s['production_ns']:.3g} ns after skipping "
         f"{r['skip_ns']:g} ns",
         f"- Area change: each interface's area A by the factor (1 ± ε), ε = {s['epsilon']:g} (x and y by √(1 ± ε), z by "
         f"1/(1 ± ε); ΔA = ±ε·2A = {s['dA_plus_A2']:+.3f} / {s['dA_minus_A2']:+.3f} Å² for both interfaces); molecules "
         "rigid, their centres of mass scaled",
         f"- Energy: {en.get('engine', r['engine'])}, {en.get('precision', '?')} precision, {en.get('energy_terms', '?')}"
         + (f"; model from {en['model_from']}" if en.get("model_from") else "")
         + (f"; {en['pair_style']} + {en['kspace_style']}" if en.get("pair_style") else "")
         + (f", Coulomb k-space {en['coulomb_kspace_accuracy']:g}" if en.get("coulomb_kspace_accuracy") else "")
         + ("; LJ shifted at rc" if en.get("cutoff_shift") else ""), "",
         "| quantity | value |", "|---|---|",
         f"| **σ (mN/m)**, mean of +ΔA and −ΔA | **{s['mean_mN_m']:.2f} ± {_f(s['sem_mN_m'])}** ({s['n_blocks']} blocks "
         f"of {s['block_ns']:.3g} ns) |",
         f"| σ(+ΔA) / σ(−ΔA) | {s['sigma_plus_mN_m']:.2f} ± {_f(s['sem_plus_mN_m'])} / {s['sigma_minus_mN_m']:.2f} ± "
         f"{_f(s['sem_minus_mN_m'])} |",
         f"| σ(+ΔA) − σ(−ΔA), same frames | {s['diff_mN_m']:+.3f} ± {_f(s['diff_sem_mN_m'], '.3f')} |",
         f"| first / second half | {_f(s['first_half_mN_m'])} / {_f(s['second_half_mN_m'])} |",
         f"| ⟨ΔU(+)⟩, ⟨ΔU(−)⟩ (kcal/mol); spread of ΔU(+) | {s['du_plus_mean_kcal']:+.4f}, {s['du_minus_mean_kcal']:+.4f}; "
         f"{s['du_sd_kT']:.2f} kT |",
         f"| first order, ⟨ΔU(+) − ΔU(−)⟩ / (ΔA(+) − ΔA(−)) (the molecular virial) | {s['first_order_mN_m']:.2f} "
         f"({s['per_frame_sd_mN_m']:.0f} mN/m per frame) |"]
    pt = r.get("pressure_tensor")
    if pt:
        L.append(f"| σ from the pressure tensor ({pt.get('source')}) | {float(pt['mean_mN_m']):.2f} ± "
                 f"{_f(pt.get('sem_mN_m'))} |")
        v = r.get("vs_pressure_tensor")
        if v:
            L.append(f"| test area − pressure tensor | {v['diff_mN_m']:+.2f} ± {v['sem_mN_m']:.2f} |")
        otf = pt.get("on_the_fly")
        if otf:
            chk = otf.get("check") or {}
            L.append(f"| on-the-fly σ (its check against the rerun failed: {_f(chk.get('mean_diff_mN_m'), '+.3f')} ± "
                     f"{_f(chk.get('sem_diff_mN_m'), '.3f')}) | {float(otf['mean_mN_m']):.2f} ± {_f(otf.get('sem_mN_m'))} |")
    o = r.get("on_the_fly")
    if o:
        L.append(f"| σ from the run's own on-the-fly test-area samples (test_area.txt, ε {o['epsilon']:g}, every "
                 f"{o['sample_every_fs']:g} fs, {o['precision']}) | {o['mean_mN_m']:.2f} ± {_f(o['sem_mN_m'])} "
                 f"({o['n_samples']} samples) |")
        sf = o.get("same_frames")
        if sf:
            L.append(f"| on the fly − this, same {sf['n_frames']} frames | {_f(sf['diff_mN_m'], '+.3f')} ± "
                     f"{_f(sf['sem_mN_m'], '.3f')} ({sf['on_the_fly_mN_m']:.2f} against {sf['post_hoc_mN_m']:.2f}) |")
    w = r.get("epsilon_window") or []
    if len(w) > 1:
        L += ["", "## σ against ε (the same frames)", "",
              "| ε (ΔA/A) | frames | σ(+ΔA) | σ(−ΔA) | σ | σ − σ(main ε), paired | σ(+) − σ(−) | spread of ΔU (kT) |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for x in w:
            vm = x.get("vs_main")
            L.append(f"| {x['epsilon']:g}{' (main)' if x['epsilon'] == r['epsilon'] else ''} | {x['n_frames']} | {x['sigma_plus_mN_m']:.2f} | {x['sigma_minus_mN_m']:.2f} | "
                     f"{x['mean_mN_m']:.2f} ± {_f(x['sem_mN_m'])} | "
                     + (f"{vm['diff_mN_m']:+.3f} ± {_f(vm['sem_mN_m'], '.3f')} ({vm['n_frames']})" if vm else "—")
                     + f" | {x['diff_mN_m']:+.3f} ± {_f(x['diff_sem_mN_m'], '.3f')} | {x['du_sd_kT']:.2f} |")
    L += ["", "## Checks", ""]
    for c in r.get("checks", []):
        L.append(f"- {'ok' if c['ok'] else 'FAIL'}: {c['check']}: {c['detail']}")
    if r.get("notes"):
        L += ["", "## Notes", ""] + [f"- {n}" for n in r["notes"]]
    L += ["", "σ(±) = −kT ln⟨exp(−ΔU(±)/kT)⟩ / ΔA(±), σ = (σ(+) + σ(−))/2 (Gloor et al. 2005, Eq. 64); "
          f"1 kcal/mol/Å² = {KCAL_MOL_A2_TO_MN_M:.1f} mN/m. {r.get('generator')}, {r.get('analyzed')}."]
    return "\n".join(L)


# ------------------------------------------------------------------------------------------- command line (OpenMM)
def _main(argv: Sequence[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(prog="python -m quantabench.md.test_area")
    sub = ap.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("openmm", help="test-area energies with OpenMM (run in the OpenMM environment)")
    o.add_argument("folder")
    o.add_argument("--platform", default="Reference", choices=OPENMM_PLATFORMS)
    o.add_argument("--threads", type=int, default=2)
    o.add_argument("--steps", required=True, help="file with the frames' steps, one per line")
    o.add_argument("--out", required=True)
    o.add_argument("--epsilon", type=float, nargs="+", default=[EPSILON])
    o.add_argument("--progress-total", type=int, help="all frames of the folder (keeps progress.test-area.json)")
    o.add_argument("--progress-done", type=int, default=0, help="frames done before this call")
    args = ap.parse_args(argv)
    os.environ.setdefault("OPENMM_CPU_THREADS", str(args.threads))
    steps = [int(x) for x in Path(args.steps).read_text(encoding="utf-8").split()]
    progress = (args.progress_total, args.progress_done) if args.progress_total else None
    openmm_energies(args.folder, steps, args.epsilon, args.out, platform=args.platform, threads=args.threads,
                    progress=progress)
    return 0


if __name__ == "__main__":
    sys.exit(_main())
