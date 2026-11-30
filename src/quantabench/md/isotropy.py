"""How isotropic a liquid box is (SLAB-START-1): the order its molecules' axes keep.

A liquid slab starts from a lattice (``md.liquid.pack_lattice``). Before SLAB-START-1 every molecule there was aligned
on its principal axes, and alignment left over from that start would bias the surface tension. Two checks:

* **after the bulk NPT** (``bulk_isotropy``; the run supervisor writes ``isotropy.json`` once the bulk part is done,
  ``md surface-tension`` reads it or computes it): the nematic order parameter S of the molecules' axes in
  ``bulk_final.data`` (and, for comparison, in the start, ``system.data``) and their alignment with the lattice axes,
  ⟨P2(u·x)⟩, ⟨P2(u·y)⟩ and ⟨P2(u·z)⟩;
* **per production block of the slab** (``slab_isotropy``, in ``md surface-tension``'s report): S in the slab's centre
  and in its two interfacial layers, from the saved frames (``slab.dcd`` of an OpenMM run, ``slab.lammpstrj`` of a
  LAMMPS one), next to each block's σ, with each layer's ⟨P2(cos θ)⟩ to the surface normal z. A ``warn`` when the
  centre is ordered in a block or its S trends over the production run. For a chain molecule (a carbon backbone of four
  or more carbons in a row) also the fraction of backbone C-C-C-C dihedrals that are gauche (|φ| < 120°), per block
  and in the bulk files: what a start's conformer leaves behind.

The axis of a molecule is the eigenvector of its mass-weighted gyration tensor that stands apart (``axis_kind``):
the longest axis of a rod-like (prolate) molecule such as a perfluoroalkane, the normal of a disc-like (oblate) one
such as C6F6's ring. S is the largest eigenvalue of Q = ⟨(3 u⊗u − I)/2⟩ over the molecules (de Gennes & Prost, The
Physics of Liquid Crystals, 1993): 1 when every axis is parallel, and for N randomly oriented molecules not 0 but a
positive number that falls as N grows. So S is compared with the isotropic baseline for the same N, computed from
``BASELINE_SAMPLES`` sets of N random unit vectors (``isotropic_baseline``: its mean, standard deviation and 99th
percentile), never with a fixed number.

An isotropic liquid is not N independent vectors: neighbouring molecules align a little (perfluoroalkane neighbours
within 7 Å have ⟨P2(u_i·u_j)⟩ ≈ 0.17-0.24, the ordering analysis of 2026-11-29), which raises its S as fewer
independent molecules would: the slabs of C6F14-C9F20 read S ≈ 0.05-0.08 in their centres against a random-vector
baseline of ≈ 0.04-0.05. ``local_g2`` measures that from the frame itself, the second-rank Kirkwood factor over each
molecule's neighbours, G2 = 1 + ⟨Σ_{j near i} P2(u_i·u_j)⟩ (centres within ``NEIGHBOUR_RADIUS`` times the volume per
molecule's cube root; 1 for independent orientations), and the baseline used for the verdict is the random-vector one
for N/G2 molecules (E[tr Q²] = 3 G2 / 2N for an isotropic sample; the standard deviation of a mean ⟨P2(u·e)⟩ grows
by √G2 too). Both baselines are reported. A box is ``ok`` when its S is at most that 99th percentile and each
lattice-axis ⟨P2⟩ is within ±3 standard deviations of 0 (√(G2/(5N))). Long-range order is not hidden by this: a
nematic's S stays far above the baseline of N/G2 molecules (S = 0.3 against ~0.1).

numpy only (and ``md.openmm_engine``'s data-file reader and ``md.dcd``), so the supervisor and the OpenMM environment
can import it.
"""

from __future__ import annotations

import functools
import json
import math
from collections.abc import Iterator, Sequence
from pathlib import Path

import numpy as np

ISOTROPY_FILE = "isotropy.json"
#: random sets of N unit vectors behind each baseline (S's 99th percentile to about ±5 %)
BASELINE_SAMPLES = 4000
BASELINE_SEED = 20261129
#: an axis is not defined for a near-spherical molecule (CF4, SF6): gyration eigenvalues within this fraction
SPHERICAL = 0.15
#: lattice-axis ⟨P2⟩ allowed for an isotropic box: this many standard deviations of a mean of N random vectors
P2_SIGMAS = 3.0
#: a trend of the centre's S over the blocks: |slope| above this many standard errors ...
TREND_SIGMAS = 3.0
#: ... and a change over the production run larger than the isotropic baseline's standard deviation for its N
#: neighbours of ``local_g2``: centres within this many times the cube root of the volume per molecule (~14 neighbours)
NEIGHBOUR_RADIUS = 1.5


# ------------------------------------------------------------------------------------------- axes and order
def gyration(positions: np.ndarray, masses: np.ndarray | None = None) -> np.ndarray:
    """The mass-weighted gyration tensor (3, 3) of one molecule (Å²)."""
    x = np.asarray(positions, dtype=float)
    w = np.ones(len(x)) if masses is None else np.asarray(masses, dtype=float)
    d = x - (x * w[:, None]).sum(axis=0) / w.sum()
    return np.einsum("ai,aj,a->ij", d, d, w) / w.sum()


def axis_kind(positions: np.ndarray, masses: np.ndarray | None = None) -> str:
    """"long" for a rod-like molecule (its longest axis), "normal" for a disc-like one (its shortest: a ring's
    normal), "none" for a near-spherical one (no axis to order)."""
    lam = np.linalg.eigvalsh(gyration(positions, masses))
    if lam[2] <= 0 or (lam[2] - lam[0]) / lam[2] < SPHERICAL:
        return "none"
    return "normal" if (lam[2] - lam[1]) < (lam[1] - lam[0]) else "long"


def molecule_axes(x: np.ndarray, n_mol: int, kind: str, masses: np.ndarray | None = None
                  ) -> tuple[np.ndarray, np.ndarray]:
    """(unit axes (n_mol, 3), centres of mass (n_mol, 3)) of ``n_mol`` molecules of equal size stored one after
    another in ``x`` (each one whole). ``kind``: "long" or "normal" (``axis_kind``)."""
    x = np.asarray(x, dtype=float)
    na = len(x) // int(n_mol)
    if na * int(n_mol) != len(x):
        raise ValueError(f"{len(x)} atoms are not {n_mol} molecules of equal size")
    X = x.reshape(n_mol, na, 3)
    w = np.ones((n_mol, na)) if masses is None else np.asarray(masses, dtype=float).reshape(n_mol, na)
    wsum = w.sum(axis=1)
    c = (X * w[..., None]).sum(axis=1) / wsum[:, None]
    d = X - c[:, None, :]
    G = np.einsum("mai,maj,ma->mij", d, d, w) / wsum[:, None, None]
    _lam, vec = np.linalg.eigh(G)                  # ascending eigenvalues; eigenvectors in the columns
    u = vec[:, :, 2] if kind == "long" else vec[:, :, 0]
    return u, c


def order_tensor(u: np.ndarray) -> np.ndarray:
    """Q = ⟨(3 u⊗u − I)/2⟩ of unit vectors ``u`` (n, 3)."""
    u = np.asarray(u, dtype=float)
    return 1.5 * (u.T @ u) / len(u) - 0.5 * np.eye(3)


def nematic(u: np.ndarray) -> tuple[float, np.ndarray]:
    """(S, director): the largest eigenvalue of the order tensor and its eigenvector."""
    lam, vec = np.linalg.eigh(order_tensor(u))
    return float(lam[-1]), vec[:, -1]


def axis_p2(u: np.ndarray) -> np.ndarray:
    """⟨P2(u·e)⟩ along x, y and z: 1 for axes all along that direction, −0.5 for axes all perpendicular to it."""
    u = np.asarray(u, dtype=float)
    return 1.5 * (u * u).mean(axis=0) - 0.5


def local_g2(u: np.ndarray, c: np.ndarray, box: Sequence[float], radius: float) -> float:
    """G2 = 1 + ⟨Σ_{j≠i, |c_i − c_j| < radius} P2(u_i·u_j)⟩_i of axes ``u`` and centres ``c`` (minimum image in
    ``box``): the second-rank Kirkwood factor over neighbours (the module docstring). At least 1."""
    u, c = np.asarray(u, dtype=float), np.asarray(c, dtype=float)
    n = len(u)
    if n < 2 or not radius or radius <= 0:
        return 1.0
    b = np.asarray(box, dtype=float)
    total = 0.0
    for s in range(0, n, 512):
        e = min(n, s + 512)
        d = c[s:e, None, :] - c[None, :, :]
        d -= b * np.round(d / b)
        near = (d * d).sum(axis=2) < radius * radius
        near[np.arange(e - s), np.arange(s, e)] = False
        cos = u[s:e] @ u.T
        total += float((1.5 * cos * cos - 0.5)[near].sum())
    return max(1.0, 1.0 + total / n)


def liquid_baseline(n: float, g2: float) -> dict:
    """The random-vector baseline for n / g2 independent molecules (``local_g2``), with ``n``, ``g2`` and the
    effective count recorded."""
    n_eff = max(2, int(round(float(n) / max(1.0, float(g2)))))
    b = dict(isotropic_baseline(n_eff))
    b.update(n_molecules=float(n), g2=float(g2), n_effective=n_eff,
             p2_std=math.sqrt(max(1.0, float(g2)) / (5.0 * max(1.0, float(n)))))
    return b


@functools.lru_cache(maxsize=512)
def isotropic_baseline(n: int, samples: int = BASELINE_SAMPLES, seed: int = BASELINE_SEED) -> dict:
    """S of ``n`` randomly oriented molecules: mean, standard deviation, 95th and 99th percentile over ``samples``
    random sets (seeded, so the same n always gives the same numbers), and the standard deviation of a mean ⟨P2⟩."""
    n = int(n)
    if n < 2:
        return {"n": n, "samples": 0, "mean": math.nan, "std": math.nan, "p95": math.nan, "p99": math.nan,
                "p2_std": math.nan}
    rng = np.random.default_rng([int(seed), n])
    out = np.empty(int(samples))
    chunk = max(1, min(int(samples), 2_000_000 // (3 * n)))
    eye = 0.5 * np.eye(3)
    for k in range(0, int(samples), chunk):
        m = min(chunk, int(samples) - k)
        v = rng.normal(size=(m, n, 3))
        v /= np.linalg.norm(v, axis=2, keepdims=True)
        Q = 1.5 * np.einsum("cni,cnj->cij", v, v) / n - eye
        out[k:k + m] = np.linalg.eigvalsh(Q)[:, -1]
    return {"n": n, "samples": int(samples), "mean": float(out.mean()), "std": float(out.std(ddof=1)),
            "p95": float(np.percentile(out, 95)), "p99": float(np.percentile(out, 99)),
            "p2_std": math.sqrt(1.0 / (5.0 * n))}


# ------------------------------------------------------------------------------------------- one box
def box_order(x: np.ndarray, n_mol: int, kind: str, masses: np.ndarray | None = None,
              box: Sequence[float] | None = None) -> dict:
    """S, director and lattice-axis ⟨P2⟩ of a box of ``n_mol`` equal molecules, with the isotropic baselines and the
    verdict (``ok``: S ≤ the liquid baseline's 99th percentile and every |⟨P2⟩| ≤ ``P2_SIGMAS`` standard deviations).
    ``box`` (periodic lengths, Å): measure the neighbours' alignment (``local_g2``) for the liquid baseline; without
    it G2 = 1 (a packed start, whose molecules are independent by construction)."""
    u, c = molecule_axes(x, n_mol, kind, masses)
    s, director = nematic(u)
    p2 = axis_p2(u)
    g2, radius = 1.0, None
    if box is not None:
        radius = NEIGHBOUR_RADIUS * (float(np.prod(box)) / n_mol) ** (1.0 / 3.0)
        g2 = local_g2(u, c, box, radius)
    base = isotropic_baseline(n_mol)
    liq = liquid_baseline(n_mol, g2)
    p2_lim = P2_SIGMAS * liq["p2_std"]
    return {"S": s, "director": [float(v) for v in director], "p2_xyz": [float(v) for v in p2], "n": int(n_mol),
            "baseline": base, "liquid_baseline": liq, "neighbour_radius_A": radius, "p2_limit": p2_lim,
            "ok": bool(s <= liq["p99"] and float(np.max(np.abs(p2))) <= p2_lim)}


def carbon_backbone(model, n_atoms_per_mol: int) -> np.ndarray | None:
    """The first molecule's carbons in chain order (indices within the molecule), when they form one unbranched
    chain of at least 4 (a perfluoroalkane's or an alkane's backbone); None otherwise (rings, branches)."""
    carbons = {i for i in range(n_atoms_per_mol) if abs(float(model.masses[i]) - 12.011) < 0.05}
    if len(carbons) < 4:
        return None
    nb: dict[int, list[int]] = {c: [] for c in carbons}
    for b in model.bonds:
        i, j = int(b[0]), int(b[1])
        if i in carbons and j in carbons:
            nb[i].append(j)
            nb[j].append(i)
    ends = [c for c in carbons if len(nb[c]) == 1]
    if len(ends) != 2 or any(len(v) > 2 for v in nb.values()):
        return None
    order, prev = [min(ends)], None
    while len(order) < len(carbons):
        nxt = [k for k in nb[order[-1]] if k != prev]
        if not nxt:
            return None
        prev = order[-1]
        order.append(nxt[0])
    return np.array(order)


def gauche_fraction(x: np.ndarray, n_mol: int, chain: np.ndarray) -> float:
    """The fraction of backbone dihedrals (``chain``: atom indices within each molecule, in order) with |φ| < 120°,
    over ``n_mol`` equal molecules stored one after another in ``x`` (each whole)."""
    X = np.asarray(x, dtype=float).reshape(int(n_mol), -1, 3)[:, chain]
    b1, b2, b3 = X[:, 1:-2] - X[:, :-3], X[:, 2:-1] - X[:, 1:-2], X[:, 3:] - X[:, 2:-1]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    y = np.linalg.norm(b2, axis=2) * np.einsum("mdi,mdi->md", b1, n2)
    phi = np.degrees(np.arctan2(y, np.einsum("mdi,mdi->md", n1, n2)))
    return float((np.abs(phi) < 120.0).mean())


def _equal_molecules(mol: np.ndarray) -> int | None:
    """The number of molecules when the atoms are stored molecule after molecule in equal sizes, else None."""
    mol = np.asarray(mol)
    ids, counts = np.unique(mol, return_counts=True)
    if len(ids) < 2 or np.any(counts != counts[0]) or np.any(np.diff(mol) < 0):
        return None
    return int(len(ids))


def data_order(path: str | Path, kind: str | None = None) -> dict | None:
    """``box_order`` of a LAMMPS data file of one liquid (positions unwrapped by their image flags); None when its
    molecules are not all the same size or have no axis."""
    from . import openmm_engine as OE

    model = OE.load_model(path)
    n_mol = _equal_molecules(model.mol)
    if n_mol is None:
        return None
    na = model.n_atoms // n_mol
    kind = kind or axis_kind(model.positions[:na], model.masses[:na])
    if kind == "none":
        return None
    out = box_order(model.positions, n_mol, kind, model.masses, box=model.box_len)
    out["axis"] = kind
    out["file"] = Path(path).name
    chain = carbon_backbone(model, na)
    if chain is not None:
        out["gauche"] = gauche_fraction(model.positions, n_mol, chain)
    return out


def bulk_isotropy(folder: str | Path) -> dict | None:
    """The start (``system.data``) and the end of the bulk NPT (``bulk_final.data``) of a liquid-slab folder; None
    before the bulk part has finished. ``ok`` is the bulk's verdict."""
    folder = Path(folder)
    end = folder / "bulk_final.data"
    if not end.is_file():
        return None
    start = data_order(folder / "system.data") if (folder / "system.data").is_file() else None
    after = data_order(end, kind=(start or {}).get("axis"))
    if after is None:
        return None
    setup = {}
    try:
        setup = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        pass
    cfg = setup.get("config") or {}
    return {"axis": after["axis"], "start": start, "after_bulk": after, "ok": after["ok"],
            "orientation": cfg.get("orientation", "aligned"), "packing": setup.get("packing"),
            "anneal_temperature": cfg.get("anneal_temperature")}


def bulk_check(r: dict) -> dict:
    """The ``ok``/``warn`` line of ``md surface-tension``'s report for ``bulk_isotropy``'s result."""
    a = r["after_bulk"]
    b = a["baseline"]
    q = a.get("liquid_baseline") or b
    p2 = a["p2_xyz"]
    axis = "long axes" if r.get("axis") == "long" else "ring/plane normals"
    detail = (f"S {a['S']:.3f} of the {axis} after the bulk NPT; isotropic baseline {q['mean']:.3f} ± {q['std']:.3f} "
              f"(99th percentile {q['p99']:.3f}) for {a['n']} molecules with this liquid's neighbour alignment "
              f"(G2 {q.get('g2', 1.0):.2f}: {q.get('n_effective', a['n'])} independent), {b['mean']:.3f} (99th "
              f"{b['p99']:.3f}) for {a['n']} random ones; along the lattice axes ⟨P2⟩ x {p2[0]:+.3f}, y {p2[1]:+.3f}, "
              f"z {p2[2]:+.3f} (isotropic within ±{a['p2_limit']:.3f})")
    s = r.get("start")
    if s:
        detail += f"; the start had S {s['S']:.3f} ({r.get('orientation') or 'aligned'} lattice)" \
            if r.get("packing") in (None, "lattice") else f"; the start had S {s['S']:.3f}"
    if "gauche" in a:
        detail += (f"; backbone gauche {a['gauche']:.1%}" + (f" (start {s['gauche']:.1%})" if s and "gauche" in s
                                                              else ""))
    if not a["ok"]:
        detail += ": the bulk keeps order from its start (or the model orders at this temperature)"
    return {"check": "bulk isotropy after the NPT", "ok": bool(a["ok"]), "warn": not a["ok"], "detail": detail}


def write_bulk_isotropy(folder: str | Path) -> dict | None:
    """``bulk_isotropy`` saved as ``isotropy.json`` (key "bulk") in the folder; returns it (None before the bulk)."""
    folder = Path(folder)
    r = bulk_isotropy(folder)
    if r is None:
        return None
    p = folder / ISOTROPY_FILE
    doc = {}
    if p.is_file():
        try:
            doc = json.loads(p.read_text(encoding="utf-8"))
        except ValueError:
            doc = {}
    doc["bulk"] = r
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    tmp.replace(p)
    return r


def read_bulk_isotropy(folder: str | Path, write: bool = True) -> dict | None:
    """``isotropy.json``'s bulk entry, computed (and written, ``write``) when the file has none yet."""
    p = Path(folder) / ISOTROPY_FILE
    if p.is_file():
        try:
            r = json.loads(p.read_text(encoding="utf-8")).get("bulk")
            if r:
                return r
        except ValueError:
            pass
    return write_bulk_isotropy(folder) if write else bulk_isotropy(folder)


# ------------------------------------------------------------------------------------------- slab frames
def _dump_frame(cols: list[str], rows: list[list[str]]) -> tuple[np.ndarray, np.ndarray]:
    """(positions, image flags) of one dump frame's rows, in atom-id order."""
    a = np.array(rows, dtype=object)
    idx = {c: k for k, c in enumerate(cols)}
    ids = a[:, idx["id"]].astype(int)
    order = np.argsort(ids)
    x = np.stack([a[:, idx[c]].astype(float) for c in ("x", "y", "z")], axis=1)[order]
    if all(c in idx for c in ("ix", "iy", "iz")):
        img = np.stack([a[:, idx[c]].astype(int) for c in ("ix", "iy", "iz")], axis=1)[order]
    else:
        img = np.zeros_like(x, dtype=int)
    return x, img


def lammps_frames(path: str | Path) -> Iterator[tuple[int, np.ndarray, np.ndarray]]:
    """(step, positions (n, 3) Å in atom-id order, unwrapped by the image flags and from the box's low corner, box
    lengths) of a LAMMPS custom dump with ``id ... x y z ix iy iz`` (``in.slab``'s ``slab.lammpstrj``)."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        while True:
            line = fh.readline()
            if not line:
                return
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            step = int(fh.readline().split()[0])
            fh.readline()
            n = int(fh.readline().split()[0])
            fh.readline()
            bounds = [fh.readline().split() for _ in range(3)]
            lo = np.array([float(b[0]) for b in bounds])
            box = np.array([float(b[1]) - float(b[0]) for b in bounds])
            cols = fh.readline().split()[2:]
            rows = [fh.readline().split() for _ in range(n)]
            x, img = _dump_frame(cols, rows)
            yield step, x - lo + img * box, box


def slab_frames(folder: str | Path, after: int | None = None) -> tuple[str, Iterator[tuple[int, np.ndarray, np.ndarray]]] | None:
    """("slab.dcd" | "slab.lammpstrj", frames (step, positions Å, box Å)) of a slab folder, or None without frames."""
    folder = Path(folder)
    if (folder / "slab.dcd").is_file():
        from . import dcd

        return "slab.dcd", dcd.read_frames(folder / "slab.dcd", after=after)
    if (folder / "slab.lammpstrj").is_file():
        frames = lammps_frames(folder / "slab.lammpstrj")
        return "slab.lammpstrj", (f for f in frames if after is None or f[0] > after)
    return None


def _frame_steps(folder: Path, name: str) -> list[int]:
    if name == "slab.dcd":
        from . import dcd

        return dcd.frame_steps(folder / name)
    steps = []
    with open(folder / name, encoding="utf-8", errors="replace") as fh:
        prev = ""
        for line in fh:
            if prev.startswith("ITEM: TIMESTEP"):
                steps.append(int(line.split()[0]))
            prev = line
    return steps


def _molecule_layout(folder: Path) -> tuple[int, np.ndarray, str, np.ndarray | None] | None:
    """(molecules, per-atom masses, axis kind, carbon backbone or None) from the slab's start (slab_start.data, else
    bulk_final.data or system.data)."""
    from . import openmm_engine as OE

    path = next((folder / n for n in ("slab_start.data", "bulk_final.data", "system.data") if (folder / n).is_file()),
                None)
    if path is None:
        return None
    model = OE.load_model(path)
    n_mol = _equal_molecules(model.mol)
    if n_mol is None:
        return None
    na = model.n_atoms // n_mol
    kind = axis_kind(model.positions[:na], model.masses[:na])
    return n_mol, model.masses, kind, carbon_backbone(model, na)


def _centre_z(z: np.ndarray, lz: float) -> float:
    """The slab's centre along z: the circular mean of the molecules' z over the periodic box."""
    th = 2.0 * math.pi * np.asarray(z) / lz
    return float((math.atan2(np.sin(th).mean(), np.cos(th).mean()) / (2.0 * math.pi) * lz) % lz)


REGIONS = ("centre", "lower", "upper")


def frame_regions(u: np.ndarray, c: np.ndarray, box: Sequence[float], inner: float, outer: float,
                  radius: float | None = None) -> dict[str, dict]:
    """S, ⟨P2(u_z)⟩, the count and (``radius``) the neighbour alignment G2 (``local_g2``, neighbours in the same
    region) of the molecules (axes ``u``, centres ``c``) in the slab's centre (|dz| < inner) and its lower and upper
    interfacial layers (inner ≤ |dz| ≤ outer), dz from the slab's centre."""
    lz = float(box[2])
    zc = _centre_z(c[:, 2], lz)
    dz = (c[:, 2] - zc + 0.5 * lz) % lz - 0.5 * lz
    masks = {"centre": np.abs(dz) < inner, "lower": (dz <= -inner) & (dz >= -outer),
             "upper": (dz >= inner) & (dz <= outer)}
    out = {}
    for k, m in masks.items():
        n = int(m.sum())
        if n >= 2:
            s, _d = nematic(u[m])
            out[k] = {"S": s, "p2z": float(1.5 * (u[m, 2] ** 2).mean() - 0.5), "n": n,
                      "g2": local_g2(u[m], c[m], box, radius) if radius else 1.0}
        else:
            out[k] = {"S": math.nan, "p2z": math.nan, "n": n, "g2": math.nan}
    return out


def _trend(y: Sequence[float]) -> tuple[float, float]:
    """(slope per block, its standard error) of an ordinary least-squares line through ``y``."""
    y = np.asarray(y, dtype=float)
    k = np.arange(len(y), dtype=float)
    if len(y) < 3:
        return math.nan, math.nan
    a, b = np.polyfit(k, y, 1)
    res = y - (a * k + b)
    se = math.sqrt(float(res @ res) / (len(y) - 2) / float(((k - k.mean()) ** 2).sum()))
    return float(a), se


def slab_isotropy(folder: str | Path, *, skip_steps: int, block_steps: int, n_blocks: int, dt_fs: float = 1.0,
                  z0: float | None = None, d: float | None = None, bulk_lz: float | None = None,
                  sigma_blocks: Sequence[float] = (), max_frames_per_block: int = 50) -> dict | None:
    """S per production block in the slab's centre and its two interfacial layers (the module docstring), from the
    saved frames, with the isotropic baselines and the checks. The regions follow ``md surface-tension``'s plateau:
    the centre is |z − zc| < z0 − 2d (z0, d: the tanh fit of the density profile), an interfacial layer z0 − 2d to
    z0 + 2d on each side; without a fit z0 = bulk_lz / 2 and d = 4 Å. At most ``max_frames_per_block`` frames per
    block, evenly spaced. None without frames or with molecules that have no axis."""
    folder = Path(folder)
    found = slab_frames(folder, after=int(skip_steps) - 1)
    if found is None or n_blocks < 1 or block_steps < 1:
        return None
    name, _frames = found
    layout = _molecule_layout(folder)
    if layout is None:
        return None
    n_mol, masses, kind, chain = layout
    if kind == "none":
        return None
    if z0 is None or d is None or not (math.isfinite(z0) and math.isfinite(d)):
        z0, d = 0.5 * float(bulk_lz or 0.0), 4.0
    inner, outer = max(0.0, z0 - 2.0 * d), z0 + 2.0 * d
    radius = None
    steps = [s for s in _frame_steps(folder, name) if s >= skip_steps]
    want: set[int] = set()
    spacing = None
    for b in range(n_blocks):
        lo, hi = skip_steps + b * block_steps, skip_steps + (b + 1) * block_steps
        mine = [s for s in steps if lo <= s < hi]
        if len(mine) > max_frames_per_block:
            pick = np.linspace(0, len(mine) - 1, max_frames_per_block).round().astype(int)
            mine = [mine[i] for i in sorted(set(pick.tolist()))]
        if len(mine) > 1:
            spacing = (mine[-1] - mine[0]) / (len(mine) - 1) * dt_fs / 1000.0
        want.update(mine)
    if not want:
        return None
    per_block: list[dict[str, list[dict]]] = [{k: [] for k in REGIONS} for _ in range(n_blocks)]
    gauche: list[list[float]] = [[] for _ in range(n_blocks)]
    _name, frames = slab_frames(folder, after=int(skip_steps) - 1)
    last = max(want)
    for step, x, box in frames:
        if step > last:
            break
        if step not in want:
            continue
        b = (step - skip_steps) // block_steps
        if not 0 <= b < n_blocks:
            continue
        u, c = molecule_axes(x, n_mol, kind, masses)
        if radius is None:          # the liquid's volume per molecule: the bulk box (lx ly bulk_lz) over the molecules
            thick = float(bulk_lz) if bulk_lz else 2.0 * z0
            radius = NEIGHBOUR_RADIUS * (float(box[0]) * float(box[1]) * thick / n_mol) ** (1.0 / 3.0)
        for k, v in frame_regions(u, c, box, inner, outer, radius).items():
            per_block[b][k].append(v)
        if chain is not None:
            gauche[b].append(gauche_fraction(x, n_mol, chain))
    blocks = []
    for b in range(n_blocks):
        row: dict = {"block": b, "t0_ns": (skip_steps + b * block_steps) * dt_fs / 1e6,
                     "t1_ns": (skip_steps + (b + 1) * block_steps) * dt_fs / 1e6,
                     "frames": len(per_block[b]["centre"])}
        if b < len(sigma_blocks):
            row["sigma_mN_m"] = float(sigma_blocks[b])
        if gauche[b]:
            row["gauche"] = float(np.mean(gauche[b]))
        for k in REGIONS:
            vals = [v for v in per_block[b][k] if math.isfinite(v["S"])]
            row[k] = ({"S": float(np.mean([v["S"] for v in vals])), "p2z": float(np.mean([v["p2z"] for v in vals])),
                       "n": float(np.mean([v["n"] for v in vals])), "g2": float(np.mean([v["g2"] for v in vals]))}
                      if vals else {"S": math.nan, "p2z": math.nan, "n": 0.0, "g2": math.nan})
        blocks.append(row)
    used = [r for r in blocks if r["frames"]]
    if not used:
        return None
    baselines, random_baselines = {}, {}
    for k in REGIONS:
        rows = [r[k] for r in used if r[k]["n"] >= 2 and math.isfinite(r[k]["g2"])]
        if rows:
            n_mean = float(np.mean([v["n"] for v in rows]))
            baselines[k] = liquid_baseline(n_mean, float(np.mean([v["g2"] for v in rows])))
            random_baselines[k] = isotropic_baseline(int(round(n_mean)))
        else:
            baselines[k] = random_baselines[k] = isotropic_baseline(0)
    out = {"source": name, "frames": sum(r["frames"] for r in used), "frame_every_ps": spacing, "axis": kind,
           "regions_A": {"centre": [0.0, inner], "interface": [inner, outer], "z0": z0, "d": d},
           "neighbour_radius_A": radius, "blocks": blocks, "baselines": baselines,
           "random_baselines": random_baselines}
    out["checks"] = slab_checks(out)
    return out


def slab_checks(r: dict) -> list[dict]:
    """The ``ok``/``warn`` lines for the slab's centre: ordered in a block (S above the isotropic 99th percentile for
    its molecules), and a trend of S over the blocks (|slope| > ``TREND_SIGMAS`` standard errors and a change over the
    production run larger than the baseline's standard deviation)."""
    used = [b for b in r["blocks"] if b["frames"] and math.isfinite(b["centre"]["S"])]
    base = r["baselines"]["centre"]
    if not used or not math.isfinite(base.get("p99", math.nan)):
        return []
    s = [b["centre"]["S"] for b in used]
    worst = int(np.argmax(s))
    over = [b for b in used if b["centre"]["S"] > base["p99"]]
    n_mol = base.get("n_molecules", base["n"])
    detail = (f"S per block {min(s):.3f}-{max(s):.3f} (highest in {used[worst]['t0_ns']:g}-{used[worst]['t1_ns']:g} ns) "
              f"for ~{n_mol:.0f} molecules; isotropic {base['mean']:.3f} ± {base['std']:.3f}, 99th percentile "
              f"{base['p99']:.3f} (with the liquid's neighbour alignment, G2 {base.get('g2', 1.0):.2f}: "
              f"{base['n']} independent molecules)")
    out = [{"check": "slab centre isotropic in every block", "ok": not over, "warn": bool(over),
            "detail": detail + (f": {len(over)} of {len(used)} blocks above it (the centre is ordered)" if over else "")}]
    slope, se = _trend(s)
    if math.isfinite(slope) and math.isfinite(se):
        change = slope * (len(s) - 1)
        trend = abs(slope) > TREND_SIGMAS * max(se, 1e-12) and abs(change) > base["std"]
        out.append({"check": "slab centre S has no trend", "ok": not trend, "warn": bool(trend),
                    "detail": f"slope {slope:+.4f} ± {se:.4f} per block ({change:+.3f} over the production run; "
                              f"isotropic standard deviation {base['std']:.3f})"
                              + (": the centre's order changes during production" if trend else "")})
    return out


def format_slab_table(r: dict) -> list[str]:
    """Markdown lines of the per-block table (``md surface-tension``'s report)."""
    def f(x, fmt=".3f"):
        return "n/a" if x is None or not math.isfinite(float(x)) else format(float(x), fmt)

    reg = r["regions_A"]
    axis = "the longest axis" if r["axis"] == "long" else "the ring/plane normal"
    every = f" every {r['frame_every_ps']:.3g} ps" if r.get("frame_every_ps") else ""
    g = any("gauche" in b for b in r["blocks"])
    L = [f"Slab, per production block: {r['frames']} frames from {r['source']}{every}; molecule axis {axis}; centre "
         f"|z − zc| < {reg['centre'][1]:.1f} Å, interfacial layers {reg['interface'][0]:.1f}-{reg['interface'][1]:.1f} "
         "Å on each side (from the tanh fit: z0 ∓ 2d). S: nematic order parameter; P2z: ⟨P2(cos θ)⟩ of the axis to the "
         "surface normal" + ("; gauche: backbone C-C-C-C dihedrals with |φ| < 120°, every molecule." if g else "."), "",
         "| block (ns) | σ (mN/m) | S centre (n) | S lower (n) | S upper (n) | P2z centre / lower / upper |"
         + (" gauche |" if g else ""), "|---|---|---|---|---|---|" + ("---|" if g else "")]
    for b in r["blocks"]:
        if not b["frames"]:
            continue
        L.append(f"| {b['t0_ns']:g}-{b['t1_ns']:g} | {f(b.get('sigma_mN_m'), '.2f')} | "
                 + " | ".join(f"{f(b[k]['S'])} ({b[k]['n']:.0f})" for k in REGIONS)
                 + f" | {f(b['centre']['p2z'], '+.3f')} / {f(b['lower']['p2z'], '+.3f')} / "
                   f"{f(b['upper']['p2z'], '+.3f')} |" + (f" {f(b.get('gauche'), '.1%')} |" if g else ""))
    base, rnd = r["baselines"], r.get("random_baselines") or r["baselines"]
    L.append("| isotropic liquid baseline: mean, 99th pct. (G2; independent molecules) | | "
             + " | ".join(f"{f(base[k]['mean'])}, {f(base[k]['p99'])} ({f(base[k].get('g2', 1.0), '.2f')}; "
                          f"{base[k]['n']})" for k in REGIONS)
             + f" | 0 ± {f(base['centre'].get('p2_std'))} (centre) |" + (" |" if g else ""))
    L.append("| random-vector baseline: mean, 99th pct. | | "
             + " | ".join(f"{f(rnd[k]['mean'])}, {f(rnd[k]['p99'])}" for k in REGIONS) + " | |" + (" |" if g else ""))
    return L
