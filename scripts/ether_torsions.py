#!/usr/bin/env python3
"""Perfluoroether torsions of oplsaa-pf against quantum chemistry (FF-1g): profiles, the refit, the figure.

    python scripts/ether_torsions.py table            # barriers and rms errors, published and refit, against the scans
    python scripts/ether_torsions.py figure [PNG]     # docs/img/ether_torsions.png
    python scripts/ether_torsions.py fit              # refit PFE_REFIT from the stored scans (prints V1..V3, kJ/mol)
    python scripts/ether_torsions.py decompose A      # the published profile of scan A, term by term

The reference data is tests/data/ether_torsions_qm.json: relaxed torsion scans of small perfluoroethers, energies at
wB97X-D3(BJ)/def2-TZVPP (PySCF, density fitting) on GFN2-xTB geometries (xtb 6.7.1, the scanned torsion held, every
point relaxed again from its neighbours until none got lower). The molecules have no handed centre, so E(-phi) = E(phi)
and only 0 to 180 degrees is stored. ``xtb_scan`` and ``single_points`` below are the two steps that made it.

The force field side is OpenMM in the gas phase with QuantaBench's own typing (``md.forcefield.type_molecule``), so
bonds, angles, every torsion and the 1-4 and longer intramolecular pairs (1-4 scaled 0.5) act together. Needs OpenMM,
RDKit and numpy; ``figure`` needs matplotlib; the two QM steps need xtb and PySCF.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "ether_torsions_qm.json"
KJ = 4.184
COULOMB = 138.93545764438198          # kJ mol-1 nm e-2
WEIGHT_KCAL = 3.0                     # the fit weights a point by exp(-E_QM / WEIGHT_KCAL)
#: what each step of the fit determines, in this order: the C-O bond first, because its terms act while the C-C bond is scanned;
#: then the C-C bond of a chain; then the C-C bond between two O, which needs both
FITS = (
    (("C", "G"), {"pfe F-CF-OS-CF": (3,), "pfe CF-CF-OS-CF": (1, 2, 3)}),
    (("A", "E"), {"pfe OS-CF-CF-F": (3,), "pfe OS-CF-CF-CF": (1, 2, 3)}),
    (("B",), {"pfe OS-CF-CF-OS": (1, 2, 3)}),
)


def load(path: Path = DATA) -> dict:
    return json.loads(Path(path).read_text())


def dihedral(x: np.ndarray, q) -> float:
    i, j, k, m = q
    b0, b1, b2 = x[i] - x[j], x[k] - x[j], x[m] - x[k]
    n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ n) * n, b2 - (b2 @ n) * n
    return float(np.degrees(np.arctan2(np.cross(n, v) @ w, v @ w)))


def _terms(tt) -> list[tuple[int, float, float]]:
    """(n, phase in degrees, K in kcal/mol) of a dihedral type: E = sum K [1 + cos(n phi - phase)]."""
    c = tt.coeffs
    if tt.style == "opls":
        return [(m, 0.0 if m % 2 else 180.0, 0.5 * v) for m, v in enumerate(c[:4], 1) if v]
    return [(int(c[q + 1]), float(c[q + 2]), float(c[q])) for q in range(0, len(c), 3) if c[q]]


def opls_terms(v) -> list[tuple[int, float, float]]:
    return [(n, 0.0 if n % 2 else 180.0, 0.5 * x) for n, x in enumerate(v, 1)]


class Model:
    """One molecule in the gas phase, every energy term in a force group of its own. kcal/mol and Angstrom."""

    def __init__(self, smiles: str, torsion, ether_torsions: str | None = "black2017", replace: dict | None = None):
        import openmm as mm

        from quantabench.md.forcefield import type_molecule

        self.mm = mm
        self.tm = tm = type_molecule(smiles, ff="oplsaa-pf", ether_torsions=ether_torsions)
        self.torsion = [int(i) for i in torsion]
        replace = dict(replace or {})
        n = tm.n_atoms
        system = mm.System()
        for t in tm.atom_types:
            system.addParticle(tm.lj_types[t].mass)
        self.groups: dict[str, int] = {}

        def add(force, name):
            force.setForceGroup(len(self.groups))
            self.groups[name] = len(self.groups)
            system.addForce(force)

        bonds, angles = mm.HarmonicBondForce(), mm.HarmonicAngleForce()
        for i, j, t in tm.bonds:
            k, r0 = tm.bond_types[t].coeffs[:2]
            bonds.addBond(i, j, r0 / 10, 2 * k * KJ * 100)
        for i, j, k_, t in tm.angles:
            k, th = tm.angle_types[t].coeffs[:2]
            angles.addAngle(i, j, k_, math.radians(th), 2 * k * KJ)
        add(bonds, "bonds")
        add(angles, "angles")
        for label in sorted({d[4] for d in tm.dihedrals}):
            f = mm.PeriodicTorsionForce()
            for i, j, k_, m, t in tm.dihedrals:
                if t == label:
                    for nn, phase, kk in replace.get(label, _terms(tm.dihedral_types[label])):
                        f.addTorsion(i, j, k_, m, int(nn), math.radians(phase), kk * KJ)
            add(f, "torsion " + label)
        if tm.impropers or tm.mixing != "geometric":
            raise SystemExit("this script is for molecules without impropers, with geometric mixing")
        nb = [set() for _ in range(n)]
        for i, j, _t in tm.bonds:
            nb[i].add(j)
            nb[j].add(i)
        lj14, lj, c14, coul = (mm.CustomBondForce(e) for e in ("4*eps*((sig/r)^12-(sig/r)^6)",) * 2 + (f"{COULOMB}*qq/r",) * 2)
        for f in (lj14, lj):
            f.addPerBondParameter("eps")
            f.addPerBondParameter("sig")
        for f in (c14, coul):
            f.addPerBondParameter("qq")
        for i in range(n):
            two = nb[i] | {y for x in nb[i] for y in nb[x]}
            three = {y for x in two for y in nb[x]} - two - {i}
            for j in range(i + 1, n):
                if j in two:
                    continue
                a, b = tm.lj_types[tm.atom_types[i]], tm.lj_types[tm.atom_types[j]]
                scale = 0.5 if j in three else 1.0
                (lj14 if j in three else lj).addBond(i, j, [scale * math.sqrt(a.epsilon * b.epsilon) * KJ, math.sqrt(a.sigma * b.sigma) / 10])
                (c14 if j in three else coul).addBond(i, j, [scale * tm.charges[i] * tm.charges[j]])
        for f, name in ((lj14, "1-4 Lennard-Jones"), (c14, "1-4 Coulomb"), (lj, "Lennard-Jones beyond 1-4"), (coul, "Coulomb beyond 1-4")):
            add(f, name)
        hold = mm.CustomTorsionForce("0.5*kr*min(dt, 6.283185307179586-dt)^2; dt=abs(theta-t0)")
        hold.addGlobalParameter("kr", 0.0)
        hold.addGlobalParameter("t0", 0.0)
        hold.addTorsion(*self.torsion, [])
        hold.setForceGroup(31)
        system.addForce(hold)
        self.ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
        self.x0 = np.asarray(tm.positions, float)

    def energy(self, x, parts: bool = False):
        self.ctx.setPositions(np.asarray(x) / 10)
        if parts:
            return {k: self.ctx.getState(getEnergy=True, groups={g}).getPotentialEnergy()._value / KJ for k, g in self.groups.items()}
        return self.ctx.getState(getEnergy=True, groups=set(range(31))).getPotentialEnergy()._value / KJ

    def relax(self, x, phi: float):
        """Minimise from ``x`` with the torsion held at ``phi`` degrees: (energy without the holding term, x)."""
        self.ctx.setParameter("kr", 20000.0)
        self.ctx.setParameter("t0", math.radians(phi))
        self.ctx.setPositions(np.asarray(x) / 10)
        self.mm.LocalEnergyMinimizer.minimize(self.ctx, 1e-3, 20000)
        y = np.array(self.ctx.getState(getPositions=True).getPositions(asNumpy=True)._value) * 10
        return self.energy(y), y

    def scan(self, grid) -> tuple[dict[float, tuple[float, np.ndarray]], float]:
        """A relaxed scan over the full circle that keeps the lowest branch: one sweep, then every point is relaxed again
        from its two neighbours and from the mirror image of the point at -phi until none gets lower. Also the largest drop
        after the first sweep (its hysteresis)."""
        grid = [float(g) for g in grid]
        x, best = self.x0, {}
        for g in grid:
            e, x = self.relax(x, g)
            best[g] = (e, x)
        first = {g: best[g][0] for g in grid}
        for _ in range(40):
            changed = 0
            order = list(range(len(grid)))
            for i in order + order[::-1]:
                twin = -180.0 if grid[i] == -180.0 else 0.0 - grid[i]
                starts = [best[grid[(i - 1) % len(grid)]][1], best[grid[(i + 1) % len(grid)]][1]]
                if twin in best:
                    starts.append(best[twin][1] * np.array([-1.0, 1.0, 1.0]))
                for start in starts:
                    e, y = self.relax(start, grid[i])
                    if e < best[grid[i]][0] - 1e-3:
                        best[grid[i]] = (e, y)
                        changed += 1
            if not changed:
                break
        return best, max(first[g] - best[g][0] for g in grid)


def profile(scan: dict, ether_torsions: str | None = "black2017", replace: dict | None = None, step: float = 15.0) -> dict:
    """The force field's relaxed profile of a stored scan: {"phi": full circle, "energy": relative to its lowest point,
    "at_qm": at the stored angles (the lower of +phi and -phi), "parts": the terms at each angle}."""
    m = Model(scan["smiles"], scan["torsion"], ether_torsions, replace)
    grid = np.arange(-180.0, 180.0, step)
    best, hysteresis = m.scan(grid)
    lo = min(e for e, _x in best.values())

    def at(p):
        a = -180.0 if abs(p) == 180 else float(p)
        return best[a][0] if a in best else m.relax(best[min(best, key=lambda g: abs(g - a))][1], a)[0]

    return {"phi": grid.tolist(), "energy": [best[g][0] - lo for g in grid], "hysteresis": hysteresis,
            "at_qm": [min(at(p), at(-p)) - lo for p in scan["phi"]],
            "parts": {f"{g:g}": m.energy(best[g][1], True) for g in grid}}


def same_conformer(scan: dict, ether_torsions: str | None = "black2017", replace: dict | None = None) -> list[float]:
    """The force field's energies at the stored angles, each relaxed from the QM geometry, so the other torsions stay in the
    QM's conformer (``profile`` keeps the force field's own lowest one, which can be another). Relative to the lowest point."""
    m = Model(scan["smiles"], scan["torsion"], ether_torsions, replace)
    e = [m.relax(np.array(x), dihedral(np.array(x), scan["torsion"]))[0] for x in scan["xyz"]]
    return [v - min(e) for v in e]


def shape_error(qm, mm_) -> tuple[float, float]:
    """(rms, largest) difference of two profiles after the weighted mean difference is taken out, kcal/mol."""
    qm, mm_ = np.asarray(qm), np.asarray(mm_)
    w = np.exp(-qm / WEIGHT_KCAL)
    d = (mm_ - qm) - np.sum(w * (mm_ - qm)) / w.sum()
    return float(np.sqrt(np.mean(d ** 2))), float(np.abs(d).max())


def fit(data: dict, verbose: bool = True) -> dict[str, list[float]]:
    """V1..V3 in kcal/mol of the five refitted torsions, by label. Least squares on E_QM - E_MM(without the fitted terms)
    at geometries the force field relaxes from the QM ones (the points marked ``in_fit``; the others are a check), weights
    exp(-E_QM / WEIGHT_KCAL), one offset per scan, repeated
    with the new terms until they stop moving. No phases: the result is the same for +phi and -phi."""
    done: dict[str, list[float]] = {}
    for scans, spec in FITS:
        cols = [(lab, n) for lab, ns in spec.items() for n in ns]
        cur = {lab: [0.0, 0.0, 0.0] for lab in spec}
        for it in range(15):
            replace = {k: opls_terms(v) for k, v in {**done, **cur}.items()}
            rows, rhs, wts = [], [], []
            for si, s in enumerate(scans):
                sc = data["scans"][s]
                m = Model(sc["smiles"], sc["torsion"], "black2017", replace)
                low = min(e for e, u in zip(sc["energy_kcal"], sc["in_fit"]) if u)      # a held-out point must not touch the weights
                for eq, x, used in zip(sc["energy_kcal"], sc["xyz"], sc["in_fit"]):
                    if not used:
                        continue
                    eq -= low
                    x = np.array(x)
                    _e, y = m.relax(x, dihedral(x, sc["torsion"]))
                    parts = m.energy(y, True)
                    rest = sum(v for k, v in parts.items() if k.removeprefix("torsion ") not in spec)
                    row = []
                    for lab, n in cols:
                        c = [math.cos(math.radians(n * dihedral(y, d[:4]))) for d in m.tm.dihedrals if d[4] == lab]
                        row.append(sum(0.5 * (1 + v) if n % 2 else 0.5 * (1 - v) for v in c))
                    rows.append(row + [1.0 if q == si else 0.0 for q in range(len(scans))])
                    rhs.append(eq - rest)
                    wts.append(math.exp(-eq / WEIGHT_KCAL))
            w = np.sqrt(np.array(wts))
            sol = np.linalg.lstsq(np.array(rows) * w[:, None], np.array(rhs) * w, rcond=None)[0]
            new = {lab: [0.0, 0.0, 0.0] for lab in spec}
            for (lab, n), v in zip(cols, sol):
                new[lab][n - 1] = float(v)
            moved = max(abs(new[lab][q] - cur[lab][q]) for lab in spec for q in range(3))
            cur = new if it == 0 else {lab: [0.5 * (a + b) for a, b in zip(cur[lab], new[lab])] for lab in spec}
            if verbose:
                print(f"fit of {', '.join(spec)}: round {it}, moved {moved:.4f}", file=sys.stderr)
            if moved < 2e-3:
                break
        done.update(cur)
    return done


def barrier(phi, e, lo: float, hi: float) -> tuple[float, float]:
    """(angle, energy) of the highest point with lo <= |phi| <= hi."""
    pts = [(p, v) for p, v in zip(phi, e) if lo <= abs(p) <= hi]
    return max(pts, key=lambda t: t[1])


def table(data: dict) -> list[dict]:
    rows = []
    for name, sc in data["scans"].items():
        row = {"scan": name, "what": sc["what"], "molecule": sc["formula"], "use": sc["use"], "points": len(sc["phi"]),
               "fitted_points": sum(sc["in_fit"]),
               "qm_max": max(sc["energy_kcal"]), "qm_max_at": sc["phi"][int(np.argmax(sc["energy_kcal"]))]}
        for which in ("black2017", "refit2026"):
            p = profile(sc, which)
            rms, worst = shape_error(sc["energy_kcal"], p["at_qm"])
            held = [i for i, u in enumerate(sc["in_fit"]) if not u]
            ref = float(np.mean([p["at_qm"][i] - sc["energy_kcal"][i] for i, u in enumerate(sc["in_fit"]) if u])) if any(sc["in_fit"]) else 0.0
            row.setdefault("held_out", {})[which] = (max(abs(p["at_qm"][i] - sc["energy_kcal"][i] - ref) for i in held) if held and any(sc["in_fit"])
                                                     else None)
            same = same_conformer(sc, which)
            row[which] = {"same": same, "same_rms": shape_error(sc["energy_kcal"], same)[0], "rms": rms, "worst": worst, "at_qm": p["at_qm"], "max": max(p["at_qm"]), "full_max": max(p["energy"]),
                          "asymmetry": max(abs(a - b) for a, b in zip(p["energy"][1:], p["energy"][:0:-1]))}
        rows.append(row)
    return rows


def figure(data: dict, out: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(data["scans"])
    fig, axes = plt.subplots(2, math.ceil(len(names) / 2), figsize=(4.2 * math.ceil(len(names) / 2), 6.4), squeeze=False)
    for ax, name in zip(axes.flat, names):
        sc = data["scans"][name]
        for which, color, label in (("black2017", "#c0392b", "published terms (black2017)"), ("refit2026", "#1f77b4", "refit (refit2026)")):
            p = profile(sc, which)
            ax.plot(p["phi"] + [180.0], p["energy"] + [p["energy"][0]], color=color, lw=1.6, label=label)
        phi, e = np.array(sc["phi"]), np.array(sc["energy_kcal"])
        ax.plot(np.concatenate([-phi[::-1], phi]), np.concatenate([e[::-1], e]) - e.min(), "ko", ms=4, label="quantum chemistry")
        if sc["use"] != "fit":                               # its own lowest conformer differs from the QM's: show that one too
            ax.plot(sc["phi"], same_conformer(sc, "refit2026"), "s", color="#1f77b4", mfc="none", ms=6, label="refit, conformer of the QM")
            ax.legend(fontsize=7, loc="upper center")
        ax.set_title(f"{sc['what']} in {sc['formula']}" + ("" if sc["use"] == "fit" else " (not fitted)"), fontsize=9)
        ax.set_xlim(-180, 180)
        ax.set_xticks(range(-180, 181, 60))
        ax.set_ylim(-0.3, min(16.0, ax.get_ylim()[1]))
        ax.set_xlabel("torsion angle (degrees)")
        ax.set_ylabel("energy (kcal/mol)")
    for ax in list(axes.flat)[len(names):]:
        ax.axis("off")
    axes.flat[0].legend(fontsize=7, loc="upper center")
    fig.tight_layout()
    fig.savefig(out, dpi=130)


# ------------------------------------------------------------------------------- the two steps that made the QM data
def xtb_scan(xyz: Path, torsion, out: Path, xtb: str = "xtb", step: float = 15.0) -> None:
    """Relaxed GFN2-xTB scan over the full circle (the torsion held by ``$constrain``, force constant 2.0, --opt tight),
    every point relaxed again from its neighbours until none gets lower. Writes {angle: {"E_xtb", "xyz", "sym"}}."""
    import subprocess
    import tempfile

    lines = xyz.read_text().splitlines()[2:]
    sym = [ln.split()[0] for ln in lines if ln.strip()]
    x = np.array([[float(v) for v in ln.split()[1:4]] for ln in lines if ln.strip()])
    grid = [float(a) for a in np.arange(-180.0, 180.0, step)]
    with tempfile.TemporaryDirectory() as wd:
        def relax(x, angle):
            Path(wd, "in.xyz").write_text(f"{len(sym)}\n\n" + "".join(f"{s} {a:.6f} {b:.6f} {c:.6f}\n" for s, (a, b, c) in zip(sym, x)))
            atoms = ",".join(str(v + 1) for v in torsion)
            Path(wd, "c.inp").write_text(f"$constrain\n force constant=2.0\n dihedral: {atoms},{angle:.3f}\n$end\n")
            subprocess.run([xtb, "in.xyz", "--opt", "tight", "--input", "c.inp", "--gfn", "2"], cwd=wd, capture_output=True, check=True)      # noqa: S603
            o = Path(wd, "xtbopt.xyz").read_text().splitlines()
            Path(wd, "xtbopt.xyz").unlink()
            return float(o[1].split()[1]) * 627.5095, np.array([[float(v) for v in ln.split()[1:4]] for ln in o[2:2 + len(sym)]])

        best = {}
        for a in grid:
            e, x = relax(x, a)
            best[a] = (e, x)
        for _ in range(30):
            changed = 0
            order = list(range(len(grid)))
            for i in order + order[::-1]:
                for q in ((i - 1) % len(grid), (i + 1) % len(grid)):
                    e, y = relax(best[grid[q]][1], grid[i])
                    if e < best[grid[i]][0] - 2e-3:
                        best[grid[i]] = (e, y)
                        changed += 1
            if not changed:
                break
    lo = min(e for e, _x in best.values())
    out.write_text(json.dumps({f"{a:g}": {"E_xtb": best[a][0] - lo, "xyz": best[a][1].tolist(), "sym": sym} for a in grid}))


def single_points(geometries: dict, keys) -> dict[str, float]:
    """wB97X-D3(BJ)/def2-TZVPP energies in hartree (PySCF: density fitting, grid level 3, convergence 1e-8)."""
    from pyscf import dft, gto

    out, dm = {}, None
    for k in keys:
        g = geometries[k]
        mf = dft.RKS(gto.M(atom=list(zip(g["sym"], g["xyz"])), basis="def2-tzvpp", verbose=0)).density_fit()
        mf.xc, mf.grids.level, mf.conv_tol = "wb97x-d3bj", 3, 1e-8
        out[k] = float(mf.kernel(dm0=dm))
        dm = mf.make_rdm1()
    return out


def main(argv: list[str]) -> int:
    what = argv[0] if argv else "table"
    data = load()
    if what == "table":
        print(f"reference: {data['level']}")
        for r in table(data):
            print(f"{r['scan']} {r['what']:8s} {r['molecule']:16s} {r['use']:4s} {r['points']:2d} points | QM highest {r['qm_max']:.2f} at {r['qm_max_at']:g} | "
                  + " | ".join(f"{w}: highest {r[w]['max']:.2f}, rms {r[w]['rms']:.2f}, worst {r[w]['worst']:.2f}, +/- differ by {r[w]['asymmetry']:.2f}, "
                               f"in the QM's conformer highest {max(r[w]['same']):.2f}, rms {r[w]['same_rms']:.2f}"
                               for w in ("black2017", "refit2026")))
    elif what == "figure":
        out = Path(argv[1]) if len(argv) > 1 else ROOT / "docs" / "img" / "ether_torsions.png"
        figure(data, out)
        print(out)
    elif what == "fit":
        for label, v in fit(data).items():
            print(f"{label:18s} V1..V3 kcal/mol {v[0]:8.4f} {v[1]:8.4f} {v[2]:8.4f}   kJ/mol ({v[0] * KJ:.3f}, {v[1] * KJ:.3f}, {v[2] * KJ:.3f}, 0.0)")
    elif what == "decompose":
        sc = data["scans"][argv[1]]
        p = profile(sc, argv[2] if len(argv) > 2 else "black2017")
        low = p["parts"][f"{p['phi'][int(np.argmin(p['energy']))]:g}"]
        print("phi  total | " + " | ".join(k.removeprefix("torsion ") for k in low))
        for g, e in zip(p["phi"], p["energy"]):
            print(f"{g:5.0f} {e:6.2f} | " + " | ".join(f"{p['parts'][f'{g:g}'][k] - low[k]:6.2f}" for k in low))
    else:
        print(__doc__)
        return 2
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "src"))
    raise SystemExit(main(sys.argv[1:]))
