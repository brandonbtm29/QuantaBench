"""What a water slab gives (``md.water_slab``; ``quantabench-cli md water-slab-properties``; MD-WATER-1).

* **The surface tension** from the test-area samples of the production (``openmm_sigma.test_area_sigma``), with the error of its
  blocks. ``drift`` compares the two halves.
* **The surface pressure** Π = σ(clean) − σ against a clean slab of the same water at the same temperature, given beside
  it. The clean slab's own σ is the water model's, not the measured one: the difference cancels much of the model's error.
* **Profiles** across the surface from the saved frames, both sides folded together and measured from the middle of the
  water: mass densities of the water, the heads, the tails and the ions.
* **Where the film is.** The surface of the water is its Gibbs dividing surface, the place where a sharp edge would hold as
  much water. A molecule belongs to the film when its head lies within ``FILM_DEPTH`` of it or outside; the others are dissolved.
  The surface excess counts the film's molecules.
* **How the molecules stand**: the angle between the surface's normal and the line from the head to the tail's end, for the
  film's molecules.

With **another liquid** beyond the water instead of a vacuum (``oil``) the tension is the interfacial one, the measured value to
compare with is that of the pair, and the profiles and the density far from the interface include that liquid. A clean slab counts
as the reference of a film only with the same liquid beside it.

Several folders make a table by area per molecule, and with the clean slab among them the Π-A isotherm.
"""

from __future__ import annotations

import csv
import io
import json
import math
import re
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from . import dcd, sim
from . import water as W
from .bulk_analysis import _pm
from .forcefield import TypedMolecule
from .water_slab import KIND, head_atoms, tail_end

JSON_NAME = "water_slab.json"
REPORT_NAME = "water_slab.md"
PROFILE_NAME = "water_slab_profile.csv"
BIN = 0.5                                  # Å
FILM_DEPTH = 6.0                           # Å under the dividing surface that still count as the film
MIN_SAMPLES = 40
AMU_A3 = 1.66053906660                     # g/mol per Å³ -> g/cm³
SPECIES = ("water", "head", "tail", "ion", "oil")
#: measured films to compare with, by the InChIKey's first block (the same for every salt): area per molecule and surface tension at the
#: critical micelle concentration at 25 °C. Only where two methods agree on the area
MEASURED = {"SNGREZUHAYWORS": {"what": "sodium perfluorooctanoate at its critical micelle concentration", "area_A2": 41.0, "area_se": 2.0,
                               "sigma_mN_m": 22.6, "how": "neutron reflection and tensiometry",
                               "source": "Hill et al., J. Colloid Interface Sci. 2018, doi:10.1016/j.jcis.2018.07.023"}}


class WaterSlabAnalysisError(ValueError):
    """The folder has nothing to analyze (yet)."""


def _groups(meta: Mapping) -> dict:
    """The atoms of each species, the film's molecules as (n, atoms), and their heads and tail ends."""
    masses, species, film, oil = [], [], None, None
    for c in meta["components"]:
        tm = TypedMolecule.from_dict(c["molecule"])
        m = np.array([tm.lj_types[t].mass for t in tm.atom_types])
        n = int(c["count"])
        if c["role"] == "film":
            head = head_atoms(tm)
            kind = np.full(tm.n_atoms, SPECIES.index("tail"))
            kind[head] = SPECIES.index("head")
            film = {"first": int(c["first_atom"]), "count": n, "atoms": tm.n_atoms, "head": head, "end": tail_end(tm, head),
                    "masses": m}
        else:
            kind = np.full(tm.n_atoms, SPECIES.index(c["role"]))
            if c["role"] == "oil" and tm.n_atoms > 4:                         # its two ends, for whether the liquid is isotropic
                a = tail_end(tm, [0])
                oil = {"first": int(c["first_atom"]), "count": n, "atoms": tm.n_atoms, "ends": (a, tail_end(tm, [a]))}
        masses.append(np.tile(m, n))
        species.append(np.tile(kind, n))
    return {"masses": np.concatenate(masses), "species": np.concatenate(species), "film": film, "oil": oil}


def _centre(z: np.ndarray, m: np.ndarray, lz: float) -> float:
    """The middle of the water along z in a periodic box: a first guess on a circle, then the mean around it."""
    a = 2.0 * math.pi * z / lz
    c = math.atan2(float((m * np.sin(a)).sum()), float((m * np.cos(a)).sum())) / (2.0 * math.pi) * lz
    for _ in range(3):
        d = z - c
        d -= np.round(d / lz) * lz
        c += float((m * d).sum() / m.sum())
    return c


def structure(folder: Path, meta: Mapping, first_step: int) -> dict | None:
    """Profiles, the film's place and its tilt from the saved frames from ``first_step`` on; None without any."""
    path = folder / "slab.dcd"
    if not path.is_file() or not dcd.read_header(path).n_frames:
        return None
    g = _groups(meta)
    film, m, sp = g["film"], g["masses"], g["species"]
    wet = sp == 0
    frames = list(dcd.read_frames(path, after=first_step - 1))
    if not frames:
        return None
    lx, ly = frames[0][2][:2]
    lz = float(np.mean([f[2][2] for f in frames]))
    nb = int(min(f[2][2] for f in frames) / 2.0 / BIN)                       # another liquid: the box breathes along z
    prof = np.zeros((len(SPECIES), nb))
    head_z, cos_t = [], []
    oil = g["oil"]
    turn: list[float] = []                                                    # P2 of the other liquid's molecules far from the water
    for _step, x, box in frames:
        z = x[:, 2] - _centre(x[wet, 2], m[wet], box[2])
        z -= np.round(z / box[2]) * box[2]
        k = (np.abs(z) / BIN).astype(int)
        ok = k < nb
        for s in range(len(SPECIES)):
            q = ok & (sp == s)
            prof[s] += np.bincount(k[q], weights=m[q], minlength=nb)
        if oil:
            o = slice(oil["first"], oil["first"] + oil["count"] * oil["atoms"])
            p = x[o].reshape(oil["count"], oil["atoms"], 3)
            v = p[:, oil["ends"][1]] - p[:, oil["ends"][0]]
            far = np.abs(z[o].reshape(oil["count"], -1).mean(axis=1)) > 0.75 * nb * BIN
            c2 = v[far, 2] ** 2 / np.maximum((v[far] ** 2).sum(axis=1), 1e-9)
            turn += (1.5 * c2 - 0.5).tolist()
        if film:
            f = slice(film["first"], film["first"] + film["count"] * film["atoms"])
            p = x[f].reshape(film["count"], film["atoms"], 3)
            c = x[f, 2].reshape(film["count"], -1)[:, film["head"]].mean(axis=1)
            hz = c - (x[wet, 2][0] - z[wet][0])
            hz -= np.round(hz / box[2]) * box[2]
            v = p[:, film["end"]] - p[:, film["head"]].mean(axis=1)
            head_z.append(hz)
            cos_t.append(np.sign(hz) * v[:, 2] / np.maximum(np.linalg.norm(v, axis=1), 1e-9))
    prof *= AMU_A3 / (len(frames) * 2.0 * lx * ly * BIN)                    # both sides folded together
    r = (np.arange(nb) + 0.5) * BIN
    water = prof[0]
    # the density of the middle, and the edge that holds all of the water at that density
    plateau = float(water[r < max(6.0, 0.25 * r[water > 0.5 * water.max()].max())].mean())
    gibbs = float(water.sum() * BIN / plateau)
    out = {"frames": len(frames), "z_A": r.tolist(), "profile_g_cm3": {s: prof[i].tolist() for i, s in enumerate(SPECIES)},
           "water_density_g_cm3": plateau, "dividing_surface_A": gibbs, "box_z_A": lz, "film": None}
    if (sp == SPECIES.index("oil")).any():
        far = r > gibbs + 0.5 * (nb * BIN - gibbs)                            # the outer half of the other liquid
        out["oil"] = {"density_g_cm3": float(prof[SPECIES.index("oil")][far].mean()),
                      "water_in_it_g_cm3": float(water[far].mean()),
                      "in_the_water_g_cm3": float(prof[SPECIES.index("oil")][r < 0.5 * gibbs].mean()),
                      "order_P2": float(np.mean(turn)) if turn else None}
    if film:
        hz, ct = np.abs(np.array(head_z)), np.array(cos_t)
        at = hz > gibbs - FILM_DEPTH
        if "oil" in out:                                                      # deep in the other liquid is not the film either
            at &= hz < gibbs + FILM_DEPTH
        n = at.sum(axis=1) / 2.0                                              # per surface
        tilt = np.degrees(np.arccos(np.clip(ct[at], -1, 1))) if at.any() else np.array([math.nan])
        half = len(n) // 2
        out["film"] = {"per_side": film["count"] / 2.0, "in_film_per_side": float(n.mean()),
                       "share_in_film": float(at.mean()), "first_half_per_side": float(n[:half].mean()) if half else None,
                       "second_half_per_side": float(n[half:].mean()),
                       "surface_excess_umol_m2": float(n.mean()) / (lx * ly) * 1e20 / 6.02214076e23 * 1e6,
                       "area_per_molecule_A2": lx * ly / float(n.mean()) if n.mean() > 0 else None,
                       "head_depth_A": float(gibbs - hz[at].mean()) if at.any() else None,
                       "tilt_deg": float(np.nanmean(tilt)), "order_S": float((1.5 * ct[at] ** 2 - 0.5).mean()) if at.any() else None}
    return out


def analyze(folder: str | Path, *, block_ns: float = 1.0) -> dict:
    """Everything a water-slab folder's outputs allow; ``WaterSlabAnalysisError`` when the production has too few samples."""
    from . import openmm_sigma as OS
    from . import test_area as TA

    folder = Path(folder)
    meta = sim.read_json(folder / "liquid_setup.json") or {}
    if meta.get("kind") != KIND:
        raise WaterSlabAnalysisError(f"{folder}: not a water slab (md water-slab writes one)")
    run = sim.Run.load(folder)
    cfg = meta["config"]
    T, dt = float(cfg["temperature"]), float(cfg["timestep"])
    first = int(round(float(cfg["settle_ns"]) * 1e6 / dt))
    got = TA.read_on_the_fly(folder)
    rows = got[1][got[1][:, 0] >= first] if got else np.zeros((0, 4))
    if len(rows) < MIN_SAMPLES:
        raise WaterSlabAnalysisError(f"{folder}: {len(rows)} surface-tension samples after the settling time (at least "
                                     f"{MIN_SAMPLES}): the run is not far enough")
    every_ns = float(np.median(np.diff(rows[:, 0]))) * dt * 1e-6
    ta = OS.test_area_sigma(folder, T, first, max(1, int(round(block_ns / every_ns))), dt_fs=dt)
    est = TA.estimate(rows, got[0], T, dt, n_blocks=ta["n_blocks"])
    a, b = est["first_half_mN_m"], est["second_half_mN_m"]
    notes = []
    if abs(a - b) > 3.0 * 2.0 * ta["sem_mN_m"]:
        notes.append(f"the two halves of the production differ ({a:.1f} and {b:.1f} mN/m): the film has not settled")
    if abs(ta["diff_mN_m"]) > 3.0 * ta["diff_sem_mN_m"] and abs(ta["diff_mN_m"]) > 0.5:
        notes.append(f"σ from the larger and from the smaller area differ by {ta['diff_mN_m']:+.2f} mN/m")
    out = {"kind": KIND, "folder": folder.resolve().name, "name": meta["name"], "temperature_K": T, "water": meta["water"],
           "per_side": meta["per_side"], "area_per_molecule_A2": meta["area_per_molecule_A2"],
           "oil": meta.get("oil"), "forcefield": meta["molecule"]["label"], "smiles": meta["components"][0]["smiles"] if meta["per_side"]
           else (meta.get("oil") or {}).get("smiles", "O"), "production_ns": len(rows) * every_ns, "finished": bool(run.part_done("slab")),
           "sigma_mN_m": ta["mean_mN_m"], "sigma_se": ta["sem_mN_m"], "sigma": ta, "halves_mN_m": [a, b],
           "measured_water_mN_m": W.surface_tension(T), "notes": notes}
    own = meta.get("choices") or {}
    if own.get("reference_tension") is not None:
        out["measured_mN_m"], out["measured_note"] = float(own["reference_tension"]), str(own.get("reference_note") or "")
    s = structure(folder, meta, first)
    if s:
        out["structure"] = s
        o = s.get("oil")
        if o and o["order_P2"] is not None and abs(o["order_P2"]) > 0.1:
            notes.append(f"the molecules of {out['oil']['name']} far from the water still point one way (P2 = {o['order_P2']:.2f}, 0 in a "
                         "liquid): its start has not melted, so a longer settling time or a warmer start")
        if o and out["oil"]["density_source"] == "given" and abs(o["density_g_cm3"] / out["oil"]["density_g_cm3"] - 1.0) > 0.05:
            notes.append(f"{out['oil']['name']} settled at {o['density_g_cm3']:.3f} g/cm³, more than 5 % from the density given")
        f = s["film"]
        if f and f["share_in_film"] < 0.98:
            notes.append(f"{100 * (1 - f['share_in_film']):.0f} % of the molecules are in the "
                         f"{'liquids' if out['oil'] else 'water'}, not in the film: the area per "
                         f"molecule in the film is {f['area_per_molecule_A2']:.1f} Å²")
        if f and f["first_half_per_side"] and abs(f["second_half_per_side"] / f["first_half_per_side"] - 1.0) > 0.03:
            notes.append("the number of molecules in the film still changes: a longer run")
    return out


def _beside(r: Mapping) -> tuple:
    """What a film's clean slab has to share with it: the water, the temperature and the liquid beyond it."""
    return r["water"]["key"], r["temperature_K"], (r.get("oil") or {}).get("smiles")


def measured_film(smiles: str) -> dict | None:
    """The measured film of ``MEASURED`` for a molecule or its ion."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return None
    return MEASURED.get(Chem.MolToInchiKey(mol).split("-")[0])


def add_pressure(results: Sequence[dict]) -> list[dict]:
    """Π = σ(clean) − σ for every film that has a clean slab of the same water and temperature (and the same other liquid)
    among ``results``."""
    clean = {_beside(r): r for r in results if not r["per_side"]}
    for r in results:
        c = clean.get(_beside(r))
        if c is not None and r["per_side"]:
            r["pressure_mN_m"] = c["sigma_mN_m"] - r["sigma_mN_m"]
            r["pressure_se"] = math.hypot(c["sigma_se"], r["sigma_se"])
            r["clean"] = c["folder"]
    return list(results)


# ------------------------------------------------------------------------------------------------ the reports
def format_report(r: Mapping) -> str:
    film, oil = r["per_side"] > 0, r.get("oil")
    out = [f"# {r['name']} at {r['temperature_K']:g} K", ""]
    out.append(f"{r['production_ns']:.2f} ns of production" + ("" if r["finished"] else " (the run is not finished)")
               + (f", {r['per_side']} molecules on each surface. {r['forcefield']}." if film else
                  f", {oil['count']} {oil['name']} beside the water. {r['forcefield']}." if oil else "."))
    out += ["", "| Property | Simulated | |", "|---|---|---|",
            f"| {'Interfacial' if oil else 'Surface'} tension (mN/m) | {_pm(r['sigma_mN_m'], r['sigma_se'], 2)} | "
            + ("" if film else f"measured: {r['measured_mN_m']:.2f}" if r.get("measured_mN_m") is not None else
               "" if oil else f"measured, clean water: {r['measured_water_mN_m']:.2f}") + " |"]
    if "pressure_mN_m" in r:
        out.append(f"| Surface pressure (mN/m) | {_pm(r['pressure_mN_m'], r['pressure_se'], 2)} | against `{r['clean']}` |")
    if film:
        out.append(f"| Area per molecule, as set (Å²) | {r['area_per_molecule_A2']:.1f} | |")
    s = r.get("structure")
    if s:
        f = s["film"]
        if f:
            out += [f"| Area per molecule in the film (Å²) | {f['area_per_molecule_A2']:.1f} | "
                    f"{100 * f['share_in_film']:.0f} % of the molecules |",
                    f"| Surface excess (µmol/m²) | {f['surface_excess_umol_m2']:.2f} | |",
                    f"| Tilt from upright (degrees) | {f['tilt_deg']:.0f} | order S = {f['order_S']:.2f} |",
                    f"| Heads below the water's surface (Å) | {f['head_depth_A']:.1f} | |"]
        out.append(f"| Water density in the middle (g/cm³) | {s['water_density_g_cm3']:.3f} | |")
        if s.get("oil"):
            out.append(f"| {oil['name']} density away from the water (g/cm³) | {s['oil']['density_g_cm3']:.3f} | "
                       f"filled at {oil['density_g_cm3']:.3f} ({oil['density_source']}) |")
    out += ["", "± is one standard error. The surface of the water is its Gibbs dividing surface. The water model's own surface "
            f"tension is {r['water']['surface_tension']}."]
    if film and "pressure_mN_m" not in r:
        out.append("Give the folder of a clean slab of the same water as well, and the surface pressure is worked out.")
    if r.get("measured_note"):
        out.append(f"The measured value: {r['measured_note']}.")
    ref = measured_film(r["smiles"]) if film and not r.get("oil") else None
    if ref:
        out.append(f"Measured, {ref['what']}: {ref['area_A2']:.0f} ± {ref['area_se']:.0f} Å² per molecule and a surface tension of "
                   f"{ref['sigma_mN_m']:.1f} mN/m, so a surface pressure of about {W.surface_tension(298.15) - ref['sigma_mN_m']:.0f} mN/m "
                   f"({ref['how']}; {ref['source']}).")
    if r["notes"]:
        out += ["", *(f"- {n}" for n in r["notes"])]
    return "\n".join(out) + "\n"


def write_report(folder: str | Path, r: Mapping) -> tuple[Path, Path]:
    folder = Path(folder)
    sim.write_json_atomic(folder / JSON_NAME, dict(r))
    (folder / REPORT_NAME).write_text(format_report(r), encoding="utf-8")
    s = r.get("structure")
    if s:
        with open(folder / PROFILE_NAME, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["distance_from_the_middle_A", *(f"{k}_g_cm3" for k in SPECIES)])
            w.writerows([f"{z:.2f}", *(f"{s['profile_g_cm3'][k][i]:.5g}" for k in SPECIES)] for i, z in enumerate(s["z_A"]))
    return folder / REPORT_NAME, folder / JSON_NAME


COLUMNS = ("run", "molecule", "water", "other_liquid", "temperature_K", "area_set_A2", "area_film_A2", "surface_excess_umol_m2", "sigma_mN_m",
           "sigma_se", "pressure_mN_m", "pressure_se", "tilt_deg", "in_film")


def table(results: Sequence[Mapping]) -> list[dict]:
    """One row per run, the clean water first, then by molecule and falling area."""
    rows = []
    for r in results:
        f = (r.get("structure") or {}).get("film") or {}
        rows.append({"run": r["folder"], "molecule": re.split(" on | between ", r["name"])[0] if r["per_side"] else "",
                     "water": r["water"]["label"], "other_liquid": (r.get("oil") or {}).get("name"),
                     "temperature_K": r["temperature_K"], "area_set_A2": r["area_per_molecule_A2"],
                     "area_film_A2": f.get("area_per_molecule_A2"), "surface_excess_umol_m2": f.get("surface_excess_umol_m2"),
                     "sigma_mN_m": r["sigma_mN_m"], "sigma_se": r["sigma_se"], "pressure_mN_m": r.get("pressure_mN_m"),
                     "pressure_se": r.get("pressure_se"), "tilt_deg": f.get("tilt_deg"), "in_film": f.get("share_in_film")})
    return sorted(rows, key=lambda x: (x["molecule"], -(x["area_set_A2"] or math.inf)))


def table_text(rows: Sequence[Mapping]) -> str:
    out = ["| Run | Molecule | Area in the film (Å²) | σ (mN/m) | Π (mN/m) | Tilt (°) |", "|---|---|---|---|---|---|"]
    for r in rows:
        area = r["area_film_A2"] or r["area_set_A2"]
        what = (r["molecule"] or "clean " + r["water"]) + (f", {r['other_liquid']} beside it" if r["other_liquid"] else "")
        out.append(f"| {r['run']} | {what} | {'' if area is None else f'{area:.1f}'} | "
                   f"{_pm(r['sigma_mN_m'], r['sigma_se'], 2)} | "
                   f"{'' if r['pressure_mN_m'] is None else _pm(r['pressure_mN_m'], r['pressure_se'], 2)} | "
                   f"{'' if r['tilt_deg'] is None else f'''{r['tilt_deg']:.0f}'''} |")
    return "\n".join(out) + "\n"


def table_csv(rows: Sequence[Mapping]) -> str:
    fh = io.StringIO()
    w = csv.DictWriter(fh, COLUMNS, lineterminator="\n")
    w.writeheader()
    w.writerows({k: ("" if r[k] is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else r[k])) for k in COLUMNS} for r in rows)
    return fh.getvalue()


def to_json(results: Sequence[Mapping]) -> str:
    return json.dumps(list(results) if len(results) != 1 else results[0], indent=1)
