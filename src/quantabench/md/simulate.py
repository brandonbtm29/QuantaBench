"""The Simulate panel's model (SIM-1 PR 2), without Qt.

The panel (``gui.simulate_panel``) is a form over a liquid setup, a slab or a bulk liquid with its gas phase
(``SlabChoices.kind``; ``md.bulk``): the molecule, the box, the force field, the long-range physics, the protocol and
the engine. ``SlabChoices`` holds those choices, with the defaults of
``quantabench-cli md liquid-slab`` (the panel writes the folder the CLI writes for the same choices). The slow steps
run on a worker thread and are plain functions here:

* ``type_choices``: the molecule's 3D structure, its density estimate and its force-field typing (OpenFF and GAFF2 run
  in their conda environment, which takes a while);
* ``build_config``: the ``md.liquid.LiquidSlabConfig`` with the long-range settings, either the recommendation for
  this setup (``md.long_range.recommend_long_range``) or the user's choice, recorded with the recommendation, the
  differences and the warnings (``apply_long_range``, shared with the CLI);
* ``review``: what the folder would be (molecules, atoms, box, stages, the run time from each machine's MD benchmark)
  and the pre-flight checks (SIM-3, ``md.preflight.check_liquid``) before anything is written, with ``fix_for``: the
  change to the choices that a finding's fix names, where it is a value of the form (the panel's Apply);
* ``write``: the folder (``md.liquid.write_liquid_slab``), refused on a pre-flight error.

For the panel's Runs section: ``find_runs`` lists the MD run folders under the output folder, ``attachable`` the ones
a supervisor on this computer runs now (the window follows them when it starts: design §5, "re-attach"), and
``thermo_series`` the temperature, pressure, energy and density of a run from the engine's logs, for the plots.

Pure Python; RDKit and the force-field backends are imported only by the functions that need them.
"""

from __future__ import annotations

import contextlib
import math
import os
import re
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field, fields, replace
from datetime import datetime
from pathlib import Path

#: what the panel can set up: a liquid slab or a bulk liquid here, a molecule on a surface through the Surface builder
KINDS = {"liquid-slab": "Liquid slab (surface tension)",
         "bulk-liquid": "Bulk liquid (density, heat of vaporization)",
         "liquid-transport": "Bulk liquid (viscosity, self-diffusion)",
         "water-slab": "Film on water (surface tension, surface pressure)",
         "water-liquid": "Water and another liquid (interfacial tension)",
         "solvation": "One molecule in water or another liquid (free energy of solvation)",
         "water-surface": "One molecule through the surface of water (adsorption K_ia)",
         "surface": "Molecule on a surface (rigid pull, Surface builder)"}
#: the force-field choices (``md.forcefield.BACKENDS``); "" is the default (``md liquid-slab`` without --ff)
FF_LABELS = {"": "Default: OPLS-AA (OPLS-AA/PF where OPLS-AA refuses the molecule)",
             "oplsaa": "OPLS-AA + Watkins-Jorgensen (alkanes, perfluoroalkanes, (fluoro)benzenes)",
             "oplsaa-pf": "OPLS-AA/PF (OPLS-AA + published fluorinated groups)",
             "oplsaa-any": "OPLS-AA for any molecule (stand-ins marked and graded; not validated)",
             "ligpargen-cm1a-lbcc": "LigParGen's values, for comparison (OPLS-AA, 1.14*CM1A-LBCC charges; needs LigParGen; not validated)",
             "ligpargen-cm1a-lbcc-wjlj": "LigParGen's values with Watkins-Jorgensen LJ on the perfluoroalkyl C and F, for comparison (not validated)",
             "openff": "OpenFF Sage 2.3.0 + AM1-BCC (conda environment)",
             "gaff2": "GAFF2 + AM1-BCC (conda environment; not for fluorocarbon liquids)"}
#: where the charges of "oplsaa-any" come from (``--ff-charges``; ``md.ff_any.CHARGE_CHOICES``)
CHARGE_LABELS = {"auto": "Automatic: published where they fit, else computed",
                 "published": "Published only (refuses a molecule without)",
                 "cm5": "Computed: scaled CM5 from GFN1-xTB",
                 "gfn2": "Computed: GFN2-xTB",
                 "mmff": "Computed: MMFF94 (quick, rough)"}
#: the long-range choices: "auto" takes the recommendation for the setup and this computer
LONG_RANGE_LABELS = {"auto": "Recommended for this setup",
                     "ewald": "Full long-range dispersion (LAMMPS pppm/disp, OpenMM LJ-PME)",
                     "cutoff": "LJ cutoff + tail correction"}
ENGINE_LABELS = {"": "This computer's setting (Settings > Engines > MD engine)",
                 "lammps": "LAMMPS (the reference engine)",
                 "openmm": "OpenMM (much faster on GPUs, reduced arithmetic precision)"}
#: the thermo columns the Runs section plots (LAMMPS' and the OpenMM engine's log headers), with their labels
PLOT_COLUMNS = {"Temp": "Temperature (K)", "PotEng": "Potential energy (kcal/mol)", "Density": "Density (g/cm³)",
                "Press": "Pressure (atm)"}


@dataclass
class SlabChoices:
    """The panel's choices for a liquid slab. Every default is ``md liquid-slab``'s; None means "not set": the
    writer's default or the recommendation decides."""

    smiles: str = ""
    name: str = ""
    # force field
    ff: str = ""                            # "" = the default (oplsaa, switching to oplsaa-pf when it refuses)
    fccf_torsion: str = "gromacs"           # OPLS-AA's F-C-C-F torsion: gromacs | wj2001
    ether_torsions: str = ""                # the torsions beside a perfluoroether O: black2017 | refit2026 | "" = the molecule's
                                            # default (md.oplsaa_pf.default_pfe_torsions: the refit for a perfluoroether only)
    overrides_file: str = ""                # a JSON file of parameters to replace (``--overrides``), "" = none
    ff_charges: str = "auto"                # where the charges of "oplsaa-any" come from (``--ff-charges``)
    # long range (md.long_range)
    long_range: str = "auto"                # auto | ewald | cutoff
    cutoff: float | None = None             # Å; None: the recommendation's, or the method's default
    purpose: str = "screen"                 # screen | reference
    coulomb_accuracy: float | None = None   # None: the method's (1e-6)
    gpu: str = "auto"                       # can the engine use a GPU on the machine that runs it: auto | yes | no
    # engine
    engine: str = ""                        # "" = this computer's (cli_md.default_engine) | lammps | openmm
    # box
    size: str = "pilot"                     # pilot (40 Å lateral) | full (50 Å)
    lateral: float | None = None            # Å, overrides size
    thickness: float | None = None          # Å of liquid at the packing density
    molecules: int | None = None            # sets the thickness (the lateral edge stays)
    vacuum: float = 50.0
    temperature: float = 298.15
    density: float | None = None            # g/cm³ to pack at; None: QuantaBench's estimate
    packing: str = "auto"                   # auto | packmol | lattice
    orientation: str = "random"             # lattice start: random | aligned
    conformers: int | str = "auto"          # the start's conformers (CONF-START-1): auto | N; 1 = one conformer
    stereo: str = "warn"                    # stereo the SMILES leaves open (STEREO-1): warn | error
    # protocol
    bulk_ns: float = 1.0
    settle_ns: float = 2.0
    production_ns: float = 10.0
    timestep: float = 1.0                   # fs; 2 fs only for molecules without hydrogen (SIM-2's template)
    mts_every: int = 1                      # OpenMM (MTS-1): the slab's slow forces every this many steps
    mts_split: str = "nonbonded"            # ... which forces are slow: nonbonded | reciprocal
    mts_source: str = ""                    # "" = the writer decides (MTS-2, md.liquid.default_mts: 4/2 fs without
                                            # hydrogen at 2 fs on OpenMM, else off) | "set" (--mts ..., --mts off)
    mts_why: str = ""
    seed: int = 20261120
    # what the report compares against
    sigma_ref: float | None = None
    density_ref: float | None = None
    ref_note: str = ""
    refs: str = ""                          # "measured": look up the ones not given (chem.measured.references) when writing
    template: str = ""                      # the setup template these choices came from (SIM-2), "" = none
    # a bulk liquid (md.bulk): bulk_ns is the NPT's equilibration, production_ns its production; no slab
    kind: str = "liquid-slab"               # a key of KINDS but "surface"
    gas: bool = True                        # the gas-phase part, for the heat of vaporization
    gas_ns: float = 1.0                     # ns per gas-phase copy
    dhvap_ref: float | None = None          # kJ/mol, for the report
    # its viscosity (md.transport): bulk_ns equilibrates, settle_ns gives the mean volume, production_ns runs at each of
    # these accelerations (nm/ps², separated by commas)
    accelerations: str = "0.01, 0.015, 0.02"
    viscosity_ref: float | None = None      # mPa·s, for the report
    diffusion_ref: float | None = None      # 1e-9 m²/s, for the report
    # water with a film of the molecule on both surfaces (md.water_slab): thickness is the water's. "water-liquid": the molecule is
    # another liquid beyond the water, ``vacuum`` its thickness, and there is no film
    film: bool = True                       # off: clean water, for the surface pressure
    film_area: float = 60.0                 # Å² per molecule
    water: str = "tip4p2005"                # md.water.MODELS
    cation: str = "Na"                      # an anion's counter-ion
    # one molecule switched off in a liquid (md.solvation): bulk_ns equilibrates, production_ns is sampled in each window
    solvent: str = ""                       # the liquid's SMILES; "" = water, with the model above
    logkaw_ref: float | None = None         # measured, in water, for the report
    # ... or pulled through the surface of water (md.water_surface): bulk_ns equilibrates, production_ns is sampled in each window
    copies: int = 1                         # at each of the two surfaces: 1, 2 or 4
    logkia_ref: float | None = None         # measured, K_ia in cm, for the report

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: Mapping | None) -> SlabChoices:
        names = {f.name for f in fields(cls)}
        return cls(**{k: v for k, v in dict(d or {}).items() if k in names})

    def explicit_long_range(self) -> dict:
        """The long-range values the user chose (as ``cli_md._long_range_choice`` returns them): {} for "auto"
        with no cutoff or accuracy of its own."""
        from . import long_range as LR

        out: dict = {}
        if self.long_range and self.long_range != "auto":
            out["method"] = LR.normalize_method(self.long_range)
        if self.cutoff is not None:
            out["cutoff"] = LR.check_cutoff(float(self.cutoff))
        if self.coulomb_accuracy is not None:
            if not 0 < float(self.coulomb_accuracy) < 1:
                raise ValueError("the Coulomb accuracy is a relative accuracy between 0 and 1, e.g. 1e-6")
            out["kspace_accuracy"] = float(self.coulomb_accuracy)
        return out

    @property
    def bulk(self) -> bool:
        return self.kind == "bulk-liquid"

    @property
    def transport(self) -> bool:
        return self.kind == "liquid-transport"

    def torsion_options(self) -> dict:
        """The torsion options of ``md.forcefield.type_molecule`` (a perfluoroether set only where the force field has one)."""
        from .forcefield import ETHER_BACKENDS

        return {"fccf_torsion": self.fccf_torsion or "gromacs",
                "ether_torsions": (self.ether_torsions or None) if self.ff in ("", *ETHER_BACKENDS) else None}

    @property
    def on_water(self) -> bool:
        return self.kind in ("water-slab", "water-liquid")

    @property
    def beside_water(self) -> bool:
        """The molecule is a liquid next to the water, not a film on it."""
        return self.kind == "water-liquid"

    @property
    def solvated(self) -> bool:
        """One molecule in a liquid that is another one's, or its own."""
        return self.kind == "solvation"

    @property
    def crossing(self) -> bool:
        """One molecule at every depth through the surface of water."""
        return self.kind == "water-surface"

    @property
    def openmm_only(self) -> bool:
        return self.on_water or self.solvated or self.crossing

    @property
    def needs_molecule(self) -> bool:
        """Clean water needs none."""
        return self.kind != "water-slab" or self.film

    @property
    def uniform(self) -> bool:
        """A liquid without a surface: no vacuum, no slab."""
        return self.bulk or self.transport

    def acceleration_values(self) -> tuple[float, ...]:
        try:
            return tuple(float(x) for x in self.accelerations.replace(";", ",").split(",") if x.strip())
        except ValueError:
            raise ValueError(f"accelerations {self.accelerations!r}: numbers separated by commas, in nm/ps²") from None

    @property
    def total_ns(self) -> float:
        if self.solvated:
            from . import solvation as SV

            return SV.windows_for(solvation_config(self), self.smiles)["stages"][-1]["end"] * float(self.timestep) / 1e6
        if self.crossing:
            from . import water_surface as WS

            return WS.windows_for(crossing_config(self), self.smiles)["stages"][-1]["end"] * float(self.timestep) / 1e6
        if self.on_water:
            return float(self.settle_ns) + float(self.production_ns)
        if self.transport:
            return (float(self.bulk_ns) + float(self.settle_ns)
                    + len(self.acceleration_values()) * (float(self.production_ns) + 0.1))
        if self.bulk:
            return float(self.bulk_ns) + float(self.production_ns) + (float(self.gas_ns) if self.gas else 0.0)
        return float(self.bulk_ns) + float(self.settle_ns) + float(self.production_ns)


@dataclass
class Typed:
    """A molecule ready for the writer: its typing (``TypedMolecule``), RDKit molecule and density estimate."""

    tm: object
    mol: object
    density: float
    density_source: str

    @property
    def has_hydrogen(self) -> bool:
        return any(str(e) == "H" for e in getattr(self.tm, "elements", []) or [])


def read_overrides(path: str | Path | None) -> dict | None:
    """The parameters an overrides file replaces, read as ``--overrides`` reads it (``cli_md._read_overrides``); None without a
    file. A file that is missing or is not a JSON object raises ``ForceFieldError`` with the reason."""
    from ..cli_md import _read_overrides
    from . import forcefield as F

    if not str(path or "").strip():
        return None
    try:
        return _read_overrides(str(path).strip())
    except OSError as exc:
        raise F.ForceFieldError(f"overrides file {path}: {exc.strerror or exc}") from None
    except ValueError as exc:
        raise F.ForceFieldError(f"overrides file {path}: {exc}") from None


def overrides_summary(path: str | Path | None) -> str:
    """One line on what an overrides file holds, before the molecule is typed with it: its sections and its source. The types and
    labels are checked against the molecule when it is typed (``TypedMolecule.apply_overrides``)."""
    from . import forcefield as F

    data = read_overrides(path)
    if data is None:
        return ""
    F.check_override_sections(data)
    parts = []
    for key, what in (("lj", "Lennard-Jones"), ("charges", "charges"), ("dihedrals", "torsions")):
        sec = data.get(key) or {}
        if not isinstance(sec, dict):
            raise F.ForceFieldError(f"overrides: {key!r} is not an object")
        if key == "charges" and "atoms" in sec:
            parts.append(f"{what}: all {len(sec['atoms'])} atoms")
            continue
        names = list(sec.get("types") or {}) if key == "charges" else list(sec)
        if names:
            parts.append(f"{what}: {', '.join(map(str, names[:4]))}" + (f" and {len(names) - 4} more" if len(names) > 4 else ""))
    if data.get("ether_torsions"):
        parts.append(f"perfluoroether torsions: {data['ether_torsions']}")
    if not parts:
        raise F.ForceFieldError("overrides: the file replaces nothing (no lj, charges or dihedrals)")
    return "; ".join(parts) + (f" (source: {data['source']})" if data.get("source") else " (no source given)")


def type_choices(ch: SlabChoices) -> Typed:
    """The molecule of ``ch`` typed with its force field (``md.forcefield``; raises ``ForceFieldError`` with the
    reason when the force field refuses it). Slow for OpenFF and GAFF2: run it on a worker thread."""
    from . import forcefield as F

    if not ch.needs_molecule:
        from . import water as W
        from .water_slab import WATER_DENSITY

        return Typed(W.model(ch.water).typed(), None, WATER_DENSITY, "water at 25 °C")
    if not ch.smiles.strip():
        raise F.ForceFieldError("no molecule: select one in the Molecules dock")
    mol = F.prepare_molecule(ch.smiles, seed=int(ch.seed))
    more = {"overrides": read_overrides(ch.overrides_file)} if ch.overrides_file.strip() else {}
    if ch.solvated:
        from .solvation import type_solute
        from .water_slab import WATER_DENSITY

        return Typed(type_solute(ch.smiles, ch.name, ch.ff or None, mol=mol, **ch.torsion_options(), **more), mol, WATER_DENSITY,
                     "water at 25 °C")
    if ch.beside_water:
        from .water_slab import type_oil

        o = type_oil(ch.smiles, ch.name, ch.ff or None, mol=mol, **ch.torsion_options(), **more)
        return Typed(o.tm, mol, o.density, o.source)
    if ch.on_water or ch.crossing:
        from .water_slab import WATER_DENSITY, type_film

        tm = type_film(ch.smiles, ch.name, ch.ff or None, mol=mol, **ch.torsion_options(), **more)
        return Typed(tm, mol, WATER_DENSITY, "water at 25 °C")
    rho, how = F.estimate_density(mol)
    tm = F.type_molecule(ch.smiles, ch.name, ch.ff or None, mol=mol, **ch.torsion_options(),
                         charges=ch.ff_charges if ch.ff == "oplsaa-any" else "auto", **more)
    return Typed(tm, mol, float(rho), how)


def apply_long_range(cfg, explicit: Mapping, tm, density: float, *, gpu: str | bool = "auto",
                     purpose: str = "screen"):
    """(config with the long-range settings, the record README.txt and liquid_setup.json keep): the recommendation
    for this setup (``md.long_range.recommend_long_range``: the slab's box, its size, the machine and the purpose),
    with the user's ``explicit`` choices on top of it. ``quantabench-cli md liquid-slab`` and the Simulate panel both
    call this."""
    from . import liquid as L
    from . import long_range as LR

    base = cfg.resolved()
    n, box = L.plan_box(tm, density, base, check=False)
    slab_box = (box[0], box[1], box[2] + 2.0 * float(base.vacuum))
    machine = LR.machine_for(gpu, getattr(cfg, "engine", "lammps"))
    rec = LR.recommend_long_range("slab", slab_box, n_molecules=n, n_atoms=n * tm.n_atoms, machine=machine,
                                  purpose=purpose)
    method = explicit.get("method", rec.method)
    if "cutoff" in explicit:
        rc = explicit["cutoff"]
    elif method == rec.method:
        rc = rec.cutoff
    else:
        rc = LR.DEFAULT_CUTOFF[method]
    chosen = LR.settings(method, rc, **{k: v for k, v in explicit.items() if k not in ("method", "cutoff")})
    new = replace(cfg, **LR.config_kwargs(chosen))
    record = {"chosen_by": "user" if explicit else "recommendation", "explicit": dict(explicit),
              "machine": machine.to_dict(), "purpose": purpose, "recommendation": rec.to_dict(),
              "differences": LR.differences(chosen, rec),
              "warnings": LR.check_settings(chosen, "slab", slab_box, machine, purpose),
              "notes": LR.notes_for(chosen, "slab", machine)}
    return new, record


def resolve_engine(engine: str = "") -> tuple[str, str]:
    """(engine, why): ``engine`` as chosen, or this computer's setting (``cli_md.default_engine``: "auto" is OpenMM
    where OpenMM has a usable GPU here, else LAMMPS)."""
    if engine in ("lammps", "openmm"):
        return engine, "as chosen"
    from ..cli_md import default_engine

    return default_engine(with_reason=True)


def base_config(ch: SlabChoices, engine: str):
    """The ``LiquidSlabConfig`` of the choices before the long-range settings (``md liquid-slab``'s, field by
    field), at the chosen time step (``md.liquid.at_timestep``)."""
    from . import liquid as L

    cfg = L.LiquidSlabConfig(temperature=float(ch.temperature), size=ch.size, lateral=ch.lateral,
                             slab_thickness=ch.thickness, n_molecules=ch.molecules, vacuum=float(ch.vacuum),
                             density=ch.density, packing=ch.packing, bulk_ns=float(ch.bulk_ns),
                             settle_ns=float(ch.settle_ns), production_ns=float(ch.production_ns), seed=int(ch.seed),
                             reference_sigma=ch.sigma_ref, reference_density=ch.density_ref,
                             reference_note=ch.ref_note, orientation=ch.orientation, engine=engine,
                             mts_every=int(ch.mts_every or 1), mts_split=ch.mts_split or "nonbonded",
                             mts_source=ch.mts_source or "", mts_why=ch.mts_why or "",
                             conformers=ch.conformers, stereo=ch.stereo or "warn")
    if float(ch.timestep) != float(cfg.timestep):
        cfg = L.at_timestep(cfg, float(ch.timestep))
    return cfg


def build_config(ch: SlabChoices, typed: Typed, engine: str | None = None):
    """(the writer's config, the long-range record, (engine, why)) for the choices and their typed molecule."""
    eng = (engine, "given") if engine else resolve_engine(ch.engine)
    cfg = base_config(ch, eng[0])
    cfg, record = apply_long_range(cfg, ch.explicit_long_range(), typed.tm, ch.density or typed.density,
                                   gpu=ch.gpu, purpose=ch.purpose)
    return cfg, record, eng


def bulk_config(ch: SlabChoices, engine: str):
    """The ``md.bulk.BulkLiquidConfig`` of the choices."""
    from . import bulk as B

    return B.BulkLiquidConfig(temperature=float(ch.temperature), molecules=ch.molecules, equil_ns=float(ch.bulk_ns),
                              production_ns=float(ch.production_ns), timestep=float(ch.timestep), engine=engine,
                              long_range=ch.long_range or "auto", cutoff=float(ch.cutoff or 12.0), density=ch.density,
                              packing=ch.packing, seed=int(ch.seed), gas=bool(ch.gas), gas_ns=float(ch.gas_ns),
                              reference_density=ch.density_ref, reference_dhvap=ch.dhvap_ref, reference_note=ch.ref_note,
                              conformers=ch.conformers, stereo=ch.stereo or "warn")


def transport_config(ch: SlabChoices, engine: str):
    """The ``md.transport.TransportConfig`` of the choices."""
    from . import transport as TR

    return TR.TransportConfig(temperature=float(ch.temperature), equil_ns=float(ch.bulk_ns), volume_ns=float(ch.settle_ns),
                              accelerations=ch.acceleration_values(), flow_ns=float(ch.production_ns),
                              timestep=float(ch.timestep), engine=engine, long_range=ch.long_range or "auto",
                              cutoff=float(ch.cutoff or 12.0), density=ch.density, packing=ch.packing, seed=int(ch.seed),
                              reference_viscosity=ch.viscosity_ref, reference_diffusion=ch.diffusion_ref,
                              reference_density=ch.density_ref, reference_note=ch.ref_note,
                              conformers=ch.conformers, stereo=ch.stereo or "warn")


def water_config(ch: SlabChoices):
    """The ``md.water_slab.WaterSlabConfig`` of the choices."""
    from . import water_slab as WS

    more = {"oil_thickness": float(ch.vacuum)} if ch.beside_water else {"vacuum": float(ch.vacuum)}
    return WS.WaterSlabConfig(temperature=float(ch.temperature), water=ch.water,
                              area=float(ch.film_area) if ch.film and not ch.beside_water else None,
                              lateral=float(ch.lateral or (50.0 if ch.size == "full" else 40.0)),
                              thickness=float(ch.thickness or 50.0), cation=ch.cation, **more,
                              reference_tension=ch.sigma_ref if ch.beside_water else None,
                              reference_note=ch.ref_note if ch.beside_water else "",
                              timestep=float(ch.timestep), cutoff=float(ch.cutoff or 12.0), settle_ns=float(ch.settle_ns),
                              production_ns=float(ch.production_ns), seed=int(ch.seed))


def solvation_config(ch: SlabChoices):
    """The ``md.solvation.SolvationConfig`` of the choices."""
    from . import solvation as SV

    ref = None if ch.logkaw_ref is None or ch.solvent.strip() else float(ch.logkaw_ref) * SV.kcal_per_log(float(ch.temperature))
    return SV.SolvationConfig(temperature=float(ch.temperature), water=ch.water, edge=ch.lateral, cutoff=float(ch.cutoff or 12.0),
                              timestep=float(ch.timestep), equil_ns=float(ch.bulk_ns), window_ns=float(ch.production_ns), seed=int(ch.seed),
                              reference_kcal=ref, reference_note=ch.ref_note if ref is not None else "")


def crossing_config(ch: SlabChoices):
    """The ``md.water_surface.SurfaceConfig`` of the choices."""
    from . import water_surface as WS

    return WS.SurfaceConfig(temperature=float(ch.temperature), water=ch.water, lateral=ch.lateral, thickness=float(ch.thickness or 40.0),
                            cation=ch.cation, timestep=float(ch.timestep), cutoff=float(ch.cutoff or 12.0), equil_ns=float(ch.bulk_ns),
                            window_ns=float(ch.production_ns), per_side=int(ch.copies), seed=int(ch.seed), reference_log_kia=ch.logkia_ref,
                            reference_note=ch.ref_note if ch.logkia_ref is not None else "")


def solvent_of(ch: SlabChoices):
    """The liquid of the choices (``md.solvation.Solvent``)."""
    from . import solvation as SV
    from .forcefield import ether_beside

    if not ch.solvent.strip():
        return SV.water_solvent(ch.water)
    opts = ch.torsion_options()
    opts["ether_torsions"] = opts["ether_torsions"] or ether_beside(read_overrides(ch.overrides_file), ch.smiles, ch.solvent)
    return SV.type_solvent(ch.solvent.strip(), "", ch.ff or None, density=ch.density, **opts)


@dataclass
class Review:
    """What a folder written from the choices would be, and what the pre-flight checks say about it."""

    choices: SlabChoices
    typed: Typed
    config: object                          # LiquidSlabConfig, resolved
    long_range: dict                        # apply_long_range's record
    engine: str
    engine_why: str
    n_molecules: int
    n_atoms: int
    box: tuple[float, float, float]         # the bulk box at the packing density, Å
    density: float
    density_source: str
    stages: list[dict] = field(default_factory=list)
    findings: list = field(default_factory=list)
    estimate: list[str] = field(default_factory=list)

    @property
    def errors(self) -> list:
        from . import preflight as PF

        return PF.errors(self.findings)

    @property
    def warnings(self) -> list:
        from . import preflight as PF

        return PF.warnings(self.findings)

    @property
    def summary(self) -> str:
        from . import preflight as PF

        return PF.summary(self.findings)

    @property
    def slab_box(self) -> tuple[float, float, float]:
        if self.choices.uniform or self.choices.on_water or self.choices.crossing:
            return self.box
        return (self.box[0], self.box[1], self.box[2] + 2.0 * float(self.config.vacuum))

    def _solvation_lines(self) -> list[str]:
        ch, cfg = self.choices, self.config
        solvent = solvent_of(ch)
        return [f"{self.typed.tm.name}: {self.typed.tm.label}",
                f"in {self.n_molecules - 1} {solvent.name}: {solvent.tm.label}",
                f"a box {self.box[0]:g} Å wide, {self.n_atoms:,} atoms, cutoff {float(cfg.cutoff):g} Å with the homogeneous tail correction",
                f"{sum(r['part'] == 'solvation' and r['stage'].startswith('window') for r in self.stages)} windows of {ch.production_ns:g} ns, "
                f"{ch.total_ns:.3g} ns in all at {ch.timestep:g} fs, OpenMM"]

    def _crossing_lines(self) -> list[str]:
        from . import water as W

        ch, cfg = self.choices, self.config
        n = sum(r["stage"].startswith("window") for r in self.stages)
        return [f"{self.typed.tm.name}, twice: {self.typed.tm.label}",
                f"{W.model(ch.water).label} water, a layer of {float(cfg.slab_thickness):g} Å with a vacuum on both sides",
                f"{self.n_atoms:,} atoms in {' x '.join(f'{v:.1f}' for v in self.box)} Å",
                f"{n} windows of {ch.production_ns:g} ns: one copy goes down through the upper surface, the other comes out through the lower one",
                f"{ch.total_ns:.3g} ns in all at {ch.timestep:g} fs, OpenMM", self.long_range["recommendation"]["summary"]]

    def _water_lines(self) -> list[str]:
        from . import water as W

        ch, cfg = self.choices, self.config
        m = W.model(ch.water)
        per = water_config(ch).count() if ch.film and not ch.beside_water else 0
        film = [f"{self.typed.tm.name}: {self.typed.tm.label}",
                f"{float(ch.vacuum):g} Å of it beyond the water, filled at {self.density:.3f} g/cm³ ({self.density_source}); the run finds "
                "its own density at 1 atm"] if ch.beside_water else [f"{self.typed.tm.name}: {self.typed.tm.label}",
                f"{per} molecules on each surface, {float(cfg.lateral) ** 2 / per:.1f} Å² each"] if per else ["Clean water"]
        return [*film, f"{m.label} water, a layer of {float(cfg.slab_thickness):g} Å; its own surface tension is {m.surface}",
                f"about {self.n_atoms:,} atoms in {' x '.join(f'{v:.1f}' for v in self.box)} Å",
                f"engine OpenMM (the only one for this kind); time step {float(cfg.timestep):g} fs with rigid water and X-H bonds",
                self.long_range["recommendation"]["summary"]]

    def _bulk_lines(self) -> list[str]:
        ch, cfg, tm = self.choices, self.config, self.typed.tm
        if ch.transport:
            a = ch.acceleration_values()
            return [f"{tm.name}: {tm.label}",
                    f"{self.n_molecules} molecules ({self.n_atoms:,} atoms) packed at {self.density:.3f} g/cm³ "
                    f"({self.density_source}), a box of {' x '.join(f'{v:.1f}' for v in self.box)} Å",
                    f"a flow at {', '.join(f'{x:g}' for x in a)} nm/ps², {ch.production_ns:g} ns each, at the mean volume of "
                    f"{ch.settle_ns:g} ns of NPT",
                    f"engine {self.engine} ({self.engine_why}); time step {float(cfg.timestep):g} fs",
                    self.long_range["recommendation"]["summary"]]
        gas = f"the gas phase: 64 copies that do not interact, {ch.gas_ns:g} ns each" if ch.gas else \
            "no gas phase, so no heat of vaporization"
        return [f"{tm.name}: {tm.label}",
                f"{self.n_molecules} molecules ({self.n_atoms:,} atoms) packed at {self.density:.3f} g/cm³ "
                f"({self.density_source}) in a {self.box[0]:.1f} Å cube; {gas}",
                f"engine {self.engine} ({self.engine_why}); time step {float(cfg.timestep):g} fs", self._start_line(),
                self.long_range["recommendation"]["summary"]]

    def _start_line(self) -> str:
        """The conformers the molecules will start in (CONF-START-1), as the writer will choose them."""
        from . import liquid as L

        asked = L.conformers_requested(self.choices.conformers)
        if asked is None:
            return "start: conformers " + L.conformers_auto(self.typed.tm)[1]
        return f"start: {'one conformer in every molecule' if asked == 1 else f'up to {asked} conformers'}, as set"

    def lines(self) -> list[str]:
        """The review in plain lines (the panel's text and its tests)."""
        if self.choices.uniform:
            return self._bulk_lines()
        if self.choices.on_water:
            return self._water_lines()
        if self.choices.solvated:
            return self._solvation_lines()
        if self.choices.crossing:
            return self._crossing_lines()
        cfg, tm = self.config, self.typed.tm
        out = [f"{tm.name}: {tm.label}",
               f"{self.n_molecules} molecules ({self.n_atoms:,} atoms) packed at {self.density:.3f} g/cm³ "
               f"({self.density_source}); bulk box {' x '.join(f'{v:.1f}' for v in self.box)} Å, "
               f"{float(cfg.vacuum):g} Å of vacuum on each side",
               f"engine {self.engine} ({self.engine_why}); time step {float(cfg.timestep):g} fs",
               self.long_range["recommendation"]["summary"]]
        if self.engine == "openmm" and (int(cfg.mts_every) > 1 or cfg.mts_source):
            out.insert(3, f"multiple time stepping: {cfg.mts_text()}")
        out.insert(3, self._start_line())
        from . import long_range as LR

        chosen = LR.settings_of(cfg)
        text = LR.describe(chosen, self.slab_box)
        if self.long_range["chosen_by"] == "recommendation":
            out.append(f"Using it: {text}")
        else:
            out.append(f"Your choice: {text}")
            if self.long_range["differences"]:
                out.append("It differs from the recommendation in: " + "; ".join(self.long_range["differences"]))
        out += [f"warning: {w}" for w in self.long_range.get("warnings") or []]
        out += [f"note: {n}" for n in self.long_range.get("notes") or []]
        return out


def stage_rows(cfg, packing: str = "lattice") -> list[dict]:
    """The protocol's stages as the writer will write them (``md.liquid.protocol_for``): part, stage, what, ns."""
    from . import liquid as L

    return _protocol_rows(L.protocol_for(cfg, compress=(packing == "lattice")))


def bulk_stage_rows(ch: SlabChoices, engine: str = "lammps", packing: str = "lattice") -> list[dict]:
    """``stage_rows`` of the choices for the other kinds than a liquid slab, before the molecule is typed."""
    from . import bulk as B

    if ch.solvated:
        from . import solvation as SV

        sc = solvation_config(ch)
        sc.check()
        return _protocol_rows(SV.protocol_for(SV.run_config(sc, 40.0), SV.windows_for(sc, ch.smiles)))
    if ch.crossing:
        from . import water_surface as WS

        fc = crossing_config(ch)
        fc.check()
        return _protocol_rows(WS.protocol_for(WS.run_config(fc, 40.0), WS.windows_for(fc, ch.smiles)))
    if ch.on_water:
        from . import water_slab as WS

        wc = water_config(ch)
        wc.check()
        return _protocol_rows(WS.protocol_for(WS.slab_config(wc, ch.beside_water), wc.oil_thickness if ch.beside_water else 0.0))
    if ch.transport:
        from . import transport as TR

        tc = transport_config(ch, engine)
        lc = TR.liquid_config(tc).resolved()
        return _protocol_rows(TR.protocol_for(lc, packing == "lattice", TR.flow_record(tc, lc), tc.equil_ns))
    bc = bulk_config(ch, engine)
    bc.check()
    cfg = base_config(replace(ch, settle_ns=0.0, mts_every=1, mts_source="", mts_why="", bulk_ns=float(ch.bulk_ns) + float(ch.production_ns)), engine)
    cfg = replace(cfg, dispersion=bc.dispersion, cutoff=bc.cutoff).resolved()
    gas = {"copies": bc.gas_copies, "equil_ps": bc.gas_equil_ps, "ns": bc.gas_ns, "warmup_ps": 5.0} if bc.gas else None
    return _protocol_rows(B.protocol_for(cfg, packing == "lattice", gas, bc.equil_ns))


def _protocol_rows(proto) -> list[dict]:
    rows = []
    for part in proto.parts:
        for s in part.stages:
            rows.append({"part": part.name, "stage": s.name, "what": s.description, "ns": s.ns,
                         "timestep_fs": s.timestep_fs})
    return rows


def _packing_used(cfg) -> str:
    """Which packing the writer will use: Packmol when found (auto) or asked for, else the lattice."""
    from . import liquid as L

    if cfg.packing == "lattice":
        return "lattice"
    return "packmol" if L.find_packmol() else "lattice"


def review(ch: SlabChoices, typed: Typed | None = None, *, folder: str | Path | None = None,
           engine: str | None = None, estimate: bool = True) -> Review:
    """Type (unless ``typed`` is given), configure and check the choices without writing anything: the setup's
    pre-flight checks (``md.preflight.check_liquid``; the packing's overlap check runs when the folder is written)
    and the run time from each machine's MD benchmark."""
    from . import liquid as L
    from . import preflight as PF

    typed = typed or type_choices(ch)
    if ch.uniform:
        return _review_bulk(ch, typed, folder=folder, engine=engine, estimate=estimate)
    if ch.on_water:
        return _review_water(ch, typed, folder=folder, estimate=estimate)
    if ch.solvated:
        return _review_solvation(ch, typed, folder=folder, estimate=estimate)
    if ch.crossing:
        return _review_crossing(ch, typed, folder=folder, estimate=estimate)
    cfg, record, (eng, why) = build_config(ch, typed, engine)
    cfg = L.default_mts(typed.tm, cfg.resolved())          # MTS-2: as the writer will decide it
    rho = float(ch.density or typed.density)
    n, target = L.plan_box(typed.tm, rho, cfg, check=False)
    meta = {"n_molecules": n, "n_atoms": n * typed.tm.n_atoms, "box_target_A": list(target),
            "density_pack_g_cm3": rho, "long_range": dict(record)}
    findings = PF.check_liquid(typed.tm, cfg, meta, folder=folder)
    packing = _packing_used(cfg)
    rv = Review(ch, typed, cfg, record, eng, why, n, n * typed.tm.n_atoms, tuple(target), rho,
                "given" if ch.density else typed.density_source, stage_rows(cfg, packing), findings)
    if estimate:
        rv.estimate = estimate_lines(rv)
    return rv


def water_parts(ch: SlabChoices, typed: Typed) -> tuple:
    """(film, other liquid) for ``md.water_slab``: at most one of them is the molecule of the choices."""
    from . import water_slab as WS

    if ch.beside_water:
        return None, WS.Oil(typed.tm, float(ch.density or typed.density), "given" if ch.density else typed.density_source)
    return (typed.tm if ch.film else None), None


def _review_water(ch: SlabChoices, typed: Typed, *, folder=None, estimate: bool = True) -> Review:
    """``review`` for a film on water: the start is built, as the writer builds it, and checked."""
    from . import preflight as PF
    from . import water_slab as WS

    film, oil = water_parts(ch, typed)
    p = WS.plan(film, water_config(ch), oil)
    n = sum(c.count for c in p.components)
    record = {"chosen_by": "recommendation", "differences": [], "warnings": [], "notes": [], "recommendation": {
        "summary": f"Long range: full long-range dispersion, cutoff {float(p.config.cutoff):g} Å"}}
    rv = Review(ch, typed, p.config, record, "openmm", "the only one for this kind", n, len(p.positions),
                tuple(float(x) for x in p.box), oil.density if oil else WS.WATER_DENSITY, oil.source if oil else "water at 25 °C", _protocol_rows(p.run.protocol),
                PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components],
                         config=asdict(p.config), setup=p.meta, engine="openmm", folder=folder, template=WS.KIND))
    if estimate:
        rv.estimate = estimate_lines(rv)
    return rv


def _review_solvation(ch: SlabChoices, typed: Typed, *, folder=None, estimate: bool = True) -> Review:
    """``review`` for a molecule switched off in a liquid: the start is built, as the writer builds it, and checked."""
    from . import preflight as PF
    from . import solvation as SV

    solvent = solvent_of(ch)
    p = SV.plan(typed.tm, solvent, solvation_config(ch))
    record = {"chosen_by": "recommendation", "differences": [], "warnings": [], "notes": [], "recommendation": {
        "summary": f"Long range: an LJ cutoff of {float(p.config.cutoff):g} Å with the homogeneous tail correction"}}
    rv = Review(ch, typed, p.config, record, "openmm", "the only one for this kind", sum(c.count for c in p.components), len(p.positions),
                tuple(float(x) for x in p.meta["box_target_A"]), solvent.density, solvent.source, _protocol_rows(p.run.protocol),
                PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components],
                         config=asdict(p.config), setup=p.meta, engine="openmm", folder=folder, template=SV.KIND))
    if estimate:
        rv.estimate = estimate_lines(rv)
    return rv


def _review_crossing(ch: SlabChoices, typed: Typed, *, folder=None, estimate: bool = True) -> Review:
    """``review`` for a molecule through the surface of water: the start is built, as the writer builds it, and checked."""
    from . import preflight as PF
    from . import water_slab, water_surface

    p = water_surface.plan(typed.tm, crossing_config(ch))
    record = {"chosen_by": "recommendation", "differences": [], "warnings": [], "notes": [], "recommendation": {
        "summary": f"Long range: full long-range dispersion, cutoff {float(p.config.cutoff):g} Å"}}
    rv = Review(ch, typed, p.config, record, "openmm", "the only one for this kind", sum(c.count for c in p.components), len(p.positions),
                tuple(float(x) for x in p.box), water_slab.WATER_DENSITY, "water at 25 °C", _protocol_rows(p.run.protocol),
                PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components],
                         config=asdict(p.config), setup=p.meta, engine="openmm", folder=folder, template=water_surface.KIND))
    if estimate:
        rv.estimate = estimate_lines(rv)
    return rv


def _review_bulk(ch: SlabChoices, typed: Typed, *, folder=None, engine: str | None = None,
                 estimate: bool = True) -> Review:
    """``review`` for a liquid without a surface (``md.bulk``, ``md.transport``)."""
    from . import bulk as B
    from . import liquid as L
    from . import preflight as PF
    from . import transport as TR

    eng, why = (engine, "given") if engine else resolve_engine(ch.engine)
    rho = float(ch.density or typed.density)
    if ch.transport:
        mod, tc = TR, transport_config(ch, eng)
        cfg, ewald = TR.liquid_config(tc).resolved(), tc.dispersion == "ewald"
        own = {"flow": TR.flow_record(tc, cfg)}
    else:
        mod, bc = B, bulk_config(ch, eng)
        cfg, ewald = B.liquid_config(typed.tm, rho, bc).resolved(), bc.method == "ewald"
        own = {"gas": B.gas_record(typed.tm, bc)}
    n, target = L.plan_box(typed.tm, rho, cfg, check=False)
    meta = {"kind": mod.KIND, "n_molecules": n, "n_atoms": n * typed.tm.n_atoms, "box_target_A": list(target),
            "density_pack_g_cm3": rho, **own, "equil_ns": float(ch.bulk_ns), "packing": _packing_used(cfg)}
    run = mod.run_record(typed.tm, cfg, meta)
    what = ("full long-range dispersion" if ewald else
            "an LJ cutoff with the homogeneous tail correction, valid in a uniform liquid")
    record = {"chosen_by": "recommendation" if ch.long_range == "auto" else "user", "differences": [], "warnings": [],
              "notes": [], "recommendation": {"summary": f"Long range: {what}, cutoff {float(cfg.cutoff):g} Å"}}
    rv = Review(ch, typed, cfg, record, eng, why, n, n * typed.tm.n_atoms, tuple(target), rho,
                "given" if ch.density else typed.density_source, _protocol_rows(run.protocol),
                PF.check_liquid(typed.tm, cfg, meta, run=run, folder=folder))
    if estimate:
        rv.estimate = estimate_lines(rv)
    return rv


def estimate_lines(rv: Review) -> list[str]:
    """The run time on each machine with an MD benchmark (``md.bench.estimate_lines``), or why there is none."""
    from . import bench

    cfg = rv.config
    if rv.choices.transport:
        ns, geometry = rv.choices.total_ns, "bulk"
    elif rv.choices.bulk:                     # the gas part is minutes
        ns, geometry = float(cfg.bulk_ns), "bulk"
    elif rv.choices.solvated:                 # the benchmark's time step is 1 fs
        ns, geometry = rv.choices.total_ns / float(cfg.timestep), "bulk"
    elif rv.choices.on_water or rv.choices.crossing:
        ns, geometry = rv.choices.total_ns / float(cfg.timestep), "slab"
    else:
        ns = float(cfg.bulk_ns) + float(cfg.anneal_ns) + float(cfg.settle_ns) + float(cfg.production_ns)
        geometry = "slab"
    try:
        lines = bench.estimate_lines(rv.n_atoms, ns, cfg.dispersion, geometry=geometry, box=rv.slab_box)
    except Exception as exc:  # noqa: BLE001 - an estimate never stops a setup
        return [f"no estimate ({type(exc).__name__}: {exc})"]
    return lines or ["no machine has an MD benchmark yet (quantabench-cli machines --bench md on each)"]


def with_references(ch: SlabChoices, **kwargs) -> SlabChoices:
    """``ch`` with the measured values its report compares with filled in, when ``refs`` asks for them. A value given stays; a source
    that cannot be reached is a note, not an error."""
    from ..chem import measured, thermoml

    if ch.refs != "measured" or ch.solvated and ch.solvent.strip():
        return ch
    if ch.crossing:
        from ..chem import surface_activity as SA

        value, note = SA.measured(ch.smiles) if ch.logkia_ref is None else (ch.logkia_ref, "")
        if value is not None and note:
            note = measured.looked_up_note("log_kia", f"{value:.2f}", note)
        return replace(ch, logkia_ref=value, ref_note="; ".join(x for x in (ch.ref_note, note) if x))
    given = [f for f in measured.MD_REFERENCES.get(ch.kind, {}) if getattr(ch, f) is not None]
    try:
        values, note = measured.references(ch.smiles, ch.kind, float(ch.temperature), given, **kwargs)
    except (thermoml.ThermoMLError, ValueError, OSError) as exc:
        values, note = {}, f"the measured values could not be looked up: {exc}"
    return replace(ch, **values, ref_note="; ".join(x for x in (ch.ref_note, note) if x))


def write(ch: SlabChoices, out_dir: str | Path, typed: Typed | None = None, *, force: bool = False):
    """Write the folder (``md.liquid.write_liquid_slab``, or ``md.bulk.write_bulk_liquid``; a pre-flight error raises ``preflight.PreflightError``
    unless ``force``). Returns the ``LiquidSetup``."""
    from . import liquid as L

    typed = typed or type_choices(ch)
    ch = with_references(ch)
    if ch.on_water:
        from . import water_slab as WS

        film, oil = water_parts(ch, typed)
        return WS.write_water_slab(film, out_dir, water_config(ch), oil=oil, force=force)
    if ch.solvated:
        from . import solvation as SV

        return SV.write_solvation(typed.tm, solvent_of(ch), out_dir, solvation_config(ch), force=force)
    if ch.crossing:
        from . import water_surface

        return water_surface.write_water_surface(typed.tm, out_dir, crossing_config(ch), force=force)
    if ch.transport:
        from . import transport as TR

        return TR.write_transport(typed.tm, out_dir, transport_config(ch, resolve_engine(ch.engine)[0]),
                                  density_estimate=typed.density, density_source=typed.density_source, force=force)
    if ch.bulk:
        from . import bulk as B

        return B.write_bulk_liquid(typed.tm, out_dir, bulk_config(ch, resolve_engine(ch.engine)[0]),
                                   density_estimate=typed.density, density_source=typed.density_source, force=force)
    cfg, record, _eng = build_config(ch, typed)
    return L.write_liquid_slab(typed.tm, out_dir, cfg, density_estimate=typed.density,
                               density_source=typed.density_source, long_range=record, force=force)


def folder_name(ch: SlabChoices, when: datetime | None = None) -> str:
    """A run folder's name from the choices: ``md-<name>-<YYYY-MM-DD_HHMM>``, in file-name-safe characters."""
    name = (ch.name or ch.smiles or "liquid") if ch.needs_molecule else ch.water
    if ch.on_water:
        name = f"{name}_water" if ch.beside_water else f"{name}_{ch.film_area:g}A2" if ch.film else f"{name}_clean"
    if ch.solvated:
        name = f"{name}_in_{ch.solvent.strip() or 'water'}"
    if ch.crossing:
        name = f"{name}_surface"
    base = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip())[:40].strip("._") or "liquid"
    return f"md-{base}-{(when or datetime.now()).strftime('%Y-%m-%d_%H%M')}"


def default_folder(root: str | Path, ch: SlabChoices, when: datetime | None = None) -> Path:
    """A new folder under ``root`` for the choices (a suffix keeps it from an existing one)."""
    root = Path(root).expanduser()
    base = root / folder_name(ch, when)
    out, i = base, 2
    while out.exists():
        out, i = base.with_name(f"{base.name}-{i}"), i + 1
    return out


# ------------------------------------------------------------------------------------------- Apply a fix
def fix_for(finding, ch: SlabChoices) -> tuple[str, SlabChoices] | None:
    """(what Apply does, the changed choices) for a pre-flight finding whose fix is a value of the panel's form, or
    None. Only warnings and errors get one."""
    from . import preflight as PF

    if getattr(finding, "severity", "") not in ("error", "warning"):
        return None
    fid, v, msg = finding.id, dict(getattr(finding, "values", {}) or {}), finding.message
    if fid == "cutoff-box" and ch.uniform:
        return None                         # more molecules: how many depends on the density, so it is the user's
    if fid == "slab-geometry":
        if "of vacuum" in msg:
            rc = float(v.get("cutoff_A") or 0.0) or (float(ch.cutoff) if ch.cutoff else 12.0)
            need = max(PF.VACUUM_RC_FACTOR * rc, PF.VACUUM_MIN_A)
            m = re.search(r"= ([0-9.]+) Å", msg)
            if m:
                need = float(m.group(1))
            return f"Vacuum {need:g} Å on each side", replace(ch, vacuum=need)
        if "thick" in msg:
            return "Slab 100 Å thick (the default)", replace(ch, thickness=None, molecules=None)
        if "lateral edge" in msg:
            return "Box size: 40 x 40 Å (pilot)", replace(ch, size="pilot", lateral=None)
    if fid == "timestep" and finding.severity == "error":
        return "Time step 1 fs", replace(ch, timestep=1.0)
    if fid == "cutoff-box" and "lateral edge" in msg:
        rc = float(v.get("cutoff_A") or 12.0)
        need = math.ceil(2.0 * rc + 2.0)
        return f"Lateral edge {need:g} Å", replace(ch, lateral=float(max(need, 40)))
    return None


# ------------------------------------------------------------------------------------------- runs
def _md_folders(root: Path, depth: int, should_stop=None) -> list[Path]:
    from . import sim

    found: list[Path] = []
    stack = [(root, 0)]
    while stack:
        if should_stop is not None and should_stop():
            break
        folder, level = stack.pop()
        try:
            if sim.is_run_folder(folder):
                found.append(folder)
                continue
            if level >= depth or (folder / "jobs.sqlite").is_file():
                continue                    # a batch run folder (chem.jobs): its subfolders are molecules
            with os.scandir(folder) as it:
                for e in it:
                    if e.is_dir(follow_symlinks=False) and not e.name.startswith((".", "_")):
                        stack.append((Path(e.path), level + 1))
        except OSError:
            continue
    return found


def find_runs(root: str | Path, depth: int = 2, limit: int = 200, should_stop=None) -> list[dict]:
    """The MD run folders at most ``depth`` levels below ``root``, newest first: {folder, name, template, state,
    engine, modified, alive}. Read-only (``run.json`` and the lock only), so it is safe on a worker thread."""
    from . import sim
    from . import supervisor as SV

    root = Path(root).expanduser()
    out = []
    for f in _md_folders(root, depth, should_stop):
        info = {"folder": str(f), "name": f.name, "template": "", "state": "written", "engine": "", "alive": False,
                "modified": 0.0}
        with contextlib.suppress(OSError):
            info["modified"] = max((f / n).stat().st_mtime for n in (sim.RUN_FILE, sim.PROGRESS_FILE)
                                   if (f / n).exists()) if (f / sim.RUN_FILE).exists() else f.stat().st_mtime
        run = sim.read_json(f / sim.RUN_FILE) or {}
        info.update(name=run.get("name") or f.name, template=run.get("template", ""),
                    state=run.get("state", "written"), engine=run.get("engine", ""))
        holder = SV.lock_holder(f)
        info["alive"] = holder is not None
        info["here"] = bool(holder) and holder.get("machine") == SV.machine_name()
        if info["state"] in ("running", "pausing") and not holder:
            info["state"] = "stopped"
        out.append(info)
    out.sort(key=lambda d: d["modified"], reverse=True)
    return out[:limit]


def attachable(root: str | Path, depth: int = 2) -> list[Path]:
    """The MD runs under ``root`` that a supervisor on this computer runs now (started from the command line, or
    before the window was closed): the window follows them in the Jobs dock."""
    return [Path(r["folder"]) for r in find_runs(root, depth) if r.get("here")]


def thermo_series(folder: str | Path) -> dict[str, tuple[list[float], list[float]]]:
    """{column: (simulated time in ns, values)} from the run's engine logs (LAMMPS' and the OpenMM engine's have the
    same shape; ``md.telemetry.read_thermo``), the parts one after another (bulk, then slab). A resumed part's rows
    from a later segment replace the earlier ones at the same step. Columns: ``PLOT_COLUMNS`` where the logs have
    them."""
    from . import sim
    from . import telemetry as T

    folder = Path(folder)
    run = None
    with contextlib.suppress(Exception):
        run = sim.Run.load(folder)
    parts = [p for p in (run.protocol.parts if run is not None else [])]
    if not parts:                                  # a folder without run.json: its plain logs
        parts = [sim.Part(n, f"in.{n}", f"log.{n}") for n in ("bulk", "slab", "smd")]
    out: dict[str, tuple[list[float], list[float]]] = {}
    offset = 0.0
    for part in parts:
        logs = [s.log for s in (run.segments if run is not None else []) if s.part == part.name and s.log]
        if not logs:
            logs = [part.log]
        rows: dict[int, dict[str, float]] = {}
        for name in dict.fromkeys(logs):
            for head, block in T.read_thermo(folder / name):
                if "Step" not in head:
                    continue
                si = head.index("Step")
                ti = head.index("Time") if "Time" in head else None
                for r in block:
                    step = int(r[si])
                    d = {h: r[i] for i, h in enumerate(head)}
                    d["_t"] = (r[ti] / 1e6) if ti is not None else None
                    rows[step] = d
        if not rows:
            offset += float(part.ns or 0.0)
            continue
        dt_ns = (part.stages[-1].timestep_fs if part.stages else 1.0) / 1e6
        for step in sorted(rows):
            d = rows[step]
            t = offset + (d["_t"] if d["_t"] is not None else step * dt_ns)
            for col in PLOT_COLUMNS:
                if col in d and math.isfinite(d[col]):
                    xs, ys = out.setdefault(col, ([], []))
                    xs.append(t)
                    ys.append(d[col])
        offset += float(part.ns or 0.0) or max(
            (rows[s]["_t"] if rows[s]["_t"] is not None else s * dt_ns) for s in rows)
    return out


def status_line(st: Mapping) -> str:
    """One line for a run (``md.supervisor.read_status``): its state, ns, speed and ETA."""
    if st.get("state") == "unknown":
        return str(st.get("error") or "unknown")
    p = st.get("progress") or {}
    done, total = float(st.get("ns_done") or 0.0), float(st.get("ns_total") or 0.0)
    out = f"{st.get('state')}: {done:.3g} / {total:.3g} ns"
    if p.get("part"):
        out += f" · {p.get('part')} ({p.get('stage')})"
    if p.get("ns_per_day"):
        out += f" · {float(p['ns_per_day']):.3g} ns/day"
    if p.get("eta_text"):
        out += f" · ETA {p['eta_text']}"
    if st.get("stale"):
        out += " · no supervisor runs it (Resume continues it)"
    return out


def sigma_line(result: Mapping) -> str:
    """σ ± error and the bulk density from ``md.surface_tension.analyze``'s result, in one line."""
    s = result.get("sigma") or {}
    mean, sem = s.get("mean_mN_m"), s.get("sem_mN_m")
    if mean is None:
        return "no σ yet"
    text = f"σ = {mean:.2f}" + (f" ± {sem:.2f}" if sem is not None and math.isfinite(sem) else "") + " mN/m"
    if result.get("sigma_estimator"):
        text += f" ({result['sigma_estimator']})"
    bulk = result.get("bulk") if isinstance(result.get("bulk"), Mapping) else {}
    rho = bulk.get("density_g_cm3")
    if rho:
        text += f"; bulk density {rho:.4f} g/cm³"
    return text


def has_sigma_outputs(folder: str | Path) -> bool:
    """Whether the folder has what ``md surface-tension`` reads (the slab's box and a pressure tensor or the
    OpenMM engine's σ samples)."""
    f = Path(folder)
    return (f / "slab_box.txt").is_file() and any((f / n).is_file() for n in ("pressure_tensor.txt", "sigma_kb.txt"))


def analyze_sigma(folder: str | Path) -> dict:
    """``md surface-tension`` on the folder (its defaults: the on-the-fly σ, no rerun, the settings' error bar) and its
    report written: surface_tension.json / .md. Slow on a long run: a worker thread."""
    from . import surface_tension as ST

    result = ST.analyze(folder, error=ST.error_setting())
    ST.write_report(folder, result)
    return result


def is_bulk_folder(folder: str | Path) -> bool:
    """Whether the folder is a bulk liquid's (``md.bulk``)."""
    from . import sim

    return (sim.read_json(Path(folder) / "liquid_setup.json") or {}).get("kind") == "bulk-liquid"


def has_bulk_outputs(folder: str | Path) -> bool:
    """Whether ``md bulk-properties`` has something to read in the folder."""
    return is_bulk_folder(folder) and (Path(folder) / "bulk_density.txt").is_file()


def folder_kind(folder: str | Path) -> str:
    """What a liquid folder is (``KINDS``): "liquid-slab", "bulk-liquid", "liquid-transport" or "water-slab"; "" for
    another one."""
    from . import sim

    meta = sim.read_json(Path(folder) / "liquid_setup.json")
    return str(meta.get("kind") or "liquid-slab") if meta else ""


def has_transport_outputs(folder: str | Path) -> bool:
    """Whether the flow part has samples yet (``md.transport_analysis``)."""
    f = Path(folder)
    return (f / "flow_box.json").is_file() and (f / "flow.txt").is_file()


def analyze_transport(folder: str | Path) -> dict:
    """``md transport-properties`` on the folder and its report written: transport_properties.json / .md."""
    from . import transport_analysis as A

    result = A.analyze(folder)
    A.write_report(folder, result)
    return result


def transport_line(result: Mapping) -> str:
    """The viscosity and the self-diffusion coefficient in one line."""
    from .bulk_analysis import _pm

    e, d = result.get("viscosity") or {}, result.get("diffusion")
    out = f"viscosity {_pm(e.get('eta_mPa_s'), e.get('eta_se'), 3)} mPa·s"
    if d:
        out += f"; self-diffusion {_pm(d['D_1e9_m2_s'], d['D_se'], 3)} x 10⁻⁹ m²/s"
    return out


def has_water_outputs(folder: str | Path) -> bool:
    """Whether a water slab has surface-tension samples yet (``md.water_slab_analysis``)."""
    return (Path(folder) / "test_area.txt").is_file()


def analyze_water(folder: str | Path) -> dict:
    """``md water-slab-properties`` on the folder and its report written: water_slab.json / .md. A clean slab of the same water
    beside it, in the same folder of runs, gives the surface pressure too."""
    from . import sim
    from . import water_slab_analysis as A

    folder = Path(folder)
    result = A.analyze(folder)
    if result["per_side"]:
        for other in sorted(folder.parent.iterdir()) if folder.parent.is_dir() else []:
            if other == folder or folder_kind(other) != "water-slab":
                continue
            if (sim.read_json(other / "liquid_setup.json") or {}).get("per_side"):
                continue                                                   # another film
            with contextlib.suppress(A.WaterSlabAnalysisError, OSError, ValueError, KeyError):
                A.add_pressure([A.analyze(other), result])
                if "pressure_mN_m" in result:
                    break
    A.write_report(folder, result)
    return result


def water_line(result: Mapping) -> str:
    """The surface tension and, with a clean slab, the surface pressure in one line."""
    from .bulk_analysis import _pm

    out = f"{'interfacial tension' if result.get('oil') else 'σ'} {_pm(result.get('sigma_mN_m'), result.get('sigma_se'), 2)} mN/m"
    if result.get("oil"):
        out += f" between water and {result['oil']['name']}"
    if result.get("pressure_mN_m") is not None:
        out += f"; surface pressure {_pm(result['pressure_mN_m'], result.get('pressure_se'), 2)} mN/m"
    f = (result.get("structure") or {}).get("film")
    if f and f.get("area_per_molecule_A2"):
        out += f" at {f['area_per_molecule_A2']:.1f} Å² per molecule"
    return out


def has_solvation_samples(folder: str | Path) -> bool:
    """Whether the windows have samples yet (``md.solvation_analysis``)."""
    return (Path(folder) / "solvation.txt").is_file()


def analyze_solvation(folder: str | Path) -> dict:
    """``md solvation-energy`` on the folder and its report written: solvation_energy.json / .md."""
    from . import solvation_analysis as A

    result = A.analyze(folder)
    A.write_report(folder, result)
    return result.to_dict()


def solvation_line(result: Mapping) -> str:
    from . import solvation_analysis as A

    r = A.Result(**result)
    return A.headline(r) + ("" if r.done == r.total else f"; only {r.done} of {r.total} windows yet")


def has_surface_samples(folder: str | Path) -> bool:
    """Whether at least half of the windows have samples (``md.water_surface_analysis`` needs every height once)."""
    from . import sim

    path = Path(folder) / "surface.txt"
    if not path.is_file():
        return False
    stages = (sim.read_json(Path(folder) / "liquid_setup.json").get("windows") or {}).get("stages") or [{}]
    with open(path, "rb") as fh:
        fh.seek(max(0, path.stat().st_size - 200))
        last = fh.read().decode("ascii", "replace").split("\n")[-2:]
    window = next((int(t[1]) for t in (x.split() for x in reversed(last)) if len(t) >= 4 and t[1].isdigit()), -1)
    return 2 * window >= len(stages)


def analyze_crossing(folder: str | Path) -> dict:
    """``md surface-energy`` on the folder and its report written: surface_energy.json / .md."""
    from . import water_surface_analysis as A

    result = A.analyze(folder)
    A.write_report(folder, result)
    return result.to_dict()


def crossing_line(result: Mapping) -> str:
    from . import water_surface_analysis as A

    r = A.Result(**result)
    return A.headline(r) + ("" if r.done == r.total else f"; only {r.done} of {r.total} windows yet")


def is_liquid_folder(folder: str | Path) -> bool:
    """Whether the folder is a liquid slab's or a bulk liquid's (what ``md.write_up`` describes)."""
    return (Path(folder) / "liquid_setup.json").is_file() and (Path(folder) / "run.json").is_file()


def analyze_bulk(folder: str | Path) -> dict:
    """``md bulk-properties`` on the folder and its report written: bulk_properties.json / .md."""
    from . import bulk_analysis as A

    result = A.analyze(folder)
    A.write_report(folder, result)
    return result


def bulk_line(result: Mapping) -> str:
    """The density, ΔHvap and the solubility parameter from ``md.bulk_analysis.analyze``'s result, in one line."""
    from .bulk_analysis import _pm

    out = f"density {_pm(result.get('density_g_cm3'), result.get('density_se'), 4)} g/cm³"
    if result.get("dHvap_kJ_mol") is not None:
        out += f"; ΔHvap {_pm(result['dHvap_kJ_mol'], result.get('dHvap_se'), 2)} kJ/mol"
    if result.get("solubility_parameter_MPa05") is not None:
        out += f"; δ {_pm(result['solubility_parameter_MPa05'], result.get('solubility_parameter_se'), 1)} MPa^0.5"
    return out


__all__ = ["bulk_config", "bulk_stage_rows", "is_bulk_folder", "has_bulk_outputs", "analyze_bulk", "bulk_line", "KINDS", "FF_LABELS", "LONG_RANGE_LABELS", "ENGINE_LABELS", "PLOT_COLUMNS", "SlabChoices", "Typed",
           "Review", "type_choices", "apply_long_range", "resolve_engine", "base_config", "build_config", "review",
           "stage_rows", "estimate_lines", "write", "folder_name", "default_folder", "fix_for", "find_runs",
           "attachable", "thermo_series", "status_line", "sigma_line", "has_sigma_outputs", "analyze_sigma"]


@dataclass(frozen=True)
class Analysis:
    """How a kind of run is analysed in the panel's Runs step."""

    button: str
    file: str                               # the report's name without its suffix
    analyze: object
    line: object
    has_outputs: object
    tip: str


#: folder_kind -> its analysis
ANALYSES = {
    "liquid-slab": Analysis("Surface tension", "surface_tension", analyze_sigma, sigma_line, has_sigma_outputs,
                            "σ ± error from what the slab part has written so far, its density and the checks (quantabench-cli "
                            "md surface-tension; writes surface_tension.json and .md in the folder)"),
    "bulk-liquid": Analysis("Bulk properties", "bulk_properties", analyze_bulk, bulk_line, has_bulk_outputs,
                            "The density, the heat of vaporization, the solubility parameter, the thermal expansion and the "
                            "compressibility (quantabench-cli md bulk-properties; writes bulk_properties.json and .md in the "
                            "folder)"),
    "liquid-transport": Analysis("Viscosity", "transport_properties", analyze_transport, transport_line,
                                 has_transport_outputs,
                                 "The viscosity and the self-diffusion coefficient from what the flow part has written so far "
                                 "(quantabench-cli md transport-properties; writes transport_properties.json and .md in the "
                                 "folder)"),
    "water-slab": Analysis("Film on water", "water_slab", analyze_water, water_line, has_water_outputs,
                           "The surface tension, the area per molecule and how the molecules stand; with a clean slab of the "
                           "same water beside this folder, the surface pressure (quantabench-cli md water-slab-properties; "
                           "writes water_slab.json and .md in the folder)"),
    "solvation": Analysis("Solvation energy", "solvation_energy", analyze_solvation, solvation_line, has_solvation_samples,
                          "The free energy of solvation, and from it log Kaw in water or the vapour pressure in its own liquid, once all windows "
                          "have samples (quantabench-cli md solvation-energy; writes solvation_energy.json and .md in the folder)"),
    "water-surface": Analysis("Surface energy", "surface_energy", analyze_crossing, crossing_line, has_surface_samples,
                              "The free energy at every depth and K_ia, for a neutral molecule log Kaw as well, once half of the windows have "
                              "samples (quantabench-cli md surface-energy; writes surface_energy.json and .md in the folder)"),
}
