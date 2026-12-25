"""Setup templates: default geometries and common MD setups (SIM-2; design: docs/SIMULATE_DESIGN.md §15.1).

Brandon (2026-11-23): "For the MD, I would like to eventually have some default geometries and common set ups." A
template is a named starting point for the Simulate panel and ``quantabench-cli md setup``: a system kind (the
geometry), a protocol, and values for the panel's choices (``md.simulate.SlabChoices``), with help text that says what
the setup is, what it measures, where its values come from and what each trade-off costs. A template only fills in
choices: every value stays editable, and the folder it writes is an ordinary ``md liquid-slab`` folder (``run.json``,
the inputs with the STOP lines, README.txt with every parameter and its source), checked by the pre-flight checks
(SIM-3) like any other. No template changes a default of the CLI or the engines.

``TEMPLATES`` lists them in the panel's order; ``status`` "ready" ones write a folder (or, for the rigid pull, open the
Surface builder), "planned" ones are listed with what they will do and are not selectable yet. ``applies`` says
whether a template suits a molecule (the 2 fs one is for molecules without hydrogen), ``apply`` puts a template's
values into a set of choices.

Numbers in the help texts come from the runs they cite (the setup-effects table of 2026-12-05 and the 2 fs
comparison of 2026-12-02 to 05 in Brandon's output folder; the pilots in docs/SIMULATE_DESIGN.md).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field, replace

from .simulate import SlabChoices

STATUSES = ("ready", "planned")

#: the box-size trade-off, shared by the liquid-slab templates' help (the production box is not decided)
BOX_SIZE_HELP = (
    "Box size (the lateral edge): the one setup change that moved σ in the C8F18 controls of 2026-11-29 to 12-05. "
    "The 40 Å box (1x area) read 16.15 ± 0.28 mN/m over 7 replicas; a fit of σ = a + b/area over the 1x to 4x runs "
    "puts an infinite box at 15.07 ± 0.33, so the 40 Å box reads about 1 mN/m high (+11.6 % against ThermoML's "
    "14.47, the infinite box +4.2 %). Larger boxes remove that bias but cost about 2.1x, 3.4x and 4.8x the GPU hours "
    "per run at 2x, 3x and 4x the area (lateral edges of about 56.6, 69.3 and 80 Å), and per GPU-day they were no "
    "more precise than 1x replicas (the error from 24 GPU-hours: 1x 0.36, 2x 0.33, 3x 0.24 from one run, 4x 0.47 "
    "mN/m). Two ways to use that: 40 Å runs with replicas and a correction measured on a few reference liquids, or a "
    "larger box. Which one production uses is not decided yet, so the templates keep the 40 Å box the recipe was "
    "validated with; set another lateral edge in the System step (Custom lateral edge).")

#: what the 2 fs comparison found (for the 2 fs template's help)
TIMESTEP_HELP = (
    "Time step 2 fs, for molecules without hydrogen only: the fastest free bond then is C-F (period 30.8 fs, 15.4 "
    "steps at 2 fs), and the pre-flight check asks for at least 10 steps per period of the fastest bond (a C-H bond at "
    "2 fs gets about 5.7 and is refused). In the comparison of 2026-12-02 to 12-05, σ at 2 fs agreed with 1 fs within "
    "the errors (C8F18 −0.12 ± 0.44, C6F14 +0.32 ± 0.60 mN/m), and a run was 1.19x faster on the workstation (its σ "
    "samples in double precision and the test area cost the same per ns at either time step) and 1.62x faster on the "
    "MacBook. Every interval counted in steps is halved, so samples, frames and profile "
    "blocks fall at the same fs as at 1 fs. The default time step stays 1 fs; this template is an option. On OpenMM "
    "its slab runs with multiple time stepping by default (the nonbonded forces every 4 fs, the rest every 2 fs; "
    "md setup --mts off or Simulate's Multiple time stepping row turns it off).")

#: the validated recipe in words
VALIDATED_HELP = (
    "The liquid-slab recipe the surface-tension runs since 2026-11-28 used: OPLS-AA/PF (--ff oplsaa-pf), OpenMM with "
    "LJ-PME (full long-range dispersion on the GPU) and a 12 Å cutoff, a lattice start with random orientations, 50 Å "
    "of vacuum on each side, 1 ns of bulk NPT, then 2 ns to settle and 10 ns of production for σ. On a GPU with "
    "double precision (FP64) the σ samples are evaluated in double precision and a test-area σ is sampled every 200 "
    "fs. On a GPU without FP64 (Apple) the samples are single precision: run md surface-tension's frame check (the "
    "double-precision rerun of the saved frames), since one MacBook run read 0.50 ± 0.09 mN/m low in single precision. "
    "The setup changes tried on C8F18 (an 8-conformer Boltzmann start, melt-and-cool, random against aligned "
    "orientations) did not change σ and cost 8-15 % more per run, so the recipe has no anneal. Since 2026-12-24 a "
    "molecule with a backbone torsion starts from up to 8 conformers (--conformers auto), because a torsion that "
    "cannot cross its barrier keeps the conformer it started in; a rigid molecule still starts from one.")


@dataclass(frozen=True)
class SetupTemplate:
    """One template (module docstring)."""

    key: str
    title: str
    kind: str                               # "liquid-slab" | "surface" | "bulk" | "solvation" | "polymer" | "interface"
    summary: str                            # one line: the geometry and what it measures
    measures: str                           # what the run gives
    help: str                               # what it is, where its values come from, the trade-offs
    values: Mapping = field(default_factory=dict)      # SlabChoices fields it sets
    status: str = "ready"
    hydrogen_free: bool = False             # only for molecules without hydrogen (the 2 fs time step)

    @property
    def ready(self) -> bool:
        return self.status == "ready"

    def to_dict(self) -> dict:
        return {"key": self.key, "title": self.title, "kind": self.kind, "summary": self.summary,
                "measures": self.measures, "help": self.help, "values": dict(self.values), "status": self.status,
                "hydrogen_free": self.hydrogen_free}


_VALIDATED = {"ff": "oplsaa-pf", "engine": "openmm", "long_range": "ewald", "cutoff": 12.0, "packing": "lattice",
              "orientation": "random", "size": "pilot", "lateral": None, "vacuum": 50.0, "bulk_ns": 1.0,
              "settle_ns": 2.0, "production_ns": 10.0, "timestep": 1.0, "purpose": "screen"}
_SLAB_MEASURES = ("σ by Kirkwood-Buff ± block error (and the test-area σ on OpenMM where the GPU has FP64), the bulk "
                  "and plateau densities, the density profile and its interface width")

TEMPLATES: tuple[SetupTemplate, ...] = (
    SetupTemplate(
        "liquid-slab", "Liquid slab (surface tension)", "liquid-slab",
        "One liquid between two vacuum gaps; the long range and engine recommended for this computer",
        _SLAB_MEASURES,
        "md liquid-slab's own defaults: the long-range settings come from the recommendation for the setup and this "
        "computer (md.long_range: OpenMM's LJ-PME where OpenMM has a GPU with FP64, 16 Å + tail on a LAMMPS GPU, full "
        "long-range dispersion on the CPU) and the engine from Settings > Engines > MD engine. " + BOX_SIZE_HELP,
        {"ff": "", "engine": "", "long_range": "auto", "cutoff": None, "timestep": 1.0}),
    SetupTemplate(
        "liquid-slab-validated", "Liquid slab, the validated σ recipe (OPLS-AA/PF, OpenMM LJ-PME)", "liquid-slab",
        "The perfluoroalkane runs' recipe: OPLS-AA/PF, OpenMM LJ-PME 12 Å, lattice start, 1 + 2 + 10 ns",
        _SLAB_MEASURES, VALIDATED_HELP + " " + BOX_SIZE_HELP, dict(_VALIDATED)),
    SetupTemplate(
        "liquid-slab-2fs", "Liquid slab, the validated recipe at 2 fs (molecules without hydrogen)", "liquid-slab",
        "As the validated recipe, with a 2 fs time step: for molecules without hydrogen only",
        _SLAB_MEASURES, TIMESTEP_HELP + " " + VALIDATED_HELP + " " + BOX_SIZE_HELP,
        {**_VALIDATED, "timestep": 2.0}, hydrogen_free=True),
    SetupTemplate(
        "liquid-slab-reference", "Liquid slab, a LAMMPS reference value (full long-range dispersion, CPU)",
        "liquid-slab",
        "LAMMPS with converged pppm/disp on the CPU: slower, no tail approximation",
        _SLAB_MEASURES,
        "The reference protocol of the C6F14 pilots (A-fine): LAMMPS, full long-range dispersion (pppm/disp) with "
        "converged settings on the CPU, so σ takes no tail correction and the slab stays at the bulk density. It is "
        "several times slower than a GPU run (pilot A ran at 7.6 ns/day on 8 CPU threads); use it to check a GPU "
        "screen. " + BOX_SIZE_HELP,
        {"engine": "lammps", "long_range": "ewald", "cutoff": 12.0, "purpose": "reference", "gpu": "no",
         "timestep": 1.0}),
    SetupTemplate(
        "rigid-pull", "Rigid pull off graphite (Surface builder)", "surface",
        "A rigid molecule pulled off a frozen graphite slab in vacuum (steered MD)",
        "the work and the peak force of the pull (md parse)",
        "The Surface builder puts the selected molecule on graphite (3 layers by default, 3.5 Å above the "
        "surface), lets you move it in the 3D view, and writes a LAMMPS set-up: a soft start, 50 ps of NVT, "
        "then a spring of 10 kcal/mol/Å² pulled at 1e-4 Å/fs (10 m/s) over 15 Å. It runs with Run MD folder...; a "
        "pause runs the short pull again from its start. Repeated pulls for a PMF (Jarzynski) and pulls in water come "
        "later (v2)."),
    SetupTemplate(
        "bulk-liquid", "Bulk liquid: density and heat of vaporization", "bulk",
        "One liquid in a periodic cube, and the same molecule alone in the gas phase",
        "the density, ΔHvap = ⟨U⟩gas − ⟨U⟩liquid/N + RT, the cohesive energy density and the solubility parameter, the "
        "thermal expansion and the compressibility, each ± its standard error",
        "The first check of a force field on a new liquid: minutes to an hour where a slab takes hours. At least 300 "
        "molecules, in a cube that clears twice the 12 Å cutoff; NPT at 298.15 K and 1 atm, 0.5 ns to equilibrate and "
        "5 ns of production; then 64 copies of the molecule that do not see each other, Langevin, 1 ns each. OpenMM "
        "uses LJ-PME, as the slabs do, so the density is the one a slab of the same model has; LAMMPS an LJ cutoff "
        "with the homogeneous tail correction, which is sound in a uniform liquid. The report is md bulk-properties. "
        "ΔHvap leaves out the corrections for polarization, quantum vibrations and the vapour's non-ideality.",
        {"kind": "bulk-liquid", "bulk_ns": 0.5, "production_ns": 5.0, "gas": True, "gas_ns": 1.0, "molecules": None,
         "long_range": "auto", "cutoff": None, "timestep": 1.0, "engine": ""}),
    SetupTemplate(
        "liquid-transport", "Bulk liquid: viscosity and self-diffusion", "bulk",
        "One liquid in a long periodic box, kept flowing by a weak wave-shaped force",
        "the shear viscosity and the self-diffusion coefficient, each ± its standard error, and the density",
        "NPT at 298.15 K and 1 atm, 0.5 ns to equilibrate and 1 ns for the mean volume; then NVT at that volume with "
        "the acceleration A cos(2πz/Lz) along x, 0.1 ns to settle and 2 ns at each of three strengths. The amplitude of "
        "the flow gives the viscosity (Hess 2002), and the molecules' paths across the flow the self-diffusion "
        "coefficient, corrected for the size of the box. The three strengths check that the flow is weak enough: if the "
        "viscosity changes with them, the report extrapolates to none. The box is 30 x 30 x 84 Å for a 12 Å cutoff, 5,000 "
        "to 7,000 atoms, so the run costs about as much as a bulk liquid. For a liquid as viscous as water or more, take "
        "5 ns per strength. LAMMPS runs it with its MISC package (in conda-forge's build). The report is md "
        "transport-properties.",
        {"kind": "liquid-transport", "bulk_ns": 0.5, "settle_ns": 1.0, "production_ns": 2.0,
         "accelerations": "0.01, 0.015, 0.02", "molecules": None, "long_range": "auto", "cutoff": None, "timestep": 1.0,
         "engine": ""}),
    SetupTemplate(
        "water-slab", "Film on water: surface tension and surface pressure", "water",
        "A layer of water with the same number of molecules standing on each of its two surfaces, or clean water",
        "the surface tension at a chosen area per molecule, and with a clean slab of the same water the surface pressure; the "
        "profiles of water, heads, tails and ions; how many molecules left the surface, and how upright they stand",
        "For a PFAS or another surfactant at the surface of water. Rigid TIP4P/2005 water by default, because its surface tension "
        "is close to the measured one; a model with too low a surface tension opens holes in a film (Tempra 2022). Anions get "
        "Li⁺, Na⁺ or K⁺. A 40 x 40 Å surface and 50 Å of water, about 10,000 atoms, 2 ns to settle and 8 ns of production at 2 "
        "fs. The number of molecules on the surface is your choice, not a result: run several areas, and one clean slab, and "
        "md water-slab-properties makes the isotherm. A fluorocarbon chain standing upright covers about 28 Å². The surface "
        "tension comes from the test area, so a GPU with FP64 is the place to run it. OpenMM only.",
        {"kind": "water-slab", "settle_ns": 2.0, "production_ns": 8.0, "vacuum": 40.0, "thickness": 50.0, "timestep": 2.0,
         "cutoff": None, "film": True, "film_area": 60.0, "water": "tip4p2005", "cation": "Na", "size": "pilot",
         "lateral": None, "molecules": None}),
    SetupTemplate(
        "water-liquid", "Water and another liquid: interfacial tension", "water",
        "A layer of water and a layer of a liquid that does not mix with it, in one periodic box: two flat interfaces and no vapour",
        "the interfacial tension, the density of each liquid away from the interface, and the profiles across it",
        "For an oil, a perfluoroalkane or another liquid next to water. The box keeps its width and breathes along z at 1 atm, so "
        "each liquid finds its own density. 40 x 40 Å, 50 Å of water and 40 Å of the other liquid, about 13,000 atoms, 2 ns to "
        "settle and 8 ns of production at 2 fs, rigid TIP4P/2005 water. The interfacial tension comes from the test area, so a GPU "
        "with FP64 is the place to run it. A liquid with O-H or N-H groups is refused, because it mixes with water or takes much of "
        "it up. A film between the two liquids: md water-slab with --smiles and --oil. OpenMM only.",
        {"kind": "water-liquid", "settle_ns": 2.0, "production_ns": 8.0, "vacuum": 40.0, "thickness": 50.0, "timestep": 2.0,
         "cutoff": None, "water": "tip4p2005", "size": "pilot", "lateral": None, "molecules": None}),
    SetupTemplate(
        "solvation", "One molecule in a liquid: free energy of solvation", "solvation",
        "One molecule in a box of water or another liquid, switched off step by step: first its charges, then its Lennard-Jones energy",
        "the free energy of solvation with its error; in water log Kaw and Henry's constant, in the molecule's own liquid the vapour "
        "pressure, and from two runs the partition coefficient between two liquids",
        "The quantity that says whether a force field gets a molecule in water right, and a route to log Kaw that does not rest on "
        "quantum chemistry. A box 30 to 40 Å wide with about 1,000 water molecules, 14 to 25 windows of 1 ns at 2 fs: an hour or "
        "two on a GPU. TIP4P/2005 water by default; the force field's own water model (TIP4P for OPLS-AA) compares with published "
        "values. All windows are joined with MBAR, and the report shows whether they overlap and have settled. Neutral molecules "
        "only. The report is md solvation-energy. OpenMM only.",
        {"kind": "solvation", "bulk_ns": 0.5, "production_ns": 1.0, "timestep": 2.0, "cutoff": None, "water": "tip4p2005", "solvent": "",
         "size": "pilot", "lateral": None, "molecules": None, "density": None}),
    SetupTemplate(
        "water-surface", "One molecule through the surface of water: K_ia", "water",
        "One molecule held at every depth in turn, from the vapour over a layer of water down into it, and a second copy going the other way",
        "the free energy at every depth, how deep the well at the surface is, and from it K_ia, the air-water adsorption coefficient; for a "
        "neutral molecule log Kaw as well",
        "For the question how strongly a PFAS gathers at the surface of water when there is little of it: foam fractionation, bubbles, thin "
        "water films in soil. A box about 30 Å wide with 40 Å of water, some 5,000 atoms, 14 to 20 windows of 2 ns at 2 fs: a few hours "
        "on a GPU. A spring along z holds each copy; the windows are joined with MBAR. The two copies cross in opposite directions, and the "
        "report says whether they agree. An anion brings its counter-ion (Li⁺, Na⁺ or K⁺). The report, md surface-energy, sets the result "
        "beside the value estimated from the molecule's size. For a surface covered with the molecule: Film on water. OpenMM only.",
        {"kind": "water-surface", "bulk_ns": 0.3, "production_ns": 2.0, "timestep": 2.0, "cutoff": None, "water": "tip4p2005", "cation": "Na",
         "thickness": 40.0, "size": "pilot", "lateral": None, "molecules": None, "density": None}),
    SetupTemplate(
        "solvation-box", "Solvation box: a solute in water (planned)", "solvation",
        "A solute (any charge) in a box of water or another solvent, with counter-ions",
        "solute-solvent RDFs and coordination numbers, the first-shell water count, the solute's conformers",
        "12 Å of solvent around the solute; TIP3P water with Joung-Cheatham ions, counter-ions to neutralize, "
        "optional salt; minimize with the solute restrained, NVT, NPT 1 ns, 10 ns of production. The water models and "
        "ions are there (md water-slab); the box around a solute is not.", status="planned"),
    SetupTemplate(
        "polymer-melt", "Polymer melt (planned)", "polymer",
        "Chains of a repeat unit packed at a low density, compressed and annealed",
        "the density, Tg from the density on cooling, the radius of gyration, the cohesive energy density",
        "About 20 chains of 40 repeat units (at least ~5,000 atoms), annealed from well above Tg; it waits for a "
        "polymer builder and a typing route for polymers.", status="planned"),
    SetupTemplate(
        "liquid-liquid", "Interface between two liquids, neither of them water (planned)", "interface",
        "Two immiscible liquids stacked along z, periodic, no vacuum",
        "the interfacial tension (Kirkwood-Buff, two interfaces), each liquid's density profile, the interface width",
        "40 x 40 Å, 50 Å of each liquid; NPT with the barostat on z only (a fixed area); one combining rule for both "
        "liquids or explicit cross terms. Water and another liquid is ready (water-liquid).", status="planned"),
)
BY_KEY = {t.key: t for t in TEMPLATES}
DEFAULT = "liquid-slab"


def get(key: str) -> SetupTemplate:
    try:
        return BY_KEY[key]
    except KeyError:
        raise KeyError(f"setup template {key!r}: choose {', '.join(BY_KEY)}") from None


def has_hydrogen(smiles: str) -> bool | None:
    """Whether the molecule has hydrogen atoms (implicit ones counted); None when the SMILES does not parse."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return None
    return any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()) or any(a.GetTotalNumHs() for a in mol.GetAtoms())


def applies(template: SetupTemplate | str, smiles: str = "") -> tuple[bool, str]:
    """(usable, why not): a planned template is not usable yet; the 2 fs one refuses a molecule with hydrogen."""
    t = get(template) if isinstance(template, str) else template
    if not t.ready:
        return False, f"{t.title}: not built yet"
    if t.hydrogen_free and smiles:
        h = has_hydrogen(smiles)
        if h:
            return False, ("this molecule has hydrogen: a 2 fs time step leaves its X-H bonds about 5-6 steps per "
                           "period, below the pre-flight check's 10 (use the 1 fs templates)")
    return True, ""


def apply(template: SetupTemplate | str, choices: SlabChoices | None = None) -> SlabChoices:
    """The choices with the template's values (the molecule, the temperature, the seed and the references stay)."""
    t = get(template) if isinstance(template, str) else template
    if not t.ready:
        raise ValueError(f"{t.title}: not built yet")
    if t.kind not in ("liquid-slab", "bulk", "water", "solvation"):
        raise ValueError(f"{t.title}: set up with the Surface builder, not as a liquid slab")
    ch = choices or SlabChoices()
    kind = t.values.get("kind", "liquid-slab")
    if ch.kind != kind:                      # a slab's stage lengths mean nothing for a bulk liquid, and the reverse
        d = SlabChoices()
        ch = replace(ch, kind=kind, bulk_ns=d.bulk_ns, settle_ns=d.settle_ns, production_ns=d.production_ns,
                     molecules=None, thickness=None, vacuum=d.vacuum, timestep=d.timestep)
    return replace(ch, template=t.key, **dict(t.values))


def describe(template: SetupTemplate | str) -> str:
    """The template in plain text (``md templates NAME``)."""
    t = get(template) if isinstance(template, str) else template
    lines = [f"{t.title} [{t.key}] ({t.status})", f"  {t.summary}", f"  Measures: {t.measures}"]
    if t.values:
        lines.append("  Sets: " + ", ".join(f"{k}={v}" for k, v in t.values.items()))
    import textwrap

    lines += textwrap.wrap(t.help, 100, initial_indent="  ", subsequent_indent="  ")
    return "\n".join(lines)
