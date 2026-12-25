"""Which property comes from where (FIND-1): one table of the properties QuantaBench gives, each with its routes.

``PROPERTIES`` is what Tools > Find a property... (``gui.finder_dialog``), ``quantabench-cli find`` and the assistants' tool
``find_property`` read. A route says how the number is made, how good it is, how long it takes, where it lands, the command
that makes it, and the ``action`` that opens the right place in the window:

    pipeline[:freq|:qm]      the Pipeline dock, with that step ticked
    dialog:NAME              the Tools menu's Monolayer calculator, Measured properties, Partition coefficients, Bond strengths,
                             Binding energy, pKa, Surface tension isotherm, Molecule sheet
    md:KIND                  the Simulate dock, set to that kind of run (``md.simulate.KINDS``)
    dock:NAME                a dock

``MISSING`` holds what people look for and QuantaBench does not do, with what comes nearest. ``search`` ranks both. A test
runs every command through the command line's own parser and looks up every link, so the table cannot drift.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass

RECIPES = "how-do-i-calculate"                        # the User guide's chapter the sections are in
ESTIMATE, QUANTUM, MD, MEASURED = "estimate", "quantum", "md", "measured"
KINDS = {ESTIMATE: "Estimate", QUANTUM: "Quantum chemistry", MD: "Molecular dynamics", MEASURED: "Measured"}


@dataclass(frozen=True)
class Route:
    kind: str
    how: str                    # one line: what is done
    good: str                   # how good it is, or what to watch out for
    time: str
    gives: str                  # the column, file or window the number is in
    command: str                # {smiles} is the molecule
    action: str = ""
    columns: tuple[str, ...] = ()               # descriptor or summary columns (a test checks that builds write them)


@dataclass(frozen=True)
class Property:
    key: str
    name: str
    what: str
    units: str
    section: str                                # the recipe's anchor in RECIPES
    routes: tuple[Route, ...]
    words: str = ""                             # other names people type


@dataclass(frozen=True)
class Missing:
    name: str
    why: str
    words: str = ""


def _build(gives: str, good: str, *columns: str, how: str = "Comes with every build", options: str = "", action: str = "pipeline",
           kind: str = ESTIMATE, time: str = "seconds to minutes a molecule") -> Route:
    return Route(kind, how, good, time, gives, f'quantabench-cli build "{{smiles}}"{options}', action, columns)


def _measured(name: str, good: str = "Each article's value and the spread between them; not every compound has one.",
              how: str = "Journal articles (NIST ThermoML) and handbooks") -> Route:
    return Route(MEASURED, how, good, "a minute, needs the internet",
                 "Tools > Measured properties...", f'quantabench-cli measured "{{smiles}}" --property {name}', "dialog:measured")


_PKA = Route(QUANTUM, "GFN2-xTB energies with and without the proton, on a line fitted to measured values",
             "The mean error is 0.4 units for carboxylic acids, 0.8 for amines and 1.2 for alcohols; it stands beside every number.",
             "seconds", "Tools > pKa...", 'quantabench-cli pka "{smiles}"', "dialog:pka")
_QM = " --qm wb97x-d/def2-tzvp"
_BULK = Route(MD, "A bulk liquid in a box, with a gas phase beside it", "Density within 1 to 2 % where the force field was fitted, "
              "worse for fluorine beside hydrogen. Compare it with a measured value first.", "about an hour on a GPU",
              "bulk_properties.md", 'quantabench-cli md setup --template bulk-liquid --smiles "{smiles}"', "md:bulk-liquid")
_FLOW = Route(MD, "A bulk liquid kept flowing by a weak wave-shaped force", "Needs the right density: 1 % off there is about 10 % here.",
              "an hour or two on a GPU", "transport_properties.md",
              'quantabench-cli md setup --template liquid-transport --smiles "{smiles}"', "md:liquid-transport")
_SWITCH = Route(MD, "One molecule in a box of the liquid, switched off step by step (free energy simulation)", "The force field's own number, with a "
                "statistical error of 0.05 to 0.2 kcal/mol. OPLS-AA's alkanes are 0.6 to 1.1 too high in water.",
                "an hour or two on a GPU", "solvation_energy.md",
                'quantabench-cli md setup --template solvation --smiles "{smiles}"', "md:solvation")
_PARTITION = Route(QUANTUM, "GFN2-xTB conformers and the CPCM-X solvation model", "Neutral PFAS: about 0.4 log units off for log Kaw, "
                   "about a unit too low for log Kow. Other molecules: about 1. Much better from a measured relative.", "about a minute",
                   "Tools > Partition coefficients...", 'quantabench-cli partition "{smiles}"', "dialog:partition")
_FREQ = Route(QUANTUM, "Frequencies of the best conformer", "Needs a real minimum (no imaginary frequency). Compare only numbers from "
              "one method.", "minutes with GFN2-xTB, hours with DFT", "vib_* columns, the Spectra dock",
              'quantabench-cli freq "{smiles}" --method gfn2-xtb', "pipeline:freq")

PROPERTIES: tuple[Property, ...] = (
    Property("sheet", "Everything about one molecule", "Its pKa, partition coefficients, liquid properties and bond strengths on one page, computed "
             "beside measured.", "", "one-page-about-a-molecule",
             (Route(QUANTUM, "The recipes for a molecule one after another, and the measured values beside them", "As good as each recipe, which the "
                    "page names. A part that cannot run here is left out and named too.", "one or two minutes, with bond strengths longer",
                    "a page to read, print or save (.html, .pdf, .md)", 'quantabench-cli sheet "{smiles}" --out sheet.html', "dialog:sheet"),),
             "fact sheet data sheet report summary overview profile all properties one page print pdf"),
    Property("structure", "3D structure and conformers", "The shapes a molecule takes, with their energies and weights.", "",
             "structure-and-conformers",
             (_build("<id>.xyz, <id>_conformers.sdf", "Energies below 0.5 kcal/mol are within the error. Add CREST for a flexible "
                     "molecule.", "n_conformers", "best_energy_eV", kind=QUANTUM, how="Conformer search, then GFN2-xTB or AIMNet2"),),
             "geometry conformer coordinates xyz sdf boltzmann crest rotamer shape optimize"),
    Property("charge", "Charge at a pH", "Which form of an acid or a base is there at a pH.", "e", "charge-at-a-ph",
             (_build("charge and smiles in summary.csv", "Rules by group: check a molecule whose pKa is near the pH.", "charge",
                     "smiles", options=" --ph 7.4", how="Rules by functional group", time="instant"),),
             "protonation ionization deprotonate acid base ion state"),
    Property("dipole", "Dipole moment", "How unevenly the charge sits.", "D", "electronic-properties",
             (_build("dipole_debye_boltz", "Take the average over the conformers: they can differ a lot.", "dipole_debye_boltz",
                     "dipole_debye_best", kind=QUANTUM, how="From the refinement of every build"),
              _build("qm_dipole_debye", "The one to publish.", options=_QM, action="pipeline:qm", kind=QUANTUM,
                     how="DFT (Psi4) on the lowest conformer", time="minutes to hours")),
             "polarity moment debye"),
    Property("gap", "HOMO, LUMO and gap", "The frontier orbitals' energies.", "eV", "electronic-properties",
             (_build("qm_homo_ev, qm_lumo_ev, qm_gap_ev", "Never compare gaps from two methods.", options=_QM, action="pipeline:qm",
                     kind=QUANTUM, how="DFT (Psi4) on the lowest conformer", time="minutes to hours"),
              _build("gfn2_gap_ev", "For trends within one kind of molecule only.", kind=QUANTUM, how="From an xTB refinement")),
             "orbital energy band gap frontier electron affinity ionization energy hardness electronegativity"),
    Property("polarizability", "Polarizability", "How easily the electrons shift in a field.", "Å³", "electronic-properties",
             (_build("qm_polarizability_iso_A3", "Needs diffuse functions to be good.", options=_QM + " --qm-polarizability",
                     action="pipeline:qm", kind=QUANTUM, how="DFT (Psi4)", time="minutes to hours"),
              _build("polarizability_bosque_A3", "A sum over atoms: a few percent for ordinary molecules.", "polarizability_bosque_A3")),
             "refractivity"),
    Property("volume", "Molecular volume and surface area", "The van der Waals volume and area, and the area a solvent can touch.",
             "Å³, Å²", "size-shape-and-monolayers",
             (_build("vdw_volume_A3_boltz, vdw_area_A2_boltz, sasa_A2_boltz", "Depends on the radii set: keep one through a study.",
                     "vdw_volume_A3_boltz", "vdw_area_A2_boltz", "sasa_A2_boltz"),),
             "size sasa cpk solvent accessible radius gyration shape"),
    Property("projected-area", "Area per molecule in a monolayer", "The shadow of a molecule standing up or lying down, and the "
             "densest layer it could make.", "Å², µmol/m²", "size-shape-and-monolayers",
             (Route(ESTIMATE, "Projected areas of the conformers", "The densest packing there could be: a real layer holds less.",
                    "seconds", "Tools > Monolayer calculator...", 'quantabench-cli monolayer "{smiles}"', "dialog:monolayer"),),
             "monolayer footprint packing surface excess gamma max cross section coverage langmuir"),
    Property("binding", "Binding to a functional group", "How strongly a molecule holds on to a sorbent's group (quaternary ammonium, amine, "
             "amide, ...) or to another molecule, in water, another solvent or the gas phase.", "kcal/mol, log K",
             "binding-to-a-functional-group",
             (Route(QUANTUM, "Sixty start poses, GFN2-xTB geometries and frequencies, better energies, a solvation model",
                    "A first guess at the order of groups or molecules: differences below 2 kcal/mol are none, the absolute numbers are several kcal/mol "
                    "uncertain.", "minutes a pair",
                    "Tools > Binding energy...", 'quantabench-cli binding "{smiles}" --groups', "dialog:binding"),),
             "host guest complex dimer interaction energy association constant affinity sorbent resin ion exchange amine ammonium cyclodextrin "
             "counterpoise noncovalent hydrogen bond ion pair"),
    Property("capacity", "Capacity of a sorbent (upper bound)", "The most of a molecule that one layer on a surface can hold.",
             "mg/g", "on-a-surface",
             (Route(ESTIMATE, "A close-packed layer on the surface's area", "An upper bound: real capacity depends on what binds.",
                    "seconds", "Tools > Monolayer calculator...", 'quantabench-cli monolayer "{smiles}" --surface-m2 1000',
                    "dialog:monolayer"),),
             "adsorption loading bet carbon q max sorbent adsorbent"),
    Property("ir", "Infrared spectrum", "The vibrations and how strongly each absorbs.", "cm⁻¹, km/mol",
             "infrared-spectrum-and-thermochemistry", (_FREQ,), "ir ftir vibration frequency wavenumber normal mode"),
    Property("gibbs", "Free energy, enthalpy and entropy", "Thermochemistry of the gas at 298.15 K and 1 atm.", "kcal/mol, cal/mol/K",
             "infrared-spectrum-and-thermochemistry", (_FREQ,), "gibbs thermochemistry zero point zpe reaction energy heat of reaction"),
    Property("bond-strength", "Bond strengths (dissociation enthalpies)", "How much energy it takes to break each bond, and so which one "
             "breaks first.", "kcal/mol", "bond-strengths",
             (Route(QUANTUM, "The molecule and both fragments of every bond, with DFT (Psi4)", "Within about 1 kcal/mol for small molecules, about 2 for long perfluorinated "
                    "chains.",
                    "minutes to hours, by size", "Tools > Bond strengths...", 'quantabench-cli bond-strengths "{smiles}"', "dialog:bonds"),
              Route(QUANTUM, "The same with g-xTB", "Right about the order of most bonds; several kcal/mol too high where a CF3 "
                    "group comes off.",
                    "about a minute", "Tools > Bond strengths...", 'quantabench-cli bond-strengths "{smiles}" --level gxtb',
                    "dialog:bonds")),
             "bde bond dissociation energy homolysis radical c-f bond degradation defluorination thermal stability weakest bond"),
    Property("esp", "Electrostatic potential", "Where a molecule attracts positive or negative charge.", "kcal/mol/e",
             "electrostatic-potential",
             (_build("the Surfaces dock, qm_surf_*", "On the electron density's surface.", options=" --qm wb97x-d/def2-svp --cubes",
                     action="pipeline:qm", kind=QUANTUM, how="DFT (Psi4) with cube files", time="minutes to hours"),
              Route(ESTIMATE, "Atomic charges on a van der Waals surface", "A sketch.", "instant", "the Surfaces dock",
                    'quantabench-cli build "{smiles}"', "dock:surfaces")),
             "esp mep sigma hole surface potential charge distribution"),
    Property("kaw", "Air/water partitioning (log Kaw)", "Henry's constant: how readily a molecule leaves water for air.", "log units",
             "between-air-water-and-octanol", (_measured("log_kaw", "Every value with its source and how it was made. Values for one PFAS can lie two powers of ten apart.",
                                                       "Sander's compilation of Henry's law constants (10,173 species)"), _PARTITION, _SWITCH), "henry volatility air water henrys law kaw"),
    Property("kow", "Octanol/water partitioning (log Kow)", "log P: how a molecule splits between octanol and water; with "
             "a pKa also at a pH (log D).", "log units", "between-air-water-and-octanol",
             (_measured("log_kow", "Many common compounds, few PFAS: surfactants foam and gather between the two liquids.", "PubChem's records, "
                        "gathered from HSDB, Sangster's collection and others"),
              _PARTITION, _build("logp_crippen", "Unreliable for PFAS.", "logp_crippen", how="A sum over groups (Crippen)",
                                 time="instant")),
             "logp log p logd hydrophobicity lipophilicity octanol kow bioaccumulation"),
    Property("koa", "Octanol/air partitioning (log Koa)", "How a molecule splits between octanol and air.", "log units",
             "between-air-water-and-octanol", (_PARTITION,), "koa octanol air"),
    Property("water-solubility", "Solubility in water", "How much of a compound dissolves in water.", "mg/L", "measured-values",
             (_measured("water_solubility", "One or two values for a common compound. A PFAS acid's depends on pH, salt and foam.",
                        "PubChem's records, gathered from HSDB and others"),), "solubility aqueous dissolves saturation concentration"),
    Property("pka", "pKa of an acid", "The pH at which half of an acid has given up its proton.", "", "how-acidic-how-basic",
             (_measured("pka", "IUPAC graded every value. Few PFAS, and their published values span several units: look at each source.",
                        "IUPAC's critically compiled tables (24,000 values for 10,600 compounds), then PubChem's records"), _PKA),
             "acid dissociation constant ionization acidity ka"),
    Property("base-strength", "Strength of a base (pKa of its conjugate acid)", "The pH at which half of an amine carries its proton: whether a "
             "sorbent's amine is charged.", "", "how-acidic-how-basic",
             (_measured("pkah", "IUPAC graded every value.", "IUPAC's critically compiled tables (24,000 values for 10,600 compounds)"), _PKA),
             "amine basicity pkb pkah conjugate acid protonation ammonium base"),
    Property("solvation", "Solvation free energy", "The free energy of moving a molecule from the gas into a solvent.", "kcal/mol",
             "between-air-water-and-octanol",
             (_PARTITION,
              _SWITCH, _build("dG_solv_kcal in paired.csv", "Makes perfluoroalkyl chains far too soluble.", options=" --phases gas,water",
                     kind=QUANTUM, how="ALPB, with the conformers optimized in both phases")),
             "hydration free energy solubility water dg solv"),
    Property("density", "Liquid density", "Of the pure liquid at a temperature.", "g/cm³", "density-and-heat-of-vaporization",
             (_measured("density"), _BULK,
              _build("density_* columns", "A guess from the molecule's volume: off by 5 % and more.", time="instant")),
             "specific gravity mass per volume rho"),
    Property("dhvap", "Heat of vaporization", "The energy to take a molecule out of its liquid.", "kJ/mol",
             "density-and-heat-of-vaporization", (_measured("heat_of_vaporization"), _BULK),
             "enthalpy of vaporization dhvap latent heat evaporation cohesive energy"),
    Property("solubility-parameter", "Solubility parameter", "Hildebrand's: what mixes with what.", "MPa^0.5",
             "density-and-heat-of-vaporization", (_BULK,), "hildebrand hansen miscibility cohesive energy density polymer solvent"),
    Property("expansion", "Thermal expansion and compressibility", "How the volume answers to temperature and pressure.", "1/K, 1/GPa",
             "density-and-heat-of-vaporization", (_measured("thermal_expansion"), _BULK),
             "bulk modulus isothermal compressibility expansivity"),
    Property("viscosity", "Viscosity", "How hard the liquid is to make flow.", "mPa·s", "viscosity-and-self-diffusion",
             (_measured("viscosity"), _FLOW), "rheology flow shear fluidity thickness"),
    Property("diffusion", "Self-diffusion coefficient", "How fast the molecules wander in their own liquid.", "10⁻⁹ m²/s",
             "viscosity-and-self-diffusion", (_measured("self_diffusion"), _FLOW), "diffusivity mobility transport"),
    Property("surface-tension", "Surface tension of a liquid", "The pure liquid against its own vapour.", "mN/m", "surface-tension",
             (_measured("surface_tension"),
              Route(MD, "A slab of the liquid with vacuum on both sides", "As good as the force field: test it on the bulk liquid "
                    "first.", "5 to 8 hours on a GPU", "surface_tension.md",
                    'quantabench-cli md setup --template liquid-slab-validated --smiles "{smiles}"', "md:liquid-slab"),
              _build("parachor_sugden, with a density", "Rough: σ goes with the density to the fourth power.", "parachor_sugden",
                     how="Sugden's parachor", time="instant")),
             "sigma gamma interfacial surface energy wetting parachor"),
    Property("liquid-structure", "Structure of a liquid and its surface", "The neighbours of a molecule, how much of the chains is bent, and "
             "which groups the surface shows.", "Å, %", "how-a-liquid-is-built",
             (Route(MD, "The frames of a surface-tension slab", "As good as the force field: OPLS-AA's chains are straighter than real ones.",
                    "a minute after the slab's night on a GPU", "liquid_structure.md",
                    'quantabench-cli md setup --template liquid-slab-validated --smiles "{smiles}"', "md:liquid-slab"),),
             "rdf radial distribution function gauche trans conformers neighbours coordination surface composition orientation order"),
    Property("surface-pressure", "Surface pressure of a film on water", "How much a PFAS or another surfactant lowers the surface "
             "tension of water at a given area per molecule, and how it stands there.", "mN/m", "a-film-on-water",
             (Route(MD, "The molecule on both surfaces of a layer of water, and clean water beside it", "You choose the coverage; the run "
                    "does not say which concentration makes it.", "a few hours each on a GPU", "water_slab.md",
                    'quantabench-cli md water-slab --smiles "{smiles}" --area 60 --out film', "md:water-slab"),),
             "surfactant monolayer isotherm langmuir film air water interface surface activity pfas foam tilt"),
    Property("surface-activity", "Adsorption to the surface of water (K_ia)", "How strongly a PFAS or another surfactant gathers at the surface of "
             "water, and from which concentration on it lowers the surface tension.", "log K_ia (cm), mg/L", "how-strongly-it-gathers-at-the-surface-of-water",
             (Route(ESTIMATE, "The molar volume and the charge, on a line fitted to 39 measured surfactants", "0.4 log units off on average: a factor of 2.5.",
                    "no time", "Tools > Surface tension isotherm..., Estimate", 'quantabench-cli surface-activity "{smiles}"', "dialog:isotherm"),
              Route(MD, "One molecule held at every depth in turn, from the vapour down into the water", "The force field's own number, with its statistical "
                    "error in the report. In a published study with OPLS-AA, ten molecules came within 0.5 log units on average.", "a few hours on a GPU",
                    "surface_energy.md", 'quantabench-cli md setup --template water-surface --smiles "{smiles}"', "md:water-surface")),
             "kia kaw interfacial adsorption coefficient air-water interface foam fractionation surfactant critical reference concentration szyszkowski"),
    Property("surface-excess", "Surface excess and critical micelle concentration", "From your own surface tensions at several "
             "concentrations: how much of a surfactant is at the surface of water, the area each molecule has there, and the CMC.",
             "µmol/m², Å², mol/L", "surface-tension-against-concentration",
             (Route(ESTIMATE, "Langmuir's, Volmer's or Frumkin's equation fitted to the measured points", "The surface tension and the CMC are "
                    "as good as the points; the area is a slope, and less sure than the curve looks.", "seconds", "Tools > Surface tension isotherm...",
                    "quantabench-cli isotherm measured.csv", "dialog:isotherm"),),
             "cmc micelle concentration isotherm szyszkowski frumkin langmuir gibbs adsorption area per molecule surfactant gamma max tensiometry"),
    Property("interfacial-tension", "Interfacial tension against water", "An oil or a perfluorinated liquid next to water.", "mN/m",
             "water-and-another-liquid",
             (_measured("interfacial_tension_water"),
              Route(MD, "A layer of water and a layer of the liquid in one box, at 1 atm", "As good as the two force fields and the rule "
                    "that mixes them; test the liquid's own density first.", "a few hours on a GPU", "water_slab.md",
                    'quantabench-cli md water-slab --oil "{smiles}" --out interface', "md:water-liquid")),
             "ift oil water liquid-liquid interface emulsion two phases immiscible"),
    Property("adsorption", "Adhesion to graphite", "How strongly a molecule holds on: the force and work to pull it off.", "pN, kcal/mol",
             "on-a-surface",
             (Route(MD, "A pull with a moving spring", "In vacuum, with the molecule rigid: for comparing molecules, not a binding free "
                    "energy.", "minutes", "md parse",
                    'quantabench-cli slab --molecule "{smiles}" --output on_graphite.extxyz --lammps-dir pull', "md:surface"),),
             "adsorb binding energy adhesion desorption carbon graphene interaction steered"),
    Property("vapour-pressure", "Vapour pressure", "Of the pure liquid at a temperature.", "kPa", "measured-values",
             (_measured("vapor_pressure"),
              Route(MD, "One molecule switched off in its own liquid (free energy simulation)", "The force field's own number: test its density and heat "
                    "of vaporization on the bulk liquid first.", "an hour or two on a GPU", "solvation_energy.md",
                    'quantabench-cli md solvation --smiles "{smiles}" --solvent "{smiles}" --out in-its-own-liquid', "md:solvation")),
             "vapor pressure volatility psat"),
    Property("boiling-point", "Boiling and melting points", "Of the pure compound.", "K", "measured-values",
             (_measured("boiling_point"),), "boiling melting freezing transition temperature tb tm"),
    Property("heat-capacity", "Heat capacity", "Of the liquid (measured) or of the ideal gas (from frequencies).", "J/mol/K",
             "measured-values", (_measured("heat_capacity"), _FREQ), "cp cv calorimetry"),
    Property("refractive-index", "Refractive index and permittivity", "Of the pure liquid.", "", "measured-values",
             (_measured("refractive_index"),), "optical dielectric constant relative permittivity"),
    Property("descriptors", "Descriptors for QSAR", "Some eighty columns for a whole list of molecules.", "",
             "a-table-for-many-molecules",
             (Route(QUANTUM, "A build of the list", "Read the notes column of summary.csv.", "minutes to days, by the list",
                    "descriptors.csv, the Table dock", "quantabench-cli build --file molecules.csv --run-dir run", "dock:table"),
              Route(QUANTUM, "The pKa, the partition coefficients, log K_ia or the weakest bond for every row of a table", "As good as each recipe. "
                    "An ion is computed from its neutral form.", "seconds a molecule for a pKa, about a minute for the others",
                    "Columns > Compute more columns..., a CSV file", "quantabench-cli columns run --add pka,partition --out more.csv", "dock:table"),
              Route(MEASURED, "Measured values for every molecule of a list (ThermoML, handbooks, PubChem)", "Not every compound has one: an empty cell "
                    "means that nothing was found.", "a minute a molecule the first time, needs the internet",
                    "Columns > Look up measured values..., a CSV file",
                    "quantabench-cli measured --list molecules.csv --property density --out measured.csv", "dock:table")),
             "qsar qspr machine learning features table batch list many molecules regression columns measured column computed column join"),
    Property("force-field", "A force field that fits a liquid", "Which parameter of the force field to change, and to what, so that a simulated "
             "liquid has the measured density and heat of vaporization.", "", "a-force-field-that-fits-your-liquid",
             (Route(MD, "One bulk-liquid run with saved frames, read again with other parameters", "Good for a change of a percent or two. The next run "
                    "with the new parameters is the test.", "an hour on a GPU for the run, then seconds", "the tables of md ff-gradients and md ff-reweight, "
                    "an overrides file", 'quantabench-cli md bulk-liquid --smiles "{smiles}" --engine openmm --frames-ps 5 --out liquid',
                    "md:bulk-liquid"),),
             "forcefield parameters parameter refit fit fitting reweight reweighting gradient sensitivity overrides override charges torsion lennard-jones "
             "epsilon opls oplsaa surrogate tune optimize"),
    Property("write-up", "Methods section for a paper", "The methods paragraphs, the references, a results table and a checklist, written from "
             "finished MD runs.", "", "the-methods-section-of-a-paper",
             (Route(MD, "Read from what the run folders recorded", "It writes only what the folders say: read it against what you did.", "seconds",
                    "methods.md, a results table (.csv), the references (.bib)",
                    "quantabench-cli md write-up runs --finished --out methods.md --csv table.csv --bib methods.bib", "md:liquid-slab"),),
             "methods section paragraph paper publication publish manuscript references bibtex citation cite checklist supporting information write up "
             "report text"),
)

MISSING: tuple[Missing, ...] = (
    Missing("NMR shifts", "Psi4 has none. Use ORCA or Gaussian and import the output (File > Open...).", "chemical shift shielding spectrum"),
    Missing("UV/vis spectrum", "Excited states are not built in. Use ORCA or Gaussian and import the output.", "absorption excitation "
                                                                                                              "color tddft fluorescence"),
    Missing("Critical micelle concentration from the structure alone", "No free energy of a micelle here. Tools > Surface tension isotherm reads "
                                                                       "it from measured surface tensions.",
            "cmc predict micelle aggregation surfactant"),
    Missing("Reaction barrier", "Transition states are not built in. Use ORCA, Gaussian or CREST's own tools and import the output.",
            "transition state activation energy kinetics rate"),
    Missing("Glass transition temperature", "Polymer melts are planned; there is no polymer builder yet.", "tg polymer melt"),
    Missing("Interfacial tension of two liquids without water", "Only against water for now (find \"interfacial tension\"). Two liquids that are "
                                                               "both not water, and mixtures, are planned.", "oil liquid-liquid interface mixture"),
    Missing("Binding free energy to a protein", "Out of scope: use a docking or free-energy package.", "docking affinity ligand"),
)

_SMALL = {"of", "the", "a", "an", "in", "on", "to", "is", "what", "how", "do", "does", "it", "i", "calculate", "compute", "find", "get", "and", "for"}


def _words(text: str) -> list[str]:
    return [w for w in re.findall(r"[a-z0-9]+", text.lower().replace("'", "")) if w not in _SMALL]


def _score(query: Sequence[str], name: str, more: str, need_all: bool) -> int:
    """How well the words of the query fit (the start of a word is enough); with ``need_all`` 0 when one fits nowhere."""
    title, rest = _words(name), _words(more)
    total = 0
    for q in query:
        best = 0
        for words, exact, start in ((title, 10, 7), (rest, 5, 3)):
            if q in words:
                best = max(best, exact)
            elif len(q) > 1 and any(w.startswith(q) for w in words):
                best = max(best, start)
        if need_all and not best:
            return 0
        total += best
    return total


def search(text: str) -> tuple[list[Property], list[Missing]]:
    """The properties (and the ones QuantaBench does not do) that ``text`` may mean, best first; all of them for ""."""
    q = _words(text)
    if not q:
        return list(PROPERTIES), []
    for need_all in (True, False):                      # a whole sentence rarely fits word for word
        hits = [(_score(q, p.name, f"{p.words} {p.key} {p.what}", need_all), -i, p) for i, p in enumerate(PROPERTIES)]
        gone = [(_score(q, m.name, m.words, need_all), -i, m) for i, m in enumerate(MISSING)]
        a = [p for s, _i, p in sorted(hits, key=lambda t: t[:2], reverse=True) if s]
        b = [m for s, _i, m in sorted(gone, key=lambda t: t[:2], reverse=True) if s]
        if a or b:
            return (a, b) if need_all else (a[:5], b[:2])
    return [], []


def get(key: str) -> Property:
    return next(p for p in PROPERTIES if p.key == key)


def text(prop: Property, smiles: str = "") -> str:
    """The entry as plain text, with ``smiles`` in its commands."""
    lines = [prop.name + (f" ({prop.units})" if prop.units else ""), f"  {prop.what}"]
    for r in prop.routes:
        lines += ["", f"  {KINDS[r.kind]}: {r.how}", f"    How good: {r.good}", f"    Time: {r.time}. Result: {r.gives}",
                  f"    {command(r, smiles)}"]
    return "\n".join([*lines, "", f"  The recipe: quantabench-cli guide {RECIPES} ({prop.section})"])


def command(route: Route, smiles: str = "") -> str:
    return route.command.replace("{smiles}", smiles or "SMILES")
