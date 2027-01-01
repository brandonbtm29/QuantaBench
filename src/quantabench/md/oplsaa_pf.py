"""OPLS-AA/PF (FF-1): OPLS-AA for fluorinated liquids and PFAS, from published parameters; the few terms that are not are labelled.

``md.oplsaa`` types alkanes, perfluoroalkanes and (fluoro)benzenes. This module types a wider set of fluorinated
molecules with the same force field family (OPLS-AA: geometric mixing, 1-4 scaling 0.5/0.5, the Watkins & Jorgensen
2001 perfluoroalkyl types), adding only groups for which a published, OPLS-AA-compatible parameter set exists. It is
the backend ``oplsaa-pf`` of ``md.forcefield`` (``--ff oplsaa-pf``); ``oplsaa`` stays the default, which switches to
``oplsaa-pf`` for a molecule it refuses (FF-1b).

What it covers (the design note, docs/FORCEFIELDS.md, has the reasons and the validation of each)
---------------------------------------------------------------------------------------------------
* alkanes and perfluoroalkanes, exactly as ``md.oplsaa`` types them (same types, charges, terms: a test checks it);
* semifluorinated chains (a perfluoroalkyl block bonded to an alkyl block): the W&J and OPLS-AA types with the
  junction torsions of Pádua 2002 as CL&P carries them (``CLP_DIHEDRALS``);
* aromatic rings: benzene, fluoro-, difluoro- and hexafluorobenzene carbons, -CF3, -CH3, -CH2- and -Br on a ring
  (OPLS-AA types from GROMACS' oplsaa.ff, several added there for Caleman et al. 2012);
* monoalkyl fluorides RCH2F, R2CHF, R3CF (OPLS-AA opls_956-960, which GROMACS marks "tentative");
* alcohols: hydrocarbon alcohols (OPLS-AA), 2,2,2-trifluoroethanol (OPLS-AA, opls_160-165) and the
  1H,1H-perfluoroalcohols CF3(CF2)nCH2OH by Silva et al. 2016's recipe (the TFE parameters for -CF2CH2OH, the
  fluorinated carbon's charge adjusted for neutrality: ``SILVA_RULE``);
* perfluoroethers (perfluoropolyethers, CF2-O-CF2, with -CF2CH2OH ends) from Black et al. 2017's OPLS-AA-based
  PFPE parameters (``PFE_*``; torsions with phase angles, so such a molecule is written with ``dihedral_style
  fourier``, every OPLS torsion converted exactly). ``PFE_TORSION_SETS``: as published, or with the five torsions beside
  the O refitted to relaxed quantum chemistry scans (FF-1g, ``PFE_REFIT``; the default for a perfluoroether, and only
  for one: ``default_pfe_torsions``);
* dialkyl ethers (OPLS-AA), and hydrofluoroethers R-O-CFn (HFE-7000 to HFE-7500): OPLS-AA's ether on one side of the O, Black et al.'s
  perfluoroether on the other, with the terms across the O fitted to quantum chemistry (``HFE_RULE``, ``HFE_DIHEDRALS``);
* perfluoroalkanesulfonate anions (CF3SO3-, CnF2n+1SO3-) and trifluoroacetate from CL&P (Canongia Lopes & Pádua),
  and the OPLS-AA (Åqvist) cations Li+, Na+, K+ as counter-ions. Liquid slabs are for neutral molecules only.

Everything else is refused with the atom and the reason (``PFTypingError``), never typed by guess: CHF2 and other
partly fluorinated carbons, gem-difluorides, CF2 bonded to C=O, an ester's O, N or S(=O)2N, chlorine, ... (the coverage
report lists them).

Where every number comes from
-----------------------------
Every table entry keeps the values as its source writes them, in its units, with the line it comes from:

* ``gromacs``: GROMACS ``share/top/oplsaa.ff`` (ffnonbonded.itp / ffbonded.itp) at ``md.oplsaa.GROMACS_COMMIT``,
  the same files ``md.oplsaa`` cites (nm, kJ/mol, kJ mol-1 nm-2, kJ mol-1 rad-2, degrees);
* ``clp``: CL&P's ``il.ff`` at ``CLP_COMMIT`` (Å, kJ/mol; bond and angle constants are k/2 as in GROMACS, so
  K_LAMMPS = k / 2 / 4.184; torsions are OPLS V1..V4 in kJ/mol);
* ``pfe``: Black et al.'s ``PFE.xml`` at ``PFE_COMMIT`` (OpenMM/foyer units: nm, kJ/mol, radians; bonds and angles
  ½k(x - x0)²; torsions k [1 + cos(nφ - phase)]);
* ``ethers_si``: OPLS-AA's ether types and terms as a paper's supplementary parameter file writes them (``ETHERS_SI``, GROMACS units).

``scripts/check_oplsaa_pf_params.py`` re-reads the first three and checks every entry, value and line number.

Conventions: no charge is redistributed. A molecule's charges are the sum of its atom types' published charges
(OPLS-AA's transferable neutral groups), with one derived value (``SILVA_RULE``), and must add up to the formal
charge exactly, or the molecule is refused. Each term is looked up in a fixed order (``term_parameters``); a term
found nowhere refuses the molecule. Which published recipe a molecule follows, or that it combines groups no paper
combined, is reported (``PFAssignment.recipe``, ``.tier``).
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import dataclass, field

try:
    from rdkit import Chem
except ModuleNotFoundError:             # OpenMM's own Python: see forcefield.py
    Chem = None

from . import oplsaa as O
from . import ring_types as RT

KJ_PER_KCAL = O.KJ_PER_KCAL

CLP_COMMIT = "898c19d5a4622ae60af727a38aa76e2fd34f18e7"
CLP_URL = f"https://github.com/paduagroup/clandp/blob/{CLP_COMMIT}/il.ff"
PFE_COMMIT = "f8fa0aff6cfb6b23d659c4b2937eadfb54fbc34e"
PFE_URL = f"https://github.com/mosdef-hub/forcefield_perfluoroethers/blob/{PFE_COMMIT}/perfluoroethers/xml/PFE.xml"

REFERENCES = {
    **{k: v for k, v in O.REFERENCES.items() if k in ("jorgensen1996", "watkins2001", "jorgensen2004", "gromacs",
                                                      "caleman2012")},
    "padua2002": "Pádua. Torsion energy profiles and force fields derived from ab initio calculations for simulations "
                 "of hydrocarbon-fluorocarbon diblocks and perfluoroalkylbromides. J. Phys. Chem. A 2002, 106, "
                 "10116-10123. doi:10.1021/jp025732n (the junction torsions, as CL&P il.ff carries them)",
    "clp2004": "Canongia Lopes, Pádua. Molecular force field for ionic liquids composed of triflate or "
               "bistriflylimide anions. J. Phys. Chem. B 2004, 108, 16893-16898. doi:10.1021/jp0476545",
    "shimizu2010": "Shimizu, Almantariotis, Costa Gomes, Pádua, Canongia Lopes. Molecular force field for ionic "
                   "liquids V. J. Phys. Chem. B 2010, 114, 3592-3600. doi:10.1021/jp9120468 (perfluoroalkane"
                   "sulfonylamides; CL&P il.ff 'longer perfluoroalkanesulfonylamides')",
    "goloviznina2017": "Goloviznina et al. (CL&P il.ff cites 'PCCP 43 (2017) 29617' for triflate's O, OTF)",
    "clp_tfa": "CL&P il.ff 'trifluorocetate PCCP 17 (2015) 22321' (trifluoroacetate anion)",
    "aqvist1990": "Åqvist. Ion-water interaction potentials derived from free energy perturbation simulations. "
                  "J. Phys. Chem. 1990, 94, 8021-8024. doi:10.1021/j100384a009 (OPLS-AA opls_406-408)",
    "silva2016": "Silva, Morgado, Haley, Trejos Montoya, McCabe, Martins, Filipe. Vapor pressure and liquid density of "
                 "fluorinated alcohols: experimental, simulation and GC-SAFT-VR predictions. Fluid Phase Equilib. "
                 "2016, 425, 297-304. doi:10.1016/j.fluid.2016.06.011 (W&J tail + the TFE parameters for -CF2CH2OH, "
                 "the fluorinated carbon's charge adjusted for neutrality, Pádua's junction torsions)",
    "clp": f"CL&P force field il.ff (Canongia Lopes, Pádua et al.), MIT, commit {CLP_COMMIT[:10]}: {CLP_URL}",
    "black2017": "Black, Silva, Klein, Iacovella, Morgado, Martins, Filipe, McCabe. Perfluoropolyethers: development of "
                 "an all-atom force field for molecular simulations and validation with new experimental vapor "
                 "pressures and liquid densities. J. Phys. Chem. B 2017, 121, 6588-6600. doi:10.1021/acs.jpcb.7b00891 "
                 f"(numbers from the authors' foyer file PFE.xml, mosdef-hub/forcefield_perfluoroethers commit "
                 f"{PFE_COMMIT[:10]}; its torsions equal Tables S3 and S4 of the paper's Supporting Information)",
}

ETHERS_SI = "https://www.rsc.org/suppdata/sm/c4/c4sm02275k/c4sm02275k2.pdf"
REFERENCES["ethers_si"] = ("OPLS-AA's ether parameters (Jorgensen, Maxwell, Tirado-Rives, J. Am. Chem. Soc. 1996, 118, 11225; opls_180-185) as a "
                           "published simulation input writes them: the supplementary file of Soft Matter 2014, doi:10.1039/c4sm02275k, "
                           f"{ETHERS_SI}")

MIXING = O.MIXING
SPECIAL_LJ = O.SPECIAL_LJ
SPECIAL_COUL = O.SPECIAL_COUL


class PFTypingError(ValueError):
    """The molecule has an atom or a term that no published source here covers."""


# ------------------------------------------------------------------------------------------------ atom types
@dataclass(frozen=True)
class PFType:
    """One atom type: LJ and charge in the source's units, the GROMACS bond type and the CL&P class used to look up
    bonded terms, its family (for the recipe) and its source line."""

    name: str
    element: str
    mass: float
    charge: float | None         # e; None: derived per molecule (SILVA_RULE)
    sigma_A: float
    epsilon_kj: float
    btype: str                   # GROMACS bond type ("" = none)
    clp: str                     # CL&P class ("" = none)
    family: str
    description: str
    source: str                  # "gromacs ffnonbonded.itp line N" / "clp il.ff line N"
    reference: str               # REFERENCES key
    pfe: str = ""                # class in Black et al.'s PFE.xml ("" = none)

    @property
    def epsilon_kcal(self) -> float:
        return self.epsilon_kj / KJ_PER_KCAL

    def cite(self) -> str:
        return f"{self.name} ({self.description}): {self.source}; [{self.reference}]"


def _g(name, el, mass, q, sig_nm, eps_kj, bt, clp, fam, desc, line, ref) -> PFType:
    return PFType(name, el, mass, q, sig_nm * 10.0, eps_kj, bt, clp, fam, desc,
                  f"GROMACS oplsaa.ff/ffnonbonded.itp line {line}", ref)


def _c(name, el, mass, q, sig_A, eps_kj, clp, fam, desc, line, ref, bt="") -> PFType:
    return PFType(f"clp_{name}", el, mass, q, sig_A, eps_kj, bt, clp, fam, desc, f"CL&P il.ff line {line}", ref)


def _p(name, el, mass, q, sig_nm, eps_kj, bt, cls, desc, line) -> PFType:
    return PFType(name, el, mass, q, sig_nm * 10.0, eps_kj, bt, "CF" if cls == "CF" else ("F" if cls == "F" else ""),
                  "pfpe", desc, f"PFE.xml line {line}", "black2017", pfe=cls)


def _e(name, el, mass, q, sig_nm, eps_kj, bt, clp, desc) -> PFType:
    return PFType(name, el, mass, q, sig_nm * 10.0, eps_kj, bt, clp, "ether", desc, f"{name} in the parameter file {ETHERS_SI}", "ethers_si")


TYPES: dict[str, PFType] = {t.name: t for t in (
    # alkanes, perfluoroalkanes, benzene, the ring C-F types (fluoro-, difluoro-, hexafluorobenzene): the md.oplsaa
    # table (same lines)
    *(_g(t.name, t.element, t.mass, t.charge, t.sigma_nm, t.epsilon_kj, t.bond_type,
         {"opls_140": "HC", "opls_145": "CA", "opls_146": "HA", **{c: "CA" for c in O.RING_F},
          **{f: "F" for f in O.RING_F.values()}, "opls_965": "F"}.get(
             t.name, "CF" if t.name in O.PERFLUORO_CARBONS else "CT"),
         "perfluoroalkane" if t.name in O.PERFLUORO_CARBONS or t.name == "opls_965" else
         ("aromatic" if t.name in {"opls_145", "opls_146", *O.RING_F, *O.RING_F.values()} else "alkane"),
         t.description, t.line, t.reference) for t in O.ATOM_TYPES.values()),
    # aromatic substituents
    _g("opls_148", "C", 12.011, -0.065, 0.350, 0.276144, "CT", "CT", "aromatic", "CH3 on a benzene ring (toluene)",
       159, "jorgensen1996"),
    _g("opls_149", "C", 12.011, -0.005, 0.350, 0.276144, "CT", "CT", "aromatic", "CH2 on a benzene ring "
       "(ethylbenzene)", 160, "jorgensen1996"),
    _g("opls_724", "C", 12.011, 0.150, 0.355, 0.292880, "CA", "CA", "aromatic", "ring C bonded to CF3 "
       "(trifluoromethylbenzene)", 705, "caleman2012"),
    _g("opls_725", "C", 12.011, 0.450, 0.325, 0.259408, "CT", "CF", "aromatic", "CF3 on a benzene ring "
       "(trifluoromethylbenzene)", 706, "caleman2012"),
    _g("opls_726", "F", 18.9984, -0.200, 0.294, 0.255224, "F", "F", "aromatic", "F of a ring CF3 "
       "(trifluoromethylbenzene)", 707, "caleman2012"),
    _g("opls_729", "C", 12.011, 0.200, 0.355, 0.292880, "CA", "CA", "aromatic", "ring C(Br) (bromobenzene)", 710,
       "caleman2012"),
    _g("opls_730", "Br", 79.904, -0.200, 0.347, 1.96648, "Br", "", "aromatic", "Br on a benzene ring "
       "(bromobenzene)", 711, "caleman2012"),
    # monoalkyl fluorides (GROMACS ffoplsaa.atp: "tentative")
    _g("opls_956", "F", 18.9984, -0.220, 0.294, 0.255224, "F", "", "alkyl_fluoride", "F in monoalkyl fluorides "
       "(tentative)", 810, "jorgensen1996"),
    _g("opls_957", "C", 12.011, 0.020, 0.350, 0.276144, "CT", "", "alkyl_fluoride", "RCH2F in monoalkyl fluorides "
       "(tentative)", 811, "jorgensen1996"),
    _g("opls_958", "H", 1.008, 0.100, 0.250, 0.125520, "HC", "", "alkyl_fluoride", "H in RCHF in monoalkyl "
       "fluorides (tentative)", 812, "jorgensen1996"),
    _g("opls_959", "C", 12.011, 0.120, 0.350, 0.276144, "CT", "", "alkyl_fluoride", "R2CHF in monoalkyl fluorides "
       "(tentative)", 813, "jorgensen1996"),
    _g("opls_960", "C", 12.011, 0.220, 0.350, 0.276144, "CT", "", "alkyl_fluoride", "R3CF in monoalkyl fluorides "
       "(tentative)", 814, "jorgensen1996"),
    # alcohols
    _g("opls_154", "O", 15.9994, -0.683, 0.312, 0.711280, "OH", "OH", "alcohol", "O of a mono alcohol", 165,
       "jorgensen1996"),
    _g("opls_155", "H", 1.008, 0.418, 0.0, 0.0, "HO", "HO", "alcohol", "H(O) of a mono alcohol", 166,
       "jorgensen1996"),
    _g("opls_157", "C", 12.011, 0.145, 0.350, 0.276144, "CT", "CT", "alcohol", "C of CH3/CH2 alcohols (C-OH)", 168,
       "jorgensen1996"),
    _g("opls_158", "C", 12.011, 0.205, 0.350, 0.276144, "CT", "CT", "alcohol", "C of CH alcohols (C-OH)", 169,
       "jorgensen1996"),
    _g("opls_159", "C", 12.011, 0.265, 0.350, 0.276144, "CT", "CT", "alcohol", "C of C alcohols (C-OH)", 170,
       "jorgensen1996"),
    # 2,2,2-trifluoroethanol (the -CF2CH2OH segment of Silva et al. 2016's 1H,1H-perfluoroalcohols)
    _g("opls_160", "C", 12.011, 0.126, 0.350, 0.276144, "CT_4", "CT", "tfe", "CH2 of trifluoroethanol", 171,
       "silva2016"),
    _g("opls_161", "C", 12.011, 0.532, 0.325, 0.259408, "CT", "CF", "tfe", "CF3 carbon of trifluoroethanol", 172,
       "silva2016"),
    _g("opls_162", "O", 15.9994, -0.635, 0.307, 0.711280, "OH", "OH", "tfe", "OH of trifluoroethanol", 173,
       "silva2016"),
    _g("opls_163", "H", 1.008, 0.429, 0.0, 0.0, "HO", "HO", "tfe", "HO of trifluoroethanol", 174, "silva2016"),
    _g("opls_164", "F", 18.9984, -0.206, 0.294, 0.255224, "F", "F", "tfe", "F of trifluoroethanol", 175,
       "silva2016"),
    _g("opls_165", "H", 1.008, 0.083, 0.250, 0.125520, "HC", "HC", "tfe", "H(C) of trifluoroethanol", 176,
       "silva2016"),
    # counter-ions: OPLS-AA's Åqvist cations
    _g("opls_406", "Li", 6.941, 1.0, 0.212645, 0.0764793, "", "", "ion", "Li+ (Åqvist)", 422, "aqvist1990"),
    _g("opls_407", "Na", 22.98977, 1.0, 0.333045, 0.0115980, "", "", "ion", "Na+ (Åqvist)", 423, "aqvist1990"),
    _g("opls_408", "K", 39.0983, 1.0, 0.493463, 0.00137235, "", "", "ion", "K+ (Åqvist)", 424, "aqvist1990"),
    # CL&P anion heads (the bond type CT/F lets a chain term next to the head use the GROMACS tables)
    _c("CBT", "C", 12.011, 0.35, 3.50, 0.27614, "CF", "sulfonate", "CF3 of triflate", 133, "clp2004", bt="CT"),
    _c("SBT", "S", 32.066, 1.02, 3.55, 1.04600, "SB", "sulfonate", "S of triflate / sulfonyl", 134, "clp2004"),
    _c("F1", "F", 18.998, -0.16, 3.118, 0.25540, "FB", "sulfonate", "F on the carbon next to S", 137, "clp2004",
       bt="F"),
    _c("OTF", "O", 15.999, -0.63, 3.15, 0.83736, "OB", "sulfonate", "O of triflate's SO3", 139, "goloviznina2017"),
    _c("C1F", "C", 12.011, 0.19, 3.50, 0.27614, "CF", "sulfonate", "CF2 next to S (perfluoroalkanesulfonyl)", 141,
       "shimizu2010", bt="CT"),
    _c("O2F", "O", 15.999, -0.75, 2.96, 0.87864, "O2", "carboxylate", "O of trifluoroacetate", 165, "clp_tfa"),
    _c("CO2", "C", 12.011, 0.70, 3.75, 0.43932, "CO", "carboxylate", "carboxylate C", 151, "clp_tfa"),
    _c("CFA", "C", 12.011, 0.40, 3.50, 0.27614, "CF", "carboxylate", "CF3 of trifluoroacetate", 166, "clp_tfa"),
    _c("FFA", "F", 18.998, -0.20, 2.95, 0.22175, "F", "carboxylate", "F of trifluoroacetate", 167, "clp_tfa"),
    # perfluoroethers, Black et al. 2017 (PFE.xml <NonbondedForce> lines; the chain CF3/CF2 not bonded to O are W&J's
    # opls_961/962, whose numbers PFE.xml repeats as pfpe_961/140)
    _p("pfpe_180", "O", 15.9994, -0.400, 0.279, 0.635968, "OS", "OS", "ether O between fluorinated carbons", 21),
    _p("pfpe_181", "C", 12.011, 0.560, 0.350, 0.276144, "CT", "CF", "CF3 bonded to ether O", 22),
    _p("pfpe_189", "C", 12.011, 0.640, 0.350, 0.276144, "CT", "CF", "CF2 between two ether O", 24),
    _p("pfpe_139", "C", 12.011, 0.440, 0.350, 0.276144, "CT", "CF", "CF2 bonded to one ether O and one C", 25),
    _p("pfpe_141", "C", 12.011, 0.320, 0.350, 0.276144, "CT", "CF", "CF bonded to one ether O and two C", 27),
    _p("pfpe_965", "F", 18.9984, -0.120, 0.295, 0.221752, "F", "F", "F on a carbon bonded to ether O", 28),
    _p("pfpe_161", "C", 12.011, 0.526, 0.325, 0.259408, "CT", "CF", "CF2 between ether O and CH2OH (Zdol end)", 30),
    # ethers, OPLS-AA
    _e("opls_180", "O", 15.9994, -0.400, 0.290, 0.585760, "OS", "", "O of a dialkyl ether"),
    _e("opls_181", "C", 12.011, 0.110, 0.350, 0.276144, "CT", "CT", "CH3 on an ether O"),
    _e("opls_182", "C", 12.011, 0.140, 0.350, 0.276144, "CT", "CT", "CH2 on an ether O"),
    _e("opls_185", "H", 1.008, 0.030, 0.250, 0.125520, "HC", "HC", "H on a carbon next to an ether O"),
)}

#: Hydrofluoroethers (HFE-7000 to HFE-7500), R-O-CFn: no OPLS-AA set covers them, and two published halves meet at the O. In OPLS-AA's
#: ethers the O has -0.40 e and the CH3 or CH2 beside it +0.20 with its hydrogens; Black et al.'s
#: perfluoroethers have the same -0.40 on the O, and +0.20 on the CFn beside it with its fluorines. So a molecule with one side of each is neutral as it is, and
#: every charge is a published one. The O's Lennard-Jones parameters are the mean of the two sets'. The C-O-C
#: angle and the torsions about the O's two bonds were fitted to quantum chemistry (``HFE_ANGLE``, ``HFE_DIHEDRALS``, docs/FORCEFIELDS.md).
HFE_RULE = ("the O between an alkyl and a perfluoroalkyl group: charge -0.40 e, the same in OPLS-AA's ethers and in Black et al.'s perfluoroethers; "
            "Lennard-Jones parameters the mean of the two (2.90 and 2.79 Å, 0.140 and 0.152 kcal/mol)")
HFE_O = "hfe_180"
TYPES[HFE_O] = PFType(HFE_O, "O", 15.9994, -0.400, 2.845, 0.610864, "OS", "", "hfe", "O of a hydrofluoroether",
                      "PFE.xml line 21 and " + TYPES["opls_180"].source + ": " + HFE_RULE, "black2017", pfe="OS")

#: Silva et al. 2016, Sec. 2.4: "the -CF2CH2OH segment was modeled with the parameters developed by Duffy for
#: trifluoroethanol, adjusting the partial charge of the fluorinated carbon to maintain the neutrality of the
#: molecule". Applied here to a CF2 (opls_161's LJ, its two F opls_164) bonded to the TFE CH2: its charge is minus
#: the sum of the rest of the -CF2CH2OH segment (a W&J tail is neutral by itself): 0.326 e.
SILVA_RULE = ("derived by Silva et al. 2016's rule (TFE parameters for -CF2CH2OH, the fluorinated carbon's charge "
              "set so the segment is neutral)")
SILVA_CF2 = "silva_161"
TYPES[SILVA_CF2] = PFType(SILVA_CF2, "C", 12.011, None, 3.25, 0.259408, "CT", "CF", "tfe",
                          "CF2 of a 1H,1H-perfluoroalcohol's -CF2CH2OH (opls_161's LJ)",
                          "GROMACS oplsaa.ff/ffnonbonded.itp line 172 (LJ); charge " + SILVA_RULE, "silva2016")

PERFLUORO_CARBONS = O.PERFLUORO_CARBONS
PFPE_CARBONS = frozenset({"pfpe_181", "pfpe_189", "pfpe_139", "pfpe_141", "pfpe_161"})
#: carbons that take Watkins & Jorgensen's own C-C-C-C torsion when four of them form a dihedral
WJ_CCCC = PERFLUORO_CARBONS | {SILVA_CF2} | PFPE_CARBONS
AROMATIC_C = frozenset({"opls_145", "opls_718", "opls_720", "opls_724", "opls_727", "opls_729"})
ION_TYPES = {"Li": "opls_406", "Na": "opls_407", "K": "opls_408"}

# ------------------------------------------------------------------------------------------- bonded tables
#: GROMACS ffbonded.itp [ bondtypes ] funct 1: (b0 nm, kb kJ mol-1 nm-2, line, comment); V = ½ kb (b - b0)²
GMX_BONDS: dict[tuple[str, str], tuple[float, float, int, str]] = {
    ("CA", "CA"): (0.14000, 392459.2, 97, "TRP,TYR,PHE"),
    ("CA", "CT"): (0.15100, 265265.6, 113, "PHE,TYR"),
    ("CA", "HA"): (0.10800, 307105.6, 140, "PHE, etc."),
    ("CT", "CT"): (0.15290, 224262.4, 192, "CHARMM 22 parameter file"),
    ("CT", "CT_4"): (0.15290, 224262.4, 195, "Trifluoroethanol"),
    ("CT", "HC"): (0.10900, 284512.0, 196, "CHARMM 22 parameter file"),
    ("CT_4", "HC"): (0.10900, 284512.0, 199, "Trifluoroethanol"),
    ("CT", "OH"): (0.14100, 267776.0, 213, ""),
    ("CT_4", "OH"): (0.14100, 267776.0, 214, "ifluoroethanol"),
    ("CA", "Br"): (0.18700, 251040.0, 233, "wlj"),
    ("HO", "OH"): (0.09450, 462750.4, 259, "SUG(OL) wlj mod 0.96-> 0.945"),
    ("CT", "F"): (0.13320, 307105.6, 276, "PAK CT-F for CHF3 (emd 5-09-94)"),
    ("CA", "F"): (0.13540, 351456.0, 277, "wlj"),
}

#: [ angletypes ] funct 1: (θ0 degrees, k kJ mol-1 rad-2, line, comment); V = ½ k (θ - θ0)²
GMX_ANGLES: dict[tuple[str, str, str], tuple[float, float, int, str]] = {
    ("CA", "CA", "Br"): (120.000, 627.6, 524, "wlj"),
    ("CA", "CA", "F"): (120.000, 669.44, 530, "wlj"),
    ("CA", "CA", "CA"): (120.000, 527.184, 587, "PHE(OL)"),
    ("CA", "CA", "CT"): (120.000, 585.76, 601, "PHE(OL)"),
    ("CA", "CA", "HA"): (120.000, 292.88, 603, ""),
    ("CA", "CT", "CT"): (114.000, 527.184, 862, "PHE(OL)         SCH JPC  79,2379"),
    ("CA", "CT", "HC"): (109.500, 292.88, 864, ""),
    ("CT", "CT", "CT"): (112.700, 488.273, 873, "CHARMM 22 parameter file"),
    ("CT", "CT", "HC"): (110.700, 313.8, 881, "CHARMM 22 parameter file"),
    ("CT", "CT_4", "HC"): (110.700, 313.8, 884, "Trifluoroethanol"),
    ("CT", "CT", "OH"): (109.500, 418.4, 909, ""),
    ("CT", "CT_4", "OH"): (109.500, 418.4, 911, "Trifluoroethanol"),
    ("CA", "CT", "OH"): (109.500, 418.4, 912, "wlj"),
    ("HC", "CT", "HC"): (107.800, 276.144, 929, "CHARMM 22 parameter file"),
    ("HC", "CT_4", "HC"): (107.800, 276.144, 932, "Trifluoroethanol"),
    ("HC", "CT", "OH"): (109.500, 292.88, 961, ""),
    ("HC", "CT_4", "OH"): (109.500, 292.88, 965, "fluoroethanol"),
    ("CT", "OH", "HO"): (108.500, 460.24, 1095, ""),
    ("CT_4", "OH", "HO"): (108.500, 460.24, 1096, "Trifluoroethanol"),
    ("CA", "CT", "CA"): (109.500, 334.72, 1167, "-idem-"),
    ("CT", "CT", "F"): (109.500, 418.4, 1187, "PAK F-CT-HC (emd 5-09-94)"),
    ("CT_4", "CT", "F"): (109.500, 418.4, 1188, "Trifluoroethanol"),
    ("CA", "CT", "F"): (109.500, 418.4, 1189, "wlj"),
    ("F", "CT", "F"): (109.100, 644.336, 1190, "PAK F-CT-F  (emd 5-09-94)"),
    ("HC", "CT", "F"): (107.000, 334.72, 1191, "wlj"),
}

#: [ dihedraltypes ] funct 3, Ryckaert-Bellemans C0..C5 (kJ/mol); "X" = any
GMX_DIHEDRALS: dict[tuple[str, str, str, str], tuple[tuple[float, ...], int, str]] = {
    ("CA", "CA", "CT", "F"): ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0), 1405, "fluoromethyl benzene"),
    ("CA", "CA", "CT", "CT"): ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0), 1406, "ethyl benzene"),
    ("CA", "CA", "CT", "HC"): ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0), 1408, "ethyl benzene"),
    ("CA", "CT", "CT", "CT"): ((2.9288, -1.4644, 0.2092, -1.6736, 0.0, 0.0), 1432, ""),
    ("CA", "CT", "CT", "HC"): ((0.9665, 2.89951, 0.0, -3.86601, 0.0, 0.0), 1433, "ethyl benzene"),
    ("CA", "CT", "CT", "OH"): ((2.87441, 0.58158, 2.092, -5.54799, 0.0, 0.0), 1439, "from alcohol"),
    ("CA", "CT", "OH", "HO"): ((-1.8828, 1.8828, 0.0, 0.0, 0.0, 0.0), 1444, "benzyl alcohols"),
    ("CT", "CT", "CT", "F"): ((1.4644, 1.8828, 0.0, -3.3472, 0.0, 0.0), 1593, "alkyl fluoride"),
    ("CT", "CT", "CT", "CT"): ((2.9288, -1.4644, 0.2092, -1.6736, 0.0, 0.0), 1596, "hydrocarbon all-atom"),
    ("CT", "CT", "CT", "HC"): ((0.6276, 1.8828, 0.0, -2.5104, 0.0, 0.0), 1599, "hydrocarbon all-atom"),
    ("CT", "CT", "CT", "OH"): ((2.87441, 0.58158, 2.092, -5.54799, 0.0, 0.0), 1607, "alcohols, ethers AA"),
    ("CT", "CT", "OH", "HO"): ((-0.4435, 3.83255, 0.72801, -4.11705, 0.0, 0.0), 1630, "alcohols AA"),
    ("CT", "CT_4", "OH", "HO"): ((0.26778, -9.36798, 9.1002, 0.0, 0.0, 0.0), 1631, "trifluoroethanol"),
    ("F", "CT", "CT", "F"): ((-5.23, 5.23, 0.0, 0.0, 0.0, 0.0), 1756, "1,2-difluoride"),
    ("F", "CT", "CT", "HC"): ((0.8368, 2.5104, 0.0, -3.3472, 0.0, 0.0), 1757, "alkyl fluoride"),
    ("F", "CT", "CT", "OH"): ((1.12968, 3.38904, 0.0, -4.51872, 0.0, 0.0), 1758, "trifluoroethanol"),
    ("F", "CT", "CT_4", "HC"): ((0.65689, 1.97066, 0.0, -2.62755, 0.0, 0.0), 1759, "trifluoroethanol"),
    ("F", "CT", "CT_4", "OH"): ((1.12968, 3.38904, 0.0, -4.51872, 0.0, 0.0), 1760, "trifluoroethanol"),
    ("HC", "CT", "CT", "HC"): ((0.6276, 1.8828, 0.0, -2.5104, 0.0, 0.0), 1824, "hydrocarbon *new* 11/99"),
    ("HC", "CT", "CT", "OH"): ((0.97905, 2.93716, 0.0, -3.91622, 0.0, 0.0), 1831, "alcohols, ethers AA"),
    ("HC", "CT", "OH", "HO"): ((0.9414, 2.8242, 0.0, -3.7656, 0.0, 0.0), 1842, "alcohols AA"),
    ("HC", "CT_4", "OH", "HO"): ((0.99579, 2.98738, 0.0, -3.98316, 0.0, 0.0), 1843, "trifluoroethanol"),
    ("OH", "CT", "CT", "OH"): ((18.96607, -18.96607, 0.0, 0.0, 0.0, 0.0), 1907, "hexopyranoses"),
    ("CA", "CA", "CT", "X"): ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0), 1912, "ethyl benzene"),
    ("X", "CA", "CA", "X"): ((30.334, 0.0, -30.334, 0.0, 0.0, 0.0), 1956, "aromatic ring"),
    ("CA", "CA", "CT", "OH"): ((0.0, 0.0, 0.0, 0.0, 0.0, 0.0), 2012, "(From wildcard) benzyl alcohols & ethers"),
}

#: CL&P il.ff BONDS: (r0 Å, k kJ mol-1 Å-2 in k/2 form, line)
CLP_BONDS: dict[tuple[str, str], tuple[float, float, int]] = {
    ("FB", "CF"): (1.323, 3698.0, 243),
    ("CF", "SB"): (1.818, 1950.0, 244),
    ("SB", "OB"): (1.437, 5331.0, 245),
    ("CO", "O2"): (1.250, 5489.0, 253),
    ("CF", "CO"): (1.522, 2653.0, 258),
    ("F", "CF"): (1.332, 3071.1, 223),
    ("CF", "CF"): (1.529, 2242.6, 224),
}

#: CL&P il.ff ANGLES: (θ0 degrees, k kJ mol-1 rad-2 in k/2 form, line)
CLP_ANGLES: dict[tuple[str, str, str], tuple[float, float, int]] = {
    # fluoroalkyl / junction (Watkins & Jorgensen 2001, Pádua 2002)
    ("HC", "CT", "CF"): (110.7, 313.8, 316),
    ("F", "CF", "CT"): (109.5, 418.4, 317),
    ("CT", "CF", "CF"): (112.7, 488.3, 318),
    ("CT", "CT", "CF"): (112.7, 488.3, 319),
    ("F", "CF", "F"): (109.1, 644.3, 320),
    ("F", "CF", "CF"): (109.5, 418.4, 321),
    ("CF", "CF", "CF"): (112.7, 488.3, 322),
    # triflate, perfluoroalkanesulfonyl
    ("FB", "CF", "FB"): (107.1, 781.0, 351),
    ("FB", "CF", "SB"): (111.7, 694.0, 352),
    ("OB", "SB", "OB"): (118.5, 969.0, 353),
    ("CF", "SB", "OB"): (102.6, 870.0, 354),
    ("SB", "CF", "CF"): (115.9, 418.4, 359),
    ("FB", "CF", "CF"): (109.5, 418.4, 360),
    # carboxylates, trifluoroacetate
    ("O2", "CO", "O2"): (126.0, 669.4, 368),
    ("F", "CF", "CO"): (109.5, 418.4, 378),
    ("CF", "CO", "O2"): (117.0, 585.8, 379),
}

#: CL&P il.ff DIHEDRALS (OPLS V1..V4, kJ/mol, line)
CLP_DIHEDRALS: dict[tuple[str, str, str, str], tuple[tuple[float, float, float, float], int]] = {
    # fluoroalkyl / hydrocarbon junction: Pádua 2002 (il.ff "fluoroalkyl JPCA 105 (2001) 4118; JPCA 106 (2002) 10116")
    ("F", "CF", "CT", "HC"): ((0.0, 0.0, 1.2134, 0.0), 455),
    ("F", "CF", "CT", "CT"): ((0.0, 0.0, 1.9372, 0.0), 456),
    ("F", "CF", "CF", "CT"): ((0.0, 0.0, 2.7656, 0.0), 457),
    ("HC", "CT", "CT", "CF"): ((0.0, 0.0, 0.5565, 0.0), 458),
    ("HC", "CT", "CF", "CF"): ((0.0, 0.0, 0.7573, 0.0), 459),
    ("CF", "CF", "CF", "CT"): ((14.6750, -0.9179, -2.8980, -2.0174), 460),
    ("CF", "CF", "CT", "CT"): ((-0.5881, -0.7642, -0.3170, -0.3179), 461),
    # perfluoroalkyl chain (W&J 2001 as CL&P writes it; used only for terms that touch a CL&P head atom)
    ("F", "CF", "CF", "F"): ((-10.4600, 0.0, 1.0460, 0.0), 463),
    ("F", "CF", "CF", "CF"): ((1.2552, 0.0, 1.6736, 0.0), 464),
    ("CF", "CF", "CF", "CF"): ((27.7064, 3.9664, -5.8074, -8.8617), 465),
    # triflate, perfluoroalkanesulfonyl
    ("OB", "SB", "CF", "FB"): ((0.0, 0.0, 1.4510, 0.0), 504),
    ("F", "CF", "CF", "FB"): ((-10.4600, 0.0, 1.0460, 0.0), 509),
    ("SB", "CF", "CF", "FB"): ((0.0, 0.0, 1.4530, 0.0), 510),
    ("SB", "CF", "CF", "F"): ((0.0, 0.0, 1.4530, 0.0), 511),
    ("OB", "SB", "CF", "CF"): ((0.0, 0.0, -0.7400, 0.0), 512),
    ("SB", "CF", "CF", "CF"): ((50.0900, 0.0, -4.6260, -4.0080), 514),
    # trifluoroacetate
    ("F", "CF", "CO", "O2"): ((0.0, 0.0, 0.0, 0.0), 533),
}

#: CL&P il.ff IMPROPER (central atom third; OPLS V1..V4, kJ/mol, line)
CLP_IMPROPERS: dict[tuple[str, str, str, str], tuple[tuple[float, float, float, float], int]] = {
    ("CF", "O2", "CO", "O2"): ((0.0, 87.8640, 0.0, 0.0), 572),
}

#: OPLS-AA's ethers (``ETHERS_SI``): bonds (nm, kJ mol-1 nm-2), angles (degrees, kJ mol-1 rad-2), torsions (Ryckaert-Bellemans, kJ/mol)
ETHER_BONDS: dict[tuple[str, str], tuple[float, float]] = {("CT", "OS"): (0.14100, 267776.0)}
ETHER_ANGLES: dict[tuple[str, str, str], tuple[float, float]] = {
    ("CT", "CT", "OS"): (109.5, 418.4),
    ("HC", "CT", "OS"): (109.5, 292.88),
    ("CT", "OS", "CT"): (109.5, 502.08),
}
ETHER_DIHEDRALS: dict[tuple[str, str, str, str], tuple[float, ...]] = {
    ("CT", "CT", "OS", "CT"): (1.71544, 2.84512, 1.04600, -5.60656, 0.0, 0.0),
    ("HC", "CT", "OS", "CT"): (1.58992, 4.76976, 0.0, -6.35968, 0.0, 0.0),
    ("OS", "CT", "CT", "OS"): (-1.15060, 1.15060, 0.0, 0.0, 0.0, 0.0),
    ("HC", "CT", "CT", "OS"): (0.97905, 2.93716, 0.0, -3.91622, 0.0, 0.0),
}

#: A hydrofluoroether's own terms (``HFE_RULE``). The angle, degrees and kJ mol-1 rad-2: OPLS-AA's C-O-C (109.5) and Black et al.'s
#: (121.4) have the same constant, kept here; the angle at rest is the one that gives ``HFE_QM``'s geometries. The torsions, OPLS V1..V4 in
#: kJ/mol, by the number of F on the carbon and what the torsion ends in: fitted to ``HFE_QM`` across the O-CF bond, CF2 to the first
#: scan and CF to the second, with the threefold term in equal parts on the carbon's three other bonds; CF3 takes CF2's threefold term.
#: Across the C-O bond: H to the turning of CH3OCF3's methyl group, C to the third scan. OPLS-AA's own for dialkyl ethers are about twice too stiff here.
HFE_ANGLE = (112.0, 502.08)
HFE_DIHEDRALS: dict[tuple[int, str], tuple[float, float, float, float]] = {
    (2, "CF"): (-2.078, 3.907, 2.354, -0.634),
    (2, "F"): (0.0, 0.0, 2.354, 0.0),
    (1, "CF"): (0.086, 8.964, 2.583, 0.749),
    (1, "F"): (0.0, 0.0, 2.583, 0.0),
    (3, "F"): (0.0, 0.0, 2.354, 0.0),
}
HFE_ALKYL_DIHEDRALS: dict[str, tuple[float, float, float, float]] = {"CT": (-7.416, 0.569, 0.649, 0.0), "HC": (0.0, 0.0, 1.08, 0.0)}
HFE_CARBONS = {"pfpe_181": 3, "pfpe_139": 2, "pfpe_141": 1}
HFE_WHY = ("a hydrofluoroether has no published OPLS-AA parameters of its own: OPLS-AA's ether on one side of the O and Black et al.'s perfluoroether "
           "on the other, which share the O's charge; the O's size is the mean of the two, and the C-O-C angle and the torsions about the O's two bonds "
           "were fitted to quantum chemistry")
HFE_QM = "relaxed scans of CH3OCF2CF3, CH3OCF(CF3)2, C2H5OCF2CF3 and CH3OCF3 at wB97X-D3(BJ)/def2-TZVPP//r2SCAN-D3(BJ)/def2-SVP"

#: Black et al. 2017, PFE.xml <HarmonicBondForce>: (length nm, k kJ mol-1 nm-2, line); V = ½ k (r - r0)²
PFE_BONDS: dict[tuple[str, str], tuple[float, float, int]] = {
    ("CF", "OS"): (0.13600, 267776.0, 38),
    ("CF", "F"): (0.13320, 307105.6, 39),
    ("CF", "CF"): (0.15290, 224262.4, 40),
    ("CT", "CF"): (0.15290, 224262.4, 41),
    ("CT", "H"): (0.10900, 284512.0, 42),
    ("CT", "OH"): (0.14100, 267776.0, 43),
    ("OH", "H"): (0.09450, 462750.4, 44),
}

#: PFE.xml <HarmonicAngleForce>: (angle rad, k kJ mol-1 rad-2, line); V = ½ k (θ - θ0)²
PFE_ANGLES: dict[tuple[str, str, str], tuple[float, float, int]] = {
    ("CF", "OS", "CF"): (2.11883, 502.080, 47),
    ("OS", "CF", "F"): (1.93208, 418.400, 48),
    ("OS", "CF", "OS"): (1.83260, 774.877, 49),
    ("OS", "CF", "CF"): (1.88146, 418.400, 50),
    ("OS", "CF", "CT"): (1.88146, 418.400, 51),
    ("F", "CF", "F"): (1.90415, 644.336, 52),
    ("CF", "CF", "F"): (1.91114, 418.400, 53),
    ("CF", "CF", "CF"): (1.96699, 488.273, 54),
    ("CT", "CF", "F"): (1.93208, 418.400, 55),
    ("CF", "CT", "H"): (1.88146, 313.800, 56),
    ("CF", "CT", "OH"): (1.93208, 418.400, 57),
    ("H", "CT", "H"): (1.88146, 276.144, 58),
    ("H", "CT", "OH"): (1.93208, 292.880, 59),
    ("CT", "OH", "H"): (1.91114, 460.240, 60),
}

#: PFE.xml <PeriodicTorsionForce> <Proper>: ((periodicity, phase rad, k kJ/mol), ...), first line of the entry;
#: V = Σ k [1 + cos(nφ - phase)]. The periodicity-0 terms are constants (no force) and are dropped.
PFE_DIHEDRALS: dict[tuple[str, str, str, str], tuple[tuple[tuple[int, float, float], ...], int]] = {
    ("F", "CF", "OS", "CF"): (((0, 0.0, -6.08011), (1, 0.0, 0.0), (2, 0.0, 0.0), (3, 1.0821, 3.63523),
                               (4, 1.44862, 12.62547)), 63),
    ("OS", "CF", "OS", "CF"): (((0, 0.0, -17.26808), (1, 0.2618, 16.18191), (2, 0.62832, 6.82348),
                                (3, 1.15192, 7.47191), (4, 1.51844, 15.62435)), 69),
    ("CF", "CF", "OS", "CF"): (((0, 0.0, 0.0), (1, -0.24435, 92.43661), (2, 0.0, 0.0), (3, -1.62316, 17.74497),
                                (4, -1.48353, -20.39374)), 75),
    ("OS", "CF", "CF", "F"): (((0, 0.0, 0.0), (1, 0.0, 0.0), (2, 0.0, 0.0), (3, 0.0, 3.74811), (4, 0.0, 0.0)), 81),
    ("OS", "CF", "CF", "OS"): (((0, 0.0, 5.19783), (1, 0.0, 0.0), (2, 0.0, -4.01572), (3, 0.0, -1.51607),
                                (4, 0.0, 0.0)), 87),
    ("OS", "CF", "CF", "CF"): (((0, 0.0, 3.99045), (1, 0.0, 0.0), (2, -0.22689, -3.62259), (3, 0.57596, 3.62301),
                                (4, 0.0, 0.0)), 93),
    ("F", "CF", "CF", "F"): (((0, 0.0, 0.0), (1, 0.0, -5.23), (2, 3.14159, 0.0), (3, 0.0, 0.523),
                              (4, 3.14159, 0.0)), 99),
    ("CF", "CF", "CF", "F"): (((0, 0.0, 0.0), (1, 0.0, 0.6276), (2, 3.14159, 0.0), (3, 0.0, 0.8368),
                               (4, 3.14159, 0.0)), 105),
    ("CT", "CF", "OS", "CF"): (((0, 0.0, 4.64621), (1, 0.22689, 32.67532), (2, 0.0, 0.0), (3, 1.0821, 9.25999),
                                (4, -1.67552, -15.34972)), 111),
    ("OS", "CF", "CT", "H"): (((0, 0.0, 0.0), (1, 0.0, 0.0), (2, 0.24435, 2.51701), (3, 0.19199, 3.59213),
                               (4, 0.0, 0.0)), 117),
    ("OS", "CF", "CT", "OH"): (((0, 0.0, 4.73135), (1, 0.0, 0.0), (2, 0.0, -4.02168), (3, 0.0, 0.0),
                                (4, 0.0, 0.0)), 123),
    ("F", "CF", "CT", "H"): (((0, 0.0, 0.0), (1, 0.0, 0.0), (2, 3.14159, 0.0), (3, 0.0, 0.65689),
                              (4, 3.14159, 0.0)), 129),
    ("F", "CF", "CT", "OH"): (((0, 0.0, 0.0), (1, 0.0, 0.0), (2, 3.14159, 0.0), (3, 0.0, 1.12968),
                               (4, 3.14159, 0.0)), 135),
    ("CF", "CT", "OH", "H"): (((0, 0.0, 0.0), (1, 0.0, 9.36798), (2, 3.14159, -4.5501), (3, 0.0, 0.0),
                               (4, 3.14159, 0.0)), 141),
    ("H", "CT", "OH", "H"): (((0, 0.0, 0.0), (1, 0.0, 0.0), (2, 3.14159, 0.0), (3, 0.0, 0.99579),
                              (4, 3.14159, 0.0)), 147),
}

#: FF-1g: which torsions a perfluoroether's C-C and C-O bonds get. ``black2017``: PFE.xml as it is (``PFE_DIHEDRALS``).
#: ``refit2026``: ``PFE_REFIT`` in place of five of them. Which one a molecule gets when nobody chose is these two lines and
#: ``default_pfe_torsions`` (Brandon's decision, docs/FORCEFIELDS.md): the refit for a perfluoroether, the published set for
#: every other molecule with such bonds.
PFE_TORSIONS_DEFAULT = "refit2026"
PFE_TORSIONS_PUBLISHED = "black2017"
#: the families of a perfluoroether's atoms: carbon, fluorine and ether O, nothing else (no type with an H is in them) ...
PFE_FAMILIES = frozenset({"pfpe", "perfluoroalkane"})
#: ... and the alkane type of a carbon with neither F nor H on it, bonded to four carbons: C(CF3)3 in a perfluoroether
BARE_CARBON = "opls_139"
PFE_TORSION_SETS = {
    "black2017": "Black et al. 2017's torsions as published (PFE.xml); in the whole force field the barriers of the bonds beside the O are 9 to 13 "
                 "kcal/mol, so a liquid keeps the conformers it starts with",
    "refit2026": "the torsions about the C-C and C-O bonds beside a perfluoroether O refitted to relaxed quantum chemistry scans, the same for +phi and "
                 "-phi (QuantaBench, FF-1g); no other parameter changed",
}
PFE_REFIT_QM = ("relaxed scans of CF3CF2CF2OCF3, CF3OCF2CF2OCF3, C2F5OC2F5 and CF3CF2OCF3 at wB97X-D3(BJ)/def2-TZVPP on GFN2-xTB geometries")
PFE_REFIT_WHY = ("Black et al. 2017's torsions about the bonds beside a perfluoroether O give barriers of 9 to 13 kcal/mol when all terms of the force field act "
                 "together, against 3 to 5 from quantum chemistry: these five were refitted (option ether_torsions=refit2026), everything else is as published")
#: OPLS V1..V4 in kJ/mol, by PFE.xml class (as ``HFE_DIHEDRALS``); fitted to ``PFE_REFIT_QM`` by scripts/ether_torsions.py (docs/FORCEFIELDS.md)
PFE_REFIT: dict[tuple[str, str, str, str], tuple[float, float, float, float]] = {
    ("OS", "CF", "CF", "F"): (0.0, 0.0, 1.491, 0.0),
    ("OS", "CF", "CF", "CF"): (6.981, 0.303, -3.814, 0.0),
    ("OS", "CF", "CF", "OS"): (14.101, 0.824, 1.388, 0.0),
    ("F", "CF", "OS", "CF"): (0.0, 0.0, 0.326, 0.0),
    ("CF", "CF", "OS", "CF"): (11.055, 2.134, -0.722, 0.0),
}


def default_pfe_torsions(types: Iterable[str]) -> str:
    """The torsion set of a molecule whose atoms have ``types`` (``PFAssignment.types``) when nobody chose one. Only a
    perfluoroether gets the refit: carbon, fluorine and ether O and nothing else. One C-H bond is enough for the published set, so
    a hydrofluoroether (HFE-7000) and a -CF2CH2OH end keep it, and so do a perfluoroether chain on an ionic head and a molecule
    with types from elsewhere."""
    have = {t: TYPES.get(t) for t in map(RT.plain, types)}
    ok = all(pt is not None and pt.element != "H" and (pt.family in PFE_FAMILIES or t == BARE_CARBON) for t, pt in have.items())
    return PFE_TORSIONS_DEFAULT if ok and any(pt.family == "pfpe" for pt in have.values()) else PFE_TORSIONS_PUBLISHED


def check_pfe_torsions(name: str | None, types: Iterable[str] = ()) -> str:
    """The perfluoroether torsion set ``name``, or a ValueError that lists the choices. None: ``default_pfe_torsions`` of the
    molecule's ``types``; without them the published set, because a torsion alone does not say what molecule it is in."""
    name = default_pfe_torsions(types) if name is None else name
    if name not in PFE_TORSION_SETS:
        raise ValueError(f"perfluoroether torsions {name!r}: choose {' or '.join(PFE_TORSION_SETS)}")
    return name


def pfe_class(t: str) -> str:
    """The PFE.xml class of a type: its own for pfpe_*; W&J perfluoro carbons CF, their F F; the TFE end group's
    CT/H/OH (PFE.xml types its Zdol -CH2OH with opls_160-165)."""
    pt = TYPES[t]
    if pt.pfe:
        return pt.pfe
    return {"opls_965": "F", "opls_164": "F", "opls_160": "CT", "opls_165": "H", "opls_162": "OH",
            "opls_163": "H"}.get(t, "CF" if t in PERFLUORO_CARBONS else "")


# --------------------------------------------------------------------------------------------- the typing
@dataclass
class PFAssignment:
    types: list[str]
    charges: list[float]
    charge_notes: dict[int, str] = field(default_factory=dict)     # atom index -> how its charge was derived
    families: set[str] = field(default_factory=set)
    junction: bool = False
    notes: list[str] = field(default_factory=list)


def _refuse(atom: Chem.Atom, why: str) -> PFTypingError:
    return PFTypingError(f"atom {atom.GetIdx()} ({atom.GetSymbol()}) {why}")


def _benzene_ring(atom: Chem.Atom) -> tuple[int, ...] | None:
    """The six-membered all-carbon aromatic ring of ``atom``, if it is in exactly one ring and that ring is one."""
    mol = atom.GetOwningMol()
    rings = [r for r in mol.GetRingInfo().AtomRings() if atom.GetIdx() in r]
    if len(rings) != 1 or len(rings[0]) != 6:
        return None
    r = rings[0]
    if all(mol.GetAtomWithIdx(i).GetSymbol() == "C" and mol.GetAtomWithIdx(i).GetIsAromatic() for i in r):
        return r
    return None


def _counts(atom: Chem.Atom) -> dict[str, int]:
    c: dict[str, int] = {}
    for n in atom.GetNeighbors():
        c[n.GetSymbol()] = c.get(n.GetSymbol(), 0) + 1
    return c


def _is_sp3_c(a: Chem.Atom) -> bool:
    return a.GetSymbol() == "C" and not a.GetIsAromatic() and a.GetDegree() == 4 and a.GetFormalCharge() == 0


def _n(a: Chem.Atom, sym: str) -> int:
    return sum(1 for n in a.GetNeighbors() if n.GetSymbol() == sym)


def _perfluoro_c(a: Chem.Atom) -> bool:
    """sp3 carbon with no H and at least one F, all other neighbours carbon or the heads handled here (S, C(=O)O-)."""
    return _is_sp3_c(a) and _n(a, "H") == 0 and _n(a, "F") >= 1 and all(
        n.GetSymbol() in ("C", "F", "S", "O") for n in a.GetNeighbors()) and _n(a, "O") == 0


def _ether_alkyl(c: Chem.Atom) -> bool:
    """CH3 or CH2 on an ether O whose next carbon, if any, is an alkyl one without fluorine or O, or a glyme's -CH2-O-."""
    nxt = [x for x in c.GetNeighbors() if x.GetSymbol() == "C"]
    if _n(c, "O") != 1 or _n(c, "H") + len(nxt) != 3 or _n(c, "H") not in (2, 3):
        return False
    return all(_is_sp3_c(x) and _n(x, "F") == 0 and all(y.GetSymbol() in ("C", "H", "O") for y in x.GetNeighbors())
               and all(o.GetDegree() == 2 and _n(o, "C") == 2 for o in x.GetNeighbors() if o.GetSymbol() == "O") for x in nxt)


def _hydro_c(a: Chem.Atom) -> bool:
    return _is_sp3_c(a) and _n(a, "F") == 0 and all(n.GetSymbol() in ("C", "H", "O") for n in a.GetNeighbors())


def _sulfonate_s(a: Chem.Atom) -> bool:
    if a.GetSymbol() != "S" or a.GetDegree() != 4:
        return False
    os_ = [n for n in a.GetNeighbors() if n.GetSymbol() == "O"]
    cs = [n for n in a.GetNeighbors() if n.GetSymbol() == "C"]
    return (len(os_) == 3 and len(cs) == 1 and all(o.GetDegree() == 1 for o in os_)
            and sum(o.GetFormalCharge() for o in os_) == -1)


def _carboxylate_c(a: Chem.Atom) -> bool:
    if a.GetSymbol() != "C" or a.GetDegree() != 3:
        return False
    os_ = [n for n in a.GetNeighbors() if n.GetSymbol() == "O"]
    return len(os_) == 2 and all(o.GetDegree() == 1 for o in os_) and sum(o.GetFormalCharge() for o in os_) == -1


def assign(mol: Chem.Mol) -> PFAssignment:
    """OPLS-AA/PF type and charge of every atom of ``mol`` (one molecule or ion, explicit hydrogens), or
    ``PFTypingError`` naming the first atom no source covers."""
    if any(a.GetTotalNumHs(includeNeighbors=False) > 0 for a in mol.GetAtoms() if a.GetSymbol() != "H"):
        raise PFTypingError("the molecule needs explicit hydrogens (Chem.AddHs)")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise PFTypingError("one molecule or ion at a time (the SMILES has several fragments)")
    n = mol.GetNumAtoms()
    types: list[str] = [""] * n
    notes: list[str] = []
    for a in mol.GetAtoms():
        if a.GetNumRadicalElectrons():
            raise _refuse(a, "is a radical")
        if a.GetSymbol() not in ("C", "H", "F", "O", "S", "Br", "Li", "Na", "K"):
            raise _refuse(a, "is not C, H, F, O, S or Br (no published OPLS-AA fluorinated-group parameters "
                             "for it are in this table)")
    for a in mol.GetAtoms():
        if a.GetSymbol() == "C" and _is_sp3_c(a) and _n(a, "H") and _n(a, "F"):
            carbons = [x for x in a.GetNeighbors() if x.GetSymbol() == "C"]
            mono = (_n(a, "F") == 1 and carbons and all(_hydro_c(x) and not x.GetIsAromatic() for x in carbons)
                    and all(x.GetSymbol() in ("C", "H", "F") for x in a.GetNeighbors()))
            if not mono:
                what = {2: "CHF2", 3: "?"}.get(_n(a, "F"), "CH2F/CHF next to a fluorinated, aromatic or hetero atom, "
                                                         "or CH3F")
                raise _refuse(a, f"is a partly fluorinated carbon ({what}): no published OPLS-AA type (CHF2 groups, "
                                 "as in omega-H telomers, HFCs and HFEs, need their own parameters)")
    if n == 1:
        a = mol.GetAtomWithIdx(0)
        if a.GetSymbol() in ION_TYPES and a.GetFormalCharge() == 1:
            t = ION_TYPES[a.GetSymbol()]
            return PFAssignment([t], [1.0], families={"ion"})
        raise _refuse(a, "is a single atom that is not Li+, Na+ or K+")

    # 1. anion heads (CL&P): sulfonate on a fluorinated carbon, carboxylate on CF3
    for a in mol.GetAtoms():
        if a.GetSymbol() == "S":
            if not _sulfonate_s(a):
                raise _refuse(a, "is S outside a sulfonate anion (sulfonyl fluorides, sulfonamides, sulfonic acids "
                                 "and sulfones have no published OPLS-AA fluorinated parameters here)")
            c = next(x for x in a.GetNeighbors() if x.GetSymbol() == "C")
            if not (_is_sp3_c(c) and _n(c, "H") == 0 and _n(c, "F") in (2, 3)):
                raise _refuse(a, "is a sulfonate whose carbon is not CF3 or CF2 (CL&P covers CF3SO3- and "
                                 "perfluoroalkanesulfonyl only)")
            types[a.GetIdx()] = "clp_SBT"
            for o in a.GetNeighbors():
                if o.GetSymbol() == "O":
                    types[o.GetIdx()] = "clp_OTF"
            if _n(c, "F") == 3:
                types[c.GetIdx()] = "clp_CBT"
            else:
                other = [x for x in c.GetNeighbors() if x.GetSymbol() == "C"]
                if len(other) != 1 or not _perfluoro_c(other[0]):
                    raise _refuse(c, "is the CF2 of a sulfonate not bonded to a perfluoroalkyl carbon")
                types[c.GetIdx()] = "clp_C1F"
            for f in c.GetNeighbors():
                if f.GetSymbol() == "F":
                    types[f.GetIdx()] = "clp_F1"
        elif a.GetSymbol() == "C" and _carboxylate_c(a):
            c = next(x for x in a.GetNeighbors() if x.GetSymbol() == "C") if _n(a, "C") == 1 else None
            if c is None or not (_is_sp3_c(c) and _n(c, "F") == 3):
                raise _refuse(a, "is a carboxylate not on a CF3 group (CL&P has trifluoroacetate only; a longer "
                                 "perfluoroalkanoate's alpha-CF2 has no published type)")
            types[a.GetIdx()] = "clp_CO2"
            for o in a.GetNeighbors():
                if o.GetSymbol() == "O":
                    types[o.GetIdx()] = "clp_O2F"
            types[c.GetIdx()] = "clp_CFA"
            for f in c.GetNeighbors():
                if f.GetSymbol() == "F":
                    types[f.GetIdx()] = "clp_FFA"

    # 2a. perfluoroethers (Black et al. 2017): an ether O between two perfluorinated sp3 carbons
    for a in mol.GetAtoms():
        if a.GetSymbol() != "O" or types[a.GetIdx()] or a.GetDegree() != 2 or a.GetFormalCharge():
            continue
        cs = [x for x in a.GetNeighbors() if x.GetSymbol() == "C"]
        if len(cs) != 2 or not all(_is_sp3_c(x) and _n(x, "H") == 0 and _n(x, "F") >= 1 for x in cs):
            continue
        if a.IsInRing():
            raise _refuse(a, "is a ring ether O between fluorinated carbons (Black et al.'s parameters are for "
                             "open-chain perfluoroethers; epoxides and cyclic ethers are not covered)")
        types[a.GetIdx()] = "pfpe_180"
    for a in mol.GetAtoms():                              # ethers with one or two alkyl sides
        if a.GetSymbol() != "O" or types[a.GetIdx()] or a.GetDegree() != 2 or a.GetFormalCharge() or a.IsInRing():
            continue
        cs = [x for x in a.GetNeighbors() if _is_sp3_c(x)]
        alkyl = [x for x in cs if _ether_alkyl(x)]
        fluoro = [x for x in cs if _n(x, "H") == 0 and _n(x, "F") >= 1 and _n(x, "O") == 1
                  and all(y.GetSymbol() in ("F", "O") or _perfluoro_c(y) for y in x.GetNeighbors())]
        if len(alkyl) + len(fluoro) != 2 or not alkyl:
            continue
        types[a.GetIdx()] = HFE_O if fluoro else "opls_180"
        for c in alkyl:
            types[c.GetIdx()] = {3: "opls_181", 2: "opls_182"}[_n(c, "H")]
            for h in c.GetNeighbors():
                if h.GetSymbol() == "H":
                    types[h.GetIdx()] = "opls_185"
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or types[a.GetIdx()]:
            continue
        ether = [x for x in a.GetNeighbors() if types[x.GetIdx()] in ("pfpe_180", HFE_O)]
        if not ether:
            continue
        nf, no = _n(a, "F"), len(ether)
        eidx = {x.GetIdx() for x in ether}
        other = [x for x in a.GetNeighbors() if x.GetSymbol() != "F" and x.GetIdx() not in eidx]
        if any(x.GetSymbol() != "C" for x in other) or _n(a, "O") != no:
            raise _refuse(a, "is a perfluoroether carbon with a neighbour other than C, F or ether O")
        ch2oh = [x for x in other if _n(x, "H") == 2 and _n(x, "O") == 1 and _n(x, "C") == 1]
        if nf == 3 and no == 1:
            types[a.GetIdx()] = "pfpe_181"
        elif nf == 2 and no == 2:
            types[a.GetIdx()] = "pfpe_189"
        elif nf == 2 and no == 1 and len(other) == 1:
            types[a.GetIdx()] = "pfpe_161" if ch2oh else "pfpe_139"
        elif nf == 1 and no == 1 and len(other) == 2:
            types[a.GetIdx()] = "pfpe_141"
        else:
            raise _refuse(a, f"is a perfluoroether carbon with {nf} F and {no} ether O: not one of Black et al.'s "
                             "types (CF3-O, O-CF2-O, CF2(O)C, CF(O)C2)")
        for f in a.GetNeighbors():
            if f.GetSymbol() == "F":
                types[f.GetIdx()] = "opls_164" if types[a.GetIdx()] == "pfpe_161" else "pfpe_965"

    # 2b. alcohols: hydrocarbon (OPLS-AA) or the TFE / Silva -CF2CH2OH segment (or Black et al.'s Zdol end)
    for a in mol.GetAtoms():
        if a.GetSymbol() != "O" or types[a.GetIdx()]:
            continue
        if a.GetFormalCharge() != 0 or a.GetDegree() != 2 or _n(a, "H") != 1 or _n(a, "C") != 1:
            raise _refuse(a, "is O outside an alcohol, an open-chain ether R-O-R or R-O-CFn, a sulfonate or a carboxylate (esters, carbonyls and "
                             "acids with fluorinated neighbours, ring and aryl ethers, and ethers with a CHF or CH2CF3 group at the O have no published "
                             "OPLS-AA parameters here)")
        c = next(x for x in a.GetNeighbors() if x.GetSymbol() == "C")
        h = next(x for x in a.GetNeighbors() if x.GetSymbol() == "H")
        if not _is_sp3_c(c) or _n(c, "F") or _n(c, "O") != 1:
            raise _refuse(a, "is an OH on a carbon that is not a plain sp3 C (gem-diols, fluorinated or aromatic "
                             "C-OH are not covered)")
        fl = [x for x in c.GetNeighbors() if x.GetSymbol() == "C" and _n(x, "F") >= 2 and _n(x, "H") == 0]
        if fl:
            if _n(c, "H") != 2 or len(fl) != 1 or _n(c, "C") != 1:
                raise _refuse(c, "is a C-OH next to a fluorinated carbon that is not -CF2CH2OH or CF3CH2OH (Silva "
                                 "et al. 2016's recipe covers 1H,1H-perfluoroalcohols only)")
            cf = fl[0]
            nf = _n(cf, "F")
            types[c.GetIdx()], types[a.GetIdx()], types[h.GetIdx()] = "opls_160", "opls_162", "opls_163"
            for x in c.GetNeighbors():
                if x.GetSymbol() == "H":
                    types[x.GetIdx()] = "opls_165"
            if types[cf.GetIdx()] == "pfpe_161":           # Black et al.'s Zdol end group: published as a whole
                continue
            if nf == 3:
                types[cf.GetIdx()] = "opls_161"
            elif nf == 2:
                rest = [x for x in cf.GetNeighbors() if x.GetSymbol() == "C" and x.GetIdx() != c.GetIdx()]
                if len(rest) != 1 or not _perfluoro_c(rest[0]):
                    raise _refuse(cf, "is the CF2 of -CF2CH2OH not bonded to a perfluoroalkyl carbon")
                types[cf.GetIdx()] = SILVA_CF2
            else:
                raise _refuse(cf, "is a CF next to CH2OH (Silva et al. 2016 covers linear CF3(CF2)nCH2OH)")
            for x in cf.GetNeighbors():
                if x.GetSymbol() == "F":
                    types[x.GetIdx()] = "opls_164"
        else:
            nh = _n(c, "H")
            types[c.GetIdx()] = {3: "opls_157", 2: "opls_157", 1: "opls_158", 0: "opls_159"}[nh]
            if nh == 3:
                raise _refuse(c, "is methanol's carbon (OPLS-AA's methanol H type opls_156 is not in this table)")
            if any(x.GetIsAromatic() for x in c.GetNeighbors()):
                raise _refuse(c, "is a benzylic C-OH (not in this table)")
            types[a.GetIdx()], types[h.GetIdx()] = "opls_154", "opls_155"

    # 3. aromatic rings
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or not a.GetIsAromatic() or types[a.GetIdx()]:
            continue
        ring = _benzene_ring(a)
        if ring is None or a.GetDegree() != 3 or a.GetFormalCharge():
            raise _refuse(a, "is aromatic but not in a single benzene ring (fused and heteroaromatic rings are "
                             "not covered)")
        subst = [x for x in a.GetNeighbors() if x.GetIdx() not in ring]
        if len(subst) != 1:
            raise _refuse(a, "is a ring carbon with two ring bonds out of its ring")
        s = subst[0]
        sym = s.GetSymbol()
        if sym == "H":
            types[a.GetIdx()] = "opls_145"
        elif sym == "Br":
            types[a.GetIdx()] = "opls_729"
        elif sym == "C" and _is_sp3_c(s) and _n(s, "F") == 3:
            types[a.GetIdx()] = "opls_724"
        elif sym == "C" and _is_sp3_c(s) and _n(s, "F") == 0 and _n(s, "H") in (2, 3):
            types[a.GetIdx()] = "opls_145"            # OPLS-AA: the ipso C of toluene / ethylbenzene is opls_145
        elif sym == "F":
            types[a.GetIdx()] = "F?"                   # decided below, from its ring neighbours
        else:
            raise _refuse(a, f"is a ring carbon bonded to {sym} (only H, F, Br, CF3, CH3, CH2R substituents)")
    for a in mol.GetAtoms():
        if types[a.GetIdx()] != "F?":
            continue
        ring = _benzene_ring(a)
        rn = [x for x in a.GetNeighbors() if x.GetIdx() in ring]
        kinds = [("F" if any(y.GetSymbol() == "F" for y in x.GetNeighbors()) else types[x.GetIdx()]) for x in rn]
        if kinds == ["F", "F"]:
            types[a.GetIdx()] = "opls_720"
        elif sorted(kinds) == ["F", "opls_145"]:
            types[a.GetIdx()] = "opls_727"
        elif kinds == ["opls_145", "opls_145"]:
            types[a.GetIdx()] = "opls_718"
        else:
            raise _refuse(a, f"is a ring C(F) next to {' and '.join(kinds)} (no published type for that pattern)")
    for a in mol.GetAtoms():
        if types[a.GetIdx()] == "F?":
            raise _refuse(a, "ring C(F) left untyped")  # pragma: no cover

    # 4. sp3 carbons
    for a in mol.GetAtoms():
        if a.GetSymbol() != "C" or types[a.GetIdx()]:
            continue
        if not _is_sp3_c(a):
            raise _refuse(a, "is an sp2/sp carbon outside a benzene ring or a carboxylate (alkenes, carbonyls, "
                             "nitriles: not covered)")
        cnt = _counts(a)
        if any(s not in ("C", "H", "F") for s in cnt):
            raise _refuse(a, f"is an sp3 carbon bonded to {', '.join(s for s in cnt if s not in ('C', 'H', 'F'))}")
        nh, nf, nc = cnt.get("H", 0), cnt.get("F", 0), cnt.get("C", 0)
        carbons = [x for x in a.GetNeighbors() if x.GetSymbol() == "C"]
        on_ring = [x for x in carbons if x.GetIsAromatic()]
        if nf == 0:
            if on_ring:
                if len(on_ring) > 1 or nh not in (2, 3):
                    raise _refuse(a, "is an alkyl carbon on two rings or a ring CH/C (not covered)")
                types[a.GetIdx()] = "opls_148" if nh == 3 else "opls_149"
                continue
            types[a.GetIdx()] = {3: "opls_135", 2: "opls_136", 1: "opls_137", 4: "opls_138", 0: "opls_139"}[nh]
            continue
        if nh and nf:
            if nf == 1 and all(_hydro_c(x) and not x.GetIsAromatic() for x in carbons) and nc >= 1:
                types[a.GetIdx()] = {1: "opls_957", 2: "opls_959"}.get(nc, "")
                if not types[a.GetIdx()]:
                    raise _refuse(a, "is an alkyl fluoride carbon of an unexpected shape")  # pragma: no cover
                continue
            what = "CHF2" if nf == 2 else ("CH2F/CHF next to a fluorinated or aromatic carbon" if nf == 1 else "CHF")
            raise _refuse(a, f"is a partly fluorinated carbon ({what}): no published OPLS-AA type (CHF2 groups, "
                             "e.g. omega-H telomers, HFCs and HFEs, need their own parameters)")
        # nh == 0 and nf >= 1: a perfluorinated carbon
        if nf == 1 and nc == 3 and all(_hydro_c(x) and not x.GetIsAromatic() for x in carbons):
            types[a.GetIdx()] = "opls_960"
            continue
        if on_ring:
            if nf == 3 and nc == 1:
                types[a.GetIdx()] = "opls_725"
                continue
            raise _refuse(a, "is a fluorinated carbon on a benzene ring other than CF3")
        pf_nbrs = [x for x in carbons if _perfluoro_c(x) or types[x.GetIdx()] in ("clp_C1F", "clp_CBT", "clp_CFA",
                                                                                     "opls_161", SILVA_CF2,
                                                                                     *PFPE_CARBONS)]
        if nf in (1, 2) and not pf_nbrs:
            raise _refuse(a, f"is a CF{'2' if nf == 2 else ''} with no perfluorinated carbon neighbour (a gem-"
                             "difluoride or isolated CF inside a hydrocarbon: W&J and Pádua cover perfluoro blocks)")
        types[a.GetIdx()] = {3: "opls_961", 2: "opls_962", 1: "opls_963", 4: "opls_964"}[nf]

    # 5. H, F, Br on their hosts
    for a in mol.GetAtoms():
        if types[a.GetIdx()]:
            continue
        sym = a.GetSymbol()
        nb = a.GetNeighbors()
        if sym in ("H", "F", "Br") and len(nb) != 1:
            raise _refuse(a, "is not bonded to exactly one atom")
        host = types[nb[0].GetIdx()] if nb else ""
        if sym == "H":
            if nb[0].GetSymbol() != "C":
                raise _refuse(a, "is an H not on carbon")  # pragma: no cover (O-H handled above)
            types[a.GetIdx()] = {"opls_145": "opls_146", "opls_957": "opls_958", "opls_959": "opls_958"}.get(
                host, "opls_140")
        elif sym == "F":
            t = {"opls_718": "opls_719", "opls_720": "opls_721", "opls_727": "opls_728", "opls_725": "opls_726",
                 **{c: "pfpe_965" for c in PFPE_CARBONS - {"pfpe_161"}}, "pfpe_161": "opls_164",
                 "opls_957": "opls_956", "opls_959": "opls_956", "opls_960": "opls_956"}.get(host)
            if t is None and host in PERFLUORO_CARBONS:
                t = "opls_965"
            if t is None:
                raise _refuse(a, f"is an F on {host or nb[0].GetSymbol()} (no F type for that host)")
            types[a.GetIdx()] = t
        elif sym == "Br":
            if host != "opls_729":
                raise _refuse(a, "is a Br not on a benzene ring (alkyl bromides are not in this table)")
            types[a.GetIdx()] = "opls_730"
        else:
            raise _refuse(a, "left untyped")  # pragma: no cover

    # 6. charges
    charges = [0.0] * n
    charge_notes: dict[int, str] = {}
    for i, t in enumerate(types):
        q = TYPES[t].charge
        if q is not None:
            charges[i] = q
    for i, t in enumerate(types):
        if t == SILVA_CF2:
            a = mol.GetAtomWithIdx(i)
            ch2 = next(x for x in a.GetNeighbors() if types[x.GetIdx()] == "opls_160")
            seg = [x.GetIdx() for x in a.GetNeighbors() if x.GetSymbol() == "F"]
            seg += [ch2.GetIdx()] + [x.GetIdx() for x in ch2.GetNeighbors() if x.GetIdx() != i]
            o = next(x for x in ch2.GetNeighbors() if x.GetSymbol() == "O")
            seg += [x.GetIdx() for x in o.GetNeighbors() if x.GetSymbol() == "H"]
            charges[i] = round(-sum(charges[j] for j in seg), 6)
            charge_notes[i] = f"{charges[i]:+.3f} e, {SILVA_RULE}"
    total = sum(charges)
    formal = Chem.GetFormalCharge(mol)
    if abs(total - formal) > 1e-6:
        raise PFTypingError(f"the published charges of these types sum to {total:+.4f} e, not the formal charge "
                            f"{formal:+d}: the groups do not combine into a neutral (or -1) molecule without "
                            "redistributing charge, which this table does not do")
    fam = {TYPES[t].family for t in types}
    junction = any(
        ((types[b.GetBeginAtomIdx()] in PERFLUORO_CARBONS | {"opls_161", SILVA_CF2}) and
         _hydro_c(b.GetEndAtom()) and types[b.GetEndAtomIdx()] not in ("opls_160",)) or
        ((types[b.GetEndAtomIdx()] in PERFLUORO_CARBONS | {"opls_161", SILVA_CF2}) and
         _hydro_c(b.GetBeginAtom()) and types[b.GetBeginAtomIdx()] not in ("opls_160",))
        for b in mol.GetBonds())
    if any(t in PERFLUORO_CARBONS for t in types) and mol.GetRingInfo().NumRings() and "aromatic" not in fam:
        notes.append("a ring of perfluoro carbons: Watkins & Jorgensen fitted linear chains (their Table 6 also "
                     "tests c-C4F8 and c-C5F10)")
    return PFAssignment(types, charges, charge_notes, fam, junction, notes)


# ---------------------------------------------------------------------------------------- the recipes
#: published recipes: (families the molecule's types may come from, needs a junction?, label, reference keys)
RECIPES: list[tuple[frozenset[str], bool | None, str, tuple[str, ...]]] = [
    (frozenset({"alkane"}), False, "OPLS-AA alkanes (Jorgensen et al. 1996)", ("jorgensen1996",)),
    (frozenset({"perfluoroalkane"}), False, "OPLS-AA perfluoroalkanes (Watkins & Jorgensen 2001; liquid density "
     "and ΔHvap in their Table 6, σ in Tsige & Grest 2008)", ("watkins2001",)),
    (frozenset({"aromatic"}), False, "OPLS-AA benzene and its F/CF3/CH3/Br derivatives (GROMACS oplsaa.ff; the "
     "fluorinated ring types were added for Caleman et al. 2012's liquid benchmark)", ("jorgensen1996", "caleman2012")),
    (frozenset({"aromatic", "alkane"}), False, "OPLS-AA alkylbenzenes (GROMACS oplsaa.ff)", ("jorgensen1996",)),
    (frozenset({"alcohol", "alkane"}), False, "OPLS-AA alcohols (Jorgensen et al. 1996)", ("jorgensen1996",)),
    (frozenset({"alkyl_fluoride", "alkane"}), False, "OPLS-AA monoalkyl fluorides (opls_956-960; GROMACS marks "
     "them tentative)", ("jorgensen1996",)),
    (frozenset({"perfluoroalkane", "alkane"}), True, "semifluorinated alkane: W&J 2001 + OPLS-AA with Pádua 2002's "
     "junction torsions (as Pierce et al. 2008 and the Lisbon group; Pierce's 25 % weaker H-F Lennard-Jones cross "
     "term is NOT applied: global geometric mixing)", ("watkins2001", "padua2002")),
    (frozenset({"tfe"}), False, "OPLS-AA 2,2,2-trifluoroethanol (opls_160-165)", ("silva2016",)),
    (frozenset({"tfe", "perfluoroalkane"}), None, "1H,1H-perfluoroalcohol: Silva et al. 2016 (W&J tail, TFE "
     "parameters for -CF2CH2OH, Pádua's junction torsions; liquid density within 2 %)", ("silva2016",)),
    (frozenset({"pfpe"}), False, "perfluoropolyether: Black et al. 2017 (OPLS-AA-based PFPE; density within "
     "0.02 g/cm³, ΔHvap within 0.3 kcal/mol)", ("black2017",)),
    (frozenset({"pfpe", "perfluoroalkane"}), False, "perfluoroether: Black et al. 2017's ether groups with W&J "
     "perfluoroalkyl chains (their model's CFn are W&J's); a C-C-C-C torsion through an O-bonded carbon takes W&J's",
     ("black2017", "watkins2001")),
    (frozenset({"pfpe", "tfe"}), False, "perfluoropolyether alcohol (Zdol end group): Black et al. 2017",
     ("black2017",)),
    (frozenset({"pfpe", "tfe", "perfluoroalkane"}), False, "perfluoropolyether alcohol (Zdol end group) with W&J "
     "chains: Black et al. 2017", ("black2017", "watkins2001")),
    (frozenset({"ether"}), False, "OPLS-AA ethers (Jorgensen et al. 1996)", ("ethers_si",)),
    (frozenset({"ether", "alkane"}), False, "OPLS-AA ethers (Jorgensen et al. 1996)", ("ethers_si",)),
    (frozenset({"sulfonate"}), False, "CL&P triflate anion (Canongia Lopes & Pádua 2004)", ("clp2004",)),
    (frozenset({"sulfonate", "perfluoroalkane"}), False, "perfluoroalkanesulfonate anion: W&J chain + CL&P's "
     "perfluoroalkanesulfonyl head (the combination Damião et al. 2023 describe; their own files not checked)",
     ("watkins2001", "shimizu2010", "clp2004")),
    (frozenset({"carboxylate"}), False, "CL&P trifluoroacetate anion", ("clp_tfa",)),
    (frozenset({"ion"}), False, "OPLS-AA monatomic cation (Åqvist 1990)", ("aqvist1990",)),
]


def recipe_of(asg: PFAssignment) -> tuple[str, str]:
    """(tier, recipe): tier "published" when the molecule follows a published recipe, "composed" when it combines
    published groups no paper combined (each term still from a source)."""
    for fams, junction, label, _refs in RECIPES:
        if asg.families == set(fams) and (junction is None or junction == asg.junction):
            return "published", label
    if "hfe" in asg.families and asg.families <= {"hfe", "ether", "pfpe", "perfluoroalkane", "alkane"}:
        return "transferred", ("hydrofluoroether: OPLS-AA's ether and alkyl groups on one side of the O, Black et al. 2017's perfluoroether and W&J's "
                               "perfluoroalkyl chain on the other")
    return "composed", ("combines " + ", ".join(sorted(asg.families)) + " groups (every type and term from a "
                        "published table, the combination not validated as such)")


# ------------------------------------------------------------------------------------------- bonded terms
@dataclass(frozen=True)
class Term:
    """One bonded type in LAMMPS ``real`` units: style, coefficients, label and source."""

    style: str
    coeffs: tuple[float, ...]
    label: str
    source: str
    transfer: str = ""          # non-empty: the term is a labelled transfer (what was read as what, and why)


def _gmx_bt(t: str) -> str:
    return TYPES[t].btype


def _clp(t: str) -> str:
    return TYPES[t].clp


def _lookup(table: dict, key: tuple[str, ...], wildcards: bool = False):
    for cand in (key, key[::-1]):
        if cand in table:
            return cand
    if wildcards and len(key) == 4:
        for cand in ((key[0], key[1], key[2], "X"), ("X", key[1], key[2], key[3]), (key[3], key[2], key[1], "X"),
                     ("X", key[2], key[1], key[0]), ("X", key[1], key[2], "X"), ("X", key[2], key[1], "X")):
            if cand in table:
                return cand
    return None


def _touches_clp(types: tuple[str, ...]) -> bool:
    return any(t.startswith("clp_") for t in types)


def _touches_pfe(types: tuple[str, ...]) -> bool:
    return any(t.startswith("pfpe_") for t in types)


def _pfe_key(types: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(pfe_class(t) for t in types)


def pfe_torsion(terms: tuple[tuple[int, float, float], ...], label: str, line: int) -> Term:
    """A PFE.xml torsion (k [1 + cos(nφ - phase)], kJ/mol) as LAMMPS ``opls`` V1..V4 when every phase is OPLS's
    (0 for odd n, π for even n: V_n = 2k), else as ``fourier`` (K = k, n, d = phase in degrees), kcal/mol. The
    periodicity-0 terms are constants and are dropped."""
    live = [(n, ph, k) for n, ph, k in terms if n > 0 and k != 0.0]
    src = f"PFE.xml line {line} (Black et al. 2017)"
    if all(abs(ph - (0.0 if n % 2 else math.pi)) < 1e-4 and n <= 4 for n, ph, k in live):
        v = [0.0, 0.0, 0.0, 0.0]
        for n, _ph, k in live:
            v[n - 1] = 2.0 * k / KJ_PER_KCAL
        return Term("opls", tuple(x + 0.0 for x in v), label, src)
    flat: list[float] = []
    for n, ph, k in live:
        flat += [k / KJ_PER_KCAL, float(n), math.degrees(ph)]
    return Term("fourier", tuple(flat), label, src)


def opls_to_fourier(v: tuple[float, ...]) -> tuple[float, ...]:
    """OPLS V1..V4 (E = ½V1(1+cos φ) + ½V2(1-cos 2φ) + ½V3(1+cos 3φ) + ½V4(1-cos 4φ)) as fourier K, n, d terms
    (E = Σ K [1 + cos(nφ - d)]): K = V/2, d = 0° for odd n and 180° for even n. Exact."""
    flat: list[float] = []
    for n, vn in enumerate(v, start=1):
        if vn != 0.0:
            flat += [vn / 2.0, float(n), 0.0 if n % 2 else 180.0]
    return tuple(flat) if flat else (0.0, 1.0, 0.0)


def _junction_term(types: tuple[str, ...]) -> bool:
    fl = any(_clp(t) == "CF" for t in types if TYPES[t].family in ("perfluoroalkane", "tfe"))
    hy = any(_clp(t) == "CT" for t in types if TYPES[t].element == "C")
    return fl and hy


def _ether_line(key: tuple[str, ...]) -> str:
    return f"OPLS-AA's ethers, {'-'.join(key)} in the parameter file {ETHERS_SI}"


def bond_parameters(a: str, b: str) -> Term:
    if _touches_pfe((a, b)):
        k = _lookup(PFE_BONDS, _pfe_key((a, b)))
        if k:
            r0, kk, line = PFE_BONDS[k]
            return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL / 100.0, r0 * 10.0), "pfe " + "-".join(k),
                        f"PFE.xml line {line} (Black et al. 2017)")
    if _touches_clp((a, b)):
        k = _lookup(CLP_BONDS, (_clp(a), _clp(b)))
        if k:
            r0, kk, line = CLP_BONDS[k]
            return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, r0), "clp " + "-".join(k), f"CL&P il.ff line {line}")
    k = _lookup(GMX_BONDS, (_gmx_bt(a), _gmx_bt(b)))
    if k:
        b0, kb, line, c = GMX_BONDS[k]
        return Term("harmonic", (kb / 2.0 / KJ_PER_KCAL / 100.0, b0 * 10.0), "-".join(k),
                    f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({c})")
    k = _lookup(ETHER_BONDS, (_gmx_bt(a), _gmx_bt(b)))
    if k:
        b0, kb = ETHER_BONDS[k]
        return Term("harmonic", (kb / 2.0 / KJ_PER_KCAL / 100.0, b0 * 10.0), "-".join(k), _ether_line(k))
    raise PFTypingError(f"no published bond parameters for {a}-{b}")


def angle_parameters(a: str, b: str, c: str) -> Term:
    if b == HFE_O:
        th, kk = HFE_ANGLE
        return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, th), "hfe CT-OS-CF", f"fitted to {HFE_QM}; the constant as PFE.xml line 47 and {_ether_line(('CT', 'OS', 'CT'))}",
                    transfer=HFE_WHY)
    if _touches_pfe((a, b, c)):
        k = _lookup(PFE_ANGLES, _pfe_key((a, b, c)))
        if k:
            th, kk, line = PFE_ANGLES[k]
            return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, math.degrees(th)), "pfe " + "-".join(k),
                        f"PFE.xml line {line} (Black et al. 2017)")
    if _touches_clp((a, b, c)):
        k = _lookup(CLP_ANGLES, (_clp(a), _clp(b), _clp(c)))
        if k:
            th, kk, line = CLP_ANGLES[k]
            return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, th), "clp " + "-".join(k), f"CL&P il.ff line {line}")
    k = _lookup(GMX_ANGLES, (_gmx_bt(a), _gmx_bt(b), _gmx_bt(c)))
    if k:
        th, kk, line, cm = GMX_ANGLES[k]
        return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, th), "-".join(k),
                    f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({cm})")
    if _junction_term((a, b, c)):
        k = _lookup(CLP_ANGLES, (_clp(a), _clp(b), _clp(c)))
        if k:
            th, kk, line = CLP_ANGLES[k]
            return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, th), "clp " + "-".join(k),
                        f"CL&P il.ff line {line} (fluoroalkyl junction, W&J 2001 / Pádua 2002)")
    k = _lookup(ETHER_ANGLES, (_gmx_bt(a), _gmx_bt(b), _gmx_bt(c)))
    if k:
        th, kk = ETHER_ANGLES[k]
        return Term("harmonic", (kk / 2.0 / KJ_PER_KCAL, th), "-".join(k), _ether_line(k))
    raise PFTypingError(f"no published angle parameters for {a}-{b}-{c}")


def _opls(v_kj: tuple[float, ...]) -> tuple[float, float, float, float]:
    return tuple(x / KJ_PER_KCAL + 0.0 for x in v_kj)   # type: ignore[return-value]


def dihedral_parameters(a: str, b: str, c: str, d: str, fccf: str = O.FCCF_DEFAULT, ether: str | None = None) -> Term:
    """The proper dihedral a-b-c-d (type names), looked up in this order (``fccf``: the F-C-C-F torsion option,
    ``md.oplsaa.FCCF_TORSIONS``; with "wj2001" step 5's GROMACS F-CT-CT-F becomes Watkins & Jorgensen's own term,
    which steps 0 and 1 already give; ``ether``: the perfluoroether torsion set, ``PFE_TORSION_SETS``; None is the published
    one, whatever the molecule, because its default is ``type_oplsaa_pf``'s to choose: ``default_pfe_torsions``):

    0. a term touching a perfluoroether atom (pfpe_*): Black et al.'s PFE.xml by class, or with ``ether="refit2026"`` the
       refit of ``PFE_REFIT`` for the five terms it holds (label "pfe-refit ...");
    1. a term touching a CL&P anion head: CL&P by class;
    2. four W&J perfluoroalkyl carbons: Watkins & Jorgensen's C-C-C-C torsion (as ``md.oplsaa``; also through the
       CF2 of Silva's -CF2CH2OH and the O-bonded carbons of a perfluoroether, which have no C-C-C-C term of their own);
    3. a GROMACS term that names the TFE bond type CT_4 (Duffy's trifluoroethanol terms);
    4. a fluoroalkyl / hydrocarbon junction: Pádua 2002's terms from CL&P, by class;
    5. GROMACS by bond type (exact, then X wildcards), as GROMACS itself looks it up.
    """
    tt = (a, b, c, d)
    if HFE_O in (b, c):                                    # across the O of a hydrofluoroether
        c2, end, alkyl = (c, d, a) if b == HFE_O else (b, a, d)
        nf = HFE_CARBONS.get(c2)
        if nf and (nf, pfe_class(end) or _gmx_bt(end)) in HFE_DIHEDRALS and _gmx_bt(alkyl) == "CT":
            to = pfe_class(end) or _gmx_bt(end)
            return Term("opls", _opls(HFE_DIHEDRALS[nf, to]), f"hfe CT-OS-CF{nf}-{to}", f"fitted to {HFE_QM} (docs/FORCEFIELDS.md)",
                        transfer=HFE_WHY)
        if end not in HFE_CARBONS and alkyl in HFE_CARBONS and _gmx_bt(c2) == "CT" and (to := _gmx_bt(end)) in HFE_ALKYL_DIHEDRALS:
            return Term("opls", _opls(HFE_ALKYL_DIHEDRALS[to]), f"hfe {to}-CT-OS-CF", f"fitted to {HFE_QM} (docs/FORCEFIELDS.md)", transfer=HFE_WHY)
    if _touches_pfe(tt):
        k = _lookup(PFE_DIHEDRALS, _pfe_key(tt))
        if k:
            terms, line = PFE_DIHEDRALS[k]
            if check_pfe_torsions(ether) == "refit2026" and k in PFE_REFIT:
                return Term("opls", _opls(PFE_REFIT[k]), "pfe-refit " + "-".join(k),
                            f"fitted to {PFE_REFIT_QM} (docs/FORCEFIELDS.md, FF-1g); replaces PFE.xml line {line}", transfer=PFE_REFIT_WHY)
            return pfe_torsion(terms, "pfe " + "-".join(k), line)
    if _touches_clp(tt):
        k = _lookup(CLP_DIHEDRALS, tuple(_clp(t) for t in tt))
        if k:
            v, line = CLP_DIHEDRALS[k]
            return Term("opls", _opls(v), "clp " + "-".join(k), f"CL&P il.ff line {line}")
    if set(tt) <= WJ_CCCC:
        label, v, src = O.dihedral_parameters(*(("opls_962" if t not in PERFLUORO_CARBONS else t) for t in tt))
        return Term("opls", tuple(v), label, src)
    bts = tuple(_gmx_bt(t) for t in tt)
    if "CT_4" in bts:
        k = _lookup(GMX_DIHEDRALS, bts)
        if k:
            rb, line, cm = GMX_DIHEDRALS[k]
            return Term("opls", O.rb_to_opls(rb), "-".join(k), f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({cm})")
    if _junction_term(tt):
        k = _lookup(CLP_DIHEDRALS, tuple(_clp(t) for t in tt))
        if k and line_is_junction(CLP_DIHEDRALS[k][1]):
            v, line = CLP_DIHEDRALS[k]
            return Term("opls", _opls(v), "padua " + "-".join(k),
                        f"CL&P il.ff line {line} (fluoroalkyl/hydrocarbon junction, Pádua 2002)")
    if O.check_fccf(fccf) == "wj2001" and bts == ("F", "CT", "CT", "F"):
        label, v, src = O.wj2001_fccf()
        return Term("opls", v, label, src)
    k = _lookup(GMX_DIHEDRALS, bts, wildcards=True)
    if k:
        rb, line, cm = GMX_DIHEDRALS[k]
        return Term("opls", O.rb_to_opls(rb), "-".join(k), f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({cm})")
    k = _lookup(ETHER_DIHEDRALS, bts)
    if k:
        return Term("opls", O.rb_to_opls(ETHER_DIHEDRALS[k]), "-".join(k), _ether_line(k))
    if bts in (("CT", "CT", "CT", "OS"), ("OS", "CT", "CT", "CT")):      # GROMACS gives the alcohols' line for "alcohols, ethers AA"
        rb, line, cm = GMX_DIHEDRALS[("CT", "CT", "CT", "OH")]
        return Term("opls", O.rb_to_opls(rb), "CT-CT-CT-OS", f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({cm})")
    if "CT_4" in bts:
        plain = tuple("CT" if x == "CT_4" else x for x in bts)
        k = _lookup(GMX_DIHEDRALS, plain, wildcards=True)
        if k:
            rb, line, cm = GMX_DIHEDRALS[k]
            return Term("opls", O.rb_to_opls(rb), "-".join(k) + " (CT_4 as CT)",
                        f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({cm})",
                        transfer=f"{'-'.join(bts)} has no term in GROMACS, CL&P or Pádua 2002: the TFE CH2 (bond type "
                                 f"CT_4) read as a plain CT, i.e. the hydrocarbon {'-'.join(k)} term")
    raise PFTypingError(f"no published torsion parameters for {'-'.join(tt)} (bond types {'-'.join(bts)})")


def line_is_junction(line: int) -> bool:
    """CL&P il.ff lines 455-461 hold the fluoroalkyl / hydrocarbon junction torsions (Pádua 2002)."""
    return 455 <= line <= 461


def improper_aromatic() -> Term:
    k, d, n = O.lammps_improper_ca()
    return Term("cvff", (k, d, n), "Z-CA-X-Y",
                f"GROMACS oplsaa.ff/ffbonded.itp line {O.IMPROPER_CA_LINE} (improper_Z_CA_X_Y); not in foyer's XML")


def improper_carboxylate() -> Term:
    """CL&P's carbonyl improper (V2 = 87.864 kJ/mol, ½V2(1 - cos 2φ)) as cvff K [1 + d cos 2φ], K = V2/2, d = -1."""
    v, line = CLP_IMPROPERS[("CF", "O2", "CO", "O2")]
    return Term("cvff", (v[1] / 2.0 / KJ_PER_KCAL, -1, 2), "clp CF-O2-CO-O2", f"CL&P il.ff line {line}")
