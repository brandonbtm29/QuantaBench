# Surface tension: data sources and a modeling plan

The goal: predict the surface tension of PFAS and other organics with QSAR/QSPR models built on the
electronic and physical descriptors QuantaBench computes (polarizability, van der Waals and solvent-accessible
volume and area, dipole, ESP surface descriptors, charges, HOMO/LUMO, gas and water phases). This page covers
two things: where experimental and predicted values can come from, and how the descriptors should be tied to
them. The PubChem part is implemented (`quantabench-cli pubchem enrich`, docs/ENGINES.md, "PubChem"). The model
is backlog item QSAR-3.

This page describes sources; it does not reproduce their tables. Values that are pulled programmatically stay
in the output folder (never in this repository), with their source and reference on every record.

## Two different targets

"Surface tension of a PFAS" means two different measurements, and the literature mixes them:

| | Pure-liquid σ | Surfactant γ in water (γ_CMC) |
|---|---|---|
| What | the neat liquid against its vapor or air | an aqueous solution against air, usually at or above the critical micelle concentration |
| Depends on | the molecule and T (about −0.1 mN/m per K) | molecule, concentration, counter-ion (H, Na, K, NH4), added salt, pH, purity, T |
| Typical values | alkanes 18-28, alcohols 22-25, water 72, perfluoroalkanes 11-16 mN/m | 15-40 mN/m at the CMC for fluorinated surfactants (water alone: 72) |
| Theory | Sugden parachor, σ = (P·Δρ/M)⁴; corresponding states | Szyszkowski/Gibbs adsorption: γ = γ0 − RTΓmax ln(1 + Kc) |
| Exists for | compounds that are liquid at the temperature | water-soluble surface-active compounds |

The two cannot be pooled in one model. Most PFAS of interest are solids at 25 °C: the perfluoroalkyl acids
with six carbons or fewer are liquids, the longer ones are solids (Kirk-Othmer, quoted by HSDB in PubChem's
PFOA record), and PFSAs, their salts and most precursors are solids. For them only an aqueous γ exists, or a
pure-liquid σ of the melt at a stated temperature above the melting point. PubChem's record for PFOA shows the
problem: HSDB gives "15.2 dynes/cm" without a temperature or concentration, citing Moody & Field (2000), a review
of perfluorinated surfactants in fire-fighting foams. PFOA melts at 54 °C. The value is almost certainly γ of an
aqueous solution at or above the CMC, not the pure liquid's. `pubchem enrich` classifies it as `unknown` and
marks it `needs_review`. The classifier does not guess "aqueous" from indirect evidence.

**Recommendation.** Two targets, two models: (1) pure-liquid σ at 25 °C (or σ(T)) for compounds that are
liquid there, organics and the liquid PFAS (short PFCAs, perfluoroalkanes, fluorotelomer olefins and
alcohols, fluorinated ethers and solvents, refrigerants); (2) γ_CMC (with log CMC) for PFAS surfactants in water,
always with the counter-ion and electrolyte recorded. Model (1) is where QuantaBench's gas-phase descriptors
fit naturally. Model (2) needs the water-phase descriptors and only has a few dozen compounds of data.

## Sources

Access was checked on 2026-11-05. The cloud environment used for this work blocked direct HTTP to
pubchem.ncbi.nlm.nih.gov, api-ccte.epa.gov, comptox.epa.gov, webbook.nist.gov, trc.nist.gov, www.nist.gov,
data.nist.gov and pfas-1.itrcweb.org (connections refused by the proxy). Descriptions of those sources come
from their documentation pages, read through a search tool, and from the captured PubChem responses in
`tests/data/pubchem`. Compound counts marked "about" are from the sources' own descriptions or the literature,
not counted here.

| Source | Pure / aqueous | Temperature | Access | Terms | PFAS coverage |
|---|---|---|---|---|---|
| PubChem (HSDB, ICSC, ...) | both, unlabeled | in the text when stated | PUG REST/View API, free | NLM: public data, cite sources | low: a few PFAS (PFOA: an aqueous-looking value) |
| EPA CompTox Dashboard / CTX API | predicted (TEST): pure liquid; experimental: few | TEST: 25 °C | web, CTX API (free key), batch by DTXSID | US government, public | TEST predictions for nearly all PFAS on the Dashboard; few measurements |
| NIST Chemistry WebBook, fluid properties | pure (saturated liquid) | σ(T) along saturation | web forms, free | NIST SRD terms (no bulk redistribution) | refrigerants and a few fluorinated fluids |
| NIST ThermoML archive | pure and mixtures, labeled | every point has T | free bulk download (data.nist.gov) | publisher-permitted; cite the article | a few: fluorinated ionic liquids, perfluoroalkanes |
| NIST TRC SOURCE / Web Thermo Tables | pure, critically evaluated σ(T) | full T range | subscription (WTT, TDE) | proprietary | some |
| DIPPR 801 (AIChE) | pure, recommended σ(T) (Eq. 106) | Tt to Tc | subscription | proprietary, no redistribution | perfluoroalkanes, some fluorinated compounds; few PFAAs |
| Yaws (Knovel / handbooks) | pure, σ(T) coefficients, many estimated | fitted range | subscription / book | proprietary | many fluorinated compounds, often estimated |
| Jasper 1972, J. Phys. Chem. Ref. Data 1, 841 | pure, evaluated, linear σ = a − bT | stated range | free PDF (NIST SRD JPCRD reprints); coefficients also in the MIT-licensed `chemicals` package (Jasper via Lange's) | AIP/NIST copyright on the compilation | perfluoroalkanes and a few fluorinated liquids |
| Wohlfarth & Wohlfarth, Landolt-Börnstein IV/16 (1997), IV/24 (2008) | pure and binary mixtures | stated | Springer (library) | proprietary | some fluorinated liquids |
| Mulero et al., JPCRD 2012; VDI Heat Atlas PPDS | pure, recommended correlations | to Tc | in `chemicals` (MIT) as coefficients | check each source's terms | refrigerants, common fluids |
| CRC Handbook, "Surface tension of common liquids" | pure | 25 °C plus coefficients | book / online (library) | proprietary | few |
| ITRC PFAS physical and chemical properties table (Aug 2025) | no surface tension; CMC sheet | per value | free Excel (pfas-1.itrcweb.org) | ITRC disclaimer; values cite primary sources | 66 PFAS (density, mp, bp, CMC, pKa, S, VP, KH, Koc) |
| PFAS surfactant literature (below) | aqueous γ(c), γ_CMC, CMC | usually 20-25 °C | articles: tables and figures (digitize) | copyright on the articles; data extracted with citation | the main source for PFAS |
| ACD/Labs (ChemSpider), EPI Suite | predicted | 25 °C | web | proprietary / free | all, but parachor-type estimates, not data |

### Notes per source

- **PubChem / HSDB.** The PUG View heading "Surface Tension" holds HSDB's values, most of them from the CRC
  Handbook (pure liquids at 25 °C: hexane 17.89, ethanol 21.97 mN/m) and the rest from toxicology reviews.
  There is no field that says whether a value is for a pure liquid or a solution; that is in the text, the
  reference, or nowhere. `pubchem enrich --experimental` keeps every value with its source and reference.
  It also collects the density, melting/boiling points and vapor pressure needed for the parachor and for
  telling the phase. PubChem's
  annotation index (`pug_view/annotations/heading/Surface%20Tension`) would list every compound that has a
  surface-tension annotation in a few requests (PUBCHEM-1).
- **EPA CompTox / CTX API.** The Dashboard shows TEST's predicted surface tension (dyn/cm, 25 °C; TEST 5.1 also
  predicts density, viscosity, thermal conductivity, bp, mp, VP, solubility). TEST's models were trained on pure
  liquids, so its PFAS acid predictions are hypothetical pure-liquid values. They make a baseline to compare a
  QuantaBench model against, not training data. The CTX API (api-ccte.epa.gov, free key requested from EPA)
  has `chemical/property/predicted` and `/experimental` endpoints by DTXSID with batch POSTs of up to 1,000
  DTXSIDs. Whether surface tension is among the API's property names should be checked with
  `chemical/property/predicted/name` on the workstation (not reachable from here). OPERA, the Dashboard's
  other model suite, does not predict surface tension.
- **NIST.** WebBook's fluid-property pages give σ(T) of the saturated liquid only for the fluids in its
  equation-of-state set (water, alkanes, refrigerants), which helps for the refrigerant rows. ThermoML is the
  best open bulk source of modern measurements: each data set states the compound, phase, T and method.
  It only covers papers from its contributing journals (J. Chem. Eng. Data, J. Chem. Thermodyn., Fluid
  Phase Equilib., Thermochim. Acta, Int. J. Thermophys.), so older data are missing. TRC's evaluated
  data (WTT/TDE) are the most complete but need a subscription.
- **DIPPR 801, Yaws, Landolt-Börnstein, CRC.** These are the standard evaluated compilations. They are good
  for validating and for filling gaps where a university license exists, but they cannot be redistributed,
  so they cannot go into a public training table. DIPPR's surface-tension QSPR (Knotts, Wilding, Oscarson and
  Rowley, J. Chem. Eng. Data 2001, 46, 1007) is a useful benchmark for the method.
- **Jasper (1972).** About 2,200 pure liquids, each as a linear σ(T) with its temperature range: the classic
  open set for organics. Use it through its coefficients (the `chemicals` package has them) and cite it.
- **ITRC.** The August 2025 workbook has no surface tension. It is still useful twice over: its densities
  (experimental and modelled, with the temperature where stated) feed the parachor, and its CMC sheet
  (18 PFAS with values, mol/L and mg/L) tells where γ_CMC sits on a γ(c) curve.
- **PFAS surfactant literature.** The data for target (2) are in articles, mostly as γ(c) curves:
  - Brusseau (2019, Water Res. 152, 148) compiled about 160 surface-tension data sets from about 65 articles
    for 42 PFAS (PFCAs C2-C11, PFSAs C4-C9, polyfluorinated and nonionic PFAS, FTOHs). He fitted them with
    Szyszkowski and found that the interfacial adsorption coefficient scales with molar volume
    (log Ki = 0.021 Vm − 8.56, r² = 0.94). His Table S1 is the best index of primary sources.
  - Brusseau & Van Glubt (2021, Chemosphere 281, 130829) give data in 0.01 M NaCl and synthetic groundwater.
  - High-purity homologous series: Lunkenheimer et al. (2015), Tamaki et al. (1989), López-Fontán and
    co-workers (sodium PFCAs).
  - Older surfactant work: Kunieda & Shinoda (1976, J. Phys. Chem.: Krafft points, CMCs and surface tension of
    fluorinated surfactants), Kissa, *Fluorinated Surfactants and Repellents* (2001).
  - Moody & Field (2000, Environ. Sci. Technol. 34, 3864), cited by HSDB.

  Values come out of figures by digitizing them (WebPlotDigitizer, Engauge). Record the counter-ion, the
  electrolyte, T and the CMC with every point.

**Conclusion.**
- **Pure-liquid σ:** the open core is Jasper's compilation, PubChem/HSDB (this branch's client) and NIST
  ThermoML, with refrigerants from NIST WebBook or the Mulero/VDI correlations in `chemicals`. DIPPR or TRC,
  through a university license, serve to validate and fill gaps, but not as training data that would be
  published.
- **PFAS γ_CMC:** curated literature data, starting from Brusseau's 2019 compilation and its primary sources,
  with the ITRC CMC sheet to locate the CMC.
- **Predicted values** (TEST on CompTox, ACD/Labs, EPI Suite) are baselines only, not data.

## Merging with other tables

`pubchem enrich` writes one row per input molecule with the input's own columns first, then `pubchem_*`. Join it
to other tables by CAS RN, normalized the same way on both sides (`chem.pubchem.normalize_cas`: leading zeros
dropped, check digit verified). Then join by `pubchem_inchikey`, which equals QuantaBench's standard InChIKey
for the same structure. For a row whose CAS check failed (`pubchem_match` other than `match`), the structure
key, not the CAS, decides which QuantaBench result it belongs to. The long-form `--records` table carries `id`,
`input_cas` and `pubchem_inchikey` on every record, so experimental values join the same way. The ITRC
workbook has its CAS RN in the "CAS No." column of every sheet, one block of rows per compound (the CAS on the
first row only). Its CMC sheet has a second CAS column for the form measured, which can differ from the
compound's (a salt).

## Modeling plan (QSAR-3)

### Data assembly
1. Run QuantaBench in both phases (`build --phases gas,water`). `paired.csv` then has gas_/water_ descriptors
   and dG_solv.
2. `pubchem enrich RUN --validate --experimental --records experimental.csv`. Drop molecules whose
   `pubchem_match` is `different_structure` or `ambiguous_cas` unless resolved by hand, and check
   `component_of_mixture` rows: a measured value belongs to the mixture or salt, not to the component.
3. Target table for model (1): `condition_class == pure_liquid` records within 20-30 °C, or corrected to 25 °C
   with the compound's own dσ/dT where several temperatures exist (else −0.1 mN/m/K). Add Jasper, ThermoML and
   curated literature values with the same provenance columns. Per compound, take the median of independent
   sources; flag spreads above 2 mN/m; exclude `needs_review` records until checked.
   `quantabench-cli pubchem targets experimental.csv --out st25.csv` does this for the PubChem records
   (docs/ENGINES.md, "One target value per molecule"): it also leaves out estimated values, repairs N/m-for-mN/m
   slips, and prefers compilations (CRC, Riddick, Jasper, DIPPR) over other references and the CHRIS manual.
   Two checks it does not make, and that a selection should: a value in water's range (about 65-73 mN/m) for an
   organic liquid is most likely an aqueous solution, and a value far (> 30 %) from the Sugden parachor estimate
   with a measured density is most likely another quantity or another compound (BACKLOG QSAR-1, batch b02).
4. Target table for model (2): γ_CMC and CMC per PFAS, counter-ion and electrolyte, from the curated
   literature. PubChem's unclassified PFAS values such as PFOA's 15.2 mN/m are candidates for review, not data.

### Baselines
- **Sugden parachor.** σ = (P ρ_l / M)⁴ with P from group contributions (Sugden, Quayle, Mumford-Phillips;
  van Krevelen's group values) and ρ_l measured (ITRC, PubChem) or estimated. Errors are amplified fourfold:
  2 % in P or ρ gives 8 % in σ. The enrichment computes an experimental parachor (`pubchem_parachor`, from a
  pure-liquid σ and a liquid density within 10 K) to check group-contribution parachors against. Every run now
  writes Sugden's parachor (`parachor_sugden`) and two density estimates (`density_packing_g_cm3`,
  `density_girolami_g_cm3`), so the baseline needs no measured density ("Density and polarizability estimates"
  below).
- **Parachor from QuantaBench volumes.** The parachor is close to additive in volume, so fit P ≈ a + b·V_vdW
  (+ c·α) on compounds with known σ and ρ. That replaces group counting with computed volumes, which works for
  any structure, including the branched and ether PFAS that group tables cover poorly.
- **TEST predictions** from CompTox, for the same compounds, as the external baseline.

### Direct QSPR on QuantaBench descriptors
The physics: σ is cohesive energy per unit area, roughly ΔH_vap / V_m^(2/3) (Stefan's rule). Its parts are
dispersion, polarity and hydrogen bonding, minus the low polarizability of fluorinated surfaces. Candidate
descriptors (gas phase unless noted):
- **Size and dispersion:** isotropic polarizability α, the vdW volume and SASA (`vdw_volume_A3_best`,
  `sasa_A2_best`; `cpk_volume_A3_best` with Spartan's radii), α/V (a Lorentz–Lorenz-like density of polarizability, the strongest single dispersion term),
  and the molar volume from ρ when known.
- **Polarity:** dipole moment, μ²/V, and the ESP surface descriptors (σ²_tot, ν, Π, positive/negative
  surface areas: the GIPF family, which describes cohesive properties such as heats of vaporization). Add the
  polar surface area from the ESP surface and TPSA.
- **Hydrogen bonding:** donor/acceptor counts, the most positive and most negative ESP values and charges
  (`charge_min_e`/`charge_max_e`).
- **Fluorination:** the F/C ratio, CF2/CF3 counts, and the fraction of the surface that is fluorinated (from
  the ESP surface).
- **Solvation:** dG_solv (water − gas) and the gas → water shifts of μ and α, mainly for model (2).
- **HOMO/LUMO:** expected to add little; keep them only if validation says so.

Models: start with ridge/PLS on about 10-15 standardized descriptors, to keep them interpretable and the
coefficients physically signed. Then try GPR and gradient boosting, which give uncertainties and catch
nonlinearity. Report against the parachor and TEST baselines in MAE and RMSE (mN/m).

### Dimensionless groups and the reduced target (DESC-3)
Ratios with units (α/V in Å³/Å³ is fine, μ²/V is not) mix the size of a molecule with its cohesion. Written in
the liquid's own scale, v_m = V_m / N_A the volume one molecule takes (the packing molar volume when no density is
measured), α, μ, V and A give pure numbers with a physical reading. Every run writes them (`chem.liquid`); the
Analyze table's **Features** menu makes the same groups as formula columns for older run folders
(`analysis.features`), and **Join...** brings measured σ or ρ in from a CSV by id.

| column | group | reads as |
|---|---|---|
| `lorentz_lorenz_bosque` | (4π/3) α / v_m = (n²−1)/(n²+2) | dispersion: the optical dielectric function of the liquid |
| `refractive_index_bosque` | n from it | within ~0.02 of n_D for hexane, perfluorohexane, benzene |
| `dipole_orientation_ratio` | (4π/3) μ²/(3·4πε₀kT) / v_m | dipole-dipole cohesion against kT (Debye's term) |
| `packing_fraction_vdw` | V_vdW / v_m | how tightly the molecules fill the liquid |
| `sphericity_vdw` | π^⅓ (6V)^⅔ / A | 1 for a sphere, lower for chains |
| `hamaker_lifshitz_zJ`, `sigma_lifshitz_mN_m` | A_H (Israelachvili's Lifshitz approximation), σ = A_H / (24π D₀²) | a no-fit σ from n and ε: dispersion only, off by several mN/m |
| `sigma_scale_kT_mN_m` | kT / v_m^⅔ | the unit of the reduced surface tension σ* = σ / this |

**The reduced surface tension** σ* = σ·v_m^⅔/kT is the surface energy of one molecular cross-section in units of kT,
the quantity Eötvös' rule (σ V_m^⅔ ∝ T_c − T) and corresponding states make dimensionless. A model of σ* (then
σ = σ*·kT/v_m^⅔) no longer has to learn that bigger molecules have bigger cross-sections, only how strongly they
cohere. That is the part a fluorinated liquid changes: a perfluoroalkane's Lorentz-Lorenz function is about 30 %
below that of the alkane with the same carbons (hexane 0.23, perfluorohexane 0.16). The groups and the reduced target are candidates to
test under the splits below, against the 26-descriptor models, not defaults.

The Lorentz-Lorenz group needs an optical-like polarizability: GFN2-xTB's static responses run too high and push
it towards 1 (a diverging n), so it uses Bosque's additive α. The dipole groups need a dipole (xTB properties or
a QM stage); a run without one gets the other groups only.

### Splits, validation and applicability domain
- **Splits by cohort and by class, not only at random.** Leave-cohort-out (QuantaBench's cohort labels,
  `chem.validate.cohort_of`). Leave-class-out (PFCA, PFSA, FTOH, perfluoroalkane, ether PFAS, hydrocarbons,
  alcohols, halogenated). Leave-chain-length-out within a homologous series, to test extrapolation to longer
  chains. Bemis-Murcko scaffolds say little for acyclic PFAS, so use them only for the ring compounds.
  Random 5-fold CV is the optimistic bound and is reported as such.
- **Train on organics plus the liquid PFAS, then test on held-out PFAS.** This shows whether the descriptors
  transfer to fluorinated chemistry or the model only interpolates within a class.
- **Applicability domain:**
  - leverage (Williams plot, h* = 3p/n) and k-nearest-neighbour distance in descriptor space;
  - the F/C ratio and size ranges of the training set;
  - a flag on predictions for compounds that are solid at 25 °C, which are hypothetical supercooled-liquid
    values;
  - ionic species, which have no pure-liquid σ in the model's sense.
- **Model (2)** has a few dozen PFAS. Model log CMC and the surface pressure at the CMC (Π_CMC = γ0 − γ_CMC)
  separately, with a few descriptors (fluorinated tail volume, head group, counter-ion), following Brusseau's
  molar-volume result. Validate leave-one-out within classes.

## Density and polarizability estimates: the options (DESC-2)

Batch b02 showed why the quantum parachor σ = ((a·α + b·μ + c)/V)⁴ failed: the parachor follows the liquid's molar
volume V_m (r 0.998), the computed van der Waals volume V is only 50-66 % of V_m, and the minimal-basis xTB
polarizability tracks size poorly (r 0.69 with the parachor). A parachor model needs a liquid density and a
polarizability that scales with size. These are the options, with the accuracy the literature reports and what
QuantaBench measured (docs/VALIDATION.md, DESC-2: densities on 237 PubChem test liquids and 26 fluorinated liquids;
polarizabilities against Lorentz-Lorenz values from PubChem's n_D and ρ and against ωB97X-D/def2-SVPD).

**Density or molar volume**

| option | what it is | accuracy: literature → here | cost | elements, PFAS | needs, license | in QuantaBench |
|---|---|---|---|---|---|---|
| Girolami (J. Chem. Educ. 1994, 71, 962) | relative atom volumes (H 1, Li-F 2, Na-Cl 4, K-Br 5, Rb-I 7.5), +10 % per OH, COOH, NH, amide, sulfoxide or ring, +20 % per sulfone, +7.5 % per fused ring, at most +30 % | RMS 0.049 g/cm³ on 166 liquids → 5.3 % mean error (test set), 6.4 % for liquids with ≥ 3 F, 13 % for P compounds | none (graph) | H-Bi; fluorine is "a second-row atom", no F-specific term | RDKit; a published rule | `density_girolami_g_cm3`, `molar_volume_girolami_cm3` |
| packing coefficient on the vdW volume (DESC-2) | V_m = N_A V_vdW / k, V_vdW the Bondi volume of the best conformer, k linear in 1/n_heavy, element fractions, H-bond donors, ring and aromatic atoms (14 coefficients, fitted on 831 PubChem liquids) | 2.7 % (237 test liquids); 3.2 % for 26 liquids with ≥ 3 F, 3.8 % for the 11 of them the fit never saw (Girolami 6.8 %), 3.0 % above 1.6 g/cm³ | one grid volume (ms) | H C N O F Si P S Cl Br I; 37 fluorinated liquids in its data | RDKit; in the repository (MIT) | `density_packing_g_cm3`, `molar_volume_packing_cm3` |
| GCVOL (Elbro, Fredenslund, Rasmussen, Ind. Eng. Chem. Res. 1991, 30, 2576; extended by Ihmels & Gmehling 2003, 42, 408) | group volumes with a temperature polynomial | the papers report percent-level errors for the classes they cover | none (graph) | the original has no fluorinated groups; check the 2003 table for CF2/CF3 before relying on it | the papers' tables, typed in and checked | not implemented: the tables could not be checked in this session |
| van Krevelen / Bondi group volumes | additive group V_vdW (Bondi 1964) times a packing coefficient | the same idea as the packing model, with tabulated instead of computed volumes | none | Bondi has CF2/CF3 increments | published tables | not implemented: the computed V_vdW does the same job for any structure |
| ML density models | — | no open, pretrained and independently validated model was found (search 2026-11-11); EPA's TEST (public domain) has a density QSAR whose predictions are on the CompTox Dashboard: use it as an external baseline | — | — | — | — |
| COSMO volume | the cavity volume of a COSMO calculation (MOPAC PM7, openCOSMO-RS), then a packing correlation like the one above | about as good as the packing model once calibrated (it is a different volume, not more information) | seconds (MOPAC) | MOPAC's elements | MOPAC (Apache-2.0) | not wired: the COSMO volume is not parsed into descriptors |
| MD of the bulk liquid | NPT simulation of a box of molecules: OpenMM with OpenFF Sage or GAFF2, or LAMMPS | a few percent for organics in published force-field benchmarks (OpenFF fits liquid densities); fluorocarbons are a known weak spot | about 0.5-2 h per molecule on a GPU | the force field's | OpenMM (MIT), OpenFF (MIT), AmberTools | LAMMPS setups: `md liquid-slab` (MD-2; its bulk NPT stage gives the force field's density) |

**Polarizability**

| option | what it is | accuracy: literature → here | cost | elements, PFAS | needs, license | in QuantaBench |
|---|---|---|---|---|---|---|
| GFN2-xTB response (tblite) | finite-field SCF response of the minimal valence basis | 0.69 × DFT (0.41-2.31: too large for Br, I), r 0.57; 0.65 × Lorentz-Lorenz | 7 SCFs (ms-s) | H-Rn | tblite (LGPL-3.0) | `tblite_gfn2_polarizability_iso_A3`, now in every run with tblite (before: only when tblite-gfn2 refined) |
| GFN1-xTB response (dxtb, tblite) | the same with GFN1-xTB | 0.59 × DFT (0.35-1.47), r 0.72; 0.56 × Lorentz-Lorenz, r 0.85 | 7 SCFs or one autograd pass | H-Rn | dxtb (Apache-2.0) or tblite | `xtb_polarizability_iso_A3` (now also from tblite where dxtb is not installed) |
| D4 model, EEQ charges (Caldeweyher et al., J. Chem. Phys. 2019, 150, 154122) | sum of atomic reference polarizabilities (TD-DFT) scaled by coordination number and charge | 1.01 × DFT for non-fluorinated, 1.11 × DFT for PFAS (r 0.99); 0.96 × Lorentz-Lorenz, r 0.991 | ms | Z ≤ 86 | PyTorch + tad-dftd4 (Apache-2.0) or the dxtb fork; optional | `polarizability_d4_A3` |
| Bosque & Sales (J. Chem. Inf. Comput. Sci. 2002, 42, 1154) | α = 0.32 + Σ n_Z α_Z from the composition | 2.3 % on 340 solvents, 1.9 % on 86 test solvents → 2.8 % against Lorentz-Lorenz (696 PubChem liquids), 4.2 % against DFT (PFAS 3.4 %, r 0.996), 4.8 % against 27 CCCBDB experimental values (water 18 % off) | none | C H N O S P F Cl Br I | a published table | `polarizability_bosque_A3` |
| Wildman-Crippen molar refractivity → α = 3 MR / (4π N_A) (J. Chem. Inf. Comput. Sci. 1999, 39, 868) | atom-type refractivities fitted to measured molar refractivities | 1.7 % against Lorentz-Lorenz (PubChem; it was fitted to that kind of data), 5.0 % against DFT (PFAS 3.5 %, r 0.998), 3.8 % against CCCBDB | none | typed for H C N O F P S Cl Br I (other elements fall into a generic type: no value) | RDKit (BSD) | `polarizability_crippen_A3` |
| Miller's atomic hybrid polarizabilities (J. Am. Chem. Soc. 1990, 112, 8533) | atom-hybrid components (ahc, ahp) | a few percent for organics | none | C N O S P halogens H by hybridization | a published table | not implemented: the table could not be checked in this session; Bosque-Sales and Crippen cover the same ground |
| Lorentz-Lorenz from n_D and ρ | the experimental molar refraction, α = 3/(4π N_A)·(n²−1)/(n²+2)·M/ρ | an optical (589 nm) value, 2-4 % above the static one | data | any liquid with both | PubChem records | the reference of the DESC-2 analysis, not a descriptor |
| DFT in Psi4 (QM stage) | analytic CPKS for RHF/RKS, range-separated hybrids included (ωB97X-D); finite field for meta-GGAs, VV10 and PCM | hybrids with a diffuse basis are within a few percent of experiment; here ωB97X-D/def2-SVPD 0.95 × Lorentz-Lorenz | 3 s to 8 min per molecule of 3-26 atoms at 8 threads (48 in 48 min, DESC-2) | H-Rn with def2 bases; anions need diffuse functions (def2-SVPD, aug-cc-pVDZ) and, in water, the finite field (PCM) | Psi4 (LGPL-3.0) | `--qm wb97x-d/def2-svpd` → `qm_polarizability_iso_A3` |
| ML polarizability models | — | AIMNet2 gives no α; research models for QM9-size molecules exist, none is packaged and validated for PFAS | — | — | — | — |
| Spartan's EST_POLARIZ | Spartan's empirical estimate | trends only | — | — | Spartan | read by the Spartan import and `validate` |

**What to use.** For the liquid density, the packing model (2.7 %; about 4 % for fluorinated liquids it was not
fitted to); Girolami as a graph-only cross-check. For the polarizability, Bosque-Sales or Crippen for absolute
values (within 3-5 % of experiment and of DFT, r ≥ 0.995, PFAS included), D4 where the elements fall outside them (Si, metals) or
a geometry dependence matters (it reads about 10 % high for perfluorinated chains), and the xTB responses only as
relative descriptors or recalibrated. In the b02 surface-tension fits the choice of α moves the cross-validated
error by about 0.4 mN/m once a volume term is in the model, and the density matters more than the α (below).

### b02 v2: the surface tension with the estimates

`Runs/2026-11-11_b02-st100/analysis/report_v2.md` (script `scratch/batches/analyze_b02_v2.py` on the workstation): the 80
training molecules of b02, 5-fold and leave-class-out cross-validation, the 20 holdout molecules predicted once at
the end. Mean absolute errors in mN/m (σ from 16 to 58 mN/m):

| model | needs a measured density | 5-fold CV | leave-class-out | holdout (once) |
|---|---|---|---|---|
| training mean | - | 6.13 | 6.21 | 6.37 |
| Sugden parachor, measured ρ (no fit) | yes | 1.74 | 1.74 | 2.05 |
| quantum parachor (a·α + b·μ² + e·V + c)/V_m, α Bosque-Sales, measured ρ | yes | 1.65 | 1.79 | 1.39 (19: no Si) |
| volume parachor (a·V + c)/V_m, measured ρ | yes | 2.60 | 2.63 | - |
| Sugden parachor, packing ρ (no fit) | no | 3.06 | 3.06 | 3.86 |
| Sugden recalibrated (a·P + b·μ² + c)/V_m, packing ρ | no | 2.87 | 3.00 | 3.01 |
| quantum parachor, α GFN1-xTB, packing ρ | no | 3.05 | 3.12 | 3.51 |
| Sugden parachor, Girolami ρ (no fit) | no | 6.67 | 6.67 | - |
| first report's best density-free form (ln σ on α/V, μ²/V, ...) | no | 4.65 | - | - |

- **With a measured density** the quantum parachor σ^¼ = (a·α + b·μ² + e·V + c)/V_m (V_m = M/ρ) is as good as
  Sugden's group parachor: the α hardly matters once the volume term is in (Bosque-Sales 1.65, GFN1-xTB 1.83, D4
  2.07 in CV). Without the V term, (a·α + b·μ² + c)/V_m fails with every α (CV 7.7 or worse): the parachor is
  mostly a volume.
- **With no measured density** every input comes from the structure. The packing density brings the best
  density-free model from 4.65 (first report, explore_forms.md) to about 2.9 mN/m; Girolami's density is too rough
  for it (Sugden with Girolami's ρ: 6.7). The error that remains is about four times the density error (2.3 % on
  b02's liquids), so a better density, not a better α, is the next step.

## Which surface tension values to train on (DESC-2)

PubChem's surface-tension records come from three kinds of reference, and `pubchem targets` ranks them
(`pubchem_targets.TIERS`): **tier 1**, evaluated compilations (CRC Handbook, Riddick's *Organic Solvents*, Jasper,
DIPPR, Lange, Yaws, TRC); **tier 2**, other HSDB references (encyclopedias, monographs, dossiers); **tier 3**, the
U.S. Coast Guard's CHRIS manual (rounded values, some estimated). The evidence from b02 and its candidates
(`Runs/2026-11-11_b02-st100/analysis/report_v2.md`):

- **One reference per molecule.** Of 371 PubChem molecules with pure-liquid records at 20-30 °C, only one has values
  from two tiers, so the tiers cannot be compared molecule by molecule from PubChem alone. A second independent
  source per molecule (Jasper, ThermoML) is what would give the per-molecule spread.
- **Across molecules, against the Sugden parachor with the measured density** (no fit), on the b02 candidates:
  tier 1 (67 molecules) 1.9 mN/m mean error and 1 % of values more than 30 % off; tier 2 (74) 2.3 mN/m and 3 %;
  CHRIS (49) 2.4 mN/m and 10 %. CHRIS carries the gross errors (dipropylamine 6.1 mN/m against a Sugden 21.7).
- **In cross-validation** the training set (tier 1; tiers 1 + 2; all three, as b02 did) changes the error on the
  tier-1 values by at most 0.15 mN/m, within the noise of 80 molecules, once the screens below have removed the gross
  errors.
- **The 20 → 25 °C correction** (half of b02's values were measured at 20 °C; the molecule's own dσ/dT where its
  records span ≥ 10 K, else −0.1 mN/m per K) lowers the cross-validated error by about 0.1 mN/m for every model with
  a measured density: keep it.
- **The five gases** b02 left out (methylamine, dimethylamine, ethylamine, chloromethane, bromoethene: they boil
  below the record's temperature) are saturated-liquid values that the Sugden parachor reproduces within 0-3 mN/m;
  adding them changes the cross-validated error by less than 0.1 mN/m. They are not wrong, only not liquids at
  1 atm: leave them out of a 25 °C, 1 atm target set.

**Recommendation.** Train on tiers 1 and 2, after the two screens (a value in water's range, ≥ 65 mN/m, for an
organic liquid; a value more than 30 % from the Sugden estimate with the measured density) and the 20 → 25 °C
correction. Keep CHRIS values as a separate check set, and use one in training only where a class has no other
value. Add Jasper's coefficients next (below), so that most molecules get a second, independent value and a spread.

**Other sources and how to get them.**
- **Jasper 1972** (J. Phys. Chem. Ref. Data 1, 841-1010): the standard evaluated σ(T) compilation, about 2,200 pure
  liquids as linear σ = a − bT with their ranges, perfluoroalkanes and other fluorocarbons included. The PDF is free
  from NIST's JPCRD reprints; the coefficients are in the MIT-licensed `chemicals` package (`chemicals.interface`,
  Jasper's data through Lange's Handbook), with CAS numbers to join on. Cite Jasper with every value.
- **NIST ThermoML**: free bulk archive (data.nist.gov) of the XML data files of J. Chem. Eng. Data, J. Chem.
  Thermodyn., Fluid Phase Equilib., Thermochim. Acta and Int. J. Thermophys. since about 2003; each data set states
  compound, phase, T and method. Parse the XML (for example with choderalab's `thermopyl`) and keep the DOI.
- **DIPPR 801** (AIChE): recommended σ(T) correlations; a subscription, values may not be redistributed. Through a
  university license it can validate a model, but it cannot go into a published training table.

**Note for later.** PFAS surfactants (PFCAs longer than C6, PFSAs, their salts) have no pure-liquid σ at 25 °C: their
target is γ at the CMC of an aqueous solution, model (2) of "Two targets", with the counter-ion and electrolyte
recorded. Neither the tiers nor the parachor models above apply to it.

## Surface tension by molecular dynamics (MD-2)

**For users:** how the slab is built, its size and shape, how σ is computed, why a slab and not a droplet, the other
routes to σ (test-area, steered pulls), the error bar and the checks, and comparing with experiment are explained in
the methods guide's chapter "Surface tension from MD" (Help > Methods guide...,
[METHODS.md](METHODS.md#st-overview), `quantabench-cli methods st-overview`). This section is the project's plan and
record.

Where no measurement exists, and to test the force fields that later MD work on PFAS will rely on, σ can be
computed: `quantabench-cli md liquid-slab` writes a LAMMPS liquid-vapour slab of the pure liquid (bulk NPT,
then an NVT slab with 5 nm of vacuum on each side) and `md surface-tension` turns its pressure tensor into
σ = (Lz/2)⟨Pzz − (Pxx+Pyy)/2⟩ (Kirkwood & Buff 1949) with a block-averaged error, plus the slab's plateau and vapour
densities against the bulk density (docs/ENGINES.md, "Liquid-slab MD and surface tension"). The method follows the
Tsige/Grest work: OPLS-AA with Watkins & Jorgensen's perfluoroalkane parameters (Tsige & Grest, J. Phys. Chem. C
2008, 112, 5029), long-range dispersion by Ewald sums (in 't Veld, Ismail & Grest, J. Chem. Phys. 2007, 127,
144711), because truncating the Lennard-Jones terms at 12 Å lowers σ by up to 20 % (Ismail et al., Mol. Phys.
2007, 105, 3155). GAFF2 and OpenFF Sage (both with AM1-BCC charges) are the cross-checks for molecules OPLS-AA
typing does not cover. First targets: perfluorohexane, hexafluorobenzene and n-hexane as the control (BACKLOG
MD-2). Two measured values for perfluorohexane at 25 °C differ by 0.8 mN/m (12.23 ± 0.14, Freire et al., J. Chem.
Eng. Data 2006, 51, 1820, as NIST TRC's ThermoML archive holds it; the project used 12.33 until 2026-11-28; 11.44,
Stiles & Cady 1952 via Jasper), which is about the accuracy MD can hope to test.

**The slab's start and its isotropy (SLAB-START-1, 2026-11-29).** The OPLS-AA/PF slabs read high against ThermoML
(C6F14 +2 %, C7F16 +5 %, C8F18 +10 %, perfluoromethylcyclohexane +13.5 %, C6F6 +16 %), and every one started from one
conformer copied onto an aligned lattice. `md liquid-slab` now turns each molecule at random on the lattice by default
(`--orientation`), can seed a Boltzmann-weighted conformer ensemble (`--conformers`) and melt and cool the bulk before
its NPT (`--anneal-temperature`), and `md surface-tension` reports the molecules' nematic order S after the bulk and per
production block, in the slab's centre and its two interfacial layers, against the isotropic baseline for the same
number of molecules (docs/ENGINES.md, "The start" and "Isotropy checks"). The original slabs show no leftover order:
C8F18's centre S 0.055-0.087 per block against an isotropic liquid's 0.060 (99th percentile 0.117), C6F6's
0.034-0.041 against 0.037; reruns with the new starts compare σ directly (`Runs/slab-start-2026-11-29/`).

**Conformers and isomers at the start (2026-12-24).** A liquid whose molecule has a backbone torsion now starts
from up to 8 conformers instead of one (`--conformers auto`, the default; `--conformers 1` is the old start), a SMILES
that leaves a stereocentre or a ring's cis/trans open gives a warning and the same isomer for every seed, and the
report checks whether the backbone torsions moved between the start and the end of the slab. Two finished builds of
perfluorodibutyl ether had kept the C-C-C-O conformers they started from for 13 ns, and builds of
perfluoro-4-isopropyl-1-methylcyclohexane had been cis or trans by chance. Details: docs/ENGINES.md, "The start".

**Which σ the report gives for an OpenMM run** (Brandon, 2026-11-29: no constant added to σ unless asked for). The run's
own σ samples (every 20-40 fs): their mean with its statistical error. Beside it, as a separate systematic term, the
frame check: on the fly − the double-precision rerun of the saved frames (every 1 ps), with its error and what it means
(a precision bias, or an OpenMM-vs-LAMMPS difference when both are double precision), e.g. C6F6 `σ = 23.97 ± 1.06
(stat); frame check: on the fly − rerun = +0.117 ± 0.001 (+0.5 %)`. Its line is ok below half the statistical error or 1 %
of σ, warn above. The corrected value (23.85 ± 1.06) and the rerun's σ (25.63 ± 4.18, 25-50x fewer samples) are
stored and reported as secondary lines; `md surface-tension --sigma-estimator corrected|rerun` makes one of them the
headline, and `surface_tension.json`'s `sigma_estimator` says which.

**Which error bar goes with σ (SIGMA-ERR-1, 2026-12-15).** The error checks of Dec 10-11 found no correlations in the
σ samples past about 100 ps, so 1-ns blocks are longer than they need to be: ten of them make each error bar uncertain
by ±24 %, twenty blocks of 0.5 ns by ±16 %. `md surface-tension` now computes three error bars for every σ it reports
(on the fly, rerun, corrected and the on-the-fly test area) and stores all three:

- **blocks**: the standard error of 1-ns block means (`--block-ns`), as before. The default headline.
- **half-blocks**: the same with blocks half as long, 0.5 ns by default.
- **plateau**: the plateau of the Flyvbjerg-Petersen blocking curve. The rule: use the levels with at least 16 blocks;
  skip the dip that the pressure's short-time anticorrelation makes before the curve rises (start at the first level
  whose next level is not lower by more than that next level's uncertainty); then take the first level k with
  SEM_j < SEM_k + err_j at every longer level j, where err_j = SEM_j/√(2(n_j − 1)). The curve does not rise past that
  level by more than the noise of the longer blocks. When even the second-longest level fails, the run is short for
  its correlations and there is no plateau: the report says so, and a plateau headline falls back to the blocks with
  a note.

For the test area, whose σ is the log of an average, the plateau is that of the samples' σ linearized by the delta
method, ψᵢ = ½ Σ± −kT (wᵢ±/⟨w±⟩ − 1)/ΔA± with w = exp(−ΔU/kT); its blocks are the test area's own estimates.

`--sigma-error blocks|half-blocks|plateau` (or the setting `engines.md_sigma_error`, `quantabench-cli settings
--md-sigma-error KIND`, which the Simulate panel also uses) picks the headline. Each σ in `surface_tension.json` keeps
`sem_mN_m` as its headline error, so older readers are unchanged, and adds `sem_blocks_mN_m`, `sem_half_blocks_mN_m`
(`n_half_blocks`, `half_block_ns`), `sem_plateau_mN_m` with `blocking_plateau` (block length, number of blocks, the
SEM's own uncertainty, the rule) and `error_bar`, the one that is `sem_mN_m`; the report's top level has `sigma_error`,
the one asked for. Re-running `md surface-tension DIR --rerun none --keep-frames` on a finished run recomputes them
from its files without MD. On 17 finished set 2a runs (on-the-fly σ, copies of their files):

| run | 1-ns blocks | 0.5-ns blocks | plateau (block length) |
|---|---|---|---|
| pf-pentane (workstation) | 0.37 | 0.41 | 0.43 ± 0.02 (41 ps) |
| f-octane (Mac) | 0.74 | 0.74 | 0.66 ± 0.06 (164 ps) |
| pf-dbe (workstation) | 0.52 | 0.73 | 0.76 ± 0.05 (82 ps) |
| pf-decalin (workstation) | 0.63 | 1.45 | 1.26 ± 0.12 (164 ps) |
| pf-pmenthane (workstation) | 1.70 | 1.48 | none |

Over the 17 runs the 0.5-ns errors are the same size as the 1-ns ones on average (rms ratio 1.01). Twelve curves reach
a plateau at 20-164 ps; five perfluoroalkylcyclohexanes from the workstation do not, and those have the largest block errors (1.2-1.7 mN/m),
so something slower than ~300 ps may be in them. pf-decalin's 1-ns error (0.63) is a low draw against its 0.5-ns
error and plateau. Which error should lead is Brandon's call (open question below).

## Open questions
- Which error bar should lead σ (SIGMA-ERR-1): 1-ns blocks (the default, ±24 % on its own size), 0.5-ns blocks
  (±16 %, no Birge factor in the Dec 11 C8F18 box fit) or the blocking plateau (where the curve reaches one)?
- Which temperature: 25 °C (TEST, CRC, most PFAS work) or 20 °C (much of Jasper and HSDB)? Recommended: 25 °C,
  with converted values flagged. DESC-2: the correction to 25 °C lowers the cross-validated error of b02's models
  by about 0.1 mN/m.
- For PFAS in water (air-water interfaces, foam fractionation, sorption), is γ(c)/γ_CMC the real target, and the
  pure-liquid σ model a stepping stone that validates the descriptors?
- Is there a university license for DIPPR 801 or TRC Web Thermo Tables (validation only)?

## Surface tension by the test-area method (SIGMA-TA)

A third estimator of σ, beside the Kirkwood-Buff pressure tensor sampled on the fly and its double-precision rerun of the
saved frames: σ as the free energy of a small change of the interface area at constant N, V and T (Gloor, Jackson, Blas
& de Miguel, J. Chem. Phys. 2005, 123, 134703, the "test-area" method):

    σ(±) = −(kT / ΔA(±)) ln⟨exp(−ΔU(±)/kT)⟩,   σ = (σ(+) + σ(−)) / 2

with ΔU(±) the energy change of a configuration when the area grows (+) or shrinks (−). The mean of the two is Gloor et
al.'s central difference (their Eq. 64): the terms of first order in ε cancel. It is an independent route to σ (no
virial, no pressure tensor), the one reviewers ask for, and a check that the pressure-tensor numbers are not an artefact
of the virial (atomic or molecular, long-range terms).

```
quantabench-cli md test-area RUN_DIR [--epsilon 2e-4 [E ...]] [--engine lammps|openmm] [--platform Reference|CPU]
                                     [--threads 6] [--stride K] [--max-frames N] [--skip-ns X] [--block-ns 1]
                                     [--analyze-only] [--json]
```

It evaluates the frames the run saved (an OpenMM run's `slab.dcd`, a LAMMPS run's `slab.lammpstrj`); no new MD. In the
run folder it writes `test_area_frames_<engine>.txt` (per frame and ε: step, ε, A, ΔU(+), ΔU(−); the computation
resumes from it, and other ε values add to it), `test_area.json` and `test_area.md`. Several `--epsilon` values are the
ε test (σ for each on the same frames; the first is the one reported). It is kept apart from `md surface-tension` for
now; its report gets the line later (BACKLOG SIGMA-TA).

**How it is computed** (`md.test_area`):

- **The deformation** is the one OpenMM runs already use when they sample the test area on the fly (`--ta-every`, by
  default every 200 fs on a GPU with FP64, below; `md.openmm_run.TestArea` writes `test_area.txt`, and
  `md surface-tension` reports it as "σ by test-area"):
  each interface's area A = Lx·Ly grows or shrinks by the factor (1 ± ε) at constant volume (x and y by √(1 ± ε), z by
  1/(1 ± ε)), so ΔA(±) = ±2εA for the slab's two interfaces (Gloor et al. call ε ΔA*). **Molecules move as rigid
  bodies**: each molecule's centre of mass is scaled with the box and its atoms are translated with it (Gloor et al. keep
  the atoms' reduced coordinates; here the centres'). Bonded energies and intramolecular pairs do not change, so ΔU is
  the change of the nonbonded energy (LAMMPS `compute pe pair kspace`, OpenMM's nonbonded force groups). The map
  preserves volume (Jacobian 1), so there is no ideal-gas term. Molecules are made whole across the box first.
- **The energies** are in double precision with the run's own model: by default a LAMMPS `rerun` of the strained copies
  of each frame, with the styles, cutoff and k-space of the run's `in.slab` (a LAMMPS run; also where its
  `liquid_setup.json` was edited by hand, as A-fine's was) or the LAMMPS form of an OpenMM run's model (LJ-PME as
  `lj/long/coul/long` + `pppm/disp` at the same G and mesh rule, as the pressure-tensor rerun), the Coulomb k-space at
  least as accurate as 1e-6. A rerun keeps the k-space splitting and meshes it set up at the first snapshot (it sets up
  each new box, it does not re-estimate G): the same configuration gives the same energy wherever it is in a rerun, so
  the reference and strained energies come from one Hamiltonian (letting LAMMPS estimate G again at a strained box would
  change ΔU by 7e-5 of itself). A plain LJ cutoff gets `pair_modify shift yes`, so a pair that crosses rc under the
  strain adds no jump: the dynamics, and so the ensemble and the pressure tensor, are those of the shifted potential.
  `--engine openmm` evaluates the same ΔU in the OpenMM environment, on the Reference platform (double precision) or the
  CPU platform (single precision with double accumulation, recorded as such).
- **Errors** come from 1-ns blocks of frames (at least four blocks, as the pressure-tensor report): each block gives its
  own σ(+), σ(−) and mean; the value is the estimate over all production frames.
- **The checks**: σ(+) and σ(−) agree within twice σ's error; the spread of ΔU(+) is below kT; σ does not depend on ε
  (each other ε computed on the same frames within twice its paired error, + 0.05 mN/m); and the test area against the
  pressure-tensor σ of `surface_tension.json`. Where the run also sampled the test area on the fly at the same ε, both are
  compared on the frames they share.

**On the fly and afterwards.** Both use the same deformation (`md.openmm_run.strained`, `molecule_com`), the same meaning
of ε and the same estimator (`md.test_area.estimate`, which `md.openmm_sigma.test_area_sigma` now calls). The on-the-fly
samples are frequent (every 200 fs by default on a GPU with FP64 since TA-DEFAULT, below) but at the run's precision
unless the run takes its σ samples in double precision (GPU-SCREEN-2); the post-hoc ones are in double precision with LAMMPS, for any run, but
only at the saved frames (every 1 ps in an OpenMM run, every 10 ps once `md surface-tension` has thinned them, every
100 ps in the LAMMPS pilots).

**Choice of ε.** ε must be small enough that the spread of ΔU stays below kT, so that the exponential average does not
rest on a few frames and σ(+) and σ(−) agree, and large enough that ΔU stands out of the numerical noise of the
energies. In double precision that noise is far below any ε tried; what sets the lower end is the real-space terms
that are not shifted at rc (the Coulomb erfc term, and with `lj/long/coul/long` 1.8 % of r⁻⁶ at G·rc = 2.77): a pair
that crosses rc under the strain adds a jump, and with few crossings (a small box, a tiny ε) those jumps are noise. On a
940-atom C6F14 box an atom-strained ΔU at ε = 1e-5 missed LAMMPS' own virial σ by 10 %; at 1e-3 it agreed within
0.2 % (12 Å cutoff, LJ shifted) and 0.7 % (pppm/disp). The test on one slab, A-fine's model run by OpenMM with
double-precision σ samples (`Runs/md-pilot-2026-11-20/c6f14_oplsaa_openmm_ljpme_fp64`, C6F14, 489 molecules, 40.4 ×
40.4 Å), every 5th production frame (2,001 frames every 5 ps), all ε on the same frames:

| ε (ΔA/A) | spread of ΔU(+) (kT) | σ(+ΔA) | σ(−ΔA) | σ (mN/m) | σ − σ(2e-4), same frames | σ(+) − σ(−) | first order (molecular virial) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1e-4 | 0.05 | 11.80 | 11.79 | 11.79 ± 1.45 | −0.012 ± 0.016 | +0.01 ± 0.11 | 11.79 |
| **2e-4** | 0.11 | 11.85 | 11.77 | 11.81 ± 1.46 | 0 | +0.08 ± 0.17 | 11.79 |
| 5e-4 | 0.27 | 11.98 | 11.86 | 11.92 ± 1.45 | +0.113 ± 0.024 | +0.12 ± 0.40 | 11.80 |
| 1e-3 | 0.54 | 12.44 | 12.21 | 12.32 ± 1.45 | +0.518 ± 0.101 | +0.23 ± 0.77 | 11.83 |
| 2e-3 | 1.08 | 14.02 | 13.85 | 13.93 ± 1.57 | +2.13 ± 0.46 | +0.17 ± 1.50 | 11.96 |
| 4e-3 | 2.19 | 20.03 | 18.45 | 19.24 ± 2.79 | +7.4 ± 2.0 | +1.6 ± 3.5 | 12.51 |

- σ is the same at ε = 1e-4 and 2e-4 (−0.012 ± 0.016 mN/m on the same frames), and both equal the first-order estimate
  ⟨ΔU(+) − ΔU(−)⟩ / (ΔA(+) − ΔA(−)), which is the molecular-virial Kirkwood-Buff σ of the same frames: the test area
  tends to it as ε → 0.
- Above 2e-4, σ moves as ε²: +0.11 at 5e-4, +0.52 at 1e-3, +2.1 at 2e-3, while the first-order estimate barely moves.
  It comes from the exponential average of a skewed ΔU distribution over a finite number of frames (the third and
  higher cumulants), and its size and even its sign depend on the frames: on A-fine's 101 frames the same test gives
  −0.13 ± 0.12 at 5e-4, −0.71 ± 0.36 at 1e-3 and −3.0 ± 1.2 at 2e-3 against 2e-4. At ε ≤ 2e-4 it is below 0.02 mN/m in
  both (1e-4 against 2e-4: −0.012 ± 0.016 here, −0.019 ± 0.066 on A-fine). σ(+) and σ(−) agree within their errors at
  every ε, so the ± check alone does not find a too-large ε; the window does.
- So **the default is ε = 2e-4**, the largest value inside the window (ΔU spread 0.11 kT). The on-the-fly sampler's
  default, `ta_strain`, is 2e-4 too since 2026-11-30 (Brandon). It was 5e-4 (Gloor et al.'s ΔA* = 5e-4 for their
  1,372-atom Lennard-Jones fluid), which read 0.11 mN/m (1 %) high on this slab: below the error bars, but a bias. This
  changes new OpenMM folders with `--ta-every`, nothing else; a folder written before keeps its 5e-4.
- Gloor et al. read: the CORE copy of the paper (core.ac.uk/download/60664099.pdf): ΔA* = ±5e-4 for Lennard-Jones and
  ±1e-4 for square wells, chosen "small enough so that Eq. (60) is an accurate representation of the interfacial
  tension, but large enough to provide reasonable statistics for the Boltzmann factor"; errors from ten subaverages.
  It does not treat molecular systems (it names Gay-Berne as preliminary work). Errington & Kofke (J. Chem. Phys. 2007,
  arXiv:0710.1259) showed that the forward-reverse cancellation is not guaranteed in general (it works for Lennard-Jones
  at small ΔA, fails for square wells). Vega & de Miguel's test area of rigid water models (J. Chem. Phys. 2007, 126,
  154707) and Ghoufi & Malfreyt's molecular variants could not be read here (their open copies are behind a bot check).

**Validation on C6F14** (OPLS-AA with Watkins & Jorgensen's types, 489 molecules, 40.4 × 40.4 Å, 12 Å, full long-range
dispersion; `Runs/md-pilot-2026-11-20/<run>/test_area.md`; ε = 2e-4, the LAMMPS rerun in double precision):

| run | frames used | σ by test area (mN/m) | σ from the pressure tensor | test area − pressure tensor |
|---|---|---:|---:|---:|
| A-fine (LAMMPS, `pppm/disp`; `c6f14_oplsaa_ewald_finemesh`) | 101, every 100 ps | 12.29 ± 9.36 | 12.62 ± 0.40 (every 10 fs) | −0.3 ± 9.4 |
| OpenMM LJ-PME, σ samples in double precision (`c6f14_oplsaa_openmm_ljpme_fp64`) | 10,001, every 1 ps | **12.27 ± 0.87** | 12.52 ± 0.39 (on the fly, every 40 fs) | −0.25 ± 0.95 |
| OpenMM LJ-PME, mixed precision (GPU-SCREEN-1, `c6f14_oplsaa_openmm_ljpme`) | 5,001, every 2 ps | **13.24 ± 1.05** | 13.02 ± 0.63 (on the fly − its frame offset, +0.30) | +0.22 ± 1.22 |
| the two OpenMM runs pooled (weighted) | | 12.67 ± 0.67 | 12.46 ± 0.23 (the project's four-run pooled value) | +0.21 ± 0.71 |

- The test area agrees with the pressure tensor within its error in every run. Its error is that of the frames: a
  frame's molecular-virial σ scatters by 67-71 mN/m (C6F14), against ~290 mN/m for the atomic virial, whose noise is
  the bond vibrations. On the same 10,001 frames of the double-precision run, the pressure tensor's rerun gives 18.67 ±
  2.14; the test area 12.27 ± 0.87, 2.5 times more precise. Neither comes near the on-the-fly samples (every 20-40 fs).
  A-fine saved a frame every 100 ps, too few for a test.
- **On the fly and afterwards, same frames.** GPU-SCREEN-1's run sampled the test area on the fly (every 200 fs,
  ε = 5e-4, OpenCL mixed precision: 13.05 ± 0.62 over its 50,001 samples). On the 5,001 frames both have, the on-the-fly
  ΔU differ from the double-precision rerun's by 0.0018 kcal/mol rms, and σ by **+0.029 ± 0.009 mN/m** (on the fly −
  post hoc): the two implementations are the same, and mixed precision biases the test area far less than the
  Kirkwood-Buff samples of the same run (+0.30 ± 0.08). In that run ε = 5e-4 and 2e-4 differ by +0.010 ± 0.021 (in the
  double-precision run by +0.113 ± 0.024: the ε² term depends on the frames, above).
- **OpenMM against LAMMPS.** On a small C6F14 box (940 atoms, `tests/test_md_test_area.py`) OpenMM's Reference
  platform gives the same ΔU as the LAMMPS rerun within 6e-4 kcal/mol (ΔU up to 0.035; OpenMM's PME at 1e-5, its
  LJ-PME shifted at rc, LAMMPS' not); an atom-strained ΔU at ε = 1e-3 is LAMMPS' own virial σ within 0.2 % (12 Å
  cutoff) and 0.7 % (`pppm/disp`), so the strained boxes, the units and ΔA are right.

**The FF-1 and chain-length slabs** (OPLS-AA/PF, OpenMM LJ-PME; `Runs/ff-chain-2026-11-29/test_area_summary.md`;
ε = 2e-4). The pressure-tensor σ is each run's own; for the runs whose on-the-fly samples failed the old frame test
(before SLAB-START-1 made the on-the-fly σ the headline and the frame check a separate term), it is the on-the-fly
series corrected by the measured frame offset (as the chain report's `sigma_summary.csv`):

| liquid | frames used | σ by test area (mN/m) | σ from the pressure tensor | test area − pressure tensor | measured |
|---|---|---:|---:|---:|---:|
| C7F14 | 1,001, every 10 ps (thinned) | 17.99 ± 2.61 | 17.14 ± 0.78 | +0.85 ± 2.72 | 15.10 |
| C8F18 | 1,001, every 10 ps (thinned) | 16.04 ± 2.74 | 15.98 ± 0.86 | +0.06 ± 2.88 | 14.47 |
| C6F6 | 5,001, every 2 ps | 21.20 ± 1.79 | 23.85 ± 1.06 (offset-corrected) | −2.65 ± 2.08 | 22.02 |
| C7F16 | 1,001, every 10 ps (thinned) | 14.48 ± 2.13 | 14.17 ± 0.38 | +0.31 ± 2.16 | 13.55 |
| C9F20 | 5,001, every 2 ps | 13.55 ± 1.10 | 15.52 ± 0.97 (offset-corrected, single precision) | −1.97 ± 1.47 | 15.39 |

Every slab agrees with its pressure tensor within the combined error (at most 1.3 SE: C6F6 and C9F20, both against an
offset-corrected on-the-fly series), and σ(+ΔA) and σ(−ΔA) agree in every run. So far the test area confirms the
pressure-tensor σ; it is not precise enough on thinned frames to rank the chain lengths (2-3 mN/m there).

**What sets the error bar, and what to do about it.** A frame's molecular-virial σ scatters by 67-84 mN/m on these
slabs, so the error is about 70/√(independent frames) mN/m, a little more with 1-ns blocks (slow fluctuations): 0.9
with 10,001 frames every 1 ps, 2-3 with 1,001 every 10 ps. **For a precise test area, sample it on the fly in double
precision on a GPU with FP64** (Brandon, 2026-11-30; the default there since 2026-12-01, below): with
`--sigma-precision auto` the samples are evaluated in the double-precision context, every 200 fs is 5 times more often
than frames every 1 ps, and nothing has to be stored. Keeping every frame instead (`--frame-keep-every 0`, or
`md surface-tension --keep-frames`) works on any machine but costs about 1.2 GB per 10 ns for 10,000 atoms and gives
fewer samples. Once `md test-area` has written `test_area.json`, `md surface-tension`'s report shows its σ beside the
headline, with the difference.

**On the fly by default on a GPU with FP64** (TA-DEFAULT; Brandon, 2026-12-01: "Yes, please make that default"). An
OpenMM slab samples the test area every 200 fs without being asked wherever its σ samples are evaluated in the
double-precision context of a GPU with FP64 (`--sigma-precision auto` on a GPU whose FP64 passes `fp64_check`; the
same test that sends the Kirkwood-Buff samples there), and on a GPU run that is itself in double precision (its
own σ samples are then double; Brandon, 2026-12-02). It is off by default on GPUs without FP64 (Apple's: the samples
would be at the run's single precision, which was not measured; there the test area comes from saved frames: keep the
1-ps frames with `--frame-keep-every 0` and run `md test-area`), and on OpenMM's CPU platform (not measured). An
explicit `--ta-every N` (steps) is used as given on any platform, and `--ta-every 0` turns it off; `--ta-every auto` is
the default. Folders written before keep `ta_every` 0 (off).

The run supervisor decides it for each slab segment on the machine that runs it (`md.openmm_engine.resolve_ta_every`;
`md.openmm_run` decides the same from the same inputs) and records it: in the segment's `build` in `run.json`
(`ta_every` in steps, `ta_every_fs`, `ta_source` "default" or "set", `ta_why`), in `test_area.txt` (a
`# ta_every 200 steps (200 fs); default; ...` line at the top and at each resumed segment's start), in the log
(`QB_TA`) and in `supervisor.log`; `md surface-tension` puts it in `surface_tension.json` (`sigma_test_area.setting`)
and in the report's row ("σ by test-area (second estimate; every 200 fs, the default on a GPU with FP64)"). A slab
resumed on a machine without FP64 stops sampling there (the file keeps the samples up to then), and the default never
starts the samples in the middle of a slab that began without them.

What it costs and why every 200 fs (`Runs/ta-timing-2026-12-01`, `summary.md`): C8F18, 388 molecules (10,088 atoms),
OPLS-AA/PF, OpenMM LJ-PME at 12 Å, OpenCL mixed precision on the workstation's RX 9060 XT with the σ samples in a
double-precision context every 40 steps; three runs from the same start (0.5 ns bulk NPT, then 0.2 ns settle and 0.8 ns
of production), the test area off, every 200 fs and every 100 fs; errors from 0.1-ns blocks, scaled to one ns of
production:

| test-area samples | slab ns/day | extra wall time | TA error per ns (mN/m) |
|---|---:|---:|---:|
| off | 66.5 | | |
| every 100 fs | 52.0 | +28.3 % | 2.94 |
| every 200 fs (the 100-fs run, thinned) | | +14.0 % | 3.19 |
| every 200 fs (its own run) | 58.6 | +13.9 % | 1.19 |
| every 500 fs (the 100-fs run, thinned) | | +5.6 % | 3.74 |
| every 1 ps (the 100-fs run / the 200-fs run, thinned) | | +2.8 % | 3.97 / 1.99 |

- **One sample costs about 36 ms** here: three energies of the nonbonded groups in the double-precision context
  (U(0), U(+ε), U(−ε)) and the CPU work around them (molecule centres, the strained copies). That is +14 % wall time
  every 200 fs, +28 % every 100 fs, and, from the same cost, +5.6 % every 500 fs and +2.8 % every 1 ps. It grows with
  the box as the Kirkwood-Buff samples do.
- **Every 200 fs: more often buys little, less often loses precision.** Thinned on the same trajectory, every 200 fs
  gives an error per ns within 10 % of every 100 fs (3.19 against 2.94 mN/m): the test-area samples are correlated
  over the molecules' motion (integrated autocorrelation time 135-235 fs), not over the bonds' vibrations as the
  Kirkwood-Buff samples are (20 fs). Every 1 ps, which is what `md test-area` gets from frames saved every 1 ps, is
  25-65 % worse (3.97 against 3.19, 1.99 against 1.19).
- **Projected to a full run** (1 ns bulk, 2 ns settle, 10 ns production): the slab takes about 4.9 h instead of 4.3 h,
  and the test area's error comes to about ±0.4 mN/m (the 200-fs run; ±0.9 from the 100-fs one), as precise as the
  same run's Kirkwood-Buff σ (±0.41 and ±1.00): a second estimate at the first one's precision, where the saved frames
  give ±0.9 (every 1 ps) to ±2-3 mN/m (every 10 ps).
- The study's own rule counted at most 10 % extra wall time as modest, so its summary suggested keeping the samples
  opt-in or sampling less often; Brandon chose every 200 fs as the default, since a longer interval gives up much of
  the precision. The σ values agree with each other and with experiment within their errors: test area 13.84 ± 1.33
  and 14.41 ± 3.30 mN/m, test area − Kirkwood-Buff on the same blocks +1.04 ± 0.88 and +0.74 ± 0.72, measured
  14.47 ± 0.18 (ThermoML).
- Caveats: 0.8 ns of production with 0.1-ns blocks misses slower fluctuations (the 10-ns runs use 1-ns blocks), and the
  two runs' error levels differ by 2.5 times; the cost was measured on one box and one GPU, and Apple GPUs and the CPU
  platform not at all.

**Caveats.**
- A plain LJ cutoff: the test area is the raw σ of the truncated, shifted potential, like the pressure tensor's raw σ;
  the LJ tail is added in `md surface-tension`'s report, not here.
- The real-space terms that LAMMPS does not shift at rc (Coulomb's erfc term, `lj/long`'s 1.8 % of r⁻⁶) add an
  impulsive part that the pressure tensor does not have; OpenMM's geometric-minus-LB table, a comparable 0.9 % jump in
  r⁻⁶, moves σ by −0.011 ± 0.003 mN/m (GPU-SCREEN-1), so the effect is expected at the 0.01-0.02 mN/m level, far below
  the error bars; it was not measured on a slab.
- The rerun costs about 85 ms per configuration on 6 threads for a 10,000-atom slab (three per frame at one ε): 10,001
  frames take about 40 minutes. LAMMPS needs about 12 s to start, so configurations go in chunks of 1,500.

