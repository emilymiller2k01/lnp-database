#!/usr/bin/env python3
"""
load_oberli2017_c12200_lnp_library.py

Loader for Oberli, Reichmuth, Dorkin et al. 2017 Nano Letters 17(3):1326-1335,
"Lipid Nanoparticle Assisted mRNA Delivery for Potent Cancer Immunotherapy."
DOI 10.1021/acs.nanolett.6b03329. MIT (Langer/Anderson/Blankschtein labs).
LNP-formulated OVA mRNA vaccine, C57BL/6 mice, screened for %OVA-specific
CD8 T cell induction (SIINFEKL-tetramer, day 7 post-injection).

SCOPE. This loader covers Table S1 (Supporting Information, "Library A"
formulation-optimization screen only): a 33-row table giving, for each
formulation, its full 5-component molar composition (ionizable lipid /
phospholipid / cholesterol / PEG-lipid / additive), particle size (DLS
"Peak 1", nm), the % of the particle population under that peak, PDI,
%mRNA entrapment, and %OVA-specific CD8 T cells +/- SD at day 7. These are
real, precisely printed numbers (not chart-estimated) -- this table is
what earns Oberli2017 its "yes" in this database, unlike most of the
paper's other figures (see DELIBERATELY EXCLUDED below).

Per the user's explicit choice ("Load only primary-source-certain lipids"),
this loader is FURTHER restricted to the subset of Table S1 rows whose
ionizable lipid has a real, primary-source-derivable structure. Two of the
20 "Library A" ionizable lipids tested -- cKK-E12 (row A-2) and 503O13 (row
A-3) -- are used in this paper only by name (their structures were
"prepared as previously described" in refs 32/52, i.e. never given in this
paper itself); a structure for each COULD be found in third-party/vendor
sources, but the user chose to exclude both entirely rather than load them
with a sourcing caveat. This drops rows A-2 and A-3 (2 rows), and it drops
ALL of "Library B" (13 rows, B-1 through B-13) and ALL of Table 2 (6 rows)
outright, because every one of those 19 rows is built around cKK-E12 (the
whole point of Library B/Table 2 was optimizing the cKK-E12-based lead
formulation, B-11) -- none of them has a primary-source-certain ionizable
lipid either. What remains: exactly 18 of the 33 Table S1 formulations --
code "A" (the paper's own "original formulation" baseline) plus A-1 and
A-4 through A-19 -- all of which use C12-200, DOTAP, or DODAP as the
ionizable lipid, all three of which ARE given real structures (C12-200:
built from its own published IUPAC-derivable identity, see below; DOTAP/
DODAP: standard commercial Avanti lipids, Materials and Methods explicitly
names both).

DELIBERATELY EXCLUDED (all chart-only or otherwise fails this database's
precise-printed-values-only bar, independent of the lipid-identity
restriction above): Figure 1D (bar-chart rendering of the same Table S1
CD8 data -- redundant with the table anyway); Figure S1 (cKK-E12 mol% vs
CD8 correlation scatter, Library B only, chart-only, and excluded lipid);
Figure S2 (anti-OVA IgG serum titers, chart-only); Figure S3 (particle
size/zeta vs CD8 scatterplots, chart-only, mostly Library B); Figure S4
(CD4 T cell kinetics with/without LPS, chart-only); Figures 2-5 and Table 2
(main text: FFL biodistribution/expression kinetics, Ai14D reporter-mouse
immune-cell transfection %s, modified-vs-unmodified mRNA CD4/CD8 kinetics,
B16-OVA and B16F10 tumor-growth/survival studies, LPS-adjuvant experiments
-- all either chart-only or built on formulation B-11, which is excluded
here per the lipid-identity restriction above). Table 2 in the main text
("Characterization of LNP Formulations Used in the Manuscript") is real
printed size/PDI/zeta/Z-average data, but every row is a B-11 (cKK-E12)
variant -- excluded for the same reason as Library B.

LIPID IDENTITY.
  - C12-200: NOT given a structure in this paper itself ("prepared as
    previously described(28)", ref 28 = Love et al. 2010 PNAS). Its
    structure is nonetheless well-established and independently
    cross-checked here: C12-200 is a "200-core" lipidoid (Love et al.
    2010's naming), reconstructed the same way as in this database's own
    load_bend_lnp_2025.py -- IUPAC name built programmatically from the
    "200" triamine-core + bis-epoxide-alkylation pattern with a
    dodecan-2-ol tail, resolved to SMILES via OPSIN, then RDKit-verified:
    MW = 1136.96, matching load_bend_lnp_2025.py's own independently
    validated C12-200 entry (calc 1136.96 / LC-MS found 1137.50) to the
    hundredth of a Dalton. Reused verbatim here (and will cross-dedup
    with that paper's C12-200 row via the lipids.canonical_smiles UNIQUE
    constraint).
  - cKK-E12, 503O13: excluded entirely per the user's explicit choice --
    see SCOPE above. Not loaded in any form (not even as stubs), since
    every formulation that uses them (A-2, A-3, all of Library B, all of
    Table 2) is dropped from this loader's scope.
  - DOTAP, DODAP: Materials and Methods names both explicitly as Avanti
    Polar Lipids products ("1,2-dioleoyl-3-trimethylammonium-propane
    (DOTAP, Avanti...)", "1,2-dioleoyl-3-dimethylammonium-propane (DODAP,
    Avanti)"). DOTAP_SMILES reused verbatim from this database's other
    loaders (Xue2024/Li2024). DODAP built here for the first time: same
    dioleoyl-glycerol backbone as DOTAP, with DOTAP's quaternary
    -N+(CH3)3 headgroup replaced by DODAP's neutral tertiary -N(CH3)2
    (the only structural difference between the two lipids, per their
    names/CAS identity) -- RDKit-verified formula C41H77NO4, MW 648.07,
    matching the commercial (Avanti/PubChem) MW for DODAP to the hundredth
    of a Dalton.
  - DOPE, DSPC, POPE, DMPC, DOPS, Cholesterol, DC-cholesterol: standard,
    unambiguous, commercially-sourced lipids (all explicitly named as
    Avanti/Sigma products in Materials and Methods) -- built/reused as
    real, RDKit-verified SMILES (formula + MW cross-checked against known
    reference values for each; see constants below). IMPORTANT EDITORIAL
    NOTE: this paper's own Table 1 footnote AND its Materials and Methods
    paragraph both give DOPE's chemical name as "1,2-distearoyl-sn-
    glycero-3-phosphoethanolamine" -- i.e., literally the same acyl chain
    (distearoyl) as DSPC/DSPE, not the dioleoyl chain the "DOPE"
    abbreviation universally denotes in the LNP literature (and which
    this same paper's own DOTAP name -- "1,2-dioleoyl-3-..." -- confirms
    the authors otherwise use correctly for other lipids). This is judged
    to be a paper-wide copy/paste naming error (most likely templated off
    DSPC's own correct "distearoyl" name), not an intentional distinct
    lipid: "DSPE" is not otherwise used or needed anywhere in this paper,
    the abbreviation "DOPE" is used throughout the text and figures
    exactly as the field standard predicts, and every other loader in
    this database uses the standard dioleoyl DOPE_SMILES. DOPE is
    therefore loaded here with the standard dioleoyl structure (reused
    verbatim from Xue2024/Li2024's DOPE_SMILES), NOT the literally-
    printed-but-almost-certainly-erroneous distearoyl reading. DC-
    cholesterol is sourced as the HCl salt commercially (Avatni product
    name: "...cholesterol hydrochloride"); the free-base carbamate
    structure loaded here (no explicit HCl/counterion) matches the
    commercial MW (537.30 salt - 36.46 HCl = 500.84) to within 0.03 Da of
    the RDKit-computed 500.81, consistent with every other lipid in this
    database being stored lipid-only (no salt/counterion) regardless of
    how it is commercially sold.
  - PEG-lipids (C14-PEG350/1000/2000/3000, C18-PEG2000): loaded as
    name-only stubs (canonical_smiles=None), the universal convention in
    every loader in this database for PEG-lipid reagents, since they are
    polydisperse reagents with no single exact structure. Per Materials
    and Methods, the "C14-" series is DMPE-based (1,2-dimyristoyl-sn-
    glycero-3-phosphoethanolamine-N-[PEG-<MW>]) and "C18-PEG2000" is
    DSPE-based (1,2-distearoyl-sn-glycero-3-phosphoethanolamine-N-
    [PEG-2000]) -- the 5 PEG variants are distinguished by common_name/
    lipid_code only, exactly as printed.
  - Additives: arachidonic acid, oleic acid, and myristic acid are
    standard free fatty acids (textbook structures, no external lookup
    needed); sodium lauryl sulfate (SLS, = sodium dodecyl sulfate) is
    likewise a standard, unambiguous small molecule. All 4 RDKit-verified
    against their known formula/MW.

FORMULATION-COMPOSITION DATA QUALITY NOTES.
  - Every retained row's 5 molar percentages (ionizable + phospholipid +
    cholesterol + PEG-lipid + additive) were checked to sum to exactly
    100 mol% as a transcription-accuracy safeguard; all 18 passed,
    including two rows where one component is deliberately set to 0 mol%
    (see next note).
  - Formulation A-1 has phospholipid (DOPE) mol% = 0 (its 10 mol% is
    reallocated to the additive, 20 -> 30) -- this is the paper's own
    "no phospholipid" control, explicitly referenced in the main text
    ("Formulations without phospholipid did not perform well at all
    (Figure 1D, Formulation A-1)"). Formulation A-19 has additive
    (arachidonic acid) mol% = 0, with the other 4 components scaled up
    proportionally (35/16/46.5/2.5/0 vs. the standard 31.5/10/36/2.5/20)
    -- this is the "no additive" control referenced in the main text
    ("the removal of the arachidonic acid additive almost tripled the
    CD8 T cell count"; A's CD8 = 1.14%, A-19's = 2.86%, consistent with
    "almost tripled"). Both zero-mol% components are loaded exactly as
    printed (lipid_id set, mol_pct = 0.0) rather than nulled out, since
    the paper's own table explicitly assigns that component/column at
    that formulation row -- this is different from "not stated."
  - Formulation A-7 uses DOTAP in the *phospholipid* slot (not as the
    ionizable lipid) -- also exactly as printed in Table S1; DOTAP is
    used as the ionizable lipid in formulation A-4. Both are loaded
    faithfully (same DOTAP lipid_id, different formulation-slot column).
  - "Peak 1 (nm)" is the reported hydrodynamic diameter (DLS, intensity-
    weighted, largest-intensity peak) -> physicochemical_measurements.
    size_nm. "Peak 1 (%)" is the % of the particle population under that
    peak (a data-quality/polydispersity indicator, e.g. A-5's 218.6 nm
    peak captures only 54% of the population) -- this schema's
    physicochemical_measurements table has no population-fraction column
    (and no notes/text field at all), so it is instead loaded as its own
    experiments row per formulation (value_name = "DLS Peak 1 population
    fraction (%)"), the same pattern used for CD8.
  - %entrapment -> physicochemical_measurements.encapsulation_efficiency_pct.
  - %-OVA specific CD8 (@day 7) + SD -> one experiments row per
    formulation; the SD is recorded in that row's notes field, since this
    schema's experiments table has no dedicated error/SD column (same
    convention as Bahl2017's Table 1 SE handling).
  - Model/dose/route (Materials and Methods, main text): C57BL/6 mice,
    n=5/group, subcutaneous injection in the lower back (dorsal
    posterior), 10 ug OVA mRNA per mouse in 0.1 mL PBS; blood drawn day 7,
    monocytes tetramer-stained for the OVA epitope SIINFEKL to quantify
    %CD8 T cells.
"""

import argparse
import sys

DATASET_ID = "Oberli2017_C12200-LNP-library_LibraryA-formulation-screen"
DOI = "10.1021/acs.nanolett.6b03329"

# ---------------------------------------------------------------------
# Lipid SMILES constants
# ---------------------------------------------------------------------

# C12-200 -- reconstructed via the same "200-core" IUPAC-name-builder +
# OPSIN pipeline as load_bend_lnp_2025.py, RDKit MW-verified (1136.96)
# against that script's own independently validated C12-200 entry
# (calc 1136.96 / LC-MS found 1137.50).
C12_200_SMILES = ("CCCCCCCCCCC(O)CN(CCN1CCN(CCN(CC(O)CCCCCCCCCC)CC(O)CCCCCCCCCC)CC1)"
                   "CCN(CC(O)CCCCCCCCCC)CC(O)CCCCCCCCCC")

# Reused verbatim from load_xue2024_cad_lipids.py / load_li2024_119-23_4crlipid.py
DOTAP_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)[N+](C)(C)C"
DOPE_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC"

# Reused verbatim from load_bahl2017_h10n8_h7n9_mrna_lnp.py (originally
# Jayaraman2012/Li2024/Xue2024/Semple2010)
DSPC_SMILES = "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC"
CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

# DODAP -- same dioleoyl-glycerol backbone as DOTAP, quaternary
# -N+(CH3)3 replaced by neutral tertiary -N(CH3)2 (the only structural
# difference between the two lipids). RDKit: C41H77NO4, MW 648.07,
# matching the commercial (Avanti) DODAP MW to the hundredth of a Dalton.
DODAP_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COC(=O)CCCCCCC/C=C\\CCCCCCCC)N(C)C"

# POPE (1-palmitoyl-2-oleoyl-sn-glycero-3-phosphoethanolamine). RDKit:
# C39H76NO8P, MW 718.01, matching the known POPE MW (~718.0).
POPE_SMILES = "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC"

# DMPC (1,2-dimyristoyl-sn-glycero-3-phosphocholine). RDKit: C36H72NO8P,
# MW 677.94, matching the known DMPC MW (677.93).
DMPC_SMILES = "CCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCC"

# DOPS (1,2-dioleoyl-sn-glycero-3-phospho-L-serine). RDKit: C42H78NO10P,
# MW 788.06, matching the known DOPS free-acid MW (~788.06).
DOPS_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCC(N)C(=O)O)OC(=O)CCCCCCC/C=C\\CCCCCCCC"

# DC-cholesterol (3beta-[N-(N',N'-dimethylaminoethane)carbamoyl]
# cholesterol) -- CHOLESTEROL_SMILES's 3beta-OH extended with the
# carbamate substituent. RDKit: C32H56N2O2, MW 500.81, matching the
# known free-base DC-cholesterol MW (Avanti HCl-salt MW 537.30 - HCl
# 36.46 = 500.84).
DC_CHOLESTEROL_SMILES = ("CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](OC(=O)NCCN(C)C)"
                          "CC[C@]4(C)[C@H]3CC[C@]12C")

# Arachidonic acid ((5Z,8Z,11Z,14Z)-eicosatetraenoic acid). RDKit:
# C20H32O2, MW 304.47 (known: 304.47).
ARACHIDONIC_ACID_SMILES = "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O"

# Oleic acid ((9Z)-octadecenoic acid). RDKit: C18H34O2, MW 282.47
# (known: 282.46).
OLEIC_ACID_SMILES = "CCCCCCCC/C=C\\CCCCCCCC(=O)O"

# Myristic acid (tetradecanoic acid). RDKit: C14H28O2, MW 228.38
# (known: 228.37).
MYRISTIC_ACID_SMILES = "CCCCCCCCCCCCCC(=O)O"

# Sodium lauryl sulfate / sodium dodecyl sulfate (SLS/SDS). RDKit:
# C12H25NaO4S, MW 288.38 (known: 288.38).
SLS_SMILES = "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]"

CARGO_OVA = "OVA mRNA (ovalbumin, model antigen)"
DOSE_UG = 10.0
DOSE_UNIT = "ug mRNA (total per mouse)"
MODEL_MOUSE = "C57BL/6 mouse"
ROUTE = "subcutaneous injection, lower back (dorsal posterior)"

# ---------------------------------------------------------------------
# Table S1 (Library A only, restricted to primary-source-certain
# ionizable lipids -- 18 of the paper's 33 total formulations).
# code -> dict of composition + measurements
# ---------------------------------------------------------------------
FORMULATIONS = {
    "A": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=121.0, peak1_pct=97.3, pdi=0.388, entrap=83.31,
        cd8=1.14, cd8_sd=1.29,
        notes="Table S1. The paper's own 'original formulation' baseline.",
    ),
    "A-1": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=0.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=30.0,
        peak1_nm=129.0, peak1_pct=98.6, pdi=0.173, entrap=47.00,
        cd8=0.42, cd8_sd=0.28,
        notes="Table S1. 'No phospholipid' control (0 mol% DOPE, "
              "compensated by 30 mol% additive vs. the standard 20) -- main "
              "text: 'Formulations without phospholipid did not perform "
              "well at all (Figure 1D, Formulation A-1).'",
    ),
    "A-4": dict(
        ion="DOTAP", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=114.1, peak1_pct=96.6, pdi=0.304, entrap=78.24,
        cd8=0.16, cd8_sd=0.06,
        notes="Table S1. Ionizable-lipid screen: DOTAP.",
    ),
    "A-5": dict(
        ion="DODAP", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=218.6, peak1_pct=54.0, pdi=0.429, entrap=96.97,
        cd8=0.2, cd8_sd=0.13,
        notes="Table S1. Ionizable-lipid screen: DODAP. Largest particle "
              "size in Library A; Peak 1 captures only 54% of the "
              "population (bimodal/broad distribution).",
    ),
    "A-6": dict(
        ion="C12-200", ion_pct=31.5, helper="DSPC", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=89.29, peak1_pct=100.0, pdi=0.126, entrap=92.54,
        cd8=3.12, cd8_sd=1.58,
        notes="Table S1. Phospholipid screen: DSPC. Main text notes DSPC "
              "and DOPS both outperformed DOPE here but caused injection-"
              "site inflammation in >20% of mice 5-10 days post-"
              "immunization, so were not carried forward.",
    ),
    "A-7": dict(
        ion="C12-200", ion_pct=31.5, helper="DOTAP", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=125.9, peak1_pct=98.6, pdi=0.147, entrap=86.54,
        cd8=0.92, cd8_sd=0.84,
        notes="Table S1. Phospholipid-slot screen: DOTAP used here as the "
              "'phospholipid' component (not the ionizable lipid -- "
              "contrast formulation A-4, same DOTAP lipid row).",
    ),
    "A-8": dict(
        ion="C12-200", ion_pct=31.5, helper="POPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=123.9, peak1_pct=96.2, pdi=0.342, entrap=96.32,
        cd8=1.55, cd8_sd=1.30,
        notes="Table S1. Phospholipid screen: POPE.",
    ),
    "A-9": dict(
        ion="C12-200", ion_pct=31.5, helper="DMPC", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=63.7, peak1_pct=100.0, pdi=0.172, entrap=88.41,
        cd8=0.9, cd8_sd=0.73,
        notes="Table S1. Phospholipid screen: DMPC.",
    ),
    "A-10": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPS", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=79.0, peak1_pct=95.0, pdi=0.228, entrap=92.70,
        cd8=2.8, cd8_sd=1.69,
        notes="Table S1. Phospholipid screen: DOPS. See A-6 note re: "
              "injection-site inflammation with DSPC/DOPS.",
    ),
    "A-11": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="DC-cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=69.11, peak1_pct=100.0, pdi=0.18, entrap=87.54,
        cd8=0.84, cd8_sd=1.43,
        notes="Table S1. Sterol screen: DC-cholesterol (in place of "
              "cholesterol). Main text: no CD8 improvement observed vs. "
              "cholesterol.",
    ),
    "A-12": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG2000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=67.53, peak1_pct=100.0, pdi=0.161, entrap=52.51,
        cd8=2.0, cd8_sd=2.21,
        notes="Table S1. PEG-lipid screen: C14-PEG2000 -- smallest LNP "
              "diameter and highest Library A CD8 response among the PEG "
              "variants; identified for further use in Library B "
              "(excluded here, cKK-E12-based).",
    ),
    "A-13": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG350", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=232.4, peak1_pct=100.0, pdi=0.144, entrap=62.09,
        cd8=0.14, cd8_sd=0.11,
        notes="Table S1. PEG-lipid screen: C14-PEG350 -- largest LNP "
              "diameter of the PEG series.",
    ),
    "A-14": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG3000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=96.4, peak1_pct=100.0, pdi=0.182, entrap=64.99,
        cd8=1.2, cd8_sd=0.40,
        notes="Table S1. PEG-lipid screen: C14-PEG3000.",
    ),
    "A-15": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C18-PEG2000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=20.0,
        peak1_nm=110.0, peak1_pct=72.0, pdi=0.297, entrap=84.90,
        cd8=0.5, cd8_sd=0.27,
        notes="Table S1. PEG-anchor screen: C18-PEG2000 (DSPE-anchored, "
              "vs. the DMPE-anchored 'C14' series).",
    ),
    "A-16": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Oleic acid", fifth_pct=20.0,
        peak1_nm=64.43, peak1_pct=98.2, pdi=0.166, entrap=80.76,
        cd8=1.64, cd8_sd=1.77,
        notes="Table S1. Additive screen: oleic acid.",
    ),
    "A-17": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Myristic acid", fifth_pct=20.0,
        peak1_nm=77.66, peak1_pct=94.6, pdi=0.227, entrap=89.28,
        cd8=0.98, cd8_sd=0.68,
        notes="Table S1. Additive screen: myristic acid.",
    ),
    "A-18": dict(
        ion="C12-200", ion_pct=31.5, helper="DOPE", helper_pct=10.0,
        sterol="Cholesterol", sterol_pct=36.0, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Sodium lauryl sulfate", fifth_pct=20.0,
        peak1_nm=108.0, peak1_pct=100.0, pdi=0.166, entrap=87.10,
        cd8=3.1, cd8_sd=0.75,
        notes="Table S1. Additive screen: sodium lauryl sulfate (SLS) -- "
              "outperformed the no-additive case; identified for further "
              "use in Library B (excluded here, cKK-E12-based).",
    ),
    "A-19": dict(
        ion="C12-200", ion_pct=35.0, helper="DOPE", helper_pct=16.0,
        sterol="Cholesterol", sterol_pct=46.5, peg="C14-PEG1000", peg_pct=2.5,
        fifth="Arachidonic acid", fifth_pct=0.0,
        peak1_nm=41.38, peak1_pct=60.0, pdi=0.299, entrap=59.79,
        cd8=2.86, cd8_sd=2.54,
        notes="Table S1. 'No additive' control (0 mol% arachidonic acid, "
              "other 4 components scaled up proportionally from the "
              "standard 31.5/10/36/2.5 ratio) -- main text: 'the removal "
              "of the arachidonic acid additive almost tripled the CD8 T "
              "cell count' (A: 1.14% -> A-19: 2.86%).",
    ),
}


# =====================================================================
# Schema (identical to prior loaders in this database)
# =====================================================================

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS source_datasets (
    dataset_id          TEXT PRIMARY KEY,
    dataset_name         TEXT NOT NULL,
    source_url            TEXT,
    local_path            TEXT NOT NULL,
    file_format            TEXT,
    description             TEXT,
    n_records                INTEGER,
    date_added                DATE DEFAULT CURRENT_DATE
);
CREATE TABLE IF NOT EXISTS lipids (
    lipid_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    smiles                TEXT NOT NULL,
    protonated_smiles      TEXT,
    canonical_smiles        TEXT,
    inchi_key                 TEXT,
    lipid_class                 TEXT,
    common_name                   TEXT,
    lipid_code                      TEXT,
    head_group_smiles                  TEXT,
    linker_smiles                        TEXT,
    tail1_smiles                           TEXT,
    tail2_smiles                             TEXT,
    tail3_smiles                               TEXT,
    tail4_smiles                                 TEXT,
    molecular_weight                               REAL,
    logp                                             REAL,
    tpsa                                               REAL,
    source_dataset                                       TEXT REFERENCES source_datasets(dataset_id),
    UNIQUE (canonical_smiles)
);
CREATE TABLE IF NOT EXISTS publications (
    publication_id       INTEGER PRIMARY KEY AUTOINCREMENT,
    doi                    TEXT UNIQUE,
    pmid                    TEXT,
    title                     TEXT,
    journal                    TEXT,
    year                          INTEGER,
    authors                        TEXT,
    url                               TEXT
);
CREATE TABLE IF NOT EXISTS formulations (
    formulation_id         TEXT PRIMARY KEY,
    source_dataset            TEXT REFERENCES source_datasets(dataset_id),
    publication_id               INTEGER REFERENCES publications(publication_id),
    ionizable_lipid_id              INTEGER REFERENCES lipids(lipid_id),
    helper_lipid_id                    INTEGER REFERENCES lipids(lipid_id),
    peg_lipid_id                         INTEGER REFERENCES lipids(lipid_id),
    sterol_lipid_id                        INTEGER REFERENCES lipids(lipid_id),
    fifth_component_lipid_id                 INTEGER REFERENCES lipids(lipid_id),
    ionizable_mol_pct                          REAL,
    helper_mol_pct                               REAL,
    sterol_mol_pct                                 REAL,
    peg_mol_pct                                      REAL,
    fifth_component_mol_pct                            REAL,
    ionizable_mass_ratio                                 REAL,
    phospholipid_mass_ratio                                REAL,
    cholesterol_mass_ratio                                   REAL,
    peg_mass_ratio                                             REAL,
    cationic_lipid_to_cargo_wt_ratio                             REAL,
    cationic_lipid_to_cargo_charge_ratio                           REAL,
    mixing_method                                                     TEXT,
    aqueous_buffer                                                       TEXT,
    dialysis_buffer                                                        TEXT,
    notes                                                                    TEXT
);
CREATE TABLE IF NOT EXISTS physicochemical_measurements (
    measurement_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id            TEXT REFERENCES formulations(formulation_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id),
    size_nm                         REAL,
    pdi                               REAL,
    zeta_potential_mv                  REAL,
    encapsulation_efficiency_pct         REAL,
    loading_capacity                       REAL,
    total_flow_rate                          REAL,
    flow_rate_ratio                            REAL,
    chip_type                                    TEXT,
    aqueous_phase                                  TEXT,
    is_synthetic                                     BOOLEAN DEFAULT FALSE,
    batch_or_replicate_label                           TEXT
);
CREATE TABLE IF NOT EXISTS experiments (
    experiment_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id             TEXT REFERENCES formulations(formulation_id),
    source_dataset                TEXT REFERENCES source_datasets(dataset_id),
    publication_id                   INTEGER REFERENCES publications(publication_id),
    cargo_type                         TEXT,
    target_gene                          TEXT,
    model_type                             TEXT,
    delivery_target                          TEXT,
    route_of_administration                    TEXT,
    dose                                          REAL,
    dose_unit                                       TEXT,
    value_name                                        TEXT,
    value                                               REAL,
    unnormalized_value                                    REAL,
    batch_or_individual_or_barcoded                          TEXT,
    experimenter_id                                             TEXT,
    replicate_label                                               TEXT,
    notes                                                           TEXT
);
"""


# =====================================================================
# Helpers (same conventions as prior loaders in this database)
# =====================================================================

def get_or_create_source_dataset(conn, dataset_id, name, local_path, file_format, description, dry_run):
    row = conn.execute("SELECT dataset_id FROM source_datasets WHERE dataset_id=?", (dataset_id,)).fetchone()
    if row:
        return
    if dry_run:
        print(f"  [DRY RUN] would insert source_datasets row '{dataset_id}'")
        return
    conn.execute(
        "INSERT INTO source_datasets (dataset_id, dataset_name, local_path, file_format, description) "
        "VALUES (?, ?, ?, ?, ?)",
        (dataset_id, name, local_path, file_format, description),
    )


def get_or_create_publication(conn, doi, title, journal, year, authors, url, dry_run):
    row = conn.execute("SELECT publication_id FROM publications WHERE doi=?", (doi,)).fetchone()
    if row:
        return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert publications row doi={doi}")
        return None
    cur = conn.execute(
        "INSERT INTO publications (doi, title, journal, year, authors, url) VALUES (?, ?, ?, ?, ?, ?)",
        (doi, title, journal, year, authors, url),
    )
    return cur.lastrowid


def get_or_create_lipid(conn, canonical_smiles, smiles, common_name, lipid_class, lipid_code,
                         molecular_weight, inchi_key, source_dataset, dry_run):
    if canonical_smiles:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles=?", (canonical_smiles,)).fetchone()
        if row:
            return row[0]
    else:
        row = conn.execute(
            "SELECT lipid_id FROM lipids WHERE common_name=? AND source_dataset=? AND canonical_smiles IS NULL",
            (common_name, source_dataset),
        ).fetchone()
        if row:
            return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert lipids row '{common_name}'")
        return None
    cur = conn.execute(
        "INSERT INTO lipids (smiles, canonical_smiles, inchi_key, lipid_class, common_name, lipid_code, "
        "molecular_weight, source_dataset) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
        (smiles or "", canonical_smiles, inchi_key, lipid_class, common_name, lipid_code,
         molecular_weight, source_dataset),
    )
    return cur.lastrowid


def get_or_create_formulation(conn, formulation_id, source_dataset, publication_id,
                               ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
                               ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct,
                               mixing_method, aqueous_buffer, dialysis_buffer, notes, dry_run):
    row = conn.execute("SELECT formulation_id FROM formulations WHERE formulation_id=?", (formulation_id,)).fetchone()
    if row:
        return formulation_id
    if dry_run:
        print(f"  [DRY RUN] would insert formulations row '{formulation_id}'")
        return formulation_id
    conn.execute(
        "INSERT INTO formulations (formulation_id, source_dataset, publication_id, ionizable_lipid_id, "
        "helper_lipid_id, peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id, ionizable_mol_pct, "
        "helper_mol_pct, sterol_mol_pct, peg_mol_pct, fifth_component_mol_pct, mixing_method, "
        "aqueous_buffer, dialysis_buffer, notes) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, publication_id, ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
         ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct, mixing_method, aqueous_buffer,
         dialysis_buffer, notes),
    )
    return formulation_id


def experiment_exists(conn, formulation_id, value_name, dose, target_gene, replicate_label):
    row = conn.execute(
        "SELECT experiment_id FROM experiments WHERE "
        "(formulation_id=? OR (formulation_id IS NULL AND ? IS NULL)) AND value_name=? AND "
        "(dose=? OR (dose IS NULL AND ? IS NULL)) AND "
        "(target_gene=? OR (target_gene IS NULL AND ? IS NULL)) AND "
        "(replicate_label=? OR (replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, formulation_id, value_name, dose, dose, target_gene, target_gene,
         replicate_label, replicate_label),
    ).fetchone()
    return row is not None


def insert_experiment(conn, dry_run, **kw):
    if experiment_exists(conn, kw.get("formulation_id"), kw["value_name"], kw.get("dose"),
                          kw.get("target_gene"), kw.get("replicate_label")):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert experiment: {kw['value_name']} = {kw.get('value')}")
        return True
    cols = ["formulation_id", "source_dataset", "publication_id", "cargo_type", "target_gene", "model_type",
            "delivery_target", "route_of_administration", "dose", "dose_unit", "value_name", "value",
            "replicate_label", "notes"]
    vals = [kw.get(c) for c in cols]
    placeholders = ", ".join(["?"] * len(cols))
    conn.execute(f"INSERT INTO experiments ({', '.join(cols)}) VALUES ({placeholders})", vals)
    return True


def phys_exists(conn, formulation_id, batch_or_replicate_label):
    row = conn.execute(
        "SELECT measurement_id FROM physicochemical_measurements "
        "WHERE (formulation_id=? OR (formulation_id IS NULL AND ? IS NULL)) AND "
        "(batch_or_replicate_label=? OR (batch_or_replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, formulation_id, batch_or_replicate_label, batch_or_replicate_label),
    ).fetchone()
    return row is not None


def insert_phys(conn, dry_run, formulation_id, source_dataset, size_nm, pdi, encapsulation_efficiency_pct,
                 batch_or_replicate_label):
    if phys_exists(conn, formulation_id, batch_or_replicate_label):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert physicochemical_measurements row for {formulation_id}")
        return True
    conn.execute(
        "INSERT INTO physicochemical_measurements (formulation_id, source_dataset, size_nm, pdi, "
        "encapsulation_efficiency_pct, batch_or_replicate_label) VALUES (?, ?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, size_nm, pdi, encapsulation_efficiency_pct, batch_or_replicate_label),
    )
    return True


# =====================================================================
# Main
# =====================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--dry-run", action="store_true")
    group.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    dry_run = args.dry_run

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        print("ERROR: RDKit is required to canonicalize/validate SMILES for this loader.")
        sys.exit(1)

    import sqlite3
    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # ---------------------------------------------------------------
    # 1. source_datasets + publications
    # ---------------------------------------------------------------
    get_or_create_source_dataset(
        conn, DATASET_ID,
        "Oberli, Reichmuth, Dorkin et al. 2017 -- MIT (Langer/Anderson/Blankschtein) C12-200 "
        "LNP OVA-mRNA vaccine formulation-optimization screen, Table S1 'Library A' only, "
        "restricted to primary-source-certain ionizable lipids (18 of 33 rows)",
        "nl6b03329.pdf (main text) + nl6b03329_si_001.pdf (SI, Table S1)",
        "pdf",
        "Hand-transcribed, mol%-sum-verified formulation composition, particle size (DLS Peak 1 "
        "nm + %), PDI, %mRNA entrapment, and %OVA-specific CD8 T cells +/- SD (day 7, SIINFEKL "
        "tetramer, C57BL/6 mice, n=5/group, 10 ug mRNA s.c.) for 18 of Table S1's 33 formulations. "
        "Excludes cKK-E12/503O13-based rows (A-2, A-3, all of Library B, all of Table 2) per the "
        "user's explicit choice to load only primary-source-certain lipid structures -- see module "
        "docstring for the full scope/exclusion rationale and lipid-identity notes (incl. an "
        "editorial correction of this paper's own apparent DOPE-naming typo).",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI,
        "Lipid Nanoparticle Assisted mRNA Delivery for Potent Cancer Immunotherapy",
        "Nano Letters", 2017,
        "Oberli MA, Reichmuth AM, Dorkin JR, Mitchell MJ, Fenton OS, Jaklenec A, Anderson DG, "
        "Langer R, Blankschtein D",
        "https://doi.org/10.1021/acs.nanolett.6b03329",
        dry_run,
    )

    # ---------------------------------------------------------------
    # 2. Lipids
    # ---------------------------------------------------------------
    def add_real(smiles, common_name, lipid_class, lipid_code):
        mol = Chem.MolFromSmiles(smiles)
        return get_or_create_lipid(
            conn, Chem.MolToSmiles(mol), smiles, common_name, lipid_class, lipid_code,
            round(Descriptors.MolWt(mol), 2), Chem.MolToInchiKey(mol), DATASET_ID, dry_run,
        )

    def add_stub(common_name, lipid_class, note):
        return get_or_create_lipid(
            conn, None, "", common_name, lipid_class, note, None, None, DATASET_ID, dry_run,
        )

    lipid_ids = {}
    lipid_ids["C12-200"] = add_real(C12_200_SMILES, "C12-200", "ionizable", "C12-200")
    lipid_ids["DOTAP"] = add_real(DOTAP_SMILES, "DOTAP", "cationic (permanently charged)", "DOTAP")
    lipid_ids["DODAP"] = add_real(DODAP_SMILES, "DODAP", "ionizable (protonatable, pH-dependent)", "DODAP")
    lipid_ids["DOPE"] = add_real(DOPE_SMILES, "DOPE", "helper (phosphatidylethanolamine)", "DOPE")
    lipid_ids["DSPC"] = add_real(DSPC_SMILES, "DSPC", "helper (phosphatidylcholine)", "DSPC")
    lipid_ids["POPE"] = add_real(POPE_SMILES, "POPE", "helper (phosphatidylethanolamine)", "POPE")
    lipid_ids["DMPC"] = add_real(DMPC_SMILES, "DMPC", "helper (phosphatidylcholine)", "DMPC")
    lipid_ids["DOPS"] = add_real(DOPS_SMILES, "DOPS", "helper (phosphatidylserine)", "DOPS")
    lipid_ids["Cholesterol"] = add_real(CHOLESTEROL_SMILES, "Cholesterol", "sterol", "Cholesterol")
    lipid_ids["DC-cholesterol"] = add_real(DC_CHOLESTEROL_SMILES, "DC-cholesterol", "sterol (cationic)",
                                            "DC-cholesterol")
    lipid_ids["Arachidonic acid"] = add_real(ARACHIDONIC_ACID_SMILES, "Arachidonic acid",
                                              "fifth component (fatty acid additive)", "Arachidonic acid")
    lipid_ids["Oleic acid"] = add_real(OLEIC_ACID_SMILES, "Oleic acid",
                                        "fifth component (fatty acid additive)", "Oleic acid")
    lipid_ids["Myristic acid"] = add_real(MYRISTIC_ACID_SMILES, "Myristic acid",
                                           "fifth component (fatty acid additive)", "Myristic acid")
    lipid_ids["Sodium lauryl sulfate"] = add_real(SLS_SMILES, "Sodium lauryl sulfate",
                                                   "fifth component (anionic surfactant)", "SLS")

    for peg_name, peg_note in [
        ("C14-PEG350", "PEG-lipid, DMPE-anchored, PEG MW 350 (ammonium salt; Avanti)"),
        ("C14-PEG1000", "PEG-lipid, DMPE-anchored, PEG MW 1000 (ammonium salt; Avanti)"),
        ("C14-PEG2000", "PEG-lipid, DMPE-anchored, PEG MW 2000 (ammonium salt; Avanti)"),
        ("C14-PEG3000", "PEG-lipid, DMPE-anchored, PEG MW 3000 (ammonium salt; Avanti)"),
        ("C18-PEG2000", "PEG-lipid, DSPE-anchored, PEG MW 2000 (ammonium salt; Avanti)"),
    ]:
        lipid_ids[peg_name] = add_stub(peg_name, "peg", peg_note)

    if not dry_run and any(v is None for v in lipid_ids.values()):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # ---------------------------------------------------------------
    # 3. Formulations + physicochemical_measurements + experiments
    # ---------------------------------------------------------------
    n_form = 0
    n_phys = 0
    n_exp = 0

    for code, f in FORMULATIONS.items():
        formulation_id = f"Oberli2017_{code}"
        get_or_create_formulation(
            conn, formulation_id, DATASET_ID, pub_id,
            lipid_ids[f["ion"]], lipid_ids[f["helper"]], lipid_ids[f["peg"]], lipid_ids[f["sterol"]],
            lipid_ids[f["fifth"]],
            f["ion_pct"], f["helper_pct"], f["sterol_pct"], f["peg_pct"], f["fifth_pct"],
            "ethanol/aqueous microfluidic mixing (3:1 aqueous:ethanol), dialyzed against PBS",
            "10 mM citrate buffer, pH 3", "PBS",
            f"Table S1, formulation {code}. Ionizable={f['ion']}, phospholipid={f['helper']}, "
            f"sterol={f['sterol']}, PEG-lipid={f['peg']}, additive={f['fifth']}. {f['notes']}",
            dry_run,
        )
        n_form += 1

        n_phys += insert_phys(
            conn, dry_run, formulation_id, DATASET_ID,
            f["peak1_nm"], f["pdi"], f["entrap"], None,
        )

        common = dict(
            formulation_id=formulation_id, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_OVA, target_gene="OVA (ovalbumin)", model_type=MODEL_MOUSE,
            delivery_target="antigen-presenting cells (subcutaneous immunization)",
            route_of_administration=ROUTE, dose=DOSE_UG, dose_unit=DOSE_UNIT,
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name="OVA-specific CD8 T cells (%) at day 7 (SIINFEKL tetramer)",
            value=float(f["cd8"]),
            notes=f"Table S1, formulation {code}. Mean +/- SD, n=5 mice/group. SD={f['cd8_sd']}.",
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name="DLS Peak 1 population fraction (%)",
            value=float(f["peak1_pct"]),
            notes=f"Table S1, formulation {code}. % of the particle population under the reported "
                  f"'Peak 1' (Peak 1 size = {f['peak1_nm']} nm, this formulation's "
                  f"physicochemical_measurements.size_nm).",
        )

    print(f"\nLipids: {len(lipid_ids)}")
    print(f"Formulations: {n_form}")
    print(f"Physicochemical rows inserted/would-insert: {n_phys}")
    print(f"Experiment rows inserted/would-insert: {n_exp}")

    if dry_run:
        print("\nDry run -- no changes made. Re-run with --commit to apply.")
    else:
        conn.commit()
        print("\nCommitted.")
    conn.close()


if __name__ == "__main__":
    main()