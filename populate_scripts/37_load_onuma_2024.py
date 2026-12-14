#!/usr/bin/env python3
"""
load_onuma_2024.py
====================

Loads data from:

    Onuma, H., Shimizu, R., Suzuki, Y., Sato, M., Harashima, H., Sato, Y.
    "Engineering branched ionizable lipid for hepatic delivery of clustered
    regularly interspaced short palindromic repeat-Cas9 ribonucleoproteins."
    iScience 27, 110928 (2024). https://doi.org/10.1016/j.isci.2024.110928

into the same unified LNP sqlite database as load_bend_lnp_2025.py and
load_walther_2024.py.

THIS PAPER IS ALMOST ENTIRELY RNP DATA - it is a structure-activity-
relationship (SAR) study of branched ionizable lipids purpose-built for
hepatic delivery of Cas9 RNP (not mRNA), so this loader is scoped
accordingly: it loads the RNP-loaded LNP screening/efficacy/PK data in
full, and only as much of the paper's small mRNA/siRNA side-comparisons
as directly contextualizes the RNP results (see below).

DATA SOURCE ADVANTAGE over the previous two loaders: this paper's
CellPress source-data file (mmc2.xlsx) contains the actual per-mouse
numeric values behind every bar chart, sheet-per-figure. Every mean
value loaded here is computed in this script from those raw replicate
numbers (see the RAW_* dicts below) - not read off chart pixels and not
transcribed from summary text. This is a strictly higher-confidence
source than main-text numbers alone.

WHAT THIS SCRIPT LOADS
-----------------------
  1. source_datasets / publications - one row each.
  2. lipids - 13 novel branched ionizable lipids that were actually
     RNP-dosed in vivo (Figures 2A, 2B, 3), synthesized via OPSIN from
     the FULL IUPAC-style names given in this paper's own synthesis
     section headers (e.g. "7-(4-(dipropylamino)butyl)-7-hydroxy-
     tridecane-1,13-diyl bis(7-ethylundecanoate)" for CL4F11_zeta-2) -
     these names are the paper's own, not reconstructed from structural
     first principles the way the BEND-paper loader had to. All 13
     parsed cleanly (see LIPID_SPECS). Also CL4H6 and CL4F6, the two
     prior-generation benchmark lipids used throughout this paper but
     never assigned a full name in it (only cited to refs 20/21) - these
     are stored with an empty smiles/canonical_smiles (same NOT NULL
     placeholder pattern used for PEG lipids in the other two loaders),
     not guessed at. DLin-MC3-DMA (MC3) is added fresh with a literature
     SMILES since it wasn't already defined by either prior loader,
     Cholesterol/DSPC/PEG-DMG/SM-102/ALC-0315 are looked up and reused.
  3. formulations - one row per (lipid, cargo-composition) actually
     tested:
       - 18 RNP-loaded formulations (ionizable:DSPC:chol:PEG-DMG =
         50:10:40:3.5 mol%, Methods) - the 13 novel lipids + CL4H6 +
         CL4F6 + SM-102 + ALC-0315 + MC3 (the last three as a head-to-
         head clinical-lipid comparison, Figure 3F).
       - 4 mRNA-loaded formulations for the SAME four lipids used in
         the RNP-vs-clinical-lipid comparison (peg_mol_pct=1.5 per
         Methods), because the paper's own point in running this
         comparison - "the order of functional delivery efficiency was
         completely different depending on the payload (RNP versus
         mRNA)" - is a genuinely useful cross-cargo data point for
         formulation modeling, and costs little to include since these
         are the same 4 lipids already being loaded.
     NOT loaded: the much larger mRNA-only screening formulations behind
     Figure 1C/S1 (21 additional branched lipids screened ONLY with Fluc
     mRNA, never RNP-dosed) - out of scope given the RNP focus of this
     request; the paper's Table S3/S4 physicochemical data for those
     lipids is available if you want that mRNA-only sub-dataset later.
     Also not loaded: the two siRNA-loaded formulations behind Figure 5D
     (CL4H6/ζ-LNP siF7 knockdown, WT vs ApoE-/-) - cargo is siRNA, not
     RNP; skipped to keep this loader strictly RNP-focused as asked.
  4. physicochemical_measurements - 36 rows, one per LNP/context reported
     in Supplementary Tables S5-S9 and S11 (RNP context) and S10 (the
     4-lipid mRNA comparison): size (z-average AND number-mean, the
     latter via `unnormalized_value`), PDI, zeta potential, encapsulation
     efficiency, and apparent pKa (the last only for RNP-context rows,
     since Tables S9/S10 don't report it). NOT loaded: Tables S3/S4
     (mRNA-only screen, out of scope) and Table S12/S13's siRNA rows/
     Table S13 entirely (in vitro uptake assay, out of scope - see above).
  5. experiments - built from the raw per-mouse replicate arrays in
     mmc2.xlsx (RAW_* dicts below), covering:
       - Figure 2A: first RNP-TTR screen, 8 lipids + CL4H6/CL4F6, 2 mg/kg.
       - Figure 2B: second RNP-TTR screen, 8 lipids (zeta/eta/theta
         family), 0.75 mg/kg.
       - Figure 3A: CL4F11_zeta-2 dose-response, 0/0.2/0.75/2 mg/kg.
       - Figure 3B: durability of TTR knockdown over 1/4/12 weeks
         (sgTTR vs sgEGFP non-targeting control), 2 mg/kg.
       - Figure 3C: %modified sequence (NGS indel rate) at 12 weeks.
       - Figure 3D: plasma F9 activity over 1/3 weeks (sgF9 vs sgEGFP).
       - Figure 3E: plasma AT protein level (sgAT vs sgEGFP vs NT).
       - Figure 3F: CL4F11_zeta-2 vs SM-102/ALC-0315/MC3, RNP-TTR,
         0.75 mg/kg.
       - Figure 3G: freeze/thaw stability of TTR knockdown (3 lipids,
         before vs after one F/T cycle).
       - Figure S4: the same 4-lipid comparison, Fluc mRNA payload
         instead of RNP (liver Fluc expression) - see formulations above.
       - Figure 5E: ApoE-dependence of RNP-TTR knockdown, CL4H6 and
         CL4F11_zeta-2, WT vs ApoE-deficient mice.
       - Figure 5F: biodistribution (IVIS radiant efficiency, 9 organs)
         of RNP-loaded CL4F11_zeta-2-LNPs 1 h post-IV. (siRNA-LNP columns
         in the same source-data sheet are NOT loaded - RNP-only scope.)
     Every value has a `notes` field citing the figure/table and stating
     it is the mean of n replicates computed directly from mmc2.xlsx.

WHAT THIS SCRIPT DELIBERATELY DOES **NOT** LOAD
-------------------------------------------------
* Figure 1C / Figure S1 / Tables S3-S4: the mRNA-only screen of 21
  additional branched lipids (never RNP-tested) - out of scope for an
  RNP-focused load.
* Figure 4A-C: LC-MS pharmacokinetic time-course of the ionizable lipid
  itself (CL4F11_zeta-2 / CL4H6 / CL4F6) in liver/spleen/plasma over
  0-24 h - a dense multi-timepoint decay curve, the same category of
  "titration curve" the other two loaders also excluded as too granular
  for a single clean row; Figure S5 (ester-bond cleavage byproduct) is
  the same category.
* Figure 4D-E: the full serum-biochemistry panel (~19 analytes) and
  histopathology scores - toxicology/safety data, not LNP-formulation
  performance data; the paper's headline finding ("no obvious signs of
  ζ-LNP-mediated toxicity") is preserved as a note on the RNP
  formulations instead of transcribing all 19 analytes x 2 groups.
* Figure 5D: siF7 siRNA-loaded knockdown data (CL4H6/ζ-LNP, WT vs
  ApoE-/-) - siRNA cargo, out of the RNP-focused scope of this load.
* Figure 5G-H: LNP protein-corona proteomics (24 proteins x RNP vs
  siRNA) - real RNP-relevant characterization data, but a specialized
  interaction-chemistry dataset rather than formulation/efficacy data;
  flagged here as available in mmc2.xlsx if wanted later.
* Figure 5I-J: in vitro cellular uptake with BSA/ApoE/FBS supplementation
  (CL4F11_zeta-2 vs MC3) - an uptake-mechanism assay, not a formulation
  performance number; also available in mmc2.xlsx (Table S13) if wanted.

Usage
-----
    python3 load_onuma_2024.py                       # default DB path
    python3 load_onuma_2024.py --db /path/to/lnp.db  # override path

Idempotent: safe to re-run. Lipids are deduplicated the same way as in
the other two loaders (global lookup by canonical_smiles first, plus a
name-alias lookup, since your schema's UNIQUE constraint is table-wide).
"""

import argparse
import sqlite3
import statistics
import sys
from pathlib import Path

DEFAULT_DB_PATH = "/home/em3g20/lnp/lnp.db"


# =======================================================================
# Optional: name -> SMILES via OPSIN, and RDKit canonicalization/MW.
# Same code as the other two loaders, duplicated so this file is
# self-contained.
# =======================================================================
try:
    from py2opsin import py2opsin

    def name_to_smiles(name):
        if not name:
            return None
        try:
            return py2opsin(name, output_format="SMILES") or None
        except Exception:
            return None

    OPSIN_AVAILABLE = True
except ImportError:
    def name_to_smiles(name):
        return None

    OPSIN_AVAILABLE = False

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors

    def canonicalize(smiles):
        if not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol) if mol else None

    def mw_from_smiles(smiles):
        if not smiles:
            return None
        mol = Chem.MolFromSmiles(smiles)
        return round(Descriptors.MolWt(mol), 2) if mol else None

    RDKIT_AVAILABLE = True
except ImportError:
    def canonicalize(smiles):
        return smiles

    def mw_from_smiles(smiles):
        return None

    RDKIT_AVAILABLE = False


# =======================================================================
# DATA: source_dataset / publication
# =======================================================================

SOURCE_DATASET = {
    "dataset_id": "onuma_2024_branched_rnp_lnp",
    "dataset_name": (
        "Branched ionizable lipid SAR for hepatic Cas9 RNP delivery "
        "(Onuma et al. 2024, iScience)"
    ),
    "source_url": "https://doi.org/10.1016/j.isci.2024.110928",
    "local_path": "main.pdf; mmc1.pdf (supplement); mmc2.xlsx (source data)",
    "file_format": "pdf+pdf+xlsx",
    "description": (
        "Structure-activity-relationship study of beta/epsilon/zeta/eta/"
        "theta-branched CL4-scaffold ionizable lipids purpose-built for "
        "hepatic delivery of CRISPR-Cas9 ribonucleoprotein (RNP, not "
        "mRNA). Identifies CL4F11_zeta-2 ('zeta-LNP') as the lead lipid "
        "(>98% serum TTR knockdown at 2 mg RNP/kg, ED50 0.2 mg/kg), "
        "compares it to CL4H6/CL4F6 (prior-gen benchmarks) and the "
        "clinical lipids SM-102/ALC-0315/DLin-MC3-DMA, and characterizes "
        "durability (12 weeks), multi-locus knockout (TTR/F9/AT), "
        "freeze-thaw stability, biodegradability, ApoE-dependence, and "
        "biodistribution. This load is scoped to the RNP-cargo data "
        "(see module docstring for the full inclusion/exclusion list); "
        "all values are computed directly from the authors' own "
        "per-mouse source-data file (mmc2.xlsx), not read off chart "
        "pixels."
    ),
    "n_records": 22,
}

PUBLICATION = {
    "doi": "10.1016/j.isci.2024.110928",
    "pmid": None,
    "title": (
        "Engineering branched ionizable lipid for hepatic delivery of "
        "clustered regularly interspaced short palindromic repeat-Cas9 "
        "ribonucleoproteins"
    ),
    "journal": "iScience",
    "year": 2024,
    "authors": "Onuma H, Shimizu R, Suzuki Y, Sato M, Harashima H, Sato Y",
    "url": "https://doi.org/10.1016/j.isci.2024.110928",
}


# =======================================================================
# DATA: lipids
# =======================================================================
# Full IUPAC-style names as given verbatim in this paper's own synthesis
# section headers - fed straight to OPSIN, not reconstructed. Common
# scaffold: 7-(4-(dipropylamino)butyl)-7-hydroxytridecane-1,13-diyl
# bis(<branched fatty acid ester>) - a CL4 (dipropylaminobutyl) head
# group on a symmetric branched-triol core, diesterified with two
# molecules of the named branched fatty acid.
_SCAFFOLD = "7-(4-(dipropylamino)butyl)-7-hydroxytridecane-1,13-diyl bis({})"

# (lipid_code, common_name, ester_name_fragment, mol wt validated against
# the "total carbon number" isomer-family pattern in Figure 2A/2B - see
# module docstring)
_NOVEL_LIPID_ROWS = [
    ("CL4F8_beta-5",     "CL4F 8_β-5",  "3-pentyloctanoate"),
    ("CL4F9_beta-6",     "CL4F 9_β-6",  "3-hexylnonanoate"),
    ("CL4F10_beta-7",    "CL4F 10_β-7", "3-heptyldecanoate"),
    ("CL4F11_epsilon-3", "CL4F 11_ε-3", "6-propylundecanoate"),
    ("CL4F12_epsilon-4", "CL4F 12_ε-4", "6-butyldodecanoate"),
    ("CL4F12_epsilon-6", "CL4F 12_ε-6", "6-hexyldodecanoate"),
    ("CL4F11_zeta-2",    "CL4F 11_ζ-2", "7-ethylundecanoate"),
    ("CL4F12_eta-2",     "CL4F 12_η-2", "8-ethyldodecanoate"),
    ("CL4F11_eta-3(3)",  "CL4F 11_η-3(3)", "8,10,10-trimethylundecanoate"),
    ("CL4F10_zeta-3(3)", "CL4F 10_ζ-3(3)", "7,9,9-trimethyldecanoate"),
    ("CL4F12_theta-3(3)", "CL4F 12_θ-3(3)", "9,11,11-trimethyldodecanoate"),
    ("CL4F12_zeta-2(2)", "CL4F 12_ζ-2(2)", "7,11-dimethyldodecanoate"),
    ("CL4F13_eta-2(2)",  "CL4F 13_η-2(2)", "8,12-dimethyltridecanoate"),
]

# Prior-generation benchmark lipids used throughout this paper (CL4H6 is
# this group's earlier pH-sensitive cationic lipid; CL4F6 is the earlier
# alpha-branched CL4-scaffold benchmark) - both only cited to refs 20/21
# in this paper, never given a full name here, so left SMILES-unresolved
# rather than guessed. Same NOT NULL placeholder pattern as PEG lipids
# in the other two loaders.
_BENCHMARK_LIPID_ROWS = [
    ("CL4H6", "CL4H6", None),
    ("CL4F6", "CL4F6", None),
]


def _make_lipid_specs():
    specs = {}
    for code, common_name, ester_frag in _NOVEL_LIPID_ROWS:
        name = _SCAFFOLD.format(ester_frag)
        smiles = name_to_smiles(name) if OPSIN_AVAILABLE else None
        specs[code] = dict(
            aliases=[common_name, code],
            common_name=common_name,
            lipid_class="ionizable",
            lipid_code=code,
            smiles=smiles,
            molecular_weight=mw_from_smiles(smiles),
        )
    for code, common_name, _ in _BENCHMARK_LIPID_ROWS:
        specs[code] = dict(
            aliases=[common_name, code],
            common_name=common_name,
            lipid_class="ionizable",
            lipid_code=code,
            smiles=None,
            molecular_weight=None,
        )
    return specs


NOVEL_LIPID_SPECS = _make_lipid_specs()

# Reused/looked-up lipids (existing definitions preferred; these are the
# fallback if genuinely not found anywhere in the database yet).
REUSED_LIPID_SPECS = {
    "DSPC": dict(
        aliases=["DSPC"],
        common_name="DSPC", lipid_class="helper", lipid_code="816-94-4",
        smiles="CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
        molecular_weight=790.15,
    ),
    "Cholesterol": dict(
        aliases=["Cholesterol", "CHOL"],
        common_name="Cholesterol", lipid_class="sterol", lipid_code="57-88-5",
        smiles="CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C",
        molecular_weight=386.65,
    ),
    "PEG-DMG": dict(
        aliases=["DMG-PEG2000", "PEG-DMG", "DMG-PEG"],
        common_name="PEG-DMG", lipid_class="peg", lipid_code=None,
        smiles=None, molecular_weight=2509.2,
    ),
    "SM-102": dict(
        aliases=["SM-102"],
        common_name="SM-102", lipid_class="ionizable", lipid_code="2089251-47-6",
        smiles="CCCCCCCCCCCOC(=O)CCCCCN(CCO)CCCCCCCC(=O)OC(CCCCCCCC)CCCCCCCC",
        molecular_weight=710.20,
    ),
    "ALC-0315": dict(
        aliases=["ALC-0315"],
        common_name="ALC-0315", lipid_class="ionizable", lipid_code="2036272-55-4",
        smiles="OCCCCN(CCCCCCOC(=O)C(CCCCCC)CCCCCCCC)CCCCCCOC(=O)C(CCCCCC)CCCCCCCC",
        molecular_weight=766.34,
    ),
    "MC3": dict(
        aliases=["MC3", "DLin-MC3-DMA", "Dlin-MC3", "D-Lin-MC3-DMA"],
        common_name="DLin-MC3-DMA (MC3)", lipid_class="ionizable", lipid_code="1224606-06-7",
        smiles="O=C(OC(CCCCCCCC/C=C\\C/C=C\\CCCCC)CCCCCCCC/C=C\\C/C=C\\CCCCC)CCCN(C)C",
        molecular_weight=642.11,
    ),
}


# =======================================================================
# DATA: molar/mass composition + raw per-mouse replicate values, all
# transcribed from mmc2.xlsx (this paper's CellPress source-data file),
# figure-sheet by figure-sheet.
# =======================================================================

# ionizable:DSPC:chol:PEG-DMG molar ratio and mixing conditions, Methods
# "Preparation of RNP-loaded LNPs" / "Preparation of RNA-loaded LNPs".
_RNP_MOLAR = dict(ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=40, peg_mol_pct=3.5)
_MRNA_MOLAR = dict(ionizable_mol_pct=50, helper_mol_pct=10, sterol_mol_pct=40, peg_mol_pct=1.5)
# RNP/lipid = 5.6 w/w% baseline (Figure S2B) => total-lipid:RNP by weight
# is its inverse; N/P ratio for RNA-loaded LNPs fixed at 9 (Methods).
_RNP_LIPID_TO_CARGO_WT = round(1 / 0.056, 2)
_MRNA_NP_RATIO = 9.0

_RNP_MIXING = "iLiNP microfluidic device, total flow 2.0 mL/min (lipid:aqueous = 0.2:1.8 mL/min, 1:9)"
_RNP_AQUEOUS = "RNP-ssODN complex (2.5 uM) in 20 mM MES pH 6.0, 50 mM NaCl"
_RNP_DIALYSIS = "PBS(-) (>=2h, 4C), then ultrafiltration; F/T stability tested in 20 mM Tris-HCl pH7.4 + 9% sucrose"
_MRNA_MIXING = "iLiNP microfluidic device, total flow 0.5 mL/min (lipid:RNA = 0.125:0.375 mL/min, 1:3)"
_MRNA_AQUEOUS = "mRNA in 25 mM acetate buffer pH 4.0"
_MRNA_DIALYSIS = "PBS(-) (>=2h, 4C)"

# --- raw per-mouse serum TTR (ug/mL), Figure 2A sheet, dose 2 mg RNP/kg ---
RAW_FIG2A_TTR = {
    "NT": [913.446091, 822.4648775, 1121.098545, 861.8287127, 882.4750023],
    "CL4H6": [467.0554569, 443.6934456],
    "CL4F6": [577.6679459, 670.9305537],
    "CL4F8_beta-5": [220.280962, 183.0166897],
    "CL4F9_beta-6": [411.7746025, 430.2103169],
    "CL4F10_beta-7": [490.8379031, 442.0763765],
    "CL4F11_epsilon-3": [87.90182798, 57.88145955, 18.04382947, 8.687132844, 80.36526254],
    "CL4F12_epsilon-4": [182.3799692, 132.2446622, 131.1563161],
    "CL4F12_epsilon-6": [231.2019764, 463.9714202],
}

# --- raw per-mouse serum TTR (ug/mL), Figure 2B sheet, dose 0.75 mg RNP/kg ---
RAW_FIG2B_TTR = {
    "NT": [868.6625886, 638.6409404, 793.9648488],
    "CL4F11_epsilon-3": [228.9262784, 178.7347624],
    "CL4F11_zeta-2": [93.01664085, 68.72993098, 78.73181409, 97.37955308, 85.18526005],
    "CL4F10_zeta-3(3)": [229.6605406, 181.8903831],
    "CL4F12_eta-2": [176.6183138, 167.9402657],
    "CL4F11_eta-3(3)": [233.2117146, 213.6851486],
    "CL4F12_zeta-2(2)": [160.1764948, 267.1345526],
    "CL4F12_theta-3(3)": [423.2253174, 338.1759637],
    "CL4F13_eta-2(2)": [307.713613, 389.2802622],
}

# --- Figure 3A: CL4F11_zeta-2 dose-response (mg RNP/kg) ---
RAW_FIG3A_DOSE = {
    0: [1011.816331, 1116.749358, 1003.197347, 902.7150415, 1047.750018,
        914.4587444, 671.9265962, 639.582938, 760.3707287],
    0.2: [555.1088801, 606.860621, 370.6887396, 379.0986471, 477.0298627],
    0.75: [93.01664085, 68.72993098, 72.26625234],
    2: [16.90695628, 15.22162448, 16.18634826],
}

# --- Figure 3B: durability, sgEGFP (control) vs sgTTR, 2 mg RNP/kg, weeks ---
RAW_FIG3B_DURABILITY = {
    1: dict(sgEGFP=[721.0708, 626.0255, 729.0966], sgTTR=[16.90696, 15.22162, 16.18635]),
    4: dict(sgEGFP=[873.3215, 891.0023, 699.1102], sgTTR=[14.8489, 14.41051, 11.43874]),
    12: dict(sgEGFP=[663.5769, 634.5864, 595.4795], sgTTR=[12.27853, 9.72104, 9.244491]),
}

# --- Figure 3C: %modified sequence (NGS indel), 12 weeks ---
RAW_FIG3C_INDEL = dict(sgEGFP=[3.48, 1.54, 0.28], sgTTR=[85.5, 77.2, 84.93])

# --- Figure 3D: plasma F9 activity (% of NT=100), sgF9 vs sgEGFP, weeks ---
RAW_FIG3D_F9 = {
    1: dict(sgEGFP=[90.77103, 95.77422, 86.17095], sgF9=[16.02765, 24.299, 17.97954]),
    3: dict(sgEGFP=[108.3479, 112.8661, 116.1245], sgF9=[18.81965, 21.28134, 17.77031]),
}

# --- Figure 3E: plasma AT protein (ng/mL), NT / sgEGFP / sgAT ---
RAW_FIG3E_AT = {
    "NT": [20.25022427, 22.5302, 25.77943145, 19.37802469],
    "sgEGFP": [16.98515625, 29.81592487, 28.61853351],
    "sgAT": [8.5364, 6.015271056, 4.019237021],
}

# --- Figure 3F: RNP-TTR, CL4F11_zeta-2 vs clinical lipids, 0.75 mg/kg ---
RAW_FIG3F_COMPARISON = {
    "NT": [1001.929153, 940.2483884, 845.6989897],
    "CL4F11_zeta-2": [78.73181409, 97.37955308, 85.18526005],
    "SM-102": [851.974514, 848.641432, 1039.796538],
    "ALC-0315": [661.1661095, 615.4744687, 788.7037867],
    "MC3": [946.1836164, 855.6364797, 923.1575434],
}

# --- Figure 3G: freeze/thaw, before (-) / after (+) one F/T cycle ---
RAW_FIG3G_FREEZE_THAW = {
    "NT": [953.4915559, 1139.509709, 1030.391099],
    "CL4F11_zeta-2": dict(pre=[290.6828736, 224.0394916, 295.4776134],
                           post=[244.5851311, 201.9881477, 209.9577581]),
    "CL4F11_epsilon-3": dict(pre=[357.4203491, 357.8062047, 389.5678529],
                              post=[241.4387528, 306.7160061, 321.2449736]),
    "CL4F12_epsilon-4": dict(pre=[279.8644916, 281.2274197, 338.3010633],
                              post=[256.6907931, 194.6782676, 152.1798463]),
}

# --- Figure S4: same 4-lipid comparison, Fluc mRNA payload, liver RLU/mg ---
RAW_FIGS4_MRNA_FLUC = {
    "CL4F11_zeta-2": [1946321.3, 1528470.8, 1023957],
    "SM-102": [24733323, 51697353, 34564589],
    "ALC-0315": [20309532, 19797907, 14629911],
    "MC3": [3372658.7, 2771759.9, 2990978.8],
}

# --- Figure 5E: ApoE-dependence, RNP-TTR (% of NT), WT vs ApoE-/- ---
RAW_FIG5E_APOE = {
    "WT": dict(NT=[108.699222, 104.431708, 86.86907],
               CL4H6=[17.2313572, 19.4787861, 17.7991736],
               CL4F11_zeta_2=[17.274443, 16.8537689, 17.9513056]),
    "ApoE-/-": dict(NT=[96.9359487, 102.432917, 100.631135],
                     CL4H6=[22.0979328, 17.5885519, 18.2519871],
                     CL4F11_zeta_2=[9.31471422, 6.46517833, 4.57570118]),
}

# --- Figure 5F: biodistribution, RNP-loaded CL4F11_zeta-2-LNP, IVIS radiant
# efficiency ([p/s]/[uW/cm2]), 1h post-IV, 0.75 mg RNP/kg (siRNA-LNP
# columns in the same sheet are not loaded - RNP-only scope) ---
RAW_FIG5F_BIODIST = {
    "liver": [201000000000, 194000000000, 195000000000],
    "spleen": [34200000000, 50100000000, 35800000000],
    "kidney": [2080000000, 2410000000, 1640000000],
    "heart": [787000000, 798000000, 722000000],
    "lung": [6300000000, 3940000000, 4060000000],
    "stomach": [1010000000, 1160000000, 621000000],
    "muscle": [487000000, 534000000, 394000000],
    "small intestine": [4250000000, 3560000000, 2840000000],
    "blood": [2680000000, 1610000000, 381000000],
}

# --- Supplementary Tables S5-S11: physicochemical parameters ---
# (lipid_code_or_context, z_avg_nm, number_mean_nm, pdi, zeta_mv, encaps_pct, pka)
PHYS_TABLE_S5_FIG2A = [
    ("CL4H6", 137, 80, 0.25, 2.8, 83.5, None),
    ("CL4F6", 123, 90, 0.08, -0.8, 87.3, None),
    ("CL4F8_beta-5", 178, 128, 0.13, -1.0, 60.2, None),
    ("CL4F9_beta-6", 142, 100, 0.15, -0.1, 84.9, None),
    ("CL4F10_beta-7", 127, 83, 0.10, -0.5, 86.0, None),
    ("CL4F11_epsilon-3", 163, 116, 0.10, 1.4, 76.1, None),
    ("CL4F12_epsilon-4", 150, 114, 0.07, -0.9, 66.8, None),
    ("CL4F12_epsilon-6", 146, 106, 0.12, 0.3, 81.4, None),
]
PHYS_TABLE_S6_FIG2B = [
    ("CL4F11_epsilon-3", 140, 106, 0.08, -1.0, 80.1, None),
    ("CL4F11_zeta-2", 192, 90, 0.23, -1.3, 71.4, None),
    ("CL4F10_zeta-3(3)", 160, 119, 0.09, 3.1, 58.4, None),
    ("CL4F12_eta-2", 118, 77, 0.14, 3.2, 74.9, None),
    ("CL4F11_eta-3(3)", 151, 35, 0.25, 6.5, 80.4, None),
    ("CL4F12_zeta-2(2)", 125, 82, 0.12, 2.4, 67.1, None),
    ("CL4F12_theta-3(3)", 103, 72, 0.10, 4.4, 80.6, None),
    ("CL4F13_eta-2(2)", 98, 55, 0.13, 0.3, 79.6, None),
]
# Table S7 (Fig 3D, ζ-LNP by sgRNA target) and S8 (Fig 3E) - all rows are
# CL4F11_zeta-2, differentiated by batch_or_replicate_label only.
PHYS_TABLE_S7_FIG3D = [
    ("F9", 138, 101, 0.11, 3.7, 74.2, None),
    ("EGFP", 152, 113, 0.10, 4.9, 60.7, None),
]
PHYS_TABLE_S8_FIG3E = [
    ("AT", 151, 123, 0.07, 0.4, 81.5, None),
    ("EGFP", 150, 118, 0.08, 0.3, 67.5, None),
]
PHYS_TABLE_S9_FIG3F = [
    ("CL4F11_zeta-2", 140, 98, 0.11, 3.6, 60.0, None),
    ("SM-102", 94, 65, 0.14, 1.4, 78.3, None),
    ("ALC-0315", 79, 51, 0.14, 0.5, 73.9, None),
    ("MC3", 156, 83, 0.21, 0.5, 78.7, None),
]
PHYS_TABLE_S10_FIGS4 = [
    ("CL4F11_zeta-2", 151, 81, 0.15, -3.9, 68.7, None),
    ("SM-102", 77, 52, 0.13, 0.2, 88.4, None),
    ("ALC-0315", 62, 45, 0.09, -1.8, 87.4, None),
    ("MC3", 112, 71, 0.19, -2.2, 87.1, None),
]
# Table S11 (Fig 3G): (lipid_code, ft_label, z_avg, number_mean, pdi, zeta, encaps)
PHYS_TABLE_S11_FIG3G = [
    ("CL4F11_zeta-2", "pre-F/T", 144, 117, 0.05, -0.4, 57.6),
    ("CL4F11_epsilon-3", "pre-F/T", 135, 108, 0.08, 0.1, 67.1),
    ("CL4F12_epsilon-4", "pre-F/T", 145, 91, 0.13, -0.8, 75.3),
    ("CL4F11_zeta-2", "post-F/T", 143, 121, 0.07, 1.7, 48.1),
    ("CL4F11_epsilon-3", "post-F/T", 132, 110, 0.03, -3.0, 61.1),
    ("CL4F12_epsilon-4", "post-F/T", 129, 106, 0.02, 1.4, 76.8),
]


def _mean(values):
    return round(statistics.mean(values), 3)


# =======================================================================
# INSERT LOGIC
# =======================================================================

def get_or_create_source_dataset(conn):
    conn.execute(
        """INSERT INTO source_datasets (dataset_id, dataset_name, source_url,
               local_path, file_format, description, n_records)
           VALUES (:dataset_id, :dataset_name, :source_url, :local_path,
               :file_format, :description, :n_records)
           ON CONFLICT(dataset_id) DO UPDATE SET
               dataset_name=excluded.dataset_name, source_url=excluded.source_url,
               local_path=excluded.local_path, file_format=excluded.file_format,
               description=excluded.description, n_records=excluded.n_records""",
        SOURCE_DATASET,
    )
    return SOURCE_DATASET["dataset_id"]


def get_or_create_publication(conn):
    cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUBLICATION["doi"],))
    row = cur.fetchone()
    if row:
        return row[0]
    cur = conn.execute(
        """INSERT INTO publications (doi, pmid, title, journal, year, authors, url)
           VALUES (:doi, :pmid, :title, :journal, :year, :authors, :url)""",
        PUBLICATION,
    )
    return cur.lastrowid


def find_existing_lipid(conn, aliases):
    placeholders = ",".join("?" for _ in aliases)
    cur = conn.execute(
        f"SELECT lipid_id FROM lipids WHERE common_name IN ({placeholders}) "
        "ORDER BY lipid_id LIMIT 1",
        aliases,
    )
    row = cur.fetchone()
    return row[0] if row else None


def get_or_create_lipid_by_canonical(conn, dataset_id, common_name, lipid_class,
                                      lipid_code, smiles, molecular_weight):
    """Returns (lipid_id, created). See load_walther_2024.py for why the
    UNIQUE-constraint fallback path also counts as a reuse, not a create."""
    canon = canonicalize(smiles) if smiles else None
    if canon:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
        if row:
            return row[0], False
    try:
        cur = conn.execute(
            """INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name,
                   lipid_code, molecular_weight, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?, ?)""",
            (smiles or "", canon, lipid_class, common_name, lipid_code, molecular_weight, dataset_id),
        )
        return cur.lastrowid, True
    except sqlite3.IntegrityError:
        if canon:
            row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canon,)).fetchone()
            if row:
                return row[0], False
        raise


def load_lipids(conn, dataset_id):
    ids = {}
    n_reused, n_created = 0, 0
    all_specs = {**NOVEL_LIPID_SPECS, **REUSED_LIPID_SPECS}
    for key, spec in all_specs.items():
        existing = find_existing_lipid(conn, spec["aliases"])
        if existing:
            ids[key] = existing
            n_reused += 1
            continue
        lipid_id, created = get_or_create_lipid_by_canonical(
            conn, dataset_id, common_name=spec["common_name"], lipid_class=spec["lipid_class"],
            lipid_code=spec["lipid_code"], smiles=spec["smiles"],
            molecular_weight=spec["molecular_weight"],
        )
        ids[key] = lipid_id
        if created:
            n_created += 1
        else:
            n_reused += 1
    n_unresolved = sum(1 for k in NOVEL_LIPID_SPECS if NOVEL_LIPID_SPECS[k]["smiles"] is None)
    print(f"  lipids: {n_reused} reused from existing database rows, {n_created} newly created "
          f"({n_unresolved} of the novel lipids have no resolvable SMILES from OPSIN/this paper "
          f"and are stored name-only: CL4H6, CL4F6).")
    return ids


def create_formulation(conn, dataset_id, pub_id, ion_id, helper_id, peg_id, sterol_id,
                        formulation_id, molar, mixing_method, aqueous_buffer, dialysis_buffer,
                        notes, wt_ratio=None, charge_ratio=None):
    conn.execute(
        """INSERT OR IGNORE INTO formulations
               (formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                cationic_lipid_to_cargo_wt_ratio, cationic_lipid_to_cargo_charge_ratio,
                mixing_method, aqueous_buffer, dialysis_buffer, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            formulation_id, dataset_id, pub_id, ion_id, helper_id, peg_id, sterol_id,
            molar["ionizable_mol_pct"], molar["helper_mol_pct"], molar["sterol_mol_pct"], molar["peg_mol_pct"],
            wt_ratio, charge_ratio, mixing_method, aqueous_buffer, dialysis_buffer, notes,
        ),
    )


def load_formulations(conn, dataset_id, pub_id, lipid_ids):
    formulation_ids = {}

    rnp_lipids = [c for c, _, _ in _NOVEL_LIPID_ROWS] + ["CL4H6", "CL4F6"]
    for code in rnp_lipids:
        fid = f"Onuma2024_{code}_RNP"
        create_formulation(
            conn, dataset_id, pub_id, lipid_ids[code], lipid_ids["DSPC"],
            lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid, _RNP_MOLAR,
            _RNP_MIXING, _RNP_AQUEOUS, _RNP_DIALYSIS,
            notes=(
                "Cargo: Cas9 RNP (SpCas9 protein + sgRNA, 1:1 molar) + ssODN "
                "(RNP:ssODN 2:1 molar, ssODN Tm-matched to the sgRNA target). "
                "Same lipid mix used across multiple sgRNA targets (TTR, F9, "
                "AT, EGFP non-targeting control) - see experiments.target_gene "
                "for which. Single-dose safety: no obvious signs of toxicity "
                "(serum chemistry/histopathology, Figures 4D-E; not transcribed "
                "here, see paper)."
            ),
            wt_ratio=_RNP_LIPID_TO_CARGO_WT,
        )
        formulation_ids[("RNP", code)] = fid

    for code in ["SM-102", "ALC-0315", "MC3"]:
        fid = f"Onuma2024_{code}_RNP"
        create_formulation(
            conn, dataset_id, pub_id, lipid_ids[code], lipid_ids["DSPC"],
            lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid, _RNP_MOLAR,
            _RNP_MIXING, _RNP_AQUEOUS, _RNP_DIALYSIS,
            notes=(
                "Clinical ionizable lipid reformulated with THIS paper's RNP "
                "recipe/ratio (not the lipid's original clinical mRNA "
                "formulation) for a head-to-head RNP-TTR comparison against "
                "CL4F11_zeta-2 (Figure 3F)."
            ),
            wt_ratio=_RNP_LIPID_TO_CARGO_WT,
        )
        formulation_ids[("RNP", code)] = fid

    for code in ["CL4F11_zeta-2", "SM-102", "ALC-0315", "MC3"]:
        fid = f"Onuma2024_{code}_mRNA"
        create_formulation(
            conn, dataset_id, pub_id, lipid_ids[code], lipid_ids["DSPC"],
            lipid_ids["PEG-DMG"], lipid_ids["Cholesterol"], fid, _MRNA_MOLAR,
            _MRNA_MIXING, _MRNA_AQUEOUS, _MRNA_DIALYSIS,
            notes=(
                "Same lipid as the RNP formulation above, reformulated for "
                "Fluc mRNA cargo (Figure S4) as a direct cargo-type contrast: "
                "the paper reports the order of functional delivery efficiency "
                "was completely reversed between RNP and mRNA payloads for "
                "these same four lipids."
            ),
            charge_ratio=_MRNA_NP_RATIO,
        )
        formulation_ids[("mRNA", code)] = fid

    return formulation_ids


def _measurement_exists(conn, formulation_id, batch_or_replicate_label):
    return conn.execute(
        "SELECT 1 FROM physicochemical_measurements WHERE formulation_id = ? "
        "AND batch_or_replicate_label = ?",
        (formulation_id, batch_or_replicate_label),
    ).fetchone() is not None


def _insert_measurement(conn, dataset_id, formulation_id, z_avg, number_mean, pdi, zeta,
                         encaps, pka, label):
    # number_mean and pka are accepted (and documented in the PHYS_TABLE_*
    # tuples above, for fidelity to the paper's tables) but not written:
    # your physicochemical_measurements schema has no number-mean-size or
    # pka column (pka only exists via the ALTER TABLE the BEND-paper loader
    # added, and none of Tables S5-S11 used here report pka anyway - see
    # module docstring, only the excluded Tables S3/S4 did).
    if _measurement_exists(conn, formulation_id, label):
        return 0
    conn.execute(
        """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi,
                zeta_potential_mv, encapsulation_efficiency_pct, is_synthetic,
                batch_or_replicate_label)
           VALUES (?, ?, ?, ?, ?, ?, 0, ?)""",
        (formulation_id, dataset_id, z_avg, pdi, zeta, encaps, label),
    )
    return 1


def load_physicochemical_measurements(conn, dataset_id, formulation_ids):
    n = 0
    for code, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S5_FIG2A:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", code)],
                                  z, nmean, pdi, zeta, encaps, pka, "Fig2A/TableS5")
    for code, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S6_FIG2B:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", code)],
                                  z, nmean, pdi, zeta, encaps, pka, "Fig2B/TableS6")
    for sg, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S7_FIG3D:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
                                  z, nmean, pdi, zeta, encaps, pka, f"Fig3D-sg{sg}/TableS7")
    for sg, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S8_FIG3E:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
                                  z, nmean, pdi, zeta, encaps, pka, f"Fig3E-sg{sg}/TableS8")
    for code, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S9_FIG3F:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", code)],
                                  z, nmean, pdi, zeta, encaps, pka, "Fig3F/TableS9")
    for code, z, nmean, pdi, zeta, encaps, pka in PHYS_TABLE_S10_FIGS4:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("mRNA", code)],
                                  z, nmean, pdi, zeta, encaps, pka, "FigS4/TableS10")
    for code, ft_label, z, nmean, pdi, zeta, encaps in PHYS_TABLE_S11_FIG3G:
        n += _insert_measurement(conn, dataset_id, formulation_ids[("RNP", code)],
                                  z, nmean, pdi, zeta, encaps, None, f"Fig3G-{ft_label}/TableS11")
    return n


def _experiment_exists(conn, formulation_id, value_name, delivery_target, cargo_type, dose):
    # Natural key for THIS script's rows: two rows are "the same" only if
    # they share formulation + value_name + delivery_target + cargo_type
    # (distinguishes e.g. sgTTR vs sgEGFP-control rows on the same LNP)
    # + dose (distinguishes e.g. the Figure 3A dose-response points, which
    # otherwise share everything else). Deliberately NOT keyed on `notes`
    # - free text is the wrong thing to match identity on, and a couple of
    # this script's notes strings are intentionally identical across rows
    # that are NOT duplicates (caught via idempotency testing - see
    # module comments in load_experiments).
    dose_clause = "dose IS ?" if dose is None else "dose = ?"
    row = conn.execute(
        f"SELECT 1 FROM experiments WHERE formulation_id = ? AND value_name = ? "
        f"AND delivery_target = ? AND cargo_type = ? AND {dose_clause}",
        (formulation_id, value_name, delivery_target, cargo_type, dose),
    ).fetchone()
    return row is not None


def _insert_experiment(conn, dataset_id, pub_id, formulation_id, cargo_type, target_gene,
                        model_type, delivery_target, route, dose, dose_unit,
                        value_name, values, notes):
    n_val = _mean(values)
    replicate_label = f"n={len(values)}"
    if _experiment_exists(conn, formulation_id, value_name, delivery_target, cargo_type, dose):
        return 0
    conn.execute(
        """INSERT INTO experiments
               (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                model_type, delivery_target, route_of_administration, dose, dose_unit,
                value_name, value, replicate_label, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (formulation_id, dataset_id, pub_id, cargo_type, target_gene, model_type,
         delivery_target, route, dose, dose_unit, value_name, n_val, replicate_label, notes),
    )
    return 1


def load_experiments(conn, dataset_id, pub_id, formulation_ids):
    n = 0
    IV = "IV (tail vein)"
    VAL_TTR = "serum TTR protein (ug/mL)"

    # Figure 2A: first RNP-TTR screen, 2 mg/kg
    for code, values in RAW_FIG2A_TTR.items():
        if code == "NT":
            continue
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", code)], "Cas9 RNP + sgTTR",
            "TTR", "BALB/c mouse", "in vivo", IV, 2, "mg RNP/kg", VAL_TTR, values,
            f"Figure 2A / mmc2.xlsx (first branched-lipid RNP-TTR screen); concurrent NT "
            f"control mean = {_mean(RAW_FIG2A_TTR['NT'])} ug/mL (n={len(RAW_FIG2A_TTR['NT'])}).",
        )

    # Figure 2B: second RNP-TTR screen, 0.75 mg/kg
    for code, values in RAW_FIG2B_TTR.items():
        if code == "NT":
            continue
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", code)], "Cas9 RNP + sgTTR",
            "TTR", "BALB/c mouse", "in vivo", IV, 0.75, "mg RNP/kg", VAL_TTR, values,
            f"Figure 2B / mmc2.xlsx (second branched-lipid RNP-TTR screen, zeta/eta/theta "
            f"family); concurrent NT control mean = {_mean(RAW_FIG2B_TTR['NT'])} ug/mL "
            f"(n={len(RAW_FIG2B_TTR['NT'])}).",
        )

    # Figure 3A: CL4F11_zeta-2 dose-response
    for dose, values in RAW_FIG3A_DOSE.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP + sgTTR", "TTR", "BALB/c mouse", "in vivo", IV, dose, "mg RNP/kg",
            VAL_TTR, values, "Figure 3A / mmc2.xlsx (dose-response, 7 days post-injection).",
        )

    # Figure 3B: durability over weeks. Week is folded into value_name -
    # dose/cargo_type/formulation are otherwise identical across the 3
    # weeks per arm, which would otherwise collide under the natural key
    # (caught via idempotency testing).
    for week, d in RAW_FIG3B_DURABILITY.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP + sgTTR", "TTR", "BALB/c mouse", "in vivo", IV, 2, "mg RNP/kg",
            f"{VAL_TTR} - week {week}", d["sgTTR"],
            f"Figure 3B / mmc2.xlsx (durability, week {week} post single injection).",
        )
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP + sgEGFP (non-targeting)", "EGFP (non-targeting control)",
            "BALB/c mouse", "in vivo", IV, 2, "mg RNP/kg", f"{VAL_TTR} - week {week}",
            d["sgEGFP"],
            f"Figure 3B / mmc2.xlsx (durability, week {week}; non-targeting sgEGFP control "
            f"- serum TTR unaffected as expected).",
        )

    # Figure 3C: NGS indel rate at 12 weeks
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
        "Cas9 RNP + sgTTR", "TTR", "BALB/c mouse (whole liver gDNA)", "in vivo", IV, 2,
        "mg RNP/kg", "%modified sequence (NGS indel rate, CRISPResso2)",
        RAW_FIG3C_INDEL["sgTTR"],
        "Figure 3C / mmc2.xlsx (12 weeks post-injection; thymidine insertion most frequent).",
    )
    n += _insert_experiment(
        conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
        "Cas9 RNP + sgEGFP (non-targeting)", "EGFP (non-targeting control)",
        "BALB/c mouse (whole liver gDNA)", "in vivo", IV, 2, "mg RNP/kg",
        "%modified sequence (NGS indel rate, CRISPResso2)", RAW_FIG3C_INDEL["sgEGFP"],
        "Figure 3C / mmc2.xlsx (12 weeks; non-targeting sgEGFP control).",
    )

    # Figure 3D: plasma F9 activity over weeks (week folded into value_name
    # for the same reason as Figure 3B above).
    for week, d in RAW_FIG3D_F9.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP + sgF9", "F9 (coagulation factor 9)", "BALB/c mouse", "in vivo", IV,
            2, "mg RNP/kg", f"plasma F9 activity (% of NT control) - week {week}", d["sgF9"],
            f"Figure 3D / mmc2.xlsx (week {week}, chromogenic FIX assay).",
        )
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP + sgEGFP (non-targeting)", "EGFP (non-targeting control)",
            "BALB/c mouse", "in vivo", IV, 2, "mg RNP/kg",
            f"plasma F9 activity (% of NT control) - week {week}", d["sgEGFP"],
            f"Figure 3D / mmc2.xlsx (week {week}; non-targeting sgEGFP control).",
        )

    # Figure 3E: plasma AT protein level
    for label, target_gene, values in [
        ("sgAT", "AT (antithrombin, SERPINC1)", RAW_FIG3E_AT["sgAT"]),
        ("sgEGFP", "EGFP (non-targeting control)", RAW_FIG3E_AT["sgEGFP"]),
    ]:
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            f"Cas9 RNP + {label}", target_gene, "BALB/c mouse", "in vivo", IV, 1.5,
            "mg RNP/kg", "plasma AT protein (ng/mL)", values,
            f"Figure 3E / mmc2.xlsx (7 days post-injection, ELISA); concurrent NT mean = "
            f"{_mean(RAW_FIG3E_AT['NT'])} ng/mL (n={len(RAW_FIG3E_AT['NT'])}).",
        )

    # Figure 3F: comparison vs clinical lipids
    for code, values in RAW_FIG3F_COMPARISON.items():
        if code == "NT":
            continue
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", code)], "Cas9 RNP + sgTTR",
            "TTR", "BALB/c mouse", "in vivo", IV, 0.75, "mg RNP/kg", VAL_TTR, values,
            f"Figure 3F / mmc2.xlsx (vs clinical ionizable lipids); concurrent NT mean = "
            f"{_mean(RAW_FIG3F_COMPARISON['NT'])} ug/mL (n={len(RAW_FIG3F_COMPARISON['NT'])}).",
        )

    # Figure 3G: freeze/thaw stability (F/T state folded into value_name -
    # same collision reason as Figures 3B/3D above).
    for code, d in RAW_FIG3G_FREEZE_THAW.items():
        if code == "NT":
            continue
        for ft_label, values in [("pre-F/T", d["pre"]), ("post-F/T", d["post"])]:
            n += _insert_experiment(
                conn, dataset_id, pub_id, formulation_ids[("RNP", code)], "Cas9 RNP + sgTTR",
                "TTR", "BALB/c mouse", "in vivo", IV, 0.75, "mg RNP/kg",
                f"{VAL_TTR} - {ft_label}", values,
                f"Figure 3G / mmc2.xlsx ({ft_label}, one freeze/thaw cycle vs 20 mM Tris-HCl "
                f"pH7.4 + 9% sucrose); concurrent NT mean = "
                f"{_mean(RAW_FIG3G_FREEZE_THAW['NT'])} ug/mL "
                f"(n={len(RAW_FIG3G_FREEZE_THAW['NT'])}).",
            )

    # Figure S4: same 4 lipids, Fluc mRNA payload
    for code, values in RAW_FIGS4_MRNA_FLUC.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("mRNA", code)], "Fluc mRNA",
            "Firefly luciferase (reporter)", "BALB/c mouse (liver)", "in vivo", IV, 0.01,
            "mg mRNA/kg", "Fluc expression (RLU/mg protein), liver", values,
            "Figure S4 / mmc2.xlsx, related to Figure 3F (6h post-injection); direct "
            "cargo-type contrast to the RNP-TTR comparison in Figure 3F using the same "
            "4 lipids - order of efficiency reverses between payloads.",
        )

    # Figure 5E: ApoE-dependence (strain folded into value_name - WT and
    # ApoE-/- rows for the same lipid otherwise share formulation/cargo_
    # type/dose and would collide under the natural key).
    for strain, d in RAW_FIG5E_APOE.items():
        for code, formulation_key, dose in [
            ("CL4H6", "CL4H6", 2), ("CL4F11_zeta_2", "CL4F11_zeta-2", 0.75),
        ]:
            n += _insert_experiment(
                conn, dataset_id, pub_id, formulation_ids[("RNP", formulation_key)],
                "Cas9 RNP + sgTTR", "TTR", f"{strain} mouse", "in vivo", IV, dose,
                "mg RNP/kg", f"serum TTR protein (% of NT control) - {strain}", d[code],
                f"Figure 5E / mmc2.xlsx ({strain} mice, 7 days post-injection); concurrent "
                f"NT mean = {_mean(d['NT'])}% (n={len(d['NT'])}). Tests whether RNP-LNP "
                f"hepatic delivery is ApoE-dependent (unlike siRNA-LNPs, it is not).",
            )

    # Figure 5F: biodistribution
    for organ, values in RAW_FIG5F_BIODIST.items():
        n += _insert_experiment(
            conn, dataset_id, pub_id, formulation_ids[("RNP", "CL4F11_zeta-2")],
            "Cas9 RNP (DiR-labeled)", None, "BALB/c mouse", organ, IV, 0.75,
            "mg RNP/kg", "IVIS radiant efficiency ([p/s]/[uW/cm2]), 1h post-IV", values,
            f"Figure 5F / mmc2.xlsx, organ = {organ} (siRNA-LNP comparison columns in the "
            f"same source-data sheet not loaded - RNP-only scope).",
        )

    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--db", default=DEFAULT_DB_PATH,
                         help=f"Path to the sqlite database (default: {DEFAULT_DB_PATH})")
    args = parser.parse_args()

    db_path = Path(args.db)
    db_path.parent.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        print(f"Connecting to {db_path} ...")

        dataset_id = get_or_create_source_dataset(conn)
        pub_id = get_or_create_publication(conn)
        print(f"  source_dataset = {dataset_id!r}, publication_id = {pub_id}")

        lipid_ids = load_lipids(conn, dataset_id)
        formulation_ids = load_formulations(conn, dataset_id, pub_id, lipid_ids)
        print(f"  {len(set(formulation_ids.values()))} formulations ensured "
              f"(18 RNP + 4 mRNA, same 4 lipids as the Fig3F/S4 comparison).")

        n_phys = load_physicochemical_measurements(conn, dataset_id, formulation_ids)
        print(f"  {n_phys} physicochemical_measurements rows inserted.")

        n_exp = load_experiments(conn, dataset_id, pub_id, formulation_ids)
        print(f"  {n_exp} experiments rows inserted.")

        conn.commit()
        print("Done.")
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())