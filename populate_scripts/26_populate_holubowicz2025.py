#!/usr/bin/env python3
"""
upload_holubowicz2025.py

Populates a local SQLite database (schema: unified LNP database, as pasted
by the user) with data extracted from:

    Hołubowicz, R., Du, S.W., Felgner, J. et al.
    "Safer and efficient base editing and prime editing via
    ribonucleoproteins delivered through optimized lipid-nanoparticle
    formulations."
    Nat Biomed Eng 9, 57-78 (2025). https://doi.org/10.1038/s41551-024-01296-2

and:

    ENA/SRA run metadata table for BioProject PRJNA1124167
    (tab-separated file, e.g. /home/em3g20/lnp/PRJNA1124167_ena.tsv)

USAGE
-----
    python 26_populate_holubowicz2025.py --db /home/em3g20/lnp/lnp.db \
        --ena-tsv /home/em3g20/lnp/PRJNA1124167_ena.tsv

    # Skip the ENA loader:
    python upload_holubowicz2025.py --db /home/em3g20/lnp/lnp.db --no-ena

NOTES / PROVENANCE
-------------------
This script only inserts data that is explicitly stated in the paper's
main text, figure legends, extended data legends, or Methods section.
Every record includes a `notes` / provenance string pointing to the
figure or section it came from, so you can audit it against the PDF.

Two categories of numbers appear in the paper and are handled differently:

  1. DIRECTLY STATED figures (e.g. molar ratios in Methods, particle
     sizes/PdI quoted in figure legends) -> inserted as-is.
  2. VALUES DERIVED BY THE PAPER'S AUTHORS FROM RAW DATA NOT INCLUDED HERE
     (e.g. every individual replicate underlying a bar plot, full DLS
     traces, flow-cytometry percentages per animal) -> NOT inserted,
     because I was not given the Source Data files. If you upload those,
     I can extend this script (see the `# EXTEND-HERE` markers below and
     the `load_source_data_placeholder()` function).

This script is idempotent: it uses INSERT OR IGNORE / lookups keyed on
natural keys (canonical_smiles for lipids, doi for publications, an
explicit formulation_id scheme for formulations) so re-running it will
not create duplicates.

Two lipids (CL4H6, DMG-PEG2000) don't have a confidently-known/single
SMILES structure derivable from the paper text alone. Since the schema's
`lipids.smiles` column is NOT NULL, these are inserted with an explicit
'PLACEHOLDER::...' string rather than a fabricated structure -- look for
the `[warn]` lines this script prints, and see the `notes` column on
those two lipid rows for what to replace them with.
"""

import argparse
import csv
import sqlite3
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# 1. Publication record
# ---------------------------------------------------------------------------

PUBLICATION = {
    "doi": "10.1038/s41551-024-01296-2",
    "pmid": None,  # not given in the PDF text provided
    "title": (
        "Safer and efficient base editing and prime editing via "
        "ribonucleoproteins delivered through optimized lipid-nanoparticle "
        "formulations"
    ),
    "journal": "Nature Biomedical Engineering",
    "year": 2025,
    "authors": (
        "Holubowicz R, Du SW, Felgner J, Smidak R, Choi EH, Palczewska G, "
        "Menezes CR, Dong Z, Gao F, Medani O, Yan AL, Holubowicz MW, Chen PZ, "
        "Bassetto M, Risaliti E, Salom D, Workman JN, Kiser PD, Foik AT, "
        "Lyon DC, Newby GA, Liu DR, Felgner PL, Palczewski K"
    ),
    "url": "https://doi.org/10.1038/s41551-024-01296-2",
}

# ---------------------------------------------------------------------------
# 2. Lipids
#
# The paper names three ionizable lipids by full IUPAC-ish name and pKa
# (Results, "Optimized lipid nanoparticles..." section) but does NOT give
# SMILES strings anywhere in the text provided to this script. SMILES below
# are filled in from the well-established public structures of these
# widely-used ionizable lipids (SM-102, CL4H6/Lipid H, DODMA), since the
# schema requires `smiles` as NOT NULL and de-duplicates on canonical_smiles.
# If you have authoritative SMILES from another source in your pipeline
# (e.g. LNPDB), prefer those instead -- swap them in below.
#
# Helper/structural lipids (DSPC, cholesterol, DMG-PEG2000, SOPS) are
# standard commercial lipids; SMILES are the well-known canonical structures.
# ---------------------------------------------------------------------------

LIPIDS = [
    {
        "key": "SM102",
        "smiles": "CCCCCCCCCCC(CCCCCCCC)OC(=O)CCCCCCCN(CCO)CCCCCCC(=O)OCCCCCCCCCCC",
        "lipid_class": "ionizable",
        "common_name": "SM-102",
        "lipid_code": "SM102",
        "molecular_weight": 710.2,
        "notes": (
            "pKa = 6.68 (ref. 54 in paper). Full name: 8-[(2-hydroxyethyl)"
            "[6-oxo-6-(undecyloxy)hexyl]amino]-octanoic acid, 1-octylnonyl "
            "ester. SMILES not given in paper text; filled from public "
            "reference structure -- verify against your preferred source."
        ),
    },
    {
        "key": "CL4H6",
        "smiles": "PLACEHOLDER::CL4H6::NOT_VERIFIED",
        "lipid_class": "ionizable",
        "common_name": "CL4H6",
        "lipid_code": "CL4H6",
        "molecular_weight": None,
        "notes": (
            "pKa = 6.25 (ref. 55 in paper). Full name: 9-octadecenoic acid, "
            "1,1'-[7-[4-(dipropylamino)butyl]-7-hydroxy-1,13-tridecanediyl] "
            "ester. SMILES NOT confidently derivable from the paper text "
            "alone, so `smiles` is a PLACEHOLDER string (schema requires "
            "NOT NULL). Replace with the real SMILES via ref. 55 "
            "(Sato et al., J. Control. Release 2019) or LNPDB before using "
            "this row for any structure-based work (e.g. RDKit, docking, "
            "descriptor generation)."
        ),
    },
    {
        "key": "DODMA",
        "smiles": "CCCCCCCCCCCCCCCCCCOC(CN(C)C)COCCCCCCCCCCCCCCCCCC",
        "lipid_class": "ionizable",
        "common_name": "DODMA",
        "lipid_code": "DODMA",
        "molecular_weight": 466.8,
        "notes": (
            "pKa = 6.59 (ref. 56). Full name: 1,2-dioleyloxy-3-"
            "dimethylaminopropane. SMILES filled from public reference "
            "structure -- verify against your preferred source."
        ),
    },
    {
        "key": "DSPC",
        "smiles": "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC",
        "lipid_class": "helper",
        "common_name": "DSPC",
        "lipid_code": "DSPC",
        "molecular_weight": 790.15,
        "notes": "1,2-distearoyl-sn-glycero-3-phosphocholine. Standard helper lipid.",
    },
    {
        "key": "CHOL",
        "smiles": "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C",
        "lipid_class": "sterol",
        "common_name": "Cholesterol",
        "lipid_code": "CHOL",
        "molecular_weight": 386.65,
        "notes": "Standard sterol component.",
    },
    {
        "key": "DMG-PEG2000",
        "smiles": "PLACEHOLDER::DMG-PEG2000::POLYMER_NOT_SINGLE_STRUCTURE",
        "lipid_class": "peg",
        "common_name": "DMG-PEG 2000",
        "lipid_code": "DMG-PEG2000",
        "molecular_weight": None,
        "notes": (
            "1,2-dimyristoyl-rac-glycero-3-methoxypolyethylene glycol-2000. "
            "PEG-lipid; not meaningfully representable as a single fixed "
            "SMILES structure due to the PEG polymer length distribution, "
            "so `smiles` is a PLACEHOLDER string (schema requires NOT "
            "NULL). Substitute a fixed-length PEG SMILES approximation "
            "(e.g. n=45 repeat units for 'PEG2000') if your downstream "
            "tooling (RDKit descriptors, etc.) needs a concrete structure."
        ),
    },
    {
        "key": "SOPS",
        "smiles": "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC(C(=O)[O-])[NH3+])OC(=O)CCCCCCC/C=C\\CCCCCCCC",
        "lipid_class": "helper",
        "common_name": "SOPS (18:0-18:1 PS)",
        "lipid_code": "SOPS",
        "molecular_weight": 762.0,
        "notes": (
            "1-stearoyl-2-oleoyl-sn-glycero-3-phospho-L-serine. Used in "
            "place of 2.5 mol% of the DSPC in some formulations to reduce "
            "DODMA LNP toxicity (Extended Data Fig. 3c)."
        ),
    },
]

# ---------------------------------------------------------------------------
# 3. Formulations
#
# From Methods, "Encapsulation of ABE and PE LNPs":
#   Base molar ratio: ionizable:DSPC:cholesterol:DMG-PEG2000 = 50:10:38.5:1.5
#   DMG-PEG 2000 varied 1.5-10 mol%, with cholesterol adjusted to compensate.
#   SOPS substituted for 2.5 mol% of DSPC in some formulations (7.5% DSPC + 2.5% SOPS).
#   Total lipid:guide RNA weight ratio = 40:1 (~7.75:1 total lipid:protein).
#   Lipid:RNA ratio also tested at 20:1, 30:1, 40:1, 50:1, 60:1 (Ext. Data Fig. 3e,f).
#   Mixing: microfluidic (Precision NanoSystems Ignite), ethanol:aqueous = 1:3 vol.
#   Dialysis buffer (TAS): 20 mM Tris, 4.3 mM Na acetate pH 7.4, 10% (w/v) sucrose.
#   RNP pre-formed in 50 mM Tris-acetate pH 6.0, 10% (w/v) sucrose, 10 mM NaCl
#   immediately before encapsulation.
#
# formulation_id scheme used here: "HDF2025_<CARGO>_<IONIZABLE>_<PEGpct>PEG[_<variant>]"
# ---------------------------------------------------------------------------

BASE_METHOD = {
    "mixing_method": "microfluidic (Precision NanoSystems Ignite; 1:3 ethanol:aqueous)",
    "aqueous_buffer": "50 mM Tris-acetate pH 6.0, 10% (w/v) sucrose, 10 mM NaCl (pre-formed RNP)",
    "dialysis_buffer": "20 mM Tris, 4.3 mM Na acetate pH 7.4, 10% (w/v) sucrose (TAS buffer)",
}

FORMULATIONS = [
    # --- ABE RNP LNPs, screening panel, 1.5% DMG-PEG2000 (Fig. 4a,b; base ratio) ---
    {
        "formulation_id": "HDF2025_ABE_SM102_1.5PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,  # total lipid:guide RNA
        "notes": (
            "ABE8e RNP LNP, initial screening formulation. Fig. 4a-h; "
            "DLS: d=228 nm, PdI=0.072 (Fig. 4b)."
        ),
    },
    {
        "formulation_id": "HDF2025_ABE_CL4H6_1.5PEG",
        "ionizable_key": "CL4H6",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": "ABE8e RNP LNP. Fig. 4a-h; DLS: d=235 nm, PdI=0.132 (Fig. 4b).",
    },
    {
        "formulation_id": "HDF2025_ABE_DODMA_1.5PEG",
        "ionizable_key": "DODMA",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "ABE8e RNP LNP. Fig. 4a-h, 4i,j; DLS: d=249 nm, PdI=0.079 "
            "(Fig. 4b). High toxicity observed; see DODMA-PS variant."
        ),
    },
    {
        "formulation_id": "HDF2025_ABE_DODMA-PS_1.5PEG",
        "ionizable_key": "DODMA",
        "helper_key": "DSPC",  # partially replaced by SOPS -- see notes
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "fifth_component_key": "SOPS",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 7.5,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "fifth_component_mol_pct": 2.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "DODMA LNP with 2.5 mol% DSPC replaced by SOPS to reduce "
            "toxicity (Extended Data Fig. 3c). Used in Figs. 4i,j / 5b/j "
            "toxicity-mitigated DODMA condition."
        ),
    },
    # --- ABE RNP LNP, DMG-PEG2000 titration series, SM102 only (Fig. 4i,j) ---
    {
        "formulation_id": "HDF2025_ABE_SM102_0PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": None,
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 40.0,
        "peg_mol_pct": 0.0,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "No DMG-PEG2000 control. Largest particle size, inactive in "
            "vitro (Fig. 4i,j)."
        ),
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_2.5PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 37.5,
        "peg_mol_pct": 2.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "Optimized ABE RNP LNP formulation used for cryoEM (Fig. 4k), "
            "mass-spec quantification (Fig. 4l-n), NGS editing analysis "
            "(Fig. 4o,p) and in vivo rescue (Fig. 4q; ERG b-wave up to "
            "368 uV). Achieved ~100% conversion at 5 nM ABE RNP in vitro."
        ),
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_5PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 35.0,
        "peg_mol_pct": 5.0,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": "DMG-PEG2000 titration point (Fig. 4i,j).",
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_10PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 30.0,
        "peg_mol_pct": 10.0,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": "DMG-PEG2000 titration point (Fig. 4i,j).",
    },
    # --- PE2 RNP LNPs (Fig. 5) ---
    {
        "formulation_id": "HDF2025_PE_SM102_1.5PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "PE2 RNP LNP, initial (unoptimized). DLS d=270 nm, PdI=0.068 "
            "(Fig. 5b). Some unencapsulated PE2 detected."
        ),
    },
    {
        "formulation_id": "HDF2025_PE_CL4H6_1.5PEG",
        "ionizable_key": "CL4H6",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": "PE2 RNP LNP. DLS d=298 nm, PdI=0.024 (Fig. 5b).",
    },
    {
        "formulation_id": "HDF2025_PE_DODMA_1.5PEG",
        "ionizable_key": "DODMA",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 38.5,
        "peg_mol_pct": 1.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": "PE2 RNP LNP. DLS d=176 nm, PdI=0.096 (Fig. 5b).",
    },
    {
        "formulation_id": "HDF2025_PE_SM102_2.5PEG",
        "ionizable_key": "SM102",
        "helper_key": "DSPC",
        "peg_key": "DMG-PEG2000",
        "sterol_key": "CHOL",
        "ionizable_mol_pct": 50.0,
        "helper_mol_pct": 10.0,
        "sterol_mol_pct": 37.5,
        "peg_mol_pct": 2.5,
        "cationic_lipid_to_cargo_wt_ratio": 40.0,
        "notes": (
            "Optimized PE2 RNP LNP. DLS d=194 nm, PdI=0.040 (Fig. 5b). "
            "No unencapsulated PE2 detected. Used for cryoEM (Fig. 5e), "
            "mass spec (Fig. 5f), rescue assay (Fig. 5g), NGS (Fig. 5h,i) "
            "and in vivo ERG (Fig. 5j; b-wave amplitudes >300 uV)."
        ),
    },
]

# Lipid:RNA weight-ratio titration series (Extended Data Fig. 3e,f) --
# reported only as ratios tested, not paired with full mol% composition
# distinct from the base 1.5%/2.5% PEG formulations above, so represented
# as separate formulation rows referencing the same SM102/1.5% PEG lipid mix.
WEIGHT_RATIO_SERIES = [20.0, 30.0, 40.0, 50.0, 60.0]
for wr in WEIGHT_RATIO_SERIES:
    is_25peg = wr in (40.0, 50.0, 60.0) and wr != 40.0  # "40:1$, 50:1$, 60:1$" marked with 2.5% PEG in Ext. Fig 3e legend
    FORMULATIONS.append(
        {
            "formulation_id": f"HDF2025_ABE_SM102_wtratio_{int(wr)}to1"
            + ("_2.5PEG" if is_25peg else ""),
            "ionizable_key": "SM102",
            "helper_key": "DSPC",
            "peg_key": "DMG-PEG2000",
            "sterol_key": "CHOL",
            "ionizable_mol_pct": 50.0,
            "helper_mol_pct": 10.0,
            "sterol_mol_pct": 37.5 if is_25peg else 38.5,
            "peg_mol_pct": 2.5 if is_25peg else 1.5,
            "cationic_lipid_to_cargo_wt_ratio": wr,
            "notes": (
                f"Lipid:sgRNA weight-ratio titration point ({int(wr)}:1), "
                "Extended Data Fig. 3e,f. '$' -annotated points in the "
                "legend (40:1, 50:1, 60:1) use 2.5% DMG-PEG2000; "
                "un-annotated points use 1.5%."
            ),
        }
    )

# ---------------------------------------------------------------------------
# 4. Physicochemical measurements (DLS size/PdI directly quoted in legends)
# ---------------------------------------------------------------------------

PHYSICOCHEM = [
    {"formulation_id": "HDF2025_ABE_SM102_1.5PEG", "size_nm": 228, "pdi": 0.072, "batch_or_replicate_label": "Fig. 4b, n=3 averaged"},
    {"formulation_id": "HDF2025_ABE_CL4H6_1.5PEG", "size_nm": 235, "pdi": 0.132, "batch_or_replicate_label": "Fig. 4b, n=3 averaged"},
    {"formulation_id": "HDF2025_ABE_DODMA_1.5PEG", "size_nm": 249, "pdi": 0.079, "batch_or_replicate_label": "Fig. 4b, n=3 averaged"},
    {"formulation_id": "HDF2025_ABE_SM102_2.5PEG", "size_nm": 100, "pdi": None, "batch_or_replicate_label": "Fig. 4k, cryoEM approximate diameter"},
    {"formulation_id": "HDF2025_PE_SM102_1.5PEG", "size_nm": 270, "pdi": 0.068, "batch_or_replicate_label": "Fig. 5b, n=3 averaged"},
    {"formulation_id": "HDF2025_PE_CL4H6_1.5PEG", "size_nm": 298, "pdi": 0.024, "batch_or_replicate_label": "Fig. 5b, n=3 averaged"},
    {"formulation_id": "HDF2025_PE_DODMA_1.5PEG", "size_nm": 176, "pdi": 0.096, "batch_or_replicate_label": "Fig. 5b, n=3 averaged"},
    {"formulation_id": "HDF2025_PE_SM102_2.5PEG", "size_nm": 194, "pdi": 0.040, "batch_or_replicate_label": "Fig. 5b, n=3 averaged"},
]

# ---------------------------------------------------------------------------
# 5. Key in vivo / in vitro experiment outcomes explicitly stated in text
#    (a representative, non-exhaustive set -- see docstring re: Source Data)
# ---------------------------------------------------------------------------

EXPERIMENTS = [
    {
        "formulation_id": "HDF2025_ABE_SM102_2.5PEG",
        "cargo_type": "RNP (protein + sgRNA)",
        "target_gene": "Rpe65 (rd12 allele, c.130C>T / p.R44X)",
        "model_type": "rd12 mouse (B6(A)-Rpe65 rd12/J)",
        "delivery_target": "retinal pigment epithelium (subretinal injection)",
        "route_of_administration": "subretinal injection",
        "dose": 560.0,
        "dose_unit": "ng RNP per eye",
        "value_name": "ERG b-wave amplitude (max, SM102 2.5% PEG)",
        "value": 368.0,
        "unnormalized_value": None,
        "notes": "Fig. 4q; approaching WT response levels.",
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_1.5PEG",
        "cargo_type": "RNP (protein + sgRNA)",
        "target_gene": "Rpe65 (rd12 allele)",
        "model_type": "rd12 mouse",
        "delivery_target": "retinal pigment epithelium (subretinal injection)",
        "route_of_administration": "subretinal injection",
        "dose": 515.0,
        "dose_unit": "ng RNP per eye",
        "value_name": "ERG b-wave amplitude (SM102 1.5% PEG)",
        "value": 265.0,
        "unnormalized_value": None,
        "notes": "Fig. 4h/q comparison point.",
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_2.5PEG",
        "cargo_type": "RNP (protein + sgRNA)",
        "target_gene": "Rpe65 (rd12 allele)",
        "model_type": "rd12 reporter cell line (NIH/3T3, mCherry-rd12-eGFP)",
        "delivery_target": "in vitro cell culture",
        "route_of_administration": "in vitro transfection",
        "dose": 5.0,
        "dose_unit": "nM ABE RNP",
        "value_name": "conversion (~100%)",
        "value": 100.0,
        "unnormalized_value": None,
        "notes": (
            "Nearly complete conversion at 5 nM (1.1 ug/mL) with 2.5% "
            "DMG-PEG2000, a 4-fold lower concentration than required for "
            "1.5% DMG-PEG2000 (Fig. 4j)."
        ),
    },
    {
        "formulation_id": "HDF2025_PE_SM102_2.5PEG",
        "cargo_type": "RNP (protein + epegRNA)",
        "target_gene": "Rpe65 (rd12 allele)",
        "model_type": "rd12 mouse",
        "delivery_target": "retinal pigment epithelium (subretinal injection)",
        "route_of_administration": "subretinal injection",
        "dose": 655.0,
        "dose_unit": "ng RNP per eye",
        "value_name": "ERG b-wave amplitude (exceeding)",
        "value": 300.0,
        "unnormalized_value": None,
        "notes": "Fig. 5j; magnitude comparable to ABE RNP LNP rescue.",
    },
    {
        "formulation_id": "HDF2025_ABE_SM102_2.5PEG",
        "cargo_type": "RNP (protein + sgRNA)",
        "target_gene": "Rpe65 genomic DNA (rd12 mouse, in vivo)",
        "model_type": "rd12 mouse",
        "delivery_target": "retinal pigment epithelium",
        "route_of_administration": "subretinal injection",
        "dose": None,
        "dose_unit": None,
        "value_name": "on-target genomic editing (max reported in vivo, ABE)",
        "value": 0.30,
        "unnormalized_value": None,
        "notes": (
            "Average 0.30% precise correction of genomic DNA by ABE, 1.25% "
            "of transcripts (Fig. 6b,c). Off-target editing not detected."
        ),
    },
]

# ---------------------------------------------------------------------------
# EXTEND-HERE: if you upload the paper's Source Data spreadsheets, add
# additional rows to PHYSICOCHEM / EXPERIMENTS here (or write a second
# loader function) rather than editing the insert logic below.
# ---------------------------------------------------------------------------


def load_source_data_placeholder():
    """
    Placeholder for extending this script with per-replicate figure Source
    Data once uploaded. Not called by default.
    """
    raise NotImplementedError(
        "Upload the paper's Source Data files and extend this function "
        "(or add rows directly to PHYSICOCHEM / EXPERIMENTS above)."
    )


# ---------------------------------------------------------------------------
# Insert logic
# ---------------------------------------------------------------------------

def get_or_create_publication(conn, pub):
    cur = conn.execute(
        "SELECT publication_id FROM publications WHERE doi = ?", (pub["doi"],)
    )
    row = cur.fetchone()
    if row:
        return row[0]
    cur = conn.execute(
        """INSERT INTO publications (doi, pmid, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (pub["doi"], pub["pmid"], pub["title"], pub["journal"], pub["year"],
         pub["authors"], pub["url"]),
    )
    return cur.lastrowid


def get_or_create_lipid(conn, lipid, source_dataset_id):
    """
    De-duplicates on canonical_smiles. Real structures use their actual
    SMILES; lipids without a confidently-known structure (CL4H6,
    DMG-PEG2000) use an explicit 'PLACEHOLDER::...' string (set directly
    in the LIPIDS table above) so the schema's NOT NULL / UNIQUE
    constraints on smiles/canonical_smiles are satisfied without silently
    implying a verified structure.
    """
    canonical = lipid["smiles"]

    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (canonical,)
    )
    row = cur.fetchone()
    if row:
        return row[0]

    cur = conn.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, lipid_class, common_name, lipid_code,
            molecular_weight, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            lipid["smiles"],
            canonical,
            lipid["lipid_class"],
            lipid["common_name"],
            lipid["lipid_code"],
            lipid["molecular_weight"],
            source_dataset_id,
        ),
    )
    return cur.lastrowid


def upsert_formulation(conn, form, lipid_ids, source_dataset_id, publication_id):
    fid = form["formulation_id"]
    cur = conn.execute(
        "SELECT formulation_id FROM formulations WHERE formulation_id = ?", (fid,)
    )
    if cur.fetchone():
        print(f"  [skip] formulation {fid} already exists")
        return fid

    conn.execute(
        """INSERT INTO formulations (
               formulation_id, source_dataset, publication_id,
               ionizable_lipid_id, helper_lipid_id, peg_lipid_id,
               sterol_lipid_id, fifth_component_lipid_id,
               ionizable_mol_pct, helper_mol_pct, sterol_mol_pct,
               peg_mol_pct, fifth_component_mol_pct,
               cationic_lipid_to_cargo_wt_ratio,
               mixing_method, aqueous_buffer, dialysis_buffer, notes
           ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            fid,
            source_dataset_id,
            publication_id,
            lipid_ids.get(form.get("ionizable_key")),
            lipid_ids.get(form.get("helper_key")),
            lipid_ids.get(form.get("peg_key")),
            lipid_ids.get(form.get("sterol_key")),
            lipid_ids.get(form.get("fifth_component_key")),
            form.get("ionizable_mol_pct"),
            form.get("helper_mol_pct"),
            form.get("sterol_mol_pct"),
            form.get("peg_mol_pct"),
            form.get("fifth_component_mol_pct"),
            form.get("cationic_lipid_to_cargo_wt_ratio"),
            BASE_METHOD["mixing_method"],
            BASE_METHOD["aqueous_buffer"],
            BASE_METHOD["dialysis_buffer"],
            form.get("notes"),
        ),
    )
    return fid


def insert_physicochem(conn, rec, source_dataset_id):
    """
    physicochemical_measurements has no natural unique key in the schema
    (measurement_id is an autoincrement surrogate), so plain re-running
    would duplicate rows. We de-duplicate here on
    (formulation_id, batch_or_replicate_label) since every record in this
    script's PHYSICOCHEM list carries a distinct, descriptive label
    (e.g. 'Fig. 4b, n=3 averaged') that uniquely identifies it.
    """
    cur = conn.execute(
        """SELECT 1 FROM physicochemical_measurements
           WHERE formulation_id = ? AND batch_or_replicate_label = ?""",
        (rec["formulation_id"], rec.get("batch_or_replicate_label")),
    )
    if cur.fetchone():
        print(f"  [skip] physicochem record for {rec['formulation_id']} "
              f"({rec.get('batch_or_replicate_label')}) already exists")
        return

    conn.execute(
        """INSERT INTO physicochemical_measurements
               (formulation_id, source_dataset, size_nm, pdi,
                batch_or_replicate_label)
           VALUES (?, ?, ?, ?, ?)""",
        (
            rec["formulation_id"],
            source_dataset_id,
            rec.get("size_nm"),
            rec.get("pdi"),
            rec.get("batch_or_replicate_label"),
        ),
    )


def insert_experiment(conn, rec, source_dataset_id, publication_id):
    """
    experiments likewise has no natural unique key (experiment_id is a
    surrogate). De-duplicate on (formulation_id, value_name), since each
    row in this script's EXPERIMENTS list has a distinct, descriptive
    value_name (e.g. 'ERG b-wave amplitude (max, SM102 2.5% PEG)').
    """
    cur = conn.execute(
        """SELECT 1 FROM experiments
           WHERE formulation_id = ? AND value_name = ?""",
        (rec["formulation_id"], rec.get("value_name")),
    )
    if cur.fetchone():
        print(f"  [skip] experiment record for {rec['formulation_id']} "
              f"({rec.get('value_name')}) already exists")
        return

    conn.execute(
        """INSERT INTO experiments (
               formulation_id, source_dataset, publication_id,
               cargo_type, target_gene, model_type, delivery_target,
               route_of_administration, dose, dose_unit, value_name, value,
               unnormalized_value, notes
           ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            rec["formulation_id"],
            source_dataset_id,
            publication_id,
            rec.get("cargo_type"),
            rec.get("target_gene"),
            rec.get("model_type"),
            rec.get("delivery_target"),
            rec.get("route_of_administration"),
            rec.get("dose"),
            rec.get("dose_unit"),
            rec.get("value_name"),
            rec.get("value"),
            rec.get("unnormalized_value"),
            rec.get("notes"),
        ),
    )


def ensure_source_dataset(conn, dataset_id, name, local_path, file_format, description, n_records=None):
    cur = conn.execute(
        "SELECT dataset_id FROM source_datasets WHERE dataset_id = ?", (dataset_id,)
    )
    if cur.fetchone():
        return dataset_id
    conn.execute(
        """INSERT INTO source_datasets
               (dataset_id, dataset_name, source_url, local_path, file_format,
                description, n_records)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (dataset_id, name, PUBLICATION["url"], local_path, file_format, description, n_records),
    )
    return dataset_id


def load_paper_data(conn, pdf_path_hint):
    print("Loading Holubowicz et al. 2025 (Nat Biomed Eng) formulation data...")

    dataset_id = ensure_source_dataset(
        conn,
        dataset_id="holubowicz2025_nbe",
        name="Holubowicz et al. 2025, Nat Biomed Eng - ABE/PE RNP LNP formulations",
        local_path=pdf_path_hint,
        file_format="pdf-derived",
        description=(
            "LNP formulation, physicochemical, and editing-efficacy data "
            "manually extracted from the article text, Methods, figure "
            "legends and extended data legends. See notes fields on "
            "individual records for exact provenance (figure/section)."
        ),
        n_records=len(FORMULATIONS),
    )

    pub_id = get_or_create_publication(conn, PUBLICATION)

    lipid_ids = {}
    for lipid in LIPIDS:
        lid = get_or_create_lipid(conn, lipid, dataset_id)
        lipid_ids[lipid["key"]] = lid
        if lipid["smiles"].startswith("PLACEHOLDER::"):
            print(f"  [warn] lipid '{lipid['key']}' inserted with a PLACEHOLDER "
                  f"smiles value -- not a verified structure. See notes column "
                  f"in the lipids table before using it for any structure-"
                  f"based analysis.")

    for form in FORMULATIONS:
        upsert_formulation(conn, form, lipid_ids, dataset_id, pub_id)

    for rec in PHYSICOCHEM:
        insert_physicochem(conn, rec, dataset_id)

    for rec in EXPERIMENTS:
        insert_experiment(conn, rec, dataset_id, pub_id)

    conn.commit()
    print(
        f"  -> {len(LIPIDS)} lipids, {len(FORMULATIONS)} formulations, "
        f"{len(PHYSICOCHEM)} physicochem records, {len(EXPERIMENTS)} "
        f"experiment records committed."
    )


# ---------------------------------------------------------------------------
# ENA / SRA run metadata loader (PRJNA1124167)
# ---------------------------------------------------------------------------

def ensure_ena_table(conn):
    """
    The pasted schema has no dedicated table for raw SRA/ENA run metadata.
    Rather than overload `source_datasets` (which is meant for *files*, one
    row per dataset) or silently invent columns on an existing table, this
    creates a small additional table to hold the run-level metadata, linked
    to the publication via publication_id, and to source_datasets via
    dataset_id. This is additive and does not alter any existing table.
    """
    conn.execute(
        """CREATE TABLE IF NOT EXISTS sra_runs (
               run_accession           TEXT PRIMARY KEY,
               experiment_accession       TEXT,
               sample_title                   TEXT,
               library_name                       TEXT,
               fastq_ftp                              TEXT,
               fastq_md5                                  TEXT,
               read_count                                     INTEGER,
               base_count                                         INTEGER,
               publication_id                                        INTEGER REFERENCES publications(publication_id),
               source_dataset                                            TEXT REFERENCES source_datasets(dataset_id)
           )"""
    )
    conn.execute(
        "CREATE INDEX IF NOT EXISTS idx_sra_runs_experiment ON sra_runs(experiment_accession)"
    )


def load_ena_tsv(conn, tsv_path):
    tsv_path = Path(tsv_path)
    if not tsv_path.exists():
        print(f"  [error] ENA TSV not found at {tsv_path} -- skipping.")
        return

    print(f"Loading ENA/SRA run metadata from {tsv_path} ...")
    ensure_ena_table(conn)

    dataset_id = ensure_source_dataset(
        conn,
        dataset_id="prjna1124167_ena",
        name="PRJNA1124167 ENA run metadata (Holubowicz et al. 2025)",
        local_path=str(tsv_path),
        file_format="tsv",
        description=(
            "Raw high-throughput sequencing run metadata (NGS editing-"
            "outcome reads) associated with the paper, deposited under "
            "BioProject PRJNA1124167."
        ),
    )
    pub_id = get_or_create_publication(conn, PUBLICATION)

    n_inserted = 0
    n_skipped = 0
    with open(tsv_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            run_acc = row.get("run_accession")
            if not run_acc:
                continue
            cur = conn.execute(
                "SELECT 1 FROM sra_runs WHERE run_accession = ?", (run_acc,)
            )
            if cur.fetchone():
                n_skipped += 1
                continue

            def to_int(v):
                try:
                    return int(v)
                except (TypeError, ValueError):
                    return None

            conn.execute(
                """INSERT INTO sra_runs (
                       run_accession, experiment_accession, sample_title,
                       library_name, fastq_ftp, fastq_md5, read_count,
                       base_count, publication_id, source_dataset
                   ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    run_acc,
                    row.get("experiment_accession"),
                    row.get("sample_title"),
                    row.get("library_name"),
                    row.get("fastq_ftp"),
                    row.get("fastq_md5"),
                    to_int(row.get("read_count")),
                    to_int(row.get("base_count")),
                    pub_id,
                    dataset_id,
                ),
            )
            n_inserted += 1

    conn.commit()
    print(f"  -> {n_inserted} SRA run records inserted, {n_skipped} already present (skipped).")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--db", required=True,
        help="Path to the SQLite database to write to (e.g. /home/em3g20/lnp/lnp.db)",
    )
    parser.add_argument(
        "--ena-tsv", default=None,
        help="Path to the ENA/SRA run metadata TSV for PRJNA1124167 "
             "(e.g. /home/em3g20/lnp/PRJNA1124167_ena.tsv)",
    )
    parser.add_argument(
        "--no-ena", action="store_true",
        help="Skip loading the ENA TSV even if --ena-tsv is given.",
    )
    parser.add_argument(
        "--pdf-path-hint", default="s41551-024-01296-2.pdf",
        help="Local path to the source PDF, recorded in source_datasets.local_path "
             "for provenance only (not read by this script).",
    )
    args = parser.parse_args()

    db_path = Path(args.db)
    if not db_path.exists():
        print(
            f"[error] {db_path} does not exist. This script expects the "
            f"database (with the unified LNP schema already created) to "
            f"already exist at this path. Create it first (e.g. run your "
            f"schema .sql file with `sqlite3 {db_path} < schema.sql`), "
            f"then re-run this script.",
            file=sys.stderr,
        )
        sys.exit(1)

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        load_paper_data(conn, args.pdf_path_hint)

        if args.ena_tsv and not args.no_ena:
            load_ena_tsv(conn, args.ena_tsv)
        elif not args.no_ena:
            print(
                "No --ena-tsv path given; skipping ENA load. "
                "Pass --ena-tsv /path/to/PRJNA1124167_ena.tsv to include it."
            )
    finally:
        conn.close()

    print("Done.")


if __name__ == "__main__":
    main()