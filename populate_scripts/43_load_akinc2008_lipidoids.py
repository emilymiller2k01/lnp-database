#!/usr/bin/env python3
"""
load_akinc2008_lipidoids.py

Loader for Akinc et al. 2008 (Nature Biotechnology 26:561-569),
"A combinatorial library of lipid-like materials for delivery of RNAi
therapeutics." DOI 10.1038/nbt1402.

SCOPE (precise/printed data only -- no chart-estimated values):
  - The lead lipidoid, 98N12-5(1), fully characterized in the
    supplementary PDF (drawn structure, IR/NMR, confirmed ESI-MS
    formula) -- SMILES derived below, not read off a chart.
  - The single 3-component formulation (98N12-5(1) : mPEG2000-Ceramide
    C16 : cholesterol = 42:10:48 molar ratio) and its particle
    characterization -- both stated as exact numbers in Methods text.
  - Every in vivo/ex vivo efficacy number that is printed as prose or
    a table (mouse/rat Factor VII dose-response, CD45 macrophage
    knockdown, RSV lung titers, primate ApoB/LDL-C summary maxima).
  - The full tolerability tables: main-text Table 1 (rat, 5 dose
    groups), Supplementary Table 2 (rat, single-dose), main-text
    Table 2 + Supplementary Table 3a/b/c (primate clinical chemistry,
    coagulation, hematology) -- Table 2's ALT/AST values are the same
    underlying data as Supplementary Table 3a's ALT/AST columns, so
    only Supplementary Table 3a is loaded to avoid duplicating rows.

DELIBERATELY EXCLUDED (chart-only, or a mixture/unpurified material):
  - Fig. 2 in vitro screening (heatmap + bar charts across ~600
    lipidoids) -- no printed per-compound values.
  - Fig. 3a: the initial mouse screen's "98N12" is described in the
    text as the UNRESOLVED reaction product (before purification into
    98N12-4/5(1)/5(2)/6 -- see Supplementary Fig. 2), i.e. not the
    same material as the pure 98N12-5(1) this script loads. Its other
    ~14 lipidoids are chart-only regardless.
  - Supplementary Fig. 2 (tail-number comparison): qualitative only
    ("98N12-5 (5-tail) was found to be optimal") -- no printed number
    for 98N12-5(1) specifically.
  - Fig. 3b, 3f, 4b-d, 5a, 5d, Supplementary Fig. 1/3: dose-response
    and time-course detail beyond the summary maxima quoted in the
    main text is chart-only.
  - The 11 other "selected characterized lipidoids" in the
    supplementary PDF (1L10-1L18, 1N12-1N18): QC/synthesis-validation
    examples never carried into any efficacy figure -- loading them as
    bare `lipids` rows with no formulation/experiment links would just
    repeat the SwissLipids-style "large disconnected lipid dump"
    pattern, so they're left out.

INTERPRETATION NOTE: after the initial screen identifies "98N12" and
Supplementary Fig. 2 resolves it into 98N12-5(1) as "optimal for in
vivo delivery," every subsequent mention of "98N12-5" in the paper
(rat studies, primate studies, RSV, macrophage, anti-miR) is treated as
referring to that same purified 98N12-5(1) compound -- standard usage
once a paper has disambiguated its lead compound. All experiment rows
below are therefore linked to a single formulation_id.

Usage:
    python load_akinc2008_lipidoids.py --db /scratch/em3g20/lnp_data/lnp.db --dry-run
    python load_akinc2008_lipidoids.py --db /scratch/em3g20/lnp_data/lnp.db --commit
"""
import argparse
import sqlite3
import sys

DATASET_ID = "akinc2008_lipidoids"
DOI = "10.1038/nbt1402"
FORMULATION_ID = "Akinc2008_98N12-5_LP"

# ---------------------------------------------------------------------
# 98N12-5(1) SMILES derivation (documented for auditability):
#
# ESI-MS in the supplementary PDF: "calcd for C81H164N9O5, 1343.2855;
# found, 1343.2833" for [M+H]+. That calculated mass matches the ION
# formula C81H164N9O5 itself (not "neutral + H"), so the neutral free
# base is C81H163N9O5 (verified: monoisotopic mass of C81H164N9O5 as
# written = 1343.286, matching 1343.2855).
#
# N-dodecylacrylamide (N12), the tail monomer, is given elsewhere in
# the same supplement as C15H29NO (FAB [M+H]+ calcd for C15H30NO,
# 240.2327). Conjugate (aza-Michael) addition is a simple addition
# across the acrylamide double bond -- no atoms lost -- so:
#   core amine "98" = (neutral 98N12-5(1)) - 5 x (N12)
#                    = C81H163N9O5 - C75H145N5O5 = C6H18N4
# C6H18N4 with zero degrees of unsaturation is triethylenetetramine
# (TETA): H2N-CH2CH2-NH-CH2CH2-NH-CH2CH2-NH2 -- a very standard
# lipidoid-library amine monomer, and consistent with 98N12-4/5(1)/
# 5(2)/6 all being described as differently-substituted products of
# the same "98" amine (TETA has 6 total N-H sites: 2+1+1+2, matching
# a 6-tail maximum).
#
# The drawn structure for 98N12-5(1) shows one clearly unreacted
# secondary amine near the middle of the molecule, consistent with:
# both terminal NH2 groups fully bis-substituted (2 tails each, using
# 4 of 5 tails) + one internal secondary amine mono-substituted (the
# 5th tail) + the OTHER internal secondary amine left as a free N-H.
# Each tail = -CH2CH2-C(=O)-NH-C12H25 (Michael addition product of
# N12 onto a core N-H).
#
# The resulting SMILES below was verified computationally with RDKit
# to have the EXACT formula C81H163N9O5 (matching the paper's ESI-MS
# to the atom), and its average MW (1343.25) plus 4 HCl (145.84) =
# 1489.1, matching the paper's own stated salt-form stock MW
# ("98N12-5(1).4HCl MW 1489") almost exactly -- an independent check
# that supports this reconstruction. Even so, this was manually
# transcribed from a 2D structure drawing rather than copied from a
# machine-readable source: worth a visual spot-check against page 11
# of the supplementary PDF before treating it as ground truth.
# ---------------------------------------------------------------------
SMILES_98N12_5_1 = (
    "N(CCC(=O)NCCCCCCCCCCCC)(CCC(=O)NCCCCCCCCCCCC)"
    "CCN(CCC(=O)NCCCCCCCCCCCC)"
    "CCNCC"
    "N(CCC(=O)NCCCCCCCCCCCC)(CCC(=O)NCCCCCCCCCCCC)"
)
CANONICAL_SMILES_98N12_5_1 = (
    "CCCCCCCCCCCCNC(=O)CCN(CCNCCN(CCC(=O)NCCCCCCCCCCCC)CCN(CCC(=O)NCCCCCCCCCCCC)"
    "CCC(=O)NCCCCCCCCCCCC)CCC(=O)NCCCCCCCCCCCC"
)
INCHI_KEY_98N12_5_1 = "HXVVOLDXHIMZJZ-UHFFFAOYSA-N"
MW_98N12_5_1_FREEBASE = 1343.25  # RDKit-computed average MW of the free base

CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS source_datasets (
    dataset_id          TEXT PRIMARY KEY,
    dataset_name         TEXT NOT NULL,
    source_url            TEXT,
    local_path            TEXT NOT NULL,
    file_format           TEXT,
    description            TEXT,
    n_records              INTEGER,
    date_added             DATE DEFAULT CURRENT_DATE
);
CREATE TABLE IF NOT EXISTS lipids (
    lipid_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    smiles                TEXT NOT NULL,
    protonated_smiles      TEXT,
    canonical_smiles       TEXT,
    inchi_key               TEXT,
    lipid_class              TEXT,
    common_name               TEXT,
    lipid_code                 TEXT,
    head_group_smiles            TEXT,
    linker_smiles                  TEXT,
    tail1_smiles                     TEXT,
    tail2_smiles                       TEXT,
    tail3_smiles                         TEXT,
    tail4_smiles                           TEXT,
    molecular_weight                         REAL,
    logp                                       REAL,
    tpsa                                         REAL,
    source_dataset                                 TEXT REFERENCES source_datasets(dataset_id),
    UNIQUE (canonical_smiles)
);
CREATE TABLE IF NOT EXISTS publications (
    publication_id       INTEGER PRIMARY KEY AUTOINCREMENT,
    doi                    TEXT UNIQUE,
    pmid                    TEXT,
    title                     TEXT,
    journal                    TEXT,
    year                         INTEGER,
    authors                       TEXT,
    url                             TEXT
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
        # No real SMILES known (e.g. a polydisperse PEG-lipid) -- canonical_smiles
        # is NULL so the UNIQUE constraint above can't dedupe it. Fall back to
        # matching on (common_name, source_dataset) instead, same as the other
        # loaders in this project.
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


def phys_exists(conn, formulation_id, batch_or_replicate_label):
    row = conn.execute(
        "SELECT measurement_id FROM physicochemical_measurements "
        "WHERE formulation_id=? AND (batch_or_replicate_label=? OR (batch_or_replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, batch_or_replicate_label, batch_or_replicate_label),
    ).fetchone()
    return row is not None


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
        print(f"  [DRY RUN] would insert experiment: {kw['value_name']} "
              f"(dose={kw.get('dose')}, target_gene={kw.get('target_gene')})")
        return True
    cols = ["formulation_id", "source_dataset", "publication_id", "cargo_type", "target_gene", "model_type",
            "delivery_target", "route_of_administration", "dose", "dose_unit", "value_name", "value",
            "replicate_label", "notes"]
    vals = [kw.get(c) for c in cols]
    placeholders = ", ".join(["?"] * len(cols))
    conn.execute(f"INSERT INTO experiments ({', '.join(cols)}) VALUES ({placeholders})", vals)
    return True


# =====================================================================
# Tolerability table data (transcribed verbatim from the tables; mean
# value goes in `value`, the +/- SD is folded into `notes` so no
# information from the printed table is discarded)
# =====================================================================

# Main text Table 1: rat, weekly IV bolus x4, blood day 24 (2 d after
# 4th dose), n=8 Sprague-Dawley rats, formulated siCont.
RAT_TABLE1 = {
    # dose_mg_kg_week: {measure: (value, sd, unit)}
    0:   {"ALT": (34, 3, "U/L"), "AST": (134, 11, "U/L"), "Bilirubin": (0.1, 0.0, "mg/dL"),
          "BUN": (13.5, 1.3, "mg/dL"), "RBC": (6.9, 0.4, "x10^6/uL"), "Hemoglobin": (14.7, 0.3, "g/dL"),
          "WBC": (7.6, 3.0, "x10^3/uL"), "PLT": (1019, 91, "x10^3/uL"), "Spleen weight": (0.67, 0.13, "g")},
    2:   {"ALT": (37, 5, "U/L"), "AST": (118, 16, "U/L"), "Bilirubin": (0.1, 0.0, "mg/dL"),
          "BUN": (15.3, 0.5, "mg/dL"), "RBC": (6.4, 0.4, "x10^6/uL"), "Hemoglobin": (13.8, 0.8, "g/dL"),
          "WBC": (6.5, 1.5, "x10^3/uL"), "PLT": (999, 16, "x10^3/uL"), "Spleen weight": (0.79, 0.11, "g")},
    5:   {"ALT": (39, 6, "U/L"), "AST": (114, 27, "U/L"), "Bilirubin": (0.1, 0.0, "mg/dL"),
          "BUN": (15.0, 1.8, "mg/dL"), "RBC": (6.6, 0.4, "x10^6/uL"), "Hemoglobin": (13.9, 0.7, "g/dL"),
          "WBC": (5.4, 2.1, "x10^3/uL"), "PLT": (866, 187, "x10^3/uL"), "Spleen weight": (1.10, 0.39, "g")},
    7.5: {"ALT": (41, 8, "U/L"), "AST": (98, 30, "U/L"), "Bilirubin": (0.1, 0.0, "mg/dL"),
          "BUN": (16.5, 2.1, "mg/dL"), "RBC": (6.3, 0.5, "x10^6/uL"), "Hemoglobin": (13.5, 0.8, "g/dL"),
          "WBC": (9.1, 1.8, "x10^3/uL"), "PLT": (1106, 156, "x10^3/uL"), "Spleen weight": (1.04, 0.13, "g")},
    10:  {"ALT": (43, 9, "U/L"), "AST": (86, 8, "U/L"), "Bilirubin": (0.1, 0.1, "mg/dL"),
          "BUN": (16.5, 2.9, "mg/dL"), "RBC": (6.2, 0.4, "x10^6/uL"), "Hemoglobin": (13.5, 0.6, "g/dL"),
          "WBC": (9.2, 0.7, "x10^3/uL"), "PLT": (871, 83, "x10^3/uL"), "Spleen weight": (1.12, 0.09, "g")},
}

# Supplementary Table 2: rat, single 5 mg/kg IV bolus, blood at 15 min
# post-dose, n=4 Sprague-Dawley rats. Saline row has NO lipidoid
# formulation (formulation_id left NULL); siCont row uses 98N12-5(1).
RAT_SUPP_TABLE2 = {
    "Saline": {"ALT": (38, 15, "U/L"), "AST": (81, 21, "U/L"), "RBC": (7.2, 0.2, "x10^6/uL"),
               "Hemoglobin": (13.8, 0.5, "g/dL"), "WBC": (8.6, 0.7, "x10^3/uL"), "PLT": (1189, 114, "x10^3/uL")},
    "siCont": {"ALT": (39, 8, "U/L"), "AST": (103, 42, "U/L"), "RBC": (6.8, 0.9, "x10^6/uL"),
               "Hemoglobin": (13.9, 0.6, "g/dL"), "WBC": (9.7, 2.1, "x10^3/uL"), "PLT": (1218, 235, "x10^3/uL")},
}

# Supplementary Table 3a: primate, ALT/AST/Bilirubin/BUN, 3 groups x 3
# timepoints, n=3 cynomolgus monkeys (single IV bolus, saphenous vein).
# Note: main-text Table 2 gives the same ALT/AST numbers as a subset of
# this table -- only this (more complete) version is loaded.
PRIMATE_TABLE3A = {
    ("siCont", 2.5): {
        "Pre-dose": {"ALT": (50, 10, "U/L"), "AST": (53, 14, "U/L"), "Bilirubin": (3.1, 1.1, "umol/L"), "BUN": (22, 4.6, "mg/dL")},
        "24h":      {"ALT": (76, 5, "U/L"), "AST": (100, 5, "U/L"), "Bilirubin": (2.5, 1.0, "umol/L"), "BUN": (19, 2.5, "mg/dL")},
        "48h":      {"ALT": (64, 27, "U/L"), "AST": (61, 19, "U/L"), "Bilirubin": (2.7, 1.9, "umol/L"), "BUN": (19, 2.0, "mg/dL")},
    },
    ("siApoB", 2.5): {
        "Pre-dose": {"ALT": (40, 21, "U/L"), "AST": (45, 42, "U/L"), "Bilirubin": (2.9, 0.5, "umol/L"), "BUN": (18, 4, "mg/dL")},
        "24h":      {"ALT": (61, 10, "U/L"), "AST": (65, 13, "U/L"), "Bilirubin": (2.6, 0.8, "umol/L"), "BUN": (17, 0, "mg/dL")},
        "48h":      {"ALT": (53, 38, "U/L"), "AST": (48, 45, "U/L"), "Bilirubin": (3.1, 1.1, "umol/L"), "BUN": (18, 2, "mg/dL")},
    },
    ("siApoB", 6.25): {
        "Pre-dose": {"ALT": (44, 19, "U/L"), "AST": (53, 27, "U/L"), "Bilirubin": (3.9, 0.2, "umol/L"), "BUN": (21, 3, "mg/dL")},
        "24h":      {"ALT": (70, 6, "U/L"), "AST": (127, 10, "U/L"), "Bilirubin": (3.4, 1.0, "umol/L"), "BUN": (18, 2, "mg/dL")},
        "48h":      {"ALT": (67, 32, "U/L"), "AST": (81, 38, "U/L"), "Bilirubin": (3.7, 1.0, "umol/L"), "BUN": (19, 1, "mg/dL")},
    },
}

# Supplementary Table 3b: primate, PT/APTT/Fibrinogen, 3 groups x 2 timepoints.
PRIMATE_TABLE3B = {
    ("siCont", 2.5): {
        "Pre-dose": {"PT": (9.4, 0.2, "s"), "APTT": (19.1, 1.2, "s"), "Fibrinogen": (3.6, 0.6, "g/L")},
        "48h":      {"PT": (9.2, 0.3, "s"), "APTT": (19.6, 0.6, "s"), "Fibrinogen": (3.2, 0.7, "g/L")},
    },
    ("siApoB", 2.5): {
        "Pre-dose": {"PT": (10.2, 0.3, "s"), "APTT": (19.1, 1.2, "s"), "Fibrinogen": (4.2, 0.4, "g/L")},
        "48h":      {"PT": (9.7, 0.2, "s"), "APTT": (20.4, 0.9, "s"), "Fibrinogen": (3.6, 0.4, "g/L")},
    },
    ("siApoB", 6.25): {
        "Pre-dose": {"PT": (10.7, 1.0, "s"), "APTT": (21.8, 3.4, "s"), "Fibrinogen": (3.2, 1.0, "g/L")},
        "48h":      {"PT": (10.0, 0.2, "s"), "APTT": (19.4, 0.3, "s"), "Fibrinogen": (2.7, 0.4, "g/L")},
    },
}

# Supplementary Table 3c: primate, RBC/Hemoglobin/WBC/PLT, 3 groups x 2 timepoints.
PRIMATE_TABLE3C = {
    ("siCont", 2.5): {
        "Pre-dose": {"RBC": (5.3, 0.5, "x10^9/L"), "Hemoglobin": (128, 8, "g/L"), "WBC": (14.8, 1.3, "x10^9/L"), "PLT": (388, 114, "x10^9/L")},
        "48h":      {"RBC": (4.8, 0.7, "x10^9/L"), "Hemoglobin": (117, 12, "g/L"), "WBC": (15.5, 0.9, "x10^9/L"), "PLT": (414, 108, "x10^9/L")},
    },
    ("siApoB", 2.5): {
        "Pre-dose": {"RBC": (5.4, 0.4, "x10^9/L"), "Hemoglobin": (132, 6, "g/L"), "WBC": (14.7, 8.7, "x10^9/L"), "PLT": (427, 212, "x10^9/L")},
        "48h":      {"RBC": (4.9, 0.4, "x10^9/L"), "Hemoglobin": (119, 8, "g/L"), "WBC": (13.2, 5.6, "x10^9/L"), "PLT": (424, 203, "x10^9/L")},
    },
    ("siApoB", 6.25): {
        "Pre-dose": {"RBC": (5.5, 0.6, "x10^9/L"), "Hemoglobin": (132, 12, "g/L"), "WBC": (16.9, 1.7, "x10^9/L"), "PLT": (480, 189, "x10^9/L")},
        "48h":      {"RBC": (4.7, 0.3, "x10^9/L"), "Hemoglobin": (114, 5, "g/L"), "WBC": (17.4, 4.5, "x10^9/L"), "PLT": (274, 105, "x10^9/L")},
    },
}


def load_tolerability_tables(conn, pub_id, dry_run):
    n = 0

    # --- Rat Table 1 (main text): weekly dose-response, n=8 ---
    for dose, measures in RAT_TABLE1.items():
        for measure, (val, sd, unit) in measures.items():
            ok = insert_experiment(
                conn, dry_run,
                formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type="siRNA", target_gene="none (siCont, non-physiological control)",
                model_type="Sprague-Dawley rat", delivery_target="systemic (clinical chemistry/hematology)",
                route_of_administration="IV bolus, weekly x4", dose=dose, dose_unit="mg/kg/week",
                value_name=f"{measure} ({unit}), day 24 (2 d after 4th weekly dose)", value=val,
                replicate_label="n=8",
                notes=f"mean +/- SD = {val} +/- {sd}; Table 1 (main text).",
            )
            n += ok

    # --- Rat Supplementary Table 2: single dose, 15 min post-dose, n=4 ---
    for group, measures in RAT_SUPP_TABLE2.items():
        form_id = None if group == "Saline" else FORMULATION_ID
        target_gene = None if group == "Saline" else "none (siCont, non-physiological control)"
        for measure, (val, sd, unit) in measures.items():
            ok = insert_experiment(
                conn, dry_run,
                formulation_id=form_id, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=("siRNA" if group == "siCont" else None), target_gene=target_gene,
                model_type="Sprague-Dawley rat", delivery_target="systemic (clinical chemistry/hematology)",
                route_of_administration="IV bolus, single dose", dose=5, dose_unit="mg/kg",
                value_name=f"{measure} ({unit}), 15 min post-dose ({group})", value=val,
                replicate_label="n=4",
                notes=f"mean +/- SD = {val} +/- {sd}; Supplementary Table 2.",
            )
            n += ok

    # --- Primate Supplementary Table 3a/b/c: 3 groups x timepoints, n=3 ---
    for table, table_name in ((PRIMATE_TABLE3A, "Supplementary Table 3a"),
                               (PRIMATE_TABLE3B, "Supplementary Table 3b"),
                               (PRIMATE_TABLE3C, "Supplementary Table 3c")):
        for (cargo_group, dose), timepoints in table.items():
            target_gene = "Apob" if cargo_group == "siApoB" else "none (siCont, non-physiological control)"
            for timepoint, measures in timepoints.items():
                for measure, (val, sd, unit) in measures.items():
                    ok = insert_experiment(
                        conn, dry_run,
                        formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                        cargo_type="siRNA", target_gene=target_gene,
                        model_type="cynomolgus monkey", delivery_target="systemic (clinical chemistry/hematology/coagulation)",
                        route_of_administration="IV bolus (saphenous vein), single dose", dose=dose, dose_unit="mg/kg",
                        value_name=f"{measure} ({unit}), {timepoint} ({cargo_group} {dose} mg/kg)", value=val,
                        replicate_label="n=3",
                        notes=f"mean +/- SD = {val} +/- {sd}; {table_name}.",
                    )
                    n += ok

    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--dry-run", action="store_true")
    group.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    dry_run = args.dry_run

    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # 1. source_datasets + publications
    get_or_create_source_dataset(
        conn, DATASET_ID, "Akinc et al. 2008 lipidoid library (98N12-5(1) in vivo formulation)",
        "papers/akinc2008/nbt1402.pdf + supplementary MOESM5", "pdf",
        "Precise/printed data only from Akinc et al. 2008 Nat Biotechnol (lipidoid library paper). "
        "Loads the single lead in vivo formulation (98N12-5(1) : mPEG2000-Ceramide-C16 : cholesterol, "
        "42:10:48 molar ratio) plus every printed-text or full-table efficacy/tolerability value across "
        "mouse, rat and cynomolgus monkey studies. Screening-figure bar charts (Fig 2, 3a's other "
        "lipidoids, 3b/3f/4/5 time-courses) are deliberately excluded as chart-only, as is the "
        "unresolved/mixture '98N12' used in the very first mouse screen before purification.",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI, "A combinatorial library of lipid-like materials for delivery of RNAi therapeutics",
        "Nature Biotechnology", 2008,
        "Akinc A, Zumbuehl A, Goldberg M, Leshchiner ES, Busini V, Hossain N, Bacallado SA, Nguyen DN, "
        "Fuller J, Alvarez R, Borodovsky A, Borland T, Constien R, de Fougerolles A, Dorkin JR, "
        "Jayaprakash KN, Jayaraman M, John M, Koteliansky V, Manoharan M, Nechev L, Qin J, Racie T, "
        "Raitcheva D, Rajeev KG, Sah DWY, Soutschek J, Toudjarska I, Vornlocher HP, Zimmermann TS, "
        "Langer R, Anderson DG",
        "https://www.nature.com/articles/nbt1402",
        dry_run,
    )

    # 2. Lipids
    ionizable_id = get_or_create_lipid(
        conn, CANONICAL_SMILES_98N12_5_1, SMILES_98N12_5_1, "98N12-5(1)", "ionizable", "98N12-5(1)",
        MW_98N12_5_1_FREEBASE, INCHI_KEY_98N12_5_1, DATASET_ID, dry_run,
    )
    sterol_id = get_or_create_lipid(
        conn, CHOLESTEROL_SMILES, CHOLESTEROL_SMILES, "Cholesterol", "sterol", "Cholesterol",
        387.65, None, DATASET_ID, dry_run,
    )
    peg_id = get_or_create_lipid(
        conn, None, "", "mPEG2000-Ceramide C16", "peg", "mPEG2000-Ceramide-C16",
        2634.0, None, DATASET_ID, dry_run,
    )
    if not dry_run and (ionizable_id is None or sterol_id is None or peg_id is None):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # 3. Formulation
    get_or_create_formulation(
        conn, FORMULATION_ID, DATASET_ID, pub_id,
        ionizable_id, None, peg_id, sterol_id, None,
        42.0, None, 48.0, 10.0, None,
        "ethanol dilution (empty nanoparticle formation) + extrusion (0.08 um membrane, 2 passes) + "
        "tangential flow filtration buffer exchange (100,000 MWCO)",
        "125 mM sodium acetate, pH 5.2 (siRNA loaded in 35% ethanol / 50 mM sodium acetate, pH 5.2)",
        "PBS (via tangential flow filtration)",
        "98N12-5(1) : mPEG2000-Ceramide-C16 : cholesterol = 42:10:48 molar ratio (Methods). No separate "
        "helper phospholipid -- explicitly a 3-component system (paper notes 'three different agents "
        "plus siRNA instead of four', contrasting with the 4-component SNALP system). Stock solutions "
        "prepared using 98N12-5(1).4HCl, MW 1489 (salt form; molecular_weight on the lipids row is the "
        "free-base MW, 1343.25, consistent with 1343.25 + 4x36.46 = 1489.1). siRNA loaded at 1:7.5 "
        "(wt/wt) siRNA/total lipid. This formulation/lipidoid was selected as optimal among 98N12-4, "
        "98N12-5(1), 98N12-5(2) and 98N12-6 tail-number variants per Supplementary Fig. 2 (qualitative "
        "result only, no printed numeric value for that comparison, so not loaded as experiment rows).",
        dry_run,
    )

    # 4. Physicochemical characterization (Methods text, exact)
    if not phys_exists(conn, FORMULATION_ID, "lead formulation, Methods"):
        if dry_run:
            print("  [DRY RUN] would insert physicochemical_measurements row")
        else:
            conn.execute(
                "INSERT INTO physicochemical_measurements (formulation_id, source_dataset, size_nm, "
                "encapsulation_efficiency_pct, batch_or_replicate_label) VALUES (?, ?, ?, ?, ?)",
                (FORMULATION_ID, DATASET_ID, 50.0, 95.0, "lead formulation, Methods"),
            )

    # 5. Efficacy experiments (printed text values only)
    efficacy_rows = [
        dict(target_gene="F7 (Factor VII)", model_type="Sprague-Dawley rat", delivery_target="liver",
             route_of_administration="IV bolus, single dose", dose=1.25, dose_unit="mg/kg",
             value_name="liver Factor VII mRNA silencing at 48h, % (group mean, branched DNA assay, normalized to GAPDH)",
             value=40.0, replicate_label="n=4",
             notes="Printed in main text: '40%, 80% and >90% silencing at 1.25, 2.5 and 5 mg/kg, respectively.'"),
        dict(target_gene="F7 (Factor VII)", model_type="Sprague-Dawley rat", delivery_target="liver",
             route_of_administration="IV bolus, single dose", dose=2.5, dose_unit="mg/kg",
             value_name="liver Factor VII mRNA silencing at 48h, % (group mean, branched DNA assay, normalized to GAPDH)",
             value=80.0, replicate_label="n=4",
             notes="Printed in main text: '40%, 80% and >90% silencing at 1.25, 2.5 and 5 mg/kg, respectively.'"),
        dict(target_gene="F7 (Factor VII)", model_type="Sprague-Dawley rat", delivery_target="liver",
             route_of_administration="IV bolus, single dose", dose=5.0, dose_unit="mg/kg",
             value_name="liver Factor VII mRNA silencing at 48h, % (group mean, branched DNA assay, normalized to GAPDH)",
             value=90.0, replicate_label="n=4",
             notes="Reported as '>90%' in main text (40%, 80% and >90% silencing at 1.25, 2.5 and 5 mg/kg)."),
        dict(target_gene="Ptprc (CD45)", model_type="C57Bl/6J mouse (thioglycollate-elicited peritoneal macrophages)",
             delivery_target="peritoneal macrophages", route_of_administration="IP, single dose",
             dose=10.0, dose_unit="mg/kg",
             value_name="CD45 protein reduction, % (median fluorescence intensity, flow cytometry, day 4 post-dose)",
             value=65.0, replicate_label="n=4",
             notes="Printed in main text: 'A 65% reduction of CD45 protein expression was observed.'"),
        dict(target_gene="Apob", model_type="cynomolgus monkey", delivery_target="liver",
             route_of_administration="IV bolus (brachial vein), single dose", dose=6.25, dose_unit="mg/kg",
             value_name="serum ApoB-100 protein reduction, % (maximal, relative to pre-dose, over 30 d; first NHP study)",
             value=75.0, replicate_label="n=6 (n=3 beyond day 2)",
             notes="Printed in main text: 'maximal serum ApoB reduction of up to 75% relative to pre-dose levels.'"),
        dict(target_gene="Apob", model_type="cynomolgus monkey", delivery_target="liver",
             route_of_administration="IV bolus (brachial vein), single dose", dose=6.25, dose_unit="mg/kg",
             value_name="LDL-C reduction, % (maximal, relative to pre-dose; first NHP study)",
             value=60.0, replicate_label="n=6 (n=3 beyond day 2)",
             notes="Printed in main text: 'reductions in low-density lipoprotein cholesterol (LDL-C) of up to 60%.'"),
        dict(target_gene="Apob", model_type="cynomolgus monkey", delivery_target="liver",
             route_of_administration="IV bolus (saphenous vein), single dose", dose=6.25, dose_unit="mg/kg",
             value_name="liver ApoB mRNA silencing at 48h, % (maximal, group mean, branched DNA assay; second NHP study)",
             value=85.0, replicate_label="n=3",
             notes="Printed in main text: 'Silencing of ApoB liver mRNA of up to 85% was observed (Fig. 5b).'"),
        dict(target_gene="Apob", model_type="cynomolgus monkey", delivery_target="liver",
             route_of_administration="IV bolus (saphenous vein), single dose", dose=6.25, dose_unit="mg/kg",
             value_name="serum ApoB-100 protein reduction, % (maximal across 12/24/48h; second NHP study)",
             value=74.0, replicate_label="n=3",
             notes="Printed in main text: 'corresponding to a maximal reduction in serum ApoB protein of up to 74%.'"),
        dict(target_gene="RSV (A2 strain)", model_type="BALB/c mouse", delivery_target="lung",
             route_of_administration="intranasal, single dose", dose=2.0, dose_unit="mg/kg",
             value_name="RSV lung titer reduction vs saline, log10 PFU/g (lipidoid-formulated siRSV, day 4 post-infection)",
             value=2.0, replicate_label="n=5",
             notes="Printed in main text as approximate: '98N12-5-formulated siRNA at the same dose provided "
                   "greater than two log reduction in viral plaques' (value stored as the printed threshold, 2)."),
    ]
    naked_rsv_row = dict(
        formulation_id=None, target_gene="RSV (A2 strain)", model_type="BALB/c mouse", delivery_target="lung",
        route_of_administration="intranasal, single dose", dose=2.0, dose_unit="mg/kg",
        value_name="RSV lung titer reduction vs saline, log10 PFU/g (naked/unformulated siRSV, day 4 post-infection)",
        value=1.0, replicate_label="n=5",
        notes="Naked-siRNA comparator, no lipidoid carrier. Printed in main text as approximate: "
              "\"'naked' siRNA provided roughly one log reduction in viral plaques\" (value stored as the "
              "printed threshold, 1).",
    )

    n_eff = 0
    for row in efficacy_rows:
        row.setdefault("formulation_id", FORMULATION_ID)
        row.setdefault("source_dataset", DATASET_ID)
        row.setdefault("publication_id", pub_id)
        row.setdefault("cargo_type", "siRNA")
        n_eff += insert_experiment(conn, dry_run, **row)
    n_eff += insert_experiment(conn, dry_run, source_dataset=DATASET_ID, publication_id=pub_id,
                                cargo_type="siRNA", **naked_rsv_row)

    # 6. Tolerability tables
    n_tol = load_tolerability_tables(conn, pub_id, dry_run)

    print(f"\nEfficacy rows inserted/would-insert: {n_eff}")
    print(f"Tolerability rows inserted/would-insert: {n_tol}")
    print(f"Total experiment rows: {n_eff + n_tol}")

    if args.commit:
        conn.commit()
        print("\nCommitted.")
    else:
        conn.rollback()
        print("\nDry run -- no changes made. Re-run with --commit to apply.")

    conn.close()


if __name__ == "__main__":
    main()