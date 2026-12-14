#!/usr/bin/env python3
"""
load_bahl2017_h10n8_h7n9_mrna_lnp.py

Loader for Bahl, Senn, Yuzhakov et al. 2017 Molecular Therapy 25(6):1316-1327,
"Preclinical and Clinical Demonstration of Immunogenicity by mRNA Vaccines
against H10N8 and H7N9 Influenza Viruses." DOI 10.1016/j.ymthe.2017.03.035.
Moderna/Valera LNP-formulated, nucleoside-modified mRNA vaccines encoding the
hemagglutinin (HA) of H10N8 (A/Jiangxi-Donghu/346/2013) or H7N9 (A/Anhui/1/2013)
influenza, tested in mice, ferrets, cynomolgus monkeys, and (H10N8 only) a
first-in-human Phase 1 trial.

SCOPE -- deliberately narrow. Per user's explicit choice ("Load PK
biodistribution only"), this loader covers ONLY Table 1 (main text) and
Table S1 (supplement): full mouse pharmacokinetic/biodistribution data for
H10 mRNA (bDNA-quantified mRNA levels, not protein/antigen, not antibody
titer) after a single 6-ug (300 ug/kg) dose, IM (Table 1, 18 tissues,
n=3 mice/timepoint) or ID (Table S1, 7 tissues, n=4 mice/timepoint). Every
value below is hand-transcribed directly from the two printed tables and
cross-checked twice against 400-dpi re-renders of the source PDF pages
before being written into this script (small enough tables -- 18+7 = 25
tissue rows -- that direct verified transcription is safer here than a
programmatic-extraction pipeline; no source-data spreadsheet was provided
with this paper, unlike Pardi2017 or Xue2024).

DELIBERATELY EXCLUDED (all chart-only, no source-data file provided or
referenced anywhere in this paper -- fails this database's precise-printed-
values-only bar): every immunogenicity/protection readout in the paper --
Figure 1 (mouse HAI/IgG1/IgG2a kinetics), Figure 2 (mouse H7N9 challenge
survival/weight curves), Figure 3 (ferret H10 HAI titers), Figure 4 (cynomolgus
monkey HAI titers), Figure 5 (human Phase 1 HAI/MN seroconversion), Figure S2
(mouse IM vs ID HAI + IFNg ELISpot), Figures S3-S4 (luciferase-mRNA expression
biodistribution -- a DIFFERENT, non-quantitative "total flux" proxy dataset,
not the bDNA-quantified mRNA levels in Table 1/S1), Figure S5 (mouse H7 HAI
pre-challenge), Figures S6-S7 (ferret H7 viral load / HAI / MN). Also excluded:
Table 2 + Table S2 (human Phase 1 adverse-event/reactogenicity counts by
severity) -- real printed numbers, but per user's choice this loader covers
biodistribution PK only, not clinical safety/tolerability data (a genuinely
different data type from the rest of this database). Figure S1 (Western blot)
is a qualitative expression-confirmation image, not a quantitative dataset.

LIPID IDENTITY / FORMULATION. Methods (verbatim): "LNP formulations were
prepared using a modified procedure of a method previously described for
[RNAi therapy delivery, ref 22: Coelho et al. 2013 NEJM, the patisiran/
ONPATTRO phase 2 trial]. Briefly, mRNA... lipid mixture was dissolved in
ethanol at molar ratios of 50:10:38.5:1.5 (ionizable lipid: DSPC: cholesterol:
PEG-lipid)." (Note: the originally published version of this article cited a
different, incorrect reference for this sentence -- a branched-DNA assay
paper; a 2022 published Correction fixed the citation to ref 22, the patisiran
trial, which is what's used here.) The ionizable lipid is NEVER named or
given a structure anywhere in this paper ("proprietary" is implied but not
even stated outright -- it is simply never identified). DSPC and cholesterol
ARE both named explicitly (unlike Pardi2017, which only said generic
"phosphatidylcholine" for its analogous component) and are loaded with real,
RDKit-verified SMILES reused verbatim from this database's other loaders
(Jayaraman2012/Li2024/Xue2024/Semple2010's DSPC_SMILES and CHOLESTEROL_SMILES
constants) so cross-paper dedup via the `lipids.canonical_smiles` UNIQUE
constraint works correctly. The PEG-lipid is generic/unnamed (no PEG MW, no
anchor lipid given) and loaded as a name-only stub, same convention as
Pardi2017's PEG-lipid stub. The ionizable lipid is also loaded as a name-only
stub (canonical_smiles=None) -- the identical 50:10:38.5:1.5 ratio and the
Methods citation to the patisiran/MC3 delivery platform are circumstantial
evidence recorded in the lipid's common_name for a future reader, but this is
NOT acted on structurally: no SMILES is guessed or assigned, exactly the same
discipline used for Pardi2017's undisclosed ionizable lipid (which had an
analogous but separate circumstantial link, there to Jayaraman 2012 directly
rather than to the patisiran trial).

ONE formulation covers the whole paper (same composition text for both H10N8
and H7N9 mRNA -- Methods describes a single LNP platform, cargo is the only
thing that varies), though only H10 mRNA biodistribution data is loaded here
(Table 1/S1 never measured H7 mRNA levels).

UNITS / DATA-QUALITY NOTES:
  - Table 1 (IM): Cmax in ng/mL, AUC(0-264h) in ng.hr/mL, as literally printed
    -- the paper's own column headers do not distinguish "per mL" (plasma,
    blood-contacting) from "per g" (solid tissue) despite reporting both
    tissue and plasma/blood matrices in the same ng/mL-labeled columns; loaded
    exactly as printed with this ambiguity flagged in notes rather than
    silently assumed away.
  - Table S1 (ID): Cmax in pg/mL, AUC(0-96h) and AUC(0-inf) explicitly labeled
    "h.pg/g or mL" by the paper itself (i.e. the paper's own header already
    flags this same tissue/plasma unit ambiguity) -- loaded as printed.
  - NA / NC / NR qualifiers (Table 1's own footnote: NA = "not applicable due
    to too few quantifiable concentrations"; NC = "not calculated"; NR = "not
    reported because extrapolation exceeds 20% or R-squared is less than
    0.80") are treated as genuinely missing values, NOT as censored numeric
    thresholds (unlike Pardi2017's "<200" qPCR-LOD values, which ARE real
    threshold numbers) -- these cells are skipped entirely, no row inserted,
    consistent with how every other loader in this database skips a blank/
    NaN source cell rather than inventing or NULLing-in a placeholder number.
  - Table S1's Plasma row has no T/P (tissue-to-plasma ratio) value because
    plasma IS the reference denominator for every other row's T/P -- skipped,
    not a missing value.
  - All values are GROUP MEANS (n=3 mice/timepoint for Table 1, n=4 for Table
    S1) at the reported tmax, not individual-animal measurements -- no
    replicate_label is set (None) since no individual animal IDs exist for
    this dataset, and Table 1's Cmax/AUC columns additionally report SE
    (recorded in `notes`, since this schema's `experiments` table has no
    dedicated SE/error column); Table S1 reports single point estimates only
    (no SE given in the source table).
"""

import argparse
import sys

DATASET_ID = "Bahl2017_H10N8-H7N9_mRNA-LNP-biodistribution"
DOI = "10.1016/j.ymthe.2017.03.035"
FORMULATION_ID = "Bahl2017_mRNA-LNP"

DSPC_SMILES = "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC"
CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

CARGO_H10 = "H10 mRNA (HA antigen, A/Jiangxi-Donghu/346/2013 H10N8, nucleoside-modified)"
DOSE_UG = 6.0
DOSE_UNIT = "ug mRNA (total per animal; 300 ug/kg body weight)"
MODEL_MOUSE = "CD-1 mouse"

# ---------------------------------------------------------------------
# Table 1 (main text): IM administration, n=3 mice/timepoint.
# tissue -> (tmax_hr, cmax_mean, cmax_se, auc0_264_mean, auc0_264_se, t_half_hr)
# None = the paper's own NA/NC/NR qualifier for that cell (see docstring).
# Units as printed: Cmax ng/mL, AUC(0-264h) ng.hr/mL, t1/2 in hours.
# ---------------------------------------------------------------------
TABLE1_IM = {
    "bone marrow":            (2.0, 3.35,   1.87,  None,   None,  None),   # AUC=NA, t1/2=NC
    "brain":                  (8.0, 0.429,  0.0447, 13.9,  1.61,  None),   # t1/2=NR
    "cecum":                  (8.0, 0.886,  0.464, 11.1,   5.120, None),   # t1/2=NC
    "colon":                  (8.0, 1.11,   0.501, 13.5,   5.51,  None),   # t1/2=NC
    "distal lymph nodes":     (8.0, 177.0,  170.0, 4050,   2060,  28.0),
    "heart":                  (2.0, 0.799,  0.225, 6.76,   1.98,  3.50),
    "ileum":                  (2.0, 3.54,   2.60,  22.6,   10.8,  5.42),
    "jejunum":                (2.0, 0.330,  0.120, 5.24,   0.931, 8.24),
    "kidney":                 (2.0, 1.31,   0.273, 9.72,   1.44,  11.4),
    "liver":                  (2.0, 47.2,   8.56,  276,    37.4,  None),   # t1/2=NC
    "lung":                   (2.0, 1.82,   0.555, 12.7,   2.92,  16.0),
    "muscle (injection site)": (2.0, 5680,  2870,  95100,  20000, 18.8),
    "plasma":                 (2.0, 5.47,   0.829, 35.5,   5.41,  9.67),
    "proximal lymph nodes":   (8.0, 2120,   1970,  38600,  22000, 25.4),
    "rectum":                 (2.0, 1.03,   0.423, 14.7,   3.67,  None),   # t1/2=NR
    "spleen":                 (2.0, 86.9,   29.1,  2270,   585,   25.4),
    "stomach":                (2.0, 0.626,  0.121, 11.6,   1.32,  12.7),
    "testes":                 (8.0, 2.37,   1.03,  36.6,   11.8,  None),   # t1/2=NR
}

# ---------------------------------------------------------------------
# Table S1 (supplement): ID administration, n=4 mice/timepoint.
# tissue -> (t_half_hr, tmax_hr, cmax_pgml, auc0_96, auc0_inf, tp_ratio)
# Units as printed: Cmax pg/mL, AUC(0-96h) and AUC(0-inf) "h.pg/g or mL".
# ---------------------------------------------------------------------
TABLE_S1_ID = {
    "heart":  (38.81, 24, 5.19,      226.19,     270.16,     0.022),
    "kidney": (22.98, 24, 23.75,     612.84,     624.76,     0.059),
    "liver":  (17.98, 24, 108.62,    2957.06,    3024.73,    0.284),
    "lung":   (13.49, 24, 41.85,     1405.46,    1433.05,    0.134),
    "spleen": (65.74, 24, 1663.52,   114252.46,  195225.6,   18.3),
    "skin":   (23.4,   4, 18248000,  520046043,  551134018,  50190),
    "plasma": (18.31, 24, 360.44,    10361.63,   10660.86,   None),   # T/P n/a (plasma is the ref)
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
        "Bahl, Senn, Yuzhakov et al. 2017 -- Moderna/Valera H10N8/H7N9 mRNA-LNP influenza "
        "vaccine, mouse H10 mRNA biodistribution PK only (Table 1 IM + Table S1 ID)",
        "1s2.0S1525001617301569mainext.pdf (Table 1) + 1s2.0S1525001617301569mmc1.pdf (Table S1)",
        "pdf",
        "Hand-transcribed, twice-verified pharmacokinetic/biodistribution data for LNP-formulated, "
        "nucleoside-modified H10 HA mRNA (bDNA-quantified mRNA levels, not protein or antibody) in "
        "CD-1 mice after a single 6 ug (300 ug/kg) dose: Table 1 (IM route, 18 tissues, n=3 mice/"
        "timepoint) and Table S1 (ID route, 7 tissues, n=4 mice/timepoint). Deliberately narrow scope "
        "-- see module docstring for the full list of chart-only immunogenicity/protection figures "
        "(mouse/ferret/NHP/human) and the human AE/reactogenicity tables that were assessed and NOT "
        "loaded, plus the lipid-identity caveats for the undisclosed ionizable lipid and PEG-lipid.",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI,
        "Preclinical and Clinical Demonstration of Immunogenicity by mRNA Vaccines against H10N8 "
        "and H7N9 Influenza Viruses",
        "Molecular Therapy", 2017,
        "Bahl K, Senn JJ, Yuzhakov O, Bulychev A, Brito LA, Hassett KJ, Laska ME, Smith M, "
        "Almarsson O, Thompson J, Ribeiro AM, Watson M, Zaks T, Ciaramella G",
        "https://doi.org/10.1016/j.ymthe.2017.03.035",
        dry_run,
    )

    # ---------------------------------------------------------------
    # 2. Lipids: ionizable stub + real DSPC + real cholesterol + PEG stub
    # ---------------------------------------------------------------
    lid_ionizable = get_or_create_lipid(
        conn, None, "",
        "Moderna/Valera proprietary ionizable lipid (undisclosed structure, never named in this "
        "paper). Circumstantial-only context (NOT used to assign a structure): used at the same "
        "50:10:38.5:1.5 mol% ratio as DLin-MC3-DMA (Jayaraman et al. 2012), and this paper's Methods "
        "cites the patisiran/ONPATTRO phase 2 trial (Coelho et al. 2013 NEJM, an MC3-based LNP siRNA "
        "therapy) as the source procedure for LNP preparation -- suggestive, never confirmed, no "
        "SMILES assigned.",
        "ionizable", None, None, None, DATASET_ID, dry_run,
    )
    mol_dspc = Chem.MolFromSmiles(DSPC_SMILES)
    lid_dspc = get_or_create_lipid(
        conn, Chem.MolToSmiles(mol_dspc), DSPC_SMILES, "DSPC", "helper (phosphatidylcholine)", "DSPC",
        round(Descriptors.MolWt(mol_dspc), 2), Chem.MolToInchiKey(mol_dspc), DATASET_ID, dry_run,
    )
    mol_chol = Chem.MolFromSmiles(CHOLESTEROL_SMILES)
    lid_chol = get_or_create_lipid(
        conn, Chem.MolToSmiles(mol_chol), CHOLESTEROL_SMILES, "Cholesterol", "sterol", "Cholesterol",
        round(Descriptors.MolWt(mol_chol), 2), Chem.MolToInchiKey(mol_chol), DATASET_ID, dry_run,
    )
    lid_peg = get_or_create_lipid(
        conn, None, "",
        "PEG-lipid (unspecified, molecular weight/anchor not stated). Generic Methods term only -- "
        "no PEG molecular weight or lipid anchor specified anywhere in the paper.",
        "peg", None, None, None, DATASET_ID, dry_run,
    )

    if not dry_run and any(v is None for v in (lid_ionizable, lid_dspc, lid_chol, lid_peg)):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # ---------------------------------------------------------------
    # 3. Formulation (one for the whole paper)
    # ---------------------------------------------------------------
    get_or_create_formulation(
        conn, FORMULATION_ID, DATASET_ID, pub_id,
        lid_ionizable, lid_dspc, lid_peg, lid_chol, None,
        50.0, 10.0, 38.5, 1.5, None,
        "ethanol/aqueous mixing (modified procedure of the patisiran/ONPATTRO LNP method, Coelho "
        "et al. 2013), dialyzed against PBS pH 7.4",
        "50 mM citrate buffer, pH 4.0 (3:1 aqueous:ethanol via microfluidic mixer)", "PBS pH 7.4",
        "Methods (verbatim): 'LNP formulations were prepared using a modified procedure of a method "
        "previously described for [RNAi delivery]. Briefly, mRNA... lipid mixture was dissolved in "
        "ethanol at molar ratios of 50:10:38.5:1.5 (ionizable lipid: DSPC: cholesterol: PEG-lipid).' "
        "Same formulation platform used for both H10N8 and H7N9 mRNA (cargo is the only stated "
        "difference); only H10 mRNA biodistribution data (this loader's scope) is loaded. The "
        "ionizable lipid is never named or given a structure in this paper -- see module docstring "
        "LIPID IDENTITY section for the circumstantial-but-unconfirmed MC3/patisiran-platform hint "
        "and why it was not acted on structurally.",
        dry_run,
    )

    n_exp = 0

    # ---------------------------------------------------------------
    # 4. Table 1 (main text) -- IM administration, n=3 mice/timepoint
    # ---------------------------------------------------------------
    for tissue, (tmax, cmax_m, cmax_se, auc_m, auc_se, thalf) in TABLE1_IM.items():
        common = dict(
            formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_H10, model_type=MODEL_MOUSE,
            delivery_target="systemic biodistribution (bDNA mRNA quantification)",
            route_of_administration="intramuscular (IM), 50 uL, quadriceps",
            dose=DOSE_UG, dose_unit=DOSE_UNIT,
        )
        if cmax_m is not None:
            n_exp += insert_experiment(
                conn, dry_run, **common,
                value_name=f"H10 mRNA concentration Cmax in {tissue}, IM administration (Table 1)",
                value=float(cmax_m),
                notes=f"Table 1. Group mean, n=3 mice/timepoint, tmax={tmax} h, SE={cmax_se}. "
                      f"Units as printed (ng/mL; tissue vs. plasma unit distinction not made by the "
                      f"paper's own column header).",
            )
        if auc_m is not None:
            n_exp += insert_experiment(
                conn, dry_run, **common,
                value_name=f"H10 mRNA exposure AUC(0-264h) in {tissue}, IM administration (Table 1)",
                value=float(auc_m),
                notes=f"Table 1. Group mean, n=3 mice/timepoint, SE={auc_se}. Units as printed "
                      f"(ng.hr/mL; tissue vs. plasma unit distinction not made by the paper's own "
                      f"column header).",
            )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA tmax in {tissue}, IM administration (Table 1)",
            value=float(tmax),
            notes="Table 1. Group mean tmax (hours post-dose), n=3 mice/timepoint.",
        )
        if thalf is not None:
            n_exp += insert_experiment(
                conn, dry_run, **common,
                value_name=f"H10 mRNA elimination t1/2 in {tissue}, IM administration (Table 1)",
                value=float(thalf),
                notes="Table 1. Group-level elimination half-life (hours), n=3 mice/timepoint.",
            )

    # ---------------------------------------------------------------
    # 5. Table S1 (supplement) -- ID administration, n=4 mice/timepoint
    # ---------------------------------------------------------------
    for tissue, (thalf, tmax, cmax, auc96, aucinf, tp) in TABLE_S1_ID.items():
        common = dict(
            formulation_id=FORMULATION_ID, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type=CARGO_H10, model_type=MODEL_MOUSE,
            delivery_target="systemic biodistribution (bDNA mRNA quantification)",
            route_of_administration="intradermal (ID), 50 uL",
            dose=DOSE_UG, dose_unit=DOSE_UNIT,
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA concentration Cmax in {tissue}, ID administration (Table S1)",
            value=float(cmax),
            notes="Table S1. Group mean (point estimate, no SE given), n=4 mice/timepoint. Units as "
                  "printed (pg/mL).",
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA exposure AUC(0-96h) in {tissue}, ID administration (Table S1)",
            value=float(auc96),
            notes="Table S1. Group mean, n=4 mice/timepoint. Units as printed by the paper's own "
                  "header: 'h.pg/g or mL' (tissue vs. plasma unit ambiguity is the paper's own, not "
                  "introduced here).",
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA exposure AUC(0-inf) in {tissue}, ID administration (Table S1)",
            value=float(aucinf),
            notes="Table S1. Group mean, n=4 mice/timepoint. Units as printed by the paper's own "
                  "header: 'h.pg/g or mL'.",
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA tmax in {tissue}, ID administration (Table S1)",
            value=float(tmax),
            notes="Table S1. Group mean tmax (hours post-dose), n=4 mice/timepoint.",
        )
        n_exp += insert_experiment(
            conn, dry_run, **common,
            value_name=f"H10 mRNA elimination t1/2 in {tissue}, ID administration (Table S1)",
            value=float(thalf),
            notes="Table S1. Group-level elimination half-life (hours), n=4 mice/timepoint.",
        )
        if tp is not None:
            n_exp += insert_experiment(
                conn, dry_run, **common,
                value_name=f"H10 mRNA tissue-to-plasma ratio (T/P) in {tissue}, ID administration "
                           f"(Table S1)",
                value=float(tp),
                notes="Table S1. Tissue AUC(0-inf) / plasma AUC(0-inf), as printed. Dimensionless.",
            )

    print(f"\nLipids: 4 (ionizable stub, DSPC, cholesterol, PEG-lipid stub)")
    print(f"Formulations: 1 ({FORMULATION_ID})")
    print(f"Experiment rows inserted/would-insert: {n_exp}")

    if dry_run:
        print("\nDry run -- no changes made. Re-run with --commit to apply.")
    else:
        conn.commit()
        print("\nCommitted.")
    conn.close()


if __name__ == "__main__":
    main()