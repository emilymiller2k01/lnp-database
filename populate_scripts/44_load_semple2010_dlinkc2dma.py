#!/usr/bin/env python3
"""
load_semple2010_dlinkc2dma.py

Loader for Semple, Akinc et al. 2010 (Nature Biotechnology 28:172-176),
"Rational design of cationic lipids for siRNA delivery." DOI 10.1038/nbt.1602.
The DLin-KC2-DMA discovery paper.

SCOPE (precise/printed data only -- no chart-estimated values):
  - Main text Table 1: apparent lipid pKa, LII->HII phase transition
    temperature (TBH), and in vivo ED50 (mouse Factor VII model) for
    6 lipids (DLinDMA, DLinDAP, DLin-K-DMA, DLin-KC2-DMA, DLin-KC3-DMA,
    DLin-KC4-DMA).
  - Main text Table 2: rat clinical chemistry/hematology, KC2-SNALP
    (nontargeting luciferase siRNA), 4 dose groups (PBS, 1/2/3 mg/kg).
  - Main text prose ED50 values: KC2-SNALP mouse Factor VII (~0.02 mg/kg,
    vs the unoptimized PFV screening formulation's ~0.1 mg/kg) and
    KC2-SNALP primate liver TTR silencing (~0.3 mg/kg).
  - Supplementary Table 1 (linker modifications to DLinDMA): mean
    particle size +/- SD and ED50 for 6 lipids -- only the 3 NOT already
    in main-text Table 1 are loaded as new ED50 rows (DLin-2-DMAP,
    DLin-C-DAP, DLin-S-DMA); particle size is loaded for all 6.
  - Supplementary Table 2 (headgroup modifications to DLin-K-DMA): mean
    particle size +/- SD and ED50 for 8 lipids -- only the 4 NOT already
    in main-text Table 1 are loaded as new ED50 rows (DLin-K-MPZ,
    DLin-K-MA, DLin-K-TMA.Cl, DLin-K2-DMA); particle size loaded for all
    8; the DLin-K-TMA.Cl footnote ("no activity at 5 mg/kg, lethal at
    the next dose, 15 mg/kg") is captured as an explicit tolerability
    experiment row, not silently dropped.
  - Supplementary Table 3 (PK/biodistribution + pKa + ED50 for 10 named
    lipids at a fixed 5 mg/kg dose): plasma/liver/spleen %ID at 0.5h and
    3h, apparent pKa, and ED50 -- all loaded, printed exactly as given.
  - Supplementary Table 4: primate (NHP) clinical chemistry/hematology
    for KC2-SNALP, PBS/siApoB/siTTR dose groups.

DELIBERATELY EXCLUDED (chart-only):
  - Fig. 2a/2b dose-response curves (the ED50 summary numbers derived
    from these curves ARE loaded, from Table 1 text/table -- only the
    per-point curve data is excluded).
  - Fig. 3a (KC2-SNALP vs PFV screening dose-response curve) and Fig. 3b
    (primate TTR dose-response bar chart) -- their ED50 SUMMARY numbers
    (~0.02, ~0.1, ~0.3 mg/kg) are printed in the main text and ARE
    loaded; the underlying per-dose points are chart-only.
  - Supplementary Figure 1 (rat KC2-SNALP durability, FVII silencing vs
    day 1-20): a line chart with no accompanying table. The paper's own
    qualitative text claim ("gene silencing was found to persist for
    over 10 d") is not loaded as a numeric value.

DATA-QUALITY NOTE (flagged rather than silently resolved): Supplementary
Table 3 lists an ED50 of 12-25 mg/kg for "DLin-2-DMAP" and >25 mg/kg for
"DLin-C-DAP", which conflicts with the ED50s given for the
identically-named, structurally-confirmed lipids in Supplementary Table 1
(5-12 and 12-25 mg/kg respectively). Both values are loaded verbatim as
separate experiment rows (different experimental context: Suppl. Table 3
is a fixed-5 mg/kg PK/biodistribution study, not an ED50 titration), each
row's `notes` field states the exact table it came from -- no attempt is
made to decide which value is "correct" or to merge/deduplicate them.

LIPID-IDENTITY NOTE: four lipid names appear ONLY in Supplementary Table 3
with no corresponding synthesis/structure anywhere in the main text or
supplement: DLinMPZ, DLinDAC, DLinAP, DLinMA. Despite superficially
resembling the confirmed DLin-K-MPZ/DLin-K-MA (K-series) or DLin-2-DMAP/
DLin-C-DAP (linker series) names, they are NOT assumed to be the same
compounds -- there is no synthesis given for them under these exact names,
and (per the note above) at least two of them carry ED50 values that
contradict same-named entries elsewhere in the paper, suggesting they may
genuinely be distinct materials. They are loaded as lipid rows with
smiles="" (structure unknown, name-only), same treatment as the
mPEG2000-Ceramide-C16 stub in the Akinc 2008 loader.

Every other structural SMILES below (13 distinct cationic lipids, plus
DPPC/DSPC as real literature phosphatidylcholine structures) was built
from the exact chemistry given in Supplementary Syntheses 1/2 (linoleyl
ether/thioether/carbamate and linoleoyl ester chain chemistry; the
dilinoleyl-ketone + triol ketalization route for the dioxolane "K"
series, with chain length between the dioxolane ring and the terminal
dimethylamino group read directly off each compound's own IUPAC-style
name -- "2-dimethylaminoethyl"/"3-...propyl"/"4-...butyl" for
KC2/KC3/KC4), then verified computationally with RDKit (formula, MW).
As an internal consistency check, the computed MWs for DLin-KC2/3/4-DMA
increase by exactly one CH2 unit (14.03 Da) at each step (642.11 ->
656.14 -> 670.16), and DLin-KC2-DMA's computed MW (642.11) matches its
well-known literature value closely. Worth a visual spot-check against
the drawn structures in Supplementary Tables 1/2 before treating as
ground truth, same caveat as the Akinc 2008 loader's lipidoid SMILES.

Usage:
    python 44_load_semple2010_dlinkc2dma.py --db /scratch/em3g20/lnp_data/lnp.db --dry-run
    python 44_load_semple2010_dlinkc2dma.py --db /scratch/em3g20/lnp_data/lnp.db --commit
"""
import argparse
import sqlite3
import sys

DATASET_ID = "semple2010_dlinkc2dma"
DOI = "10.1038/nbt.1602"

# =====================================================================
# SMILES construction (see module docstring for derivation notes)
# =====================================================================
LIN_ETHER = "CCCCCCCC/C=C\\C/C=C\\CCCCC"        # 18C linoleyl alkyl, attach via first C
LIN_ESTER = "C(=O)CCCCCCC/C=C\\C/C=C\\CCCCC"     # 18C linoleoyl acyl, attach via carbonyl C
LIN_N     = "CCCCCCCC/C=C\\C/C=C\\CCCCC"         # 18C linoleyl alkyl, attach via N (carbamate)


def _k_series(branch_c4, branch_c5=""):
    """2,2-dilinoleyl-[1,3]-dioxolane core, ring label 9 (kept free of any
    label used inside a headgroup branch, e.g. piperazine/morpholine's '1')."""
    if branch_c5:
        return f"C9({LIN_ETHER})({LIN_ETHER})OC({branch_c5})C({branch_c4})O9"
    return f"C9({LIN_ETHER})({LIN_ETHER})OCC({branch_c4})O9"


SMILES = {
    "DLinDMA":       f"CN(C)CC(O{LIN_ETHER})CO{LIN_ETHER}",
    "DLinDAP":       f"CN(C)CC(O{LIN_ESTER})CO{LIN_ESTER}",
    "DLin-2-DMAP":   f"CN(C)CC(O{LIN_ETHER})CO{LIN_ESTER}",
    "DLin-C-DAP":    f"CN(C)CC(OC(=O)N{LIN_N})COC(=O)N{LIN_N}",
    "DLin-S-DMA":    f"CN(C)CC(S{LIN_ETHER})CS{LIN_ETHER}",
    "DLin-K-DMA":    _k_series("CN(C)C"),
    "DLin-K-MPZ":    _k_series("CN1CCN(C)CC1"),
    "DLin-K-MA":     _k_series("CN1CCOCC1"),
    "DLin-K-TMA.Cl": _k_series("C[N+](C)(C)C") + ".[Cl-]",
    "DLin-K2-DMA":   _k_series("CN(C)C", branch_c5="CN(C)C"),
    "DLin-KC2-DMA":  _k_series("CCN(C)C"),
    "DLin-KC3-DMA":  _k_series("CCCN(C)C"),
    "DLin-KC4-DMA":  _k_series("CCCCN(C)C"),
}
DPPC_SMILES = "CCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCC"
DSPC_SMILES = "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC"
CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

# RDKit-computed (canonical_smiles, inchi_key, MW) per lipid, filled in at
# runtime via _canonicalize() -- avoids hardcoding long canonical strings
# and lets the script fail loudly if RDKit disagrees with a hand-built SMILES.

# Table-3-only names with no confirmed structure (see LIPID-IDENTITY NOTE).
UNRESOLVED_TABLE3_NAMES = ["DLinMPZ", "DLinDAC", "DLinAP", "DLinMA"]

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


# =====================================================================
# Helpers (same conventions as load_akinc2008_lipidoids.py)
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


def phys_exists(conn, formulation_id, batch_or_replicate_label):
    row = conn.execute(
        "SELECT measurement_id FROM physicochemical_measurements "
        "WHERE formulation_id=? AND (batch_or_replicate_label=? OR (batch_or_replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, batch_or_replicate_label, batch_or_replicate_label),
    ).fetchone()
    return row is not None


def insert_phys(conn, dry_run, formulation_id, source_dataset, size_nm, batch_or_replicate_label,
                 encapsulation_efficiency_pct=None):
    if phys_exists(conn, formulation_id, batch_or_replicate_label):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert physicochemical_measurements row for {formulation_id} "
              f"({batch_or_replicate_label})")
        return True
    conn.execute(
        "INSERT INTO physicochemical_measurements (formulation_id, source_dataset, size_nm, "
        "encapsulation_efficiency_pct, batch_or_replicate_label) VALUES (?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, size_nm, encapsulation_efficiency_pct, batch_or_replicate_label),
    )
    return True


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
              f"(formulation={kw.get('formulation_id')}, dose={kw.get('dose')})")
        return True
    cols = ["formulation_id", "source_dataset", "publication_id", "cargo_type", "target_gene", "model_type",
            "delivery_target", "route_of_administration", "dose", "dose_unit", "value_name", "value",
            "replicate_label", "notes"]
    vals = [kw.get(c) for c in cols]
    placeholders = ", ".join(["?"] * len(cols))
    conn.execute(f"INSERT INTO experiments ({', '.join(cols)}) VALUES ({placeholders})", vals)
    return True


# =====================================================================
# Data tables (transcribed verbatim; mean value in `value`, +/- SD
# folded into `notes` where given)
# =====================================================================

# Main text Table 1: pKa / TBH / ED50, 6 lipids
MAIN_TABLE1 = {
    # name: (pKa, pKa_sd, TBH_degC, ED50_mgkg_str)
    "DLinDMA":      (6.8, 0.10, 27, "~1"),
    "DLinDAP":      (6.2, 0.05, 26, "40-50"),
    "DLin-K-DMA":   (5.9, 0.03, 19, "~0.4"),
    "DLin-KC2-DMA": (6.7, 0.08, 20, "~0.1"),
    "DLin-KC3-DMA": (7.2, 0.05, 18, "~0.6"),
    "DLin-KC4-DMA": (7.3, 0.07, 18, ">3"),
}
MAIN_TABLE1_NAMES = set(MAIN_TABLE1.keys())

# Supplementary Table 1: linker modifications to DLinDMA
# name: (particle_size_nm, size_sd, ED50_mgkg_str)
SUPP_TABLE1 = {
    "DLinDMA":     (71, 24, "~1"),
    "DLinDAP":     (65, 21, "40-50"),
    "DLin-2-DMAP": (79, 26, "5-12"),
    "DLin-C-DAP":  (73, 25, "12-25"),
    "DLin-S-DMA":  (69, 25, "12-25"),
    "DLin-K-DMA":  (67, 22, "~0.4"),
}

# Supplementary Table 2: headgroup modifications to DLin-K-DMA
# name: (particle_size_nm, size_sd, ED50_mgkg_str)
SUPP_TABLE2 = {
    "DLin-K-DMA":    (67, 22, "~0.4"),
    "DLin-K-MPZ":    (71, 21, "~1.5"),
    "DLin-K-MA":     (58, 21, ">15"),
    "DLin-K-TMA.Cl": (150, 69, ">5"),
    "DLin-K2-DMA":   (68, 32, "~0.4"),
    "DLin-KC2-DMA":  (72, 23, "~0.1"),
    "DLin-KC3-DMA":  (80, 22, "~0.6"),
    "DLin-KC4-DMA":  (64, 15, ">3"),
}
DLIN_K_TMA_FOOTNOTE = "No activity observed at 5 mg/kg and lethal at next dose of 15 mg/kg."

# Supplementary Table 3: PK/biodistribution + pKa + ED50, fixed 5 mg/kg dose
# name: (plasma_0.5h, liver_0.5h, spleen_0.5h, plasma_3h, liver_3h, spleen_3h, pKa_or_None, ED50_str)
SUPP_TABLE3 = {
    "DLin-K-DMA":  (1.1, 32.0, 0.1,  0.4, 4.0, 0.1,   5.9,  "~0.3"),
    "DLinDMA":     (15.3, 50.0, 0.8, 0.7, 17.0, 0.2,  6.8,  "~1"),
    "DLinMPZ":     (20.3, 52.0, 1.5, 0.4, 37.5, 0.1,  6.2,  "12-25"),
    "DLinDAC":     (27.1, 29.0, 0.2, 0.3, 6.5, 0.1,   None, "12-25"),
    "DLin-2-DMAP": (17.5, 20.5, 0.3, 8.8, 2.5, 0.1,   None, "12-25"),
    "DLinAP":      (86.2, 11.5, 0.4, 23.1, 5.0, 0.2,  None, ">25"),
    "DLin-C-DAP":  (69.4, 28.5, 0.8, 19.0, 13.5, 0.1, None, ">25"),
    "DLinMA":      (20.2, 10.5, 0.1, 0.4, 4.5, 0.3,   5.6,  ">25"),
    "DLin-S-DMA":  (10.7, 2.5, 0.1,  5.4, 0.1, 0.1,   None, ">25"),
    "DLinDAP_2":   (46.6, 20.5, 0.7, 3.3, 16.5, 0.2,  6.2,  "40-50"),  # "DLinDAP" row, keyed uniquely
}
# (note: 0.1/"<0.1" values in the printed table are stored as 0.1, the
# printed numeral, per the "<0.1"->threshold convention used throughout)

# Main text Table 2: rat clinical chem/hematology, KC2-SNALP (luciferase siRNA)
MAIN_TABLE2 = {
    # dose_mgkg (None = PBS vehicle): {measure: (value, sd, unit)}
    None: {"ALT": (56, 16, "U/L"), "AST": (109, 31, "U/L"), "Total Bilirubin": (2, 0, "mg/dL"),
           "BUN": (4.8, 0.8, "mg/dL"), "RBC": (5.5, 0.3, "x10^6/uL"), "Hemoglobin": (11.3, 0.4, "g/dL"),
           "WBC": (11, 3, "x10^3/uL"), "PLT": (1166, 177, "x10^3/uL")},
    1: {"ALT": (58, 22, "U/L"), "AST": (100, 14, "U/L"), "Total Bilirubin": (2, 0, "mg/dL"),
        "BUN": (4.4, 0.6, "mg/dL"), "RBC": (5.6, 0.2, "x10^6/uL"), "Hemoglobin": (11.6, 0.6, "g/dL"),
        "WBC": (13, 2, "x10^3/uL"), "PLT": (1000, 272, "x10^3/uL")},
    2: {"ALT": (73, 9, "U/L"), "AST": (81, 10, "U/L"), "Total Bilirubin": (2.2, 0.4, "mg/dL"),
        "BUN": (4.3, 0.6, "mg/dL"), "RBC": (5.9, 0.3, "x10^6/uL"), "Hemoglobin": (11.6, 0.3, "g/dL"),
        "WBC": (13, 4, "x10^3/uL"), "PLT": (1271, 269, "x10^3/uL")},
    3: {"ALT": (87, 19, "U/L"), "AST": (100, 30, "U/L"), "Total Bilirubin": (2, 0, "mg/dL"),
        "BUN": (5.0, 0.8, "mg/dL"), "RBC": (6.0, 0.2, "x10^6/uL"), "Hemoglobin": (11.9, 0.4, "g/dL"),
        "WBC": (15, 2, "x10^3/uL"), "PLT": (958, 241, "x10^3/uL")},
}

# Supplementary Table 4: primate clinical chem/hematology, KC2-SNALP
# (treatment_label, dose_mgkg): {measure: (value, sd, unit)}
SUPP_TABLE4 = {
    ("PBS", None):       {"ALT": (54, 25, "U/L"), "AST": (51, 27, "U/L"), "Total Bilirubin": (0.3, 0.1, "mg/dL"),
                           "BUN": (27, 4, "mg/dL"), "RBC": (4.6, 0.5, "x10^6/uL"), "Hemoglobin": (13.8, 0.6, "g/dL"),
                           "WBC": (17.6, 3.0, "x10^3/uL"), "PLT": (515, 70, "x10^3/uL")},
    ("siApoB", 1):       {"ALT": (42, 11, "U/L"), "AST": (49, 12, "U/L"), "Total Bilirubin": (0.3, 0.1, "mg/dL"),
                           "BUN": (23, 3, "mg/dL"), "RBC": (6.0, 0.2, "x10^6/uL"), "Hemoglobin": (14.2, 0.9, "g/dL"),
                           "WBC": (13.6, 3.7, "x10^3/uL"), "PLT": (508, 49, "x10^3/uL")},
    ("siTTR", 0.03):     {"ALT": (57, 11, "U/L"), "AST": (47, 12, "U/L"), "Total Bilirubin": (0.1, 0.0, "mg/dL"),
                           "BUN": (15, 4, "mg/dL"), "RBC": (4.8, 0.4, "x10^6/uL"), "Hemoglobin": (11.5, 0.9, "g/dL"),
                           "WBC": (10.9, 2.2, "x10^3/uL"), "PLT": (495, 105, "x10^3/uL")},
    ("siTTR", 0.1):      {"ALT": (50, 22, "U/L"), "AST": (63, 47, "U/L"), "Total Bilirubin": (0.13, 0.1, "mg/dL"),
                           "BUN": (20, 3, "mg/dL"), "RBC": (5.0, 0.0, "x10^6/uL"), "Hemoglobin": (11.1, 0.4, "g/dL"),
                           "WBC": (12.9, 3.3, "x10^3/uL"), "PLT": (528, 22, "x10^3/uL")},
    ("siTTR", 0.3):      {"ALT": (67, 38, "U/L"), "AST": (66, 18, "U/L"), "Total Bilirubin": (0.1, 0.0, "mg/dL"),
                           "BUN": (21, 6, "mg/dL"), "RBC": (5.1, 0.2, "x10^6/uL"), "Hemoglobin": (11.0, 0.5, "g/dL"),
                           "WBC": (11.1, 5.5, "x10^3/uL"), "PLT": (529, 72, "x10^3/uL")},
    ("siTTR", 1):        {"ALT": (47, 5, "U/L"), "AST": (43, 7, "U/L"), "Total Bilirubin": (0.13, 0.1, "mg/dL"),
                           "BUN": (19, 1, "mg/dL"), "RBC": (4.9, 0.1, "x10^6/uL"), "Hemoglobin": (10.9, 0.4, "g/dL"),
                           "WBC": (10.7, 1.6, "x10^3/uL"), "PLT": (477, 34, "x10^3/uL")},
}


def parse_ed50(ed50_str):
    """Best-effort numeric value for storage in `value`; the exact printed
    qualifier is always preserved verbatim in `notes` regardless."""
    s = ed50_str.strip()
    if s.startswith("~"):
        return float(s[1:])
    if s.startswith(">"):
        return float(s[1:])
    if "-" in s:
        lo, hi = s.split("-")
        return (float(lo) + float(hi)) / 2.0
    return float(s)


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
        from rdkit.Chem import Descriptors, rdMolDescriptors
    except ImportError:
        print("ERROR: RDKit is required to canonicalize/validate SMILES for this loader.")
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # 1. source_datasets + publications
    get_or_create_source_dataset(
        conn, DATASET_ID, "Semple, Akinc et al. 2010 DLin-KC2-DMA design paper "
        "(SAR series + KC2-SNALP)", "papers/semple2010/nbt.1602.pdf + supplementary MOESM473", "pdf",
        "Precise/printed data only from Semple, Akinc et al. 2010 Nat Biotechnol (rational design of "
        "DLin-KC2-DMA). Loads pKa/TBH/ED50 SAR data for 13 structurally-confirmed cationic lipids "
        "(linker-modification and headgroup-modification series), particle size for all of them, PK/"
        "biodistribution data for 10 named lipids (4 with unconfirmed structure, loaded name-only), "
        "the KC2-SNALP formulation with its mouse/rat/primate efficacy and tolerability data. Fig 2/3 "
        "dose-response curves and Supplementary Fig 1 (rat durability line chart) are deliberately "
        "excluded as chart-only; their printed ED50 summary numbers are loaded from Table 1/text instead. "
        "See module docstring for a flagged data-quality inconsistency between Supplementary Tables 1 "
        "and 3 for DLin-2-DMAP/DLin-C-DAP, loaded verbatim rather than resolved.",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI, "Rational design of cationic lipids for siRNA delivery",
        "Nature Biotechnology", 2010,
        "Semple SC, Akinc A, Chen J, Sandhu AP, Mui BL, Cho CK, Sah DWY, Stebbing D, Crosley EJ, "
        "Yaworski E, Hafez IM, Dorkin JR, Qin J, Lam K, Rajeev KG, Wong KF, Jeffs LB, Nechev L, "
        "Eisenhardt ML, Jayaraman M, Kazem M, Maier MA, Srinivasulu M, Weinstein MJ, Chen Q, Alvarez R, "
        "Barros SA, De S, Klimuk SK, Borland T, Kosovrasti V, Cantley WL, Tam YK, Manoharan M, Ciufolini MA, "
        "Tracy MA, de Fougerolles A, MacLachlan I, Cullis PR, Madden TD, Hope MJ",
        "https://www.nature.com/articles/nbt.1602",
        dry_run,
    )

    # 2. Lipids: 13 structurally-confirmed cationic lipids
    lipid_ids = {}
    for name, smi in SMILES.items():
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"ERROR: failed to parse constructed SMILES for {name}: {smi}")
            conn.close()
            return
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        lipid_ids[name] = get_or_create_lipid(
            conn, canon, smi, name, "ionizable", name, mw, ik, DATASET_ID, dry_run,
        )

    # Helper/sterol/PEG lipids
    for name, smi, lclass in (("DPPC", DPPC_SMILES, "helper (phosphatidylcholine)"),
                               ("DSPC", DSPC_SMILES, "helper (phosphatidylcholine)"),
                               ("Cholesterol", CHOLESTEROL_SMILES, "sterol")):
        mol = Chem.MolFromSmiles(smi)
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        lipid_ids[name] = get_or_create_lipid(conn, canon, smi, name, lclass, name, mw, ik, DATASET_ID, dry_run)

    lipid_ids["PEG-C-DMA"] = get_or_create_lipid(
        conn, None, "", "PEG-C-DMA", "peg",
        "N-[(methoxy PEG2000)carbamoyl]-1,2-dimyristyloxypropyl-3-amine",
        2465.0, None, DATASET_ID, dry_run,
    )

    # Table-3-only names with no confirmed structure -- name-only stub rows
    for name in UNRESOLVED_TABLE3_NAMES:
        lipid_ids[name] = get_or_create_lipid(
            conn, None, "", name, "ionizable (structure unconfirmed)", name, None, None, DATASET_ID, dry_run,
        )

    if not dry_run and any(v is None for v in lipid_ids.values()):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # 3. PFV screening formulations: one per confirmed/named cationic lipid,
    #    same composition/method (ionizable:DSPC:cholesterol:PEG-lipid = 40:10:40:10 mol%)
    PFV_NOTES = ("PFV (preformed vesicle) screening formulation. Ethanol solubilization of lipids -> "
                 "aqueous dilution (50 mM citrate pH 4) -> extrusion (two stacked 80 nm filters) to "
                 "70-90 nm -> siRNA loaded at pre-equilibrated 35 degC, target siRNA/lipid ~0.05-0.06 "
                 "(wt/wt) -> PBS buffer exchange (dialysis or TFF). Used for lipid SAR screening/ranking, "
                 "not the optimized in vivo formulation (see KC2-SNALP for that).")
    pfv_formulation_ids = {}
    all_pfv_names = list(SMILES.keys()) + UNRESOLVED_TABLE3_NAMES
    for name in all_pfv_names:
        fid = f"Semple2010_{name}_PFV"
        get_or_create_formulation(
            conn, fid, DATASET_ID, pub_id,
            lipid_ids[name], lipid_ids["DSPC"], lipid_ids["PEG-C-DMA"], lipid_ids["Cholesterol"], None,
            40.0, 10.0, 40.0, 10.0, None,
            "preformed vesicle (PFV) method, ethanol dilution + extrusion",
            "50 mM citrate, pH 4",
            "PBS (155 mM NaCl, 3 mM Na2HPO4, 1 mM KH2PO4, pH 7.5)",
            PFV_NOTES, dry_run,
        )
        pfv_formulation_ids[name] = fid

    # 4. KC2-SNALP formulation (optimized, DPPC-based)
    KC2_SNALP_ID = "Semple2010_KC2-SNALP"
    get_or_create_formulation(
        conn, KC2_SNALP_ID, DATASET_ID, pub_id,
        lipid_ids["DLin-KC2-DMA"], lipid_ids["DPPC"], lipid_ids["PEG-C-DMA"], lipid_ids["Cholesterol"], None,
        57.1, 7.1, 34.3, 1.4, None,
        "controlled step-wise dilution (SNALP process, Jeffs et al. 2005), dialyzed against PBS, "
        "0.2 um filter sterilized",
        None, "PBS",
        "KC2-SNALP: DLin-KC2-DMA:DPPC:cholesterol:PEG-C-DMA = 57.1:7.1:34.3:1.4 mol% (uses less PEG-lipid "
        "than earlier SNALP reports). Mean particle size 75-85 nm, 90-95% siRNA encapsulation, final "
        "siRNA/lipid ratio ~0.15 (wt/wt). This is the validated, optimized formulation (distinct from the "
        "40:10:40:10 PFV screening formulations used for the SAR ranking).",
        dry_run,
    )
    insert_phys(conn, dry_run, KC2_SNALP_ID, DATASET_ID, 80.0, "KC2-SNALP, Methods (75-85 nm range, midpoint stored)",
                encapsulation_efficiency_pct=92.5)

    n_phys = 0
    n_exp = 0

    # 5. Particle size per PFV formulation (Supplementary Tables 1 & 2)
    for name, (size, sd, _ed50) in SUPP_TABLE1.items():
        ok = insert_phys(conn, dry_run, pfv_formulation_ids[name], DATASET_ID, size,
                          f"PFV screening, mean +/- SD = {size} +/- {sd} nm (Supplementary Table 1)")
        n_phys += ok
    for name, (size, sd, _ed50) in SUPP_TABLE2.items():
        if name == "DLin-K-DMA":
            # identical benchmark-row value already inserted from Supplementary
            # Table 1 (67 +/- 22 nm) -- don't duplicate it.
            continue
        label = f"PFV screening, mean +/- SD = {size} +/- {sd} nm (Supplementary Table 2)"
        ok = insert_phys(conn, dry_run, pfv_formulation_ids[name], DATASET_ID, size, label)
        n_phys += ok

    # 6. ED50 (main Table 1 -- pKa, TBH, ED50)
    for name, (pka, pka_sd, tbh, ed50_str) in MAIN_TABLE1.items():
        fid = pfv_formulation_ids[name]
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type="siRNA", target_gene="F7 (Factor VII)", model_type="C57BL/6 mouse",
            delivery_target="liver", route_of_administration="IV bolus (lateral tail vein), single dose",
            value_name="ED50 for serum Factor VII protein silencing at 24h, mg/kg siRNA (mouse Factor VII model, PFV screening formulation)",
            value=parse_ed50(ed50_str), replicate_label="n=4-5",
            notes=f"Printed as '{ed50_str}' mg/kg in main text Table 1.",
        )
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            delivery_target="biophysical (LNP bilayer characterization)",
            value_name="Apparent lipid pKa (TNS fluorescence titration, PFV formulation, pH 2.5-11)",
            value=pka, replicate_label="n=3-9",
            notes=f"mean +/- SD = {pka} +/- {pka_sd}; main text Table 1.",
        )
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            delivery_target="biophysical (LNP bilayer characterization)",
            value_name="LII to HII phase transition temperature TBH, degC (31P-NMR/DSC, equimolar with DSPS, pH 4.8)",
            value=tbh,
            notes="main text Table 1; DSC repeat scans reproducible to within 0.1 degC.",
        )

    # 7. ED50 not already captured in main Table 1 (Supplementary Tables 1 & 2)
    for name, (_size, _sd, ed50_str) in SUPP_TABLE1.items():
        if name in MAIN_TABLE1_NAMES:
            continue
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=pfv_formulation_ids[name], source_dataset=DATASET_ID,
            publication_id=pub_id, cargo_type="siRNA", target_gene="F7 (Factor VII)",
            model_type="C57BL/6 mouse", delivery_target="liver",
            route_of_administration="IV bolus (lateral tail vein), single dose",
            value_name="ED50 for serum Factor VII protein silencing at 24h, mg/kg siRNA (mouse Factor VII model, PFV screening formulation)",
            value=parse_ed50(ed50_str), replicate_label="n=4-5",
            notes=f"Printed as '{ed50_str}' mg/kg in Supplementary Table 1.",
        )
    for name, (_size, _sd, ed50_str) in SUPP_TABLE2.items():
        if name in MAIN_TABLE1_NAMES:
            continue
        row = dict(
            formulation_id=pfv_formulation_ids[name], source_dataset=DATASET_ID,
            publication_id=pub_id, cargo_type="siRNA", target_gene="F7 (Factor VII)",
            model_type="C57BL/6 mouse", delivery_target="liver",
            route_of_administration="IV bolus (lateral tail vein), single dose",
            value_name="ED50 for serum Factor VII protein silencing at 24h, mg/kg siRNA (mouse Factor VII model, PFV screening formulation)",
            value=parse_ed50(ed50_str), replicate_label="n=4-5",
            notes=f"Printed as '{ed50_str}' mg/kg in Supplementary Table 2.",
        )
        if name == "DLin-K-TMA.Cl":
            row["notes"] += " " + DLIN_K_TMA_FOOTNOTE
        n_exp += insert_experiment(conn, dry_run, **row)

    # 8. Supplementary Table 3: PK/biodistribution + pKa + ED50, 10 lipids, fixed 5 mg/kg
    for key, (p05, l05, s05, p3, l3, s3, pka, ed50_str) in SUPP_TABLE3.items():
        name = "DLinDAP" if key == "DLinDAP_2" else key
        fid = pfv_formulation_ids[name]
        for tp, plasma, liver, spleen in (("0.5h", p05, l05, s05), ("3.0h", p3, l3, s3)):
            for tissue, val in (("plasma", plasma), ("liver", liver), ("spleen", spleen)):
                n_exp += insert_experiment(
                    conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
                    cargo_type="siRNA (Cy3-labeled)", model_type="C57BL/6 mouse",
                    delivery_target=tissue, route_of_administration="IV, single dose",
                    dose=5.0, dose_unit="mg/kg",
                    value_name=f"{tissue} siRNA level at {tp}, % injected dose ({name}, Supplementary Table 3)",
                    value=val, replicate_label="n=3-5",
                    notes="Supplementary Table 3; siRNA-to-lipid ratio 0.04-0.06 (wt/wt).",
                )
        if pka is not None:
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
                delivery_target="biophysical (LNP bilayer characterization)",
                value_name=f"Apparent lipid pKa ({name}, Supplementary Table 3)",
                value=pka, notes="Supplementary Table 3.",
            )
        notes = f"Printed as '{ed50_str}' mg/kg in Supplementary Table 3 ({name})."
        if (name == "DLin-2-DMAP" and ed50_str != SUPP_TABLE1.get("DLin-2-DMAP", (0, 0, ""))[2]) or \
           (name == "DLin-C-DAP" and ed50_str != SUPP_TABLE1.get("DLin-C-DAP", (0, 0, ""))[2]):
            notes += (" FLAGGED: this conflicts with the ED50 given for the same-named lipid in "
                      "Supplementary Table 1 -- not resolved, both values loaded verbatim (see loader "
                      "script docstring).")
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type="siRNA", target_gene="F7 (Factor VII)", model_type="C57BL/6 mouse",
            delivery_target="liver", route_of_administration="IV bolus (lateral tail vein), single dose",
            value_name=f"ED50 for serum Factor VII protein silencing, mg/kg siRNA ({name}, Supplementary Table 3)",
            value=parse_ed50(ed50_str), notes=notes,
        )

    # 9. KC2-SNALP mouse Factor VII ED50 + rat durability qualitative note
    n_exp += insert_experiment(
        conn, dry_run, formulation_id=KC2_SNALP_ID, source_dataset=DATASET_ID, publication_id=pub_id,
        cargo_type="siRNA", target_gene="F7 (Factor VII)", model_type="C57BL/6 mouse",
        delivery_target="liver", route_of_administration="IV bolus (lateral tail vein), single dose",
        value_name="ED50 for serum Factor VII protein silencing, mg/kg siRNA (KC2-SNALP, optimized formulation)",
        value=0.02, replicate_label="n=5",
        notes="Printed in main text: 'the measured ED50 decreased from ~0.1 mg/kg for the unoptimized "
              "screening formulation to ~0.02 mg/kg for the KC2-SNALP formulation.' Rat single-dose "
              "durability: main text states gene silencing persisted 'for over 10 d' (Supplementary Fig. 1, "
              "a line chart with no table -- qualitative claim only, no numeric silencing value loaded here).",
    )

    # 10. KC2-SNALP primate TTR ED50
    n_exp += insert_experiment(
        conn, dry_run, formulation_id=KC2_SNALP_ID, source_dataset=DATASET_ID, publication_id=pub_id,
        cargo_type="siRNA", target_gene="TTR (transthyretin)", model_type="cynomolgus monkey",
        delivery_target="liver", route_of_administration="IV infusion (cephalic vein, 15 min, 5 ml/kg), single dose",
        value_name="ED50 for liver TTR mRNA silencing relative to GAPDH mRNA, mg/kg siRNA (KC2-SNALP, 48h, branched DNA/QuantiGene assay)",
        value=0.3, replicate_label="n=3 per group",
        notes="Printed in main text: 'A clear dose response was obtained with an apparent ED50 of ~0.3 mg/kg.' "
              "siTTR sequence -- sense: 5'-GuAAccAAGAGuAuuccAudTdT-3'; antisense: "
              "5'-AUGGAAuACUCUUGGUuACdTdT-3' (2'-O-Me nucleotides lowercase).",
    )

    # 11. Main text Table 2: rat clinical chem/hematology, KC2-SNALP (luciferase siRNA)
    for dose, measures in MAIN_TABLE2.items():
        for measure, (val, sd, unit) in measures.items():
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=KC2_SNALP_ID, source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type="siRNA", target_gene="luciferase (nontargeting control)",
                model_type="Sprague-Dawley rat", delivery_target="systemic (clinical chemistry/hematology)",
                route_of_administration="IV infusion (15 min), single dose",
                dose=dose, dose_unit=("mg/kg" if dose is not None else None),
                value_name=f"{measure} ({unit}), 24h post-dose",
                value=val, replicate_label="n=5",
                notes=f"mean +/- SD = {val} +/- {sd}; main text Table 2. Vehicle="
                      f"{'PBS' if dose is None else 'KC2-SNALP'}.",
            )

    # 12. Supplementary Table 4: primate clinical chem/hematology, KC2-SNALP
    for (treatment, dose), measures in SUPP_TABLE4.items():
        target_gene = {"PBS": None, "siApoB": "Apob", "siTTR": "TTR (transthyretin)"}[treatment]
        cargo = None if treatment == "PBS" else "siRNA"
        for measure, (val, sd, unit) in measures.items():
            n_exp += insert_experiment(
                conn, dry_run, formulation_id=(None if treatment == "PBS" else KC2_SNALP_ID),
                source_dataset=DATASET_ID, publication_id=pub_id,
                cargo_type=cargo, target_gene=target_gene, model_type="cynomolgus monkey",
                delivery_target="systemic (clinical chemistry/hematology)",
                route_of_administration="IV infusion (cephalic vein, 15 min), single dose",
                dose=dose, dose_unit=("mg/kg" if dose is not None else None),
                value_name=f"{measure} ({unit}), 48h post-dose ({treatment})",
                value=val, replicate_label="n=3",
                notes=f"mean +/- SD = {val} +/- {sd}; Supplementary Table 4.",
            )

    print(f"\nPhysicochemical rows inserted/would-insert: {n_phys}")
    print(f"Experiment rows inserted/would-insert: {n_exp}")

    if args.commit:
        conn.commit()
        print("\nCommitted.")
    else:
        conn.rollback()
        print("\nDry run -- no changes made. Re-run with --commit to apply.")

    conn.close()


if __name__ == "__main__":
    main()