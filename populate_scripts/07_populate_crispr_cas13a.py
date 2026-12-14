#!/usr/bin/env python3
"""
Load the CRISPR-Cas13a bacterial-delivery LNP formulation dataset into
the unified LNP SQLite schema.

Source: Kim et al., "Lipid Nanoparticle-Mediated CRISPR-Cas13a Delivery
for the Control of Bacterial Infection", Advanced Healthcare Materials,
2025. https://doi.org/10.1002/adhm.202403281

Usage:
    python3 07_populate_crispr_cas13a.py \
        --db /scratch/em3g20/lnp_data/lnp.db \
        --csv /home/em3g20/lnp/data/lnp_formulations_crispr.csv

Notes on fit to the schema
---------------------------
This dataset gives lipid *codes/names* only - no SMILES. So lipids are
looked up/created by name rather than by canonical SMILES:
  - First tries to match an existing `lipids` row by case-insensitive
    common_name (so e.g. a "DOPE" row already loaded from LNP Atlas
    with a real SMILES will be reused here rather than duplicated).
  - If no match, inserts a new lipid row with a placeholder in `smiles`
    (schema has smiles NOT NULL - see fix note below) and the
    lipid_code/common_name recorded, so it's at least present and can
    be enriched with a real SMILES later (see the accompanying
    `find_lipid_structures.py` helper).
  - FIX (was: sqlite3.IntegrityError: NOT NULL constraint failed:
    lipids.smiles): the schema's `lipids.smiles` column is NOT NULL,
    but this dataset has no SMILES for most lipids. Rather than leaving
    smiles=NULL, unresolved lipids get a clearly-marked placeholder
    string "UNKNOWN:<name or code>" so it's obviously not a real
    structure if queried later, while still satisfying the constraint.
  - Cationic lipid has no dedicated FK column in `formulations`, so it
    is stored via `fifth_component_lipid_id` (lipid_class='cationic'),
    with `fifth_component_mol_pct` = mol_cationic.
  - `cargo_to_ionizable_wt_ratio` is stored in
    `cationic_lipid_to_cargo_wt_ratio` as the closest existing field
    (this schema field predates the ionizable/cationic naming split
    common in the field; treat it as "lipid:cargo wt ratio" here).
  - `pH` and the raw `mol_percent_raw` string are kept in
    `formulations.notes` as JSON since there's no dedicated pH column.
  - `cargo` (plasmid identity) and `plasmid_ug` go into `experiments`
    (cargo_type / dose+dose_unit).
"""

import argparse
import csv
import json
import sqlite3
import sys
from pathlib import Path

DATASET_ID = "crispr_cas13a_lnp"
DATASET_NAME = "LNP-Mediated CRISPR-Cas13a Bacterial Delivery Dataset"
DATASET_URL = "https://advanced.onlinelibrary.wiley.com/doi/10.1002/adhm.202403281"
PAPER_DOI = "10.1002/adhm.202403281"
PAPER_TITLE = "Lipid Nanoparticle-Mediated CRISPR-Cas13a Delivery for the Control of Bacterial Infection"


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def detect_encoding(csv_path):
    raw = csv_path.read_bytes()
    for enc in ("utf-8", "cp1252"):
        try:
            raw.decode(enc)
            return enc
        except UnicodeDecodeError:
            continue
    return "latin-1"


def parse_float(val):
    if val is None:
        return None
    val = val.strip()
    if val == "" or val.upper() == "NA":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def clean_str(val):
    val = (val or "").strip()
    if val == "" or val.upper() == "NA":
        return None
    return val


def get_or_create_lipid_by_name(cur, lipid_code, lipid_name, lipid_class, source_dataset):
    """No SMILES available in this dataset - match/create by name.
    Tries common_name match first (case-insensitive), then lipid_code."""
    lipid_code = clean_str(lipid_code)
    lipid_name = clean_str(lipid_name)
    if not lipid_code and not lipid_name:
        return None

    if lipid_name:
        cur.execute(
            "SELECT lipid_id FROM lipids WHERE LOWER(common_name) = LOWER(?)",
            (lipid_name,),
        )
        row = cur.fetchone()
        if row:
            return row[0]

    if lipid_code:
        cur.execute(
            "SELECT lipid_id FROM lipids WHERE LOWER(lipid_code) = LOWER(?)",
            (lipid_code,),
        )
        row = cur.fetchone()
        if row:
            return row[0]

    # schema has `smiles NOT NULL` - use a clearly-marked placeholder
    # rather than a real SMILES for lipids we only know by name/code.
    placeholder_smiles = f"UNKNOWN:{lipid_name or lipid_code}"
    cur.execute(
        """
        INSERT INTO lipids (
            smiles, canonical_smiles, lipid_class, common_name,
            lipid_code, source_dataset
        ) VALUES (?, NULL, ?, ?, ?, ?)
        """,
        (placeholder_smiles, lipid_class, lipid_name, lipid_code, source_dataset),
    )
    return cur.lastrowid


def get_or_create_publication(cur):
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PAPER_DOI,))
    row = cur.fetchone()
    if row:
        return row[0]
    cur.execute(
        """
        INSERT INTO publications (doi, title, journal, year, url)
        VALUES (?, ?, ?, ?, ?)
        """,
        (PAPER_DOI, PAPER_TITLE, "Advanced Healthcare Materials", 2025, DATASET_URL),
    )
    return cur.lastrowid


def register_source_dataset(cur, csv_path, n_records):
    cur.execute(
        """
        INSERT INTO source_datasets (
            dataset_id, dataset_name, source_url, local_path,
            file_format, description, n_records
        ) VALUES (?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(dataset_id) DO UPDATE SET
            n_records = excluded.n_records,
            local_path = excluded.local_path
        """,
        (
            DATASET_ID,
            DATASET_NAME,
            DATASET_URL,
            str(csv_path),
            "csv",
            "511 LNP formulations screened for plasmid delivery into "
            "Gram-negative bacteria (E. coli), varying ionizable/cationic, "
            "helper, and PEG lipids.",
            n_records,
        ),
    )


# ---------------------------------------------------------------------
# Row loader
# ---------------------------------------------------------------------

def load_row(cur, row, row_num, pub_id):
    formulation_id = clean_str(row.get("code"))
    if not formulation_id:
        print(f"[skip] row {row_num}: missing code", file=sys.stderr)
        return

    ionizable_id = get_or_create_lipid_by_name(
        cur, row.get("ionizable_lipid_code"), row.get("ionizable_lipid_name"),
        "ionizable", DATASET_ID,
    )
    cationic_id = get_or_create_lipid_by_name(
        cur, row.get("cationic_lipid_code"), row.get("cationic_lipid_name"),
        "cationic", DATASET_ID,
    )
    helper_id = get_or_create_lipid_by_name(
        cur, row.get("helper_lipid_code"), row.get("helper_lipid_name"),
        "helper", DATASET_ID,
    )
    peg_id = get_or_create_lipid_by_name(
        cur, row.get("peg_lipid_code"), row.get("peg_lipid_name"),
        "peg", DATASET_ID,
    )

    notes_blob = json.dumps({
        "pH": parse_float(row.get("pH")),
        "mol_percent_raw": clean_str(row.get("mol_percent_raw")),
    })

    cur.execute(
        """
        INSERT INTO formulations (
            formulation_id, source_dataset, publication_id,
            ionizable_lipid_id, helper_lipid_id, peg_lipid_id,
            fifth_component_lipid_id,
            ionizable_mol_pct, helper_mol_pct, peg_mol_pct,
            fifth_component_mol_pct,
            cationic_lipid_to_cargo_wt_ratio,
            notes
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT(formulation_id) DO NOTHING
        """,
        (
            formulation_id, DATASET_ID, pub_id,
            ionizable_id, helper_id, peg_id, cationic_id,
            parse_float(row.get("mol_ionizable")),
            parse_float(row.get("mol_helper")),
            parse_float(row.get("mol_peg")),
            parse_float(row.get("mol_cationic")),
            parse_float(row.get("cargo_to_ionizable_wt_ratio")),
            notes_blob,
        ),
    )

    cargo = clean_str(row.get("cargo"))
    plasmid_ug = parse_float(row.get("plasmid_ug"))
    if cargo is not None or plasmid_ug is not None:
        cur.execute(
            """
            INSERT INTO experiments (
                formulation_id, source_dataset, publication_id,
                cargo_type, dose, dose_unit
            ) VALUES (?, ?, ?, ?, ?, ?)
            """,
            (
                formulation_id, DATASET_ID, pub_id,
                cargo, plasmid_ug, "ug" if plasmid_ug is not None else None,
            ),
        )


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db (SQLite)")
    ap.add_argument("--csv", required=True, help="Path to lnp_formulations_crispr.csv")
    args = ap.parse_args()

    db_path = Path(args.db)
    csv_path = Path(args.csv)

    if not csv_path.exists():
        sys.exit(f"CSV not found: {csv_path}")
    if not db_path.exists():
        sys.exit(
            f"DB not found: {db_path}\n"
            f"Create it first by applying your schema, e.g.:\n"
            f"  sqlite3 {db_path} < unified_lnp_schema.sql"
        )

    encoding = detect_encoding(csv_path)
    print(f"[info] reading CSV as {encoding}")
    with open(csv_path, newline="", encoding=encoding, errors="replace") as f:
        rows = list(csv.DictReader(f))

    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA foreign_keys = ON")
    cur = conn.cursor()

    try:
        register_source_dataset(cur, csv_path, len(rows))
        pub_id = get_or_create_publication(cur)
        for i, row in enumerate(rows, start=1):
            load_row(cur, row, i, pub_id)
        conn.commit()
    except Exception:
        conn.rollback()
        raise
    finally:
        conn.close()

    print(f"Loaded {len(rows)} CRISPR-Cas13a LNP rows into {db_path}")


if __name__ == "__main__":
    main()