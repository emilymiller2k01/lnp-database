#!/usr/bin/env python3
"""
16_populate_sort_lnp.py

Loads the SORT (Selective ORgan Targeting) LNP dataset from
Cheng et al. 2020, Nat Nanotechnol (doi:10.1038/s41565-020-0669-6)
into the unified LNP database.

Sources three CSVs (built from the paper's Supplementary Fig. 1a,
Supplementary Fig. 4c, Supplementary Table 1, Fig. 3e, Fig. 4):
    - lipids.csv              -> lipids table
    - sort_formulations.csv   -> formulations table
    - sort_experiments.csv    -> experiments table

Conventions matched to your existing 08_-15_ scripts:
    - get_or_create_lipid_id() with common_name/lipid_code alias lookup
    - ALTER TABLE for any missing columns (idempotent)
    - INSERT OR IGNORE for idempotent re-runs
    - safe_float() for numeric parsing
    - --db / --csv-dir argparse args
    - checkpoint file: <db>.checkpoint.json, namespaced phase names

    python 25_populate_sort_lnp.py --db /home/em3g20/lnp/lnp.db --csv-dir /iridisfs/home/em3g20/lnp/sort_data

NOTE ON SMILES: most lipids.csv entries use UNKNOWN:<name> placeholders
(consistent with your lipids.smiles NOT NULL convention). Before treating
this as a finished load, swap in verified canonical SMILES (PubChem/Avanti)
for DOTAP, DSPC, DLin-MC3-DMA, DODAP, 18PA, etc. and re-run RDKit
canonicalization -- I did not fabricate structures for lipids I wasn't
certain of, per your data-quality conventions for this project.
"""

import argparse
import csv
import json
import os
import sqlite3
import sys


def safe_float(val):
    if val is None:
        return None
    val = str(val).strip()
    if val == "" or val.upper() in ("NA", "N/A", "NULL"):
        return None
    try:
        return float(val)
    except ValueError:
        return None


def load_checkpoint(db_path):
    ckpt_path = db_path + ".checkpoint.json"
    if os.path.exists(ckpt_path):
        with open(ckpt_path) as f:
            return json.load(f), ckpt_path
    return {}, ckpt_path


def save_checkpoint(ckpt, ckpt_path):
    with open(ckpt_path, "w") as f:
        json.dump(ckpt, f, indent=2)


def ensure_columns(conn, table, columns_and_types):
    """ALTER TABLE ADD COLUMN for any columns that don't yet exist."""
    cur = conn.execute(f"PRAGMA table_info({table})")
    existing = {row[1] for row in cur.fetchall()}
    for col, coltype in columns_and_types.items():
        if col not in existing:
            conn.execute(f"ALTER TABLE {table} ADD COLUMN {col} {coltype}")


def get_or_create_lipid_id(conn, common_name, lipid_code=None, lipid_class=None,
                            smiles=None, source_dataset="sort_paper"):
    """Alias-based lookup by common_name (case-insensitive) or lipid_code,
    falling back to creation with an UNKNOWN: placeholder SMILES if needed."""
    if not common_name:
        return None

    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE LOWER(common_name) = LOWER(?) "
        "OR LOWER(lipid_code) = LOWER(?)",
        (common_name, lipid_code or common_name),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    if smiles is None:
        smiles = f"UNKNOWN:{common_name}"

    cur = conn.execute(
        """INSERT INTO lipids (smiles, canonical_smiles, lipid_class, common_name,
                                lipid_code, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (smiles, smiles, lipid_class, common_name, lipid_code or common_name, source_dataset),
    )
    return cur.lastrowid


def populate_source_dataset(conn):
    conn.execute(
        """INSERT OR IGNORE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (
            "sort_paper",
            "SORT LNP dataset (Cheng et al. 2020, Nat Nanotechnol)",
            "https://doi.org/10.1038/s41565-020-0669-6",
            "/iridisfs/home/em3g20/lnp/data/sort_paper/",
            "pdf-derived-csv",
            "Selective ORgan Targeting LNP formulations, physicochemical data, "
            "and organ-specific delivery/gene-editing efficacy transcribed from "
            "Cheng et al. 2020 main text + supplementary information.",
        ),
    )


def populate_publication(conn):
    conn.execute(
        """INSERT OR IGNORE INTO publications (doi, pmid, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            "10.1038/s41565-020-0669-6",
            None,
            "Selective ORgan Targeting (SORT) nanoparticles for tissue specific "
            "mRNA delivery and CRISPR/Cas gene editing",
            "Nat Nanotechnol",
            2020,
            "Cheng Q; Wei T; Farbiak L; Johnson LT; Dilliard SA; Siegwart DJ",
            "https://doi.org/10.1038/s41565-020-0669-6",
        ),
    )
    cur = conn.execute(
        "SELECT publication_id FROM publications WHERE doi = ?",
        ("10.1038/s41565-020-0669-6",),
    )
    return cur.fetchone()[0]


def populate_lipids(conn, csv_path):
    n = 0
    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            smiles = row["smiles"].strip()
            get_or_create_lipid_id(
                conn,
                common_name=row["common_name"].strip(),
                lipid_code=row.get("lipid_code", "").strip() or None,
                lipid_class=row.get("lipid_class", "").strip() or None,
                smiles=smiles if smiles else None,
            )
            n += 1
    return n


def populate_formulations(conn, csv_path, publication_id):
    n = 0
    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            ionizable_id = get_or_create_lipid_id(conn, row.get("ionizable_common_name", "").strip() or None)
            helper_id = get_or_create_lipid_id(conn, row.get("helper_common_name", "").strip() or None)
            sterol_id = get_or_create_lipid_id(conn, row.get("sterol_common_name", "").strip() or None)
            peg_id = get_or_create_lipid_id(conn, row.get("peg_common_name", "").strip() or None)
            fifth_id = get_or_create_lipid_id(conn, row.get("fifth_component_common_name", "").strip() or None)

            conn.execute(
                """INSERT OR IGNORE INTO formulations
                   (formulation_id, source_dataset, publication_id,
                    ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                    fifth_component_lipid_id,
                    ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                    fifth_component_mol_pct, mixing_method, notes)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    row["formulation_id"].strip(),
                    row.get("source_dataset", "sort_paper").strip(),
                    publication_id,
                    ionizable_id,
                    helper_id,
                    peg_id,
                    sterol_id,
                    fifth_id,
                    safe_float(row.get("ionizable_mol_pct")),
                    safe_float(row.get("helper_mol_pct")),
                    safe_float(row.get("sterol_mol_pct")),
                    safe_float(row.get("peg_mol_pct")),
                    safe_float(row.get("fifth_component_mol_pct")),
                    row.get("mixing_method", "").strip() or None,
                    row.get("notes", "").strip() or None,
                ),
            )

            # physicochemical measurement (only if we have at least a size)
            size_nm = safe_float(row.get("size_nm"))
            pdi = safe_float(row.get("pdi"))
            zeta = safe_float(row.get("zeta_potential_mv"))
            if size_nm is not None or pdi is not None or zeta is not None:
                conn.execute(
                    """INSERT INTO physicochemical_measurements
                       (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                        batch_or_replicate_label)
                       VALUES (?, ?, ?, ?, ?, ?)""",
                    (
                        row["formulation_id"].strip(),
                        row.get("source_dataset", "sort_paper").strip(),
                        size_nm,
                        pdi,
                        zeta,
                        "single_reported_value",
                    ),
                )
            n += 1
    return n


def populate_experiments(conn, csv_path, publication_id):
    n = 0
    with open(csv_path, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            conn.execute(
                """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type,
                    target_gene, model_type, delivery_target, dose, dose_unit,
                    value_name, value, notes)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    row["formulation_id"].strip(),
                    "sort_paper",
                    publication_id,
                    row.get("cargo_type", "").strip() or None,
                    row.get("target_gene", "").strip() or None,
                    row.get("model_type", "").strip() or None,
                    row.get("delivery_target", "").strip() or None,
                    safe_float(row.get("dose")),
                    row.get("dose_unit", "").strip() or None,
                    row.get("value_name", "").strip() or None,
                    safe_float(row.get("value")),
                    row.get("notes", "").strip() or None,
                ),
            )
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description="Populate lnp.db with SORT paper dataset")
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    ap.add_argument("--csv-dir", required=True,
                     help="Directory containing lipids.csv, sort_formulations.csv, sort_experiments.csv")
    args = ap.parse_args()

    ckpt, ckpt_path = load_checkpoint(args.db)
    phase_prefix = "sort_paper."

    conn = sqlite3.connect(args.db)
    conn.execute("PRAGMA foreign_keys = ON")

    try:
        # Make sure any columns this script relies on exist (idempotent no-ops
        # if your schema already has them, per your ALTER TABLE convention)
        ensure_columns(conn, "physicochemical_measurements",
                        {"batch_or_replicate_label": "TEXT"})

        if not ckpt.get(phase_prefix + "source_dataset"):
            populate_source_dataset(conn)
            ckpt[phase_prefix + "source_dataset"] = True
            save_checkpoint(ckpt, ckpt_path)

        if not ckpt.get(phase_prefix + "publication"):
            pub_id = populate_publication(conn)
            ckpt[phase_prefix + "publication_id"] = pub_id
            ckpt[phase_prefix + "publication"] = True
            save_checkpoint(ckpt, ckpt_path)
        else:
            pub_id = ckpt[phase_prefix + "publication_id"]

        if not ckpt.get(phase_prefix + "lipids"):
            n = populate_lipids(conn, os.path.join(args.csv_dir, "lipids.csv"))
            conn.commit()
            print(f"Lipids loaded/verified: {n}")
            ckpt[phase_prefix + "lipids"] = True
            save_checkpoint(ckpt, ckpt_path)

        if not ckpt.get(phase_prefix + "formulations"):
            n = populate_formulations(conn, os.path.join(args.csv_dir, "sort_formulations.csv"), pub_id)
            conn.commit()
            print(f"Formulations loaded: {n}")
            ckpt[phase_prefix + "formulations"] = True
            save_checkpoint(ckpt, ckpt_path)

        if not ckpt.get(phase_prefix + "experiments"):
            n = populate_experiments(conn, os.path.join(args.csv_dir, "sort_experiments.csv"), pub_id)
            conn.commit()
            print(f"Experiments loaded: {n}")
            ckpt[phase_prefix + "experiments"] = True
            save_checkpoint(ckpt, ckpt_path)

        conn.commit()
        print("SORT paper dataset load complete.")

    finally:
        conn.close()


if __name__ == "__main__":
    main()