#!/usr/bin/env python3
"""
02_populate_agile.py

Populate the unified LNP database from the AGILE dataset (bowang-lab),
which ships two files:

  - agile_candidate_set_smiles_plus_features.csv
        ~60k-lipid virtual library: SMILES + ~400 mordred/rdkit descriptors,
        NO experimental activity (candidates only).
  - agile_feature_set.csv
        ~1200-lipid fine-tuning set: SMILES + expt_Hela + expt_Raw
        (mRNA transfection potency in HeLa & RAW 264.7 macrophages) +
        the same ~400 descriptors.

This maps onto `lipids` (one row per unique ionizable lipid, dedup on
canonical SMILES) + `lipid_descriptors_agile` (one row per lipid_id, with
expt_hela/expt_raw where known and the ~400 remaining desc_* columns
collapsed into descriptors_json, per the schema comment that these are
"only relevant for ML featurization, not core relational structure").

Order matters: the fine-tuning set is loaded FIRST (it carries real
expt_Hela/expt_Raw values), then the candidate set is loaded with
INSERT-OR-IGNORE-on-lipid semantics so it never overwrites real
experimental values with NULLs for lipids that appear in both files.

Usage:
    python 02_populate_agile.py \
        --finetune-csv /home/em3g20/lnp/data/agile_feature_set.csv \
        --candidates-csv /home/em3g20/lnp/data/agile_candidate_set_smiles_plus_features.csv \
        --db /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint] [--limit N]

Phases (resumable, checkpointed in <db>.checkpoint.json - shared with other
population scripts, phase names are namespaced with "agile_" prefix so they
don't collide with 01_populate_lnp_ml.py's phases):
    1. agile_register_sources
    2. agile_load_finetune      (lipids + lipid_descriptors_agile w/ expt values)
    3. agile_load_candidates    (lipids + lipid_descriptors_agile, expt left NULL,
                                  skipped entirely for lipids already present)
"""

import argparse
import csv
import json
import os
import sqlite3
import sys
from datetime import date

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, inchi
    HAVE_RDKIT = True
except ImportError:
    HAVE_RDKIT = False
    print("[warn] RDKit not importable - lipids will be inserted with raw "
          "SMILES only. Install with: pip install rdkit --break-system-packages",
          file=sys.stderr)

FINETUNE_DATASET_ID = "agile_finetune"
FINETUNE_DATASET_NAME = "AGILE fine-tuning set (bowang-lab/AGILE)"
CANDIDATES_DATASET_ID = "agile_candidates"
CANDIDATES_DATASET_NAME = "AGILE candidate virtual library (bowang-lab/AGILE)"
SOURCE_URL = "https://github.com/bowang-lab/AGILE"

CHECKPOINT_SUFFIX = ".checkpoint.json"

# Columns that are NOT part of the ~400 descriptor block and are handled
# explicitly rather than dumped into descriptors_json.
NON_DESCRIPTOR_COLS = {"smiles", "expt_Hela", "expt_Raw"}


def load_checkpoint(db_path, reset=False):
    path = db_path + CHECKPOINT_SUFFIX
    if reset and os.path.exists(path):
        os.remove(path)
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {"phases_done": []}


def save_checkpoint(db_path, state):
    path = db_path + CHECKPOINT_SUFFIX
    with open(path, "w") as f:
        json.dump(state, f, indent=2)


def phase_done(state, phase):
    return phase in state["phases_done"]


def mark_phase_done(db_path, state, phase):
    state["phases_done"].append(phase)
    save_checkpoint(db_path, state)


def get_conn(db_path):
    conn = sqlite3.connect(db_path, timeout=60)
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute("PRAGMA foreign_keys=ON;")
    return conn


def canonicalize(smiles):
    if not smiles or not HAVE_RDKIT:
        return (None, None, None, None, None)
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return (None, None, None, None, None)
        canon = Chem.MolToSmiles(mol)
        ikey = inchi.MolToInchiKey(mol)
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        tpsa = Descriptors.TPSA(mol)
        return (canon, ikey, mw, logp, tpsa)
    except Exception as e:
        print(f"[warn] RDKit failed on SMILES {smiles!r}: {e}", file=sys.stderr)
        return (None, None, None, None, None)


def find_lipid_id(conn, canon_smiles, raw_smiles):
    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE canonical_smiles = ?",
        (canon_smiles or raw_smiles,),
    )
    row = cur.fetchone()
    return row[0] if row else None


def upsert_lipid(conn, smiles, source_dataset):
    """Insert lipid if new (dedup on canonical_smiles, falling back to raw
    smiles if RDKit couldn't parse it). Returns lipid_id, or None if smiles
    is empty."""
    if not smiles:
        return None
    canon, ikey, mw, logp, tpsa = canonicalize(smiles)
    existing = find_lipid_id(conn, canon, smiles)
    if existing:
        return existing
    cur = conn.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, inchi_key, lipid_class, molecular_weight,
            logp, tpsa, source_dataset)
           VALUES (?, ?, ?, 'ionizable', ?, ?, ?, ?)""",
        (smiles, canon, ikey, mw, logp, tpsa, source_dataset),
    )
    return cur.lastrowid


def to_float(val):
    if val is None or val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def register_source(conn, dataset_id, dataset_name, local_path, description, n_records):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format,
            description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'csv', ?, ?, ?)""",
        (dataset_id, dataset_name, SOURCE_URL, local_path, description,
         n_records, date.today().isoformat()),
    )
    conn.commit()


def count_rows(csv_path):
    with open(csv_path, newline="", encoding="utf-8") as f:
        return sum(1 for _ in f) - 1


def load_finetune(conn, csv_path, limit=None):
    """Fine-tuning set: has real expt_Hela / expt_Raw. Full upsert - if a
    lipid_descriptors_agile row already exists for this lipid (e.g. re-run),
    overwrite it with these real values via INSERT OR REPLACE."""
    inserted, skipped = 0, 0
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                smiles = (row.get("smiles") or "").strip()
                if not smiles:
                    skipped += 1
                    continue
                lipid_id = upsert_lipid(conn, smiles, FINETUNE_DATASET_ID)
                if lipid_id is None:
                    skipped += 1
                    continue

                expt_hela = to_float(row.get("expt_Hela"))
                expt_raw = to_float(row.get("expt_Raw"))
                descriptors = {k: to_float(v) for k, v in row.items() if k not in NON_DESCRIPTOR_COLS}

                conn.execute(
                    """INSERT OR REPLACE INTO lipid_descriptors_agile
                       (lipid_id, expt_hela, expt_raw, descriptors_json)
                       VALUES (?, ?, ?, ?)""",
                    (lipid_id, expt_hela, expt_raw, json.dumps(descriptors)),
                )
                inserted += 1

                if i % 200 == 0 and i > 0:
                    conn.commit()
                    print(f"[agile_load_finetune] processed {i} rows ({inserted} inserted, {skipped} skipped)")
            except Exception as e:
                skipped += 1
                print(f"[error] finetune row {i}: {e}", file=sys.stderr)

    conn.commit()
    print(f"[agile_load_finetune] done: {inserted} inserted, {skipped} skipped")


def load_candidates(conn, csv_path, limit=None):
    """Candidate virtual library: no expt values. Only insert
    lipid_descriptors_agile rows for lipids that don't already have one
    (i.e. weren't already covered by the fine-tuning set), so we never
    clobber real experimental values with NULLs."""
    inserted, skipped, already_present = 0, 0, 0
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                smiles = (row.get("smiles") or "").strip()
                if not smiles:
                    skipped += 1
                    continue
                lipid_id = upsert_lipid(conn, smiles, CANDIDATES_DATASET_ID)
                if lipid_id is None:
                    skipped += 1
                    continue

                cur = conn.execute(
                    "SELECT 1 FROM lipid_descriptors_agile WHERE lipid_id = ?", (lipid_id,)
                )
                if cur.fetchone():
                    already_present += 1
                    continue

                descriptors = {k: to_float(v) for k, v in row.items() if k not in NON_DESCRIPTOR_COLS}
                conn.execute(
                    """INSERT INTO lipid_descriptors_agile
                       (lipid_id, expt_hela, expt_raw, descriptors_json)
                       VALUES (?, NULL, NULL, ?)""",
                    (lipid_id, json.dumps(descriptors)),
                )
                inserted += 1

                if i % 2000 == 0 and i > 0:
                    conn.commit()
                    print(f"[agile_load_candidates] processed {i} rows "
                          f"({inserted} inserted, {already_present} already had expt data, {skipped} skipped)")
            except Exception as e:
                skipped += 1
                print(f"[error] candidates row {i}: {e}", file=sys.stderr)

    conn.commit()
    print(f"[agile_load_candidates] done: {inserted} inserted, "
          f"{already_present} already present (kept expt values), {skipped} skipped")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--finetune-csv", required=True, help="Path to agile_feature_set.csv")
    ap.add_argument("--candidates-csv", required=True, help="Path to agile_candidate_set_smiles_plus_features.csv")
    ap.add_argument("--db", required=True, help="Path to lnp.db (sqlite)")
    ap.add_argument("--limit", type=int, default=None, help="Only process first N rows of each file (testing)")
    ap.add_argument("--reset-checkpoint", action="store_true",
                     help="Ignore/erase existing checkpoint and re-run all phases")
    args = ap.parse_args()

    for p in (args.finetune_csv, args.candidates_csv):
        if not os.path.exists(p):
            sys.exit(f"CSV not found: {p}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db} (create it from the schema first)")

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    if not phase_done(state, "agile_register_sources"):
        register_source(conn, FINETUNE_DATASET_ID, FINETUNE_DATASET_NAME, args.finetune_csv,
                         "AGILE fine-tuning set: SMILES + expt_Hela/expt_Raw transfection potency + ~400 descriptors",
                         count_rows(args.finetune_csv))
        register_source(conn, CANDIDATES_DATASET_ID, CANDIDATES_DATASET_NAME, args.candidates_csv,
                         "AGILE candidate virtual library: SMILES + ~400 descriptors, no experimental activity",
                         count_rows(args.candidates_csv))
        mark_phase_done(args.db, state, "agile_register_sources")
        print("[phase1] source_datasets rows registered")
    else:
        print("[phase1] already done, skipping")

    if not phase_done(state, "agile_load_finetune"):
        load_finetune(conn, args.finetune_csv, limit=args.limit)
        mark_phase_done(args.db, state, "agile_load_finetune")
    else:
        print("[agile_load_finetune] already done, skipping")

    if not phase_done(state, "agile_load_candidates"):
        load_candidates(conn, args.candidates_csv, limit=args.limit)
        mark_phase_done(args.db, state, "agile_load_candidates")
    else:
        print("[agile_load_candidates] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()