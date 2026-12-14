#!/usr/bin/env python3
"""
01_populate_lnp_ml.py

Populate the unified LNP database (schema: source_datasets, lipids,
formulations, physicochemical_measurements, experiments, ...) from the
LNP_ML dataset (jswitten/LNP_ML, lnp_ml.csv).

Follows the same conventions as the UMEDD ingestion scripts:
  - resumable phases (survives SSH timeouts) via a checkpoint file
  - strict-ish parsing with per-row error logging instead of hard failure
  - RDKit used to canonicalize SMILES / compute InChIKey + descriptors
  - idempotent inserts (INSERT OR IGNORE / UPSERT keyed on natural keys)

Usage:
    python 01_populate_lnp_ml.py \
        --csv /scratch/em3g20/lnp_data/lnp_ml.csv \
        --db  /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint] [--limit N]

Phases:
    1. register source_datasets row
    2. upsert lipids (ionizable from SMILES, + constant helper/sterol/PEG lipids)
    3. upsert formulations (ratios + FK links to lipids)
    4. upsert experiments (bioactivity rows, one per CSV row)
    5. upsert physicochemical_measurements (only if PDI/size/zeta present -
       LNP_ML doesn't carry these, so this phase is a no-op placeholder that
       still runs so the checkpoint file always has all 5 phases recorded)

Each phase commits independently and records its completion in
<db>.checkpoint.json so re-running the script after an interruption skips
already-completed phases (delete the checkpoint file, or pass
--reset-checkpoint, to force a full re-run).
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
          "SMILES only (no canonical_smiles / inchi_key / descriptors). "
          "Install with: pip install rdkit --break-system-packages", file=sys.stderr)

DATASET_ID = "lnp_ml"
DATASET_NAME = "LNP_ML (jswitten/LNP_ML)"
SOURCE_URL = "https://github.com/jswitten/LNP_ML"

# Standard structures for the non-ionizable components that LNP_ML records
# only as categorical labels (Helper_lipid_ID) rather than SMILES. These are
# well-known, publicly documented lipid structures (PubChem / common usage),
# inserted once as fixed reference rows so formulations can FK to them.
KNOWN_HELPER_LIPIDS = {
    "DOPE": ("CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(COP(=O)(O)OCCN)OC(=O)CCCCCCC/C=C\\CCCCCCCC", "helper"),
    "DOTAP": ("CCCCCCCC/C=C\\CCCCCCCC(=O)OCC(C[N+](C)(C)C)OC(=O)CCCCCCC/C=C\\CCCCCCCC", "cationic"),
    "DSPC": ("CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC", "helper"),
    "MDOA": (None, "helper"),  # SMILES not confidently known - stored as name-only placeholder
}
CHOLESTEROL_SMILES = "CC(C)CCCC(C)C1CCC2C1(CCC3C2CCC4=CC(CCC34C)O)C"
GENERIC_PEG_LIPID_NAME = "PEG-lipid (generic, LNP_ML)"
GENERIC_PEG_LIPID_SMILES = None  # LNP_ML doesn't specify exact PEG-lipid structure/chain length

CHECKPOINT_SUFFIX = ".checkpoint.json"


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
    # WAL mode: matches the concern already noted from the UMEDD build about
    # concurrent script access locking the db.
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute("PRAGMA foreign_keys=ON;")
    return conn


def canonicalize(smiles):
    """Return (canonical_smiles, inchi_key, mw, logp, tpsa) or all-None on failure."""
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


def upsert_lipid(conn, smiles, lipid_class, common_name=None, lipid_code=None):
    """Insert a lipid if its canonical_smiles (or raw smiles, if RDKit
    unavailable/failed) isn't already present. Returns lipid_id, or None if
    smiles is missing/unparseable and no common_name to fall back on."""
    if not smiles and not common_name:
        return None

    # Schema has `smiles NOT NULL` - for lipids where we only know a name
    # (e.g. MDOA, generic PEG-lipid) use a clearly-marked placeholder string
    # rather than a real SMILES, so it's never mistaken for a resolved
    # structure downstream but still satisfies the constraint.
    raw_smiles_for_storage = smiles if smiles else f"UNKNOWN:{common_name}"

    canon, ikey, mw, logp, tpsa = canonicalize(smiles) if smiles else (None, None, None, None, None)
    dedup_key = canon or smiles or common_name

    cur = conn.execute(
        "SELECT lipid_id FROM lipids WHERE canonical_smiles = ? OR (canonical_smiles IS NULL AND common_name = ?)",
        (dedup_key, common_name),
    )
    row = cur.fetchone()
    if row:
        return row[0]

    cur = conn.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, inchi_key, lipid_class, common_name,
            lipid_code, molecular_weight, logp, tpsa, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (raw_smiles_for_storage, canon, ikey, lipid_class, common_name, lipid_code, mw, logp, tpsa, DATASET_ID),
    )
    return cur.lastrowid


def phase_1_register_source(conn, csv_path, n_records):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format,
            description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'csv', ?, ?, ?)""",
        (DATASET_ID, DATASET_NAME, SOURCE_URL, csv_path,
         "SMILES + delivery z-scores, formulation ratios, metadata from LNP_ML screening library",
         n_records, date.today().isoformat()),
    )
    conn.commit()


def phase_2_seed_known_lipids(conn):
    """Seed the constant helper/sterol/PEG lipids referenced by name-only
    columns, so phase 3 can always resolve a helper_lipid_id / sterol_lipid_id
    / peg_lipid_id even though LNP_ML doesn't give their SMILES directly
    (except DOPE/DOTAP/DSPC, which do have well-known structures)."""
    ids = {}
    for name, (smi, cls) in KNOWN_HELPER_LIPIDS.items():
        ids[name] = upsert_lipid(conn, smi, cls, common_name=name)
    ids["Cholesterol"] = upsert_lipid(conn, CHOLESTEROL_SMILES, "sterol", common_name="Cholesterol")
    ids["PEG-lipid"] = upsert_lipid(conn, GENERIC_PEG_LIPID_SMILES, "peg", common_name=GENERIC_PEG_LIPID_NAME)
    conn.commit()
    return ids


HELPER_ONEHOT_COLS = {
    "Helper_lipid_ID_DOPE": "DOPE",
    "Helper_lipid_ID_DOTAP": "DOTAP",
    "Helper_lipid_ID_DSPC": "DSPC",
    "Helper_lipid_ID_MDOA": "MDOA",
    "Helper_lipid_ID_None": None,
}


def resolve_helper_name(row):
    """LNP_ML carries both a direct 'Helper_lipid_ID' categorical column and
    one-hot-encoded Helper_lipid_ID_* columns. Prefer the direct column;
    fall back to the one-hot columns if it's missing/blank."""
    direct = (row.get("Helper_lipid_ID") or "").strip()
    if direct and direct.lower() != "none":
        return direct
    for col, name in HELPER_ONEHOT_COLS.items():
        if row.get(col) in ("1", "1.0", 1, True) and name:
            return name
    return None


def to_float(val):
    if val is None or val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def phase_3_and_4_formulations_and_experiments(conn, csv_path, known_lipid_ids, limit=None):
    inserted_forms, inserted_exps, skipped = 0, 0, 0

    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                smiles = (row.get("Full_SMILES") or row.get("smiles") or "").strip()
                if not smiles:
                    skipped += 1
                    continue

                ionizable_id = upsert_lipid(conn, smiles, "ionizable",
                                             lipid_code=row.get("Lipid_name"))

                helper_name = resolve_helper_name(row)
                helper_id = known_lipid_ids.get(helper_name) if helper_name else None

                # Formulation_ID isn't guaranteed unique across the whole
                # file (e.g. "Form 5" repeats within a screen) - namespace it
                # by dataset + row index to guarantee a stable, unique PK.
                raw_form_id = (row.get("Formulation_ID") or row.get("Formulation") or "").strip()
                formulation_id = f"lnp_ml_{i:07d}" if not raw_form_id else f"lnp_ml_{raw_form_id.replace(' ', '_')}_{i:07d}"

                conn.execute(
                    """INSERT OR IGNORE INTO formulations
                       (formulation_id, source_dataset, ionizable_lipid_id, helper_lipid_id,
                        peg_lipid_id, sterol_lipid_id,
                        ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                        ionizable_mass_ratio, phospholipid_mass_ratio, cholesterol_mass_ratio,
                        peg_mass_ratio, cationic_lipid_to_cargo_wt_ratio, mixing_method, notes)
                       VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                    (formulation_id, DATASET_ID, ionizable_id, helper_id,
                     known_lipid_ids.get("PEG-lipid"), known_lipid_ids.get("Cholesterol"),
                     to_float(row.get("Cationic_Lipid_Mol_Ratio")),
                     to_float(row.get("Phospholipid_Mol_Ratio")),
                     to_float(row.get("Cholesterol_Mol_Ratio")),
                     to_float(row.get("PEG_Lipid_Mol_Ratio")),
                     to_float(row.get("Cationic_Lipid_Mass_Ratio")),
                     to_float(row.get("Phospholipid_Mass_Ratio")),
                     to_float(row.get("Cholesterol_Mass_Ratio")),
                     to_float(row.get("PEG_Lipid_Mass_Ratio")),
                     to_float(row.get("Cationic_Lipid_to_mRNA_weight_ratio")),
                     row.get("Mix_type"),
                     row.get("Form_comment")),
                )
                if conn.total_changes:
                    inserted_forms += 1

                conn.execute(
                    """INSERT INTO experiments
                       (formulation_id, source_dataset, cargo_type, target_gene, model_type,
                        delivery_target, route_of_administration, value_name, value,
                        unnormalized_value, batch_or_individual_or_barcoded, experimenter_id,
                        notes)
                       VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                    (formulation_id, DATASET_ID,
                     row.get("Cargo_type"), row.get("Target_or_delivered_gene"),
                     row.get("Model_type"), row.get("Delivery_target"),
                     row.get("Route_of_administration"), row.get("Value_name"),
                     to_float(row.get("quantified_delivery")),
                     to_float(row.get("unnormalized_delivery")),
                     row.get("Batch_or_individual_or_barcoded"),
                     row.get("Experimenter_ID"), row.get("Comment")),
                )
                inserted_exps += 1

                if i % 500 == 0 and i > 0:
                    conn.commit()
                    print(f"[phase3/4] processed {i} rows "
                          f"({inserted_forms} formulations, {inserted_exps} experiments, {skipped} skipped)")

            except Exception as e:
                skipped += 1
                print(f"[error] row {i}: {e}", file=sys.stderr)

    conn.commit()
    print(f"[phase3/4] done: {inserted_forms} formulations, {inserted_exps} experiments, {skipped} skipped")


def phase_5_physicochemical_placeholder(conn):
    """LNP_ML has no size/PDI/zeta/EE% columns, so nothing to insert here.
    Kept as an explicit phase so the checkpoint file/log clearly shows every
    table was considered, and so a future dataset merge (e.g. LNPDB, which
    DOES carry these fields) has a clear slot in the pipeline to extend."""
    print("[phase5] LNP_ML has no physicochemical measurement columns - skipping (no-op).")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", required=True, help="Path to lnp_ml.csv")
    ap.add_argument("--db", required=True, help="Path to lnp.db (sqlite)")
    ap.add_argument("--limit", type=int, default=None, help="Only process first N rows (testing)")
    ap.add_argument("--reset-checkpoint", action="store_true",
                     help="Ignore/erase existing checkpoint and re-run all phases")
    args = ap.parse_args()

    if not os.path.exists(args.csv):
        sys.exit(f"CSV not found: {args.csv}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db} (create it from the schema first)")

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    with open(args.csv, newline="", encoding="utf-8") as f:
        n_records = sum(1 for _ in f) - 1  # minus header

    if not phase_done(state, "register_source"):
        phase_1_register_source(conn, args.csv, n_records)
        mark_phase_done(args.db, state, "register_source")
        print("[phase1] source_datasets row registered")
    else:
        print("[phase1] already done, skipping")

    if not phase_done(state, "seed_known_lipids"):
        known_lipid_ids = phase_2_seed_known_lipids(conn)
        # persist the ids we'll need in phase 3 in case of restart
        state["known_lipid_ids"] = known_lipid_ids
        mark_phase_done(args.db, state, "seed_known_lipids")
        print(f"[phase2] seeded known lipids: {known_lipid_ids}")
    else:
        known_lipid_ids = state["known_lipid_ids"]
        print("[phase2] already done, skipping")

    if not phase_done(state, "formulations_and_experiments"):
        phase_3_and_4_formulations_and_experiments(conn, args.csv, known_lipid_ids, limit=args.limit)
        mark_phase_done(args.db, state, "formulations_and_experiments")
    else:
        print("[phase3/4] already done, skipping")

    if not phase_done(state, "physicochemical_placeholder"):
        phase_5_physicochemical_placeholder(conn)
        mark_phase_done(args.db, state, "physicochemical_placeholder")
    else:
        print("[phase5] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()