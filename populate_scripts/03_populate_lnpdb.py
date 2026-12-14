#!/usr/bin/env python3
"""
03_populate_lnpdb.py

Populate the unified LNP database from LNPDB (molcube.com):
  19,528 formulations / 12,845 unique ionizable lipids / 42 publications,
  plus matched CHARMM force field files (.prm/.rtf) per LNP_ID.

Unlike LNP_ML/AGILE, LNPDB maps very directly onto the schema:
  - IL/HL/CHL/PEG/fifth-component columns -> lipids (with head/linker/tail
    SMILES filled in for the ionizable lipid, since LNPDB is one of the few
    sources that decomposes the IL into substructures)
  - Publication_link/PMID -> publications
  - one row per (LNP_ID, Experiment_ID) -> formulations (deduped on LNP_ID)
    + experiments (one row per CSV row, since a single formulation can have
    many experiments)
  - matched_prm/<LNP_ID>.prm, matched_rtf/<LNP_ID>.rtf -> lipid_structure_files

Usage:
    python 03_populate_lnpdb.py \
        --csv /home/em3g20/lnp/data/LNPDB.csv \
        --prm-dir /home/em3g20/lnp/data/matched_prm \
        --rtf-dir /home/em3g20/lnp/data/matched_rtf \
        --db /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint] [--limit N]

Phases (checkpointed in <db>.checkpoint.json, namespaced "lnpdb_" to avoid
colliding with 01_populate_lnp_ml.py / 02_populate_agile.py phase names):
    1. lnpdb_register_source
    2. lnpdb_load_rows   (publications + lipids + formulations + experiments,
                           all in one pass since they're all on the same CSV row)
    3. lnpdb_link_structure_files  (prm/rtf -> lipid_structure_files)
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

DATASET_ID = "lnpdb"
DATASET_NAME = "LNPDB (molcube.com)"
SOURCE_URL = "https://lnpdb.molcube.com/"

CHECKPOINT_SUFFIX = ".checkpoint.json"

NA_VALUES = {"", "NA", "N/A", "None", "none", "null", "NULL"}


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


def clean(val):
    """Normalize LNPDB's NA/None-as-string sentinels to real None."""
    if val is None:
        return None
    v = val.strip()
    return None if v in NA_VALUES else v


def to_float(val):
    val = clean(val)
    if val is None:
        return None
    try:
        return float(val)
    except ValueError:
        return None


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


def upsert_lipid(conn, smiles, lipid_class, common_name=None, lipid_code=None,
                  head_smiles=None, linker_smiles=None,
                  tail1=None, tail2=None, tail3=None, tail4=None):
    """Dedup on canonical_smiles; fall back to common_name-only rows (e.g.
    'Cholesterol', 'DMG-PEG2000') for components LNPDB gives a name+SMILES
    for, so repeated helper/sterol/PEG lipids across formulations collapse
    into one row instead of duplicating thousands of times."""
    if not smiles and not common_name:
        return None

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
           (smiles, canonical_smiles, inchi_key, lipid_class, common_name, lipid_code,
            head_group_smiles, linker_smiles, tail1_smiles, tail2_smiles, tail3_smiles, tail4_smiles,
            molecular_weight, logp, tpsa, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (raw_smiles_for_storage, canon, ikey, lipid_class, common_name, lipid_code,
         head_smiles, linker_smiles, tail1, tail2, tail3, tail4,
         mw, logp, tpsa, DATASET_ID),
    )
    return cur.lastrowid


def upsert_publication(conn, pmid, url):
    pmid = clean(pmid)
    url = clean(url)
    if not pmid and not url:
        return None
    if pmid:
        cur = conn.execute("SELECT publication_id FROM publications WHERE pmid = ?", (pmid,))
        row = cur.fetchone()
        if row:
            return row[0]
    cur = conn.execute(
        "INSERT INTO publications (pmid, url) VALUES (?, ?)",
        (pmid, url),
    )
    return cur.lastrowid


def register_source(conn, csv_path, n_records):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format,
            description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'csv', ?, ?, ?)""",
        (DATASET_ID, DATASET_NAME, SOURCE_URL, csv_path,
         "19,528 LNP formulations / 12,845 unique ionizable lipids / 42 publications, "
         "with matched CHARMM prm/rtf force field files",
         n_records, date.today().isoformat()),
    )
    conn.commit()


def load_rows(conn, csv_path, limit=None):
    inserted_forms, inserted_exps, skipped = 0, 0, 0

    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                lnp_id = clean(row.get("LNP_ID"))
                if not lnp_id:
                    skipped += 1
                    continue

                # --- lipids ---
                il_id = upsert_lipid(
                    conn, clean(row.get("IL_SMILES")), "ionizable",
                    lipid_code=clean(row.get("IL_name")),
                    head_smiles=clean(row.get("IL_head_SMILES")),
                    linker_smiles=clean(row.get("IL_linker_SMILES")),
                    tail1=clean(row.get("IL_tail1_SMILES")),
                    tail2=clean(row.get("IL_tail2_SMILES")),
                    tail3=clean(row.get("IL_tail3_SMILES")),
                    tail4=clean(row.get("IL_tail4_SMILES")),
                )
                hl_id = upsert_lipid(conn, clean(row.get("HL_SMILES")), "helper",
                                      common_name=clean(row.get("HL_name")))
                chl_id = upsert_lipid(conn, clean(row.get("CHL_SMILES")), "sterol",
                                       common_name=clean(row.get("CHL_name")))
                peg_id = upsert_lipid(conn, clean(row.get("PEG_SMILES")), "peg",
                                       common_name=clean(row.get("PEG_name")))
                fifth_id = upsert_lipid(conn, clean(row.get("fifthcomponent_SMILES")), "other",
                                         common_name=clean(row.get("fifthcomponent_name")))

                # --- publication ---
                pub_id = upsert_publication(conn, row.get("Publication_PMID"), row.get("Publication_link"))

                # --- formulation (dedup on LNP_ID; INSERT OR IGNORE since
                # many CSV rows share the same LNP_ID across experiments) ---
                cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (lnp_id,))
                if not cur.fetchone():
                    conn.execute(
                        """INSERT INTO formulations
                           (formulation_id, source_dataset, publication_id,
                            ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                            fifth_component_lipid_id,
                            ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                            fifth_component_mol_pct,
                            cationic_lipid_to_cargo_wt_ratio, cationic_lipid_to_cargo_charge_ratio,
                            mixing_method, aqueous_buffer, dialysis_buffer, notes)
                           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                        (lnp_id, DATASET_ID, pub_id,
                         il_id, hl_id, peg_id, chl_id, fifth_id,
                         to_float(row.get("IL_molratio")), to_float(row.get("HL_molratio")),
                         to_float(row.get("CHL_molratio")), to_float(row.get("PEG_molratio")),
                         to_float(row.get("fifthcomponent_molratio")),
                         to_float(row.get("IL_to_nucleicacid_massratio")),
                         to_float(row.get("IL_to_nucleicacid_chargeratio")),
                         clean(row.get("Mixing_method")), clean(row.get("Aqueous_buffer")),
                         clean(row.get("Dialysis_buffer")),
                         clean(row.get("Formulation_ID"))),
                    )
                    inserted_forms += 1

                # --- experiment (one per CSV row - a formulation can have many) ---
                model_type = clean(row.get("Model"))
                notes_bits = [b for b in (clean(row.get("Model_type")), clean(row.get("Experiment_ID"))) if b]
                conn.execute(
                    """INSERT INTO experiments
                       (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                        model_type, delivery_target, route_of_administration, dose, dose_unit,
                        value_name, value, replicate_label, notes)
                       VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                    (lnp_id, DATASET_ID, pub_id,
                     clean(row.get("Cargo_type")), clean(row.get("Cargo")),
                     model_type, clean(row.get("Model_target")),
                     clean(row.get("Route_of_administration")),
                     to_float(row.get("Dose_ug_nucleicacid")), "ug",
                     clean(row.get("Experiment_method")), to_float(row.get("Experiment_value")),
                     clean(row.get("Experiment_batching")),
                     "; ".join(notes_bits) if notes_bits else None),
                )
                inserted_exps += 1

                if i % 500 == 0 and i > 0:
                    conn.commit()
                    print(f"[lnpdb_load_rows] processed {i} rows "
                          f"({inserted_forms} formulations, {inserted_exps} experiments, {skipped} skipped)")

            except Exception as e:
                skipped += 1
                print(f"[error] row {i}: {e}", file=sys.stderr)

    conn.commit()
    print(f"[lnpdb_load_rows] done: {inserted_forms} formulations, {inserted_exps} experiments, {skipped} skipped")


def link_structure_files(conn, prm_dir, rtf_dir):
    """For every formulation loaded from this dataset, check for a matching
    <LNP_ID>.prm / <LNP_ID>.rtf and register them in lipid_structure_files,
    linked to both the formulation and its ionizable lipid."""
    cur = conn.execute(
        "SELECT formulation_id, ionizable_lipid_id FROM formulations WHERE source_dataset = ?",
        (DATASET_ID,),
    )
    rows = cur.fetchall()
    n_prm, n_rtf, n_missing = 0, 0, 0

    for lnp_id, lipid_id in rows:
        prm_path = os.path.join(prm_dir, f"{lnp_id}.prm")
        rtf_path = os.path.join(rtf_dir, f"{lnp_id}.rtf")
        found_any = False

        if os.path.exists(prm_path):
            conn.execute(
                """INSERT INTO lipid_structure_files
                   (lipid_id, formulation_id, file_type, local_path, generated_by, source_dataset)
                   VALUES (?, ?, 'prm', ?, 'LNPDB', ?)""",
                (lipid_id, lnp_id, prm_path, DATASET_ID),
            )
            n_prm += 1
            found_any = True

        if os.path.exists(rtf_path):
            conn.execute(
                """INSERT INTO lipid_structure_files
                   (lipid_id, formulation_id, file_type, local_path, generated_by, source_dataset)
                   VALUES (?, ?, 'rtf', ?, 'LNPDB', ?)""",
                (lipid_id, lnp_id, rtf_path, DATASET_ID),
            )
            n_rtf += 1
            found_any = True

        if not found_any:
            n_missing += 1

    conn.commit()
    print(f"[lnpdb_link_structure_files] linked {n_prm} .prm + {n_rtf} .rtf files "
          f"({n_missing} formulations had no matching files)")


def count_rows(csv_path):
    with open(csv_path, newline="", encoding="utf-8") as f:
        return sum(1 for _ in f) - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", required=True, help="Path to LNPDB.csv")
    ap.add_argument("--prm-dir", required=True, help="Path to matched_prm directory")
    ap.add_argument("--rtf-dir", required=True, help="Path to matched_rtf directory")
    ap.add_argument("--db", required=True, help="Path to lnp.db (sqlite)")
    ap.add_argument("--limit", type=int, default=None, help="Only process first N CSV rows (testing)")
    ap.add_argument("--reset-checkpoint", action="store_true",
                     help="Ignore/erase existing checkpoint and re-run all phases")
    args = ap.parse_args()

    if not os.path.exists(args.csv):
        sys.exit(f"CSV not found: {args.csv}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db} (create it from the schema first)")
    for d in (args.prm_dir, args.rtf_dir):
        if not os.path.isdir(d):
            print(f"[warn] directory not found: {d} - structure file linking phase will find nothing there", file=sys.stderr)

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    if not phase_done(state, "lnpdb_register_source"):
        register_source(conn, args.csv, count_rows(args.csv))
        mark_phase_done(args.db, state, "lnpdb_register_source")
        print("[phase1] source_datasets row registered")
    else:
        print("[phase1] already done, skipping")

    if not phase_done(state, "lnpdb_load_rows"):
        load_rows(conn, args.csv, limit=args.limit)
        mark_phase_done(args.db, state, "lnpdb_load_rows")
    else:
        print("[lnpdb_load_rows] already done, skipping")

    if not phase_done(state, "lnpdb_link_structure_files"):
        link_structure_files(conn, args.prm_dir, args.rtf_dir)
        mark_phase_done(args.db, state, "lnpdb_link_structure_files")
    else:
        print("[lnpdb_link_structure_files] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()