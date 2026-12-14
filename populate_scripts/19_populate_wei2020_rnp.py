#!/usr/bin/env python3
"""
19_populate_wei2020_rnp.py

Populate the LNP database with manually-curated data from:
Wei, T., Cheng, Q., Min, Y-L., Olson, E.N., Siegwart, D.J. "Systemic
nanoparticle delivery of CRISPR-Cas9 ribonucleoproteins for effective
tissue specific genome editing." Nat Commun 11, 3232 (2020).
DOI: 10.1038/s41467-020-17029-3

This is your first RNP-cargo dataset. cargo_type is set to 'RNP' for all
experiment rows here - use this same tag consistently for future RNP
sources so cross-cargo benchmarking queries can filter on it cleanly.

Reads FOUR manually-curated CSV templates (built from the paper's figures
and supplementary tables) and writes them into the unified schema:
    --lipids-csv          lipid_code, common_name, lipid_class, smiles, notes
    --formulations-csv    formulation_id + lipid_code references + mol pcts
    --experiments-csv     figure_ref, formulation_id, cargo_type, ... value
    --physicochem-csv     formulation_id, size_nm, pdi, batch/timepoint label

IMPORTANT: lipids with a blank `smiles` field (5A2-SC8, DMG-PEG2000, EPC,
C12-200, Dlin-MC3-DMA in the template as provided) are inserted with
smiles=NULL and a note flagging them for manual structure verification.
They will NOT be canonicalized/deduped by enrich_lipids.py's SMILES-based
matching until you fill in a verified SMILES and re-run this script (or
UPDATE them directly) - go source these from PubChem/original synthesis
papers rather than guessing.

IMPORTANT: several experiments.csv rows are flagged "NEEDS VERIFICATION"
in their notes field - these are figures whose exact experimental context
(e.g. whether Fig1f used LNP encapsulation or free RNP) could not be
confirmed from the supplementary PDF alone (main-text figure legends
weren't included in what was extracted). Check the main paper's figure
legends before trusting these rows for analysis; the script loads them
as-is with the caveat preserved in `notes` so nothing is silently lost.

Usage:
    python 19_populate_wei2020_rnp.py \
        --lipids-csv wei2020_lipids.csv \
        --formulations-csv wei2020_formulations.csv \
        --experiments-csv wei2020_experiments.csv \
        --physicochem-csv wei2020_physicochem.csv \
        --db /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint]

Phases (checkpointed, namespaced "wei2020_"):
    1. wei2020_register_source_and_publication
    2. wei2020_load_lipids
    3. wei2020_load_formulations
    4. wei2020_load_experiments
    5. wei2020_load_physicochem
"""

import argparse
import csv
import json
import os
import sqlite3
import sys
from datetime import date

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import inchi
    RDLogger.DisableLog("rdApp.*")
    HAVE_RDKIT = True
except ImportError:
    HAVE_RDKIT = False
    print("[warn] RDKit not importable - lipids stored with raw SMILES only.", file=sys.stderr)

DATASET_ID = "wei2020_rnp_crispr"
SOURCE_URL = "https://doi.org/10.1038/s41467-020-17029-3"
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
    with open(db_path + CHECKPOINT_SUFFIX, "w") as f:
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


def clean(v):
    if v is None:
        return None
    v = v.strip()
    return v if v else None


def to_float(v):
    v = clean(v)
    if v is None:
        return None
    try:
        return float(v)
    except ValueError:
        return None


def canonicalize(smiles):
    if not smiles or not HAVE_RDKIT:
        return (None, None)
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return (None, None)
        return (Chem.MolToSmiles(mol), inchi.MolToInchiKey(mol))
    except Exception as e:
        print(f"[warn] RDKit failed on {smiles!r}: {e}", file=sys.stderr)
        return (None, None)


def register_source_and_publication(conn, csv_paths, n_records_dict):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'csv', ?, ?, ?)""",
        (
            DATASET_ID,
            "Wei et al. 2020 Nat Commun - RNP-LNP delivery",
            SOURCE_URL,
            ";".join(csv_paths),
            "Manually curated from paper figures/supplementary tables: DOTAP-titration "
            "LNP series (5A2-DOT-5..60), ionizable/cationic lipid comparisons, "
            "Cas9 RNP delivery efficacy (Luc/GFP/PCSK9 knockdown, indels%), storage "
            "and serum stability. First RNP-cargo dataset in this database.",
            n_records_dict,
            date.today().isoformat(),
        ),
    )

    conn.execute(
        """INSERT OR IGNORE INTO publications
           (doi, pmid, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            "10.1038/s41467-020-17029-3",
            "32587250",  # verify against PMID if you need this for citation - not independently confirmed here
            "Systemic nanoparticle delivery of CRISPR-Cas9 ribonucleoproteins "
            "for effective tissue specific genome editing",
            "Nature Communications",
            2020,
            "Wei T, Cheng Q, Min YL, Olson EN, Siegwart DJ",
            SOURCE_URL,
        ),
    )
    conn.commit()

    cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", ("10.1038/s41467-020-17029-3",))
    return cur.fetchone()[0]


def upsert_lipid(conn, lipid_code, common_name, lipid_class, smiles, notes):
    canon, ikey = canonicalize(smiles) if smiles else (None, None)
    dedup_key = canon or smiles

    if dedup_key:
        cur = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles = ?", (dedup_key,))
        row = cur.fetchone()
        if row:
            return row[0]
    else:
        # No usable SMILES - dedup on lipid_code instead so re-running
        # doesn't create duplicate placeholder rows.
        cur = conn.execute(
            "SELECT lipid_id FROM lipids WHERE lipid_code = ? AND source_dataset = ?",
            (lipid_code, DATASET_ID),
        )
        row = cur.fetchone()
        if row:
            return row[0]

    cur = conn.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, inchi_key, lipid_class, common_name, lipid_code,
            source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (smiles, canon, ikey, lipid_class, common_name, lipid_code, DATASET_ID),
    )
    return cur.lastrowid


def load_lipids(conn, lipids_csv):
    code_to_id = {}
    counts = {"inserted": 0, "reused_existing": 0, "no_smiles_placeholder": 0}
    with open(lipids_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            code = clean(row["lipid_code"])
            smiles = clean(row.get("smiles"))
            lipid_id = upsert_lipid(
                conn, code, clean(row.get("common_name")), clean(row.get("lipid_class")),
                smiles, clean(row.get("notes")),
            )
            code_to_id[code] = lipid_id
            if not smiles:
                counts["no_smiles_placeholder"] += 1
                print(f"[swisslipids-style flag] lipid_code={code} has no SMILES yet - "
                      f"placeholder row inserted (lipid_id={lipid_id}). Verify structure "
                      f"and UPDATE lipids SET smiles=... before relying on it downstream.")
            else:
                counts["inserted"] += 1
    conn.commit()
    print(f"[wei2020_load_lipids] done: {counts}")
    return code_to_id


def load_formulations(conn, formulations_csv, code_to_id, publication_id):
    inserted, skipped_existing = 0, 0
    with open(formulations_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            fid = clean(row["formulation_id"])
            cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (fid,))
            if cur.fetchone():
                skipped_existing += 1
                continue

            def lipid_id_for(col):
                code = clean(row.get(col))
                return code_to_id.get(code) if code else None

            conn.execute(
                """INSERT INTO formulations
                   (formulation_id, source_dataset, publication_id,
                    ionizable_lipid_id, helper_lipid_id, peg_lipid_id, sterol_lipid_id,
                    fifth_component_lipid_id,
                    ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                    fifth_component_mol_pct, mixing_method, notes)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    fid, DATASET_ID, publication_id,
                    lipid_id_for("ionizable_lipid_code"),
                    lipid_id_for("helper_lipid_code"),
                    lipid_id_for("peg_lipid_code"),
                    lipid_id_for("sterol_lipid_code"),
                    lipid_id_for("fifth_component_lipid_code"),
                    to_float(row.get("ionizable_mol_pct")),
                    to_float(row.get("helper_mol_pct")),
                    to_float(row.get("sterol_mol_pct")),
                    to_float(row.get("peg_mol_pct")),
                    to_float(row.get("fifth_component_mol_pct")),
                    clean(row.get("mixing_method")),
                    clean(row.get("notes")),
                ),
            )
            inserted += 1
    conn.commit()
    print(f"[wei2020_load_formulations] done: {inserted} inserted, {skipped_existing} already existed")


def load_experiments(conn, experiments_csv, publication_id):
    inserted, skipped_no_formulation = 0, 0
    with open(experiments_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            fid = clean(row.get("formulation_id"))
            if fid:
                cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (fid,))
                if not cur.fetchone():
                    skipped_no_formulation += 1
                    print(f"[warn] experiments row references unknown formulation_id={fid} - skipped "
                          f"(figure_ref={row.get('figure_ref')})", file=sys.stderr)
                    continue

            notes_parts = []
            if row.get("figure_ref"):
                notes_parts.append(f"figure={row['figure_ref']}")
            if row.get("notes"):
                notes_parts.append(row["notes"])

            conn.execute(
                """INSERT INTO experiments
                   (formulation_id, source_dataset, publication_id, cargo_type, target_gene,
                    model_type, delivery_target, route_of_administration, dose, dose_unit,
                    value_name, value, notes)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    fid, DATASET_ID, publication_id,
                    clean(row.get("cargo_type")),
                    clean(row.get("target_gene")),
                    clean(row.get("model_type")),
                    clean(row.get("delivery_target")),
                    clean(row.get("route_of_administration")),
                    to_float(row.get("dose")),
                    clean(row.get("dose_unit")),
                    clean(row.get("value_name")),
                    to_float(row.get("value")),
                    "; ".join(notes_parts) if notes_parts else None,
                ),
            )
            inserted += 1
    conn.commit()
    print(f"[wei2020_load_experiments] done: {inserted} inserted, "
          f"{skipped_no_formulation} skipped (unknown formulation_id)")


def load_physicochem(conn, physicochem_csv):
    inserted, skipped_no_formulation = 0, 0
    with open(physicochem_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            fid = clean(row.get("formulation_id"))
            if fid:
                cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (fid,))
                if not cur.fetchone():
                    skipped_no_formulation += 1
                    continue

            conn.execute(
                """INSERT INTO physicochemical_measurements
                   (formulation_id, source_dataset, size_nm, pdi, batch_or_replicate_label)
                   VALUES (?, ?, ?, ?, ?)""",
                (
                    fid, DATASET_ID,
                    to_float(row.get("size_nm")),
                    to_float(row.get("pdi")),
                    clean(row.get("batch_or_replicate_label")),
                ),
            )
            inserted += 1
    conn.commit()
    print(f"[wei2020_load_physicochem] done: {inserted} inserted, "
          f"{skipped_no_formulation} skipped (unknown formulation_id)")


def count_rows(path):
    if not path or not os.path.exists(path):
        return 0
    with open(path, newline="", encoding="utf-8-sig") as f:
        return sum(1 for _ in f) - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lipids-csv", required=True)
    ap.add_argument("--formulations-csv", required=True)
    ap.add_argument("--experiments-csv", required=True)
    ap.add_argument("--physicochem-csv", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--reset-checkpoint", action="store_true")
    args = ap.parse_args()

    for p in (args.lipids_csv, args.formulations_csv, args.experiments_csv, args.physicochem_csv):
        if not os.path.exists(p):
            sys.exit(f"File not found: {p}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db}")

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    n_records = {
        "lipids": count_rows(args.lipids_csv),
        "formulations": count_rows(args.formulations_csv),
        "experiments": count_rows(args.experiments_csv),
        "physicochem": count_rows(args.physicochem_csv),
    }

    if not phase_done(state, "wei2020_register_source_and_publication"):
        publication_id = register_source_and_publication(
            conn, [args.lipids_csv, args.formulations_csv, args.experiments_csv, args.physicochem_csv],
            json.dumps(n_records),
        )
        mark_phase_done(args.db, state, "wei2020_register_source_and_publication")
        print(f"[phase1] source_datasets + publications row registered (publication_id={publication_id})")
    else:
        cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", ("10.1038/s41467-020-17029-3",))
        publication_id = cur.fetchone()[0]
        print("[phase1] already done, skipping")

    if not phase_done(state, "wei2020_load_lipids"):
        code_to_id = load_lipids(conn, args.lipids_csv)
        mark_phase_done(args.db, state, "wei2020_load_lipids")
    else:
        print("[wei2020_load_lipids] already done, skipping - rebuilding code->id map from DB")
        code_to_id = {}
        cur = conn.execute("SELECT lipid_code, lipid_id FROM lipids WHERE source_dataset = ?", (DATASET_ID,))
        for code, lipid_id in cur.fetchall():
            code_to_id[code] = lipid_id

    if not phase_done(state, "wei2020_load_formulations"):
        load_formulations(conn, args.formulations_csv, code_to_id, publication_id)
        mark_phase_done(args.db, state, "wei2020_load_formulations")
    else:
        print("[wei2020_load_formulations] already done, skipping")

    if not phase_done(state, "wei2020_load_experiments"):
        load_experiments(conn, args.experiments_csv, publication_id)
        mark_phase_done(args.db, state, "wei2020_load_experiments")
    else:
        print("[wei2020_load_experiments] already done, skipping")

    if not phase_done(state, "wei2020_load_physicochem"):
        load_physicochem(conn, args.physicochem_csv)
        mark_phase_done(args.db, state, "wei2020_load_physicochem")
    else:
        print("[wei2020_load_physicochem] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()