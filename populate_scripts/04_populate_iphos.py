#!/usr/bin/env python3
"""
05_populate_iphos.py

Populate the unified LNP database from the iPhos dataset (Ding et al.,
arXiv:2308.01402, distributed via the LipoBART repo).

Column semantics (confirmed against the paper's own feature-generation code):
  m1, m2, m3, m4  -> SMILES for the 4 LNP components: ionizable, helper,
                     cholesterol, PEG-lipid (m3/m4 structures visually
                     confirm this: m3 is cholesterol, m4 is a PEG-lipid)
  p1, p2, p3, p4  -> matching mol% for m1..m4 (p4's 0-1.5 one-hot range in
                     their own code confirms it's PEG, always a small %)
  y1, y2          -> binary outcome labels. Their training code uses y2 as
                     "label", so y2 is treated as the primary readout here;
                     y1 is stored alongside it, not discarded.
  name            -> "{base_lipid_id}{plate_id}" e.g. "1A1P4" -> used as
                     formulation_id directly (already unique/dataset-scoped)
  family          -> unclear semantics from the data alone - stored in notes
                     rather than guessed at

full_iPhos_lipids.csv gives head/tail decomposition for the SAME m1
(ionizable) SMILES, joined on `name`.

iphos_targets.csv is wide-format raw per-plate binary hits: index = base
lipid ID (no plate suffix), columns P4..P16 = one binary value per plate.
Melted to long form and joined on `name = base_id + plate_col` back to
formulations already created from iphos_multiclass.csv. Rows with no
matching formulation are SKIPPED and counted (not fabricated), since we
have no p1-p4/m1-m4 composition for plate conditions that only appear in
the targets file.

iphos_smiles.txt is the deduplicated pool of all m1-m4 SMILES (mirrors
their own mols.csv generation step) - NOT joined by row order to anything.
It's redundant with lipids already upserted from m1-m4, so this script
only sweeps it for any additional SMILES not already seen, loaded as
lipid_class='other' since their component role (ionizable/helper/etc) is
unknown from this file alone.

Usage:
    python 04_populate_iphos.py \
        --multiclass-csv /home/em3g20/lnp/iphos_multiclass.csv \
        --lipids-csv /home/em3g20/lnp/full_iPhos_lipids.csv \
        --targets-csv /home/em3g20/lnp/iphos_targets.csv \
        --smiles-txt /home/em3g20/lnp/iphos_smiles.txt \
        --db /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint] [--limit N]

Phases (checkpointed, namespaced "iphos_"):
    1. iphos_register_sources
    2. iphos_load_head_tail_lookup   (in-memory, not persisted separately)
    3. iphos_load_multiclass         (lipids + formulations + y1/y2 experiments)
    4. iphos_load_targets            (extra raw-plate experiment rows)
    5. iphos_load_smiles_pool        (any leftover SMILES, class='other')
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
    print("[warn] RDKit not importable - lipids stored with raw SMILES only.", file=sys.stderr)

MULTICLASS_DATASET_ID = "iphos_multiclass"
LIPIDS_DATASET_ID = "iphos_full_lipids"
TARGETS_DATASET_ID = "iphos_targets"
SMILES_POOL_DATASET_ID = "iphos_smiles_pool"
SOURCE_URL = "https://doi.org/10.48550/arXiv.2308.01402 (via LipoBART repo)"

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
        return (None, None, None, None, None)
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return (None, None, None, None, None)
        return (Chem.MolToSmiles(mol), inchi.MolToInchiKey(mol),
                Descriptors.MolWt(mol), Descriptors.MolLogP(mol), Descriptors.TPSA(mol))
    except Exception as e:
        print(f"[warn] RDKit failed on {smiles!r}: {e}", file=sys.stderr)
        return (None, None, None, None, None)


def upsert_lipid(conn, smiles, lipid_class, source_dataset, head_smiles=None, tail1=None):
    if not smiles:
        return None
    canon, ikey, mw, logp, tpsa = canonicalize(smiles)
    dedup_key = canon or smiles
    cur = conn.execute("SELECT lipid_id, head_group_smiles FROM lipids WHERE canonical_smiles = ?", (dedup_key,))
    row = cur.fetchone()
    if row:
        lipid_id, existing_head = row
        # backfill head/tail if this call has it and the stored row doesn't
        if head_smiles and not existing_head:
            conn.execute(
                "UPDATE lipids SET head_group_smiles = ?, tail1_smiles = ? WHERE lipid_id = ?",
                (head_smiles, tail1, lipid_id),
            )
        return lipid_id
    cur = conn.execute(
        """INSERT INTO lipids
           (smiles, canonical_smiles, inchi_key, lipid_class, head_group_smiles, tail1_smiles,
            molecular_weight, logp, tpsa, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (smiles, canon, ikey, lipid_class, head_smiles, tail1, mw, logp, tpsa, source_dataset),
    )
    return cur.lastrowid


def register_source(conn, dataset_id, name, local_path, description, n_records):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'csv', ?, ?, ?)""",
        (dataset_id, name, SOURCE_URL, local_path, description, n_records, date.today().isoformat()),
    )
    conn.commit()


def count_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return sum(1 for _ in f) - 1


def build_head_tail_lookup(lipids_csv):
    """name -> (head_smiles, tail_smiles) from full_iPhos_lipids.csv"""
    lookup = {}
    with open(lipids_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            name = clean(row.get("") or row.get("name"))
            if name:
                lookup[name] = (clean(row.get("head")), clean(row.get("tail")))
    return lookup


def load_multiclass(conn, multiclass_csv, head_tail_lookup, limit=None):
    inserted_forms, inserted_exps, skipped = 0, 0, 0
    with open(multiclass_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                name = clean(row.get("name"))
                if not name:
                    skipped += 1
                    continue

                head, tail = head_tail_lookup.get(name, (None, None))

                ionizable_id = upsert_lipid(conn, clean(row.get("m1")), "ionizable",
                                             MULTICLASS_DATASET_ID, head_smiles=head, tail1=tail)
                helper_id = upsert_lipid(conn, clean(row.get("m2")), "helper", MULTICLASS_DATASET_ID)
                sterol_id = upsert_lipid(conn, clean(row.get("m3")), "sterol", MULTICLASS_DATASET_ID)
                peg_id = upsert_lipid(conn, clean(row.get("m4")), "peg", MULTICLASS_DATASET_ID)

                cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (name,))
                if not cur.fetchone():
                    conn.execute(
                        """INSERT INTO formulations
                           (formulation_id, source_dataset, ionizable_lipid_id, helper_lipid_id,
                            peg_lipid_id, sterol_lipid_id,
                            ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct, notes)
                           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                        (name, MULTICLASS_DATASET_ID, ionizable_id, helper_id, peg_id, sterol_id,
                         to_float(row.get("p1")), to_float(row.get("p2")),
                         to_float(row.get("p3")), to_float(row.get("p4")),
                         f"family={clean(row.get('family'))}"),
                    )
                    inserted_forms += 1

                for label_col in ("y1", "y2"):
                    val = to_float(row.get(label_col))
                    if val is not None:
                        conn.execute(
                            """INSERT INTO experiments
                               (formulation_id, source_dataset, value_name, value)
                               VALUES (?, ?, ?, ?)""",
                            (name, MULTICLASS_DATASET_ID, label_col, val),
                        )
                        inserted_exps += 1

                if i % 500 == 0 and i > 0:
                    conn.commit()
                    print(f"[iphos_load_multiclass] {i} rows ({inserted_forms} formulations, "
                          f"{inserted_exps} experiments, {skipped} skipped)")
            except Exception as e:
                skipped += 1
                print(f"[error] multiclass row {i}: {e}", file=sys.stderr)

    conn.commit()
    print(f"[iphos_load_multiclass] done: {inserted_forms} formulations, "
          f"{inserted_exps} experiments, {skipped} skipped")


def load_targets(conn, targets_csv, limit=None):
    """Wide -> long: index col = base_id, remaining cols = plate IDs (P4..P16).
    Only inserts an experiment row where formulation_id (base_id+plate_col)
    already exists from load_multiclass - never fabricates a formulation."""
    inserted, skipped_no_formulation, skipped_blank = 0, 0, 0
    with open(targets_csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        # The unnamed index column can show up as "" (blank header) or as
        # pandas' default "Unnamed: 0" depending on how the CSV was
        # exported - detect whichever is actually present rather than
        # assuming one form, so this doesn't silently no-op again.
        index_col = None
        for candidate in ("", "Unnamed: 0", "name"):
            if candidate in reader.fieldnames:
                index_col = candidate
                break
        if index_col is None:
            index_col = reader.fieldnames[0]
            print(f"[warn] no recognized index column name in {targets_csv}; "
                  f"falling back to first column '{index_col}'", file=sys.stderr)
        plate_cols = [c for c in reader.fieldnames if c != index_col]

        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            base_id = clean(row.get(index_col))
            if not base_id:
                continue
            for plate_col in plate_cols:
                val = to_float(row.get(plate_col))
                if val is None:
                    skipped_blank += 1
                    continue
                formulation_id = f"{base_id}{plate_col}"
                cur = conn.execute("SELECT 1 FROM formulations WHERE formulation_id = ?", (formulation_id,))
                if not cur.fetchone():
                    skipped_no_formulation += 1
                    continue
                conn.execute(
                    """INSERT INTO experiments
                       (formulation_id, source_dataset, value_name, value, replicate_label)
                       VALUES (?, ?, 'raw_plate_hit', ?, ?)""",
                    (formulation_id, TARGETS_DATASET_ID, val, plate_col),
                )
                inserted += 1
            if i % 200 == 0 and i > 0:
                conn.commit()
                print(f"[iphos_load_targets] {i} base lipids processed "
                      f"({inserted} inserted, {skipped_no_formulation} no matching formulation)")

    conn.commit()
    print(f"[iphos_load_targets] done: {inserted} inserted, "
          f"{skipped_no_formulation} skipped (no matching formulation - not fabricated), "
          f"{skipped_blank} skipped (blank value)")


def load_smiles_pool(conn, smiles_txt, limit=None):
    inserted, already_present = 0, 0
    with open(smiles_txt, encoding="utf-8-sig") as f:
        lines = [clean(l) for l in f.readlines()]
    lines = [l for l in lines if l and l.lower() != "smiles"]
    if limit:
        lines = lines[:limit]

    for i, smiles in enumerate(lines):
        canon, _, _, _, _ = canonicalize(smiles)
        cur = conn.execute("SELECT 1 FROM lipids WHERE canonical_smiles = ?", (canon or smiles,))
        if cur.fetchone():
            already_present += 1
            continue
        upsert_lipid(conn, smiles, "other", SMILES_POOL_DATASET_ID)
        inserted += 1
        if i % 1000 == 0 and i > 0:
            conn.commit()

    conn.commit()
    print(f"[iphos_load_smiles_pool] done: {inserted} new lipids, {already_present} already present")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--multiclass-csv", required=True)
    ap.add_argument("--lipids-csv", required=True)
    ap.add_argument("--targets-csv", required=True)
    ap.add_argument("--smiles-txt", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--reset-checkpoint", action="store_true")
    args = ap.parse_args()

    for p in (args.multiclass_csv, args.lipids_csv, args.targets_csv, args.smiles_txt):
        if not os.path.exists(p):
            sys.exit(f"File not found: {p}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db}")

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    if not phase_done(state, "iphos_register_sources"):
        register_source(conn, MULTICLASS_DATASET_ID, "iPhos multiclass (Ding et al.)", args.multiclass_csv,
                         "Formulation composition (m1-m4 SMILES, p1-p4 mol%) + y1/y2 binary labels",
                         count_rows(args.multiclass_csv))
        register_source(conn, LIPIDS_DATASET_ID, "iPhos ionizable lipid head/tail", args.lipids_csv,
                         "Head/tail decomposition of the m1 ionizable lipid, joined on name",
                         count_rows(args.lipids_csv))
        register_source(conn, TARGETS_DATASET_ID, "iPhos raw plate targets", args.targets_csv,
                         "Wide-format raw per-plate binary hits, base_id x plate_id",
                         count_rows(args.targets_csv))
        register_source(conn, SMILES_POOL_DATASET_ID, "iPhos SMILES pool", args.smiles_txt,
                         "Deduplicated pool of all m1-m4 SMILES (no row-order join to anything)",
                         None)
        mark_phase_done(args.db, state, "iphos_register_sources")
        print("[phase1] source_datasets rows registered")
    else:
        print("[phase1] already done, skipping")

    head_tail_lookup = build_head_tail_lookup(args.lipids_csv)
    print(f"[phase2] built head/tail lookup for {len(head_tail_lookup)} names")

    if not phase_done(state, "iphos_load_multiclass"):
        load_multiclass(conn, args.multiclass_csv, head_tail_lookup, limit=args.limit)
        mark_phase_done(args.db, state, "iphos_load_multiclass")
    else:
        print("[iphos_load_multiclass] already done, skipping")

    if not phase_done(state, "iphos_load_targets"):
        load_targets(conn, args.targets_csv, limit=args.limit)
        mark_phase_done(args.db, state, "iphos_load_targets")
    else:
        print("[iphos_load_targets] already done, skipping")

    if not phase_done(state, "iphos_load_smiles_pool"):
        load_smiles_pool(conn, args.smiles_txt, limit=args.limit)
        mark_phase_done(args.db, state, "iphos_load_smiles_pool")
    else:
        print("[iphos_load_smiles_pool] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()