#!/usr/bin/env python3
"""
16_populate_swisslipids.py

Populate the `lipids` table (only) from the Swiss Lipids export
(lipids.tsv, ~780K rows, downloaded from https://www.swisslipids.org/).

IMPORTANT — scope of this script:
Swiss Lipids is a pure structure/reference knowledgebase. It contains no
formulation composition and no bioactivity/delivery measurements, so this
script does NOT touch `formulations`, `experiments`, or
`physicochemical_measurements`. It only upserts lipid structures into
`lipids`, deduplicating against whatever is already there (e.g. lipids
already inserted from LNP_ML, AGILE, LNPDB, iPhos, etc).

This is the same file some entries in your notes referred to as
"lipoBART.tsv" - that file IS the Swiss Lipids lipids.tsv export, not the
Sanofi LipoBART repo's own data. The LipoBART method itself just
fine-tunes an LLM (MegaMolBART) on Swiss Lipids structures; it isn't a
separate dataset with its own measurements. Registered here under
dataset_id 'swisslipids' (not 'lipobart') to avoid that confusion going
forward.

Column semantics used from lipids.tsv (tab-separated, header row):
    Lipid ID              -> lipid_code (Swiss Lipids' own ID, e.g. SLM:000000002)
    Name                   -> common_name
    Lipid class*             -> lipid_class (raw Swiss Lipids class string,
                                kept as-is rather than remapped to your
                                ionizable/helper/peg/sterol vocabulary,
                                since these are reference lipids, not
                                formulation components)
    SMILES (pH7.3)             -> smiles (used to derive canonical_smiles
                                and inchi_key via RDKit; this is the
                                protonation-state-adjusted structure, so
                                also stored in protonated_smiles)
    InChI key (pH7.3)             -> used only as a fallback if RDKit
                                fails to parse the SMILES
    Mass (pH7.3)                    -> molecular_weight (fallback if
                                RDKit MolWt can't be computed)

Rows with 'Level' == 'Class' (i.e. no single defined structure, R-group
SMILES like the isovaleryl-ceramide example) are SKIPPED and counted, not
inserted with a garbage/partial SMILES - only Level == 'Structure' /
'Species' rows with a fully resolvable SMILES go in. Adjust
SKIP_LEVELS below if you want to change this policy.

Usage:
    python 16_populate_swisslipids.py \
        --tsv /home/em3g20/lnp/data/lipoBART.tsv \
        --db /scratch/em3g20/lnp_data/lnp.db \
        [--reset-checkpoint] [--limit N]

Phases (checkpointed, namespaced "swisslipids_"):
    1. swisslipids_register_source
    2. swisslipids_load_lipids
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

DATASET_ID = "swisslipids"
SOURCE_URL = "https://www.swisslipids.org/"
CHECKPOINT_SUFFIX = ".checkpoint.json"

# R-group / class-level entries have no single resolvable structure -
# skip rather than insert a garbage partial SMILES (e.g. "...NC([*])=O").
SKIP_LEVELS = {"Class"}

# Increase CSV field size limit - some Synonyms*/Components* fields in
# this export are very long.
csv.field_size_limit(sys.maxsize)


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
    conn.execute("PRAGMA synchronous=NORMAL;")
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
    """Returns (canonical_smiles, inchi_key, mol_wt)."""
    if not smiles or not HAVE_RDKIT:
        return (None, None, None)
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return (None, None, None)
        return (Chem.MolToSmiles(mol), inchi.MolToInchiKey(mol), Descriptors.MolWt(mol))
    except Exception as e:
        print(f"[warn] RDKit failed on {smiles!r}: {e}", file=sys.stderr)
        return (None, None, None)


def register_source(conn, local_path, n_records):
    conn.execute(
        """INSERT OR REPLACE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, n_records, date_added)
           VALUES (?, ?, ?, ?, 'tsv', ?, ?, ?)""",
        (
            DATASET_ID,
            "Swiss Lipids reference export",
            SOURCE_URL,
            local_path,
            "Lipid structure knowledgebase (~780K lipid structures); reference/structure "
            "corpus only, no formulation or bioactivity data. Previously mislabelled "
            "'lipoBART.tsv' - this IS the Swiss Lipids lipids.tsv export.",
            n_records,
            date.today().isoformat(),
        ),
    )
    conn.commit()


def count_rows(path):
    # Swiss Lipids' export isn't clean UTF-8 (e.g. stray Latin-1 bytes in
    # Synonyms*/Name fields) - errors="replace" swaps undecodable bytes
    # for U+FFFD rather than crashing. Only affects a handful of display
    # characters in name/synonym fields; SMILES/InChI/numeric columns are
    # pure ASCII and unaffected.
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as f:
        return sum(1 for _ in f) - 1


def upsert_lipid(conn, row):
    """Insert into lipids if not already present (dedup on canonical_smiles).
    Returns 'inserted', 'skipped_level', 'skipped_no_smiles', or 'duplicate'."""
    level = clean(row.get("Level"))
    if level in SKIP_LEVELS:
        return "skipped_level"

    raw_smiles = clean(row.get("SMILES (pH7.3)"))
    if not raw_smiles:
        return "skipped_no_smiles"

    canon, ikey, mol_wt = canonicalize(raw_smiles)
    dedup_key = canon or raw_smiles

    cur = conn.execute("SELECT 1 FROM lipids WHERE canonical_smiles = ?", (dedup_key,))
    if cur.fetchone():
        return "duplicate"

    # Fallbacks if RDKit couldn't parse
    if ikey is None:
        ikey = clean(row.get("InChI key (pH7.3)"))
    if mol_wt is None:
        mol_wt = to_float(row.get("Mass (pH7.3)"))

    conn.execute(
        """INSERT INTO lipids
           (smiles, protonated_smiles, canonical_smiles, inchi_key, lipid_class,
            common_name, lipid_code, molecular_weight, source_dataset)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        (
            raw_smiles,
            raw_smiles,  # SMILES (pH7.3) is already the protonated/physiological form
            canon,
            ikey,
            clean(row.get("Lipid class*")),
            clean(row.get("Name")),
            clean(row.get("Lipid ID")),
            mol_wt,
            DATASET_ID,
        ),
    )
    return "inserted"


def load_lipids(conn, tsv_path, limit=None):
    counts = {"inserted": 0, "duplicate": 0, "skipped_level": 0, "skipped_no_smiles": 0, "error": 0}
    with open(tsv_path, newline="", encoding="utf-8-sig", errors="replace") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for i, row in enumerate(reader):
            if limit and i >= limit:
                break
            try:
                result = upsert_lipid(conn, row)
                counts[result] += 1
            except Exception as e:
                counts["error"] += 1
                print(f"[error] row {i} (Lipid ID={row.get('Lipid ID')}): {e}", file=sys.stderr)

            if i % 2000 == 0 and i > 0:
                conn.commit()
                print(f"[swisslipids_load_lipids] {i} rows processed - {counts}")

    conn.commit()
    print(f"[swisslipids_load_lipids] done: {counts}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--reset-checkpoint", action="store_true")
    args = ap.parse_args()

    if not os.path.exists(args.tsv):
        sys.exit(f"File not found: {args.tsv}")
    if not os.path.exists(args.db):
        sys.exit(f"DB not found: {args.db}")

    state = load_checkpoint(args.db, reset=args.reset_checkpoint)
    conn = get_conn(args.db)

    if not phase_done(state, "swisslipids_register_source"):
        n = count_rows(args.tsv)
        register_source(conn, args.tsv, n)
        mark_phase_done(args.db, state, "swisslipids_register_source")
        print(f"[phase1] source_datasets row registered ({n} rows in file)")
    else:
        print("[phase1] already done, skipping")

    if not phase_done(state, "swisslipids_load_lipids"):
        load_lipids(conn, args.tsv, limit=args.limit)
        mark_phase_done(args.db, state, "swisslipids_load_lipids")
    else:
        print("[swisslipids_load_lipids] already done, skipping")

    conn.close()
    print("All phases complete.")


if __name__ == "__main__":
    main()