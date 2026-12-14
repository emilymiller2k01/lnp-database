#!/usr/bin/env python3
"""
register_3d_structures.py

Sequential, fast pass that records the .mol files produced by
generate_3d_parallel.py (run as one or many shards) into the
`lipid_structure_files` table. Run this once after all shards have
finished (or partway through, if you want a progress checkpoint --
it's idempotent and safe to re-run).

The generation script deliberately never touches the database (so shards
can run concurrently without sqlite write contention); this script is the
single sequential step that reconciles the output directory with the db.

PERFORMANCE NOTE (rewritten after the first version hung on 618,904
files): the original version called one `SELECT ... WHERE lipid_id = ?`
per file to check already_registered(). If `lipid_structure_files`
doesn't have an index on lipid_id, each of those is a full table scan of
a table that's also growing as this script inserts into it -- effectively
O(n^2) over 600K+ files, which can run for a very long time with zero
output (the original only printed at the very start and the very end).
This version instead does ONE query up front to load every
already-registered lipid_id into memory, then does O(1) in-memory
lookups per file, batches inserts, commits periodically (so a later
interrupt doesn't lose all progress), and prints progress as it goes so
a long run doesn't look hung.

CONSOLIDATED STORE: conformers now live as records in one multi-record SDF
(see conformer_store.py) rather than as 619k loose files, because the loose
files were 37% of the scratch *inode* quota. A lipid counts as having a 3D
structure if it is a loose .mol file in structures_dir OR a record in the
store; the store wins when both, since that is where the conformer will still
be tomorrow. `file_type` stays 'mol' -- the record is still a MOL block, only
its container changed -- so every query that counts file_type='mol' keeps
working untouched. The record key is the lipid_id the row already carries, so
no schema change is needed either: local_path names the file, lipid_id names
the record within it.

Usage:
    python register_3d_structures.py /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/structures
    python register_3d_structures.py /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/structures --dry-run
    python register_3d_structures.py lnp.db --sdf /scratch/em3g20/lnp_data/conformers.sdf
"""

import argparse
import re
import sqlite3
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conformer_store import ConformerStore, DEFAULT_SDF

_FNAME_RE = re.compile(r"^lipid_(\d+)\.mol$")
COMMIT_EVERY = 20000


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("structures_dir", nargs="?",
                   help="Directory of loose lipid_<id>.mol files. Optional once "
                        "the conformers have been consolidated into the store.")
    p.add_argument("--sdf", default=DEFAULT_SDF,
                   help=f"Consolidated conformer SDF (default: {DEFAULT_SDF})")
    p.add_argument("--no-sdf", action="store_true",
                   help="Ignore the consolidated store; register only loose files.")
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args()

    # Build {lipid_id: path_to_register} from both possible homes.
    # Insertion order matters: loose files first, store second, so that a lipid
    # present in both ends up registered against the store (the durable copy).
    to_register = {}

    if args.structures_dir:
        structures_dir = Path(args.structures_dir)
        if not structures_dir.is_dir():
            sys.exit(f"Not a directory: {structures_dir}")
        print("Scanning structures directory...")
        for path in sorted(structures_dir.glob("lipid_*.mol")):
            m = _FNAME_RE.match(path.name)
            if m:
                to_register[int(m.group(1))] = str(path)
        print(f"Found {len(to_register)} .mol files in {structures_dir}")

    if not args.no_sdf:
        store = ConformerStore(args.sdf)
        if store.exists():
            n_only_in_store = 0
            for lipid_id in store.index:
                if lipid_id not in to_register:
                    n_only_in_store += 1
                to_register[lipid_id] = str(store.sdf_path)
            print(f"Found {len(store)} records in {store.sdf_path} "
                  f"({n_only_in_store} not present as loose files)")
        else:
            print(f"No conformer store at {args.sdf} (ignoring)")

    if not to_register:
        sys.exit("Nothing to register: no loose .mol files and no conformer store.\n"
                 "Pass a structures_dir, or build the store with conformer_store.py.")

    conn = sqlite3.connect(args.db_path)
    mol_files = sorted(to_register.items())
    print(f"{len(mol_files)} lipid(s) to reconcile with the database")

    print("Loading already-registered lipid_ids (one query, not one per file)...")
    already = {
        row[0] for row in conn.execute(
            "SELECT lipid_id FROM lipid_structure_files WHERE file_type = 'mol'"
        )
    }
    print(f"{len(already)} already registered.")

    n_new = n_already = n_skipped_name = 0
    pending_inserts = []
    t0 = time.time()

    def flush():
        nonlocal pending_inserts
        if pending_inserts and not args.dry_run:
            conn.executemany(
                """INSERT INTO lipid_structure_files
                   (lipid_id, file_type, local_path, generated_by)
                   VALUES (?, 'mol', ?, 'RDKit_ETKDG')""",
                pending_inserts,
            )
            conn.commit()
        pending_inserts = []

    for i, (lipid_id, path) in enumerate(mol_files, 1):
        if lipid_id in already:
            n_already += 1
            continue

        pending_inserts.append((lipid_id, path))
        already.add(lipid_id)  # guards against a duplicate filename in this same run double-inserting
        n_new += 1

        if len(pending_inserts) >= COMMIT_EVERY:
            flush()

        if i % 50000 == 0 or i == len(mol_files):
            elapsed = time.time() - t0
            rate = i / elapsed if elapsed else 0
            print(f"  {i}/{len(mol_files)} scanned ({n_new} new, {n_already} already present) "
                  f"- {rate:.0f}/s")

    flush()
    conn.close()

    verb = "would register" if args.dry_run else "registered"
    print(f"{verb.capitalize()}: {n_new} new, {n_already} already present.")
    if n_skipped_name:
        print(f"{n_skipped_name} filenames didn't match lipid_<id>.mol and were skipped.")


if __name__ == "__main__":
    main()