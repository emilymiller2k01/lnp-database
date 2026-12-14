#!/usr/bin/env python3
"""
export_3d_targets.py

One-time, single-connection export of (lipid_id, canonical_smiles) from
the `lipids` table to a flat TSV file, so the 50-shard SLURM array job in
generate_3d_parallel.py never needs to open the live sqlite database at
all.

Why this exists: sqlite over a network/parallel filesystem (Lustre, NFS)
relies on POSIX advisory locking that many such filesystems handle badly
under concurrent access from many client processes at once. With 50
array shards each opening the same db file around the same moment,
that's exactly the access pattern that trips it up -- the symptom is
"unable to open database file" from ANY process touching the file while
the array job is live, even a plain read-only `sqlite3` CLI query, not
just the array job's own connections. This export removes that risk
entirely: one connection, one read, then every shard works off a plain
file with no locking semantics at all.

If you hit "sqlite3.OperationalError: unable to open database file" even
for this single, sequential, read-only connection -- with no other
process holding it open -- that's consistent with the underlying
filesystem (Lustre in particular) not honoring the POSIX advisory locks
SQLite needs even just to open a database for reading. `stat`/`readlink`
don't exercise that locking layer at all, so they can succeed on a path
that SQLite still can't open. This script opens with SQLite's documented
`nolock=1` URI option as a result, which skips locking entirely -- safe
here because this is a one-shot read of a snapshot, not something that
needs write-safety guarantees against concurrent writers. Falls back to
a normal connection if the SQLite build doesn't support the URI form.

Usage:
    python export_3d_targets.py /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/lnp_3d_targets.tsv

Then pass the resulting file to generate_3d_parallel.py via
--targets-file instead of letting it query the database directly.
"""

import argparse
import sqlite3
import sys


def open_db_for_read(db_path: str) -> sqlite3.Connection:
    try:
        uri = f"file:{db_path}?mode=ro&nolock=1"
        conn = sqlite3.connect(uri, uri=True)
        # SELECT 1 is a constant expression -- SQLite can answer it without
        # ever touching the db file's actual pages, so it does NOT prove
        # the connection can really read table data. Force a genuine read
        # of a real row instead, so a failure here is trustworthy.
        conn.execute("SELECT lipid_id FROM lipids LIMIT 1").fetchone()
        print("Opened with nolock=1 successfully.", file=sys.stderr)
        return conn
    except sqlite3.OperationalError as e:
        print(f"nolock=1 open failed ({e}); trying a normal connection instead.", file=sys.stderr)
        return sqlite3.connect(db_path)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("out_path")
    args = p.parse_args()

    conn = open_db_for_read(args.db_path)
    rows = conn.execute(
        "SELECT lipid_id, canonical_smiles FROM lipids "
        "WHERE canonical_smiles IS NOT NULL AND canonical_smiles != ''"
    ).fetchall()
    conn.close()

    n_bad = 0
    with open(args.out_path, "w") as f:
        for lipid_id, smiles in rows:
            if "\t" in smiles or "\n" in smiles:
                # shouldn't happen for a SMILES string, but guard rather
                # than corrupt the TSV
                n_bad += 1
                continue
            f.write(f"{lipid_id}\t{smiles}\n")

    msg = f"Wrote {len(rows) - n_bad} targets to {args.out_path}"
    if n_bad:
        msg += f" ({n_bad} skipped -- contained a tab/newline, unexpected for a SMILES string)"
    print(msg)


if __name__ == "__main__":
    main()