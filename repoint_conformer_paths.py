#!/usr/bin/env python3
"""Repoint `lipid_structure_files` at the consolidated conformer store.

WHAT CHANGES
------------
Every `file_type='mol'` row's `local_path` moves from
    /scratch/em3g20/lnp_data/structures/lipid_<id>.mol
to the single store path
    /scratch/em3g20/lnp_data/conformers.sdf
and the duplicate registrations collapse to one row per lipid_id
(643,971 rows -> 618,976; the excess is 22,997 exact (lipid_id, local_path)
repeats plus 1,998 rows left over from an early run that wrote into
/home/em3g20/lnp/structures, a directory that is now empty).

`file_type` stays 'mol' on purpose. The record is still a MOL block; only its
container changed. Keeping the value means every query that counts
`file_type='mol'` -- export_figure_data.py has four -- keeps working with no
edit, and nothing downstream has to learn a new vocabulary.

No schema change either. A record is addressed by (file, record key); the file
is `local_path` and the record key is the `lipid_id` the row already carries.
Byte offsets live in conformers.sdf.idx and nowhere else, so appending to the
store can never leave the database holding a stale offset.

WHAT IS NOT TOUCHED
-------------------
The 12,498 'rtf' and 6,780 'prm' rows from LNPDB. Those are different files
with a different provenance and are left exactly as they are.

RUN ORDER -- THIS SCRIPT IS LAST
--------------------------------
1. sbatch submit_conformer_build.sh          build the store, verify it
2. free the scratch inodes (delete the loose .mol files)
3. move conformers.sdf and .idx onto scratch
4. this script                               <-- repoint the database

Step 2 has to come before step 4 ONLY while scratch is over its inode limit:
the database is in WAL mode, so even opening it requires creating -wal and
-shm files, and over quota that creation fails. The script probes for this up
front rather than failing halfway, so if scratch is writable for any reason
this can run immediately.

Dry run by default. Prints exactly what it would do and changes nothing.

    python3 repoint_conformer_paths.py /scratch/em3g20/lnp_data/lnp.db
    python3 repoint_conformer_paths.py /scratch/em3g20/lnp_data/lnp.db --apply
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conformer_store import ConformerStore, DEFAULT_SDF

ROLLBACK_DIR = Path(__file__).resolve().parent / "analysis" / "conformer_consolidation"


def check_writable(db_path):
    """SQLite needs to create sidecar files (-wal/-shm) beside the database.
    Prove the directory will accept one rather than discovering it mid-commit.

    NOTE: read the journal mode with `?mode=ro`, never `?immutable=1` --
    an immutable connection reports a default ('delete') rather than the
    file's real mode, which is how this was initially misdiagnosed. The
    authority is header byte 19: 1 = rollback journal, 2 = WAL.
    """
    d = Path(db_path).resolve().parent
    probe = d / ".repoint_write_probe"
    try:
        probe.touch()
        probe.unlink()
        return True, ""
    except OSError as exc:
        return False, str(exc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--sdf", default=DEFAULT_SDF)
    ap.add_argument("--apply", action="store_true",
                    help="actually write (default is a dry run)")
    ap.add_argument("--skip-store-check", action="store_true",
                    help="repoint even if the store is not where --sdf says; "
                         "only for repointing ahead of moving the file")
    args = ap.parse_args()

    # ---------------------------------------------------------------- checks
    store = ConformerStore(args.sdf)
    if not store.exists():
        msg = ("No conformer store at {}\n"
               "  Expected both that file and {}\n"
               "  Build it first: sbatch submit_conformer_build.sh"
               .format(store.sdf_path, str(store.sdf_path) + ".idx"))
        if not args.skip_store_check:
            sys.exit(msg)
        print("WARNING: " + msg + "\n(continuing because --skip-store-check)\n")
        store_ids = None
    else:
        store_ids = set(store.index)
        print("store: {} records in {}".format(len(store_ids), store.sdf_path))

    conn = sqlite3.connect(args.db_path)

    n_rows, n_lipids = conn.execute(
        "SELECT COUNT(*), COUNT(DISTINCT lipid_id) "
        "FROM lipid_structure_files WHERE file_type='mol'").fetchone()
    print("database: {} 'mol' rows covering {} distinct lipid_ids "
          "({} duplicate rows)".format(n_rows, n_lipids, n_rows - n_lipids))

    untouched = conn.execute(
        "SELECT file_type, COUNT(*) FROM lipid_structure_files "
        "WHERE file_type != 'mol' GROUP BY 1 ORDER BY 1").fetchall()
    print("not touched by this script: "
          + ", ".join("{} {} rows".format(n, t) for t, n in untouched))

    db_ids = {r[0] for r in conn.execute(
        "SELECT DISTINCT lipid_id FROM lipid_structure_files WHERE file_type='mol'")}

    # Refuse to point a row at a record the store does not hold. A row saying
    # "the conformer is in conformers.sdf" when it is not there is worse than
    # the row it replaces, because the file it used to name was real.
    if store_ids is not None:
        missing = db_ids - store_ids
        extra = store_ids - db_ids
        print("\nreconciliation:")
        print("  registered lipids with no record in the store: {}".format(len(missing)))
        print("  store records not registered in the database : {}".format(len(extra)))
        if missing:
            print("\nREFUSING TO PROCEED: {} registered lipid(s) have no record in "
                  "the store, e.g. {}".format(len(missing), sorted(missing)[:10]))
            print("Those rows currently name a real file. Repointing them at the "
                  "store would make them name nothing.")
            print("Rebuild the store from the full structures directory, or "
                  "investigate those lipids, before repointing.")
            conn.close()
            return 1
        if extra:
            print("  ({} store record(s) are not registered; run "
                  "register_3d_structures.py afterwards to add them)".format(len(extra)))

    # -------------------------------------------------------- the row we keep
    # Keep the lowest file_id per lipid_id: the earliest registration, and a
    # stable, reproducible choice rather than whichever row the planner meets
    # first.
    keep = {r[0]: r[1] for r in conn.execute(
        "SELECT lipid_id, MIN(file_id) FROM lipid_structure_files "
        "WHERE file_type='mol' GROUP BY lipid_id")}
    doomed = [r[0] for r in conn.execute(
        "SELECT file_id FROM lipid_structure_files WHERE file_type='mol' "
        "AND file_id NOT IN (SELECT MIN(file_id) FROM lipid_structure_files "
        "WHERE file_type='mol' GROUP BY lipid_id)")]

    sdf_str = str(store.sdf_path)
    already = conn.execute(
        "SELECT COUNT(*) FROM lipid_structure_files WHERE file_type='mol' "
        "AND local_path = ?", (sdf_str,)).fetchone()[0]

    print("\nplan:")
    print("  keep   {} rows (one per lipid_id, the lowest file_id)".format(len(keep)))
    print("  delete {} duplicate rows".format(len(doomed)))
    print("  set local_path = {} on the kept rows".format(sdf_str))
    if already:
        print("  ({} row(s) already point there; this run is partly a re-run)".format(already))

    if not args.apply:
        print("\nDRY RUN -- nothing was written. Re-run with --apply.")
        conn.close()
        return 0

    ok, why = check_writable(args.db_path)
    if not ok:
        print("\nCANNOT WRITE: the directory holding the database will not accept a "
              "new file:\n  {}".format(why))
        print("The database is in WAL mode, so SQLite must be able to create -wal "
              "and -shm files beside it. Free the scratch inodes first (step 2 "
              "above), then re-run.")
        conn.close()
        return 1

    # ------------------------------------------------------------- rollback
    # Written BEFORE the change, and the change is refused if it cannot be
    # written, because the duplicate rows are about to be deleted and the
    # original paths are about to be overwritten -- neither is recoverable from
    # the database afterwards.
    ROLLBACK_DIR.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%dT%H%M%S")
    rb = ROLLBACK_DIR / "rollback_repoint_{}.sql".format(stamp)
    rows = conn.execute(
        "SELECT file_id, lipid_id, formulation_id, file_type, local_path, "
        "generated_by, source_dataset FROM lipid_structure_files "
        "WHERE file_type='mol' ORDER BY file_id").fetchall()

    def lit(v):
        if v is None:
            return "NULL"
        if isinstance(v, (int, float)):
            return str(v)
        return "'" + str(v).replace("'", "''") + "'"

    with open(rb, "w") as fh:
        fh.write("-- Restores lipid_structure_files' 'mol' rows to their state\n")
        fh.write("-- before repoint_conformer_paths.py ran at {}.\n".format(stamp))
        fh.write("-- Deletes every current 'mol' row and reinserts all {} original\n"
                 "-- rows with their original file_id values and paths.\n".format(len(rows)))
        fh.write("-- NOTE: this restores the DATABASE only. The loose .mol files it\n")
        fh.write("-- names are gone unless they were kept or regenerated\n")
        fh.write("-- (embedding is seeded, randomSeed=42, so it is reproducible).\n")
        fh.write("BEGIN TRANSACTION;\n")
        fh.write("DELETE FROM lipid_structure_files WHERE file_type='mol';\n")
        for r in rows:
            fh.write("INSERT INTO lipid_structure_files "
                     "(file_id, lipid_id, formulation_id, file_type, local_path, "
                     "generated_by, source_dataset) VALUES ({});\n".format(
                         ", ".join(lit(v) for v in r)))
        fh.write("COMMIT;\n")
    print("\nrollback written: {} ({:.1f} MB, {} rows)".format(
        rb, rb.stat().st_size / 1e6, len(rows)))

    # --------------------------------------------------------------- apply
    print("applying...")
    conn.execute("BEGIN")
    try:
        conn.execute(
            "DELETE FROM lipid_structure_files WHERE file_type='mol' "
            "AND file_id NOT IN (SELECT MIN(file_id) FROM lipid_structure_files "
            "WHERE file_type='mol' GROUP BY lipid_id)")
        conn.execute(
            "UPDATE lipid_structure_files SET local_path = ? WHERE file_type='mol'",
            (sdf_str,))
        conn.commit()
    except Exception:
        conn.rollback()
        raise

    # ------------------------------------------------------------- verify
    n_rows2, n_lipids2 = conn.execute(
        "SELECT COUNT(*), COUNT(DISTINCT lipid_id) "
        "FROM lipid_structure_files WHERE file_type='mol'").fetchone()
    paths = conn.execute(
        "SELECT local_path, COUNT(*) FROM lipid_structure_files "
        "WHERE file_type='mol' GROUP BY 1").fetchall()
    untouched2 = conn.execute(
        "SELECT file_type, COUNT(*) FROM lipid_structure_files "
        "WHERE file_type != 'mol' GROUP BY 1 ORDER BY 1").fetchall()

    print("\nafter:")
    print("  'mol' rows: {} covering {} distinct lipid_ids".format(n_rows2, n_lipids2))
    for p, n in paths:
        print("  {} rows -> {}".format(n, p))
    print("  other rows unchanged: "
          + ", ".join("{} {} rows".format(n, t) for t, n in untouched2))

    problems = []
    if n_rows2 != n_lipids2:
        problems.append("still {} duplicate rows".format(n_rows2 - n_lipids2))
    if n_lipids2 != n_lipids:
        problems.append("lipid coverage changed: {} -> {}".format(n_lipids, n_lipids2))
    if len(paths) != 1 or paths[0][0] != sdf_str:
        problems.append("rows do not all point at the store")
    if untouched2 != untouched:
        problems.append("rtf/prm rows changed, they should not have")
    print("\n" + ("OK: " + str(n_lipids2) + " lipids, one row each, all pointing at the store"
                  if not problems else "PROBLEMS: " + "; ".join(problems)))
    conn.close()
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())
