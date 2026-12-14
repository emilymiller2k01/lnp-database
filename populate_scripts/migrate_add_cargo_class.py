#!/usr/bin/env python3
"""
migrate_add_cargo_class.py

One-time (re-runnable) migration: adds a persisted `cargo_class` column to
the `experiments` table in lnp.db, populated using the SAME classify_cargo()
rules validated this session across export_figure_data.py / explore_lnp.py /
export_mrna_vs_rnp_data.py / spot_check_rnp_outliers.py.

WHY THIS EXISTS:
  Every downstream consumer was independently re-deriving cargo_class from
  raw cargo_type/target_gene at read time, via separately-maintained copies
  of classify_cargo(). That's exactly how the "mRNA (Cre recombinase)" bug
  and the GFP/base_editor bug both slipped through initially -- one copy
  drifted from the others. This migration makes the validated classification
  a queryable column on the live database instead, so ANY future script
  (including your figure-generation script, if you ever point it at the DB
  directly instead of the CSVs) can just `SELECT cargo_class FROM
  experiments` rather than reimplementing the bucketing rules yet again.

STALENESS -- READ THIS BEFORE RELYING ON IT:
  cargo_class is a SNAPSHOT, not a live view. It does NOT auto-update. If
  you (a) load a new source dataset (new experiments rows), or (b) change
  classify_cargo()'s rules again in the future, you must re-run this script
  to refresh it. It's idempotent and safe to run as many times as you like
  -- every run recomputes cargo_class for every row from the current
  cargo_type/target_gene values and overwrites what was there. New rows
  added since the last run will show cargo_class IS NULL until you re-run
  this (the summary below reports that count explicitly so it's never a
  silent gap).

USAGE:
    # Preview only -- no writes. Shows the class distribution this would
    # produce, and (if the column already exists) how many rows would
    # actually change value:
    python migrate_add_cargo_class.py /scratch/em3g20/lnp_data/lnp.db --dry-run

    # Actually add the column(s) (if missing) and (re)populate them:
    python migrate_add_cargo_class.py /scratch/em3g20/lnp_data/lnp.db --commit

Adds two columns to `experiments` (skipped if already present):
    cargo_class              TEXT   RNP / mRNA / siRNA / ASO /
                                     Barcode/tracer / pDNA/plasmid /
                                     Protein (non-RNP) / unlabeled /
                                     AMBIGUOUS
    cargo_class_computed_at  TEXT   ISO-8601 UTC timestamp of the run that
                                     last set it -- so staleness is at least
                                     detectable rather than silent.

Scoped to the `experiments` table only. No other table is touched, and
--dry-run performs zero writes (verified below against a synthetic db
before being run against the live one).
"""

import argparse
import re
import sqlite3
from collections import Counter
from datetime import datetime, timezone


# ---------------------------------------------------------------------
# cargo_type -> cargo_class (identical to export_figure_data.py /
# explore_lnp.py / export_mrna_vs_rnp_data.py / spot_check_rnp_outliers.py
# -- do not let this drift. If you change the rules, change them in ALL of
# these AND re-run this migration with --commit.
# ---------------------------------------------------------------------
def classify_cargo(raw, target_gene=None):
    if raw is None or str(raw).strip() == "":
        return "unlabeled"
    s = str(raw).lower()
    if "rnp" in s:
        return "RNP"
    if "cre recombinase" in s and "mrna" not in s:
        return "Protein (non-RNP)"
    if "sirna" in s:
        return "siRNA"
    if re.search(r"\baso\b", s):
        return "ASO"
    if "barcode" in s:
        return "Barcode/tracer"
    if raw == "pAD123::INR7":
        return "pDNA/plasmid"
    if "plasmid" in s or raw in ("pDNA", "DNA", "DNA_barcode"):
        return "pDNA/plasmid"
    if raw in ("GFP", "base_editor"):
        tg = str(target_gene).strip().lower() if target_gene is not None else ""
        if tg == "mrna":
            return "mRNA"
        if tg == "pdna":
            return "pDNA/plasmid"
        return "AMBIGUOUS"
    if "mrna" in s or raw in (
        "FLuc", "RLuc", "hEPO", "FVII", "EGFP mRNA",
        "EGFP mRNA (Moderna benchmark/control)", "EGFP mRNA (Control benchmark/control)", "Fluc mRNA",
    ):
        return "mRNA"
    if "protein" in s:
        return "Protein (non-RNP)"
    return "AMBIGUOUS"


def existing_columns(conn):
    return {row[1] for row in conn.execute("PRAGMA table_info(experiments)")}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--dry-run", action="store_true", help="preview only, no writes at all")
    g.add_argument("--commit", action="store_true", help="add the column(s) if missing and (re)populate them")
    args = p.parse_args()

    conn = sqlite3.connect(args.db_path)
    cols_before = existing_columns(conn)
    has_column = "cargo_class" in cols_before

    # Pull raw data plus the CURRENT stored cargo_class (if the column
    # exists yet) so a dry-run can report a real "would this actually
    # change anything" diff, not just the target distribution.
    if has_column:
        rows = conn.execute(
            "SELECT experiment_id, cargo_type, target_gene, cargo_class FROM experiments"
        ).fetchall()
    else:
        rows = [(eid, ct, tg, None) for eid, ct, tg in
                conn.execute("SELECT experiment_id, cargo_type, target_gene FROM experiments")]

    new_dist = Counter()
    old_dist = Counter()
    n_changed = 0
    n_was_null = 0
    updates = []
    for experiment_id, cargo_type, target_gene, old_class in rows:
        new_class = classify_cargo(cargo_type, target_gene)
        new_dist[new_class] += 1
        old_dist[old_class if old_class is not None else "(NULL)"] += 1
        if old_class is None:
            n_was_null += 1
        if old_class != new_class:
            n_changed += 1
        updates.append((new_class, experiment_id))

    print(f"Rows in experiments: {len(rows)}")
    print(f"cargo_class column currently exists: {has_column}")
    if has_column:
        print(f"  rows currently NULL: {n_was_null}")
    print(f"\nTarget cargo_class distribution (what --commit would write):")
    for cls, n in new_dist.most_common():
        print(f"  {cls:20s} {n}")

    if has_column:
        print(f"\nRows whose stored cargo_class would CHANGE: {n_changed}")
        if n_changed and n_changed <= 20:
            for experiment_id, cargo_type, target_gene, old_class in rows:
                new_class = classify_cargo(cargo_type, target_gene)
                if old_class != new_class:
                    print(f"    experiment_id={experiment_id}  cargo_type={cargo_type!r}  "
                          f"target_gene={target_gene!r}  {old_class!r} -> {new_class!r}")

    if args.dry_run:
        print("\n[DRY RUN] No changes written.")
        conn.close()
        return

    # --commit from here on
    if "cargo_class" not in cols_before:
        conn.execute("ALTER TABLE experiments ADD COLUMN cargo_class TEXT")
        print("\nAdded column: cargo_class")
    if "cargo_class_computed_at" not in cols_before:
        conn.execute("ALTER TABLE experiments ADD COLUMN cargo_class_computed_at TEXT")
        print("Added column: cargo_class_computed_at")

    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    conn.executemany(
        "UPDATE experiments SET cargo_class = ?, cargo_class_computed_at = ? WHERE experiment_id = ?",
        [(new_class, now, experiment_id) for new_class, experiment_id in updates],
    )
    conn.commit()
    print(f"\nWrote cargo_class for {len(updates)} rows (cargo_class_computed_at = {now}).")
    conn.close()


if __name__ == "__main__":
    main()