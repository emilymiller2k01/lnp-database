#!/usr/bin/env python3
"""
list_lipid_sources.py

Lists every source dataset that contributed lipids to the `lipids`
table, with a per-source lipid count and (where available) the dataset's
full name and source URL from `source_datasets`.

Usage:
    python list_lipid_sources.py /scratch/em3g20/lnp_data/lnp.db
    python list_lipid_sources.py /scratch/em3g20/lnp_data/lnp.db --csv /scratch/em3g20/lnp_data/lipid_sources.csv
"""

import argparse
import csv
import sqlite3


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--csv", type=str, default=None, help="Optional path to also write a CSV file.")
    args = p.parse_args()

    conn = sqlite3.connect(args.db_path)
    rows = conn.execute("""
        SELECT l.source_dataset,
               sd.dataset_name,
               sd.source_url,
               COUNT(*) AS n_lipids
        FROM lipids l
        LEFT JOIN source_datasets sd ON l.source_dataset = sd.dataset_id
        GROUP BY l.source_dataset
        ORDER BY n_lipids DESC
    """).fetchall()
    conn.close()

    total = sum(r[3] for r in rows)
    print(f"{'source_dataset':35s} {'n_lipids':>10s}  dataset_name")
    print("-" * 90)
    for source_dataset, dataset_name, source_url, n_lipids in rows:
        label = source_dataset if source_dataset is not None else "(none / NULL)"
        name = dataset_name or "(not in source_datasets table)"
        print(f"{label:35s} {n_lipids:>10,}  {name}")
    print("-" * 90)
    print(f"{'TOTAL':35s} {total:>10,}  across {len(rows)} distinct sources")

    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["source_dataset", "dataset_name", "source_url", "n_lipids"])
            for source_dataset, dataset_name, source_url, n_lipids in rows:
                w.writerow([source_dataset, dataset_name or "", source_url or "", n_lipids])
        print(f"\nWrote {args.csv}")


if __name__ == "__main__":
    main()