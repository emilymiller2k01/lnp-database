#!/usr/bin/env python3
"""
profile_db.py

One-off profiling pass over lnp.db: row counts for every table plus
breakdowns of the categorical fields that matter for the paper figures
(lipid class, source dataset, cargo type, model/species, delivery
target, measurement coverage). Run once, paste/upload the output --
this decides which figures are actually possible before any plotting
code gets written, since several tables in the schema may be sparse or
unpopulated for this particular data snapshot.

Usage:
    python profile_db.py /scratch/em3g20/lnp_data/lnp.db
"""

import sqlite3
import sys


def main():
    db_path = sys.argv[1] if len(sys.argv) > 1 else "/scratch/em3g20/lnp_data/lnp.db"
    conn = sqlite3.connect(db_path)

    def q(sql):
        return conn.execute(sql).fetchall()

    def section(title):
        print()
        print("=" * 70)
        print(title)
        print("=" * 70)

    section("TABLE ROW COUNTS")
    tables = [r[0] for r in q("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
    for t in tables:
        try:
            cnt = q(f"SELECT COUNT(*) FROM {t}")[0][0]
            print(f"{t:35s} {cnt:>10,}")
        except Exception as e:
            print(f"{t:35s} ERROR: {e}")

    section("SOURCE DATASETS")
    for row in q("SELECT dataset_id, dataset_name, n_records FROM source_datasets ORDER BY dataset_id"):
        print(" ", row)

    section("LIPIDS")
    print("by lipid_class:")
    for row in q("SELECT lipid_class, COUNT(*) FROM lipids GROUP BY lipid_class ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("by source_dataset:")
    for row in q("SELECT source_dataset, COUNT(*) FROM lipids GROUP BY source_dataset ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("non-null molecular_weight / logp / tpsa:",
          q("SELECT COUNT(molecular_weight), COUNT(logp), COUNT(tpsa) FROM lipids")[0])

    section("LIPID STRUCTURE FILES")
    print("by file_type:")
    for row in q("SELECT file_type, COUNT(*) FROM lipid_structure_files GROUP BY file_type ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("distinct lipid_ids with a registered mol file:",
          q("SELECT COUNT(DISTINCT lipid_id) FROM lipid_structure_files WHERE file_type='mol'")[0][0])

    section("FORMULATIONS")
    print("total:", q("SELECT COUNT(*) FROM formulations")[0][0])
    print("by source_dataset:")
    for row in q("SELECT source_dataset, COUNT(*) FROM formulations GROUP BY source_dataset ORDER BY COUNT(*) DESC"):
        print(" ", row)

    section("PHYSICOCHEMICAL MEASUREMENTS")
    print("total rows:", q("SELECT COUNT(*) FROM physicochemical_measurements")[0][0])
    for col in ["size_nm", "pdi", "zeta_potential_mv", "encapsulation_efficiency_pct"]:
        n = q(f"SELECT COUNT({col}) FROM physicochemical_measurements")[0][0]
        print(f"  non-null {col}: {n}")
    print("is_synthetic breakdown:")
    for row in q("SELECT is_synthetic, COUNT(*) FROM physicochemical_measurements GROUP BY is_synthetic"):
        print(" ", row)

    section("EXPERIMENTS (bioactivity / efficacy)")
    print("total rows:", q("SELECT COUNT(*) FROM experiments")[0][0])
    print("by cargo_type:")
    for row in q("SELECT cargo_type, COUNT(*) FROM experiments GROUP BY cargo_type ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("by model_type (top 40):")
    for row in q("SELECT model_type, COUNT(*) FROM experiments GROUP BY model_type ORDER BY COUNT(*) DESC LIMIT 40"):
        print(" ", row)
    print("by delivery_target:")
    for row in q("SELECT delivery_target, COUNT(*) FROM experiments GROUP BY delivery_target ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("distinct target_gene count:", q("SELECT COUNT(DISTINCT target_gene) FROM experiments")[0][0])
    print("top 20 target_gene by count:")
    for row in q("SELECT target_gene, COUNT(*) FROM experiments GROUP BY target_gene ORDER BY COUNT(*) DESC LIMIT 20"):
        print(" ", row)

    section("REAGENTS: sgRNA / PCR primers / SRA runs")
    print("sgrna_sequences total:", q("SELECT COUNT(*) FROM sgrna_sequences")[0][0])
    print("distinct target_gene in sgrna_sequences:",
          q("SELECT COUNT(DISTINCT target_gene) FROM sgrna_sequences")[0][0])
    print("pcr_primers total:", q("SELECT COUNT(*) FROM pcr_primers")[0][0])
    print("pcr_primers by purpose:")
    for row in q("SELECT purpose, COUNT(*) FROM pcr_primers GROUP BY purpose ORDER BY COUNT(*) DESC"):
        print(" ", row)
    print("sra_runs total:", q("SELECT COUNT(*) FROM sra_runs")[0][0])

    section("SAXS")
    print("saxs_datasets total:", q("SELECT COUNT(*) FROM saxs_datasets")[0][0])
    print("saxs_measurements total:", q("SELECT COUNT(*) FROM saxs_measurements")[0][0])

    conn.close()


if __name__ == "__main__":
    main()