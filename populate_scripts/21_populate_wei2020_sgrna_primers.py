#!/usr/bin/env python3
"""
21_populate_wei2020_sgrna_primers.py

Loads Supplementary Table 1 (sgRNA sequences) and Supplementary Table 2
(PCR primers) from Wei et al. 2020 Nat Commun into the sgrna_sequences
and pcr_primers reference tables. Data is transcribed directly from the
supplementary PDF - no external verification needed for these (they're
plain sequence data, not structures).

Requires 20_migrate_add_sgrna_primers.sql to have been run first.
Requires wei2020_register_source_and_publication phase from
19_populate_wei2020_rnp.py to have already run (reuses that publication_id
and dataset_id).

Usage:
    python 21_populate_wei2020_sgrna_primers.py --db /home/em3g20/lnp/lnp.db
"""

import argparse
import sqlite3
import sys

DATASET_ID = "wei2020_rnp_crispr"  # must match 19_populate_wei2020_rnp.py
DOI = "10.1038/s41467-020-17029-3"

SGRNA_ROWS = [
    # sgrna_id, target_sequence, pam, target_gene
    ("sgLUC",  "CTTCGAAATGTCCGTTCGGT", "TGG", "Luc"),
    ("sgGFP",  "GAAGTTCGAGGGCGACACCC", "TGG", "GFP"),
    ("sgTOM",  "AAGTAAAACCTCTACAAATG", "TGG", "tdTomato"),
    ("sgPTEN", "AGATCGTTAGCAGAAACAAA", "AGG", "PTEN"),
    ("sgP53",  "GTGTAATAGCTCCTGCATGG", "GGG", "P53"),
    ("sgRB1",  "TCTTACCAGGATTCCATCCA", "CGG", "RB1"),
    ("sgEml4", "CCTGCCCTGAGTAAGCGACA", "CGG", "Eml4"),
    ("sgAlk",  "TCCTGGCATGTCTATCTGTA", "AGG", "Alk"),
    ("sgDMD",  "CTTACAGGAACTCCAGGA",   "TGG", "DMD"),
    ("sgPCSK9","GCCCCATGTGGAGTACATTG", "AGG", "PCSK9"),
]

PRIMER_ROWS = [
    # primer_name, forward, reverse, purpose
    ("LUC",  "ATGGAAGACGCCAAAAACATAAAGAAAGGCCCGGCGCCATTC", "AACACTTAAAATCGCAGTATCCGGAATG", "target_locus"),
    ("GFP",  "GTGGTGCCCATCCTGGTCGAG", "CGCTTCTCGTTGGGGTCTTTGC", "target_locus"),
    ("PTEN", "ATCCGTCTTCTCCCCATTCCG", "GACGAGCTCGCTAATCCAGTG", "target_locus"),
    ("P53",  "ATAGAGACGCTGAGTCCGGTTC", "CCTAAGCCCAAGAGGAAACAGA", "target_locus"),
    ("RB1",  "CTGTGCTGGTGTGTGCAAACTATA", "CTGTCACAGTGAAACTCGTTACTTTGTATATC", "target_locus"),
    ("Eml4", "ACAAGGCTCTGGCTTCCATTG", "GATCAAAGCAAGGCCTTGTGCAT", "target_locus"),
    ("Alk",  "TCTGAGCCCCTTCCATCTGACC", "AGCTCAGCAGAAGCTCAGCAG", "target_locus"),
    ("Eml4-Alk inversion (1st round)", "CCCAGTCATCAGTTGCTATGCAATT", "GGGTTTCCTTTGGTTCACAGATCCA", "inversion_detection"),
    ("Eml4-Alk inversion (2nd round)", "CGTTTTTCCACAAGAGCTAAGGCT", "GTGGTTTGGTCACATCTCAGGTG", "inversion_detection"),
    ("GAPDH", "CACGTAGCTCAGGCCTCTGC", "CGGGTCAGCAAGACCTGC", "housekeeping"),
    ("PCSK9", "CCATGGCCAGCACTGGTATCC", "CTCTTGCATTTCTGCATGGAGCAATG", "target_locus"),
    ("OT-1",  "GCTTCACTGGGTTTGAAAGTTCCC", "TCCAAGAAGCATGGAGTTAATGAGACAAA", "off_target"),
    ("OT-2",  "CATATGTAATCGAGATGAATTTACACTGCCT", "CCCAAGATTAGGGAGATGATTCCTCAC", "off_target"),
    ("OT-3",  "CTATGCATCCCCTTTTCAGACACACA", "TCATGACAACTATGTAGTAACCAACCCACTT", "off_target"),
    ("OT-4",  "CTGACTGGCTTATGCTGGAGAG", "CCACTCTGCAGCTGATATTAAATAGCT", "off_target"),
    ("OT-5",  "AGTTGCTCAGTGACATGCCTTACT", "TGAGCAAACCTCCAAACACTCAAAGT", "off_target"),
    ("OT-6",  "CAGCACCAGCTCTAGATATAGGTAGGT", "TTAGATGTTACACAGCCACTAGAATTCATTCC", "off_target"),
    ("OT-7",  "TACCGAATCTTGTGTGAGTGTGCATTTG", "AGGAGGGAGGAGAAAGCCACAG", "off_target"),
    ("OT-8",  "TCAGAGTCTGCGGGACAGTTCT", "CAGAAGAGGGCATCAGATCCCATTACA", "off_target"),
    ("OT-9",  "TGACAAGACACACTTGGGTGGTAGTG", "TCACCGTACATTTGAATTACAGGACCTG", "off_target"),
    ("OT-10", "CCGAGTTAAGGCACGTTTGG", "CATGGCGAGGAAGGCAACATG", "off_target"),
]


def get_publication_id(conn):
    cur = conn.execute("SELECT publication_id FROM publications WHERE doi = ?", (DOI,))
    row = cur.fetchone()
    if not row:
        sys.exit(
            f"No publication row found for DOI {DOI}. Run 19_populate_wei2020_rnp.py "
            f"first (it registers the publications row this script reuses)."
        )
    return row[0]


def load_sgrnas(conn, publication_id):
    inserted = 0
    for sgrna_id, seq, pam, gene in SGRNA_ROWS:
        conn.execute(
            """INSERT OR REPLACE INTO sgrna_sequences
               (sgrna_id, target_sequence, pam, target_gene, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (sgrna_id, seq, pam, gene, publication_id, DATASET_ID),
        )
        inserted += 1
    conn.commit()
    print(f"[sgrna_sequences] {inserted} rows inserted/updated")


def load_primers(conn, publication_id):
    # Clear any previous run's rows for this dataset first, since primer_id
    # is autoincrement (no natural unique key to REPLACE on) - avoids
    # duplicate rows on rerun.
    conn.execute("DELETE FROM pcr_primers WHERE source_dataset = ?", (DATASET_ID,))
    inserted = 0
    for name, fwd, rev, purpose in PRIMER_ROWS:
        conn.execute(
            """INSERT INTO pcr_primers
               (primer_name, forward_primer, reverse_primer, purpose, publication_id, source_dataset)
               VALUES (?, ?, ?, ?, ?, ?)""",
            (name, fwd, rev, purpose, publication_id, DATASET_ID),
        )
        inserted += 1
    conn.commit()
    print(f"[pcr_primers] {inserted} rows inserted (previous rows for this dataset cleared first)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--db", required=True)
    args = ap.parse_args()

    conn = sqlite3.connect(args.db, timeout=60)
    conn.execute("PRAGMA journal_mode=WAL;")
    conn.execute("PRAGMA foreign_keys=ON;")

    # Fail fast with a clear message if the migration hasn't been run yet,
    # rather than a cryptic "no such table" from the first INSERT.
    cur = conn.execute("SELECT name FROM sqlite_master WHERE type='table' AND name IN ('sgrna_sequences','pcr_primers')")
    existing = {row[0] for row in cur.fetchall()}
    missing = {"sgrna_sequences", "pcr_primers"} - existing
    if missing:
        sys.exit(
            f"Missing table(s): {missing}. Run the migration first:\n"
            f"  sqlite3 {args.db} < 20_migrate_add_sgrna_primers.sql"
        )

    publication_id = get_publication_id(conn)
    load_sgrnas(conn, publication_id)
    load_primers(conn, publication_id)

    conn.close()
    print("Done.")


if __name__ == "__main__":
    main()