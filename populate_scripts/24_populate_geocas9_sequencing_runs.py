#!/usr/bin/env python3
"""
17_populate_geocas9_sequencing_runs.py

Adds a `sequencing_runs` table to lnp.db (idempotent CREATE TABLE IF NOT
EXISTS, so safe to run alongside your existing schema) and populates it
from the ENA run-metadata TSV for PRJNA1157587, the NGS BioProject
accompanying:

  Banskota et al., "Lung and liver editing by lipid nanoparticle delivery of
  a stable CRISPR-Cas9 ribonucleoprotein", Nat Biotechnol 2024.
  https://doi.org/10.1038/s41587-024-02437-3

This is sequencing-run metadata (SRA/ENA accessions, fastq URLs, read/base
counts), not formulation or physicochemical data, so it doesn't map onto
`experiments` or `physicochemical_measurements` directly. Instead each row
optionally links to a `formulation_id` (fill in later once you've matched
sample_title/library_name to a specific formulation, e.g. FX12m vs FC8m)
and always links to `publication_id`.

Target sample/locus is parsed heuristically from `library_name`
(e.g. 'seq_SFTPC-lung-edit-1' -> target_locus='SFTPC', tissue='lung').

Usage:
    python 24_populate_geocas9_sequencing_runs.py --db /home/em3g20/lnp/lnp.db --tsv /home/em3g20/lnp/PRJNA1157587_ena.tsv
"""

import argparse
import csv
import re
import sqlite3
import sys
from datetime import date

DATASET_ID = "geocas9_rnp_lnp_2024_seq"
PUBLICATION_DOI = "10.1038/s41587-024-02437-3"

CREATE_SEQUENCING_RUNS_SQL = """
CREATE TABLE IF NOT EXISTS sequencing_runs (
    run_accession          TEXT PRIMARY KEY,      -- e.g. 'SRR30600319'
    experiment_accession       TEXT,               -- e.g. 'SRX26023305'
    bioproject_accession          TEXT,            -- e.g. 'PRJNA1157587'
    sample_title                     TEXT,
    library_name                        TEXT,
    target_locus                           TEXT,   -- parsed from library_name, e.g. 'SFTPC'
    tissue                                    TEXT, -- parsed from library_name, e.g. 'lung'
    organism                                     TEXT,
    fastq_ftp_r1                                    TEXT,
    fastq_ftp_r2                                       TEXT,
    fastq_md5_r1                                          TEXT,
    fastq_md5_r2                                             TEXT,
    read_count                                                  INTEGER,
    base_count                                                     INTEGER,
    formulation_id                                                    TEXT REFERENCES formulations(formulation_id),
    publication_id                                                       INTEGER REFERENCES publications(publication_id),
    source_dataset                                                          TEXT REFERENCES source_datasets(dataset_id)
);
"""

CREATE_INDEX_SQL = [
    "CREATE INDEX IF NOT EXISTS idx_seqrun_experiment ON sequencing_runs(experiment_accession);",
    "CREATE INDEX IF NOT EXISTS idx_seqrun_locus ON sequencing_runs(target_locus);",
    "CREATE INDEX IF NOT EXISTS idx_seqrun_formulation ON sequencing_runs(formulation_id);",
]

# Known target loci from the paper's NGS panel (Table S1), used to parse
# library_name strings like 'seq_SFTPC-lung-edit-1' or 'seq_PCSK9-liver-edit-2'
KNOWN_LOCI = ["SFTPC", "PCSK9", "AAVS1", "EMX1", "CFTR", "tdTom", "EGFP"]
KNOWN_TISSUES = ["lung", "liver", "spleen", "kidney", "heart"]


def parse_library_name(library_name):
    """Best-effort extraction of target_locus and tissue from library_name."""
    target_locus = None
    tissue = None
    if library_name:
        for locus in KNOWN_LOCI:
            if locus.lower() in library_name.lower():
                target_locus = locus
                break
        for t in KNOWN_TISSUES:
            if re.search(rf"\b{t}\b", library_name, re.IGNORECASE):
                tissue = t
                break
    return target_locus, tissue


def split_pair(value):
    """Split a ';'-delimited ENA field (fastq_ftp / fastq_md5) into (r1, r2)."""
    if not value:
        return None, None
    parts = [p.strip() for p in value.split(";") if p.strip()]
    r1 = parts[0] if len(parts) > 0 else None
    r2 = parts[1] if len(parts) > 1 else None
    return r1, r2


def safe_int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def ensure_source_dataset(cur, local_path):
    cur.execute(
        """INSERT OR IGNORE INTO source_datasets
           (dataset_id, dataset_name, source_url, local_path, file_format, description, date_added)
           VALUES (?, ?, ?, ?, ?, ?, ?)""",
        (
            DATASET_ID,
            "GeoCas9 RNP-LNP NGS run metadata (ENA, PRJNA1157587)",
            "https://www.ebi.ac.uk/ena/browser/view/PRJNA1157587",
            local_path,
            "tsv",
            "ENA run-metadata export for the sequencing BioProject accompanying "
            "Banskota et al. 2024 (GeoCas9 RNP-LNP lung/liver editing). "
            "Amplicon NGS runs for target-locus indel quantification.",
            date.today().isoformat(),
        ),
    )


def ensure_publication(cur):
    cur.execute(
        """INSERT OR IGNORE INTO publications
           (doi, title, journal, year, authors, url)
           VALUES (?, ?, ?, ?, ?, ?)""",
        (
            PUBLICATION_DOI,
            "Lung and liver editing by lipid nanoparticle delivery of a stable "
            "CRISPR-Cas9 ribonucleoprotein",
            "Nature Biotechnology",
            2024,
            "Banskota S. et al.",
            f"https://doi.org/{PUBLICATION_DOI}",
        ),
    )
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUBLICATION_DOI,))
    return cur.fetchone()[0]


def populate_sequencing_runs(cur, tsv_path, publication_id):
    n_inserted = 0
    n_skipped = 0
    with open(tsv_path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            run_accession = (row.get("run_accession") or "").strip()
            if not run_accession:
                n_skipped += 1
                continue

            library_name = row.get("library_name", "").strip()
            sample_title = row.get("sample_title", "").strip()
            target_locus, tissue = parse_library_name(library_name)

            fastq_r1, fastq_r2 = split_pair(row.get("fastq_ftp", ""))
            md5_r1, md5_r2 = split_pair(row.get("fastq_md5", ""))

            # bioproject not present as its own column in this TSV export;
            # hardcode from the filename convention (PRJNA1157587_ena.tsv)
            bioproject_accession = "PRJNA1157587"

            organism = None
            if "Mus musculus" in sample_title:
                organism = "Mus musculus"

            cur.execute(
                """INSERT OR IGNORE INTO sequencing_runs
                   (run_accession, experiment_accession, bioproject_accession,
                    sample_title, library_name, target_locus, tissue, organism,
                    fastq_ftp_r1, fastq_ftp_r2, fastq_md5_r1, fastq_md5_r2,
                    read_count, base_count, formulation_id, publication_id, source_dataset)
                   VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
                (
                    run_accession,
                    row.get("experiment_accession", "").strip() or None,
                    bioproject_accession,
                    sample_title or None,
                    library_name or None,
                    target_locus,
                    tissue,
                    organism,
                    fastq_r1,
                    fastq_r2,
                    md5_r1,
                    md5_r2,
                    safe_int(row.get("read_count")),
                    safe_int(row.get("base_count")),
                    None,  # formulation_id: fill in later once mapped (e.g. FX12m/FC8m)
                    publication_id,
                    DATASET_ID,
                ),
            )
            if cur.rowcount:
                n_inserted += 1

    return n_inserted, n_skipped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to lnp.db")
    ap.add_argument("--tsv", required=True, help="Path to PRJNA1157587_ena.tsv")
    args = ap.parse_args()

    conn = sqlite3.connect(args.db)
    cur = conn.cursor()

    cur.execute(CREATE_SEQUENCING_RUNS_SQL)
    for stmt in CREATE_INDEX_SQL:
        cur.execute(stmt)

    ensure_source_dataset(cur, args.tsv)
    publication_id = ensure_publication(cur)

    n_inserted, n_skipped = populate_sequencing_runs(cur, args.tsv, publication_id)
    conn.commit()

    cur.execute("SELECT COUNT(*) FROM sequencing_runs WHERE source_dataset = ?", (DATASET_ID,))
    total = cur.fetchone()[0]
    print(f"Rows inserted this run: {n_inserted}")
    print(f"Rows skipped (no run_accession): {n_skipped}")
    print(f"Total sequencing_runs rows tagged '{DATASET_ID}': {total}")

    conn.close()


if __name__ == "__main__":
    sys.exit(main())