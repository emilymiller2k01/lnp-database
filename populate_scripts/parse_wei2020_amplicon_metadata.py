#!/usr/bin/env python3
"""
parse_wei2020_amplicon_metadata.py

Parses wei2020_ena_runinfo.tsv (ENA filereport for PRJNA634601) into a
structured sample sheet, decoding library_name = "D{dotap_pct}-{tissue}-rep{n}".

Usage:
    python parse_wei2020_amplicon_metadata.py wei2020_ena_runinfo.tsv > wei2020_amplicon_samples.csv
"""
import csv
import re
import sys

TISSUE_MAP = {"LI": "liver", "LU": "lung"}

FORMULATION_MAP = {
    "5": "wei2020_5A2-DOT-5",
    "10": "wei2020_5A2-DOT-10",
    "50": "wei2020_5A2-DOT-50",
    "60": "wei2020_5A2-DOT-60",
}

pattern = re.compile(r"^D(\d+)-(LI|LU)-rep(\d+)$")


def main():
    if len(sys.argv) != 2:
        sys.exit("Usage: python parse_wei2020_amplicon_metadata.py <ena_runinfo.tsv>")

    writer = csv.DictWriter(
        sys.stdout,
        fieldnames=[
            "run_accession", "library_name", "dotap_pct", "formulation_id",
            "tissue", "tissue_full", "replicate", "fastq_r1", "fastq_r2",
        ],
    )
    writer.writeheader()

    with open(sys.argv[1], newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter="\t")
        n_matched, n_unmatched = 0, 0
        for row in reader:
            lib = row["library_name"].strip()
            m = pattern.match(lib)
            if not m:
                print(f"[warn] library_name '{lib}' didn't match expected pattern - skipped", file=sys.stderr)
                n_unmatched += 1
                continue

            dotap_pct, tissue, rep = m.groups()
            fastq_urls = row["fastq_ftp"].split(";")
            r1 = fastq_urls[0] if len(fastq_urls) > 0 else ""
            r2 = fastq_urls[1] if len(fastq_urls) > 1 else ""

            writer.writerow({
                "run_accession": row["run_accession"],
                "library_name": lib,
                "dotap_pct": dotap_pct,
                "formulation_id": FORMULATION_MAP.get(dotap_pct, f"UNKNOWN_DOTAP_{dotap_pct}"),
                "tissue": tissue,
                "tissue_full": TISSUE_MAP.get(tissue, tissue),
                "replicate": rep,
                "fastq_r1": "https://" + r1,
                "fastq_r2": "https://" + r2,
            })
            n_matched += 1

        print(f"[done] {n_matched} samples parsed, {n_unmatched} unmatched", file=sys.stderr)


if __name__ == "__main__":
    main()