#!/usr/bin/env python3
"""
Combine all SAXS .dat files under a set of LNP dataset folders into a single
tidy CSV, keeping track of which SASBDB dataset ID and which sample file
each row came from.

Usage:
    python3 combine_lnp_saxs.py /home/em3g20/lnp combined_lnp_saxs.csv
"""

import sys
import csv
from pathlib import Path

# Optional: map SASBDB accession codes -> human-readable dataset titles.
# Extend this if you download more datasets later.
DATASET_TITLES = {
    "XS0ZP76H": "Process Robustness in LNP Production: Microfluidic vs Turbulent Jet Mixing",
    "XSDM4ADX": "Gene Silencing Activity of Oligonucleotide-Loaded LNPs (HTS pre/post purification)",
    "XSK1IXUI": "Gene Silencing Activity of Oligonucleotide-Loaded LNPs (PEG series + HTS)",
    "XSPDWNXI": "Lyophilized mRNA-LNP: lyoprotectant and buffer screening",
    "XSSOSU8C": "Gene Silencing Activity of Oligonucleotide-Loaded LNPs (concentration series)",
}


def parse_dat_file(filepath: Path):
    """Yield (q, i, error) tuples from a .dat file, skipping comment/header lines."""
    rows = []
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                q, i, err = float(parts[0]), float(parts[1]), float(parts[2])
            except ValueError:
                # Skip any stray non-numeric lines (extra headers etc.)
                continue
            rows.append((q, i, err))
    return rows


def main():
    if len(sys.argv) != 3:
        print("Usage: python3 combine_lnp_saxs.py <lnp_root_dir> <output_csv>")
        sys.exit(1)

    root = Path(sys.argv[1])
    out_path = Path(sys.argv[2])

    if not root.is_dir():
        print(f"Error: {root} is not a directory")
        sys.exit(1)

    n_files = 0
    n_rows = 0

    with open(out_path, "w", newline="") as out_f:
        writer = csv.writer(out_f)
        writer.writerow([
            "dataset_id",
            "dataset_title",
            "sample_file",
            "sample_name",
            "q",
            "I",
            "error",
        ])

        # Each subfolder of root = one SASBDB dataset (accession code as name)
        for dataset_dir in sorted(root.iterdir()):
            if not dataset_dir.is_dir():
                continue

            dataset_id = dataset_dir.name
            dataset_title = DATASET_TITLES.get(dataset_id, "UNKNOWN - add to DATASET_TITLES")

            dat_files = sorted(dataset_dir.glob("*.dat"))
            if not dat_files:
                print(f"  Warning: no .dat files found in {dataset_dir}")
                continue

            for dat_file in dat_files:
                sample_name = dat_file.stem  # filename without .dat extension
                rows = parse_dat_file(dat_file)
                if not rows:
                    print(f"  Warning: no numeric rows parsed from {dat_file}")
                    continue

                for q, i, err in rows:
                    writer.writerow([
                        dataset_id,
                        dataset_title,
                        dat_file.name,
                        sample_name,
                        q,
                        i,
                        err,
                    ])
                n_rows += len(rows)
                n_files += 1

    print(f"Done. Combined {n_files} files, {n_rows} rows -> {out_path}")


if __name__ == "__main__":
    main()
    