#!/usr/bin/env python3
"""
Extract the LNP composition/formulation tables from the PNAS 1811276115
supplementary PDF into CSV files.

The PDF contains four distinct LNP tables (one per LNP screen), each with
a slightly different set of columns:

  - page 3  (Sup Fig 1i): LNP #, Compound, PEG Type, Mass Ratio,
             Compound Mole %, Cholesterol Mole %, PEG Mole %          (7 cols, 54 rows)
  - page 6  (Sup Fig 2a): + DOPE Mole %                                (8 cols, 112 rows)
  - page 9  (Sup Fig 2f): same 8-col schema as 2a, different data      (8 cols, up to 157 rows)
  - page 10 (Sup Fig 2i): LNP #, Compound, PEG Type, Mass Ratio,
             Helper Lipid Type, Compound Mole %, Cholesterol Mole %,
             PEG Mole %, Helper Lipid Mole %                           (9 cols, 157 rows)

PyMuPDF (fitz) extracts these tables as one token per line, in correct
reading order, which makes them straightforward to chunk by column count.

Usage:
    python3 extract_lnp_tables.py /path/to/pnas_1811276115_sapp.pdf /path/to/output_dir
"""

import sys
import csv
from pathlib import Path

import fitz  # PyMuPDF

# Table definitions: page index (0-based), header labels, source figure label
TABLE_DEFS = [
    {
        "page": 3,
        "source": "SupFig1i",
        "columns": ["LNP_num", "Compound", "PEG_Type", "Mass_Ratio",
                    "Compound_Mole_pct", "Cholesterol_Mole_pct", "PEG_Mole_pct"],
    },
    {
        "page": 6,
        "source": "SupFig2a",
        "columns": ["LNP_num", "Compound", "PEG_Type", "Mass_Ratio",
                    "Compound_Mole_pct", "Cholesterol_Mole_pct", "PEG_Mole_pct",
                    "DOPE_Mole_pct"],
    },
    {
        "page": 9,
        "source": "SupFig2f",
        "columns": ["LNP_num", "Compound", "PEG_Type", "Mass_Ratio",
                    "Compound_Mole_pct", "Cholesterol_Mole_pct", "PEG_Mole_pct",
                    "DOPE_Mole_pct"],
    },
    {
        "page": 10,
        "source": "SupFig2i",
        "columns": ["LNP_num", "Compound", "PEG_Type", "Mass_Ratio",
                    "Helper_Lipid_Type", "Compound_Mole_pct",
                    "Cholesterol_Mole_pct", "PEG_Mole_pct", "Helper_Lipid_Mole_pct"],
    },
]


def get_tokens(page):
    """Return the page's text as a flat list of non-empty tokens, in reading order."""
    text = page.get_text()
    return [tok for tok in text.split("\n") if tok.strip() != ""]


def find_table_start(tokens, first_two_columns):
    """
    Find the index right after the header row. The header is identified by
    finding the token 'LNP #' (or '1' immediately preceding a run that looks
    like row 1), then skipping past the known header labels.
    """
    # Find "LNP #" token, then skip forward past header labels until we hit "1"
    # (the first LNP number), which marks the start of data.
    try:
        start = tokens.index("LNP #")
    except ValueError:
        raise ValueError("Could not find 'LNP #' header token on this page")

    # Walk forward from the header until we find a token that is exactly "1"
    # AND is followed by tokens matching the expected data pattern (a compound
    # name). We use "next token after 'LNP #' block is the first row's '1'".
    # Simplest robust approach: search for the first occurrence of the token
    # "1" whose *next* token is alphabetic (a compound name like '7C1').
    i = start + 1
    while i < len(tokens):
        if tokens[i] == "1" and i + 1 < len(tokens):
            return i
        i += 1
    raise ValueError("Could not locate start of data rows after header")


def parse_table(tokens, start_idx, n_cols):
    """
    Parse rows of n_cols tokens each, starting at start_idx, until we hit a
    terminal row (all-'n' placeholder row) or run out of well-formed rows.
    Returns list of row tuples.
    """
    rows = []
    i = start_idx
    expected_lnp_num = 1

    while i + n_cols <= len(tokens):
        row = tokens[i:i + n_cols]

        # Terminal / junk row detection: LNP # column should match the
        # expected running integer. If it doesn't, we've run past the table.
        if row[0] != str(expected_lnp_num):
            break

        # Some tables end with a placeholder row like "158 n n n n n n n n"
        if all(v == "n" for v in row[1:]):
            break

        rows.append(row)
        expected_lnp_num += 1
        i += n_cols

    return rows


def main():
    if len(sys.argv) != 3:
        print("Usage: python3 extract_lnp_tables.py <input_pdf> <output_dir>")
        sys.exit(1)

    pdf_path = Path(sys.argv[1])
    out_dir = Path(sys.argv[2])
    out_dir.mkdir(parents=True, exist_ok=True)

    doc = fitz.open(pdf_path)

    combined_rows = []  # for a single combined long-format file
    combined_header = ["source_figure", "page_number", "LNP_num", "field", "value"]

    for table_def in TABLE_DEFS:
        page_idx = table_def["page"]
        source = table_def["source"]
        columns = table_def["columns"]

        page = doc[page_idx]
        tokens = get_tokens(page)

        try:
            start_idx = find_table_start(tokens, columns[:2])
        except ValueError as e:
            print(f"  Skipping page {page_idx} ({source}): {e}")
            continue

        rows = parse_table(tokens, start_idx, len(columns))
        if not rows:
            print(f"  Warning: no rows parsed for {source} on page {page_idx}")
            continue

        # Sanity check: did we bail out early because a row in the source
        # PDF has a missing/misaligned value (rather than the table simply
        # ending)? Detect by checking whether the token right after the last
        # parsed row is the next sequential LNP number - if so, there IS
        # more data, just misaligned by the malformed row before it.
        last_lnp_num = int(rows[-1][0])
        next_idx = start_idx + last_lnp_num * len(columns)
        if next_idx < len(tokens):
            next_token = tokens[next_idx]
            next_row = tokens[next_idx:next_idx + len(columns)]
            is_placeholder_row = len(next_row) == len(columns) and all(v == "n" for v in next_row[1:])
            if next_token.isdigit() and int(next_token) == last_lnp_num + 1 and not is_placeholder_row:
                print(f"  WARNING: {source} (page {page_idx}) stopped early at "
                      f"LNP #{last_lnp_num} - row {last_lnp_num + 1} in the source PDF "
                      f"appears to have a missing/misaligned value, which threw off "
                      f"column parsing for subsequent rows. Please check page {page_idx} "
                      f"of the PDF manually around LNP #{last_lnp_num + 1}.")

        # Write per-table CSV
        out_csv = out_dir / f"{source}_page{page_idx}.csv"
        with open(out_csv, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["source_figure", "page_number"] + columns)
            for row in rows:
                writer.writerow([source, page_idx] + row)

        print(f"  {source} (page {page_idx}): {len(rows)} LNP rows -> {out_csv.name}")

        # Also fold into a combined long-format table for cross-table analysis
        for row in rows:
            lnp_num = row[0]
            for col_name, val in zip(columns[1:], row[1:]):
                combined_rows.append([source, page_idx, lnp_num, col_name, val])

    # Write combined long-format CSV
    combined_csv = out_dir / "all_lnp_tables_combined_long.csv"
    with open(combined_csv, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(combined_header)
        writer.writerows(combined_rows)

    print(f"\nCombined long-format file -> {combined_csv.name} ({len(combined_rows)} rows)")


if __name__ == "__main__":
    main()