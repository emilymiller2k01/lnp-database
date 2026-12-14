#!/usr/bin/env python3
"""
10_populate_saxs_lyo_screening.py

Populates UMEDD with SAXS data from:
Physicochemical and structural insights into lyophilized mRNA-LNP from
lyoprotectant and buffer screenings
(J. Control. Release 2024, DOI: 10.1016/j.jconrel.2024.07.052)

Source dir: /home/em3g20/lnp/Fresh_Lyophilized_mRNA_LNP_Screening
Run with: python3 10_populate_saxs_lyo_screening.py --db /scratch/em3g20/lnp_data/lnp.db

*** IMPORTANT GAP -- READ BEFORE TRUSTING THIS DATA ***
Neither the SimpleScattering dataset page text nor the uploaded SI docx
(which contains only Figure S1-S5 captions) states the base mRNA-LNP lipid
composition (ionizable/helper/sterol/PEG-lipid identities and mol% ratios).
That's presumably in the main journal article body, which is not available
here. Because of this:
  - ionizable_lipid_id / helper_lipid_id / sterol_lipid_id / peg_lipid_id
    are left NULL in `formulations` for every row this script inserts.
  - Every row's `notes` field explicitly flags this gap.
Do NOT backfill these with the MC3:DSPC:Chol:DMG-PEG2k 40:10:48:2 ratio from
the HTS pre/post-purification paper (same author group) without confirming
against this paper's actual Methods section -- that would be an assumption
dressed up as data.

SCHEMA NOTE: this dataset's real experimental variables -- lyoprotectant
identity, lyoprotectant %, and fresh-vs-lyophilized physical state -- have
no dedicated columns in the existing `formulations` schema. Added via
ALTER TABLE (see ensure_lyo_columns) rather than overloading `notes`,
since they're first-class DOE factors here (comparable to how flow_rate_ratio
and np_ratio were added to physicochemical_measurements for other datasets).

File naming pattern (with two exceptions -- buffer-only blanks, no excipient):
  {Fresh|Lyo}_{pct}_{excipient}_{buffer}_LNP_snap_Ave.dat   e.g. Fresh_10_PEG1500_Acetate_LNP_snap_Ave.dat
  {Fresh|Lyo}_LNP_{buffer}_snap_Ave.dat  or  {Fresh|Lyo}_LNP_{buffer}_Buffer_snap_Ave.dat  (blanks, pct/excipient = NULL)
Buffer can itself be two tokens ("Tris_Acetate") -- handled explicitly below.
"""

import argparse
import sqlite3
import re
from pathlib import Path

DEFAULT_SRC_DIR = Path("/home/em3g20/lnp/Fresh_Lyophilized_mRNA_LNP_Screening")
DATASET_ID = "lyo_mrna_lnp_excipient_screen_saxs"

PUBLICATION = dict(
    doi="10.1016/j.jconrel.2024.07.052",
    title="Physicochemical and structural insights into lyophilized mRNA-LNP "
          "from lyoprotectant and buffer screenings",
    journal="Journal of Controlled Release",
    year=2024,
    authors="Fan Y, Rigas D, Kim LJ, Chang FP, Zang N, McKee K, Kemball CC, "
            "Yu Z, Winkler P, Su WC, Jessen P, Hura GL, Chen T, Koenig SG, "
            "Nagapudi K, Leung D, Yen CW",
    url="https://doi.org/10.1016/j.jconrel.2024.07.052",
)

# Known excipient tokens seen in filenames -> human-readable name.
# (Buffer tokens are handled separately below since "Tris_Acetate" is 2 words.)
EXCIPIENT_MAP = {
    "PEG1500": "PEG 1500",
    "PVPK12": "Polyvinylpyrrolidone K12 (PVP-K12)",
    "maltose": "Maltose",
    "sucrose": "Sucrose",
}

BUFFER_TOKENS = {"Acetate", "PBS", "Tris", "TrisAcetate"}  # "TrisAcetate" after joining Tris_Acetate


# Matches: Fresh_10_PEG1500_Acetate_LNP_snap_Ave.dat
#          Lyo_10_PVPK12_Tris_Acetate_LNP_snap_Ave.dat   (4-token buffer field)
FNAME_RE_EXCIPIENT = re.compile(
    r'^(Fresh|Lyo)_(\d+)_([A-Za-z0-9]+)_(Acetate|PBS|Tris|Tris_Acetate)_LNP_snap_Ave\.dat$'
)
# Matches: Fresh_LNP_Acetate_Buffer_snap_Ave.dat, Fresh_LNP_PBS_snap_Ave.dat
FNAME_RE_BLANK = re.compile(
    r'^(Fresh|Lyo)_LNP_(Acetate|PBS|Tris)(?:_Buffer)?_snap_Ave\.dat$'
)


def parse_filename(fname):
    """
    Returns dict(state, pct, excipient, buffer) or None if no match.
    pct/excipient are None for buffer-only blanks.
    """
    m = FNAME_RE_EXCIPIENT.match(fname)
    if m:
        state, pct, excipient_raw, buffer_raw = m.groups()
        excipient = EXCIPIENT_MAP.get(excipient_raw, excipient_raw)
        buffer = buffer_raw.replace("_", " ")
        return dict(state=state.lower(), pct=int(pct), excipient=excipient, buffer=buffer)

    m = FNAME_RE_BLANK.match(fname)
    if m:
        state, buffer_raw = m.groups()
        return dict(state=state.lower(), pct=None, excipient=None, buffer=buffer_raw)

    return None


def ensure_lyo_columns(cur):
    cur.execute("PRAGMA table_info(formulations)")
    cols = {row[1] for row in cur.fetchall()}
    if "lyoprotectant" not in cols:
        cur.execute("ALTER TABLE formulations ADD COLUMN lyoprotectant TEXT")
    if "lyoprotectant_pct" not in cols:
        cur.execute("ALTER TABLE formulations ADD COLUMN lyoprotectant_pct REAL")
    if "physical_state" not in cols:
        cur.execute("ALTER TABLE formulations ADD COLUMN physical_state TEXT")  # 'fresh' / 'lyophilized'


def parse_dat(filepath):
    """### DATA: header block, same format as the DIANT dataset."""
    rows = []
    started = False
    with open(filepath) as f:
        for line in f:
            if line.startswith("### DATA"):
                started = True
                continue
            if line.startswith("### HEADER"):
                break  # stop before the trailing JSON header block
            if started and line.strip() and not line.startswith("#"):
                parts = line.split()
                if len(parts) == 3:
                    try:
                        rows.append(tuple(float(p) for p in parts))
                    except ValueError:
                        continue
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to UMEDD sqlite database")
    ap.add_argument("--src", default=str(DEFAULT_SRC_DIR), help="Path to .dat files directory")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    cur = con.cursor()
    src_dir = Path(args.src)

    ensure_lyo_columns(cur)

    cur.execute("""
        INSERT OR IGNORE INTO publications (doi, title, journal, year, authors, url)
        VALUES (?, ?, ?, ?, ?, ?)
    """, (
        PUBLICATION["doi"], PUBLICATION["title"], PUBLICATION["journal"],
        PUBLICATION["year"], PUBLICATION["authors"], PUBLICATION["url"]
    ))
    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUBLICATION["doi"],))
    publication_id = cur.fetchone()[0]

    cur.execute("""
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format, description)
        VALUES (?, ?, ?, ?, ?, ?)
    """, (
        DATASET_ID,
        "Fresh vs Lyophilized mRNA-LNP Excipient/Buffer Screening SAXS",
        PUBLICATION["url"],
        str(src_dir),
        "dat",
        "HT-SAXS, ALS SIBYLS BL12.3.1. Lyoprotectant screen (PEG1500, PVP-K12, "
        "maltose, sucrose at 5/10/20%) across Acetate/PBS/Tris(-Acetate) buffers, "
        "fresh vs lyophilized-and-reconstituted. Base LNP lipid composition NOT "
        "specified in dataset page or SI -- see script docstring."
    ))

    n_files, n_skipped = 0, 0

    for fpath in sorted(src_dir.glob("*.dat")):
        info = parse_filename(fpath.name)
        if info is None:
            print(f"SKIP (no match): {fpath.name}")
            n_skipped += 1
            continue

        excipient_tag = (info["excipient"] or "NoExcipient").replace(" ", "").replace("(", "").replace(")", "").replace("-", "")
        pct_tag = str(info["pct"]) if info["pct"] is not None else "blank"
        formulation_id = f"LYO_{info['state']}_{pct_tag}_{excipient_tag}_{info['buffer'].replace(' ', '')}"

        cur.execute("""
            INSERT OR IGNORE INTO formulations
                (formulation_id, source_dataset, publication_id,
                 aqueous_buffer, lyoprotectant, lyoprotectant_pct, physical_state, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, publication_id,
            info["buffer"], info["excipient"], info["pct"], info["state"],
            f"From {fpath.name}. Lipid identity/mol%% NOT specified in available "
            f"SI/dataset text -- ionizable/helper/sterol/peg_lipid_id left NULL "
            f"pending confirmation from main paper Methods."
        ))

        saxs_dataset_id = formulation_id
        cur.execute("""
            INSERT OR IGNORE INTO saxs_datasets
                (saxs_dataset_id, dataset_title, formulation_id, experiment_type, local_dir)
            VALUES (?, ?, ?, ?, ?)
        """, (
            saxs_dataset_id, fpath.name, formulation_id, "HT-SAXS", str(src_dir)
        ))

        rows = parse_dat(fpath)
        if not rows:
            print(f"WARNING: no data rows parsed from {fpath.name}")
        cur.executemany("""
            INSERT INTO saxs_measurements
                (saxs_dataset_id, sample_file, sample_name, q, intensity, error)
            VALUES (?, ?, ?, ?, ?, ?)
        """, [(saxs_dataset_id, fpath.name, formulation_id, q, i, e) for (q, i, e) in rows])

        n_files += 1
        if n_files % 15 == 0:
            con.commit()
            print(f"...committed after {n_files} files")

    con.commit()
    print(f"Done. Inserted {n_files} files, skipped {n_skipped}.")
    con.close()


if __name__ == "__main__":
    main()