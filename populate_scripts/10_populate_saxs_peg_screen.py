#!/usr/bin/env python3
"""
10_populate_saxs_peg_screen.py

Populates UMEDD with the remaining SAXS files from:
Correlating the Structure and Gene Silencing Activity of Oligonucleotide-Loaded
Lipid Nanoparticles Using Small-Angle X-Ray Scattering
(ACS Nano 2023, DOI: 10.1021/acsnano.3c01186)

Covers the two file groups NOT handled by 09_populate_saxs_hts_purification.py:

  1. PEGx_y.dat  (54 files) - the paper's main PEG-lipid screen: 18 distinct
     PEG-lipid chemistries (x = 1-18, see PEG_LIPID_TABLE below) each at
     y = 1, 3, or 5 mol%. Composition per the SI "File description" text:
     MC3 : DSPC : cholesterol : PEG-lipid = 40 : 10 : (50-y) : y,
     1 mM total lipid, N/P = 2.

  2. HTS1_{1,2,4}mM_LNP.dat (3 files) - the same HTS1 composition
     (40:10:48:2, N/P=2) as already-loaded HTS1_pre/HTS1_post, but at
     varying total lipid concentration, used in the SI for SAXS peak
     assignment. Given distinct formulation_ids (HTS1_1mM/2mM/4mM) rather
     than reusing HTS1_pre, since concentration is the varied parameter
     here and conflating them would silently overwrite/misrepresent the
     pre/post-purification comparison already in the DB.

Source dir: /home/em3g20/lnp/LNP-ASO-PEG-lipids
Same publication/source_dataset conventions as script 09, so this appends
to the same source_dataset row (dataset_id="hts_lnp_purification_saxs").

Usage:
    python3 10_populate_saxs_peg_screen.py
(edit DB_PATH / SRC_DIR below if they differ from your setup, or pass
 as argv - see bottom of file)
"""

import argparse
import re
import sqlite3
from pathlib import Path

DATASET_ID = "hts_lnp_purification_saxs"   # same source_dataset as script 09

PUBLICATION_DOI = "10.1021/acsnano.3c01186"  # already inserted by script 09

# ---------------------------------------------------------------------
# PEG-lipid identity table, from the SI "File description" section.
# No SMILES given in the SI text - these are inserted with placeholder
# SMILES (schema requires NOT NULL smiles) and should be backfilled with
# real structures later (DMPE/DPPE/DSPE/DOPE/DMG/DSG-PEG conjugates and
# PEG-ceramides are all well-characterized commercial lipids - PubChem/
# Avanti Polar Lipids product pages are a good source, see chat notes).
# ---------------------------------------------------------------------
PEG_LIPID_TABLE = {
    1:  "DMPE-PEG0.55k",
    2:  "DMPE-PEG1k",
    3:  "DMPE-PEG2k",
    4:  "DPPE-PEG1k",
    5:  "DPPE-PEG2k",
    6:  "DSPE-PEG0.55k",
    7:  "DSPE-PEG1k",
    8:  "DSPE-PEG2k",
    9:  "DSPE-2arm-PEG2k",
    10: "DOPE-PEG0.55k",
    11: "DOPE-PEG1k",
    12: "DOPE-PEG2k",
    13: "DMG-PEG2k",
    14: "DSG-PEG2k",
    15: "Ceramide(C8)-PEG0.75k",
    16: "Ceramide(C8)-PEG2k",
    17: "Ceramide(C16)-PEG0.75k",
    18: "Ceramide(C16)-PEG2k",
}

# Fixed (non-PEG) lipids, same as script 09 - matched by alias against
# whatever is already in `lipids` from script 09's run.
FIXED_LIPID_ALIASES = {
    "ionizable": (["MC3", "DLin-MC3-DMA", "MC3 lipid"], "DLin-MC3-DMA", "ionizable"),
    "helper":    (["DSPC"], "DSPC", "helper"),
    "sterol":    (["Cholesterol", "CHOL"], "Cholesterol", "sterol"),
}

PEG_FNAME_RE = re.compile(r'^PEG(\d{1,2})_(\d)\.dat$', re.IGNORECASE)
HTS_CONC_FNAME_RE = re.compile(r'^HTS1_(\d)mM_LNP\.dat$', re.IGNORECASE)

HTS1_BUFFER = "25 mM citrate, pH 4"  # pre-purification condition, per SI text


def get_or_create_fixed_lipid(cur, aliases, common_name, lipid_class):
    for alias in aliases:
        cur.execute(
            "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
            (alias,),
        )
        row = cur.fetchone()
        if row:
            return row[0]
    print(f"WARNING: '{common_name}' not found in lipids table - inserting "
          f"placeholder (expected this to already exist from script 09).")
    cur.execute(
        """
        INSERT INTO lipids (smiles, common_name, lipid_class, source_dataset)
        VALUES (?, ?, ?, ?)
        """,
        (f"PLACEHOLDER_{common_name}", common_name, lipid_class, DATASET_ID),
    )
    return cur.lastrowid


def get_or_create_peg_lipid(cur, peg_index):
    common_name = PEG_LIPID_TABLE[peg_index]
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
        (common_name,),
    )
    row = cur.fetchone()
    if row:
        return row[0]
    cur.execute(
        """
        INSERT INTO lipids (
            smiles, common_name, lipid_class, lipid_code, source_dataset
        ) VALUES (?, ?, ?, ?, ?)
        """,
        (
            f"PLACEHOLDER_{common_name}", common_name, "peg",
            f"PEG{peg_index}", DATASET_ID,
        ),
    )
    return cur.lastrowid


def ensure_total_lipid_column(cur):
    cur.execute("PRAGMA table_info(physicochemical_measurements)")
    cols = {row[1] for row in cur.fetchall()}
    if "total_lipid_conc_mM" not in cols:
        cur.execute(
            "ALTER TABLE physicochemical_measurements "
            "ADD COLUMN total_lipid_conc_mM REAL"
        )
    if "np_ratio" not in cols:
        # Also added by script 09, but don't hard-depend on run order.
        cur.execute(
            "ALTER TABLE physicochemical_measurements ADD COLUMN np_ratio REAL"
        )


def parse_dat(filepath):
    """Plain 3-column Q/I/Error rows, same format as script 09."""
    rows = []
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) == 3:
                try:
                    rows.append(tuple(float(p) for p in parts))
                except ValueError:
                    continue
    return rows


def insert_saxs(cur, formulation_id, fpath, sample_label):
    saxs_dataset_id = formulation_id
    cur.execute(
        """
        INSERT OR IGNORE INTO saxs_datasets
            (saxs_dataset_id, dataset_title, formulation_id, experiment_type, local_dir)
        VALUES (?, ?, ?, ?, ?)
        """,
        (saxs_dataset_id, fpath.name, formulation_id, "HT-SAXS", str(fpath.parent)),
    )
    rows = parse_dat(fpath)
    if not rows:
        print(f"WARNING: no data rows parsed from {fpath.name}")
    cur.executemany(
        """
        INSERT INTO saxs_measurements
            (saxs_dataset_id, sample_file, sample_name, q, intensity, error)
        VALUES (?, ?, ?, ?, ?, ?)
        """,
        [(saxs_dataset_id, fpath.name, sample_label, q, i, e) for (q, i, e) in rows],
    )


def load_peg_screen(cur, src_dir, fixed_ids):
    n_files = 0
    for fpath in sorted(src_dir.glob("PEG*.dat")):
        m = PEG_FNAME_RE.match(fpath.name)
        if not m:
            print(f"SKIP (no match): {fpath.name}")
            continue

        peg_index, y = int(m.group(1)), float(m.group(2))
        if peg_index not in PEG_LIPID_TABLE:
            print(f"WARNING: unrecognized PEG index {peg_index} in {fpath.name}, skipping")
            continue

        peg_id = get_or_create_peg_lipid(cur, peg_index)
        sterol_pct = 50.0 - y
        formulation_id = f"PEG{peg_index}_{y:g}"

        cur.execute(
            """
            INSERT OR IGNORE INTO formulations (
                formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, sterol_lipid_id, peg_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                mixing_method, aqueous_buffer, notes
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                formulation_id, DATASET_ID, fixed_ids["publication_id"],
                fixed_ids["ionizable"], fixed_ids["helper"], fixed_ids["sterol"], peg_id,
                40.0, 10.0, sterol_pct, y,
                "robotic_liquid_handler_solvent_injection",
                "25 mM citrate, pH 4",
                f"PEG-lipid screen, PEG-lipid #{peg_index} "
                f"({PEG_LIPID_TABLE[peg_index]}) at {y:g} mol%, "
                f"from {fpath.name}. 1 mM total lipid, N/P=2.",
            ),
        )

        cur.execute(
            """
            INSERT INTO physicochemical_measurements (
                formulation_id, source_dataset, np_ratio,
                total_lipid_conc_mM, aqueous_phase, batch_or_replicate_label
            ) VALUES (?, ?, ?, ?, ?, ?)
            """,
            (formulation_id, DATASET_ID, 2, 1.0, "25 mM citrate, pH 4", fpath.name),
        )

        insert_saxs(cur, formulation_id, fpath, formulation_id)
        n_files += 1
    return n_files


def load_hts1_conc_series(cur, src_dir, fixed_ids):
    n_files = 0
    for fpath in sorted(src_dir.glob("HTS1_*mM_LNP.dat")):
        m = HTS_CONC_FNAME_RE.match(fpath.name)
        if not m:
            print(f"SKIP (no match): {fpath.name}")
            continue

        conc_mM = float(m.group(1))
        formulation_id = f"HTS1_{conc_mM:g}mM"

        cur.execute(
            """
            INSERT OR IGNORE INTO formulations (
                formulation_id, source_dataset, publication_id,
                ionizable_lipid_id, helper_lipid_id, sterol_lipid_id, peg_lipid_id,
                ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                mixing_method, aqueous_buffer, notes
            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """,
            (
                formulation_id, DATASET_ID, fixed_ids["publication_id"],
                fixed_ids["ionizable"], fixed_ids["helper"], fixed_ids["sterol"],
                fixed_ids["hts_peg"],
                40.0, 10.0, 48.0, 2.0,
                "robotic_liquid_handler_solvent_injection",
                HTS1_BUFFER,
                f"HTS1 composition (40:10:48:2, N/P=2) at {conc_mM:g} mM total "
                f"lipid concentration, from {fpath.name}. Used for SAXS peak "
                f"assignment (see SI text); distinct formulation_id from "
                f"HTS1_pre/HTS1_post since total lipid conc is the varied "
                f"parameter here.",
            ),
        )

        cur.execute(
            """
            INSERT INTO physicochemical_measurements (
                formulation_id, source_dataset, np_ratio,
                total_lipid_conc_mM, aqueous_phase, batch_or_replicate_label
            ) VALUES (?, ?, ?, ?, ?, ?)
            """,
            (formulation_id, DATASET_ID, 2, conc_mM, HTS1_BUFFER, fpath.name),
        )

        insert_saxs(cur, formulation_id, fpath, formulation_id)
        n_files += 1
    return n_files


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default="/scratch/em3g20/lnp_data/lnp.db")
    ap.add_argument("--src-dir", default="/home/em3g20/lnp/LNP-ASO-PEG-lipids")
    args = ap.parse_args()

    src_dir = Path(args.src_dir)
    if not src_dir.is_dir():
        raise SystemExit(f"Source dir not found: {src_dir}")

    con = sqlite3.connect(args.db)
    cur = con.cursor()

    ensure_total_lipid_column(cur)

    cur.execute("SELECT publication_id FROM publications WHERE doi = ?", (PUBLICATION_DOI,))
    row = cur.fetchone()
    if not row:
        raise SystemExit(
            f"Publication {PUBLICATION_DOI} not found - run "
            f"09_populate_saxs_hts_purification.py first (it registers the "
            f"publication and source_dataset rows this script depends on)."
        )
    publication_id = row[0]

    fixed_ids = {"publication_id": publication_id}
    for role, (aliases, common_name, lipid_class) in FIXED_LIPID_ALIASES.items():
        fixed_ids[role] = get_or_create_fixed_lipid(cur, aliases, common_name, lipid_class)
    # HTS1's own PEG lipid is #13, DMG-PEG2k, same one already used by script 09
    fixed_ids["hts_peg"] = get_or_create_peg_lipid(cur, 13)
    con.commit()

    n_peg = load_peg_screen(cur, src_dir, fixed_ids)
    n_hts = load_hts1_conc_series(cur, src_dir, fixed_ids)
    con.commit()
    con.close()

    print(f"Done. Loaded {n_peg} PEG-screen files and {n_hts} HTS1 "
          f"concentration-series files.")


if __name__ == "__main__":
    main()