#!/usr/bin/env python3
"""
09_populate_saxs_hts_purification.py

Populates UMEDD with SAXS data from:
Correlating the Structure and Gene Silencing Activity of Oligonucleotide-Loaded
Lipid Nanoparticles Using Small-Angle X-Ray Scattering
(ACS Nano 2023, DOI: 10.1021/acsnano.3c01186)

Source dir: /home/em3g20/lnp/LNP-ASO_pre_post_purification
Files: HTS{1,2,3}_{pre,post}_purification.dat  (note: one file on disk is
       misspelled "HTS3_post_putification.dat" -- handled via regex below,
       don't just rename it in case other scripts/notes reference the typo'd name)

Unlike the DIANT/turbulent-jet dataset, formulation composition here is given
EXPLICITLY in the source SI text (not decoded from a factorial filename code),
so these values are taken directly from the "File description" section --
no assumptions needed.

NOTE ON A DISCREPANCY: SI Table S1 lists a 40:10:38:5 (MC3:DSPC:chol:PEG)
composition for a 5%-PEG, N/P=2 formulation, but the file-description text
for HTS2 gives 40:10:45:5 (cholesterol 45%, not 38%) for what is nominally
the same PEG%/N-P combination. These are NOT assumed to be the same
formulation here -- only the file-description numbers (directly tied to the
HTS2 filename) are used. Table S1's separate formulations are not loaded by
this script; load them separately if needed, with their own formulation_ids.
"""

import sqlite3
import re
from pathlib import Path

DB_PATH = "/scratch/em3g20/lnp_data/lnp.db"  # <-- confirm this matches your real path
SRC_DIR = Path("/home/em3g20/lnp/LNP-ASO-PEG-lipids")

DATASET_ID = "hts_lnp_purification_saxs"

PUBLICATION = dict(
    doi="10.1021/acsnano.3c01186",
    title="Correlating the Structure and Gene Silencing Activity of "
          "Oligonucleotide-Loaded Lipid Nanoparticles Using Small-Angle X-Ray Scattering",
    journal="ACS Nano",
    year=2023,
    authors="Hammel M, Fan Y, Sarode A, Byrnes AE, Zang N, Kou P, Nagapudi K, "
            "Leung D, Hoogenraad CC, Chen T, Yen CW, Hura GL",
    url="https://pubs.acs.org/doi/10.1021/acsnano.3c01186",
)

# Explicit compositions from the SI "File description" section (mol%).
# All formulations share the same four lipids (MC3/DSPC/Chol/DMG-PEG2k);
# only ratios and N/P vary.
HTS_FORMULATIONS = {
    "HTS1": dict(ionizable=40.0, helper=10.0, sterol=48.0, peg=2.0, np_ratio=2),
    "HTS2": dict(ionizable=40.0, helper=10.0, sterol=45.0, peg=5.0, np_ratio=2),
    "HTS3": dict(ionizable=40.0, helper=10.0, sterol=48.0, peg=2.0, np_ratio=5),
}

BUFFER_BY_STATE = {
    "pre":  "25 mM citrate, pH 4",
    "post": "PBS, pH 7.4",
}

# Matches HTS1_pre_purification.dat, HTS3_post_purification.dat,
# and the typo'd HTS3_post_putification.dat
FNAME_RE = re.compile(r'^(HTS[123])_(pre|post)_pu[rt]ification\.dat$', re.IGNORECASE)

DATASET_LIPIDS = {
    "ionizable": dict(common_name="DLin-MC3-DMA", lipid_class="ionizable",
                       aliases=["MC3", "DLin-MC3-DMA", "MC3 lipid"]),
    "helper":    dict(common_name="DSPC", lipid_class="helper",
                       aliases=["DSPC"]),
    "sterol":    dict(common_name="Cholesterol", lipid_class="sterol",
                       aliases=["Cholesterol", "CHOL"]),
    "peg":       dict(common_name="DMG-PEG2000", lipid_class="peg",
                       aliases=["DMG-PEG2000", "DMG-PEG2k", "PEG-DMG"]),
}


def get_or_create_lipid_id(cur, role_info):
    for alias in role_info["aliases"]:
        cur.execute(
            "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
            (alias,)
        )
        row = cur.fetchone()
        if row:
            return row[0]
    print(f"WARNING: lipid '{role_info['common_name']}' not found in `lipids` table "
          f"-- inserting placeholder row with dummy SMILES (needs real SMILES/MW backfill).")
    cur.execute("""
        INSERT INTO lipids (smiles, common_name, lipid_class, source_dataset)
        VALUES (?, ?, ?, ?)
    """, (
        f"PLACEHOLDER_{role_info['common_name']}",
        role_info["common_name"], role_info["lipid_class"], DATASET_ID
    ))
    return cur.lastrowid


def ensure_np_ratio_column(cur):
    cur.execute("PRAGMA table_info(physicochemical_measurements)")
    cols = {row[1] for row in cur.fetchall()}
    if "np_ratio" not in cols:
        cur.execute("ALTER TABLE physicochemical_measurements ADD COLUMN np_ratio REAL")


def parse_dat(filepath):
    """This dataset's .dat files are plain 3-column Q/I/Error rows (no
    '### DATA:' header block like the DIANT files) -- parse any line that
    splits into exactly 3 floats."""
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


def main():
    con = sqlite3.connect(DB_PATH)
    cur = con.cursor()

    ensure_np_ratio_column(cur)

    lipid_ids = {
        role: get_or_create_lipid_id(cur, info)
        for role, info in DATASET_LIPIDS.items()
    }
    con.commit()
    print("Resolved lipid_ids:", lipid_ids)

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
        "HTS ASO-LNP SAXS: Pre- vs Post-Purification Structure",
        PUBLICATION["url"],
        str(SRC_DIR),
        "dat",
        "HT-SAXS, ALS SIBYLS BL12.3.1. Three formulations (HTS1-3) varying "
        "PEG-lipid mol% and N/P ratio, each measured pre-purification "
        "(citrate buffer) and post-purification (PBS)."
    ))

    n_files = 0
    n_skipped = 0

    for fpath in sorted(SRC_DIR.glob("*.dat")):
        m = FNAME_RE.match(fpath.name)
        if not m:
            print(f"SKIP (no match): {fpath.name}")
            n_skipped += 1
            continue

        hts_key, state = m.group(1).upper(), m.group(2).lower()
        comp = HTS_FORMULATIONS[hts_key]
        buffer = BUFFER_BY_STATE[state]

        formulation_id = f"{hts_key}_{state}"

        cur.execute("""
            INSERT OR IGNORE INTO formulations
                (formulation_id, source_dataset, publication_id,
                 ionizable_lipid_id, helper_lipid_id, sterol_lipid_id, peg_lipid_id,
                 ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                 mixing_method, aqueous_buffer, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, publication_id,
            lipid_ids["ionizable"], lipid_ids["helper"], lipid_ids["sterol"], lipid_ids["peg"],
            comp["ionizable"], comp["helper"], comp["sterol"], comp["peg"],
            "robotic_liquid_handler_solvent_injection",
            buffer,
            f"ASO-LNP {hts_key}, {state}-purification, from {fpath.name}. "
            f"Composition per SI file-description text (may differ from SI Table S1 "
            f"cholesterol% for nominally similar PEG%/N-P combos -- see script docstring)."
        ))

        cur.execute("""
            INSERT INTO physicochemical_measurements
                (formulation_id, source_dataset, np_ratio, aqueous_phase, batch_or_replicate_label)
            VALUES (?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, comp["np_ratio"], buffer, fpath.name
        ))

        saxs_dataset_id = formulation_id
        cur.execute("""
            INSERT OR IGNORE INTO saxs_datasets
                (saxs_dataset_id, dataset_title, formulation_id, experiment_type, local_dir)
            VALUES (?, ?, ?, ?, ?)
        """, (
            saxs_dataset_id, fpath.name, formulation_id, "HT-SAXS", str(SRC_DIR)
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

    con.commit()
    print(f"Done. Inserted {n_files} files, skipped {n_skipped}.")
    con.close()


if __name__ == "__main__":
    main()