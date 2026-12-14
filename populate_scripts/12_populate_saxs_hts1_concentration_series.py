#!/usr/bin/env python3
"""
11_populate_saxs_hts1_concentration_series.py

Populates UMEDD with SAXS data from:
Correlating the Structure and Gene Silencing Activity of Oligonucleotide-Loaded
Lipid Nanoparticles Using Small-Angle X-Ray Scattering
(ACS Nano 2023, DOI: 10.1021/acsnano.3c01186)

Source dir: /home/em3g20/lnp/LNP-ASO_HTS1_concentrations_series
Files: 1mM_LNP.dat, 2mM_LNP.dat, 4mM_LNP.dat

SAME PAPER as 09_populate_saxs_hts_purification.py -- this is the total-lipid-
concentration series for the HTS1 formulation specifically (40 mol% MC3,
10 mol% DSPC, 48 mol% cholesterol, 2 mol% DMG-PEG2k, N/P=2), run pre-
purification in 25 mM citrate buffer pH 4, per the dataset abstract text.
This IS the same recipe as HTS1_pre from script 09 -- these are additional
concentration points for that formulation, not a new composition. Linked
via formulation_crossref rather than merged into the same formulation_id,
since concentration is itself a first-class variable being studied here
(the abstract discusses how peak splitting changes with concentration).

SI PDF (nn3c01186_si_001.pdf) does not add composition details beyond the
dataset abstract for this specific sub-experiment -- Tables S1/S2 there
describe OTHER formulation libraries (PEG-lipid screens), not this
concentration series, so they are not used here.

Run with: python3 11_populate_saxs_hts1_concentration_series.py --db /path/to/umedd.db
"""

import argparse
import sqlite3
import re
from pathlib import Path

DEFAULT_SRC_DIR = Path("/home/em3g20/lnp/LNP-ASO_HTS1_concentrations_series")
DATASET_ID = "hts1_concentration_series_saxs"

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

# Fixed composition for all three files, per dataset abstract text.
HTS1_COMPOSITION = dict(ionizable=40.0, helper=10.0, sterol=48.0, peg=2.0, np_ratio=2)
BUFFER_PRE_PURIFICATION = "25 mM citrate, pH 4"

# Peak assignments reported in the paper's abstract, for the 4 mM sample --
# stored as text notes only, NOT parsed into new numeric columns, since this
# is the paper's own interpretation rather than something derivable from the
# raw .dat files themselves.
PEAK_NOTES = {
    1: "Lower total lipid concentration (1 mM): main HII/L-alpha peak splitting "
       "less resolved per paper's abstract discussion.",
    2: "Lower total lipid concentration (2 mM): main HII/L-alpha peak splitting "
       "less resolved per paper's abstract discussion.",
    4: "4 mM: two resolved peaks at q=0.126 / 0.139 A^-1 (d=50 / 45 A), assigned "
       "to HII and L-alpha phases respectively, with ancillary HII peaks at "
       "q=0.218 / 0.251 A^-1 confirming hexagonal packing at d=50 A "
       "(per paper's abstract).",
}

FNAME_RE = re.compile(r'^(\d+)mM_LNP\.dat$', re.IGNORECASE)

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
    print(f"WARNING: lipid '{role_info['common_name']}' not found -- inserting placeholder.")
    cur.execute("""
        INSERT INTO lipids (smiles, common_name, lipid_class, source_dataset)
        VALUES (?, ?, ?, ?)
    """, (
        f"PLACEHOLDER_{role_info['common_name']}",
        role_info["common_name"], role_info["lipid_class"], DATASET_ID
    ))
    return cur.lastrowid


def ensure_columns(cur):
    cur.execute("PRAGMA table_info(physicochemical_measurements)")
    cols = {row[1] for row in cur.fetchall()}
    if "np_ratio" not in cols:
        cur.execute("ALTER TABLE physicochemical_measurements ADD COLUMN np_ratio REAL")
    if "total_lipid_concentration_mM" not in cols:
        cur.execute("ALTER TABLE physicochemical_measurements ADD COLUMN total_lipid_concentration_mM REAL")


def parse_dat(filepath):
    """Same plain 3-column format as the HTS pre/post-purification files
    (no '### DATA:' header in this sub-dataset per user's description --
    but handle both, in case)."""
    rows = []
    started_marker_seen = False
    with open(filepath) as f:
        first_lines = [next(f, "") for _ in range(3)]
        has_marker = any(l.startswith("### DATA") for l in first_lines)
        f.seek(0)
        for line in f:
            line_stripped = line.strip()
            if has_marker:
                if line.startswith("### DATA"):
                    started_marker_seen = True
                    continue
                if not started_marker_seen:
                    continue
            if not line_stripped or line_stripped.startswith("#"):
                continue
            parts = line_stripped.split()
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

    ensure_columns(cur)

    lipid_ids = {role: get_or_create_lipid_id(cur, info) for role, info in DATASET_LIPIDS.items()}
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
        "HTS1 ASO-LNP SAXS: Total Lipid Concentration Series (1/2/4 mM)",
        PUBLICATION["url"],
        str(src_dir),
        "dat",
        "HT-SAXS, ALS SIBYLS BL12.3.1. Fixed formulation (40:10:48:2 "
        "MC3:DSPC:Chol:DMG-PEG2k, N/P=2), pre-purification in 25 mM citrate "
        "buffer pH 4, across total lipid concentrations of 1, 2, and 4 mM. "
        "Same recipe as HTS1_pre from the pre/post-purification dataset "
        "(source_dataset='hts_lnp_purification_saxs') -- see formulation_crossref."
    ))

    n_files, n_skipped = 0, 0

    for fpath in sorted(src_dir.glob("*.dat")):
        m = FNAME_RE.match(fpath.name)
        if not m:
            print(f"SKIP (no match): {fpath.name}")
            n_skipped += 1
            continue

        conc_mM = int(m.group(1))
        formulation_id = f"HTS1_conc_{conc_mM}mM"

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
            HTS1_COMPOSITION["ionizable"], HTS1_COMPOSITION["helper"],
            HTS1_COMPOSITION["sterol"], HTS1_COMPOSITION["peg"],
            "robotic_liquid_handler_solvent_injection",
            BUFFER_PRE_PURIFICATION,
            f"HTS1 formulation, {conc_mM} mM total lipid, pre-purification, "
            f"from {fpath.name}. {PEAK_NOTES.get(conc_mM, '')}"
        ))

        cur.execute("""
            INSERT INTO physicochemical_measurements
                (formulation_id, source_dataset, np_ratio, total_lipid_concentration_mM,
                 aqueous_phase, batch_or_replicate_label)
            VALUES (?, ?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, HTS1_COMPOSITION["np_ratio"], conc_mM,
            BUFFER_PRE_PURIFICATION, fpath.name
        ))

        # Cross-reference to HTS1_pre from the pre/post-purification dataset --
        # same lipid identity and ratios, same buffer/purification state,
        # different total lipid concentration.
        cur.execute("""
            INSERT OR IGNORE INTO formulation_crossref
                (formulation_id_a, formulation_id_b, match_confidence, notes)
            VALUES (?, ?, ?, ?)
        """, (
            formulation_id, "HTS1_pre", "same_lipid_diff_ratio",
            "Same 40:10:48:2 MC3:DSPC:Chol:DMG-PEG2k recipe, N/P=2, "
            "pre-purification/citrate buffer as HTS1_pre; differs only in "
            "total lipid concentration (this row vs HTS1_pre's concentration, "
            "which is not separately specified in the purification-series SI)."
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

    con.commit()
    print(f"Done. Inserted {n_files} files, skipped {n_skipped}.")
    con.close()


if __name__ == "__main__":
    main()