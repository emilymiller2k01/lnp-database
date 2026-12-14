#!/usr/bin/env python3
"""
08_populate_saxs_diantvsnano.py

Populates UMEDD with SAXS data from:
Process Robustness in LNP Production: Microfluidic vs Turbulent Jet Mixing
(Mol. Pharmaceutics, 2023, DOI: 10.1021/acs.molpharmaceut.3c00390)

Source dir: /home/em3g20/lnp/LNP-ASO-DIANTvsNano
Filenames: <PREFIX><FRR><NP><MC3>.dat  e.g. D111.dat, D231.dat

TODO before running:
  1. Confirm PREFIX meanings (run the ls/grep commands to check for a second
     prefix -- e.g. "D" = turbulent jet, something else = microfluidic).
     If only one prefix exists, this folder may be ONE mixer's data only;
     check for a sibling directory for the other mixer.
  2. Confirm whether mRNA-LNP subset files live in this same folder or
     elsewhere (SI says "subset...replicated for mRNA-LNPs").
"""

import sqlite3
import re
from pathlib import Path

DB_PATH = "/scratch/em3g20/lnp_data/lnp.db"  # adjust to your actual UMEDD db path
SRC_DIR = Path("/home/em3g20/lnp/LNP-ASO-DIANTvsNano")
 
DATASET_ID = "diant_vs_nano_saxs"
 
FRR_MAP = {"1": 3.0, "2": 4.5, "3": 6.0}
NP_MAP  = {"1": 1, "2": 2, "3": 6}
MC3_MAP = {
    "1": dict(ionizable=32.7, helper=13.5, sterol=51.8, peg=2.1),
    "2": dict(ionizable=50.0, helper=10.0, sterol=38.5, peg=1.5),
    "3": dict(ionizable=59.3, helper=8.2,  sterol=31.3, peg=1.2),
}
 
# WORKING ASSUMPTION (not independently confirmed -- the .dat file headers only
# contain internal sample IDs like "C10_LNP_D17", which don't corroborate this
# since they're circular w.r.t. the D/G filename prefix itself). Based on
# reasoning from the paper's abstract/naming convention:
#   D = coaxial_turbulent_jet, G = staggered_herringbone_microfluidic
# If you get independent confirmation (e.g. peak-position/structural-order
# values per prefix matching the abstract's "turbulent jet = more variable,
# less ordered cores" claim), update MIXER_CONFIDENCE to "confirmed".
MIXER_CONFIDENCE = "assumed"  # change to "confirmed" once verified
PREFIX_TO_MIXER = {
    "D": "coaxial_turbulent_jet",
    "G": "staggered_herringbone_microfluidic",
}
 
# Lipid identities are FIXED across this entire dataset (all 54 files use the
# same four lipids; only mol% ratios and process params vary). Per the SI text:
#   ionizable: MC3 (DLin-MC3-DMA), helper: DSPC, sterol: Cholesterol, peg: DMG-PEG2000
# Matched by common_name against your existing `lipids` table (almost certainly
# already there from LNPDB/AGILE/etc.); if no match, a minimal placeholder row
# is inserted so formulations can still reference a valid lipid_id.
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
    """
    Look up a lipid by common_name (trying known aliases), returning its
    lipid_id. If no match exists anywhere in the lipids table, insert a
    minimal placeholder row (no SMILES yet) so formulations has a valid FK,
    and print a warning so it can be backfilled with real structure data later.
    """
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
        f"PLACEHOLDER_{role_info['common_name']}",  # smiles is NOT NULL in schema -- must backfill real SMILES later
        role_info["common_name"], role_info["lipid_class"], DATASET_ID
    ))
    return cur.lastrowid
 
FNAME_RE = re.compile(r'^([A-Za-z]+)(\d)(\d)(\d)\.dat$')
 
 
def parse_dat(filepath):
    """Parse ### DATA: block -> list of (q, intensity, error)."""
    rows = []
    started = False
    with open(filepath) as f:
        for line in f:
            if line.startswith("### DATA"):
                started = True
                continue
            if started and line.strip() and not line.startswith("#"):
                parts = line.split()
                if len(parts) == 3:
                    try:
                        rows.append(tuple(float(p) for p in parts))
                    except ValueError:
                        continue
    return rows
 
 
def ensure_np_ratio_column(cur):
    """physicochemical_measurements has no np_ratio column yet -- add if missing."""
    cur.execute("PRAGMA table_info(physicochemical_measurements)")
    cols = {row[1] for row in cur.fetchall()}
    if "np_ratio" not in cols:
        cur.execute("ALTER TABLE physicochemical_measurements ADD COLUMN np_ratio REAL")
 
 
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
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format, description)
        VALUES (?, ?, ?, ?, ?, ?)
    """, (
        DATASET_ID,
        "LNP-ASO SAXS: Coaxial Turbulent Jet vs Microfluidic Mixing",
        "https://pubs.acs.org/doi/10.1021/acs.molpharmaceut.3c00390",
        str(SRC_DIR),
        "dat",
        "HT-SAXS, ALS SIBYLS BL12.3.1. Full-factorial DOE (FRR x N/P x MC3%), "
        "coaxial turbulent jet vs staggered herringbone microfluidic mixer, "
        "ASO-LNPs + mRNA-LNP subset."
    ))
 
    n_files = 0
    n_skipped = 0
 
    for fpath in sorted(SRC_DIR.glob("*.dat")):
        m = FNAME_RE.match(fpath.name)
        if not m:
            print(f"SKIP (no match): {fpath.name}")
            n_skipped += 1
            continue
 
        prefix, frr_d, np_d, mc3_d = m.groups()
        mixer = PREFIX_TO_MIXER.get(prefix)
        if mixer is None:
            print(f"SKIP (unknown prefix '{prefix}'): {fpath.name}")
            n_skipped += 1
            continue
 
        formulation_id = f"DIANT_{prefix}_{frr_d}{np_d}{mc3_d}"
        mc3 = MC3_MAP[mc3_d]
 
        cur.execute("""
            INSERT OR IGNORE INTO formulations
                (formulation_id, source_dataset,
                 ionizable_lipid_id, helper_lipid_id, sterol_lipid_id, peg_lipid_id,
                 ionizable_mol_pct, helper_mol_pct, sterol_mol_pct, peg_mol_pct,
                 mixing_method, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID,
            lipid_ids["ionizable"], lipid_ids["helper"], lipid_ids["sterol"], lipid_ids["peg"],
            mc3["ionizable"], mc3["helper"], mc3["sterol"], mc3["peg"],
            mixer,
            f"ASO-LNP, MC3/DSPC/Chol/DMG-PEG2000, from {fpath.name}. "
            f"Mixer prefix '{prefix}' -> {mixer} [{MIXER_CONFIDENCE}, not from file metadata]."
        ))
 
        # FRR and N/P are process/characterization params in this schema,
        # not formulation-identity columns -- they live in
        # physicochemical_measurements alongside (if you have it) size/PDI/EE%.
        cur.execute("""
            INSERT INTO physicochemical_measurements
                (formulation_id, source_dataset, flow_rate_ratio, np_ratio, batch_or_replicate_label)
            VALUES (?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, FRR_MAP[frr_d], NP_MAP[np_d], fpath.name
        ))
 
        saxs_dataset_id = formulation_id  # 1:1 here; adjust if replicates exist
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
        if n_files % 10 == 0:
            con.commit()
            print(f"...committed after {n_files} files")
 
    con.commit()
    print(f"Done. Inserted {n_files} files, skipped {n_skipped}.")
    con.close()
 
 
if __name__ == "__main__":
    main()