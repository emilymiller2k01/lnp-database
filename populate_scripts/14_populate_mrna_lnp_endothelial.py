#!/usr/bin/env python3
"""
14_populate_mrna_lnp_endothelial.py

Populates UMEDD with:
High-throughput in vivo screen of functional mRNA delivery identifies
nanoparticles for endothelial cell gene editing
(PNAS 2018, DOI: 10.1073/pnas.1811276115)

Source: /home/em3g20/lnp/data/mrna_lnp_endothelial.csv

Input is LONG format: one row per (source_figure, page_number, LNP_num, field,
value). This script pivots to one formulation record per
(source_figure, page_number, LNP_num) group before inserting.

FIELD MAPPING NOTES:
  - Compound          -> ionizable lipid identity (varies per row -- these are
                          lipidoid nanoparticles, e.g. "7C1"; NOT a fixed
                          compound across the dataset like DLin-MC3-DMA was
                          in other scripts). Looked up/created per unique value.
  - PEG_Type          -> PEG-lipid identity (also varies, e.g. "C14PEG").
                          Looked up/created per unique value.
  - Compound_Mole_pct -> formulations.ionizable_mol_pct
  - Cholesterol_Mole_pct -> formulations.sterol_mol_pct (sterol lipid fixed
                          as "Cholesterol" -- not itself a varying field)
  - PEG_Mole_pct      -> formulations.peg_mol_pct
  - Mass_Ratio        -> formulations.cationic_lipid_to_cargo_wt_ratio.
                          This is the lipid:mRNA weight ratio (standard usage
                          in the lipidoid-screening literature this paper
                          belongs to), NOT a mass ratio between lipid
                          components -- so it does NOT go in
                          ionizable_mass_ratio/phospholipid_mass_ratio/etc.

No explicit helper (phospholipid) component appears in this data -- these
7C1-class lipidoid formulations are commonly ionizable-lipid + cholesterol +
PEG-lipid only, no separate helper phospholipid. helper_lipid_id left NULL.
(Note: mol%% sums are sometimes close to but not exactly 100 in the raw data,
e.g. 80+1.5+20=101.5 -- likely rounding in the original SI figure; not
corrected here, stored as-given.)

Run with: python3 14_populate_mrna_lnp_endothelial.py --db /path/to/umedd.db --csv /home/em3g20/lnp/data/mrna_lnp_endothelial.csv
"""

import argparse
import csv
import sqlite3
from collections import defaultdict

DATASET_ID = "mrna_lnp_endothelial_htscreen"

PUBLICATION = dict(
    doi="10.1073/pnas.1811276115",
    title="High-throughput in vivo screen of functional mRNA delivery "
          "identifies nanoparticles for endothelial cell gene editing",
    journal="PNAS",
    year=2018,
    authors=None,  # not provided in the material given -- fill in if needed
    url="https://www.pnas.org/doi/10.1073/pnas.1811276115",
)

FIXED_STEROL = dict(common_name="Cholesterol", lipid_class="sterol", aliases=["CHOL"])


def get_or_create_lipid_id(cur, common_name, lipid_class, dataset_id, aliases=None):
    aliases = aliases or []
    search_terms = [common_name] + aliases
    for alias in search_terms:
        cur.execute(
            "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
            (alias,)
        )
        row = cur.fetchone()
        if row:
            return row[0]
    print(f"WARNING: lipid '{common_name}' ({lipid_class}) not found -- inserting placeholder.")
    cur.execute("""
        INSERT INTO lipids (smiles, common_name, lipid_class, source_dataset)
        VALUES (?, ?, ?, ?)
    """, (f"PLACEHOLDER_{common_name}", common_name, lipid_class, dataset_id))
    return cur.lastrowid


def safe_float(val):
    if val is None:
        return None
    val = str(val).strip()
    if val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--csv", required=True)
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    cur = con.cursor()

    sterol_id = get_or_create_lipid_id(
        cur, FIXED_STEROL["common_name"], FIXED_STEROL["lipid_class"],
        DATASET_ID, FIXED_STEROL["aliases"]
    )
    con.commit()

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
        DATASET_ID, PUBLICATION["title"], PUBLICATION["url"], args.csv, "csv",
        "High-throughput lipidoid (e.g. 7C1-class) mRNA-LNP screen for "
        "endothelial gene editing. Long-format source CSV pivoted per LNP "
        "(source_figure/page_number/LNP_num). Ionizable lipid identity and "
        "PEG-lipid species vary per formulation -- looked up/created per "
        "unique value, not fixed across the dataset."
    ))

    # --- Pivot long -> wide ---
    groups = defaultdict(dict)
    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (row["source_figure"], row["page_number"], row["LNP_num"])
            groups[key][row["field"]] = row["value"]

    print(f"Parsed {len(groups)} LNP formulation groups from long-format CSV.")

    lipid_id_cache = {}  # (common_name, lipid_class) -> lipid_id, avoid repeat lookups

    def cached_lipid_id(common_name, lipid_class):
        key = (common_name, lipid_class)
        if key not in lipid_id_cache:
            lipid_id_cache[key] = get_or_create_lipid_id(cur, common_name, lipid_class, DATASET_ID)
        return lipid_id_cache[key]

    n_formulations = 0
    n_skipped = 0

    for (source_figure, page_number, lnp_num), fields in sorted(groups.items()):
        compound = fields.get("Compound")
        peg_type = fields.get("PEG_Type")

        if not compound:
            print(f"SKIP (no Compound field): {source_figure} p{page_number} LNP{lnp_num}")
            n_skipped += 1
            continue

        formulation_id = f"ENDO_{source_figure}_p{page_number}_LNP{lnp_num}"

        ionizable_id = cached_lipid_id(compound, "ionizable")
        peg_id = cached_lipid_id(peg_type, "peg") if peg_type else None

        ionizable_mol_pct = safe_float(fields.get("Compound_Mole_pct"))
        sterol_mol_pct = safe_float(fields.get("Cholesterol_Mole_pct"))
        peg_mol_pct = safe_float(fields.get("PEG_Mole_pct"))
        cargo_wt_ratio = safe_float(fields.get("Mass_Ratio"))

        pct_sum = sum(v for v in (ionizable_mol_pct, sterol_mol_pct, peg_mol_pct) if v is not None)
        notes = (
            f"From {source_figure}, page {page_number}, LNP #{lnp_num}. "
            f"No explicit helper/phospholipid component in source data "
            f"(helper_lipid_id NULL). Mol%% sum = {pct_sum:.2f} "
            f"(may not equal 100 exactly -- stored as-given from source SI)."
        )

        cur.execute("""
            INSERT OR IGNORE INTO formulations
                (formulation_id, source_dataset, publication_id,
                 ionizable_lipid_id, sterol_lipid_id, peg_lipid_id,
                 ionizable_mol_pct, sterol_mol_pct, peg_mol_pct,
                 cationic_lipid_to_cargo_wt_ratio, notes)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            formulation_id, DATASET_ID, publication_id,
            ionizable_id, sterol_id, peg_id,
            ionizable_mol_pct, sterol_mol_pct, peg_mol_pct,
            cargo_wt_ratio, notes
        ))

        n_formulations += 1
        if n_formulations % 50 == 0:
            con.commit()
            print(f"...committed after {n_formulations} formulations")

    con.commit()
    print(f"Done. Inserted {n_formulations} formulations, skipped {n_skipped} groups.")
    con.close()


if __name__ == "__main__":
    main()