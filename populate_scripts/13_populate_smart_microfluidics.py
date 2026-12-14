#!/usr/bin/env python3
"""
12_populate_smart_microfluidics.py

Populates UMEDD with:
Smart Microfluidics: a curated dataset of microfluidic liposome formulations
with cross-laboratory validation for machine-learning applications
https://www.sciencedirect.com/science/article/pii/S2352340926002209

Reads the combined CSV produced by your pandas pipeline
(combined_all_with_flags.csv, or microfluids_real.csv / microfluids_with_synthetic.csv).

*** NOTE ON DROPPED COLUMNS ***
The "raw" source files (initial/new formulations, wet-lab validation) have
ID, ML, CHIP, and OUTPUT columns. The actual combine script reads from
formulations.csv / wet_lab_validation.csv, which only carry
ESM,HSPC,CHOL,PEG,TFR,FRR,AQUEOUS,SIZE,PDI (+ source/is_synthetic added by
the script) -- ID/ML/CHIP/OUTPUT are NOT in that path. This script handles
both cases: if those columns exist in your input CSV, they're used; if not,
formulation_id is auto-generated from row index + source, and chip_type is
left NULL. If you want chip type and original IDs preserved long-term,
regenerate formulations.csv/wet_lab_validation.csv upstream to retain them.

These are conventional (non-ionizable) liposomes -- ionizable_lipid_id is
NULL for every row. ESM/HSPC/CHOL/PEG values don't sum to 100, so they're
treated as MASS ratios (schema's phospholipid_mass_ratio /
cholesterol_mass_ratio / peg_mass_ratio), not mol%.

Run with: python3 12_populate_smart_microfluidics.py --db /path/to/umedd.db --csv /path/to/combined_all_with_flags.csv
"""

import argparse
import csv
import sqlite3
from pathlib import Path

DATASET_ID = "smart_microfluidics_liposomes"

PUBLICATION = dict(
    doi=None,  # fill in once you have it -- ScienceDirect link given doesn't include a DOI string directly
    title="Smart Microfluidics: a curated dataset of microfluidic liposome "
          "formulations with cross-laboratory validation for machine-learning applications",
    journal=None,
    year=None,
    authors=None,
    url="https://www.sciencedirect.com/science/article/pii/S2352340926002209",
)

# ESM and HSPC are both phospholipid "helper" lipids -- exactly one is
# typically nonzero per row (which one used = the "ML" label in raw data,
# not present in the combined CSV). We sum them into phospholipid_mass_ratio
# and record which one(s) were nonzero in notes, since the schema has a
# single phospholipid_mass_ratio slot, not separate ESM/HSPC columns.
PHOSPHOLIPID_LIPIDS = {
    "ESM": dict(common_name="Egg Sphingomyelin (ESM)", lipid_class="helper",
                aliases=["ESM", "Egg Sphingomyelin", "Egg SM"]),
    "HSPC": dict(common_name="HSPC", lipid_class="helper",
                 aliases=["HSPC", "Hydrogenated Soy PC"]),
}
OTHER_LIPIDS = {
    "sterol": dict(common_name="Cholesterol", lipid_class="sterol",
                    aliases=["Cholesterol", "CHOL"]),
    # PEG-lipid species not specified in this dataset -- generic placeholder,
    # NOT the same as DMG-PEG2000 used in the ionizable-LNP datasets. Flagged
    # via a distinct common_name so it won't accidentally match those aliases.
    "peg": dict(common_name="Unspecified PEG-lipid (Smart Microfluidics dataset)",
                lipid_class="peg", aliases=["Unspecified PEG-lipid (Smart Microfluidics dataset)"]),
}


def safe_float(val):
    """Returns float(val), or None for blank/missing/unparseable values."""
    if val is None:
        return None
    val = str(val).strip()
    if val == "":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def get_or_create_lipid_id(cur, role_info):
    search_terms = [role_info["common_name"]] + role_info["aliases"]
    for alias in search_terms:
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True, help="Path to UMEDD sqlite database")
    ap.add_argument("--csv", required=True,
                     help="Path to combined CSV (combined_all_with_flags.csv, "
                          "microfluids_real.csv, or microfluids_with_synthetic.csv)")
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    cur = con.cursor()

    hspc_lipid_id = get_or_create_lipid_id(cur, PHOSPHOLIPID_LIPIDS["HSPC"])
    esm_lipid_id = get_or_create_lipid_id(cur, PHOSPHOLIPID_LIPIDS["ESM"])
    sterol_id = get_or_create_lipid_id(cur, OTHER_LIPIDS["sterol"])
    peg_id = get_or_create_lipid_id(cur, OTHER_LIPIDS["peg"])
    con.commit()
    print(f"Resolved lipid_ids: HSPC={hspc_lipid_id}, ESM={esm_lipid_id}, "
          f"sterol={sterol_id}, peg={peg_id}")

    cur.execute("""
        INSERT OR IGNORE INTO source_datasets
            (dataset_id, dataset_name, source_url, local_path, file_format, description)
        VALUES (?, ?, ?, ?, ?, ?)
    """, (
        DATASET_ID, PUBLICATION["title"], PUBLICATION["url"], args.csv, "csv",
        "Curated microfluidic liposome formulations (ESM/HSPC + cholesterol + "
        "unspecified PEG-lipid), real + wet-lab-validated + synthetic "
        "(GN/SMOTE-augmented) rows. Mass ratios, not mol%. PEG-lipid species "
        "and chip type not resolvable from combined CSV -- see script docstring."
    ))

    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = set(reader.fieldnames)
        has_id = "ID" in fieldnames
        has_chip = "CHIP" in fieldnames
        has_ml = "ML" in fieldnames
        has_output = "OUTPUT" in fieldnames
        has_source = "source" in fieldnames
        has_synthetic = "is_synthetic" in fieldnames

        print(f"CSV columns: {sorted(fieldnames)}")
        print(f"Optional columns present -> ID:{has_id} CHIP:{has_chip} "
              f"ML:{has_ml} OUTPUT:{has_output} source:{has_source} is_synthetic:{has_synthetic}")

        n_rows = 0
        for i, row in enumerate(reader):
            source_tag = row.get("source", "unknown") if has_source else "unknown"
            formulation_id = row["ID"] if has_id and row.get("ID") else f"{source_tag}_{i:05d}"
            formulation_id = f"SM_{formulation_id}"  # namespace to avoid cross-dataset collisions

            esm = safe_float(row["ESM"]) or 0.0
            hspc = safe_float(row["HSPC"]) or 0.0
            chol = safe_float(row["CHOL"])
            peg = safe_float(row["PEG"])
            phospholipid_total = esm + hspc

            is_synthetic = False
            if has_synthetic:
                is_synthetic = str(row["is_synthetic"]).strip().lower() in ("true", "1", "yes")

            notes_parts = [f"From Smart Microfluidics dataset, row {i}."]
            if esm > 0 and hspc > 0:
                notes_parts.append(f"Mixed phospholipid: ESM={esm}, HSPC={hspc} (both nonzero).")
            elif esm > 0:
                notes_parts.append(f"Phospholipid = ESM ({esm}).")
            elif hspc > 0:
                notes_parts.append(f"Phospholipid = HSPC ({hspc}).")
            if has_ml and row.get("ML"):
                notes_parts.append(f"ML label: {row['ML']}.")
            if has_output and row.get("OUTPUT"):
                notes_parts.append(f"OUTPUT flag: {row['OUTPUT']}.")
            if has_chip and row.get("CHIP"):
                notes_parts.append(f"Chip: {row['CHIP']} (not stored in mixing_method -- "
                                    f"see notes; add chip_type handling if needed).")

            size_nm = safe_float(row.get("SIZE"))
            pdi = safe_float(row.get("PDI"))
            tfr = safe_float(row.get("TFR"))
            frr = safe_float(row.get("FRR"))
            if size_nm is None or pdi is None:
                notes_parts.append("WARNING: SIZE and/or PDI missing/blank in source CSV for this row.")

            cur.execute("""
                INSERT OR IGNORE INTO formulations
                    (formulation_id, source_dataset,
                     helper_lipid_id, sterol_lipid_id, peg_lipid_id,
                     phospholipid_mass_ratio, cholesterol_mass_ratio, peg_mass_ratio,
                     mixing_method, aqueous_buffer, notes)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                formulation_id, DATASET_ID,
                (esm_lipid_id if esm >= hspc else hspc_lipid_id),  # dominant phospholipid as primary FK
                sterol_id, peg_id,
                phospholipid_total, chol, peg,
                "microfluidic",
                row.get("AQUEOUS", ""),
                " ".join(notes_parts)
            ))

            # Resume-safety: skip if this formulation already has a measurement
            # row from this dataset (e.g. a prior run that crashed partway through).
            cur.execute("""
                SELECT 1 FROM physicochemical_measurements
                WHERE formulation_id = ? AND source_dataset = ?
                LIMIT 1
            """, (formulation_id, DATASET_ID))
            if cur.fetchone():
                n_rows += 1
                continue

            cur.execute("""
                INSERT INTO physicochemical_measurements
                    (formulation_id, source_dataset, size_nm, pdi,
                     total_flow_rate, flow_rate_ratio, aqueous_phase,
                     chip_type, is_synthetic, batch_or_replicate_label)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                formulation_id, DATASET_ID,
                size_nm, pdi,
                tfr, frr, row.get("AQUEOUS", ""),
                row.get("CHIP") if has_chip else None,
                is_synthetic,
                source_tag
            ))

            n_rows += 1
            if n_rows % 50 == 0:
                con.commit()
                print(f"...committed after {n_rows} rows")

    con.commit()
    print(f"Done. Inserted {n_rows} formulations.")
    con.close()


if __name__ == "__main__":
    main()