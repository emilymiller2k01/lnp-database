#!/usr/bin/env python3
"""
15_populate_moore_nanomedicine_production.py

Populates UMEDD with:
Unleashing the power of machine learning in nanomedicine formulation development
(ChemRxiv preprint, DOI: 10.26434/chemrxiv-2025-2lb14-v2)
Same Moore/Decuzzi group paper whose SI (SHAP feature importance, production
parameter space figures) was loaded earlier -- this is the underlying
production log data referenced by those figures.

Source: /home/em3g20/lnp/data/lnp_moore_nanomedicine.csv

*** SCHEMA EXTENSION: formulation_reagents ***
This dataset has up to 6 organic-phase + 2 aqueous-phase reagent slots per
row, with NO explicit role label (no "this is the ionizable lipid" field --
just reagent name + concentration). Reagents span polymers (e.g. "Resomer RG
504 H" for PLGA) as well as lipids, across three particle classes (PLGA NP,
liposome, LNP). Forcing this into the fixed ionizable/helper/sterol/peg
columns in `formulations` would require guessing each reagent's role from
its name -- wrong by construction for polymers, and unreliable for lipids
without a maintained name->role lookup table.

Instead, a new table is created:

    CREATE TABLE formulation_reagents (
        reagent_id       INTEGER PRIMARY KEY AUTOINCREMENT,
        formulation_id    TEXT REFERENCES formulations(formulation_id),
        source_dataset       TEXT REFERENCES source_datasets(dataset_id),
        phase                   TEXT,   -- 'organic' / 'aqueous'
        slot                       INTEGER,  -- orgReag1..6 -> 1..6, aqReag1..2 -> 1..2
        reagent_name                  TEXT,
        lipid_id                        INTEGER REFERENCES lipids(lipid_id),  -- NULL if not a lipid
        guessed_lipid_class                TEXT,  -- heuristic only, see LIPID_ROLE_KEYWORDS
        concentration_mM                       REAL
    );

This preserves the data faithfully. `formulations.ionizable_lipid_id` etc.
are left NULL for every row from this dataset -- query formulation_reagents
instead. `guessed_lipid_class` is a keyword-based heuristic (see
LIPID_ROLE_KEYWORDS below) and should be spot-checked, not trusted blindly --
e.g. it will misclassify anything not matching a known substring.

Run with: python3 15_populate_moore_nanomedicine_production.py --db /path/to/umedd.db --csv /home/em3g20/lnp/data/lnp_moore_nanomedicine.csv
"""

import argparse
import csv
import sqlite3

DATASET_ID = "moore_nanomedicine_production_log"

PUBLICATION = dict(
    doi="10.26434/chemrxiv-2025-2lb14-v2",
    title="Unleashing the power of machine learning in nanomedicine formulation development",
    journal="ChemRxiv (preprint)",
    year=2025,
    authors="Moore TL, Pesce C, Greco A, Pisante C, Avancini G, Di Francesco V, Decuzzi P",
    url="https://chemrxiv.org/doi/full/10.26434/chemrxiv-2025-2lb14-v2",
)

# Best-effort, keyword-based role classifier. NOT authoritative -- flags a
# guess only. Anything not matched falls back to 'unclassified' (lipids) or
# 'polymer' (if class/np_type indicates a polymeric particle).
LIPID_ROLE_KEYWORDS = {
    "ionizable": ["mc3", "sm-102", "alc-0315", "dlin", "dodap", "dotap", "7c1", "c12-200", "lipidoid"],
    "sterol":    ["cholesterol", "chol"],
    "peg":       ["peg", "dmg-peg", "dspe-peg"],
    "helper":    ["dspc", "dope", "dppc", "dmpc", "dopc", "popc", "dsps"],
}
POLYMER_KEYWORDS = ["resomer", "plga", "pla", "plg", "pcl"]
CARGO_KEYWORDS = ["mrna", "sirna", "aso", "dna", "pdna", "sgrna", "curcumin", "oligonucleotide"]

ORG_REAGENT_SLOTS = 6
AQ_REAGENT_SLOTS = 2


def guess_lipid_class(reagent_name, np_class, np_type):
    name_lower = (reagent_name or "").lower()
    if any(kw in name_lower for kw in CARGO_KEYWORDS):
        return "cargo"
    for role, keywords in LIPID_ROLE_KEYWORDS.items():
        if any(kw in name_lower for kw in keywords):
            return role
    if any(kw in name_lower for kw in POLYMER_KEYWORDS):
        return "polymer"
    combined_type = f"{np_class or ''} {np_type or ''}".lower()
    if "polymeric" in combined_type or "plga" in combined_type:
        return "polymer"
    return "unclassified"


def get_or_create_lipid_id(cur, common_name, lipid_class, dataset_id):
    if lipid_class in ("polymer", "cargo"):
        return None  # not stored in `lipids` -- polymers aren't lipids, leave FK NULL
    cur.execute(
        "SELECT lipid_id FROM lipids WHERE common_name = ? COLLATE NOCASE",
        (common_name,)
    )
    row = cur.fetchone()
    if row:
        return row[0]
    print(f"WARNING: lipid '{common_name}' (guessed class: {lipid_class}) not found -- inserting placeholder.")
    cur.execute("""
        INSERT INTO lipids (smiles, common_name, lipid_class, source_dataset)
        VALUES (?, ?, ?, ?)
    """, (f"PLACEHOLDER_{common_name}", common_name, lipid_class, dataset_id))
    return cur.lastrowid


def safe_float(val):
    if val is None:
        return None
    val = str(val).strip()
    if val == "" or val.upper() == "NA":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def ensure_schema(cur):
    cur.execute("""
        CREATE TABLE IF NOT EXISTS formulation_reagents (
            reagent_id INTEGER PRIMARY KEY AUTOINCREMENT,
            formulation_id TEXT REFERENCES formulations(formulation_id),
            source_dataset TEXT REFERENCES source_datasets(dataset_id),
            phase TEXT,
            slot INTEGER,
            reagent_name TEXT,
            lipid_id INTEGER REFERENCES lipids(lipid_id),
            guessed_lipid_class TEXT,
            concentration_mM REAL
        )
    """)
    cur.execute("PRAGMA table_info(formulations)")
    cols = {row[1] for row in cur.fetchall()}
    for col, coltype in [
        ("commit_id", "TEXT"), ("production_date", "TEXT"), ("manufacturer", "TEXT"),
        ("instrument", "TEXT"), ("np_class", "TEXT"), ("np_type", "TEXT"),
        ("organic_phase", "TEXT"), ("total_org_conc_mM", "REAL"), ("total_aq_conc_mM", "REAL"),
        ("payload", "TEXT"), ("payload_conc_mM", "REAL"),
    ]:
        if col not in cols:
            cur.execute(f"ALTER TABLE formulations ADD COLUMN {col} {coltype}")

    cur.execute("PRAGMA table_info(physicochemical_measurements)")
    cols = {row[1] for row in cur.fetchall()}
    if "zeta_potential_mv" not in cols and "zeta_potential_mV" not in cols:
        pass  # zeta_potential_mv already exists per original schema; nothing to add


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    ap.add_argument("--csv", required=True)
    args = ap.parse_args()

    con = sqlite3.connect(args.db)
    cur = con.cursor()

    ensure_schema(cur)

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
        "Production log spanning PLGA nanoparticles, liposomes, and LNPs. "
        "Reagent roles (ionizable/helper/sterol/peg/polymer) are heuristically "
        "guessed from reagent name keywords -- see formulation_reagents."
        "guessed_lipid_class and the script docstring. formulations.*_lipid_id "
        "columns are NULL for this dataset by design; query formulation_reagents."
    ))

    lipid_id_cache = {}

    def cached_lipid_id(name, guessed_class):
        key = (name, guessed_class)
        if key not in lipid_id_cache:
            lipid_id_cache[key] = get_or_create_lipid_id(cur, name, guessed_class, DATASET_ID)
        return lipid_id_cache[key]

    n_rows = 0
    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            formulation_id = f"MOORE_{row['commit_id']}"

            cur.execute("""
                INSERT OR IGNORE INTO formulations
                    (formulation_id, source_dataset, publication_id,
                     mixing_method, aqueous_buffer, notes,
                     commit_id, production_date, manufacturer, instrument,
                     np_class, np_type, organic_phase,
                     total_org_conc_mM, total_aq_conc_mM, payload, payload_conc_mM)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                formulation_id, DATASET_ID, publication_id,
                row.get("chip"), row.get("aq_phase"),
                f"Row {i} of production log. Instrument: {row.get('instr')}. "
                f"See formulation_reagents for reagent-level detail "
                f"(roles heuristically guessed, verify before trusting).",
                row.get("commit_id"), row.get("date"), row.get("mfr"), row.get("instr"),
                row.get("class"), row.get("np_type"), row.get("org_phase"),
                safe_float(row.get("totOrg_conc")), safe_float(row.get("totAq_conc")),
                row.get("payload"), safe_float(row.get("payloadConc_mM"))
            ))

            cur.execute("""
                INSERT INTO physicochemical_measurements
                    (formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv,
                     encapsulation_efficiency_pct, total_flow_rate, flow_rate_ratio,
                     chip_type, aqueous_phase, batch_or_replicate_label)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                formulation_id, DATASET_ID,
                safe_float(row.get("hdiam_nm")), safe_float(row.get("pdi")),
                safe_float(row.get("zetaPot_mV")), safe_float(row.get("percEE")),
                safe_float(row.get("tfr")), safe_float(row.get("frr")),
                row.get("chip"), row.get("aq_phase"), row.get("commit_id")
            ))

            for slot in range(1, ORG_REAGENT_SLOTS + 1):
                reagent = row.get(f"orgReag{slot}_reag")
                conc = safe_float(row.get(f"orgReag{slot}_conc"))
                if not reagent or reagent.strip().upper() == "NA":
                    continue
                guessed_class = guess_lipid_class(reagent, row.get("class"), row.get("np_type"))
                lipid_id = cached_lipid_id(reagent, guessed_class) if guessed_class not in ("polymer", "cargo") else None
                cur.execute("""
                    INSERT INTO formulation_reagents
                        (formulation_id, source_dataset, phase, slot, reagent_name,
                         lipid_id, guessed_lipid_class, concentration_mM)
                    VALUES (?, ?, 'organic', ?, ?, ?, ?, ?)
                """, (formulation_id, DATASET_ID, slot, reagent, lipid_id, guessed_class, conc))

            for slot in range(1, AQ_REAGENT_SLOTS + 1):
                reagent = row.get(f"aqReag{slot}_reag")
                conc = safe_float(row.get(f"aqReag{slot}_conc"))
                if not reagent or reagent.strip().upper() == "NA":
                    continue
                guessed_class = guess_lipid_class(reagent, row.get("class"), row.get("np_type"))
                lipid_id = cached_lipid_id(reagent, guessed_class) if guessed_class not in ("polymer", "cargo") else None
                cur.execute("""
                    INSERT INTO formulation_reagents
                        (formulation_id, source_dataset, phase, slot, reagent_name,
                         lipid_id, guessed_lipid_class, concentration_mM)
                    VALUES (?, ?, 'aqueous', ?, ?, ?, ?, ?)
                """, (formulation_id, DATASET_ID, slot, reagent, lipid_id, guessed_class, conc))

            n_rows += 1
            if n_rows % 50 == 0:
                con.commit()
                print(f"...committed after {n_rows} rows")

    con.commit()
    print(f"Done. Inserted {n_rows} formulations.")
    con.close()


if __name__ == "__main__":
    main()