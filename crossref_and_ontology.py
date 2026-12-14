#!/usr/bin/env python3
"""
crossref_and_ontology.py

Two independent passes over the LNP database, both feeding the Phase 2
crossref/benchmark deliverable:

  1. SwissLipids crossref: for helper/PEG/sterol lipids, find matches
     against the SwissLipids reference set (already loaded into `lipids`
     as source_dataset='swisslipids') by InChIKey, and populate a
     dedicated crossref table + a `common_name` backfill where SwissLipids
     has one and your record doesn't.

  2. Ontology cleaning: map the messy free-text `delivery_target`,
     `model_type`, and `mixing_method` fields onto small controlled
     vocabularies using rule-based keyword matching. Anything that
     doesn't match a rule is left as NULL in the new *_clean column and
     flagged for manual review, rather than guessed at.

Usage:
    python crossref_and_ontology.py /scratch/em3g20/lnp_data/lnp.db
    python crossref_and_ontology.py /scratch/em3g20/lnp_data/lnp.db --dry-run
"""

import argparse
import csv
import re
import sqlite3
import sys
from pathlib import Path


# ---------------------------------------------------------------------
# Part 1: SwissLipids crossref for helper / PEG / sterol lipids
# ---------------------------------------------------------------------

def ensure_swisslipids_table(conn: sqlite3.Connection):
    conn.execute("""
        CREATE TABLE IF NOT EXISTS swisslipids_crossref (
            lipid_id            INTEGER REFERENCES lipids(lipid_id),
            swisslipids_id       INTEGER REFERENCES lipids(lipid_id),
            inchi_key_match         TEXT,
            match_type                TEXT,   -- 'full_inchikey' or 'skeleton_inchikey'
            swisslipids_common_name     TEXT,
            PRIMARY KEY (lipid_id, swisslipids_id)
        )
    """)
    conn.commit()


def run_swisslipids_crossref(conn: sqlite3.Connection, dry_run: bool):
    print("\n=== SwissLipids crossref (helper / PEG / sterol) ===")

    # Full InChIKey matches
    full_matches = conn.execute("""
        SELECT l.lipid_id, l.lipid_class, l.common_name, l.source_dataset,
               s.lipid_id AS swiss_id, s.common_name AS swiss_name
        FROM lipids l
        JOIN lipids s ON l.inchi_key = s.inchi_key
        WHERE l.source_dataset != 'swisslipids'
          AND s.source_dataset = 'swisslipids'
          AND l.lipid_class IN ('helper', 'peg', 'sterol')
          AND l.inchi_key IS NOT NULL AND l.inchi_key != ''
    """).fetchall()

    # Skeleton (14-char) InChIKey matches, excluding ones already caught above
    full_ids = {r[0] for r in full_matches}
    skeleton_matches = conn.execute("""
        SELECT l.lipid_id, l.lipid_class, l.common_name, l.source_dataset,
               s.lipid_id AS swiss_id, s.common_name AS swiss_name
        FROM lipids l
        JOIN lipids s ON SUBSTR(l.inchi_key, 1, 14) = SUBSTR(s.inchi_key, 1, 14)
        WHERE l.source_dataset != 'swisslipids'
          AND s.source_dataset = 'swisslipids'
          AND l.lipid_class IN ('helper', 'peg', 'sterol')
          AND l.inchi_key IS NOT NULL AND l.inchi_key != ''
    """).fetchall()
    skeleton_matches = [r for r in skeleton_matches if r[0] not in full_ids]

    print(f"Full InChIKey matches: {len(full_matches)}")
    print(f"Skeleton-only matches: {len(skeleton_matches)}")

    by_class = {}
    for r in full_matches + skeleton_matches:
        by_class.setdefault(r[1], 0)
        by_class[r[1]] += 1
    for cls, n in by_class.items():
        print(f"  {cls}: {n} matched")

    if dry_run:
        print("[dry-run] Not writing to swisslipids_crossref or backfilling common_name.")
        return

    for lipid_id, lipid_class, common_name, source_dataset, swiss_id, swiss_name in full_matches:
        inchikey = conn.execute("SELECT inchi_key FROM lipids WHERE lipid_id = ?", (lipid_id,)).fetchone()[0]
        conn.execute("""
            INSERT OR IGNORE INTO swisslipids_crossref
                (lipid_id, swisslipids_id, inchi_key_match, match_type, swisslipids_common_name)
            VALUES (?, ?, ?, 'full_inchikey', ?)
        """, (lipid_id, swiss_id, inchikey, swiss_name))
        # backfill common_name where missing
        if not common_name and swiss_name:
            conn.execute("UPDATE lipids SET common_name = ? WHERE lipid_id = ?", (swiss_name, lipid_id))

    for lipid_id, lipid_class, common_name, source_dataset, swiss_id, swiss_name in skeleton_matches:
        inchikey = conn.execute("SELECT inchi_key FROM lipids WHERE lipid_id = ?", (lipid_id,)).fetchone()[0]
        conn.execute("""
            INSERT OR IGNORE INTO swisslipids_crossref
                (lipid_id, swisslipids_id, inchi_key_match, match_type, swisslipids_common_name)
            VALUES (?, ?, ?, 'skeleton_inchikey', ?)
        """, (lipid_id, swiss_id, inchikey, swiss_name))

    conn.commit()
    n = conn.execute("SELECT COUNT(*) FROM swisslipids_crossref").fetchone()[0]
    print(f"swisslipids_crossref now has {n} rows.")


# ---------------------------------------------------------------------
# Part 2: ontology cleaning
# ---------------------------------------------------------------------

# Each vocabulary is (regex_pattern_lowercased, canonical_label), checked in order.
# First match wins. Anything unmatched stays NULL and gets logged for review.

DELIVERY_TARGET_RULES = [
    (r"liver|hepatocyte|hepatic", "liver"),                    # dropped \b -- now catches liver_LSEC, liver_dendritic, etc.
    (r"\bspleen\b", "spleen"),
    (r"lung|pulmonary", "lung"),                                # dropped \b -- now catches lungs, lung_endothelium
    (r"\bmuscle\b", "muscle"),
    (r"kidney|renal", "kidney"),                                # dropped \b -- now catches kidneys
    (r"\bheart\b|cardiac", "heart"),
    (r"\bbone.marrow\b", "bone_marrow"),
    (r"\bmacrophage\b|\bdendritic.cell\b|\bbmdm\b|\bbdmc\b", "immune_cell"),
    (r"\bear\b", "ear"),
    (r"\btumor\b", "tumor"),                                    # new
    (r"cortical neuron", "cns_neurons"),                        # new
    (r"retinal pigment epithelium|\bretina\b", "eye_retina"),   # new
    (r"\bcornea\b", "eye_cornea"),                              # new
    (r"\bblood\b", "blood"),                                    # new
    (r"small.intestine|\bstomach\b", "gi_tract"),               # new
    (r"\blimb.bud\b|chondrogenic", "limb_bud"),
    (r"multi.?organ|whole.body|multiple.organ|distributed across|whole organism", "multiorgan"),  # added "whole organism"
    (r"^in.?vivo$", "in_vivo_unspecified"),                     # new -- no generic in_vivo bucket existed before
    (r"in.?vitro|generic.cell|deep.seq", "in_vitro"),
    (r"injection.site|local", "injection_site"),
    (r"t1/2|half.?life|serum cholesterol|relative serum", "pk_readout_not_a_target"),
    (r"route.{0,20}superior|i\.m\.|i\.d\.|s\.c\.", "route_comparison_not_a_target"),
    (r"moderate targeting|limited targeting|mixed targeting|less specific|standard reference", "qualitative_unspecified"),
    (r"excluded.*\b(dls|quality|qc)\b|\bqc\b", "excluded_qc_note_not_a_target"),  # widened -- old version required the keyword within 20 chars of "excluded"
]

MODEL_TYPE_RULES = [
    (r"\bhela\b", "HeLa"),
    (r"\ba549\b", "A549"),
    (r"\bhek293", "HEK293T"),
    (r"\bigrov1\b", "IGROV1"),
    (r"\braw264|\braw 264", "RAW264.7"),
    (r"\bhbec", "HBEC_ALI"),
    (r"\bbmdm\b|\bbdmc\b", "BMDM"),
    (r"bone.marrow.derived.dendritic|bone-marrow-derived dendritic", "BMDC"),   # new -- distinct from BMDM (macrophage), not merged with it
    (r"\bumscc-104\b", "in_vitro - cell line (UMSCC-104, human HNSCC)"),        # new
    (r"\bh1299\b", "in_vitro - cell line (H1299, human NSCLC)"),                # new
    (r"nih/3t3|rd12 reporter", "in_vitro - cell line (NIH/3T3)"),               # new
    (r"n/a.*characterization", "not_applicable_characterization_only"),        # new -- 25 rows, physicochem data not a bio assay
    (r"\bbeagle\b|\bdog\b", "in_vivo - dog"),                                   # new
    (r"galleria", "in_vivo - invertebrate (Galleria mellonella)"),              # new -- must come before the bacteria rule below
    (r"e\. ?coli|bw25113|clinical isolate|shigella|citrobacter|klebsiella|salmonella|bacillus|staphylococcus", "in_vitro - bacteria"),  # new
    (r"\bct26\b", "TODO_RESOLVE"),   # <-- see note below, don't leave this as-is
    (r"c57bl.?6|balb.?c|cd-1|cd1\b|\bmice\b|\bmouse\b|ai9|ai14|rosa26|tdtomato|apoe|ldlr", "mouse"),
    (r"cynomolgus|monkey", "non_human_primate"),
    (r"cotton.rat|sigmodon", "cotton_rat"),
    (r"chicken", "chicken"),
    (r"in.?vitro", "in_vitro"),
    (r"in.?vivo", "in_vivo"),
]

MIXING_METHOD_RULES = [
    (r"hand.?mix|^hand$|pipett|manual mixing|bulk mixing", "hand_mixing"),
    (r"microfluid|benchtop cartridge|ignite|precision nanosystems", "microfluidic"),   
    (r"t.junction|continuous.{0,10}t.mixer", "t_junction"),
    (r"ethanol.inject|ethanol.dilut|ethanol.drop", "ethanol_injection"),
    (r"nanoprecipitat|direct dissolution", "nanoprecipitation"),
    (r"staggered.herringbone", "staggered_herringbone"),
    (r"coaxial.turbulent", "coaxial_turbulent_jet"),
    (r"snalp", "snalp_one_step"),
    (r"detergent.dialysis", "detergent_dialysis"),
    (r"film.hydrat", "film_hydration"),
    (r"robotic", "robotic_liquid_handling"),
    (r"3cr.ugi", "ugi_reaction"),
    (r"high.throughput", "high_throughput_screening"),
    (r"preformed vesicle", "preformed_vesicle"),
    (r"two.step ws method", "two_step_ws"),
    (r"rapid precipitation|^rapid mixing$", "rapid_precipitation"),
    (r"step.?wise dilution", "stepwise_dilution"),
]


def clean_field(value: str, rules: list):
    if not value:
        return None
    v = value.lower().strip()
    for pattern, canonical in rules:
        if re.search(pattern, v):
            return canonical
    return None  # unmatched -> needs manual review


def ensure_clean_columns(conn: sqlite3.Connection):
    conn.execute("ALTER TABLE experiments ADD COLUMN delivery_target_clean TEXT")
    conn.execute("ALTER TABLE experiments ADD COLUMN model_type_clean TEXT")
    conn.execute("ALTER TABLE formulations ADD COLUMN mixing_method_clean TEXT")


def column_exists(conn, table, col):
    cur = conn.execute(f"PRAGMA table_info({table})")
    return col in {row[1] for row in cur.fetchall()}


def run_ontology_cleaning(conn: sqlite3.Connection, dry_run: bool, review_dir: Path):
    print("\n=== Ontology cleaning ===")

    if not dry_run:
        if not column_exists(conn, "experiments", "delivery_target_clean"):
            conn.execute("ALTER TABLE experiments ADD COLUMN delivery_target_clean TEXT")
        if not column_exists(conn, "experiments", "model_type_clean"):
            conn.execute("ALTER TABLE experiments ADD COLUMN model_type_clean TEXT")
        if not column_exists(conn, "formulations", "mixing_method_clean"):
            conn.execute("ALTER TABLE formulations ADD COLUMN mixing_method_clean TEXT")
        conn.commit()

    review_dir.mkdir(parents=True, exist_ok=True)

    # --- delivery_target ---
    rows = conn.execute("SELECT experiment_id, delivery_target FROM experiments").fetchall()
    unmatched = {}
    n_matched = 0
    for exp_id, raw in rows:
        clean = clean_field(raw, DELIVERY_TARGET_RULES)
        if clean:
            n_matched += 1
            if not dry_run:
                conn.execute("UPDATE experiments SET delivery_target_clean = ? WHERE experiment_id = ?", (clean, exp_id))
        elif raw:
            unmatched[raw] = unmatched.get(raw, 0) + 1
    print(f"delivery_target: {n_matched}/{len(rows)} auto-matched; {len(unmatched)} distinct unmatched values")
    write_review_csv(review_dir / "delivery_target_unmatched.csv", unmatched)

    # --- model_type ---
    rows = conn.execute("SELECT experiment_id, model_type FROM experiments").fetchall()
    unmatched = {}
    n_matched = 0
    for exp_id, raw in rows:
        clean = clean_field(raw, MODEL_TYPE_RULES)
        if clean:
            n_matched += 1
            if not dry_run:
                conn.execute("UPDATE experiments SET model_type_clean = ? WHERE experiment_id = ?", (clean, exp_id))
        elif raw:
            unmatched[raw] = unmatched.get(raw, 0) + 1
    print(f"model_type: {n_matched}/{len(rows)} auto-matched; {len(unmatched)} distinct unmatched values")
    write_review_csv(review_dir / "model_type_unmatched.csv", unmatched)

    # --- mixing_method ---
    rows = conn.execute("SELECT formulation_id, mixing_method FROM formulations").fetchall()
    unmatched = {}
    n_matched = 0
    for form_id, raw in rows:
        clean = clean_field(raw, MIXING_METHOD_RULES)
        if clean:
            n_matched += 1
            if not dry_run:
                conn.execute("UPDATE formulations SET mixing_method_clean = ? WHERE formulation_id = ?", (clean, form_id))
        elif raw:
            unmatched[raw] = unmatched.get(raw, 0) + 1
    print(f"mixing_method: {n_matched}/{len(rows)} auto-matched; {len(unmatched)} distinct unmatched values")
    write_review_csv(review_dir / "mixing_method_unmatched.csv", unmatched)

    if not dry_run:
        conn.commit()

    print(f"\nUnmatched-value CSVs written to {review_dir.resolve()} for manual review.")
    print("Add rules to DELIVERY_TARGET_RULES / MODEL_TYPE_RULES / MIXING_METHOD_RULES")
    print("in this script for any high-count unmatched values, then re-run.")


def write_review_csv(path: Path, unmatched: dict):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["raw_value", "count"])
        for val, count in sorted(unmatched.items(), key=lambda x: -x[1]):
            writer.writerow([val, count])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("db_path", type=str)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--review-dir", type=str, default="ontology_review")
    parser.add_argument("--skip-swisslipids", action="store_true")
    parser.add_argument("--skip-ontology", action="store_true")
    args = parser.parse_args()

    db_path = Path(args.db_path)
    if not db_path.exists():
        sys.exit(f"Database not found at {db_path}")

    conn = sqlite3.connect(str(db_path))

    if not args.dry_run:
        ensure_swisslipids_table(conn)

    if not args.skip_swisslipids:
        run_swisslipids_crossref(conn, dry_run=args.dry_run)

    if not args.skip_ontology:
        run_ontology_cleaning(conn, dry_run=args.dry_run, review_dir=Path(args.review_dir))

    conn.close()
    print("\nDone.")


if __name__ == "__main__":
    main()