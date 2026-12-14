#!/usr/bin/env python3
"""
export_figure_data.py

Bucketing + export pass for the paper figures. The raw schema has three
free-text fields that don't map cleanly onto the categories requested
(lipid class, cargo type / RNP, animal model, delivery target), so this
script:

  1. Applies explicit, printed classification rules to bucket messy
     free-text fields into figure-ready categories.
  2. Prints every raw value it had to guess about, or couldn't classify
     confidently, so a domain expert (you) can correct it before any
     figure gets built from it.
  3. Writes small, aggregated CSVs -- never a raw 600K-row dump -- into
     OUT_DIR, then zips OUT_DIR into a single file so only one upload is
     needed.

Nothing here is destructive -- read-only SELECTs against lnp.db.

Usage:
    python export_figure_data.py /scratch/em3g20/lnp_data/lnp.db /home/em3g20/lnp/figure_data
"""

import argparse
import csv
import os
import re
import shutil
import sqlite3
import sys
from collections import Counter, defaultdict

CLEAN_LIPID_CLASSES = {"ionizable", "helper", "peg", "sterol", "cationic", "anionic", "zwitterionic", "other"}


# ---------------------------------------------------------------------
# cargo_type -> cargo_class
# ---------------------------------------------------------------------
def classify_cargo(raw, target_gene=None):
    if raw is None or raw.strip() == "":
        return "unlabeled"
    s = raw.lower()

    if "rnp" in s:
        return "RNP"
    if "cre recombinase" in s and "mrna" not in s:
        # "mRNA (Cre recombinase)" (sort_paper, 7 rows) is mRNA cargo that
        # ENCODES Cre recombinase -- a different delivery format than the
        # labeled protein rows ("Cre recombinase protein", "Cre recombinase
        # (Cy5-DMG-PEG-labeled)"). Excluding raw values that literally say
        # "mRNA" keeps those 7 rows out of the protein bucket; they fall
        # through to the "mrna" in s check below instead.
        return "Protein (non-RNP)"  # site-specific recombinase protein, no guide RNA -- not an RNP
    if "sirna" in s:
        return "siRNA"
    if re.search(r"\baso\b", s):
        return "ASO"
    if "barcode" in s:
        return "Barcode/tracer"
    if raw == "pAD123::INR7":
        # crispr_cas13a_lnp combinatorial formulation screen -- same
        # construct as the already-labeled "pAD123::INR7 plasmid (AmpR,
        # EGFP reporter)" from the same source_dataset (confirmed by
        # domain review: pAD123::INR7 is an engineered plasmid vector
        # used in LNP-mediated CRISPR-Cas13a delivery against bacteria).
        # These 515 rows just carry the terser raw screen label.
        return "pDNA/plasmid"
    if "plasmid" in s or raw in ("pDNA", "DNA", "DNA_barcode"):
        return "pDNA/plasmid"
    if raw in ("GFP", "base_editor"):
        # LNPDB stores delivery FORMAT in target_gene for these two values
        # instead of an actual gene symbol -- confirmed 100% consistent
        # across all 112 GFP rows (target_gene='pDNA') and all 141
        # base_editor rows (target_gene='mRNA') as of the 2026-09 audit.
        # Use it when present; fall back to AMBIGUOUS if some other
        # source reuses these labels with a real gene name in
        # target_gene, since then format can't be read off this field.
        tg = str(target_gene).strip().lower() if target_gene is not None else ""
        if tg == "mrna":
            return "mRNA"
        if tg == "pdna":
            return "pDNA/plasmid"
        return "AMBIGUOUS"
    if "mrna" in s or raw in (
        "FLuc", "RLuc", "hEPO", "FVII", "EGFP mRNA",
        "EGFP mRNA (Moderna benchmark/control)", "EGFP mRNA (Control benchmark/control)", "Fluc mRNA",
    ):
        return "mRNA"
    if "protein" in s:  # after the rnp/cre checks above, this is a bare protein payload
        return "Protein (non-RNP)"
    return "AMBIGUOUS"


# ---------------------------------------------------------------------
# model_type -> model_category
# ---------------------------------------------------------------------
_INVITRO_GENERIC = {"in_vitro", "in vitro", "in vitro cell culture", ""}
_BACTERIA_HINTS = ("e. coli", "clinical isolate", "bacteri")
_MOUSE_HINTS = ("mouse", "mice", "balb/c", "c57bl", "cd-1", "ai9")


def classify_model(raw):
    if raw is None:
        return "unlabeled"
    s = raw.strip()
    sl = s.lower()
    if sl in _INVITRO_GENERIC:
        return "in vitro (unspecified line)"
    if any(h in sl for h in _BACTERIA_HINTS):
        return "in vitro - bacteria"
    if "xenograft" in sl:
        return "in vivo - mouse (xenograft)"
    if any(h in sl for h in _MOUSE_HINTS):
        return "in vivo - mouse"
    if sl == "in_vivo":
        return "in vivo (unspecified species)"
    if "n/a" in sl and "characterization" in sl:
        return "N/A - physicochemical characterization only"
    if any(h in sl for h in ("hela", "a549", "hek293", "raw264", "igrov", "bdmc", "hbec", "ct26", "umscc", "bmdm")):
        return "in vitro - cell line"
    return "AMBIGUOUS"


# ---------------------------------------------------------------------
# delivery_target -> target_category
# The clean categorical tags already cover most rows; anything else in
# this field is a full descriptive sentence some import script stuffed
# in rather than a controlled tag -- bucket those as 'other (free text)'
# rather than trying to parse every unique sentence.
# ---------------------------------------------------------------------
_CLEAN_TARGETS = {
    "in_vitro", "generic_cell", "lung_epithelium", "liver", "macrophage", "muscle",
    "spleen", "multiorgan", "lung", "bone_marrow", "heart", "kidney", "dendritic_cell",
    "whole_body", "ear", "tumor",
}


def classify_target(raw):
    if raw is None or raw.strip() == "":
        return "unlabeled"
    if raw in _CLEAN_TARGETS:
        return raw
    return "other (free-text description)"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("out_dir")
    args = p.parse_args()

    out_dir = args.out_dir
    os.makedirs(out_dir, exist_ok=True)

    conn = sqlite3.connect(args.db_path)

    def q(sql):
        return conn.execute(sql).fetchall()

    def write_csv(fname, header, rows):
        path = os.path.join(out_dir, fname)
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(header)
            w.writerows(rows)
        print(f"  wrote {fname} ({len(rows)} rows)")

    # -------------------------------------------------------------
    print("=" * 70)
    print("1. LIPIDS")
    print("=" * 70)

    curated = q(
        "SELECT lipid_class, COUNT(*) FROM lipids WHERE lipid_class IN "
        + str(tuple(CLEAN_LIPID_CLASSES))
        + " GROUP BY lipid_class ORDER BY COUNT(*) DESC"
    )
    write_csv("lipid_class_curated.csv", ["lipid_class", "count"], curated)
    n_curated = sum(c for _, c in curated)
    n_swisslipids = q("SELECT COUNT(*) FROM lipids WHERE source_dataset = 'swisslipids'")[0][0]
    print(f"  curated (non-SwissLipids-ontology) lipids: {n_curated}")
    print(f"  SwissLipids reference-library lipids: {n_swisslipids}")

    by_source = q("SELECT source_dataset, COUNT(*) FROM lipids GROUP BY source_dataset ORDER BY COUNT(*) DESC")
    write_csv("lipid_source_dataset.csv", ["source_dataset", "count"], by_source)

    curated_props = q(
        "SELECT lipid_id, source_dataset, lipid_class, molecular_weight, logp, tpsa FROM lipids "
        "WHERE lipid_class IN " + str(tuple(CLEAN_LIPID_CLASSES))
    )
    write_csv(
        "lipid_properties_curated.csv",
        ["lipid_id", "source_dataset", "lipid_class", "molecular_weight", "logp", "tpsa"],
        curated_props,
    )

    swiss_stats = q(
        "SELECT COUNT(*), AVG(molecular_weight), MIN(molecular_weight), MAX(molecular_weight), "
        "AVG(logp), MIN(logp), MAX(logp), AVG(tpsa), MIN(tpsa), MAX(tpsa) "
        "FROM lipids WHERE source_dataset = 'swisslipids'"
    )
    write_csv(
        "swisslipids_property_summary.csv",
        ["n", "mw_mean", "mw_min", "mw_max", "logp_mean", "logp_min", "logp_max", "tpsa_mean", "tpsa_min", "tpsa_max"],
        swiss_stats,
    )

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("2. 3D STRUCTURE COVERAGE")
    print("=" * 70)

    dup = q(
        "SELECT COUNT(*) FROM (SELECT lipid_id FROM lipid_structure_files WHERE file_type='mol' "
        "GROUP BY lipid_id HAVING COUNT(*) > 1)"
    )[0][0]
    print(f"  lipid_ids with >1 registered 'mol' row (duplicate registration): {dup}")
    if dup:
        examples = q(
            "SELECT lipid_id, COUNT(*) c FROM lipid_structure_files WHERE file_type='mol' "
            "GROUP BY lipid_id HAVING c > 1 ORDER BY c DESC LIMIT 5"
        )
        print(f"  worst examples (lipid_id, count): {examples}")

    cov_by_class = q(
        "SELECT l.lipid_class, COUNT(*) AS total, "
        "SUM(CASE WHEN sf.lipid_id IS NOT NULL THEN 1 ELSE 0 END) AS with_structure "
        "FROM lipids l LEFT JOIN ("
        "  SELECT DISTINCT lipid_id FROM lipid_structure_files WHERE file_type='mol'"
        ") sf ON sf.lipid_id = l.lipid_id "
        "WHERE l.lipid_class IN " + str(tuple(CLEAN_LIPID_CLASSES)) + " "
        "GROUP BY l.lipid_class ORDER BY total DESC"
    )
    write_csv("structure_coverage_by_class.csv", ["lipid_class", "total_lipids", "with_3d_structure"], cov_by_class)

    cov_by_source = q(
        "SELECT l.source_dataset, COUNT(*) AS total, "
        "SUM(CASE WHEN sf.lipid_id IS NOT NULL THEN 1 ELSE 0 END) AS with_structure "
        "FROM lipids l LEFT JOIN ("
        "  SELECT DISTINCT lipid_id FROM lipid_structure_files WHERE file_type='mol'"
        ") sf ON sf.lipid_id = l.lipid_id "
        "GROUP BY l.source_dataset ORDER BY total DESC"
    )
    write_csv("structure_coverage_by_source.csv", ["source_dataset", "total_lipids", "with_3d_structure"], cov_by_source)

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("3. FORMULATIONS")
    print("=" * 70)
    form_by_source = q("SELECT source_dataset, COUNT(*) FROM formulations GROUP BY source_dataset ORDER BY COUNT(*) DESC")
    write_csv("formulations_by_source.csv", ["source_dataset", "count"], form_by_source)

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("4. PHYSICOCHEMICAL MEASUREMENTS")
    print("=" * 70)
    phys = q(
        "SELECT formulation_id, source_dataset, size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct "
        "FROM physicochemical_measurements"
    )
    write_csv(
        "physicochem_measurements.csv",
        ["formulation_id", "source_dataset", "size_nm", "pdi", "zeta_potential_mv", "encapsulation_efficiency_pct"],
        phys,
    )

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("5. EXPERIMENTS: cargo_type -> cargo_class")
    print("=" * 70)
    # Grouped by (cargo_type, target_gene) rather than cargo_type alone --
    # classify_cargo needs target_gene to resolve GFP/base_editor (see its
    # docstring comment). Grouping on the pair keeps this a single
    # aggregated query instead of a per-row scan, and still classifies
    # correctly if some raw value ever appears with more than one
    # target_gene value.
    cargo_rows = q(
        "SELECT cargo_type, target_gene, COUNT(*) FROM experiments "
        "GROUP BY cargo_type, target_gene ORDER BY COUNT(*) DESC"
    )
    cargo_class_counts = Counter()
    ambiguous_raw = Counter()
    for raw, target_gene, cnt in cargo_rows:
        bucket = classify_cargo(raw, target_gene)
        cargo_class_counts[bucket] += cnt
        if bucket == "AMBIGUOUS":
            ambiguous_raw[raw] += cnt
    print("bucketed totals:")
    for bucket, cnt in cargo_class_counts.most_common():
        print(f"  {bucket:20s} {cnt}")
    print()
    print("NEEDS YOUR REVIEW -- raw values I could not confidently bucket (bucketed as AMBIGUOUS for now):")
    for raw, cnt in sorted(ambiguous_raw.items(), key=lambda x: -x[1]):
        print(f"  {cnt:5d}  {raw!r}")
    write_csv(
        "experiments_cargo_class.csv", ["cargo_class", "count"],
        sorted(cargo_class_counts.items(), key=lambda x: -x[1]),
    )
    write_csv(
        "experiments_cargo_class_ambiguous_detail.csv", ["raw_cargo_type", "count"],
        sorted(ambiguous_raw.items(), key=lambda x: -x[1]),
    )

    rnp_detail = Counter()
    for raw, target_gene, cnt in cargo_rows:
        if classify_cargo(raw, target_gene) == "RNP":
            rnp_detail[raw] += cnt
    write_csv("rnp_detail.csv", ["raw_cargo_type", "count"], sorted(rnp_detail.items(), key=lambda x: -x[1]))
    print(f"\nTotal RNP-cargo experiment rows (all 'RNP'-bucketed variants summed): {sum(rnp_detail.values())}")

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("6. EXPERIMENTS: model_type -> model_category")
    print("=" * 70)
    model_rows = q("SELECT model_type, COUNT(*) FROM experiments GROUP BY model_type ORDER BY COUNT(*) DESC")
    model_cat_counts = Counter()
    model_ambiguous = []
    for raw, cnt in model_rows:
        bucket = classify_model(raw)
        model_cat_counts[bucket] += cnt
        if bucket == "AMBIGUOUS":
            model_ambiguous.append((raw, cnt))
    print("bucketed totals:")
    for bucket, cnt in model_cat_counts.most_common():
        print(f"  {bucket:40s} {cnt}")
    print()
    print("NEEDS YOUR REVIEW -- raw model_type values I could not confidently bucket:")
    for raw, cnt in sorted(model_ambiguous, key=lambda x: -x[1]):
        print(f"  {cnt:5d}  {raw!r}")
    write_csv(
        "experiments_model_category.csv", ["model_category", "count"],
        sorted(model_cat_counts.items(), key=lambda x: -x[1]),
    )
    write_csv("experiments_model_category_ambiguous_detail.csv", ["raw_model_type", "count"], model_ambiguous)

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("7. EXPERIMENTS: delivery_target -> target_category")
    print("=" * 70)
    target_rows = q("SELECT delivery_target, COUNT(*) FROM experiments GROUP BY delivery_target ORDER BY COUNT(*) DESC")
    target_cat_counts = Counter()
    for raw, cnt in target_rows:
        target_cat_counts[classify_target(raw)] += cnt
    print("bucketed totals:")
    for bucket, cnt in target_cat_counts.most_common():
        print(f"  {bucket:35s} {cnt}")
    write_csv(
        "experiments_delivery_target_category.csv", ["target_category", "count"],
        sorted(target_cat_counts.items(), key=lambda x: -x[1]),
    )

    # -------------------------------------------------------------
    print()
    print("=" * 70)
    print("8. REAGENTS: sgRNA + PCR primers")
    print("=" * 70)
    sgrna_targets = q(
        "SELECT target_gene, COUNT(*) FROM sgrna_sequences GROUP BY target_gene ORDER BY COUNT(*) DESC"
    )
    write_csv("sgrna_target_genes.csv", ["target_gene", "count"], sgrna_targets)

    primer_purpose = q("SELECT purpose, COUNT(*) FROM pcr_primers GROUP BY purpose ORDER BY COUNT(*) DESC")
    _CLEAN_PURPOSES = {"target_locus", "off_target", "inversion_detection", "housekeeping", "genotyping", "sequencing"}
    purpose_cat_counts = Counter()
    for raw, cnt in primer_purpose:
        purpose_cat_counts[raw if raw in _CLEAN_PURPOSES else "other (free-text description)"] += cnt
    print("pcr_primers by purpose category:")
    for bucket, cnt in purpose_cat_counts.most_common():
        print(f"  {bucket:40s} {cnt}")
    write_csv(
        "pcr_primers_purpose.csv", ["purpose_category", "count"],
        sorted(purpose_cat_counts.items(), key=lambda x: -x[1]),
    )

    conn.close()

    # -------------------------------------------------------------
    zip_path = shutil.make_archive(out_dir.rstrip("/"), "zip", out_dir)
    print()
    print("=" * 70)
    print(f"Done. Zipped export: {zip_path}")
    print("=" * 70)


if __name__ == "__main__":
    main()