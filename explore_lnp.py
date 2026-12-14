#!/usr/bin/env python3
"""
explore_lnp.py

Exploratory analysis of the unified LNP database:
  1. General distributions: lipid classes, formulation counts per dataset,
     cargo types, delivery targets, model systems.
  2. RNP-focused deep dive: how much RNP (ribonucleoprotein / Cas9 RNP)
     data exists, which formulations/lipids are associated with it, and
     how its physicochemical profile compares to the REST of the DB
     (explicitly excluding RNP-linked formulations from the comparison
     group, not just comparing against the whole population).

ENHANCEMENTS OVER THE ORIGINAL VERSION:
  - lipid_class: the raw column is dominated by ~590K SwissLipids
    reference-library rows tagged with SLM:xxxxxx ontology codes, not the
    curated ionizable/helper/peg/sterol/cationic scheme. Grouping on it
    directly produces hundreds of near-empty bars. This version filters
    to the curated classes for the table/chart and reports the
    SwissLipids count as a single summary line instead.
  - delivery_target / model_type: uses the *_clean columns populated by
    crossref_and_ontology.py instead of re-deriving groupings from the
    raw free-text fields.
  - mixing_method: same, uses formulations.mixing_method_clean.
  - cargo_type: no *_clean column exists for this field yet, so this
    script buckets it in Python with the same classify_cargo() rules
    used in export_figure_data.py, so "RNP" means the same thing in
    both places rather than being redefined a third way.
  - RNP vs. rest comparison: the physicochemical comparison now
    explicitly excludes RNP-linked formulation_ids from the "rest" group
    (the original compared RNP-linked vs. the WHOLE table, which
    includes those same RNP rows, diluting any real difference). Sample
    sizes for both groups are printed explicitly, since
    physicochemical_measurements only covers ~2,392 of 36,331
    formulations overall -- the RNP-linked subset with a measurement can
    be small, and that's expected, not a bug.

Usage:
    python explore_lnp.py /scratch/em3g20/lnp_data/lnp.db --outdir /home/em3g20/lnp/rnp_figures

Requires: pandas, matplotlib (pip install pandas matplotlib --user)
"""

import argparse
import re
import sqlite3
from pathlib import Path

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

pd.set_option("display.max_rows", 60)
pd.set_option("display.width", 140)

CLEAN_LIPID_CLASSES = ["ionizable", "helper", "peg", "sterol", "cationic", "anionic", "zwitterionic", "other"]


def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


# ---------------------------------------------------------------------
# cargo_type -> cargo_class (same rules as export_figure_data.py, so RNP
# means the same thing in every figure across this project)
# ---------------------------------------------------------------------
def classify_cargo(raw, target_gene=None):
    if raw is None or str(raw).strip() == "":
        return "unlabeled"
    s = str(raw).lower()
    if "rnp" in s:
        return "RNP"
    if "cre recombinase" in s and "mrna" not in s:
        # "mRNA (Cre recombinase)" (sort_paper, 7 rows) is mRNA cargo that
        # ENCODES Cre recombinase -- a different delivery format than the
        # labeled protein rows ("Cre recombinase protein", "Cre recombinase
        # (Cy5-DMG-PEG-labeled)"). Excluding raw values that literally say
        # "mRNA" keeps those 7 rows out of the protein bucket; they fall
        # through to the "mrna" in s check below instead.
        return "Protein (non-RNP)"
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
    if "protein" in s:
        return "Protein (non-RNP)"
    return "AMBIGUOUS"


# ---------------------------------------------------------------------
# 1. General distributions
# ---------------------------------------------------------------------
def general_overview(conn, outdir):
    section("Lipid class distribution (curated classes only)")
    df = pd.read_sql_query(
        "SELECT lipid_class, COUNT(*) AS n FROM lipids "
        "WHERE lipid_class IN ({}) GROUP BY lipid_class ORDER BY n DESC".format(
            ",".join("?" for _ in CLEAN_LIPID_CLASSES)
        ),
        conn,
        params=CLEAN_LIPID_CLASSES,
    )
    print(df.to_string(index=False))
    n_swisslipids = pd.read_sql_query(
        "SELECT COUNT(*) AS n FROM lipids WHERE source_dataset = 'swisslipids'", conn
    )["n"].iloc[0]
    print(f"\n  (+ {n_swisslipids:,} SwissLipids reference-library entries, excluded from this "
          f"chart -- see lipid_source_dataset breakdown below for where all lipids came from)")

    section("Formulations per source dataset")
    df2 = pd.read_sql_query(
        "SELECT source_dataset, COUNT(*) AS n_formulations FROM formulations "
        "GROUP BY source_dataset ORDER BY n_formulations DESC", conn
    )
    print(df2.to_string(index=False))

    section("Cargo class distribution (experiments.cargo_type, bucketed)")
    # Grouped by (cargo_type, target_gene) rather than cargo_type alone --
    # classify_cargo needs target_gene to resolve GFP/base_editor (see its
    # docstring comment).
    df3_raw = pd.read_sql_query(
        "SELECT cargo_type, target_gene, COUNT(*) AS n FROM experiments "
        "GROUP BY cargo_type, target_gene ORDER BY n DESC", conn
    )
    df3_raw["cargo_class"] = df3_raw.apply(lambda r: classify_cargo(r["cargo_type"], r["target_gene"]), axis=1)
    df3 = df3_raw.groupby("cargo_class")["n"].sum().reset_index().sort_values("n", ascending=False)
    print(df3.to_string(index=False))
    ambiguous = df3_raw[df3_raw["cargo_class"] == "AMBIGUOUS"]
    if not ambiguous.empty:
        # collapse back to one line per raw cargo_type (a value can appear
        # more than once here if it shows up with >1 distinct target_gene)
        ambiguous_by_raw = ambiguous.groupby("cargo_type")["n"].sum().reset_index().sort_values("n", ascending=False)
        print("\n  AMBIGUOUS raw values folded into the AMBIGUOUS bucket above (needs domain review):")
        print(ambiguous_by_raw.to_string(index=False))

    section("Delivery target distribution (experiments.delivery_target_clean)")
    df4 = pd.read_sql_query(
        "SELECT COALESCE(delivery_target_clean, '(unclassified)') AS delivery_target_clean, COUNT(*) AS n "
        "FROM experiments GROUP BY delivery_target_clean ORDER BY n DESC", conn
    )
    print(df4.to_string(index=False))

    section("Model type distribution (experiments.model_type_clean)")
    df5 = pd.read_sql_query(
        "SELECT COALESCE(model_type_clean, '(unclassified)') AS model_type_clean, COUNT(*) AS n "
        "FROM experiments GROUP BY model_type_clean ORDER BY n DESC", conn
    )
    print(df5.to_string(index=False))

    # quick bar charts
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))

    ax = axes[0, 0]
    ax.bar(df["lipid_class"].fillna("(none)"), df["n"], color="#4C72B0")
    ax.set_title("Lipid class counts (curated classes only)")
    ax.set_yscale("log")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

    ax = axes[0, 1]
    ax.bar(df3["cargo_class"].astype(str), df3["n"], color="#55A868")
    ax.set_title("Cargo class counts (experiments, bucketed)")
    ax.set_yscale("log")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")

    ax = axes[1, 0]
    top_target = df4.head(15)
    ax.barh(top_target["delivery_target_clean"][::-1], top_target["n"][::-1], color="#C44E52")
    ax.set_title("Delivery target (clean, top 15)")

    ax = axes[1, 1]
    top_model = df5.head(15)
    ax.barh(top_model["model_type_clean"][::-1], top_model["n"][::-1], color="#8172B2")
    ax.set_title("Model system (clean, top 15)")

    fig.tight_layout()
    fig.savefig(outdir / "general_overview.png", dpi=150)
    plt.close(fig)
    print(f"\n  wrote {outdir / 'general_overview.png'}")


# ---------------------------------------------------------------------
# 2. RNP-focused analysis
# ---------------------------------------------------------------------
def find_rnp_labels(conn):
    df = pd.read_sql_query("SELECT DISTINCT cargo_type FROM experiments WHERE cargo_type IS NOT NULL", conn)
    return [v for v in df["cargo_type"] if classify_cargo(v) == "RNP"]


def rnp_deep_dive(conn, outdir):
    section("RNP: scanning cargo_type for RNP-like labels")
    rnp_labels = find_rnp_labels(conn)
    print(f"  {len(rnp_labels)} distinct cargo_type values classified as RNP: {rnp_labels}")

    if not rnp_labels:
        section("RNP: none found in experiments.cargo_type")
        print("  No rows in `experiments.cargo_type` classify as RNP.")
        return

    placeholders = ",".join("?" for _ in rnp_labels)

    section("RNP: experiment count and delivery targets")
    df_exp = pd.read_sql_query(
        f"""
        SELECT e.experiment_id, e.formulation_id, e.cargo_type, e.target_gene,
               e.model_type_clean, e.delivery_target_clean, e.route_of_administration,
               e.dose, e.dose_unit, e.value_name, e.value, e.source_dataset
        FROM experiments e
        WHERE e.cargo_type IN ({placeholders})
        """,
        conn,
        params=rnp_labels,
    )
    n_formulations = df_exp["formulation_id"].nunique()
    print(f"  {len(df_exp)} RNP experiment rows across {n_formulations} distinct formulations "
          f"(NULL formulation_id excluded from that count)")
    print(df_exp["delivery_target_clean"].fillna("(unclassified)").value_counts().to_string())

    section("RNP: source datasets contributing this data")
    print(df_exp["source_dataset"].value_counts(dropna=False).to_string())

    rnp_formulation_ids = df_exp["formulation_id"].dropna().unique().tolist()

    section("RNP: linked formulation composition (ionizable/helper/peg/sterol mol%)")
    if rnp_formulation_ids:
        fplaceholders = ",".join("?" for _ in rnp_formulation_ids)
        df_form = pd.read_sql_query(
            f"""
            SELECT f.formulation_id, f.ionizable_mol_pct, f.helper_mol_pct,
                   f.sterol_mol_pct, f.peg_mol_pct, f.mixing_method_clean,
                   l.common_name AS ionizable_lipid_name
            FROM formulations f
            LEFT JOIN lipids l ON f.ionizable_lipid_id = l.lipid_id
            WHERE f.formulation_id IN ({fplaceholders})
            """,
            conn,
            params=rnp_formulation_ids,
        )
        print("  numeric composition:")
        print(df_form[["ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct", "peg_mol_pct"]].describe().to_string())
        print("\n  mixing_method_clean counts:")
        print(df_form["mixing_method_clean"].fillna("(unclassified)").value_counts().to_string())
        print("\n  ionizable lipid names (top 10):")
        print(df_form["ionizable_lipid_name"].value_counts(dropna=False).head(10).to_string())
    else:
        df_form = pd.DataFrame()
        print("  No RNP experiments have a non-null formulation_id -- nothing to join to formulations.")

    section("RNP vs. non-RNP: physicochemical profile (size/PDI/zeta/EE%)")
    if rnp_formulation_ids:
        df_phys_rnp = pd.read_sql_query(
            f"""
            SELECT size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct
            FROM physicochemical_measurements
            WHERE formulation_id IN ({fplaceholders})
            """,
            conn,
            params=rnp_formulation_ids,
        )
        df_phys_rest = pd.read_sql_query(
            f"""
            SELECT size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct
            FROM physicochemical_measurements
            WHERE formulation_id IS NULL OR formulation_id NOT IN ({fplaceholders})
            """,
            conn,
            params=rnp_formulation_ids,
        )
    else:
        df_phys_rnp = pd.DataFrame(columns=["size_nm", "pdi", "zeta_potential_mv", "encapsulation_efficiency_pct"])
        df_phys_rest = pd.read_sql_query(
            "SELECT size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct FROM physicochemical_measurements",
            conn,
        )
    print(f"  RNP-linked formulations with a physicochemical measurement: n={len(df_phys_rnp)}")
    print(df_phys_rnp.describe().to_string())
    print(f"\n  Non-RNP formulations with a physicochemical measurement: n={len(df_phys_rest)}")
    print(df_phys_rest.describe().to_string())
    if len(df_phys_rnp) < 10:
        print("\n  NOTE: small n for the RNP-linked group -- physicochemical_measurements only covers "
              "~2,392 of 36,331 formulations total, so this overlap can legitimately be small. Treat "
              "any RNP-vs-rest difference here as suggestive, not conclusive, until n grows.")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].hist(df_phys_rest["size_nm"].dropna(), bins=40, alpha=0.5, label=f"Non-RNP (n={len(df_phys_rest)})", color="#999999")
    axes[0].hist(df_phys_rnp["size_nm"].dropna(), bins=40, alpha=0.7, label=f"RNP-linked (n={len(df_phys_rnp)})", color="#C44E52")
    axes[0].set_xlabel("Particle size (nm)")
    axes[0].set_ylabel("Count")
    axes[0].legend()
    axes[0].set_title("Size: RNP-linked vs. non-RNP formulations")

    target_counts = df_exp["delivery_target_clean"].fillna("(unclassified)").value_counts()
    axes[1].bar(target_counts.index, target_counts.values, color="#4C72B0")
    axes[1].set_title("RNP experiments by delivery target (clean)")
    plt.setp(axes[1].get_xticklabels(), rotation=30, ha="right")

    fig.tight_layout()
    fig.savefig(outdir / "rnp_deep_dive.png", dpi=150)
    plt.close(fig)
    print(f"\n  wrote {outdir / 'rnp_deep_dive.png'}")


def main():
    parser = argparse.ArgumentParser(description="Explore lnp.db distributions, with an RNP focus.")
    parser.add_argument("db_path", type=str)
    parser.add_argument("--outdir", type=str, default="lnp_exploration_output")
    args = parser.parse_args()

    db_path = Path(args.db_path)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(str(db_path))

    general_overview(conn, outdir)
    rnp_deep_dive(conn, outdir)

    conn.close()
    print(f"\nDone. Figures in {outdir.resolve()}")


if __name__ == "__main__":
    main()