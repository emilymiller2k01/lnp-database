#!/usr/bin/env python3
"""
make_thesis_figures.py

Generates a set of publication-ready figures summarizing the unified LNP
database, for use in a thesis chapter. Reads directly from the SQLite
database and writes PNG + PDF versions of each figure.

Usage:
    python make_thesis_figures.py /scratch/em3g20/lnp_data/lnp.db --outdir /home/em3g20/lnp/figures

Requires: matplotlib, pandas (pip install matplotlib pandas --user)

FIXES APPLIED (over the original version):
  - fig_lipid_class: filtered to the curated ionizable/helper/peg/sterol/
    etc. classes. The raw column is dominated by ~590K SwissLipids
    reference-library rows tagged with SLM:xxxxxx ontology codes;
    grouping on it directly produced an illegible chart with hundreds of
    bars. The SwissLipids count is now reported as a separate line.
  - fig_overlap_comparison: the "naive SMILES match" bar was previously a
    HARDCODED default argument (naive_smiles_overlap: int = 6), never
    actually computed from the database -- the other two bars (full /
    skeleton InChIKey) were live queries, so this one silently presented
    a stale, disconnected number as if it were equally real. It's now
    computed the same way as the other two, via canonical_smiles
    (matching what the chart's own label says: "naive CANONICAL SMILES
    match", i.e. naive relative to InChIKey-based identity, not raw
    uncanonicalized SMILES). Also prints inchi_key/canonical_smiles
    coverage (what fraction of lipids have each field populated) next to
    the figure, since a low-coverage field would make the overlap counts
    misleadingly small for reasons unrelated to actual cross-dataset
    overlap.
  - fig_ontology_distributions: the model_type panel didn't exclude
    'not_applicable_characterization_only' (the "N/A, not a cell assay"
    bucket -- physicochemical characterization rows with no biological
    model at all), so it would have shown a bar implying it was a real
    model system. Now excluded, matching how the delivery_target panel
    already excludes its own non-target categories.
  - fig_dataset_coverage: rewritten from 4 correlated subqueries x 37
    datasets (148 unindexed full-table-scan queries) to one GROUP BY per
    table (4 total scans) -- same result, much less work. No table here
    is indexed on source_dataset, so the original was doing on the order
    of 25 million unindexed row comparisons.
"""

import argparse
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # no display needed on HPC
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.size": 11,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

CLEAN_LIPID_CLASSES = ["ionizable", "helper", "peg", "sterol", "cationic", "anionic", "zwitterionic", "other"]


def sql_in_list(items):
    """Build a SQL 'IN (...)' literal list from Python strings. str(tuple(...))
    breaks for a single-element tuple (trailing comma is valid Python, invalid
    SQL: "('x',)"), so build it directly instead of relying on tuple repr."""
    return "(" + ", ".join("'" + str(v).replace("'", "''") + "'" for v in items) + ")"


def save(fig, outdir: Path, name: str):
    fig.savefig(outdir / f"{name}.png")
    fig.savefig(outdir / f"{name}.pdf")
    plt.close(fig)
    print(f"  wrote {name}.png / {name}.pdf")


# ---------------------------------------------------------------------
# Figure 1: dataset coverage matrix
# ---------------------------------------------------------------------
def fig_dataset_coverage(conn, outdir):
    dataset_ids = pd.read_sql_query("SELECT dataset_id FROM source_datasets ORDER BY dataset_id", conn)["dataset_id"]
    df = pd.DataFrame(index=dataset_ids)
    df.index.name = "dataset_id"
    for col, table in [
        ("lipids", "lipids"),
        ("formulations", "formulations"),
        ("phys_meas", "physicochemical_measurements"),
        ("experiments", "experiments"),
    ]:
        counts = pd.read_sql_query(
            f"SELECT source_dataset AS dataset_id, COUNT(*) AS n FROM {table} GROUP BY source_dataset", conn
        ).set_index("dataset_id")["n"]
        df[col] = counts.reindex(df.index).fillna(0).astype(int)

    df = df[(df.T != 0).any()]  # drop all-zero rows for readability

    fig, ax = plt.subplots(figsize=(7, max(4, 0.35 * len(df))))
    data = np.log10(df.replace(0, np.nan).values + 1)
    im = ax.imshow(data, aspect="auto", cmap="viridis")
    ax.set_xticks(range(len(df.columns)))
    ax.set_xticklabels(df.columns, rotation=30, ha="right")
    ax.set_yticks(range(len(df.index)))
    ax.set_yticklabels(df.index)
    for i in range(df.shape[0]):
        for j in range(df.shape[1]):
            val = df.values[i, j]
            if val > 0:
                ax.text(j, i, f"{val:,}", ha="center", va="center",
                        color="white" if data[i, j] > np.nanmax(data) / 2 else "black",
                        fontsize=8)
    fig.colorbar(im, ax=ax, label="log10(count + 1)")
    ax.set_title("Record counts per source dataset")
    save(fig, outdir, "fig1_dataset_coverage")


# ---------------------------------------------------------------------
# Figure 2: lipid class distribution (curated classes only)
# ---------------------------------------------------------------------
def fig_lipid_class(conn, outdir):
    df = pd.read_sql_query(
        "SELECT lipid_class, COUNT(*) AS n FROM lipids WHERE lipid_class IN ({}) "
        "GROUP BY lipid_class ORDER BY n DESC".format(",".join("?" for _ in CLEAN_LIPID_CLASSES)),
        conn,
        params=CLEAN_LIPID_CLASSES,
    )
    n_swisslipids = pd.read_sql_query(
        "SELECT COUNT(*) AS n FROM lipids WHERE source_dataset = 'swisslipids'", conn
    )["n"].iloc[0]
    print(f"  ({n_swisslipids:,} SwissLipids reference-library lipids excluded from this chart -- "
          f"see fig1 dataset coverage for where all lipids came from)")

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(df["lipid_class"].fillna("(none)"), df["n"], color="#4C72B0")
    ax.set_yscale("log")
    ax.set_ylabel("Number of lipids (log scale)")
    ax.set_xlabel("Lipid class")
    ax.set_title("Unique lipids per class (curated classes)")
    for i, v in enumerate(df["n"]):
        ax.text(i, v * 1.1, f"{v:,}", ha="center", fontsize=8)
    plt.xticks(rotation=20, ha="right")
    save(fig, outdir, "fig2_lipid_class_distribution")


# ---------------------------------------------------------------------
# Figure 3: overlap comparison (naive canonical SMILES vs skeleton vs
# full InChIKey) -- all three bars now computed live, none hardcoded
# ---------------------------------------------------------------------
def fig_overlap_comparison(conn, outdir):
    n_lipids_total = conn.execute("SELECT COUNT(*) FROM lipids").fetchone()[0]
    n_with_smiles = conn.execute(
        "SELECT COUNT(*) FROM lipids WHERE canonical_smiles IS NOT NULL AND canonical_smiles != ''"
    ).fetchone()[0]
    n_with_inchikey = conn.execute(
        "SELECT COUNT(*) FROM lipids WHERE inchi_key IS NOT NULL AND inchi_key != ''"
    ).fetchone()[0]
    print(f"  coverage: {n_with_smiles:,}/{n_lipids_total:,} lipids have canonical_smiles, "
          f"{n_with_inchikey:,}/{n_lipids_total:,} have inchi_key -- overlap counts below are "
          f"only meaningful relative to these coverage figures, not the full lipid count")

    naive = conn.execute("""
        SELECT COUNT(*) FROM (
            SELECT canonical_smiles FROM lipids
            WHERE canonical_smiles IS NOT NULL AND canonical_smiles != ''
            GROUP BY canonical_smiles HAVING COUNT(DISTINCT source_dataset) > 1
        )
    """).fetchone()[0]

    full = conn.execute("""
        SELECT COUNT(*) FROM (
            SELECT inchi_key FROM lipids
            WHERE inchi_key IS NOT NULL AND inchi_key != ''
            GROUP BY inchi_key HAVING COUNT(DISTINCT source_dataset) > 1
        )
    """).fetchone()[0]

    skeleton = conn.execute("""
        SELECT COUNT(*) FROM (
            SELECT SUBSTR(inchi_key, 1, 14) AS skel FROM lipids
            WHERE inchi_key IS NOT NULL AND inchi_key != ''
            GROUP BY skel HAVING COUNT(DISTINCT source_dataset) > 1
        )
    """).fetchone()[0]

    labels = ["Naive canonical\nSMILES match", "Full InChIKey\nmatch", "Skeleton InChIKey\nmatch\n(stereo/protonation-\ninvariant)"]
    values = [naive, full, skeleton]

    fig, ax = plt.subplots(figsize=(6, 4.5))
    bars = ax.bar(labels, values, color=["#C44E52", "#55A868", "#4C72B0"])
    ax.set_ylabel("Number of lipids matched across ≥2 datasets")
    ax.set_title("Cross-dataset lipid identity resolution")
    for bar, v in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, v + max(values, default=0) * 0.02, f"{v}", ha="center", fontsize=10)
    save(fig, outdir, "fig3_overlap_comparison")


# ---------------------------------------------------------------------
# Figure 4: formulation composition (ionizable % and PEG %)
# ---------------------------------------------------------------------
def fig_formulation_composition(conn, outdir):
    df = pd.read_sql_query(
        "SELECT ionizable_mol_pct, peg_mol_pct FROM formulations", conn
    )
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ion = df["ionizable_mol_pct"].dropna()
    axes[0].hist(ion, bins=40, color="#4C72B0", edgecolor="white")
    axes[0].set_xlabel("Ionizable lipid (mol %)")
    axes[0].set_ylabel("Number of formulations")
    axes[0].set_title(f"Ionizable lipid content (n={len(ion):,})")

    peg = df["peg_mol_pct"].dropna()
    axes[1].hist(peg, bins=40, color="#55A868", edgecolor="white")
    axes[1].set_xlabel("PEG-lipid (mol %)")
    axes[1].set_title(f"PEG-lipid content (n={len(peg):,})")

    fig.suptitle("Formulation compositional space captured by the database")
    save(fig, outdir, "fig4_formulation_composition")


# ---------------------------------------------------------------------
# Figure 5: publications by year
# ---------------------------------------------------------------------
def fig_publication_timeline(conn, outdir):
    df = pd.read_sql_query("""
        SELECT p.year AS year, COUNT(DISTINCT f.formulation_id) AS n
        FROM formulations f
        JOIN publications p ON f.publication_id = p.publication_id
        WHERE p.year IS NOT NULL
        GROUP BY p.year ORDER BY p.year
    """, conn)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.bar(df["year"].astype(str), df["n"], color="#4C72B0")
    ax.set_xlabel("Publication year")
    ax.set_ylabel("Number of formulations")
    ax.set_title("Formulations by publication year\n(excludes formulations with no linked publication metadata)")
    plt.xticks(rotation=45)
    save(fig, outdir, "fig5_publication_timeline")


# ---------------------------------------------------------------------
# Figure 6: cleaned ontology category distributions
# (delivery_target_clean / model_type_clean / mixing_method_clean)
# ---------------------------------------------------------------------
def _clean_columns_exist(conn):
    exp_cols = {r[1] for r in conn.execute("PRAGMA table_info(experiments)")}
    form_cols = {r[1] for r in conn.execute("PRAGMA table_info(formulations)")}
    return ("delivery_target_clean" in exp_cols and "model_type_clean" in exp_cols
            and "mixing_method_clean" in form_cols)


def fig_ontology_distributions(conn, outdir):
    if not _clean_columns_exist(conn):
        print("  [skip] fig6_ontology_distributions: *_clean columns not found "
              "(run crossref_and_ontology.py first)")
        return

    # non-target/QC-note categories are real data-quality findings, not
    # organ targets or model systems - excluded from this figure and
    # reported separately
    exclude_targets = ("pk_readout_not_a_target", "route_comparison_not_a_target",
                        "excluded_qc_note_not_a_target", "qualitative_unspecified")
    exclude_models = ("not_applicable_characterization_only",)

    target_df = pd.read_sql_query(f"""
        SELECT delivery_target_clean AS category, COUNT(*) AS n
        FROM experiments
        WHERE delivery_target_clean IS NOT NULL
          AND delivery_target_clean NOT IN {sql_in_list(exclude_targets)}
        GROUP BY category ORDER BY n DESC
    """, conn)

    model_df = pd.read_sql_query(f"""
        SELECT model_type_clean AS category, COUNT(*) AS n
        FROM experiments
        WHERE model_type_clean IS NOT NULL
          AND model_type_clean NOT IN {sql_in_list(exclude_models)}
        GROUP BY category ORDER BY n DESC
    """, conn)

    mixing_df = pd.read_sql_query("""
        SELECT mixing_method_clean AS category, COUNT(*) AS n
        FROM formulations
        WHERE mixing_method_clean IS NOT NULL
        GROUP BY category ORDER BY n DESC
    """, conn)

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    panels = [
        (target_df, "Delivery target (cleaned)", "#4C72B0"),
        (model_df, "Model system (cleaned)", "#55A868"),
        (mixing_df, "Mixing method (cleaned)", "#C44E52"),
    ]
    for ax, (df, title, color) in zip(axes, panels):
        ax.barh(df["category"][::-1], df["n"][::-1], color=color)
        ax.set_xscale("log")
        ax.set_xlabel("Count (log scale)")
        ax.set_title(f"{title}\n(n={df['n'].sum():,})")
        ax.tick_params(axis="y", labelsize=8)

    fig.suptitle("Controlled-vocabulary category distributions after ontology cleaning")
    fig.tight_layout()
    save(fig, outdir, "fig6_ontology_distributions")


def main():
    parser = argparse.ArgumentParser(description="Generate thesis figures from the LNP database.")
    parser.add_argument("db_path", type=str)
    parser.add_argument("--outdir", type=str, default="figures")
    args = parser.parse_args()

    db_path = Path(args.db_path)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(str(db_path))

    print("Generating figures...")
    fig_dataset_coverage(conn, outdir)
    fig_lipid_class(conn, outdir)
    fig_overlap_comparison(conn, outdir)
    fig_formulation_composition(conn, outdir)
    fig_publication_timeline(conn, outdir)
    fig_ontology_distributions(conn, outdir)

    conn.close()
    print(f"\nAll figures written to {outdir.resolve()}")


if __name__ == "__main__":
    main()