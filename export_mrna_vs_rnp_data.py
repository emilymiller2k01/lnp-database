#!/usr/bin/env python3
"""
export_mrna_vs_rnp_data.py

Exports the data needed to build the mRNA-vs-RNP contrast figures for the
paper: physicochemical measurements, lipid composition, and delivery/model
context, split by cargo class (mRNA vs RNP), as CSVs.

WHY THIS IS SEPARATE FROM explore_lnp.py:
  explore_lnp.py's RNP section compares RNP-linked formulations against
  "the rest of the database" (everything that isn't RNP) -- a sanity-check
  baseline. The paper's stated goal is a specific mRNA-vs-RNP contrast, not
  RNP-vs-everything, so this script isolates the mRNA group the same way
  explore_lnp.py isolates the RNP group, instead of using "not RNP" (which
  would also include siRNA, ASO, plasmid, barcode/tracer, etc. and dilute
  the comparison).

FORMULATION GROUPING:
  - rnp_formulation_ids  = formulations linked to >=1 RNP-classified experiment
  - mrna_formulation_ids = formulations linked to >=1 mRNA-classified experiment,
    MINUS any formulation that is ALSO RNP-linked. A formulation screened with
    both an mRNA and an RNP cargo is real information (versatile formulation),
    not noise -- so it's reported separately as "overlap" and excluded from
    both comparison groups, rather than silently assigned to one or counted
    in both (which would double-count it in a two-group contrast).

  cargo_type -> cargo_class uses the exact same classify_cargo() rules as
  export_figure_data.py / explore_lnp.py, so "RNP" and "mRNA" mean the same
  thing in every figure across this project.

OUTPUT (written to --outdir):
  physicochem_by_cargo.csv       formulation_id, cargo_group, size_nm, pdi,
                                  zeta_potential_mv, encapsulation_efficiency_pct
  lipid_composition_by_cargo.csv formulation_id, cargo_group, ionizable/helper/
                                  sterol/peg mol%, mixing_method_clean,
                                  ionizable_lipid_name, ionizable_lipid_class
  delivery_target_by_cargo.csv   delivery_target_clean, n, cargo_group
  model_type_by_cargo.csv        model_type_clean, n, cargo_group

Usage:
    python export_mrna_vs_rnp_data.py /scratch/em3g20/lnp_data/lnp.db \
        --outdir /home/em3g20/lnp/cargo_contrast_data

Requires: pandas (pip install pandas --user)
"""

import argparse
import re
import sqlite3
from pathlib import Path

import pandas as pd

pd.set_option("display.max_rows", 60)
pd.set_option("display.width", 140)


# ---------------------------------------------------------------------
# cargo_type -> cargo_class (identical to export_figure_data.py /
# explore_lnp.py -- do not let this drift out of sync with those)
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


def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def formulation_ids_for_class(conn, cargo_class_target):
    # target_gene is pulled alongside cargo_type because classify_cargo
    # needs it to resolve GFP/base_editor (see its docstring comment).
    df = pd.read_sql_query(
        "SELECT DISTINCT cargo_type, target_gene, formulation_id FROM experiments "
        "WHERE formulation_id IS NOT NULL", conn
    )
    df["cargo_class"] = df.apply(lambda r: classify_cargo(r["cargo_type"], r["target_gene"]), axis=1)
    return set(df.loc[df["cargo_class"] == cargo_class_target, "formulation_id"].unique())


def query_in(conn, sql_template, ids, extra_params=()):
    """Run sql_template (with a single {ph} placeholder-list slot) against a
    non-empty id set. Returns an empty-shaped DataFrame if ids is empty,
    since 'IN ()' is invalid SQL and an empty group is a valid outcome here,
    not an error."""
    if not ids:
        return pd.DataFrame()
    placeholders = ",".join("?" for _ in ids)
    return pd.read_sql_query(sql_template.format(ph=placeholders), conn, params=list(ids) + list(extra_params))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--outdir", default="cargo_contrast_data")
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(args.db_path)

    section("Identifying mRNA-linked and RNP-linked formulations")
    rnp_ids_raw = formulation_ids_for_class(conn, "RNP")
    mrna_ids_raw = formulation_ids_for_class(conn, "mRNA")
    overlap = rnp_ids_raw & mrna_ids_raw
    rnp_ids = rnp_ids_raw - overlap
    mrna_ids = mrna_ids_raw - overlap
    print(f"  RNP-linked formulations (raw):            {len(rnp_ids_raw)}")
    print(f"  mRNA-linked formulations (raw):           {len(mrna_ids_raw)}")
    print(f"  overlap (linked to BOTH an RNP and an mRNA experiment): {len(overlap)}")
    print(f"  -> comparison groups (overlap excluded from BOTH): RNP n={len(rnp_ids)}, mRNA n={len(mrna_ids)}")
    if overlap:
        print(f"  overlap formulation_ids: {sorted(overlap)}")

    groups = {"RNP": rnp_ids, "mRNA": mrna_ids}

    # ------------------------------------------------------------------
    # 1. Physicochemical measurements by cargo group
    # ------------------------------------------------------------------
    section("Physicochemical measurements by cargo group")
    phys_frames = []
    for label, ids in groups.items():
        df = query_in(
            conn,
            "SELECT formulation_id, size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct "
            "FROM physicochemical_measurements WHERE formulation_id IN ({ph})",
            ids,
        )
        df["cargo_group"] = label
        phys_frames.append(df)
        print(f"  {label}: n={len(df)} physicochemical measurement rows "
              f"(across {df['formulation_id'].nunique() if len(df) else 0} formulations)")
        if len(df):
            print(df[["size_nm", "pdi", "zeta_potential_mv", "encapsulation_efficiency_pct"]].describe().to_string())
        print()
    phys_all = pd.concat(phys_frames, ignore_index=True) if phys_frames else pd.DataFrame()
    phys_all.to_csv(outdir / "physicochem_by_cargo.csv", index=False)
    print(f"  wrote {outdir / 'physicochem_by_cargo.csv'}  ({len(phys_all)} rows)")

    # ------------------------------------------------------------------
    # 2. Lipid composition by cargo group
    # ------------------------------------------------------------------
    section("Lipid composition by cargo group")
    comp_frames = []
    for label, ids in groups.items():
        df = query_in(
            conn,
            """
            SELECT f.formulation_id, f.ionizable_mol_pct, f.helper_mol_pct,
                   f.sterol_mol_pct, f.peg_mol_pct, f.mixing_method_clean,
                   l.common_name AS ionizable_lipid_name, l.lipid_class AS ionizable_lipid_class
            FROM formulations f
            LEFT JOIN lipids l ON f.ionizable_lipid_id = l.lipid_id
            WHERE f.formulation_id IN ({ph})
            """,
            ids,
        )
        df["cargo_group"] = label
        comp_frames.append(df)
        print(f"  {label}: n={len(df)} formulations with composition data")
        if len(df):
            print(df[["ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct", "peg_mol_pct"]].describe().to_string())
            print("\n  top ionizable lipids:")
            print(df["ionizable_lipid_name"].value_counts(dropna=False).head(8).to_string())
        print()
    comp_all = pd.concat(comp_frames, ignore_index=True) if comp_frames else pd.DataFrame()
    comp_all.to_csv(outdir / "lipid_composition_by_cargo.csv", index=False)
    print(f"  wrote {outdir / 'lipid_composition_by_cargo.csv'}  ({len(comp_all)} rows)")

    # ------------------------------------------------------------------
    # 3. Delivery target / model system context by cargo group
    # ------------------------------------------------------------------
    section("Delivery target by cargo group")
    dt_frames = []
    for label, ids in groups.items():
        df = query_in(
            conn,
            "SELECT COALESCE(delivery_target_clean, '(unclassified)') AS delivery_target_clean, COUNT(*) AS n "
            "FROM experiments WHERE formulation_id IN ({ph}) "
            "GROUP BY delivery_target_clean ORDER BY n DESC",
            ids,
        )
        df["cargo_group"] = label
        dt_frames.append(df)
        print(f"  {label}:")
        if len(df):
            print(df[["delivery_target_clean", "n"]].to_string(index=False))
        print()
    dt_all = pd.concat(dt_frames, ignore_index=True) if dt_frames else pd.DataFrame()
    dt_all.to_csv(outdir / "delivery_target_by_cargo.csv", index=False)
    print(f"  wrote {outdir / 'delivery_target_by_cargo.csv'}  ({len(dt_all)} rows)")

    section("Model system by cargo group")
    mt_frames = []
    for label, ids in groups.items():
        df = query_in(
            conn,
            "SELECT COALESCE(model_type_clean, '(unclassified)') AS model_type_clean, COUNT(*) AS n "
            "FROM experiments WHERE formulation_id IN ({ph}) "
            "GROUP BY model_type_clean ORDER BY n DESC",
            ids,
        )
        df["cargo_group"] = label
        mt_frames.append(df)
        print(f"  {label}:")
        if len(df):
            print(df[["model_type_clean", "n"]].to_string(index=False))
        print()
    mt_all = pd.concat(mt_frames, ignore_index=True) if mt_frames else pd.DataFrame()
    mt_all.to_csv(outdir / "model_type_by_cargo.csv", index=False)
    print(f"  wrote {outdir / 'model_type_by_cargo.csv'}  ({len(mt_all)} rows)")

    conn.close()
    print(f"\nDone. CSVs written to {outdir.resolve()}")


if __name__ == "__main__":
    main()