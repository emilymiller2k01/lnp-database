#!/usr/bin/env python3
"""
stat_test_cargo_contrast.py

Mann-Whitney U tests + effect sizes for the four mRNA-vs-RNP physicochemical
contrasts (size_nm, pdi, zeta_potential_mv, encapsulation_efficiency_pct) --
the statistical backbone behind figures 19-22 (make_cargo_contrast_figures.py),
for citing alongside those overlay histograms in the paper.

WHY MANN-WHITNEY U (NOT A T-TEST):
  None of the four physicochemical measures look normally distributed --
  bimodal-looking PDI, heavily right-skewed size (including the confirmed
  real Haley 2025 C16 aggregation outliers and the Lu 2025 DOTAP
  formulations), zeta potential split across a cationic/near-neutral
  divide. Mann-Whitney U is a rank-based, distribution-free test that
  doesn't assume normality or equal variance, and it's the standard choice
  in the LNP literature for exactly this kind of two-group physicochemical
  comparison.

WHY RANK-BISERIAL CORRELATION AS THE EFFECT SIZE:
  A p-value alone doesn't say how big the difference is -- with n in the
  thousands for mRNA, even a trivial difference will read as
  "significant." Rank-biserial r (equivalent to Cliff's delta) is the
  standard effect-size companion to Mann-Whitney U:
      r = 2*U/(n_mRNA * n_RNP) - 1
  where U is scipy's U statistic for the mRNA sample (the count of
  mRNA-vs-RNP pairs where the mRNA value is larger, plus 0.5 per tie).
  r ranges -1 to +1: +1 means every mRNA value exceeds every RNP value,
  -1 the reverse, 0 means the two distributions are indistinguishable by
  rank. Verified against a hand-counted toy example before use (see the
  session's own test). Interpreted here with the same small/medium/large
  bands used for Cohen's d (|r|<0.10 negligible, 0.10-0.30 small,
  0.30-0.50 medium, >=0.50 large) -- a common convention, not a universal
  standard, so treat the label as a rough guide, not a verdict.

GROUPING -- uses the persisted `cargo_class` column added by
migrate_add_cargo_class.py, NOT a re-derivation of classify_cargo():
  Same mutually-exclusive formulation-level grouping as
  export_mrna_vs_rnp_data.py: a formulation belongs to the RNP group if
  linked to >=1 RNP-classified experiment, to the mRNA group if linked to
  >=1 mRNA-classified experiment, and is EXCLUDED FROM BOTH if linked to
  both (reported separately as overlap) so it never contaminates either
  baseline.

MULTIPLE-COMPARISON CORRECTION:
  4 tests run together -> Bonferroni-adjusted p (raw p * 4, capped at 1)
  reported alongside the raw p, so "significant" isn't inflated just by
  running four tests instead of one.

This is read-only (SELECTs only) -- makes no changes to the database.

Requires: pandas, scipy (pip install scipy --user if not already present)

Usage:
    python stat_test_cargo_contrast.py /scratch/em3g20/lnp_data/lnp.db \
        --out-csv cargo_contrast_stats.csv
"""

import argparse
import sqlite3

import numpy as np
import pandas as pd
from scipy import stats

pd.set_option("display.max_columns", 20)
pd.set_option("display.width", 160)

METRICS = [
    ("size_nm", "nm"),
    ("pdi", ""),
    ("zeta_potential_mv", "mV"),
    ("encapsulation_efficiency_pct", "%"),
]


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def formulation_groups(conn):
    df = pd.read_sql_query(
        "SELECT DISTINCT formulation_id, cargo_class FROM experiments "
        "WHERE formulation_id IS NOT NULL AND cargo_class IN ('RNP','mRNA')",
        conn,
    )
    rnp_ids_raw = set(df.loc[df["cargo_class"] == "RNP", "formulation_id"])
    mrna_ids_raw = set(df.loc[df["cargo_class"] == "mRNA", "formulation_id"])
    overlap = rnp_ids_raw & mrna_ids_raw
    return {
        "RNP": rnp_ids_raw - overlap,
        "mRNA": mrna_ids_raw - overlap,
        "overlap": overlap,
    }


def rank_biserial(u_stat_x, n1, n2):
    """r for the FIRST sample passed to mannwhitneyu (here: mRNA). Positive
    means mRNA values tend to rank higher than RNP's; negative the reverse.
    r = 2*U/(n1*n2) - 1 -- verified against a hand-counted toy example
    (x=[5,6,7] all > y=[1,2,3] gives U=9=n1*n2 and r=+1)."""
    return (2 * u_stat_x) / (n1 * n2) - 1


def effect_label(r):
    a = abs(r)
    if a < 0.10:
        return "negligible"
    if a < 0.30:
        return "small"
    if a < 0.50:
        return "medium"
    return "large"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("db_path")
    p.add_argument("--out-csv", default="cargo_contrast_stats.csv")
    args = p.parse_args()

    conn = sqlite3.connect(args.db_path)

    section("Identifying mRNA-linked and RNP-linked formulations (via persisted cargo_class)")
    groups = formulation_groups(conn)
    print(f"  RNP-linked formulations:  {len(groups['RNP'])}")
    print(f"  mRNA-linked formulations: {len(groups['mRNA'])}")
    print(f"  overlap (excluded from both): {len(groups['overlap'])}")

    cols = ["formulation_id", "size_nm", "pdi", "zeta_potential_mv", "encapsulation_efficiency_pct"]

    def fetch(ids):
        if not ids:
            return pd.DataFrame(columns=cols)
        placeholders = ",".join("?" for _ in ids)
        return pd.read_sql_query(
            f"SELECT {', '.join(cols)} FROM physicochemical_measurements "
            f"WHERE formulation_id IN ({placeholders})",
            conn, params=list(ids),
        )

    mrna_df = fetch(groups["mRNA"])
    rnp_df = fetch(groups["RNP"])

    section("Mann-Whitney U + rank-biserial effect size, mRNA vs. RNP")
    results = []
    n_tests = len(METRICS)
    for metric, unit in METRICS:
        x = mrna_df[metric].dropna().to_numpy()   # mRNA
        y = rnp_df[metric].dropna().to_numpy()     # RNP
        n1, n2 = len(x), len(y)
        if n1 < 2 or n2 < 2:
            print(f"\n{metric}: insufficient data (n_mRNA={n1}, n_RNP={n2}) -- skipped")
            continue
        u_stat, p_val = stats.mannwhitneyu(x, y, alternative="two-sided")
        r = rank_biserial(u_stat, n1, n2)
        p_adj = min(p_val * n_tests, 1.0)
        row = {
            "metric": metric,
            "unit": unit,
            "n_mRNA": n1,
            "n_RNP": n2,
            "median_mRNA": float(np.median(x)),
            "iqr_mRNA": float(np.percentile(x, 75) - np.percentile(x, 25)),
            "median_RNP": float(np.median(y)),
            "iqr_RNP": float(np.percentile(y, 75) - np.percentile(y, 25)),
            "U": float(u_stat),
            "p_value": p_val,
            "p_value_bonferroni": p_adj,
            "significant_at_0.05_bonferroni": bool(p_adj < 0.05),
            "rank_biserial_r": r,
            "effect_size": effect_label(r),
        }
        results.append(row)
        print(f"\n{metric} ({unit}):")
        print(f"  mRNA: n={n1}, median={row['median_mRNA']:.3g}, IQR={row['iqr_mRNA']:.3g}")
        print(f"  RNP:  n={n2}, median={row['median_RNP']:.3g}, IQR={row['iqr_RNP']:.3g}")
        print(f"  Mann-Whitney U={u_stat:.1f}, p={p_val:.3g} (Bonferroni-adjusted p={p_adj:.3g})")
        direction = "mRNA ranks higher" if r > 0 else "RNP ranks higher" if r < 0 else "no rank difference"
        print(f"  rank-biserial r={r:+.3f} ({effect_label(r)}, {direction})")

    out_df = pd.DataFrame(results)
    out_df.to_csv(args.out_csv, index=False)
    section("Done")
    print(f"  wrote {args.out_csv} ({len(out_df)} rows)")

    conn.close()


if __name__ == "__main__":
    main()