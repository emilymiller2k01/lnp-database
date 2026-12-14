#!/usr/bin/env python3
"""
mixed_effects_cargo_contrast.py

Source-adjusted re-analysis of the four mRNA-vs-RNP physicochemical
contrasts, companion to stat_test_cargo_contrast.py.

WHY THIS EXISTS:
  The Mann-Whitney contrast treats every physicochemical measurement as an
  independent observation. They are not. Each measurement inherits its
  source study's lab, DLS instrument and calibration, dilution buffer,
  lipid library, and mixing protocol, so rows cluster hard by
  source_dataset. Worse, cargo class is almost perfectly confounded with
  source: only two sources contribute BOTH mRNA-linked and RNP-linked
  formulations (one, for encapsulation efficiency). So a difference
  attributed to cargo could equally be a difference between the labs that
  happen to study each cargo.

  This script asks the question the Mann-Whitney test cannot: does the
  cargo difference survive once between-source variance is accounted for?

THREE CONVERGING TESTS (no single one is decisive on its own):
  1. LMM: y ~ cargo + (1 | source_dataset), REML. The random intercept
     absorbs each source's own offset before the cargo term is estimated.
     Reported with a cluster-df t-test (df = n_sources - 2) rather than
     the Wald z, because Wald is anticonservative with ~10-20 clusters.
  2. Source-level Mann-Whitney: collapse each source to one median, then
     test across sources. Crude, loses within-source information, but
     completely immune to unequal rows-per-source, so it is a useful
     check that the LMM is not being driven by one large study.
  3. Within-source contrast on the sources carrying BOTH cargo groups.
     This is the only strictly confound-free evidence available, because
     lab, instrument and protocol are held fixed. n is tiny, so it is read
     for direction only, never for significance.

PREPROCESSING NOTES:
  - Replicate measurements are collapsed to one median per formulation
    before fitting (up to 13 rows share a formulation_id), so that
    heavily-replicated formulations do not dominate.
  - Particle size is modelled on log10 because it is strongly right-skewed
    and bounded below by zero; the fitted coefficient is reported back as
    a multiplicative factor. The other three are modelled untransformed.
  - Grouping follows Methods: a formulation is mRNA-linked or RNP-linked
    if linked to at least one experiment of that class and not the other.

USAGE:
  python mixed_effects_cargo_contrast.py /scratch/em3g20/lnp_data/lnp.db \
      --out-csv mixed_effects_results.csv
"""

import argparse
import sqlite3
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, t as tdist

try:
    import statsmodels.formula.api as smf
except ImportError:
    sys.exit("statsmodels is required: pip install statsmodels")

warnings.filterwarnings("ignore")

# measure column -> (display name, model on log10?)
MEASURES = {
    "size_nm": ("Particle size (nm)", True),
    "pdi": ("PDI", False),
    "zeta_potential_mv": ("Zeta potential (mV)", False),
    "encapsulation_efficiency_pct": ("Encapsulation efficiency (%)", False),
}


def load(db_path):
    """Formulation-level cargo grouping joined to physicochemical measurements."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)

    grp = pd.read_sql(
        """SELECT f.formulation_id,
                  MAX(CASE WHEN e.cargo_class='mRNA' THEN 1 ELSE 0 END) AS is_m,
                  MAX(CASE WHEN e.cargo_class='RNP'  THEN 1 ELSE 0 END) AS is_r
           FROM formulations f
           JOIN experiments e ON e.formulation_id = f.formulation_id
           GROUP BY 1""",
        con,
    )
    # mutually exclusive groups, as in Methods; formulations linked to both are dropped
    grp["cargo"] = np.where(
        (grp.is_m == 1) & (grp.is_r == 0), "mRNA",
        np.where((grp.is_r == 1) & (grp.is_m == 0), "RNP", None),
    )
    grp = grp.dropna(subset=["cargo"])[["formulation_id", "cargo"]]

    phys = pd.read_sql(
        """SELECT formulation_id, source_dataset, size_nm, pdi,
                  zeta_potential_mv, encapsulation_efficiency_pct
           FROM physicochemical_measurements""",
        con,
    )
    con.close()
    return phys.merge(grp, on="formulation_id", how="inner")


def analyse(df, col, name, uselog):
    d = df[["cargo", "source_dataset", "formulation_id", col]].dropna()
    # one value per formulation, so replicate-heavy formulations do not dominate
    d = d.groupby(["cargo", "source_dataset", "formulation_id"], as_index=False)[col].median()
    d["y"] = np.log10(d[col]) if uselog else d[col]
    d["cargo"] = pd.Categorical(d.cargo, categories=["mRNA", "RNP"])

    n_src = d.source_dataset.nunique()
    n_m = int((d.cargo == "mRNA").sum())
    n_r = int((d.cargo == "RNP").sum())

    res = {
        "measure": name, "n_formulations": len(d), "n_sources": n_src,
        "n_mRNA": n_m, "n_RNP": n_r,
    }

    # 1. unadjusted, for reference against the published Mann-Whitney result
    ols = smf.ols("y ~ cargo", data=d).fit()
    res["beta_unadjusted"] = ols.params["cargo[T.RNP]"]
    res["p_unadjusted"] = ols.pvalues["cargo[T.RNP]"]

    # 2. source as a random intercept
    mm = smf.mixedlm("y ~ cargo", data=d, groups=d.source_dataset).fit(reml=True)
    beta = mm.params["cargo[T.RNP]"]
    se = mm.bse["cargo[T.RNP]"]
    df_clust = max(n_src - 2, 1)
    crit = tdist.ppf(0.975, df_clust)
    var_group = float(mm.cov_re.iloc[0, 0])

    res.update({
        "beta_adjusted": beta,
        "se_adjusted": se,
        "ci_lo": beta - crit * se,
        "ci_hi": beta + crit * se,
        "p_wald": mm.pvalues["cargo[T.RNP]"],
        "p_cluster_t": 2 * tdist.sf(abs(beta / se), df_clust),
        "df_cluster": df_clust,
        "icc_source": var_group / (var_group + float(mm.scale)),
    })
    if uselog:
        res["fold_change"] = 10 ** beta
        res["fold_ci_lo"] = 10 ** res["ci_lo"]
        res["fold_ci_hi"] = 10 ** res["ci_hi"]

    # 3. one median per source, then test across sources
    s = d.groupby(["source_dataset", "cargo"], as_index=False, observed=True)["y"].median()
    a = s.loc[s.cargo == "mRNA", "y"].values
    b = s.loc[s.cargo == "RNP", "y"].values
    if len(a) > 1 and len(b) > 1:
        u, p = mannwhitneyu(a, b, alternative="two-sided")
        res.update({"src_level_U": u, "src_level_p": p,
                    "src_level_n_mRNA": len(a), "src_level_n_RNP": len(b)})

    # 4. the only confound-free evidence: sources holding both cargo groups
    counts = d.groupby(["source_dataset", "cargo"], observed=True).size().unstack("cargo").fillna(0)
    both = counts[(counts.get("mRNA", 0) > 0) & (counts.get("RNP", 0) > 0)].index.tolist()
    res["n_sources_both_groups"] = len(both)
    res["within_source"] = [
        (s_,
         int((d[d.source_dataset == s_].cargo == "mRNA").sum()),
         float(d[(d.source_dataset == s_) & (d.cargo == "mRNA")].y.median()),
         int((d[d.source_dataset == s_].cargo == "RNP").sum()),
         float(d[(d.source_dataset == s_) & (d.cargo == "RNP")].y.median()))
        for s_ in both
    ]
    return res


def report(r):
    print(f"\n{'=' * 78}\n{r['measure']}")
    print(f"  formulations={r['n_formulations']}  sources={r['n_sources']}  "
          f"(mRNA={r['n_mRNA']}, RNP={r['n_RNP']})  "
          f"sources with both groups={r['n_sources_both_groups']}")
    print(f"  unadjusted          beta={r['beta_unadjusted']:+.4f}  p={r['p_unadjusted']:.3e}")
    print(f"  source-adjusted     beta={r['beta_adjusted']:+.4f}  SE={r['se_adjusted']:.4f}  "
          f"95% CI [{r['ci_lo']:+.4f}, {r['ci_hi']:+.4f}]")
    print(f"                      cluster-t p={r['p_cluster_t']:.3e} (df={r['df_cluster']})  "
          f"ICC(source)={r['icc_source']:.3f}")
    if "fold_change" in r:
        print(f"                      => RNP x{r['fold_change']:.3f} "
              f"[{r['fold_ci_lo']:.3f}, {r['fold_ci_hi']:.3f}]")
    if "src_level_p" in r:
        print(f"  source-level MWU    n_src {r['src_level_n_mRNA']} vs {r['src_level_n_RNP']}  "
              f"U={r['src_level_U']:.1f}  p={r['src_level_p']:.4f}")
    for s_, nm, mm_, nr, mr in r["within_source"]:
        print(f"     within {s_:36s} mRNA n={nm:3d} med={mm_:.4g} | "
              f"RNP n={nr:3d} med={mr:.4g} | diff={mr - mm_:+.4g}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path", help="Path to the SQLite database")
    ap.add_argument("--out-csv", help="Optional path to write the summary table")
    args = ap.parse_args()

    df = load(args.db_path)
    rows = [analyse(df, col, name, uselog) for col, (name, uselog) in MEASURES.items()]
    for r in rows:
        report(r)

    if args.out_csv:
        flat = pd.DataFrame([{k: v for k, v in r.items() if k != "within_source"} for r in rows])
        flat.to_csv(args.out_csv, index=False)
        print(f"\nwrote {args.out_csv}")


if __name__ == "__main__":
    main()
