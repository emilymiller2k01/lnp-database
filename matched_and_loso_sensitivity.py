#!/usr/bin/env python3
"""
matched_and_loso_sensitivity.py

Two sensitivity analyses for the source-adjusted mRNA-vs-RNP contrast,
companion to mixed_effects_cargo_contrast.py.

WHY THIS EXISTS:
  The random-intercept model in mixed_effects_cargo_contrast.py identifies the
  cargo coefficient from two kinds of evidence at once, and reports them as one
  number. The first is cross-study: source intercepts are assumed drawn from a
  common distribution regardless of cargo, so mRNA-only and RNP-only sources can
  be compared through that distribution. That exchangeability assumption is not
  testable here, and is violated if RNP-focused laboratories differ from
  mRNA-focused ones in any way other than cargo. The second is within-source,
  from the handful of sources carrying both cargo groups, and needs no such
  assumption. Blending them reports a number that is partly assumption-driven
  without saying how much.

  This script separates the two and tests the stability of the blended estimate.

PART 1 -- MATCHED (WITHIN-SOURCE) ESTIMATE
  Four specifications of the confound-free contrast, in increasing order of how
  much they lean on pooled variance:

  (a) single-source Welch t-test, on each source carrying both groups
      independently. No pooling at all, no homoscedasticity assumption.
  (b) dual-cargo sources only, source as a FIXED effect. Pools the matched
      sources but nothing else.
  (c) as (b) with HC3 heteroscedasticity-robust standard errors. The matched
      arms are strongly unbalanced and have unequal spread, which (b) ignores.
  (d) ALL sources, source as a FIXED effect. Swapping the random intercept for
      a fixed one discards every cross-source comparison, so the cargo
      coefficient is identified from the dual-cargo sources alone while the
      residual variance is estimated from all rows. The point estimate is
      therefore expected to equal (b) exactly; that it does is the cleanest
      demonstration that only those sources identify the effect.

PART 2 -- LEAVE-ONE-SOURCE-OUT JACKKNIFE
  Refit the random-intercept model once per source, dropping that source, and
  record how the coefficient, CI and cluster-df p-value move. This answers
  whether any single source carries the result -- including the two
  outlier-flagged sources and the dual-cargo sources themselves -- and gives a
  non-asymptotic read on stability with so few clusters.

  NOTE ON INTERPRETATION: the jackknife speaks only to influence and stability.
  It does not address exchangeability. With ~19 sources each contributing a
  twentieth of the cross-study evidence, a stable jackknife is the expected
  result even if the confounding is total, so stability must not be reported as
  evidence against confounding.

PREPROCESSING:
  Identical to mixed_effects_cargo_contrast.py -- one median per formulation
  before fitting, particle size on log10, mutually exclusive cargo grouping --
  so the estimates are directly comparable to the published table.

USAGE:
  python matched_and_loso_sensitivity.py /scratch/em3g20/lnp_data/lnp.db \
      --out-prefix results/paper1_tables/sensitivity
"""

import argparse
import sqlite3
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import t as tdist, ttest_ind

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


def prepare(df, col, uselog):
    """One row per formulation, response on the modelled scale."""
    d = df[["cargo", "source_dataset", "formulation_id", col]].dropna()
    d = d.groupby(["cargo", "source_dataset", "formulation_id"], as_index=False)[col].median()
    d["y"] = np.log10(d[col]) if uselog else d[col]
    d["cargo"] = pd.Categorical(d.cargo, categories=["mRNA", "RNP"])
    return d


def dual_cargo_sources(d):
    c = d.groupby(["source_dataset", "cargo"], observed=True).size().unstack("cargo").fillna(0)
    for g in ("mRNA", "RNP"):
        if g not in c:
            c[g] = 0
    return c[(c.mRNA > 0) & (c.RNP > 0)].index.tolist(), c


def fit_re(d, uselog):
    """Random-intercept model with a cluster-df t-test, as published."""
    n_src = d.source_dataset.nunique()
    mm = smf.mixedlm("y ~ cargo", data=d, groups=d.source_dataset).fit(reml=True)
    beta = mm.params["cargo[T.RNP]"]
    se = mm.bse["cargo[T.RNP]"]
    dfc = max(n_src - 2, 1)
    crit = tdist.ppf(0.975, dfc)
    var_g = float(mm.cov_re.iloc[0, 0])
    out = {
        "n_formulations": len(d), "n_sources": n_src,
        "beta": beta, "se": se,
        "ci_lo": beta - crit * se, "ci_hi": beta + crit * se,
        "p_cluster_t": 2 * tdist.sf(abs(beta / se), dfc), "df_cluster": dfc,
        "icc_source": var_g / (var_g + float(mm.scale)),
    }
    if uselog:
        out["fold"] = 10 ** beta
        out["fold_lo"] = 10 ** out["ci_lo"]
        out["fold_hi"] = 10 ** out["ci_hi"]
    return out


def _fold(row, uselog, keys=("beta", "ci_lo", "ci_hi")):
    if uselog:
        for k, fk in zip(keys, ("fold", "fold_lo", "fold_hi")):
            if row.get(k) is not None and np.isfinite(row[k]):
                row[fk] = 10 ** row[k]
    return row


def matched(d, name, uselog):
    """Part 1: the within-source estimate, four ways."""
    rows = []
    both, counts = dual_cargo_sources(d)

    # (a) each dual-cargo source on its own, Welch
    for s in both:
        sub = d[d.source_dataset == s]
        a = sub.loc[sub.cargo == "mRNA", "y"].values
        b = sub.loc[sub.cargo == "RNP", "y"].values
        r = {"measure": name, "spec": f"(a) single source, Welch: {s}",
             "source": s, "n": len(sub), "n_mRNA": len(a), "n_RNP": len(b),
             "beta": b.mean() - a.mean()}
        if len(a) > 1 or len(b) > 1:
            tt = ttest_ind(b, a, equal_var=False)
            ci = tt.confidence_interval()
            r.update({"se": np.nan, "p": tt.pvalue, "df": tt.df,
                      "ci_lo": ci.low, "ci_hi": ci.high})
        else:
            # a single pair carries a difference but no variance; no CI exists
            r.update({"se": np.nan, "p": np.nan, "df": 0,
                      "ci_lo": np.nan, "ci_hi": np.nan})
        rows.append(_fold(r, uselog))

    # (b)/(c) dual-cargo sources only, source as a fixed effect
    if both:
        m = d[d.source_dataset.isin(both)]
        formula = "y ~ cargo + C(source_dataset)" if len(both) > 1 else "y ~ cargo"
        for spec, kw in (("(b) matched sources, source FE", {}),
                         ("(c) matched sources, source FE, HC3", {"cov_type": "HC3"})):
            f = smf.ols(formula, data=m).fit(**kw)
            lo, hi = f.conf_int().loc["cargo[T.RNP]"]
            rows.append(_fold({
                "measure": name, "spec": spec,
                "source": "+".join(both), "n": len(m),
                "n_mRNA": int((m.cargo == "mRNA").sum()),
                "n_RNP": int((m.cargo == "RNP").sum()),
                "beta": f.params["cargo[T.RNP]"], "se": f.bse["cargo[T.RNP]"],
                "p": f.pvalues["cargo[T.RNP]"], "df": f.df_resid,
                "ci_lo": lo, "ci_hi": hi,
            }, uselog))

        # (d) all sources, source as a fixed effect
        f = smf.ols("y ~ cargo + C(source_dataset)", data=d).fit()
        lo, hi = f.conf_int().loc["cargo[T.RNP]"]
        rows.append(_fold({
            "measure": name, "spec": "(d) all sources, source FE",
            "source": "all", "n": len(d),
            "n_mRNA": int((d.cargo == "mRNA").sum()),
            "n_RNP": int((d.cargo == "RNP").sum()),
            "beta": f.params["cargo[T.RNP]"], "se": f.bse["cargo[T.RNP]"],
            "p": f.pvalues["cargo[T.RNP]"], "df": f.df_resid,
            "ci_lo": lo, "ci_hi": hi,
        }, uselog))

    return rows, both, counts


def loso(d, name, uselog):
    """Part 2: refit the random-intercept model dropping one source at a time."""
    rows = []
    full = fit_re(d, uselog)
    rows.append({"measure": name, "dropped": "(none: full model)",
                 "n_dropped_formulations": 0, **full})
    both, _ = dual_cargo_sources(d)

    for s in sorted(d.source_dataset.unique()):
        sub = d[d.source_dataset != s]
        # a model needs both cargo groups and >1 source to be identified
        if sub.cargo.nunique() < 2 or sub.source_dataset.nunique() < 2:
            rows.append({"measure": name, "dropped": s,
                         "n_dropped_formulations": int((d.source_dataset == s).sum()),
                         "note": "not identified after drop"})
            continue
        r = fit_re(sub, uselog)
        rows.append({
            "measure": name, "dropped": s,
            "n_dropped_formulations": int((d.source_dataset == s).sum()),
            "is_dual_cargo": s in both, **r,
            "delta_beta": r["beta"] - full["beta"],
        })
    return rows


def report_matched(rows, both, counts, name, uselog):
    print(f"\n{'=' * 78}\nPART 1  MATCHED (WITHIN-SOURCE) ESTIMATE -- {name}")
    print(f"  dual-cargo sources: {len(both)}  {both}")
    print("  per-source formulation counts (dual-cargo sources only):")
    for s in both:
        print(f"     {s:40s} mRNA n={int(counts.loc[s, 'mRNA']):3d}  "
              f"RNP n={int(counts.loc[s, 'RNP']):3d}")
    if not rows:
        print("  no source carries both cargo groups; no matched estimate exists")
        return
    for r in rows:
        line = f"  {r['spec']:52s} beta={r['beta']:+.4f}"
        if np.isfinite(r.get("ci_lo", np.nan)):
            line += f" 95%CI [{r['ci_lo']:+.4f},{r['ci_hi']:+.4f}]"
        if np.isfinite(r.get("p", np.nan)):
            line += f" p={r['p']:.4f}"
        print(line)
        if uselog and np.isfinite(r.get("fold_lo", np.nan)):
            print(f"  {'':52s} fold={r['fold']:.3f} "
                  f"[{r['fold_lo']:.3f},{r['fold_hi']:.3f}]")
        elif uselog:
            print(f"  {'':52s} fold={r['fold']:.3f}")


def report_loso(rows, name, uselog):
    print(f"\nPART 2  LEAVE-ONE-SOURCE-OUT -- {name}")
    fitted = [r for r in rows if "beta" in r]
    for r in rows:
        if "beta" not in r:
            print(f"  drop {r['dropped']:40s} {r['note']}")
            continue
        tag = " *dual-cargo*" if r.get("is_dual_cargo") else ""
        line = (f"  drop {r['dropped']:40s} n={r['n_formulations']:4d} "
                f"src={r['n_sources']:2d} beta={r['beta']:+.4f} "
                f"[{r['ci_lo']:+.4f},{r['ci_hi']:+.4f}] p={r['p_cluster_t']:.4f}")
        if uselog:
            line += f" fold={r['fold']:.3f}"
        print(line + tag)
    if len(fitted) > 1:
        drops = [r for r in fitted if r["dropped"] != "(none: full model)"]
        betas = np.array([r["beta"] for r in drops])
        ps = np.array([r["p_cluster_t"] for r in drops])
        print(f"  range over drops: beta [{betas.min():+.4f}, {betas.max():+.4f}]  "
              f"p [{ps.min():.4f}, {ps.max():.4f}]  "
              f"n_drops with p<0.05: {(ps < 0.05).sum()}/{len(ps)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path", help="Path to the SQLite database")
    ap.add_argument("--out-prefix", help="Write <prefix>_matched.csv and <prefix>_loso.csv")
    args = ap.parse_args()

    df = load(args.db_path)
    all_matched, all_loso = [], []

    for col, (name, uselog) in MEASURES.items():
        d = prepare(df, col, uselog)
        mrows, both, counts = matched(d, name, uselog)
        lrows = loso(d, name, uselog)
        report_matched(mrows, both, counts, name, uselog)
        report_loso(lrows, name, uselog)
        all_matched += mrows
        all_loso += lrows

    if args.out_prefix:
        pd.DataFrame(all_matched).to_csv(f"{args.out_prefix}_matched.csv", index=False)
        pd.DataFrame(all_loso).to_csv(f"{args.out_prefix}_loso.csv", index=False)
        print(f"\nwrote {args.out_prefix}_matched.csv and {args.out_prefix}_loso.csv")


if __name__ == "__main__":
    main()
