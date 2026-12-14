#!/usr/bin/env python3
"""
permutation_and_coverage.py

Two further checks on the cross-cargo contrast, companion to
mixed_effects_cargo_contrast.py and matched_and_loso_sensitivity.py.

PART 1 -- CLUSTER PERMUTATION TEST (reviewer issue 4)
  The headline p-value (0.020 for particle size) comes from a t-test on the
  cargo coefficient with df = n_sources - 2. That is a small-sample correction
  to an asymptotic result, and with 19 clusters it is an approximation whose
  accuracy is not guaranteed. The revised Results now rest the significance of
  the size effect entirely on this cross-study estimate, having stated that the
  within-source estimate cannot support it alone, so the validity of this one
  p-value carries more weight than it did before.

  The test builds an empirical null directly. Cargo is a property of the
  SOURCE, not of the record, so the label must be permuted at the source level:
  shuffling record-wise would destroy the clustering that the whole analysis
  exists to respect, and would give a null that is far too narrow.

  Procedure: hold the dual-cargo sources fixed (their within-source structure
  is real evidence and is not part of the cross-study comparison under test),
  and permute the cargo assignment among the single-cargo sources, preserving
  the number of mRNA-only and RNP-only sources. Refit the mixed model on each
  permutation and collect the coefficient. The two-sided permutation p-value is
  the fraction of permuted |beta| at least as large as the observed |beta|.

  A permutation p close to the cluster-df t p-value means the asymptotic
  approximation is adequate here; a much larger permutation p would mean the
  reported significance is an artefact of too few clusters.

PART 2 -- CHARACTERISED vs UNCHARACTERISED FORMULATIONS (reviewer issue 3)
  Only a small minority of formulations carry any physicochemical measurement,
  so every contrast in the paper is computed on a subset selected by whether a
  source chose to report characterisation data. If that subset differs
  systematically from the rest of the database, the contrast describes the
  characterised corner of the resource rather than the resource.

  This part compares formulations with at least one physicochemical record
  against those with none, on: (a) which sources they come from, (b) cargo
  class, and (c) lipid composition (ionizable / helper / sterol / PEG mol%).

  The source comparison is close to tautological -- characterisation is mostly
  a property of the source -- and is reported for completeness, as the size of
  the effect still matters. The composition comparison is the informative one:
  it asks whether characterised formulations are compositionally typical of the
  database, which is not guaranteed by anything in the curation process.

USAGE:
  python permutation_and_coverage.py /scratch/em3g20/lnp_data/lnp.db \
      --n-perm 5000 --seed 20261016 \
      --out-prefix results/paper1_tables/checks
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

MEASURES = {
    "size_nm": ("Particle size (nm)", True),
    "pdi": ("PDI", False),
    "zeta_potential_mv": ("Zeta potential (mV)", False),
    "encapsulation_efficiency_pct": ("Encapsulation efficiency (%)", False),
}

COMPOSITION = ["ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct", "peg_mol_pct"]


def cargo_grouping(con):
    """Mutually exclusive mRNA/RNP grouping, as used throughout the paper."""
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
    return grp.dropna(subset=["cargo"])[["formulation_id", "cargo"]]


def prepare(df, col, uselog):
    d = df[["cargo", "source_dataset", "formulation_id", col]].dropna()
    d = d.groupby(["cargo", "source_dataset", "formulation_id"], as_index=False)[col].median()
    d["y"] = np.log10(d[col]) if uselog else d[col]
    return d


def fit_beta(d):
    """Cargo coefficient from the random-intercept model, or nan if unidentified."""
    d = d.copy()
    d["cargo"] = pd.Categorical(d.cargo, categories=["mRNA", "RNP"])
    if d.cargo.nunique() < 2:
        return np.nan, np.nan
    try:
        mm = smf.mixedlm("y ~ cargo", data=d, groups=d.source_dataset).fit(reml=True)
        return mm.params["cargo[T.RNP]"], mm.bse["cargo[T.RNP]"]
    except Exception:
        return np.nan, np.nan


def permutation_test(d, name, n_perm, rng):
    """Permute cargo at the source level; dual-cargo sources are held fixed."""
    counts = d.groupby(["source_dataset", "cargo"]).size().unstack("cargo").fillna(0)
    for g in ("mRNA", "RNP"):
        if g not in counts:
            counts[g] = 0
    dual = counts[(counts.mRNA > 0) & (counts.RNP > 0)].index.tolist()
    single = counts.drop(index=dual)
    # the label attached to each single-cargo source
    labels = np.where(single.RNP > 0, "RNP", "mRNA")
    src_single = single.index.to_numpy()

    beta_obs, se_obs = fit_beta(d)
    n_src = d.source_dataset.nunique()
    p_t = 2 * tdist.sf(abs(beta_obs / se_obs), max(n_src - 2, 1))

    res = {
        "measure": name, "beta_obs": beta_obs, "p_cluster_t": p_t,
        "n_sources": n_src, "n_dual_cargo": len(dual),
        "n_single_mRNA": int((labels == "mRNA").sum()),
        "n_single_RNP": int((labels == "RNP").sum()),
        "n_perm_requested": n_perm,
    }
    if len(dual) == 0 or (labels == "mRNA").sum() == 0 or (labels == "RNP").sum() == 0:
        # with no dual-cargo source, a permutation that puts every source in one
        # group leaves the coefficient unidentified; flag rather than fudge
        res["note"] = "permutation not well defined for this measure"
        return res, np.array([])

    betas = np.empty(n_perm)
    betas[:] = np.nan
    for i in range(n_perm):
        perm = rng.permutation(labels)
        mapping = dict(zip(src_single, perm))
        dp = d.copy()
        mask = dp.source_dataset.isin(src_single)
        dp.loc[mask, "cargo"] = dp.loc[mask, "source_dataset"].map(mapping)
        betas[i], _ = fit_beta(dp)

    ok = np.isfinite(betas)
    nb = betas[ok]
    # +1 correction: the observed labelling is itself one of the permutations
    p_perm = (np.sum(np.abs(nb) >= abs(beta_obs)) + 1) / (len(nb) + 1)
    res.update({
        "n_perm_fitted": int(ok.sum()),
        "p_permutation": p_perm,
        "perm_beta_mean": float(nb.mean()),
        "perm_beta_sd": float(nb.std(ddof=1)),
        "perm_beta_q025": float(np.quantile(nb, 0.025)),
        "perm_beta_q975": float(np.quantile(nb, 0.975)),
    })
    return res, nb


def coverage_analysis(con):
    """Characterised vs uncharacterised formulations."""
    forms = pd.read_sql(
        f"""SELECT formulation_id, source_dataset, {', '.join(COMPOSITION)}
            FROM formulations""",
        con,
    )
    chars = pd.read_sql(
        "SELECT DISTINCT formulation_id FROM physicochemical_measurements "
        "WHERE formulation_id IS NOT NULL",
        con,
    )
    forms["characterised"] = forms.formulation_id.isin(chars.formulation_id)

    grp = cargo_grouping(con)
    forms = forms.merge(grp, on="formulation_id", how="left")
    forms["cargo"] = forms.cargo.fillna("(other/none)")

    out = {}
    out["overall"] = {
        "n_formulations": len(forms),
        "n_characterised": int(forms.characterised.sum()),
        "pct_characterised": 100 * forms.characterised.mean(),
    }

    # (a) by source
    by_src = forms.groupby("source_dataset").agg(
        n=("formulation_id", "size"), n_char=("characterised", "sum")).reset_index()
    by_src["pct_char"] = 100 * by_src.n_char / by_src.n
    out["by_source"] = by_src.sort_values("n", ascending=False)

    # (b) by cargo class
    by_cargo = forms.groupby("cargo").agg(
        n=("formulation_id", "size"), n_char=("characterised", "sum")).reset_index()
    by_cargo["pct_char"] = 100 * by_cargo.n_char / by_cargo.n
    out["by_cargo"] = by_cargo.sort_values("n", ascending=False)

    # (c) composition, characterised vs not
    rows = []
    for col in COMPOSITION:
        a = forms.loc[forms.characterised, col].dropna()
        b = forms.loc[~forms.characterised, col].dropna()
        if len(a) < 2 or len(b) < 2:
            continue
        u, p = mannwhitneyu(a, b, alternative="two-sided")
        # rank-biserial, same effect size used elsewhere in the paper
        r = 1 - (2 * u) / (len(a) * len(b))
        rows.append({
            "measure": col, "n_characterised": len(a), "n_uncharacterised": len(b),
            "median_characterised": float(a.median()),
            "median_uncharacterised": float(b.median()),
            "iqr_characterised": float(a.quantile(.75) - a.quantile(.25)),
            "iqr_uncharacterised": float(b.quantile(.75) - b.quantile(.25)),
            "U": float(u), "p": float(p), "rank_biserial": float(r),
        })
    out["composition"] = pd.DataFrame(rows)
    return out, forms


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--n-perm", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=20261016)
    ap.add_argument("--out-prefix")
    args = ap.parse_args()

    con = sqlite3.connect(f"file:{args.db_path}?mode=ro", uri=True)
    grp = cargo_grouping(con)
    phys = pd.read_sql(
        f"""SELECT formulation_id, source_dataset, {', '.join(MEASURES)}
            FROM physicochemical_measurements""",
        con,
    )
    df = phys.merge(grp, on="formulation_id", how="inner")

    rng = np.random.default_rng(args.seed)
    print(f"\n{'=' * 78}\nPART 1  CLUSTER PERMUTATION TEST  ({args.n_perm} permutations, "
          f"seed {args.seed})")
    perm_rows, perm_draws = [], {}
    for col, (name, uselog) in MEASURES.items():
        d = prepare(df, col, uselog)
        r, nb = permutation_test(d, name, args.n_perm, rng)
        perm_rows.append(r)
        perm_draws[name] = nb
        print(f"\n{name}")
        print(f"  sources={r['n_sources']} (dual-cargo={r['n_dual_cargo']}; "
              f"single-cargo {r['n_single_mRNA']} mRNA / {r['n_single_RNP']} RNP)")
        if "p_permutation" not in r:
            print(f"  {r['note']}")
            continue
        print(f"  observed beta={r['beta_obs']:+.4f}   cluster-t p={r['p_cluster_t']:.4f}")
        print(f"  permutation null: mean={r['perm_beta_mean']:+.4f} "
              f"sd={r['perm_beta_sd']:.4f} "
              f"95% range [{r['perm_beta_q025']:+.4f}, {r['perm_beta_q975']:+.4f}]")
        print(f"  PERMUTATION p={r['p_permutation']:.4f}  "
              f"({r['n_perm_fitted']}/{r['n_perm_requested']} refits converged)")

    print(f"\n{'=' * 78}\nPART 2  CHARACTERISED vs UNCHARACTERISED FORMULATIONS")
    cov, forms = coverage_analysis(con)
    con.close()

    o = cov["overall"]
    print(f"\n  {o['n_characterised']} of {o['n_formulations']} formulations carry at least "
          f"one physicochemical record ({o['pct_characterised']:.1f}%)")

    print("\n  -- by cargo class --")
    print(cov["by_cargo"].to_string(index=False,
          float_format=lambda v: f"{v:.1f}"))

    print("\n  -- by source (top 20 by formulation count) --")
    print(cov["by_source"].head(20).to_string(index=False,
          float_format=lambda v: f"{v:.1f}"))
    bs = cov["by_source"]
    print(f"\n  sources contributing formulations: {len(bs)}; "
          f"of these {(bs.n_char == 0).sum()} characterise none, "
          f"{(bs.n_char == bs.n).sum()} characterise all")

    print("\n  -- composition: characterised vs uncharacterised --")
    print(cov["composition"].to_string(index=False,
          float_format=lambda v: f"{v:.4g}"))

    if args.out_prefix:
        pd.DataFrame(perm_rows).to_csv(f"{args.out_prefix}_permutation.csv", index=False)
        pd.DataFrame({k: pd.Series(v) for k, v in perm_draws.items()}).to_csv(
            f"{args.out_prefix}_permutation_draws.csv", index=False)
        cov["by_source"].to_csv(f"{args.out_prefix}_coverage_by_source.csv", index=False)
        cov["by_cargo"].to_csv(f"{args.out_prefix}_coverage_by_cargo.csv", index=False)
        cov["composition"].to_csv(f"{args.out_prefix}_coverage_composition.csv", index=False)
        print(f"\nwrote {args.out_prefix}_*.csv")


if __name__ == "__main__":
    main()
