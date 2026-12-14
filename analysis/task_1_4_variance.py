#!/usr/bin/env python3
"""
task_1_4_variance.py -- how much of delivery variance is chemistry, formulation
or study?

RESPONSE: anchor_relative, NOT rank_pct_in_block.

    A within-block rank has the between-block term normalised away before the
    model sees it, so decomposing variance on it would estimate the study effect
    as approximately zero BY CONSTRUCTION. anchor_relative is the only response
    here carrying a cross-block magnitude: "4x better than MC3" means the same
    thing in two studies that both contain MC3.

FITTED SEPARATELY PER BASIS, AND THIS IS NOT OPTIONAL.

    anchor_relative_basis is either 'log2_ratio' or
    'log_difference_native_base'. For a rank metric the distinction is
    invisible -- within a block the basis is constant and Spearman is invariant
    to it. For a variance decomposition it is everything: a log2 ratio and a
    difference in an unrecorded log base are different units, so pooling them
    partitions variance across a scale change and the number means nothing.

MODEL

    anchor_relative ~ 1 + (1 | chem_id) + (1 | block_id)

    Crossed, not nested: a lipid appears in several blocks and a block holds
    many lipids. statsmodels fits crossed effects through variance components
    on a single constant group.

    The formulation-ratio term is fitted SEPARATELY and only on blocks where
    composition actually varies. In most blocks every formulation shares the
    same mole percentages, so including them would report a ratio effect
    estimated from a fraction of the data against the full row count.

USAGE
  python analysis/task_1_4_variance.py                 # both bases
  python analysis/task_1_4_variance.py --basis log2_ratio
"""

from __future__ import annotations

import argparse
import sqlite3
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lnp_bench import data  # noqa: E402

warnings.filterwarnings("ignore")

RATIOS = ["ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct", "peg_mol_pct"]


def load(db: str) -> pd.DataFrame:
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        return pd.read_sql("""
            SELECT s.block_id, s.chem_id, s.anchor_relative y,
                   s.anchor_relative_basis basis, s.endpoint_class,
                   e.publication_id,
                   f.ionizable_mol_pct, f.helper_mol_pct,
                   f.sterol_mol_pct, f.peg_mol_pct
            FROM experiment_standardised s
            JOIN experiments  e ON e.experiment_id = s.experiment_id
            JOIN formulations f ON f.formulation_id = e.formulation_id
            WHERE s.comparability_tier = 'A' AND s.anchor_relative IS NOT NULL""", con)
    finally:
        con.close()


def variance_components(d: pd.DataFrame, label: str) -> dict:
    """Crossed random effects for lipid and block, by REML."""
    import statsmodels.formula.api as smf

    d = d.copy()
    d["grp"] = 1                      # one group; the crossing lives in vc_formula
    d["chem"] = d.chem_id.astype(str)
    d["blk"] = d.block_id.astype(str)

    md = smf.mixedlm("y ~ 1", data=d, groups="grp",
                     vc_formula={"chem": "0 + C(chem)", "block": "0 + C(blk)"})
    res = md.fit(reml=True, method="lbfgs", maxiter=200)

    # res.vcomp is a plain ndarray of variance estimates in declaration order,
    # NOT a mapping -- calling .items() on it raises AttributeError.
    comp_names = getattr(getattr(md, "exog_vc", None), "names", None) or ["chem", "block"]
    comps = dict(zip(comp_names, np.atleast_1d(np.asarray(res.vcomp, dtype=float))))
    resid = float(res.scale)
    total = sum(comps.values()) + resid
    out = {"basis": label, "n": len(d), "blocks": d.block_id.nunique(),
           "lipids": d.chem_id.nunique(), "publications": d.publication_id.nunique(),
           "converged": bool(res.converged)}
    for k, v in comps.items():
        out[f"var_{k}"] = float(v)
        out[f"pct_{k}"] = round(100 * float(v) / total, 1)
    out["var_residual"] = resid
    out["pct_residual"] = round(100 * resid / total, 1)
    return out


def ratio_effect(d: pd.DataFrame, label: str) -> dict:
    """Formulation-ratio term, on the blocks where composition actually varies."""
    import statsmodels.formula.api as smf

    full = d.dropna(subset=RATIOS).copy()
    if full.empty:
        return {"basis": label, "note": "no rows with complete composition"}
    varies = (full.groupby("block_id")[RATIOS].nunique().max(axis=1) > 1)
    usable = full[full.block_id.isin(varies[varies].index)].copy()
    if usable.empty:
        return {"basis": label, "blocks_with_varying_composition": 0,
                "note": "composition constant in every block -- ratio effect not estimable"}

    usable["blk"] = usable.block_id.astype(str)
    # block as a fixed effect here: the question is whether composition explains
    # variance WITHIN a block, over and above which block it is
    f = "y ~ " + " + ".join(RATIOS) + " + C(blk)"
    res = smf.ols(f, data=usable).fit()
    base = smf.ols("y ~ C(blk)", data=usable).fit()
    return {
        "basis": label,
        "blocks_total": int(full.block_id.nunique()),
        "blocks_with_varying_composition": int(varies.sum()),
        "rows_used": len(usable),
        "r2_block_only": round(base.rsquared, 4),
        "r2_block_plus_ratios": round(res.rsquared, 4),
        "incremental_r2_from_ratios": round(res.rsquared - base.rsquared, 4),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=data.DEFAULT_DB)
    ap.add_argument("--basis", default=None)
    ap.add_argument("--endpoint-class", default=None,
                    help="restrict to one endpoint class, so the two bases "
                         "describe the same population and the comparison is "
                         "about scale rather than composition")
    ap.add_argument("--out-dir", default="results/task_1_4")
    a = ap.parse_args()

    data.verify(a.db)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    d = load(a.db)
    if a.endpoint_class:
        before = len(d)
        d = d[d.endpoint_class == a.endpoint_class]
        print(f'restricted to endpoint_class={a.endpoint_class}: '
              f'{len(d):,} of {before:,} rows\n')

    bases = [a.basis] if a.basis else sorted(d.basis.dropna().unique())
    vc_rows, ratio_rows = [], []

    for b in bases:
        sub = d[d.basis == b]
        print("=" * 72)
        print(f"BASIS: {b}   rows={len(sub):,}  blocks={sub.block_id.nunique()}  "
              f"lipids={sub.chem_id.nunique():,}  pubs={sub.publication_id.nunique()}")
        print("=" * 72)
        try:
            r = variance_components(sub, b)
            vc_rows.append(r)
            print(f"  converged: {r['converged']}")
            for k in sorted(k for k in r if k.startswith("pct_")):
                print(f"  {k[4:]:12s} {r[k]:6.1f}%   (var {r['var_' + k[4:]]:.4f})")
        except Exception as e:
            print(f"  variance model FAILED: {type(e).__name__}: {e}")
        print()
        rr = ratio_effect(sub, b)
        ratio_rows.append(rr)
        print("  formulation ratios (block as fixed effect):")
        for k, v in rr.items():
            if k != "basis":
                print(f"    {k:34s} {v}")
        print()

    if vc_rows:
        pd.DataFrame(vc_rows).to_csv(out / "variance_components.csv", index=False)
    pd.DataFrame(ratio_rows).to_csv(out / "ratio_effect.csv", index=False)
    print(f"wrote CSVs to {out}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
