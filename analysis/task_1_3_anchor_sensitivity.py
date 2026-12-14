#!/usr/bin/env python3
"""
task_1_3_anchor_sensitivity.py -- does the choice of anchor change conclusions?

Where a block contains more than one reference lipid, phase0_04 picks one by
`anchor_rank` and expresses every other lipid against it. If a different choice
would reorder the block, then `anchor_rank` is doing more work than a tie-break
should, and that needs saying in the methods.

SCOPE, STATED HONESTLY
  11 of 28 tier-A blocks hold more than one reference lipid, but most are tiny:
  row counts are 24, 18, 18, 17, 5, 5, 3, 3, 2, 2, 2. Only four blocks have
  enough rows to say anything. This is a spot-check reported with its n, not a
  systematic result -- and reporting it as anything more would overstate it.

WHAT IS AND IS NOT AFFECTED
  Re-anchoring shifts anchor_relative by a constant within a block (the
  difference between the two anchors' medians), so the ORDERING is untouched and
  any rank-based conclusion is invariant by construction. What can change is the
  magnitude, which matters for Task 1.4's variance decomposition. So this checks
  how large that shift is, not whether ranks move.

USAGE
  python analysis/task_1_3_anchor_sensitivity.py
"""
import sqlite3, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from lnp_bench import data
from lnp_bench.evaluate import spearman

MIN_ROWS = 10

def main():
    data.verify()
    con = sqlite3.connect(f"file:{data.DEFAULT_DB}?mode=ro", uri=True)
    d = pd.read_sql("""
        SELECT s.block_id, s.chem_id, s.anchor_chem_id, s.anchor_relative,
               s.anchor_relative_basis basis, s.rank_pct_in_block,
               s.direction_applied, e.value raw
        FROM experiment_standardised s
        JOIN experiments e ON e.experiment_id = s.experiment_id
        WHERE s.comparability_tier='A' AND s.anchor_relative IS NOT NULL""", con)
    refs = pd.read_sql("SELECT chem_id, anchor_name, anchor_rank FROM reference_lipids", con)
    refset = dict(zip(refs.chem_id, refs.anchor_name))

    rows = []
    for block, g in d.groupby("block_id"):
        present = sorted(set(g.chem_id) & set(refset))
        if len(present) < 2 or len(g) < MIN_ROWS:
            continue
        sign = g.direction_applied.fillna(1).astype(float)
        oriented = sign * g.raw.astype(float)
        is_log = g.basis.iloc[0] == "log_difference_native_base"
        used = g.anchor_chem_id.iloc[0]
        for alt in present:
            med = np.median(g.loc[g.chem_id == alt, "raw"].astype(float))
            if is_log:
                rel = oriented - (sign.iloc[0] * med)
            else:
                if med <= 0:
                    continue
                with np.errstate(all="ignore"):
                    rel = np.log2(np.where(oriented > 0, oriented, np.nan) / med)
                rel = pd.Series(rel, index=g.index) * (1 if sign.iloc[0] > 0 else -1)
            ok = pd.Series(rel, index=g.index).notna()
            if ok.sum() < MIN_ROWS:
                continue
            rows.append(dict(
                block=block[:12], n=len(g), basis=g.basis.iloc[0],
                anchor=refset[alt], is_chosen=(alt == used),
                median_rel=float(np.nanmedian(rel)),
                rho_vs_rank=spearman(g.rank_pct_in_block.to_numpy(),
                                     pd.Series(rel, index=g.index).fillna(-1e9).to_numpy())))
    r = pd.DataFrame(rows)
    if r.empty:
        print("no block has >=2 reference lipids and >= %d rows" % MIN_ROWS)
        return 0
    print(f"blocks examined: {r.block.nunique()}  (of 28 tier-A blocks; "
          f"11 hold >1 reference lipid, most too small)\n")
    pd.set_option("display.width", 200)
    print(r.to_string(index=False, float_format=lambda v: f"{v:+.4f}"))
    print()
    print("ordering invariance -- rho(rank, re-anchored) per block:")
    for b, g in r.groupby("block"):
        print(f"  {b}  n={g.n.iloc[0]:4d}  rho range [{g.rho_vs_rank.min():+.4f}, "
              f"{g.rho_vs_rank.max():+.4f}]  median_rel spread "
              f"{g.median_rel.max()-g.median_rel.min():+.3f}")
    out = Path("results/task_1_3"); out.mkdir(parents=True, exist_ok=True)
    r.to_csv(out / "anchor_sensitivity.csv", index=False)
    print(f"\nwrote {out}/anchor_sensitivity.csv")
    return 0

if __name__ == "__main__":
    sys.exit(main())
