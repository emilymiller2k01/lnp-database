"""Why does the scale basis move the lipid-versus-study partition so far?

THE OPEN QUESTION
    Section 3.8 fits the same crossed-effects model on each scale basis and
    gets two different answers: under log2 ratio the study term is 49.5% and
    lipid identity 7.3%; under native-base log difference the study term is
    35.7% and lipid identity 40.0%. The paper reports both and declines to
    choose, on the grounds that basis is a property of the endpoint, so the
    two models are fitted on different studies and the scale change is
    confounded with a change in population.

    That is honest but it stops one step short. It says the comparison is
    confounded without saying WITH WHAT. This script says with what.

THE HYPOTHESIS BEING TESTED
    Not scale, but library design. The log2-ratio subset holds 1,986 lipids
    across 46 blocks, roughly 43 lipids per block. The log-difference subset
    holds 7,242 across 37, roughly 196. A block in which one group screened
    six hundred analogues contains a great deal of within-block chemical
    contrast; a block of a dozen rationally chosen lipids contains little. A
    variance component for lipid identity is estimated from exactly that
    contrast, so it should rise with library size whichever basis the endpoint
    happens to be recorded on.

    If that is what is happening, three things follow and each is checked:

      1. within a single basis, restricting to larger blocks should raise the
         lipid share. The basis is then constant and only the design varies.
      2. matched on blocks of comparable size, the gap between the two bases
         should narrow. The design is then held approximately fixed and only
         the basis varies.
      3. dropping one publication at a time should move the estimate within a
         basis by an amount comparable to the gap between bases, if a few
         large screens are carrying it.

    (1) and (2) are the subgroup analysis the reviewer asked for. (3) says
    whether either estimate is stable enough to be worth interpreting at all.

WHAT THIS CANNOT DO
    It cannot identify the partition. Basis remains a property of the
    endpoint, so no reweighting makes the two subsets the same studies. The
    claim it can support is narrower and is the one Section 3.8 needs: that
    the difference between the bases is accounted for by what each subset
    screened, rather than by the scale on which it was recorded.

    $PY -m analysis.task_2_3_variance_subgroups
    $PY -m analysis.task_2_3_variance_subgroups --skip-lopo
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from analysis.task_1_4_variance import load, variance_components  # noqa: E402
from lnp_bench import data  # noqa: E402

# Block-size strata, in distinct lipids per block. Chosen before any fit, and
# spanning the range both bases occupy so neither is defined out of existence.
STRATA = [(2, 10_000), (8, 10_000), (25, 10_000), (50, 10_000), (100, 10_000)]
# The matched window: block sizes both bases actually populate.
MATCHED = (8, 100)


def _append(path: Path, rec: dict | list[dict]) -> None:
    """Write incrementally. The REML fits are slow and a job that dies at the
    last stratum should still leave every earlier one on disk."""
    df = pd.DataFrame(rec if isinstance(rec, list) else [rec])
    df.to_csv(path, mode="a", header=not path.exists(), index=False)


def block_profile(d: pd.DataFrame) -> pd.DataFrame:
    """What each basis actually contains, before any model is fitted.

    This table is half the answer on its own: if the two subsets differ by a
    factor of five in lipids per block, a difference in the lipid variance
    component is what any correctly specified model should report.
    """
    recs = []
    for basis, sub in d.groupby("basis"):
        per_block = sub.groupby("block_id").agg(
            lipids=("chem_id", "nunique"), rows=("y", "size"),
            sd_within=("y", "std"), mean=("y", "mean"))
        recs.append(dict(
            basis=basis, rows=len(sub), blocks=len(per_block),
            lipids=sub.chem_id.nunique(),
            publications=sub.publication_id.nunique(),
            lipids_per_block_median=float(per_block.lipids.median()),
            lipids_per_block_mean=float(per_block.lipids.mean()),
            lipids_per_block_max=int(per_block.lipids.max()),
            blocks_ge_50_lipids=int((per_block.lipids >= 50).sum()),
            frac_rows_in_blocks_ge_50=float(
                per_block.loc[per_block.lipids >= 50, "rows"].sum() / len(sub)),
            median_within_block_sd=float(per_block.sd_within.median()),
            between_block_sd=float(per_block["mean"].std()),
            # the ratio the decomposition is essentially estimating
            within_over_between=float(per_block.sd_within.median()
                                      / max(per_block["mean"].std(), 1e-9)),
        ))
    return pd.DataFrame(recs)


def endpoint_profile(d: pd.DataFrame) -> pd.DataFrame:
    """What each basis is made of, endpoint by endpoint.

    WHY THIS SETTLES MORE THAN IT LOOKS LIKE IT SHOULD

    The two bases are not two different scales. anchor_relative is log2 of the
    ratio to the anchor when the endpoint is linear, and a difference of
    already-logarithmic values when it is not --- and a difference of logs in
    base b IS log2 of the same ratio, divided by log2(b). The two bases
    therefore differ by a multiplicative constant, and a variance PROPORTION
    is invariant to multiplying the response by a constant.

    So the scale cannot be what moves the partition from 7.3%/49.5% to
    40.0%/35.7%. Only the population can. The one caveat is that b is not
    recorded and need not be the same for every endpoint: if it differs
    between blocks, the constant differs between blocks, which rescales blocks
    relative to one another and inflates the between-block term. That is a
    units defect rather than a scale effect, and this table is what shows
    whether it is present --- a basis drawing on many endpoints of widely
    different spread is where to expect it.
    """
    recs = []
    for (basis, endpoint), sub in d.groupby(["basis", "endpoint_class"]):
        recs.append(dict(
            basis=basis, endpoint_class=endpoint, rows=len(sub),
            blocks=sub.block_id.nunique(), lipids=sub.chem_id.nunique(),
            publications=sub.publication_id.nunique(),
            y_sd=float(sub.y.std()),
            y_p05=float(sub.y.quantile(0.05)),
            y_p95=float(sub.y.quantile(0.95)),
            median_within_block_sd=float(
                sub.groupby("block_id").y.std().median()),
        ))
    return pd.DataFrame(recs).sort_values(["basis", "rows"], ascending=[True, False])


def recurrence_profile(d: pd.DataFrame) -> pd.DataFrame:
    """How many lipids were measured in more than one block, per basis.

    THIS IS THE IDENTIFICATION CONDITION, AND IT IS SHARPER THAN BLOCK SIZE.

    A crossed random effect for chem_id asks how much of the variance is
    attributable to the molecule once the block is accounted for. A lipid that
    appears in exactly one block cannot answer it: its effect and that block's
    residual spread enter the likelihood the same way, so it contributes to
    separating the two terms only through the block mean it helps define.
    The lipid component is estimated from lipids that RECUR.

    If the two bases differ sharply in recurrence, their lipid components are
    estimated from different amounts of evidence, and the gap between them is
    a statement about how the two literatures were assembled rather than about
    the scale their endpoints were recorded on.
    """
    recs = []
    for basis, sub in d.groupby("basis"):
        per_lipid = sub.groupby("chem_id").block_id.nunique()
        recurring = set(per_lipid[per_lipid >= 2].index)
        rows_recurring = sub.chem_id.isin(recurring)
        recs.append(dict(
            basis=basis, lipids=len(per_lipid),
            lipids_in_one_block=int((per_lipid == 1).sum()),
            lipids_recurring=len(recurring),
            frac_lipids_recurring=float(len(recurring) / len(per_lipid)),
            frac_rows_recurring=float(rows_recurring.mean()),
            blocks_per_lipid_mean=float(per_lipid.mean()),
            blocks_per_lipid_max=int(per_lipid.max()),
        ))
    return pd.DataFrame(recs)


def recurrent_only_fits(d: pd.DataFrame, out: Path) -> pd.DataFrame:
    """Refit on the lipids that recur, where the lipid term is identified.

    Restricting to recurring lipids discards most of the rows and is not a
    better estimate of the same thing -- it is an estimate on a different and
    much smaller population. It is reported because it is the subset on which
    the lipid-versus-study contrast is actually estimable, and because if the
    two bases agree here while disagreeing on the full subsets, the
    disagreement is about what each contains rather than about scale.
    """
    path = out / "variance_recurrent_lipids.csv"
    recs = []
    for basis, sub in d.groupby("basis"):
        per_lipid = sub.groupby("chem_id").block_id.nunique()
        keep = per_lipid[per_lipid >= 2].index
        s = sub[sub.chem_id.isin(keep)]
        if s.block_id.nunique() < 3 or len(s) < 100:
            print(f"  {basis:28s} recurring-only too small "
                  f"({len(s)} rows) -- skipped", flush=True)
            continue
        try:
            r = variance_components(s, basis)
        except Exception as e:
            r = dict(basis=basis, n=len(s), converged=False,
                     error=f"{type(e).__name__}: {e}")
        r.update(subset="lipids appearing in >=2 blocks",
                 frac_rows_kept=float(len(s) / len(sub)))
        recs.append(r)
        _append(path, r)
        print(f"  {basis:28s} recurring only  n={r.get('n', 0):6d} "
              f"({r['frac_rows_kept']*100:.0f}% of rows) "
              f"chem={r.get('pct_chem', float('nan')):5.1f}% "
              f"block={r.get('pct_block', float('nan')):5.1f}%", flush=True)
    return pd.DataFrame(recs)


def strata_fits(d: pd.DataFrame, out: Path) -> pd.DataFrame:
    """Refit within each basis, restricted to progressively larger blocks."""
    path = out / "variance_by_block_size.csv"
    recs = []
    for basis, sub in d.groupby("basis"):
        per_block = sub.groupby("block_id").chem_id.nunique()
        for lo, hi in STRATA:
            keep = per_block[(per_block >= lo) & (per_block <= hi)].index
            s = sub[sub.block_id.isin(keep)]
            if s.block_id.nunique() < 3 or len(s) < 100:
                print(f"  {basis:28s} blocks>={lo:<4d} too small "
                      f"({s.block_id.nunique()} blocks, {len(s)} rows) -- skipped",
                      flush=True)
                continue
            try:
                r = variance_components(s, basis)
            except Exception as e:                      # a stratum may not converge
                r = dict(basis=basis, n=len(s), converged=False,
                         error=f"{type(e).__name__}: {e}")
            r.update(stratum=f"blocks with >={lo} lipids", min_lipids=lo)
            recs.append(r)
            _append(path, r)
            print(f"  {basis:28s} blocks>={lo:<4d} n={r.get('n', 0):6d} "
                  f"chem={r.get('pct_chem', float('nan')):5.1f}% "
                  f"block={r.get('pct_block', float('nan')):5.1f}%", flush=True)
    return pd.DataFrame(recs)


def matched_fit(d: pd.DataFrame, out: Path) -> pd.DataFrame:
    """Both bases restricted to the same window of block sizes.

    This is the closest thing to holding library design fixed that these data
    permit. It is not a matched design: the studies are still different, the
    endpoints are still different, and only the gross size of each screen has
    been equalised.
    """
    path = out / "variance_matched_block_size.csv"
    lo, hi = MATCHED
    recs = []
    for basis, sub in d.groupby("basis"):
        per_block = sub.groupby("block_id").chem_id.nunique()
        keep = per_block[(per_block >= lo) & (per_block <= hi)].index
        s = sub[sub.block_id.isin(keep)]
        if s.block_id.nunique() < 3:
            continue
        try:
            r = variance_components(s, basis)
        except Exception as e:
            r = dict(basis=basis, n=len(s), converged=False,
                     error=f"{type(e).__name__}: {e}")
        r.update(window=f"{lo}-{hi} lipids per block")
        recs.append(r)
        _append(path, r)
        print(f"  {basis:28s} matched {lo}-{hi}  n={r.get('n', 0):6d} "
              f"chem={r.get('pct_chem', float('nan')):5.1f}% "
              f"block={r.get('pct_block', float('nan')):5.1f}%", flush=True)
    return pd.DataFrame(recs)


def lopo_fits(d: pd.DataFrame, out: Path) -> pd.DataFrame:
    """Drop one publication at a time, within each basis.

    The spread of the estimate across these refits is the right yardstick for
    the gap between the bases. If dropping a single study moves the lipid
    share by thirty points, the two bases disagreeing by thirty-three is not a
    fact about scale.
    """
    path = out / "variance_leave_one_publication_out.csv"
    recs = []
    for basis, sub in d.groupby("basis"):
        for pub in sorted(sub.publication_id.dropna().unique()):
            s = sub[sub.publication_id != pub]
            if s.block_id.nunique() < 3 or s.chem_id.nunique() < 20:
                continue
            try:
                r = variance_components(s, basis)
            except Exception as e:
                r = dict(basis=basis, n=len(s), converged=False,
                         error=f"{type(e).__name__}: {e}")
            r.update(dropped_publication=str(pub),
                     dropped_rows=int((sub.publication_id == pub).sum()))
            recs.append(r)
            _append(path, r)
            print(f"  {basis:28s} -{str(pub)[:18]:20s} "
                  f"chem={r.get('pct_chem', float('nan')):5.1f}% "
                  f"block={r.get('pct_block', float('nan')):5.1f}%", flush=True)
    return pd.DataFrame(recs)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=data.DEFAULT_DB)
    ap.add_argument("--out-dir", default="results/task_2_3_variance_subgroups")
    ap.add_argument("--endpoint-class", default=None)
    ap.add_argument("--recurrence-only", action="store_true",
                    help="run only the recurrence profile and the refit on "
                         "recurring lipids (cheap; the rest is not)")
    ap.add_argument("--skip-lopo", action="store_true",
                    help="skip the leave-one-publication-out refits, which are "
                         "the expensive part")
    a = ap.parse_args(argv)

    data.verify(a.db)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    d = load(a.db).dropna(subset=["y", "basis"])
    if a.endpoint_class:
        d = d[d.endpoint_class == a.endpoint_class]

    print("=" * 72)
    print("WHAT EACH BASIS CONTAINS")
    print("=" * 72)
    prof = block_profile(d)
    prof.to_csv(out / "basis_profile.csv", index=False)
    print(prof.to_string(index=False))

    print("\n" + "=" * 72)
    print("WHAT EACH BASIS IS MADE OF, ENDPOINT BY ENDPOINT")
    print("=" * 72)
    ep = endpoint_profile(d)
    ep.to_csv(out / "endpoint_profile.csv", index=False)
    print(ep.to_string(index=False))

    print("\n" + "=" * 72)
    print("LIPID RECURRENCE -- the condition under which the lipid term is "
          "identified")
    print("=" * 72)
    rec = recurrence_profile(d)
    rec.to_csv(out / "recurrence_profile.csv", index=False)
    print(rec.to_string(index=False))

    print("\n" + "=" * 72)
    print("REFIT ON RECURRING LIPIDS ONLY")
    print("=" * 72)
    recurrent_only_fits(d, out)

    if a.recurrence_only:
        print(f"\nwrote {out}/  (recurrence only)")
        return 0

    print("\n" + "=" * 72)
    print("VARIANCE COMPONENTS BY BLOCK SIZE, WITHIN EACH BASIS")
    print("=" * 72)
    strata_fits(d, out)

    print("\n" + "=" * 72)
    print(f"MATCHED ON BLOCK SIZE ({MATCHED[0]}-{MATCHED[1]} lipids per block)")
    print("=" * 72)
    matched_fit(d, out)

    if not a.skip_lopo:
        print("\n" + "=" * 72)
        print("LEAVE ONE PUBLICATION OUT, WITHIN EACH BASIS")
        print("=" * 72)
        lopo_fits(d, out)

    print(f"\nwrote {out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
