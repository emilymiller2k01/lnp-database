#!/usr/bin/env python3
"""
phase0_qa_scale_type.py -- does each endpoint's declared scale match its values?

WHY THIS EXISTS

  phase0_03 assigns `scale_type` from the endpoint NAME. The luminescence rule
  sets 'log_ratio', on the assumption that luminescence is reported logged. That
  is true for `log luminescence` and `luminescence_normalized`, whose values run
  about -3 to +3. It is false for `Fluc expression (RLU/mg protein), liver`,
  whose values run from 1.5 million to 37 million -- raw relative light units.

  The consequence is not cosmetic. phase0_04 treats a 'log_ratio' endpoint as
  already-logged and computes `anchor_relative` by SUBTRACTING the anchor rather
  than dividing. Applied to raw RLU that yields differences in the tens of
  millions, which then sit in the same column as values between -3 and +3. Any
  pooled analysis of that column is meaningless, and a rank-based analysis hides
  the problem completely because ranks are invariant to it.

  Names do not carry scale. Values do. This checks the declaration against the
  data and flags disagreements for a human.

HEURISTIC

  An endpoint declared 'log_ratio' should look logged: values spanning both
  signs, or a modest dynamic range. A strictly positive endpoint whose
  max/min ratio exceeds ~100 is almost certainly raw, not logged.

  Flagged endpoints are reported, never silently rewritten -- the same rule as
  everywhere else in Phase 0.

USAGE
  python phase0/phase0_qa_scale_type.py DB [--csv out.csv]
"""

from __future__ import annotations

import argparse
import sqlite3
import sys

import pandas as pd

# Two independent signals that a "log_ratio" endpoint is actually raw.
RATIO_THRESHOLD = 100.0   # strictly positive and spanning >100x: raw
MAGNITUDE_LIMIT = 50.0    # |value| above this cannot be a log of anything real
#
# The magnitude test is the one that catches `Fluc expression (RLU/mg protein),
# liver`: its values run 1.5e6 to 3.7e7, a span of only ~25x, so the ratio test
# alone misses it. But a logged quantity does not reach a million -- log10 of a
# million is 6, and e^50 already exceeds the number of atoms in the observable
# universe. Any value past ~50 is raw by construction.


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--csv", default="phase0/phase0_scale_type_review.csv")
    a = ap.parse_args()

    con = sqlite3.connect(f"file:{a.db_path}?mode=ro", uri=True)
    d = pd.read_sql("""
        SELECT e.value_name, o.scale_type, o.endpoint_class,
               COUNT(*) n, MIN(e.value) vmin, MAX(e.value) vmax,
               SUM(CASE WHEN e.value < 0 THEN 1 ELSE 0 END) n_negative
        FROM experiments e
        JOIN endpoint_ontology o ON o.value_name = e.value_name
        WHERE e.value IS NOT NULL AND o.scale_type IS NOT NULL
        GROUP BY 1,2,3""", con)

    def verdict(r):
        if r.scale_type != "log_ratio":
            return ""
        if r.n_negative > 0 and max(abs(r.vmin or 0), abs(r.vmax or 0)) <= MAGNITUDE_LIMIT:
            return ""                      # spans both signs, modest range: a log
        if max(abs(r.vmin or 0), abs(r.vmax or 0)) > MAGNITUDE_LIMIT:
            return (f"MISMATCH: declared log_ratio but |value| reaches "
                    f"{max(abs(r.vmin or 0), abs(r.vmax or 0)):,.0f} -- too large to be a log")
        if r.vmin is None or r.vmin <= 0:
            return "CHECK: non-positive minimum on a log scale"
        if r.vmax / r.vmin > RATIO_THRESHOLD:
            return (f"MISMATCH: declared log_ratio but values span "
                    f"{r.vmax / r.vmin:,.0f}x with no negatives -- looks raw")
        return ""

    d["verdict"] = d.apply(verdict, axis=1)
    bad = d[d.verdict != ""]

    print(f"endpoints with a declared scale_type: {len(d)}")
    print(f"flagged as inconsistent with their values: {len(bad)}\n")
    if len(bad):
        pd.set_option("display.width", 200)
        print(bad[["value_name", "scale_type", "n", "vmin", "vmax", "verdict"]]
              .to_string(index=False, float_format=lambda v: f"{v:,.2f}"))
        print(f"\nexperiments affected: {int(bad.n.sum()):,}")
    else:
        print("no disagreements found")

    d.to_csv(a.csv, index=False)
    print(f"\nwrote {a.csv}")
    return 1 if len(bad) else 0


if __name__ == "__main__":
    sys.exit(main())
