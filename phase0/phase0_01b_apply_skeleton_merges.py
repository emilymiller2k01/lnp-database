#!/usr/bin/env python3
"""
phase0_01b_apply_skeleton_merges.py  --  apply reviewed skeleton-level merges.

Step 1 collapses lipids sharing a FULL InChIKey automatically (same constitution
AND same stereochemistry -- safe). Lipids sharing only the 14-character skeleton
differ in stereochemistry or isotopes, which for ionizable lipids can change
pKa, packing and potency, so those are never merged automatically.

This script applies the decisions you recorded in the review CSV: rows whose
decision_merge_yes_no is yes have their chem_ids collapsed to the lowest one.
Rows left blank or marked no are untouched.

BEFORE RUNNING THIS, RE-RUN STEP 4. Merging changes chem_id, which changes
block composition, tier assignment and the grouped_chem split. Order is:
  01b --write  ->  02 --propose/--load (anchors may merge too)  ->  04 --write

--classify FILLS THE DECISIONS FOR YOU, using the stereo-annotation test:

  An InChIKey's second block is 'UHFFFAOYSA' exactly when the record carries NO
  stereochemistry. So within a skeleton group:

    one 'UHFFFAOYSA' + exactly one stereo-specified key
        -> the same molecule, recorded once with stereo and once without.
           MERGE. (e.g. Cholesterol, DSPC, DPPC, DODAP, BP-* codes in LNPDB
           matched against named benchmarks.)

    two or more DIFFERENT stereo-specified keys, none unspecified
        -> genuinely different stereoisomers. DO NOT MERGE. These are cis/trans
           pairs the libraries were built to explore: Lee_unsat_dendrimer_4A3-4T
           is the all-trans tail, -4C the all-cis; A4_B4_C5 vs A4_B5_C5 likewise.
           Collapsing them would erase the exact variable under study.

    unspecified + several stereo-specified
        -> AMBIGUOUS, left blank. The unannotated record could be any of them,
           so guessing would invent a fact. Two groups fall here (DLin-KC2-DMA
           and DODMA); resolve by checking the source papers.

  On the current database this decides 187 of 189 groups: 22 merge, 165 do not.

USAGE:
  python phase0_01b_apply_skeleton_merges.py DB CSV --classify   # fill decisions
  python phase0_01b_apply_skeleton_merges.py DB CSV              # dry run
  python phase0_01b_apply_skeleton_merges.py DB CSV --write      # apply
"""

import argparse
import csv
import sqlite3

YES = {"y", "yes", "1", "true", "merge"}
NO_STEREO = "UHFFFAOYSA"   # InChIKey block 2 when no stereochemistry is recorded


def classify(con, rows):
    """Fill decision_merge_yes_no from the stereo-annotation test. Returns counts."""
    counts = {"yes": 0, "no": 0, "ambiguous": 0}
    for r in rows:
        cids = [int(x) for x in r["chem_ids"].split(";") if x.strip()]
        q = con.execute(
            f"SELECT lipid_id, inchi_key FROM lipids WHERE lipid_id IN ({','.join('?'*len(cids))})",
            cids).fetchall()
        flat = [(l, k) for l, k in q if k]
        unspecified = [l for l, k in flat if NO_STEREO in k]
        specified = [l for l, k in flat if NO_STEREO not in k]

        if unspecified and len(specified) == 1:
            r["decision_merge_yes_no"] = "yes"
            r["reason"] = "same molecule: one record lacks stereochemistry"
            counts["yes"] += 1
        elif unspecified and len(specified) > 1:
            r["decision_merge_yes_no"] = ""
            r["reason"] = ("AMBIGUOUS: unannotated record could be any of "
                           f"{len(specified)} stereoisomers - check source papers")
            counts["ambiguous"] += 1
        elif not unspecified and len(specified) > 1:
            r["decision_merge_yes_no"] = "no"
            r["reason"] = "distinct stereoisomers (e.g. cis/trans tails) - keep separate"
            counts["no"] += 1
        else:
            r["decision_merge_yes_no"] = "yes"
            r["reason"] = "all records unannotated and identical"
            counts["yes"] += 1
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("review_csv")
    ap.add_argument("--classify", action="store_true",
                    help="fill decisions using the stereo-annotation test, then stop")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()

    with open(args.review_csv) as fh:
        rows = list(csv.DictReader(fh))

    if args.classify:
        con = sqlite3.connect(f"file:{args.db_path}?mode=ro", uri=True)
        counts = classify(con, rows)
        con.close()
        fields = list(rows[0].keys())
        if "reason" not in fields:
            fields.append("reason")
        with open(args.review_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(rows)
        print(f"classified {len(rows)} groups -> {args.review_csv}")
        print(f"  merge:     {counts['yes']}")
        print(f"  keep separate: {counts['no']}")
        print(f"  ambiguous (left blank, needs you): {counts['ambiguous']}")
        for r in rows:
            if r.get("reason", "").startswith("AMBIGUOUS"):
                print(f"    {r['skeleton_inchikey']}  {r['names'][:70]}")
        print("\nReview the 'reason' column, then re-run with --write.")
        return

    decided = [r for r in rows if r.get("decision_merge_yes_no", "").strip().lower() in YES]
    blank = sum(1 for r in rows
                if not r.get("decision_merge_yes_no", "").strip())
    print(f"review file: {len(rows)} groups  |  merge=yes: {len(decided)}  "
          f"|  undecided/blank: {blank}  |  explicit no: {len(rows)-len(decided)-blank}")

    if not decided:
        print("\nNothing marked for merging. Set decision_merge_yes_no=yes on the "
              "groups you want collapsed, then re-run.")
        return

    con = sqlite3.connect(args.db_path)
    remap = {}          # old chem_id -> surviving chem_id
    for r in decided:
        cids = sorted(int(x) for x in r["chem_ids"].split(";") if x.strip())
        if len(cids) < 2:
            continue
        # Prefer a stereo-specified record as the survivor. chem_id is only a
        # join key and carries no annotation itself, but keying a group on its
        # best-described member keeps downstream tables readable -- otherwise an
        # anchor can end up labelled with a supplier code like 'BP-25707'
        # instead of 'DODMA'.
        keys = dict(con.execute(
            f"SELECT lipid_id, inchi_key FROM lipids WHERE lipid_id IN ({','.join('?'*len(cids))})",
            cids))
        specified = [c for c in cids if keys.get(c) and NO_STEREO not in keys[c]]
        keep = min(specified) if specified else cids[0]
        for c in cids:
            if c != keep:
                remap[c] = keep

    print(f"chem_ids to be remapped: {len(remap)}")
    affected = con.execute(
        f"""SELECT COUNT(*) FROM lipids WHERE chem_id IN ({','.join('?'*len(remap))})""",
        list(remap)).fetchone()[0]
    print(f"lipid rows affected: {affected}")

    before = con.execute("SELECT COUNT(DISTINCT chem_id) FROM lipids").fetchone()[0]
    print(f"entities before: {before:,}  ->  after: {before - len(remap):,}")

    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        con.close()
        return

    con.executemany("UPDATE lipids SET chem_id=? WHERE chem_id=?",
                    [(new, old) for old, new in remap.items()])
    con.commit()
    after = con.execute("SELECT COUNT(DISTINCT chem_id) FROM lipids").fetchone()[0]
    print(f"\napplied. distinct chem_id now: {after:,}")
    print("NOW RE-RUN step 4 (and step 2 if any anchor was merged) -- "
          "blocks, tiers and grouped_chem splits are derived from chem_id.")
    con.close()


if __name__ == "__main__":
    main()
