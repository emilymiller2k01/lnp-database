#!/usr/bin/env python3
"""
phase0_04_comparability.py  --  Phase 0, step 4: comparability layer + frozen splits.

WHAT IT BUILDS
  experiment_standardised   one row per valued experiment, carrying the block it
                            belongs to, its comparability tier, and the two
                            cross-comparable response variables.
  benchmark_splits          frozen evaluation folds (table already exists in the
                            schema but was never populated).

THE BLOCK
  An assay block is (publication_id, value_name, model_type_clean, cargo_class):
  the finest unit within which two lipids were measured the same way. Tiers:

    A  contains a reference lipid and at least one other  -> log2_vs_anchor usable
    B  >= 8 lipids, no reference lipid                    -> rank only
    C  2-7 lipids, no reference lipid                     -> weak, excluded by default
    D  one lipid                                          -> dose/time series, not a contrast

DIRECTION
  Every response is oriented so that HIGHER MEANS BETTER DELIVERY, using
  endpoint_ontology.higher_is_better. Silencing, ED50, viral load and CFU are
  flipped. Rows whose endpoint has an unknown direction are standardised but
  flagged (direction_applied IS NULL) and should be excluded from pooled work.

TWO SPLIT TASKS, BECAUSE THEY TEST DIFFERENT THINGS
  The plan asked for "leave-one-publication-out folds grouped on chem_id".
  Those two constraints are in tension and cannot both hold: anchor lipids are
  deliberately shared BETWEEN publications, so holding out a publication
  necessarily leaves some of its molecules in the training set. Rather than
  silently pick one, both tasks are written:

    loso_publication  test = one whole publication. Measures generalisation to
                      a NEW STUDY. Shared lipids across the boundary are the
                      point, not a leak -- that is how the scales connect.
    grouped_chem      test = a set of chem_ids held out entirely, so no
                      structure appears in both sides. Measures generalisation
                      to a NEW MOLECULE. This is the one that answers the
                      Wallach and Heifets memorisation critique.

  Paper 1's leakage demonstration needs both, plus a random split as the
  inflated baseline. Reporting only one would answer only half the question.

USAGE:
  python phase0_04_comparability.py DB [--write] [--seed 20260928]
"""

import argparse
import hashlib
import math
import sqlite3
import statistics
from collections import defaultdict

SCHEMA = """
CREATE TABLE IF NOT EXISTS experiment_standardised (
    experiment_id      INTEGER PRIMARY KEY REFERENCES experiments(experiment_id),
    block_id           TEXT NOT NULL,
    comparability_tier TEXT NOT NULL,
    endpoint_class     TEXT,
    chem_id            INTEGER,
    n_lipids_in_block  INTEGER,
    direction_applied  INTEGER,   -- 1 kept, -1 flipped, NULL unknown direction
    rank_pct_in_block  REAL,      -- 0..1, higher = better delivery
    z_in_block         REAL,
    anchor_relative    REAL,      -- tier A only; oriented so higher = better
    anchor_relative_basis TEXT,   -- how it was computed (see below)
    anchor_chem_id     INTEGER,
    anchor_kind        TEXT       -- 'benchmark' | 'recurrent'
);
CREATE INDEX IF NOT EXISTS idx_std_block ON experiment_standardised(block_id);
CREATE INDEX IF NOT EXISTS idx_std_tier  ON experiment_standardised(comparability_tier);
CREATE INDEX IF NOT EXISTS idx_std_chem  ON experiment_standardised(chem_id);
"""


def block_key(pub, vname, model, cargo):
    raw = f"{pub}|{vname}|{model}|{cargo}"
    return hashlib.sha1(raw.encode()).hexdigest()[:16]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--seed", type=int, default=20260928)
    args = ap.parse_args()

    con = sqlite3.connect(args.db_path)

    anchors = {r[0] for r in con.execute("SELECT chem_id FROM reference_lipids")} \
        if con.execute("SELECT name FROM sqlite_master WHERE name='reference_lipids'").fetchone() \
        else set()
    print(f"reference lipids loaded: {len(anchors)}"
          + ("  (none -- tier A will be empty; run step 2 first)" if not anchors else ""))

    # TWO-LEVEL ANCHORS.
    #
    # Equating does not require a famous lipid, only the SAME STRUCTURE in two
    # blocks. Restricting anchors to the 15 curated benchmarks left tier A at
    # 29.5% of experiments, while the lipids that would bridge the most blocks
    # turned out to be combinatorial library members recurring across four
    # blocks each -- perfectly good bridges that the benchmark-only rule threw
    # away.
    #
    # So: curated benchmarks stay PREFERRED, because "4x better than MC3" is
    # interpretable in a way "4x better than AGILE_3CR_A17_C4_B2" is not. Any
    # lipid recurring in >= MIN_ANCHOR_BLOCKS blocks is accepted as a fallback.
    # anchor_kind records which was used, so the two can be reported separately
    # and a reader can discount the weaker kind.
    #
    # Threshold of 3 rather than 2: it costs about 4 percentage points of
    # coverage and buys an anchor whose median rests on three independent
    # blocks instead of a single pairwise bridge.
    #
    # The caveat to state in the paper: a library member recurs because one
    # aggregator reused a library, not because the field independently adopted
    # it. That is a weaker kind of common item than a true benchmark.
    MIN_ANCHOR_BLOCKS = 3

    direction = dict(con.execute(
        "SELECT value_name, higher_is_better FROM endpoint_ontology")) \
        if con.execute("SELECT name FROM sqlite_master WHERE name='endpoint_ontology'").fetchone() \
        else {}
    eclass = dict(con.execute("SELECT value_name, endpoint_class FROM endpoint_ontology")) \
        if direction else {}
    scale = dict(con.execute("SELECT value_name, scale_type FROM endpoint_ontology")) \
        if direction else {}
    print(f"endpoint ontology entries: {len(direction)}")

    # Endpoints that re-encode another endpoint of the same measurement are
    # excluded here rather than deleted upstream: they stay in `experiments`
    # so every row remains traceable to its source file, but including them
    # would double-count the measurement and leak across a study split.
    redundant = {r[0] for r in con.execute(
        "SELECT value_name FROM endpoint_ontology WHERE redundant_with IS NOT NULL")} \
        if direction else set()
    if redundant:
        print(f"excluded as redundant re-encodings: {sorted(redundant)}")

    # The study key is normally publication_id, but some sources are loaded
    # without a publication link (iPhos: 1,716 valued experiments). Dropping
    # them would silently lose a whole screen, so fall back to the source
    # dataset, which identifies the study just as well for blocking purposes.
    rows = con.execute("""
        SELECT e.experiment_id,
               COALESCE(CAST(e.publication_id AS TEXT), 'src:' || e.source_dataset) AS study_key,
               e.value_name,
               COALESCE(e.model_type_clean,''), COALESCE(e.cargo_class,''),
               e.value, l.chem_id, f.source_dataset, f.ionizable_lipid_id
        FROM experiments e
        JOIN formulations f ON f.formulation_id = e.formulation_id
        JOIN lipids l       ON l.lipid_id = f.ionizable_lipid_id
        WHERE e.value IS NOT NULL
          AND (e.publication_id IS NOT NULL OR e.source_dataset IS NOT NULL)
    """).fetchall()
    print(f"valued experiments with a resolvable ionizable lipid: {len(rows):,}")

    rows = [r for r in rows if r[2] not in redundant]
    print(f"after excluding redundant endpoints: {len(rows):,}")

    # Lipids withheld by phase0_05_exclusions.py (ambiguous upstream labels).
    # They remain in `lipids` and `experiments`; only the modelling layer skips them.
    # Corrections from phase0_06_corrections.py: formulations from a given
    # source are read against the corrected lipid. Applied before blocking so
    # the repointed rows group with the right molecule -- which is what closes
    # the grouped_chem leak, not just tidies the label.
    corrections = {}
    if con.execute("SELECT name FROM sqlite_master WHERE name='lipid_corrections'").fetchone():
        corrections = {(r[0], r[1]): r[2] for r in con.execute(
            "SELECT source_dataset, wrong_lipid_id, correct_chem_id FROM lipid_corrections")}
    if corrections:
        fixed = 0
        for i, r in enumerate(rows):
            new = corrections.get((r[7], r[8]))
            if new is not None and new != r[6]:
                rows[i] = r[:6] + (new,) + r[7:]
                fixed += 1
        print(f"applied {len(corrections)} structure corrections: {fixed:,} rows repointed")

    # Keyed on (formulation source, lipid_id): the ambiguity belongs to one
    # source's label, so another source's record of the same molecule stands.
    excluded = {(r[0], r[1]) for r in con.execute(
        "SELECT source_dataset, lipid_id FROM excluded_lipids")} \
        if con.execute("SELECT name FROM sqlite_master WHERE name='excluded_lipids'").fetchone() \
        else set()
    if excluded:
        before = len(rows)
        rows = [r for r in rows if (r[7], r[8]) not in excluded]
        print(f"after excluding {len(excluded)} ambiguous (source, lipid) pairs: "
              f"{len(rows):,} ({before - len(rows):,} withheld)")

    blocks = defaultdict(list)
    for eid, pub, vname, model, cargo, val, chem, _fsrc, _lid in rows:
        blocks[block_key(pub, vname, model, cargo)].append((eid, vname, val, chem))

    block_count = defaultdict(set)
    for bid, members in blocks.items():
        for _, _, _, c in members:
            block_count[c].add(bid)
    recurrent = {c for c, bs in block_count.items() if len(bs) >= MIN_ANCHOR_BLOCKS}
    print(f"recurrent anchors (in >= {MIN_ANCHOR_BLOCKS} blocks): {len(recurrent):,}")

    out, tier_counts, tier_exp = [], defaultdict(int), defaultdict(int)
    for bid, members in blocks.items():
        chems = {c for _, _, _, c in members}
        n_lip = len(chems)
        present = chems & anchors                 # curated benchmarks
        present_rec = chems & recurrent            # recurring lipids
        if (present or present_rec) and n_lip >= 2:
            tier = "A"
        elif n_lip >= 8:
            tier = "B"
        elif n_lip >= 2:
            tier = "C"
        else:
            tier = "D"
        tier_counts[tier] += 1
        tier_exp[tier] += len(members)

        vname = members[0][1]
        hib = direction.get(vname)
        sign = 1 if hib == 1 else (-1 if hib == 0 else None)
        raw_vals = [v for _, _, v, _ in members]
        vals = [sign * v if sign else v for v in raw_vals]

        # rank within block, ties averaged, mapped to 0..1
        order = sorted(range(len(vals)), key=lambda i: vals[i])
        ranks = [0.0] * len(vals)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            avg = (i + j) / 2.0
            for k in range(i, j + 1):
                ranks[order[k]] = avg
            i = j + 1
        denom = max(len(vals) - 1, 1)
        rank_pct = [r / denom for r in ranks]

        mu = statistics.fmean(vals)
        sd = statistics.pstdev(vals) if len(vals) > 1 else 0.0
        zs = [((v - mu) / sd if sd > 0 else 0.0) for v in vals]

        # Only tier A gets an anchor recorded. A single-lipid (tier D) block can
        # contain a reference lipid and nothing else; setting anchor_chem_id there
        # would imply a contrast that does not exist, and inflates any query that
        # counts anchored rows.
        if tier != "A":
            anchor_chem, anchor_kind = None, None
        elif present:
            anchor_chem, anchor_kind = min(present), "benchmark"
        else:
            # most widely recurring first; chem_id breaks ties deterministically
            anchor_chem = max(sorted(present_rec), key=lambda c: len(block_count[c]))
            anchor_kind = "recurrent"
        # The anchor-relative quantity is computed from RAW values, with the
        # direction sign applied afterwards. Computing it from direction-flipped
        # values is wrong twice over: a ratio on a negated scale is meaningless,
        # and every flipped endpoint (silencing, ED50) becomes negative, so a
        # ">0" guard silently rejects all of them.
        anchor_med = None
        if anchor_chem is not None:
            av = [v for v, (_, _, _, c) in zip(raw_vals, members) if c == anchor_chem]
            if av:
                anchor_med = statistics.median(av)

        # An endpoint already on a log scale must be DIFFERENCED, not divided:
        # log(v) - log(a) is the log-ratio. Its base is whatever the source used
        # and is not recorded, so the basis is labelled rather than assumed to
        # be base 2.
        is_log = scale.get(vname) == "log_ratio"

        for idx, (eid, vn, _raw, chem) in enumerate(members):
            rel, basis = None, None
            if tier == "A" and anchor_med is not None:
                if is_log:
                    rel, basis = raw_vals[idx] - anchor_med, "log_difference_native_base"
                elif anchor_med > 0 and raw_vals[idx] > 0:
                    rel, basis = math.log2(raw_vals[idx] / anchor_med), "log2_ratio"
                if rel is not None and sign == -1:
                    rel = -rel
            out.append((eid, bid, tier, eclass.get(vn), chem, n_lip, sign,
                        rank_pct[idx], zs[idx], rel, basis, anchor_chem,
                        anchor_kind))

    total = sum(tier_exp.values())
    print("\n  tier  blocks  experiments   share")
    for t in "ABCD":
        print(f"  {t}    {tier_counts[t]:6d} {tier_exp[t]:12,d}  {100*tier_exp[t]/total:6.1f}%")
    usable = tier_exp['A'] + tier_exp['B']
    print(f"  A+B usable for cross-lipid comparison: {usable:,} ({100*usable/total:.1f}%)")

    unknown = sum(1 for r in out if r[6] is None)
    print(f"  rows with unknown endpoint direction (excluded from pooled work): {unknown:,}")

    # ---- splits -------------------------------------------------------------
    import random
    rng = random.Random(args.seed)
    pub_of = {eid: pub for eid, pub, *_ in rows}

    core = [r for r in out if r[2] in ("A", "B")]
    split_rows = []
    for r in core:
        eid = r[0]
        split_rows.append((eid, "loso_publication", r[3] or "", f"pub_{pub_of[eid]}", r[4]))

    chems = sorted({r[4] for r in core if r[4] is not None})
    rng.shuffle(chems)
    n = len(chems)
    assign = {}
    for i, c in enumerate(chems):
        assign[c] = "train" if i < 0.7 * n else ("val" if i < 0.85 * n else "test")
    for r in core:
        if r[4] is not None:
            split_rows.append((r[0], "grouped_chem", r[3] or "", assign[r[4]], r[4]))

    print(f"\nsplits: loso_publication over {len({pub_of[r[0]] for r in core})} publications; "
          f"grouped_chem over {n:,} chem_ids "
          f"(train/val/test = {sum(1 for v in assign.values() if v=='train'):,}/"
          f"{sum(1 for v in assign.values() if v=='val'):,}/"
          f"{sum(1 for v in assign.values() if v=='test'):,})")

    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        return

    # columns changed shape, so rebuild rather than ALTER piecemeal
    con.execute("DROP TABLE IF EXISTS experiment_standardised")
    con.executescript(SCHEMA)
    con.executemany("""INSERT INTO experiment_standardised
        (experiment_id, block_id, comparability_tier, endpoint_class, chem_id,
         n_lipids_in_block, direction_applied, rank_pct_in_block, z_in_block,
         anchor_relative, anchor_relative_basis, anchor_chem_id, anchor_kind)
        VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)""", out)
    con.execute("DELETE FROM benchmark_splits WHERE task IN ('loso_publication','grouped_chem')")
    con.executemany("""INSERT OR REPLACE INTO benchmark_splits
        (experiment_id, task, label, split, group_key) VALUES (?,?,?,?,?)""", split_rows)
    con.commit()
    print(f"\nexperiment_standardised: "
          f"{con.execute('SELECT COUNT(*) FROM experiment_standardised').fetchone()[0]:,} rows")
    print(f"benchmark_splits:        "
          f"{con.execute('SELECT COUNT(*) FROM benchmark_splits').fetchone()[0]:,} rows")
    print(f"seed={args.seed}  -- record this with the database revision and git commit")
    con.close()


if __name__ == "__main__":
    main()
