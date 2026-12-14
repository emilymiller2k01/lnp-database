#!/usr/bin/env python3
"""
phase0_01_resolve_identity.py  --  Phase 0, step 1: chemical identity resolution.

WHY THIS EXISTS:
  The database deliberately flags cross-source duplicates rather than merging
  them (design principle 4), because a wrong merge is harder to detect than an
  unresolved duplicate. That is the right call for a published resource, but it
  means `lipid_id` is NOT a safe grouping key for modelling: the same molecule
  can hold several lipid_ids, so a benchmark split grouped on lipid_id would
  place the same structure in both train and test -- exactly the leakage the
  paper cites Wallach and Heifets to warn against.

  This script supplies the resolution policy the paper says downstream users
  must provide. It does not alter any existing column or row; it adds two new
  columns and leaves the source-local lipid_id untouched.

WHAT IT ADDS:
  lipids.chem_id            resolved chemical entity -- the cross-study join key.
                            Equal to MIN(lipid_id) over a full-InChIKey group.
  lipids.skeleton_inchikey  first InChIKey block (stereochemistry/isotope
                            invariant), for near-identity lookups.

RESOLUTION POLICY (deliberately conservative):
  - Full InChIKey match  -> collapsed automatically to one chem_id.
  - Skeleton-only match  -> NOT collapsed. Stereochemistry can matter for
                            ionizable lipids, so these are written to a review
                            CSV for a human decision, per the plan's
                            "document rather than automate".
  - No InChIKey at all   -> chem_id = lipid_id (stands alone).

  InChIKeys missing from the source data are regenerated with RDKit from
  canonical_smiles (falling back to smiles) before grouping, so that lipids
  are not left isolated merely for lack of a key.

USAGE:
  # dry run: reports what would change, writes nothing
  python phase0_01_resolve_identity.py /scratch/em3g20/lnp_data/lnp_phase0.db

  # apply
  python phase0_01_resolve_identity.py /scratch/em3g20/lnp_data/lnp_phase0.db --write

REQUIRES: RDKit (env: /home/em3g20/.conda/envs/lsd)
"""

import argparse
import csv
import sqlite3
import sys
from collections import defaultdict

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import inchi as rd_inchi
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("RDKit required. Try: /home/em3g20/.conda/envs/lsd/bin/python " + __file__)


def column_exists(con, table, column):
    return any(r[1] == column for r in con.execute(f"PRAGMA table_info({table})"))


def add_columns(con):
    """Additive only -- never touches an existing column."""
    added = []
    if not column_exists(con, "lipids", "chem_id"):
        con.execute("ALTER TABLE lipids ADD COLUMN chem_id INTEGER")
        added.append("chem_id")
    if not column_exists(con, "lipids", "skeleton_inchikey"):
        con.execute("ALTER TABLE lipids ADD COLUMN skeleton_inchikey TEXT")
        added.append("skeleton_inchikey")
    con.execute("CREATE INDEX IF NOT EXISTS idx_lipids_chem ON lipids(chem_id)")
    con.execute("CREATE INDEX IF NOT EXISTS idx_lipids_skel ON lipids(skeleton_inchikey)")
    return added


def backfill_inchikeys(rows):
    """Regenerate InChIKey for lipids lacking one. Returns {lipid_id: inchikey}.

    'generic_structure' is an expected outcome, not a failure: SwissLipids
    includes abstract lipid classes carrying '*' R-group placeholders (e.g.
    '*C(=O)N[C@@H](COP(=O)(O)O)...'), which InChI cannot represent by design.
    These contribute no formulations or experiments and stand alone as their
    own chem_id.
    """
    fixed, failed = {}, []
    for lipid_id, smiles, canonical in rows:
        smi = (canonical or smiles or "").strip()
        if not smi:
            failed.append((lipid_id, "no_smiles"))
            continue
        if "*" in smi:
            failed.append((lipid_id, "generic_structure"))
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            failed.append((lipid_id, "parse_failed"))
            continue
        try:
            key = rd_inchi.MolToInchiKey(mol)
        except Exception:
            key = None
        if key:
            fixed[lipid_id] = key
        else:
            failed.append((lipid_id, "inchi_failed"))
    return fixed, failed


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--write", action="store_true", help="apply changes (default: dry run)")
    ap.add_argument("--review-csv", default="phase0_skeleton_merge_review.csv",
                    help="where to write skeleton-only merge candidates for manual review")
    args = ap.parse_args()

    con = sqlite3.connect(args.db_path)
    con.execute("PRAGMA foreign_keys=ON")

    total = con.execute("SELECT COUNT(*) FROM lipids").fetchone()[0]
    print(f"lipids in database: {total:,}")

    # --- 1. regenerate missing InChIKeys -------------------------------------
    missing = con.execute(
        """SELECT lipid_id, smiles, canonical_smiles FROM lipids
           WHERE inchi_key IS NULL OR inchi_key = ''"""
    ).fetchall()
    print(f"lipids lacking an InChIKey: {len(missing):,}")
    fixed, failed = backfill_inchikeys(missing)
    print(f"  regenerated: {len(fixed):,}   still unresolved: {len(failed):,}")
    if failed:
        reasons = defaultdict(int)
        for _, why in failed:
            reasons[why] += 1
        print("  " + ", ".join(f"{w}={n}" for w, n in sorted(reasons.items())))

    # --- 2. build the key map ------------------------------------------------
    keys = {}
    for lipid_id, key in con.execute(
        "SELECT lipid_id, inchi_key FROM lipids WHERE inchi_key IS NOT NULL AND inchi_key != ''"
    ):
        keys[lipid_id] = key
    keys.update(fixed)

    by_full = defaultdict(list)
    for lipid_id, key in keys.items():
        by_full[key].append(lipid_id)

    dup_groups = {k: v for k, v in by_full.items() if len(v) > 1}
    print(f"\nfull-InChIKey groups holding >1 lipid_id: {len(dup_groups):,} "
          f"({sum(len(v) for v in dup_groups.values()):,} rows collapse to "
          f"{len(dup_groups):,} entities)")

    # how many of those duplicates actually carry experiments -- the ones that matter
    used = {r[0] for r in con.execute(
        """SELECT DISTINCT f.ionizable_lipid_id
           FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
           WHERE e.value IS NOT NULL AND f.ionizable_lipid_id IS NOT NULL""")}
    affected = sum(1 for v in dup_groups.values() if len(set(v) & used) > 1)
    print(f"  of those, groups with >1 lipid_id carrying experiments: {affected}"
          f"  <- these would leak across a lipid_id-grouped split")

    # --- 3. assign chem_id and skeleton ---------------------------------------
    chem_id = {}
    for key, ids in by_full.items():
        canonical = min(ids)
        for i in ids:
            chem_id[i] = canonical
    # lipids with no usable key stand alone
    all_ids = [r[0] for r in con.execute("SELECT lipid_id FROM lipids")]
    for i in all_ids:
        chem_id.setdefault(i, i)

    skeleton = {i: k.split("-")[0] for i, k in keys.items()}

    n_entities = len(set(chem_id.values()))
    print(f"\nresolved entities: {n_entities:,} (from {total:,} rows)")

    # --- 4. skeleton-only candidates, for review, never auto-merged -----------
    by_skel = defaultdict(set)
    for i, s in skeleton.items():
        by_skel[s].add(chem_id[i])
    all_candidates = {s: sorted(c) for s, c in by_skel.items() if len(c) > 1}

    names = dict(con.execute(
        "SELECT lipid_id, COALESCE(common_name, lipid_code, '') FROM lipids"))
    srcs = dict(con.execute("SELECT lipid_id, COALESCE(source_dataset,'') FROM lipids"))

    # Most skeleton groups are SwissLipids stereoisomer families that no
    # formulation references -- reviewing 87k of those is not a useful task.
    # Restrict the review list to groups that could actually affect modelling:
    # ones spanning two or more source datasets (the paper's Figure S4
    # definition) or containing a lipid that carries experiments.
    candidates = {
        s: cids for s, cids in all_candidates.items()
        if len({srcs.get(c, "") for c in cids}) > 1 or any(c in used for c in cids)
    }
    print(f"skeleton-only groups (all): {len(all_candidates):,}")
    print(f"skeleton-only merge candidates needing review (NOT applied): {len(candidates):,}")
    with open(args.review_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["skeleton_inchikey", "chem_ids", "names", "source_datasets",
                    "any_carries_experiments", "decision_merge_yes_no"])
        for s, cids in sorted(candidates.items()):
            w.writerow([s, ";".join(map(str, cids)),
                        ";".join(sorted({names.get(c, "") for c in cids if names.get(c)})),
                        ";".join(sorted({srcs.get(c, "") for c in cids if srcs.get(c)})),
                        "yes" if any(c in used for c in cids) else "no", ""])
    print(f"  -> written to {args.review_csv} (fill in decision_merge_yes_no, then rerun step 1b)")

    # --- 5. apply -------------------------------------------------------------
    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        con.close()
        return

    added = add_columns(con)
    print(f"\ncolumns added: {added or 'already present'}")
    con.executemany("UPDATE lipids SET inchi_key=? WHERE lipid_id=?",
                    [(k, i) for i, k in fixed.items()])
    con.executemany("UPDATE lipids SET chem_id=? WHERE lipid_id=?",
                    [(c, i) for i, c in chem_id.items()])
    con.executemany("UPDATE lipids SET skeleton_inchikey=? WHERE lipid_id=?",
                    [(s, i) for i, s in skeleton.items()])
    con.commit()

    check = con.execute("SELECT COUNT(*) FROM lipids WHERE chem_id IS NULL").fetchone()[0]
    print(f"rows written. lipids with NULL chem_id: {check} (expect 0)")
    con.close()


if __name__ == "__main__":
    main()
