#!/usr/bin/env python3
"""
phase0_05_exclusions.py  --  lipids withheld from the modelling layer.

WHY A TABLE RATHER THAN A DELETE:
  Every row in this database traces to its source file; deleting one would
  break that. These lipids stay exactly as loaded. The exclusion is a separate,
  reversible, documented assertion that step 4 consults -- so a future reader
  can see what was withheld, why, and undo it.

WHAT IS EXCLUDED, AND WHY
  The `lnp_ml` branched-ester library contains five (amine, tail) combinations
  whose label maps to more than one structure in the published source CSV
  (`data/lnp_ml.csv`: same Amine, same Tail, same Library_ID, same
  Experiment_ID, different SMILES). This is a defect in the upstream dataset,
  not in the loader, which recorded faithfully what the source said.

  Of 547 (amine, tail) pairs in that library, only these 5 are affected, and
  all involve tail R14:

      amine   majority        minority        delta
      M17     1139.8 x14      1111.7 x1       -28.1
      M37     1138.8 x24      1152.8 x1       +14.0
      M68     1123.8 x24      1095.7 x1       -28.1
      M71     1134.8 x14      1106.7 x1       -28.1
      M3      1139.8 x24      1111.8 x20      -28.0

  The -28.1 Da offsets are one CH2 per tail, doubled. For M3 the split is
  genuine rather than a stray row, and 1111.8 is the established structure of
  tail R21 (24 rows), so those 20 rows appear to carry R21's structure under an
  R14 label.

  BOTH variants of each pair are excluded rather than keeping the majority.
  Keeping a majority is picking a winner, and the label is what is ambiguous:
  if two structures share it, neither can be attributed with confidence. The
  cost is 250 experiments of 36,171 (0.7%).

  A less conservative policy is defensible for the four stray cases, where a
  single deviant row stands against 14-24 agreeing ones -- that is ordinary
  data cleaning rather than cherry-picking. Pass --strays-only for it.

USAGE:
  python phase0_05_exclusions.py DB                 # dry run
  python phase0_05_exclusions.py DB --write
  python phase0_05_exclusions.py DB --write --strays-only
  # then re-run phase0_04_comparability.py --write
"""

import argparse
import sqlite3

SCHEMA = """
CREATE TABLE IF NOT EXISTS excluded_lipids (
    lipid_id       INTEGER NOT NULL,
    source_dataset TEXT NOT NULL,   -- the source whose LABEL is ambiguous
    inchi_key      TEXT,
    label          TEXT,            -- the ambiguous library label
    reason         TEXT NOT NULL,
    is_minority    INTEGER,         -- 1 = the deviant variant, 0 = the majority
    added          TEXT DEFAULT CURRENT_DATE,
    PRIMARY KEY (lipid_id, source_dataset)
);
"""

# SCOPING -- this is the subtle part.
#
# Step 1 collapses lipids on canonical SMILES, so one lipid_id can be
# referenced by formulations from several sources: lnp_ml and lnpdb both point
# at lipid_id 27, and lnpdb and xue2024 both point at lipid_id 22370.
#
# The ambiguity, though, belongs to ONE source's label, not to the molecule.
# lnp_ml cannot say which structure `RM_branched_ester_M3_R14` denotes; that
# says nothing about lnpdb's own record of the same structure under its own
# name, nor about xue2024's independent identification.
#
# Excluding by chem_id therefore punishes every source that ever used the
# structure. On the first pass that withheld 235 experiments from lnpdb and
# xue2024 whose identification was never in question -- more than half the
# total. Exclusions are scoped to (formulation.source_dataset, lipid_id).

REASON = ("lnp_ml branched-ester library: this (amine, tail) label maps to more than "
          "one structure in the published source CSV, so neither variant can be "
          "attributed with confidence")

# (inchi_key prefix, label, is_minority)
CONFLICTS = [
    ("DGFGSCVIUMRCCS", "RM_branched_ester_M3_R14", 0),
    ("LAANVZRZUSBXKZ", "RM_branched_ester_M3_R14", 1),
    # M3_R6's two variants are CONSTITUTIONAL ISOMERS: identical formula
    # (C85H158N2O8) and identical mass, different connectivity. A consistency
    # check keyed on molecular weight cannot see them. This pair was missed on
    # the first pass for exactly that reason -- always key on InChIKey.
    ("YPESONABENOVMM", "RM_branched_ester_M3_R6", 0),
    ("OKUKFOQXEZEBDK", "RM_branched_ester_M3_R6", 1),
    ("CJEJRZWHUGJJCG", "RM_branched_ester_M68_R14", 0),
    ("SHKBPLUNIMKBQK", "RM_branched_ester_M68_R14", 1),
    ("LUDCEABHSVJRMM", "RM_branched_ester_M37_R14", 0),
    ("LVOHQFCVCCUAET", "RM_branched_ester_M37_R14", 1),
    ("HBJCHSHCTFJXQN", "RM_branched_ester_M71_R14", 0),
    ("KRVBOHHANSEENC", "RM_branched_ester_M71_R14", 1),
    ("HMPXGGVOXHANEB", "RM_branched_ester_M17_R14", 0),
    ("BSDSBKRNDVSYQY", "RM_branched_ester_M17_R14", 1),

    # --- lnpdb: the same defect class, different mechanism -----------------
    # Six IL_names in LNPDB.csv map to more than one structure while carrying
    # experiments (82 in total). These are not stray rows: one structure,
    # CWFBVECGPMIDPX, is labelled as NINE different library members
    # (12_A2_T6b, 12_A2_T7b, 12_A2_T7b2, 12_A2_T8b, 12_A3_T6b, 12_A3_T7b,
    # 12_A3_T7b2, 12_A3_T8b, 12_A3_T9b2), which reads like a placeholder
    # structure written across a block of rows rather than an isolated slip.
    # 305 of 13,028 IL_names are affected in the source; only these six reach
    # an experiment here.
    ("UVSIQWGUXIELOM", "12_A2_T7b2", 0),
    ("LSZQIWZZSLXIBM", "12_A2_T7b2", 1),
    ("XHLDMHHIAZQVDD", "12_A3_T7b", 0),
    ("VVIZAMPMERZMFA", "12_A3_T7b", 1),
    ("OZIMBVJSZYNOMV", "12_A3_T7b", 1),
    ("LTKQMQLEEVEGRW", "12_A3_T9b2", 0),
    ("CFCVJASFWBQRSH", "12_A3_T9b2", 1),
    ("OWGRPJSMTUQDSW", "A3_B5_C1", 0),
    ("RCGLZUIAXQTGFL", "A3_B5_C1", 1),
    ("RDPAIUAMTIAJPL", "A3_B5_C2", 0),
    ("BGGBWLQJYUDGQU", "A3_B5_C2", 1),
    ("ZQUCRQZOMNLGHR", "A3_B5_C3", 0),
    ("GQARWLJMHPDHLV", "A3_B5_C3", 1),
]
# M3 is a genuine 24-vs-20 split, not a stray, so both sides go even under
# --strays-only.
GENUINE_SPLIT = {"RM_branched_ester_M3_R14", "RM_branched_ester_M3_R6"}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--strays-only", action="store_true",
                    help="keep the majority structure where the minority is a single stray row")
    args = ap.parse_args()

    con = sqlite3.connect(args.db_path)
    rows, total = [], 0
    for prefix, label, minority in CONFLICTS:
        if args.strays_only and not minority and label not in GENUINE_SPLIT:
            continue
        r = con.execute(
            "SELECT lipid_id, inchi_key FROM lipids WHERE inchi_key LIKE ? || '%' LIMIT 1",
            (prefix,)).fetchone()
        if not r:
            print(f"  WARNING: {prefix} not found, skipping")
            continue
        lipid_id, key = r
        # the source that owns the ambiguous label, not every source using the molecule
        owner = con.execute(
            """SELECT source_dataset FROM lipids
               WHERE COALESCE(common_name, lipid_code) = ? LIMIT 1""", (label,)).fetchone()
        owner = owner[0] if owner else None
        if not owner:
            print(f"  WARNING: no source owns label {label}, skipping")
            continue
        n = con.execute(
            """SELECT COUNT(*) FROM formulations f
               JOIN experiments e ON e.formulation_id = f.formulation_id
               WHERE f.ionizable_lipid_id = ? AND f.source_dataset = ?
                 AND e.value IS NOT NULL""", (lipid_id, owner)).fetchone()[0]
        rows.append((lipid_id, owner, key, label, REASON, minority))
        total += n
        print(f"  lipid_id={lipid_id:<7d} {key:30s} exp={n:<4d} "
              f"{'minority' if minority else 'majority'}  {label} [{owner}]")

    print(f"\nlipids excluded: {len(rows)}   experiments withheld: {total}")
    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        return

    con.executescript(SCHEMA)
    con.executemany(
        """INSERT OR REPLACE INTO excluded_lipids
           (lipid_id, source_dataset, inchi_key, label, reason, is_minority)
           VALUES (?,?,?,?,?,?)""", rows)
    con.commit()
    print(f"\nexcluded_lipids: {con.execute('SELECT COUNT(*) FROM excluded_lipids').fetchone()[0]} rows")
    print("NOW RE-RUN phase0_04_comparability.py --write")
    con.close()


if __name__ == "__main__":
    main()
