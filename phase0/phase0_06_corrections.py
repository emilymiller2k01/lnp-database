#!/usr/bin/env python3
"""
phase0_06_corrections.py  --  repoint records whose structure is demonstrably wrong.

WHY A REMAP RATHER THAN AN EDIT:
  Two options were available and one is wrong.

  Editing the offending lipid row's SMILES in place would make it identical to
  the correct lipid, which collides with `UNIQUE(canonical_smiles)` on `lipids`
  -- the constraint that makes structure-keyed identity work in the first
  place. It would also destroy the evidence that the source recorded something
  different, which is exactly the finding worth keeping.

  So both rows stay as loaded, and this table records that formulations from a
  given source should be read against the corrected lipid. Step 4 applies the
  remap when it builds blocks. Additive, reversible, and the original record
  survives for anyone auditing the curation.

WHY IT MATTERS BEYOND TIDINESS:
  A wrong structure under a correct name is worse than an unresolved duplicate.
  The model trains on a molecule that was never tested, and -- because the
  correct molecule also exists under its own id -- the same compound can land
  on both sides of a `grouped_chem` split. Correcting the link closes that leak.

CURRENT CORRECTIONS:
  im2024_crispr_cas9_lnp / "DLin-MC3-DMA (MC3)"
      stored:    C42H77NO2, 628.1  (JJYUKEKLTHGXTG) -- one CH2 short in one
                 linoleyl tail; the 4-(dimethylamino)butanoate head is correct
      should be: C43H79NO2, 642.1  (NRLNQCOGCKAESA)
      evidence:  the paper's Materials section names
                 "(6Z,9Z,28Z,31Z)-heptatriaconta-6,9,28,31-tetraen-19-yl
                 4-(dimethylamino)butanoate (DLin-MC3-DMA)", purchased from
                 MedKoo. Building that IUPAC name yields NRLNQCOGCKAESA exactly.
                 CAS 1224606-06-7, C43H79NO2.
      affects:   201 experiments

NOT CORRECTED (deliberately):
  holubowicz2025_nbe SM-102 (C47H93NO5, 5 exp) and lnp_atlas C12-200
  (C80H166N6O5, 24 exp) also disagree with their published formulas, but the
  correct structure for those records cannot be established from the source
  material to hand -- we know what they are NOT, not what was used. They are
  left as loaded and documented in the README.

USAGE:
  python phase0_06_corrections.py DB            # dry run
  python phase0_06_corrections.py DB --write
  # then re-run phase0_04_comparability.py --write
"""

import argparse
import sqlite3
import sys

SCHEMA = """
CREATE TABLE IF NOT EXISTS lipid_corrections (
    source_dataset   TEXT NOT NULL,   -- whose formulations to repoint
    wrong_lipid_id   INTEGER NOT NULL,
    correct_lipid_id INTEGER NOT NULL,
    correct_chem_id  INTEGER NOT NULL,
    label            TEXT,
    reason           TEXT NOT NULL,
    evidence         TEXT,
    added            TEXT DEFAULT CURRENT_DATE,
    PRIMARY KEY (source_dataset, wrong_lipid_id)
);
"""

PLACEHOLDER_REASON = (
    "placeholder row with smiles='UNKNOWN:<name>' and no InChIKey, created when a "
    "loader could not find an existing entry by name. The name identifies the "
    "benchmark unambiguously, so the formulations are repointed at the real "
    "structure; leaving them structureless excludes them from every "
    "structure-based model and splits the benchmark across two chem_ids"
)

CORRECTIONS = [
    # --- structureless placeholders --------------------------------------
    # Three rows carry smiles='UNKNOWN:MC3' / ':ALC-0315' / ':SM-102' and serve
    # 288 formulations across five sources. Because they have no InChIKey they
    # never collapsed onto the real benchmarks, so MC3 sits in the splits as
    # TWO chem_ids (3130 with 2,448 rows, 25414 with 2) -- precisely the leak
    # chem_id exists to prevent. source '*' applies to every source, since
    # the placeholder means the same thing wherever it appears.
    {
        "source": "*",
        "wrong_lipid_id": 25414,
        "correct_key": "NRLNQCOGCKAESA",
        "label": "MC3 (placeholder)",
        "reason": PLACEHOLDER_REASON,
        "evidence": "smiles='UNKNOWN:MC3'; DLin-MC3-DMA is C43H79NO2, CAS 1224606-06-7",
    },
    {
        "source": "*",
        "wrong_lipid_id": 25415,
        "correct_key": "QGWBEETXHOVFQS",
        "label": "ALC-0315 (placeholder)",
        "reason": PLACEHOLDER_REASON,
        "evidence": "smiles='UNKNOWN:ALC-0315'; ALC-0315 is C48H95NO5, CAS 2036272-55-4",
    },
    {
        "source": "*",
        "wrong_lipid_id": 25416,
        "correct_key": "BGNVBNJYBVCBJH",
        "label": "SM-102 (placeholder)",
        "reason": PLACEHOLDER_REASON,
        "evidence": "smiles='UNKNOWN:SM-102'; SM-102 is C44H87NO5, CAS 2089251-47-6",
    },
    {
        # sort_paper's 5A2-SC8 is a placeholder; the real structure sits in
        # lnp_ml as 'Zhou_dendrimer_5A2-SC8'. This one matters beyond tidiness:
        # 5A2-SC8 is a confirmed anchor (CAS 1857341-90-2, C93H173N5O20S5), so
        # while sort_paper's copy is structureless it cannot bridge to anything.
        "source": "*",
        "wrong_lipid_id": 619098,
        "correct_key": "BYWPQQOQVPVCTC",
        "label": "5A2-SC8 (placeholder)",
        "reason": PLACEHOLDER_REASON,
        "evidence": "smiles='UNKNOWN:5A2-SC8'; 5A2-SC8 is C93H173N5O20S5, CAS 1857341-90-2",
    },
    {
        "source": "*",
        "wrong_lipid_id": 619104,
        "correct_key": "NRLNQCOGCKAESA",
        "label": "DLin-MC3-DMA (placeholder, lee2022)",
        "reason": PLACEHOLDER_REASON,
        "evidence": "smiles='UNKNOWN:DLin-MC3-DMA'; DLin-MC3-DMA is C43H79NO2, CAS 1224606-06-7",
    },
    {
        "source": "im2024_crispr_cas9_lnp",
        "wrong_key": "JJYUKEKLTHGXTG",
        "correct_key": "NRLNQCOGCKAESA",
        "label": "DLin-MC3-DMA (MC3)",
        "reason": "stored structure is C42H77NO2 (628.1), one CH2 short in one "
                  "linoleyl tail; DLin-MC3-DMA is C43H79NO2 (642.1)",
        "evidence": "paper Materials names the full IUPAC compound purchased from "
                    "MedKoo; building that name yields NRLNQCOGCKAESA. CAS 1224606-06-7",
    },
    {
        # The erroneous lipid row is shared, not source-specific: lu2025's
        # formulations reference the same lipid_id 619148 that im2024 introduced,
        # so the same wrong structure propagated. All 29 of lu2025's formulations
        # use this one ionizable lipid under the same 'DLin-MC3-DMA (MC3)' label,
        # so it intends MC3 too. Listed separately rather than applied blanket,
        # so each source's justification is recorded on its own terms.
        "source": "lu2025_spleen_tropic_lnp",
        "wrong_key": "JJYUKEKLTHGXTG",
        "correct_key": "NRLNQCOGCKAESA",
        "label": "DLin-MC3-DMA (MC3)",
        "reason": "inherits the same C42H77NO2 row as im2024; DLin-MC3-DMA is C43H79NO2",
        "evidence": "sole ionizable lipid across all 29 lu2025 formulations, labelled "
                    "DLin-MC3-DMA (MC3); CAS 1224606-06-7, C43H79NO2, MW 642.1",
    },
]


def materialise(db_path, write):
    """Apply the recorded corrections to `formulations` for good.

    Use this only once the LOADER has been fixed, so that a fresh load would
    produce the corrected structure anyway and this merely brings the existing
    database into line. Until then the read-time remap in step 4 is the right
    mechanism, because it leaves the database matching what the loader produces.

    The superseded lipid row is deliberately left in `lipids`, orphaned. It is
    the evidence that a source recorded something different, and deleting it
    would erase the finding. `lipid_corrections` stays as the audit trail.
    """
    con = sqlite3.connect(db_path)
    if not con.execute(
            "SELECT name FROM sqlite_master WHERE name='lipid_corrections'").fetchone():
        sys.exit("no lipid_corrections table -- run without --materialise first")

    rows = con.execute(
        """SELECT source_dataset, wrong_lipid_id, correct_lipid_id, label
           FROM lipid_corrections""").fetchall()
    total = 0
    for src, wrong, right, label in rows:
        if src == "*":
            n = con.execute("SELECT COUNT(*) FROM formulations WHERE ionizable_lipid_id = ?",
                            (wrong,)).fetchone()[0]
        else:
            n = con.execute(
                """SELECT COUNT(*) FROM formulations
                   WHERE ionizable_lipid_id = ? AND source_dataset = ?""",
                (wrong, src)).fetchone()[0]
        print(f"  {label} [{src}]: {n} formulations  {wrong} -> {right}")
        total += n
    print(f"\nformulations to repoint: {total}")

    if not write:
        print("\nDRY RUN -- nothing written. Add --write to apply.")
        return

    for src, wrong, right, _ in rows:
        if src == "*":
            con.execute("UPDATE formulations SET ionizable_lipid_id = ? "
                        "WHERE ionizable_lipid_id = ?", (right, wrong))
        else:
            con.execute(
                """UPDATE formulations SET ionizable_lipid_id = ?
                   WHERE ionizable_lipid_id = ? AND source_dataset = ?""", (right, wrong, src))
    con.commit()

    for _, wrong, _, label in rows:
        left = con.execute(
            "SELECT COUNT(*) FROM formulations WHERE ionizable_lipid_id = ?", (wrong,)).fetchone()[0]
        print(f"  lipid_id {wrong} ({label}) now referenced by {left} formulations "
              f"(0 = fully superseded; the row stays as evidence)")
    print("\nNOW RE-RUN phase0_04_comparability.py --write")
    con.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--materialise", action="store_true",
                    help="physically repoint formulations, once the loaders themselves are fixed")
    args = ap.parse_args()

    if args.materialise:
        return materialise(args.db_path, args.write)

    con = sqlite3.connect(args.db_path)
    rows = []
    for c in CORRECTIONS:
        if "wrong_lipid_id" in c:
            wrong = (c["wrong_lipid_id"],)
        else:
            wrong = con.execute(
                "SELECT lipid_id FROM lipids WHERE inchi_key LIKE ?||'%' LIMIT 1",
                (c["wrong_key"],)).fetchone()
        right = con.execute(
            "SELECT lipid_id, chem_id FROM lipids WHERE inchi_key LIKE ?||'%' LIMIT 1",
            (c["correct_key"],)).fetchone()
        if not wrong or not right:
            print(f"  WARNING: could not resolve {c['label']}, skipping")
            continue
        if c["source"] == "*":
            n = con.execute(
                """SELECT COUNT(*) FROM formulations f
                   JOIN experiments e ON e.formulation_id = f.formulation_id
                   WHERE f.ionizable_lipid_id = ? AND e.value IS NOT NULL""",
                (wrong[0],)).fetchone()[0]
        else:
            n = con.execute(
                """SELECT COUNT(*) FROM formulations f
                   JOIN experiments e ON e.formulation_id = f.formulation_id
                   WHERE f.ionizable_lipid_id = ? AND f.source_dataset = ?
                     AND e.value IS NOT NULL""", (wrong[0], c["source"])).fetchone()[0]
        rows.append((c["source"], wrong[0], right[0], right[1], c["label"],
                     c["reason"], c["evidence"]))
        print(f"  {c['label']}  [{c['source']}]")
        print(f"    lipid_id {wrong[0]} -> {right[0]} (chem_id {right[1]})   "
              f"{n} experiments repointed")
        print(f"    {c['reason']}")

    if not args.write:
        print("\nDRY RUN -- nothing written. Re-run with --write to apply.")
        return

    con.executescript(SCHEMA)
    con.executemany(
        """INSERT OR REPLACE INTO lipid_corrections
           (source_dataset, wrong_lipid_id, correct_lipid_id, correct_chem_id,
            label, reason, evidence) VALUES (?,?,?,?,?,?,?)""", rows)
    con.commit()
    print(f"\nlipid_corrections: "
          f"{con.execute('SELECT COUNT(*) FROM lipid_corrections').fetchone()[0]} rows")
    print("NOW RE-RUN phase0_04_comparability.py --write")
    con.close()


if __name__ == "__main__":
    main()
