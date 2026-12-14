#!/usr/bin/env python3
"""Merge chemically-wrong duplicate ionizable-lipid rows into the correct existing rows.

THE DEFECT
----------
Two lipids loaded by im2024_crispr_cas9_lnp carry SMILES that are one CH2 short of
the real molecule. In both cases the CORRECT structure was already in the database,
loaded from lnp_ml -- but those lnp_ml rows have an empty `common_name` (they carry
only `lipid_code`), so the name-based lookup in the im2024 loader missed them and
inserted a new row instead. The new rows were then transcribed with a dropped carbon.

  bad 619148  "DLin-MC3-DMA (MC3)"  C42H77NO2  628.08  JJYUKEKLTHGXTG   82 formulations
  good   3130  (unnamed, code MC3)  C43H79NO2  642.11  NRLNQCOGCKAESA  2302 formulations

  bad 619150  "SM-102"              C43H85NO5  696.15  PMSUVNGZJZBJGQ    ? formulations
  good    87  (unnamed, code other) C44H87NO5  710.18  ABCVHPIKBGRCJA   38 formulations

Row 619148 is additionally self-inconsistent: its `canonical_smiles` is a DIFFERENT
molecule from its `smiles` (ester at C19 of a 36-carbon chain vs C18 of a 36-carbon
chain), so it was never a faithful canonicalisation of its own structure.

THE FIX
-------
Merge, not update. Updating the bad row's structure in place would duplicate the good
row's canonical_smiles and violate UNIQUE(canonical_smiles); it would also leave two
lipid entities for one molecule, which is what broke InChIKey matching in the first
place. So: repoint every reference to the good row, name the good row, drop the bad row
and its stale conformer.

USAGE
  python3 fix_truncated_ionizable_lipids.py <db>              # dry run, writes nothing
  python3 fix_truncated_ionizable_lipids.py <db> --apply      # perform the merge
  python3 fix_truncated_ionizable_lipids.py <db> --apply --only 619148
"""
import argparse, sqlite3, sys

# bad_id, good_id, name, REFERENCE SMILES built from the authoritative IUPAC name.
#
# The reference is a STRUCTURE, not a formula. An earlier version of this script
# guarded on molecular formula and mass, and that let a wrong merge through: lipid 87
# is isomeric with SM-102 (both C44H87NO5, 710.18) but is a different molecule
# (nonyloxy/octyl rather than undecyloxy/hexyl). Identity is the InChIKey.
MERGES = [
    # DLin-MC3-DMA: (6Z,9Z,28Z,31Z)-heptatriaconta-6,9,28,31-tetraen-19-yl
    #               4-(dimethylamino)butanoate
    (619148, 3130, "DLin-MC3-DMA",
     r"O=C(OC(CCCCCCCC/C=C\C/C=C\CCCCC)CCCCCCCC/C=C\C/C=C\CCCCC)CCCN(C)C"),
    # SM-102: heptadecan-9-yl 8-((2-hydroxyethyl)(6-oxo-6-(undecyloxy)hexyl)amino)octanoate
    # NOTE: the correct target is lipid 20886 (lnpdb), NOT 87. Already applied.
    (619150, 20886, "SM-102",
     r"CCCCCCCCCCCOC(=O)CCCCCN(CCO)CCCCCCCC(=O)OC(CCCCCCCC)CCCCCCCC"),
]

FORM_COLS = ["ionizable_lipid_id", "helper_lipid_id", "peg_lipid_id",
             "sterol_lipid_id", "fifth_component_lipid_id"]
# every other table that points at lipids.lipid_id
REF_TABLES = ["lipid_structure_files", "formulation_reagents",
              "lipid_descriptors_agile", "swisslipids_crossref"]


def chem_check(smiles):
    """Return (formula, mw, inchikey) for a SMILES, or None if RDKit is unavailable."""
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, rdMolDescriptors
    except ImportError:
        return None
    m = Chem.MolFromSmiles(smiles) if smiles else None
    if m is None:
        return ("<unparseable>", float("nan"), "")
    return (rdMolDescriptors.CalcMolFormula(m), Descriptors.MolWt(m),
            Chem.MolToInchiKey(m))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db")
    ap.add_argument("--apply", action="store_true",
                    help="write the changes; without this the script only reports")
    ap.add_argument("--only", type=int, action="append",
                    help="restrict to this bad lipid_id (repeatable)")
    args = ap.parse_args()

    merges = [m for m in MERGES if not args.only or m[0] in args.only]
    if not merges:
        sys.exit("--only matched none of the known defective rows")

    con = sqlite3.connect(args.db)
    con.execute("PRAGMA foreign_keys=ON")
    cur = con.cursor()
    plan = []

    for bad, good, name, ref_smiles in merges:
        ref = chem_check(ref_smiles)
        if ref is None:
            sys.exit("RDKit is required: identity cannot be confirmed without it.")
        ref_f, ref_mw, ref_key = ref
        print(f"reference for {name}: {ref_f}  MW {ref_mw:.2f}  key {ref_key}")
        print("=" * 78)
        print(f"MERGE  bad lipid_id {bad}  ->  good lipid_id {good}   ({name})")
        print("=" * 78)

        rows = {r[0]: r for r in cur.execute(
            "SELECT lipid_id, common_name, lipid_code, smiles, canonical_smiles, "
            "inchi_key, molecular_weight, source_dataset FROM lipids "
            "WHERE lipid_id IN (?,?)", (bad, good))}
        if bad not in rows:
            print(f"  bad row {bad} is absent -- already merged? skipping.\n")
            continue
        if good not in rows:
            sys.exit(f"  FATAL: good row {good} is missing; aborting without changes.")

        # --- verify we are keeping the right molecule ---
        ok = True
        for tag, lid in (("keep", good), ("drop", bad)):
            _, cname, code, smi, canon, ikey, mw, src = rows[lid]
            chk = chem_check(smi)
            print(f"  [{tag}] lipid_id {lid}  source={src}")
            print(f"         common_name={cname!r}  lipid_code={code!r}")
            print(f"         stored inchi_key={ikey}  stored MW={mw}")
            if chk:
                f, m, k = chk
                print(f"         recomputed from smiles: {f}  MW {m:.2f}  key {k}")
                # identity is the InChIKey, never the formula
                if lid == good and k != ref_key:
                    print(f"         !! key {k} != reference {ref_key}")
                    print(f"         !! NOT the reference molecule"
                          + ("  (isomer: formula matches but structure does not)"
                             if f == ref_f else ""))
                    ok = False
                if lid == bad and k == ref_key:
                    print(f"         !! this row IS the reference molecule; "
                          f"refusing to drop it")
                    ok = False
            if lid == bad and canon and smi and chk and canon != smi:
                print(f"         note: canonical_smiles differs from smiles "
                      f"(row is internally inconsistent)")
        if not ok:
            sys.exit("  FATAL: chemistry check failed; aborting without changes.")

        # --- count what moves ---
        print("  references to repoint:")
        total = 0
        for c in FORM_COLS:
            n = cur.execute(f"SELECT COUNT(*) FROM formulations WHERE {c}=?", (bad,)).fetchone()[0]
            if n:
                print(f"    formulations.{c:<26} {n}")
                total += n
        for t in REF_TABLES:
            n = cur.execute(f"SELECT COUNT(*) FROM {t} WHERE lipid_id=?", (bad,)).fetchone()[0]
            if n:
                verb = "DELETE (regenerate)" if t == "lipid_structure_files" else "repoint"
                print(f"    {t+'.lipid_id':<40} {n}   [{verb}]")
                total += n
        if not total:
            print("    none")
        srcs = cur.execute("SELECT source_dataset, COUNT(*) FROM formulations "
                           "WHERE ionizable_lipid_id=? GROUP BY 1", (bad,)).fetchall()
        if srcs:
            print("  sources affected: " + ", ".join(f"{s} ({n})" for s, n in srcs))
        gname = rows[good][1]
        print(f"  will set lipids.common_name on {good}: {gname!r} -> {name!r}"
              if not gname or not gname.strip() else
              f"  lipids.common_name on {good} already set ({gname!r}); leaving it")
        print()
        plan.append((bad, good, name))

    if not args.apply:
        print("DRY RUN -- nothing written. Re-run with --apply to perform the merge.")
        con.close()
        return

    try:
        cur.execute("BEGIN")
        for bad, good, name in plan:
            for c in FORM_COLS:
                cur.execute(f"UPDATE formulations SET {c}=? WHERE {c}=?", (good, bad))
            # a conformer embedded from the wrong structure is wrong: drop it,
            # the good row keeps its own
            cur.execute("DELETE FROM lipid_structure_files WHERE lipid_id=?", (bad,))
            for t in REF_TABLES:
                if t == "lipid_structure_files":
                    continue
                cur.execute(f"UPDATE {t} SET lipid_id=? WHERE lipid_id=?", (good, bad))
            cur.execute("UPDATE lipids SET common_name=? "
                        "WHERE lipid_id=? AND (common_name IS NULL OR TRIM(common_name)='')",
                        (name, good))
            cur.execute("DELETE FROM lipids WHERE lipid_id=?", (bad,))
            print(f"merged {bad} -> {good}")
        con.commit()
        print("\nCOMMITTED.")
        print("Follow-ups this does NOT do:")
        print("  * formulation_crossref was computed from ionizable-lipid InChIKeys and is")
        print("    now stale for the repointed formulations -- recompute it.")
        print("  * the dropped conformer files under structures/ are still on disk;")
        print("    lipid_<bad_id>.mol can be deleted.")
        print("  * lipid counts change: re-derive any published lipid-entity totals.")
    except Exception:
        con.rollback()
        print("ROLLED BACK -- no changes written.")
        raise
    finally:
        con.close()


if __name__ == "__main__":
    main()
