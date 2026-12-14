#!/usr/bin/env python3
"""
phase0_qa_structure_conflicts.py  --  find names whose structures disagree.

WHY:
  Step 1 keys identity on structure, which is what makes cross-study comparison
  possible. That exposes the inverse problem: the same NAME attached to
  different structures. Those cannot both be right, and because the database
  aggregates 43 sources, a wrong structure propagates silently -- an experiment
  gets attributed to a molecule that was never tested.

  This check needs no external reference. It only asks whether the database
  contradicts itself, which it can answer on its own.

METHOD:
  Normalise names (strip bracketed qualifiers, punctuation, case), group by the
  14-character InChIKey skeleton so that stereoisomers of one compound are not
  reported as conflicts, and report any name spanning more than one skeleton.
  SwissLipids is excluded: it holds ~11k generic lipid classes that legitimately
  share a name across structures, and contributes no experiments.

READING THE OUTPUT:
  Conflicts are ranked by experiments at risk. A variant with exp=0 is a
  dormant error -- wrong, but not yet affecting any result. Two variants both
  carrying experiments is the serious case: the same label is being used for
  two different molecules in analyses.

USAGE:
  python phase0_qa_structure_conflicts.py DB [--min-exp 1] [--csv out.csv]
"""

import argparse
import collections
import csv
import re
import sqlite3

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    Chem = None

SKIP_SOURCES = {"swisslipids"}
SKIP_NAMES = {"other", "na", "none", "unknown", "nan"}


def normalise(name):
    s = re.sub(r"\(.*?\)", "", str(name)).strip().lower()
    return re.sub(r"[^a-z0-9]", "", s)


def describe(smiles):
    if not smiles or Chem is None:
        return "", ""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return "", ""
    return rdMolDescriptors.CalcMolFormula(m), f"{Descriptors.MolWt(m):.1f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--min-exp", type=int, default=1,
                    help="only report conflicts with at least this many experiments (0 = all)")
    ap.add_argument("--csv", help="write the full conflict list here")
    args = ap.parse_args()

    con = sqlite3.connect(f"file:{args.db_path}?mode=ro", uri=True)
    usage = dict(con.execute("""
        SELECT f.ionizable_lipid_id, COUNT(*)
        FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
        WHERE e.value IS NOT NULL AND f.ionizable_lipid_id IS NOT NULL
        GROUP BY 1"""))

    groups = collections.defaultdict(lambda: collections.defaultdict(
        lambda: {"sources": set(), "exp": 0, "smiles": None}))
    display = {}
    for lid, name, key, src, smi in con.execute(
            """SELECT lipid_id, COALESCE(common_name, lipid_code), inchi_key,
                      source_dataset, canonical_smiles FROM lipids"""):
        if not key or not name or src in SKIP_SOURCES:
            continue
        norm = normalise(name)
        if len(norm) < 3 or norm in SKIP_NAMES:
            continue
        rec = groups[norm][key.split("-")[0]]
        rec["sources"].add(src or "")
        rec["exp"] += usage.get(lid, 0)
        rec["smiles"] = rec["smiles"] or smi
        display.setdefault(norm, name)

    # Labels already withheld by phase0_05_exclusions.py are reported as
    # resolved rather than outstanding, so a re-run shows what is left to do
    # instead of repeating work already done.
    resolved = set()
    if con.execute("SELECT name FROM sqlite_master WHERE name='excluded_lipids'").fetchone():
        resolved = {normalise(r[0]) for r in con.execute(
            "SELECT label FROM excluded_lipids WHERE label IS NOT NULL")}

    conflicts, closed = [], []
    for norm, variants in groups.items():
        if len(variants) < 2:
            continue
        total = sum(v["exp"] for v in variants.values())
        if total < args.min_exp:
            continue
        (closed if norm in resolved else conflicts).append((total, norm, variants))
    conflicts.sort(reverse=True)

    if closed:
        print(f"resolved by exclusion: {len(closed)} names "
              f"({sum(c[0] for c in closed)} experiments withheld)\n")
    print(f"OUTSTANDING conflicts (>= {args.min_exp} experiments): {len(conflicts)}")
    print(f"experiments at risk: {sum(c[0] for c in conflicts)}\n")

    out_rows = []
    for total, norm, variants in conflicts:
        both_live = sum(1 for v in variants.values() if v["exp"] > 0) > 1
        flag = "  <-- BOTH VARIANTS IN USE" if both_live else ""
        print(f"{str(display[norm])[:30]:30s} {total:>5d} exp{flag}")
        for skel, v in sorted(variants.items(), key=lambda x: -x[1]["exp"]):
            formula, mw = describe(v["smiles"])
            print(f"    {skel}  {formula:16s} {mw:>8s}  exp={v['exp']:<5d} "
                  f"{';'.join(sorted(s for s in v['sources'] if s))[:48]}")
            out_rows.append({"name": display[norm], "skeleton": skel, "formula": formula,
                             "mw": mw, "experiments": v["exp"],
                             "sources": ";".join(sorted(s for s in v["sources"] if s)),
                             "both_variants_in_use": "yes" if both_live else "no",
                             "verdict": ""})

    if args.csv:
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)
        print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
