#!/usr/bin/env python3
"""
phase0_02_reference_lipids.py  --  Phase 0, step 2: the benchmark lipid set.

WHY THIS EXISTS:
  Studies in this database share almost no lipids with each other: requiring
  two shared lipids, the largest connected component of assay blocks covers
  only 24.4% of experiments. Benchmark lipids are the one bridge available.
  A formulation series containing MC3 can be placed on a common scale with any
  other series containing MC3, because the shared lipid absorbs the assay's
  gain -- the common-item equating idea from psychometrics.

  This table is what tier A in the comparability layer is defined against.

WHY TWO STAGES:
  Benchmarks must be identified by InChIKey, never by name: names in this
  database are unreliable in both directions. C12-200 appears with
  common_name 'other' in lnp_ml despite spanning four publications, while
  'MC3' matches both DLin-MC3-DMA and unrelated codes. But a name is still the
  only practical way to FIND candidates. So:

    --propose   name-match to generate candidates, with the publication and
                experiment counts needed to judge them, into a review CSV.
    --load      read the reviewed CSV and write only confirmed rows, keyed on
                InChIKey.

  The name is therefore used to search; the InChIKey is what gets stored, and
  a human decides which is which. Hardcoding SMILES for ~20 benchmarks was the
  alternative and is worse: a mistyped SMILES yields a valid-looking InChIKey
  that silently matches nothing.

USAGE:
  python phase0_02_reference_lipids.py DB --propose
  # review phase0_reference_lipid_review.csv, set confirm=yes and anchor_rank
  python phase0_02_reference_lipids.py DB --load phase0_reference_lipid_review.csv --write
"""

import argparse
import csv
import re
import sqlite3
import sys

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    Chem = None

# Formula and average mass for benchmarks whose identity can be checked
# arithmetically. A name is not evidence; a formula is.
#
# These are SEED values: confirm each against its CAS registry entry before
# acting on a MISMATCH. The first version of this table asserted C39H77NO4 for
# DODAP, and the database's own C41H77NO4 was right -- so treat a disagreement
# as "one of these two is wrong", not as "the database is wrong".
#
# A formula match is a screen, not proof of identity. Constitutional isomers
# share a formula: the DLin-MC3-Br + ethylamine adduct is C43H79NO2, exactly
# like DLin-MC3-DMA, and is a different compound. Confirm on InChIKey.
#
# DLinDMA is deliberately absent: the stored C41H77NO2 and the value quoted in
# secondary sources disagree, and it is not worth guessing for a 13-experiment
# anchor. Add it once verified.
KNOWN = {
    "DLin-MC3-DMA": ("C43H79NO2", 642.1, "1224606-06-7"),
    "DLin-KC2-DMA": ("C43H79NO2", 642.1, "1190197-97-7"),
    "ALC-0315":     ("C48H95NO5", 766.3, "2036272-55-4"),
    "SM-102":       ("C44H87NO5", 710.2, "2089251-47-6"),
    "DODAP":        ("C41H77NO4", 648.1, "127512-29-2"),
    "DOTAP":        ("C42H80NO4+", 663.1, "132172-61-3"),
    # Verified against the BroadPharm catalogue; all four matched the stored
    # structure exactly. DLinDMA is the cautionary one: an earlier version of
    # this table guessed C42H77NO2 for it, and the database's C41H77NO2 was
    # right -- which is why unverified reference values are now omitted rather
    # than estimated.
    "5A2-SC8":      ("C93H173N5O20S5", 1841.8, "1857341-90-2"),
    "DLinDMA":      ("C41H77NO2", 616.1, "871258-12-7"),
    "OF-02":        ("C84H152N4O6", 1314.2, "1883431-67-1"),
    # C12-200 = amine 200 + five C12 epoxide tails. Amine 200 is
    # N1-(2-(4-(2-aminoethyl)piperazin-1-yl)ethyl)ethane-1,2-diamine, C10H25N5,
    # carrying five reactive N-H (two primary NH2 + one secondary NH); the two
    # piperazine nitrogens are tertiary and unreactive. Epoxide ring-opening is
    # an addition, so each tail contributes exactly C12H24O:
    #   C10H25N5 + 5(C12H24O) = C70H145N5O5, MW 1137.0
    # Derived from the synthesis in Love et al. 2010 PNAS (no CAS assigned).
    "C12-200":      ("C70H145N5O5", 1137.0, "Love 2010 PNAS SI"),
}


def describe(smiles):
    """Formula and molecular weight from the stored structure, or blanks."""
    if not smiles or Chem is None:
        return "", ""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return "", ""
    return rdMolDescriptors.CalcMolFormula(m), f"{Descriptors.MolWt(m):.1f}"

# Search patterns only -- these FIND candidates, they do not define identity.
# Ordered roughly by how often each is used as a field reference point;
# anchor_rank in the review CSV is what actually sets preference.
BENCHMARK_PATTERNS = [
    ("DLin-MC3-DMA", r"\bMC3\b|DLin-?MC3"),
    ("DLin-KC2-DMA", r"\bKC2\b|DLin-?KC2"),
    ("ALC-0315", r"ALC-?0315"),
    ("SM-102", r"SM-?102"),
    ("C12-200", r"C12-?200"),
    ("DLinDMA", r"DLinDMA|DLin-?DMA"),
    ("DODAP", r"\bDODAP\b"),
    ("DOTAP", r"\bDOTAP\b"),
    ("5A2-SC8", r"5A2-?SC8"),
    ("cKK-E12", r"cKK-?E12"),
    ("306Oi10", r"306Oi10"),
    ("200Oi10", r"200Oi10"),
    ("7C1", r"\b7C1\b"),
    ("98N12-5", r"98N12-?5"),
    ("Lipid 5", r"\bLipid[ _-]?5\b"),
    ("L319", r"\bL319\b"),
    ("C14-4", r"\bC14-?4\b"),
    ("OF-02", r"\bOF-?02\b"),
]

SCHEMA = """
CREATE TABLE IF NOT EXISTS reference_lipids (
    chem_id      INTEGER PRIMARY KEY,   -- resolved entity from step 1
    inchi_key    TEXT NOT NULL UNIQUE,  -- identity: this, never the name
    anchor_name  TEXT NOT NULL,         -- human label, for reporting only
    anchor_rank  INTEGER NOT NULL,      -- preference when a block holds several
    n_publications INTEGER,             -- spread at time of curation
    n_experiments  INTEGER,
    curated_note TEXT
);
"""


def candidate_rows(con):
    """One row per (inchi_key) matching any benchmark pattern, with usage stats."""
    rows = con.execute("""
        SELECT l.lipid_id, l.chem_id, l.inchi_key,
               COALESCE(l.common_name, '') , COALESCE(l.lipid_code, ''),
               COALESCE(l.source_dataset, ''), l.canonical_smiles
        FROM lipids l
        WHERE l.inchi_key IS NOT NULL AND l.inchi_key != ''
    """).fetchall()

    usage = {}
    for lid, pubs, n in con.execute("""
        SELECT f.ionizable_lipid_id, COUNT(DISTINCT e.publication_id), COUNT(*)
        FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
        WHERE e.value IS NOT NULL AND f.ionizable_lipid_id IS NOT NULL
        GROUP BY 1"""):
        usage[lid] = (pubs, n)

    hits = {}
    for lid, chem, key, cname, code, src, smi in rows:
        label = f"{cname} {code}"
        for anchor, pat in BENCHMARK_PATTERNS:
            if re.search(pat, label, re.I):
                formula, mw = describe(smi)
                rec = hits.setdefault(key, {
                    "chem_id": chem if chem is not None else lid,
                    "inchi_key": key, "anchor_name": anchor,
                    "formula": formula, "mw": mw,
                    "names": set(), "sources": set(), "pubs": 0, "n": 0,
                })
                rec["names"].update(x for x in (cname, code) if x)
                rec["sources"].add(src)
                p, n = usage.get(lid, (0, 0))
                rec["pubs"] = max(rec["pubs"], p)
                rec["n"] += n
                break
    return sorted(hits.values(), key=lambda r: (-r["pubs"], -r["n"]))


def propose(con, out_csv):
    if not any(r[1] == "chem_id" for r in con.execute("PRAGMA table_info(lipids)")):
        sys.exit("lipids.chem_id missing -- run phase0_01_resolve_identity.py --write first")
    rows = candidate_rows(con)
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["confirm_yes_no", "anchor_rank", "anchor_name", "formula", "mw",
                    "expected_formula", "expected_mw", "formula_match", "cas_to_check",
                    "inchi_key", "chem_id", "n_publications", "n_experiments",
                    "names_seen", "source_datasets"])
        for i, r in enumerate(rows, 1):
            exp_f, exp_mw, cas = KNOWN.get(r["anchor_name"], ("", "", ""))
            match = ""
            if exp_f and r["formula"]:
                match = "OK" if r["formula"] == exp_f else "MISMATCH"
            w.writerow(["", i, r["anchor_name"], r["formula"], r["mw"],
                        exp_f, exp_mw or "", match, cas,
                        r["inchi_key"], r["chem_id"], r["pubs"], r["n"],
                        ";".join(sorted(r["names"])),
                        ";".join(sorted(s for s in r["sources"] if s))])
    print(f"{len(rows)} candidate benchmark entities -> {out_csv}")
    print("\ntop candidates by publication spread:")
    for r in rows[:12]:
        print(f"  {r['pubs']:2d} pubs {r['n']:6d} exp  {r['anchor_name']:14s} "
              f"{r['inchi_key']}  [{';'.join(sorted(r['names']))[:46]}]")
    print("\nSet confirm_yes_no=yes on the rows that are genuinely that benchmark, "
          "adjust anchor_rank, then --load.")


def load(con, in_csv, write):
    with open(in_csv) as fh:
        rows = [r for r in csv.DictReader(fh)
                if r["confirm_yes_no"].strip().lower() in ("y", "yes", "1", "true")]
    if not rows:
        sys.exit(f"no confirmed rows in {in_csv} (set confirm_yes_no=yes)")
    print(f"{len(rows)} confirmed benchmark lipids")
    for r in rows:
        print(f"  rank {r['anchor_rank']:>3}  {r['anchor_name']:14s} {r['inchi_key']}  "
              f"{r['n_publications']} pubs")
    if not write:
        print("\nDRY RUN -- nothing written. Add --write to apply.")
        return
    con.executescript(SCHEMA)
    con.executemany(
        """INSERT OR REPLACE INTO reference_lipids
           (chem_id, inchi_key, anchor_name, anchor_rank, n_publications, n_experiments, curated_note)
           VALUES (?,?,?,?,?,?,?)""",
        [(int(r["chem_id"]), r["inchi_key"], r["anchor_name"], int(r["anchor_rank"]),
          int(r["n_publications"] or 0), int(r["n_experiments"] or 0),
          f"confirmed from names: {r['names_seen']}") for r in rows])
    con.commit()
    n = con.execute("SELECT COUNT(*) FROM reference_lipids").fetchone()[0]
    print(f"\nreference_lipids now holds {n} entries")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("db_path")
    ap.add_argument("--propose", action="store_true")
    ap.add_argument("--load", metavar="CSV")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--out-csv", default="phase0_reference_lipid_review.csv")
    args = ap.parse_args()

    con = sqlite3.connect(args.db_path)
    if args.propose:
        propose(con, args.out_csv)
    elif args.load:
        load(con, args.load, args.write)
    else:
        ap.error("choose --propose or --load CSV")
    con.close()


if __name__ == "__main__":
    main()
