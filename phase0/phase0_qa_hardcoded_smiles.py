#!/usr/bin/env python3
"""
phase0_qa_hardcoded_smiles.py  --  verify every SMILES typed by hand into a loader.

WHY:
  Most sources ship structures in a CSV. But papers often give a lipid's name
  and vendor and nothing else, so about a dozen loaders carry SMILES
  transcribed by hand from an IUPAC name or a supplier page. Each one is a
  hand-copied string with no check on it, and a single dropped carbon is
  invisible: the SMILES still parses, still standardises, still generates a
  conformer, and still trains a model -- on a molecule that was never tested.

  That is exactly how DLin-MC3-DMA came to be stored as C42H77NO2 in
  32_load_im2024_crispr_cas9_lnp.py, and how the error then propagated into
  33_load_lu2025_spleen_tropic_lnp.py, which reused the same entry by design.

WHAT IT DOES:
  Extracts every hardcoded SMILES, computes its formula, mass and InChIKey,
  and where a published formula is known, compares them. A MISMATCH means one
  of the two is wrong -- not necessarily the loader. The reference table itself
  was wrong about DODAP once.

  A formula match is a screen, not proof: constitutional isomers share a
  formula. Confirm identity on InChIKey.

USAGE:
  python phase0_qa_hardcoded_smiles.py [--scripts DIR] [--csv out.csv]
"""

import argparse
import csv
import pathlib
import re
import sys

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    sys.exit("RDKit required: /home/em3g20/.conda/envs/lsd/bin/python " + __file__)

# Published formula, average mass, CAS. Verified against supplier catalogue
# entries. Extend as more are confirmed; leave a lipid out rather than guess.
KNOWN = {
    "DLIN-MC3-DMA": ("C43H79NO2", 642.1, "1224606-06-7"),
    "MC3": ("C43H79NO2", 642.1, "1224606-06-7"),
    "DLIN-KC2-DMA": ("C43H79NO2", 642.1, "1190197-97-7"),
    "KC2": ("C43H79NO2", 642.1, "1190197-97-7"),
    "ALC-0315": ("C48H95NO5", 766.3, "2036272-55-4"),
    "SM-102": ("C44H87NO5", 710.2, "2089251-47-6"),
    "SM102": ("C44H87NO5", 710.2, "2089251-47-6"),
    "DODAP": ("C41H77NO4", 648.1, "127512-29-2"),
    "DOTAP": ("C42H80NO4+", 663.1, "132172-61-3"),
    "DLINDMA": ("C41H77NO2", 616.1, "871258-12-7"),
    "DLIN-DMA": ("C41H77NO2", 616.1, "871258-12-7"),
    "C12-200": ("C70H145N5O5", 1137.0, "1220890-25-4"),
    "5A2-SC8": ("C93H173N5O20S5", 1841.8, "1857341-90-2"),
    "OF-02": ("C84H152N4O6", 1314.2, "1883431-67-1"),
    "DSPC": ("C44H88NO8P", 790.1, "816-94-4"),
    "DOPE": ("C41H78NO8P", 744.0, "4004-05-1"),
    "CHOLESTEROL": ("C27H46O", 386.7, "57-88-5"),
}

FIELD = re.compile(r'(common_name|lipid_code|lipid_class|smiles)\s*=\s*"((?:[^"\\]|\\.)*)"')
# Some loaders pass the name positionally: get_or_create_lipid(conn, DS, "DSPC",
# "helper", lipid_code="816-94-4", ...) -- where lipid_code holds a CAS number,
# not a name. Capture the positional name so those are not reported as "816-94-4".
POSITIONAL = re.compile(r'get_or_create_lipid\(\s*\w+\s*,\s*\w+\s*,\s*"([^"]+)"')
CAS_LIKE = re.compile(r"^\d{2,7}-\d{2}-\d$")


def unescape(val):
    # SMILES contain backslashes for cis/trans bonds; only Python-level escapes
    # should be resolved, and only when the source actually doubled them.
    return val.replace("\\\\", "\\")


def extract(path):
    """Pull (name, code, class, smiles) tuples out of a loader script."""
    out, cur, pending_name = [], {}, None
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        m = POSITIONAL.search(line)
        if m:
            pending_name = m.group(1)
        for key, val in FIELD.findall(line):
            if key == "smiles":
                cur["smiles"] = unescape(val)
                cur["line"] = lineno
                if pending_name and not cur.get("common_name"):
                    cur["common_name"] = pending_name
                # a name that is really a CAS number is not a name
                if CAS_LIKE.match(cur.get("lipid_code", "")) and pending_name:
                    cur["common_name"] = pending_name
                out.append(dict(cur))
                cur, pending_name = {}, None
            else:
                if key == "common_name" and "common_name" in cur:
                    cur = {}
                cur[key] = val
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scripts", default="/iridisfs/home/em3g20/lnp/populate_scripts")
    ap.add_argument("--csv", default="phase0_hardcoded_smiles_check.csv")
    args = ap.parse_args()

    rows = []
    for path in sorted(pathlib.Path(args.scripts).glob("*.py")):
        for e in extract(path):
            smi = e.get("smiles", "")
            # placeholders like "UNKNOWN:C16-8", and SMILES quoted inside
            # docstrings, are not real entries
            if not smi or smi.startswith("UNKNOWN:"):
                continue
            mol = Chem.MolFromSmiles(smi)
            if mol is None and not e.get("common_name"):
                continue
            formula = rdMolDescriptors.CalcMolFormula(mol) if mol else ""
            mw = f"{Descriptors.MolWt(mol):.1f}" if mol else ""
            key = Chem.inchi.MolToInchiKey(mol) if mol else ""
            name = (e.get("common_name") or e.get("lipid_code") or "").strip()
            lookup = re.sub(r"\s*\(.*?\)", "", name).upper().strip()
            exp_f, exp_mw, cas = KNOWN.get(lookup, ("", "", ""))
            if not mol:
                verdict = "PARSE_FAILED"
            elif not exp_f:
                verdict = "no reference"
            elif formula == exp_f:
                verdict = "OK"
            else:
                verdict = "MISMATCH"
            rows.append({"script": path.name, "line": e.get("line", ""), "name": name,
                         "lipid_class": e.get("lipid_class", ""), "formula": formula,
                         "mw": mw, "expected_formula": exp_f, "expected_mw": exp_mw,
                         "verdict": verdict, "cas": cas, "inchikey": key, "smiles": smi})

    bad = [r for r in rows if r["verdict"] in ("MISMATCH", "PARSE_FAILED")]
    unref = [r for r in rows if r["verdict"] == "no reference"]
    ok = [r for r in rows if r["verdict"] == "OK"]
    print(f"hardcoded SMILES found: {len(rows)}   "
          f"verified OK: {len(ok)}   mismatched: {len(bad)}   no reference: {len(unref)}")

    if bad:
        print("\n*** NEEDS ATTENTION ***")
        for r in bad:
            print(f"  {r['script']}:{r['line']}  {r['name']}")
            print(f"     stored {r['formula']} ({r['mw']})  expected {r['expected_formula']} "
                  f"({r['expected_mw']})  CAS {r['cas']}")
    print("\nverified against a published formula:")
    for r in ok:
        print(f"  OK   {r['name'][:26]:28s} {r['formula']:16s} {r['script']}:{r['line']}")

    if unref:
        print(f"\nno published formula on file ({len(unref)}) -- these are the ones to look up:")
        seen = set()
        for r in sorted(unref, key=lambda x: x["name"]):
            if r["name"] in seen:
                continue
            seen.add(r["name"])
            print(f"  ?    {r['name'][:26]:28s} {r['formula']:16s} {r['mw']:>8s}  "
                  f"{r['script']}:{r['line']}")

    with open(args.csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
