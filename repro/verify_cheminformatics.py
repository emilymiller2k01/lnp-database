#!/usr/bin/env python3
"""
verify_cheminformatics.py

Re-derive the canonical SMILES and full InChIKey of every stored lipid under the
current RDKit and compare against the values held in the database.

WHY THIS EXISTS:
  The published cheminformatics layer was built under RDKit 2022.09.5, which is
  no longer installed. Rather than assert that the standardisation is
  version-stable, this script measures it. The InChIKey is the key that drives
  lipid deduplication, cross-dataset matching and benchmark-split leakage
  control, so its reproducibility is what the paper's identity-level claims
  rest on; the canonical SMILES is a string and may legitimately differ between
  versions for the same molecule.

  A 5,000-lipid sample of this check is reported in repro/VERSIONS.md. This
  script runs it over all lipids, which is a SLURM job and not a login-node
  script: it parses and standardises >600,000 structures.

USAGE (login node, sample only):
  python repro/verify_cheminformatics.py /path/to/lnp.db --sample 5000

USAGE (full run, via SLURM):
  sbatch repro/verify_cheminformatics.sbatch
"""

import argparse
import csv
import random
import sqlite3
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--sample", type=int, default=None,
                    help="check a random sample of this size instead of all lipids")
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--include-swisslipids", action="store_true",
                    help="also check the 593,626 SwissLipids reference entries")
    ap.add_argument("--out", help="write per-lipid disagreements to this CSV")
    args = ap.parse_args()

    from rdkit import rdBase
    print(f"RDKit {rdBase.rdkitVersion}", flush=True)

    con = sqlite3.connect(f"file:{args.db_path}?mode=ro", uri=True)
    where = ("WHERE canonical_smiles IS NOT NULL AND canonical_smiles <> '' "
             "AND smiles IS NOT NULL")
    if not args.include_swisslipids:
        where += " AND lipid_class NOT LIKE 'SLM:%'"
    rows = con.execute(
        f"SELECT lipid_id, smiles, canonical_smiles, inchi_key, lipid_class "
        f"FROM lipids {where}").fetchall()
    con.close()
    print(f"candidate lipids: {len(rows)}", flush=True)

    if args.sample and args.sample < len(rows):
        random.seed(args.seed)
        rows = random.sample(rows, args.sample)
        print(f"checking a random sample of {len(rows)} (seed {args.seed})", flush=True)

    norm = rdMolStandardize.Normalizer()
    unch = rdMolStandardize.Uncharger()

    ok_smi = bad_smi = ok_key = bad_key = failed = 0
    disagreements = []
    for i, (lid, smi, stored_can, stored_key, cls) in enumerate(rows):
        if i and i % 50000 == 0:
            print(f"  {i}/{len(rows)}", flush=True)
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            failed += 1
            continue
        try:
            mol = unch.uncharge(norm.normalize(mol))
            can = Chem.MolToSmiles(mol)
            key = Chem.MolToInchiKey(mol)
        except Exception:                                        # noqa: BLE001
            failed += 1
            continue
        if can == stored_can:
            ok_smi += 1
        else:
            bad_smi += 1
            disagreements.append((lid, cls, "canonical_smiles", stored_can, can))
        if stored_key:
            if key == stored_key:
                ok_key += 1
            else:
                bad_key += 1
                disagreements.append((lid, cls, "inchi_key", stored_key, key))

    n = len(rows)
    print(f"\nchecked: {n}")
    print(f"  canonical SMILES reproduced exactly : {ok_smi} ({100 * ok_smi / n:.2f}%)")
    print(f"  canonical SMILES differing          : {bad_smi}")
    print(f"  InChIKey reproduced exactly         : {ok_key} ({100 * ok_key / n:.2f}%)")
    print(f"  InChIKey differing                  : {bad_key}")
    print(f"  parse/standardise failures          : {failed}")

    if args.out and disagreements:
        with open(args.out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["lipid_id", "lipid_class", "field", "stored", "recomputed"])
            w.writerows(disagreements)
        print(f"\nwrote {len(disagreements)} disagreements to {args.out}")

    # the InChIKey is the identity key; any disagreement there is a real problem
    return 1 if bad_key else 0


if __name__ == "__main__":
    sys.exit(main())
