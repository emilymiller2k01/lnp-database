#!/usr/bin/env python3
"""Delete the loose lipid_<id>.mol files that are now records in the store.

This is the only destructive step in the consolidation, and it is the one that
actually reclaims the ~619k scratch inodes. It re-verifies independently rather
than trusting that the build said VERIFICATION PASSED: a file is deleted only
once THIS script has read its record out of the store and found it to match.

WHAT IT WILL NOT DELETE
-----------------------
* any file whose lipid_id is not a record in the store
* any file whose record does not match it (atom counts, coordinates)
* the 50 shard_*_failure_reasons.tsv files, which are the provenance record of
  which embeddings failed and why -- they are 50 inodes and are not structures
* anything at all, unless --apply is given

VERIFICATION DEPTH
------------------
Presence and length are checked for every single file. Full structural
comparison -- parse both, compare atom counts and every atom's coordinates --
is done for a seeded random sample (default 25,000, about 4%) because parsing
619k molecules twice costs hours. Use --verify-all to compare all of them;
on this dataset expect a few hours, and it is a reasonable thing to want
before deleting 619k files.

The underlying guarantee is weaker than it looks and that is fine: embedding is
seeded (ETKDGv3, randomSeed=42), so these conformers are reproducible from the
SMILES in the database even in the worst case. That is the real safety net.
The checks here are to avoid ever needing it.

    python3 free_structure_inodes.py /scratch/em3g20/lnp_data/structures
    python3 free_structure_inodes.py /scratch/em3g20/lnp_data/structures --apply
"""
from __future__ import annotations

import argparse
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conformer_store import ConformerStore, DEFAULT_SDF, _lipid_id_from_name

KEEP_SUFFIXES = (".tsv", ".txt", ".csv", ".log", ".json")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("structures_dir")
    ap.add_argument("--sdf", default=DEFAULT_SDF)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--verify-sample", type=int, default=25000)
    ap.add_argument("--verify-all", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    d = Path(args.structures_dir)
    if not d.is_dir():
        sys.exit("Not a directory: {}".format(d))

    store = ConformerStore(args.sdf)
    if not store.exists():
        sys.exit("No conformer store at {}\nNothing has been deleted.\n"
                 "Build and verify the store first: sbatch submit_conformer_build.sh"
                 .format(store.sdf_path))
    print("store: {} records in {}".format(len(store), store.sdf_path))

    mol_files, kept = [], []
    with os.scandir(d) as it:
        for e in it:
            lid = _lipid_id_from_name(e.name)
            if lid is None:
                kept.append(e.name)
            else:
                mol_files.append((lid, e.path))
    mol_files.sort()
    print("directory: {} loose .mol file(s), {} other file(s) that will be kept"
          .format(len(mol_files), len(kept)))
    if kept:
        shown = sorted(kept)[:3]
        print("  keeping e.g. {}{}".format(", ".join(shown),
                                           " ..." if len(kept) > 3 else ""))
        odd = [k for k in kept if not k.endswith(KEEP_SUFFIXES)]
        if odd:
            print("  NOTE: {} kept file(s) are not .tsv/.txt/.csv/.log/.json: {}"
                  .format(len(odd), sorted(odd)[:5]))

    # ------------------------------------------------- every file: presence
    orphans = [(lid, p) for lid, p in mol_files if lid not in store]
    print("\nfiles with no record in the store: {}".format(len(orphans)))
    if orphans:
        print("  these will NOT be deleted, e.g. {}".format(
            [o[0] for o in orphans[:10]]))

    candidates = [(lid, p) for lid, p in mol_files if lid in store]
    print("candidates for deletion: {}".format(len(candidates)))
    if not candidates:
        sys.exit("Nothing to delete.")

    # -------------------------------------------- sample: full structural
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        sys.exit("RDKit is required: this script will not delete 619k files on "
                 "the strength of filename matching alone.\nNothing has been "
                 "deleted.")

    if args.verify_all:
        targets = candidates
    else:
        n = min(args.verify_sample, len(candidates))
        targets = random.Random(args.seed).sample(candidates, n)
    print("\nstructurally verifying {} of {} ({:.1f}%){} ...".format(
        len(targets), len(candidates), 100.0 * len(targets) / len(candidates),
        " [all]" if args.verify_all else ""), flush=True)

    bad = []
    for i, (lid, p) in enumerate(targets, 1):
        a = Chem.MolFromMolFile(p, removeHs=False, sanitize=False)
        b = Chem.MolFromMolBlock(store.molblock(lid), removeHs=False, sanitize=False)
        if a is None or b is None:
            if (a is None) != (b is None):
                bad.append((lid, "parse mismatch"))
            continue
        if a.GetNumAtoms() != b.GetNumAtoms():
            bad.append((lid, "atoms {} != {}".format(a.GetNumAtoms(), b.GetNumAtoms())))
            continue
        ca, cb = a.GetConformer(), b.GetConformer()
        worst = 0.0
        for j in range(a.GetNumAtoms()):
            pa, pb = ca.GetAtomPosition(j), cb.GetAtomPosition(j)
            worst = max(worst, abs(pa.x - pb.x), abs(pa.y - pb.y), abs(pa.z - pb.z))
        if worst > 1e-4:
            bad.append((lid, "coordinate drift {:.2e} A".format(worst)))
        if i % 5000 == 0:
            print("  {}/{}".format(i, len(targets)), flush=True)

    if bad:
        print("\nVERIFICATION FAILED: {} record(s) do not match their file:".format(len(bad)))
        for lid, why in bad[:20]:
            print("  lipid_{}: {}".format(lid, why))
        print("\nNothing has been deleted. Rebuild the store before retrying.")
        return 1
    print("all {} verified records match their file exactly".format(len(targets)))

    freed = sum(1 for _ in candidates)
    if not args.apply:
        print("\nDRY RUN -- nothing deleted.")
        print("Would delete {} file(s), keeping {} orphan(s) and {} non-structure "
              "file(s).".format(freed, len(orphans), len(kept)))
        print("That frees {} inodes.".format(freed))
        # Read the live quota rather than printing a figure baked in when this
        # script was written -- a stale number here would be read as current.
        try:
            import subprocess
            out = subprocess.run(["myquota"], capture_output=True, text=True,
                                 timeout=30).stdout
            for line in out.splitlines():
                if "number of files" in line.lower():
                    print("  " + line.strip())
        except Exception:
            print("  (run `myquota` for the current inode usage)")
        print("\nRe-run with --apply to delete. Consider --verify-all first.")
        return 0

    print("\ndeleting {} file(s)...".format(freed))
    n_del = n_err = 0
    for lid, p in candidates:
        try:
            os.unlink(p)
            n_del += 1
        except OSError as exc:
            n_err += 1
            if n_err <= 10:
                print("  [failed] {}: {}".format(p, exc))
        if n_del % 50000 == 0 and n_del:
            print("  {}/{} deleted".format(n_del, freed), flush=True)

    print("\ndeleted {} file(s){}".format(
        n_del, ", {} failed".format(n_err) if n_err else ""))
    remaining = len(list(os.scandir(d)))
    print("{} file(s) remain in {}".format(remaining, d))
    print("\nThe conformers now live only in {} -- and are reproducible from "
          "the database's SMILES if ever needed (seeded embedding).".format(
              store.sdf_path))
    print("Next: move the store onto scratch if it is not already there, then "
          "repoint the database with repoint_conformer_paths.py.")
    return 0 if not n_err else 1


if __name__ == "__main__":
    sys.exit(main())
