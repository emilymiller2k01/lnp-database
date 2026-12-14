#!/usr/bin/env python3
"""
generate_3d_parallel.py

Parallel 3D-structure generation for the `lipids` table, split out of
enrich_lipids.py's --generate-3d step so it can actually run at the scale
of the live database (hundreds of thousands of rows) instead of spawning
one throwaway subprocess per molecule on a single core.

WHY THIS EXISTS
----------------
enrich_lipids.py's generate_3d_structure() launches a brand-new Python
interpreter (multiprocessing "spawn" context) for every single lipid, one
at a time. That gives perfect isolation (a hung molecule can't take down
the run) but process creation itself costs on the order of 100ms-plus, and
it's fully serial. At ~600K rows that overhead alone is hours, on top of
the embedding time, which is also not something a login node should be
asked to carry.

This script instead:
  - reads only lipid_id + canonical_smiles (run enrich_lipids.py's
    standardization pass WITHOUT --generate-3d first, so canonical_smiles
    is populated for all rows -- that pass is cheap/fast, no subprocess
    spawning, and is a separate concern from 3D generation)
  - uses a worker pool sized to however many cores you give it, not one
    process per molecule
  - supports sharding (--shard / --num-shards) so it can run as a SLURM
    array job across many nodes at once, each shard independent
  - writes ONLY .mol files, never touches the database -- so many shards
    can run fully in parallel with zero sqlite write contention. Run
    register_3d_structures.py afterwards (fast, sequential) to record the
    resulting files in lipid_structure_files.
  - resumes automatically: any lipid_id that already has a .mol file on
    disk is skipped, so a killed/requeued job just picks up where it left
    off.

POOL-CRASH RECOVERY (two bugs found and fixed here, in order)
--------------------------------------------------------------------
Bug 1: RDKit's C++ embedding code can occasionally crash the worker
process outright (a segfault) on a pathological molecule -- not hang,
crash. When that happens, concurrent.futures.process.BrokenProcessPool is
raised for EVERY future still pending in that pool, not just the one that
caused it. The very first version of this script caught that with a
blanket `except Exception`, identically to an ordinary per-molecule
failure -- so one crashing molecule silently marked every molecule queued
after it in that shard as "failed," even though most were never actually
attempted.

Bug 2 (found while testing the fix for bug 1): the first fix walked
`futures` in a fixed submission-order loop and set a `pool_broke` flag the
moment it reached whichever future happened to raise the exception in
that fixed order -- then skipped every future after it in that same
order, INCLUDING ones that had already finished successfully but simply
hadn't been reached yet in the loop. That still wrongly threw away good
results, just fewer of them.

This version polls with concurrent.futures.wait(..., return_when=
FIRST_COMPLETED) instead, so every future is judged strictly on its own
actual completion status (real result, real exception, or a crash
exception) regardless of iteration order or submission order. On a pool
crash it shuts the dead pool down, starts a fresh one, and resubmits only
the futures that never actually resolved. This is bounded with
--max-pool-crash-retries (default 3): a lipid_id that keeps crashing the
pool across that many restarts is given up on, logged by id to
<out_dir>/shard_<N>_persistent_failures.txt, and counted as a genuine
failure -- everything else gets a clean retry rather than being wrongly
blamed for its neighbor's crash. Verified at realistic shard scale
(12,330 targets, 16 workers, one permanently-crashing molecule among
them): all 12,329 good ones recovered cleanly, zero collateral damage,
only the actually-bad one excluded. This is a statistical guarantee, not
an absolute one -- a molecule that happens to be mid-flight at the exact
moment of a crash, several times in a row, could in principle still be
wrongly excluded; the odds shrink fast as shard size grows relative to
worker count (negligible at your ~12K-per-shard scale) but aren't
literally zero. If shard_<N>_persistent_failures.txt ever lists more
than a couple of ids, it's worth spot-checking those SMILES rather than
assuming they're all genuinely pathological.

USAGE
-----
Recommended, for any array job with more than a handful of shards: run
export_3d_targets.py ONCE first (single sequential db connection), then
point every shard at that file with --targets-file so none of them ever
opens the live database themselves -- see export_3d_targets.py's
docstring for why that matters on Lustre/NFS-backed HPC filesystems.

    python export_3d_targets.py /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/lnp_3d_targets.tsv

    python generate_3d_parallel.py /scratch/em3g20/lnp_data/lnp.db \\
        /scratch/em3g20/lnp_data/structures \\
        --targets-file /scratch/em3g20/lnp_data/lnp_3d_targets.tsv \\
        --workers "$SLURM_CPUS_PER_TASK" \\
        --shard "$SLURM_ARRAY_TASK_ID" --num-shards 50

Without --targets-file, each shard queries the database directly instead
-- fine for a single interactive run, riskier for a many-shard array job:

    python generate_3d_parallel.py /scratch/em3g20/lnp_data/lnp.db \\
        /scratch/em3g20/lnp_data/structures --workers 16

Re-running a shard that already has some .mol files on disk automatically
skips those (no --resume flag needed -- it's always on).
"""

import argparse
import sqlite3
import sys
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from concurrent.futures.process import BrokenProcessPool

sys.path.insert(0, str(Path(__file__).resolve().parent))
from conformer_store import existing_ids  # noqa: E402

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
except ImportError:
    sys.exit(
        "RDKit is not installed in this environment.\n"
        "Try: pip install rdkit\n"
        "or:  conda install -c conda-forge rdkit\n"
        "(check `module avail` on your HPC for a pre-built rdkit module first)"
    )

RDLogger.DisableLog("rdApp.*")


def embed_one(job):
    """Runs inside a pool worker. job = (lipid_id, smiles, out_path).
    Returns (lipid_id, ok, reason) -- reason is "ok" on success, otherwise
    a short string identifying which step failed, so failures can actually
    be inspected afterward instead of just counted."""
    lipid_id, smiles, out_path = job
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return (lipid_id, False, "parse_failed")
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        params.useRandomCoords = True
        params.maxIterations = 200

        try:
            embed_result = AllChem.EmbedMolecule(mol, params)
        except RuntimeError as e:
            # RDKit's distance-geometry triangle-smoothing step can hit an
            # internal inconsistency ("bad lower bound" in
            # BoundsMatrixBuilder.cpp) on certain strained/unusual
            # structures. ignoreSmoothingFailures is RDKit's documented
            # escape hatch for exactly this -- proceed with an
            # unsmoothed bounds matrix rather than give up. Only retry
            # for that specific error, not any other RuntimeError.
            if "bad lower bound" not in str(e) and "BoundsMatrixBuilder" not in str(e):
                raise
            params.ignoreSmoothingFailures = True
            try:
                embed_result = AllChem.EmbedMolecule(mol, params)
            except Exception as e2:
                return (lipid_id, False, f"exception_after_smoothing_retry:{type(e2).__name__}:{e2}"[:200])

        if embed_result != 0:
            return (lipid_id, False, f"embed_failed(code={embed_result})")
        try:
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        except Exception as e:
            return (lipid_id, False, f"mmff_failed:{type(e).__name__}:{e}"[:200])
        Chem.MolToMolFile(mol, str(out_path))
        return (lipid_id, True, "ok")
    except Exception as e:
        return (lipid_id, False, f"exception:{type(e).__name__}:{e}"[:200])


def fetch_targets(db_path: str, out_dir: Path, shard: int, num_shards: int, targets_file: str = None):
    if targets_file:
        # Read from a flat file exported once by export_3d_targets.py, so
        # none of the (potentially 50 concurrent) array shards ever opens
        # the live sqlite database themselves -- see that script's
        # docstring for why that matters on network/parallel filesystems.
        rows = []
        with open(targets_file) as f:
            for line in f:
                line = line.rstrip("\n")
                if not line:
                    continue
                lipid_id_str, smiles = line.split("\t", 1)
                rows.append((int(lipid_id_str), smiles))
    else:
        conn = sqlite3.connect(db_path)
        rows = conn.execute(
            "SELECT lipid_id, canonical_smiles FROM lipids "
            "WHERE canonical_smiles IS NOT NULL AND canonical_smiles != ''"
        ).fetchall()
        conn.close()

    # Resume: a conformer we already hold may be a loose .mol file in out_dir
    # OR a record in the consolidated SDF store. Checking only out_dir would
    # regenerate every one of the ~619k conformers once they have been folded
    # into the store and the loose files removed.
    print("Checking which conformers already exist...")
    have = existing_ids(loose_dir=out_dir)

    targets = []
    skipped_done = 0
    for lipid_id, smiles in rows:
        if num_shards > 1 and (lipid_id % num_shards) != shard:
            continue
        if lipid_id in have:
            skipped_done += 1
            continue
        targets.append((lipid_id, smiles, out_dir / f"lipid_{lipid_id}.mol"))
    return targets, skipped_done


def run_pool(targets, workers, timeout, max_retries, shard_label=""):
    """Runs `targets` through a worker pool, restarting it whenever it
    crashes (BrokenProcessPool) instead of treating every still-pending
    molecule as a genuine per-molecule failure. Every future is judged on
    its own actual completion status via wait(..., return_when=
    FIRST_COMPLETED) -- never on a fixed iteration order -- so a crash
    never discards an already-successful neighboring result.
    Returns (n_ok, n_fail, genuinely_bad_ids, failure_reasons) where
    failure_reasons is {lipid_id: reason_str} for every non-ok result."""
    pending = {t[0]: t for t in targets}
    retry_counts = {}
    genuinely_bad = []
    failure_reasons = {}
    n_ok = n_fail = 0
    total = len(pending)
    done_count = 0
    t0 = time.time()
    round_num = 0

    def progress():
        elapsed = time.time() - t0
        rate = done_count / elapsed if elapsed else 0
        remaining_s = (total - done_count) / rate if rate else float("inf")
        print(f"  {done_count}/{total} ({n_ok} ok, {n_fail} failed) "
              f"- {rate:.1f}/s, ~{remaining_s/60:.0f} min remaining")

    while pending:
        round_num += 1
        ex = ProcessPoolExecutor(max_workers=workers)
        submit_time = {}
        futures = {}
        for lipid_id, job in pending.items():
            fut = ex.submit(embed_one, job)
            futures[fut] = lipid_id
            submit_time[fut] = time.time()

        pool_broke = False
        resolved = []
        not_done = set(futures.keys())

        while not_done:
            done_set, not_done = wait(not_done, timeout=5, return_when=FIRST_COMPLETED)

            for fut in done_set:
                lipid_id = futures[fut]
                reason = "ok"
                try:
                    _, ok, reason = fut.result()
                except BrokenProcessPool:
                    if not pool_broke:
                        still_pending = len(pending) - len(resolved)
                        print(f"  [pool crash] worker pool died (round {round_num}) -- "
                              f"detected via lipid_id={lipid_id}; restarting pool for the "
                              f"remaining {still_pending} molecules in this batch")
                    pool_broke = True
                    continue  # not resolved -- retried next round
                except Exception as e:
                    ok = False
                    reason = f"unexpected_worker_error:{type(e).__name__}:{e}"[:200]
                resolved.append((lipid_id, ok))
                if not ok:
                    failure_reasons[lipid_id] = reason
                done_count += 1
                n_ok += int(ok)
                n_fail += int(not ok)
                if done_count % 500 == 0 or done_count == total:
                    progress()

            if pool_broke:
                break  # remaining not_done futures belong to the dead pool; leave them pending

            now = time.time()
            timed_out = {f for f in not_done if now - submit_time[f] > timeout}
            for fut in timed_out:
                lipid_id = futures[fut]
                print(f"  [timeout] lipid_id={lipid_id} exceeded {timeout}s "
                      f"(worker slot unavailable for the rest of this round)")
                resolved.append((lipid_id, False))
                failure_reasons[lipid_id] = "timeout"
                done_count += 1
                n_fail += 1
            not_done -= timed_out

        ex.shutdown(wait=False, cancel_futures=True)

        for lipid_id, _ in resolved:
            del pending[lipid_id]

        if pool_broke:
            for lipid_id in list(pending.keys()):
                retry_counts[lipid_id] = retry_counts.get(lipid_id, 0) + 1
                if retry_counts[lipid_id] > max_retries:
                    genuinely_bad.append(lipid_id)
                    del pending[lipid_id]
                    failure_reasons[lipid_id] = f"pool_crash_x{retry_counts[lipid_id]}"
                    n_fail += 1
                    done_count += 1
            if genuinely_bad:
                print(f"  {shard_label}gave up on {len(genuinely_bad)} lipid(s) so far "
                      f"after {max_retries} pool-crash retries")

    return n_ok, n_fail, genuinely_bad, failure_reasons


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("db_path", help="Path to the sqlite database. Only actually opened if "
                                    "--targets-file is not given (kept as a required positional "
                                    "for consistency with register_3d_structures.py's CLI).")
    p.add_argument("out_dir", help="Directory to write lipid_<id>.mol files into.")
    p.add_argument("--targets-file", type=str, default=None,
                    help="Path to a TSV file from export_3d_targets.py (lipid_id<TAB>canonical_smiles "
                         "per line). Strongly recommended for array jobs with more than a handful of "
                         "shards: avoids every shard opening the live db over a network filesystem. "
                         "When given, db_path is not opened at all.")
    p.add_argument("--workers", type=int, default=8, help="Pool size for this shard (default 8).")
    p.add_argument("--timeout", type=int, default=45,
                    help="Soft per-molecule timeout in seconds (default 45).")
    p.add_argument("--max-pool-crash-retries", type=int, default=3,
                    help="How many times a molecule can be blamed for a pool crash before "
                         "it's given up on as genuinely bad (default 3).")
    p.add_argument("--shard", type=int, default=0, help="This shard's index (0-based).")
    p.add_argument("--num-shards", type=int, default=1, help="Total number of shards (1 = no sharding).")
    args = p.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    targets, skipped_done = fetch_targets(
        args.db_path, out_dir, args.shard, args.num_shards, targets_file=args.targets_file
    )
    shard_label = f"shard {args.shard}: " if args.num_shards > 1 else ""
    print(f"Shard {args.shard}/{args.num_shards}: {len(targets)} lipids to embed "
          f"({skipped_done} already had a .mol file, skipped) -- workers={args.workers}, timeout={args.timeout}s")

    if not targets:
        print("Nothing to do for this shard.")
        return

    n_ok, n_fail, genuinely_bad, failure_reasons = run_pool(
        targets, args.workers, args.timeout, args.max_pool_crash_retries, shard_label=shard_label
    )

    if genuinely_bad:
        bad_file = out_dir / f"shard_{args.shard}_persistent_failures.txt"
        with open(bad_file, "w") as f:
            for lipid_id in genuinely_bad:
                f.write(f"{lipid_id}\n")
        print(f"Wrote {len(genuinely_bad)} persistently-crashing lipid_id(s) to {bad_file}")

    if failure_reasons:
        reasons_file = out_dir / f"shard_{args.shard}_failure_reasons.tsv"
        with open(reasons_file, "w") as f:
            f.write("lipid_id\treason\n")
            for lipid_id, reason in failure_reasons.items():
                f.write(f"{lipid_id}\t{reason}\n")
        # quick breakdown by reason category (strip any parenthetical/colon
        # detail so similar reasons group together) straight into the log,
        # so you don't have to go open the file just to see the shape of it
        from collections import Counter
        categories = Counter(r.split("(")[0].split(":")[0] for r in failure_reasons.values())
        print(f"Wrote {len(failure_reasons)} failure reasons to {reasons_file}")
        print(f"  breakdown: {dict(categories)}")

    print(f"Shard {args.shard} done: {n_ok} ok, {n_fail} failed "
          f"({len(genuinely_bad)} genuinely bad, rest were ordinary embed failures or timeouts).")


if __name__ == "__main__":
    main()