#!/bin/bash
# submit_3d_array.sh -- template SLURM array job for generate_3d_parallel.py
#
# This is a TEMPLATE: adjust --partition, --time, module/conda lines, and
# the shard count to match your account's queues and the actual size of
# your `lipids` table. Nothing here has been run against your cluster --
# check `sinfo`/`sacctmgr show associations` for your real partition
# names and per-job core/time limits before submitting.
#
# Sizing guidance: pick --array and --cpus-per-task so that
# (num_shards * cpus_per_task) is roughly your usable core budget, and
# each shard's row count (~total_lipids / num_shards) finishes comfortably
# inside --time at whatever per-molecule rate you observe in the first
# shard's log. Start with a small --array (e.g. 0-3) and a short --time
# as a smoke test before committing to the full shard count.
#
# IMPORTANT: run the export step below ONCE, before submitting this array
# job, and not as part of it. With 50 shards potentially starting around
# the same moment, having every shard open the live sqlite db itself is
# exactly the access pattern that trips up locking on network/parallel
# filesystems (Lustre, NFS) -- see export_3d_targets.py's docstring. One
# sequential export removes that risk for the whole array.
#
#   python export_3d_targets.py /scratch/em3g20/lnp_data/lnp.db /scratch/em3g20/lnp_data/lnp_3d_targets.tsv
#
# Then submit this array job, which reads that file instead.
#
# NOTE: paths below point at /scratch/em3g20/lnp_data/ (moved here from
# /home/em3g20/lnp/ after home hit its 204800-file quota hard limit --
# see export_3d_targets.py's docstring history / project memory for why).
# Scratch has much more headroom, but check your cluster's scratch purge
# policy before treating it as lnp.db's permanent home -- back the db
# file up somewhere durable periodically.

#SBATCH --job-name=lnp_3d
#SBATCH --array=0-49                # 50 shards -- adjust to your row count / core budget
#SBATCH --cpus-per-task=16          # workers per shard -- match to your node's core count
#SBATCH --time=12:00:00             # adjust after seeing the smoke-test rate
#SBATCH --mem=32G
#SBATCH --nodes=2
#SBATCH --output=logs/lnp_3d_%A_%a.out
#SBATCH --error=logs/lnp_3d_%A_%a.err

mkdir -p logs

# --- activate your environment ---
# sbatch runs this as a NON-interactive shell, so .bashrc's conda-init
# block (guarded by `[ -z "$PS1" ] && return` in most default .bashrc
# files) is never reached -- `conda activate` here would silently no-op
# and fall back to whatever bare python3 is on the compute node's default
# PATH, which is exactly what caused near-total embed failures on a
# real run (valid db, valid SMILES, wrong/different RDKit build). Prepend
# the known-good env's bin dir directly instead -- confirmed via
# `python3 -c "import rdkit; print(rdkit.__file__)"` interactively:
export PATH="/home/em3g20/.conda/envs/learning-to-doubt/bin:$PATH"

# verify it actually took, right in the job log, before doing any real
# work -- catches this exact failure mode immediately instead of burning
# a full array run on it again
echo "python3: $(which python3)"
python3 -c "import rdkit; print('rdkit:', rdkit.__version__, rdkit.__file__)" || {
    echo "FATAL: RDKit import failed in this job's environment -- check the PATH line above" >&2
    exit 1
}

DB=/scratch/em3g20/lnp_data/lnp.db
TARGETS=/scratch/em3g20/lnp_data/lnp_3d_targets.tsv   # from export_3d_targets.py -- run that first, once
OUT=/scratch/em3g20/lnp_data/structures
NUM_SHARDS=50   # must match --array above (array indices 0..NUM_SHARDS-1)

python generate_3d_parallel.py "$DB" "$OUT" \
    --targets-file "$TARGETS" \
    --workers "$SLURM_CPUS_PER_TASK" \
    --shard "$SLURM_ARRAY_TASK_ID" \
    --num-shards "$NUM_SHARDS" \
    --timeout 300

# After ALL array tasks finish, run these once (sequentially, not part of
# this array job).
#
# $OUT is now a STAGING directory, not the permanent home. Conformers live as
# records in one multi-record SDF (see conformer_store.py): 619k loose files
# were 37% of the scratch inode quota, which is what made the filesystem stop
# accepting writes. Fold the newly embedded ones into the store, then register:
#
#   python conformer_store.py append --staging-dir "$OUT" --delete
#   python register_3d_structures.py "$DB" "$OUT"
#
# register_3d_structures.py is the one step that DOES need the live db, since
# it's the step that writes to it. The shards above already skip anything
# already in the store, so re-running this array costs nothing.
#
# Leaving the loose files in place also works -- nothing breaks -- but they
# accumulate against the inode quota again. --delete removes only files whose
# record is verified present in the store.