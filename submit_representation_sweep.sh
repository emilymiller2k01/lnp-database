#!/bin/bash
# submit_representation_sweep.sh -- does a richer representation fix the leak?
#
# WHY: Section 3.5 shows that binary Morgan r=2 cannot separate chain-length
# homologues, that 68.2% of chemistry-grouped held-out structures therefore
# carry a fingerprint identical to a training structure, and concludes that
# "a count-based or longer-radius fingerprint would separate these cases".
# That last clause is a prediction the paper never tested. The reviewer is
# right that it should be.
#
# Six representations, identical in every other respect -- same splits, same
# model, same response, same aggregation -- so a difference between rows is
# the representation and nothing else:
#
#   morgan_r2_bin_2048         what the paper used
#   morgan_r2_count_2048       counts instead of presence
#   morgan_r3_count_2048       counts, one shell wider
#   morgan_r4_count_4096       counts, two shells wider, more bits
#   physchem                   explicit tail lengths, Tanford volume, packing
#                              proxy, basicity proxy (no fingerprint at all)
#   morgan_r2_count_physchem   both
#
# READ THE RESULTS IN THIS ORDER
#   1. collisions. If counts drop the 68.2% to near zero, the diagnosis in
#      Section 3.5 is confirmed.
#   2. the chemistry-grouped score. It should FALL as collisions vanish --
#      the 0.535 was inflated by them, and a lower number is the honest one.
#   3. the thirteen zero-overlap folds. This is the Section 5 question, and
#      the only column that can show a representation carrying information
#      across a library boundary. Section 3.9 puts the detectable shift in
#      their mean at 0.152.
#
# USAGE
#   sbatch submit_representation_sweep.sh
#   sbatch submit_representation_sweep.sh reporter_luminescence

#SBATCH --job-name=lnp_repsweep
#SBATCH --output=logs/lnp_repsweep_%j.out
#SBATCH --error=logs/lnp_repsweep_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=08:00:00

set -euo pipefail
mkdir -p logs results/representation

ENDPOINT=${1:-reporter_luminescence}

# sbatch gets a non-interactive shell, so conda's init block never runs and
# `conda activate` silently no-ops. Prepend the env directly. (See submit_bench.sh.)
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print(f'db hash OK: {f.db_sha256[:16]}... seed={f.seed}')" \
    || { echo "FATAL: database no longer matches FREEZE.md -- do not run" >&2; exit 1; }

REPS="morgan_r2_bin_2048 morgan_r2_count_2048 morgan_r3_count_2048 \
morgan_r4_count_4096 physchem morgan_r2_count_physchem"

# --- scores: every representation under every split --------------------------
for REP in $REPS; do
  for SPLIT in random grouped_chem loso_publication; do
    TAG="${ENDPOINT}_gbm_${SPLIT}_rep-${REP}"
    echo; echo "=== $REP / $SPLIT ==="
    python3 -m lnp_bench.run \
        --endpoint "$ENDPOINT" \
        --model gbm \
        --split "$SPLIT" \
        --representation "$REP" \
        --out "results/representation/${TAG}.csv"
  done
done

# --- the scrambled-label control, on the representation most likely to leak --
# A richer representation has more capacity to encode block identity, so the
# control is re-run rather than assumed to carry over from the binary one.
echo; echo "=== scrambled control / morgan_r2_count_physchem / loso ==="
python3 -m lnp_bench.run \
    --endpoint "$ENDPOINT" --model gbm --split loso_publication \
    --representation morgan_r2_count_physchem --scramble \
    --out "results/representation/${ENDPOINT}_gbm_loso_publication_rep-SCRAMBLED.csv"

# --- how much of a lookup each representation still permits ------------------
echo; echo "=== collisions ==="
python3 -m analysis.task_2_1_representation_collisions --endpoint "$ENDPOINT"

# --- collapse to the Table 4 statistic ---------------------------------------
echo; echo "=== study-level scores ==="
python3 -m analysis.task_2_2_representation_scores --endpoint "$ENDPOINT"

echo; echo "done"
