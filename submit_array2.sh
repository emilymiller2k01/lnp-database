#!/bin/bash
# submit_array2.sh -- Task 1.1 follow-ups: fill the grid, and repeat on the
# second response variable.
#
# WHAT THE FIRST ARRAY LEFT OPEN
#   (1) `linear` was never run with the structure_free preset, so the
#       "structure contributes X" comparison rests on one model class.
#   (2) Everything ran on rank_pct_in_block only. The plan calls for every
#       headline to be reported on BOTH responses -- a result that holds on
#       rank and on anchor_relative is much harder to dismiss as an artefact
#       of how the response was constructed.
#
# ON anchor_relative
#   Tier A only (6,884 rows, 24 blocks), so pass --tiers A. The column mixes two
#   bases -- log2_ratio and log_difference_native_base -- which are NOT on the
#   same scale. That would matter for a regression, but the primary metric is
#   Spearman WITHIN a block, and a block has one endpoint and therefore one
#   basis. Rank correlation is invariant to the monotonic difference between
#   them, so the mix is safe here and only here.
#
# ON FOLD COUNTS
#   `random` and `grouped_chem` yield a single fold each, so their fold-level
#   spread is a point. The per-block CSVs written alongside each result are the
#   distribution for those splits; the block is the unit of replication when
#   there is only one fold.
#
# USAGE
#   sbatch --array=0-11 submit_array2.sh

#SBATCH --job-name=lnp_t11b
#SBATCH --output=logs/lnp_t11b_%A_%a.out
#SBATCH --error=logs/lnp_t11b_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results

ENDPOINT="${1-reporter_luminescence}"

#           0       1       2       3       4       5       6       7       8       9       10      11
# 0-2   : linear x structure_free x 3 splits        -- fills the grid gap
# 3-8   : gbm/linear x 3 splits on anchor_relative  -- the second response
# 9-11  : scrambled control on anchor_relative      -- the control travels with it
MODELS=(  linear  linear  linear  gbm     gbm     gbm     linear  linear  linear  gbm     gbm     gbm    )
SPLITS=(  random  grouped_chem loso_publication \
                                  random  grouped_chem loso_publication \
                                                          random  grouped_chem loso_publication \
                                                                                  random  grouped_chem loso_publication )
PRESETS=( structure_free structure_free structure_free \
                                  full    full    full    full    full    full    full    full    full   )
RESP=(    rank_pct_in_block rank_pct_in_block rank_pct_in_block \
                                  anchor_relative anchor_relative anchor_relative \
                                                          anchor_relative anchor_relative anchor_relative \
                                                                                  anchor_relative anchor_relative anchor_relative )
TIERS=(   AB      AB      AB      A       A       A       A       A       A       A       A       A      )
SCRAMBLE=(""      ""      ""      ""      ""      ""      ""      ""      ""      --scramble --scramble --scramble)

i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-11}"
MODEL="${MODELS[$i]}"; SPLIT="${SPLITS[$i]}"; PRESET="${PRESETS[$i]}"
RESPONSE="${RESP[$i]}"; TIER="${TIERS[$i]}"; SCRAM="${SCRAMBLE[$i]}"

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"
python3 -c "import rdkit,sklearn,lightgbm;print('env ok')" \
    || { echo "FATAL: wrong environment -- see PATH line" >&2; exit 1; }

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; data.verify(); print('db hash OK')" \
    || { echo "FATAL: database changed since freeze" >&2; exit 1; }

TAG="${ENDPOINT:-all}_${MODEL}_${SPLIT}_${PRESET}_${RESPONSE}_tier${TIER}"
[ -n "$SCRAM" ] && TAG="${TAG}_SCRAMBLED"
echo "cell $i: model=$MODEL split=$SPLIT preset=$PRESET response=$RESPONSE tiers=$TIER${SCRAM:+  [SCRAMBLED]}"
echo

python3 -m lnp_bench.run --endpoint "$ENDPOINT" --model "$MODEL" \
    --split "$SPLIT" --preset "$PRESET" --response "$RESPONSE" \
    --tiers "$TIER" $SCRAM --out "results/${TAG}.csv"

echo
echo "done: results/${TAG}.csv"
