#!/bin/bash
# submit_array.sh -- the full Task 1.1 grid as a SLURM array.
#
# Task 1.1 is identical data, identical features, identical models, with only
# the split changing. The gap between splits is the paper's headline, so every
# cell of this grid must run under the same conditions -- which is another
# reason to submit rather than run interactively, where one cell could silently
# get different resources from another.
#
#   cells 0-5   2 models x 3 splits, full features      -- the headline grid
#   cells 6-8   structure-free baseline on each split   -- is it learning chemistry?
#   cells 9-11  SCRAMBLED-LABEL CONTROL on each split   -- is anything leaking?
#   = 12 jobs, array indices 0-11
#
# THE SCRAMBLE CELLS ARE PART OF THE GRID, NOT AN AFTERTHOUGHT.
# They shuffle the response within each block, so any apparent skill afterwards
# means the features encode block identity and NO other number in the run can be
# interpreted. Running them as a separate manual step invites forgetting them;
# two silent-failure bugs in this harness have already shipped results that
# looked fine, so the control runs every time.
#
# USAGE
#   sbatch --array=0-11 submit_array.sh                     # luminescence (run this first)
#   sbatch --array=0-11 submit_array.sh ""                  # all endpoint classes
#
# READ THE SCRAMBLE CELLS FIRST. If rho is not ~0 there, stop and find the leak
# before looking at anything else.
#
# Start with luminescence: it is 24,545 of the 31,377 modellable rows and 55 of
# the 87 blocks, so if the leakage gap is not visible there it will not be
# visible anywhere. Fastest route to knowing whether the premise holds.

#SBATCH --job-name=lnp_t11
#SBATCH --output=logs/lnp_t11_%A_%a.out
#SBATCH --error=logs/lnp_t11_%A_%a.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results

ENDPOINT="${1-reporter_luminescence}"

#         0      1       2             3             4                 5                 6        7        8        9      10     11
MODELS=( gbm    linear  gbm           linear        gbm               linear            gbm      gbm      gbm      gbm    gbm    gbm )
SPLITS=( random random  grouped_chem  grouped_chem  loso_publication  loso_publication  random   grouped_chem loso_publication \
         random grouped_chem loso_publication )
PRESETS=(full   full    full          full          full              full              structure_free structure_free structure_free \
         full   full   full )
SCRAMBLE=(""    ""      ""            ""            ""                ""                ""       ""       ""       --scramble --scramble --scramble)

i="${SLURM_ARRAY_TASK_ID:?submit with --array=0-11}"
MODEL="${MODELS[$i]}"
SPLIT="${SPLITS[$i]}"
PRESET="${PRESETS[$i]}"
SCRAM="${SCRAMBLE[$i]}"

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

TAG="${ENDPOINT:-all}_${MODEL}_${SPLIT}_${PRESET}"
[ -n "$SCRAM" ] && TAG="${TAG}_SCRAMBLED"
echo "cell $i: model=$MODEL split=$SPLIT preset=$PRESET endpoint=${ENDPOINT:-all}${SCRAM:+  [SCRAMBLED CONTROL]}"
echo

if [ -n "$ENDPOINT" ]; then
    python3 -m lnp_bench.run --endpoint "$ENDPOINT" --model "$MODEL" \
        --split "$SPLIT" --preset "$PRESET" $SCRAM --out "results/${TAG}.csv"
else
    python3 -m lnp_bench.run --model "$MODEL" --split "$SPLIT" \
        --preset "$PRESET" $SCRAM --out "results/${TAG}.csv"
fi

echo
echo "done: results/${TAG}.csv"
