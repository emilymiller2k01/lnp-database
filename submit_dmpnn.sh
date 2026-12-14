#!/bin/bash
# submit_dmpnn.sh -- a graph neural network under the frozen splits.
#
# WHY, GIVEN SECTION 2.2.2 DECLINED ONE: that section declined a third
# architecture for RANKING, and that argument stands -- this benchmark cannot
# resolve a difference the size of an architecture gap (Section 3.9). But
# gradient boosting and ridge both read the same precomputed Morgan vector, so
# neither can answer the objection that the collapse belongs to the
# FINGERPRINT rather than to the data. A model that reads the molecular graph
# can, and that is the question it is asked here: not "is it better", but
# "does anything cross a library boundary" -- the thirteen zero-overlap folds,
# where a shift of 0.152 in the mean is detectable at 80% power.
#
# The architecture is the Chemprop D-MPNN reimplemented in plain PyTorch
# (lnp_bench/dmpnn.py), at its published defaults, untuned, with the
# formulation block and stored descriptors as global features. The structural
# information it receives is the graph alone -- the `graph` representation
# carries no fingerprint.
#
# ENVIRONMENT: torch is NOT in the frozen environment of Section 2.2.8, and it
# is not added to it. /home/em3g20/envs/lnpgnn is that environment plus
# torch, with everything else inherited unchanged, so every other number in
# the paper still comes from the environment it was computed in.
#
# USAGE
#   sbatch submit_dmpnn.sh
#   sbatch submit_dmpnn.sh reporter_luminescence

#SBATCH --job-name=lnp_dmpnn
#SBATCH --output=logs/lnp_dmpnn_%j.out
#SBATCH --error=logs/lnp_dmpnn_%j.err
#SBATCH --partition=swarm_a100,a100,swarm_h100,quad_h200,dual_h200
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results/representation

ENDPOINT=${1:-reporter_luminescence}

export PATH="/home/em3g20/envs/lnpgnn/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"
python3 -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())" \
    || { echo "FATAL: torch environment missing -- see the header" >&2; exit 1; }

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print(f'db hash OK: {f.db_sha256[:16]}... seed={f.seed}')" \
    || { echo "FATAL: database no longer matches FREEZE.md -- do not run" >&2; exit 1; }

# the forward pass, the reverse-bond bookkeeping and the determinism, checked
# before 36 folds are spent on them
echo; echo "=== dmpnn self-check ==="
python3 -m analysis.task_2_4_dmpnn_check \
    || { echo "FATAL: dmpnn self-check failed -- do not trust the folds" >&2; exit 1; }

for SPLIT in random grouped_chem loso_publication; do
    TAG="${ENDPOINT}_dmpnn_${SPLIT}_rep-graph"
    echo; echo "=== dmpnn / $SPLIT ==="
    python3 -m lnp_bench.run \
        --endpoint "$ENDPOINT" \
        --model dmpnn \
        --split "$SPLIT" \
        --representation graph \
        --out "results/representation/${TAG}.csv"
done

# A learned representation has far more capacity to encode block identity than
# a fixed fingerprint, so the scrambled-label control is mandatory here rather
# than inherited.
echo; echo "=== scrambled control / dmpnn / loso ==="
python3 -m lnp_bench.run \
    --endpoint "$ENDPOINT" --model dmpnn --split loso_publication \
    --representation graph --scramble \
    --out "results/representation/${ENDPOINT}_dmpnn_loso_publication_rep-SCRAMBLED.csv"

echo; echo "=== study-level scores ==="
python3 -m analysis.task_2_2_representation_scores --endpoint "$ENDPOINT"

echo; echo "done"
