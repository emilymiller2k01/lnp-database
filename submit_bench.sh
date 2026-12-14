#!/bin/bash
# submit_bench.sh -- SLURM job for lnp_bench experiments (Paper 1, Task 1.1).
#
# WHY THIS EXISTS: lnp_bench must not be run on the login node. A single GBM
# fit with LightGBM's default n_jobs=-1 took a thread per core and made the
# node unresponsive for everyone on it -- `ls` and `uptime` were timing out at
# 60s. Task 1.1 is 3 models x 3 splits x up to 47 folds, far more compute than
# the one run that caused that. Submit it; don't run it here.
#
# The login node is for `--smoke` only, which is seconds of work.
#
# USAGE
#   sbatch submit_bench.sh                         # defaults below
#   sbatch submit_bench.sh gbm loso_publication reporter_luminescence
#   sbatch --array=0-8 submit_array.sh             # the full 3x3 grid
#
#   MODEL=${1:-gbm}  SPLIT=${2:-loso_publication}  ENDPOINT=${3:-reporter_luminescence}

#SBATCH --job-name=lnp_bench
#SBATCH --output=logs/lnp_bench_%j.out
#SBATCH --error=logs/lnp_bench_%j.err
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00

set -euo pipefail
mkdir -p logs results

MODEL=${1:-gbm}
SPLIT=${2:-loso_publication}
ENDPOINT=${3:-reporter_luminescence}
PRESET=${4:-full}

# --- environment -------------------------------------------------------------
# sbatch runs a NON-interactive shell, so .bashrc's conda-init block (guarded by
# `[ -z "$PS1" ] && return`) is never reached and `conda activate` silently
# no-ops, falling back to whatever python3 is on the node's default PATH. That
# failure mode produced a near-total failure on a previous real run here with a
# different RDKit build. Prepend the env's bin dir directly instead.
export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"

# Thread caps: match what SLURM actually allocated rather than the node's core
# count, which is what the libraries would otherwise take.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

# --- verify the environment took, in the job log, before any real work --------
echo "host:    $(hostname)"
echo "python3: $(which python3)"
python3 - <<'PY' || { echo "FATAL: environment is wrong -- check the PATH line above" >&2; exit 1; }
import rdkit, sklearn, lightgbm, numpy, pandas
print(f"rdkit {rdkit.__version__} | sklearn {sklearn.__version__} "
      f"| lightgbm {lightgbm.__version__} | numpy {numpy.__version__}")
PY

# --- the frozen database must still match, or the run is meaningless ----------
cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print(f'db hash OK: {f.db_sha256[:16]}... seed={f.seed}')" \
    || { echo "FATAL: database no longer matches FREEZE.md -- do not run" >&2; exit 1; }

# --- run ---------------------------------------------------------------------
TAG="${ENDPOINT}_${MODEL}_${SPLIT}_${PRESET}"
echo "running: model=$MODEL split=$SPLIT endpoint=$ENDPOINT preset=$PRESET"
echo

python3 -m lnp_bench.run \
    --endpoint "$ENDPOINT" \
    --model "$MODEL" \
    --split "$SPLIT" \
    --preset "$PRESET" \
    --out "results/${TAG}.csv"

echo
echo "done: results/${TAG}.csv"
