#!/bin/bash
# submit_variance_subgroups.sh -- why does the scale basis move the partition?
#
# WHY: Section 3.8 reports two variance decompositions that disagree -- study
# 49.5% / lipid 7.3% under log2 ratio, study 35.7% / lipid 40.0% under
# native-base log difference -- and declines to choose between them because
# basis is a property of the endpoint, so the two fits cover different studies.
# That is honest, but it names a confound without measuring it.
#
# This job measures it. The hypothesis is library design rather than scale:
# the log2-ratio subset averages ~43 lipids per block and the log-difference
# subset ~196, and a lipid variance component is estimated from within-block
# chemical contrast, which is what a large screen has more of.
#
#   1. within each basis, refit on progressively larger blocks. Basis fixed,
#      design varying.
#   2. refit both on a matched window of block sizes. Design approximately
#      fixed, basis varying.
#   3. refit dropping one publication at a time. Says whether either estimate
#      is stable enough to interpret.
#
# COST: REML with ~7,000 crossed lipid levels, refitted about forty times.
# This is the slowest job in the paper; --skip-lopo drops the expensive third
# part if only the subgroup result is wanted.
#
# USAGE
#   sbatch submit_variance_subgroups.sh
#   sbatch submit_variance_subgroups.sh --skip-lopo

#SBATCH --job-name=lnp_varsub
#SBATCH --output=logs/lnp_varsub_%j.out
#SBATCH --error=logs/lnp_varsub_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=2-00:00:00

set -euo pipefail
mkdir -p logs results

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

echo "host:    $(hostname)"
echo "python3: $(which python3)"

cd /iridisfs/home/em3g20/lnp
python3 -c "from lnp_bench import data; f=data.verify(); print(f'db hash OK: {f.db_sha256[:16]}...')" \
    || { echo "FATAL: database no longer matches FREEZE.md -- do not run" >&2; exit 1; }

python3 -m analysis.task_2_3_variance_subgroups "$@"

echo; echo "done"
