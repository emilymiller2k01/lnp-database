#!/bin/bash
#SBATCH --job-name=verify_chem
#SBATCH --output=logs/verify_chem_%j.out
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00

set -euo pipefail

# conda activate does not work in a non-interactive sbatch shell: prepend the
# environment's bin directory directly, then prove it took before doing work.
export PATH=/home/em3g20/.conda/envs/lnpbench/bin:$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export NUMEXPR_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "python: $(which python3)"
python3 -c "import rdkit; from rdkit import Chem; print('rdkit', rdkit.__version__)"

mkdir -p repro/out
python3 repro/verify_cheminformatics.py /scratch/em3g20/lnp_data/lnp.db \
    --include-swisslipids \
    --out repro/out/cheminformatics_disagreements.csv
