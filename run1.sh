#!/bin/bash
#SBATCH --job-name=profile_db
#SBATCH --output=logs/profile_db.out
#SBATCH --partition=swarm_a100,quad_h200,a100,swarm_h100,dual_h200
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=60:00:00

python profile_db.py /scratch/em3g20/lnp_data/lnp.db