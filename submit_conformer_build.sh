#!/bin/bash
#SBATCH --job-name=conf_build
#SBATCH --output=logs/conf_build_%j.out
#SBATCH --error=logs/conf_build_%j.err
#SBATCH --partition=amd_serial,amd
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#
# Consolidate 618,976 loose lipid_<id>.mol files into ONE multi-record SDF
# plus a byte-offset index, so that 618,976 inodes become 2.
#
# WHY THIS RUNS AS A JOB: it reads ~9.7 GB across 619k files on GPFS and then
# re-reads all of them to verify. That is exactly the metadata-heavy workload
# a login node must not be used for.
#
# WHERE IT WRITES, AND WHY NOT SCRATCH:
#   Scratch is over its *inode* soft limit with the grace period expired
#   (1,655,697 / 1,524,000), so GPFS refuses to create even one new file there
#   -- `touch` fails with "Disk quota exceeded". Space is not the problem;
#   ~600 GB is free. The store therefore has to be built on /home first:
#     home space: 84 / 110 GB  -> ~94 GB after the ~9.7 GB SDF, still under
#     home inodes: 116,116 / 163,840 -> 2 more is nothing
#   Once this job's verification passes and the loose files are deleted,
#   scratch has ~619k inodes free and the SDF moves back there.
#
# SINGLE-THREADED BY DESIGN: the work is sequential I/O, not computation.
# cpus-per-task=2 gives RDKit's verification pass a little room; the thread
# caps below stop any BLAS underneath it from spawning a thread per core.
#
# AFTER THIS JOB: see CONFORMER_CONSOLIDATION.md. Nothing is deleted here.

set -euo pipefail

mkdir -p logs

export PATH="/scratch/em3g20/.conda/envs/lnpbench/bin:$PATH"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export NUMEXPR_NUM_THREADS="$OMP_NUM_THREADS"

STRUCTURES_DIR=/scratch/em3g20/lnp_data/structures
OUT_SDF=/home/em3g20/lnp_data_staging/conformers.sdf

echo "host        : $(hostname)"
echo "started     : $(date)"
echo "python3     : $(which python3)"
python3 -c "import rdkit; print('rdkit       :', rdkit.__version__)"
echo "source dir  : $STRUCTURES_DIR"
echo "output sdf  : $OUT_SDF"
echo

mkdir -p /home/em3g20/lnp_data_staging
cd /iridisfs/home/em3g20/lnp

# --verify-all, not a sample: this is the only check standing between a
# successful build and deleting 619k files. It re-reads every source file and
# compares atom counts and per-atom coordinates against the stored record.
python3 conformer_store.py build \
    --structures-dir "$STRUCTURES_DIR" \
    --out "$OUT_SDF" \
    --verify-all

echo
echo "finished    : $(date)"
echo
echo "Next steps are deliberately NOT automated here -- read the build output"
echo "above first. If it says VERIFICATION PASSED, follow"
echo "CONFORMER_CONSOLIDATION.md: free the scratch inodes, move the SDF to"
echo "scratch, then repoint the database with repoint_conformer_paths.py."
