#!/usr/bin/env bash
#SBATCH --job-name=structure_msa
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=align-%j.out
#SBATCH --error=align-%j.err
set -euo pipefail

# Submit from the repository root with the family and extracted PDB directory.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
python3 script/structural_phylogeny/prepare_alignment.py "$@"
