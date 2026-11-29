#!/bin/bash
#SBATCH --job-name=fm_PET_M15
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/02_PET_M15/FoldMason/%j_foldmason.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/02_PET_M15/FoldMason/%j_foldmason.err

source ~/.bashrc
conda activate yt_foldmason_env

set -eo pipefail

PDB_DIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/02_PET_M15/PDB
WORKDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/02_PET_M15/FoldMason
TMPDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/02_PET_M15/FoldMason/tmp

mkdir -p "$WORKDIR" "$TMPDIR"

echo "FoldMason started at $(date)"
echo "Family: PET_M15"
echo "PDB count: $(find "$PDB_DIR" -maxdepth 1 -name '*.pdb' | wc -l)"

foldmason easy-msa \
    ${PDB_DIR}/*.pdb \
    ${WORKDIR}/PET_M15_msta \
    ${TMPDIR} \
    --report-mode 1 \
    --refine-iters 100

echo "FoldMason finished at $(date)"
