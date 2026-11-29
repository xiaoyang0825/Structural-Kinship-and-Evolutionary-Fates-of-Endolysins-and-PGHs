#!/bin/bash
#SBATCH --job-name=fm_Ami_2
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/01_Ami_2/FoldMason/%j_foldmason.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/01_Ami_2/FoldMason/%j_foldmason.err

source ~/.bashrc
conda activate yt_foldmason_env

set -eo pipefail

PDB_DIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/01_Ami_2/PDB
WORKDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/01_Ami_2/FoldMason
TMPDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/01_Ami_2/FoldMason/tmp

mkdir -p "$WORKDIR" "$TMPDIR"

echo "FoldMason started at $(date)"
echo "Family: Ami_2"
echo "PDB count: $(find "$PDB_DIR" -maxdepth 1 -name '*.pdb' | wc -l)"

foldmason easy-msa \
    ${PDB_DIR}/*.pdb \
    ${WORKDIR}/Ami_2_msta \
    ${TMPDIR} \
    --report-mode 1 \
    --refine-iters 100

echo "FoldMason finished at $(date)"
