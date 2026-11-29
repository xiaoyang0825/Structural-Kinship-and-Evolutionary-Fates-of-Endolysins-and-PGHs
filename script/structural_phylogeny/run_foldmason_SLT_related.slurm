#!/bin/bash
#SBATCH --job-name=fm_SLT_related
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/%j_foldmason.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/%j_foldmason.err

source ~/.bashrc
conda activate yt_foldmason_env

set -eo pipefail

PDB_DIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/PDB
WORKDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason
TMPDIR=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/tmp

mkdir -p "$WORKDIR" "$TMPDIR"

echo "FoldMason started at $(date)"
echo "Family: SLT_related"
echo "PDB count: $(find "$PDB_DIR" -maxdepth 1 -name '*.pdb' | wc -l)"

foldmason easy-msa \
    ${PDB_DIR}/*.pdb \
    ${WORKDIR}/SLT_related_msta \
    ${TMPDIR} \
    --report-mode 1 \
    --refine-iters 100

echo "FoldMason finished at $(date)"
