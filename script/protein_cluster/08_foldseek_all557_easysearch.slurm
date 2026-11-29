#!/bin/bash
#SBATCH --job-name=foldseek557
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/foldseek557_%j.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/foldseek557_%j.err

source ~/.bashrc
conda activate foldseek_lmy

set -eo pipefail

WORKDIR=/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update

PDBDIR=${WORKDIR}/ALL_PGH_ENDOLYSIN_foldseek_representative_PDB
OUT=${WORKDIR}/ALL557_foldseek_easysearch.tsv
TMP=${WORKDIR}/tmp_ALL557_foldseek_easysearch

mkdir -p ${TMP}

echo "Foldseek all-vs-all started at $(date)"
echo "Input PDB directory: ${PDBDIR}"
echo "PDB count: $(find ${PDBDIR} -maxdepth 1 -name '*.pdb' | wc -l)"

foldseek easy-search \
    ${PDBDIR} \
    ${PDBDIR} \
    ${OUT} \
    ${TMP} \
    --threads 8 \
    --alignment-type 1 \
    -e 10 \
    --max-seqs 100000 \
    -a \
    --format-output query,target,evalue,bits,prob,lddt,alntmscore,qtmscore,ttmscore,alnlen,qlen,tlen,qcov,tcov

echo "Foldseek all-vs-all finished at $(date)"
echo "Output: ${OUT}"
wc -l ${OUT}
