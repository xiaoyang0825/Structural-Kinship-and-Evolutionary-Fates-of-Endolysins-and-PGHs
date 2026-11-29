#!/bin/bash
#SBATCH --job-name=PGH_foldseek
#SBATCH -p 64c512g
#SBATCH -N 1
#SBATCH --cpus-per-task=64
#SBATCH -o /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/PGH_foldseek_%j.out
#SBATCH -e /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/PGH_foldseek_%j.err

source ~/.bashrc
conda activate foldseek_lmy

WORKDIR=/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update

DB=${WORKDIR}/FINAL_PGH_pLDDT_ge70_PDB
OUTPREFIX=${WORKDIR}/PGH_foldseek_cluster_pLDDT_ge70_cov70_tm040
TMPDIR=${WORKDIR}/tmp_PGH_foldseek_pLDDT_ge70_cov70_tm040

cd ${WORKDIR}

mkdir -p ${TMPDIR}

echo "Foldseek easy-cluster started at $(date)"
echo "Running node: $(hostname)"
echo "Input PDB directory: ${DB}"

foldseek easy-cluster \
    ${DB} \
    ${OUTPREFIX} \
    ${TMPDIR} \
    --threads 64 \
    --alignment-type 1 \
    -c 0.7 \
    --cov-mode 0 \
    --tmscore-threshold 0.4 \
    --tmscore-threshold-mode 0 \
    -e 0.001

echo "Foldseek easy-cluster finished at $(date)"
