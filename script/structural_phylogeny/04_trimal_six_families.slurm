#!/bin/bash
#SBATCH --job-name=trimal6
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --cpus-per-task=4
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/trimal6_%j.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/trimal6_%j.err

source ~/.bashrc
conda activate hyq_trimAI

ROOT=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree

echo "trimAl started at $(date)"

trimal \
-in ${ROOT}/01_Ami_2/FoldMason/Ami_2_3DiAA.concat.fa \
-out ${ROOT}/01_Ami_2/FoldMason/Ami_2_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

trimal \
-in ${ROOT}/02_PET_M15/FoldMason/PET_M15_3DiAA.concat.fa \
-out ${ROOT}/02_PET_M15/FoldMason/PET_M15_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

trimal \
-in ${ROOT}/03_NLPC_P60/FoldMason/NLPC_P60_3DiAA.concat.fa \
-out ${ROOT}/03_NLPC_P60/FoldMason/NLPC_P60_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

trimal \
-in ${ROOT}/04_GH24/FoldMason/GH24_3DiAA.concat.fa \
-out ${ROOT}/04_GH24/FoldMason/GH24_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

trimal \
-in ${ROOT}/05_SLT_related/FoldMason/SLT_related_3DiAA.concat.fa \
-out ${ROOT}/05_SLT_related/FoldMason/SLT_related_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

trimal \
-in ${ROOT}/06_GLUCO/FoldMason/GLUCO_3DiAA.concat.fa \
-out ${ROOT}/06_GLUCO/FoldMason/GLUCO_3DiAA.concat.trimal65.fa \
-fasta -gt 0.65

echo "trimAl finished at $(date)"
