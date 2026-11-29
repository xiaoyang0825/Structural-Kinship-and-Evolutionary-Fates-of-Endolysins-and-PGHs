#!/bin/bash
#SBATCH --job-name=iq_SLT_related
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/%j_iqtree.out
#SBATCH --error=/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/%j_iqtree.err

source ~/.bashrc
conda activate yt_iqtree_env

echo "IQ-TREE started at $(date)"
echo "Family: SLT_related"

iqtree2 \
    -s /dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/SLT_related_3DiAA.concat.trimal65.fa \
    -p /dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/SLT_related_AA3DI_partition.nex \
    -mdef /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/fig1E/aa3di_tree/unicore/rate_matrices/matrices.nex \
    -B 1000 \
    --alrt 1000 \
    -T 16 \
    -keep-ident \
    --redo \
    -pre /dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/8_14_foldtree/05_SLT_related/FoldMason/SLT_related_AA3DI_trimal65_IQTREE

echo "IQ-TREE finished at $(date)"
