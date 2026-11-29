#!/bin/bash
#SBATCH --job-name=yt_cdhit
#SBATCH --partition=64c512g
#SBATCH -N 1
#SBATCH --ntasks-per-node=30
#SBATCH --output=%j.out
#SBATCH --error=%j.err

source ~/.bashrc
conda activate yt_cdhit_env

cd-hit -i /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/diamond_lysin_screen/domain_filter_after_interproscan_final_v2/02_functional_screening/bacteria_candidate_lysin_nonVAL_domain_filtered.fasta \
       -o /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/cdhit_mmseq/bacteria_candidate_lysin_nonVAL_domain_filtered_cdhit099.fasta \
       -c 0.99 \
       -n 5 \
       -T 30 \
       -M 64000

echo "✅ CD-HIT 去重完成"
