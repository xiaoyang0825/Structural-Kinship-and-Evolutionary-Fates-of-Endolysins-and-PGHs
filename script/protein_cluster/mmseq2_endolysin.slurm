#!/bin/bash

#SBATCH --job-name=yt_mmseq2   # 作业名
#SBATCH --partition=64c512g                # 指定分区
#SBATCH -N 1                               # 请求的节点数
#SBATCH --ntasks-per-node=6                # 每个节点的任务数（核心数）
#SBATCH --output=%j_process.out            # 标准输出文件
#SBATCH --error=%j_process.err             # 标准错误文件

# 加载必要的模块（如果需要，例如加载 MMseqs2 的模块）
module load mmseqs2

# 设置工作目录（可选）
cd  /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ENDOLYSIN

# 运行 MMseqs2 easy-cluster 命令
mmseqs easy-cluster /dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/cdhit_mmseq/virus_candidate_lysin_nonVAL_domain_filtered_cdhit099.fasta  newnewclusterRe_ENDOLYSIN  tmp  --min-seq-id 0.5  -c 0.9  --cov-mode 0

