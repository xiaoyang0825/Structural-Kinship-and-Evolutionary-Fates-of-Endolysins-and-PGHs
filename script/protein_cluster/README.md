# Protein clustering and structure comparison

The archived scripts retain the original HPC paths, scheduler settings, and analysis parameters.
The two MMseqs2 scripts have source-specific names in this archive.

| Script | Analysis step |
| --- | --- |
| `cdhit_bacteria.slurm` | PGH sequence deduplication |
| `cdhit_virus.slurm` | Endolysin sequence deduplication |
| `mmseq2_pgh.slurm` | PGH sequence clustering |
| `mmseq2_endolysin.slurm` | Endolysin sequence clustering |
| `01_find_new_reps_for_esmfold.py` | Sequence representatives for structure prediction |
| `PGH_foldseek_cluster_pLDDT_ge70_cov70_tm040.slurm` | PGH structure clustering |
| `08_foldseek_all557_easysearch.slurm` | All-versus-all comparison of cluster representatives |
| `09_clean_ALL557_foldseek_edges.py` | Deduplication of structure pairs |
| `11_plot_five_function_TMscore_violin_realP.py` | TM-score statistics and plotting |

## Source files unavailable during export

- ESMFold structure prediction update (`/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/02_run_esmfold_update_2738.slurm`)
- Collection of high-confidence prediction updates (`/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/03_collect_update_2738_pLDDT_ge70.py`)
- Endolysin structure clustering (`/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/8_9/ESMFOLD_update/ENDOLYSIN_foldseek_cluster_pLDDT_ge70_cov70_tm040.slurm`)
