# Structure-guided phylogenies of bacterial PGHs and phage endolysins

We reconstructed maximum-likelihood phylogenies for six catalytic families using paired amino acid (AA) and 3Di structural alignments. The [family membership table](../../data/structural_phylogeny/family_members.tsv) identifies the proteins included before and after alignment trimming.

FoldMason aligned the structures within each family. We concatenated the 3Di and AA blocks in that order and trimmed the joint alignment with trimAl (`-gt 0.65`). IQ-TREE 2 used `GH_LLM_3DI+F+G4` for 3Di and `LG+F+G4` for AA. We assessed branch support with 1,000 ultrafast bootstrap replicates and 1,000 SH-aLRT replicates.

<details>
<summary>Inputs and example run</summary>

Extract both PDB archives from [Figshare](https://doi.org/10.6084/m9.figshare.35272309) under a common directory. Keep the Table S2 structure IDs as PDB filenames. The scripts select each family automatically.

The analysis used FoldMason (commit `7bd21ed`), trimAl 2.0 and IQ-TREE 2.3.6. The Slurm jobs expect Python 3, `foldmason`, `trimal` and `iqtree2` on the executable search path. From the repository root, replace the example PDB path and submit the two steps in order.

```bash
family=Ami_2
pdb_dir=/path/to/extracted/structures
job=$(sbatch --parsable script/structural_phylogeny/01_align_and_trim.slurm "$family" "$pdb_dir") &&
    sbatch --dependency="afterok:${job%%;*}" script/structural_phylogeny/02_infer_tree.slurm "$family"
```

Use the same commands for `PET_M15`, `NLPC_P60`, `GH24`, `SLT_related` and `GLUCO`. Results are written to `results/structural_phylogeny/<family>/`.

The six [NEXUS partition definitions](partitions/) were reconstructed from the recorded trimmed alignment lengths and the models reported in the study. [prepare_alignment.py](prepare_alignment.py) checks the paired alignments and writes a partition file for the current run. It reports changes in alignment length or membership. The custom 3Di model is defined in [matrices.nex](matrices.nex).

</details>
