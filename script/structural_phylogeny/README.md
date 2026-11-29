# Structural phylogeny

The archived FoldMason, trimAl and IQ-TREE job scripts retain their original HPC paths.
Run the family FoldMason jobs, concatenate 3Di followed by AA, then run
`04_trimal_six_families.slurm` with `-gt 0.65` and the family-specific IQ-TREE jobs.
The IQ-TREE jobs use `matrices.nex` and the saved partitions for `GH_LLM_3DI+F+G4`
on 3Di and `LG+F+G4` on amino acids.

The included `concatenate_3di_aa.py` is a helper for regenerating a raw concatenation
from the corresponding 3Di and AA alignments.

```bash
python3 concatenate_3di_aa.py FAMILY_msta_3di.fa FAMILY_msta_aa.fa FAMILY_3DiAA.concat.raw.fa
```

[Family members](../../data/structural_phylogeny/family_members.tsv) uses the original
alignment IDs. The two membership columns record presence in the alignments before
trimming and at the input to IQ-TREE. `NA` indicates an unavailable source.

| Family | Pfam | Before trimming | IQ-TREE input |
| --- | --- | ---: | ---: |
| Ami_2 | PF01510 | 737 | 737 |
| PET_M15 | PF13539 | 185 | 185 |
| NLPC_P60 | PF00877 | 1162 | 829 |
| GH24 | PF00959 | 582 | 582 |
| SLT_related | PF01464 | 735 | 735 |
| GLUCO | PF01832 | 292 | 292 |

## Export notes

- Ami_2: saved IQ-TREE partition file unavailable.
- PET_M15: saved IQ-TREE partition file unavailable.
- NLPC_P60: saved IQ-TREE partition file unavailable.
- GH24: saved IQ-TREE partition file unavailable.
- SLT_related: saved IQ-TREE partition file unavailable.
- GLUCO: saved IQ-TREE partition file unavailable.
