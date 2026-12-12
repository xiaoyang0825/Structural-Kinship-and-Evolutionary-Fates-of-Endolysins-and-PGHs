# Membership of the six structural phylogenies

The [family membership table](family_members.tsv) links bacterial peptidoglycan hydrolases (PGHs) and phage endolysins in six catalytic families to their sequence and structure identifiers in [Table S2 on Figshare](https://doi.org/10.6084/m9.figshare.35272309).

Each row represents one protein. `sequence_id` corresponds to **Representative sequence ID** in Table S2. `structure_id` corresponds to **Structure ID** and identifies the PDB file used for alignment.

| Family | Pfam | Before trimming | PGHs in tree | Endolysins in tree | Total in tree |
| --- | --- | ---: | ---: | ---: | ---: |
| Ami_2 | PF01510 | 737 | 449 | 288 | 737 |
| PET_M15 | PF13539 | 185 | 99 | 86 | 185 |
| NLPC_P60 | PF00877 | 1162 | 781 | 48 | 829 |
| GH24 | PF00959 | 582 | 210 | 372 | 582 |
| SLT_related | PF01464 | 735 | 654 | 81 | 735 |
| GLUCO | PF01832 | 292 | 249 | 43 | 292 |
| **Total** | | **3,693** | **2,442** | **918** | **3,360** |

The two membership flags record presence (`1`) or absence (`0`) before alignment trimming (`in_pretrim_alignment`) and in the trimmed alignment supplied to IQ-TREE (`in_iqtree_input`). For NLPC_P60, 829 of the 1,162 initial proteins remained after trimming. The other five families retained all initial members.

[Structure-guided phylogenetic analysis](../../script/structural_phylogeny/)
