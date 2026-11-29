# Pseudogenes and mobile genetic elements

| File | Unique loci | Loci with all four evidence flags assessed |
| --- | ---: | ---: |
| `pseudo_pgh.tsv.gz` | 58,039 | 54,958 |
| `pseudo_endolysin.tsv.gz` | 29,314 | 5,327 |

Coordinates are 1-based and inclusive on `dna_sequence_id`. Endolysin coordinates
are relative to the prophage sequence. Reference coverage is preserved from the
frozen analyses. Evidence flags use `1` for detected, `0` for assessed and absent,
and `NA` for unassessed. IS and integron flags indicate Middle or Side associations.

The frozen bacterial loci came from the Q100 protein search, with targeted BLASTX
used to assess sequence evidence. The prophage loci combine the historical Lysin−
BLASTX and BLASTp results with Lysin+ protein hits. The historical runs used their
original reference sets. The manuscript search commands use the reference database
supplied at runtime. The `evidence_source` column records each locus's search origin.

`mge_associations.tsv` contains 27 final conditional tests.
Counts and proportions use the number of eligible MGE loci in each cohort.
Adjusted P values are also recorded in log10 space to preserve very small values.

[Analysis scripts](../../scripts/pseudogenes/)
