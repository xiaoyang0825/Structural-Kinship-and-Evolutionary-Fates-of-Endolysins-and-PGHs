# Functional annotation

| File | Contents |
| --- | --- |
| `bacterial_genomes.tsv` | Versioned RefSeq assembly accessions for the bacterial genome cohort |
| `votu_representatives.tsv` | Viral operational taxonomic units (vOTUs) from the representative genome FASTA |
| `pgh_annotations.tsv.gz` | Standardized functional annotations for bacterial peptidoglycan hydrolase (PGH) candidates |
| `endolysin_annotations.tsv.gz` | Standardized functional annotations for phage endolysin candidates |
| `pfam_functional_classes.tsv` | The study's mapping from Pfam accessions to standardized functional families |

The annotation tables preserve the original master-table columns. Join bacterial annotations to
the genome list using `GCF`. For phage annotations, use `source_type` and `votu_or_cluster_id`
to join to the vOTU list on `source_type` and `votu_id`.

Files with `.part-001`, `.part-002`, and subsequent numbered suffixes form one table.
Each part decompresses independently and includes the column header. Read all parts
in numeric order. When combining parts into one TSV, keep the header from the first part.

The vOTU table preserves the original nucleotide identifier in `genome_fasta_id`. Matches
use the same accession, version, and provirus coordinates after standardizing separators.
`has_protein_records` is `1` for a confirmed match. A `0` indicates a representative without
a protein record in a source with complete ID matching. `NA` indicates unresolved status.

The [family annotation script](../../scripts/functional_annotation/reannotate_master_by_standard_lysin_family.py)
is the study's original implementation. The script documents its upstream inputs and retains
the original HPC path settings.

## Cohort counts

| Representative source | Genome FASTA vOTUs | Protein FASTA vOTUs |
| --- | ---: | ---: |
| `refseqprophage` | 26,429 | 26,429 |
| `refseqvirus` | 4,058 | 4,033 |

Genome and protein counts reflect coverage in the corresponding FASTA files.

