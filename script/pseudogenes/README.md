# Pseudogene analysis scripts

Use DIAMOND to build a database from the full nonredundant PGH or endolysin
reference FASTA. The manuscript search uses 128,084 PGH or 21,205 endolysin
reference proteins. Run each search against the corresponding cohort.

```bash
diamond makedb --in reference.faa --db reference
python3 search_pseudogene_homologs.py blastp --query proteins.faa --database reference --output blastp.tsv
python3 search_pseudogene_homologs.py blastx --query genomes.fna --database reference --output blastx.tsv
```

Both search modes use E-value ≤ 1e-5. A single BLASTp HSP must cover the entire
predicted protein after removal of a terminal FASTA `*`. The subject coverage
column measures the span on the reference protein. BLASTX uses `--frameshift 15`
and `--min-orf 1` and reports alignment coordinates and traceback fields.
Use the relevant `--genetic-code` for each set of DNA queries (default 11).
Raw hits require the study's catalytic-domain and known-lysin exclusions before
classification. Large cohorts can be searched one input FASTA at a time.

The archived study scripts use the original HPC inputs and dependencies.

| Script | Task |
| --- | --- |
| `merge_endolysin_loci.sh` | Merge the historical DNA and protein evidence by locus and strand |
| `prepare_frozen_loci.py` | Standardize and check the unique loci from both sources |
| `assemble_locus_evidence.py` | Attach sequence and element evidence to the frozen loci |
| `recompute_mge_associations.py` | Recompute final conditional association tests |

See [data notes](../../data/pseudogenes/) for the frozen search history.
