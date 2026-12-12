# Identification, dereplication, and clustering of bacterial PGHs and phage endolysins

We used InterProScan domain annotations to screen candidate bacterial peptidoglycan hydrolases (PGHs) and phage endolysins. The curated Pfam families in Table S1 provided the basis for functional classification.

We processed bacterial PGHs and phage endolysins separately. CD-HIT removed sequence redundancy at 99% amino acid identity. MMseqs2 then clustered the nonredundant sequences at ≥50% identity and ≥90% bidirectional alignment coverage, yielding 18,806 PGH and 3,311 endolysin representative sequences.

[Figshare](https://doi.org/10.6084/m9.figshare.35272309) provides Tables S1 and S2, the representative amino acid sequences, and the corresponding high-confidence structural models.

<details>
<summary>Scripts and inputs</summary>

The scripts start with previously identified candidates and their domain annotations. The initial sequence search is outside the scope of this module. The screening step uses the original FASTA header conventions documented in `01_screen_candidates.py`.

- [01_screen_candidates.py](01_screen_candidates.py) reads a candidate FASTA, an InterProScan TSV with matching identifiers, and bacterial reference tables with a `Pfam` column. It excludes virion-associated candidates and writes separate PGH and endolysin FASTA files.
- [02_classify_candidates.py](02_classify_candidates.py) annotates the candidate table using a tab-separated reference with three columns in order — catalytic class, subfamily, and Pfam accessions. The labels `multi-EAD` and `CBD-only` denote multiple catalytic classes and cell wall binding domains alone, respectively. This step leaves the FASTA files unchanged.
- [03_dereplicate_sequences.slurm](03_dereplicate_sequences.slurm) runs CD-HIT on each FASTA from step 01.
- [04_cluster_sequences.slurm](04_cluster_sequences.slurm) runs MMseqs2 on each nonredundant set and writes representative sequences and cluster membership tables.

The Python scripts use only the Python 3 standard library. The Slurm jobs expect `cd-hit` and `mmseqs` on the executable search path. Run from this directory and replace the example input paths with your own.

```bash
python3 01_screen_candidates.py --fasta inputs/candidates.faa \
    --interpro inputs/interpro.tsv --bacterial-families inputs/bacterial_families
python3 02_classify_candidates.py --families inputs/families.tsv
job=$(sbatch --parsable 03_dereplicate_sequences.slurm) &&
    sbatch --dependency="afterok:${job%%;*}" 04_cluster_sequences.slurm
```

Outputs are written under `results/`. The two representative FASTA files are `clusters/pgh_rep_seq.fasta` and `clusters/endolysin_rep_seq.fasta` within that directory.

</details>
