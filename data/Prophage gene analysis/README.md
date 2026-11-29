# Prophage gene retention

| File | Contents |
| --- | --- |
| `prophage_master.tsv.gz` | Caudoviricetes cohort, CheckV completeness, endolysin status and core taxonomy |
| `prophage_markers.tsv.gz` | Counts and detection status for five conserved marker gene categories |
| `bdp_boundaries.tsv.gz` | ProBord BDP identifiers and precise attL and attR coordinates |
| `bdp_endolysin_positions.tsv.gz` | Endolysin genes in BDPs, functional annotations and relative gene position |
| `marker_regression.tsv` | Frozen regression statistics and Benjamini–Hochberg adjusted P values |
| `marker_completeness_bins.tsv` | Frozen detection proportions and counts in 1-percentage-point completeness bins |

All records are retained with the columns used for the retention and position analyses.
Join the marker and boundary tables to the master on `Prophage_ID`. The position table
uses the same IDs in `prophage_id`. `relative_position` is `BDP_gene_index / n_genes`.
The eligible BDP cohort uses the master-table length in kb and CheckV completeness in percent.
The highest completeness interval includes 100%.

| Dataset check | Archived records | Study reference |
| --- | ---: | ---: |
| Prophages | 114,622 | 114,622 |
| Prophages with endolysin | 74,824 | 74,824 |
| Precise BDP boundaries | 64,321 | 64,321 |
| Endolysin position records | 50,665 | 50,665 |
| BDPs with 0 < length <= 100 kb and valid completeness | 64,023 | 64,023 |
| Endolysin position records in eligible BDPs | 50,194 | 50,194 |

| CheckV completeness (%) | Eligible BDPs | Endolysin position records |
| --- | ---: | ---: |
| 0–20 | 2,206 | 133 |
| 20–40 | 4,424 | 765 |
| 40–60 | 5,010 | 2,824 |
| 60–80 | 3,413 | 2,242 |
| 80–100 | 48,970 | 44,230 |

The [original study scripts](../../scripts/prophage_retention/) retain their HPC paths
and upstream inputs. The tables in this directory use shorter names for the repository.
