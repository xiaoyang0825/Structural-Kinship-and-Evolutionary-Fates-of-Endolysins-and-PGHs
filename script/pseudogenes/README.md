# Pseudogene identification and mobile genetic element associations

[search_pseudogene_homologs.py](search_pseudogene_homologs.py) retrieves candidate PGH and endolysin homologs with DIAMOND. This initial search requires the original queries and reference databases. Hits still require filtering and consolidation into loci.

[summarize_mge.py](summarize_mge.py) lists and counts [curated pseudogene loci](../../data/pseudogenes/) associated with insertion sequences (ISs) or integrons. Run from the repository root with Python 3.

```bash
python3 script/pseudogenes/summarize_mge.py
```

Results are written to `results/pseudogenes/`. Each locus is counted once per element type.
