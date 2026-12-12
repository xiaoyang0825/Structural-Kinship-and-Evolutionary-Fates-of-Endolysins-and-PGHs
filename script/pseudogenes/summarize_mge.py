#!/usr/bin/env python3
"""List and count pseudogene loci associated with insertion sequences or integrons."""

import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "pseudogenes"
OUT = ROOT / "results" / "pseudogenes"
TYPES = ("IS", "integron")


def summarize(group, links, counts):
    seen = set()
    totals = dict.fromkeys(TYPES, 0)
    with gzip.open(DATA / (group + ".tsv.gz"), "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            locus = row["locus_id"]
            if not locus or locus in seen:
                raise ValueError(f"Missing or repeated locus in {group}: {locus}")
            seen.add(locus)
            for element in TYPES:
                flag = row[element + "_association"]
                if flag == "1":
                    links.writerow([group, locus, element])
                    totals[element] += 1
                elif flag != "0":
                    raise ValueError(f"Invalid {element} flag for {locus}: {flag}")
    counts.writerow([group, len(seen), totals["IS"], totals["integron"]])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "associated_loci.tsv").open("w", newline="", encoding="utf-8") as a, \
            (OUT / "summary.tsv").open("w", newline="", encoding="utf-8") as b:
        links = csv.writer(a, delimiter="\t", lineterminator="\n")
        counts = csv.writer(b, delimiter="\t", lineterminator="\n")
        links.writerow(["group", "locus_id", "element_type"])
        counts.writerow(["group", "total_loci", "IS_associated_loci", "integron_associated_loci"])
        for group in ("pseudo_pgh", "pseudo_endolysin"):
            summarize(group, links, counts)
    print(f"Results saved in {OUT}")


if __name__ == "__main__":
    main()
