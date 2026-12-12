#!/usr/bin/env python3
"""Assign catalytic classes and subfamilies to screened candidates.

The tab-separated reference table contains class, subfamily name and
Pfam accessions in that order. Subfamily aliases can be separated by
slashes. The annotated table preserves the input identifiers.
"""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(sys.maxsize)

CBD_ACCESSIONS = {
    "PF12123", "PF08230", "SM01095", "PF01473", "PS51170", "PF12200",
    "PF08310", "PF01476", "cd00118", "PS51782", "SM00257", "PF01471",
    "PF09374", "PF18341", "PF08239", "PF08460", "PS51781", "SM00287",
    "PS51272", "PF00395", "PF05036", "PS51724", "PF16775"
}


MAJOR_NORMALIZE = {
    "AMIDASES": "AMIDASES",
    "PEPTIDASES": "PEPTIDASES",
    "GLUCOSAMINIDASES": "Glucosaminidases",
    "MURAMIDASES": "Muramidases",
    "LYTIC_TRANSGLYCOSYLASES": "Muramidases_lytic_transglycosylases",
    "MURAMIDASES_LYTIC_TRANSGLYCOSYLASES": "Muramidases_lytic_transglycosylases",
    "CBD-ONLY": "CBD-only",
    "CBD_ONLY": "CBD-only",
    "MULTI-EAD": "multi-EAD",
    "MULTI_EAD": "multi-EAD",
}


NA_VALUES = {"", "NA", "na", "None", "none", "nan"}



def norm_major(raw):
    x = (raw or "").strip()
    if not x:
        return "NA"

    key = x.upper().replace(" ", "_").replace("-", "_")

    return MAJOR_NORMALIZE.get(key, x)


def main_subfamily_name(raw):
    """Use the first name in a slash-separated list of aliases."""
    raw = (raw or "").strip()
    if not raw:
        return "NA"
    return raw.split("/")[0].strip()


def parse_pfam_list(raw):
    """Extract the Pfam accessions from the third reference column."""
    raw = (raw or "").strip()

    if not raw:
        return []

    pfams = re.findall(r"PF\d{5}", raw)
    return pfams


def split_combo(combo):
    """Expand repeated domains while preserving their order."""
    combo = (combo or "").strip()

    if combo in NA_VALUES:
        return []

    out = []

    for token in combo.split("+"):
        token = token.strip()
        if not token:
            continue

        m = re.fullmatch(r"([A-Za-z0-9_:.]+)(?:\*(\d+))?", token)
        if not m:
            continue

        acc = m.group(1)
        n = int(m.group(2)) if m.group(2) else 1

        for _ in range(n):
            out.append(acc)

    return out


def format_presence_combo(items):
    """Record the presence of each distinct accession."""
    if not items:
        return "NA"

    uniq = sorted(set(items))

    return "+".join(f"{x}*>=1" for x in uniq)


def format_subfunction_combo(items):
    """List distinct subfamilies in order of occurrence."""
    if not items:
        return "NA"

    uniq = []
    seen = set()

    for x in items:
        if x not in seen:
            seen.add(x)
            uniq.append(x)

    return "+".join(uniq)


def format_module_type(ead_pfams, cbd_pfams):
    """Summarize catalytic and cell wall binding domain multiplicity."""
    parts = []

    ead_counts = Counter(ead_pfams)
    cbd_counts = Counter(cbd_pfams)

    ead_order = []
    for pf in ead_pfams:
        if pf not in ead_order:
            ead_order.append(pf)

    cbd_order = []
    for pf in cbd_pfams:
        if pf not in cbd_order:
            cbd_order.append(pf)

    for i, pf in enumerate(ead_order, start=1):
        c = ead_counts[pf]
        if c >= 2:
            parts.append(f"EAD{i}*>=2")
        else:
            parts.append(f"EAD{i}")

    for i, pf in enumerate(cbd_order, start=1):
        c = cbd_counts[pf]
        if c >= 2:
            parts.append(f"CBD{i}*>=2")
        else:
            parts.append(f"CBD{i}")

    return "+".join(parts) if parts else "NA"


def candidate_pfams(row):
    """Use the full Pfam list, falling back to the two domain-specific fields."""
    pfam_combo = row.get("pfam_combo", "")
    pfams = split_combo(pfam_combo)

    if pfams:
        return pfams

    pfams = []
    pfams.extend(split_combo(row.get("ead_pfam_combo", "")))
    pfams.extend(split_combo(row.get("cbd_pfam_combo", "")))

    return pfams


def load_family_table(path: Path):
    """Read class, subfamily and Pfam assignments from a tab-separated table."""
    if not path.exists():
        raise SystemExit(f"ERROR: family table not found: {path}")

    pfam_to_major = {}
    pfam_to_subfamily = {}

    parsed_rows = []

    with path.open(errors="replace") as f:
        for line_no, line in enumerate(f, start=1):
            line = line.rstrip("\n")

            if not line.strip():
                continue

            parts = line.split("\t")

            if len(parts) < 2:
                continue

            raw_major = parts[0].strip()
            raw_subfamily = parts[1].strip() if len(parts) > 1 else ""
            raw_pfams = parts[2].strip() if len(parts) > 2 else ""

            major = norm_major(raw_major)
            subfamily = main_subfamily_name(raw_subfamily)
            subfamily_full = raw_subfamily if raw_subfamily else subfamily

            # Architecture labels can lack a Pfam accession.
            pfams = parse_pfam_list(raw_pfams)

            for pf in pfams:
                if pf in pfam_to_major:
                    old = (pfam_to_major[pf], pfam_to_subfamily[pf])
                    new = (major, subfamily)

                    if old != new:
                        raise SystemExit(
                            f"ERROR: Pfam accession {pf} maps to multiple families: "
                            f"{old} vs {new} (line {line_no})"
                        )

                pfam_to_major[pf] = major
                pfam_to_subfamily[pf] = subfamily

                parsed_rows.append({
                    "major_class": major,
                    "subfamily": subfamily,
                    "subfamily_full": subfamily_full,
                    "pfam": pf,
                })

    if not pfam_to_major:
        raise SystemExit("No Pfam accessions found in column 3 of the family table.")
    return pfam_to_major, pfam_to_subfamily, parsed_rows


def classify_candidate(row, pfam_to_major, pfam_to_subfamily):
    input_pfams = candidate_pfams(row)

    all_pfams = [x for x in input_pfams if x.startswith("PF")]

    ead_pfams = []
    cbd_pfams = []
    other_pfams = []

    ead_majors_order = []
    ead_subfamilies_order = []

    pfam_detail_items = []

    for pf in all_pfams:
        if pf in pfam_to_major:
            ead_pfams.append(pf)

            major = pfam_to_major[pf]
            subfamily = pfam_to_subfamily[pf]

            if major not in ead_majors_order:
                ead_majors_order.append(major)

            if subfamily not in ead_subfamilies_order:
                ead_subfamilies_order.append(subfamily)

        elif pf in CBD_ACCESSIONS:
            cbd_pfams.append(pf)

        else:
            other_pfams.append(pf)

    # Keep proteins spanning multiple catalytic classes in a separate group.
    if ead_pfams:
        if len(ead_majors_order) == 1:
            major_class = ead_majors_order[0]
        else:
            major_class = "multi-EAD"
    elif cbd_pfams:
        major_class = "CBD-only"
    else:
        major_class = "Unclassified"

    if major_class in {"CBD-only", "multi-EAD", "Unclassified"}:
        subfamily = major_class
        subfamily_pfam_combo = "NA"
    else:
        # Combine distinct subfamilies assigned to the same class.
        subfamily = format_subfunction_combo(ead_subfamilies_order)

        # Record which Pfam families support each subfamily.
        subfam_to_pfams = defaultdict(list)

        for pf in ead_pfams:
            sf = pfam_to_subfamily[pf]
            subfam_to_pfams[sf].append(pf)

        detail_parts = []

        for sf in ead_subfamilies_order:
            detail_parts.append(
                f"{sf}[{format_presence_combo(subfam_to_pfams[sf])}]"
            )

        subfamily_pfam_combo = "+".join(detail_parts) if detail_parts else "NA"

    new_pfam_combo = format_presence_combo(all_pfams)
    new_ead_pfam_combo = format_presence_combo(ead_pfams)
    new_cbd_pfam_combo = format_presence_combo(cbd_pfams)
    new_module_type = format_module_type(ead_pfams, cbd_pfams)

    return {
        "major_class": major_class,
        "subfamily": subfamily,
        "subfamily_pfam_combo": subfamily_pfam_combo,
        "pfam_combo": new_pfam_combo,
        "ead_pfam_combo": new_ead_pfam_combo,
        "cbd_pfam_combo": new_cbd_pfam_combo,
        "module_type": new_module_type,
        "unmapped_pfam_combo": format_presence_combo(other_pfams),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--families", type=Path, required=True,
                        help="Three-column catalytic family reference TSV")
    parser.add_argument("--candidates", type=Path,
                        help="Candidate TSV from step 01 (default: OUT/candidates/candidates.tsv)")
    parser.add_argument("--out", type=Path, default=Path("results"),
                        help="Root output directory (default: results)")
    args = parser.parse_args()
    source = args.candidates or args.out / "candidates" / "candidates.tsv"
    output = args.out / "annotations"
    output.mkdir(parents=True, exist_ok=True)
    if not source.is_file():
        parser.error(f"Missing candidate table: {source}")

    classes, subfamilies, reference = load_family_table(args.families)
    with (output / "pfam_map.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", lineterminator="\n",
                                fieldnames=["major_class", "subfamily", "subfamily_full", "pfam"])
        writer.writeheader()
        writer.writerows(reference)

    base = ["protein_id", "source", "source_type", "GCF", "votu_or_cluster_id",
            "protein_original_id", "seq_length"]
    labels = ["major_class", "subfamily", "subfamily_pfam_combo", "pfam_combo",
              "ead_pfam_combo", "cbd_pfam_combo", "module_type", "unmapped_pfam_combo"]
    replaced = set(base + labels + ["domain_role_seq", "domain_architecture", "screen_basis"])
    counts = Counter()
    with source.open(errors="replace", newline="") as stream, \
         (output / "classified_candidates.tsv").open("w", newline="") as target:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [col for col in base if col not in fields]
        if missing:
            parser.error("Missing columns: " + ", ".join(missing))
        extra = [col for col in fields if col not in replaced]
        writer = csv.DictWriter(target, fieldnames=base + labels + extra,
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            annotation = classify_candidate(row, classes, subfamilies)
            record = {col: row[col] for col in base + extra}
            writer.writerow({**record, **annotation})
            counts[annotation["major_class"]] += 1

    with (output / "class_counts.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["major_class", "count"])
        writer.writerows(counts.most_common())
    print(f"Annotated records: {sum(counts.values()):,}")
    print(f"Annotation files: {output}")


if __name__ == "__main__":
    main()
