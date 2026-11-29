#!/usr/bin/env python3

from pathlib import Path
import csv

WORKDIR = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/"
    "third_chapter_new_2/8_9/ESMFOLD_update"
)

INFILE = WORKDIR / "ALL557_foldseek_easysearch.tsv"

NODE_ANNOT = (
    WORKDIR /
    "FIVE_FUNCTION_NETWORKS/"
    "ALL_557_node_function_annotation.tsv"
)

OUTFILE = WORKDIR / "ALL557_foldseek_unique_edges.tsv"

COLUMNS = [
    "query",
    "target",
    "evalue",
    "bits",
    "prob",
    "lddt",
    "alntmscore",
    "qtmscore",
    "ttmscore",
    "alnlen",
    "qlen",
    "tlen",
    "qcov",
    "tcov",
]


# ============================================================
# Read node annotation
# ============================================================

node_info = {}

with NODE_ANNOT.open() as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        node_info[row["node_id"]] = {
            "source": row["source"],
            "function": row["function"],
            "major_class": row["major_class"],
        }

print(f"Annotated nodes: {len(node_info)}")


# ============================================================
# Read Foldseek output and collapse to unique undirected pairs
# ============================================================

best_pair = {}

raw_rows = 0
self_hits = 0
unknown_nodes = 0

with INFILE.open() as f:

    reader = csv.reader(f, delimiter="\t")

    for fields in reader:

        if not fields:
            continue

        raw_rows += 1

        if len(fields) != len(COLUMNS):
            raise RuntimeError(
                f"Expected {len(COLUMNS)} columns, "
                f"found {len(fields)} at row {raw_rows}"
            )

        row = dict(zip(COLUMNS, fields))

        q = row["query"]
        t = row["target"]

        # ----------------------------------------------------
        # Remove self hits
        # ----------------------------------------------------

        if q == t:
            self_hits += 1
            continue

        # ----------------------------------------------------
        # Check node IDs
        # ----------------------------------------------------

        if q not in node_info or t not in node_info:
            unknown_nodes += 1
            continue

        # ----------------------------------------------------
        # Canonical undirected pair
        # ----------------------------------------------------

        a, b = sorted([q, t])

        key = (a, b)

        tm = float(row["alntmscore"])

        # ----------------------------------------------------
        # Keep highest alntmscore for same unordered pair
        # ----------------------------------------------------

        if key not in best_pair:
            best_pair[key] = row

        else:
            old_tm = float(
                best_pair[key]["alntmscore"]
            )

            if tm > old_tm:
                best_pair[key] = row


# ============================================================
# Write cleaned edge table
# ============================================================

with OUTFILE.open("w") as out:

    header = [
        "source_node",
        "target_node",
        "tmscore",
        "alntmscore",
        "qtmscore",
        "ttmscore",
        "evalue",
        "bits",
        "prob",
        "lddt",
        "alnlen",
        "qlen",
        "tlen",
        "qcov",
        "tcov",
        "source1",
        "source2",
        "edge_type",
        "function1",
        "function2",
    ]

    out.write("\t".join(header) + "\n")

    for a, b in sorted(best_pair):

        row = best_pair[(a, b)]

        source1 = node_info[a]["source"]
        source2 = node_info[b]["source"]

        function1 = node_info[a]["function"]
        function2 = node_info[b]["function"]

        if source1 == source2:
            edge_type = "same_source"
        else:
            edge_type = "cross_source"

        values = [
            a,
            b,
            row["alntmscore"],
            row["alntmscore"],
            row["qtmscore"],
            row["ttmscore"],
            row["evalue"],
            row["bits"],
            row["prob"],
            row["lddt"],
            row["alnlen"],
            row["qlen"],
            row["tlen"],
            row["qcov"],
            row["tcov"],
            source1,
            source2,
            edge_type,
            function1,
            function2,
        ]

        out.write("\t".join(values) + "\n")


# ============================================================
# Statistics
# ============================================================

same_source = 0
cross_source = 0
same_function = 0
cross_function = 0

for a, b in best_pair:

    s1 = node_info[a]["source"]
    s2 = node_info[b]["source"]

    f1 = node_info[a]["function"]
    f2 = node_info[b]["function"]

    if s1 == s2:
        same_source += 1
    else:
        cross_source += 1

    if f1 == f2:
        same_function += 1
    else:
        cross_function += 1


print()
print("=" * 70)
print("ALL557 FOLDSEEK EDGE CLEANING")
print("=" * 70)
print(f"Raw Foldseek rows             : {raw_rows}")
print(f"Self hits removed             : {self_hits}")
print(f"Rows with unknown node IDs    : {unknown_nodes}")
print(f"Unique undirected node pairs  : {len(best_pair)}")
print()
print(f"Same-source pairs             : {same_source}")
print(f"Cross-source pairs            : {cross_source}")
print()
print(f"Same-function pairs           : {same_function}")
print(f"Cross-function pairs          : {cross_function}")
print()
print(f"Output: {OUTFILE}")
print("=" * 70)

