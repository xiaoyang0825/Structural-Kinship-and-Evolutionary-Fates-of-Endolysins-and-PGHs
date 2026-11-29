#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from collections import defaultdict
import pandas as pd


# ============================================================
# Paths
# ============================================================

ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_5_prophage/Fig4"
)

MASTER = (
    ROOT
    / "07_final_analysis_dataset"
    / "07_Fig4_Caudoviricetes_prophage_master.tsv"
)

# READ ONLY
ATT = Path(
    "/dssg/home/acct-trench/trench-6/zmj/"
    "att/att_result/att_known_infor.tsv"
)

OUTDIR = ROOT / "08_fig4_tables"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_MAPPING = (
    OUTDIR
    / "38_Caudoviricetes_to_BDP_mapping.tsv"
)

OUT_UNMAPPED = (
    OUTDIR
    / "38_Caudoviricetes_not_BDP_mapped.tsv"
)

OUT_AMBIGUOUS = (
    OUTDIR
    / "38_Caudoviricetes_to_BDP_ambiguous.tsv"
)

OUT_SUMMARY = (
    OUTDIR
    / "38_Caudoviricetes_BDP_mapping_summary.txt"
)


EXPECTED_CURRENT = 114622
EXPECTED_BDP = 430134


# ============================================================
# 1. Current cohort
# ============================================================

print(
    "[1/4] Reading current Caudoviricetes cohort...",
    flush=True
)

master = pd.read_csv(
    MASTER,
    sep="\t",
    usecols=[
        "Prophage_ID",
        "Real_class",
    ],
    dtype=str
)

if len(master) != EXPECTED_CURRENT:

    raise RuntimeError(
        f"Expected {EXPECTED_CURRENT:,} current prophages, "
        f"found {len(master):,}"
    )

if master["Prophage_ID"].duplicated().any():

    raise RuntimeError(
        "Duplicated Prophage_ID in current master."
    )

if not (
    master["Real_class"]
    .fillna("")
    .eq("Caudoviricetes")
    .all()
):

    raise RuntimeError(
        "Current master contains non-Caudoviricetes."
    )


current_ids = set(
    master["Prophage_ID"]
)

print(
    f"Current prophages: {len(current_ids):,}"
)


# ============================================================
# 2. Scan ONLY col_5 of headerless ATT table
#
# ATT example:
#
# col_5 =
# NZ_JAGKYC010000011.1__provirus_27229_63031
#
# Current master:
#
# NZ_JAGKYC010000011.1_provirus_27229_63031
#
# Therefore ONLY formatting normalization:
#
# __provirus_  ->  _provirus_
#
# Start/end coordinates are NOT modified.
#
# For speed:
# line.split("\t", 6)
#
# parses only the first six columns and never parses
# the very long downstream sequence fields.
# ============================================================

print(
    "[2/4] Scanning ProBord BDP source IDs (ATT col_5 only)...",
    flush=True
)

current_to_rows = defaultdict(
    list
)

bdp_rows = 0
valid_col5 = 0
matched_rows = 0

first_examples = []


with ATT.open(
    "r",
    encoding="utf-8",
    errors="replace"
) as f:

    for row_idx, line in enumerate(
        f
    ):

        bdp_rows += 1

        # We only need the sixth field (index 5).
        # maxsplit=6 prevents parsing the remainder of the line.
        fields = line.rstrip(
            "\n"
        ).split(
            "\t",
            6
        )

        if len(fields) < 6:
            continue

        att_id_raw = fields[
            5
        ].strip()

        if not att_id_raw:
            continue

        valid_col5 += 1

        current_id = (
            att_id_raw
            .replace(
                "__provirus_",
                "_provirus_",
                1
            )
        )

        if current_id in current_ids:

            matched_rows += 1

            current_to_rows[
                current_id
            ].append(
                (
                    row_idx,
                    att_id_raw
                )
            )

            if len(
                first_examples
            ) < 10:

                first_examples.append(
                    (
                        current_id,
                        att_id_raw,
                        row_idx
                    )
                )

        if (
            bdp_rows % 100000
            == 0
        ):

            print(
                f"  BDP rows={bdp_rows:,} | "
                f"matched current IDs="
                f"{len(current_to_rows):,}",
                flush=True
            )


print(
    f"BDP rows scanned : {bdp_rows:,}"
)

print(
    f"Valid col_5 IDs  : {valid_col5:,}"
)

print(
    f"Matched ATT rows : {matched_rows:,}"
)

print(
    f"Matched current prophages: "
    f"{len(current_to_rows):,}"
)


# ============================================================
# 3. Resolve unique / ambiguous
# ============================================================

print(
    "[3/4] Resolving one-to-one mappings...",
    flush=True
)

unique_rows = []
ambiguous_rows = []


for prophage_id in master[
    "Prophage_ID"
]:

    hits = current_to_rows.get(
        prophage_id,
        []
    )

    if len(hits) == 1:

        att_row, att_id = hits[
            0
        ]

        unique_rows.append({

            "Prophage_ID":
                prophage_id,

            "ATT_row":
                att_row,

            "ProBord_source_ID":
                att_id,

            "Mapping_method":
                "exact_accession_start_end_after_separator_normalization",
        })

    elif len(hits) > 1:

        for att_row, att_id in hits:

            ambiguous_rows.append({

                "Prophage_ID":
                    prophage_id,

                "ATT_row":
                    att_row,

                "ProBord_source_ID":
                    att_id,

                "n_ATT_matches":
                    len(hits),
            })


unique = pd.DataFrame(
    unique_rows
)

ambiguous = pd.DataFrame(
    ambiguous_rows
)


unique.to_csv(
    OUT_MAPPING,
    sep="\t",
    index=False
)

ambiguous.to_csv(
    OUT_AMBIGUOUS,
    sep="\t",
    index=False
)


ambiguous_ids = set(
    ambiguous[
        "Prophage_ID"
    ]
) if len(
    ambiguous
) else set()


mapped_ids = set(
    unique[
        "Prophage_ID"
    ]
) if len(
    unique
) else set()


unmapped = master[
    ~master[
        "Prophage_ID"
    ].isin(
        mapped_ids
        | ambiguous_ids
    )
].copy()


unmapped.to_csv(
    OUT_UNMAPPED,
    sep="\t",
    index=False
)


# ============================================================
# Hard QC
# ============================================================

if bdp_rows != EXPECTED_BDP:

    print(
        f"WARNING: expected {EXPECTED_BDP:,} BDP rows, "
        f"observed {bdp_rows:,}."
    )


if len(unique) == 0:

    raise RuntimeError(
        "No unique BDP mappings found."
    )


# ============================================================
# 4. Summary
# ============================================================

print(
    "[4/4] Writing summary...",
    flush=True
)


with OUT_SUMMARY.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "CAUDOVIRICETES TO PROBORD BDP MAPPING\n"
    )

    f.write(
        "=" * 80
        + "\n\n"
    )

    f.write(
        "[Inputs]\n"
    )

    f.write(
        f"Current_Caudoviricetes\t"
        f"{len(master)}\n"
    )

    f.write(
        f"ProBord_BDP_rows\t"
        f"{bdp_rows}\n"
    )

    f.write(
        f"ATT_col5_valid_IDs\t"
        f"{valid_col5}\n\n"
    )


    f.write(
        "[Mapping]\n"
    )

    f.write(
        f"Unique_BDP_mapped_prophages\t"
        f"{len(unique)}\n"
    )

    f.write(
        f"Mapping_fraction_pct\t"
        f"{len(unique)/len(master)*100:.4f}%\n"
    )

    f.write(
        f"Ambiguous_current_prophages\t"
        f"{len(ambiguous_ids)}\n"
    )

    f.write(
        f"Unmapped_current_prophages\t"
        f"{len(unmapped)}\n\n"
    )


    f.write(
        "[Mapping definition]\n"
    )

    f.write(
        "ProBord source ID = headerless att_known_infor.tsv col_5.\n"
    )

    f.write(
        "Only '__provirus_' was normalized to '_provirus_'.\n"
    )

    f.write(
        "Contig accession, provirus start coordinate, "
        "and provirus end coordinate must otherwise match exactly.\n"
    )

    f.write(
        "No coordinate tolerance or fuzzy matching was used.\n\n"
    )


    f.write(
        "[First mapping examples]\n"
    )

    for (
        current_id,
        att_id,
        att_row
    ) in first_examples:

        f.write(
            f"{current_id}\t"
            f"{att_id}\t"
            f"ATT_row={att_row}\n"
        )


    f.write(
        "\n[Outputs]\n"
    )

    f.write(
        f"Unique_mapping\t"
        f"{OUT_MAPPING}\n"
    )

    f.write(
        f"Ambiguous\t"
        f"{OUT_AMBIGUOUS}\n"
    )

    f.write(
        f"Unmapped\t"
        f"{OUT_UNMAPPED}\n"
    )


print()
print("=" * 80)
print("FAST STRICT BDP MAPPING FINISHED")
print("=" * 80)

print(
    f"Current Caudoviricetes : "
    f"{len(master):,}"
)

print(
    f"ProBord BDPs           : "
    f"{bdp_rows:,}"
)

print(
    f"Unique BDP matched     : "
    f"{len(unique):,}"
)

print(
    f"Ambiguous              : "
    f"{len(ambiguous_ids):,}"
)

print(
    f"Unmapped               : "
    f"{len(unmapped):,}"
)

print()

print(
    f"Summary:\n{OUT_SUMMARY}"
)
