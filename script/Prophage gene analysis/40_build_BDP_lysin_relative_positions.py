#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# Paths
# ============================================================

ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_5_prophage/Fig4"
)

BOUNDARY = (
    ROOT
    / "08_fig4_tables"
    / "39_Caudoviricetes_BDP_precise_boundaries.tsv"
)

MANIFEST = (
    ROOT
    / "02_sequence_resources/faa"
    / "02_Fig4_117225_prophage_protein_manifest.tsv"
)

LYSIN = (
    ROOT
    / "03_lysin_annotation/05_standard_family"
    / "02_prophage_lysin.analysis_ready.seven_major.tsv"
)

OUT_BDP = (
    ROOT
    / "08_fig4_tables"
    / "40_Caudoviricetes_BDP_gene_position_summary.tsv"
)

OUT_LYSIN = (
    ROOT
    / "08_fig4_tables"
    / "40_Caudoviricetes_BDP_lysin_relative_positions.tsv"
)

OUT_SUMMARY = (
    ROOT
    / "08_fig4_tables"
    / "40_Caudoviricetes_BDP_lysin_position_summary.txt"
)


EXPECTED_BDP = 64321
CHUNKSIZE = 250000


# ============================================================
# 1. Read precise BDP boundaries
# ============================================================

print(
    "[1/5] Reading precise BDP boundaries...",
    flush=True
)

bdp = pd.read_csv(
    BOUNDARY,
    sep="\t",
    usecols=[
        "Prophage_ID",
        "ProBord_BDP_ID",
        "attL_start",
        "attR_end",
        "BDP_length_from_coordinates",
    ],
    dtype={
        "Prophage_ID": str,
        "ProBord_BDP_ID": str,
        "attL_start": int,
        "attR_end": int,
        "BDP_length_from_coordinates": int,
    }
)


if len(bdp) != EXPECTED_BDP:

    raise RuntimeError(
        f"Expected {EXPECTED_BDP:,} BDPs, "
        f"found {len(bdp):,}"
    )


if bdp["Prophage_ID"].duplicated().any():

    raise RuntimeError(
        "Duplicated Prophage_ID in BDP table."
    )


bdp_ids = set(
    bdp["Prophage_ID"]
)


left_map = dict(
    zip(
        bdp["Prophage_ID"],
        bdp["attL_start"]
    )
)

right_map = dict(
    zip(
        bdp["Prophage_ID"],
        bdp["attR_end"]
    )
)


print(
    f"BDPs: {len(bdp):,}"
)


# ============================================================
# 2. Read formal lysin proteins
#
# Use the SAME analysis-ready seven-major lysin set
# used in the existing Fig4 analysis.
# ============================================================

print(
    "[2/5] Reading analysis-ready lysin proteins...",
    flush=True
)

lysin = pd.read_csv(
    LYSIN,
    sep="\t",
    usecols=[
        "protein_id",
        "prophage_id",
        "gene_index",
        "protein_start",
        "protein_end",
        "strand",
        "major_class",
        "subfamily",
        "module_type",
        "standardization_status",
    ],
    dtype={
        "protein_id": str,
        "prophage_id": str,
        "major_class": str,
        "subfamily": str,
        "module_type": str,
        "standardization_status": str,
    }
)


if lysin["protein_id"].duplicated().any():

    dup = lysin[
        lysin["protein_id"].duplicated(
            keep=False
        )
    ]

    raise RuntimeError(
        "Duplicated protein_id in formal lysin table.\n"
        + dup.head(20).to_string(index=False)
    )


# Keep only the 64,321 BDP cohort
lysin_bdp = lysin[
    lysin["prophage_id"].isin(
        bdp_ids
    )
].copy()


lysin_ids = set(
    lysin_bdp["protein_id"]
)


print(
    f"All formal lysin proteins: "
    f"{len(lysin):,}"
)

print(
    f"Lysin proteins from 64,321 BDP cohort: "
    f"{len(lysin_bdp):,}"
)

print(
    f"BDPs containing >=1 formal lysin: "
    f"{lysin_bdp['prophage_id'].nunique():,}"
)


# ============================================================
# 3. Scan protein manifest
#
# For each mapped BDP:
#
# 1. retain proteins fully located between
#    attL_start and attR_end
#
# 2. obtain number of available viral proteins
#
# 3. derive local gene order
#
# We only keep aggregate information for all proteins.
# Actual rows are retained only for lysin proteins.
# ============================================================

print(
    "[3/5] Scanning protein manifest...",
    flush=True
)


agg_parts = []
lysin_hits = []

n_manifest_rows = 0
n_mapped_rows = 0
n_inside_rows = 0


usecols = [
    "protein_id",
    "prophage_id",
    "gene_index",
    "protein_start",
    "protein_end",
    "strand",
]


for chunk_no, x in enumerate(
    pd.read_csv(
        MANIFEST,
        sep="\t",
        usecols=usecols,
        chunksize=CHUNKSIZE,
        low_memory=False
    ),
    start=1
):

    n_manifest_rows += len(x)

    # --------------------------------------------------------
    # Current 64,321 BDP cohort only
    # --------------------------------------------------------

    x = x[
        x["prophage_id"].isin(
            bdp_ids
        )
    ].copy()

    n_mapped_rows += len(x)

    if x.empty:
        continue


    # numeric
    for c in [
        "gene_index",
        "protein_start",
        "protein_end",
    ]:

        x[c] = pd.to_numeric(
            x[c],
            errors="coerce"
        )


    if x[
        [
            "gene_index",
            "protein_start",
            "protein_end",
        ]
    ].isna().any().any():

        raise RuntimeError(
            f"Non-numeric protein coordinates "
            f"in manifest chunk {chunk_no}."
        )


    x["attL_start"] = (
        x["prophage_id"]
        .map(
            left_map
        )
    )

    x["attR_end"] = (
        x["prophage_id"]
        .map(
            right_map
        )
    )


    # --------------------------------------------------------
    # Protein must be fully inside precise BDP boundary
    # --------------------------------------------------------

    inside = (
        (x["protein_start"] >= x["attL_start"])
        &
        (x["protein_end"] <= x["attR_end"])
    )

    x = x[
        inside
    ].copy()

    n_inside_rows += len(x)

    if x.empty:
        continue


    # --------------------------------------------------------
    # Aggregate gene information per BDP
    # --------------------------------------------------------

    a = (
        x.groupby(
            "prophage_id",
            sort=False
        )
        .agg(
            n_genes=(
                "protein_id",
                "size"
            ),
            min_gene_index=(
                "gene_index",
                "min"
            ),
            max_gene_index=(
                "gene_index",
                "max"
            ),
            min_protein_start=(
                "protein_start",
                "min"
            ),
            max_protein_end=(
                "protein_end",
                "max"
            ),
        )
        .reset_index()
    )

    agg_parts.append(
        a
    )


    # --------------------------------------------------------
    # Retain only formal lysin rows
    # --------------------------------------------------------

    hit = x[
        x["protein_id"].isin(
            lysin_ids
        )
    ].copy()

    if not hit.empty:

        lysin_hits.append(
            hit[
                [
                    "protein_id",
                    "prophage_id",
                    "gene_index",
                    "protein_start",
                    "protein_end",
                    "strand",
                    "attL_start",
                    "attR_end",
                ]
            ]
        )


    print(
        f"  chunk={chunk_no:>2} | "
        f"manifest={n_manifest_rows:,} | "
        f"mapped={n_mapped_rows:,} | "
        f"inside BDP={n_inside_rows:,}",
        flush=True
    )


# ============================================================
# Combine aggregate statistics across chunks
# ============================================================

if len(agg_parts) == 0:

    raise RuntimeError(
        "No proteins found inside BDP boundaries."
    )


agg = pd.concat(
    agg_parts,
    ignore_index=True
)


agg = (
    agg.groupby(
        "prophage_id",
        sort=False
    )
    .agg(
        n_genes=(
            "n_genes",
            "sum"
        ),
        min_gene_index=(
            "min_gene_index",
            "min"
        ),
        max_gene_index=(
            "max_gene_index",
            "max"
        ),
        min_protein_start=(
            "min_protein_start",
            "min"
        ),
        max_protein_end=(
            "max_protein_end",
            "max"
        ),
    )
    .reset_index()
)


# ============================================================
# Gene-index continuity QC
#
# If proteins form a continuous interval in the original
# geNomad numbering:
#
# N = max_index - min_index + 1
#
# Then local BDP gene index can be obtained exactly by:
#
# local_index = original_index - min_index + 1
# ============================================================

agg[
    "index_span"
] = (
    agg["max_gene_index"]
    -
    agg["min_gene_index"]
    +
    1
)


agg[
    "gene_index_contiguous"
] = (
    agg["index_span"]
    ==
    agg["n_genes"]
)


n_contiguous = int(
    agg["gene_index_contiguous"].sum()
)


# ============================================================
# Add all 64,321 BDPs, including those with zero available
# manifest proteins inside precise boundary
# ============================================================

bdp_summary = (
    bdp[
        [
            "Prophage_ID",
            "ProBord_BDP_ID",
            "attL_start",
            "attR_end",
            "BDP_length_from_coordinates",
        ]
    ]
    .merge(
        agg,
        how="left",
        left_on="Prophage_ID",
        right_on="prophage_id"
    )
)


bdp_summary.drop(
    columns=[
        "prophage_id"
    ],
    inplace=True,
    errors="ignore"
)


bdp_summary["n_genes"] = (
    bdp_summary["n_genes"]
    .fillna(0)
    .astype(int)
)


bdp_summary.to_csv(
    OUT_BDP,
    sep="\t",
    index=False
)


# ============================================================
# 4. Construct lysin relative positions
# ============================================================

print(
    "[4/5] Calculating lysin relative positions...",
    flush=True
)


if len(lysin_hits) == 0:

    raise RuntimeError(
        "No formal lysin proteins found "
        "inside the precise BDP boundaries."
    )


pos = pd.concat(
    lysin_hits,
    ignore_index=True
)


if pos["protein_id"].duplicated().any():

    raise RuntimeError(
        "A lysin protein appeared more than once "
        "in manifest scan."
    )


# Add formal lysin annotations
lysin_anno = lysin_bdp[
    [
        "protein_id",
        "major_class",
        "subfamily",
        "module_type",
        "standardization_status",
    ]
].copy()


pos = pos.merge(
    lysin_anno,
    on="protein_id",
    how="left",
    validate="one_to_one"
)


# Add BDP gene statistics
pos = pos.merge(
    agg[
        [
            "prophage_id",
            "n_genes",
            "min_gene_index",
            "max_gene_index",
            "gene_index_contiguous",
        ]
    ],
    on="prophage_id",
    how="left",
    validate="many_to_one"
)


# ------------------------------------------------------------
# Local BDP gene index
# ------------------------------------------------------------

pos[
    "BDP_gene_index"
] = (
    pos["gene_index"]
    -
    pos["min_gene_index"]
    +
    1
)


# ------------------------------------------------------------
# Article-style relative position:
#
# gene index / total number of viral genes
# ------------------------------------------------------------

pos[
    "relative_position"
] = (
    pos["BDP_gene_index"]
    /
    pos["n_genes"]
)


# Hard range QC
bad = pos[
    (
        pos["relative_position"] <= 0
    )
    |
    (
        pos["relative_position"] > 1
    )
]


if len(bad) > 0:

    raise RuntimeError(
        "Invalid relative positions detected:\n"
        + bad.head(20).to_string(
            index=False
        )
    )


# ------------------------------------------------------------
# Order columns
# ------------------------------------------------------------

pos = pos[
    [
        "protein_id",
        "prophage_id",
        "major_class",
        "subfamily",
        "module_type",
        "gene_index",
        "BDP_gene_index",
        "n_genes",
        "relative_position",
        "protein_start",
        "protein_end",
        "strand",
        "attL_start",
        "attR_end",
        "gene_index_contiguous",
        "standardization_status",
    ]
]


pos.to_csv(
    OUT_LYSIN,
    sep="\t",
    index=False
)


# ============================================================
# 5. Summary
# ============================================================

print(
    "[5/5] Writing summary...",
    flush=True
)


n_bdp_with_protein = int(
    (
        bdp_summary["n_genes"] > 0
    ).sum()
)

n_bdp_without_protein = (
    len(bdp_summary)
    -
    n_bdp_with_protein
)


n_lysin_total_bdp = len(
    lysin_bdp
)

n_lysin_inside = len(
    pos
)

n_lysin_outside_or_missing = (
    n_lysin_total_bdp
    -
    n_lysin_inside
)


n_lysin_bdp = int(
    pos[
        "prophage_id"
    ].nunique()
)


n_position_contiguous = int(
    pos[
        "gene_index_contiguous"
    ].sum()
)


with OUT_SUMMARY.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "CAUDOVIRICETES BDP LYSIN RELATIVE POSITION\n"
    )

    f.write(
        "=" * 80
        + "\n\n"
    )

    f.write(
        "[BDP cohort]\n"
    )

    f.write(
        f"BDP_total\t"
        f"{len(bdp_summary)}\n"
    )

    f.write(
        f"BDP_with_available_manifest_genes_inside_boundary\t"
        f"{n_bdp_with_protein}\n"
    )

    f.write(
        f"BDP_without_available_manifest_genes_inside_boundary\t"
        f"{n_bdp_without_protein}\n\n"
    )


    f.write(
        "[Protein manifest]\n"
    )

    f.write(
        f"Manifest_rows_scanned\t"
        f"{n_manifest_rows}\n"
    )

    f.write(
        f"Manifest_proteins_from_BDP_cohort\t"
        f"{n_mapped_rows}\n"
    )

    f.write(
        f"Manifest_proteins_fully_inside_precise_BDP_boundaries\t"
        f"{n_inside_rows}\n\n"
    )


    f.write(
        "[Gene-index QC]\n"
    )

    f.write(
        f"BDPs_with_gene_index_statistics\t"
        f"{len(agg)}\n"
    )

    f.write(
        f"BDPs_with_contiguous_gene_indices\t"
        f"{n_contiguous}\n"
    )

    f.write(
        f"BDPs_with_noncontiguous_gene_indices\t"
        f"{len(agg)-n_contiguous}\n\n"
    )


    f.write(
        "[Lysin]\n"
    )

    f.write(
        f"Formal_lysin_proteins_in_64321_BDP_cohort\t"
        f"{n_lysin_total_bdp}\n"
    )

    f.write(
        f"Lysin_proteins_found_inside_precise_BDP_boundaries\t"
        f"{n_lysin_inside}\n"
    )

    f.write(
        f"Lysin_proteins_outside_boundary_or_not_available\t"
        f"{n_lysin_outside_or_missing}\n"
    )

    f.write(
        f"BDPs_with_at_least_one_positioned_lysin\t"
        f"{n_lysin_bdp}\n"
    )

    f.write(
        f"Positioned_lysin_rows_from_contiguous_gene_index_BDPs\t"
        f"{n_position_contiguous}\n\n"
    )


    f.write(
        "[Relative-position definition]\n"
    )

    f.write(
        "BDP_gene_index = original gene_index "
        "- minimum retained gene_index + 1\n"
    )

    f.write(
        "Relative_position = "
        "BDP_gene_index / total retained viral genes\n"
    )

    f.write(
        "Proteins are retained when the complete coding "
        "region lies within attL_start through attR_end.\n\n"
    )


    f.write(
        "[Outputs]\n"
    )

    f.write(
        f"BDP_gene_summary\t"
        f"{OUT_BDP}\n"
    )

    f.write(
        f"Lysin_relative_positions\t"
        f"{OUT_LYSIN}\n"
    )


print()
print("=" * 80)
print("BDP LYSIN POSITION TABLE FINISHED")
print("=" * 80)

print(
    f"BDPs                           : "
    f"{len(bdp_summary):,}"
)

print(
    f"BDPs with available genes      : "
    f"{n_bdp_with_protein:,}"
)

print(
    f"Contiguous gene-index BDPs      : "
    f"{n_contiguous:,}/{len(agg):,}"
)

print(
    f"Formal lysins in BDP cohort     : "
    f"{n_lysin_total_bdp:,}"
)

print(
    f"Positioned lysins               : "
    f"{n_lysin_inside:,}"
)

print(
    f"BDPs with positioned lysin      : "
    f"{n_lysin_bdp:,}"
)

print()

print(
    f"Position table:\n{OUT_LYSIN}"
)

print()

print(
    f"Summary:\n{OUT_SUMMARY}"
)
