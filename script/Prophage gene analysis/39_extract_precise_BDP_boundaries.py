#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import re
import pandas as pd


# ============================================================
# Paths
# ============================================================

ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_5_prophage/Fig4"
)

MAPPING = (
    ROOT
    / "08_fig4_tables"
    / "38_Caudoviricetes_to_BDP_mapping.tsv"
)

# READ ONLY
ATT = Path(
    "/dssg/home/acct-trench/trench-6/zmj/"
    "att/att_result/att_known_infor.tsv"
)

OUT = (
    ROOT
    / "08_fig4_tables"
    / "39_Caudoviricetes_BDP_precise_boundaries.tsv"
)

OUT_SUMMARY = (
    ROOT
    / "08_fig4_tables"
    / "39_Caudoviricetes_BDP_boundary_summary.txt"
)


EXPECTED = 64321


# ============================================================
# ProBord long-ID pattern
#
# Example:
#
# NZ_JAGKYC010000011.1__provirus_27229_63031_
# 27088-27132-61965-62009-100-100-45
#
# We only parse the final 7 numeric fields.
# ============================================================

PATTERN = re.compile(
    r"^(?P<source>.+__provirus_\d+_\d+)_"
    r"(?P<attL_start>\d+)-"
    r"(?P<attL_end>\d+)-"
    r"(?P<attR_start>\d+)-"
    r"(?P<attR_end>\d+)-"
    r"(?P<score1>[^-]+)-"
    r"(?P<score2>[^-]+)-"
    r"(?P<att_core_length>\d+)$"
)


def current_to_probord_source(x):

    return str(x).replace(
        "_provirus_",
        "__provirus_",
        1
    )


# ============================================================
# 1. Mapping
# ============================================================

print(
    "[1/4] Reading 64,321 strict BDP mappings...",
    flush=True
)

mapping = pd.read_csv(
    MAPPING,
    sep="\t",
    dtype={
        "Prophage_ID": str,
        "ATT_row": int,
        "ProBord_source_ID": str,
    }
)


if len(mapping) != EXPECTED:

    raise RuntimeError(
        f"Expected {EXPECTED:,} mappings, "
        f"found {len(mapping):,}"
    )


if mapping["Prophage_ID"].duplicated().any():

    raise RuntimeError(
        "Duplicated Prophage_ID in mapping."
    )


if mapping["ATT_row"].duplicated().any():

    raise RuntimeError(
        "Duplicated ATT_row in mapping."
    )


wanted = dict(
    zip(
        mapping["ATT_row"].astype(int),
        mapping["Prophage_ID"]
    )
)


print(
    f"Mappings: {len(mapping):,}"
)


# ============================================================
# 2. Extract only wanted ATT rows
#
# We need:
#
# col_0 = ATP/BDP identifier
# col_1 = long border-information ID
# col_2 = host GCF
# col_3 = att core length
# col_4 = precise BDP length
# col_5 = source prophage ID
#
# No downstream sequence columns are parsed.
# ============================================================

print(
    "[2/4] Extracting precise ProBord boundaries...",
    flush=True
)


rows = []


with ATT.open(
    "r",
    encoding="utf-8",
    errors="replace"
) as f:

    for row_idx, line in enumerate(f):

        if row_idx not in wanted:
            continue

        fields = line.rstrip(
            "\n"
        ).split(
            "\t",
            6
        )

        if len(fields) < 6:

            raise RuntimeError(
                f"ATT row {row_idx} has <6 columns."
            )

        bdp_id = fields[0].strip()
        long_id = fields[1].strip()
        host_gcf = fields[2].strip()
        col3_att_length = fields[3].strip()
        col4_bdp_length = fields[4].strip()
        source_id = fields[5].strip()

        m = PATTERN.match(
            long_id
        )

        if m is None:

            raise RuntimeError(
                "Cannot parse ProBord border ID:\n"
                f"ATT row = {row_idx}\n"
                f"{long_id}"
            )

        current_id = wanted[
            row_idx
        ]

        expected_source = (
            current_to_probord_source(
                current_id
            )
        )

        if source_id != expected_source:

            raise RuntimeError(
                "Source-ID mismatch:\n"
                f"Current : {current_id}\n"
                f"Expected: {expected_source}\n"
                f"Observed: {source_id}"
            )


        attL_start = int(
            m.group(
                "attL_start"
            )
        )

        attL_end = int(
            m.group(
                "attL_end"
            )
        )

        attR_start = int(
            m.group(
                "attR_start"
            )
        )

        attR_end = int(
            m.group(
                "attR_end"
            )
        )

        att_core_length = int(
            m.group(
                "att_core_length"
            )
        )

        bdp_length_from_coords = (
            attR_end
            - attL_start
            + 1
        )

        rows.append({

            "Prophage_ID":
                current_id,

            "ProBord_BDP_ID":
                bdp_id,

            "ProBord_source_ID":
                source_id,

            "host_gcf":
                host_gcf,

            "ATT_row":
                row_idx,

            "attL_start":
                attL_start,

            "attL_end":
                attL_end,

            "attR_start":
                attR_start,

            "attR_end":
                attR_end,

            "att_core_length_from_ID":
                att_core_length,

            "att_core_length_col3":
                int(
                    float(
                        col3_att_length
                    )
                ),

            "BDP_length_col4":
                int(
                    float(
                        col4_bdp_length
                    )
                ),

            "BDP_length_from_coordinates":
                bdp_length_from_coords,

            "attB_score_1":
                m.group(
                    "score1"
                ),

            "attB_score_2":
                m.group(
                    "score2"
                ),
        })


bdp = pd.DataFrame(
    rows
)


if len(bdp) != EXPECTED:

    raise RuntimeError(
        f"Expected {EXPECTED:,} BDP records, "
        f"recovered {len(bdp):,}"
    )


# ============================================================
# 3. QC
# ============================================================

print(
    "[3/4] Validating boundary definitions...",
    flush=True
)


bdp[
    "att_core_length_match"
] = (
    bdp[
        "att_core_length_from_ID"
    ]
    ==
    bdp[
        "att_core_length_col3"
    ]
)


bdp[
    "BDP_length_match"
] = (
    bdp[
        "BDP_length_from_coordinates"
    ]
    ==
    bdp[
        "BDP_length_col4"
    ]
)


n_att_match = int(
    bdp[
        "att_core_length_match"
    ].sum()
)

n_len_match = int(
    bdp[
        "BDP_length_match"
    ].sum()
)


print(
    f"att-core length agreement: "
    f"{n_att_match:,} / {len(bdp):,}"
)

print(
    f"BDP length agreement: "
    f"{n_len_match:,} / {len(bdp):,}"
)


# ------------------------------------------------------------
# Recover original source boundaries from Prophage_ID
# ------------------------------------------------------------

SOURCE_RE = re.compile(
    r"^.+_provirus_(\d+)_(\d+)$"
)


source_start = []
source_end = []


for x in bdp[
    "Prophage_ID"
]:

    m = SOURCE_RE.match(
        x
    )

    if m is None:

        raise RuntimeError(
            f"Cannot parse source coordinates: {x}"
        )

    source_start.append(
        int(
            m.group(1)
        )
    )

    source_end.append(
        int(
            m.group(2)
        )
    )


bdp[
    "source_prophage_start"
] = source_start

bdp[
    "source_prophage_end"
] = source_end


# Does the original geNomad region fully contain
# the precise ProBord BDP?
bdp[
    "source_contains_precise_BDP"
] = (
    (
        bdp[
            "source_prophage_start"
        ]
        <=
        bdp[
            "attL_start"
        ]
    )
    &
    (
        bdp[
            "source_prophage_end"
        ]
        >=
        bdp[
            "attR_end"
        ]
    )
)


# Does precise ProBord BDP extend beyond source prediction?
bdp[
    "precise_BDP_extends_left_of_source_bp"
] = (
    bdp[
        "source_prophage_start"
    ]
    -
    bdp[
        "attL_start"
    ]
)


bdp[
    "precise_BDP_extends_right_of_source_bp"
] = (
    bdp[
        "attR_end"
    ]
    -
    bdp[
        "source_prophage_end"
    ]
)


bdp.to_csv(
    OUT,
    sep="\t",
    index=False
)


# ============================================================
# 4. Summary
# ============================================================

print(
    "[4/4] Writing summary...",
    flush=True
)


n_contained = int(
    bdp[
        "source_contains_precise_BDP"
    ].sum()
)


with OUT_SUMMARY.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROBORD PRECISE BOUNDARY QC\n"
    )

    f.write(
        "=" * 80
        + "\n\n"
    )

    f.write(
        f"BDP_matched_Caudoviricetes\t"
        f"{len(bdp)}\n"
    )

    f.write(
        f"att_core_length_matches_col3\t"
        f"{n_att_match}\n"
    )

    f.write(
        f"BDP_length_matches_col4\t"
        f"{n_len_match}\n"
    )

    f.write(
        f"source_geNomad_region_fully_contains_precise_BDP\t"
        f"{n_contained}\n"
    )

    f.write(
        f"source_geNomad_region_does_not_fully_contain_precise_BDP\t"
        f"{len(bdp)-n_contained}\n"
    )

    f.write(
        "\n"
    )

    f.write(
        "Precise BDP span is interpreted as "
        "attL_start through attR_end, inclusive.\n"
    )

    f.write(
        "This interpretation is validated against "
        "ProBord BDP length (col_4).\n"
    )


print()
print("=" * 80)
print("PRECISE BDP BOUNDARY EXTRACTION FINISHED")
print("=" * 80)

print(
    f"BDPs                         : "
    f"{len(bdp):,}"
)

print(
    f"att-core length QC           : "
    f"{n_att_match:,}/{len(bdp):,}"
)

print(
    f"BDP length coordinate QC     : "
    f"{n_len_match:,}/{len(bdp):,}"
)

print(
    f"Source fully contains BDP    : "
    f"{n_contained:,}/{len(bdp):,}"
)

print()

print(
    f"Table:\n{OUT}"
)

print()

print(
    f"Summary:\n{OUT_SUMMARY}"
)
