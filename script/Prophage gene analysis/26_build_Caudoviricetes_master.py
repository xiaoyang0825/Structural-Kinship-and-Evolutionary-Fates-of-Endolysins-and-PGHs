#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import pandas as pd
import re


ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_5_prophage/Fig4"
)

MASTER = (
    ROOT
    / "07_final_analysis_dataset"
    / "05_Fig4_117180_master_with_vOTU_gVOTU_fVOTU.tsv"
)

TAX = (
    ROOT
    / "02_sequence_resources/fna/Taxa_zsh"
    / "Taxa_zsh_lca.tsv"
)

OUTDIR = (
    ROOT
    / "07_final_analysis_dataset"
)

OUT_MASTER = (
    OUTDIR
    / "07_Fig4_Caudoviricetes_prophage_master.tsv"
)

OUT_XLSX = (
    OUTDIR
    / "08_Fig4_Caudoviricetes_prophage_master.xlsx"
)

OUT_TAX = (
    ROOT
    / "05_taxonomy"
    / "02_Caudoviricetes_vOTU_real_taxonomy.tsv"
)

OUT_SUMMARY = (
    ROOT
    / "05_taxonomy"
    / "04_Caudoviricetes_master_summary.txt"
)

OUT_NON_CAUDO = (
    ROOT
    / "05_taxonomy"
    / "03_non_Caudoviricetes_vOTUs.tsv"
)

OUT_MISSING = (
    ROOT
    / "05_taxonomy"
    / "05_master_vOTUs_missing_real_taxonomy.txt"
)


# ============================================================
# Read taxonomy WITHOUT header
# ============================================================

print("[1/6] Reading taxonomy table without header...", flush=True)

tax_cols = [
    "vOTU",
    "taxid",
    "assigned_rank",
    "assigned_taxon",
    "metric_1",
    "metric_2",
    "metric_3",
    "support_score",
    "lineage",
]

tax = pd.read_csv(
    TAX,
    sep="\t",
    header=None,
    names=tax_cols,
    dtype=str,
    low_memory=False
)

print(f"Taxonomy rows: {len(tax):,}")

if len(tax) != 40051:
    raise RuntimeError(
        f"Expected 40,051 taxonomy rows, found {len(tax):,}"
    )

if tax["vOTU"].nunique() != 40051:
    raise RuntimeError(
        "Taxonomy vOTU IDs are not unique."
    )


# ============================================================
# Parse lineage
# ============================================================

print("[2/6] Parsing real taxonomy lineage...", flush=True)


def extract_rank(lineage, prefix):

    if pd.isna(lineage):
        return ""

    lineage = str(lineage)

    parts = lineage.split(";")

    for part in parts:

        part = part.strip()

        if part.startswith(prefix):

            value = part[len(prefix):].strip()

            if value:
                return value

    return ""


tax["Real_realm"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "r_")
)

tax["Real_kingdom"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "k_")
)

tax["Real_phylum"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "p_")
)

tax["Real_class"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "c_")
)

tax["Real_order"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "o_")
)

tax["Real_family"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "f_")
)

tax["Real_subfamily"] = tax["lineage"].apply(
    lambda x: (
        extract_rank(x, "sf_")
        or extract_rank(x, "sbf_")
    )
)

tax["Real_genus"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "g_")
)

tax["Real_species"] = tax["lineage"].apply(
    lambda x: extract_rank(x, "s_")
)


# ============================================================
# Define Caudoviricetes
# ============================================================

tax["Is_Caudoviricetes"] = (
    tax["Real_class"]
    .eq("Caudoviricetes")
)

n_caudo_votu = int(
    tax["Is_Caudoviricetes"].sum()
)

print(
    f"Caudoviricetes vOTUs: "
    f"{n_caudo_votu:,}"
)


# ============================================================
# Read master
# ============================================================

print("[3/6] Reading 117180 master...", flush=True)

master = pd.read_csv(
    MASTER,
    sep="\t",
    low_memory=False,
    dtype={"vOTU": str}
)

if len(master) != 117180:
    raise RuntimeError(
        f"Expected 117,180 master rows, found {len(master):,}"
    )

if master["vOTU"].nunique() != 40051:
    raise RuntimeError(
        f"Expected 40,051 master vOTUs, "
        f"found {master['vOTU'].nunique():,}"
    )


# ============================================================
# Strict vOTU correspondence
# ============================================================

print("[4/6] Checking exact vOTU correspondence...", flush=True)

master_votus = set(
    master["vOTU"].astype(str)
)

tax_votus = set(
    tax["vOTU"].astype(str)
)

missing = sorted(
    master_votus
    - tax_votus
)

extra = sorted(
    tax_votus
    - master_votus
)

with OUT_MISSING.open(
    "w",
    encoding="utf-8"
) as f:

    for x in missing:
        f.write(x + "\n")


print(
    f"Master vOTUs : {len(master_votus):,}"
)

print(
    f"Taxonomy vOTUs: {len(tax_votus):,}"
)

print(
    f"Missing taxonomy: {len(missing):,}"
)

print(
    f"Extra taxonomy: {len(extra):,}"
)

if missing:
    raise RuntimeError(
        f"{len(missing)} master vOTUs have no real taxonomy."
    )

if extra:
    raise RuntimeError(
        f"{len(extra)} taxonomy vOTUs are absent from master."
    )


# ============================================================
# Save real taxonomy table
# ============================================================

real_cols = [
    "vOTU",
    "taxid",
    "assigned_rank",
    "assigned_taxon",
    "support_score",
    "Real_realm",
    "Real_kingdom",
    "Real_phylum",
    "Real_class",
    "Real_order",
    "Real_family",
    "Real_subfamily",
    "Real_genus",
    "Real_species",
    "lineage",
    "Is_Caudoviricetes",
]


tax[
    tax["Is_Caudoviricetes"]
][real_cols].to_csv(
    OUT_TAX,
    sep="\t",
    index=False
)


tax[
    ~tax["Is_Caudoviricetes"]
][real_cols].to_csv(
    OUT_NON_CAUDO,
    sep="\t",
    index=False
)


# ============================================================
# Merge taxonomy to all prophages
# ============================================================

print("[5/6] Merging real taxonomy to prophages...", flush=True)

merged = master.merge(
    tax[real_cols],
    on="vOTU",
    how="left",
    validate="many_to_one"
)

if len(merged) != 117180:
    raise RuntimeError(
        "Row number changed after taxonomy merge."
    )

if merged["Real_class"].isna().sum() != 0:
    raise RuntimeError(
        "Some prophages failed real-taxonomy merge."
    )


caudo = merged[
    merged["Is_Caudoviricetes"]
].copy()

n_caudo_prophage = len(caudo)

print(
    f"Caudoviricetes prophages: "
    f"{n_caudo_prophage:,}"
)

print(
    f"Fraction of clean cohort: "
    f"{n_caudo_prophage / 117180 * 100:.3f}%"
)


# ============================================================
# QC real genus/family coverage
# ============================================================

def nonempty(series):

    s = (
        series.fillna("")
        .astype(str)
        .str.strip()
    )

    return s.ne("")


genus_known = int(
    nonempty(
        caudo["Real_genus"]
    ).sum()
)

family_known = int(
    nonempty(
        caudo["Real_family"]
    ).sum()
)

votu_genus_known = int(
    tax.loc[
        tax["Is_Caudoviricetes"]
        & nonempty(tax["Real_genus"]),
        "vOTU"
    ].nunique()
)

votu_family_known = int(
    tax.loc[
        tax["Is_Caudoviricetes"]
        & nonempty(tax["Real_family"]),
        "vOTU"
    ].nunique()
)


# ============================================================
# Output master
# ============================================================

caudo.to_csv(
    OUT_MASTER,
    sep="\t",
    index=False
)

print("[6/6] Writing Excel and summary...", flush=True)

caudo.to_excel(
    OUT_XLSX,
    index=False
)


with OUT_SUMMARY.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "FIG4 CAUDOVIRICETES MASTER SUMMARY\n"
    )

    f.write(
        "=" * 70
        + "\n\n"
    )

    f.write(
        f"clean_prophages_before_real_taxonomy_filter\t"
        f"{len(master)}\n"
    )

    f.write(
        f"clean_vOTUs_before_filter\t"
        f"{master['vOTU'].nunique()}\n"
    )

    f.write(
        f"real_taxonomy_rows\t"
        f"{len(tax)}\n"
    )

    f.write(
        f"real_taxonomy_unique_vOTUs\t"
        f"{tax['vOTU'].nunique()}\n"
    )

    f.write(
        f"vOTUs_missing_real_taxonomy\t"
        f"{len(missing)}\n"
    )

    f.write(
        f"Caudoviricetes_vOTUs\t"
        f"{n_caudo_votu}\n"
    )

    f.write(
        f"Caudoviricetes_prophages\t"
        f"{n_caudo_prophage}\n"
    )

    f.write(
        f"Caudoviricetes_fraction_pct\t"
        f"{n_caudo_prophage / len(master) * 100:.6f}\n"
    )

    f.write(
        f"Caudoviricetes_vOTUs_with_real_family\t"
        f"{votu_family_known}\n"
    )

    f.write(
        f"Caudoviricetes_vOTUs_with_real_genus\t"
        f"{votu_genus_known}\n"
    )

    f.write(
        f"Caudoviricetes_prophages_with_real_family\t"
        f"{family_known}\n"
    )

    f.write(
        f"Caudoviricetes_prophages_with_real_genus\t"
        f"{genus_known}\n"
    )

    f.write(
        f"output_master_tsv\t"
        f"{OUT_MASTER}\n"
    )

    f.write(
        f"output_master_xlsx\t"
        f"{OUT_XLSX}\n"
    )


print()
print("=" * 70)
print("CAUDOVIRICETES MASTER FINISHED")
print("=" * 70)

print(
    f"Input clean prophages : "
    f"{len(master):,}"
)

print(
    f"Input vOTUs           : "
    f"{master['vOTU'].nunique():,}"
)

print(
    f"Caudoviricetes vOTUs  : "
    f"{n_caudo_votu:,}"
)

print(
    f"Caudoviricetes prophages: "
    f"{n_caudo_prophage:,}"
)

print(
    f"Fraction              : "
    f"{n_caudo_prophage / len(master) * 100:.2f}%"
)

print()

print(
    f"Known real family:"
)

print(
    f"  vOTUs     : "
    f"{votu_family_known:,}"
)

print(
    f"  prophages : "
    f"{family_known:,}"
)

print()

print(
    f"Known real genus:"
)

print(
    f"  vOTUs     : "
    f"{votu_genus_known:,}"
)

print(
    f"  prophages : "
    f"{genus_known:,}"
)

print()

print(
    f"Master TSV:\n{OUT_MASTER}"
)

print()

print(
    f"Master Excel:\n{OUT_XLSX}"
)

print()

print(
    f"Summary:\n{OUT_SUMMARY}"
)

