#!/usr/bin/env python3

from pathlib import Path
import csv
import numpy as np

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import mannwhitneyu


# ============================================================
# Input / output
# ============================================================

ROOT = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/"
    "third_chapter_new_2/8_9/ESMFOLD_update/FIVE_FUNCTION_NETWORKS"
)

OUTDIR = Path(
    "/dssg/home/acct-trench/trench-6/Ting/"
    "PGH_endolysin_evoultion/8_30/Fig2/script"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

OUTSVG = OUTDIR / "FIVE_FUNCTION_TMscore_violin_realP.svg"
OUTTSV = OUTDIR / "FIVE_FUNCTION_TMscore_pairwise_MWU_BH.tsv"


# ============================================================
# Five functions
# ============================================================

FUNCTIONS = [
    (
        "Peptidase",
        "01_Peptidase",
        "Endopeptidase"
    ),
    (
        "Amidase",
        "02_Amidase",
        "N-acetylmuramoyl-\nL-alanine amidase"
    ),
    (
        "Muramidase",
        "03_Muramidase",
        "β-D-muramidase"
    ),
    (
        "Transglycosylase",
        "04_Transglycosylase",
        "Lytic\ntransglycosylase"
    ),
    (
        "Glucosaminidase",
        "05_Glucosaminidase",
        "β-D-glucosaminidase"
    ),
]


# ============================================================
# Colors
# ============================================================

COLORS = {
    "PGH–PGH": "#60B55A",
    "endolysin–endolysin": "#9750B6",
    "PGH–endolysin": "#EB9F6B",
}

GROUP_ORDER = [
    "PGH–PGH",
    "endolysin–endolysin",
    "PGH–endolysin",
]


# ============================================================
# Read edge data
# ============================================================

data = {}

for function, folder_name, label in FUNCTIONS:

    edge_file = ROOT / folder_name / "edge_annotation_full.tsv"

    groups = {
        "PGH–PGH": [],
        "endolysin–endolysin": [],
        "PGH–endolysin": [],
    }

    with edge_file.open() as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:
            tm = float(row["tmscore"])
            s1 = row["source1"]
            s2 = row["source2"]

            if s1 == "bacteria" and s2 == "bacteria":
                group = "PGH–PGH"

            elif s1 == "virus" and s2 == "virus":
                group = "endolysin–endolysin"

            else:
                group = "PGH–endolysin"

            groups[group].append(tm)

    data[function] = groups


# ============================================================
# Pairwise Mann-Whitney tests
# ============================================================

PAIR_ORDER = [
    ("PGH–PGH", "endolysin–endolysin"),
    ("PGH–PGH", "PGH–endolysin"),
    ("endolysin–endolysin", "PGH–endolysin"),
]

tests = []

for function, folder_name, label in FUNCTIONS:

    for g1, g2 in PAIR_ORDER:

        x = np.asarray(
            data[function][g1],
            dtype=float
        )

        y = np.asarray(
            data[function][g2],
            dtype=float
        )

        if len(x) == 0 or len(y) == 0:

            p = 1.0

        else:

            p = mannwhitneyu(
                x,
                y,
                alternative="two-sided"
            ).pvalue

        tests.append({
            "function": function,
            "g1": g1,
            "g2": g2,
            "n1": len(x),
            "n2": len(y),
            "p": p,
        })


# ============================================================
# Global Benjamini-Hochberg correction
# 15 tests together
# ============================================================

pvals = np.array(
    [x["p"] for x in tests],
    dtype=float
)

m = len(pvals)

order = np.argsort(pvals)

adjusted = np.empty(
    m,
    dtype=float
)

running = 1.0

for rank_index in range(
    m - 1,
    -1,
    -1
):

    original_index = order[rank_index]

    rank = rank_index + 1

    value = (
        pvals[original_index]
        * m
        / rank
    )

    running = min(
        running,
        value
    )

    adjusted[original_index] = min(
        running,
        1.0
    )


for i, x in enumerate(tests):

    x["padj"] = adjusted[i]


# ============================================================
# Save statistical results
# ============================================================

with OUTTSV.open("w") as out:

    out.write(
        "function\tgroup1\tgroup2\t"
        "n1\tn2\tp_raw\tp_BH_adjusted\n"
    )

    for x in tests:

        out.write(
            f"{x['function']}\t"
            f"{x['g1']}\t"
            f"{x['g2']}\t"
            f"{x['n1']}\t"
            f"{x['n2']}\t"
            f"{x['p']:.10g}\t"
            f"{x['padj']:.10g}\n"
        )


# ============================================================
# P-value formatting
# ============================================================

def format_p(p):

    """
    Display BH-adjusted P values directly.

    >= 0.001:
        P_adj = 0.032

    < 0.001:
        P_adj = 2.1×10⁻⁶
    """

    if p < 0.001:

        exponent = int(
            np.floor(
                np.log10(p)
            )
        )

        mantissa = (
            p / (10 ** exponent)
        )

        return (
            r"$P_{\mathrm{adj}}$"
            f" = {mantissa:.1f}"
            r"$\times10^{"
            f"{exponent}"
            r"}$"
        )

    else:

        return (
            r"$P_{\mathrm{adj}}$"
            f" = {p:.3f}"
        )


# ============================================================
# Plot
# ============================================================

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.linewidth": 1.0,
    "svg.fonttype": "none",
})


fig, ax = plt.subplots(
    figsize=(11.6, 4.5)
)


# ============================================================
# Function positions
# ============================================================

centers = np.array([
    0.0,
    1.5,
    3.0,
    4.5,
    6.0,
])


offsets = {
    "PGH–PGH": -0.24,
    "endolysin–endolysin": 0.00,
    "PGH–endolysin": 0.24,
}


violin_width = 0.32


# ============================================================
# Draw violins + white boxplots
# ============================================================

for fi, (function, folder_name, label) in enumerate(FUNCTIONS):

    center = centers[fi]

    for group in GROUP_ORDER:

        values = np.asarray(
            data[function][group],
            dtype=float
        )

        pos = center + offsets[group]

        if len(values) == 0:
            continue


        vp = ax.violinplot(
            [values],
            positions=[pos],
            widths=violin_width,
            showmeans=False,
            showmedians=False,
            showextrema=False,
            bw_method="scott"
        )


        for body in vp["bodies"]:

            body.set_facecolor(
                COLORS[group]
            )

            body.set_edgecolor(
                "#555555"
            )

            body.set_linewidth(
                0.7
            )

            body.set_alpha(
                1.0
            )


        ax.boxplot(
            [values],
            positions=[pos],
            widths=0.10,
            patch_artist=True,
            showfliers=False,
            manage_ticks=False,
            zorder=5,

            boxprops=dict(
                facecolor="white",
                edgecolor="#666666",
                linewidth=0.8
            ),

            medianprops=dict(
                color="#666666",
                linewidth=1.0
            ),

            whiskerprops=dict(
                color="#666666",
                linewidth=0.7
            ),

            capprops=dict(
                color="#666666",
                linewidth=0.7
            )
        )


# ============================================================
# P-value brackets
# ============================================================

group_position = {
    "PGH–PGH": -0.24,
    "endolysin–endolysin": 0.00,
    "PGH–endolysin": 0.24,
}


def add_bracket(
    ax,
    x1,
    x2,
    y,
    text
):

    h = 0.014

    ax.plot(
        [x1, x1, x2, x2],
        [y, y + h, y + h, y],
        color="#555555",
        linewidth=0.75,
        clip_on=False
    )

    ax.text(
        (x1 + x2) / 2,
        y + h + 0.006,
        text,
        ha="center",
        va="bottom",
        fontsize=6.2
    )


# Slightly increase vertical spacing because
# real P values are longer than stars.
bracket_levels = [
    0.955,
    1.025,
    1.095,
]


for fi, (function, folder_name, label) in enumerate(FUNCTIONS):

    center = centers[fi]

    function_tests = [
        x
        for x in tests
        if x["function"] == function
    ]


    for level, test in zip(
        bracket_levels,
        function_tests
    ):

        x1 = (
            center
            + group_position[test["g1"]]
        )

        x2 = (
            center
            + group_position[test["g2"]]
        )

        add_bracket(
            ax,
            x1,
            x2,
            level,
            format_p(test["padj"])
        )


# ============================================================
# Axis
# ============================================================

ax.set_ylabel(
    "TM-score",
    fontsize=12
)

# Slightly more headroom for P-value labels
ax.set_ylim(
    0.0,
    1.22
)

ax.set_yticks(
    np.arange(
        0.0,
        1.01,
        0.1
    )
)

ax.set_xlim(
    -0.55,
    6.95
)


ax.set_xticks(
    centers
)

ax.set_xticklabels(
    [x[2] for x in FUNCTIONS],
    rotation=-18,
    ha="center",
    fontsize=10
)


ax.tick_params(
    axis="both",
    direction="out",
    length=3,
    width=0.8
)


for spine in ax.spines.values():

    spine.set_color(
        "#555555"
    )

    spine.set_linewidth(
        1.0
    )


# ============================================================
# Statistical note
# ============================================================

ax.text(
    0.995,
    1.025,
    "Mann–Whitney U test; global Benjamini–Hochberg correction",
    transform=ax.transAxes,
    ha="right",
    va="bottom",
    fontsize=7
)


# ============================================================
# Legend
# ============================================================

handles = [

    Patch(
        facecolor=COLORS["PGH–PGH"],
        edgecolor="none",
        label="PGH – PGH"
    ),

    Patch(
        facecolor=COLORS["endolysin–endolysin"],
        edgecolor="none",
        label="endolysin – endolysin"
    ),

    Patch(
        facecolor=COLORS["PGH–endolysin"],
        edgecolor="none",
        label="PGH – endolysin"
    ),
]


ax.legend(
    handles=handles,
    title="Pairwise comparisons among source groups",
    frameon=False,
    fontsize=8,
    title_fontsize=8,
    loc="upper left",
    bbox_to_anchor=(0.0, -0.31),
    borderaxespad=0
)


# ============================================================
# Save
# ============================================================

fig.subplots_adjust(
    left=0.08,
    right=0.985,
    top=0.88,
    bottom=0.37
)


fig.savefig(
    OUTSVG,
    format="svg",
    bbox_inches="tight"
)


plt.close(fig)


# ============================================================
# QC
# ============================================================

print("=" * 90)

print("Five functions:",
      len(FUNCTIONS))

print("Pairwise tests:",
      len(tests))

print()

for x in tests:

    print(
        f"{x['function']:20s} "
        f"{x['g1']:25s} vs "
        f"{x['g2']:25s} "
        f"rawP={x['p']:.6g} "
        f"BH_P={x['padj']:.6g}"
    )

print()

print("SVG:")
print(OUTSVG)

print()

print("Statistics:")
print(OUTTSV)

