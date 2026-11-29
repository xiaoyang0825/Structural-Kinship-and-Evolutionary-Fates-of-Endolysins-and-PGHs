#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from collections import Counter, defaultdict
import csv
import re
import sys

csv.field_size_limit(sys.maxsize)


# ============================================================
# 输入文件
# ============================================================

INPUT_MASTER = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/diamond_lysin_screen/domain_filter_after_interproscan_final_v2/02_functional_screening/candidate_lysin_nonVAL_domain_filtered.master_table.txt"
)

# 如果你的 master 还是 .tsv，可以自动 fallback
INPUT_MASTER_FALLBACK = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/diamond_lysin_screen/domain_filter_after_interproscan_final_v2/02_functional_screening/candidate_lysin_nonVAL_domain_filtered.master_table.tsv"
)

FAMILY_TABLE = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_family_citation.txt"
)


# ============================================================
# 输出目录
# ============================================================

OUTDIR = Path(
    "/dssg/home/acct-trench/trench-6/Ting/Third_Chapter/third_chapter_new_2/lysin_poisitive_data/diamond_lysin_screen/domain_filter_after_interproscan_final_v2/03_reannotate_by_standard_family"
)

OUT_MASTER = OUTDIR / "candidate_lysin_nonVAL_domain_filtered.master_table.standard_family.tsv"
OUT_SUMMARY = OUTDIR / "candidate_lysin_nonVAL_domain_filtered.master_table.standard_family.summary.tsv"
OUT_PFAM_MAP = OUTDIR / "standard_lysin_family_pfam_map.parsed.tsv"
OUT_UNMAPPED_PFAM = OUTDIR / "unmapped_pfam_in_master.tsv"


# ============================================================
# 固定 CBD accession
# ============================================================

CBD_ACCESSIONS = {
    "PF12123", "PF08230", "SM01095", "PF01473", "PS51170", "PF12200",
    "PF08310", "PF01476", "cd00118", "PS51782", "SM00257", "PF01471",
    "PF09374", "PF18341", "PF08239", "PF08460", "PS51781", "SM00287",
    "PS51272", "PF00395", "PF05036", "PS51724", "PF16775"
}


# ============================================================
# major_class 标准名
# ============================================================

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


MAJOR_ORDER = [
    "AMIDASES",
    "PEPTIDASES",
    "Glucosaminidases",
    "Muramidases",
    "Muramidases_lytic_transglycosylases",
    "CBD-only",
    "multi-EAD",
]


NA_VALUES = {"", "NA", "na", "None", "none", "nan"}


# ============================================================
# 基础函数
# ============================================================

def choose_input_master():
    if INPUT_MASTER.exists() and INPUT_MASTER.stat().st_size > 0:
        return INPUT_MASTER
    if INPUT_MASTER_FALLBACK.exists() and INPUT_MASTER_FALLBACK.stat().st_size > 0:
        return INPUT_MASTER_FALLBACK
    raise SystemExit("ERROR: cannot find input master table .txt or .tsv")


def norm_major(raw):
    x = (raw or "").strip()
    if not x:
        return "NA"

    key = x.upper().replace(" ", "_").replace("-", "_")

    return MAJOR_NORMALIZE.get(key, x)


def main_subfamily_name(raw):
    """
    第二列是子功能全名，例如：
    Ami_2/AmiD/AmpD

    统计和展示时只取第一个 / 之前的主名：
    Ami_2
    """
    raw = (raw or "").strip()
    if not raw:
        return "NA"
    return raw.split("/")[0].strip()


def parse_pfam_list(raw):
    """
    第三列可能是：
    PF02557/PF08291/PF13539

    返回 PF accession 列表。
    """
    raw = (raw or "").strip()

    if not raw:
        return []

    pfams = re.findall(r"PF\d{5}", raw)
    return pfams


def split_combo(combo):
    """
    读取旧 master 里的 pfam_combo / ead_pfam_combo / cbd_pfam_combo。

    支持：
    PF00959
    PF00959*2
    PF00959+PF01183
    PF00959*2+PF01183

    返回展开后的列表：
    PF00959*2 -> PF00959, PF00959
    """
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
    """
    新标准：
    PF01520 和 PF01520*2 / PF01520*3 不再分开，
    统一记为 PF01520*>=1。

    对所有 accession 都这样处理。
    """
    if not items:
        return "NA"

    uniq = sorted(set(items))

    return "+".join(f"{x}*>=1" for x in uniq)


def format_subfunction_combo(items):
    """
    子功能组合：
    同一 major_class 下多个标准子功能组合，作为一个子功能组合展示。

    例如：
    GH24+GH25

    不写 *2，因为重复拷贝不改变子功能名。
    """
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
    """
    模块组合只表达 EAD/CBD 数量结构。
    这里沿用旧逻辑，但多拷贝统一写 *>=2。
    """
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


def get_old_pfams(row):
    """
    尽量从旧 master 里获取所有 Pfam。

    优先使用 pfam_combo。
    如果 pfam_combo 缺失，则合并 ead_pfam_combo + cbd_pfam_combo。
    """
    pfam_combo = row.get("pfam_combo", "")
    pfams = split_combo(pfam_combo)

    if pfams:
        return pfams

    pfams = []
    pfams.extend(split_combo(row.get("ead_pfam_combo", "")))
    pfams.extend(split_combo(row.get("cbd_pfam_combo", "")))

    return pfams


# ============================================================
# 读取新 family table
# ============================================================

def load_family_table(path: Path):
    """
    family table 格式：

    major_class<TAB>subfamily_name<TAB>pfam_list

    例如：
    AMIDASES    Ami_2/AmiD/AmpD    PF01510

    返回：
    pfam_to_major
    pfam_to_subfamily
    pfam_to_subfamily_full
    """
    if not path.exists():
        raise SystemExit(f"ERROR: family table not found: {path}")

    pfam_to_major = {}
    pfam_to_subfamily = {}
    pfam_to_subfamily_full = {}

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

            # CBD-only / multi-EAD 可以没有 Pfam
            pfams = parse_pfam_list(raw_pfams)

            for pf in pfams:
                if pf in pfam_to_major:
                    old = (pfam_to_major[pf], pfam_to_subfamily[pf])
                    new = (major, subfamily)

                    if old != new:
                        raise SystemExit(
                            f"ERROR: PFAM {pf} maps to multiple families: "
                            f"{old} vs {new}; line {line_no}"
                        )

                pfam_to_major[pf] = major
                pfam_to_subfamily[pf] = subfamily
                pfam_to_subfamily_full[pf] = subfamily_full

                parsed_rows.append({
                    "major_class": major,
                    "subfamily": subfamily,
                    "subfamily_full": subfamily_full,
                    "pfam": pf,
                })

    return pfam_to_major, pfam_to_subfamily, pfam_to_subfamily_full, parsed_rows


# ============================================================
# 重新注释一条蛋白
# ============================================================

def reannotate_row(row, pfam_to_major, pfam_to_subfamily):
    old_pfams = get_old_pfams(row)

    all_pfams = [x for x in old_pfams if x.startswith("PF")]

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

    # major_class 逻辑
    if ead_pfams:
        if len(ead_majors_order) == 1:
            major_class = ead_majors_order[0]
        else:
            major_class = "multi-EAD"
    elif cbd_pfams:
        major_class = "CBD-only"
    else:
        major_class = "Unclassified"

    # subfamily 逻辑
    if major_class == "CBD-only":
        subfamily = "CBD-only"
        subfamily_pfam_combo = "NA"

    elif major_class == "multi-EAD":
        subfamily = "multi-EAD"
        subfamily_pfam_combo = "NA"

    elif major_class == "Unclassified":
        subfamily = "Unclassified"
        subfamily_pfam_combo = "NA"

    else:
        # 同一 major_class 下多个 EAD 子功能组合，作为一个标准子功能组合
        subfamily = format_subfunction_combo(ead_subfamilies_order)

        # 给每个标准子功能列出涉及到的 Pfam presence
        subfam_to_pfams = defaultdict(list)

        for pf in ead_pfams:
            sf = pfam_to_subfamily[pf]
            subfam_to_pfams[sf].append(pf)

        detail_parts = []

        # 按出现顺序输出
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


# ============================================================
# 主程序
# ============================================================

def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    input_master = choose_input_master()

    print(f"[1/4] Input master: {input_master}")
    print(f"[2/4] Loading standard family table: {FAMILY_TABLE}")

    (
        pfam_to_major,
        pfam_to_subfamily,
        pfam_to_subfamily_full,
        parsed_family_rows,
    ) = load_family_table(FAMILY_TABLE)

    with OUT_PFAM_MAP.open("w", newline="") as f:
        fieldnames = ["major_class", "subfamily", "subfamily_full", "pfam"]
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for r in parsed_family_rows:
            writer.writerow(r)

    print(f"  standard EAD Pfams: {len(pfam_to_major)}")

    print("[3/4] Reannotating master table...")

    total_rows = 0
    major_counter = Counter()
    subfamily_counter = Counter()
    unmapped_counter = Counter()

    with input_master.open(errors="replace") as f_in, \
         OUT_MASTER.open("w", newline="") as f_out, \
         OUT_UNMAPPED_PFAM.open("w", newline="") as f_unmap:

        reader = csv.DictReader(f_in, delimiter="\t")

        if reader.fieldnames is None:
            raise SystemExit("ERROR: empty input master table")

        base_fields = [
            "protein_id",
            "source",
            "source_type",
            "GCF",
            "votu_or_cluster_id",
            "protein_original_id",
            "seq_length",
        ]

        for col in base_fields:
            if col not in reader.fieldnames:
                raise SystemExit(f"ERROR: input master missing required column: {col}")

        # 如果原表后面已经有 cluster 列，也保留
        cluster_or_extra_fields = [
            col for col in reader.fieldnames
            if col not in {
                "major_class",
                "subfamily",
                "pfam_combo",
                "ead_pfam_combo",
                "cbd_pfam_combo",
                "module_type",
                "domain_role_seq",
                "domain_architecture",
                "screen_basis",
                "subfamily_pfam_combo",
            }
            and col not in base_fields
        ]

        out_fields = base_fields + [
            "major_class",
            "subfamily",
            "subfamily_pfam_combo",
            "pfam_combo",
            "ead_pfam_combo",
            "cbd_pfam_combo",
            "module_type",
            "unmapped_pfam_combo",
        ] + cluster_or_extra_fields

        writer = csv.DictWriter(f_out, fieldnames=out_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        f_unmap.write("protein_id\tunmapped_pfam_combo\n")

        for row in reader:
            total_rows += 1

            ann = reannotate_row(row, pfam_to_major, pfam_to_subfamily)

            out = {}

            for col in base_fields:
                out[col] = row.get(col, "")

            for col in [
                "major_class",
                "subfamily",
                "subfamily_pfam_combo",
                "pfam_combo",
                "ead_pfam_combo",
                "cbd_pfam_combo",
                "module_type",
                "unmapped_pfam_combo",
            ]:
                out[col] = ann[col]

            for col in cluster_or_extra_fields:
                out[col] = row.get(col, "")

            writer.writerow(out)

            major_counter[ann["major_class"]] += 1
            subfamily_counter[(ann["major_class"], ann["subfamily"])] += 1

            if ann["unmapped_pfam_combo"] != "NA":
                unmapped_counter[ann["unmapped_pfam_combo"]] += 1
                f_unmap.write(f"{row.get('protein_id', '')}\t{ann['unmapped_pfam_combo']}\n")

    print("[4/4] Writing summary...")

    with OUT_SUMMARY.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")

        writer.writerow(["metric", "value"])
        writer.writerow(["input_master", str(input_master)])
        writer.writerow(["family_table", str(FAMILY_TABLE)])
        writer.writerow(["output_master", str(OUT_MASTER)])
        writer.writerow(["total_records", total_rows])
        writer.writerow(["standard_EAD_pfams", len(pfam_to_major)])
        writer.writerow(["records_with_unmapped_pfams", sum(unmapped_counter.values())])
        writer.writerow([])

        writer.writerow(["major_class", "count"])
        for k, v in major_counter.most_common():
            writer.writerow([k, v])

        writer.writerow([])
        writer.writerow(["major_class", "subfamily", "count"])
        for (major, sf), n in sorted(
            subfamily_counter.items(),
            key=lambda x: (MAJOR_ORDER.index(x[0][0]) if x[0][0] in MAJOR_ORDER else 999, -x[1], x[0][1])
        ):
            writer.writerow([major, sf, n])

        writer.writerow([])
        writer.writerow(["unmapped_pfam_combo", "record_count"])
        for k, v in unmapped_counter.most_common():
            writer.writerow([k, v])

    print("Done.")
    print(f"New master: {OUT_MASTER}")
    print(f"Summary: {OUT_SUMMARY}")
    print(f"Parsed Pfam map: {OUT_PFAM_MAP}")
    print(f"Unmapped Pfam table: {OUT_UNMAPPED_PFAM}")


if __name__ == "__main__":
    main()
