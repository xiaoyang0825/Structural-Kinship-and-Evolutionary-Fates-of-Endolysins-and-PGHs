#!/usr/bin/env bash
# 附图10 v3：按2026-11-25真实数据审计确认的64,023条有效BDP重绘。
# 运行：bash SUP10_03_replot_BDP_denominator_mainfig4_v3.sh
# 新脚本、图、统计表和日志默认全部位于：
# /dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/11_22/sup10
# 每次运行生成独立目录；不覆盖历史44号脚本、原始数据或旧图。
# 无需SLURM；不联网下载字体；依赖 numpy、pandas、matplotlib。
set -Eeuo pipefail

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  cat <<'HELP'
用法：bash SUP10_03_replot_BDP_denominator_mainfig4_v3.sh [参数]

默认在 .../PGH_endolysin_evoultion/11_22/sup10 内生成独立版本目录。
直接运行即可；默认读取Fig4正式master、39号精确边界、40号相对位置表。

可选参数：
  --outdir /绝对路径/输出根目录
  --project-root /绝对路径/PGH_endolysin_evoultion
  --master /绝对路径/master.tsv
  --boundaries /绝对路径/39_boundaries.tsv
  --positions /绝对路径/40_positions.tsv
  --legacy-script /绝对路径/44_plot_....py
  --audit-dir /绝对路径/既有审计目录 可选；默认定位本次已确认的审计目录
  --font-file /绝对路径/arial.ttf     优先使用指定Arial字体
  --font-dir /绝对路径/字体目录       可重复
  --width-mm 190 --height-mm 263      总图物理尺寸
  --font-scale 1.0                   全部文字的尺寸系数
  --dpi 600                          总图PNG分辨率
  --no-png                           不输出总图PNG
  --qc-only                          只核对数据、分母、权重和统计表

默认绘图：AMI、EP、MURA、LT、GLUCO；两列三行，右下方为统一图例。
坐标文字8.2 pt、分面标注8.4 pt、类别标题10.5 pt；黑色图框0.55 pt，
柱形黑色描边0.30 pt。使用大写N；本图为描述分析，不新增P值。
总图和单功能图均保留SVG可编辑文字，并输出PDF。

统计口径：50个位置bin；每个BDP内每种功能类别的蛋白分别赋1/k权重；
分母为64,023条有效BDP按完整度分组的BDP数，与主图4的N口径一致。
完整度区间为[0,20)、[20,40)、[40,60)、[60,80)、[80,100]。
64,321条精确匹配BDP中，沿用master长度0<长度<=100 kb及有效完整度筛选，
参考有效BDP数为64,023，五组为48,970、3,413、5,010、4,424、2,206。
参考数量不符时停止导出，保存已有QC信息。
v1分母误沿用全部master的分组数量；本版同时修正N、柱高和类别比例，
另输出SUP10_v1_vs_v3_denominator_comparison.tsv，逐组记录新旧比例和换算系数。
若已确认的审计结果仍在sup10下，将自动核对输入SHA256及有效BDP的ID集合。
同时输出主图4的N标注更正表；不会改写主图4的既有SVG。

字体：自动寻找已有Arial，亦搜索11_22下其他附图的字体目录。
无Arial时用Liberation Sans等兼容字体完成PNG/PDF；SVG仍将Arial列为首选。
实际渲染字体与字体文件写入QC，绝不把替代字体伪称为已嵌入Arial。
HELP
  exit 0
fi

SUP10_OUTPUT_ROOT="${SUP10_OUTDIR:-/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/11_22/sup10}"
sup10_prev=""
for sup10_arg in "$@"; do
  if [[ "$sup10_prev" == "--outdir" ]]; then SUP10_OUTPUT_ROOT="$sup10_arg"; fi
  case "$sup10_arg" in --outdir=*) SUP10_OUTPUT_ROOT="${sup10_arg#--outdir=}";; esac
  sup10_prev="$sup10_arg"
done
mkdir -p "$SUP10_OUTPUT_ROOT"
SUP10_OUTPUT_ROOT="$(cd "$SUP10_OUTPUT_ROOT" && pwd -P)"
SUP10_RUN_DIR="$SUP10_OUTPUT_ROOT/SUP10_03_BDP_denominator_mainfig4_v3_$(date +%Y%m%d_%H%M%S)_$$"
mkdir -p "$SUP10_RUN_DIR"
exec > >(tee "$SUP10_RUN_DIR/run.log") 2>&1
trap 'sup10_rc=$?; if [[ "$sup10_rc" -ne 0 ]]; then echo "ERROR: 未完成，请检查 $SUP10_RUN_DIR/run.log 和已有QC表。"; fi' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export MPLCONFIGDIR="$SUP10_RUN_DIR/matplotlib_cache"
mkdir -p "$MPLCONFIGDIR"

SUP10_PYTHON_EXECUTABLE=""
for sup10_candidate in "${SUP10_PYTHON:-}" python3 python; do
  [[ -n "$sup10_candidate" ]] || continue
  if command -v "$sup10_candidate" >/dev/null 2>&1 && \
     "$sup10_candidate" -c 'import numpy, pandas, matplotlib' >/dev/null 2>&1; then
    SUP10_PYTHON_EXECUTABLE="$(command -v "$sup10_candidate")"
    break
  fi
done
if [[ -z "$SUP10_PYTHON_EXECUTABLE" ]]; then
  echo 'ERROR: 当前Python缺少numpy、pandas或matplotlib。请激活已有绘图环境。'
  echo '也可先设置 SUP10_PYTHON=/绝对路径/python，再运行本脚本。'
  exit 1
fi
if [[ -f "${BASH_SOURCE[0]}" ]]; then
  cp -- "${BASH_SOURCE[0]}" "$SUP10_RUN_DIR/SUP10_03_replot_BDP_denominator_mainfig4_v3.sh"
fi
SUP10_PYTHON_SOURCE="$SUP10_RUN_DIR/SUP10_03_replot_BDP_denominator_mainfig4_v3.py"
cat > "$SUP10_PYTHON_SOURCE" <<'PY_SUP10'
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Replot Supplementary Fig. 10 using the 64,023 BDPs confirmed by real-data audit.

Canonical positions, eligibility filters, class mapping, and 1/k weights are
unchanged. N and the percentage denominator are now ALL ELIGIBLE BDPs in each
completeness group (64,023 in total), including BDPs lacking the focal class.
v1 used ALL master prophages (114,622). Both percentages and every bin height
are recomputed; the correction is never limited to replacing title text.
Original script 44 is audited only. The correction report compares v1 with v3
using the same weighted numerator. Class-specific profiles are not additive:
one BDP can contribute independently to more than one functional class.
"""
import argparse
import datetime as dt
import hashlib
import json
import logging
import math
import os
import re
import shutil
import sys
import traceback
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter

VERSION = 'SUP10_03_BDP_denominator_mainfig4_v3'
PREFIX = 'SUP10_03_replot_BDP_denominator_mainfig4_v3'
PROJECT = Path('/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion')
GROUPS = ['80–100', '60–80', '40–60', '20–40', '0–20']
ASCENDING = list(reversed(GROUPS))
EXPECTED_MASTER = dict(zip(GROUPS, [74618, 8228, 12551, 12653, 6572]))
EXPECTED_BDP = dict(zip(GROUPS, [48970, 3413, 5010, 4424, 2206]))
CONFIRMED_AUDIT_RUN = 'SUP10_02_BDP_audit_20261125_141339_3947334'
MAIN4_EXISTING_N_TEXT = dict(zip(GROUPS, ['48,790', '34,13', '5,010', '4,424', '2,206']))
CLASSES = [
    dict(abbr='AMI', name='Amidase', legend='Amidase', color='#f5af4d', ymax=1.0),
    dict(abbr='EP', name='Peptidase', legend='Endopeptidase', color='#5495cf', ymax=1.0),
    dict(abbr='MURA', name='Muramidase', legend='Muramidase', color='#ec817e', ymax=3.0),
    dict(abbr='LT', name='Transglycosylase', legend='Lytic transglycosylase', color='#7c873e', ymax=5.0),
    dict(abbr='GLUCO', name='Glucosaminidase', legend='Glucosaminidase', color='#fef4d5', ymax=1.0),
]
CLASS_MAP = {
    'amidases': 'AMI', 'amidase': 'AMI',
    'peptidases': 'EP', 'peptidase': 'EP',
    'muramidases': 'MURA', 'muramidase': 'MURA',
    'muramidases_lytic_transglycosylases': 'LT',
    'muramidases/lytic_transglycosylases': 'LT',
    'muramidases/lytic transglycosylases': 'LT',
    'muramidase/lt': 'LT', 'lytic_transglycosylases': 'LT',
    'transglycosylases': 'LT',
    'glucosaminidases': 'GLUCO', 'glucosaminidase': 'GLUCO',
}
EDGES = np.linspace(0.0, 1.0, 51)
CENTERS = (EDGES[:-1] + EDGES[1:]) / 2.0
INK = '#202020'
STYLE = dict(
    width_mm=190.0, height_mm=263.0,
    base_font_pt=8.5, tick_font_pt=8.2, header_font_pt=8.4,
    axis_label_pt=9.3, category_title_pt=10.5, panel_letter_pt=13.0,
    legend_font_pt=8.7, legend_heading_pt=9.5,
    frame_linewidth_pt=0.55, tick_linewidth_pt=0.45,
    bar_linewidth_pt=0.30, bar_width=0.02 * 0.84,
    edge_color=INK, background='#ffffff',
    N_symbol='N', significance_tests='None; descriptive histogram',
    smoothing='None', position_bins=50,
)


def require(condition, message):
    if not bool(condition):
        raise ValueError(message)


def save_tsv(frame, path):
    frame.to_csv(path, sep='\t', index=False, na_rep='NA', float_format='%.12g')


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def json_write(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def numeric(series):
    return pd.to_numeric(series, errors='coerce')


def read_table(path, columns):
    require(path.is_file(), '找不到正式输入文件：' + str(path))
    header = pd.read_csv(path, sep='\t', nrows=0).columns.tolist()
    missing = sorted(set(columns) - set(header))
    require(not missing, '{} 缺少字段：{}'.format(path, missing))
    return pd.read_csv(path, sep='\t', usecols=columns, dtype=str, keep_default_na=False)


def check_ids(frame, column, label, unique=True):
    values = frame[column]
    require(values.ne('').all(), label + '有空ID。')
    require(values.eq(values.str.strip()).all(), label + '的ID含首尾空格；未自动修改。')
    if unique:
        require(values.is_unique, label + '存在重复ID；未自动去重。')


def completeness_groups(values):
    return pd.cut(values, bins=[0, 20, 40, 60, 80, np.nextafter(100., np.inf)],
                  labels=ASCENDING, right=False, include_lowest=True)


def audit_previous(args, f4, out):
    source = Path(args.legacy_script).expanduser() if args.legacy_script else (
        f4 / 'scripts/44_plot_BDP_five_lysin_classes_completeness_only.py')
    historical_svg = f4 / '09_fig4_plots/44_FigS_BDP_five_lysin_classes_completeness_only.svg'
    snapshot = out / 'source_snapshot'
    snapshot.mkdir()
    records, excerpts = [], []
    candidates = {source}
    script_dir = f4 / 'scripts'
    if script_dir.is_dir():
        candidates.update(script_dir.glob('44*five*lysin*.py'))
        candidates.update(script_dir.glob('43*five*lysin*.py'))
        candidates.update(script_dir.glob('35_plot_Fig4_main_and_five_function_supplement.py'))
    pattern = re.compile(r'114622|114,622|64321|64023|74618|FUNCTION|CLASS_MAP|CheckV|Prophage_length|relative_position|weight|histogram|denominator|n_BDP|n_prophage|completeness|pd\.cut', re.I)
    for path in sorted(candidates, key=str):
        if not path.is_file():
            continue
        stat = path.stat()
        records.append(dict(Path=str(path.resolve()), Bytes=int(stat.st_size),
                            Modified=dt.datetime.fromtimestamp(stat.st_mtime).astimezone().isoformat(),
                            SHA256=sha256(path), Executed=False,
                            Preferred_44=(path == source)))
        if path == source:
            shutil.copy2(path, snapshot / ('44_readonly_snapshot_' + path.name))
        if stat.st_size < 5_000_000:
            excerpts.append('\nSOURCE: ' + str(path))
            lines = path.read_text(encoding='utf-8', errors='replace').splitlines()
            excerpts.extend('{}: {}'.format(i, line) for i, line in enumerate(lines, 1) if pattern.search(line))
    save_tsv(pd.DataFrame(records, columns=['Path', 'Bytes', 'Modified', 'SHA256', 'Executed', 'Preferred_44']),
             out / 'SUP10_historical_source_audit.tsv')
    (out / 'SUP10_historical_source_excerpts.txt').write_text(
        'Historical code is audited only; never executed or overwritten.\n'
        'v3 corrects the v1 denominator to eligible BDPs; positions and per-class weights are preserved.\n' +
        '\n'.join(excerpts), encoding='utf-8')
    svg_info = dict(Path=str(historical_svg), Available=historical_svg.is_file())
    if historical_svg.is_file():
        svg_info['SHA256'] = sha256(historical_svg)
        shutil.copy2(historical_svg, snapshot / '44_reference_original.svg')
    notice = '已保存44号源码只读快照及关键统计行。' if source.is_file() else (
        '未找到指定的最终44号源码：从正式输入独立计算，按主图4有效BDP数量定义分母；未声称已核实原源码。')
    logging.info(notice)
    return dict(Preferred_44_path=str(source), Preferred_44_available=source.is_file(),
                Historical_scripts=records, Historical_svg=svg_info,
                Method_provenance='v3 correction: Main Fig. 4 eligible-BDP denominator; canonical positions and 1/k weights preserved',
                Original_44_executed=False, Original_44_numerical_identity_asserted=False)


def load_and_check(args, f4, out, qc):
    paths = dict(
        Master=Path(args.master).expanduser() if args.master else f4 / '07_final_analysis_dataset/07_Fig4_Caudoviricetes_prophage_master.tsv',
        Boundaries=Path(args.boundaries).expanduser() if args.boundaries else f4 / '08_fig4_tables/39_Caudoviricetes_BDP_precise_boundaries.tsv',
        Positions=Path(args.positions).expanduser() if args.positions else f4 / '08_fig4_tables/40_Caudoviricetes_BDP_lysin_relative_positions.tsv',
    )
    for key, path in paths.items():
        require(path.is_file(), '找不到{}：{}'.format(key, path))
        logging.info('%s: %s', key, path)
    qc['inputs'] = {key: dict(path=str(path.resolve()), bytes=path.stat().st_size, sha256=sha256(path))
                    for key, path in paths.items()}
    master = read_table(paths['Master'], ['Prophage_ID', 'Prophage_length_kb', 'CheckV_completeness_pct'])
    check_ids(master, 'Prophage_ID', 'master')
    require(len(master) == 114622, 'Master为{}行；参考应为114,622，已停止导出。'.format(len(master)))
    master['CheckV_completeness_pct'] = numeric(master['CheckV_completeness_pct'])
    master['Prophage_length_kb'] = numeric(master['Prophage_length_kb'])
    valid_completeness = np.isfinite(master['CheckV_completeness_pct']) & master['CheckV_completeness_pct'].between(0, 100)
    save_tsv(master.loc[~valid_completeness], out / 'SUP10_invalid_master_completeness.tsv')
    require(valid_completeness.all(), 'Master存在缺失或超出0–100的完整度；已保存问题行，未截断。')
    master['Completeness_group'] = completeness_groups(master['CheckV_completeness_pct'])
    all_counts = master['Completeness_group'].value_counts().reindex(GROUPS, fill_value=0).astype(int)
    master_count_table = pd.DataFrame([dict(Completeness_pct=g, N_all_prophages=int(all_counts[g]),
                                           Expected_N=EXPECTED_MASTER[g],
                                           QC='PASS' if all_counts[g] == EXPECTED_MASTER[g] else 'FAIL') for g in GROUPS])
    save_tsv(master_count_table, out / 'SUP10_master_cohort_QC.tsv')
    require(all_counts.to_dict() == EXPECTED_MASTER, 'Master完整度分组数量与交接不符，详见分母QC表。')

    boundary = read_table(paths['Boundaries'], ['Prophage_ID'])
    check_ids(boundary, 'Prophage_ID', '精确BDP边界表')
    require(len(boundary) == 64321, '精确BDP边界表为{}行；参考应为64,321。'.format(len(boundary)))
    bdp_all = boundary.merge(master, on='Prophage_ID', how='left', validate='one_to_one', indicator=True)
    unmatched = bdp_all.loc[bdp_all['_merge'].ne('both')]
    save_tsv(unmatched, out / 'SUP10_boundary_unmatched_IDs.tsv')
    require(unmatched.empty, '存在边界ID无法精确匹配master；未使用模糊匹配。')
    bdp_all = bdp_all.drop(columns='_merge')
    length_ok = np.isfinite(bdp_all['Prophage_length_kb']) & bdp_all['Prophage_length_kb'].gt(0) & bdp_all['Prophage_length_kb'].le(100)
    # Filter on the canonical MASTER length, never substitute the attL/attR length.
    bdp_all['Position_analysis_eligible'] = length_ok
    save_tsv(bdp_all, out / 'SUP10_BDP_eligibility.tsv.gz')
    bdp = bdp_all.loc[length_ok].copy()
    bdp_counts = bdp['Completeness_group'].value_counts().reindex(GROUPS, fill_value=0).astype(int)
    count_rows = [dict(Completeness_pct=g, N_all_prophages=int(all_counts[g]),
                       N_eligible_BDPs=int(bdp_counts[g]), Expected_eligible_BDPs=EXPECTED_BDP[g],
                       Eligible_BDPs_over_all_pct=100. * int(bdp_counts[g]) / int(all_counts[g]),
                       QC='PASS' if bdp_counts[g] == EXPECTED_BDP[g] else 'FAIL') for g in GROUPS]
    save_tsv(pd.DataFrame(count_rows), out / 'SUP10_cohort_counts.tsv')
    require(len(bdp) == 64023 and bdp_counts.to_dict() == EXPECTED_BDP,
            '有效BDP数与64,023条及其五个分组参考不符，详见cohort_counts.tsv。')
    qc['eligible_BDP_ID_set_sha256'] = hashlib.sha256(
        '\n'.join(sorted(bdp['Prophage_ID'].tolist())).encode('utf-8')).hexdigest()
    logging.info('样本QC通过：master=114,622；精确BDP=64,321；有效BDP=64,023。')

    pos = read_table(paths['Positions'], ['protein_id', 'prophage_id', 'major_class', 'relative_position'])
    check_ids(pos, 'prophage_id', '相对位置表', unique=False)
    check_ids(pos, 'protein_id', '相对位置表蛋白', unique=False)
    n_position_input = len(pos)
    eligible_ids = set(bdp['Prophage_ID'])
    outside = ~pos['prophage_id'].isin(eligible_ids)
    qc['positions_excluded_outside_eligible_BDPs'] = int(outside.sum())
    pos = pos.loc[~outside].copy()
    require(not pos.empty, '相对位置表与有效BDP没有精确交集；请核对正式输入，未改写ID。')
    pos['relative_position'] = numeric(pos['relative_position'])
    valid_position = np.isfinite(pos['relative_position']) & pos['relative_position'].gt(0) & pos['relative_position'].le(1)
    save_tsv(pos.loc[~valid_position], out / 'SUP10_invalid_relative_positions.tsv')
    require(valid_position.all(), '有效BDP内出现无效相对位置；未自动填0、截断或移动。')
    pos['Class_key'] = pos['major_class'].str.strip().str.lower()
    pos['Class_abbreviation'] = pos['Class_key'].map(CLASS_MAP)
    mapping = (pos.groupby(['major_class', 'Class_key', 'Class_abbreviation'], dropna=False)
               .size().rename('N_proteins').reset_index())
    save_tsv(mapping, out / 'SUP10_function_mapping_QC.tsv')
    excluded = pos.loc[pos['Class_abbreviation'].isna()].copy()
    save_tsv(excluded, out / 'SUP10_excluded_nonfocal_annotations.tsv.gz')
    pos = pos.loc[pos['Class_abbreviation'].notna()].copy()
    duplicates = pos.duplicated(['prophage_id', 'protein_id'], keep=False)
    save_tsv(pos.loc[duplicates], out / 'SUP10_duplicate_focal_protein_rows.tsv')
    require(not duplicates.any(), '目标功能蛋白存在重复位置记录；未静默去重或改变权重，详见QC。')
    for cls in CLASSES:
        require(pos['Class_abbreviation'].eq(cls['abbr']).any(),
                cls['abbr'] + '没有有效位置记录；请先核对major_class映射。')

    pos['k_within_BDP_class'] = pos.groupby(['prophage_id', 'Class_abbreviation'])['protein_id'].transform('size')
    pos['BDP_class_weight'] = 1.0 / pos['k_within_BDP_class'].astype(float)
    weight_sums = pos.groupby(['prophage_id', 'Class_abbreviation'])['BDP_class_weight'].sum()
    require(np.allclose(weight_sums.to_numpy(), 1., rtol=0., atol=1e-12),
            '每个BDP×功能类别的权重和不等于1。')
    pos = pos.merge(bdp[['Prophage_ID', 'Completeness_group']], left_on='prophage_id',
                    right_on='Prophage_ID', how='left', validate='many_to_one')
    require(pos['Completeness_group'].notna().all(), '蛋白记录缺少完整度分组。')
    # numpy histogram puts x=1 into the final bin; no endpoint observations are dropped.
    pos['Position_bin_1_to_50'] = np.minimum(
        np.searchsorted(EDGES, pos['relative_position'].to_numpy(), side='right') - 1, 49) + 1
    save_tsv(pos[['protein_id', 'prophage_id', 'major_class', 'Class_abbreviation',
                  'Completeness_group', 'relative_position', 'k_within_BDP_class',
                  'BDP_class_weight', 'Position_bin_1_to_50']], out / 'SUP10_plot_records.tsv.gz')
    qc.update(master_rows=len(master), boundary_BDPs=len(boundary), eligible_BDPs=len(bdp),
              position_input_rows=n_position_input, nonfocal_rows_excluded=len(excluded),
              focal_position_rows=len(pos), positioned_focal_BDPs=int(pos['prophage_id'].nunique()),
              multi_copy_BDP_class_pairs=int((pos.groupby(['prophage_id', 'Class_abbreviation']).size() > 1).sum()),
              weighting_QC='PASS: each eligible BDP contributes total weight 1 per focal class',
              no_ID_rewriting=True, original_positions_unchanged=True)
    return pos, all_counts, bdp_counts


def verify_confirmed_audit(args, out, qc, bdp_counts):
    """When available, verify the exact audited files AND cohort IDs, not only N."""
    path = Path(args.audit_dir).expanduser().resolve() if args.audit_dir else out.parent / CONFIRMED_AUDIT_RUN
    info = dict(path=str(path), available=path.is_dir(), reference='Real-data terminal audit supplied by user on 2026-11-25')
    if args.audit_dir:
        require(path.is_dir(), '指定审计目录不存在：' + str(path))
    if path.is_dir():
        counts_file = path / 'SUP10_count_and_denominator_audit.tsv'
        require(counts_file.is_file(), '原审计目录缺少逐组数量表。')
        previous = pd.read_csv(counts_file, sep='\t', dtype={'Completeness_pct': str})
        expected = previous.set_index('Completeness_pct')['Actual_eligible_BDP_master_length'].to_dict()
        actual = {g: int(bdp_counts[g]) for g in GROUPS}
        require(expected == actual, '当前BDP分组与已确认的真实数据审计不一致，已停止导出。')
        info['group_counts_match'] = True
        metadata_file = path / 'SUP10_audit_metadata.json'
        if metadata_file.is_file():
            metadata = json.loads(metadata_file.read_text(encoding='utf-8'))
            for current_key, audit_key in [('Master', 'Master'), ('Boundaries', 'Boundary'), ('Positions', 'Position')]:
                old_sha = metadata.get('input_files', {}).get(audit_key, {}).get('sha256')
                if old_sha:
                    require(old_sha == qc['inputs'][current_key]['sha256'],
                            current_key + '内容自审计后发生变化，已停止导出，请先核对数据版本。')
            info['input_file_hashes_checked'] = True
        ids_file = path / 'SUP10_BDP_ID_and_filter_audit.tsv.gz'
        if ids_file.is_file():
            old_ids = pd.read_csv(ids_file, sep='\t', dtype=str, keep_default_na=False,
                                  usecols=['Prophage_ID', 'Eligible_master_length_0_to_100kb'])
            flags = old_ids['Eligible_master_length_0_to_100kb'].str.strip().str.lower()
            require(flags.isin(['true', 'false']).all(), '原审计ID表的筛选标志无法解析。')
            selected = old_ids.loc[flags.eq('true'), 'Prophage_ID']
            require(selected.is_unique, '原审计ID表含重复的有效BDP。')
            old_digest = hashlib.sha256('\n'.join(sorted(selected.tolist())).encode('utf-8')).hexdigest()
            require(old_digest == qc['eligible_BDP_ID_set_sha256'],
                    '数量相同但BDP ID集合与原审计不一致；未继续重绘。')
            info['exact_eligible_BDP_ID_set_match'] = True
        logging.info('已与真实数据审计目录核对：分组数量、可用的文件校验值和有效BDP ID集合。')
    else:
        logging.info('原审计目录在当前输出根目录下不可用；已独立读取正式表并复现审计确认的五组数量。')
    qc['confirmed_real_data_audit'] = info
    json_write(out / 'SUP10_confirmed_audit_validation.json', info)


def main4_label_notes(out, bdp_counts):
    rows = []
    for group in GROUPS:
        n = int(bdp_counts[group])
        old = MAIN4_EXISTING_N_TEXT[group]
        format_ok = bool(re.fullmatch(r'(?:[1-9]\d{0,2}(?:,\d{3})+|0|[1-9]\d*)', old))
        rows.append(dict(Completeness_pct=group, MainFig4_existing_N_text=old,
                         Verified_eligible_BDP_N=n, Verified_minus_image_digits=n - int(old.replace(',', '')),
                         Existing_thousands_separator_valid=format_ok,
                         Suggested_N_label='{}% (N = {:,} BDPs)'.format(group, n)))
    save_tsv(pd.DataFrame(rows), out / 'SUP10_MainFig4_N_label_corrections.tsv')
    (out / 'SUP10_MainFig4_N_label_notes_zh.txt').write_text(
        '真实数据审计确认的有效BDP总数为64,023；各组为48,970、3,413、5,010、4,424和2,206。\n'
        '按这套已确认的分析队列，主图4图片首组48,790应更正为48,970；第二组34,13应规范为3,413。\n'
        '本脚本不修改主图4原始SVG，不声称已经独立核实主图4的总体内溶素加权方法。\n'
        '附图10所有N、柱高和功能类别百分比均用实际读取的有效BDP分组数重新计算。\n'
        '附图10纵轴是百分比，单位使用(%)；原Count不对应本图的数值计算方式。\n', encoding='utf-8')


def make_profiles(pos, master_counts, bdp_counts, out):
    profiles, summary, histogram_rows, limits = {}, [], [], {}
    comparison_rows = []
    for cls in CLASSES:
        abbr = cls['abbr']
        maximum = 0.0
        for group in GROUPS:
            block = pos.loc[pos['Class_abbreviation'].eq(abbr) & pos['Completeness_group'].eq(group)]
            positions = block['relative_position'].to_numpy(dtype=float)
            weights = block['BDP_class_weight'].to_numpy(dtype=float)
            weighted, edges = np.histogram(positions, bins=EDGES, weights=weights)
            raw_counts, _ = np.histogram(positions, bins=EDGES)
            previous_total = int(master_counts[group])
            total = int(bdp_counts[group])
            n_positive = int(block['prophage_id'].nunique())
            require(total == EXPECTED_BDP[group], '当前分母与真实数据审计确认的有效BDP数量不一致。')
            require(n_positive <= total, '类别阳性BDP数超过有效BDP分母。')
            heights = weighted / total * 100.
            pct = n_positive / total * 100.
            previous_heights = weighted / previous_total * 100.
            previous_pct = n_positive / previous_total * 100.
            correction_factor = previous_total / total
            require(np.allclose(previous_heights * correction_factor, heights, rtol=1e-12, atol=1e-12),
                    '分母修正系数与逐bin柱高变化不一致。')
            require(int(raw_counts.sum()) == len(block), '位置分箱遗漏了蛋白记录。')
            require(np.isclose(weighted.sum(), n_positive, rtol=0., atol=1e-8), '分箱权重总和与阳性BDP数不一致。')
            require(np.isclose(heights.sum(), pct, rtol=0., atol=1e-9), '柱高之和与类别阳性BDP比例不一致。')
            maximum = max(maximum, float(heights.max()))
            profiles[(abbr, group)] = dict(heights=heights, percent=pct, N=total,
                                           N_positive_BDPs=n_positive, N_proteins=len(block))
            summary.append(dict(Class_abbreviation=abbr, Functional_class=cls['name'],
                                Completeness_pct=group, N_all_prophages=previous_total,
                                N_eligible_BDPs=total, N_denominator_BDPs=total,
                                Denominator_type='All eligible BDPs in completeness group',
                                N_class_positive_BDPs=n_positive, N_class_proteins=len(block),
                                Weighted_BDP_total=float(weighted.sum()),
                                Class_positive_BDPs_over_eligible_BDPs_pct=pct,
                                Previous_v1_class_positive_BDPs_over_all_prophages_pct=previous_pct,
                                v1_to_v3_rescale_factor=correction_factor,
                                Sum_of_50_bar_heights_pct=float(heights.sum()),
                                Maximum_bin_height_pct=float(heights.max()), QC='PASS'))
            comparison_rows.append(dict(
                Class_abbreviation=abbr, Completeness_pct=group,
                Same_numerator_class_positive_BDPs=n_positive,
                v1_N_all_master_prophages=previous_total,
                v3_N_eligible_BDPs=total,
                v1_class_percentage=previous_pct, v3_class_percentage=pct,
                v1_to_v3_rescale_factor=correction_factor,
                Every_bin_rescaled_by_same_factor='PASS',
                Positions_and_class_weights_unchanged='PASS'))
            for j, (count, weight, height) in enumerate(zip(raw_counts, weighted, heights)):
                histogram_rows.append(dict(Class_abbreviation=abbr, Functional_class=cls['name'],
                                           Completeness_pct=group, Position_bin=j + 1,
                                           Left_edge=float(edges[j]), Right_edge=float(edges[j + 1]),
                                           Bin_center=float(CENTERS[j]), N_proteins=int(count),
                                           BDP_weighted_count=float(weight), N_denominator_BDPs=total,
                                           Previous_v1_N_all_prophages=previous_total,
                                           Previous_v1_relative_genes_pct=float(previous_heights[j]),
                                           v1_to_v3_rescale_factor=correction_factor,
                                           Relative_endolysin_genes_pct=float(height)))
        # Keep the historical per-class limits unless they would conceal real data.
        limit = cls['ymax']
        if maximum > limit:
            wanted = maximum * 1.06
            scale = 10. ** math.floor(math.log10(wanted))
            limit = next(value * scale for value in [1, 2, 2.5, 5, 10] if value * scale >= wanted)
            logging.warning('%s当前峰值超过历史纵轴上限，纵轴自动扩展到%g；未改变任何柱高。', abbr, limit)
        limits[abbr] = float(limit)
    summary = pd.DataFrame(summary)
    summary['Plot_ymax_pct'] = summary['Class_abbreviation'].map(limits)
    save_tsv(summary, out / 'SUP10_class_group_summary.tsv')
    save_tsv(pd.DataFrame(histogram_rows), out / 'SUP10_histogram_50bins.tsv')
    save_tsv(pd.DataFrame(comparison_rows), out / 'SUP10_v1_vs_v3_denominator_comparison.tsv')
    logging.info('25个分面、1,250个位置bin均通过分母、计数和1/k权重QC。')
    logging.info('\n%s', summary[['Class_abbreviation', 'Completeness_pct', 'N_denominator_BDPs',
                                  'N_class_positive_BDPs', 'Class_positive_BDPs_over_eligible_BDPs_pct']].to_string(index=False))
    return profiles, summary, limits


def font_files_bounded(root, max_depth=6, max_entries=22000):
    """Search existing font files only; avoid cache trees and an unbounded project scan."""
    root = Path(root)
    if not root.is_dir():
        return []
    result, entries = [], 0
    for current, dirs, files in os.walk(str(root)):
        depth = len(Path(current).relative_to(root).parts)
        dirs[:] = [d for d in dirs if not d.startswith('.') and d not in
                   {'matplotlib_cache', '__pycache__', 'node_modules', 'source_snapshot'} and depth < max_depth]
        entries += len(dirs) + len(files)
        for name in sorted(files):
            if name.lower().endswith(('.ttf', '.otf', '.ttc')) and 'arial' in name.lower():
                result.append(Path(current) / name)
        if entries > max_entries:
            break
    return result


def choose_font(args, out):
    candidates = []
    if args.font_file:
        explicit = Path(args.font_file).expanduser()
        require(explicit.is_file(), '指定字体不存在：' + str(explicit))
        candidates.append(explicit)
        candidates.extend(font_files_bounded(explicit.parent, max_depth=1))
    roots = [Path(p).expanduser() for p in args.font_dir]
    roots += [out.parent, Path(args.project_root).expanduser() / '11_22',
              Path.home() / '.fonts', Path.home() / '.local/share/fonts']
    for root in roots:
        candidates.extend(font_files_bounded(root))
    registered = []
    for path in dict.fromkeys(candidates):
        try:
            font_manager.fontManager.addfont(str(path))
            name = font_manager.FontProperties(fname=str(path)).get_name()
            registered.append(dict(path=str(path), family=name))
        except Exception as error:
            logging.warning('字体注册失败：%s (%s)', path, error)
    selected = None
    if args.font_file:
        family = font_manager.FontProperties(fname=str(Path(args.font_file).expanduser())).get_name()
        require(family.lower() in {'arial', 'arial mt'}, '--font-file需要Arial字体；实际为：' + family)
        selected = family
    if not selected:
        available = {entry.name.lower(): entry.name for entry in font_manager.fontManager.ttflist}
        for key in ['arial', 'arial mt', 'liberation sans', 'dejavu sans']:
            if key in available:
                selected = available[key]
                break
    require(selected is not None, '没有可用的无衬线字体。')
    fallback = selected.lower() not in {'arial', 'arial mt'}
    actual_path = font_manager.findfont(font_manager.FontProperties(family=selected), fallback_to_default=False)
    logging.info('实际排版字体：%s；文件：%s', selected, actual_path)
    if fallback:
        logging.info('未发现Arial；PNG/PDF使用%s，SVG保留可编辑文字并优先声明Arial。', selected)
    return dict(rendered_family=selected, rendered_regular_file=str(actual_path),
                arial_fallback_used=fallback, svg_first_choice='Arial', registered_files=registered)


def apply_style(args, font):
    s = args.font_scale
    family = font['rendered_family']
    plt.rcParams.update({
        'font.family': [family], 'font.size': STYLE['base_font_pt'] * s,
        'axes.labelsize': STYLE['axis_label_pt'] * s,
        'axes.linewidth': STYLE['frame_linewidth_pt'],
        'axes.edgecolor': INK, 'axes.labelcolor': INK,
        'text.color': INK, 'xtick.color': INK, 'ytick.color': INK,
        'xtick.labelsize': STYLE['tick_font_pt'] * s,
        'ytick.labelsize': STYLE['tick_font_pt'] * s,
        'xtick.major.size': 2.1, 'ytick.major.size': 2.1,
        'xtick.major.width': STYLE['tick_linewidth_pt'],
        'ytick.major.width': STYLE['tick_linewidth_pt'],
        'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white',
        'axes.grid': False, 'axes.unicode_minus': False,
        'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'mathtext.fontset': 'custom', 'mathtext.rm': family,
        'mathtext.it': family + ':italic', 'mathtext.bf': family + ':bold',
        'mathtext.sf': family, 'mathtext.cal': family,
    })


def text_mm(fig, width, height, x, y, text, **kwargs):
    return fig.text(x / width, y / height, text, **kwargs)


def format_percent(value):
    # Preserve nonzero rare classes instead of rounding them to apparent absence.
    if 0 < value < .1:
        return '{:.2g}%'.format(value)
    return '{:.1f}%'.format(value)


def draw_class(fig, width, height, left, top, panel_width, block_height,
               cls, letter, profiles, limits, font_scale):
    """A function block contains five equal-height histograms and outside headers."""
    s = font_scale
    heading = text_mm(fig, width, height, left, top, cls['abbr'],
                      fontsize=STYLE['category_title_pt'] * s, fontweight='bold', ha='left', va='top')
    text_mm(fig, width, height, left - 8.0, top + .8, letter,
            fontsize=STYLE['panel_letter_pt'] * s, fontweight='normal', ha='left', va='top')
    row_pitch = (block_height - 12.0) / 5.0
    plot_height = row_pitch - 5.0
    require(plot_height >= 6.5, '面板高度不足。请使用--height-mm 263或更大。')
    axes, header_pairs = [], []
    for i, group in enumerate(GROUPS):
        row = profiles[(cls['abbr'], group)]
        axis_top = top - 10.1 - i * row_pitch
        bottom = axis_top - plot_height
        ax = fig.add_axes([left / width, bottom / height, panel_width / width, plot_height / height])
        ax.bar(CENTERS, row['heights'], width=STYLE['bar_width'], align='center',
               color=cls['color'], edgecolor=INK, linewidth=STYLE['bar_linewidth_pt'],
               zorder=2, clip_on=True)
        ymax = limits[cls['abbr']]
        ax.set_xlim(0, 1)
        ax.set_ylim(0, ymax)
        ax.set_xticks([0, .25, .50, .75, 1.0])
        ax.set_xticklabels(['0.00', '0.25', '0.50', '0.75', '1.00'])
        ax.yaxis.set_major_locator(FixedLocator([0, ymax / 2., ymax]))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: '{:g}'.format(value)))
        # Only the fifth histogram in each class needs x tick labels.
        ax.tick_params(axis='x', bottom=(i == 4), labelbottom=(i == 4),
                       direction='out', pad=2.0, top=False)
        ax.tick_params(axis='y', direction='out', pad=2.0, right=False)
        for spine in ax.spines.values():
            spine.set_color(INK)
            spine.set_linewidth(STYLE['frame_linewidth_pt'])
        h_left = ax.set_title('{}% ($N$ = {:,} BDPs)'.format(group, row['N']),
                              loc='left', fontsize=STYLE['header_font_pt'] * s,
                              fontweight='normal', pad=3.0)
        h_right = ax.set_title(format_percent(row['percent']), loc='right',
                               fontsize=STYLE['header_font_pt'] * s,
                               fontweight='normal', pad=3.0)
        header_pairs.append((h_left, h_right))
        axes.append(ax)
    return dict(axes=axes, headers=header_pairs, category_heading=heading)


def draw_key(fig, width, height, left, top, panel_width, font_scale):
    s = font_scale
    texts = []
    texts.append(text_mm(fig, width, height, left, top - 1.0, 'Functional category',
                         fontsize=STYLE['legend_heading_pt'] * s, fontweight='bold', va='top'))
    y_line = top - 5.6
    fig.add_artist(plt.Line2D([left / width, (left + panel_width) / width],
                             [y_line / height, y_line / height], transform=fig.transFigure,
                             color=INK, linewidth=STYLE['frame_linewidth_pt']))
    for i, cls in enumerate(CLASSES):
        y = top - 11.0 - 6.8 * i
        square = Rectangle((left / width, (y - 1.2) / height), 2.4 / width, 2.4 / height,
                           facecolor=cls['color'], edgecolor=INK,
                           linewidth=STYLE['bar_linewidth_pt'], transform=fig.transFigure)
        fig.add_artist(square)
        texts.append(text_mm(fig, width, height, left + 4.2, y, cls['abbr'],
                             fontsize=STYLE['legend_font_pt'] * s, fontweight='bold', va='center'))
        texts.append(text_mm(fig, width, height, left + 20.0, y, cls['legend'],
                             fontsize=STYLE['legend_font_pt'] * s, va='center'))
    texts.append(text_mm(fig, width, height, left, top - 45.5, 'Panel annotations',
                         fontsize=STYLE['legend_heading_pt'] * s, fontweight='bold', va='top'))
    notes = [
        'N: eligible BDPs per completeness group.',
        'Percentages: class-positive BDPs / N × 100.',
        'Each BDP has equal weight within a class.',
    ]
    for i, note in enumerate(notes):
        texts.append(text_mm(fig, width, height, left, top - 53.0 - 5.4 * i, note,
                             fontsize=STYLE['legend_font_pt'] * s, va='top'))
    return texts


def check_layout(fig, blocks, extra_texts):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    checked, smallest_header_gap = 0, float('inf')
    for block in blocks:
        for left, right in block['headers']:
            gap = right.get_window_extent(renderer).x0 - left.get_window_extent(renderer).x1
            smallest_header_gap = min(smallest_header_gap, gap)
            require(gap >= 5., '完整度/N与右侧比例文字相撞。请增大--width-mm或减小--font-scale。')
        targets = [block['category_heading']]
        for ax in block['axes']:
            targets.extend(ax.get_xticklabels())
            targets.extend(ax.get_yticklabels())
        targets.extend(item for pair in block['headers'] for item in pair)
        for item in targets:
            if not item.get_visible() or not item.get_text():
                continue
            box = item.get_window_extent(renderer)
            require(box.x0 >= -.5 and box.y0 >= -.5 and box.x1 <= fig.bbox.width + .5 and box.y1 <= fig.bbox.height + .5,
                    '文字超出画布边界：' + item.get_text())
            checked += 1
    for item in extra_texts:
        box = item.get_window_extent(renderer)
        require(box.x0 >= -.5 and box.y0 >= -.5 and box.x1 <= fig.bbox.width + .5 and box.y1 <= fig.bbox.height + .5,
                '图例/公共坐标标题超出画布：' + item.get_text())
        checked += 1
    return dict(visible_text_boxes_checked=checked,
                minimum_header_gap_pixels_at_100dpi=float(smallest_header_gap), status='PASS')


def export_figure(fig, base, font, dpi=None):
    svg = base.with_suffix('.svg')
    fig.savefig(svg, format='svg', metadata={'Title': 'Supplementary Figure 10',
        'Description': 'BDP-class weighted position histograms; denominator: eligible BDPs confirmed by the 2026-11-25 real-data audit.'})
    # Matplotlib writes text as text. Arial is the first requested SVG family,
    # while the actual PDF/PNG font is truthfully recorded in QC.
    content = svg.read_text(encoding='utf-8')
    family = font['rendered_family']
    if font['arial_fallback_used']:
        content = content.replace("'{}'".format(family), "'Arial', '{}'".format(family))
        content = content.replace('"{}"'.format(family), "'Arial', '{}'".format(family))
    if 'font-family: Arial' not in content and "'Arial'" not in content:
        # Covers backends that write unquoted names in CSS shorthand.
        escaped = re.escape(family)
        content = re.sub(r'(font(?:-family)?[^;\n]*?)\b' + escaped + r'\b',
                         lambda match: match.group(1) + "'Arial', '" + family + "'", content)
    svg.write_text(content, encoding='utf-8')
    tree = ET.parse(svg)
    ns = '{http://www.w3.org/2000/svg}'
    texts = tree.getroot().findall('.//' + ns + 'text')
    require(len(texts) > 10, 'SVG缺少可编辑文字节点。')
    combined = ' '.join(''.join(node.itertext()) for node in texts)
    require(not re.search(r'\bn\s*=', combined), '发现小写样本量n，已停止导出。')
    require(not tree.getroot().findall('.//' + ns + 'image'), 'SVG出现非预期的栅格图像。')
    fig.savefig(base.with_suffix('.pdf'), format='pdf', metadata={'Title': 'Supplementary Figure 10'})
    if dpi:
        fig.savefig(base.with_suffix('.png'), dpi=dpi)
    plt.close(fig)
    return dict(svg=str(svg), editable_text_nodes=len(texts), embedded_raster_images=0)


def render(args, profiles, limits, out):
    font = choose_font(args, out)
    apply_style(args, font)
    width, height = args.width_mm, args.height_mm
    fig = plt.figure(figsize=(width / 25.4, height / 25.4), dpi=100)
    left, right, gap = 15., 4., 13.
    panel_width = (width - left - right - gap) / 2.
    x_columns = [left, left + panel_width + gap]
    top_margin, bottom_margin, row_gap = 8., 11., 8.
    block_height = (height - top_margin - bottom_margin - 2 * row_gap) / 3.
    blocks = []
    for i, cls in enumerate(CLASSES):
        row, column = divmod(i, 2)
        top = height - top_margin - row * (block_height + row_gap)
        blocks.append(draw_class(fig, width, height, x_columns[column], top, panel_width,
                                  block_height, cls, 'abcde'[i], profiles, limits, args.font_scale))
    key_top = height - top_margin - 2 * (block_height + row_gap)
    extra = draw_key(fig, width, height, x_columns[1], key_top, panel_width, args.font_scale)
    extra.append(text_mm(fig, width, height, 3.6, height / 2., 'Relative endolysin genes (%)',
                         fontsize=STYLE['axis_label_pt'] * args.font_scale,
                         rotation=90, ha='center', va='center'))
    extra.append(text_mm(fig, width, height, width / 2., 2.7,
                         'Normalized endolysin position within BDP',
                         fontsize=STYLE['axis_label_pt'] * args.font_scale, ha='center', va='bottom'))
    layout = check_layout(fig, blocks, extra)
    figure_info = export_figure(fig, out / PREFIX, font, dpi=None if args.no_png else args.dpi)

    single_dir = out / 'individual_panels'
    single_dir.mkdir()
    individual = []
    for i, cls in enumerate(CLASSES):
        # Same data, font sizes and strokes as the complete figure.
        sw, sh = panel_width + 20., block_height + 9.
        single = plt.figure(figsize=(sw / 25.4, sh / 25.4), dpi=100)
        block = draw_class(single, sw, sh, 15., sh - 3., panel_width, block_height,
                           cls, 'abcde'[i], profiles, limits, args.font_scale)
        labels = [text_mm(single, sw, sh, 3.0, sh / 2., 'Relative endolysin genes (%)',
                           fontsize=STYLE['axis_label_pt'] * args.font_scale,
                           rotation=90, ha='center', va='center'),
                  text_mm(single, sw, sh, 15. + panel_width / 2., 1.0,
                           'Normalized endolysin position within BDP',
                           fontsize=STYLE['axis_label_pt'] * args.font_scale, ha='center', va='bottom')]
        check_layout(single, [block], labels)
        individual.append(export_figure(single, single_dir / ('SUP10_' + cls['abbr']), font))
    return dict(font=font, layout=layout, figure=figure_info, individual_panels=individual,
                physical_size_mm=[width, height], style=STYLE, font_scale=args.font_scale,
                actual_ymax_pct=limits)


def write_captions(out):
    chinese = (
        '附图10｜不同完整度原噬菌体中五类裂解酶的相对位置分布。'
        '（a–e）分别为酰胺酶（AMI）、内肽酶（EP）、N-乙酰-β-D-胞壁酸酶（MURA）、'
        '裂解型转糖基酶（LT）和N-乙酰-β-D-葡萄糖胺苷酶（GLUCO）。'
        '以attL/attR精确边界定义的原噬菌体（boundary-defined prophage，BDP）为位置分析对象，'
        '按CheckV完整度分为80–100%、60–80%、40–60%、20–40%和0–20%五组。'
        '相对位置为BDP内部基因序号与所保留病毒基因总数的比值，划分为50个等宽区间。'
        '每个BDP中同一功能类别的k条裂解酶分别赋予1/k权重，使该BDP对该类别的总贡献为1；'
        '各位置区间的加权计数除以对应完整度组的全部有效BDP数量后乘以100。'
        '分面上方标注完整度区间、该组有效BDP总数（N）和检出该功能类别且具有有效位置记录的BDP所占比例。'
        '不同功能类别使用独立纵轴范围，同一类别的五个分面共用纵轴范围。\n\n'
        '统计口径说明：114,622条Caudoviricetes原噬菌体的master中，精确匹配BDP为64,321条，'
        '按master表0<原噬菌体长度≤100 kb及有效完整度筛选后为64,023条。'
        '五个完整度组的N依次为48,970、3,413、5,010、4,424和2,206，均由正式输入重新计算并与真实数据审计核对。'
        '分母包含该组未检出相应功能类别的有效BDP，而非仅包含类别阳性BDP。'
        '各类别独立赋予BDP层面1/k权重；同一BDP可包含多个类别，因此五类曲线不能直接相加复原总体曲线。'
        '本版同步修正v1的N、柱高及百分比，并保存逐分面新旧对照表。'
        'LT沿用历史功能标签；其原始标签包含muramidases/lytic_transglycosylases，本次重绘不重新判定其功能纯度。\n'
    )
    english = (
        'Supplementary Fig. 10 | Relative positions of five endolysin functional classes across prophage completeness strata. '
        '(a–e) Amidases (AMI), endopeptidases (EP), muramidases (MURA), lytic transglycosylases (LT), and glucosaminidases (GLUCO). '
        'Gene positions within attL/attR-defined boundary-defined prophages (BDPs) are shown across five CheckV completeness groups. '
        'Relative position is the BDP gene index divided by the number of retained viral genes, partitioned into 50 equal-width bins. '
        'Each of k proteins of the same functional class in a BDP receives weight 1/k. '
        'The weighted count in each position bin is divided by the total number of eligible BDPs in its completeness group and multiplied by 100. '
        'Headers show completeness, the total number of eligible BDPs (N), and the percentage with the indicated functional class and valid position records. '
        'All five completeness panels share a y-axis range within a functional class; ranges differ between classes.\n\n'
        'Analysis notes: 64,321 BDPs are precisely matched within the 114,622 master prophages. '
        'Of these, 64,023 meet the canonical master-length criterion (0 < length ≤ 100 kb) and completeness requirements. '
        'The five denominators are 48,970, 3,413, 5,010, 4,424, and 2,206, recomputed from the canonical input tables and checked against the real-data audit. '
        'Each denominator includes eligible BDPs lacking the focal class. '
        'Because class-specific weights are evaluated independently, class-specific profiles cannot simply be summed to reproduce a pooled profile. '
        'v3 corrects the v1 N labels, bar heights, and percentages and exports a full comparison table. '
        'LT preserves the historical annotation category; this replot does not establish a functionally pure LT assignment.\n'
    )
    (out / 'SUP10_caption_zh.txt').write_text(chinese, encoding='utf-8')
    (out / 'SUP10_caption_en.txt').write_text(english, encoding='utf-8')


def save_report(out, qc):
    json_write(out / 'SUP10_QC.json', qc)
    lines = [
        'Supplementary Figure 10 — data and rendering QC',
        'Status: ' + qc.get('status', 'RUNNING'),
        'Method: v3 denominator correction; independently evaluated from canonical input tables.',
        'Completeness intervals: [0,20), [20,40), [40,60), [60,80), [80,100].',
        'Relative positions: canonical gene-order positions (0,1]; not nucleotide fractions.',
        'Bins: 50 equal widths; x=1 belongs to the last bin.',
        'Protein weight: 1/k within each BDP and functional class.',
        'Denominator: ALL eligible BDPs in each completeness group, confirmed by real-data audit.',
        'Sum of bar heights (%): class-positive eligible BDPs / all eligible BDPs * 100.',
        'N is uppercase and denotes eligible BDPs, including class-negative BDPs.',
        'v1 denominator (all master prophages) is retained only as an explicit old-result comparison.',
        'The N labels, each bin height and the class percentages are corrected together.',
        'Class-specific 1/k weights are independent; the five profiles are not additive.',
        'No smoothing; no statistical tests or P values added.',
        'Master length is used for the historical 0 < length <= 100 kb eligibility filter.',
        'Unknown functional labels are reported, not forced into focal classes.',
        'Historical scripts and SVGs are copied only for audit; no originals are overwritten.',
        'No claim of identity to executable source 44 without its independent verification.',
    ]
    for key in ['master_rows', 'boundary_BDPs', 'eligible_BDPs', 'position_input_rows',
                'focal_position_rows', 'positioned_focal_BDPs', 'multi_copy_BDP_class_pairs']:
        if key in qc:
            lines.append('{}: {}'.format(key, qc[key]))
    if 'rendering' in qc:
        lines.append('Font: ' + json.dumps(qc['rendering']['font'], ensure_ascii=False))
        lines.append('Layout: ' + json.dumps(qc['rendering']['layout'], ensure_ascii=False))
    if 'error' in qc:
        lines.append('ERROR: ' + qc['error'])
    (out / 'SUP10_QC.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', required=True, type=Path)
    parser.add_argument('--outdir', help='Output root; handled by Bash wrapper')
    parser.add_argument('--project-root', type=Path, default=PROJECT)
    parser.add_argument('--master')
    parser.add_argument('--boundaries')
    parser.add_argument('--positions')
    parser.add_argument('--legacy-script')
    parser.add_argument('--audit-dir')
    parser.add_argument('--font-file')
    parser.add_argument('--font-dir', action='append', default=[])
    parser.add_argument('--width-mm', type=float, default=STYLE['width_mm'])
    parser.add_argument('--height-mm', type=float, default=STYLE['height_mm'])
    parser.add_argument('--font-scale', type=float, default=1.0)
    parser.add_argument('--dpi', '--png-dpi', dest='dpi', type=int, default=600)
    parser.add_argument('--no-png', action='store_true')
    parser.add_argument('--qc-only', action='store_true')
    args = parser.parse_args()
    require(args.width_mm >= 180 and args.height_mm >= 253,
            '为保证字体和25个分面的可读性，请使用宽度≥180 mm、高度≥253 mm。')
    require(.75 <= args.font_scale <= 1.5, 'font-scale应在0.75–1.5之间。')
    require(72 <= args.dpi <= 1200, 'PNG dpi应在72–1200之间。')
    args.project_root = args.project_root.expanduser().resolve()
    out = args.run_dir.expanduser().resolve()
    out.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s', stream=sys.stdout)
    logging.getLogger('fontTools').setLevel(logging.WARNING)
    qc = dict(status='RUNNING', version=VERSION, created_at=dt.datetime.now().astimezone().isoformat(),
              versions=dict(python=sys.version.split()[0], numpy=np.__version__,
                            pandas=pd.__version__, matplotlib=matplotlib.__version__))
    try:
        f4 = args.project_root / '8_5_prophage/Fig4'
        qc['source_audit'] = audit_previous(args, f4, out)
        pos, master_counts, bdp_counts = load_and_check(args, f4, out, qc)
        verify_confirmed_audit(args, out, qc, bdp_counts)
        main4_label_notes(out, bdp_counts)
        profiles, summary, limits = make_profiles(pos, master_counts, bdp_counts, out)
        qc['denominator'] = dict(
            definition='All eligible BDPs in each completeness group, including class-negative BDPs',
            N_total_eligible_BDPs=int(bdp_counts.sum()),
            N_by_completeness_group={g: int(bdp_counts[g]) for g in GROUPS},
            Previous_v1_all_master_N_by_group={g: int(master_counts[g]) for g in GROUPS},
            v1_to_v3_rescale_by_group={g: float(master_counts[g] / bdp_counts[g]) for g in GROUPS},
            N_labels_bar_heights_and_percentages_corrected_together=True,
            Matches_confirmed_real_data_BDP_counts=True,
            MainFig4_existing_N_labels_need_correction=True,
            MainFig4_source_normalization_independently_verified=False)
        write_captions(out)
        json_write(out / 'SUP10_style_parameters.json', dict(
            style=STYLE, colors={c['abbr']: c['color'] for c in CLASSES},
            requested_dimensions_mm=[args.width_mm, args.height_mm], font_scale=args.font_scale,
            actual_ymax_pct=limits, normalization='BDP-class 1/k; denominator=all eligible BDPs per completeness group'))
        if not args.qc_only:
            qc['rendering'] = render(args, profiles, limits, out)
        qc['status'] = 'PASS — data QC only' if args.qc_only else 'PASS — data QC and figure export'
        save_report(out, qc)
        archive = out / (PREFIX + '_bundle.zip')
        with zipfile.ZipFile(archive, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as handle:
            for path in sorted(out.rglob('*')):
                if not path.is_file() or path == archive or 'matplotlib_cache' in path.parts or '__pycache__' in path.parts:
                    continue
                if path.name == 'run.log':
                    continue  # The live shell log continues after this archive is finalized.
                handle.write(path, arcname=str(path.relative_to(out)))
        logging.info('完成：%s', qc['status'])
        logging.info('全部新脚本、图和统计表：%s', out)
        if not args.qc_only:
            logging.info('总图：%s.svg / .pdf%s', PREFIX, ' / .png' if not args.no_png else '')
            logging.info('单功能图：individual_panels/，均为可编辑SVG和PDF。')
        logging.info('压缩包：%s', archive)
    except Exception as error:
        qc['status'] = 'FAIL'
        qc['error'] = str(error)
        save_report(out, qc)
        (out / 'SUP10_error_traceback.txt').write_text(traceback.format_exc(), encoding='utf-8')
        raise


if __name__ == '__main__':
    main()
PY_SUP10

echo "Python: $SUP10_PYTHON_EXECUTABLE"
"$SUP10_PYTHON_EXECUTABLE" -m py_compile "$SUP10_PYTHON_SOURCE"
echo 'Python syntax check: PASS'
"$SUP10_PYTHON_EXECUTABLE" -u "$SUP10_PYTHON_SOURCE" --run-dir "$SUP10_RUN_DIR" "$@"
echo "Completed. All outputs: $SUP10_RUN_DIR"
