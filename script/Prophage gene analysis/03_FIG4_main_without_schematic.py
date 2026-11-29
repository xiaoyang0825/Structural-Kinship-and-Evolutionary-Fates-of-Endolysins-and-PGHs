#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""主图4：只生成示意图以外的b–f；保留已认可的b/c/d，新增六行e与绝对计数f。

默认输入：EV/8_5_prophage/Fig4、EV/8_30/Fig4及EV/10_10的已完成小表。
默认输出：EV/11_3/FIG4/03_main_without_schematic_v1。
不搜索、不注释、不运行随机对照，不生成实际检出比例附图。
--check-only只校验数据，不创建任何图；--mode plot只从本步骤表格重绘。
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.stats import linregress, t as student_t

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator

EV_DEFAULT = '/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion'
VERSION = 'FIG4_scripts_only_20261103_v1'
F4 = '8_5_prophage/Fig4'
OLD = '8_30/Fig4/Fig4_D_position_teacher_revision_v6_slope_order'
PGH_COLOR = '#529D87'
EL_COLOR = '#85549F'
POS_COLOR = '#65417D'
NEG_COLOR = '#B29BCB'
OTHER_MARKER_COLOR = '#63717D'
MARKERS = {
    'Lysin': ('Lysin_presence', 'Endolysin', 74824),
    'Integrase': ('Integrase_presence', 'Integrase', 84609),
    'TerL': ('TerL_presence', 'TerL', 74655),
    'Major_head': ('Major_head_presence', 'Major head/capsid', 73513),
    'Replication': ('Replication_presence', 'Replication helicase', 34437),
    'Transcriptional_repressor': ('Transcriptional_repressor_presence', 'Transcriptional repressor', 69720),
}
GROUP_LABELS = ['0–20', '20–40', '40–60', '60–80', '80–100']
EXPECTED_BDP_N = [2206, 4424, 5010, 3413, 48970]
EXPECTED_POSITIONED_BDP_N = [132, 751, 2706, 2102, 39490]
EXPECTED_GENE_N = [133, 765, 2824, 2242, 44230]
TABLE_FILES = {
    'overview': '01_detection_summary.tsv',
    'density': '02_density_curves.tsv',
    'density_summary': '03_density_summary.tsv',
    'regression': '04_marker_regression_verified.tsv',
    'points': '05_marker_local_points_verified.tsv',
    'confidence': '06_marker_OLS_mean_CI95.tsv',
    'position_bins': '07_BDP_absolute_endolysin_gene_counts.tsv',
    'position_summary': '08_BDP_position_group_summary.tsv',
}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def read_tsv(path, **kwargs):
    return pd.read_csv(path, sep='\t', low_memory=False,
                       dtype={'p_raw': str, 'p_adj_BH': str}, **kwargs)


def resolve(base, relative):
    p = base/relative
    if p.is_file():
        return p
    p = p.with_name(p.name+'.gz')
    require(p.is_file(), '缺少已完成输入：'+str(base/relative))
    return p


def ids(frame, key, n=None):
    require(key in frame and frame[key].notna().all(), 'ID缺失：'+key)
    require(frame[key].astype(str).str.strip().ne('').all(), '存在空ID：'+key)
    require(not frame[key].duplicated().any(), '存在重复ID：'+key)
    if n is not None:
        require(len(frame) == n, '%s应有%d行，实际%d。' % (key, n, len(frame)))


def nonnegative_integer(values, name):
    a = pd.to_numeric(values, errors='raise').to_numpy(float)
    require(np.isfinite(a).all() and (a >= 0).all() and (a == np.floor(a)).all(), name+'含无效计数。')
    return a.astype(np.int64)


def binary(values, name):
    require(values.notna().all() and set(values).issubset({'Present', 'Absent'}), name+'存在未评估状态。')
    return values.eq('Present').to_numpy(dtype=float)


def p_label(log10_p):
    require(np.isfinite(log10_p) and log10_p <= 0, '无效的log10校正P。')
    exponent = int(np.floor(log10_p))
    mantissa = 10**(log10_p-exponent)
    if round(mantissa, 2) >= 10:
        mantissa /= 10
        exponent += 1
    return r'$\mathit{P}_{\mathrm{adj}} = %.2f\times10^{%d}$' % (mantissa, exponent)


def load_bacterial_counts(base, sources):
    jobs_path = resolve(base, '10_10/03_PGH_next_step_inputs/03_genome_jobs.tsv')
    anchor_path = resolve(base, '10_10/13_PGH_residual_E1e5_Q100/summary/01_all_27611_genome_residual_master.tsv')
    sources.extend([jobs_path, anchor_path])
    jobs = read_tsv(jobs_path, usecols=['GCF', 'PGH_count'])
    anchor = read_tsv(anchor_path, usecols=['GCF', 'original_PGH_count'])
    ids(jobs, 'GCF', 27611)
    ids(anchor, 'GCF', 27611)
    jobs['PGH_count'] = nonnegative_integer(jobs.PGH_count, 'PGH_count')
    joined = jobs.merge(anchor, on='GCF', how='outer', validate='1:1', indicator=True)
    require(joined['_merge'].eq('both').all(), '两个全细菌名单不一致。')
    require(joined.PGH_count.eq(joined.original_PGH_count).all(), '两个表中的原PGH计数不一致。')
    require(int(jobs.PGH_count.sum()) == 774199 and int(jobs.PGH_count.gt(0).sum()) == 27590,
            'PGH冻结计数发生变化；应为774,199条/27,590个阳性细菌。')
    return jobs


def prepare(args):
    base = Path(args.review_dir).absolute()/'sources' if args.review_dir else Path(args.project_root).absolute()
    sources = []
    bacterial = load_bacterial_counts(base, sources)
    path = resolve(base, F4+'/07_final_analysis_dataset/07_Fig4_Caudoviricetes_prophage_master.tsv')
    sources.append(path)
    phage = read_tsv(path, usecols=['Prophage_ID', 'Host_GCF', 'Prophage_length_kb',
                                   'CheckV_completeness_pct', 'Lysin_presence', 'Lysin_count'])
    ids(phage, 'Prophage_ID', 114622)
    require(phage.Host_GCF.notna().all() and set(phage.Host_GCF).issubset(set(bacterial.GCF)), '宿主ID无效。')
    for column in ['Prophage_length_kb', 'CheckV_completeness_pct']:
        phage[column] = pd.to_numeric(phage[column], errors='raise')
        require(np.isfinite(phage[column]).all(), column+'有缺失或非有限值。')
    require(phage.Prophage_length_kb.gt(0).all(), '长度必须>0 kb。')
    require(phage.CheckV_completeness_pct.between(0, 100).all(), '完整度必须在0—100%。')
    positive = binary(phage.Lysin_presence, 'Lysin_presence')
    require(int(positive.sum()) == 74824, '历史Lysin+数量变化。')
    require(np.array_equal(positive.astype(bool), phage.Lysin_count.gt(0).to_numpy()), 'Lysin状态与数量不一致。')
    phage['Lysin_positive'] = positive
    overview = pd.DataFrame([
        dict(cohort='Bacteria', target='PGH', n_positive=27590, n_genomes=27611, detection_pct=100*27590/27611),
        dict(cohort='Prophages', target='Endolysin', n_positive=74824, n_genomes=114622, detection_pct=100*74824/114622)])

    # b/c/d保持已认可的计算与显示：每组在0—100显示范围内各自归一化。
    density_rows, density_stats = [], []
    for variable in ['Prophage_length_kb', 'CheckV_completeness_pct']:
        for state, group in [(1, 'Lysin+'), (0, 'Lysin-')]:
            values = phage.loc[phage.Lysin_positive.eq(state), variable].to_numpy(float)
            shown = values[(values >= 0) & (values <= 100)]
            hist, edges = np.histogram(shown, bins=300, range=(0, 100), density=True)
            smoothed = gaussian_filter1d(hist, sigma=2, mode='reflect')
            require(np.isclose(np.sum(smoothed*np.diff(edges)), 1), '密度积分不为1。')
            density_rows += [dict(variable=variable, group=group, x=x, density=d)
                             for x, d in zip((edges[:-1]+edges[1:])/2, smoothed)]
            density_stats.append(dict(variable=variable, group=group, n_all=len(values), n_displayed=len(shown),
                                      n_outside_display=len(values)-len(shown), median_all=float(np.median(values)),
                                      display_min=0, display_max=100, density_integral=float(np.sum(smoothed*np.diff(edges)))))

    marker_path = resolve(base, F4+'/08_fig4_tables/32_Caudoviricetes_conserved_marker_matrix.tsv')
    stat_path = resolve(base, OLD+'/Fig4D_stats_rawP_BHpadj_r_beta.tsv')
    point_path = resolve(base, OLD+'/Fig4D_local_points.tsv')
    sources += [marker_path, stat_path, point_path]
    marker = read_tsv(marker_path)
    ids(marker, 'Prophage_ID', 114622)
    require(set(marker.Prophage_ID) == set(phage.Prophage_ID), 'marker与master不是一对一相同ID集合。')
    joined = phage.merge(marker, on='Prophage_ID', how='left', validate='1:1')
    for gene, (column, _, expected) in MARKERS.items():
        y = binary(joined[column], column)
        require(int(y.sum()) == expected, gene+'全队列阳性数量变化。')
    regression_input = joined.loc[joined.Prophage_length_kb.le(100)].copy()
    require(len(regression_input) == 113275, '原C的≤100 kb子集应为113,275条。')
    old_stats = read_tsv(stat_path)
    old_points = read_tsv(point_path)
    ids(old_stats, 'gene', 6)
    require(set(old_stats.gene) == set(MARKERS), '原C统计表的六基因不一致。')
    require(set(old_points.gene) == set(MARKERS), '原C散点表的六基因不一致。')
    x = regression_input.CheckV_completeness_pct.to_numpy(float)
    local_bin = np.minimum(99, np.floor(x).astype(int))  # [k,k+1)，100%并入99—100末箱。
    x_mean = float(x.mean())
    ssx = float(np.square(x-x_mean).sum())
    n = len(x)
    tcrit = student_t.ppf(0.975, n-2)
    grid = np.linspace(0, 100, 401)
    reg_rows, point_rows, ci_rows = [], [], []
    for row in old_stats.to_dict('records'):
        gene = row['gene']
        column, display, _ = MARKERS[gene]
        y = 100*binary(regression_input[column], column)
        fit = linregress(x, y)
        require(int(row['n']) == n, gene+'原C样本量变化。')
        for observed, expected, name in [(fit.slope, row['beta'], 'beta'), (fit.intercept, row['intercept'], 'intercept'),
                                          (fit.rvalue, row['r'], 'r')]:
            require(np.isclose(observed, expected, rtol=1e-10, atol=1e-10), gene+'回归'+name+'不复现旧结果。')
        residual = y-(fit.intercept+fit.slope*x)
        sigma = float(np.sqrt(np.square(residual).sum()/(n-2)))
        prediction = fit.intercept+fit.slope*grid
        se_mean = sigma*np.sqrt(1/n+np.square(grid-x_mean)/ssx)
        updated = dict(row)
        updated.update(display=display, n=113275, length_filter='0 < length_kb <= 100',
                       residual_SD=sigma, CI_method='OLS pointwise confidence interval of mean response',
                       n_test_family=6, signed_beta_and_r_preserved=True)
        reg_rows.append(updated)
        ci_rows += [dict(gene=gene, x=float(a), fitted_pct=float(b), CI95_low_pct=float(c), CI95_high_pct=float(d))
                    for a, b, c, d in zip(grid, prediction, prediction-tcrit*se_mean, prediction+tcrit*se_mean)]
        local = pd.DataFrame({'bin': local_bin, 'x': x, 'y': y}).groupby('bin', sort=True).agg(
            x=('x', 'mean'), retention_pct=('y', 'mean'), n_prophage=('y', 'size'))
        local = local.loc[local.n_prophage.ge(30)].reset_index(drop=True)
        old = old_points.loc[old_points.gene.eq(gene)].sort_values('x')
        require(len(local) == len(old) == 98, gene+'原C局部散点数量变化。')
        require(np.allclose(local[['x','retention_pct','n_prophage']], old[['x','retention_pct','n_prophage']],
                            atol=1e-8, rtol=1e-10), gene+'原C散点不能复现。')
        local['gene'], local['display'] = gene, display
        point_rows.extend(local.to_dict('records'))
    regression = pd.DataFrame(reg_rows).sort_values('beta', ascending=False).reset_index(drop=True)

    # f按原始蛋白位点计数：每条定位到BDP内的endolysin一票；不使用1/k权重或百分比。
    boundary_path = resolve(base, F4+'/08_fig4_tables/39_Caudoviricetes_BDP_precise_boundaries.tsv')
    position_path = resolve(base, F4+'/08_fig4_tables/40_Caudoviricetes_BDP_lysin_relative_positions.tsv')
    old_position_path = resolve(base, OLD+'/Fig4_position_summary.tsv')
    sources += [boundary_path, position_path, old_position_path]
    boundary = read_tsv(boundary_path, usecols=['Prophage_ID'])
    ids(boundary, 'Prophage_ID', 64321)
    require(set(boundary.Prophage_ID).issubset(set(phage.Prophage_ID)), 'BDP包含队列外ID。')
    bdp = boundary.merge(phage, on='Prophage_ID', how='left', validate='1:1')
    bdp = bdp.loc[bdp.Prophage_length_kb.le(100)].copy()
    require(len(bdp) == 64023, '有效BDP不是64,023。')
    bdp['group_index'] = np.minimum(4, np.floor(bdp.CheckV_completeness_pct.to_numpy()/20).astype(int))
    position = read_tsv(position_path)
    ids(position, 'protein_id', 50665)
    require(set(position.prophage_id).issubset(set(boundary.Prophage_ID)), '位置表含BDP外ID。')
    relative = pd.to_numeric(position.relative_position, errors='raise').to_numpy(float)
    require(np.isfinite(relative).all() and ((relative > 0) & (relative <= 1)).all(), '相对基因位置无效。')
    require(np.allclose(relative, position.BDP_gene_index/position.n_genes, rtol=1e-12, atol=1e-12),
            '相对位置与BDP内部基因顺序不一致。')
    require(position.standardization_status.eq('analysis_ready').all(), '位置表含未完成记录。')
    kept = position.merge(bdp[['Prophage_ID','group_index','Lysin_positive']], left_on='prophage_id',
                          right_on='Prophage_ID', how='inner', validate='m:1')
    require(kept.Lysin_positive.eq(1).all() and len(kept) == 50194, 'BDP内位置记录与历史检出分组不一致。')
    old_bdp_summary = read_tsv(old_position_path).set_index('group')
    edges = np.linspace(0, 1, 51)
    position_rows, position_summary = [], []
    for group in range(5):
        block = bdp.loc[bdp.group_index.eq(group)]
        loci = kept.loc[kept.group_index.eq(group)]
        counts, _ = np.histogram(loci.relative_position, bins=edges)
        positioned_ids = set(loci.prophage_id)
        master_positive_ids = set(block.loc[block.Lysin_positive.eq(1), 'Prophage_ID'])
        missing_position_ids = master_positive_ids-positioned_ids
        require((len(block), len(positioned_ids), len(loci)) ==
                (EXPECTED_BDP_N[group], EXPECTED_POSITIONED_BDP_N[group], EXPECTED_GENE_N[group]),
                GROUP_LABELS[group]+'完整度组与冻结结果不一致。')
        old = old_bdp_summary.loc[GROUP_LABELS[group]]
        require(int(old.n_all_BDP_denominator) == len(block) and int(old.n_lysin_genes) == len(loci)
                and int(old.n_lysin_positive_BDP) == len(positioned_ids), '不能复现旧BDP分组统计。')
        require(int(counts.sum()) == len(loci), '绝对位置计数不守恒。')
        for i, count in enumerate(counts):
            position_rows.append(dict(group_index=group, group=GROUP_LABELS[group], bin_left=edges[i],
                bin_right=edges[i+1], bin_center=(edges[i]+edges[i+1])/2, endolysin_gene_count=int(count)))
        position_summary.append(dict(group_index=group, group=GROUP_LABELS[group], n_all_BDP=len(block),
            n_BDP_with_positioned_endolysin=len(positioned_ids), n_positioned_endolysin_genes=len(loci),
            n_historical_Lysin_positive_BDP=len(master_positive_ids),
            n_historical_positive_BDP_without_retained_position=len(missing_position_ids),
            grouping='left-closed right-open; 100% in highest group', count_unit='individual positioned endolysin gene'))
    require(sum(x['n_positioned_endolysin_genes'] for x in position_summary) == 50194, '全部绝对位置计数不守恒。')
    require(sum(x['n_historical_positive_BDP_without_retained_position'] for x in position_summary) == 439,
            '历史阳性但无保留位置的BDP数量变化。')
    data = dict(overview=overview, density=pd.DataFrame(density_rows), density_summary=pd.DataFrame(density_stats),
                regression=regression, points=pd.DataFrame(point_rows), confidence=pd.DataFrame(ci_rows),
                position_bins=pd.DataFrame(position_rows), position_summary=pd.DataFrame(position_summary))
    records = []
    for p in sources:
        digest = hashlib.sha256()
        with p.open('rb') as fh:
            for block in iter(lambda: fh.read(1024**2), b''):
                digest.update(block)
        records.append(dict(path=str(p), bytes=p.stat().st_size, sha256=digest.hexdigest()))
    return data, records


def write_data(out, data, sources):
    (out/'tables').mkdir(parents=True, exist_ok=True)
    for name, filename in TABLE_FILES.items():
        data[name].to_csv(out/'tables'/filename, sep='\t', index=False, float_format='%.15g')
    pd.DataFrame(sources).to_csv(out/'tables/09_input_sources.tsv', sep='\t', index=False)
    metadata = dict(version=VERSION, created_Asia_Shanghai=dt.datetime.now(dt.timezone(dt.timedelta(hours=8))).isoformat(),
        main_panel_letters='b,c,d,e,f; no schematic', bacteria_n=27611, phage_n=114622,
        marker_regression_n=113275, BDP_n=64321, BDP_valid_n=64023, positioned_endolysin_genes=50194,
        original_C_statistics_reproduced=True, original_C_Padj_preserved=True,
        C_CI='95% pointwise OLS confidence interval of mean response from original unbinned records',
        C_signs='signed beta and r saved; only P_adj printed in figure',
        D_y='absolute integer number of positioned endolysin genes per relative-position bin',
        D_bins=50, D_weighting='none; no per-BDP weighting or normalization',
        D_completeness_grouping='[0,20),[20,40),[40,60),[60,80),[80,100]',
        D_historical_positive_without_retained_position=439,
        no_search_no_annotation_no_resampling=True, no_observed_detection_proportion_figure=True)
    (out/'00_analysis_manifest.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    (out/'00_methods_and_caption_zh.txt').write_text(
        '主图4b–f（字母暂排；a由其他对话完成）\n'
        'b：细菌PGH与原噬菌体endolysin检出率，PGH按冻结EAD阳性定义（包含Multi-EAD），Lysin沿用历史状态。\n'
        'c/d：沿用300等宽箱、sigma=2高斯平滑的组内密度；仅显示0—100范围并在该范围内分别归一化。'
        '中位数来自各组全体记录。d仅改变纵轴的平方根显示变换，刻度仍为原始密度。\n'
        'e：六类标志基因，按冻结斜率降序排列；113,275条长度≤100 kb原噬菌体原始完整度与0/1状态'
        '（转换为百分数）进行OLS回归。散点为每1个百分点分箱的检出率，末箱并入100%，每箱n≥30。'
        '线与阴影为原始记录回归及均值响应95%点置信区间；图中仅显示既有六项BH调整P，beta和r的真实符号保存于表。'
        '这不是每单位进化时间的丢失速率；置信区间可能因样本量大而较窄，不人为放大。\n'
        'f：五个完整度组依次为[80,100]、[60,80)、[40,60)、[20,40)、[0,20)。'
        '有效BDP为64,023条；每条定位于BDP内的endolysin基因计一次，按相对基因顺序位置分50箱。'
        '纵轴为绝对基因条数，各行独立设置范围；不是加权BDP数，也不是百分比。'
        '位置记录合计50,194条，来自45,181个BDP；每行n表示该组全部BDP数。'
        '439个历史Lysin+ BDP没有保留的位置记录，仅审计，不补造位置或将其自动解释为真实基因丢失。\n', encoding='utf-8')


def load_plot_data(out):
    return {name: read_tsv(out/'tables'/filename) for name, filename in TABLE_FILES.items()}


def style():
    available = {f.name for f in font_manager.fontManager.ttflist}
    family = 'Arial' if 'Arial' in available else 'DejaVu Sans'
    plt.rcParams.update({'font.family': family, 'font.size': 9, 'axes.labelsize': 9,
        'axes.titlesize': 9.5, 'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
        'legend.fontsize': 8, 'axes.linewidth': 0.85, 'svg.fonttype': 'none',
        'axes.unicode_minus': True, 'mathtext.default': 'regular'})
    return family


def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(length=3, width=0.8, pad=3)
    ax.grid(False)


def letter(ax, value, x=-0.16, y=1.08):
    ax.text(x, y, value, transform=ax.transAxes, weight='bold', size=11.5, va='bottom')


def detection(ax, data):
    summary = data['overview']
    ax.bar([0,1], summary.detection_pct, width=0.56, color=[PGH_COLOR,EL_COLOR], edgecolor='none')
    for x, row in enumerate(summary.itertuples()):
        ax.text(x, row.detection_pct+2.2, '%.2f%%' % row.detection_pct,
                ha='center', va='bottom', fontsize=10, weight='bold')
        ax.text(x, -0.31, '%s\n/ %s' % (format(int(row.n_positive),','),format(int(row.n_genomes),',')),
                transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=7)
    ax.set(xlim=(-0.65,1.65), ylim=(0,118), ylabel='Detection (%)')
    ax.set_yticks([0,25,50,75,100])
    ax.set_xticks([0,1], ['Bacteria\nPGH','Prophages\nEndolysin'])
    ax.set_title('Detection', pad=9)
    clean(ax)


def density(ax, variable, data, square_root=False):
    curves = data['density'].loc[data['density'].variable.eq(variable)]
    stat = data['density_summary'].loc[data['density_summary'].variable.eq(variable)].set_index('group')
    for group, color in [('Lysin-',NEG_COLOR),('Lysin+',POS_COLOR)]:
        block = curves.loc[curves.group.eq(group)]
        ax.fill_between(block.x,0,block.density,color=color,alpha=0.32)
        ax.plot(block.x,block.density,color=color,lw=1.5)
        median = stat.loc[group,'median_all']
        ax.vlines(median,0,np.interp(median,block.x,block.density),color=color,lw=1,ls=(0,(3,2)))
    ymax = float(curves.density.max())*1.10
    ax.set_ylim(0,ymax)
    if square_root:
        ax.set_yscale('function',functions=(np.sqrt,np.square))
        ticks=MaxNLocator(nbins=4,min_n_ticks=3).tick_values(0,np.sqrt(ymax))
        ax.set_yticks(ticks[(ticks>=0)&(ticks<=np.sqrt(ymax))]**2)
    else:
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value,_:'0' if value==0 else '%.3g'%value))
    length=variable=='Prophage_length_kb'
    ax.set(xlim=(0,100),xlabel='Prophage genome size (kb)' if length else 'CheckV completeness (%)',ylabel='Density')
    ax.set_xticks([0,20,40,60,80,100])
    ax.set_title('Genome size' if length else 'Completeness',pad=9)
    unit=' kb' if length else '%'
    labels=['Lysin+  %.1f%s'%(stat.loc['Lysin+','median_all'],unit),
            'Lysin−  %.1f%s'%(stat.loc['Lysin-','median_all'],unit)]
    ax.legend([Patch(color=POS_COLOR),Patch(color=NEG_COLOR)],labels,frameon=False,
              loc='upper right' if length else 'upper left',fontsize=7.5,
              handlelength=1,handletextpad=0.45,borderaxespad=0.2)
    if square_root:
        ax.text(0.04,0.60,'Square-root y scale',transform=ax.transAxes,fontsize=7,color='#555555')
    clean(ax)


def context_axes(fig, data, bottom, top):
    gs=fig.add_gridspec(1,3,width_ratios=[1,1.03,1.03],left=0.075,right=0.968,
                        bottom=bottom,top=top,wspace=0.59)
    axes=[fig.add_subplot(gs[0,i]) for i in range(3)]
    detection(axes[0],data)
    density(axes[1],'Prophage_length_kb',data)
    density(axes[2],'CheckV_completeness_pct',data,square_root=True)
    for ax,value in zip(axes,['b','c','d']):letter(ax,value)


def marker_axes(fig, data, left, right, bottom, top, common_label_x):
    reg=data['regression'].sort_values('beta',ascending=False)
    gs=fig.add_gridspec(6,1,left=left,right=right,bottom=bottom,top=top,hspace=0.42)
    axes=[]
    for i,row in enumerate(reg.itertuples()):
        ax=fig.add_subplot(gs[i,0],sharex=axes[0] if axes else None)
        axes.append(ax)
        points=data['points'].loc[data['points'].gene.eq(row.gene)]
        ci=data['confidence'].loc[data['confidence'].gene.eq(row.gene)]
        color=EL_COLOR if row.gene=='Lysin' else OTHER_MARKER_COLOR
        ax.fill_between(ci.x,ci.CI95_low_pct,ci.CI95_high_pct,color=color,alpha=0.24,linewidth=0,zorder=1)
        ax.scatter(points.x,points.retention_pct,s=15,color=color,alpha=0.72,edgecolors='none',zorder=2)
        ax.plot(ci.x,ci.fitted_pct,color=color,lw=2.0,zorder=3)
        ax.text(0,1.08,row.display,transform=ax.transAxes,fontsize=8.8,va='bottom')
        ax.text(1,1.08,p_label(row.log10_p_adj_BH),transform=ax.transAxes,fontsize=8.3,ha='right',va='bottom')
        ax.set(xlim=(0,100),ylim=(0,105))
        ax.set_xticks([0,20,40,60,80,100])
        ax.set_yticks([0,50,100])
        if i<5:ax.tick_params(labelbottom=False)
        else:ax.set_xlabel('CheckV completeness (%)')
        clean(ax)
    fig.text(common_label_x,(top+bottom)/2,'Marker gene detection (%)',rotation=90,ha='center',va='center',fontsize=9)
    letter(axes[0],'e',x=-0.13,y=1.62)


def position_axes(fig, data, left, right, bottom, top, common_label_x):
    gs=fig.add_gridspec(5,1,left=left,right=right,bottom=bottom,top=top,hspace=0.42)
    axes=[]
    for i,index in enumerate([4,3,2,1,0]):
        ax=fig.add_subplot(gs[i,0],sharex=axes[0] if axes else None)
        axes.append(ax)
        b=data['position_bins'].loc[data['position_bins'].group_index.eq(index)]
        summary=data['position_summary'].loc[data['position_summary'].group_index.eq(index)].iloc[0]
        ax.bar(b.bin_center,b.endolysin_gene_count,width=0.018,color=EL_COLOR,edgecolor='none')
        ax.set_xlim(0,1)
        ax.set_ylim(0,max(1,float(b.endolysin_gene_count.max())*1.15))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3,integer=True,min_n_ticks=2))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda value,_:format(int(value),',') if value==int(value) else ''))
        ax.set_xticks([0,0.2,0.4,0.6,0.8,1])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value,_:'%.1f'%value))
        ax.text(0,1.08,'%s%%  (n = %s BDPs)'%(summary['group'],format(int(summary.n_all_BDP),',')),
                transform=ax.transAxes,fontsize=8.8,va='bottom')
        if i<4:ax.tick_params(labelbottom=False)
        else:ax.set_xlabel('Relative gene position within BDP')
        clean(ax)
    fig.text(common_label_x,(top+bottom)/2,'Endolysin genes (count)',rotation=90,ha='center',va='center',fontsize=9)
    letter(axes[0],'f',x=-0.13,y=1.49)


def save_svg(fig, path):
    fig.savefig(path,format='svg',facecolor='white')
    plt.close(fig)


def plot(out, data, panels):
    family=style()
    (out/'figures').mkdir(parents=True,exist_ok=True)
    # 整图180×235 mm：上部b/c/d模块的物理尺寸保持180×65 mm。
    if panels in ['all','main']:
        width,height=180,235
        fig=plt.figure(figsize=(width/25.4,height/25.4))
        context_axes(fig,data,bottom=(height-65+0.28*65)/height,top=(height-65+0.80*65)/height)
        marker_axes(fig,data,left=0.095,right=0.485,bottom=16/height,top=155/height,common_label_x=0.023)
        position_axes(fig,data,left=0.635,right=0.968,bottom=16/height,top=155/height,common_label_x=0.545)
        save_svg(fig,out/'figures/Figure4_without_schematic_b_f.svg')
    if panels in ['all','context']:
        fig=plt.figure(figsize=(180/25.4,65/25.4))
        context_axes(fig,data,bottom=0.28,top=0.80)
        save_svg(fig,out/'figures/Figure4_detection_context_sqrt_v1.svg')
    if panels in ['all','markers']:
        fig=plt.figure(figsize=(90/25.4,170/25.4))
        marker_axes(fig,data,left=0.19,right=0.98,bottom=0.10,top=0.91,common_label_x=0.035)
        save_svg(fig,out/'figures/Figure4_marker_retention_6rows.svg')
    if panels in ['all','positions']:
        fig=plt.figure(figsize=(85/25.4,170/25.4))
        position_axes(fig,data,left=0.24,right=0.96,bottom=0.10,top=0.91,common_label_x=0.055)
        save_svg(fig,out/'figures/Figure4_endolysin_position_absolute_5rows.svg')
    (out/'01_plot_settings.json').write_text(json.dumps(dict(font=family,SVG_text_editable=True,
        colors=dict(PGH=PGH_COLOR,Endolysin=EL_COLOR,Lysin_positive=POS_COLOR,Lysin_negative=NEG_COLOR),
        main_size_mm=[180,235],C_point_size=15,C_linewidth_pt=2.0,C_CI=0.95,
        D_each_row_independent_integer_count_axis=True,panels=panels),ensure_ascii=False,indent=2)+'\n',encoding='utf-8')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project-root',default=EV_DEFAULT)
    parser.add_argument('--review-dir',help='只用于读取第00步回传包解压后的sources目录')
    parser.add_argument('--outdir')
    parser.add_argument('--mode',choices=['all','analyze','plot'],default='all')
    parser.add_argument('--panels',choices=['all','main','context','markers','positions'],default='all')
    parser.add_argument('--check-only',action='store_true',help='只进行数据和旧结果核验，不写图/表')
    args=parser.parse_args()
    out=Path(args.outdir).absolute() if args.outdir else Path(args.project_root)/'11_3/FIG4/03_main_without_schematic_v1'
    if args.mode in ['all','analyze'] or args.check_only:
        print('[1/2] 核验114,622队列、原C六基因及BDP位置计数。',flush=True)
        data,sources=prepare(args)
        print('PASS: bacteria=27,611; PGH+=27,590; prophages=114,622; Lysin+=74,824; C n=113,275.',flush=True)
        print('PASS: D n=64,023 BDPs; positioned genes=50,194; per-group count conservation verified.',flush=True)
        if args.check_only:
            print('CHECK_ONLY: 未创建任何图或输出表。',flush=True)
            return
        write_data(out,data,sources)
    else:
        data=load_plot_data(out)
    if args.mode in ['all','plot']:
        print('[2/2] 输出整图及所选SVG组件。',flush=True)
        plot(out,data,args.panels)
    print('完成：'+str(out),flush=True)


if __name__=='__main__':
    main()
