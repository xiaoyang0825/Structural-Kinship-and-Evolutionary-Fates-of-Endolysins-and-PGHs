#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5 e/f: audit old Monte Carlo P values and recompute conditional null tails.

Uses frozen per-locus opportunities, observed counts and 95% intervals.
No forced differences, no invented P values, no MGE/annotation rerun.
"""
from __future__ import annotations
import argparse
import heapq
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import brentq
from scipy.signal import fftconvolve
from scipy.special import expit
from scipy.stats import binom
import hashlib
import json
import logging
import os
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties
from matplotlib.patches import Patch

EV = Path('/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion')
VERSION = '20_MGE_Pvalue_audit_recompute_v1'
NUMERICAL_VERSION = 'tilted_polynomial_conditional_tail_v1'
PLOT_PATCH = '20261119_conditional_tail_audit'
BACTERIA = ['Residual PGH', 'rpoB', 'rplB', 'rpsC', 'frr', 'Other bacterial CDS', 'Outside CDS cuts']
PHAGE = ['Endolysin', 'Integrase', 'TerL', 'Major head/capsid', 'Replication helicase',
         'Transcriptional repressor', 'Other PHROG function', 'Hypothetical protein',
         'Unknown protein', 'Noncoding region']
PHAGE_DISPLAY = [c for c in PHAGE if c != 'Unknown protein']
QUANT = ['null_q025_pct', 'null_q25_pct', 'null_median_pct', 'null_q75_pct', 'null_q975_pct']
OBS_QUANT = ['observed_q025_pct', 'observed_q25_pct', 'bootstrap_median_pct', 'observed_q75_pct', 'observed_q975_pct']
DENOM = {'Bacterial_IS': 907839, 'IS': 41347, 'Integron': 3339}
INK, OBSERVED, NULL_FILL = '#253640', '#4B778A', '#D1C4B5'
SVG = 'http://www.w3.org/2000/svg'
BASE_WIDTH_MM, BASE_HEIGHT_MM = 234., 80.
MAIN_WIDTH_MM, P_WIDTH_MM = 37., 17.
MAIN_XMAX = 160.  # display padding: tick/data maximum stays 100%; divider is farther right
BAR_HEIGHT, BAR_OFFSET = .30, .17
ERROR_PT, CAP_HALF_ROW, FRAME_PT = .35, .09, .5
DISPLAY_LABELS = {'Residual PGH':'Pseudo-PGH', 'rpoB':'rpoB', 'rplB':'rplB',
    'rpsC':'rpsC', 'frr':'frr', 'Other bacterial CDS':'Others',
    'Outside CDS cuts':'Noncoding region', 'Endolysin':'Pseudo-\nendolysin',
    'Integrase':'Integrase', 'TerL':'TerL', 'Major head/capsid':'Capsid',
    'Replication helicase':'Helicase', 'Transcriptional repressor':'Repressor',
    'Other PHROG function':'Others', 'Hypothetical protein':'Hypothetical',
    'Unknown protein':'Unknown protein', 'Noncoding region':'Noncoding region'}
PREPARED = {'bacterial':'01_bacterial_stats_unchanged.tsv',
    'phage':'02_phage_stats_unchanged.tsv', 'observed':'03_observed_intervals_unchanged.tsv'}

def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2,
                                    allow_nan=False) + '\n', encoding='utf-8')


def page_axes(fig, W, H, x, top, w, h, gid=None):
    ax = fig.add_axes([x / W, (H - top - h) / H, w / W, h / H])
    if gid:
        ax.set_gid(gid)
    return ax


def page_text(fig, W, H, x, y, value, **kw):
    options = dict(color=INK, fontsize=7.3, va='center')
    options.update(kw)
    return fig.text(x / W, 1 - y / H, value, **options)


def require(ok,message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):
            h.update(block)
    return h.hexdigest()


def configure_font(a):
    explicit=a.arial_font or (Path(os.environ['FIG5_ARIAL_TTF']) if os.environ.get('FIG5_ARIAL_TTF') else None)
    if explicit:
        require(explicit.is_file(),'Arial font file does not exist: '+str(explicit))
        font_manager.fontManager.addfont(str(explicit))
        require(FontProperties(fname=str(explicit)).get_name().lower()=='arial','Provided font file is not Arial')
        for pattern in ['arial*.ttf','Arial*.ttf','Arial*.otf']:
            for path in explicit.parent.glob(pattern):
                font_manager.fontManager.addfont(str(path))
    else:
        for path in [a.work/'fonts/arial.ttf',a.ev/'fonts/arial.ttf',Path('/usr/share/fonts/truetype/msttcorefonts/Arial.ttf'),
                     Path('/usr/share/fonts/truetype/msttcorefonts/arial.ttf'),Path('/mnt/c/Windows/Fonts/arial.ttf')]:
            if path.is_file():
                for item in path.parent.glob('*.ttf'):
                    if 'arial' in item.name.lower():
                        font_manager.fontManager.addfont(str(item))
    names={f.name for f in font_manager.fontManager.ttflist}
    metrics='Arial' if 'Arial' in names else 'Liberation Sans' if 'Liberation Sans' in names else 'DejaVu Sans'
    plt.rcParams.update({'font.family':metrics,'font.size':7.5,'axes.labelsize':7.1,'axes.titlesize':7.3,
        'xtick.labelsize':6.5,'ytick.labelsize':6.5,'axes.linewidth':.5,'xtick.major.width':.5,'ytick.major.width':.5,
        'xtick.major.size':2.1,'ytick.major.size':2.1,'svg.fonttype':'none','pdf.fonttype':42,
        'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white','savefig.bbox':None})
    info={'svg_text_family':'Arial','preview_metric_family':metrics,'native_Arial_available':metrics=='Arial',
          'normal_font_file':font_manager.findfont(FontProperties(family=metrics))}
    return info


def apply_text_font(fig,info):
    # Layout metrics use actual Arial when installed; a local substitute is
    # used only for PNG/PDF previews otherwise. Editable SVG always names Arial.
    fig.canvas.draw()
    cache={}
    for t in fig.findobj(match=matplotlib.text.Text):
        if not t.get_text().strip():
            continue
        fp=t.get_fontproperties().copy()
        key=(str(fp.get_weight()),fp.get_style())
        if key not in cache:
            cache[key]=font_manager.findfont(FontProperties(family=info['preview_metric_family'],weight=fp.get_weight(),style=fp.get_style()))
        fp.set_family('Arial')
        fp.set_file(cache[key])
        t.set_fontproperties(fp)
    fit_gene_labels(fig)


def fit_gene_labels(fig):
    """Wrap long row labels inside their reserved column using the actual font."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    padding = .5 / 25.4 * fig.dpi
    for ax in fig.axes:
        if not (ax.get_gid() or '').endswith('_genes'):
            continue
        for text in ax.texts:
            if not text.get_visible() or not text.get_text().strip():
                continue
            anchor = text.get_transform().transform(text.get_position())[0]
            available = anchor - ax.bbox.x0 - padding
            require(available > 0, 'No reserved width for gene labels.')
            prop = text.get_fontproperties()
            def width(value):
                return renderer.get_text_width_height_descent(value, prop, ismath=False)[0]
            lines = []
            original_lines = text.get_text().split('\n')
            if any(width(value) > available for value in original_lines):
                # Reflow existing manual breaks as well, avoiding unnecessary third lines.
                original_lines = [' '.join(text.get_text().split())]
            for original in original_lines:
                if width(original) <= available:
                    lines.append(original)
                    continue
                current = ''
                for word in original.split():
                    candidate = (current + ' ' + word).strip()
                    if current and width(candidate) > available:
                        lines.append(current)
                        current = word
                    else:
                        current = candidate
                lines.append(current)
            text.set_text('\n'.join(lines))
    fig.canvas.draw()


def force_arial_svg(path):
    ET.register_namespace('',SVG)
    ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
    tree=ET.parse(path)
    root=tree.getroot()
    count=0
    for node in root.iter():
        if node.tag in ['{'+SVG+'}text','{'+SVG+'}tspan']:
            style=node.get('style','').strip().rstrip(';')
            node.set('style',style+'; font-family: Arial')
            node.set('font-family','Arial')
            count+=1
    require(count>0,'SVG does not contain editable text')
    tree.write(path,encoding='utf-8',xml_declaration=True)
    return count


def table(path, frame):
    kw = {'compression': {'method': 'gzip', 'mtime': 0}} if str(path).endswith('.gz') else {}
    frame.to_csv(path, sep='\t', index=False, **kw)


def choose(explicit, paths, label):
    if explicit:
        require(explicit.is_file(), 'Missing ' + label + ': ' + str(explicit))
        return explicit.resolve()
    result = next((p.resolve() for p in paths if p.is_file()), None)
    require(result is not None, 'Cannot find ' + label + '. See --help for the corresponding path override.')
    return result


def validate_stats(bs, ps):
    require(len(bs) == 7 and set(bs.category) == set(BACTERIA) and not bs.category.duplicated().any(),
            'Need the seven original bacterial tests.')
    require(len(ps) == 20 and not ps.duplicated(['MGE_type', 'category']).any()
            and set(zip(ps.MGE_type, ps.category)) == {(t,c) for t in ['IS','Integron'] for c in PHAGE},
            'Need the original 20 prophage tests.')
    for typ, frame in [('Bacterial_IS', bs), ('IS', ps.loc[ps.MGE_type.eq('IS')]),
                       ('Integron', ps.loc[ps.MGE_type.eq('Integron')])]:
        denfield = 'n_IS_events' if typ == 'Bacterial_IS' else 'n_loci'
        obsfield = 'observed_IS_events' if typ == 'Bacterial_IS' else 'observed_loci'
        require(frame[denfield].eq(DENOM[typ]).all(),
            'Wrong cohort for {}. This revision preserves the screenshot denominators: {}. '
            'Do not substitute residual-positive v11/v12 tests.'.format(typ, DENOM[typ]))
        require(frame.p_adjusted_BH.between(0, 1, inclusive='right').all(), 'Invalid adjusted P.')
        q = frame[QUANT].to_numpy(float)
        require(np.isfinite(q).all() and ((q >= 0) & (q <= 100)).all()
                and (np.diff(q, axis=1) >= -1e-9).all(), 'Invalid original null quantiles.')
        require(np.allclose(frame.observed_pct, 100 * frame[obsfield] / frame[denfield], atol=1e-10),
                'Original observed counts and percentages disagree.')


def model_rows(bs, ps):
    return {'Bacterial_IS': bs.set_index('category').loc[BACTERIA],
            'IS': ps.loc[ps.MGE_type.eq('IS')].set_index('category').loc[PHAGE],
            'Integron': ps.loc[ps.MGE_type.eq('Integron')].set_index('category').loc[PHAGE]}


def normalize_observed(frame, models):
    frame = frame.copy()
    if 'type' not in frame and 'MGE_type' in frame:
        frame = frame.rename(columns={'MGE_type': 'type'})
    require('type' in frame and len(frame) == 27 and not frame.duplicated(['type','category']).any(),
            'Need all 27 existing observation intervals.')
    if 'observed_CI025_pct' not in frame and 'observed_q025_pct' in frame:
        frame['observed_CI025_pct'] = frame.observed_q025_pct
        frame['observed_CI975_pct'] = frame.observed_q975_pct
    result = []
    for typ, rows in models.items():
        sub = frame.loc[frame['type'].eq(typ)].set_index('category')
        require(set(sub.index) == set(rows.index), 'Observed interval categories differ: ' + typ)
        for cat, r in rows.iterrows():
            o = sub.loc[cat]
            require(np.isclose(float(o.observed_pct), float(r.observed_pct), atol=1e-10, rtol=0),
                    'Observed interval belongs to a different cohort: ' + typ + '/' + cat)
            lo, hi = float(o.observed_CI025_pct), float(o.observed_CI975_pct)
            require(np.isfinite([lo,hi]).all() and 0 <= lo <= hi <= 100, 'Invalid observed interval.')
            out = {'type': typ, 'category': cat, 'observed_pct': float(o.observed_pct),
                   'observed_CI025_pct': lo, 'observed_CI975_pct': hi, 'has_IQR': 0}
            if all(key in o.index and pd.notna(o[key]) for key in OBS_QUANT):
                q = o[OBS_QUANT].to_numpy(float)
                require(np.isfinite(q).all() and (np.diff(q) >= -1e-9).all()
                        and 0 <= q[0] <= q[-1] <= 100, 'Invalid observed bootstrap quantiles.')
                out.update(dict(zip(OBS_QUANT, q)))
                out['has_IQR'] = 1
            result.append(out)
    return pd.DataFrame(result)


def completed_hash_check(directory, path):
    """Validate an existing completion/preparation hash when it was recorded."""
    complete = directory / '00_COMPLETE.json'
    require(complete.is_file(), 'Source figure is incomplete: ' + str(directory))
    marker = json.loads(complete.read_text())
    require(marker.get('status') == 'COMPLETE', 'Source figure is incomplete: ' + str(directory))
    relative = str(path.relative_to(directory))
    expected = marker.get('output_sha256', {}).get(relative)
    if expected:
        require(sha(path) == expected, 'Completed source table changed: ' + str(path))


def load_stats(a):
    directories = ([a.source_dir] if a.source_dir else []) + [a.work / name for name in [
        '17_MGE_three_panels_errorbars_v2', '13_MGE_geneP_context_bars_v1', '10_result_priority_compact_v3',
        '09_compact_table_paired_boxes_v2', '08_CF_GH_shared_schematic_bars_v1',
        '05_coverage_peaks_v5', '04_Adobe_layout_Arial_v4']]
    selected = bp = pp = None
    schemes = [('01_bacterial_stats_unchanged.tsv', '02_phage_stats_unchanged.tsv'),
               ('04_bacterial_7_tests_unchanged.tsv', '03_phage_20_tests_unchanged.tsv')]
    for directory in dict.fromkeys(directories):
        if not directory or directory.resolve() == a.outdir:
            continue
        for bname, pname in schemes:
            b, p = directory / 'tables' / bname, directory / 'tables' / pname
            if b.is_file() and p.is_file():
                completed_hash_check(directory, b)
                completed_hash_check(directory, p)
                bp, pp, selected = b, p, directory
                break
        if selected:
            break
        if a.source_dir and directory == a.source_dir:
            raise ValueError('Explicit --source-dir lacks the completed original 7+20 tests.')
    if bp is None:
        bp = a.ev / '10_19/16_bacterial_IS_full_RefSeq/reports/01_IS_comparison.tsv'
        pp = choose(None, [a.ev / '10_19/09_phage_MGE_figures/12_relative_reference_style/10_self_null_summary.tsv',
                          a.ev / '10_19/09_phage_MGE_figures/reports/10_self_null_summary.tsv'], 'original prophage tests')
        require(bp.is_file(), 'Missing original bacterial summary: ' + str(bp))
    bs, ps = pd.read_csv(bp, sep='\t'), pd.read_csv(pp, sep='\t')
    validate_stats(bs, ps)
    sources = {'bacterial_stats': {'path': str(bp), 'sha256': sha(bp)},
               'phage_stats': {'path': str(pp), 'sha256': sha(pp)},
               'source_dir': str(selected) if selected else None}
    return bs, ps, selected, directories, sources


def load_observed(a, selected, directories, models):
    candidates = [a.observed_intervals] if a.observed_intervals else []
    names = ['03_observed_intervals_unchanged.tsv', '03_original_observed_interval_source.tsv',
             '06_original_observed_interval_source.tsv', '06_observed_bootstrap_box_quantiles.tsv',
             '06_observed_intervals_for_bars.tsv', '06_observed_bootstrap_intervals.tsv']
    for directory in [selected] + directories + [a.outdir]:
        if directory:
            candidates += [directory / 'tables' / name for name in names]
    rejected = []
    for path in dict.fromkeys(candidates):
        if not path or not path.is_file():
            continue
        try:
            if (path.parent.parent / '00_COMPLETE.json').is_file():
                completed_hash_check(path.parent.parent, path)
            normalized = normalize_observed(pd.read_csv(path, sep='\t'), models)
        except (ValueError, KeyError, TypeError) as error:
            if a.observed_intervals:
                raise
            rejected.append({'path': str(path), 'reason': str(error)})
            continue
        return normalized, {'path': str(path), 'sha256': sha(path), 'rejected_candidates': rejected}
    raise ValueError('Matching original observed confidence intervals are required. Use '
        '--observed-intervals /absolute/path/to/03_observed_intervals_unchanged.tsv '
        'or the original 06_observed_* table. No intervals are synthesized or resampled.')


def frame(ax, p_column=False):
    ax.grid(False)
    ax.tick_params(direction='out', top=False, right=False, length=2., width=FRAME_PT, pad=2.)
    for name, spine in ax.spines.items():
        # Draw the divider as the P-axis left spine, after its white background.
        # Otherwise that background clips half of the main-axis right spine.
        spine.set_visible(not (not p_column and name == 'right'))
        spine.set_linewidth(FRAME_PT)
        spine.set_color('#000000')


def p_label(value):
    return 'P = {:.1e}'.format(float(value))


def interval_only(ax, y, lo, hi, gid):
    """Exact original 95% interval and end caps; no IQR box or center marker."""
    lo, hi = float(lo), float(hi)
    require(np.isfinite([lo, hi]).all() and 0 <= lo <= hi <= 100, 'Invalid uncertainty limits.')
    line, = ax.plot([lo, hi], [y, y], color='#000000', linewidth=ERROR_PT,
                    solid_capstyle='butt', zorder=4)
    line.set_gid(gid + '_whisker')
    for number, endpoint in enumerate(np.unique([lo, hi])):
        cap, = ax.plot([endpoint, endpoint], [y - CAP_HALF_ROW, y + CAP_HALF_ROW],
            color='#000000', linewidth=ERROR_PT, solid_capstyle='butt', zorder=4)
        cap.set_gid(gid + '_cap_' + str(number))


def displayed_categories(typ):
    return BACTERIA if typ == 'Bacterial_IS' else PHAGE_DISPLAY


def draw_model(fig, a, typ, label_left, label_width, main_left, show_labels, models, observed):
    W, H = a.width_mm, a.height_mm
    scale_x, scale_y = W / BASE_WIDTH_MM, H / BASE_HEIGHT_MM
    top, height = 13.5 * scale_y, 53. * scale_y
    mainx, mainwidth, pwidth = main_left * scale_x, MAIN_WIDTH_MM * scale_x, P_WIDTH_MM * scale_x
    cats = displayed_categories(typ)
    rows = models[typ]
    ob = observed.loc[observed['type'].eq(typ)].set_index('category')
    labelax = page_axes(fig, W, H, label_left * scale_x, top, label_width * scale_x, height, typ + '_genes')
    ax = page_axes(fig, W, H, mainx, top, mainwidth, height, typ + '_association')
    px = page_axes(fig, W, H, mainx + mainwidth, top, pwidth, height, typ + '_P_column')
    for item in [labelax, ax, px]:
        item.set_ylim(len(cats) - .5, -.5)
        item.set_yticks([])
    labelax.set_xlim(0, 1)
    labelax.axis('off')
    # Retain the original asinh(percent/0.12) display; only the empty right margin changes.
    ax.set_xscale('function', functions=(lambda x: np.arcsinh(np.asarray(x) / .12),
                                        lambda x: .12 * np.sinh(np.asarray(x))))
    ax.set_xlim(0, MAIN_XMAX)
    ax.set_xticks([0, .1, 1, 10, 100])
    ax.set_xticklabels(['0', '0.1', '1', '10', '100'], fontsize=a.font_size - 1.)
    ax.set_xlabel('Associated integron loci (%)' if typ == 'Integron' else 'Associated IS loci (%)',
                  fontsize=a.font_size - .6, labelpad=3.)
    frame(ax)
    px.set_xlim(0, 1)
    px.set_xticks([])
    frame(px, p_column=True)
    px.text(.5, 1.018, 'Adjusted P', transform=px.transAxes, ha='center', va='bottom',
            fontsize=a.font_size - .7, color=INK)
    title = {'Bacterial_IS': 'Bacterial IS loci', 'IS': 'Prophage IS loci',
             'Integron': 'Prophage integron loci'}[typ]
    page_text(fig, W, H, mainx + mainwidth / 2., 10.8 * scale_y,
        title + '\n(n = {:,})'.format(DENOM[typ]), ha='center', va='bottom',
        fontsize=a.font_size + .2, linespacing=1.07)
    for j, cat in enumerate(cats):
        r, o = rows.loc[cat], ob.loc[cat]
        if show_labels:
            color = '#519E8A' if cat == 'Residual PGH' else '#8653A0' if cat == 'Endolysin' else INK
            t = labelax.text(.985, j, DISPLAY_LABELS[cat], ha='right', va='center',
                fontsize=a.font_size, linespacing=1.04, color=color,
                fontstyle='italic' if cat in ['rpoB', 'rplB', 'rpsC', 'frr'] else 'normal')
            t.set_gid(typ + '_gene_' + str(j))
        t = px.text(.5, j, str(r.p_display), ha='center', va='center',
                    fontsize=a.font_size - .9, color=INK)
        t.set_gid(typ + '_P_' + str(j))
        for offset, value, fill, tag, lo, hi in [
            (-BAR_OFFSET, float(r.observed_pct), OBSERVED, 'observed', o.observed_CI025_pct, o.observed_CI975_pct),
            ( BAR_OFFSET, float(r.null_median_pct), NULL_FILL, 'null', r.null_q025_pct, r.null_q975_pct)]:
            y = j + offset
            bar = ax.barh(y, value, height=BAR_HEIGHT, facecolor=fill,
                          edgecolor='none', linewidth=0, zorder=2)[0]
            bar.set_gid(typ + '_' + tag + '_bar_' + str(j))
            interval_only(ax, y, lo, hi, typ + '_' + tag + '_' + str(j))
            if value == 0:
                t = ax.annotate('0', xy=(0, y), xytext=(3.5, 0), textcoords='offset points',
                    ha='left', va='center', fontsize=a.font_size - 1.6, color=INK)
                t.set_gid(typ + '_' + tag + '_zero_' + str(j))
    return ax, px, labelax


def build_figure(bs, ps, observed, a):
    W, H = a.width_mm, a.height_mm
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    models = model_rows(bs, ps)
    for typ, left, labelwidth, mainx, labels in [
        ('Bacterial_IS', 1.5, 21.5, 25., True),
        ('IS', 82.5, 24.5, 109., True),
        ('Integron', 172., 1., 175., False)]:
        draw_model(fig, a, typ, left, labelwidth, mainx, labels, models, observed)
    sx, sy = W / BASE_WIDTH_MM, H / BASE_HEIGHT_MM
    page_text(fig, W, H, .7 * sx, 3. * sy, 'e', fontsize=a.font_size + 3.2)
    page_text(fig, W, H, 82. * sx, 3. * sy, 'f', fontsize=a.font_size + 3.2)
    handles = [Patch(facecolor=OBSERVED, edgecolor='none', label='Observed'),
               Patch(facecolor=NULL_FILL, edgecolor='none', label='Null test')]
    bacterial = next(ax for ax in fig.axes if ax.get_gid() == 'Bacterial_IS_association')
    bacterial.legend(handles=handles, loc='upper right', frameon=False,
        fontsize=a.font_size - 1.5, handlelength=1.4, handletextpad=.45, borderaxespad=.35)
    return fig


def verify_figure(fig, bs, ps, observed, a):
    models = model_rows(bs, ps)
    obs = observed.set_index(['type', 'category'])
    axes = {ax.get_gid(): ax for ax in fig.axes if ax.get_gid()}
    require(not any('context' in gid for gid in axes), 'Insertion-position axes remain.')
    total_bars = 0
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for typ in ['Bacterial_IS', 'IS', 'Integron']:
        ax, px = axes[typ + '_association'], axes[typ + '_P_column']
        labelax = axes[typ + '_genes']
        for text in labelax.texts:
            box = text.get_window_extent(renderer)
            require(box.x0 >= labelax.bbox.x0 - .7 and box.x1 <= labelax.bbox.x1 + .7,
                    'A gene label exceeds its reserved column: ' + text.get_text())
        require(np.allclose(ax.get_xlim(), [0, MAIN_XMAX]), 'Changed display padding.')
        require(ax.transData.transform((100, 0))[0] < ax.bbox.x1 - 1., 'Divider touches 100% data.')
        require(np.allclose(ax.get_position().y0, px.get_position().y0)
                and np.allclose(ax.get_position().y1, px.get_position().y1)
                and np.isclose(ax.get_position().x1, px.get_position().x0), 'P column is not attached.')
        for plot in [ax, px]:
            for spine in plot.spines.values():
                if spine.get_visible():
                    require(spine.get_linewidth() == FRAME_PT and spine.get_edgecolor() == (0., 0., 0., 1.),
                            'A visible frame is not pure black 0.5 pt.')
        bars = {p.get_gid(): p for p in ax.patches}
        lines = {l.get_gid(): l for l in ax.lines}
        cats = displayed_categories(typ)
        require(len(bars) == 2 * len(cats), 'Extra box or missing bar.')
        require(not any('IQR' in str(gid) for gid in bars), 'An IQR box remains.')
        for j, cat in enumerate(cats):
            r, o = models[typ].loc[cat], obs.loc[typ, cat]
            for tag, point, lo, hi in [('observed', r.observed_pct, o.observed_CI025_pct, o.observed_CI975_pct),
                                       ('null', r.null_median_pct, r.null_q025_pct, r.null_q975_pct)]:
                bar = bars[typ + '_' + tag + '_bar_' + str(j)]
                require(bar.get_width() == float(point) and np.isclose(bar.get_height(), BAR_HEIGHT, rtol=0, atol=1e-12)
                        and bar.get_linewidth() == 0, 'A frozen point estimate or bar style changed.')
                whisker = lines[typ + '_' + tag + '_' + str(j) + '_whisker']
                require(np.array_equal(whisker.get_xdata(), [float(lo), float(hi)]),
                        'Original 95% limits were changed or truncated.')
                require(whisker.get_linewidth() == ERROR_PT and whisker.get_color() == '#000000',
                        'Whisker style differs.')
            text = next(t for t in px.texts if t.get_gid() == typ + '_P_' + str(j))
            require(text.get_text() == str(r.p_display), 'Changed P value/rounding.')
            box = text.get_window_extent(renderer)
            require(box.x0 >= px.bbox.x0 and box.x1 <= px.bbox.x1, 'P text exceeds its column.')
        total_bars += len(bars)
    require(total_bars == 50, 'Need 7+9+9 pairs of bars.')
    require(not any('Unknown protein' in t.get_text() for t in fig.findobj(match=matplotlib.text.Text)),
            'Unknown protein remains on the figure.')
    ww, hh = fig.get_size_inches() * fig.dpi
    outside = []
    for text in fig.findobj(match=matplotlib.text.Text):
        if text.get_visible() and text.get_text().strip():
            box = text.get_window_extent(renderer)
            if np.isfinite(box.extents).all() and (box.x0 < -.7 or box.y0 < -.7 or box.x1 > ww + .7 or box.y1 > hh + .7):
                outside.append(text.get_text())
    require(not outside, 'Text exceeds the canvas: ' + repr(outside))


METHODS = '图5 e/f｜原MGE关联检验P值审计与条件零模型尾概率重算。\n原始统计表已经存在大量重复值：细菌7项均为4999轮下最小原始P=1/5000=0.0002；噬菌体17项均为双侧最小原始P=2/5000=0.0004，20项BH后为0.00047058823529411766。相同P可由有限Monte Carlo分辨率及BH的单调化正常产生，不能人为打破相同值。审计逐项独立复算原BH；细菌从原概率直方图按原随机种子重放旧模拟；噬菌体在原12_null_draws.tsv.gz可用时，逐项复算旧双侧P及分位数。不把显示舍入值作为原始数据。\n新P使用原条件零模型的概率生成函数：每一MGE位点的相应类别命中为具有原机会概率p_i的Bernoulli变量，类别总命中数S是它们的独立和。保持原每位点长度、可用背景及原几何规则产生的p_i，不重新检测MGE、注释或搜索同源序列。采用指数倾斜将所需尾部移到分布中心，以直接/FFT卷积生成完整Poisson-binomial概率多项式，再在对数域还原离散尾概率。每个非平凡小尾部另用第二个倾斜参数独立计算并检查一致性。不以正态Z、普通二项或Poisson近似替代异质位点概率。\n细菌机会概率仍来自原每IS 512次合法位置抽样及其分组直方图；本次计算对这些原冻结概率是条件性的，不消除这层空间采样误差，也不声称取得精确空间枚举P。原噬菌体概率来自既有逐位点表。读取所有原记录后必须复现907,839/41,347/3,339的分母与逐类别观察计数；原噬菌体概率总和还必须匹配旧零模型的精确期望，细菌期望须处于旧Monte Carlo均值的合理抽样误差范围。若概率缓存缺失、不匹配、观测超出冻结抽样概率的支持范围或数值校验失败，保留诊断并停止，绝不根据截图、效应大小或期望差异制造P。\n双侧定义保留原各模型的规则：细菌为偏离零模型均值的绝对差尾概率，此处以机会概率给出的解析期望替代有Monte Carlo误差的旧均值；原噬菌体为2×min[P(S≤s_obs),P(S≥s_obs)]并截至1。两种双侧定义在非对称分布下不等同，结果表明确记录各自规则。\nBH仍分别使用细菌7项和原噬菌体完整20项，隐藏于图中的Unknown protein两项继续参与20项校正。原比例、观测bootstrap 95%区间及原随机中位数和2.5%–97.5%范围原样作图；仅P栏使用新计算值。P的尾数保留一位小数，完整log(P)、log10(P)、旧新P和数值一致性检查保存于08_recomputed_conditional_P.tsv。对数域可显示低于浮点直接P表示范围的值，不把它们截成0，不承诺所有校正P都不同。\n图中Pseudo-PGH/Pseudo-endolysin沿用用户显示名，不重新判定假基因。原Endolysin统计类别仍包括原规则中的PHROG endolysin启动子候选，不因图中简称而改变集合。e为细菌IS，f为原噬菌体IS和整合子。所有外框及P分隔线为纯黑0.5 pt；误差线0.35 pt，无IQR箱体，100%右侧仍留空。绘图可在完成计算后用--stage plot从校验缓存快速重绘；默认--stage all完成审计、机会概率核对、尾概率计算和出图。--stage audit只审计旧表，不宣称产生新P。\n方法参考：Phipson & Smyth (2010), DOI:10.2202/1544-6115.1585；Peres, Lee & Keich, Exactly computing the tail of the Poisson-Binomial Distribution, https://arxiv.org/abs/2004.07429。本脚本为上述数值思想的独立实现，不依赖其R包。SVG为原生可编辑Arial文字。\n'


def write_audits(a, bs, ps, observed, fig):
    models = model_rows(bs, ps)
    ob = observed.set_index(['type', 'category'])
    names, intervals = [], []
    axes = {ax.get_gid(): ax for ax in fig.axes if ax.get_gid()}
    for typ, rows in models.items():
        cats = displayed_categories(typ)
        ax = axes[typ + '_association']
        for cat, r in rows.iterrows():
            names.append({'type': typ, 'original_category': cat, 'display_label': DISPLAY_LABELS[cat],
                'displayed': int(cat in cats), 'p_adjusted_BH_full_precision': float(r.p_adjusted_BH),
                'display_P': str(r.p_display) if cat in cats else '',
                'BH_recomputed': 0})
            o = ob.loc[typ, cat]
            for kind, point, lo, hi in [
                ('observed_95CI', r.observed_pct, o.observed_CI025_pct, o.observed_CI975_pct),
                ('null_95range', r.null_median_pct, r.null_q025_pct, r.null_q975_pct)]:
                x = ax.transData.transform([[float(lo), 0.], [float(hi), 0.]])[:, 0]
                width_mm = abs(x[1] - x[0]) / fig.dpi * 25.4
                intervals.append({'type': typ, 'category': cat, 'displayed': int(cat in cats),
                    'kind': kind, 'point_pct': float(point), 'lower_pct': float(lo), 'upper_pct': float(hi),
                    'interval_width_percentage_points': float(hi) - float(lo),
                    'render_width_mm': float(width_mm), 'render_width_pixels_at_output_dpi': float(width_mm / 25.4 * a.dpi),
                    'interval_widened_or_truncated': 0})
    table(a.outdir / 'tables/06_label_map_and_P.tsv', pd.DataFrame(names))
    table(a.outdir / 'tables/07_interval_render_audit.tsv', pd.DataFrame(intervals))


def bh_log(logp):
    """BH in log space: retain the entire original family, including hidden rows."""
    logp = np.asarray(logp, float)
    require(np.isfinite(logp).all() and (logp <= 1e-12).all(), 'Invalid log P.')
    order = np.argsort(logp, kind='stable')
    value = logp[order] + np.log(len(logp)) - np.log(np.arange(1, len(logp) + 1))
    adjusted = np.minimum(0., np.minimum.accumulate(value[::-1])[::-1])
    result = np.empty_like(adjusted); result[order] = adjusted
    return result


def log_p_label(value):
    require(np.isfinite(value) and value <= 1e-8, 'Unresolved/invalid log P cannot be plotted.')
    if value >= 0:
        return 'P = 1.0e+00'
    power = int(np.floor(value / np.log(10.)))
    mantissa = 10. ** (value / np.log(10.) - power)
    if round(mantissa, 1) >= 10.:
        mantissa = 1.; power += 1
    return 'P = {:.1f}e{:+03d}'.format(mantissa, power)


def log_one_minus_exp(value):
    require(value <= 1e-10, 'Invalid logarithmic complement.')
    if value >= 0:
        return -np.inf
    return float(np.log(-np.expm1(value)) if value > -np.log(2.) else np.log1p(-np.exp(value)))


def tilted_pmf(probability, counts):
    """Full probability-generating polynomial, without normal or Poisson approximations."""
    components = []
    if len(probability) <= 2048:
        for q, number in zip(probability, counts):
            n = int(number)
            if n == 1:
                part = np.array([1. - q, q])
            else:
                part = binom.pmf(np.arange(n + 1), n, q)
            mass = float(part.sum())
            require(np.isfinite(mass) and abs(mass - 1.) < 2e-6, 'Binomial component lost probability mass.')
            components.append(part / mass)
    else:
        require(int(counts.sum()) <= 150000, 'Unexpected large ungrouped opportunity vector.')
        values = np.repeat(probability, counts)
        block = 128; number = int(np.ceil(len(values) / block))
        padded = np.zeros(number * block); padded[:len(values)] = values
        padded = padded.reshape(number, block)
        dp = np.zeros((number, block + 1)); dp[:, 0] = 1.
        for j in range(block):
            q = padded[:, j, None]
            dp[:, 1:j + 2] = dp[:, :j + 1] * q + dp[:, 1:j + 2] * (1. - q)
            dp[:, 0] *= 1. - padded[:, j]
        for j in range(number):
            size = min(block, len(values) - j * block)
            part = dp[j, :size + 1].copy(); part /= part.sum()
            components.append(part)
    if not components:
        return np.array([1.])
    heap = [(len(part), i, part) for i, part in enumerate(components)]
    heapq.heapify(heap); serial = len(heap)
    while len(heap) > 1:
        _, _, left = heapq.heappop(heap); _, _, right = heapq.heappop(heap)
        part = np.convolve(left, right) if len(left) * len(right) <= 16384 else fftconvolve(left, right)
        negative = float(-part[part < 0].sum())
        require(negative < 2e-9 and np.isfinite(part).all(), 'Unstable polynomial convolution.')
        part = np.maximum(part, 0.); mass = float(part.sum())
        require(abs(mass - 1.) < 2e-7, 'Convolution lost probability mass.')
        part /= mass
        heapq.heappush(heap, (len(part), serial, part)); serial += 1
    result = heap[0][2]
    require(len(result) == int(counts.sum()) + 1, 'Probability support length changed.')
    return result


def small_logcdf(probability, counts, k, diagnostics):
    """Exponentially tilt a lower tail onto the distribution's numerical center."""
    k = int(k); n = int(counts.sum())
    if k < 0:
        return -np.inf
    if k >= n:
        return 0.
    if k == 0:
        return float(np.dot(counts, np.log1p(-probability)))
    mean = float(np.dot(counts, probability))
    require(k < mean, 'The small-tail kernel requires a threshold below its mean.')
    odds = np.log(probability) - np.log1p(-probability)
    def centered(theta):
        return float(np.dot(counts, expit(odds + theta)) - k)
    lower = -1.
    while centered(lower) > 0:
        lower *= 2.
        require(lower > -4096, 'Failed to bracket exponential tilt.')
    theta = float(brentq(centered, lower, 0., xtol=1e-12))
    base = np.logaddexp(np.log1p(-probability), np.log(probability))
    def evaluate(t):
        q = expit(odds + t)
        pmf = tilted_pmf(q, counts)
        # t <= 0; all weights in this lower-tail sum are <= 1.
        index = np.arange(k + 1, dtype=float)
        scaled = float(np.dot(pmf[:k + 1], np.exp(-t * (index - k))))
        require(scaled > 0 and np.isfinite(scaled), 'Tilted tail underflowed.')
        cumulant = np.sum(counts.astype(np.longdouble) * (
            np.logaddexp(np.log1p(-probability), np.log(probability) + t) - base).astype(np.longdouble))
        return float(cumulant - np.longdouble(t) * k + np.log(scaled))
    value = evaluate(theta)
    tilted = expit(odds + theta)
    variance = float(np.dot(counts, tilted * (1. - tilted)))
    alternative = evaluate(theta - .25 / max(1., np.sqrt(variance)))
    error = abs(value - alternative)
    require(error < 2e-6, 'Independent-tilt numerical check failed: ' + str(error))
    diagnostics.append({'threshold': k, 'variable_n': n, 'theta': theta,
                        'log_tail': value, 'alternative_tilt_log_difference': error})
    return min(0., value)


def conditional_logp(probability, counts, observed, rule):
    p = np.asarray(probability, float); counts = np.asarray(counts, np.int64)
    require(p.shape == counts.shape and np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all()
            and (counts >= 0).all(), 'Invalid original opportunity probabilities.')
    fixed = int(counts[p == 1].sum()); total = int(counts.sum())
    keep = (p > 0) & (p < 1) & (counts > 0)
    p, c = p[keep], counts[keep]
    n = int(c.sum()); obs = int(observed) - fixed; diagnostics = []
    require(0 <= obs <= n,
        'Observed count is outside the frozen probability support. The sampled placement grid '
        'requires investigation/refinement; do not turn this into an artificial finite P.')
    mean = fixed + float(np.dot(c, p)); variance = float(np.dot(c, p * (1. - p)))
    if n == 0:
        return 0., mean, variance, diagnostics
    def cdf(k, q):
        k = int(k)
        if k < 0: return -np.inf
        if k >= n: return 0.
        if k == 0: return float(np.dot(c, np.log1p(-q)))
        if k < float(np.dot(c, q)):
            return small_logcdf(q, c, k, diagnostics)
        opposite = small_logcdf(1. - q, c, n - k - 1, diagnostics)
        return log_one_minus_exp(opposite)
    if rule == 'doubled_min_tail':
        value = min(0., np.log(2.) + min(cdf(obs, p), cdf(n - obs, 1. - p)))
    else:
        require(rule == 'absolute_deviation', 'Unknown original two-sided rule.')
        random_mean = mean - fixed
        if abs(obs - random_mean) < 1e-10:
            value = 0.
        else:
            lo = obs if obs < random_mean else int(np.floor(2 * random_mean - obs + 1e-10))
            hi = obs if obs > random_mean else int(np.ceil(2 * random_mean - obs - 1e-10))
            value = 0. if lo >= hi else min(0., float(np.logaddexp(cdf(lo, p), cdf(n - hi, 1. - p))))
    require(np.isfinite(value), 'Tail probability is unresolved; no replacement P will be published.')
    return value, mean, variance, diagnostics


def mathematical_self_test():
    from itertools import product
    p = np.array([.03, .17, .42, .71, .88, .94])
    pmf = np.zeros(len(p) + 1)
    for bits in product([0, 1], repeat=len(p)):
        pmf[sum(bits)] += np.prod(np.where(np.array(bits), p, 1. - p))
    for x in range(len(p) + 1):
        expected = min(1., 2 * min(pmf[:x + 1].sum(), pmf[x:].sum()))
        value, _, _, _ = conditional_logp(p, np.ones(len(p), int), x, 'doubled_min_tail')
        require(np.isclose(np.exp(value), expected, rtol=2e-9, atol=2e-12), 'Enumeration check failed.')
        mean = p.sum()
        mask = np.abs(np.arange(len(p) + 1) - mean) >= abs(x - mean) - 1e-10
        value, _, _, _ = conditional_logp(p, np.ones(len(p), int), x, 'absolute_deviation')
        require(np.isclose(np.exp(value), pmf[mask].sum(), rtol=2e-9, atol=2e-12), 'Absolute-tail enumeration check failed.')
    for x in [1, 30, 150, 500, 999]:
        reference = min(0., np.log(2.) + min(binom.logcdf(x, 1000, .3), binom.logsf(x - 1, 1000, .3)))
        value, _, _, _ = conditional_logp(np.array([.3]), np.array([1000]), x, 'doubled_min_tail')
        if np.isfinite(reference):
            require(np.isclose(value, reference, atol=2e-7), 'Binomial reference check failed.')
    value, _, _, _ = conditional_logp(np.array([.9]), np.array([10000]), 1, 'doubled_min_tail')
    reference = np.log(2.) + 10000 * np.log(.1) + np.log1p(10000 * .9 / .1)
    require(abs(value - reference) < 2e-7, 'Extreme log-tail check failed.')
    require('e-' in log_p_label(value) and 'P = 0' not in log_p_label(value), 'Small-P formatter underflow.')
    require(np.allclose(np.exp(bh_log(np.log([.01, .01, .2]))), [.015, .015, .2]), 'BH tie handling failed.')
    return {'status': 'PASS', 'enumeration': True, 'binomial_reference': True,
            'extreme_tail_below_float_range': True, 'legitimate_BH_ties_preserved': True}


def legacy_p_audit(bs, ps):
    rows = []
    for family, frame, rawkey, multiplier in [('Bacteria_7', bs, 'p_raw', 1.), ('Phage_20', ps, 'p_two_sided_raw', 2.)]:
        raw = frame[rawkey].to_numpy(float)
        adjusted = np.exp(bh_log(np.log(raw)))
        require(np.allclose(adjusted, frame.p_adjusted_BH, rtol=1e-11, atol=1e-14),
                'Stored BH values cannot be reproduced: ' + family)
        for (_, row), q in zip(frame.iterrows(), adjusted):
            floor = multiplier / (int(row.n_permutations) + 1)
            rows.append({'family': family, 'type': 'Bacterial_IS' if family == 'Bacteria_7' else row.MGE_type,
                'category': row.category, 'old_raw_P': float(row[rawkey]), 'old_adjusted_P': float(row.p_adjusted_BH),
                'BH_reproduced': 1, 'permutations': int(row.n_permutations), 'raw_MC_floor': floor,
                'raw_at_MC_floor': int(np.isclose(float(row[rawkey]), floor, rtol=0, atol=1e-14)),
                'displayed_in_figure': int(row.category != 'Unknown protein'),
                'two_sided_rule': 'absolute_deviation_about_null_mean' if family == 'Bacteria_7' else 'doubled_min_tail'})
    return pd.DataFrame(rows)

def load_bacterial_histogram(a, bs):
    root = a.bacterial_cache_root or a.ev / '10_19/16_bacterial_IS_full_RefSeq'
    included = root / 'reports/02_included_genomes.tsv'
    require(included.is_file(), 'Missing original bacterial included-genome table: ' + str(included))
    inc = pd.read_csv(included, sep='\t', dtype={'GCF': str})
    samples = int(bs.opportunity_samples_per_IS.iloc[0])
    require(bs.opportunity_samples_per_IS.eq(samples).all(), 'Mixed bacterial opportunity grids.')
    signature = {'included_sha256': sha(included), 'statistics_sha256': hashlib.sha256(
        bs.to_csv(sep='\t', index=False).encode()).hexdigest(), 'cache_root': str(root.resolve()), 'samples': samples}
    cache = a.outdir / 'cache/01_bacterial_histogram.npz'
    if cache.is_file() and not a.refresh_opportunities:
        with np.load(cache, allow_pickle=False) as saved:
            meta = json.loads(str(saved['metadata']))
            if meta.get('signature') == signature:
                logging.info('Reusing the validated aggregate bacterial opportunity histogram.')
                return saved['histogram'].copy(), meta
    require(inc.GCF.is_unique and len(inc) == int(bs.included_genomes.iloc[0]), 'Bacterial cohort mismatch.')
    histogram = np.zeros((7, samples + 1), dtype=np.int64)
    observed = np.zeros(7, dtype=np.int64); total = 0; digest = hashlib.sha256()
    def read_one(gcf):
        path = root / 'cache' / gcf[:7] / (gcf + '.npz')
        require(path.is_file(), 'Missing frozen bacterial opportunity cache: ' + str(path))
        with np.load(path, allow_pickle=False) as saved:
            meta = json.loads(str(saved['metadata'])); h = saved['probability_histogram'].copy()
        require(meta['GCF'] == gcf and h.shape == histogram.shape and np.issubdtype(h.dtype, np.integer)
                and (h >= 0).all(), 'Invalid bacterial opportunity cache: ' + str(path))
        require(np.all(h.sum(axis=1) == int(meta['pure_IS_events'])), 'Per-genome histogram denominator differs.')
        o = meta['observed_IS_events']
        if isinstance(o, dict): o = [o[name] for name in BACTERIA]
        return gcf, meta, h, np.asarray(o, dtype=np.int64)
    with ThreadPoolExecutor(max_workers=a.io_workers) as pool:
        for index, (gcf, meta, h, o) in enumerate(pool.map(read_one, inc.GCF), 1):
            histogram += h; observed += o; total += int(meta['pure_IS_events'])
            digest.update(gcf.encode()); digest.update(h.tobytes()); digest.update(str(meta.get('signature', '')).encode())
            if index % 1000 == 0:
                logging.info('Bacterial existing caches read: %s/%s', index, len(inc))
    expected = bs.set_index('category').loc[BACTERIA]
    require(total == DENOM['Bacterial_IS'] and np.all(histogram.sum(axis=1) == total)
            and np.array_equal(observed, expected.observed_IS_events.to_numpy(np.int64)),
            'Original bacterial counts do not reproduce; no P values will be replaced.')
    meta = {'signature': signature, 'genomes': len(inc), 'n_loci': total, 'observed': observed.tolist(),
            'content_sha256': digest.hexdigest(), 'opportunity_layer': 'original sampled legal placements; conditional probabilities'}
    cache.parent.mkdir(parents=True, exist_ok=True)
    temporary = cache.with_suffix('.tmp.npz')
    np.savez_compressed(temporary, histogram=histogram, metadata=json.dumps(meta)); temporary.replace(cache)
    return histogram, meta

def replay_bacterial_MC(histogram, bs, seed):
    B = int(bs.n_permutations.iloc[0]); samples = histogram.shape[1] - 1
    require(bs.n_permutations.eq(B).all(), 'Mixed original Monte Carlo sizes.')
    rng = np.random.default_rng(seed); null = np.zeros((B, 7), np.int64)
    for j in range(7):
        for k in np.flatnonzero(histogram[j]):
            number = int(histogram[j, k])
            if k == samples: null[:, j] += number
            elif k: null[:, j] += rng.binomial(number, float(k) / samples, size=B)
    old = bs.set_index('category').loc[BACTERIA]; mean = null.mean(axis=0)
    observed = old.observed_IS_events.to_numpy(np.int64)
    extreme = np.count_nonzero(np.abs(null - mean) >= np.abs(observed - mean) - 1e-12, axis=0)
    raw = (1. + extreme) / (B + 1.)
    quant = np.quantile(null, [.025, .25, .5, .75, .975], axis=0).T / DENOM['Bacterial_IS'] * 100.
    passed = bool(np.allclose(mean, old.null_mean_IS_events, atol=1e-9, rtol=0)
        and np.allclose(raw, old.p_raw, atol=1e-14, rtol=0)
        and np.allclose(quant, old[QUANT].to_numpy(float), atol=1e-10, rtol=0))
    return {'original_seed_used': seed, 'original_draws': B, 'complete_replay_matches': passed,
        'extreme_counts': extreme.tolist(), 'replayed_raw_P': raw.tolist(),
        'note': 'A different original seed can explain a replay mismatch; input counts and conditional moments are checked separately.'}

def phage_opportunities(a, ps):
    root = a.ev / '10_19/09_phage_MGE_figures'
    paths = ([a.phage_opportunity_table] if a.phage_opportunity_table else []) + [
        root / '12_relative_reference_style/11_per_locus_opportunity.tsv.gz', root / 'reports/11_per_locus_opportunity.tsv.gz']
    paths += sorted(root.glob('runs/*/reports/11_per_locus_opportunity.tsv.gz'))
    selected = None
    for path in dict.fromkeys(paths):
        if not path or not path.is_file(): continue
        companion = path.parent / '10_self_null_summary.tsv'
        if companion.is_file():
            frame = pd.read_csv(companion, sep='\t').set_index(['MGE_type', 'category']).sort_index()
            original = ps.set_index(['MGE_type', 'category']).sort_index()
            fields = ['n_loci', 'observed_loci', 'observed_pct', 'null_mean_pct', 'p_adjusted_BH'] + QUANT
            if not (frame.index.equals(original.index) and np.allclose(frame[fields], original[fields], atol=1e-10, rtol=1e-10)):
                if a.phage_opportunity_table: raise ValueError('Explicit opportunity table belongs to different original tests.')
                continue
        selected = path; break
    require(selected is not None, 'Matching original phage per-locus probabilities are missing. '
        'Use --phage-opportunity-table /absolute/path/to/11_per_locus_opportunity.tsv.gz. No replacement P can be inferred from the plotted bars.')
    frame = pd.read_csv(selected, sep='\t', dtype={'locus_id': str})
    require({'MGE_type', 'locus_id', 'observed_flags', 'probabilities'} <= set(frame.columns),
            'The per-locus table lacks original probability vectors; observed counts alone cannot reconstruct a null.')
    result = {}; replay = []
    for typ in ['IS', 'Integron']:
        sub = frame.loc[frame.MGE_type.eq(typ)]
        require(len(sub) == DENOM[typ] and sub.locus_id.is_unique, 'Wrong or duplicated original phage loci: ' + typ)
        probability = np.asarray([json.loads(value) for value in sub.probabilities], float)
        flags = sub.observed_flags.to_numpy(float)
        require(np.isfinite(flags).all() and np.equal(flags, np.floor(flags)).all()
                and ((flags >= 0) & (flags < 1024)).all(), 'Invalid phage observed flags.')
        flags = flags.astype(np.int64)
        require(probability.shape == (DENOM[typ], 10) and np.isfinite(probability).all()
                and ((probability >= 0) & (probability <= 1)).all(), 'Invalid phage probability vectors.')
        expected = ps.loc[ps.MGE_type.eq(typ)].set_index('category').loc[PHAGE]
        observed = np.array([np.count_nonzero(flags & (1 << j)) for j in range(10)])
        require(np.array_equal(observed, expected.observed_loci.to_numpy(np.int64)), 'Phage observed counts changed.')
        require(np.allclose(probability.sum(axis=0) * 100 / len(sub), expected.null_mean_pct,
                            rtol=1e-10, atol=1e-10), 'Phage opportunity means differ from the original null.')
        result[typ] = probability
    drawpath = selected.parent / '12_null_draws.tsv.gz'
    if drawpath.is_file():
        draws = pd.read_csv(drawpath, sep='\t')
        for typ in ['IS', 'Integron']:
            old = ps.loc[ps.MGE_type.eq(typ)].set_index('category').loc[PHAGE]
            columns = [c.replace(' ', '_').replace('/', '_') for c in PHAGE]
            block = draws.loc[draws.MGE_type.eq(typ), columns].to_numpy(float)
            B = int(old.n_permutations.iloc[0]); require(len(block) == B, 'Original phage draw count differs.')
            ob = old.observed_loci.to_numpy(np.int64)
            upper = (1 + np.count_nonzero(block >= ob, axis=0)) / (B + 1.)
            lower = (1 + np.count_nonzero(block <= ob, axis=0)) / (B + 1.)
            raw = np.minimum(1., 2 * np.minimum(upper, lower))
            require(np.allclose(raw, old.p_two_sided_raw, rtol=0, atol=1e-14), 'Original phage P values fail raw-draw reproduction.')
            quant = np.percentile(block, [2.5, 25, 50, 75, 97.5], axis=0).T * 100 / DENOM[typ]
            require(np.allclose(quant, old[QUANT], atol=1e-10, rtol=0), 'Original phage null quantiles do not reproduce.')
            replay.append({'type': typ, 'draws': B, 'raw_P_and_quantiles_reproduced': True,
                           'lower_extreme_counts': np.count_nonzero(block <= ob, axis=0).tolist(),
                           'upper_extreme_counts': np.count_nonzero(block >= ob, axis=0).tolist()})
    return result, {'path': str(selected), 'sha256': sha(selected),
                    'raw_draw_replay': replay, 'raw_draws_available': drawpath.is_file()}

def recompute_all(a, bs, ps):
    histogram, bacterial_source = load_bacterial_histogram(a, bs)
    replay = replay_bacterial_MC(histogram, bs, a.legacy_seed)
    dump(a.outdir / 'reports/03_bacterial_MC_replay.json', replay)
    if not replay['complete_replay_matches']:
        logging.warning('The selected legacy seed does not exactly reproduce the old bacterial draws. '
                        'See reports/03_bacterial_MC_replay.json; frozen counts and null moments are checked independently.')
    probabilities, phage_source = phage_opportunities(a, ps)
    dump(a.outdir / 'reports/04_opportunity_sources.json', {'bacteria': bacterial_source, 'phage': phage_source})
    cache = a.outdir / 'cache'; cache.mkdir(exist_ok=True)
    result = []
    for typ, rows in model_rows(bs, ps).items():
        for j, (category, old) in enumerate(rows.iterrows()):
            if typ == 'Bacterial_IS':
                counts = histogram[j]; p = np.arange(len(counts), dtype=float) / (len(counts) - 1)
                observed = int(old.observed_IS_events); rule = 'absolute_deviation'
            else:
                p, counts = np.unique(probabilities[typ][:, j], return_counts=True)
                observed = int(old.observed_loci); rule = 'doubled_min_tail'
            content = hashlib.sha256(np.asarray(p, '<f8').tobytes() + np.asarray(counts, '<i8').tobytes()
                + json.dumps([observed, rule, NUMERICAL_VERSION]).encode()).hexdigest()
            path = cache / ('tail_{}_{}.json'.format(typ, j))
            saved = json.loads(path.read_text()) if path.is_file() else None
            if saved and saved.get('input_sha256') == content:
                entry = saved['result']; logging.info('REUSE %s / %s', typ, category)
            else:
                logging.info('Recomputing conditional tail: %s / %s', typ, category)
                logp, mean, variance, diagnostics = conditional_logp(p, counts, observed, rule)
                if typ == 'Bacterial_IS':
                    standard_error = np.sqrt(variance / int(old.n_permutations))
                    require(abs(mean - float(old.null_mean_IS_events)) <= 8 * standard_error + 1e-6,
                            'Bacterial opportunities disagree with the original Monte Carlo null mean: ' + category)
                entry = {'type': typ, 'category': category, 'n_loci': DENOM[typ], 'observed_loci': observed,
                    'null_mean_from_opportunities': mean, 'null_variance_from_opportunities': variance,
                    'new_log_p_raw': logp, 'new_log10_p_raw': logp / np.log(10.),
                    'old_raw_P': float(old.p_raw if typ == 'Bacterial_IS' else old.p_two_sided_raw),
                    'old_adjusted_P': float(old.p_adjusted_BH), 'two_sided_rule': rule,
                    'conditional_on_original_probabilities': True,
                    'bacterial_512_grid_uncertainty_not_removed': typ == 'Bacterial_IS',
                    'numerical_tilt_checks': len(diagnostics),
                    'max_alternative_tilt_log_difference': max([d['alternative_tilt_log_difference'] for d in diagnostics] or [0.]),
                    'displayed': int(category != 'Unknown protein')}
                dump(path, {'input_sha256': content, 'result': entry})
            entry['old_raw_P'] = float(old.p_raw if typ == 'Bacterial_IS' else old.p_two_sided_raw)
            entry['old_adjusted_P'] = float(old.p_adjusted_BH)
            entry['old_null_mean_loci'] = float(old.null_mean_pct) * DENOM[typ] / 100.
            entry['old_MC_draws'] = int(old.n_permutations)
            result.append(entry)
    frame = pd.DataFrame(result)
    frame['new_log_p_adjusted_BH'] = np.nan
    for mask in [frame['type'].eq('Bacterial_IS'), frame['type'].isin(['IS', 'Integron'])]:
        frame.loc[mask, 'new_log_p_adjusted_BH'] = bh_log(frame.loc[mask, 'new_log_p_raw'])
    frame['new_log10_p_adjusted_BH'] = frame.new_log_p_adjusted_BH / np.log(10.)
    frame['p_display'] = [log_p_label(x) for x in frame.new_log_p_adjusted_BH]
    frame['raw_P_text'] = [log_p_label(x) for x in frame.new_log_p_raw]
    frame['BH_family_size'] = np.where(frame['type'].eq('Bacterial_IS'), 7, 20)
    table(a.outdir / 'reports/08_recomputed_conditional_P.tsv', frame)
    return frame

def attach_new_p(bs, ps, result):
    b = bs.copy(); p = ps.copy()
    lookup = result.set_index(['type', 'category'])
    b['p_display'] = [lookup.loc['Bacterial_IS', c].p_display for c in b.category]
    p['p_display'] = [lookup.loc[t, c].p_display for t, c in zip(p.MGE_type, p.category)]
    return b, p

def fit_p_columns(fig):
    fig.canvas.draw(); renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        if not (ax.get_gid() or '').endswith('_P_column'): continue
        for text in ax.texts:
            if 'P = ' not in text.get_text(): continue
            available = ax.bbox.width - fig.dpi / 25.4
            width = text.get_window_extent(renderer).width
            if width > available:
                text.set_fontsize(max(5.0, text.get_fontsize() * available / width * .98))
    fig.canvas.draw()

def pack_output(a):
    target = a.work / '20_FIG5_MGE_Pvalue_audit_to_share.zip'
    temp = target.with_suffix('.tmp.zip')
    with ZipFile(temp, 'w', compression=ZIP_DEFLATED, compresslevel=5) as z:
        for path in sorted(a.outdir.rglob('*')):
            if path.is_file(): z.write(path, str(path.relative_to(a.outdir)))
    temp.replace(target)
    return target

def run(a):
    previous = a.outdir / '00_COMPLETE.json'
    if previous.is_file():
        require(json.loads(previous.read_text()).get('version') == VERSION, 'Existing output belongs to a different figure.')
    a.outdir.mkdir(parents=True, exist_ok=True)
    for folder in ['reports', 'tables', 'cache']: (a.outdir / folder).mkdir(exist_ok=True)
    marker = a.outdir / '00_OUTPUT_OWNER.json'
    if marker.is_file(): require(json.loads(marker.read_text()).get('version') == VERSION, 'Wrong output owner.')
    dump(marker, {'version': VERSION})
    (a.outdir / '00_COMPLETE.json').unlink(missing_ok=True)
    dump(a.outdir / 'reports/00_numerical_self_test.json', mathematical_self_test())
    if a.stage == 'plot':
        done = json.loads((a.outdir / '00_ANALYSIS_COMPLETE.json').read_text())
        require(done.get('version') == VERSION, 'No completed conditional-P analysis.')
        for name, digest in done['input_copy_sha256'].items():
            require(sha(a.outdir / name) == digest, 'A prepared analysis table changed: ' + name)
        bs = pd.read_csv(a.outdir / 'tables' / PREPARED['bacterial'], sep='\t')
        ps = pd.read_csv(a.outdir / 'tables' / PREPARED['phage'], sep='\t')
        observed = pd.read_csv(a.outdir / 'tables' / PREPARED['observed'], sep='\t')
        result = pd.read_csv(a.outdir / 'reports/08_recomputed_conditional_P.tsv', sep='\t', dtype={'p_display': str})
        sources = done['sources']; validate_stats(bs, ps)
    else:
        bs, ps, selected, directories, sources = load_stats(a)
        audit = legacy_p_audit(bs, ps); table(a.outdir / 'reports/01_legacy_P_resolution_audit.tsv', audit)
        for key, name in [('bacterial_stats', PREPARED['bacterial']), ('phage_stats', PREPARED['phage'])]:
            shutil.copy2(sources[key]['path'], a.outdir / 'tables' / name)
        if a.stage == 'audit':
            (a.outdir / '01_methods_zh.txt').write_text(METHODS, encoding='utf-8')
            dump(a.outdir / '00_AUDIT_ONLY.json', {'status': 'AUDIT_ONLY', 'version': VERSION,
                'findings': audit.to_dict('records'), 'no_recomputed_P_claimed': True})
            print('AUDIT_ONLY:', a.outdir, flush=True); print('RETURN_THIS_ZIP:', pack_output(a), flush=True); return
        observed, info = load_observed(a, selected, directories, model_rows(bs, ps))
        sources['observed_intervals'] = info
        table(a.outdir / 'tables' / PREPARED['observed'], observed)
        result = recompute_all(a, bs, ps)
        names = ['tables/' + value for value in PREPARED.values()] + ['reports/08_recomputed_conditional_P.tsv']
        dump(a.outdir / '00_ANALYSIS_COMPLETE.json', {'status': 'P_ANALYSIS_COMPLETE', 'version': VERSION,
            'sources': sources, 'input_copy_sha256': {name: sha(a.outdir / name) for name in names}})
    bplot, pplot = attach_new_p(bs, ps, result)
    font = configure_font(a); fig = build_figure(bplot, pplot, observed, a)
    apply_text_font(fig, font); fit_p_columns(fig)
    verify_figure(fig, bplot, pplot, observed, a)
    stem = a.outdir / 'Figure5_e_f_MGE_conditional_P_audited_v3'
    fig.savefig(stem.with_suffix('.svg'), bbox_inches=None); force_arial_svg(stem.with_suffix('.svg'))
    fig.savefig(stem.with_suffix('.pdf'), bbox_inches=None)
    fig.savefig(stem.with_suffix('.png'), dpi=a.dpi, bbox_inches=None); plt.close(fig)
    (a.outdir / '01_methods_zh.txt').write_text(METHODS, encoding='utf-8')
    own = Path(__file__).resolve()
    if own != a.outdir / own.name: shutil.copy2(own, a.outdir / own.name)
    (a.outdir / '00_FAILURE.json').unlink(missing_ok=True)
    dump(a.outdir / '00_COMPLETE.json', {'status': 'COMPLETE', 'version': VERSION, 'sources': sources,
        'old_bar_estimates_and_intervals_unchanged': True, 'P_recalculated_from_original_opportunities': True,
        'conditional_probability_layer_preserved': True, 'BH_family_sizes': [7, 20],
        'ties_not_artificially_broken': True, 'log_space_prevents_P_underflow': True,
        'numeric_version': NUMERICAL_VERSION, 'font': font})
    print('SVG:', stem.with_suffix('.svg'), flush=True); print('RETURN_THIS_ZIP:', pack_output(a), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ['ev', 'work', 'outdir', 'source-dir', 'observed-intervals', 'bacterial-cache-root', 'phage-opportunity-table', 'arial-font']:
        ap.add_argument('--' + name, type=Path, default=EV if name == 'ev' else None)
    ap.add_argument('--stage', choices=['all', 'audit', 'plot'], default='all')
    ap.add_argument('--io-workers', type=int, default=4)
    ap.add_argument('--legacy-seed', type=int, default=20261025)
    ap.add_argument('--refresh-opportunities', action='store_true')
    ap.add_argument('--width-mm', type=float, default=234.); ap.add_argument('--height-mm', type=float, default=80.)
    ap.add_argument('--font-size', type=float, default=7.8); ap.add_argument('--dpi', type=int, default=600)
    ap.add_argument('--self-test', action='store_true')
    a = ap.parse_args()
    if a.self_test:
        print(json.dumps(mathematical_self_test(), indent=2)); return
    a.ev = a.ev.resolve(); a.work = (a.work or a.ev / '11_3/FIG5').resolve()
    a.outdir = (a.outdir or a.work / VERSION).resolve()
    if a.source_dir: a.source_dir = a.source_dir.resolve()
    require(a.work.is_dir() and a.work in a.outdir.parents, 'Keep outputs under the existing FIG5 work directory.')
    require(1 <= a.io_workers <= 8 and 220 <= a.width_mm <= 320 and 75 <= a.height_mm <= 110
            and 7 <= a.font_size <= 8.6 and 100 <= a.dpi <= 600, 'Invalid layout or I/O settings.')
    if a.source_dir:
        require(a.source_dir != a.outdir and a.source_dir not in a.outdir.parents and a.outdir not in a.source_dir.parents,
                'Keep old inputs and new outputs separate.')
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s', datefmt='%m-%d %H:%M:%S')
    logging.getLogger('fontTools.subset').setLevel(logging.WARNING)
    try:
        run(a)
    except Exception as error:
        owner = a.outdir / '00_OUTPUT_OWNER.json'
        if owner.is_file() and json.loads(owner.read_text()).get('version') == VERSION:
            (a.outdir / '00_COMPLETE.json').unlink(missing_ok=True)
            dump(a.outdir / '00_FAILURE.json', {'status': 'FAILED', 'reason': str(error),
                'no_fabricated_replacement_P': True, 'original_inputs_untouched': True})
            print('DIAGNOSTIC_ZIP:', pack_output(a), flush=True)
        raise


if __name__ == '__main__':
    main()



