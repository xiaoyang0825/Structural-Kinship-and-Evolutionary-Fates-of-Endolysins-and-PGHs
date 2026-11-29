#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prepare frozen PGH/endolysin residual inputs for the 2026-11-11 analysis.

Uses standard-library streaming readers; no sequence searches, annotation,
FASTA loading, recursive project scans, or modifications of old results.
All new files are written below PROJECT/11_3/fig5_11_11.
"""
import argparse
import collections
import contextlib
import csv
import datetime
import fcntl
import gzip
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import zipfile

VERSION = '01_residual_mechanism_inputs_20261111_v1'
DEFAULT_PROJECT = '/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion'
FIELDS = ['residual_id', 'source_group', 'original_Lysin_group', 'genome_id',
          'dna_sequence_id', 'start_bp', 'end_bp', 'strand', 'reference_id',
          'reference_length_aa', 'reference_min_aa', 'reference_max_aa',
          'reference_coverage_pct', 'evidence_source', 'source_record_id',
          'source_path', 'frameshift_status', 'internal_stop_status',
          'IS_status', 'Integron_status']
NA = {'', 'NA', 'N/A', 'None', 'nan', '.'}


def opened(path, mode='rt'):
    path = Path(path)
    if str(path).endswith('.gz'):
        return gzip.open(str(path), mode, encoding='utf-8-sig' if 'r' in mode else 'utf-8', newline='')
    return path.open(mode, encoding='utf-8-sig' if 'r' in mode else 'utf-8', newline='')


def rows(path):
    with opened(path) as f:
        yield from csv.DictReader(f, delimiter='\t')


def save_json(path, obj):
    tmp = Path(str(path) + '.tmp')
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    os.replace(str(tmp), str(path))


def table(path, fields, rr):
    tmp = Path(str(path) + ('.tmp.gz' if str(path).endswith('.gz') else '.tmp'))
    with opened(tmp, 'wt') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(rr)
    os.replace(str(tmp), str(path))


def val(row, *names):
    for name in names:
        x = row.get(name)
        if x is not None and str(x).strip() not in NA:
            return str(x).strip()
    return ''


def strand(x):
    if str(x) in ('+', '1', '+1'):
        return '+'
    if str(x) in ('-', '-1'):
        return '-'
    raise ValueError('unresolved strand: ' + str(x))


def specs(project):
    p = project / '10_10'
    w = project / '10_19'
    old = project / '8_5_prophage/IS/9_14'
    return [
      ('PGH_master', True, [p/'13_PGH_residual_E1e5_Q100/summary/01_all_27611_genome_residual_master.tsv']),
      ('PGH_residual_loci', True, [w/'00_input_audit/01_PGH_residual_coordinates.tsv.gz',
                                  w/'02_bacterial_CDS_MGE_inputs/03_residual_PGH_CDS_QC.tsv.gz']),
      ('bacterial_DNA_manifest', True, [w/'02_bacterial_CDS_MGE_inputs/04_MGE_detection_input_manifest.tsv',
                                      w/'01_bacterial_source_inputs/01_bacterial_input_manifest.tsv']),
      ('bacterial_CDS_summary', False, [w/'02_bacterial_CDS_MGE_inputs/01_genome_CDS_summary.tsv']),
      ('PGH_historical_reference', True, [p/'03_PGH_next_step_inputs/06_residual_reference_EAD_representatives.faa']),
      ('PGH_reference_metadata', False, [p/'03_PGH_next_step_inputs/07_residual_reference_metadata.tsv']),
      ('PGH_existing_candidate_coordinates', False, [p/'03_PGH_next_step_inputs/01_PGH_metadata.tsv']),
      ('bacterial_viral_intervals', False, []),
      ('bacterial_pure_MGE_loci', False, [w/'05_bacterial_pure_MGE_PGH/01_unified_MGE_loci.tsv.gz']),
      ('bacterial_PGH_MGE_pairs', False, [w/'05_bacterial_pure_MGE_PGH/reports/03_PGH_unified_MGE_pairs.tsv.gz']),
      ('bacterial_PGH_MGE_inventory', False, [w/'05_bacterial_pure_MGE_PGH/reports/02_PGH_inventory.tsv.gz']),
      ('bacterial_MGE_processing_summary', False, [w/'04_bacterial_MGE_loci_PGH/reports/ALL_27611/01_genome_processing_summary.tsv']),
      ('bacterial_all_MGE_loci', False, [w/'04_bacterial_MGE_loci_PGH/tables/ALL_27611/01_all_MGE_loci.tsv.gz']),
      ('bacterial_Integron_unassessed', False, [w/'04_bacterial_MGE_loci_PGH/reports/ALL_27611/04_unassessed_replicons.tsv']),
      ('bacterial_IS_final_summary', False, [w/'16_bacterial_IS_full_RefSeq/reports/01_IS_comparison.tsv']),
      ('phage_master', True, [p/'15_phage_PGH_comparison/07_original_LysinMinus_plus_added_LysinPlus/01_all_114622_phage_residual_master.tsv.gz']),
      ('phage_residual_loci', True, [w/'07_phage_LysinPlus_MGE_extension/01_expanded_phage_residual_evidence.fixed.tsv.gz',
                                    w/'07_phage_LysinPlus_MGE_extension/reports/01_expanded_phage_residual_evidence.fixed.tsv.gz']),
      ('phage_historical_reference', True, [old/'01_inputs/02_LysinPlus_confirmed_endolysin_86359.faa']),
      ('phage_DNA_all', True, [project/'8_5_prophage/IS/01_input/02_Caudoviricetes_114622_prophages.fna']),
      ('phage_protein_manifest', False, [project/'8_5_prophage/Fig4/02_sequence_resources/faa/02_Fig4_117225_prophage_protein_manifest.tsv']),
      ('phage_DNA_minus', False, [old/'01_inputs/01_Caudoviricetes_LysinMinus_39798_prophages.fna',
                                project/'8_5_prophage/IS/11_all_LysinMinus_prophage_loss_modes/01_cohort/01_Caudoviricetes_LysinMinus_39798_prophages.fna']),
      ('phage_plus_DNA_batch_manifest', False, [w/'07_phage_LysinPlus_MGE_extension/DNA_manifest.complete.json']),
      ('phage_genome_scope', False, [w/'06_PGH_Endolysin_comparison_phage_update/reports/07_expanded_MGE_scope_to_verify.tsv.gz']),
      ('phage_MGE_evaluability', False, [w/'07_phage_LysinPlus_MGE_extension/reports/02_MGE_evaluability.tsv.gz']),
      ('phage_MGE_loci', False, [w/'07_phage_LysinPlus_MGE_extension/02_unified_MGE_loci_expanded.tsv.gz',
                               w/'07_phage_LysinPlus_MGE_extension/reports/02_unified_MGE_loci_expanded.tsv.gz']),
      ('phage_step10_residual_inventory', False, [w/'09_phage_MGE_figures/runs/07a1c0bdf49ca785/reports/13_residual_and_Endolysin_promoter_inventory.tsv.gz']),
      ('phage_step10_5_4_blocks', False, [w/'09_phage_MGE_figures/runs/07a1c0bdf49ca785/reports/01_residual_blocks_by_MGE_cohort.tsv',
                                       w/'09_phage_MGE_figures/12_relative_reference_style/01_residual_blocks_by_MGE_cohort.tsv']),
      ('phage_step10_5_4_links', False, [w/'09_phage_MGE_figures/runs/07a1c0bdf49ca785/reports/02_middle_side_first_residual_links.tsv',
                                      w/'09_phage_MGE_figures/12_relative_reference_style/02_middle_side_first_residual_links.tsv']),
      ('phage_old_BLASTX_filtered', False, [old/'03_blastx/03_full_run/filtered/01_full_blastx_E1e-5.tsv.gz']),
      ('phage_old_BLASTX_blocks', False, [old/'04_loss_spectrum/02_final_loss_spectrum/02_detectable_residual_blocks.tsv']),
      ('phage_old_5350_mechanism', False, [old/'04_loss_spectrum/20_BLASTX_only_mechanism/05_BLASTX_only_5350_topHSP_mechanism.tsv']),
      ('phage_old_5350_pairwise', False, [old/'04_loss_spectrum/20_BLASTX_only_mechanism/04_BLASTX_only_5350_pairwise.txt']),
      ('comparison_original_summary', False, [p/'15_phage_PGH_comparison/12_residual_main_and_supp/01_genome_detection_and_coverage_summary.tsv']),
      ('comparison_original_bins', False, [p/'15_phage_PGH_comparison/12_residual_main_and_supp/02_original_5pct_coverage_bin_proportions.tsv']),
      ('bacterial_source_paths', False, [w/'01_bacterial_source_inputs/01_bacterial_input_manifest.tsv']),
    ]


def resources(project, overrides):
    inventory, selected = [], {}
    for role, required, candidates in specs(project):
        if role in overrides:
            candidates = [Path(overrides[role]).expanduser()]
        winner = None
        for path in candidates:
            path = path.absolute()
            try:
                st = path.stat()
                good, size = path.is_file(), st.st_size
            except OSError:
                good, size = False, ''
            use = bool(good and winner is None)
            if use:
                winner = str(path)
            inventory.append(dict(role=role, required_for_search_preparation=int(required),
                                  path=str(path), exists=int(good), bytes=size, selected=int(use)))
        selected[role] = winner
    return inventory, selected


def previews(selected):
    out = {}
    for role, path in selected.items():
        if not path:
            continue
        if not path.endswith(('.tsv', '.tsv.gz', '.txt')):
            continue
        try:
            with opened(path) as f:
                lines = [f.readline(6001).rstrip('\r\n')[:6000] for _ in range(3)]
            out[role] = dict(path=path, first_lines=lines)
        except (OSError, UnicodeError, EOFError) as exc:
            out[role] = dict(path=path, preview_error=str(exc))
    return out


def normalize(row, group, source):
    if group == 'PGH':
        genome = val(row, 'GCF')
        dna = val(row, 'audit_contig', 'contig')
        a, b = val(row, 'audit_start_bp', 'start_bp'), val(row, 'audit_end_bp', 'end_bp')
        st = val(row, 'audit_strand', 'strand')
        if not (genome and dna and a and b and st):
            pieces = val(row, 'protein_id').split('|')
            if len(pieces) == 7 and pieces[0] == 'bac':
                genome, dna, a, b, st = pieces[1], pieces[3], pieces[4], pieces[5], pieces[6]
        a, b, st = int(a), int(b), strand(st)
        rid = genome + '::' + dna + '::' + str(a) + '-' + str(b) + '::' + st
        ref = val(row, 'reference_ID', 'reference_id')
        length = val(row, 'reference_length', 'reference_aa_length')
        lo, hi = val(row, 'sstart', 'reference_min_aa'), val(row, 'send', 'reference_max_aa')
        cov = val(row, 'reference_coverage_percent', 'reference_coverage_pct')
        evidence, record = 'frozen_BLASTP_Q100', val(row, 'protein_id', 'audit_locus_id')
        lysin = ''
    else:
        genome = val(row, 'prophage_id', 'Prophage_ID')
        dna = genome
        a, b = int(val(row, 'start_bp')), int(val(row, 'end_bp'))
        st = strand(val(row, 'strand'))
        rid = genome + '::' + str(a) + '-' + str(b) + '::' + st
        ref = val(row, 'reference_ID', 'reference_id')
        length = val(row, 'reference_aa_length')
        lo, hi = val(row, 'reference_min_aa'), val(row, 'reference_max_aa')
        cov = val(row, 'reference_coverage_percent', 'reference_coverage_pct')
        evidence = val(row, 'source')
        record = val(row, 'source_id', 'source_ids')
        lysin = val(row, 'original_Lysin_group')
    if not genome or not dna or a < 1 or b < a or not ref:
        raise ValueError('missing identifier/reference or invalid DNA interval')
    c = float(cov)
    rl, aa, bb = int(length), int(lo), int(hi)
    aa, bb = min(aa, bb), max(aa, bb)
    if not (math.isfinite(c) and 0 < c <= 100.000001 and 1 <= aa <= bb <= rl):
        raise ValueError('invalid coverage/reference AA range')
    return dict(zip(FIELDS, [rid, group, lysin, genome, dna, a, b, st, ref, rl, aa, bb,
                            cov, evidence, record, source] + ['NOT_EVALUATED'] * 4))


def collect_residuals(selected, report):
    stats, seen = {}, set()
    target = report/'04_frozen_residual_loci.tsv.gz'
    tmp = Path(str(target)+'.tmp.gz')
    errors_path = report/'07_unresolved_records.tsv'
    errors_tmp = Path(str(errors_path)+'.tmp')
    with opened(tmp, 'wt') as f, opened(errors_tmp, 'wt') as ef:
        writer = csv.DictWriter(f, FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        ew = csv.DictWriter(ef, ['group','source','source_row','reason','original_record'],
                            delimiter='\t', lineterminator='\n')
        ew.writeheader()
        for group, role, expected in [('PGH', 'PGH_residual_loci', 58039), ('Endolysin', 'phage_residual_loci', 29314)]:
            source = selected[role]
            counts, genomes = collections.Counter(), set()
            if source:
                for i, row in enumerate(rows(source), 1):
                    counts['input_rows'] += 1
                    try:
                        one = normalize(row, group, source)
                        key = (group, one['residual_id'])
                        if key in seen:
                            raise ValueError('duplicate physical locus; original row retained in error report')
                        seen.add(key)
                        genomes.add(one['genome_id'])
                        writer.writerow(one)
                        counts['prepared_rows'] += 1
                        counts['source:' + one['evidence_source']] += 1
                    except (ValueError, KeyError, TypeError) as exc:
                        counts['unresolved_rows'] += 1
                        ew.writerow(dict(group=group, source=source, source_row=i, reason=str(exc),
                                         original_record=json.dumps(row, ensure_ascii=False)))
                    if i % 20000 == 0:
                        logging.info('%s：已整理%s条残余记录。', group, format(i, ','))
            stats[group] = dict(counts, positive_genomes=len(genomes), historical_expected_rows=expected,
                                expected_count_matches=(counts['prepared_rows'] == expected),
                                status='PREPARED' if source and not counts['unresolved_rows'] else 'MISSING_OR_UNRESOLVED')
            logging.info('%s：读入%s；整理%s；未解决%s。', group, counts['input_rows'], counts['prepared_rows'], counts['unresolved_rows'])
    os.replace(str(tmp), str(target))
    os.replace(str(errors_tmp), str(errors_path))
    return stats


def collect_genome_manifest(selected, report):
    source = selected.get('bacterial_DNA_manifest')
    fields = ['GCF','dna_fasta','original_faa','pure_faa','CDS_landscape','DNA_bp','residual_PGH_count']
    n, dna_bp = 0, 0
    sample = []
    def generate():
        nonlocal n, dna_bp
        if not source:
            return
        for r in rows(source):
            n += 1
            out = {k:r.get(k,'') for k in fields}
            if not out['GCF'] or not out['dna_fasta']:
                raise ValueError('Bacterial manifest lacks GCF/dna_fasta columns')
            x = out['DNA_bp']
            if x and x not in NA:
                dna_bp += int(float(x))
            if len(sample) < 3:
                sample.append(out)
            yield out
    table(report/'05_bacterial_DNA_manifest.tsv.gz', fields, generate())
    return dict(manifest_rows=n, total_DNA_bp_from_existing_manifest=dna_bp,
                all_FASTA_opened=False, sequence_files_individually_rechecked=False, examples=sample,
                historical_expected_genomes=27611)


def collect_masters(selected):
    out = {}
    for group, role in [('PGH','PGH_master'),('Endolysin','phage_master')]:
        source = selected[role]
        n, classes = 0, collections.Counter()
        if source:
            for r in rows(source):
                n += 1
                key = val(r, 'original_Lysin_group')
                if key:
                    classes[key] += 1
        out[group] = dict(rows=n, historical_expected=27611 if group=='PGH' else 114622,
                          original_Lysin_groups=dict(classes), source=source)
    return out


def bounded_discovery(project, limit=400):
    """List only named analysis directories, at most two levels; no genome walks."""
    old = project/'8_5_prophage/IS/9_14'
    roots = [project/'10_10', project/'10_19', project/'11_3/FIG5',
             old/'03_blastx', old/'04_loss_spectrum/20_BLASTX_only_mechanism']
    found, visited = [], 0
    token = re.compile(r'blastx|frameshift|mechanism|genomad|viral.*region|virus.*mask', re.I)
    q = [(p, 0) for p in roots if p.is_dir()]
    while q and visited < limit:
        directory, depth = q.pop(0)
        try:
            with os.scandir(str(directory)) as it:
                for entry in it:
                    visited += 1
                    if visited > limit:
                        break
                    p = Path(entry.path)
                    matched = bool(token.search(entry.name))
                    # Read metadata only. A filename is not proof of a completed search.
                    if matched or (directory in roots[3:] and entry.is_file(follow_symlinks=False)):
                        found.append(dict(path=str(p), kind='directory' if entry.is_dir(follow_symlinks=False) else 'file',
                                          completion_status='NOT_INFERRED_FROM_FILENAME'))
                    if depth < 1 and entry.is_dir(follow_symlinks=False) and (matched or directory==old/'03_blastx'):
                        q.append((p, depth+1))
        except OSError:
            pass
    return dict(entries_examined=visited, entry_limit=limit, traversal_limit_reached=bool(q or visited>limit),
                max_subdirectory_depth=1, matches=found,
                scope='Only listed analysis directories. No whole-project/FASTA/proteome scan; no absence inferred outside this scope.')


def diamond_probe(report):
    names = [shutil.which('diamond'), str(Path.home()/'.conda/envs/xwt_diamond/bin/diamond')]
    path = next((p for p in names if p and Path(p).is_file() and os.access(p,os.X_OK)), None)
    data = dict(path=path, new_search_run=False)
    if path:
        for cmd in ('version','help'):
            try:
                r = subprocess.run([path,cmd], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   universal_newlines=True, timeout=20)
                text = r.stdout[:200000]
                (report/('diamond_'+cmd+'.txt')).write_text(text,encoding='utf-8')
                data[cmd+'_returncode'] = r.returncode
                if cmd=='version':
                    data['version'] = text.strip()[:1000]
            except (OSError,subprocess.TimeoutExpired) as exc:
                data[cmd+'_error'] = str(exc)
    return data


def run(args):
    project = args.project.expanduser().resolve()
    base = (project/'11_3/fig5_11_11').resolve()
    work = (args.work or base).expanduser().resolve()
    if os.path.commonpath([str(base),str(work)]) != str(base):
        raise ValueError('All new outputs must stay below '+str(base))
    work.mkdir(parents=True,exist_ok=True)
    for n in ('scripts','logs','01_inputs/reports'):
        (work/n).mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(message)s',handlers=[
        logging.StreamHandler(sys.stdout),logging.FileHandler(str(work/'logs/01_mechanism_inputs.log'),mode='w',encoding='utf-8')])
    with (work/'01_inputs/.preparation.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        report = work/'01_inputs/reports'
        started=time.monotonic()
        logging.info('Step01：全队列残余机制输入整理；不运行新的BLASTX或IS/整合子检测。')
        overrides=json.loads(args.overrides.read_text(encoding='utf-8')) if args.overrides else {}
        unknown=set(overrides)-{x[0] for x in specs(project)}
        if unknown:
            raise ValueError('Unknown resource override roles: '+','.join(sorted(unknown)))
        inventory, selected=resources(project,overrides)
        table(report/'01_resource_inventory.tsv',['role','required_for_search_preparation','path','exists','bytes','selected'],inventory)
        save_json(report/'02_resolved_resources.json',selected)
        save_json(report/'03_table_previews.json',previews(selected))
        master=collect_masters(selected)
        dna=collect_genome_manifest(selected,report)
        residual=collect_residuals(selected,report)
        discovery=bounded_discovery(project)
        save_json(report/'08_bounded_existing_analysis_names.json',discovery)
        tools=diamond_probe(report)
        missing=sorted({r['role'] for r in inventory if r['required_for_search_preparation'] and not selected[r['role']]})
        unresolved=sum(v.get('unresolved_rows',0) for v in residual.values())
        counts_ok=all(v['rows']==v['historical_expected'] for v in master.values()) and all(v['expected_count_matches'] for v in residual.values())
        state='INPUTS_PREPARED_PENDING_DNA_MECHANISM_EVALUATION' if not missing and not unresolved and counts_ok else 'PREPARED_WITH_ITEMS_TO_RESOLVE'
        result=dict(version=VERSION,status=state,updated_at=datetime.datetime.now().astimezone().isoformat(),
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    work=str(work),cohort_masters=master,frozen_residuals=residual,bacterial_DNA=dna,
                    missing_search_resources=missing,diamond=tools,new_sequence_search_run=False,
                    NOT_EVALUATED_is_NOT_negative=True,
                    historical_scope=dict(PGH='58,039 frozen protein-derived loci; no complete bacterial BLASTX proven by this inventory',
                         Endolysin='Historical LysinMinus BLASTX retained; added LysinPlus mainly protein evidence',
                         old_5350_mechanism='BLASTX-only subset, not all residual blocks'),
                    next_requirements=['Read existing BLASTX alignment schema/options; recover compatible alignments or run missing DNA batches',
                         'Locate exact geNomad viral intervals before accepting novel bacterial DNA-only residual loci',
                         'Apply organism-appropriate genetic code when interpreting internal stops',
                         'All four evidence statuses must be evaluable before assigning no-four-clues'],
                    elapsed_seconds=round(time.monotonic()-started,2))
        save_json(report/'00_status.json',result)
        table(report/'06_evidence_policy.tsv',['evidence','assessment_unit','criterion'],[
          dict(evidence='Frameshift',assessment_unit='deduplicated residual locus + all validated events',criterion='All supported frame switches; penalty 15 is not a nucleotide range'),
          dict(evidence='Internal stop',assessment_unit='deduplicated residual locus',criterion='Internal stop supported by original DNA and applicable genetic code; not a routine terminal star'),
          dict(evidence='IS',assessment_unit='deduplicated residual locus',criterion='Reuse geometry, preserve boundary/Middle versus side/upstream evidence'),
          dict(evidence='Integron',assessment_unit='deduplicated residual locus',criterion='Reuse detection; complete/CALIN/In0 recorded separately; missing is not negative'),
          dict(evidence='No four clues',assessment_unit='fully assessed residual locus',criterion='All four evaluated and none positive; not proof of another specific mechanism')])
        summary=[
          '第一步仅整理冻结基线与输入；没有产生任何新的生物学阳性/阴性或机制结论。',
          '状态：'+state,
          '细菌主表：{}行；原噬菌体主表：{}行。'.format(master['PGH']['rows'],master['Endolysin']['rows']),
          '冻结PGH：{}条；冻结endolysin混合来源坐标：{}条。'.format(residual['PGH'].get('prepared_rows',0),residual['Endolysin'].get('prepared_rows',0)),
          '上述冻结记录只用于本分支基线，未来BLASTX新增DNA-only位点另标来源，不覆盖旧图。',
          '所有机制列目前均为NOT_EVALUATED，不能当0或第五类。',
          '历史5,350条仅为BLASTX-only子集，不代表所有残余已检测移码和终止。',
          '缺少的搜索准备资源：'+(', '.join(missing) if missing else '已知核心路径均找到'),
          '细菌新DNA-only候选需排除原geNomad病毒区域；本步尚未由原蛋白列表推断病毒边界。',
          '下一步：补齐对齐/遗传密码表/病毒区域来源，先小批计时再分批全队列，不以试跑代替最终集合。',
          '耗时：{:.1f}秒。'.format(result['elapsed_seconds'])]
        (report/'09_summary_zh.txt').write_text('\n'.join(summary)+'\n',encoding='utf-8')
        script=Path(__file__).resolve()
        local=work/'scripts/01_prepare_residual_mechanism_inputs.py'
        if script != local.resolve():
            shutil.copyfile(str(script),str(local))
        shutil.copyfile(str(script),str(report/script.name))
        archive=work/'01_inputs/01_mechanism_inputs_to_share.zip'
        tmp=Path(str(archive)+'.tmp')
        with zipfile.ZipFile(str(tmp),'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
            for p in sorted(report.iterdir()):
                if p.is_file():z.write(str(p),p.name)
        os.replace(str(tmp),str(archive))
        for line in summary:
            logging.info(line)
        logging.info('回传包：%s',archive)
        return 0


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,default=Path(DEFAULT_PROJECT))
    p.add_argument('--work',type=Path,help='Must be within PROJECT/11_3/fig5_11_11')
    p.add_argument('--overrides',type=Path,help='Optional JSON: resource role -> actual path')
    a=p.parse_args()
    try:
        return run(a)
    except BlockingIOError:
        print('本步骤已经有一个实例在运行，请勿重复启动。',file=sys.stderr)
        return 2
    except Exception as exc:
        logging.exception('Step01未完成：%s',exc)
        return 1


if __name__=='__main__':
    sys.exit(main())
