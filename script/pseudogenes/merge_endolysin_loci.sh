#!/usr/bin/env bash
# Saved PGH/phage comparison and preparation for updated phage figures 5-3/5-4.
# Read-only source inputs; no bacterial plotting/annotation or MGE searches.
# Run in base: bash "$WORK/07_compare_PGH_Endolysin_prepare_phage.sh"
set -euo pipefail
WORK="${WORK:-/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/10_19}"
export WORK
mkdir -p "$WORK/scripts" "$WORK/logs"
PYTHON_BIN="${PYTHON_BIN:-$(command -v python)}"
SCRIPT="$WORK/scripts/07_compare_PGH_Endolysin_prepare_phage.py"
TEMP_SCRIPT=$(mktemp "$WORK/scripts/.07_comparison.XXXXXX")
trap 'rm -f "$TEMP_SCRIPT"' EXIT
cat > "$TEMP_SCRIPT" <<'PY_STEP07'
#!/usr/bin/env python3
"""Count existing PGH/phage MGE associations and prepare the expanded phage update.

Read-only inputs; no bacterial plots, COG annotation, detection or permutations.
Historical phage observations and the expanded Lysin+/- target are kept distinct.
Python >=3.7, standard library only.
"""
import argparse
import collections
import csv
import fcntl
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import sys
import time
import zipfile
from pathlib import Path

VERSION='07_comparison_phage_priority_20261024_v1'
DEFAULT_WORK='/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/10_19'
EVIDENCE=('CDS_boundary','five_prime_100bp','first_external_only')
MISSING=('', 'NA', 'nan', 'None', '-')


def require(ok,msg):
    if not ok:raise ValueError(msg)


def op(path,mode='rt'):
    return (gzip.open if str(path).endswith('.gz') else open)(str(path),mode,encoding='utf-8',newline='')


def rows(path):
    with op(path) as f:yield from csv.DictReader(f,delimiter='\t')


def jread(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def jsave(path,value):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);tmp=Path(str(p)+'.tmp')
    tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');os.replace(str(tmp),str(p))


def table(path,fields,data):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);tmp=Path(str(p)+'.tmp')
    opener=gzip.open if str(p).endswith('.gz') else open
    with opener(str(tmp),'wt',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(data)
    os.replace(str(tmp),str(p))


def write_any(path,data,empty_fields):
    table(path,list(dict.fromkeys(k for r in data for k in r)) or empty_fields,data)


def sha(path):
    h=hashlib.sha256()
    with open(str(path),'rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def canonical(pid):
    return str(pid).strip().lstrip('>').replace('|','_')


def boolean(x):
    require(str(x) in ('1','0','True','False','Yes','No'),'Unexpected flag '+str(x))
    return str(x) in ('1','True','Yes')


def choose(header,aliases,required=True):
    hits=[s for s in aliases if s in header]
    if hits:return hits[0]
    if required:raise ValueError('Expected one of columns '+repr(aliases)+'; actual '+repr(header))
    return None


def pick_root(project,rel):
    candidates=[project/'10_10'/rel,project/'10_19'/rel]
    found=[p for p in candidates if p.is_file()]
    require(found,'Missing known input: '+str(candidates[0]))
    if len(found)>1:require(sha(found[0])==sha(found[1]),'Two versions differ; resolve explicitly: '+str(found))
    return found[0]


def percentage(n,d):return round(100*n/d,6) if d else 'NA'


def strand_label(value):
    require(str(value) in ('+','-','1','-1','+1'),'Invalid strand: '+str(value))
    return '+' if str(value) in ('+','1','+1') else '-'


COMPARISON_FIELDS=('dataset version MGE_type evidence association_unit residual_associated residual_denominator '
    'residual_associated_percent genome_associated genome_denominator genome_associated_percent '
    'residual_positive_genomes MGE_loci_associated MGE_loci_denominator residual_denominator_scope '
    'MGE_inclusion assessment note').split()


def summary(dataset,version,typ,evidence,unit,records,denominator,genomes,total_genomes,positive,
            mges,mge_total,scope,inclusion,note=''):
    return dict(dataset=dataset,version=version,MGE_type=typ,evidence=evidence,association_unit=unit,
        residual_associated=len(records),residual_denominator=denominator,residual_associated_percent=percentage(len(records),denominator),
        genome_associated=len(genomes),genome_denominator=total_genomes,genome_associated_percent=percentage(len(genomes),total_genomes),
        residual_positive_genomes=positive,MGE_loci_associated=len(mges),MGE_loci_denominator=mge_total,
        residual_denominator_scope=scope,MGE_inclusion=inclusion,assessment='OBSERVED_NO_CAUSAL_OR_SIGNIFICANCE_CLAIM',note=note)


def count_bacteria(work):
    report=work/'04_bacterial_MGE_loci_PGH/reports/ALL_27611'
    status=jread(report/'00_status.json')
    require(status['processed_genomes']==27611 and status['processing_failed_genomes']==0 and status['frozen_residual_PGH']==58039,
            'Step05 is incomplete or frozen PGH counts changed')
    inventory=list(rows(report/'02_residual_PGH_inventory.tsv.gz'))
    pairs=list(rows(report/'03_PGH_MGE_pairs.tsv.gz'))
    require(len(inventory)==58039 and len({r['audit_locus_id'] for r in inventory})==58039,'PGH uniqueness/count mismatch')
    positive=len({r['GCF'] for r in inventory});out=[];details=[]
    for typ,total in [('IS',status['IS_loci']),('Integron',status['Integron_loci'])]:
        for ev in ('ANY',)+EVIDENCE:
            pp=[p for p in pairs if p['MGE_type']==typ and boolean(p['candidate_association']) and (ev=='ANY' or p['evidence']==ev)]
            out.append(summary('Bacteria_residual_PGH','STEP05_ALL',typ,ev,'predicted_protein_locus',
                {p['audit_locus_id'] for p in pp},58039,{p['GCF'] for p in pp},27611,positive,{p['locus_id'] for p in pp},total,
                'all_58039_frozen_PGH','all_detected_source_loci_before_final_unified_components',
                'Fully MGE-contained loci audited separately; per-protein evidence rows need not add.'))
            if ev=='ANY':
                for p in pp:details.append(dict(dataset='Bacteria_residual_PGH',MGE_type=typ,genome_id=p['GCF'],
                    feature_id=p['audit_locus_id'],locus_id=p['locus_id'],evidence=p['evidence']))
    contained=[]
    for typ in ('IS','Integron'):
        ids={p['audit_locus_id'] for p in pairs if p['MGE_type']==typ and boolean(p['PGH_wholly_inside_this_MGE'])}
        contained.append(dict(dataset='Bacteria_residual_PGH',MGE_type=typ,wholly_MGE_contained_PGH=len(ids),
            note='inside an MGE is a separate audit category, not a direct disruption call'))
    return out,details,contained,status


def phage_master(project):
    rel=Path('15_phage_PGH_comparison/07_original_LysinMinus_plus_added_LysinPlus/01_all_114622_phage_residual_master.tsv.gz')
    path=pick_root(project,rel);master={}
    for r in rows(path):
        pid=canonical(r['prophage_id']);require(pid not in master,'Duplicate phage ID')
        require(r['original_Lysin_group'] in ('LysinMinus','LysinPlus'),'Unexpected phage group')
        r['pid']=pid;master[pid]=r
    require(len(master)==114622 and collections.Counter(r['original_Lysin_group'] for r in master.values())=={'LysinMinus':39798,'LysinPlus':74824},
            'Expanded historical phage cohort changed')
    return path,master


def phage_legacy(root,master):
    directory=root/'05_MGE_proximity/29_IS_integron_self_null_mirror'
    source=directory/'05_gene_association_inventory.tsv'
    cohort=root/'05_MGE_proximity/21_MGE_endolysin_residual_distributions/01_residual_blocks_by_MGE_cohort.tsv'
    old_mge=root/'05_MGE_proximity/05_strict_geometry/01_unified_MGE_loci.tsv'
    physical=root/'04_loss_spectrum/02_final_loss_spectrum/02_detectable_residual_blocks.tsv'
    for p in (source,cohort,old_mge,physical):require(p.is_file(),'Missing historical input '+str(p))
    all_blocks={};positive=set()
    for r in rows(physical):
        pid=canonical(r['Prophage_ID'])
        require(pid in master and master[pid]['original_Lysin_group']=='LysinMinus','Historical block outside LysinMinus')
        key=(pid,int(r['block_start']),int(r['block_end']),strand_label(r['strand']))
        all_blocks[key]=r;positive.add(pid)
    require(len(all_blocks)==26606 and len(positive)==25239,'Historical BLASTX block counts changed; inspect rather than refilter')
    mges=collections.Counter();mge_ids=collections.defaultdict(set);mge_genomes=collections.defaultdict(set)
    for r in rows(old_mge):
        typ=r['MGE_type'];pid=canonical(r['Prophage_ID'])
        require(pid in master and master[pid]['original_Lysin_group']=='LysinMinus','Historical MGE scope is not LysinMinus')
        mges[typ]+=1;mge_ids[typ].add('{}::{}-{}::{}'.format(pid,r['MGE_start'],r['MGE_end'],typ));mge_genomes[typ].add(pid)
    require(mges['IS']==14406 and mges['Integron']==494 and mges['IS+Integron']==275,'Old final82 pure/mixed counts differ')
    by_feature={};cohort_ids=collections.defaultdict(set)
    for r in rows(cohort):
        if r['MGE_type'] not in ('IS','Integron'):continue
        key=(r['MGE_type'],r['block_id']);require(key not in by_feature,'Duplicate legacy spectrum feature')
        by_feature[key]=r;cohort_ids[r['MGE_type']].add(r['block_id'])
    observed=collections.defaultdict(list);detail=[];seen=set()
    fieldmap={'CDS_boundary':'CDS_boundary_overlap_candidate','five_prime_100bp':'within_5prime_100bp','first_external_only':'first_external_only'}
    for serial,r in enumerate(rows(source),1):
        if serial%200000==0:print('旧噬菌体关联表已读取：{:,}行'.format(serial),flush=True)
        if r.get('feature_kind')!='physical residual block' or r.get('gene_class')!='Endolysin':continue
        typ=r['MGE_type'];key=(typ,r['feature_id']);require(key in by_feature,'Legacy inventory block missing from spectrum source')
        require(key not in seen,'Duplicate legacy gene association inventory entry');seen.add(key)
        pid=canonical(r['pid']);require(pid==canonical(by_feature[key]['Prophage_ID']),'Inventory/spectrum phage ID mismatch')
        lids=[s for s in r['associated_locus_ids'].split(',') if s]
        any_hit=boolean(r['any_MGE_association']);require(any_hit==bool(lids),'Inventory association flag/IDs disagree')
        require(set(lids)<=mge_ids[typ],'Inventory refers to MGE outside pure cohort')
        if any_hit:
            observed[typ,'ANY'].append((r['feature_id'],pid,lids))
            detail.append(dict(dataset='Phage_Endolysin_historical_BLASTX',MGE_type=typ,genome_id=pid,
                feature_id=r['feature_id'],locus_id=';'.join(lids),evidence=';'.join(ev for ev,f in fieldmap.items() if boolean(r[f]))))
        for ev,f in fieldmap.items():
            if boolean(r[f]):observed[typ,ev].append((r['feature_id'],pid,lids))
    result=[]
    for typ in ('IS','Integron'):
        for ev in ('ANY',)+EVIDENCE:
            vv=observed[typ,ev]
            one=summary('Phage_Endolysin_historical_BLASTX','LEGACY82_LYSINMINUS_ONLY',typ,ev,'physical_BLASTX_block',
                {v[0] for v in vv},len(all_blocks),{v[1] for v in vv},39798,len(positive),{lid for v in vv for lid in v[2]},mges[typ],
                'all_26606_historical_BLASTX_blocks_in_LysinMinus','legacy_pure_'+typ,
                'Historical baseline only; excludes added LysinPlus and historical BLASTP-only loci; not the expanded result.')
            if ev!='ANY':
                one['MGE_loci_associated']='NA'
                one['note']+=' Per-evidence MGE IDs cannot be recovered from aggregated feature flags.'
            result.append(one)
    return result,detail,dict(MGE_counts=dict(mges),MGE_positive_genomes={t:len(v) for t,v in mge_genomes.items()},
        residual_blocks_in_pure_MGE_carriers={t:len(v) for t,v in cohort_ids.items()},
        full_BLASTX_blocks=len(all_blocks),full_BLASTX_positive_genomes=len(positive)),physical,old_mge


def normalize(pid,a,b,master,declared_local):
    a,b=sorted((int(a),int(b)));length=int(master[pid]['Prophage_length_bp']);mode='LOCAL'
    if not (1<=a<=b<=length) and not declared_local:
        match=re.search(r'_provirus_(\d+)_(\d+)',pid);require(match,'Cannot infer host offset')
        low,high=sorted((int(match[1]),int(match[2])))
        require(low<=a<=b<=high,'Coordinate outside host/prophage range');a,b=a-low+1,b-low+1;mode='HOST_TO_LOCAL'
    require(1<=a<=b<=length,'Coordinate outside declared local prophage range')
    return a,b,mode


def expanded_coordinates(project,master,bx_path):
    raw=[];warnings=[]
    # Retain all old BLASTX blocks, without a new search or filter.
    for r in rows(bx_path):
        pid=canonical(r['Prophage_ID']);a,b,mode=normalize(pid,r['block_start'],r['block_end'],master,False)
        strand=strand_label(r['strand'])
        raw.append(dict(prophage_id=pid,original_Lysin_group='LysinMinus',start_bp=a,end_bp=b,strand=strand,
            source='historical_BLASTX',source_id='{}::{}::{}::{}-{}'.format(pid,strand,r['block_no'],a,b),
            reference_ID=r['selected_reference'],reference_coverage_percent='NA',
            reference_union_aa=r['reference_union_aa_in_block'],coordinate_mode=mode))
    require(len(raw)==26606,'Frozen BLASTX block number changed')
    reference=project/'8_5_prophage/IS/9_14/01_inputs/02_LysinPlus_confirmed_endolysin_86359.faa'
    wanted_refs={r['reference_ID'] for r in raw};lengths={}
    if reference.is_file():
        current=None
        with op(reference) as f:
            for line in f:
                if line.startswith('>'):
                    current=line[1:].split()[0]
                    if current in wanted_refs:
                        require(current not in lengths,'Duplicate reference FASTA ID');lengths[current]=0
                elif current in wanted_refs:lengths[current]+=len(line.strip())
        for r in raw:
            total=lengths.get(r['reference_ID'],0)
            r['reference_aa_length']=total if total else 'NA'
            if total:
                cov=100*int(r['reference_union_aa'])/total;require(0<cov<=100,'Invalid old single-block coverage')
                r['reference_coverage_percent']=cov
        if wanted_refs-set(lengths):warnings.append('Some historical BLASTX reference lengths remain unresolved.')
    else:warnings.append('Historical reference FASTA missing; BLASTX coverage remains unresolved, not zero.')
    # Preserve old BLASTP-only genomes; do not replace the old minus branch with the new Q100 results.
    only={p for p,r in master.items() if r['original_Lysin_group']=='LysinMinus' and r['historical_evidence_class']=='BLASTP_only'}
    require(len(only)==275,'Historical BLASTP-only cohort changed')
    coordinate_map=project/'8_5_prophage/IS/9_10/14_protein_level_recovery/02_lysinminus_proteome/01_LysinMinus_protein_coordinate_map.tsv'
    wanted={}
    for r in rows(coordinate_map):
        if canonical(r['prophage_id']) in only:wanted[r['protein_id']]=r
    best=project/'8_5_prophage/IS/9_14/04_loss_spectrum/15_prophage_median_coverage/01_best_reference_hit_per_query_protein.tsv.gz'
    count=0;matched=set();header=None
    for r in rows(best):
        header=list(r)
        hit_ids=set(r.values()).intersection(wanted)
        if not hit_ids:continue
        require(len(hit_ids)==1,'Ambiguous old BLASTP query mapping')
        query=next(iter(hit_ids));require(query not in matched,'Duplicate old best-hit query');matched.add(query)
        c=wanted[query];pid=canonical(c['prophage_id']);a,b,mode=normalize(pid,c['start'],c['end'],master,True)
        ref=choose(header,['selected_reference','best_reference','best_reference_ID','reference_ID','sseqid','subject_id'],False)
        cov=choose(header,['reference_coverage_pct','reference_coverage_percent','subject_coverage_pct','refcov_pct'],False)
        raw.append(dict(prophage_id=pid,original_Lysin_group='LysinMinus',start_bp=a,end_bp=b,strand=strand_label(c['strand']),
            source='historical_BLASTP_only',source_id=query,reference_ID=r[ref] if ref else 'NEEDS_HEADER_REVIEW',
            reference_coverage_percent=r[cov] if cov else 'NA',reference_union_aa='NA',coordinate_mode=mode))
        count+=1
    require({r['prophage_id'] for r in raw if r['source']=='historical_BLASTP_only'}==only,'Not all BLASTP-only genomes mapped')
    expected=sum(int(r['historical_BLASTP_protein_count']) for p,r in master.items() if p in only)
    require(count==expected,'Old BLASTP-only protein count differs from frozen master')
    if any(r['reference_ID']=='NEEDS_HEADER_REVIEW' for r in raw):warnings.append('Historical BLASTP reference column needs explicit review; raw header included in previews.')
    plus_path=pick_root(project,Path('15_phage_PGH_comparison/05_phage_protein_residual_final/04_residual_candidate_protein_loci.tsv.gz'))
    nplus=0;plus_ids=set()
    for r in rows(plus_path):
        if r['original_Lysin_group']!='LysinPlus':continue
        pid=canonical(r['prophage_id']);require(pid in master and master[pid]['original_Lysin_group']=='LysinPlus','New residual outside LysinPlus cohort')
        a,b,mode=normalize(pid,r['local_start'],r['local_end'],master,True)
        strand=strand_label(r['strand'])
        require(r['protein_id'] not in plus_ids,'Duplicate added residual protein');plus_ids.add(r['protein_id'])
        raw.append(dict(prophage_id=pid,original_Lysin_group='LysinPlus',start_bp=a,end_bp=b,strand=strand,
            source='added_LysinPlus_protein',source_id=r['protein_id'],reference_ID=r['best_reference_ID'],
            reference_coverage_percent=r['reference_coverage_percent'],reference_aa_length=r.get('reference_aa_length','NA'),
            reference_union_aa='NA',coordinate_mode=mode))
        nplus+=1
    require(nplus==2433,'Added LysinPlus locus count changed')
    require(len({r['prophage_id'] for r in raw if r['source']=='added_LysinPlus_protein'})==2226,'Added positive LysinPlus genome count changed')
    grouped=collections.defaultdict(list)
    for r in raw:grouped[r['prophage_id'],r['start_bp'],r['end_bp'],r['strand']].append(r)
    dedup=[]
    for key,rr in sorted(grouped.items()):
        pid,a,b,strand=key;dedup.append(dict(prophage_id=pid,original_Lysin_group=master[pid]['original_Lysin_group'],
            residual_locus_id='{}::{}-{}::{}'.format(pid,a,b,strand),start_bp=a,end_bp=b,length_bp=b-a+1,strand=strand,
            sources=';'.join(sorted({r['source'] for r in rr})),evidence_records=len(rr),
            source_ids=';'.join(r['source_id'] for r in rr),reference_IDs=';'.join(sorted({r['reference_ID'] for r in rr}))))
    expected_positive={p for p,r in master.items() if boolean(r['residual_detected'])}
    require({r['prophage_id'] for r in dedup}==expected_positive,'Coordinate inventory and merged positive genomes differ')
    return raw,dedup,dict(raw_evidence_records=len(raw),unique_coordinate_loci=len(dedup),
        exact_coordinate_duplicates=len(raw)-len(dedup),old_BLASTX=26606,old_BLASTP_only=count,added_LysinPlus=nplus,
        residual_positive_genomes=len(expected_positive),warnings=warnings)


def preview(path,limit=6):
    try:
        with op(path) as f:return ''.join(next(f,'') for _ in range(limit))[:12000]
    except (OSError,UnicodeError,EOFError) as exc:return 'PREVIEW_ERROR '+str(exc)


def collect_update_sources(work,project,root,report,master):
    files=[root/'05_MGE_proximity/29_IS_integron_self_null_mirror/01_self_null_summary.tsv',
        root/'05_MGE_proximity/21_MGE_endolysin_residual_distributions/02_middle_side_first_residual_links.tsv',
        root/'04_loss_spectrum/15_prophage_median_coverage/01_best_reference_hit_per_query_protein.tsv.gz',
        project/'8_5_prophage/IS/9_10/14_protein_level_recovery/02_lysinminus_proteome/01_LysinMinus_protein_coordinate_map.tsv',
        root/'05_MGE_proximity/15_step1_pure_MGE_first_gene/00_pure_MGE_prophage_gene_coordinates_PHROG.tsv',
        project/'8_5_prophage/Fig4/02_sequence_resources/fna/Annotation_zsh/phrogs/pharokka_proteins_summary_output.tsv']
    inventory=project/'8_5_prophage/IS/9_10/14_protein_level_recovery/00_inventory'
    paths=[]
    if inventory.is_dir():
        for p in sorted(inventory.glob('*.txt')):
            if p.stat().st_size<=200000:files.append(p)
    # Bound discovery to immediate project input/result directories. No archives or proteomes are recursively read.
    probes=[project/'8_5_prophage/IS',project/'8_5_prophage/Fig4/02_sequence_resources/fna',root/'05_MGE_proximity']
    for directory in probes:
        if not directory.is_dir():continue
        for p in sorted(directory.iterdir())[:150]:
            paths.append(dict(path=str(p),kind='directory' if p.is_dir() else 'file',bytes=p.stat().st_size if p.is_file() else 'NA'))
            if p.is_dir() and re.search(r'all|cohort|input|sequence|integron|IS_annotation',p.name,re.I):
                for child in sorted(p.iterdir())[:80]:
                    paths.append(dict(path=str(child),kind='directory' if child.is_dir() else 'file',bytes=child.stat().st_size if child.is_file() else 'NA'))
    table(report/'09_known_resource_locations.tsv',['path','kind','bytes'],paths)
    text=[];metadata=[]
    for p in dict.fromkeys(files):
        exists=p.is_file();metadata.append(dict(path=str(p),exists=int(exists),bytes=p.stat().st_size if exists else 'NA'))
        if exists:text.append(str(p)+'\n'+preview(p))
    (report/'10_source_headers_and_previews.txt').write_text('\n\n'.join(text),encoding='utf-8')
    table(report/'11_source_file_status.tsv',['path','exists','bytes'],metadata)
    scripts=['82_IS_integron_self_null_mirror.py','82_engine80_compat.py','71_insertion_hotspot_vs_random.py',
        '73_MGE_endolysin_residual_coverage_length.py','82_MGE_endolysin_residual_absolute_density.py']
    dest=report/'legacy_plot_sources';dest.mkdir(exist_ok=True)
    sources=[]
    for name in scripts:
        p=root/'scripts'/name
        if p.is_file():shutil.copyfile(str(p),str(dest/name));sources.append(dict(name=name,path=str(p),sha256=sha(p)))
    jsave(dest/'sources.json',sources)
    # Record existing SQLite schema and scope without changing any old cache.
    import sqlite3
    dbrows=[]
    for rel in ['05_MGE_proximity/19_insertion_hotspots_random_baseline/71_lowmem_cache.sqlite',
                '05_MGE_proximity/29_IS_integron_self_null_mirror/index/71_lowmem_cache.sqlite',
                '05_MGE_proximity/29_IS_integron_self_null_mirror/82_event_opportunity.sqlite']:
        p=root/rel
        if not p.is_file():continue
        db=sqlite3.connect('file:'+str(p.resolve())+'?mode=ro',uri=True)
        try:
            schema=db.execute("SELECT name,sql FROM sqlite_master WHERE type='table'").fetchall()
            dbrows.append(dict(path=str(p),tables=schema))
        finally:db.close()
    jsave(report/'12_readonly_gene_cache_schemas.json',dbrows)


def run(work):
    work=Path(work).resolve();project=work.parent;root=project/'8_5_prophage/IS/9_14'
    out=work/'06_PGH_Endolysin_comparison_phage_update';report=out/'reports';report.mkdir(parents=True,exist_ok=True)
    started=time.monotonic();comparisons=[];details=[];errors=[]
    print('Step07: compare saved observations; prepare Lysin+/- phage update; no bacterial plots or annotation.',flush=True)
    bacterial,bdetail,contained,bstatus=count_bacteria(work);comparisons+=bacterial;details+=bdetail
    table(report/'03_bacterial_MGE_contained_audit.tsv',list(contained[0]),contained)
    print('PGH comparison counted from completed Step05.',flush=True)
    master_path,master=phage_master(project)
    target=[]
    for group in ('LysinMinus','LysinPlus','All'):
        rr=[r for r in master.values() if group=='All' or r['original_Lysin_group']==group]
        target.append(dict(group=group,genomes=len(rr),residual_positive_genomes=sum(boolean(r['residual_detected']) for r in rr),
            historical_BLASTX_blocks=sum(int(r['historical_BLASTX_block_count']) for r in rr),
            added_LysinPlus_residual_proteins=sum(int(r['new_LysinPlus_residual_protein_count']) for r in rr)))
    table(report/'04_expanded_phage_target_counts.tsv',list(target[0]),target)
    legacy_info={};bx=root/'04_loss_spectrum/02_final_loss_spectrum/02_detectable_residual_blocks.tsv'
    try:
        legacy,ldetail,legacy_info,bx,mge=phage_legacy(root,master);comparisons+=legacy;details+=ldetail
        print('Historical phage comparison counted; label remains historical LysinMinus only.',flush=True)
    except (ValueError,KeyError,OSError) as exc:errors.append('Historical comparison: '+type(exc).__name__+': '+str(exc))
    coordinate_info={}
    try:
        raw,dedup,coordinate_info=expanded_coordinates(project,master,bx)
        write_any(out/'01_expanded_phage_residual_evidence.tsv.gz',raw,['prophage_id','source'])
        write_any(out/'02_expanded_phage_residual_coordinates.tsv.gz',dedup,['prophage_id','residual_locus_id'])
        # Keep full coordinate inputs in the small sharing packet for the next plotting adaptation.
        shutil.copyfile(str(out/'01_expanded_phage_residual_evidence.tsv.gz'),str(report/'05_expanded_phage_residual_evidence.tsv.gz'))
        shutil.copyfile(str(out/'02_expanded_phage_residual_coordinates.tsv.gz'),str(report/'06_expanded_phage_residual_coordinates.tsv.gz'))
        print('Expanded phage coordinate inventory prepared: '+str(coordinate_info),flush=True)
    except (ValueError,KeyError,OSError) as exc:errors.append('Expanded coordinate preparation: '+type(exc).__name__+': '+str(exc))
    # Historical 82 proves only its LysinMinus scope. Additional MGE positives do
    # not establish negative calls/complete coverage in the expanded LysinPlus set.
    coverage=[]
    for r in master.values():
        coverage.append(dict(prophage_id=r['pid'],original_Lysin_group=r['original_Lysin_group'],
            residual_detected=int(boolean(r['residual_detected'])),length_bp=r['Prophage_length_bp'],
            MGE_scope_status='HISTORICAL_LYSINMINUS_SCOPE' if r['original_Lysin_group']=='LysinMinus' else 'EXPANDED_COVERAGE_REQUIRES_VERIFICATION',
            zero_MGE_call_allowed='FROM_VALIDATED_HISTORICAL_RUN_ONLY' if r['original_Lysin_group']=='LysinMinus' else 'NO'))
    table(report/'07_expanded_MGE_scope_to_verify.tsv.gz',list(coverage[0]),coverage)
    for typ in ('IS','Integron'):
        comparisons.append(dict(dataset='Phage_Endolysin_expanded',version='LYSINPLUS_AND_LYSINMINUS_TARGET',MGE_type=typ,evidence='ANY',
            association_unit='deduplicated_coordinate_locus_with_source_tags',residual_associated='NA',
            residual_denominator=coordinate_info.get('unique_coordinate_loci','NA'),residual_associated_percent='NA',
            genome_associated='NA',genome_denominator=len(master),genome_associated_percent='NA',
            residual_positive_genomes=sum(boolean(r['residual_detected']) for r in master.values()),MGE_loci_associated='NA',
            MGE_loci_denominator='NA',residual_denominator_scope='expanded_114622_phage_cohort',MGE_inclusion='pending_scope_verification',
            assessment='NOT_YET_RECOMPUTED',note='Not zero. Added LysinPlus scope must be verified; expanded observations and null will be recomputed.'))
    table(report/'01_comparison_summary.tsv',COMPARISON_FIELDS,[r for r in comparisons if r['evidence']=='ANY'])
    labels={'Bacteria_residual_PGH':'细菌残余PGH（现有05）',
            'Phage_Endolysin_historical_BLASTX':'噬菌体残余Endolysin（旧Lysin−物理块）',
            'Phage_Endolysin_expanded':'噬菌体残余Endolysin（扩展Lysin+/−，待重算）'}
    readable=[]
    for r in comparisons:
        if r['evidence']!='ANY':continue
        readable.append({'数据范围':labels[r['dataset']],'MGE':r['MGE_type'],
            '关联残余数':r['residual_associated'],'残余分母':r['residual_denominator'],'关联残余比例_percent':r['residual_associated_percent'],
            '涉及基因组数':r['genome_associated'],'基因组分母':r['genome_denominator'],'涉及基因组比例_percent':r['genome_associated_percent'],
            '说明':'扩展版尚未重算，NA不是0' if r['assessment']=='NOT_YET_RECOMPUTED' else '位置关联候选；统计单位及版本见英文明细表'})
    table(report/'01_comparison_readable_zh.tsv',list(readable[0]),readable)
    table(report/'02_comparison_by_evidence.tsv',COMPARISON_FIELDS,[r for r in comparisons if r['evidence']!='ANY'])
    write_any(report/'08_association_feature_details.tsv.gz',details,['dataset','MGE_type','genome_id','feature_id'])
    collect_update_sources(work,project,root,report,master)
    status=dict(version=VERSION,status='INPUT_REVIEW_REQUIRED' if errors else 'COMPARISON_AND_UPDATE_INPUTS_PREPARED',
        errors=errors,PGH_plotting='PAUSED_BY_USER',bacterial_function_annotation='PAUSED_BY_USER',
        priority='UPDATE_PHAGE_FIGURES_5_3_AND_5_4_WITH_ORIGINAL_STYLE',
        old_phage_baseline=legacy_info,expanded_phage_coordinates=coordinate_info,
        expanded_phage_associations='NOT_YET_RECOMPUTED_NOT_ZERO',
        old_master_path=str(master_path),old_master_sha256=sha(master_path),
        new_search=False,new_annotation=False,old_outputs_modified=False,
        elapsed_seconds=round(time.monotonic()-started,2))
    jsave(report/'00_status.json',status)
    (report/'13_analysis_plan_and_definitions.txt').write_text(PLAN,encoding='utf-8')
    lines=['第七步：暂停细菌PGH作图和功能注释；保留05结果；优先更新噬菌体5-3/5-4。',
        '对照表：'+str(report/'01_comparison_summary.tsv'),
        'PGH为现有05结果；噬菌体旧82为历史Lysin−基线，两者版本/单位/分母在表中注明。',
        '扩展版Lysin+/Lysin−关联数尚未重算，表中NA不是0；新增范围要核实同口径MGE覆盖。',
        '噬菌体114,622个：Lysin−39,798、Lysin+74,824；原Lysin−结果保留，追加Lysin+残余。',
        '更新5-3时重算受输入变化影响的空间零模型；5-4仍用n×KDE。旧图及旧缓存不覆盖。']
    if errors:lines+=['需核对：']+errors
    archive=report/'07_comparison_phage_update_to_share.zip';lines.append('请回传：'+str(archive))
    (report/'14_summary_zh.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    shutil.copyfile(__file__,str(report/'07_used_script.py'))
    temp=Path(str(archive)+'.tmp')
    with zipfile.ZipFile(str(temp),'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for p in sorted(report.rglob('*')):
            if p.is_file() and p not in (archive,temp):z.write(str(p),str(p.relative_to(report)))
    os.replace(str(temp),str(archive));print('\n'.join(lines),flush=True)
    return 2 if errors else 0


PLAN='''User decision 2026-10-24: preserve bacterial PGH data, pause bacterial plots
and function annotation; compare IS/Integron observations in a table; prioritize
updating phage Endolysin figures 5-3 and 5-4 after expanding to Lysin+ and Lysin-.
Association means candidate geometry, not proven causal damage. Keep CDS boundary,
5-prime 100bp and first-external evidence separate, and fully-contained MGE audit separate.
PGH table: Step05 all 58,039 predicted protein loci, all detected source MGE loci.
Phage historical table: original final82 pure IS/Integron, physical BLASTX features,
all 26,606 historical blocks as residual denominator, 39,798 historical phages as
genome denominator. Added LysinPlus and old BLASTP-only are absent from this baseline.
These are explicit versioned observations; unequal feature/MGE units must not be
silently treated as a matched cross-system significance test or compared to old73
MGE-carrier-only 6,535/325 feature denominators without naming the changed denominator.
Expanded coordinate target: all old BLASTX blocks, old BLASTP-only genomes according
to the original BLASTX-priority union, plus 2,433 LysinPlus protein loci. The new
Q100 LysinMinus subset never replaces the original results. Deduplicate only exact
same-phage/same-coordinate/same-strand records; preserve all source/reference tags.
Overlapping nonidentical records are not silently collapsed or refiltered here.
Updated 5-3: same final82 ten actual source categories, two mirrored panels, each
class against its own within-prophage length-preserved spatial null. Default 4,999
replicates; global 20-test BH; one null box and observed diamond per class; blue
CDS boundary plus first external, orange 5-prime upstream 100bp. Changed residual
inputs require new signatures/opportunities/P-values. No old P-value reuse.
Updated 5-4: physical residual coverage/length n times normalized KDE; original
bandwidths and reflection; length estimated in log10(bp). Gray includes the strict
Middle union Side colored subset; unique coordinate features, no artificial zeros.
The historical 39,798 genome MGE scope does not prove coverage of added LysinPlus.
Inspect DNA resources and existing detection scopes; reuse valid unchanged data,
supplement missing scope with the same formal ISfinder/ISOSDB and IntegronFinder
methods if needed. Do not substitute ISEScan counts for the formal IS definition.
All new output stays under 10_19; old plots, sources and caches are read-only.
'''


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--work',default=os.environ.get('WORK',DEFAULT_WORK));a=p.parse_args()
    out=Path(a.work)/'06_PGH_Endolysin_comparison_phage_update';out.mkdir(parents=True,exist_ok=True)
    with (out/'.preparation.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('Step07 already running in this WORK')
        return run(a.work)


if __name__=='__main__':sys.exit(main())
PY_STEP07
if [[ ! -f "$SCRIPT" ]] || ! cmp -s "$TEMP_SCRIPT" "$SCRIPT"; then
    mv "$TEMP_SCRIPT" "$SCRIPT"
fi
"$PYTHON_BIN" -m py_compile "$SCRIPT"
"$PYTHON_BIN" -u "$SCRIPT" --work "$WORK" "$@" 2>&1 | tee -a "$WORK/logs/07_comparison_phage_update.log"
