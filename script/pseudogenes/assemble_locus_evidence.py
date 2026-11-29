#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Direct-run Figure 5 mechanism spectra and two stacked composition bars.
Reuses existing fixed residuals, DNA evidence, MGE calls and original geometry.
No sequence search or annotation; one CPU.
"""
import argparse
import bisect
import collections
import concurrent.futures as cf
import csv
import fcntl
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import sqlite3
import sys
import time
import traceback
import zipfile

VERSION='05_attach_existing_MGE_20261114_v1'
DEFAULT_WORK='/dssg/home/acct-trench/trench-6/Ting/PGH_endolysin_evoultion/11_3/fig5_11_11'
FIELDS_ASSOC=('IS_evaluable','Integron_evaluable','IS_legacy82','Integron_legacy82','IS_MiddleSide','Integron_MiddleSide')
WORKER_DB=None


def require(ok,message):
    if not ok:raise ValueError(message)


def now():return time.strftime('%Y-%m-%dT%H:%M:%S%z')


def read_json(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def save_json(path,value):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_name('.'+p.name+'.tmp')
    tmp.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');os.replace(tmp,p)


def rows(path):
    fn=gzip.open if str(path).endswith('.gz') else open
    with fn(path,'rt',encoding='utf-8-sig',newline='') as h:yield from csv.DictReader(h,delimiter='\t')


def table(path,fields,data):
    p=Path(path);tmp=p.with_name('.'+p.stem+'.tmp'+p.suffix);fn=gzip.open if str(p).endswith('.gz') else open
    with fn(tmp,'wt',encoding='utf-8',newline='') as h:
        w=csv.DictWriter(h,fields,delimiter='\t',lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(data)
    os.replace(tmp,p)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()


def stamp(path):
    p=Path(path);s=p.stat();return dict(path=str(p.resolve()),size=s.st_size,mtime_ns=s.st_mtime_ns)


def connect(path,ro=False):
    db=sqlite3.connect('file:'+str(Path(path).resolve())+'?mode=ro',uri=True,timeout=30) if ro else sqlite3.connect(str(path),timeout=30)
    db.row_factory=sqlite3.Row;db.execute('PRAGMA cache_size=-8192');db.execute('PRAGMA temp_store=FILE');return db


def strand(x):return 1 if str(x) in ('+','1','+1') else -1 if str(x) in ('-','-1') else 0


def key(r):
    return (r.get('genome_id',r.get('GCF')),r.get('dna_sequence_id',r.get('audit_contig',r.get('contig'))),
            int(r.get('start_bp',r.get('audit_start_bp'))),int(r.get('end_bp',r.get('audit_end_bp'))),
            strand(r.get('strand',r.get('audit_strand'))))


def first_existing(candidates,required=True):
    for p in candidates:
        if Path(p).is_file():return Path(p)
    if required:raise FileNotFoundError('Existing source not found: '+' | '.join(str(p) for p in candidates))
    return None


def unify(gcf,loci,unassessed):
    """Legacy19: overlap components, including same-type overlaps; no gap cutoff."""
    by=collections.defaultdict(list)
    for m in loci:by[m['contig']].append(m)
    out=[]
    for c,mm in sorted(by.items()):
        components=[]
        for m in sorted(mm,key=lambda r:(r['start_bp'],r['end_bp'],r['locus_id'])):
            if components and m['start_bp']<=components[-1]['end_bp']:
                current=components[-1];current['end_bp']=max(current['end_bp'],m['end_bp']);current['members'].append(m)
            else:components.append(dict(start_bp=m['start_bp'],end_bp=m['end_bp'],members=[m]))
        for number,m in enumerate(components,1):
            sources={r['MGE_type'] for r in m['members']}
            require(sources<=set(('IS','Integron')) and sources,'Unexpected Step05 MGE source type')
            typ=next(iter(sources)) if len(sources)==1 else 'IS+Integron'
            cohort=typ if c not in unassessed else 'INTEGRON_UNASSESSED'
            out.append(dict(GCF=gcf,contig=c,locus_id='{}::{}::{}-{}::{}'.format(gcf,c,m['start_bp'],m['end_bp'],typ),
                locus_no=number,component_type=typ,analysis_cohort=cohort,MGE_type=typ,MGE_class=typ,
                start_bp=m['start_bp'],end_bp=m['end_bp'],length_bp=m['end_bp']-m['start_bp']+1,
                member_count=len(m['members']),IS_members=sum(r['MGE_type']=='IS' for r in m['members']),
                Integron_members=sum(r['MGE_type']=='Integron' for r in m['members']),
                Integron_classes=';'.join(sorted({r['MGE_class'] for r in m['members'] if r['MGE_type']=='Integron'})),
                member_ids=';'.join(r['locus_id'] for r in m['members']),
                overlap_group=cohort))
    require(sum(m['member_count'] for m in out)==len(loci),'Lost raw MGE member during unification')
    return out



def strict64(loci,frozen,features,lengths):
    """Transcribe only the PGH-relevant legacy64 Middle/Side criteria, without thresholds added."""
    by_gene=collections.defaultdict(list);by_res=collections.defaultdict(list);by_mge=collections.defaultdict(list)
    for g in features:
        if g['feature_type']=='CDS':
            by_gene[g['contig']].append(dict(id=g['source_protein_id'],a=int(g['start_bp']),b=int(g['end_bp'])))
    for r in frozen:
        by_res[r['audit_contig']].append(dict(id=r['audit_locus_id'],a=int(r['audit_start_bp']),b=int(r['audit_end_bp']),
            strand=int(r['audit_strand']),reference=r['reference_ID'],ref_min=min(int(r['sstart']),int(r['send'])),
            ref_max=max(int(r['sstart']),int(r['send']))))
    for m in loci:by_mge[m['contig']].append(m)
    links=[];audit=[]
    def first(r,g,side):
        if g is None:return True
        if r['a']<=g['b'] and g['a']<=r['b']:return True
        return g['b']<=r['b'] if side=='left' else g['a']>=r['a']
    def other_gap(m,a,b):
        if a>=b:return False
        return any(x['locus_id']!=m['locus_id'] and x['end_bp']>a and x['start_bp']<b for x in by_mge[m['contig']])
    for c,mm in by_mge.items():
        rr=by_res[c];gg=by_gene[c]
        end_sorted=sorted(gg,key=lambda g:(g['b'],g['a'],g['id']));ends=[g['b'] for g in end_sorted]
        start_sorted=sorted(gg,key=lambda g:(g['a'],g['b'],g['id']));starts=[g['a'] for g in start_sorted]
        residual_gene_ids={r['original_protein_id']:r['audit_locus_id'] for r in frozen if r['audit_contig']==c}
        for m in mm:
            if m['analysis_cohort'] not in ('IS','Integron'):continue
            s,t=m['start_bp'],m['end_bp']
            i=bisect.bisect_left(ends,s)-1;j=bisect.bisect_right(starts,t)
            lg=end_sorted[i] if i>=0 else None;rg=start_sorted[j] if j<len(gg) else None
            left=[r for r in rr if r['b']<s];right=[r for r in rr if r['a']>t]
            overlapping=[r for r in rr if r['a']<=t and s<=r['b']]
            nl=max(left,key=lambda r:(r['b'],r['a'])) if left else None
            nr=min(right,key=lambda r:(r['a'],r['b'])) if right else None
            selected=[];kind='NONE'
            if nl and nr and not overlapping:
                order=(nl['reference']==nr['reference'] and nl['strand']==nr['strand'] and
                       (nl['ref_max']<nr['ref_min'] if nl['strand']==1 else nr['ref_max']<nl['ref_min']))
                third=any(r['id'] not in (nl['id'],nr['id']) and r['b']>nl['b'] and r['a']<nr['a'] for r in rr)
                if order and not third and first(nl,lg,'left') and first(nr,rg,'right'):
                    kind='Middle';selected=[('left',nl),('right',nr)]
            if kind=='NONE' and not overlapping:
                if left and not right and first(nl,lg,'left') and not other_gap(m,nl['b'],s):
                    kind='Side';selected=[('left',nl)]
                elif right and not left and first(nr,rg,'right') and not other_gap(m,t,nr['a']):
                    kind='Side';selected=[('right',nr)]
            for side,r in selected:
                links.append(dict(GCF=m['GCF'],contig=c,locus_id=m['locus_id'],MGE_type=m['analysis_cohort'],
                    geometry=kind,side=side,audit_locus_id=r['id'],PGH_start=r['a'],PGH_end=r['b'],PGH_strand=r['strand'],
                    gap_bp=s-r['b']-1 if side=='left' else r['a']-t-1))
            if m['analysis_cohort']=='Integron':
                near=min(rr,key=lambda r:max(s-r['b']-1,r['a']-t-1,0)) if rr else None
                audit.append(dict(GCF=m['GCF'],contig=c,locus_id=m['locus_id'],start_bp=s,end_bp=t,
                    residuals_on_contig=len(rr),overlapping_PGH=';'.join(r['id'] for r in overlapping),
                    CDS_context_status='LOADED' if frozen else 'NOT_LOADED_NO_PGH_IN_GENOME',
                    first_original_CDS_left=lg['id'] if lg else '',first_original_CDS_right=rg['id'] if rg else '',
                    first_original_CDS_left_is_PGH=int(bool(lg and lg['id'] in residual_gene_ids)),
                    first_original_CDS_right_is_PGH=int(bool(rg and rg['id'] in residual_gene_ids)),
                    nearest_PGH_id=near['id'] if near else '',nearest_PGH_gap_bp=max(s-near['b']-1,near['a']-t-1,0) if near else 'NA',
                    strict_Middle_Side=kind))
    return links,audit



def prepare(work,out):
    logging.info('开始接入既有PGH清单与IS/整合子坐标；不运行序列检索。')
    ev=work.parents[1];old=ev/'10_19';stage=work/'04_PGH_targeted_mechanisms'
    status=read_json(stage/'reports/00_status.json')
    require(status['stage']=='TARGETED_MECHANISM_TABLE_COMPLETE','Complete the existing targeted DNA step first')
    matrix=stage/'reports/04_PGH_mechanism_matrix.tsv.gz';cfg=read_json(stage/'configuration.json')
    inv=first_existing([
        old/'05_bacterial_pure_MGE_PGH/reports/02_PGH_inventory.tsv.gz',
        old/'05_bacterial_pure_MGE_PGH/reports/ALL_27611/02_PGH_inventory.tsv.gz',
        old/'04_bacterial_MGE_loci_PGH/reports/ALL_27611/02_residual_PGH_inventory.tsv.gz'])
    mges=first_existing([
        old/'08_bacterial_IS_5_3/01_all_unified_MGE_loci.tsv.gz',
        old/'05_bacterial_pure_MGE_PGH/01_unified_MGE_loci.tsv.gz',
        old/'04_bacterial_MGE_loci_PGH/tables/ALL_27611/01_all_MGE_loci.tsv.gz'])
    manifest=Path(cfg['resources']['bacterial_DNA_manifest'])
    signature=hashlib.sha256(json.dumps(dict(version=VERSION,matrix=stamp(matrix),inventory=stamp(inv),mges=stamp(mges),manifest=stamp(manifest)),sort_keys=True).encode()).hexdigest()
    src=dict(matrix=stamp(matrix),inventory=stamp(inv),MGE_coordinates=stamp(mges),manifest=stamp(manifest),
             association_definition='Existing legacy64 Middle union Side; no new thresholds',searches_run=False)
    save_json(out/'reports/01_sources.json',src)
    state=out/'configuration.json'
    if state.is_file():
        saved=read_json(state);require(saved['signature']==signature,'Source inputs changed; do not mix existing association runs')
        return saved
    dbpath=out/'join.sqlite';dbpath.unlink(missing_ok=True);db=connect(dbpath)
    db.executescript('''
      CREATE TABLE loci(residual_id TEXT PRIMARY KEY,GCF TEXT,contig TEXT,a INTEGER,b INTEGER,strand INTEGER,
        reference_id TEXT,ref_lo INTEGER,ref_hi INTEGER,payload TEXT,audit_id TEXT,
        IS_eval INTEGER DEFAULT 0,IF_eval INTEGER DEFAULT 0,IS_old TEXT DEFAULT 'NA',IF_old TEXT DEFAULT 'NA',
        IS_strict TEXT DEFAULT 'NA',IF_strict TEXT DEFAULT 'NA');
      CREATE INDEX loci_gcf ON loci(GCF);
      CREATE TABLE mges(GCF TEXT,contig TEXT,locus_id TEXT,s INTEGER,t INTEGER,type TEXT,cohort TEXT);
      CREATE INDEX mges_gcf ON mges(GCF);
      CREATE TABLE genomes(GCF TEXT PRIMARY KEY,features TEXT,done INTEGER DEFAULT 0,error TEXT DEFAULT '');
      CREATE TABLE links(GCF TEXT,contig TEXT,locus_id TEXT,MGE_type TEXT,geometry TEXT,side TEXT,
        residual_id TEXT,PGH_start INTEGER,PGH_end INTEGER,PGH_strand INTEGER,gap_bp INTEGER);
    ''')
    coords={};fields=None
    for r in rows(matrix):
        fields=fields or list(r);k=key(r);require(k not in coords,'Duplicate frozen PGH coordinates');coords[k]=r['residual_id']
        db.execute('INSERT INTO loci(residual_id,GCF,contig,a,b,strand,reference_id,ref_lo,ref_hi,payload) VALUES(?,?,?,?,?,?,?,?,?,?)',
            (r['residual_id'],k[0],k[1],k[2],k[3],k[4],r['reference_id'],int(r['reference_min_aa']),int(r['reference_max_aa']),json.dumps(r)))
    require(len(coords)==58039,'Expected exactly the frozen 58,039 PGH loci')
    logging.info('原58,039条残余PGH已载入，原始覆盖度全部保留。')
    matched=set();eval_contigs={}
    for r in rows(inv):
        rid=coords.get(key(r))
        if not rid:continue
        require(rid not in matched,'Duplicated existing PGH inventory locus');matched.add(rid)
        good=r.get('geometry_status') not in ('PROCESSING_FAILED','NOT_PROCESSED_THIS_RUN','FAILED')
        ie=int(good and r.get('IS_detection_evaluable',r.get('IS_evaluable'))=='1')
        fe=int(good and r.get('Integron_detection_evaluable',r.get('Integron_evaluable'))=='1')
        eval_contigs[(r['GCF'],r.get('audit_contig',r.get('contig')))]=fe
        io=r.get('IS_candidate_association','NA') if ie else 'NA';fo=r.get('Integron_candidate_association','NA') if fe else 'NA'
        db.execute('UPDATE loci SET audit_id=?,IS_eval=?,IF_eval=?,IS_old=?,IF_old=? WHERE residual_id=?',
                   (r.get('audit_locus_id',''),ie,fe,io,fo,rid))
    require(len(matched)==58039,'Existing inventory did not match all frozen PGH loci: '+str(len(matched)))
    wanted=collections.defaultdict(set)
    for g,c,a,b,st in coords:wanted[g].add(c)
    for r in rows(manifest):
        if r['GCF'] in wanted:db.execute('INSERT INTO genomes(GCF,features) VALUES(?,?)',(r['GCF'],r['CDS_landscape']))
    require(db.execute('SELECT count(*) FROM genomes').fetchone()[0]==len(wanted),'Missing existing CDS context paths')
    source_unified=None;n=0
    for r in rows(mges):
        g=r['GCF'];c=r['contig']
        if g not in wanted or c not in wanted[g]:continue
        unified='analysis_cohort' in r;source_unified=unified if source_unified is None else source_unified
        require(source_unified==unified,'Mixed source MGE schema')
        s=int(r.get('start_bp',r.get('MGE_start')));t=int(r.get('end_bp',r.get('MGE_end')))
        typ=r.get('component_type',r.get('MGE_type'));cohort=r.get('analysis_cohort','RAW')
        db.execute('INSERT INTO mges VALUES(?,?,?,?,?,?,?)',(g,c,r['locus_id'],s,t,typ,cohort));n+=1
        if n%10000==0:db.commit()
        if n%100000==0:logging.info('已读取%s个现有IS/整合子坐标。',n)
    db.commit()
    if source_unified is False:
        logging.info('复用现有原始物理位点，按原重叠合并规则恢复纯IS/整合子/混合位点。')
        db.execute('ALTER TABLE mges RENAME TO raw_mges');db.execute('DROP INDEX mges_gcf')
        db.execute('CREATE TABLE mges(GCF TEXT,contig TEXT,locus_id TEXT,s INTEGER,t INTEGER,type TEXT,cohort TEXT)')
        db.execute('CREATE INDEX mges_gcf ON mges(GCF)')
        current=None;members=[]
        def emit(k,items):
            if not items:return
            raw=[dict(contig=x['contig'],locus_id=x['locus_id'],start_bp=x['s'],end_bp=x['t'],MGE_type=x['type'],MGE_class=x['type']) for x in items]
            unavailable={k[1]} if not eval_contigs.get(k,0) else set()
            for m in unify(k[0],raw,unavailable):
                db.execute('INSERT INTO mges VALUES(?,?,?,?,?,?,?)',(m['GCF'],m['contig'],m['locus_id'],m['start_bp'],m['end_bp'],m['component_type'],m['analysis_cohort']))
        for r in db.execute('SELECT * FROM raw_mges ORDER BY GCF,contig,s,t'):
            k=(r['GCF'],r['contig'])
            if k!=current:
                emit(current,members);current=k;members=[]
            members.append(dict(r))
        emit(current,members);db.commit();db.execute('DROP TABLE raw_mges');db.commit()
    db.close()
    cfgout=dict(version=VERSION,signature=signature,fields=fields,resources=cfg['resources'],source_paths=src,
                frozen_loci=58039,raw_window_evidence_reused=True,source_MGE_records_considered=n)
    save_json(state,cfgout);return cfgout


def init_worker(path):
    global WORKER_DB
    WORKER_DB=str(path)


def process_genome(gcf):
    db=connect(WORKER_DB,ro=True)
    loci=[dict(r) for r in db.execute('SELECT * FROM loci WHERE GCF=?',(gcf,))]
    mges=[dict(GCF=r['GCF'],contig=r['contig'],locus_id=r['locus_id'],start_bp=r['s'],end_bp=r['t'],
               analysis_cohort=r['cohort'],MGE_type=r['type']) for r in db.execute('SELECT * FROM mges WHERE GCF=?',(gcf,))]
    path=db.execute('SELECT features FROM genomes WHERE GCF=?',(gcf,)).fetchone()[0];db.close()
    result={r['residual_id']:dict(IS='0' if r['IS_eval'] and r['IF_eval'] else 'NA',
                                Integron='0' if r['IF_eval'] else 'NA') for r in loci}
    if not mges:return dict(GCF=gcf,flags=result,links=[],error='')
    frozen=[dict(audit_locus_id=r['residual_id'],audit_contig=r['contig'],audit_start_bp=r['a'],audit_end_bp=r['b'],
                 audit_strand=r['strand'],reference_ID=r['reference_id'],sstart=r['ref_lo'],send=r['ref_hi'],original_protein_id='') for r in loci]
    wanted={r['contig'] for r in loci};features=[]
    try:
        for r in rows(path):
            if r['feature_type']=='CDS' and r['contig'] in wanted:features.append(r)
        require(features,'Existing original-CDS context has no matching records')
        links,_=strict64(mges,frozen,features,{})
        for r in links:
            if result[r['audit_locus_id']][r['MGE_type']]!='NA':result[r['audit_locus_id']][r['MGE_type']]='1'
        return dict(GCF=gcf,flags=result,links=links,error='')
    except Exception as exc:
        return dict(GCF=gcf,flags={r['residual_id']:dict(IS='NA',Integron='NA') for r in loci},links=[],error=str(exc))


# The functions above preserve the reviewed Step05 geometry. The following
# direct-run layer replaces the Slurm launcher and adds only table joins/plots.
PLOT_VERSION='06_Fig5_mechanism_spectra_20261114_v1'
GROUPS=('PGH','Endolysin')
FLAGS=('frameshift_flag','internal_stop_flag','IS_MiddleSide','Integron_MiddleSide')
LABELS=('Frameshift','Premature stop','IS association','Integron association','Unresolved')
SOURCE_COLORS={'PGH':'#519E8A','Endolysin':'#8653A0'}
MECH_COLORS=('#BF6B7B','#D79C61','#5288A0','#D0AF73','#C5C8CA')


def attach_serial(out):
    """One CPU; reuse completed coordinates rather than wait for a Slurm slot."""
    db=connect(out/'join.sqlite')
    db.execute("DELETE FROM links WHERE GCF IN (SELECT GCF FROM genomes WHERE error!='')")
    db.execute("UPDATE genomes SET done=0 WHERE error!=''");db.commit()
    pending=[r[0] for r in db.execute('SELECT GCF FROM genomes WHERE done=0 ORDER BY GCF')]
    total=db.execute('SELECT count(*) FROM genomes').fetchone()[0]
    done=total-len(pending);last=time.monotonic();init_worker(out/'join.sqlite')
    logging.info('已有坐标接入：复用%s个细菌，剩余%s个；单CPU，不做新检测。',done,len(pending))
    for g in pending:
        r=process_genome(g)
        for rid,flags in r['flags'].items():
            db.execute('UPDATE loci SET IS_strict=?,IF_strict=? WHERE residual_id=?',(flags['IS'],flags['Integron'],rid))
        for x in r['links']:
            db.execute('INSERT INTO links VALUES(?,?,?,?,?,?,?,?,?,?,?)',(x['GCF'],x['contig'],x['locus_id'],x['MGE_type'],x['geometry'],x['side'],x['audit_locus_id'],x['PGH_start'],x['PGH_end'],x['PGH_strand'],x['gap_bp']))
        db.execute('UPDATE genomes SET done=1,error=? WHERE GCF=?',(r['error'],g));done+=1
        if done%50==0:db.commit()
        if time.monotonic()-last>=20 or done==total:
            db.commit();logging.info('已有坐标接入：%s/%s；完成记录可续用。',done,total)
            save_json(out/'reports/00_status.json',dict(status='ATTACHING_EXISTING_COORDINATES',completed_genomes=done,total_genomes=total,updated_at=now()))
            last=time.monotonic()
    db.commit();db.close()


def load_pgh(work,report):
    out=work/'05_PGH_existing_associations'
    for d in ('reports','phage_inputs'):(out/d).mkdir(parents=True,exist_ok=True)
    with (out/'run.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('旧05任务正在运行，请先取消PGH_attach05任务再运行本脚本。')
        cfg=prepare(work,out);attach_serial(out)
        db=connect(out/'join.sqlite');result=[]
        for r in db.execute('SELECT * FROM loci ORDER BY residual_id'):
            payload=json.loads(r['payload'])
            x=dict(group='PGH',residual_id=r['residual_id'],genome_id=r['GCF'],start_bp=r['a'],end_bp=r['b'],
                   strand='+' if r['strand']==1 else '-',reference_id=r['reference_id'],
                   reference_coverage_pct=float(payload['reference_coverage_pct']),
                   frameshift_flag=payload['frameshift_flag'],internal_stop_flag=payload['internal_stop_flag'],
                   IS_MiddleSide=r['IS_strict'],Integron_MiddleSide=r['IF_strict'],
                   sequence_assessment=payload['assessment'],sequence_source='Frozen PGH targeted BLASTX',
                   source_id=r['residual_id'])
            result.append(x)
        errors=[dict(r) for r in db.execute("SELECT GCF,error FROM genomes WHERE error!=''")];db.close()
        table(report/'05_PGH_unassessed_contexts.tsv',['GCF','error'],errors)
        save_json(out/'reports/00_status.json',dict(status='PGH_EXISTING_ASSOCIATIONS_ATTACHED',frozen_PGH=len(result),context_failures=len(errors),updated_at=now(),new_searches_run=False))
    require(len(result)==58039,'Frozen PGH inventory changed')
    return result,cfg['resources']


def canon(value):return str(value).split()[0].replace('|provirus_','_provirus_')


def complete(value):return value in ('COMPLETE','LEGACY_COMPLETE','LEGACY_COMPLETE_DNA_VERIFIED')


def load_phages(resources,report):
    """Map the existing 5,350 top-HSP records by real DNA overlap, not by ID alone.

    No negative mechanism labels are imputed outside that existing assessment.
    MGE positives use the existing exact Middle/Side link coordinates.
    """
    inputs={name:Path(resources[name]) for name in ('phage_residual_loci','phage_MGE_evaluability',
          'phage_step10_5_4_links','phage_old_5350_mechanism')}
    for name,path in inputs.items():require(path.is_file(),'Existing source missing: '+name+' '+str(path))
    evaluated={canon(r['prophage_id']):(complete(r['IS_status']),complete(r['Integron_status'])) for r in rows(inputs['phage_MGE_evaluability'])}
    result=[];by_pid=collections.defaultdict(list);coordinates={};by_source=collections.defaultdict(list)
    for r in rows(inputs['phage_residual_loci']):
        pid=canon(r['prophage_id']);s=int(r['start_bp']);t=int(r['end_bp']);st='+' if strand(r['strand'])==1 else '-'
        k=(pid,s,t,st)
        require(k not in coordinates,'Duplicated physical Endolysin residual coordinates')
        require(r.get('coordinate_mode','LOCAL')=='LOCAL','Endolysin residual coordinates must be local')
        ev=evaluated.get(pid,(False,False));rid=pid+'::'+st+'::'+str(s)+'-'+str(t)
        x=dict(group='Endolysin',residual_id=rid,genome_id=pid,start_bp=s,end_bp=t,strand=st,
               reference_id=r['reference_ID'],reference_coverage_pct=float(r['reference_coverage_percent']),
               frameshift_flag='NA',internal_stop_flag='NA',IS_MiddleSide='0' if all(ev) else 'NA',
               Integron_MiddleSide='0' if ev[1] else 'NA',sequence_assessment='NOT_IN_EXISTING_MECHANISM_TABLE',
               sequence_source='',source_id=r['source_id'])
        coordinates[k]=len(result);by_pid[pid].append(len(result));by_source[(pid,r['source_id'])].append(len(result));result.append(x)
    require(len(result)==29314,'Expected the fixed 29,314 Endolysin residual records')
    link_matches=collections.Counter();unmatched_links=[]
    import re
    for r in rows(inputs['phage_step10_5_4_links']):
        pid=canon(r['Prophage_ID']);source_match=by_source.get((pid,r['block_id']),[])
        i=source_match[0] if len(source_match)==1 else None
        if i is None:
            m=re.search(r'::([+-])::(?:\d+::)?(\d+)-(\d+)$',r['block_id'])
            if not m:
                m2=re.search(r'_(\d+)_(\d+)_([+-])$',r['block_id'])
                k=(pid,int(m2[1]),int(m2[2]),m2[3]) if m2 else None
            else:k=(pid,int(m[2]),int(m[3]),m[1])
            i=coordinates.get(k)
        if i is None:
            unmatched_links.append(dict(kind='MGE_link',source_id=r['block_id'],reason='No exact frozen coordinate match'));continue
        col={'IS':'IS_MiddleSide','Integron':'Integron_MiddleSide'}.get(r['MGE_type'])
        if col and result[i][col]!='NA':result[i][col]='1';link_matches[r['MGE_type']]+=1
    assigned=set();mechanism_records=0;mapping=collections.Counter()
    for r in rows(inputs['phage_old_5350_mechanism']):
        mechanism_records+=1;pid=canon(r['prophage_id']);a,b=sorted((int(r['query_start']),int(r['query_end'])))
        st='+' if int(r['qframe'])>0 else '-';candidates=[]
        for i in by_pid.get(pid,[]):
            x=result[i];ov=max(0,min(b,x['end_bp'])-max(a,x['start_bp'])+1)
            if x['strand']==st and ov>0:candidates.append((ov,i))
        if not candidates:
            mapping['no_DNA_overlap']+=1
            unmatched_links.append(dict(kind='Mechanism_HSP',source_id=pid,reason='No same-strand overlap with a frozen residual'));continue
        best=max(z[0] for z in candidates);selected=[i for ov,i in candidates if ov==best]
        if len(selected)!=1:
            mapping['ambiguous_DNA_overlap']+=1
            unmatched_links.append(dict(kind='Mechanism_HSP',source_id=pid,reason='Tied maximum overlaps; not assigned'));continue
        x=result[selected[0]]
        fs=int(float(r.get('total_frameshift_events',0) or 0))
        stop=int(float(r.get('internal_stop_count',0) or 0))
        new_fs='1' if fs>0 else '0';new_stop='1' if stop>0 else '0'
        if x['residual_id'] in assigned:
            x['frameshift_flag']=str(int(x['frameshift_flag']=='1' or new_fs=='1'))
            x['internal_stop_flag']=str(int(x['internal_stop_flag']=='1' or new_stop=='1'))
        else:x['frameshift_flag']=new_fs;x['internal_stop_flag']=new_stop
        x['sequence_assessment']='EXISTING_TOP_HSP_ONLY';x['sequence_source']='Existing BLASTX-only mechanism table'
        assigned.add(x['residual_id']);mapping['mapped_HSPs']+=1
    table(report/'06_phage_unmapped_records.tsv',['kind','source_id','reason'],unmatched_links)
    save_json(report/'07_phage_mapping.json',dict(inputs={k:stamp(v) for k,v in inputs.items()},frozen_residuals=len(result),
        existing_mechanism_records=mechanism_records,residuals_with_existing_sequence_assessment=len(assigned),
        mapping=dict(mapping),matched_MGE_links=dict(link_matches),
        note='Only existing sequence assessments are joined. No new phage searches; no missing-to-negative conversion.'))
    logging.info('原噬菌体：%s条固定残余；现成机制记录%s条，映射至%s条残余。',len(result),mechanism_records,len(assigned))
    return result


def memberships(row):
    return [i for i,c in enumerate(FLAGS) if row[c]=='1']


def assessed(row):return all(row[c] in ('0','1') for c in FLAGS)


def summarize(data):
    """Raw marginal rates plus an explicitly fractional, non-causal stack.

    Common assessed denominators are used within each source. Each record with
    k positive signatures contributes 1/k to each; a jointly assessed negative
    contributes 1 to the fifth category. Totals are exactly 100%, without an
    invented precedence among the mechanisms.
    """
    summary=[];stacks={};spectra={}
    for group in GROUPS:
        rr=[r for r in data if r['group']==group];common=[r for r in rr if assessed(r)]
        weights=[0.0]*5
        for r in common:
            mm=memberships(r)
            if mm:
                for i in mm:weights[i]+=1/len(mm)
            else:weights[4]+=1
        require(abs(sum(weights)-len(common))<1e-5,'Stack weights changed the number of assessed residuals')
        stacks[group]=dict(n=len(common),total=len(rr),counts=weights,percent=[100*w/len(common) if common else 0 for w in weights])
        for i,label in enumerate(LABELS):
            own=[r for r in rr if r[FLAGS[i]] in ('0','1')] if i<4 else common
            positives=[r for r in own if r[FLAGS[i]]=='1'] if i<4 else [r for r in common if not memberships(r)]
            spectra[group,i]=[float(r['reference_coverage_pct']) for r in positives]
            joint_positive=sum((r[FLAGS[i]]=='1') if i<4 else not memberships(r) for r in common)
            summary.append(dict(group=group,mechanism=label,total_frozen=len(rr),own_assessed=len(own),
                own_positive=len(positives),own_positive_percent=100*len(positives)/len(own) if own else 'NA',
                jointly_assessed=len(common),joint_positive=joint_positive,
                joint_positive_percent=100*joint_positive/len(common) if common else 'NA',
                stack_fractional_count=weights[i],stack_percent=stacks[group]['percent'][i] if common else 'NA'))
    return summary,stacks,spectra


def reflected_spectrum(values,grid,bandwidth=6.0):
    """Gaussian reference-coverage density, scaled to percent per five points.

    Reflection at 0/100; chunking bounds temporary arrays even at 58k loci.
    Zero-weight spectra are empty, not fabricated observations at coverage=0.
    """
    import numpy as np
    v=np.asarray(values,dtype=float)
    require(np.all(np.isfinite(v)) and np.all((v>=0)&(v<=100.000001)),'Invalid frozen reference coverage')
    if len(v)==0:return np.zeros_like(grid)
    y=np.zeros_like(grid)
    for start in range(0,len(v),256):
        x=v[start:start+256]
        for image in (x,-x,200-x):y+=np.exp(-.5*((grid[:,None]-image[None,:])/bandwidth)**2).sum(axis=1)
    return y/(len(v)*bandwidth*(2*np.pi)**.5)*500


def plot_mechanisms(out,summary,stacks,spectra,width_mm=112,height_mm=52,font=6.0,bandwidth=6):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
        'svg.fonttype':'none','pdf.fonttype':42,'font.size':font,'axes.labelsize':font,'axes.titlesize':font+.2,
        'xtick.labelsize':font-.4,'ytick.labelsize':font-.4,'axes.linewidth':.45,
        'xtick.major.size':2,'ytick.major.size':2,'xtick.major.width':.4,'ytick.major.width':.4,
        'savefig.transparent':False,'figure.facecolor':'white','axes.facecolor':'white'})
    fig,axes=plt.subplots(2,3,figsize=(width_mm/25.4,height_mm/25.4))
    fig.subplots_adjust(left=.088,right=.985,bottom=.19,top=.84,wspace=.43,hspace=.82)
    ax=axes.flat[0];bottom=np.zeros(2)
    for i,label in enumerate(LABELS):
        vals=np.array([stacks[g]['percent'][i] for g in GROUPS])
        ax.bar([0,1],vals,bottom=bottom,width=.53,color=MECH_COLORS[i],edgecolor='white',linewidth=.25)
        for j,(lo,v) in enumerate(zip(bottom,vals)):
            if v>=15:ax.text(j,lo+v/2,f'{v:.0f}',ha='center',va='center',fontsize=font-.7,color='#222222')
        bottom+=vals
    ax.set_ylim(0,100);ax.set_xlim(-.6,1.6);ax.set_yticks([0,50,100]);ax.set_ylabel('Composition (%)',labelpad=2)
    ax.set_xticks([0,1],['PGH','Endolysin'])
    for tick,g in zip(ax.get_xticklabels(),GROUPS):tick.set_color(SOURCE_COLORS[g])
    for j,g in enumerate(GROUPS):
        ax.text(j,102,'n='+f"{stacks[g]['n']:,}",ha='center',va='bottom',fontsize=font-.9,clip_on=False)
    ax.set_title('Signature composition',pad=12)
    grid=np.linspace(0,100,401);curves=[]
    for i,label in enumerate(LABELS):
        ax=axes.flat[i+1]
        for g in GROUPS:
            y=reflected_spectrum(spectra[g,i],grid,bandwidth)
            ax.fill_between(grid,0,y,color=SOURCE_COLORS[g],alpha=.42,linewidth=0)
            if len(spectra[g,i]):ax.plot(grid,y,color='black',linewidth=.48)
            curves.extend(dict(mechanism=label,group=g,reference_coverage_pct=float(x),residuals_per_5pct_bin_pct=float(v)) for x,v in zip(grid,y))
        ax.set_xlim(0,100);ax.set_ylim(bottom=0);ax.set_xticks([0,50,100]);ax.yaxis.set_major_locator(MaxNLocator(nbins=3,min_n_ticks=2))
        ax.set_title(label,pad=10,color=MECH_COLORS[i] if i<4 else '#555555')
        ntext=' / '.join(f'{len(spectra[g,i]):,}' for g in GROUPS)
        ax.text(.5,1.02,'n='+ntext,transform=ax.transAxes,ha='center',va='bottom',fontsize=font-.9)
        if i in (0,2):ax.set_ylabel('Residuals (%)',labelpad=2)
        if i>=2:ax.set_xlabel('Reference coverage (%)',labelpad=1.5)
        if all(not len(spectra[g,i]) for g in GROUPS):
            ax.text(.5,.5,'No assessed positives',transform=ax.transAxes,ha='center',fontsize=font-.8)
    for ax in axes.flat:
        ax.grid(False)
        for spine in ax.spines.values():spine.set_visible(True)
    fig.text(.006,.985,'c',fontsize=font+3,ha='left',va='top')
    handles=[Patch(facecolor=SOURCE_COLORS[g],edgecolor='black',linewidth=.4,alpha=.55,label=g+' residuals') for g in GROUPS]
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.62,1.018),frameon=False,ncol=2,
               columnspacing=1,handlelength=1,handletextpad=.3,fontsize=font-.2)
    stem=out/'Figure5_c_mechanisms_112x52mm'
    for ext in ('svg','pdf','png'):fig.savefig(str(stem)+'.'+ext,dpi=600)
    plt.close(fig)
    table(out/'reports/04_spectrum_curves.tsv',list(curves[0]),curves)


def pack_figures(out):
    path=out/'06_Fig5_mechanisms_to_share.zip';tmp=path.with_suffix('.'+str(os.getpid())+'.tmp')
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for p in sorted(out.glob('Figure5*')):z.write(p,p.name)
        for p in sorted((out/'reports').glob('*')):
            if p.is_file():z.write(p,'reports/'+p.name)
        for name in ('06_methods_and_caption_zh.txt','06_used_script.py'):
            if (out/name).is_file():z.write(out/name,name)
    os.replace(tmp,path);return path


def fig_main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',default=DEFAULT_WORK)
    p.add_argument('--width-mm',type=float,default=112);p.add_argument('--height-mm',type=float,default=52)
    p.add_argument('--font-size',type=float,default=6);p.add_argument('--bandwidth',type=float,default=6)
    p.add_argument('--plot-only',action='store_true',help='Reuse saved mechanism tables; change figure layout only')
    a=p.parse_args();work=Path(a.work).resolve();out=work/'06_Fig5_mechanisms';report=out/'reports'
    report.mkdir(parents=True,exist_ok=True);(work/'logs').mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',datefmt='%m-%d %H:%M:%S',
        handlers=[logging.StreamHandler(sys.stdout),logging.FileHandler(work/'logs/06_Fig5_mechanisms.log',encoding='utf-8')])
    for setting in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[setting]='1'
    import numpy,matplotlib
    with (out/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);started=time.monotonic()
        try:
            logging.info('图5空白区域：两根机制组成堆积柱 + 五种覆盖度光谱；直接运行，单CPU。')
            if a.plot_only:
                data=list(rows(report/'01_PGH_mechanism_loci.tsv.gz'))+list(rows(report/'02_Endolysin_mechanism_loci.tsv.gz'))
            else:
                pgh,resources=load_pgh(work,report);phage=load_phages(resources,report);data=pgh+phage
                for name,rr in [('01_PGH_mechanism_loci.tsv.gz',pgh),('02_Endolysin_mechanism_loci.tsv.gz',phage)]:table(report/name,list(rr[0]),rr)
            summary,stacks,spectra=summarize(data);table(report/'03_mechanism_summary.tsv',list(summary[0]),summary)
            plot_mechanisms(out,summary,stacks,spectra,a.width_mm,a.height_mm,a.font_size,a.bandwidth)
            methods=('图5c｜残余PGH与残余endolysin的机制线索组成及参考覆盖度分布。\n'
              '第一格为两类残余在四项均已评估集合中的线索组成。移码、内部提前终止、IS关联、整合子关联和未观察到四类线索分别对应后续五格的标题颜色。'
              '一条残余同时具有k项阳性线索时，在堆积柱中向每项分摊1/k；四项均为阴性时全部归入第五类。此分摊仅用于组成展示，不代表因果贡献或机制归因。'
              '原始阳性计数和比例另列03_mechanism_summary.tsv。\n'
              '五格光谱分别纳入相应线索阳性的残余；第五类只含四项均可评估且均无阳性线索的残余。'
              '各组使用固定残余的原参考覆盖度，不用扩展DNA窗口的覆盖度替换。一个残余可以出现在多个阳性光谱中。'
              'PGH为绿色，endolysin为紫色。各光谱在0–100%边界采用反射高斯核平滑，带宽为'+str(a.bandwidth)+'个百分点；'
              '密度乘以500，纵轴表示每5个百分点覆盖度区间对应的平滑百分比，各曲线面积相同。n按PGH/endolysin顺序标注残余位点数。\n'
              '细菌复用原58,039条残余及定点DNA线索；信号可位于原残余或补充侧翼内。原噬菌体复用29,314条固定残余及现成BLASTX-only机制表，'
              '仅按同链DNA区间唯一最大重叠映射到残余；未在既有表中评估的记录保持NA。IS与整合子沿用既有纯位点Middle与Side关联规则。'
              '堆积柱限定于各来源四项均可评估的集合；两来源评估覆盖范围不同，不能将柱子直接解释为整个固定集合中的机制发生率。'
              '未评估不作为第五类，不据此声称基因失活或确定因果。\n')
            (out/'06_methods_and_caption_zh.txt').write_text(methods,encoding='utf-8')
            if Path(__file__).resolve()!=(out/'06_used_script.py').resolve():shutil.copyfile(__file__,out/'06_used_script.py')
            save_json(report/'00_status.json',dict(status='FIG5_MECHANISM_PANEL_COMPLETE',version=PLOT_VERSION,
                updated_at=now(),elapsed_seconds=round(time.monotonic()-started,2),stack_denominators=stacks,
                width_mm=a.width_mm,height_mm=a.height_mm,font_size=a.font_size,bandwidth_pct=a.bandwidth,
                stack_method='Equal fractional allocation 1/k for co-occurring signatures; jointly assessed records only',
                spectra_method='Each positive subset separately, allowing overlap; per-residual frozen coverage',new_sequence_searches=False))
            (report/'99_error_traceback.txt').unlink(missing_ok=True)
            for g in GROUPS:logging.info('%s：四项均可评估%s/%s条；堆积柱按实际n展示。',g,stacks[g]['n'],stacks[g]['total'])
            logging.info('完成。输出目录：%s',out);logging.info('请回传：%s',pack_figures(out));return 0
        except BaseException:
            (report/'99_error_traceback.txt').write_text(traceback.format_exc(),encoding='utf-8')
            logging.error('本步未完成，已完成坐标缓存保留；诊断包：%s',pack_figures(out));raise


if __name__=='__main__':sys.exit(fig_main())

