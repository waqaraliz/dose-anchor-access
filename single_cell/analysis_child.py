"""Contingent trusted-root child. Importing does not open biological files.

Set watched temporary locations before importing sqlite/engine. The root-owned
launcher, not this script, enforces kernel resources and owns final job ledger.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import time

POLICY=dict(memory_bytes=512*1024**2,cpu_count=1,wall_seconds=3600,
    total_watch_bytes=8*1024**3,minimum_headroom_bytes=512*1024**2,
    disk_reserve_bytes=1024**3,main_db_bytes=4*1024**3,sqlite_threads=0)
ROOT=Path(__file__).resolve().parents[1]

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as source:
        for b in iter(lambda:source.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def inside(path,root):
    p=Path(path).resolve(strict=False)
    if not p.is_relative_to(root): raise ValueError('path escapes authorized task root')
    return p

def atomic_json(path,value):
    temp=path.with_suffix(path.suffix+'.partial')
    with open(temp,'w',encoding='utf8',newline='\n') as out:
        json.dump(value,out,indent=2,allow_nan=False)
        out.flush();os.fsync(out.fileno())
    os.replace(temp,path)

def run(permit_path,permit_sha256,*,fixture=False):
    if digest(permit_path)!=permit_sha256: raise ValueError('permit hash mismatch')
    permit=json.loads(Path(permit_path).read_text(encoding='utf8'))
    expected_status='LITERAL_FIXTURE_ONLY' if fixture else 'ROOT_AUTHORIZED_FULL_RUN'
    if permit['status']!=expected_status or permit['launch_authorized'] is not True:
        raise ValueError('no explicit root stage permit')
    if permit['metadata_graph_reviewed'] is not True:raise ValueError('root metadata-graph review not bound')
    root=Path(permit['root']).resolve()
    if not fixture and root!=ROOT: raise ValueError('fixed task root mismatch')
    if permit['resource_policy']!=POLICY: raise ValueError('resource policy differs from frozen proposal')
    # Root can pin launcher/protocol sources in addition to these required files.
    required={str(Path(__file__).resolve()),str(Path(__file__).with_name('stream_engine.py').resolve()),
              str(Path(__file__).with_name('stream_engine_v2.py').resolve())}
    pins=permit['source_sha256']
    if not required.issubset(pins): raise ValueError('missing child/engine source pins')
    for path,sha in pins.items():
        if digest(path)!=sha: raise ValueError('source pin mismatch: '+path)
    if permit['label_rule_sha256'] not in pins.values():raise ValueError('label rule must be a pinned source/protocol artifact')
    if not fixture and 'sqlite3' in sys.modules:raise ValueError('SQLite imported before watched TEMP binding')
    watch=inside(permit['watch_dir'],root)
    if watch.exists(): raise ValueError('fresh exclusive watched directory required')
    watch.mkdir(parents=False,exist_ok=False)
    temp=watch/'tmp';temp.mkdir()
    for key in ('TEMP','TMP','SQLITE_TMPDIR'): os.environ[key]=str(temp)
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
    # No earlier import in this module opens SQLite or an engine.
    import sqlite3
    from stream_engine_v2 import EngineV2
    stage='PERMIT_VALIDATED';start=time.monotonic();engine=None;metadata=None
    outputs={};handles={}
    def progress(lines=0,**extra):
        atomic_json(watch/'PROGRESS.json',dict(stage=stage,lines=lines,
            elapsed_seconds=time.monotonic()-start,**extra))
    try:
        rna=inside(permit['rna']['path'],root)
        meta=inside(permit['metadata']['path'],root)
        diagnostics=inside(permit['metadata_diagnostics']['path'],root)
        if rna.stat().st_size!=permit['rna']['bytes']: raise ValueError('RNA compressed size mismatch')
        if digest(meta)!=permit['metadata']['sha256'] or digest(diagnostics)!=permit['metadata_diagnostics']['sha256']:
            raise ValueError('normalized metadata/diagnostic hash mismatch')
        details=json.loads(diagnostics.read_text(encoding='utf8'))
        if details['status']!='PASS_COMPLETE_METADATA_ONLY': raise ValueError('metadata mapping not complete')
        if permit['shape']!=[details['shape']['genes'],details['shape']['cells']]: raise ValueError('shape mismatch')
        if details['shape']['normalized_cells']!=details['shape']['cells']: raise ValueError('normalized column completeness mismatch')
        # URI mode=ro blocks accidental mapper edits; query_only additionally set.
        metadata=sqlite3.connect(meta.as_uri()+'?mode=ro',uri=True)
        metadata.execute('PRAGMA query_only=ON');metadata.execute('PRAGMA cache_size=-8192');metadata.execute('PRAGMA mmap_size=0')
        genes=metadata.execute('SELECT row_index,id FROM genes ORDER BY row_index')
        def cells():
            sql='SELECT row_index,cell,context,rep,drug,dose,assignment_status,kind,tram FROM normalized_cells ORDER BY row_index'
            for idx,cid,ctx,rep,drug,dose,status,kind,tram in metadata.execute(sql):
                if status=='retained_monotherapy':
                    if kind!='monotherapy' or tram!='0': raise ValueError('inconsistent retained monotherapy')
                    yield idx,cid,ctx,rep,drug,dose
                elif status=='retained_vehicle':
                    if kind!='vehicle' or tram!='0' or drug!='vehicle' or dose!='0': raise ValueError('inconsistent retained vehicle')
                    yield idx,cid,ctx,rep,drug,dose
                elif status.startswith('retained_'):
                    raise ValueError('unrecognized retained assignment')
                else: yield idx,cid,None,None,None,None
        db=watch/'analysis.sqlite'
        fd=os.open(db,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd)
        engine=EngineV2(str(db),maximum_db_bytes=POLICY['main_db_bytes'],
            maximum_cells=permit['shape'][1],maximum_genes=permit['shape'][0],maximum_entries=permit['maximum_entries'])
        engine.db.execute('PRAGMA threads=0')
        stage='NORMALIZED_PREFLIGHT';progress()
        engine.preflight(genes,cells(),label_rule_id=permit['label_rule_id'])
        if list(engine.shape)!=permit['shape']: raise ValueError('actual normalized shape differs')
        metadata.close();metadata=None
        stage='INGEST';progress()
        def lines():
            compressed=hashlib.sha256();before=rna.stat()
            class Hashed:
                def __init__(self,raw):self.raw=raw
                def read(self,n=-1):
                    b=self.raw.read(n);compressed.update(b);return b
            n=0
            with open(rna,'rb') as raw,gzip.GzipFile(fileobj=Hashed(raw),mode='rb') as source:
                while True:
                    b=source.readline(4097)
                    if not b:break
                    if len(b)>4096:raise ValueError('decompressed RNA line exceeds 4096 bytes')
                    n+=1
                    if n%2000000==0:progress(n)
                    yield b.decode('ascii')
            after=rna.stat()
            if (before.st_size,before.st_mtime_ns,before.st_ino)!=(after.st_size,after.st_mtime_ns,after.st_ino):
                raise ValueError('RNA identity changed while streaming')
            if compressed.hexdigest()!=permit['rna']['sha256']:raise ValueError('RNA compressed hash mismatch at EOF')
            progress(n,compressed_sha256=compressed.hexdigest())
        engine.ingest(lines(),format='triplets',expected_entries=None)
        actual=engine.db.execute('SELECT actual_entries FROM ingest_audit').fetchone()[0]
        stage='REDUCE';progress(actual_entries=actual)
        engine.reduce()
        stage='SCORE';progress(actual_entries=actual)
        names={'loss':'losses.csv','contrast':'contrasts.csv','zero':'zero_diagnostics.csv','columns':'group_column_diagnostics.csv'}
        def emit(table,row):
            if table not in handles:
                path=watch/(names[table]+'.partial')
                handle=open(path,'x',encoding='utf8',newline='')
                writer=csv.DictWriter(handle,fieldnames=list(row));writer.writeheader()
                handles[table]=(handle,writer)
            handles[table][1].writerow(row)
        counts=collections.Counter();support=collections.Counter()
        for table,row in engine.score_rows():
            emit(table,row);counts[table]+=1;support[(table,row['status'])]+=1
        for row in engine.diagnostics(): emit('columns',row);counts['columns']+=1
        if any(counts[k]!=n for k,n in dict(loss=1584,contrast=792,zero=264).items()):raise ValueError('frozen output-grid count mismatch')
        # Even an empty diagnostics table has explicit header, never a missing file.
        if 'columns' not in handles:
            handle=open(watch/(names['columns']+'.partial'),'x',encoding='utf8',newline='')
            writer=csv.DictWriter(handle,fieldnames=['context','rep','drug','dose','positive_columns','zero_library_columns'])
            writer.writeheader();handles['columns']=(handle,writer)
        for table,(handle,writer) in handles.items():
            handle.flush();os.fsync(handle.fileno());handle.close()
            path=watch/names[table];os.replace(watch/(names[table]+'.partial'),path)
            outputs[table]=dict(path=str(path),sha256=digest(path),rows=counts[table])
        handles.clear()
        engine._finish('SCORED')
        stage='COMPLETE';progress(actual_entries=actual)
        result=dict(status='COMPLETE_DESCRIPTIVE_EXACT_FILE_ONLY',permit_sha256=permit_sha256,
            label_rule_id=permit['label_rule_id'],label_rule_sha256=permit['label_rule_sha256'],
            author_adjusted_W_replicated=False,ancestry='UNKNOWN',reference_release='UNKNOWN',historical_exposure='UNKNOWN',
            independent_n='NOT_ESTABLISHED',confirmation=False,learned_model_qualification=False,
            higher_tier_readiness_established=False,held_test_closed_unscored=1354,
            input_pins={k:permit[k] for k in ('rna','metadata','metadata_diagnostics')},actual_entries=actual,
            support_status_counts=[dict(table=t,status=s,rows=n) for (t,s),n in sorted(support.items())],
            db_state=engine.db.execute('SELECT value FROM state').fetchone()[0],outputs=outputs,
            runtime_enforcement='external trusted root launcher; final job ledger required')
        atomic_json(watch/'RESULT.json',result)
        return result
    except BaseException as exc:
        for handle,writer in handles.values():
            try:handle.close()
            except Exception:pass
        if engine is not None:
            try:engine._failed()
            except Exception:pass
        atomic_json(watch/'FAILED.json',dict(status='FAILED_TERMINAL_NO_RETRY',stage=stage,error=str(exc),
            elapsed_seconds=time.monotonic()-start,held_test_closed_unscored=1354))
        raise
    finally:
        if metadata is not None: metadata.close()
        if engine is not None:engine.close()

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--permit',required=True);parser.add_argument('--permit-sha256',required=True)
    args=parser.parse_args()
    run(args.permit,args.permit_sha256)
