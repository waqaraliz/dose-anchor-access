"""Post hoc, separately admitted derived-means specificity diagnostics.

Reads finalized means only. No raw counts, fits, acquisition or held tests.
"""
from pathlib import Path
import argparse,csv,hashlib,itertools,json,math,sqlite3
from decimal import Decimal
import numpy as np

CONTEXTS=('A172','T98G','U87MG')
REPS=('rep1','rep2')
DOSES=('0.01','0.1','1','10')
QUERIES=('0.1','1')
METHODS=('anchor_mean','concentration_linear','log_linear')
POLICIES=('nearest','endpoints')
DRUGS=('AZ628','AZD7762','Alectinib','BID1870','BMS345541','DDR1IN','Doxorubicin','GSK690693','Infigratinib','KU55933','MK2206','Nintedanib','Nutlin3A','PHA767491','Palbociclib','RIPA56','Roscovitine','Salubrinal','Temozolomide','Temsirolimus','VE821','Volasertib')

def need(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def dump(p,obj):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(obj,f,indent=2,allow_nan=False)
def table(p,rows):
    need(len(rows)>0,'empty output')
    with Path(p).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def anchors(q,policy):
    return ('0.01','10') if policy=='endpoints' else (('0.01','1') if q=='0.1' else ('0.1','10'))
def weight(m,q,lo,hi):
    if m=='anchor_mean':return .5
    if m=='concentration_linear':return float((Decimal(q)-Decimal(lo))/(Decimal(hi)-Decimal(lo)))
    return math.log10(float(q)/float(lo))/math.log10(float(hi)/float(lo))
def mse(a,b):
    d=a-b
    return float(np.dot(d,d)/len(d))
def affine(a,b,w):return (1-w)*a+w*b
def rebase(pred,source_vehicle,target_vehicle):return pred-source_vehicle+target_vehicle
def complete_pool(valid,context,target):
    return tuple(d for d in DRUGS if d!=target and all((context,r,d,dose) in valid for r in REPS for dose in DOSES))
def readonly(path):
    db=sqlite3.connect(Path(path).resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
    db.execute('PRAGMA query_only=ON');db.execute('PRAGMA cache_size=-4096');db.execute('PRAGMA mmap_size=0');db.execute('PRAGMA temp_store=MEMORY')
    def guard(action,table,column,*rest):
        if action==sqlite3.SQLITE_READ and table not in {'state','genes','groups','denominators','means'}:return sqlite3.SQLITE_DENY
        return sqlite3.SQLITE_OK
    db.set_authorizer(guard)
    return db

def run(permit_path):
    p=json.loads(Path(permit_path).read_text())
    need(p['status']=='ROOT_AUTHORIZED_DERIVED_MEANS_SPECIFICITY','not admitted')
    for path,digest in p['pins'].items():need(sha(path)==digest,'pin mismatch '+path)
    out=Path(p['output_dir']);out.mkdir(exist_ok=False)
    db=readonly(p['analysis_db'])
    try:
        need(db.execute('SELECT value FROM state').fetchall()==[('SCORED',)],'not finalized')
        ng=db.execute('SELECT COUNT(*) FROM genes').fetchone()[0]
        need(ng==58347,'feature universe changed')
        group={gid:(ctx,rep,drug,dose) for gid,ctx,rep,drug,dose in db.execute('SELECT id,context,rep,drug,dose FROM groups')}
        denom={gid:(pos,zero) for gid,pos,zero in db.execute('SELECT gid,positive_cells,zero_cells FROM denominators')}
        valid={label:gid for gid,label in group.items() if denom[gid][0]>0}
        need(len(group)==524 and len(valid)==524,'admitted means support changed')
        pos={gid:i for i,gid in enumerate(sorted(group))}
        vectors=np.zeros((len(group),ng),dtype=np.float64)
        last=(0,0)
        for gid,gene,value in db.execute('SELECT gid,gene,value FROM means ORDER BY gid,gene'):
            need((gid,gene)>last and gid in pos and 1<=gene<=ng and math.isfinite(value) and 0<=value<=1,'invalid mean row')
            vectors[pos[gid],gene-1]=value;last=(gid,gene)
        need(np.all(np.abs(vectors.sum(axis=1)-1)<1e-8),'mean sum invariant')
        get=lambda label:vectors[pos[valid[label]]]
        pools={(ctx,d):complete_pool(valid,ctx,d) for ctx in CONTEXTS for d in DRUGS}
        poolrows=[dict(context=c,target_drug=d,pool_count=len(pool),pool_drugs=';'.join(pool)) for (c,d),pool in pools.items()]
        # Pool membership is fixed over all doses, both directions and policies.
        rows=[];agreement=[];original_checks=[]
        with Path(p['original_losses']).open(newline='',encoding='utf-8') as f:
            old={tuple(r[k] for k in ('context','rep','drug','query_uM','method','policy')):r for r in csv.DictReader(f)}
        for (ctx,drug),pool in pools.items():
            need(len(pool)>0,'no complete other-drug reference pool')
            background={}
            for rep,dose in itertools.product(REPS,DOSES):
                value=np.zeros(ng)
                for other in pool:value+=get((ctx,rep,other,dose))/len(pool)
                background[rep,dose]=value
            for target,q in itertools.product(REPS,QUERIES):
                qkey=(ctx,target,drug,q);tvkey=(ctx,target,'vehicle','0')
                y=get(qkey) if qkey in valid else None
                tv=get(tvkey) if tvkey in valid else None
                vloss=mse(tv,y) if y is not None and tv is not None else None
                for transfer,space,m,policy in itertools.product(('same_label','opposite_label'),('absolute','vehicle_rebased'),METHODS,POLICIES):
                    source=target if transfer=='same_label' else REPS[1-REPS.index(target)]
                    lo,hi=anchors(q,policy);w=weight(m,q,lo,hi)
                    svkey=(ctx,source,'vehicle','0')
                    for reference in ('drug_matched','other_drug_mean'):
                        required=[qkey]
                        if reference=='drug_matched':required += [(ctx,source,drug,d) for d in (lo,hi)]
                        if space=='vehicle_rebased':required += [svkey,tvkey]
                        missing=sorted(set(':'.join(x) for x in required if x not in valid))
                        loss=None
                        if not missing:
                            a,b=(get((ctx,source,drug,d)) if reference=='drug_matched' else background[source,d] for d in (lo,hi))
                            pred=affine(a,b,w)
                            if space=='vehicle_rebased':pred=rebase(pred,get(svkey),tv)
                            loss=mse(pred,y)
                            need(math.isfinite(loss) and loss>=0,'invalid loss')
                        row=dict(context=ctx,target_rep=target,source_rep=source,drug=drug,query_uM=q,transfer=transfer,space=space,method=m,policy=policy,reference=reference,anchor_low=lo,anchor_high=hi,high_weight=w,pool_count=len(pool),status='unsupported' if missing else 'supported',missing_groups=';'.join(missing),loss='' if loss is None else loss,vehicle_loss='' if vloss is None else vloss)
                        rows.append(row)
                        if transfer=='same_label' and space=='absolute' and reference=='drug_matched':
                            prior=old[ctx,target,drug,q,m,policy]
                            need((prior['status']=='supported')==(loss is not None),'original support differs')
                            if loss is not None:need(math.isclose(loss,float(prior['loss']),rel_tol=1e-9,abs_tol=1e-20),'original loss differs')
                            original_checks.append(loss is not None)
            for q in QUERIES:
                keys=[(ctx,r,drug,q) for r in REPS]+[(ctx,r,'vehicle','0') for r in REPS]
                supported=all(k in valid for k in keys)
                record=dict(context=ctx,drug=drug,query_uM=q,status='supported' if supported else 'unsupported',absolute_mse='',response_cosine='',response_norm_rep1='',response_norm_rep2='')
                if supported:
                    a,b=(get((ctx,r,drug,q)) for r in REPS)
                    da,dbb=(get((ctx,r,drug,q))-get((ctx,r,'vehicle','0')) for r in REPS)
                    norm_a=float(np.linalg.norm(da));norm_b=float(np.linalg.norm(dbb))
                    record.update(absolute_mse=mse(a,b),response_cosine=float(np.dot(da,dbb)/(norm_a*norm_b)) if norm_a>0 and norm_b>0 else '',response_norm_rep1=norm_a,response_norm_rep2=norm_b)
                agreement.append(record)
        need(len(rows)==12672 and len(original_checks)==1584,'planned output grid differs')
        bykey={}
        for row in rows:bykey.setdefault((row['context'],row['target_rep'],row['drug'],row['query_uM']),[]).append(row)
        common={q:{key for key,rr in bykey.items() if key[-1]==q and len(rr)==48 and all(r['status']=='supported' and r['vehicle_loss']!='' for r in rr)} for q in QUERIES}
        summary=[]
        for q,transfer,space,m,policy in itertools.product(QUERIES,('same_label','opposite_label'),('absolute','vehicle_rebased'),METHODS,POLICIES):
            for stratum in ('all',)+CONTEXTS:
                keys={k for k in common[q] if stratum=='all' or k[0]==stratum}
                need(len(keys)>0,'empty complete comparison stratum')
                pairs=[]
                for key in sorted(keys):
                    r={z['reference']:z for z in bykey[key] if (z['transfer'],z['space'],z['method'],z['policy'])==(transfer,space,m,policy)}
                    pairs.append((r['drug_matched']['loss'],r['other_drug_mean']['loss'],r['drug_matched']['vehicle_loss']))
                a,b,v=(math.fsum(pair[i] for pair in pairs)/len(pairs) for i in range(3))
                summary.append(dict(query_uM=q,transfer=transfer,space=space,method=m,policy=policy,stratum=stratum,common_labels=len(keys),planned_labels=132 if stratum=='all' else 44,matched_mean_mse=a,other_drug_mean_mse=b,vehicle_mean_mse=v,matched_over_other=b and a/b,matched_over_vehicle=v and a/v,matched_lower=sum(a<b for a,b,v in pairs),matched_higher=sum(a>b for a,b,v in pairs),ties=sum(a==b for a,b,v in pairs)))
        table(out/'LOSSES.csv',rows);table(out/'SUMMARY.csv',summary);table(out/'REFERENCE_POOLS.csv',poolrows);table(out/'LABEL_AGREEMENT.csv',agreement)
        dump(out/'RESULT.json',dict(status='PASS_DERIVED_MEANS_SPECIFICITY',protocol_sha256=sha(p['protocol']),permit_sha256=sha(permit_path),rows=len(rows),supported=sum(r['status']=='supported' for r in rows),common_labels={q:len(k) for q,k in common.items()},same_label_original_checks=len(original_checks),same_label_supported_checked=sum(original_checks),mean_groups=len(group),submitted_features=ng,held_test_closed_unscored=1354,raw_counts_read=False,independent_biology_established=False,analysis_is_post_hoc=True,outputs={name:sha(out/name) for name in ('LOSSES.csv','SUMMARY.csv','REFERENCE_POOLS.csv','LABEL_AGREEMENT.csv')}))
    finally:
        db.close()

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--permit',required=True);args=a.parse_args();run(args.permit)
