"""Frozen independent-culture-batch directional replication, no learned model."""
from pathlib import Path
from decimal import Decimal
import csv,gc,itertools,json,math
import numpy as np
from streaming_decode_v2 import H,need,digest,decode,binding,idhash
from bounded_plate_reduction_v2 import groups_iter

METHODS=('concentration_linear','anchor_mean','log_linear')
POLICIES=('nearest','endpoints')
BATCHES=('1','2','3')
def affine(a,b,w):return (1-w)*a+w*b
def loss(a,b):
    d=a-b
    return float(np.dot(d,d)/len(d))
def bounds(doses,q,policy):
    i=doses.index(q)
    return (doses[0],doses[-1]) if policy=='endpoints' else (doses[i-1],doses[i+1])
def weight(method,q,lo,hi):
    if method=='anchor_mean':return .5
    if method=='concentration_linear':return float((Decimal(q)-Decimal(lo))/(Decimal(hi)-Decimal(lo)))
    return math.log(float(q)/float(lo))/math.log(float(hi)/float(lo))
def primary_sign(differences,complete):
    if not complete:return None,None
    need(len(differences)==3 and all(math.isfinite(x) for x in differences),'three finite batch contrasts required')
    wins=sum(x<0 for x in differences)
    return wins,sum(math.comb(3,k) for k in range(wins,4))/8
def write_csv(path,rows):
    need(bool(rows),'empty output')
    with path.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def plate_means(matrix,libraries,meta,groups):
    result=np.zeros((len(groups),matrix.shape[0]),dtype=np.float64);supported=np.zeros(len(groups),dtype=bool);diagnostics=[]
    for i,(drug,dose) in enumerate(groups):
        selected=[j for j,r in enumerate(meta) if (r['treatment'],r['treatment_dose'])==(drug,dose)]
        need(len(selected)==(24 if drug=='DMSO' else 3),'unbalanced metadata condition')
        positive=[j for j in selected if libraries[j]>0]
        supported[i]=bool(positive)
        for j in positive:result[i]+=matrix[:,j]/float(libraries[j])/len(positive)
        diagnostics.append(dict(treatment=drug,dose_uM=dose,planned_wells=len(selected),positive_wells=len(positive),zero_wells=len(selected)-len(positive)))
    return result,supported,diagnostics

def main():
    p=json.loads((H/'ANALYSIS_ADMISSION.json').read_text());need(p['status']=='ROOT_ADMITTED_INDEPENDENT_BATCH_DIRECTIONAL_ANALYSIS','not admitted')
    for path,want in p['pins'].items():need(digest(path)==want,'source/input pin changed '+path)
    structural=json.loads((H/'structural_replacement/outputs/RESULT.json').read_text());need(structural['status']=='PASS_EXACT_SCHEMA_AND_JOINS','actual schema did not pass')
    protocol=json.loads((H/'PROTOCOL_V2.json').read_text());doses=protocol['doses_uM'];queries=doses[1:-1]
    meta=list(csv.DictReader((H/'sources/drugseq2022_meta.csv').open(newline='')))
    drugs=sorted({r['treatment'] for r in meta if r['treatment']!='DMSO'})
    need(len(drugs)==14 and len(queries)==6,'frozen design differs')
    groups=list(itertools.product(drugs,doses))+[('DMSO','0')];gidx={k:i for i,k in enumerate(groups)}
    receipt=json.loads((H/'acquisition/files/RECEIPT.json').read_text());items={x['filename'].removeprefix('flowcell_4000_UMI_decode_').removesuffix('.RData'):x for x in receipt['records']}
    out=H/'analysis/outputs';out.mkdir(exist_ok=False)
    ng=structural['features'];batch_files={};valid={};columns=[];means_records=[]
    for batch in BATCHES:
        batch_mean=np.zeros((len(groups),ng),dtype=np.float64);batch_support=np.ones(len(groups),dtype=bool)
        plates=sorted({r['plate_barcode'] for r in meta if r['batch']==batch});need(len(plates)==3,'batch requires3plates')
        for plate in plates:
            item=items[plate];subset=[r for r in meta if r['plate_barcode']==plate]
            a,g,w=decode(item['local'],item['sha256']);matrix,lib,canonical,record=binding(a,g,w,subset)
            need(canonical==structural['gene_ids'],'structural feature binding changed')
            for group_i,group_value,group_ok,group_diag in groups_iter(matrix,lib,subset,groups):
                batch_mean[group_i]+=group_value/3;batch_support[group_i] &= group_ok
                columns.append(dict(batch=batch,plate=plate,**group_diag))
            del a,g,w,matrix,lib,group_value;gc.collect()
        for i,(drug,dose) in enumerate(groups):
            valid[batch,drug,dose]=bool(batch_support[i])
            if batch_support[i]:need(abs(float(batch_mean[i].sum())-1)<1e-8,'positive mean does not sum1')
            else:batch_mean[i]=np.nan
            means_records.append(dict(batch=batch,treatment=drug,dose_uM=dose,status='supported' if batch_support[i] else 'unsupported'))
        file=out/f'batch_{batch}_means.npz'
        np.savez_compressed(file,means=batch_mean,supported=batch_support,gene_ids=np.asarray(structural['gene_ids'],dtype=str),treatment=np.asarray([x[0] for x in groups]),dose=np.asarray([x[1] for x in groups]))
        batch_files[batch]=file
        del batch_mean,batch_support;gc.collect()
        print('REDUCED_BATCH',batch,flush=True)
    pools={drug:[other for other in drugs if other!=drug and all(valid[b,other,d] for b in BATCHES for d in doses)] for drug in drugs}
    need(all(len(v)>0 for v in pools.values()),'no complete target-excluded pool')
    rows=[];vehicles=[]
    for batch in BATCHES:
        with np.load(batch_files[batch],allow_pickle=False) as data:mean=data['means']
        for drug,q in itertools.product(drugs,queries):
            get=lambda d:mean[gidx[drug,d]]
            yok=valid[batch,drug,q];vok=yok and valid[batch,'DMSO','0']
            vloss=loss(mean[gidx['DMSO','0']],get(q)) if vok else ''
            vehicles.append(dict(batch=batch,treatment=drug,query_uM=q,status='supported' if vok else 'unsupported',loss=vloss))
            for method,policy,reference in itertools.product(METHODS,POLICIES,('drug_matched','other_drug_mean')):
                lo,hi=bounds(doses,q,policy);w=weight(method,q,lo,hi)
                missing=[f'{batch}:{drug}:{d}' for d in (q,lo,hi) if not valid[batch,drug,d]] if reference=='drug_matched' else ([f'{batch}:{drug}:{q}'] if not yok else [])
                actual=''
                if not missing:
                    if reference=='drug_matched':a,b=get(lo),get(hi)
                    else:
                        a=np.zeros(ng);b=np.zeros(ng)
                        for other in pools[drug]:a+=mean[gidx[other,lo]]/len(pools[drug]);b+=mean[gidx[other,hi]]/len(pools[drug])
                    actual=loss(affine(a,b,w),get(q));need(math.isfinite(actual) and actual>=0,'invalid loss')
                rows.append(dict(batch=batch,treatment=drug,query_uM=q,method=method,policy=policy,reference=reference,anchor_low=lo,anchor_high=hi,high_weight=w,pool_drugs=len(pools[drug]),status='unsupported' if missing else 'supported',missing_groups=';'.join(sorted(set(missing))),loss=actual,vehicle_loss=vloss))
        del mean;gc.collect()
    need(len(rows)==3024 and len(vehicles)==252,'planned output grid changed')
    bykey={}
    for r in rows:bykey.setdefault((r['treatment'],r['query_uM']),[]).append(r)
    common={key for key,rr in bykey.items() if len(rr)==36 and all(x['status']=='supported' and x['vehicle_loss']!='' for x in rr)}
    complete_drugs=[drug for drug in drugs if all((drug,q) in common for q in queries)]
    primary_complete=len(complete_drugs)==14
    lookup={(r['batch'],r['treatment'],r['query_uM'],r['method'],r['policy'],r['reference']):r for r in rows}
    contrasts=[];summary=[]
    for batch,method,reference in itertools.product(BATCHES,METHODS,('drug_matched','other_drug_mean')):
        drugpairs=[]
        for drug in complete_drugs:
            a,b=(math.fsum(lookup[batch,drug,q,method,pol,reference]['loss'] for q in queries)/6 for pol in POLICIES)
            drugpairs.append((a,b));contrasts.append(dict(batch=batch,treatment=drug,method=method,reference=reference,status='supported_common_panel',summary_scope='COMPLETE_FIXED_PANEL' if primary_complete else 'EXPLORATORY_COMPLETE_CASE_ONLY',missing_common_queries='',query_count=6,nearest_mean_mse=a,endpoints_mean_mse=b,nearest_minus_endpoints=a-b,nearest_over_endpoints=a/b if b else ''))
        for drug in drugs:
            if drug not in complete_drugs:
                contrasts.append(dict(batch=batch,treatment=drug,method=method,reference=reference,status='unsupported_common_panel',summary_scope='EXPLORATORY_COMPLETE_CASE_ONLY',missing_common_queries=';'.join(q for q in queries if (drug,q) not in common),query_count=0,nearest_mean_mse='',endpoints_mean_mse='',nearest_minus_endpoints='',nearest_over_endpoints=''))
        a,b=(math.fsum(z[i] for z in drugpairs)/len(drugpairs) for i in (0,1)) if drugpairs else ('','')
        summary.append(dict(batch=batch,method=method,reference=reference,complete_drugs=len(complete_drugs),planned_drugs=14,queries_per_drug=6,primary_completeness='complete' if primary_complete else 'INCOMPLETE',summary_scope='COMPLETE_FIXED_PANEL' if primary_complete else 'EXPLORATORY_COMPLETE_CASE_ONLY',nearest_mean_mse=a,endpoints_mean_mse=b,nearest_minus_endpoints=a-b if drugpairs else '',nearest_over_endpoints=a/b if drugpairs and b else '',drug_lower=sum(x<y for x,y in drugpairs),drug_higher=sum(x>y for x,y in drugpairs),ties=sum(x==y for x,y in drugpairs)))
    primary=[r for r in summary if r['method']=='concentration_linear' and r['reference']=='drug_matched']
    wins,sign_p=primary_sign([r['nearest_minus_endpoints'] for r in primary] if primary_complete else [],primary_complete)
    write_csv(out/'LOSSES.csv',rows);write_csv(out/'VEHICLE.csv',vehicles);write_csv(out/'PLATE_WELL_DIAGNOSTICS.csv',columns);write_csv(out/'MEAN_STATUS.csv',means_records)
    write_csv(out/'BATCH_SUMMARY.csv',summary)
    if contrasts:write_csv(out/'DRUG_CONTRASTS.csv',contrasts)
    with (out/'REFERENCE_POOLS.json').open('x') as f:json.dump(pools,f,indent=2)
    result=dict(status='COMPLETE_INDEPENDENT_CULTURE_BATCH_DIRECTIONAL_REPLICATION',primary_status='COMPLETE' if primary_complete else 'INCOMPLETE_NO_CONFIRMATORY_PRIMARY_AGGREGATE',primary_rule='concentration_linear',primary_batches=primary if primary_complete else None,primary_favorable_batches=wins,exact_one_sided_sign_p=sign_p,min_possible_sign_p=.125,reported_independent_culture_batches=3,independence_condition='Conditional on primary authors independent preparation report; same U2OS line, no donor diversity',supported_primary_drugs=len(complete_drugs),planned_primary_drugs=14,complete_primary_drugs=complete_drugs,excluded_primary_drugs=[d for d in drugs if d not in complete_drugs],submitted_nonERCC_features=ng,loss_rows=len(rows),loss_supported=sum(r['status']=='supported' for r in rows),common_drug_query_keys=len(common),held_test_closed_unscored=1354,named_drug_biology_confirmed=False,learned_DoseFlow_confirmed=False,powered_biological_confirmation=False,historical_exposure='UNKNOWN',protocol_sha256=digest(H/'PROTOCOL_V2.json'),clarification_sha256=digest(H/'PREACQUISITION_CLARIFICATIONS.json'),analysis_admission_sha256=digest(H/'ANALYSIS_ADMISSION.json'),outputs={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()})
    with (out/'RESULT.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
if __name__=='__main__':main()
