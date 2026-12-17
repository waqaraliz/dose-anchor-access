import json,numpy as np,csv
out=json.load(open('perlabel.json'))
rng=np.random.default_rng(20261201); B=10000
rows=[]
for q in (0.1,1.0):
    s=[o for o in out if o['q']==q]
    drugs=sorted(set(o['drug'] for o in s)); idx={d:[i for i,o in enumerate(s) if o['drug']==d] for d in drugs}
    veh=np.array([o['vehicle'] for o in s])
    draws=[np.concatenate([idx[d] for d in rng.choice(drugs,len(drugs))]) for _ in range(B)]
    for m in ('anchor_mean','concentration_linear','log_linear'):
        n=np.array([o[f'{m}|nearest'] for o in s]); e=np.array([o[f'{m}|endpoints'] for o in s])
        def stats(ii): return (1-n[ii].mean()/e[ii].mean(), n[ii].mean()/veh[ii].mean(), e[ii].mean()/veh[ii].mean())
        pt=stats(np.arange(len(s)))
        bs=np.array([stats(ii) for ii in draws])
        lo,hi=np.percentile(bs,[2.5,97.5],axis=0)
        rows.append(dict(query_uM=q,rule=m,labels=len(s),drugs=len(drugs),
            reduction=pt[0],red_lo=lo[0],red_hi=hi[0],prob_reduction_pos=float((bs[:,0]>0).mean()),
            near_over_veh=pt[1],nv_lo=lo[1],nv_hi=hi[1],end_over_veh=pt[2],ev_lo=lo[2],ev_hi=hi[2]))
w=csv.DictWriter(open('Supplementary_Table_S7_bootstrap.csv','w',newline=''),fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
for r in rows: print(r['query_uM'],r['rule'],r['drugs'],'red %.1f%% [%.1f, %.1f] p+=%.3f | near/veh %.3f [%.3f,%.3f] | end/veh %.3f [%.3f,%.3f]'%(100*r['reduction'],100*r['red_lo'],100*r['red_hi'],r['prob_reduction_pos'],r['near_over_veh'],r['nv_lo'],r['nv_hi'],r['end_over_veh'],r['ev_lo'],r['ev_hi']))
