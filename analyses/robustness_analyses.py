import os
from pathlib import Path
DATA = Path(os.environ.get("DOSE_ANCHOR_DATA", "data"))        # processed data from Zenodo
RESULTS = Path(os.environ.get("DOSE_ANCHOR_RESULTS", "results")); RESULTS.mkdir(parents=True, exist_ok=True)
import numpy as np, math, sqlite3, json, csv, collections
import pandas as pd
from decimal import Decimal
rng_seed=20261201; B=10000
out={}
# ---------------- U2OS
doses=['0.00318','0.01004','0.03174','0.10029','0.31691','1.00144','3.16456','10']
M={}
for b in '123':
    d=np.load(str(DATA / "u2os" / f"batch_{b}_means.npz"),allow_pickle=False); A=np.array(d['means'])
    M[b]={(t,x):A[i] for i,(t,x) in enumerate(zip(list(d['treatment']),list(d['dose'])))}
drugs=sorted({t for (t,x) in M['1'] if t!='DMSO'})
def w(m,q,a,c):
    if m=='am': return .5
    if m=='cl': return float((Decimal(q)-Decimal(a))/(Decimal(c)-Decimal(a)))
    return math.log(float(q)/float(a))/math.log(float(c)/float(a))
mse=lambda p,y: float(np.dot(p-y,p-y)/len(y))
def pred(b,src,m,q,a,c,pool=None):
    ww=w(m,q,a,c)
    if pool is None: A_,C_=M[b][src,a],M[b][src,c]
    else: A_=np.mean([M[b][o,a] for o in pool],axis=0); C_=np.mean([M[b][o,c] for o in pool],axis=0)
    return (1-ww)*A_+ww*C_
G=len(M['1'][drugs[0],doses[0]])
def ranks(v): return pd.Series(v).rank(method='average').to_numpy()
def spear(a,b): return float(np.corrcoef(ranks(a),ranks(b))[0,1])
u2={"boot":{},"perdrug":{},"spearman":{},"top1":{}}
rng=np.random.default_rng(rng_seed)
for ref in ('dm','od'):
  for b in '123':
    n=[];e=[]
    for dr in drugs:
      pool=None if ref=='dm' else [o for o in drugs if o!=dr]
      nn=[mse(pred(b,dr,'cl',doses[i],doses[i-1],doses[i+1],pool),M[b][dr,doses[i]]) for i in range(1,7)]
      ee=[mse(pred(b,dr,'cl',doses[i],doses[0],doses[7],pool),M[b][dr,doses[i]]) for i in range(1,7)]
      n.append(np.mean(nn)); e.append(np.mean(ee))
    n=np.array(n);e=np.array(e)
    idx=rng.integers(0,14,size=(B,14)); r=n[idx].mean(1)/e[idx].mean(1)
    u2["boot"][f"{ref}_prep{b}"]=dict(ratio=n.mean()/e.mean(),lo=float(np.percentile(r,2.5)),hi=float(np.percentile(r,97.5)))
    if ref=='dm': u2["perdrug"][b]=list(n/e)
# spearman & top-1% exclusion (drug-matched, all rules)
k=int(math.ceil(0.01*G))
for m in ('cl','am','ll'):
  for b in '123':
    v=M[b]['DMSO','0']; keep=np.argsort(v)[:-k]
    sn=[];se=[];tn=[];te=[]
    for dr in drugs:
      for i in range(1,7):
        q=doses[i];y=M[b][dr,q]
        pn=pred(b,dr,m,q,doses[i-1],doses[i+1]); pe=pred(b,dr,m,q,doses[0],doses[7])
        sn.append(spear(pn-v,y-v)); se.append(spear(pe-v,y-v))
        tn.append(mse(pn[keep],y[keep])); te.append(mse(pe[keep],y[keep]))
    u2["spearman"][f"{m}_prep{b}"]=dict(near=float(np.mean(sn)),end=float(np.mean(se)),better=int(sum(a>c for a,c in zip(sn,se))),n=len(sn))
    u2["top1"][f"{m}_prep{b}"]=dict(ratio=float(np.mean(tn)/np.mean(te)),better=int(sum(a<c for a,c in zip(tn,te))),n=len(tn))
gm=np.exp(np.mean(np.log(np.array([u2["perdrug"][b] for b in '123'])),axis=0))
allr=np.concatenate([u2["perdrug"][b] for b in '123'])
u2["dist"]=dict(pairs_median=float(np.median(allr)),pairs_q1=float(np.percentile(allr,25)),pairs_q3=float(np.percentile(allr,75)),pairs_min=float(allr.min()),pairs_max=float(allr.max()),drug_gm_median=float(np.median(gm)),drug_gm_min=float(gm.min()),drug_gm_max=float(gm.max()),drugs_gm_below1=int((gm<1).sum()))
out["u2os"]=u2
# ---------------- single-cell
c=sqlite3.connect(str(DATA / "single_cell" / "group_means.sqlite")); Gs=58347
groups={r[0]:r[1:] for r in c.execute('select id,context,rep,drug,dose from groups')}
key={(ctx,rep,drug,float(dose)):g for g,(ctx,rep,drug,dose) in groups.items()}
S=np.zeros((max(groups)+1,Gs))
for g,gene,val in c.execute('select gid,gene,value from means'): S[g,gene-1]=val
veh=[d for (ctx,rep,d,dose) in key if dose==0.0][0]
def ws(m,q,a,b):
    if m=='am':return .5
    if m=='cl':return (q-a)/(b-a)
    return math.log(q/a)/math.log(b/a)
anch={0.1:{'n':(0.01,1.0),'e':(0.01,10.0)},1.0:{'n':(0.1,10.0),'e':(0.01,10.0)}}
sdr=sorted({d for (_,_,d,_) in key if d!=veh}); CL=('A172','T98G','U87MG')
ks=int(math.ceil(0.01*Gs)); sc={"twoway":{},"spearman":{},"top1":{}}
rng=np.random.default_rng(rng_seed)
for q in (0.1,1.0):
  for m in ('am','cl','ll'):
    rows=[]
    for ctx in CL:
      for rep in ('rep1','rep2'):
        vk=key.get((ctx,rep,veh,0.0))
        for d in sdr:
          need=[(ctx,rep,d,q)]+[(ctx,rep,d,x) for pol in 'ne' for x in anch[q][pol]]
          if vk is None or any(kk not in key for kk in need): continue
          y=S[key[(ctx,rep,d,q)]];V=S[vk]; keep=np.argsort(V)[:-ks]; r={}
          for pol in 'ne':
            a,b_=anch[q][pol];ww=ws(m,q,a,b_);p=(1-ww)*S[key[(ctx,rep,d,a)]]+ww*S[key[(ctx,rep,d,b_)]]
            r[pol]=(mse(p,y),spear(p-V,y-V),mse(p[keep],y[keep]))
          rows.append((ctx,d,r['n'],r['e']))
    n=np.array([x[2] for x in rows]);e=np.array([x[3] for x in rows])
    sc["spearman"][f"{q:g}_{m}"]=dict(near=float(n[:,1].mean()),end=float(e[:,1].mean()),better=int((n[:,1]>e[:,1]).sum()),n=len(n))
    sc["top1"][f"{q:g}_{m}"]=dict(ratio=float(n[:,2].mean()/e[:,2].mean()),red=float(1-n[:,2].mean()/e[:,2].mean()),n=len(n))
    # two-way bootstrap over cell lines and drugs
    ci=np.array([CL.index(x[0]) for x in rows]); di=np.array([sdr.index(x[1]) for x in rows])
    N=n[:,0];E=e[:,0]; reds=[]
    for _ in range(B):
        cs=np.bincount(rng.integers(0,3,3),minlength=3); ds=np.bincount(rng.integers(0,len(sdr),len(sdr)),minlength=len(sdr))
        wt=cs[ci]*ds[di]
        if wt.sum()==0: continue
        reds.append(1-(wt*N).sum()/(wt*E).sum())
    sc["twoway"][f"{q:g}_{m}"]=dict(red=float(1-N.mean()/E.mean()),lo=float(np.percentile(reds,2.5)),hi=float(np.percentile(reds,97.5)),n=len(N))
out["sc"]=sc
json.dump(out,open(str(RESULTS / "robustness_results.json"),"w"),indent=1)
print(json.dumps(out,indent=1)[:6000])
