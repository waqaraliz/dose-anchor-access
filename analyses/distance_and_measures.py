import os
from pathlib import Path
DATA = Path(os.environ.get("DOSE_ANCHOR_DATA", "data"))        # processed data from Zenodo
RESULTS = Path(os.environ.get("DOSE_ANCHOR_RESULTS", "results")); RESULTS.mkdir(parents=True, exist_ok=True)
import numpy as np, math, itertools, csv, sqlite3, collections
from decimal import Decimal
OUT=str(RESULTS / "distance_and_measures"); import os; os.makedirs(OUT,exist_ok=True)
doses=['0.00318','0.01004','0.03174','0.10029','0.31691','1.00144','3.16456','10']
M={}
for b in '123':
    d=np.load(str(DATA / "u2os" / f"batch_{b}_means.npz"),allow_pickle=False); A=np.array(d['means'])
    M[b]={(t,x):A[i] for i,(t,x) in enumerate(zip(list(d['treatment']),list(d['dose'])))}
drugs=sorted({t for (t,x) in M['1'] if t!='DMSO'})
def w(m,q,a,b):
    if m=='am': return .5
    if m=='cl': return float((Decimal(q)-Decimal(a))/(Decimal(b)-Decimal(a)))
    return math.log(float(q)/float(a))/math.log(float(b)/float(a))
mse=lambda p,y: float(np.dot(p-y,p-y)/len(y))
def pred(b,dr,m,q,a,c): ww=w(m,q,a,c); return (1-ww)*M[b][dr,a]+ww*M[b][dr,c]
rows=[]
for m in ('cl','am','ll'):
  for b in '123':
    for idxs,ks in (([2,3,4,5],[1,2,'E']),([3,4],[1,2,3,'E'])):
      vals={}
      for k in ks:
        tot=[]
        for dr in drugs:
          for i in idxs:
            q=doses[i]; a,c=(doses[0],doses[7]) if k=='E' else (doses[i-k],doses[i+k]); tot.append(mse(pred(b,dr,m,q,a,c),M[b][dr,q]))
        vals[k]=np.mean(tot)
      for k in ks: rows.append(dict(rule=m,prep=b,queries=len(idxs),k=k,mean_mse=vals[k],ratio_to_adjacent=vals[k]/vals[1],reduction_vs_endpoint=1-vals[k]/vals['E']))
with open(f"{OUT}/distance.csv","w",newline="") as f: w_=csv.DictWriter(f,fieldnames=rows[0]); w_.writeheader(); w_.writerows(rows)
rows=[]
for m in ('cl','am','ll'):
  for b in '123':
    for i in range(1,7):
      q=doses[i]; n=[];e=[]
      for dr in drugs:
        n.append(mse(pred(b,dr,m,q,doses[i-1],doses[i+1]),M[b][dr,q])); e.append(mse(pred(b,dr,m,q,doses[0],doses[7]),M[b][dr,q]))
      rows.append(dict(rule=m,prep=b,query=q,reduction=1-np.mean(n)/np.mean(e),drugs_lower=sum(x<y for x,y in zip(n,e))))
with open(f"{OUT}/perquery.csv","w",newline="") as f: w_=csv.DictWriter(f,fieldnames=rows[0]); w_.writeheader(); w_.writerows(rows)
rows=[]
for m in ('cl','am','ll'):
  for b in '123':
    v=M[b]['DMSO','0']; acc={'n':[],'e':[]}
    for dr in drugs:
      for i in range(1,7):
        q=doses[i];y=M[b][dr,q]
        for (a,c),pol in (((doses[i-1],doses[i+1]),'n'),((doses[0],doses[7]),'e')):
          p=pred(b,dr,m,q,a,c); acc[pol].append((np.corrcoef(p-v,y-v)[0,1],mse(np.log1p(1e4*p),np.log1p(1e4*y))))
    n=np.array(acc['n']);e=np.array(acc['e'])
    rows.append(dict(screen='U2OS',setting='prep'+b,rule=m,corr_near=n[:,0].mean(),corr_end=e[:,0].mean(),log_ratio=n[:,1].mean()/e[:,1].mean(),units=len(n),corr_better=int((n[:,0]>e[:,0]).sum()),log_better=int((n[:,1]<e[:,1]).sum())))
# single-cell
c=sqlite3.connect(str(DATA / "single_cell" / "group_means.sqlite")); G=58347
groups={r[0]:r[1:] for r in c.execute('select id,context,rep,drug,dose from groups')}
key={(ctx,rep,drug,float(dose)):g for g,(ctx,rep,drug,dose) in groups.items()}
S=np.zeros((max(groups)+1,G))
for g,gene,val in c.execute('select gid,gene,value from means'): S[g,gene-1]=val
veh=[d for (ctx,rep,d,dose) in key if dose==0.0][0]
def ws(m,q,a,b):
    if m=='am':return .5
    if m=='cl':return (q-a)/(b-a)
    return math.log(q/a)/math.log(b/a)
anch={0.1:{'n':(0.01,1.0),'e':(0.01,10.0)},1.0:{'n':(0.1,10.0),'e':(0.01,10.0)}}
sdr=sorted({d for (_,_,d,_) in key if d!=veh})
for q in (0.1,1.0):
  for m in ('cl','am','ll'):
    acc={'n':[],'e':[]}
    for ctx in ('A172','T98G','U87MG'):
      for rep in ('rep1','rep2'):
        vk=key.get((ctx,rep,veh,0.0))
        for d in sdr:
          need=[(ctx,rep,d,q)]+[(ctx,rep,d,x) for pol in 'ne' for x in anch[q][pol]]
          if vk is None or any(k not in key for k in need): continue
          y=S[key[(ctx,rep,d,q)]];V=S[vk]
          for pol in 'ne':
            a,b_=anch[q][pol];ww=ws(m,q,a,b_);p=(1-ww)*S[key[(ctx,rep,d,a)]]+ww*S[key[(ctx,rep,d,b_)]]
            acc[pol].append((np.corrcoef(p-V,y-V)[0,1],mse(np.log1p(1e4*p),np.log1p(1e4*y)),mse(p,y)))
    n=np.array(acc['n']);e=np.array(acc['e'])
    rows.append(dict(screen='single-cell',setting=f'{q:g} uM',rule=m,corr_near=n[:,0].mean(),corr_end=e[:,0].mean(),log_ratio=n[:,1].mean()/e[:,1].mean(),units=len(n),corr_better=int((n[:,0]>e[:,0]).sum()),log_better=int((n[:,1]<e[:,1]).sum())))
with open(f"{OUT}/alt_measures.csv","w",newline="") as f: w_=csv.DictWriter(f,fieldnames=rows[0]); w_.writeheader(); w_.writerows(rows)
print("done")
