import os
from pathlib import Path
DATA = Path(os.environ.get("DOSE_ANCHOR_DATA", "data"))        # processed data from Zenodo
RESULTS = Path(os.environ.get("DOSE_ANCHOR_RESULTS", "results")); RESULTS.mkdir(parents=True, exist_ok=True)
import numpy as np, math, itertools, csv, json
from decimal import Decimal
doses=['0.00318','0.01004','0.03174','0.10029','0.31691','1.00144','3.16456','10']
M={};drugs=None
for b in '123':
    d=np.load(str(DATA / "u2os" / f"batch_{b}_means.npz"),allow_pickle=False)
    A=np.array(d['means']);tr,ds=list(d['treatment']),list(d['dose']); M[b]={(t,x):A[i] for i,(t,x) in enumerate(zip(tr,ds))}
    drugs=sorted({t for t in tr if t!='DMSO'})
def w(m,q,a,b):
    if m=='am': return .5
    if m=='cl': return float((Decimal(q)-Decimal(a))/(Decimal(b)-Decimal(a)))
    return math.log(float(q)/float(a))/math.log(float(b)/float(a))
mse=lambda p,y: float(np.dot(p-y,p-y)/len(y))
# check primary reproduces
for b in '123':
    n=e=0
    for dr in drugs:
        for i in range(1,7):
            q=doses[i];y=M[b][dr,q]
            for (a,c),acc in (((doses[i-1],doses[i+1]),'n'),((doses[0],doses[7]),'e')):
                ww=w('cl',q,a,c);l=mse((1-ww)*M[b][dr,a]+ww*M[b][dr,c],y)
                if acc=='n': n+=l
                else: e+=l
    print("check prep",b,round(n/e,3))
# A: anchor gap k on queries idx 2..5 (k=1,2 both available), k=3 on idx 3,4
res={}
for m in ('cl','am','ll'):
  for b in '123':
    for k,idx in ((1,[2,3,4,5]),(2,[2,3,4,5]),('E',[2,3,4,5]),(1,[3,4]),(2,[3,4]),(3,[3,4]),('E',[3,4])):
        tot=0
        for dr in drugs:
            for i in idx:
                q=doses[i]; a,c=(doses[0],doses[7]) if k=='E' else (doses[i-k],doses[i+k])
                ww=w(m,q,a,c); tot+=mse((1-ww)*M[b][dr,a]+ww*M[b][dr,c],M[b][dr,q])
        res[(m,b,k,tuple(idx))]=tot/(len(drugs)*len(idx))
for m in ('cl','am','ll'):
    print("\nrule",m)
    for idx in ([2,3,4,5],[3,4]):
        for b in '123':
            ks=[1,2,'E'] if len(idx)==4 else [1,2,3,'E']
            base=res[(m,b,1,tuple(idx))]
            print(idx,b," ".join(f"k{k}:{res[(m,b,k,tuple(idx))]/base:.2f}" for k in ks), " vsE:"," ".join(f"k{k}:{100*(1-res[(m,b,k,tuple(idx))]/res[(m,b,'E',tuple(idx))]):.1f}%" for k in ks if k!='E'))
# B: noise floor: between-preparation MSE of the same drug-dose query profile, vs nearer anchor error
pair=[];near=[];veh=[]
for dr in drugs:
    for i in range(1,7):
        q=doses[i]
        for b1,b2 in itertools.combinations('123',2): pair.append(mse(M[b1][dr,q],M[b2][dr,q]))
for b in '123':
    for dr in drugs:
        for i in range(1,7):
            q=doses[i];a,c=doses[i-1],doses[i+1];ww=w('cl',q,a,c)
            near.append(mse((1-ww)*M[b][dr,a]+ww*M[b][dr,c],M[b][dr,q]))
print("\nmean between-prep MSE",np.mean(pair),"mean nearer cl MSE",np.mean(near),"ratio",np.mean(near)/np.mean(pair))
for b in '123':
    print("vehicle prep",b,np.mean([mse(M[b]['DMSO','0'],M[b][dr,doses[i]]) for dr in drugs for i in range(1,7)]))
# C: alternative metrics: Pearson r of vehicle-relative response; MSE on log1p(1e4*x)
for metric in ('pearson_delta','mse_log'):
    print("\n",metric)
    for m in ('cl','am','ll'):
        out=[]
        for b in '123':
            v=M[b]['DMSO','0']; acc={'n':[],'e':[]}
            for dr in drugs:
                for i in range(1,7):
                    q=doses[i];y=M[b][dr,q]
                    for (a,c),pol in (((doses[i-1],doses[i+1]),'n'),((doses[0],doses[7]),'e')):
                        ww=w(m,q,a,c);p=(1-ww)*M[b][dr,a]+ww*M[b][dr,c]
                        if metric=='pearson_delta': s=np.corrcoef(p-v,y-v)[0,1]
                        else: s=mse(np.log1p(1e4*p),np.log1p(1e4*y))
                        acc[pol].append(s)
            n,e=np.mean(acc['n']),np.mean(acc['e'])
            better=sum((x>y) if metric=='pearson_delta' else (x<y) for x,y in zip(acc['n'],acc['e']))
            out.append(f"prep{b} near={n:.3f} end={e:.3f} {'ratio=%.2f'%(n/e) if metric=='mse_log' else ''} nearer_better={better}/84")
        print(m,"; ".join(out))
