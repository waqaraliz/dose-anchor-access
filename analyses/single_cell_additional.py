import os
from pathlib import Path
DATA = Path(os.environ.get("DOSE_ANCHOR_DATA", "data"))        # processed data from Zenodo
RESULTS = Path(os.environ.get("DOSE_ANCHOR_RESULTS", "results")); RESULTS.mkdir(parents=True, exist_ok=True)
import sqlite3,numpy as np,math,collections
c=sqlite3.connect(str(DATA / "single_cell" / "group_means.sqlite")); G=58347
groups={r[0]:r[1:] for r in c.execute('select id,context,rep,drug,dose from groups')}
key={(ctx,rep,drug,float(dose)):g for g,(ctx,rep,drug,dose) in groups.items()}
M=np.zeros((max(groups)+1,G))
for g,gene,v in c.execute('select gid,gene,value from means'): M[g,gene-1]=v
vehname=[d for (ctx,rep,d,dose) in key if dose==0.0][0]
def w(m,q,a,b):
    if m=='am':return .5
    if m=='cl':return (q-a)/(b-a)
    return math.log(q/a)/math.log(b/a)
anch={0.1:{'n':(0.01,1.0),'e':(0.01,10.0)},1.0:{'n':(0.1,10.0),'e':(0.01,10.0)}}
mse=lambda p,y: float(np.dot(p-y,p-y)/len(y))
drugs=sorted({d for (_,_,d,_) in key if d!=vehname})
for q in (0.1,1.0):
    for m in ('am','cl','ll'):
        acc=collections.defaultdict(list)
        for ctx in ('A172','T98G','U87MG'):
            for rep in ('rep1','rep2'):
                v=key.get((ctx,rep,vehname,0.0))
                for d in drugs:
                    need=[(ctx,rep,d,q)]+[(ctx,rep,d,x) for pol in 'ne' for x in anch[q][pol]]
                    if v is None or any(k not in key for k in need): continue
                    y=M[key[(ctx,rep,d,q)]];V=M[v];row={}
                    for pol in 'ne':
                        a,b=anch[q][pol];ww=w(m,q,a,b);p=(1-ww)*M[key[(ctx,rep,d,a)]]+ww*M[key[(ctx,rep,d,b)]]
                        row[pol]=(mse(p,y),np.corrcoef(p-V,y-V)[0,1],mse(np.log1p(1e4*p),np.log1p(1e4*y)))
                    acc['n'].append(row['n']);acc['e'].append(row['e'])
        n=np.array(acc['n']);e=np.array(acc['e'])
        print(q,m,"labels",len(n),"MSE red %.1f%%"%(100*(1-n[:,0].mean()/e[:,0].mean())),
              "| r_delta near %.3f end %.3f, near better %d"%(n[:,1].mean(),e[:,1].mean(),(n[:,1]>e[:,1]).sum()),
              "| logMSE ratio %.2f, near better %d"%(n[:,2].mean()/e[:,2].mean(),(n[:,2]<e[:,2]).sum()))
