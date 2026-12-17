import sqlite3,csv,numpy as np,collections,sys
base=sys.argv[1] if len(sys.argv)>1 else 'data'   # processed data folder
c=sqlite3.connect(base+'/single_cell/group_means.sqlite')
G=58347
OFF=int(sys.argv[2]) if len(sys.argv)>2 else 1   # gene indices start at 1
groups={r[0]:r[1:] for r in c.execute('select id,context,rep,drug,dose from groups')}
need=[g for g,(ctx,rep,drug,dose) in groups.items() if float(dose) in (0.0,0.1,1.0)]
vec={}
for g in need:
    v=np.zeros(G)
    rows=c.execute('select gene,value from means where gid=?',(g,)).fetchall()
    if rows:
        a=np.array(rows); v[a[:,0].astype(int)-OFF]=a[:,1]
    vec[g]=v
key={}
for g,(ctx,rep,drug,dose) in groups.items(): key[(ctx,rep,drug,float(dose))]=g
vehdrug=collections.Counter(d for (ctx,rep,d,dose) in key if dose==0.0)
print("dose0 drugs",vehdrug)
L=list(csv.DictReader(open(base+'/single_cell/losses.csv')))
lab=collections.defaultdict(dict)
for r in L:
    if r['status']!='supported': continue
    lab[(r['context'],r['rep'],r['drug'],float(r['query_uM']))][(r['method'],r['policy'])]=float(r['loss'])
out=[]
vehname=[d for d in vehdrug][0]
for k,d in lab.items():
    if len(d)!=6: continue
    ctx,rep,drug,q=k
    gv=key.get((ctx,rep,vehname,0.0)); gq=key.get((ctx,rep,drug,q))
    if gv is None or gq is None: continue
    vm=float(np.mean((vec[gv]-vec[gq])**2))
    out.append(dict(context=ctx,rep=rep,drug=drug,q=q,vehicle=vm,**{f'{m}|{p}':v for (m,p),v in d.items()}))
import json
json.dump(out,open('perlabel.json','w'))
for q in (0.1,1.0):
    s=[o for o in out if o['q']==q]; print(q,len(s),np.mean([o['vehicle'] for o in s]))
