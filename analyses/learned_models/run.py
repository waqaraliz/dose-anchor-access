"""Fit both dose-response models for every held-out query under nearer, endpoint and all-but-query access.
Usage: python analyses/learned_models/run.py u2os   (then: ... run.py sc)
Writes results/learned_models/{u2os,sc}_model_losses.csv. Model 1 is averaged over seeds 0-4."""
import os, sys, numpy as np, pandas as pd, time
from multiprocessing import Pool
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from harness import *
OUT=os.environ.get("LEARNED_MODELS_OUT",os.path.join("results","learned_models")); os.makedirs(OUT,exist_ok=True)
SEEDS=[0,1,2,3,4]
def run_task(args):
    # args: (unit, target, query_key, lq, policy, allowed (list of (key, logd)), others (list of (drugname, key, logd)), vehicle_key)
    unit,target,qkey,lq,policy,allowed,others,veh,qtrue_key=args
    v=DATA[veh]; y=DATA[qtrue_key]
    drugs=sorted({o[0] for o in others})+[target]; idx={d:i for i,d in enumerate(drugs)}
    rows=[(o[0],o[1],o[2]) for o in others]+[(target,k,ld) for k,ld in allowed]
    assert all(r[1]!=qtrue_key for r in rows), "leakage"
    Y=np.array([DATA[r[1]]-v for r in rows]); di=np.array([idx[r[0]] for r in rows]); ld=np.array([r[2] for r in rows])
    seed_pred=[finish(v,fit_model1(di,ld,Y,len(drugs),s)(idx[target],lq)) for s in SEEDS]
    p1=np.mean(seed_pred,axis=0); seed_losses=[mse(p,y) for p in seed_pred]
    # model 2: slope = median of slopes fitted to each other drug with all its doses
    sv=float(np.median([SLOPE[(unit,o)] for o in sorted({o[0] for o in others})]))
    tl=np.array([a[1] for a in allowed]); Dt=np.array([DATA[a[0]]-v for a in allowed])
    _,mm=m2_fit_drug(tl,Dt,s=sv,grid_m=MGRID)
    p2=finish(v,m2_predict(tl,Dt,sv,mm,lq))
    return dict(unit=unit,drug=target,query=qkey,policy=policy,n_train=len(rows),
                model1=mse(p1,y),model1_seed_min=min(seed_losses),model1_seed_max=max(seed_losses),model2=mse(p2,y),
                model2_slope=sv,vehicle=mse(v,y))
def init(d,sl,mg):
    global DATA,SLOPE,MGRID; DATA,SLOPE,MGRID=d,sl,mg
if __name__=="__main__":
    screen=sys.argv[1]; t0=time.time()
    if screen=="u2os":
        U=load_u2os(); DATA={}; tasks=[]; SL={}
        drugs=sorted({t for (t,x) in U['1'] if t!='DMSO'}); LD={x:np.log10(float(x)) for x in UDOSES}
        MG=mgrid(list(LD.values()))
        for b in "123":
            for k,vv in U[b].items(): DATA[(b,)+k]=vv
            v=U[b]['DMSO','0']
            for dname in drugs:
                Dl=np.array([U[b][dname,x]-v for x in UDOSES]); SL[(b,dname)]=m2_fit_drug(np.array(list(LD.values())),Dl,grid_m=MG)[0]
            for dname in drugs:
                others=[(o,(b,o,x),LD[x]) for o in drugs if o!=dname for x in UDOSES]
                for i in range(1,7):
                    q=UDOSES[i]
                    for pol,ti in (("nearer",[i-1,i+1]),("endpoint",[0,7]),("all_but_query",[j for j in range(8) if j!=i])):
                        allowed=[((b,dname,UDOSES[j]),LD[UDOSES[j]]) for j in ti]
                        tasks.append((b,dname,q,LD[q],pol,allowed,others,(b,'DMSO','0'),(b,dname,q)))
    else:
        SC,_=load_sc(); DATA=SC
        l=pd.read_csv(D+"/single_cell/losses.csv")
        ok=l[l.status=="supported"].groupby(["context","rep","drug","query_uM"]).size()
        elig=[k for k,n in ok.items() if n==6]
        LD={x:np.log10(x) for x in SDOSES}; MG=mgrid(list(LD.values())); SL={}; tasks=[]
        units=sorted({(k[0],k[1]) for k in SC if k[2]!="vehicle"})
        for (cx,rp) in units:
            v=SC[(cx,rp,"vehicle",0.0)]
            ds=sorted({k[2] for k in SC if k[0]==cx and k[1]==rp and k[2]!="vehicle"})
            for dname in ds:
                av=[x for x in SDOSES if (cx,rp,dname,x) in SC]
                if len(av)>=3:
                    SL[((cx,rp),dname)]=m2_fit_drug(np.array([LD[x] for x in av]),np.array([SC[(cx,rp,dname,x)]-v for x in av]),grid_m=MG)[0]
        for (cx,rp,dname,q) in elig:
            q=float(q); unit=(cx,rp)
            others=[(o,(cx,rp,o,x),LD[x]) for o in sorted({k[2] for k in SC if k[0]==cx and k[1]==rp and k[2] not in ("vehicle",dname)}) for x in SDOSES if (cx,rp,o,x) in SC]
            others=[o for o in others if (unit,o[0]) in SL]
            near={0.1:[0.01,1.0],1.0:[0.1,10.0]}[q]
            for pol,td in (("nearer",near),("endpoint",[0.01,10.0]),("all_but_query",[x for x in SDOSES if x!=q])):
                td=[x for x in td if (cx,rp,dname,x) in SC]
                allowed=[((cx,rp,dname,x),LD[x]) for x in td]
                tasks.append((unit,dname,q,LD[q],pol,allowed,others,(cx,rp,"vehicle",0.0),(cx,rp,dname,q)))
    print(screen,"tasks",len(tasks),flush=True)
    with Pool(os.cpu_count(),initializer=init,initargs=(DATA,SL,MG)) as P:
        res=P.map(run_task,tasks,chunksize=4)
    df=pd.DataFrame(res); df["unit"]=df["unit"].astype(str); df.to_csv(f"{OUT}/{screen}_model_losses.csv",index=False)
    print(screen,"done",len(df),"in",round(time.time()-t0),"s",flush=True)
