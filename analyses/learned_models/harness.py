"""Shared loaders, interpolation weights and the two dose-response models (model 1: latent cross-drug
model; model 2: shared-sigmoid model). Imported by run.py."""
import os, math, sqlite3, numpy as np, pandas as pd
from decimal import Decimal
D=os.environ.get("DOSE_ANCHOR_DATA","data")   # processed data from Zenodo
UDOSES=['0.00318','0.01004','0.03174','0.10029','0.31691','1.00144','3.16456','10']
SDOSES=[0.01,0.1,1.0,10.0]
def load_u2os():
    U={}
    for b in "123":
        d=np.load(f"{D}/u2os/batch_{b}_means.npz",allow_pickle=False); A=np.array(d['means'])
        U[b]={(t,x):A[i].copy() for i,(t,x) in enumerate(zip(d['treatment'].tolist(),d['dose'].tolist()))}
        del A
    return U
def load_sc():
    c=sqlite3.connect(D+"/single_cell/group_means.sqlite")
    G=pd.read_sql("select id,context,rep,drug,dose from groups",c); NG=58347
    X=np.zeros((int(G.id.max())+1,NG))
    m=pd.read_sql("select gid,gene,value from means",c)
    X[m.gid.values,m.gene.values-1]=m.value.values; del m
    return {(r.context,r.rep,r.drug,float(r.dose)):X[r.id] for r in G.itertuples()}, X
def w_u(m,q,a,c):
    if m=='anchor_mean': return 0.5
    if m=='concentration_linear': return float((Decimal(q)-Decimal(a))/(Decimal(c)-Decimal(a)))
    return math.log(float(q)/float(a))/math.log(float(c)/float(a))
def w_s(m,q,a,b):
    if m=='anchor_mean': return .5
    if m=='concentration_linear': return (q-a)/(b-a)
    return math.log(q/a)/math.log(b/a)
def mse(p,y): return float(np.mean((p-y)**2))

def sig(u): return 1/(1+np.exp(-u))
def pca_basis(Y):
    # uncentered PCA via the Gram matrix; K = min(50, n-1)
    n=Y.shape[0]; K=min(50,n-1)
    C=Y@Y.T; ev,U=np.linalg.eigh(C); o=np.argsort(ev)[::-1][:K]; ev=np.clip(ev[o],1e-300,None); U=U[:,o]
    Vt=(U.T@Y)/np.sqrt(ev)[:,None]
    return Vt
def fit_model1(drug_idx, logd, Y, n_drugs, seed, steps=2000, lr=0.01, wd=1e-4, latent=8):
    Vt=pca_basis(Y); S=Y@Vt.T; sc=S.std(); S=S/sc; n,K=S.shape
    rng=np.random.default_rng(seed)
    z=rng.normal(0,0.1,(n_drugs,latent)); Dm=rng.normal(0,0.1,(K,latent))
    m=np.full(n_drugs,np.median(logd)); t=np.full(n_drugs,np.log(0.5))
    P=[z,Dm,m,t]; M1=[np.zeros_like(p) for p in P]; M2=[np.zeros_like(p) for p in P]
    for it in range(1,steps+1):
        e=np.exp(-t[drug_idx]); u=(logd-m[drug_idx])*e; s=sig(u)
        Z=z[drug_idx]; Pr=Z@Dm.T; R=s[:,None]*Pr-S; g=2*R/(n*K)
        gD=(s[:,None]*g).T@Z + wd*Dm
        gz=np.zeros_like(z); np.add.at(gz,drug_idx,s[:,None]*(g@Dm)); gz+=wd*z
        ds=(g*Pr).sum(1); du=ds*s*(1-s)
        gm=np.zeros_like(m); np.add.at(gm,drug_idx,-du*e)
        gt=np.zeros_like(t); np.add.at(gt,drug_idx,-du*u)
        for k,(p,gr) in enumerate(zip(P,[gz,gD,gm,gt])):
            M1[k]=0.9*M1[k]+0.1*gr; M2[k]=0.999*M2[k]+0.001*gr*gr
            p-= lr*(M1[k]/(1-0.9**it))/(np.sqrt(M2[k]/(1-0.999**it))+1e-8)
    def predict(d,ld):
        s=sig((ld-m[d])*np.exp(-t[d])); return (s*(Dm@z[d]))*sc@Vt
    return predict
SGRID=np.round(np.arange(0.05,2.0001,0.01),2)
def mgrid(all_logd): return np.arange(min(all_logd)-1,max(all_logd)+1+1e-9,0.01)
def m2_fit_drug(logd, Delta, s=None, grid_m=None):
    Q=Delta@Delta.T; tr=np.trace(Q); best=(np.inf,None,None)
    for sv in (SGRID if s is None else [s]):
        Sg=sig((logd[None,:]-grid_m[:,None])/sv)               # (nm, nd)
        num=np.einsum('ij,jk,ik->i',Sg,Q,Sg); den=(Sg*Sg).sum(1)
        rss=tr-num/den; j=int(np.argmin(rss))
        if rss[j]<best[0]: best=(rss[j],sv,grid_m[j])
    return best[1],best[2]
def m2_predict(logd, Delta, s, m, lq):
    sg=sig((logd-m)/s); A=(sg@Delta)/(sg@sg); return A*sig((lq-m)/s)
def finish(v,delta):
    p=np.clip(v+delta,0,None); return p/p.sum()
