import math,itertools
import numpy as np
from analyze_v2 import plate_means,weight,bounds,loss,affine,need,primary_sign

doses=['0.00318','0.01004','0.03174','0.10029','0.31691','1.00144','3.16456','10']
q='0.10029';lo,hi=bounds(doses,q,'nearest')
need((lo,hi)==('0.03174','0.31691'),'exact adjacent doses')
need(bounds(doses,q,'endpoints')==('0.00318','10'),'global endpoints')
for query in doses[1:-1]:
    true=np.array([.1+.01*float(query),.9-.01*float(query)])
    for policy in ['nearest','endpoints']:
        low,high=bounds(doses,query,policy);w=weight('concentration_linear',query,low,high)
        a=np.array([.1+.01*float(low),.9-.01*float(low)]);b=np.array([.1+.01*float(high),.9-.01*float(high)])
        need(loss(affine(a,b,w),true)<1e-30,'affine concentration oracle fixture')
# Unequal positive-well counts: equal plates must not become pooled wells.
meta=[dict(treatment='Drug',treatment_dose='1') for _ in range(3)]+[dict(treatment='DMSO',treatment_dose='0') for _ in range(24)]
groups=[('Drug','1'),('DMSO','0')];means=[]
for treated in [np.array([[1,0,0],[0,1,0]]),np.array([[1,0,0],[0,0,0]]),np.array([[0,0,0],[1,1,1]])]:
    matrix=np.column_stack([treated,np.tile([[1],[1]],(1,24))]);lib=matrix.sum(axis=0,dtype=np.int64)
    m,ok,diag=plate_means(matrix,lib,meta,groups);need(ok.all(),'positive plate unsupported');means.append(m)
batch=sum(means)/3
need(np.allclose(batch[0],[.5,.5]) and not np.allclose(batch[0],[1/3,2/3]),'plate hierarchy collapsed to pooled wells')
need(np.allclose(batch[1],[.5,.5]),'vehicle fixture')
matrix=np.zeros((2,27),dtype=int);m,ok,diag=plate_means(matrix,matrix.sum(axis=0),meta,groups)
need(not ok.any() and all(x['positive_wells']==0 for x in diag),'zero-library group silently available')
need(primary_sign([0.,0.,0.],True)==(0,1.),'exact-null ties treated as gains')
need(primary_sign([-.1,0.,.1],True)==(1,.875),'conservative ties and nonimprovements')
need(primary_sign([-.1,-.2,-.3],True)==(3,.125),'three-batch directional tail')
need(primary_sign([],False)==(None,None),'incomplete panel produced primary inference')
print('PASS: exact doses/affine oracle, unequal-positive plate hierarchy, allDMSO, zero-library, exact-null/tie and incomplete-primary fixtures')
