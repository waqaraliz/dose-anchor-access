"""Same frozen equal-well/plate formulas, one group vector at a time."""
import numpy as np
from decode_support import need
def groups_iter(matrix,libraries,meta,groups):
    for i,(drug,dose) in enumerate(groups):
        selected=[j for j,r in enumerate(meta) if (r['treatment'],r['treatment_dose'])==(drug,dose)]
        need(len(selected)==(24 if drug=='DMSO' else 3),'unbalanced metadata condition')
        positive=[j for j in selected if libraries[j]>0];value=np.zeros(matrix.shape[0],dtype=np.float64)
        for j in positive:value+=matrix[:,j]/float(libraries[j])/len(positive)
        yield i,value,bool(positive),dict(treatment=drug,dose_uM=dose,planned_wells=len(selected),positive_wells=len(positive),zero_wells=len(selected)-len(positive))
