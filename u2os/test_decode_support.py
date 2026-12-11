from pathlib import Path
import tempfile
import numpy as np
from decode_support import *
from rdata.conversion.to_r import build_r_object,RObjectType
def constructor(x,c):
    attrs=c.convert_to_r_attributes({'dim':np.array(x.shape,dtype=np.int32),'dimnames':[np.array(x.coords[d].values,dtype=str) for d in x.dims]})
    return build_r_object(RObjectType.INT,value=np.asarray(x.values,dtype=np.int32).ravel(order='F'),attributes=attrs)
a=xr.DataArray(np.array([[5,2],[99,99],[1,7]],dtype=np.int32),dims=['gene','well'],coords={'gene':['G2','ERCC-1','G1'],'well':['P_A','P_B']})
with tempfile.TemporaryDirectory() as td:
    p=Path(td)/'fixture.RData';rdata.write_rda(p,{'UMI_decode':a},constructor_dict={xr.DataArray:constructor})
    values,genes,wells=decode(p,digest(p))
    meta=[dict(plate_barcode='P',well_index='B'),dict(plate_barcode='P',well_index='A')]
    m,lib,canonical,rec=binding(values,genes,wells,meta)
    need(canonical==['G1','G2'] and np.array_equal(m,[[7,1],[2,5]]) and np.array_equal(lib,[9,6]),'canonical row/column value association')
    need(rec['excluded_ERCC_rows']==1 and rec['canonical_original_row_indices']==[2,0],'feature receipt')
    for bad in [a.astype(float)+.5,a.astype(float)*np.nan,a.astype(float)*(-1),a.assign_coords(gene=['G1','G1','G2'])]:
        rejected=False
        try:validate_matrix(bad)
        except ValueError:rejected=True
        need(rejected,'bad count or ID accepted')
    rejected=False
    try:binding(values,genes,wells,[dict(plate_barcode='Q',well_index='A')])
    except ValueError:rejected=True
    need(rejected,'join prefix inferred')
print('PASS: named-RData roundtrip, literal ID/row-value preservation, ERCC exclusion, integer/missing/negative/duplicate/join rejection')
