from pathlib import Path
import gzip,tempfile
import numpy as np
import streaming_decode_v2 as v2
from decode_support import need,digest,rdata,xr,decode as original_decode
from rdata.conversion.to_r import build_r_object,RObjectType
def constructor(x,c):
    attrs=c.convert_to_r_attributes({'dim':np.array(x.shape,dtype=np.int32),'dimnames':[np.array(x.coords[d].values,dtype=str) for d in x.dims]})
    typ=RObjectType.REAL if x.dtype.kind=='f' else RObjectType.INT
    return build_r_object(typ,value=x.values.ravel(order='F'),attributes=attrs)
with tempfile.TemporaryDirectory() as td:
    h=Path(td)
    for version in (2,3):
        for compression in ('gzip','bzip2','xz',None):
            a=xr.DataArray(np.array([[5.,2.],[99.,99.],[1.,7.]]),dims=['gene','well'],coords={'gene':['G2','ERCC-1','G1'],'well':['P_A','P_B']})
            p=h/f'fixture_{version}_{compression}.RData'
            rdata.write_rda(p,{'UMI_decode':a},format_version=version,compression=compression,constructor_dict={xr.DataArray:constructor})
            old,og,ow=original_decode(p,digest(p));new,g,w=v2.decode(p,digest(p))
            need(np.array_equal(old,new) and og==g and ow==w,'streaming decode differs from qualified package')
            matrix,lib,canonical,rec=v2.binding(new,g,w,[dict(plate_barcode='P',well_index='B'),dict(plate_barcode='P',well_index='A')])
            need(canonical==['G1','G2'] and np.array_equal(matrix[:,0],[7,2]) and np.array_equal(matrix[:,1],[1,5]) and np.array_equal(lib,[9,6]),'streamed index/value/column identity')
            need(rec['original_full_ID_order_sha256']==v2.idhash(g),'full original ID receipt')
            # A truncated serialized stream must not produce an accepted object.
            raw=gzip.decompress(p.read_bytes()) if compression=='gzip' else None
            if raw is not None:
                bad=h/f'truncated_{version}.RData';bad.write_bytes(raw[:-3]);rejected=False
                try:v2.read_streaming(bad)
                except (ValueError,IndexError,EOFError):rejected=True
                need(rejected,'truncated stream accepted')
    bad=a.copy();bad.values[0,0]=.5
    rejected=False
    try:v2.validate(bad)
    except ValueError:rejected=True
    need(rejected,'fractional UMI accepted')
print('PASS: v2/v3 gzip/bzip2/xz/plain equivalence, canonical indexed values and integer libraries, truncated stream and fractional-count rejection')
