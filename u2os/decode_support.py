"""Strict named-matrix decoding and exact public-metadata binding only."""
from pathlib import Path
import hashlib,sys
import numpy as np
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H/'software/runtime'))
import rdata,xarray as xr
def need(b,msg):
    if not b:raise ValueError(msg)
def digest(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def idhash(ids):return hashlib.sha256(('\n'.join(ids)+'\n').encode('utf-8')).hexdigest()
def validate_matrix(obj):
    need(isinstance(obj,xr.DataArray) and obj.ndim==2,'UMI_decode must be named two-dimensional matrix')
    need(1<=obj.shape[0]<=100000 and 1<=obj.shape[1]<=384,'matrix shape bounds')
    names=[]
    for dim in obj.dims:
        need(dim in obj.coords,'matrix dimnames missing')
        raw=obj.coords[dim].values.tolist()
        need(all(isinstance(x,str) and 0<len(x)<=512 and '\n' not in x for x in raw),'invalid unmodified matrix identifier')
        need(len(raw)==len(set(raw)),'duplicate matrix identifiers');names.append(raw)
    a=obj.values;need(a.dtype.kind in 'iuf','unsupported counts dtype')
    need(bool(np.isfinite(a).all()) and bool((a>=0).all()),'missing/nonfinite/negative count')
    maxv=int(a.max());need(maxv<=2**53-1,'counts exceed exact binary64 integer range')
    if a.dtype.kind=='f':need(bool(np.equal(a,np.floor(a)).all()),'noninteger count')
    need(int(a.shape[0])*maxv<2**63,'integer column-sum overflow risk')
    return a,names[0],names[1]
def decode(path,expected_sha):
    need(digest(path)==expected_sha,'input identity changed')
    objects=rdata.read_rda(path)
    need(isinstance(objects,dict) and set(objects)=={'UMI_decode'},'unexpected RData object names')
    return validate_matrix(objects['UMI_decode'])
def binding(a,genes,wells,meta):
    keep=np.array([i for i,g in enumerate(genes) if 'ERCC-' not in g],dtype=np.int64)
    need(len(keep)>0,'no submitted nonERCC features')
    original=[genes[i] for i in keep];permutation=np.argsort(np.asarray(original),kind='stable')
    canonical=[original[i] for i in permutation]
    keys=[r['plate_barcode']+'_'+r['well_index'] for r in meta]
    need(len(keys)==len(set(keys)) and set(keys)<=set(wells),'exact metadata-to-matrix join failed')
    columns={w:i for i,w in enumerate(wells)}
    cols=np.array([columns[k] for k in keys],dtype=np.int64)
    # No expression values affect rows, column selection or canonical order.
    rowidx=keep[permutation]
    matrix=a[np.ix_(rowidx,cols)]
    libraries=matrix.sum(axis=0,dtype=np.int64)
    record=dict(matrix_rows=len(genes),matrix_columns=len(wells),nonERCC_features=len(canonical),excluded_ERCC_rows=len(genes)-len(canonical),annotated_columns=len(keys),unannotated_columns=len(wells)-len(keys),unannotated_column_ids=sorted(set(wells)-set(keys)),original_full_ID_order_sha256=idhash(genes),original_column_ID_order_sha256=idhash(wells),original_nonERCC_order_sha256=idhash(original),canonical_full_ID_sha256=idhash(canonical),canonical_original_row_indices=rowidx.tolist(),zero_library_columns=int((libraries==0).sum()),count_dtype=str(a.dtype))
    return matrix,libraries,canonical,record
