"""Reviewed-replacement candidate only. No automatic actual-data execution.

Reuse pinned rdata1.1 XDR semantics, stream compressed input and fill native
NumPy vectors in bounded chunks. No complete decompressed/BytesIO copy and
no whole annotated-matrix copy. Scientific feature/count rules unchanged.
"""
import bz2,gzip,lzma
from contextlib import contextmanager
import numpy as np
from decode_support import H,need,digest,idhash,rdata,xr
from rdata.parser._parser import Parser,DEFAULT_ALTREP_MAP
from rdata.parser._xdr import ParserXDR

CHUNK=1048576
MAX_DECOMPRESSED=384*1048576
MAX_ARRAY_BYTES=320*1048576
class LimitedStream:
    def __init__(self,file):self.file=file;self.total=0
    def read(self,n):
        need(isinstance(n,int) and 0<=n<=CHUNK,'unbounded parser read')
        data=self.file.read(n);self.total+=len(data)
        need(self.total<=MAX_DECOMPRESSED,'uncompressed byte ceiling exceeded')
        return data
class StreamXDR(ParserXDR):
    def __init__(self,file):
        Parser.__init__(self,expand_altrep=True,altrep_constructor_dict=DEFAULT_ALTREP_MAP)
        self.file=LimitedStream(file);self.array_bytes=0
    def _parse_array_values(self,dtype,length):
        dtype=np.dtype(dtype);need(type(length) is int and length>=0,'invalid vector length')
        size=length*dtype.itemsize;self.array_bytes+=size
        need(size<=MAX_ARRAY_BYTES and self.array_bytes<=MAX_ARRAY_BYTES,'decoded vector allocation ceiling')
        result=np.empty(length,dtype=dtype)
        count=max(1,CHUNK//dtype.itemsize)
        for start in range(0,length,count):
            n=min(count,length-start);data=self.file.read(n*dtype.itemsize)
            need(len(data)==n*dtype.itemsize,'truncated numeric vector')
            result[start:start+n]=np.frombuffer(data,dtype=dtype.newbyteorder('>'))
        return result
    def parse_string(self,length):
        need(0<=length<=16384,'serialized string ceiling')
        b=self.file.read(length);need(len(b)==length,'truncated serialized string');return b
    def check_complete(self):need(self.file.read(1)==b'','trailing serialized bytes')
@contextmanager
def compressed_stream(path):
    with open(path,'rb') as raw:
        magic=raw.read(6);raw.seek(0)
        if magic.startswith(b'\x1f\x8b'):stream=gzip.GzipFile(fileobj=raw,mode='rb')
        elif magic.startswith(b'BZh'):stream=bz2.BZ2File(raw,mode='rb')
        elif magic.startswith(b'\xfd7zXZ\x00'):stream=lzma.LZMAFile(raw,mode='rb')
        else:stream=raw
        try:yield stream
        finally:
            if stream is not raw:stream.close()
def read_streaming(path):
    with compressed_stream(path) as stream:
        header=stream.read(5);need(header in (b'RDX2\n',b'RDX3\n'),'only explicit XDR RData v2/v3 supported')
        need(stream.read(2)==b'X\n','XDR serialization marker absent')
        parser=StreamXDR(stream);parsed=parser.parse_all();parser.check_complete()
        return rdata.conversion.convert(parsed)
def validate(obj):
    need(isinstance(obj,xr.DataArray) and obj.ndim==2,'UMI_decode must be named two-dimensional matrix')
    need(1<=obj.shape[0]<=100000 and 1<=obj.shape[1]<=384,'matrix shape bounds')
    names=[]
    for dim in obj.dims:
        need(dim in obj.coords,'matrix dimnames missing');raw=obj.coords[dim].values.tolist()
        need(all(isinstance(x,str) and 0<len(x)<=512 and '\n' not in x for x in raw),'invalid matrix identifier')
        need(len(raw)==len(set(raw)),'duplicate matrix identifiers');names.append(raw)
    a=obj.values;need(a.dtype.kind in 'iuf' and (a.flags.c_contiguous or a.flags.f_contiguous),'unsupported count representation')
    flat=a.ravel(order='K');maxv=0
    for start in range(0,len(flat),131072):
        block=flat[start:start+131072]
        need(bool(np.isfinite(block).all()) and bool((block>=0).all()),'missing/nonfinite/negative count')
        maximum=float(block.max());need(maximum<=2**53-1,'counts exceed exact integer range');maxv=max(maxv,int(maximum))
        if a.dtype.kind=='f':need(bool(np.equal(block,np.floor(block)).all()),'noninteger count')
    need(int(a.shape[0])*maxv<2**63,'integer column-sum overflow risk')
    return a,names[0],names[1]
def decode(path,expected_sha):
    need(digest(path)==expected_sha,'input identity changed')
    objects=read_streaming(path);need(isinstance(objects,dict) and set(objects)=={'UMI_decode'},'unexpected RData object names')
    return validate(objects['UMI_decode'])
class IndexedMatrix:
    def __init__(self,a,rows,cols):self.a=a;self.rows=rows;self.cols=cols;self.shape=(len(rows),len(cols))
    def __getitem__(self,key):
        need(isinstance(key,tuple) and len(key)==2 and key[0]==slice(None) and isinstance(key[1],(int,np.integer)),'only one-column bounded access admitted')
        return self.a[self.rows,self.cols[key[1]]]
    def sum(self,axis,dtype):
        need(axis==0 and np.dtype(dtype)==np.dtype(np.int64),'only exact column library sums admitted')
        return np.array([self[:,j].sum(dtype=np.int64) for j in range(self.shape[1])],dtype=np.int64)
def binding(a,genes,wells,meta):
    keep=np.array([i for i,g in enumerate(genes) if 'ERCC-' not in g],dtype=np.int64);need(len(keep)>0,'no nonERCC features')
    original=[genes[i] for i in keep];permutation=np.argsort(np.asarray(original),kind='stable');canonical=[original[i] for i in permutation]
    keys=[r['plate_barcode']+'_'+r['well_index'] for r in meta]
    need(len(keys)==len(set(keys)) and set(keys)<=set(wells),'exact metadata-to-matrix join failed')
    position={w:i for i,w in enumerate(wells)};cols=np.array([position[k] for k in keys],dtype=np.int64);rowidx=keep[permutation]
    matrix=IndexedMatrix(a,rowidx,cols);libraries=matrix.sum(axis=0,dtype=np.int64)
    record=dict(matrix_rows=len(genes),matrix_columns=len(wells),nonERCC_features=len(canonical),excluded_ERCC_rows=len(genes)-len(canonical),annotated_columns=len(keys),unannotated_columns=len(wells)-len(keys),unannotated_column_ids=sorted(set(wells)-set(keys)),original_full_ID_order_sha256=idhash(genes),original_column_ID_order_sha256=idhash(wells),original_nonERCC_order_sha256=idhash(original),canonical_full_ID_sha256=idhash(canonical),canonical_original_row_indices=rowidx.tolist(),zero_library_columns=int((libraries==0).sum()),count_dtype=str(a.dtype))
    return matrix,libraries,canonical,record
