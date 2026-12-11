"""Source-only strict deposited-design-ID mapper; root owns real-file launch.

No matrix is opened. Raw hash counts are used only for the frozen descriptive
design-ID assignment, never published background-adjusted label reconstruction.
"""
import collections,gzip,hashlib,json,pathlib,re,sqlite3
from decimal import Decimal

SHEET_SHA='47deb4b86d4a1dc83cab195121e14cb3219dca660a704aed2d82543225970899'
SUFFIX={'sheet':'hash_sample_sheet.txt.gz','cells':'cell.annotations.txt.gz','genes':'gene.annotations.txt.gz','hashes':'hashTable.out.txt.gz'}
COMPRESSED_CAP={'sheet':3335,'cells':832570,'genes':430158,'hashes':19793477}
LIMITS={'sheet':(384,1024*1024),'cells':(2000000,512*1024**2),'genes':(100000,64*1024**2),'hashes':(30000000,4*1024**3)}
DOSES={'0','0.01','0.1','1','10'}
UINT=re.compile(r'0|[1-9][0-9]*')
GENE=re.compile(r'ENSG[0-9]+\.[0-9]+(?:_PAR_Y)?')

def integer(token):
    if not UINT.fullmatch(token):raise ValueError('Noncanonical unsigned integer')
    value=int(token)
    if value>2**63-1:raise ValueError('Integer exceeds SQLite range')
    return value

def rt_context(cell):
    fields=cell.split('_')
    if len(fields)<5 or not fields[4]:raise ValueError('Cell lacks RT field5')
    if not re.fullmatch(r'[0-9]{1,8}',fields[4]):raise ValueError('RT field5 must be bounded ASCII digits')
    rt=int(fields[4])
    if rt<1 or rt>96:return rt,None,'outside_RT_1_96'
    col=(rt-1)%12+1
    return rt,('A172' if col<=4 else 'T98G' if col<=8 else 'U87MG'),None

def design(identifier):
    fields=identifier.split('_')
    if len(fields)!=5:raise ValueError('Noncanonical source designID')
    plate,tram,drug,dose,rep=fields
    if plate not in ('plate6','plate9','plate10','plate11') or rep not in ('rep1','rep2'):
        raise ValueError('Unknown design plate/replicate')
    if (plate=='plate6' and rep!='rep1') or (plate in ('plate9','plate11') and rep!='rep2'):
        raise ValueError('Source plate/replicate restriction failed')
    if tram not in DOSES or dose not in DOSES or not drug:raise ValueError('Unknown source dose/drug')
    if tram=='0' and drug=='vehicle' and dose=='0':kind='vehicle'
    elif tram=='0' and drug!='vehicle' and dose!='0':kind='monotherapy'
    elif tram!='0' and drug=='vehicle' and dose=='0':kind='trametinib_alone'
    elif tram!='0' and drug!='vehicle' and tram==dose:kind='combination'
    else:raise ValueError('Unsupported design dose configuration')
    return plate,tram,drug,dose,rep,kind

def read_rows(path,kind,expected_hash):
    if path.stat().st_size!=COMPRESSED_CAP[kind]:raise ValueError('Compressed size differs from frozen input')
    digest=hashlib.sha256()
    with path.open('rb') as raw:
        for chunk in iter(lambda:raw.read(1024*1024),b''):digest.update(chunk)
    if digest.hexdigest()!=expected_hash:raise ValueError('Compressed SHA256 differs from root receipt')
    nmax,bmax=LIMITS[kind];n=0;size=0;decoded=hashlib.sha256()
    with gzip.open(path,'rb') as source:
        while True:
            line=source.readline(65537)
            if not line:break
            if len(line)>65536:raise ValueError('Decoded line exceeds cap')
            n+=1;size+=len(line);decoded.update(line)
            if n>nmax or size>bmax:raise ValueError('Decoded row/byte cap exceeded')
            text=line.decode('utf8').rstrip('\n').rstrip('\r')
            if not text or '\r' in text or '\n' in text:raise ValueError('Blank or embedded newline')
            fields=text.split('\t')
            if any(not x or x!=x.strip() for x in fields):raise ValueError('Blank or padded token')
            yield n,fields
    if kind=='sheet' and (n!=384 or decoded.hexdigest()!=SHEET_SHA):
        raise ValueError('Full source sheet identity differs')

def classify(total,top,second,ties):
    if total<5:return 'low_raw_hash_total'
    if ties!=1:return 'tied_raw_maximum'
    if top<=0:return 'zero_raw_winner'
    if second>0 and 2*top<5*second:return 'raw_ratio_below_2_5'
    return None

def run(input_dir,output_dir,expected_sha256):
    """Four complete metadata loops, bounded SQLite; no expression-count read."""
    if set(expected_sha256)!=set(SUFFIX):raise ValueError('Exact four metadata hashes required')
    incoming=pathlib.Path(input_dir);out=pathlib.Path(output_dir);out.mkdir(exist_ok=False)
    db=sqlite3.connect(out/'metadata.sqlite')
    diagnostics={'status':'STARTED','new_estimand':'raw deposited designID-count conditioned RNA cells','source_sheet_decompressed_sha256':SHEET_SHA,'actual_hash_schema':['SampleName','Cell','designID','Axis','UMICount'],'author_adjusted_W_replicated':False,'expression_counts_read':False,'downstream_expression_admitted':False,'sample_relation_binding':'REPORT_ONLY_ROOT_MUST_BIND_BEFORE_EXPRESSION_ANALYSIS','held_test_closed_unscored':1354}
    try:
        db.executescript('''PRAGMA page_size=4096;PRAGMA max_page_count=196608;PRAGMA temp_store=FILE;PRAGMA cache_size=-32768;
        CREATE TABLE designs(id TEXT PRIMARY KEY,plate TEXT,tram TEXT,drug TEXT,dose TEXT,rep TEXT,kind TEXT,multiplicity INTEGER);
        CREATE TABLE genes(row_index INTEGER PRIMARY KEY,id TEXT UNIQUE,symbol TEXT);
        CREATE TABLE cells(row_index INTEGER PRIMARY KEY,cell TEXT UNIQUE,rna_sample TEXT,rt INTEGER,context TEXT,rt_exclusion TEXT);
        CREATE TABLE hash_cells(cell TEXT PRIMARY KEY,sample TEXT);
        CREATE TABLE hashes(cell TEXT,id TEXT,n INTEGER,PRIMARY KEY(cell,id));
        CREATE TABLE normalized_cells(row_index INTEGER PRIMARY KEY,cell TEXT UNIQUE,rna_sample TEXT,hash_sample TEXT,rt INTEGER,context TEXT,assignment_status TEXT,design_id TEXT,plate TEXT,tram TEXT,drug TEXT,dose TEXT,rep TEXT,kind TEXT,oligo_multiplicity INTEGER,total_hash INTEGER,top_hash INTEGER,second_hash INTEGER);''')
        def rows(kind):return read_rows(incoming/('GSM7056151_sciPlex_4_'+SUFFIX[kind]),kind,expected_sha256[kind])
        sheet={};sequences=set()
        for _,f in rows('sheet'):
            if len(f)!=3 or f[2]!='1' or not re.fullmatch('[ACGT]{10}',f[1]) or f[1] in sequences:raise ValueError('Invalid source sheet schema/sequence/axis')
            sequences.add(f[1]);meta=design(f[0])
            if f[0] in sheet:
                if sheet[f[0]][0]!=meta:raise ValueError('Conflicting duplicate sheet designID')
                sheet[f[0]][1]+=1
            else:sheet[f[0]]=[meta,1]
        if len(sheet)!=372 or len(sequences)!=384:raise ValueError('Full sheet cardinality differs')
        duplicate_sheet={key:value[1] for key,value in sheet.items() if value[1]>1}
        expected_dup={f'{p}_0_vehicle_0_{r}':4 for p,r in [('plate6','rep1'),('plate9','rep2'),('plate10','rep1'),('plate11','rep2')]}
        if duplicate_sheet!=expected_dup:raise ValueError('Unexpected source sheet duplicate-ID semantics')
        for key,(meta,mult) in sheet.items():db.execute('INSERT INTO designs VALUES(?,?,?,?,?,?,?,?)',(key,*meta,mult))
        if len({meta[0][2] for meta in sheet.values() if meta[0][-1]=='monotherapy'})!=22:raise ValueError('Expected fixed22 monotherapy labels')
        diagnostics['sheet_duplicate_designIDs']=duplicate_sheet
        for index,f in rows('genes'):
            if len(f)!=2 or not GENE.fullmatch(f[0]):raise ValueError('Invalid full gene-ID annotation')
            db.execute('INSERT INTO genes VALUES(?,?,?)',(index,*f))
        rna_samples=set();hash_samples=set()
        for index,f in rows('cells'):
            if len(f)!=2:raise ValueError('RNA cell annotation must have exactly2 columns')
            rna_samples.add(f[1])
            if len(rna_samples)>4096:raise ValueError('RNA sample-name cardinality cap')
            rt,context,reason=rt_context(f[0]);db.execute('INSERT INTO cells VALUES(?,?,?,?,?,?)',(index,f[0],f[1],rt,context,reason))
        for index,f in rows('hashes'):
            if len(f)!=5 or f[2] not in sheet or f[3]!='1':raise ValueError('Unknown hash designID/schema/axis')
            hash_samples.add(f[0])
            if len(hash_samples)>4096:raise ValueError('Hash sample-name cardinality cap')
            rt_context(f[1]);count=integer(f[4])
            previous=db.execute('SELECT sample FROM hash_cells WHERE cell=?',(f[1],)).fetchone()
            if previous and previous[0]!=f[0]:raise ValueError('Multiple hash SampleName values for one exact CellID')
            if not previous:db.execute('INSERT INTO hash_cells VALUES(?,?)',(f[1],f[0]))
            db.execute('INSERT INTO hashes VALUES(?,?,?)',(f[1],f[2],count))
            if index%100000==0:db.commit()
        db.commit()
        reasons=collections.Counter();relations=collections.Counter()
        for row in db.execute('SELECT row_index,cell,rna_sample,rt,context,rt_exclusion FROM cells ORDER BY row_index'):
            idx,cell,rna,rt,context,reason=row
            sample=db.execute('SELECT sample FROM hash_cells WHERE cell=?',(cell,)).fetchone();hs=sample[0] if sample else None
            if hs is not None:
                relations[(rna,hs)]+=1
                if len(relations)>65536:raise ValueError('Sample relation-pair cardinality cap')
            ranks=db.execute('SELECT id,n FROM hashes WHERE cell=? ORDER BY n DESC,id',(cell,))
            total=0;top=0;second=0;ties=0;winner=None
            for ident,n in ranks:
                total+=n
                if total>2**63-1:raise ValueError('Cell hash total exceeds SQLite range')
                if winner is None:winner=ident;top=n;ties=1
                elif n==top:ties+=1;second=top
                elif second==0:second=n
            reason=reason or ('missing_hash_cell' if winner is None else classify(total,top,second,ties))
            meta=sheet[winner][0] if winner is not None else (None,)*6
            mult=sheet[winner][1] if winner is not None else None
            if reason is None:reason='retained_'+meta[-1] if meta[-1] in ('vehicle','monotherapy') else 'excluded_'+meta[-1]
            reasons[reason]+=1
            db.execute('INSERT INTO normalized_cells VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(idx,cell,rna,hs,rt,context,reason,winner,*meta,mult,total,top,second))
        db.commit()
        diagnostics.update(status='PASS_COMPLETE_METADATA_ONLY',shape={name:db.execute('SELECT COUNT(*) FROM '+name).fetchone()[0] for name in ('genes','cells','hash_cells','hashes','designs','normalized_cells')},assignment_status_counts=dict(reasons),exact_sample_relations=[{'rna_sample':a,'hash_sample':b,'joined_cells':n}for(a,b),n in sorted(relations.items())],hash_cells_not_in_RNA=db.execute('SELECT COUNT(*) FROM hash_cells h LEFT JOIN cells c ON h.cell=c.cell WHERE c.cell IS NULL').fetchone()[0],input_compressed_sha256=expected_sha256)
    except Exception as exc:
        diagnostics.update(status='FAILED_TERMINAL_NO_ADMISSION',error=str(exc));raise
    finally:
        db.close();(out/'METADATA_DIAGNOSTICS.json').write_text(json.dumps(diagnostics,indent=2),encoding='utf8')
    return diagnostics
