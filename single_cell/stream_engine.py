"""Disk-backed normalized-input engine. No biological file readers or CLI.

Stage methods are separate; successful syntax/reduction never admits input or
starts another stage. A future custodian must authenticate actual schema/order,
file allowlist and resources outside this module before supplying iterators.
"""
import heapq
import itertools
import math
import re
import sqlite3

CONTEXTS=('A172','T98G','U87MG')
REPS=('rep1','rep2')
DRUGS=('AZ628','AZD7762','Alectinib','BID1870','BMS345541','DDR1IN','Doxorubicin','GSK690693','Infigratinib','KU55933','MK2206','Nintedanib','Nutlin3A','PHA767491','Palbociclib','RIPA56','Roscovitine','Salubrinal','Temozolomide','Temsirolimus','VE821','Volasertib')
DOSES=('0.01','0.1','1','10')
METHODS=('anchor_mean','concentration_linear','log_linear')
MAXINT=2**63-1
UINT=re.compile(r'[0-9]+\Z',re.ASCII)

def uint(token):
    if type(token) is not str or not UINT.fullmatch(token):
        raise ValueError('unsigned ASCII integer token required')
    n=int(token)
    if n>MAXINT: raise ValueError('SQLite integer range exceeded')
    return n

def count_records(lines, *, format, shape, expected_entries, maximum_line_chars=4096):
    """One-pass exact format parsing, no auto-detection, no file opening.

    Duplicate coordinates are rejected by the ingest database PRIMARY KEY.
    """
    if format not in ('triplets','matrix_market_integer_general'):
        raise ValueError('explicit supported format required')
    if type(shape) is not tuple or len(shape)!=2 or any(type(n) is not int or not 0<n<=MAXINT for n in shape):
        raise ValueError('positive gene/cell dimensions required')
    if type(expected_entries) is not int or not 0<=expected_entries<=MAXINT:
        raise ValueError('expected stored-entry count required')
    if type(maximum_line_chars) is not int or maximum_line_chars<1:
        raise ValueError('positive line cap required')
    it=iter(lines)
    def bounded(line):
        if type(line) is not str or len(line)>maximum_line_chars:
            raise ValueError('nontext or overlimit count line')
        return line.rstrip('\r\n')
    if format=='matrix_market_integer_general':
        try: banner=bounded(next(it))
        except StopIteration: raise ValueError('missing banner')
        if banner!='%%MatrixMarket matrix coordinate integer general':
            raise ValueError('unsupported MatrixMarket banner')
        for line in it:
            line=bounded(line)
            if not line.strip() or line.startswith('%'): continue
            tokens=line.split()
            if len(tokens)!=3 or tuple(uint(t) for t in tokens)!=(*shape,expected_entries):
                raise ValueError('dimension/header count mismatch')
            break
        else: raise ValueError('missing dimensions')
    n=0
    for line in it:
        line=bounded(line)
        if not line.strip(): continue
        if format=='matrix_market_integer_general' and line.startswith('%'): continue
        tokens=line.split()
        if len(tokens)!=3: raise ValueError('exactly three fields required')
        gene,cell,value=(uint(t) for t in tokens)
        if not 1<=gene<=shape[0] or not 1<=cell<=shape[1]:
            raise ValueError('1-based index out of bounds')
        n+=1
        if n>expected_entries: raise ValueError('extra stored entry')
        yield gene,cell,value
    if n!=expected_entries: raise ValueError('stored-entry count mismatch')

class Engine:
    def __init__(self, db_path, *, maximum_db_bytes, maximum_cells, maximum_genes, maximum_entries):
        for n in (maximum_db_bytes,maximum_cells,maximum_genes,maximum_entries):
            if type(n) is not int or n<=0: raise ValueError('explicit positive size bounds required')
        # mode=rwc is deliberately not supplied: CREATE must be new/exclusive at
        # filesystem wrapper; this module rejects preexisting schema/state.
        self.db=sqlite3.connect(db_path)
        if self.db.execute("SELECT count(*) FROM sqlite_master").fetchone()[0]:
            self.db.close(); raise ValueError('new empty database required')
        self.db.execute('PRAGMA cache_size=-8192')
        self.db.execute('PRAGMA temp_store=FILE')
        self.db.execute('PRAGMA mmap_size=0')
        self.db.execute('PRAGMA journal_mode=DELETE')
        self.db.execute('PRAGMA synchronous=FULL')
        page=self.db.execute('PRAGMA page_size').fetchone()[0]
        pages=maximum_db_bytes//page
        if pages<1: self.db.close(); raise ValueError('database bound too small')
        self.db.execute(f'PRAGMA max_page_count={pages}')
        self.limits=(maximum_cells,maximum_genes,maximum_entries)
        self.db.executescript('''
          CREATE TABLE state(value TEXT NOT NULL); INSERT INTO state VALUES('NEW');
          CREATE TABLE genes(idx INTEGER PRIMARY KEY, id TEXT UNIQUE NOT NULL);
          CREATE TABLE groups(id INTEGER PRIMARY KEY, context TEXT, rep TEXT, drug TEXT, dose TEXT,
            UNIQUE(context,rep,drug,dose));
          CREATE TABLE cells(idx INTEGER PRIMARY KEY,id TEXT UNIQUE NOT NULL,gid INTEGER,library INTEGER NOT NULL DEFAULT 0);
          CREATE TABLE counts(cell INTEGER,gene INTEGER,value INTEGER NOT NULL,PRIMARY KEY(cell,gene)) WITHOUT ROWID;
          CREATE TABLE means(gid INTEGER,gene INTEGER,value REAL NOT NULL,PRIMARY KEY(gid,gene)) WITHOUT ROWID;
          CREATE TABLE denominators(gid INTEGER PRIMARY KEY,positive_cells INTEGER,zero_cells INTEGER);
        ''')
        self.db.commit()

    def close(self): self.db.close()

    def _stage(self,stage):
        if self.db.execute('SELECT value FROM state').fetchone()[0]!=stage:
            raise ValueError('explicit stage order violated or terminal failure')

    def _finish(self,stage):
        self.db.execute('UPDATE state SET value=?',(stage,)); self.db.commit()

    def _failed(self):
        self.db.rollback(); self._finish('FAILED')

    def preflight(self, genes, cells, *, label_rule_id):
        """Ordered normalized records ONLY, supplied by future schema adapter.

        genes: (1-based row, exact full ID); cells: (1-based column, exact ID,
        context, author rep, drug, canonical dose). Excluded columns require
        all four label fields None, never silently inferred here.
        """
        self._stage('NEW')
        try:
            if type(label_rule_id) is not str or not label_rule_id or label_rule_id!=label_rule_id.strip():
                raise ValueError('explicit externally frozen label rule ID required')
            self.label_rule_id=label_rule_id
            ng=nc=0
            for idx,gid in genes:
                ng+=1
                if type(idx) is not int or idx!=ng or ng>self.limits[1] or type(gid) is not str or not gid or gid!=gid.strip():
                    raise ValueError('explicit sequential gene rows/full IDs required')
                self.db.execute('INSERT INTO genes VALUES(?,?)',(idx,gid))
            for idx,cid,ctx,rep,drug,dose in cells:
                nc+=1
                if type(idx) is not int or idx!=nc or nc>self.limits[0] or type(cid) is not str or not cid or cid!=cid.strip():
                    raise ValueError('explicit sequential unique cell columns required')
                group=None
                if (ctx,rep,drug,dose)!=(None,None,None,None):
                    if ctx not in CONTEXTS or rep not in REPS or not ((drug in DRUGS and dose in DOSES) or (drug=='vehicle' and dose=='0')):
                        raise ValueError('unsupported normalized analysis label')
                    self.db.execute('INSERT OR IGNORE INTO groups(context,rep,drug,dose) VALUES(?,?,?,?)',(ctx,rep,drug,dose))
                    group=self.db.execute('SELECT id FROM groups WHERE context=? AND rep=? AND drug=? AND dose=?',(ctx,rep,drug,dose)).fetchone()[0]
                self.db.execute('INSERT INTO cells(idx,id,gid) VALUES(?,?,?)',(idx,cid,group))
            if not ng or not nc: raise ValueError('nonempty ordered gene/cell universe required')
            self.shape=(ng,nc)
            self._finish('PREFLIGHTED')
        except Exception: self._failed(); raise

    def ingest(self, lines, *, format, expected_entries):
        self._stage('PREFLIGHTED')
        try:
            if expected_entries>self.limits[2]: raise ValueError('entry bound exceeded')
            for gene,cell,value in count_records(lines,format=format,shape=self.shape,expected_entries=expected_entries):
                self.db.execute('INSERT INTO counts VALUES(?,?,?)',(cell,gene,value))
                cur=self.db.execute('UPDATE cells SET library=library+? WHERE idx=? AND library<=?',(value,cell,MAXINT-value))
                if cur.rowcount!=1: raise ValueError('column total integer overflow')
            self._finish('INGESTED')
        except Exception: self._failed(); raise

    def reduce(self):
        self._stage('INGESTED')
        try:
            self.db.execute('INSERT INTO denominators SELECT gid,SUM(library>0),SUM(library=0) FROM cells WHERE gid IS NOT NULL GROUP BY gid')
            self.db.execute('''INSERT INTO means SELECT c.gid,x.gene,
              SUM(x.value*1.0/c.library)/d.positive_cells FROM counts x
              JOIN cells c ON c.idx=x.cell JOIN denominators d ON d.gid=c.gid
              WHERE c.library>0 AND c.gid IS NOT NULL GROUP BY c.gid,x.gene''')
            self._finish('REDUCED')
        except Exception: self._failed(); raise

    def _group(self,context,rep,drug,dose):
        row=self.db.execute('''SELECT g.id,d.positive_cells FROM groups g
            LEFT JOIN denominators d ON d.gid=g.id WHERE context=? AND rep=? AND drug=? AND dose=?''',(context,rep,drug,dose)).fetchone()
        return row[0] if row and row[1] and row[1]>0 else None

    def _loss(self,terms):
        def stream(gid,weight):
            for gene,value in self.db.execute('SELECT gene,value FROM means WHERE gid=? ORDER BY gene',(gid,)):
                yield gene,weight*value
        merged=heapq.merge(*(stream(gid,w) for gid,w in terms))
        return math.fsum(math.fsum(v for _,v in rows)**2 for _,rows in itertools.groupby(merged,key=lambda x:x[0]))/self.shape[0]

    def diagnostics(self):
        self._stage('REDUCED')
        for row in self.db.execute('''SELECT g.context,g.rep,g.drug,g.dose,d.positive_cells,d.zero_cells
                FROM groups g JOIN denominators d ON d.gid=g.id ORDER BY g.context,g.rep,g.drug,g.dose'''):
            yield dict(zip(('context','rep','drug','dose','positive_columns','zero_library_columns'),row))

    def score_rows(self):
        """Explicit REDUCED-only iterator; no file writing or stage transition.

        Yields (table, dict); caller owns new output paths and atomic completion.
        Missing groups keep full frozen output grid with numeric None.
        """
        self._stage('REDUCED')
        for ctx,rep,drug,query in itertools.product(CONTEXTS,REPS,DRUGS,('0.1','1')):
            base=dict(context=ctx,rep=rep,drug=drug,query_uM=query,label_rule_id=self.label_rule_id,
                      ancestry='UNKNOWN',historical_exposure='UNKNOWN',independent_n='NOT_ESTABLISHED')
            q=self._group(ctx,rep,drug,query)
            vehicle=self._group(ctx,rep,'vehicle','0')
            z=self._loss(((vehicle,1.0),(q,-1.0))) if vehicle is not None and q is not None else None
            yield 'zero',base|dict(loss=z,status='supported' if z is not None else 'missing_or_zero_library_vehicle_or_query')
            for method in METHODS:
                losses={}
                for policy in ('nearest','endpoints'):
                    lo,hi=(('0.01','1') if query=='0.1' else ('0.1','10')) if policy=='nearest' else ('0.01','10')
                    a,b=self._group(ctx,rep,drug,lo),self._group(ctx,rep,drug,hi)
                    w=.5 if method=='anchor_mean' else ((float(query)-float(lo))/(float(hi)-float(lo)) if method=='concentration_linear' else (math.log(float(query))-math.log(float(lo)))/(math.log(float(hi))-math.log(float(lo))))
                    value=self._loss(((a,1-w),(b,w),(q,-1.0))) if all(g is not None for g in (a,b,q)) else None
                    losses[policy]=value
                    yield 'loss',base|dict(method=method,policy=policy,anchor_low=lo,anchor_high=hi,loss=value,status='supported' if value is not None else 'missing_or_zero_library_anchor_or_query')
                difference=losses['nearest']-losses['endpoints'] if all(v is not None for v in losses.values()) else None
                yield 'contrast',base|dict(method=method,nearest_minus_endpoints=difference,status='supported' if difference is not None else 'unsupported_policy_pair')
