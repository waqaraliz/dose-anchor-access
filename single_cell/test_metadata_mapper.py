"""Full synthetic metadata fixtures; no public biological body is opened."""
import gzip,hashlib,json,pathlib,sqlite3,tempfile,unittest
from unittest.mock import patch
import metadata_mapper as m

ROOT=pathlib.Path(__file__).resolve().parent
SHEET=ROOT/'fixtures'/'GSM7056151_sciPlex_4_hash_sample_sheet.txt'
CELL='fictional_x_y_z_1';OTHER='background_x_y_z_5'
ID='plate6_0_DDR1IN_10_rep1';CONTROL='plate6_0_vehicle_0_rep1'

def fixture(folder,hash_rows=None,cells=None):
    payloads={'sheet':SHEET.read_bytes(),'genes':b'ENSG00000000000.1\tfictional\nENSG00000000000.1_PAR_Y\tfictionalY\n','cells':(cells or CELL+'\tRNA_name\n').encode(),'hashes':(hash_rows or f'Hash_name\t{CELL}\t{ID}\t1\t10\nHash_name\t{CELL}\t{CONTROL}\t1\t2\nHash_other\t{OTHER}\t{ID}\t1\t6\n').encode()}
    pins={};caps={}
    for kind,data in payloads.items():
        compressed=gzip.compress(data,mtime=0);path=folder/('GSM7056151_sciPlex_4_'+m.SUFFIX[kind]);path.write_bytes(compressed)
        caps[kind]=len(compressed);pins[kind]=hashlib.sha256(compressed).hexdigest()
    return pins,caps

class MetadataMapperTests(unittest.TestCase):
    def test_exact_join_order_full_gene_and_background(self):
        with tempfile.TemporaryDirectory(prefix='literal_',dir=ROOT) as temp:
            base=pathlib.Path(temp);pins,caps=fixture(base)
            with patch.dict(m.COMPRESSED_CAP,caps):result=m.run(base,base/'out',pins)
            self.assertEqual(result['shape']['designs'],372)
            self.assertEqual(result['hash_cells_not_in_RNA'],1)
            self.assertEqual(result['assignment_status_counts'],{'retained_monotherapy':1})
            self.assertEqual(result['exact_sample_relations'],[{'rna_sample':'RNA_name','hash_sample':'Hash_name','joined_cells':1}])
            with sqlite3.connect(base/'out/metadata.sqlite') as db:
                self.assertEqual(db.execute('SELECT id FROM genes ORDER BY row_index').fetchall(),[('ENSG00000000000.1',),('ENSG00000000000.1_PAR_Y',)])
                self.assertEqual(db.execute('SELECT context,drug,total_hash,top_hash,second_hash FROM normalized_cells').fetchone(),('A172','DDR1IN',12,10,2))
            db.close()

    def test_thresholds_exact_boundary_ties_and_context(self):
        self.assertIsNone(m.classify(7,5,2,1))
        self.assertEqual(m.classify(6,4,2,1),'raw_ratio_below_2_5')
        self.assertIsNone(m.classify(5,5,0,1))
        self.assertEqual(m.classify(10,5,5,2),'tied_raw_maximum')
        self.assertEqual(m.classify(4,4,0,1),'low_raw_hash_total')
        self.assertEqual(m.rt_context('a_b_c_d_96'),(96,'U87MG',None))
        self.assertEqual(m.rt_context('a_b_c_d_97'),(97,None,'outside_RT_1_96'))
        self.assertEqual(m.rt_context('a_b_c_d_01'),(1,'A172',None))
        with self.assertRaises(ValueError):m.rt_context('a_b_c_d_1a')

    def test_duplicate_hash_or_sample_mismatch_rejected(self):
        for extra in [f'Hash_name\t{CELL}\t{ID}\t1\t2\n',f'Other_sample\t{CELL}\t{CONTROL}\t1\t2\n',f'Hash_name\t{CELL}\tUNKNOWN\t1\t2\n',f'Hash_name\t{CELL}\t{CONTROL}\t2\t2\n']:
            with self.subTest(extra=extra),tempfile.TemporaryDirectory(prefix='literal_',dir=ROOT) as temp:
                base=pathlib.Path(temp);pins,caps=fixture(base,f'Hash_name\t{CELL}\t{ID}\t1\t10\n'+extra)
                with patch.dict(m.COMPRESSED_CAP,caps),self.assertRaises((ValueError,sqlite3.IntegrityError)):m.run(base,base/'out',pins)
                self.assertEqual(json.loads((base/'out/METADATA_DIAGNOSTICS.json').read_text())['status'],'FAILED_TERMINAL_NO_ADMISSION')

    def test_digest_row_caps_duplicate_RNA_and_no_heuristic_join(self):
        with tempfile.TemporaryDirectory(prefix='literal_',dir=ROOT) as temp:
            base=pathlib.Path(temp);pins,caps=fixture(base,cells=CELL+'\tRNA_name\n'+CELL+'\tRNA_name\n')
            with patch.dict(m.COMPRESSED_CAP,caps),self.assertRaises(sqlite3.IntegrityError):m.run(base,base/'dup',pins)
            pins,caps=fixture(base,cells='different_x_y_z_1\tRNA_name\n')
            with patch.dict(m.COMPRESSED_CAP,caps):result=m.run(base,base/'nojoin',pins)
            self.assertEqual(result['assignment_status_counts'],{'missing_hash_cell':1})
            self.assertEqual(result['hash_cells_not_in_RNA'],2)
            with patch.dict(m.COMPRESSED_CAP,caps),patch.dict(m.LIMITS,{'genes':(1,1024)}),self.assertRaises(ValueError):m.run(base,base/'cap',pins)
            pins['genes']='0'*64
            with patch.dict(m.COMPRESSED_CAP,caps),self.assertRaises(ValueError):m.run(base,base/'badsha',pins)

    def test_declared_sample_resource_cardinality(self):
        for n,should_pass in [(33,True),(4097,False)]:
            with self.subTest(n=n),tempfile.TemporaryDirectory(prefix='literal_',dir=ROOT) as temp:
                base=pathlib.Path(temp)
                cells=''.join(f'fictional{i}_b_c_d_1\tRNA{i}\n' for i in range(n))
                pins,caps=fixture(base,cells=cells)
                with patch.dict(m.COMPRESSED_CAP,caps):
                    if should_pass:self.assertEqual(m.run(base,base/'out',pins)['shape']['cells'],33)
                    else:
                        with self.assertRaisesRegex(ValueError,'cardinality cap'):m.run(base,base/'out',pins)

if __name__=='__main__':unittest.main()
