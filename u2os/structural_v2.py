from pathlib import Path
import csv,json,gc
from streaming_decode_v2 import decode,binding,digest,need,H
def main():
    p=json.loads((H/'STRUCTURAL_REPLACEMENT_ADMISSION.json').read_text());need(p['status']=='ROOT_ADMITTED_ONE_SCHEMA_REPLACEMENT','not admitted')
    for path,want in p['pins'].items():need(digest(path)==want,'pin changed '+path)
    receipt=json.loads((H/'acquisition/files/RECEIPT.json').read_text())
    need(receipt['status']=='PASS_EXACT_PUBLIC_BODY_ACQUISITION' and receipt['decoded'] is False,'acquisition failed')
    meta=list(csv.DictReader((H/'sources/drugseq2022_meta.csv').open(newline='')))
    out=H/'structural_replacement/outputs';out.mkdir(exist_ok=False);first=None;records=[]
    for item in receipt['records']:
        plate=item['filename'].removeprefix('flowcell_4000_UMI_decode_').removesuffix('.RData')
        subset=[r for r in meta if r['plate_barcode']==plate];need(len(subset)==360,'metadata plate differs')
        a,genes,wells=decode(item['local'],item['sha256'])
        matrix,lib,canonical,record=binding(a,genes,wells,subset)
        if first is None:first=canonical
        else:need(first==canonical,'different exact nonERCC feature universes')
        records.append(dict(plate=plate,batch=subset[0]['batch'],**record))
        print('STRUCTURE',plate,a.shape,len(canonical),flush=True)
        del a,genes,wells,matrix,lib,canonical;gc.collect()
    need(len(records)==9,'missing plates')
    with (out/'RESULT.json').open('x') as f:json.dump(dict(status='PASS_EXACT_SCHEMA_AND_JOINS',records=records,features=len(first),gene_ids=first,losses_computed=False,held_test_closed_unscored=1354),f,indent=2)
if __name__=='__main__':main()
