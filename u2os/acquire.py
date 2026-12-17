from pathlib import Path
import json,hashlib,requests,sys
H=Path(__file__).resolve().parent
def need(b,msg):
    if not b:raise ValueError(msg)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    p=json.loads((H/'ACQUISITION_ADMISSION.json').read_text())
    need(p['status']=='ROOT_ADMITTED_EXACT_PUBLIC_ACQUISITION','not admitted')
    for path,want in p['source_pins'].items():need(sha(path)==want,'source changed '+path)
    a=json.loads((H/'PUBLIC_INPUT_ALLOWLIST.json').read_text())
    out=H/'acquisition/files';out.mkdir(exist_ok=False)
    records=[]
    try:
        for row in a['files']:
            name=row['filename'];need(Path(name).name==name and name.endswith('.RData'),'unexpected path')
            need(row['url'].startswith('https://raw.githubusercontent.com/Novartis/DRUG-seq/master/data/flowcell_4000_UMI_decode_'),'URL not allowed')
            partial=out/(name+'.partial');n=0;s256=hashlib.sha256();s1=hashlib.sha1(b'blob '+str(row['bytes']).encode()+b'\0')
            with requests.get(row['url'],stream=True,timeout=(20,45),allow_redirects=False) as r:
                need(r.status_code==200,'HTTP '+str(r.status_code))
                with partial.open('xb') as f:
                    for b in r.iter_content(65536):
                        n+=len(b);need(n<=row['bytes'],'size overrun');f.write(b);s256.update(b);s1.update(b)
            need(n==row['bytes'] and s1.hexdigest()==row['git_blob'],'exact git-blob identity failed')
            dest=out/name;need(not dest.exists(),'output collision');partial.rename(dest)
            records.append(dict(**row,sha256=s256.hexdigest(),status='PASS_IDENTITY_ONLY',local=str(dest)))
            print('ACQUIRED',name,n,flush=True)
        need(sum(x['bytes'] for x in records)==a['total_bytes'] and len(records)==9,'allowlist not complete')
        with (out/'RECEIPT.json').open('x') as f:json.dump(dict(status='PASS_EXACT_PUBLIC_BODY_ACQUISITION',records=records,protocol_sha256=sha(H/'PROTOCOL_V2.json'),decoded=False,held_test_closed_unscored=1354),f,indent=2)
    except Exception as e:
        with (out/'FAILED.json').open('x') as f:json.dump(dict(status='FAIL',completed=records,error=repr(e),automatic_retry=False),f,indent=2)
        raise
if __name__=='__main__':main()
