"""Fresh CCTBX validation of the 120 new standard-setting outputs, with portable legacy masks."""
from pathlib import Path
import os,json,gzip,sys,csv,hashlib,subprocess
from concurrent.futures import ProcessPoolExecutor,as_completed
from qrstd3_run import STEPS,PRIOR,ROOT,WORK,OUT,panel,read,q
import validation as v
def validate(job):
    tag,mid,path,where=job
    ident,detail=v.single((path,mid,where,False))
    if detail not in ('ok','cached'):raise ValueError((tag,ident,detail))
    return tag,ident,detail
def main():
    os.chdir(ROOT)
    a,b,c=panel()
    runs=read(OUT/str(STEPS)/'runs.csv'); assert [r['model_id'] for r in runs]==a
    models={r['id']:r['target'] for r in read(ROOT/'data/cohort.csv')}
    folders={'before':ROOT/'data/models','qrnas':ROOT/'results/qrnas','standard':OUT/str(STEPS)/'models',
             'references':ROOT/'data/references'}
    paths={}; jobs=[]
    # Read v2 caches only if present and hash-checked. Reconstruct missing source caches under work/qrstd3.
    for tag in folders:
        out=WORK/str(STEPS)/'validation'/tag;out.mkdir(parents=True,exist_ok=True)
        for mid in sorted({models[i] for i in a}) if tag=='references' else a:
            legacy=PRIOR if tag=='standard' and mid in b else tag
            path=(ROOT/'results'/PRIOR if legacy==PRIOR else folders[tag])/(mid+'.pdb')
            src=ROOT/'work/validation'/legacy/(mid+'.json')
            if legacy=='standard' or not src.exists():
                src=out/(mid+'.json');jobs.append((tag,mid,path,src))
            paths[tag,mid]=(path,src)
    with ProcessPoolExecutor(max_workers=2,initializer=v.init) as pool:
        futures=[pool.submit(validate,j) for j in jobs]
        for j,f in enumerate(as_completed(futures),1):
            tag,mid,detail=f.result()
            if j%10==0 or j==len(jobs):print(j,len(jobs),tag,mid,detail,flush=True)
    records=[];states=[];validation=[]
    for (tag,mid),(path,src) in paths.items():
        rec=json.loads(src.read_text());assert rec['sha256']==q.digest(path) and rec['model']['id']==mid
        assert rec['version']==v.VERSION
        # The complete mask is the union of signed codes for bond/angle and eligible residue flags.
        # Save sparse event lists, residue flags and source hashes to allow independent checking.
        entry=dict(stage=tag,id=mid,source_pdb=str(path.relative_to(ROOT)),sha256=rec['sha256'],version=rec['version'],
                   common=rec['common'],events=rec['events'],model=rec['model'],
                   residues=[{k:r[k] for k in ['chain','resseq','base','suite_out','pucker_out']} for r in rec['residues']])
        records.append(json.dumps(entry,separators=(',',':'),allow_nan=False))
        states.append(dict(stage=tag,id=mid,source_pdb=entry['source_pdb'],sha256=entry['sha256'],version=rec['version'],
                           mask_sha256=rec['common']['atom_map_sha256']))
        if tag=='standard':
            validation.append(dict(**entry['model'],sha256=entry['sha256']))
    target=OUT/str(STEPS)/'source_masks.jsonl.gz'
    target.write_bytes(gzip.compress(('\n'.join(records)+'\n').encode(),compresslevel=5,mtime=0))
    for label,rows in [('validation',validation),('source_manifest',states)]:
        with (OUT/str(STEPS)/(label+'.csv')).open('w',newline='') as h:
            w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    print('Packed',len(records),'validated states, including',len(c),'new structures')
if __name__=='__main__':main()
