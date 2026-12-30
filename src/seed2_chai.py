#!/usr/bin/env python3
"""Rerun the frozen RNA expansion with seed 2, in file order, using the existing checked CPU Chai-1 entry point."""
import argparse,csv,fcntl,hashlib,io,json,os,re,shutil,subprocess,sys,time
from pathlib import Path
from chai_fetch import root,tools,cache,digest,data as pilot
from chai_run import validate_assets,child_environment

data=root/'data/seed2/chai'
first=root/'data/expansion/chai'
work=root/'work/seed2_chai'
targets=first.parent/'targets.csv'
py=tools/'venv/bin/python'
infer=root/'src/chai_compact_infer.py'
out=data/'predictions'
logs=data/'provenance'
fasta=data/'inputs'

def encoded(x):
    return json.dumps(x,indent=2,allow_nan=False)+'\n'

def write(p,s,immutable=False):
    if immutable and p.exists():
        if p.read_bytes()!=s.encode():raise ValueError('Frozen record changed: '+p.name)
        return
    temp=p.with_name(p.name+'.tmp')
    temp.write_text(s)
    temp.replace(p)

def environment(threads):
    d=child_environment(threads)
    d.update(MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work/'xdg'),NUMBA_CACHE_DIR=str(work/'numba'),
             TORCH_HOME=str(work/'torch'),PIP_NO_CACHE_DIR='1',PIP_DISABLE_PIP_VERSION_CHECK='1')
    return d

def read_targets():
    raw=targets.read_bytes()
    h=hashlib.sha256(raw).hexdigest()
    rows=[]
    for i,r in enumerate(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))),1):
        code,seq,n=r['code'],r['sequence'],int(r['length'])
        if not re.fullmatch('[A-Z0-9]{4}',code) or n!=len(seq) or not 1<=n<=224 or set(seq)-set('ACGU'):
            raise ValueError(f'Bad expansion input at position {i}')
        s=f'>rna|name=A\n{seq}\n'
        rows.append(dict(order=i,reference_id=code,model_id='LOCAL_C1_'+code+'_seed2',length=n,sequence=seq,
                    input_path=str((fasta/(code+'.fasta')).relative_to(root)),input_sha256=hashlib.sha256(s.encode()).hexdigest(),
                    seed=2,trunk_recycles=3,diffusion_timesteps=200,diffusion_samples=1,targets_sha256=h))
    if not rows or len(set(r['reference_id'] for r in rows))!=len(rows):raise ValueError('Need unique target IDs')
    original=json.loads((first/'inputs.json').read_text())
    for r,old in zip(rows,original,strict=True):
        assert (r['reference_id'],r['input_sha256'],r['targets_sha256'])==(old['reference_id'],old['input_sha256'],old['targets_sha256'])
        assert digest(root/old['input_path'])==r['input_sha256']
    return rows

def confirm(env):
    hashes=validate_assets()
    hashes_used=json.loads((pilot/'predictions/8SCF.json').read_text())
    assert hashes==hashes_used['asset_sha256']
    for name,value in hashes_used['cpu_portability']['code_sha256'].items():
        if digest(root/'src'/name)!=value:raise ValueError('Changed pilot inference script: '+name)
    src=json.loads((pilot/'source_integrity.json').read_text())
    site=Path(subprocess.check_output([py,'-B','-c','import sysconfig;print(sysconfig.get_path("purelib"))'],env=env,text=True).strip())
    assert src['source_sha256']=={str(p.relative_to(site)):digest(p) for p in (site/'chai_lab').rglob('*.py')}
    return hashes

def invoke(row,hashes,env):
    code=row['reference_id']
    source=root/row['input_path']
    if digest(source)!=row['input_sha256'] or digest(targets)!=row['targets_sha256']:raise ValueError('Changed input '+code)
    cif=out/(code+'.cif')
    meta=out/(code+'.json')
    if meta.exists():
        obj=json.loads(meta.read_text())
        if not (obj['cif_sha256']==obj['output_sha256']==digest(cif) and obj['input_sha256']==row['input_sha256']
            and obj['seed']==2 and obj['asset_sha256']==hashes and obj['targets_sha256']==row['targets_sha256'] and obj['runner_sha256']==digest(infer)
            and obj['scores_sha256']==digest(logs/(code+'.scores.npz')) and obj['log_sha256']==digest(logs/(code+'.log'))):
            raise ValueError('Refusing to overwrite an existing prediction '+code)
        print('Reused verified model',code,flush=True)
        return
    folder=work/(code+'_'+str(time.time_ns()))
    log=folder.with_suffix('.log')
    cmd=[str(py),'-B','-u',str(infer),str(source),str(folder),'cpu','2']
    print('Launching',code,'cpu',log.name,flush=True)
    t=time.monotonic()
    with log.open('w') as f:proc=subprocess.run(cmd,cwd=work,env=env,stdout=f,stderr=subprocess.STDOUT)
    elapsed=time.monotonic()-t
    record=logs/(code+('.log' if proc.returncode==0 else '.failure.log'))
    write(record,log.read_text().replace(str(root),'PROJECT').replace(str(Path.home()),'HOME'))
    if proc.returncode:raise RuntimeError('Inference failed. Inspect '+str(record))
    obj=json.loads((folder/'inference.json').read_text())
    raw=folder/'pred.model_idx_0.cif'
    scores=folder/'scores.model_idx_0.npz'
    assert digest(raw)==obj['cif_sha256'] and obj['input_sha256']==digest(source)
    assert obj['options']==dict(json.loads((pilot/'predictions/8SCF.json').read_text())['options'],seed=2)
    assert obj['cpu_threads']==int(env['OMP_NUM_THREADS'])
    if cif.exists() and digest(cif)!=digest(raw):raise ValueError('Unindexed CIF conflict '+code)
    shutil.copyfile(scores,logs/(code+'.scores.npz'))
    shutil.copyfile(raw,cif.with_suffix('.cif.tmp'))
    cif.with_suffix('.cif.tmp').replace(cif)
    obj.update(model_id=row['model_id'],reference_id=code,wall_seconds=elapsed,runner_sha256=digest(infer),
        asset_sha256=hashes,scores_sha256=digest(scores),output_sha256=digest(cif),seed=2,input_sequence=row['sequence'],
        targets_sha256=row['targets_sha256'],log_sha256=digest(record),order=row['order'],
        command=[part.replace(str(root),'PROJECT') for part in cmd])
    write(meta,encoded(obj),True)
    print('Completed',code,round(elapsed,2),digest(cif),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,choices=[1,2,3,4],default=4)
    parser.add_argument('--after-seed1',action='store_true',help='Wait until the first series has finished before loading or running the model')
    parser.add_argument('--preflight',action='store_true',help='Only check the model installation and frozen pilot files')
    parser.add_argument('--prepare-only',action='store_true',help='Write FASTAs and validate masks without predicting')
    args=parser.parse_args()
    for path in (work,data,out,logs,fasta):path.mkdir(parents=True,exist_ok=True)
    lock=(work/'lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if args.after_seed1:
        print('Waiting for seed 1 to finish.',flush=True)
        rows=read_targets()
        while any(not (first/'predictions'/(r['reference_id']+'.json')).is_file() for r in rows):
            time.sleep(10)
        for r in rows:
            c=first/'predictions'/(r['reference_id']+'.cif')
            j=json.loads(c.with_suffix('.json').read_text())
            assert j['seed']==1 and j['input_sha256']==r['input_sha256'] and j['output_sha256']==digest(c)
        print('All first-series outputs present. Starting seed 2.',flush=True)
    env=environment(args.threads)
    hashes=confirm(env)
    print('Pilot code, package and seven assets verified.',flush=True)
    if args.preflight:return
    rows=read_targets()
    write(data/'inputs.json',encoded(rows),True)
    for r in rows:write(root/r['input_path'],f">rna|name=A\n{r['sequence']}\n",True)
    ver=subprocess.check_output([py,'-m','pip','freeze','--all'],env=env,text=True)
    write(data/'environment.txt',ver,True)
    print('Frozen input count',len(rows),rows[0]['targets_sha256'],flush=True)
    subprocess.run([py,'-B',root/'src/seed2_chai_masks.py'],cwd=work,env=environment(1),check=True)
    assert json.loads((data/'compact_mask_checks.json').read_text())==json.loads((first/'compact_mask_checks.json').read_text())
    if args.prepare_only:return
    for row in rows:
        invoke(row,hashes,env)
    print('Completed the full series.',flush=True)
if __name__=='__main__':main()
