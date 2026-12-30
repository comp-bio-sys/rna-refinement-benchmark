#!/usr/bin/env python3
"""Single-worker, two-seed extension with the unchanged portable Chai-1 inference scripts."""
import argparse
import csv
import fcntl
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import time
from chai_fetch import root,tools,digest,data as pilot
from chai_run import child_environment
from expand_chai import confirm,encoded,write

work=root/'work/chai5'
audit=root/'results/chai5'
targets=root/'data/extension5/targets.csv'
py=tools/'venv/bin/python'
infer=root/'src/chai_compact_infer.py'
seeds=(1,2)


def data(seed):
    assert seed in seeds
    return root/f'data/run5s{seed}/chai'


def environment(threads):
    d=child_environment(threads)
    d.update(MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work/'xdg'),NUMBA_CACHE_DIR=str(work/'numba'),
             TORCH_HOME=str(work/'torch'),PIP_NO_CACHE_DIR='1',PIP_DISABLE_PIP_VERSION_CHECK='1')
    return d


def read_targets(seed,expected):
    raw=targets.read_bytes()
    h=hashlib.sha256(raw).hexdigest()
    if h!=expected:
        raise ValueError('Target digest differs from the frozen cohort')
    rows=[]
    for i,r in enumerate(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))),1):
        code,seq,n=r['code'],r['sequence'],int(r['length'])
        if r['selection']!='chosen' or not re.fullmatch('[A-Z0-9]{4}',code) or n!=len(seq) or not 1<=n<=224 or set(seq)-set('ACGU'):
            raise ValueError(f'Invalid input at position {i}')
        payload=f'>rna|name=A\n{seq}\n'
        rows.append(dict(order=i,reference_id=code,model_id=f'XC_{code}_s{seed}',length=n,sequence=seq,
                    input_path=str((data(seed)/'inputs'/(code+'.fasta')).relative_to(root)),
                    input_sha256=hashlib.sha256(payload.encode()).hexdigest(),seed=seed,
                    trunk_recycles=3,diffusion_timesteps=200,diffusion_samples=1,targets_sha256=h))
    assert rows and len({r['reference_id'] for r in rows})==len(rows)
    return rows


def prepare(seed,expected,environment_txt):
    folder=data(seed)
    for sub in ('inputs','provenance','predictions'):
        (folder/sub).mkdir(parents=True,exist_ok=True)
    rows=read_targets(seed,expected)
    write(folder/'inputs.json',encoded(rows),True)
    for row in rows:
        write(root/row['input_path'],f">rna|name=A\n{row['sequence']}\n",True)
    write(folder/'environment.txt',environment_txt,True)
    subprocess.run([py,'-B',root/'src/chai5_masks.py',str(seed),expected],cwd=work,env=environment(1),check=True)
    return rows


def invoke(row,hashes,env):
    seed=row['seed']
    code=row['reference_id']
    folder=data(seed)
    source=root/row['input_path']
    out,logs=folder/'predictions',folder/'provenance'
    cif,meta=out/(code+'.cif'),out/(code+'.json')
    receipt=logs/(code+'.log')
    scores=logs/(code+'.scores.npz')
    failure=logs/(code+'.failure.log')
    assert digest(source)==row['input_sha256'] and digest(targets)==row['targets_sha256']
    baseline=json.loads((pilot/'predictions/8SCF.json').read_text())
    opts=dict(baseline['options'],seed=seed)
    if meta.exists():
        j=json.loads(meta.read_text())
        assert j['output_sha256']==j['cif_sha256']==digest(cif) and j['log_sha256']==digest(receipt)
        assert j['scores_sha256']==digest(scores) and j['model_id']==row['model_id']
        assert j['options']==opts and j['asset_sha256']==hashes and j['runner_sha256']==digest(infer)
        assert all(j[k]==row[k] for k in ('seed','reference_id','input_sha256','targets_sha256','order'))
        print('Reused verified model',row['model_id'],flush=True)
        return True
    if failure.exists():
        print('Preserving failed attempt',row['model_id'],flush=True)
        return False
    if any(p.exists() for p in (cif,receipt,scores)):
        raise ValueError('Partial unindexed output, inspect before continuing: '+row['model_id'])
    task=work/(row['model_id']+'_'+str(time.time_ns()))
    log=task.with_suffix('.log')
    cmd=[str(py),'-B','-u',str(infer),str(source),str(task),'cpu',str(seed)]
    print('Launching',row['model_id'],log.name,flush=True)
    start=time.monotonic()
    with log.open('x') as stream:
        proc=subprocess.run(cmd,cwd=work,env=env,stdout=stream,stderr=subprocess.STDOUT)
    elapsed=time.monotonic()-start
    text=log.read_text().replace(str(root),'PROJECT').replace(str(Path.home()),'HOME')
    if proc.returncode:
        write(failure,text,True)
        print('Failed',row['model_id'],proc.returncode,flush=True)
        return False
    j=json.loads((task/'inference.json').read_text())
    raw=task/'pred.model_idx_0.cif'
    original=task/'scores.model_idx_0.npz'
    assert digest(raw)==j['cif_sha256'] and j['input_sha256']==digest(source)
    assert j['options']==opts and j['cpu_threads']==4 and j['input_length']==row['length']
    assert j['cpu_portability']['code_sha256']==baseline['cpu_portability']['code_sha256']
    assert digest(targets)==row['targets_sha256']
    write(receipt,text,True)
    for src,dst in ((original,scores),(raw,cif)):
        tmp=dst.with_suffix(dst.suffix+'.tmp')
        shutil.copyfile(src,tmp)
        tmp.replace(dst)
        assert digest(dst)==digest(src)
    j.update(model_id=row['model_id'],reference_id=code,wall_seconds=elapsed,runner_sha256=digest(infer),
             asset_sha256=hashes,scores_sha256=digest(scores),output_sha256=digest(cif),seed=seed,
             input_sequence=row['sequence'],targets_sha256=row['targets_sha256'],log_sha256=digest(receipt),
             order=row['order'],command=[part.replace(str(root),'PROJECT') for part in cmd])
    write(meta,encoded(j),True)
    print('Completed',row['model_id'],round(elapsed,2),digest(cif),flush=True)
    return True


def main():
    if not __debug__:
        raise SystemExit('Use Python without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--preflight',action='store_true',help='Only verify the installed pilot software and assets')
    mode.add_argument('--prepare',action='store_true',help='Create inputs and verify masks, without inference')
    mode.add_argument('--run',action='store_true',help='Prepare, then run one complete series per seed')
    parser.add_argument('--targets-sha256')
    args=parser.parse_args()
    if not args.preflight and not args.targets_sha256:
        parser.error('Supply --targets-sha256 from the frozen cohort')
    work.mkdir(parents=True,exist_ok=True)
    audit.mkdir(parents=True,exist_ok=True)
    lock=(work/'lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    env=environment(4)
    hashes=confirm(env)
    print('Pilot code, package and seven assets verified.',flush=True)
    if args.preflight:
        return
    ver=subprocess.check_output([py,'-m','pip','freeze','--all'],env=env,text=True)
    plans={s:prepare(s,args.targets_sha256,ver) for s in seeds}
    assert (data(1)/'compact_mask_checks.json').read_bytes()==(data(2)/'compact_mask_checks.json').read_bytes()
    assert [r['input_sha256'] for r in plans[1]]==[r['input_sha256'] for r in plans[2]]
    config=dict(targets_sha256=args.targets_sha256,seeds=list(seeds),threads=4,workers=1,
                n_targets=len(plans[1]),planned=[r['model_id'] for s in seeds for r in plans[s]],
                environment_sha256=digest(data(1)/'environment.txt'),asset_sha256=hashes,
                pilot_source_integrity_sha256=digest(pilot/'source_integrity.json'),
                code_sha256={f:digest(root/'src'/f) for f in ('chai5.py','chai5_masks.py','expand_chai.py','chai_fetch.py','chai_run.py')})
    write(audit/'plan.json',encoded(config),True)
    print('Frozen run plan',len(config['planned']),args.targets_sha256,flush=True)
    if args.prepare:
        return
    failed=[]
    for seed in seeds:
        for row in plans[seed]:
            if not invoke(row,hashes,env):
                failed.append(row['model_id'])
    print('Finished all planned jobs. Failed IDs',failed,flush=True)
    if failed:
        raise SystemExit(1)


if __name__=='__main__':
    main()
