#!/usr/bin/env python3
"""Run the predeclared sequence-only Chai-1 series and preserve predictor output."""
import argparse, csv, json, os, platform, shutil, subprocess, sys,time
from pathlib import Path
from chai_fetch import root,tools,cache,data,assets,digest

def child_environment(threads):
    d=dict(os.environ,CHAI_DOWNLOADS_DIR=str(cache),MPLCONFIGDIR=str(tools/'mpl'),
        XDG_CACHE_HOME=str(tools/'xdg'),NUMBA_CACHE_DIR=str(tools/'numba'),PYTHONDONTWRITEBYTECODE='1',
        TORCH_HOME=str(tools/'torch'),WANDB_MODE='disabled',HF_HUB_OFFLINE='1')
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        d[key]=str(threads)
    return d

def validate_assets():
    confirmed=json.loads((data/'assets.json').read_text())
    if set(x['name'] for x in confirmed)!=set(assets):raise ValueError('Unexpected asset list')
    for row in confirmed:
        name=row['name']
        p=cache/('models_v2' if name.endswith('.pt') else '')/name
        if not p.is_file() or p.stat().st_size!=assets[name][0] or digest(p)!=row['sha256']:
            raise ValueError('Missing or changed asset '+name)
    return {x['name']:x['sha256'] for x in confirmed}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--device',choices=['cpu','cuda:0'],default='cpu')
    parser.add_argument('--limit',type=int,choices=[1,2,3,4],default=4)
    parser.add_argument('--portable-cpu',action='store_true',help='Use separate output directory and documented native CPU operations')
    parser.add_argument('--compact-blocks',action='store_true',help='For inputs 2 through 4, test shorter masked blocks and use them only after a paired forward validation')
    parser.add_argument('--seed',type=int,choices=[1,2],default=1)
    parser.add_argument('--threads',type=int,choices=[1,2,3,4],default=2)
    args=parser.parse_args()
    if args.compact_blocks and not args.portable_cpu:parser.error('Compact blocks require --portable-cpu')
    if args.portable_cpu and args.device!='cpu':parser.error('Portability settings require --device cpu')
    inputs=json.loads((data/'inputs.json').read_text())[:args.limit]
    asset_hashes=validate_assets()
    env=child_environment(args.threads)
    py=tools/'venv/bin/python'
    out=data if args.seed==1 else data/'seed2'
    if not args.portable_cpu:out=out/'stock'
    export=out/'predictions'
    logs=out/'provenance'
    for d in (logs,export,tools/'runs'):d.mkdir(exist_ok=True,parents=True)
    ver=subprocess.check_output([py,'-m','pip','freeze','--all'],env=env,text=True)
    (out/'environment.txt').write_text(ver)
    for row in inputs:
        compact=args.compact_blocks and row['order']>1
        infer=root/'src'/('chai_compact_infer.py' if compact else 'chai_native_infer.py' if args.portable_cpu else 'chai_infer.py')
        code=row['reference_id']
        source=root/row['input_path']
        if digest(source)!=row['input_sha256'] or source.read_text()!=f">rna|name=A\n{row['sequence']}\n":
            raise ValueError('Input mismatch '+code)
        cif=export/(code+'.cif')
        meta=export/(code+'.json')
        if meta.is_file() and cif.is_file():
            obj=json.loads(meta.read_text())
            if (obj['cif_sha256']==digest(cif) and obj['input_sha256']==digest(source)
                and obj['options']['device']==args.device and obj['seed']==args.seed and obj['asset_sha256']==asset_hashes
                and obj['runner_sha256']==digest(infer)):
                print(code,'verified previous prediction',flush=True)
                continue
            raise ValueError('Refusing to overwrite an existing prediction '+code)
        folder=tools/'runs'/(('cpu_' if args.portable_cpu else '')+f'{code}_{time.time_ns()}')
        log=folder.with_suffix('.log')
        cmd=[str(py),'-B','-u',str(infer),str(source),str(folder),args.device,str(args.seed)]
        start=time.monotonic()
        print('Launching',code,args.device,log.name,flush=True)
        with log.open('w') as f:
            proc=subprocess.run(cmd,cwd=tools,env=env,stdout=f,stderr=subprocess.STDOUT)
        elapsed=time.monotonic()-start
        sanitized=log.read_text().replace(str(root),'PROJECT')
        (logs/(code+('.log' if proc.returncode==0 else '.failure.log'))).write_text(sanitized)
        if proc.returncode!=0:raise RuntimeError(f'{code} failed with status {proc.returncode}. See {log}')
        obj=json.loads((folder/'inference.json').read_text())
        raw=folder/'pred.model_idx_0.cif'; scores=folder/'scores.model_idx_0.npz'
        assert digest(raw)==obj['cif_sha256'] and obj['input_sha256']==digest(source)
        shutil.copyfile(raw,cif)
        shutil.copyfile(scores,logs/(code+'.scores.npz'))
        obj.update(model_id=row['model_id']+('' if args.seed==1 else '_seed2'),reference_id=code,wall_seconds=elapsed,runner_sha256=digest(infer),
                   asset_sha256=asset_hashes,scores_sha256=digest(scores),output_sha256=digest(cif),seed=args.seed,input_sequence=row['sequence'],
                   command=[part.replace(str(root),'PROJECT') for part in cmd])
        meta.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
        print('Completed',code,round(elapsed,2),digest(cif),flush=True)
if __name__=='__main__':main()
