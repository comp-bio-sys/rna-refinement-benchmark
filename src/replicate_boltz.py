#!/usr/bin/env python3
"""Run the unchanged Boltz-2 structure model locally. The model sees only the input RNA sequence."""
import argparse, csv, hashlib, json, math, os, platform, shutil, subprocess, time
from pathlib import Path
from local_boltz_download import cache, files, root

data=root/'data/replication'
work=root/'work/revision/boltz'
tools=root/'tools/local_boltz'
# 8SCH contains the entire 8SCF segment. 8UPY is the second tRNA in the 8UPT paper.
# Use one reference per paper, preferring the shorter construct, irrespective of accuracy.
candidates=['8JHP','8SCF','8UPT','9OBM']
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def validated_sequence(code):
    with (root/'data/modern/screening.csv').open() as f:
        row=next(x for x in csv.DictReader(f) if x['code']==code)
    if row['selection']!='included':
        raise ValueError('Ineligible sequence')
    sequence=row['sequence']
    if set(sequence)-set('ACGU') or len(sequence)!=int(row['length']):
        raise ValueError('Invalid RNA sequence')
    y=data/'inputs'/f'{code}.yaml'
    expected=f'version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {sequence}\n'
    if y.read_text()!=expected:raise ValueError(f'Unexpected target input {y}')
    return y,sequence
def check_output(pdb,sequence):
    residues={};atoms=set()
    for line in pdb.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            key=(line[21],line[22:27])
            if (key,line[12:16]) in atoms:raise ValueError('Duplicate atom')
            atoms.add((key,line[12:16]))
            residues[key]=line[17:20].strip()
            if not all(math.isfinite(float(line[i:i+8])) for i in [30,38,46]):
                raise ValueError('Nonfinite coordinate')
    if ''.join(residues.values())!=sequence or len(set(k[0] for k in residues))!=1:
        raise ValueError(f'Sequence mismatch {pdb}')
    if not all((key," C1'") in atoms or any(k==key and atom.strip()=="C1'" for (k,atom) in atoms) for key in residues):
        raise ValueError('Missing sugar anchors')
    return len(atoms)

core=candidates
extra='6VZC 7UGA 6MXQ 7KUB 8FCS 7SHX'.split()
def job(code,seed,precision):
    if precision=='sampling-fp32':return f'B2_{code}_s{seed}_sampling'
    return f'B2_{code}_s{seed}_'+('bf16' if precision=='bf16-mixed' else 'fp32')
plan=[('9OBM',1,'bf16-mixed')]+[(i,2,'bf16-mixed') for i in core]+[(i,1,'32-true') for i in core[:2]]+[(i,1,'bf16-mixed') for i in extra]
followup=[(c,1,'32-true') for c in core[2:]]+[(c,2,'32-true') for c in core]
localize=[(c,1,'sampling-fp32') for c in core]
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--lane',type=int,choices=[0,1])
    parser.add_argument('--followup',action='store_true')
    parser.add_argument('--sampling',action='store_true')
    args=parser.parse_args()
    required={k:v for k,v in files.items() if k!="boltz2_aff.ckpt"}
    for name,(size,sha) in required.items():
        path=cache/name
        if not path.is_file() or path.stat().st_size!=size or digest(path)!=sha:
            raise SystemExit(f'Unverified or incomplete {name}. Run src/local_boltz_download.py first.')
    work.mkdir(parents=True,exist_ok=True)
    env={**os.environ,'OMP_NUM_THREADS':'2','MKL_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'2',
         'VECLIB_MAXIMUM_THREADS':'2','NUMBA_NUM_THREADS':'2','OMP_THREAD_LIMIT':'2',
         'MPLCONFIGDIR':str(work/'mpl'),'XDG_CACHE_HOME':str(work/'cache'),'WANDB_MODE':'disabled',
         'HF_HUB_OFFLINE':'1','TOKENIZERS_PARALLELISM':'false','PYTHONDONTWRITEBYTECODE':'1'}
    infer=root/'src/replicate_boltz_infer.py'
    if args.sampling:infer=root/'src/sampling_infer.py'
    versions=subprocess.check_output([tools/'venv/bin/python','-m','pip','freeze','--all'],text=True,env=env)
    if 'boltz==2.2.1' not in versions.splitlines():raise SystemExit('Expected boltz==2.2.1')
    (data/'environment.txt').write_text(versions)
    out=data/'predictions';out.mkdir(exist_ok=True)
    for i,(code,seed,precision) in enumerate(localize if args.sampling else followup if args.followup else plan):
        if args.lane is not None and i%2!=args.lane:continue
        y,seq=validated_sequence(code)
        tag=job(code,seed,precision)
        print('Starting',tag,flush=True)
        env.update(STUDY_JOB=tag,STUDY_SEED=str(seed),STUDY_PRECISION='bf16-mixed' if args.sampling else precision)
        dest=out/(tag+'.pdb'); report=out/(tag+'.json')
        if dest.exists() and report.exists() and json.loads(report.read_text()).get('output_sha256')==digest(dest):
            check_output(dest,seq)
            print('Previously completed',code,flush=True)
            continue
        cmd=[str(tools/'venv/bin/python'),'-B','-u',str(infer),str(y)]
        start=time.monotonic()
        with (work/(tag+'.log')).open('w') as log:
            subprocess.run(cmd,check=True,env=env,cwd=work,stdout=log,stderr=subprocess.STDOUT)
        elapsed=time.monotonic()-start
        hits=list((work/tag/f'boltz_results_{code}'/'predictions').glob('**/*_model_0.pdb'))
        if len(hits)!=1:raise RuntimeError('Expected exactly one local prediction for '+code)
        n=check_output(hits[0],seq)
        shutil.copyfile(hits[0],dest)
        metadata=dict(id=tag,reference_id=code,model='Boltz-2',boltz='2.2.1',sequence=seq,input_sha256=digest(y),
            output_sha256=digest(dest),atoms=n,wall_seconds=elapsed,platform=platform.platform(),
            cli=[s.replace(str(root),'PROJECT') for s in cmd],asset_sha256={k:v[1] for k,v in required.items()},
            structure_api_sha256=digest(infer),recycling_steps=3,sampling_steps=200,diffusion_samples=1,seed=seed,
            precision=precision,step_scale=1.5,device='cpu',threads=2,steering=False,msa_server=False)
        d=work/tag/f'boltz_results_{code}'
        metadata['input_record']=json.loads((d/'processed'/'records'/(code+'.json')).read_text())
        metadata['confidence']=json.loads((hits[0].parent/('confidence_'+code+'_model_0.json')).read_text())
        assert not metadata['input_record']['templates'] and metadata['input_record']['chains'][0]['msa_id']==-1
        (out/(tag+'.log')).write_text((work/(tag+'.log')).read_text().replace(str(root),'PROJECT'))
        report.write_text(json.dumps(metadata,indent=2)+'\n')
        print(code,n,round(elapsed,2),metadata['output_sha256'],flush=True)
if __name__=='__main__':main()
