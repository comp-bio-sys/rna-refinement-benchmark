#!/usr/bin/env python3
"""Run the unchanged Boltz-2 structure model locally. The model sees only the input RNA sequence."""
import argparse, csv, hashlib, json, math, os, platform, shutil, subprocess, time
from pathlib import Path
from local_boltz_download import cache, files, root

COHORT=os.environ['STUDY5_BRANCH']
assert COHORT in ('precision','s1','s2')
seed_number=1 if COHORT=='s1' else 2
data=root/'data'/('run5'+COHORT)/'boltz'
source=root/'data'/('expansion' if COHORT=='precision' else 'extension5')
work=root/'work/revision/boltz'
tools=root/'tools/local_boltz'
with (source/'targets.csv').open() as f: target_rows={r['code']:r for r in csv.DictReader(f)}
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def validated_sequence(code):
    row=target_rows[code]
    assert row['selection']=='chosen'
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

def job(code,seed,precision):
    return f'XB_{code}_s{seed}_'+('bf16' if precision=='bf16-mixed' else 'fp32')
def main():
    parser=argparse.ArgumentParser()

    parser.add_argument('--codes',nargs='+',choices=list(target_rows))
    args=parser.parse_args()
    codes='8ZNQ 23JZ 9HRO 8ITS 9XAL'.split() if COHORT=='precision' else list(target_rows)
    assert not args.codes or set(args.codes)<=set(codes)
    plan=[(c,seed_number,'bf16-mixed' if COHORT=='precision' else '32-true') for c in args.codes or codes]
    (data/'inputs').mkdir(exist_ok=True,parents=True)
    for code,_,_ in plan:
        y=source/'boltz/inputs'/(code+'.yaml')
        dst=data/'inputs'/y.name
        if not dst.exists():shutil.copyfile(y,dst)
        assert dst.read_bytes()==y.read_bytes()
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
    versions=subprocess.check_output([tools/'venv/bin/python','-m','pip','freeze','--all'],text=True,env=env)
    if 'boltz==2.2.1' not in versions.splitlines():raise SystemExit('Expected boltz==2.2.1')
    (data/'environment_full.txt').write_text(versions)
    out=data/'predictions';out.mkdir(exist_ok=True)
    for code,seed,precision in plan:
        y,seq=validated_sequence(code)
        tag=job(code,seed,precision)
        print('Starting',tag,flush=True)
        env.update(STUDY_JOB=tag,STUDY_SEED=str(seed),STUDY_PRECISION=precision)
        dest=out/(tag+'.pdb'); report=out/(tag+'.json')
        if dest.exists() and report.exists() and json.loads(report.read_text()).get('output_sha256')==digest(dest):
            previous=json.loads(report.read_text())
            assert previous['seed']==seed and previous['precision']==precision and previous['input_sha256']==digest(y)
            assert previous['structure_api_sha256']==digest(infer) and previous['entry_point_sha256']==digest(Path(__file__))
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
        metadata=dict(branch=COHORT,entry_point_sha256=digest(Path(__file__)),id=tag,reference_id=code,model='Boltz-2',boltz='2.2.1',sequence=seq,input_sha256=digest(y),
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


