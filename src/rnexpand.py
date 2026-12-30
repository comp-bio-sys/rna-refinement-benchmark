"""Re-run the published RNAdvisor helpers on the eligible ten-target expansion runs only.

Seeds use separate caches under results/rnexpand and results/rnseed2. Read-only inputs, one worker
at a time, no new model generation and no web service calls.
"""
from pathlib import Path
import csv, json, os, re, subprocess, sys
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var]='1'
import rnmore as native
from rnmore_ost import IMAGE as OST_IMAGE
import pandas as pd

from rnexpand_config import ROOT,F,O,W,GROUPS,SEED,check_screen
native.W=W
native.OUT=W
sha=native.sha

def rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))

def matrix():
    targets={'X_'+r['code']:r for r in rows(ROOT/'data/expansion/targets.csv')}
    assert len(targets)==10
    states=rows(F/'states.csv')
    candidates={r['id']:r for r in rows(F/'screening.csv') if r['status']=='eligible'}
    attempts=rows(F/'run_log.csv')
    runs={(r['id'],r['stage']):r for r in attempts}
    assert len(attempts)==len(runs)==2*len(candidates)
    assert set(runs)=={(i,s) for i in candidates for s in ('qrnas','openmm')}
    for (mid,stage),run in runs.items():
        assert run['status'] in {'ok','failed'} and run['input_sha256']==candidates[mid]['normalized_sha256']
        if run['status']=='failed':
            assert not run.get('output_sha256')
            print('Missing primary output',mid,stage,run.get('error',''),flush=True)
    data=[]
    for s in states:
        mid,stage,target=s['id'],s['stage'],s['target']
        assert stage in ['before','qrnas','openmm']
        r=candidates[mid]
        check_screen(r)
        assert target==r['target']
        assert r['reference_sha256']==targets[target]['reference_sha256']
        origin=ROOT/r['source']
        audit=json.loads(origin.with_suffix('.json').read_bytes())
        assert audit['output_sha256']==r['sha256'] and audit['reference_id']==targets[target]['code']
        assert audit['seed']==SEED and int(r['length'])==int(s['n_residues'])==int(targets[target]['length'])
        src=F/('data/models' if stage=='before' else 'results/'+stage)/(mid+'.pdb')
        ref=F/'data/references'/(target+'.pdb')
        assert sha(src)==s['sha256']
        assert sha(ref)==r['reference_sha256']==sha(ROOT/'data/expansion/references'/ref.name)
        assert sha(ROOT/r['source'])==r['sha256']
        valref=json.loads((F/'validation/references'/(target+'.json')).read_bytes())
        assert valref['sha256']==r['reference_sha256']
        assert int(valref['model']['n_heavy'])==int(s['n_heavy'])
        if stage=='before':assert s['sha256']==r['normalized_sha256']
        else:
            run=runs[(mid,stage)]
            assert run['status']=='ok' and s['sha256']==run['output_sha256']
            assert r['normalized_sha256']==run['input_sha256']
        val=F/'validation'/stage/(mid+'.json')
        info=json.loads(val.read_bytes())
        assert info['sha256']==s['sha256']
        for field in ['n_heavy','n_residues','n_clashes','n_atoms','clashscore']:
            assert abs(float(s[field])-info['model'][field])<1e-10
        ident=stage+'__'+mid+'.pdb'
        rname='ref__'+target+'.pdb'
        assert all(re.fullmatch(r'[A-Za-z0-9._-]+',n) for n in (ident,rname))
        data.append(dict(id=mid,stage=stage,target=target,method=r['method'],group=r['group'],seed=int(r['seed']),
            precision=r['precision'],n_heavy=int(s['n_heavy']),n_residues=int(s['n_residues']),sha256=s['sha256'],
            ref_sha256=r['reference_sha256'],source=str(src.relative_to(ROOT)),reference=str(ref.relative_to(ROOT)),
            pdb=ident,refpdb=rname,primary_rmsd_A=float(s['rmsd']),primary_lddt=float(s['lddt']),barnaba_inf=float(s['inf']),
            cctbx_clashscore=float(s['clashscore']),raw_clashes=int(s['n_clashes']),probe_atoms=int(s['n_atoms'])))
    df=pd.DataFrame(data)
    assert not df.pdb.duplicated().any()
    assert set(df.id[df.stage=='before'])==set(candidates)
    assert {(x.id,x.stage) for x in df.itertuples() if x.stage!='before'}=={k for k,r in runs.items() if r['status']=='ok'}
    assert len(df)==len(candidates)+sum(r['status']=='ok' for r in attempts)
    return df

def docker():
    return ['docker','run','--rm','--pull=never','--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges',
            '--cpus','1','--memory','768m','--pids-limit','128','-v',f'{W}/input:/in:ro']

def annotate():
    binary=native.T/'lib/rna_assessment/MC-Annotate'
    assert sha(binary)==native.MC_SHA
    files=(W/'expanded.txt').read_text().split()
    pending=[x for x in files if not (W/'tmp'/(x+'.mcout')).is_file()]
    if not pending:return
    print('New MC-Annotate inputs',len(pending),flush=True)
    job=docker()+['-i','-v',f'{binary}:/usr/local/bin/MC-Annotate:ro','-v',f'{W}/tmp:/out:rw','-v',f'{W}/logs:/logs:rw',
        native.IMAGE,'sh','-c','set -eu; while read -r f; do MC-Annotate "/in/$f" > "/out/$f.tmp" 2> "/logs/$f.log"; grep -q "^Base-pairs " "/out/$f.tmp"; mv "/out/$f.tmp" "/out/$f.mcout"; done']
    subprocess.run(job,input=''.join(x+'\n' for x in pending),text=True,check=True)
    print('Completed annotation',flush=True)

def ost(job):
    assert job in ['helper','controls']
    file='rnmore_ost_controls.py' if job=='controls' else 'rnmore_ost_worker.py'
    command=['/usr/local/bin/ost',OST_IMAGE,'/worker.py'] if job=='controls' else ['python3',OST_IMAGE,'/worker.py','helper']
    cmd=docker()+['--tmpfs','/tmp:rw,size=64m','--tmpfs','/app/tmp:rw,size=32m','--platform','linux/amd64',
          '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','PYTHONDONTWRITEBYTECODE=1',
          '-v',f'{W}/ost:/out:rw','-v',f'{ROOT}/tools/rnadvisor/rnadvisor:/host/rnadvisor:ro',
          '-v',f'{ROOT}/src/{file}:/worker.py:ro','-v',f'{W}/expanded.tsv:/jobs:ro','--entrypoint']+command+['0','1']
    subprocess.run(cmd,check=True)

def main(action):
    if not __debug__:raise SystemExit('Run without -O')
    if action=='prepare':
        native.prep(matrix(),'expanded')
    elif action=='native':
        annotate()
        ost('controls')
        ost('helper')
    elif action=='score':
        df=pd.DataFrame(rows(W/'expanded.csv'))
        for col in ['primary_rmsd_A','primary_lddt','barnaba_inf','cctbx_clashscore']:
            df[col]=df[col].map(float)
        for col in ['n_heavy','n_residues','seed','raw_clashes','probe_atoms']:
            df[col]=df[col].map(int)
        for r in df.itertuples():
            assert sha(ROOT/r.source)==r.sha256 and sha(ROOT/r.reference)==r.ref_sha256
        native.score(df,'expanded')
    elif action=='all':
        # The upstream score function changes the working directory in its process.
        # Run each stage separately for a clean environment and fail on any error.
        for script,args in [('rnexpand.py',['prepare']),('rnexpand.py',['native']),
                            ('rnexpand.py',['score']),('rnexpand_summary.py',[]),
                            ('rnexpand_verify.py',['--partial'] if '--partial' in sys.argv else [])]:
            subprocess.run([sys.executable,'-B',str(ROOT/'src'/script),*args],check=True,cwd=ROOT)
    else:raise SystemExit('Use prepare, native, score or all')
if __name__=='__main__':main(sys.argv[1])
