"""Re-use the study's original one-thread vacuum driver on the exact archived inputs."""
from pathlib import Path
import csv,hashlib,os,json,sys
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/archivevac'
W=ROOT/'work/archivevac'
ORIGINAL=ROOT/'results/tables/paired_qrnas_modern.csv'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def write(path,records):
    t=path.with_suffix('.tmp')
    with t.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        writer.writeheader();writer.writerows(records)
    t.replace(path)
def cohort():
    x=rows(ORIGINAL)
    ids=[r['id'] for r in x]
    assert len(set(ids))==len(x)==57 and set(ids)==set((ROOT/'data/modern.txt').read_text().split())
    assert all(r['pool']=='RNA3D-Decoy' and r['protocol']=='qrnas_modern' for r in x)
    return x
def run(smoke=False):
    for d in (W,OUT):
        (d/'openmm').mkdir(exist_ok=True,parents=True)
    for k in ('OPENMM_CPU_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        os.environ[k]='1'
    os.chdir(ROOT)
    import amber_minimize as am
    from coords import coords
    from numpy import linalg as la
    origin=rows(ROOT/'results/openmm_runs.csv')
    protocol={(r['script_sha256'],r['seed'],r['openmm']) for r in origin}
    assert protocol=={(sha(ROOT/'src/amber_minimize.py'),'120126',am.mm.version.version)}
    saved=[]
    panel=cohort()
    for i,r in enumerate(panel[:1] if smoke else panel):
        mid=r['id'];p=ROOT/'data/models'/(mid+'.pdb');ref=ROOT/'data/references'/(r['target']+'.pdb')
        assert sha(p)==r['b_sha256']
        seq,keys,x=coords(p)
        assert seq==r['sequence'] and len(keys)==int(float(r['n_atoms']))
        assert (seq,keys)==coords(ref)[:2]
        q=am.one((mid,'archivevac/openmm',120126))
        assert (q['script_sha256'],str(q['seed']),q['openmm']) in protocol
        saved.append(q)
        print(i+1,mid,q['status'],q['seconds'],q.get('error',''),flush=True)
        if q['status']!='ok':continue
        output=OUT/'openmm'/(mid+'.pdb')
        assert sha(output)==q['output_sha256'] and q['input_sha256']==sha(p)
        s,k,y=coords(output)
        assert (seq,keys)==(s,k) and q['n_heavy']==len(keys)
        assert q['energy_end_kJmol']<=q['energy_start_kJmol']+1e-4
        shifts=la.norm(y-x,axis=1)
        assert abs(q['rms_shift_A']-(shifts@shifts/len(shifts))**.5)<.00087
        assert abs(q['max_shift_A']-shifts.max())<.00087
    write((W/'smoke.csv') if smoke else (OUT/'run_log.csv'),saved)
    if any(x['status']!='ok' for x in saved):raise RuntimeError('See run log for failures')
    print('Total refinement seconds',sum(q['seconds'] for q in saved))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    run('--smoke' in sys.argv)
