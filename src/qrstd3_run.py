"""Extend v2's 50- and 500-step standard-search QRNAS control to the untouched remainder of the panel.

Only data/qrstd3, results/qrstd3 and work/qrstd3 are written. No other refinement stages are run.
"""
from pathlib import Path
import argparse, csv, io, json, os, time
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor,as_completed
import qrnas_batch as q
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/qrstd3'
WORK=ROOT/'work/qrstd3'
DATA=ROOT/'data/qrstd3'
LEGACY={50:'qrnas_default',500:'qrnas_std500'}
STEPS=int(os.environ.get('QRSTD_STEPS','50'))
PRIOR=LEGACY[STEPS]
def read(path):
    with open(path,newline='') as f:return list(csv.DictReader(f))
def identity(panel):
    return (ROOT/'data'/f'{panel}.txt').read_text().split()
def panel():
    a,b=identity('panel'),identity('sensitivity')
    assert len(set(a))==len(a)==150 and len(set(b))==len(b)==30 and set(b)<set(a)
    c=[i for i in a if i not in set(b)]
    assert len(c)==120
    return a,b,c
def run(steps,workers=2):
    a,b,c=panel()
    legacy=LEGACY[steps]
    work=WORK/str(steps);out=OUT/str(steps);pdb=out/'models'
    for d in (DATA,work,pdb):d.mkdir(parents=True,exist_ok=True)
    for k,x in [('first30',b),('check120',c),('all150',a)]:q.atomic(DATA/(k+'.txt'),'\n'.join(x)+'\n')
    frozen=read(ROOT/'results'/f'{legacy}_runs.csv')
    assert set(r['model_id'] for r in frozen)==set(b)
    cfg=DATA/f'standard{steps}.cfg'
    q.atomic(cfg,q.configuration(steps,1,.0001,1e-8))
    prov=dict(binary_sha256=q.digest(q.BIN),config_sha256=q.digest(cfg),runner_sha256=q.digest(Path(q.__file__)))
    for r in frozen:
        assert r['status']=='ok' and int(r['steps'])==steps and all(prov[k]==r[k] for k in prov),r['model_id']
        assert q.digest(ROOT/'data/models'/(r['model_id']+'.pdb'))==r['input_sha256']
        assert q.digest(ROOT/'results'/legacy/(r['model_id']+'.pdb'))==r['output_sha256']
    opt=SimpleNamespace(inputs=ROOT/'data/models',steps=steps,force=False,timeout=2200)
    # Dispatch large inputs first to avoid a tail of long single-worker jobs; selection order is unchanged.
    sizes={r['id']:int(float(r['n_atoms'])) for r in read(ROOT/'data/cohort.csv')}
    queue=sorted(c,key=lambda i:(-sizes[i],i))
    rows={}; start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs=[pool.submit(q.run_one,i,opt,work,pdb,cfg,prov) for i in queue]
        for j in as_completed(jobs):
            row=j.result();rows[row['model_id']]=row
            print(f"{steps} {len(rows)}/120 {row['model_id']} {row['status']} {row.get('seconds','')} s, elapsed={time.monotonic()-start:.1f} {row.get('error','')}",flush=True)
    combined={r['model_id']:r for r in frozen};combined.update(rows)
    buf=io.StringIO();w=csv.DictWriter(buf,fieldnames=['subset','source_pdb']+list(q.FIELDS),lineterminator='\n');w.writeheader()
    for i in a:
        path=ROOT/'results'/legacy/(i+'.pdb') if i in b else pdb/(i+'.pdb')
        w.writerow(dict(subset='first30' if i in b else 'check120',source_pdb=str(path.relative_to(ROOT)),**combined[i]))
    q.atomic(out/'runs.csv',buf.getvalue())
    failed=[k for k,r in rows.items() if r['status']!='ok']
    if failed:raise RuntimeError('See runs.csv for failures: '+', '.join(failed))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('steps',type=int,choices=(50,500))
    parser.add_argument('--workers',type=int,choices=(1,2,3,4),default=2)
    args=parser.parse_args()
    run(args.steps,args.workers)
