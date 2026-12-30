"""Run the v3 scoring functions on the separately locked v5 cohorts, one seed per invocation."""
import os,sys,subprocess
from pathlib import Path
for k in ('OPENMM_CPU_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import study5 as st
import pandas as pd
import expansion_score as base
import expansion_exact as check
import expansion_rounding as rounding
ROOT=st.ROOT
b=st.branch()
raw,generation,out,seed,entries=st.layout(b)
def validate(stage,ids):
    subprocess.run([ROOT/'tools/validation/venv/bin/python','-B',ROOT/'src/validate5.py',stage,*ids],check=True)
def targets():
    d=pd.DataFrame(entries).rename(columns={'method':'experiment','code':'reference_id'})
    d['target']='X_'+d.reference_id
    d['conformers']=d.conformers.astype(int)
    d['ensemble_path']=d.reference_id.map(lambda c:str(raw/'ensembles'/(c+'.pdb.gz')))
    return d
def run(tables=False,partial=False):
    base.raw=raw;base.generation=generation;base.OUT=out;base.SEED=seed
    base.WORK=ROOT/'work/review5'/b
    base.records=lambda:st.records(b)
    base.run_validation=validate
    base.targets=targets
    check.root=rounding.base=out
    meta=base.prepare()
    rows=st.read(out/'screening.csv')
    assert len(rows)==len(entries)*(1 if b=='precision' else 2)
    if not partial:assert all(r['status'] in ('eligible','excluded') for r in rows),[r['id'] for r in rows if r['status']=='not generated']
    if not len(meta):raise SystemExit('No eligible results yet.')
    if not tables:validate('references',sorted(set(meta.target)))
    for secondary in [False,True]:
        if not tables:base.optimize(meta,secondary)
        base.score(meta,secondary)
    if not partial:
        logs=[r for p in ('','controls_') for r in st.read(out/(p+'run_log.csv'))]
        assert len(logs)==len(meta)*(3 if b=='precision' else 4)
        assert len(list(check.entries()))==len(meta)+sum(r['status']=='ok' for r in logs)
        # Reuse the integer-coordinate audit without the previous fixed cohort-size check.
        argv=sys.argv;sys.argv=argv+['--partial']
        try:check.main()
        finally:sys.argv=argv
        rounding.run()
if __name__=='__main__':run('--tables' in sys.argv,'--partial' in sys.argv)

