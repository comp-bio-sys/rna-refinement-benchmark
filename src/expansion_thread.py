"""Repeat the expanded panel under an explicit pre-import one-thread limit.
The original production arm is retained. These reruns are sensitivity analyses.
"""
import os
os.environ.update(OPENMM_CPU_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
import csv,json,sys,contextlib,shutil,hashlib,time
from pathlib import Path
import amber_minimize as am,solvent_minimize as obc
from expansion_rescue import load,sha,mm,app,u,np,cKDTree
from concurrent.futures import ProcessPoolExecutor,as_completed
out=Path('results/rescue/threads')
cache=Path('work/rescue/threads')
def schedule():
    for k in ['expanded','seed2']:
        b=Path('results',k)
        for prefix,kind in [('', 'openmm'),('controls_', 'obc2')]:
            for t in load(b/(prefix+'run_log.csv')):
                if t['stage']==kind:yield k,b/'data/models'/(t['id']+'.pdb'),t
@contextlib.contextmanager
def observe(row):
    saved=app.Modeller.addHydrogens
    def instrumented(self,*args,**kwargs):
        answer=saved(self,*args,**kwargs)
        coords=np.asarray(self.positions.value_in_unit(u.angstrom))
        ids=np.asarray([a.index for a in self.topology.atoms() if a.element!=app.element.hydrogen])
        assert np.isfinite(coords).all()
        row['min_atom_A']=float(cKDTree(coords).query(coords,k=2)[0][:,1].min())
        row['max_heavy_change_A']=float(np.max(np.abs(coords[ids]-am.coords(Path('data/models',row['id']+'.pdb'))[2])))
        assert row['max_heavy_change_A']<1e-10
        row['prepared_sha256']=hashlib.sha256(coords.astype('<f8').tobytes()).hexdigest()
        return answer
    app.Modeller.addHydrogens=instrumented
    try:yield
    finally:app.Modeller.addHydrogens=saved
def run(args):
    pool,f,t=args
    mid=t['id'];stage=t['stage'];trial=mid+'__'+stage+'__explicit_1'
    rec=out/'records'/(trial+'.json');dest=out/'models'/(trial+'.pdb')
    module=am if stage=='openmm' else obc
    assert sha(f)==t['input_sha256'] and sha(Path(module.__file__))==t['script_sha256']
    if rec.is_file():
        r=json.loads(rec.read_text())
        assert r['monitor_sha256']==sha(Path(__file__)) and r['input_sha256']==sha(f)
        if r['status']=='ok':assert r['output_sha256']==sha(dest)
        return r
    default=mm.Platform.getPlatformByName('CPU').getPropertyDefaultValue('Threads')
    assert int(default)==1
    state=dict(pool=pool,stage=stage,trial=trial,id=mid,monitor_sha256=sha(Path(__file__)),threads=int(default))
    folder=cache/stage
    shutil.copyfile(f,folder/'data/models'/(mid+'.pdb'))
    with contextlib.chdir(folder),observe(state):
        assert not Path('work/recheck',mid+'.json').exists()
        r=module.one((mid,'recheck',120126))
    assert r['input_sha256']==t['input_sha256'] and r['openmm']==t['openmm']
    if r['status']=='ok':shutil.copyfile(folder/'results/recheck'/(mid+'.pdb'),dest)
    else:assert 'OpenMMException' in r['error'] or 'ValueError' in r['error'],r
    state.update(r);rec.write_text(json.dumps(state,indent=2,allow_nan=False)+'\n')
    return state
def main():
    for folder in ['models','records']:(out/folder).mkdir(exist_ok=True,parents=True)
    for k in ['openmm','obc2']:
        for d in ['data/models','work/recheck','results/recheck']:(cache/k/d).mkdir(exist_ok=True,parents=True)
    args=sorted(schedule(),key=lambda z:-float(z[-1]['seconds']))
    assert len({(t['id'],t['stage']) for k,f,t in args})==len(args)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
        jobs={pool.submit(run,a):a for a in args}
        for n,j in enumerate(as_completed(jobs),1):
            row=j.result()
            print(n,len(args),row['trial'],row['status'],round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main()
