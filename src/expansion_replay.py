"""Replay the unchanged vacuum implementation in a separate directory and trace H preparation."""
import os,sys,contextlib,shutil
from expansion_hydrogens import inputs,Path,json,sha,csv
import amber_minimize as am
from expansion_rescue import np,app,u,cKDTree
out=Path('results/rescue/replay')
cache=Path('work/rescue/replay')
original=app.Modeller.addHydrogens
@contextlib.contextmanager
def observe(row):
    def instrumented(self,*args,**kwargs):
        answer=original(self,*args,**kwargs)
        coords=np.asarray(self.positions.value_in_unit(u.angstrom))
        ids=np.asarray([a.index for a in self.topology.atoms() if a.element!=app.element.hydrogen])
        assert np.isfinite(coords).all()
        d,ix=cKDTree(coords).query(coords,k=2)
        i=int(np.argmin(d[:,1]));j=int(ix[i,1])
        atoms=list(self.topology.atoms())
        def name(k):
            a=atoms[k]
            return f'{a.residue.name}{a.residue.index+1}/{a.name}'
        row.update(closest_a=name(min(i,j)),closest_b=name(max(i,j)),distance_A=float(d[i,1]),
            max_heavy_change_A=float(np.max(np.abs(coords[ids]-am.coords(Path('data/models',row['id']+'.pdb'))[2]))))
        assert row['max_heavy_change_A']<1e-10
        return answer
    app.Modeller.addHydrogens=instrumented
    try:yield
    finally:app.Modeller.addHydrogens=original

def run(first,path,pool):
    mid=first['id'];f=out/'records'/(mid+'.json');dest=out/'models'/(mid+'.pdb')
    if f.is_file():
        row=json.loads(f.read_text())
        assert row['input_sha256']==sha(path)==first['input_sha256'] and row['monitor_sha256']==sha(Path(__file__))
        assert row['script_sha256']==sha(Path(am.__file__))==first['script_sha256']
        if row['status']=='ok':assert sha(dest)==row['output_sha256']
        return row
    state=dict(id=mid,pool=pool,monitor_sha256=sha(Path(__file__)))
    shutil.copyfile(path,cache/'data/models'/(mid+'.pdb'))
    with contextlib.chdir(cache),observe(state):
        assert not Path('work/replay',mid+'.json').exists(),mid
        rec=am.one((mid,'replay',120126))
    assert rec['input_sha256']==first['input_sha256'] and rec['script_sha256']==first['script_sha256']
    assert rec['openmm']==first['openmm']
    if rec['status']=='ok':shutil.copyfile(cache/'results/replay'/(mid+'.pdb'),dest)
    else:assert 'OpenMMException' in rec['error'] or 'ValueError' in rec['error'],rec
    state.update(rec);f.write_text(json.dumps(state,indent=2,allow_nan=False)+'\n')
    return state

def main():
    for path in [out/'records',out/'models',cache/'work/replay',cache/'data/models',cache/'results/replay']:path.mkdir(parents=True,exist_ok=True)
    records=[]
    for i,(r,f,pool) in enumerate(inputs()):
        if '--one' in sys.argv and r['id']!='XB_22MZ_s1_bf16':continue
        row=run(r,f,pool)
        if i%20==0 or row.get('output_sha256','')!=r.get('output_sha256','') or '--one' in sys.argv:print(i,row['id'],row['status'],row.get('energy_start_kJmol'),r.get('energy_start_kJmol'),row.get('distance_A'),flush=True)
        records.append(row)
    print('Recorded',len(records),'replays')
if __name__=='__main__':main()
