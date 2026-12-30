"""Reproduce the two seeded hydrogen preparations and measure the shortest atom contact."""
from expansion_rescue import mm,app,u,Path,np,random,sha,load,json,csv,cKDTree
out=Path('results/rescue')
def inputs():
    for src,base,pool in [('openmm_runs','data/models','challenge'),('openmm_extension_runs','data/models','challenge'),
        ('archivevac/run_log','data/models','archive'),('fresh/run_log','results/fresh/data/models','discovery'),
        ('expanded/run_log','results/expanded/data/models','expanded'),('seed2/run_log','results/seed2/data/models','seed2')]:
        path=Path('results',src+'.csv')
        if not path.exists():continue
        for r in load(path):
            if r.get('stage','openmm')!='openmm':continue
            f=Path(base,r['id']+'.pdb')
            assert r['input_sha256']==sha(f) and int(float(r['seed']))==120126
            yield r,f,pool
def prepare(src,seed,method='OL3'):
    random.seed(seed);np.random.seed(seed)
    p=app.PDBFile(str(src));m=app.Modeller(p.topology,p.positions)
    ff=app.ForceField('amber14/RNA.OL3.xml') if method=='OL3' else None
    m.addHydrogens(ff,platform=mm.Platform.getPlatformByName('CPU'))
    pts=np.asarray(m.positions.value_in_unit(u.angstrom))
    atoms=list(m.topology.atoms())
    assert len(pts)==len(atoms) and np.isfinite(pts).all()
    dist,ix=cKDTree(pts).query(pts,k=2)
    i=int(np.argmin(dist[:,1]));j=int(ix[i,1])
    i,j=sorted([i,j])
    def name(k):
        a=atoms[k]
        return f'{a.residue.name}{a.residue.index+1}/{a.name}'
    ii=np.array([a.index for a in atoms if a.element!=app.element.hydrogen])
    heavy=np.asarray(p.positions.value_in_unit(u.angstrom))
    assert np.abs(pts[ii]-heavy).max()<1e-10
    return dict(prep=method,seed=seed,closest_a=name(i),closest_b=name(j),distance_A=float(np.linalg.norm(pts[i]-pts[j])),
            involves_H=any(atoms[v].element==app.element.hydrogen for v in [i,j]),
            n_heavy=len(ii),min_heavy_A=float(cKDTree(heavy).query(heavy,k=2)[0][:,1].min()),
            n_below_01=len(cKDTree(pts).query_pairs(.1)),n_below_05=len(cKDTree(pts).query_pairs(.5)))
def main():
    cache=Path('work/rescue/hydrogen');cache.mkdir(parents=True,exist_ok=True)
    records=[]
    for i,(r,f,pool) in enumerate(inputs()):
        mid=r['id']
        status='failed' if r['status']=='failed' else 'stationary' if float(r['rms_shift_A'])<.001 else 'moved'
        for seed in [120126,4817]:
            tag=cache/(mid+'_'+str(seed)+'.json')
            if tag.is_file():
                row=json.loads(tag.read_text())
                assert row['input_sha256']==sha(f) and row['script_sha256']==sha(Path(__file__))
            else:
                row=dict(id=mid,pool=pool,input_file=str(f),input_sha256=sha(f),openmm=mm.version.version,script_sha256=sha(Path(__file__)),
                         original_vacuum=status,**prepare(f,seed))
                tag.write_text(json.dumps(row,indent=2)+'\n')
            records.append(row)
        if i%20==0:print(i,pool,mid,flush=True)
    assert len(records)==len({(r['id'],r['seed']) for r in records})
    with open(out/'hydrogen_audit.csv','w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=records[0]);w.writeheader();w.writerows(records)
    for k in ('moved','stationary','failed'):
        sub=[r for r in records if r['original_vacuum']==k and r['seed']==120126]
        print(k,len(sub),sum(r['distance_A']<.1 for r in sub))
if __name__=='__main__':main()
