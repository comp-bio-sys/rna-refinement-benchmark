"""Independent full-padded Chai prediction at the long end of the locked length range, seed 2."""
import sys,json,time,subprocess,shutil,uuid
from study5 import ROOT,sha,read,layout
O=ROOT/'results/replay5/long'
ref,data,out,seed,targets=layout('s2')
code=max(targets,key=lambda r:int(r['length']))['code']
assert code=='12CI'
inp=data/'chai/inputs/12CI.fasta'
reference=data/'chai/predictions/12CI.cif'
api=ROOT/'src/chai_native_infer.py'
def run():
    import chai5
    O.mkdir(exist_ok=True,parents=True)
    assert not (O/'run.json').exists()
    env=chai5.environment(4)
    chai5.confirm(env)
    task=chai5.work/('replayLong_'+uuid.uuid4().hex)
    start=time.monotonic()
    with task.with_suffix('.log').open('x') as stream:
        subprocess.run([chai5.py,'-B','-u',api,inp,task,'cpu',str(seed)],check=True,cwd=chai5.work,env=env,stdout=stream,stderr=subprocess.STDOUT)
    raw=task/'pred.model_idx_0.cif'
    shutil.copyfile(raw,O/'12CI.cif');shutil.copyfile(task/'inference.json',O/'full_width.json')
    a=dict(reference_id=code,seed=seed,model='chai',input_sha256=sha(inp),repeat_sha256=sha(raw),entry_point_sha256=sha(api),seconds=time.monotonic()-start)
    (O/'run.json').write_text(json.dumps(a,indent=2)+'\n');print(a)
def verify(save):
    import gemmi,numpy as np
    from measure import rmsd
    j=json.loads((O/'full_width.json').read_text());q=json.loads(reference.with_suffix('.json').read_text())
    a=json.loads((O/'run.json').read_text())
    assert a['seed']==2 and a['entry_point_sha256']==sha(api)
    assert j['options']==q['options'] and j['cif_sha256']==sha(O/'12CI.cif')==a['repeat_sha256']
    assert j['input_sha256']==sha(inp)==q['input_sha256']==a['input_sha256'] and q['output_sha256']==sha(reference)
    assert j['cpu_threads']==q['cpu_threads']==4 and j['source_sha256']==q['source_sha256']
    def points(p):
        s=gemmi.read_structure(str(p));assert len(s)==len(s[0])==1
        return {(i,res.name,atom.name):list(atom.pos) for i,res in enumerate(s[0][0]) for atom in res}
    x,y=points(reference),points(O/'12CI.cif')
    assert set(x)==set(y) and len(x)>1700
    u,v=[np.asarray([z[k] for k in sorted(x)]) for z in [x,y]]
    e=np.linalg.norm(u-v,axis=1)
    d=dict(model='chai',code=code,seed=2,byte_identity=sha(reference)==a['repeat_sha256'],original_sha256=sha(reference),
        atoms=len(x),different_atoms=int((e>0).sum()),raw_max_A=float(e.max()),raw_rms_A=float(np.mean(e**2)**.5),fit_rms_A=float(rmsd(u,v)))
    r=O/'comparison.json'
    if save:r.write_text(json.dumps(d,indent=2)+'\n')
    else:
        prev=json.loads(r.read_text())
        for k in d:
            if k.endswith('_A'):assert abs(prev[k]-d[k])<1e-10
            else:assert prev[k]==d[k]
    print(d)
if __name__=='__main__':
    if sys.argv[1]=='run':run()
    else:verify(sys.argv[1]=='tables')
