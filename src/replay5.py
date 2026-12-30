"""Independent same-seed forward passes on the shortest locked input. No output substitutions."""
import subprocess,time,sys,json,shutil,os,uuid
from study5 import ROOT,sha,read,layout
O=ROOT/'results/replay5'
C=read(ROOT/'data/extension5/targets.csv')[0]['code']
assert C=='8HZE'
src=ROOT/'data/run5s1'
def files(model):
    if model=='boltz':
        return 'boltz/inputs/8HZE.yaml','boltz/predictions/XB_8HZE_s1_fp32.pdb','replicate_boltz_infer.py'
    assert model=='chai'
    return 'chai/inputs/8HZE.fasta','chai/predictions/8HZE.cif','chai_native_infer.py'
def run(model):
    layout('s1')
    ip,pr,runner=files(model)
    inp,orig,api=src/ip,src/pr,ROOT/'src'/runner
    d=O/model;d.mkdir(exist_ok=True,parents=True)
    assert not (d/'run.json').exists()
    tag='replay5_'+uuid.uuid4().hex
    if model=='boltz':
        w=ROOT/'work/revision/boltz';task=w/tag
        exe=ROOT/'tools/local_boltz/venv/bin/python'
        args=[inp]
        env={**os.environ,'OMP_NUM_THREADS':'2','MKL_NUM_THREADS':'2','OPENBLAS_NUM_THREADS':'2',
            'VECLIB_MAXIMUM_THREADS':'2','NUMBA_NUM_THREADS':'2','OMP_THREAD_LIMIT':'2',
            'MPLCONFIGDIR':str(w/'mpl'),'XDG_CACHE_HOME':str(w/'cache'),'WANDB_MODE':'disabled',
            'HF_HUB_OFFLINE':'1','TOKENIZERS_PARALLELISM':'false','PYTHONDONTWRITEBYTECODE':'1',
            'STUDY_JOB':tag,'STUDY_SEED':'1','STUDY_PRECISION':'32-true'}
    else:
        import chai5
        w=chai5.work;w.mkdir(parents=True,exist_ok=True)
        task=w/tag
        exe=chai5.py;env=chai5.environment(4)
        chai5.confirm(env)
        args=[inp,task,'cpu','1']
    start=time.monotonic()
    with (w/(tag+'.log')).open('x') as stream:
        subprocess.run([exe,'-B','-u',api,*args],stdout=stream,stderr=subprocess.STDOUT,check=True,cwd=w,env=env)
    if model=='boltz':
        hits=list(task.glob('**/*_model_0.pdb'));assert len(hits)==1
        raw=hits[0]
    else:
        raw=task/'pred.model_idx_0.cif'
        shutil.copyfile(task/'inference.json',d/'full_width.json')
    shutil.copyfile(raw,d/orig.name)
    a=dict(reference_id=C,seed=1,model=model,input_sha256=sha(inp),original_sha256=sha(orig),
       repeat_sha256=sha(raw),entry_point_sha256=sha(api),seconds=time.monotonic()-start)
    (d/'run.json').write_text(json.dumps(a,indent=2)+'\n')
    print(a)
def verify(model):
    import gemmi,numpy as np
    from measure import rmsd
    ip,pr,runner=files(model)
    orig=src/pr;d=O/model
    a=json.loads((d/'run.json').read_text())
    assert a['seed']==1 and a['reference_id']==C and sha(src/ip)==a['input_sha256'] and sha(ROOT/'src'/runner)==a['entry_point_sha256']
    assert sha(orig)==a['original_sha256'] and sha(d/orig.name)==a['repeat_sha256']
    if model=='chai':
        j=json.loads((d/'full_width.json').read_text());q=json.loads(orig.with_suffix('.json').read_text())
        assert j['options']==q['options'] and j['cif_sha256']==a['repeat_sha256'] and j['input_sha256']==a['input_sha256']
        assert j['cpu_threads']==q['cpu_threads']==4 and j['source_sha256']==q['source_sha256']
    def points(p):
        s=gemmi.read_structure(str(p));assert len(s)==len(s[0])==1
        return {(i,res.name,atom.name):list(atom.pos) for i,res in enumerate(s[0][0]) for atom in res}
    x,y=points(orig),points(d/orig.name)
    assert set(x)==set(y) and len(x)>700
    u,v=[np.asarray([z[k] for k in sorted(x)]) for z in [x,y]]
    e=np.linalg.norm(u-v,axis=1)
    return dict(model=model,code=C,seed=1,byte_identity=a['original_sha256']==a['repeat_sha256'],
       atoms=len(x),different_atoms=int((e>0).sum()),raw_max_A=float(e.max()),raw_rms_A=float(np.mean(e**2)**.5),fit_rms_A=float(rmsd(u,v)))
if __name__=='__main__':
    if sys.argv[1]=='run':run(sys.argv[2])
    else:
        import csv,io
        rows=[verify(k) for k in ['boltz','chai']]
        s=io.StringIO();w=csv.DictWriter(s,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
        if sys.argv[1]=='tables':(O/'comparison.csv').write_text(s.getvalue())
        else:assert (O/'comparison.csv').read_text()==s.getvalue()
        print(s.getvalue())
