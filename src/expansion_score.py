"""Independent-target scoring using the original evaluation masks and two extra protocol controls."""
import os,json,argparse,subprocess,hashlib,sys,shutil,gzip
from pathlib import Path
from types import SimpleNamespace
import pandas as pd,numpy as np,gemmi
import cohort,coords,measure,ensemble,qrnas_batch as q,amber_minimize as am
from validation_pairs import compare,flags
from validation_local_geometry import xyz,geometry
from modern_select import interpret,pdb
from expansion_boltz import job
from fresh_study import anglecomp
import solvent_minimize as obc
ROOT=Path(__file__).resolve().parents[1]
SEED=int(os.environ.get("RNA_STUDY_SEED","1"))
assert SEED in (1,2)
OUT=ROOT/('results/expanded' if SEED==1 else 'results/seed2')
WORK=ROOT/('work/expand' if SEED==1 else 'work/seed2')
sha=lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw=ROOT/'data/expansion'
generation=raw if SEED==1 else ROOT/'data/seed2'
def targets():
    d=pd.read_csv(raw/'targets.csv',dtype={'code':str}).rename(columns={'method':'experiment','code':'reference_id'})
    d['target']='X_'+d.reference_id
    d['ensemble_path']=d.reference_id.map(lambda c:str(raw/'ensembles'/(c+'.pdb.gz')))
    return d
def records():
    for c in targets().reference_id:
        for v in (['32-true','bf16-mixed'] if SEED==1 else ['32-true']):
            yield generation/'boltz/predictions'/(job(c,SEED,v)+'.pdb'),c,'Boltz-2',SEED,v,'new'
        yield generation/'chai/predictions'/(c+'.cif'),c,'Chai-1',SEED,'portable CPU','new'
def prepare():
    (OUT/'data/models').mkdir(parents=True,exist_ok=True)
    (OUT/'data/references').mkdir(parents=True,exist_ok=True)
    (WORK/'import').mkdir(parents=True,exist_ok=True)
    meta=targets(); rows=[];maps=[]
    for src,c,method,seed,prec,origin in records():
        mid=job(c,seed,prec) if method=='Boltz-2' else 'XC_'+c+'_s'+str(seed)
        ref=meta[meta.reference_id==c].iloc[0]
        group='portable' if method=='Chai-1' else 'full' if prec=='32-true' else 'mixed'
        record=dict(id=mid,reference_id=c,target='X_'+c,method=method,method_family='deep learning',origin=origin,
                    group=group,seed=seed,precision=prec,length=int(ref.length),experiment=ref.experiment,resolution=ref.resolution,
                    release=ref.release,conformers=ref.conformers,source=str(src.relative_to(ROOT)),status='not generated',reason='')
        rows.append(record)
        if not (src.is_file() and src.with_suffix('.json').is_file()):continue
        info=json.loads(src.with_suffix('.json').read_text())
        assert info['output_sha256']==sha(src) and seed==info['seed'] and c==info['reference_id']
        record.update(inference_s=info['wall_seconds'],sha256=info['output_sha256'])
        if method=='Boltz-2':
            assert info['precision']==prec and info['recycling_steps']==3 and info['sampling_steps']==200 and info['diffusion_samples']==1
            assert info['input_sha256']==sha(generation/'boltz/inputs'/(c+'.yaml')) and not info['msa_server'] and not info['steering']
        else:
            assert info['options']['num_diffn_samples']==1 and info['options']['num_diffn_timesteps']==200
            assert not info['options']['use_msa_server'] and not info['options']['use_templates_server']
        try:
            st=gemmi.read_structure(str(src))
            if len(st)!=1:raise ValueError('multiple models')
            g=interpret(st[0])
            assert ''.join(x[0] for x in g)==ref.sequence
            path=WORK/'import'/(mid+'.pdb')
            path.write_text(pdb(g))
            _,s,sites=coords.read(path)
            record['max_link_A']=max(np.linalg.norm(np.subtract(a["O3'"],b["P"])) for a,b in zip(sites,sites[1:]))
            record['broken_links']=sum(np.linalg.norm(np.subtract(a["O3'"],b["P"]))>4 for a,b in zip(sites,sites[1:]))
            row=SimpleNamespace(model_id=mid,model_path=path,reference_path=raw/'ref'/(c+'.pdb'),reference_chain='*')
            seq,b,r,mapping,*_=cohort.prepare(row)
            assert seq==ref.sequence and len(mapping)==len(g)
        except ValueError as err:
            record['status']='excluded';record['reason']=str(err);continue
        inputs=OUT/'data/models'/(mid+'.pdb');reference=OUT/'data/references'/('X_'+c+'.pdb')
        coords.write(inputs,seq,b);coords.write(reference,seq,r)
        assert reference.read_bytes()==(raw/'references'/reference.name).read_bytes()
        for row,x in zip(mapping,g):row['original_chain']=x[1];row['original_number']=x[2]
        maps.extend(mapping);record.update(status='eligible',normalized_sha256=sha(inputs),reference_sha256=sha(reference))
    frame=pd.DataFrame(rows)
    assert frame.id.is_unique
    frame.to_csv(OUT/'screening.csv',index=False)
    pd.DataFrame(maps).to_csv(OUT/'residue_map.csv',index=False)
    return frame[frame.status=='eligible'].copy()
def run_validation(stage,ids):
    arg=[ROOT/'tools/validation/venv/bin/python','-B',ROOT/'src/expansion_validate.py',stage,*ids]
    subprocess.run(arg,check=True)
def settings(row,secondary):
    if not secondary:return ('qrnas','openmm')
    if row.group=='mixed':return ('qrnas_std',)
    return ('qrnas_std','obc2')
def openmm_attempt(mid,stage,secondary):
    # A numerical failure is an outcome of the prespecified protocol. Further
    # investigations live in results/rescue and never overwrite a first attempt.
    module=obc if secondary else am
    path=OUT/'work'/stage/(mid+'.json')
    if path.is_file():
        rec=json.loads(path.read_text())
        if rec['status']=='failed':
            assert rec['id']==mid and rec['seed']==120126 and rec['script_sha256']==sha(module.__file__)
            assert rec['input_sha256']==sha(OUT/'data/models'/(mid+'.pdb')) and rec.get('error')
            return rec
    return module.one((mid,stage,120126))
def optimize(meta,secondary=False):
    stages=['qrnas_std','obc2'] if secondary else ['qrnas','openmm']
    stages0=stages if secondary else ['before']+stages
    for st in stages0:
        for sub in ('results/'+st,'work/'+st,'validation/'+st,'work/metrics'):
            (OUT/sub).mkdir(parents=True,exist_ok=True)
    os.chdir(OUT)
    run=OUT/'work'/stages[0];cfg=run/'protocol.cfg'
    q.atomic(cfg,q.configuration(50,1,1e-4,1e-8) if secondary else q.configuration(50,0,.02,1e-5))
    assert sha(cfg)==sha(ROOT/'work/qrnas'/('qrnas_default' if secondary else 'qrnas')/'protocol.cfg')
    args=SimpleNamespace(inputs=OUT/'data/models',steps=50,force=False,timeout=300)
    provenance=dict(binary_sha256=sha(q.BIN),config_sha256=sha(cfg),runner_sha256=sha(q.__file__))
    logs=[]
    for i in meta.itertuples():
        m=i.id
        r=q.run_one(m,args,run,OUT/'results'/stages[0],cfg,provenance)
        logs.append(dict(id=m,stage=stages[0],**r))
        if stages[1] in settings(i,secondary):
            a=openmm_attempt(m,stages[1],secondary);logs.append(dict(stage=stages[1],**a))
        print(m,','.join(t['stage']+'='+t['status'] for t in logs[-2:] if t['id']==m),flush=True)
    logs=pd.DataFrame(logs);logs.to_csv(OUT/('controls_run_log.csv' if secondary else 'run_log.csv'),index=False)
    for k in stages0:
        ids=meta.id.tolist() if k=='before' else logs.query('stage==@k and status=="ok"').id.tolist()
        if ids:run_validation(k,ids)
    os.chdir(ROOT)
def score(meta,secondary=False):
    prefix='controls_' if secondary else ''
    os.chdir(OUT)
    (OUT/'work/metrics').mkdir(parents=True,exist_ok=True)
    logs=pd.read_csv(prefix+'run_log.csv')
    states=[];paired=[];matched=[];ens=[];res=[];refs=targets()
    for r in meta.itertuples():
        mid=r.id;target=r.target;ref=raw/'references'/(target+'.pdb')
        verify=json.loads((OUT/'validation/references'/(target+'.json')).read_text())
        assert verify['sha256']==sha(ref)==r.reference_sha256
        frame=refs[refs.target.eq(target)].iloc[:1].copy();frame['id']=mid
        frame['ensemble_path']=frame.ensemble_path.map(lambda p:str(ROOT/p))
        v={};a={};src={}
        for stage in ('before',)+settings(r,secondary):
            if stage!='before':
                t=logs[(logs.id==mid)&(logs.stage==stage)].iloc[0]
                if t.status!='ok':continue
            src[stage]=(OUT/('data/models' if stage=='before' else 'results/'+stage)/(mid+'.pdb'))
            j=json.loads((OUT/'validation'/stage/(mid+'.json')).read_text())
            x=measure.one((mid,target,stage))
            assert j['sha256']==x['sha256']==sha(src[stage]) and x['n_heavy']==j['model']['n_heavy']
            v[stage]=j;a[stage]=dict(**x);a[stage].update(j['model'])
            states.append(a[stage])
            res.append(pd.read_csv(OUT/'work/metrics'/stage/(mid+'.csv')))
            if stage=='before':continue
            assert t.input_sha256==a['before']['sha256']==r.normalized_sha256 and t.output_sha256==x['sha256']
            d={k:getattr(r,k) for k in ('id','reference_id','target','method','group','precision','seed','length','resolution','inference_s','conformers')}
            d.update(protocol=stage,refine_s=t.seconds,rms_shift_A=t.rms_shift_A)
            match=compare(v['before'],v[stage]);match['protocol']=stage;matched.append(match)
            for k in 'lddt lddt_far lddt_noOP rmsd inf clashscore clashscore_05 n_clashes bond angle suite pucker'.split():
                if k in ('bond','angle','suite','pucker'):
                    p,post=match[k+'_pct_before'],match[k+'_pct_after']
                else:p,post=a['before'][k],a[stage][k]
                d['b_'+k]=p;d['a_'+k]=post;d['d_'+k]=post-p
            d.update(anglecomp(v['before'],j,verify,[src['before'],src[stage],ref]))
            e=ensemble.run((target,frame),(OUT/'data/models',OUT/'results'/stage))
            assert abs(e[0]['delta']-d['d_lddt'])<1e-10
            for record in e:
                record['protocol']=stage;record['after']=record.pop('qrnas');ens.append(record)
            changes=np.array([item['delta'] for item in e]);d.update(ens_min=changes.min(),ens_max=changes.max(),ens_mean=changes.mean())
            paired.append(d)
    pd.DataFrame(states).to_csv(prefix+'states.csv',index=False)
    pd.DataFrame(ens).to_csv(prefix+'conformers.csv',index=False)
    pd.DataFrame(matched).to_csv(prefix+'matched.csv',index=False)
    pd.concat(res).to_csv(prefix+'residues.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    p=pd.DataFrame(paired);p.to_csv(prefix+'paired.csv',index=False)
    print(p[p.protocol==('qrnas_std' if secondary else 'qrnas')][['id','b_angle','a_angle','d_clashscore','d_lddt','d_rmsd','d_inf','angle_mae_change']].round(5).to_string(index=False))
    os.chdir(ROOT)
if __name__=='__main__':
    par=argparse.ArgumentParser()
    par.add_argument('--tables',action='store_true')
    par.add_argument('--controls',action='store_true')
    par.add_argument('--complete',action='store_true')
    opts=par.parse_args()
    meta=prepare()
    screen=pd.read_csv(OUT/'screening.csv')
    if opts.complete:assert len(screen)==(30 if SEED==1 else 20) and set(screen.status)<={'eligible','excluded'}
    if not len(meta):raise SystemExit('No eligible results yet')
    if not opts.tables:
        run_validation('references',targets().target.tolist())
        optimize(meta)
    score(meta)
    if opts.controls:
        if not opts.tables:optimize(meta,True)
        score(meta,True)

