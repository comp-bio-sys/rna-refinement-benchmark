"""Evaluate fresh RNA predictions against the same normalized references as archived predictions.
Use --tables to reconstruct from released coordinates. Training-cutoff groups, seed and precision
controls are never mixed. Failures are retained in screening.csv.
"""
import os,json,argparse,subprocess,hashlib,sys,shutil,gzip
from pathlib import Path
from types import SimpleNamespace
import pandas as pd,numpy as np,gemmi
import cohort,coords,measure,ensemble,qrnas_batch as q,amber_minimize as am
from validation_pairs import compare,flags
from validation_local_geometry import xyz,geometry
from modern_select import interpret,pdb
from replicate_boltz import core,extra,job,plan,followup,localize
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/fresh'
WORK=ROOT/'work/revision/fresh'
sha=lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
raw=ROOT/'data'
def records():
    for c in core[:3]:
        yield raw/'local_boltz/predictions'/(c+'.pdb'),c,'Boltz-2',1,'bf16-mixed','pilot'
    for c,s,p in plan+followup+localize:
        yield raw/'replication/predictions'/(job(c,s,p)+'.pdb'),c,'Boltz-2',s,p,'extension'
    for s in [1,2]:
        for c in core:
            f=raw/'local_chai'/('seed2' if s==2 else '')/'predictions'/(c+'.cif')
            if s==1 or f.is_file(): yield f,c,'Chai-1',s,'as exported','extension'
def prepare():
    (OUT/'data/models').mkdir(parents=True,exist_ok=True)
    (OUT/'data/references').mkdir(parents=True,exist_ok=True)
    (WORK/'import').mkdir(parents=True,exist_ok=True)
    meta=pd.read_csv(raw/'modern_cohort.csv'); rows=[];maps=[]
    for src,c,method,seed,prec,origin in records():
        mid=job(c,seed,prec) if method=='Boltz-2' else 'C1_'+c+'_s'+str(seed)
        ref=meta[meta.reference_id==c].iloc[0]
        group=('sampling' if prec=='sampling-fp32' else 'precision' if prec=='32-true' else 'seed2' if seed==2 else 'post-cutoff' if c in core else 'older')
        record=dict(id=mid,reference_id=c,target='M_'+c,method=method,method_family='deep learning',origin=origin,
                    group=group,seed=seed,precision=prec,length=int(ref.length),experiment=ref.experiment,resolution=ref.resolution,
                    release=ref.release,conformers=ref.conformers,source=str(src.relative_to(ROOT)),status='not generated')
        rows.append(record)
        if not (src.is_file() and src.with_suffix('.json').is_file()):continue
        info=json.loads(src.with_suffix('.json').read_text())
        assert info['output_sha256']==sha(src) and seed==info['seed'] and c==info['reference_id']
        record.update(inference_s=info['wall_seconds'],sha256=info['output_sha256'])
        if method=='Boltz-2':
            assert info['precision']==prec and info['recycling_steps']==3 and info['sampling_steps']==200 and info['diffusion_samples']==1
            assert info['input_sha256']==sha(raw/'replication/inputs'/(c+'.yaml')) and not info['msa_server'] and not info['steering']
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
            row=SimpleNamespace(model_id=mid,model_path=path,reference_path=raw/'modern/ref'/(c+'.pdb'),reference_chain='*')
            seq,b,r,mapping,*_=cohort.prepare(row)
            assert seq==ref.sequence and len(mapping)==len(g)
        except ValueError as err:
            record['status']='excluded';record['reason']=str(err);continue
        inputs=OUT/'data/models'/(mid+'.pdb');reference=OUT/'data/references'/('M_'+c+'.pdb')
        coords.write(inputs,seq,b);coords.write(reference,seq,r)
        assert reference.read_bytes()==(raw/'references'/reference.name).read_bytes()
        if origin=='pilot':assert inputs.read_bytes()==(raw/'local_boltz/processed/before'/('LOCAL_B2_'+c+'.pdb')).read_bytes()
        for row,x in zip(mapping,g):row['original_chain']=x[1];row['original_number']=x[2]
        maps.extend(mapping);record.update(status='eligible',normalized_sha256=sha(inputs),reference_sha256=sha(reference))
    frame=pd.DataFrame(rows)
    assert frame.id.is_unique
    frame.to_csv(OUT/'screening.csv',index=False)
    pd.DataFrame(maps).to_csv(OUT/'residue_map.csv',index=False)
    return frame[frame.status=='eligible'].copy()
def run_validation(stage,ids):
    arg=[ROOT/'tools/validation/venv/bin/python','-B',ROOT/'src/fresh_validate.py',stage,*ids]
    subprocess.run(arg,check=True)
def optimize(meta):
    for sub in ('results/qrnas','work/qrnas','work/openmm','results/openmm','validation','work/metrics'):
        (OUT/sub).mkdir(parents=True,exist_ok=True)
    os.chdir(OUT)
    run=OUT/'work/qrnas';cfg=run/'protocol.cfg';q.atomic(cfg,q.configuration(50,0,.02,1e-5))
    args=SimpleNamespace(inputs=OUT/'data/models',steps=50,force=False,timeout=300)
    provenance=dict(binary_sha256=sha(q.BIN),config_sha256=sha(cfg),runner_sha256=sha(q.__file__))
    logs=[]
    for i in meta.itertuples():
        m=i.id
        r=q.run_one(m,args,run,OUT/'results/qrnas',cfg,provenance)
        logs.append(dict(id=m,stage='qrnas',**r))
        a=am.one((m,'openmm',120126));logs.append(dict(stage='openmm',**a))
        print(m,r['status'],a['status'],flush=True)
    logs=pd.DataFrame(logs);logs.to_csv(OUT/'run_log.csv',index=False)
    for k in ['before','qrnas','openmm']:
        ids=meta.id.tolist() if k=='before' else logs.query('stage==@k and status=="ok"').id.tolist()
        if ids:run_validation(k,ids)
    os.chdir(ROOT)
def anglecomp(pre,post,ref,paths):
    records=[pre,post,ref];a,b,c=[flags(r,'angle') for r in records]
    common=np.array(sorted(a.keys()&b.keys()&c.keys()),np.int64)
    idx=np.column_stack([(common>>s)&65535 for s in (32,16,0)])-1
    (ka,x),(kb,y),(kc,z)=[xyz(path) for path in paths];assert ka==kb==kc and idx.min()>=0 and idx.max()<len(ka)
    t,u,w=[geometry(a,idx) for a in (x,y,z)]
    n1=np.array([ka[i][-1]=='N1' and ka[j][-1]=="C1'" and ka[k][-1]=="O4'" for i,j,k in idx])
    assert sum(n1)==sum(1 for key in ka if key[2] in ('C','U') and key[3]=='N1')
    return dict(angle_n3=len(idx),angle_mae_before=np.abs(t-w).mean(),angle_mae_after=np.abs(u-w).mean(),
            angle_mae_change=np.abs(u-w).mean()-np.abs(t-w).mean(),pyr_angle_n=n1.sum(),
            pyr_angle_shift=(u-t)[n1].mean(),pyr_mae_change=(np.abs(u-w)-np.abs(t-w))[n1].mean())
def score(meta):
    os.chdir(OUT)
    (OUT/'work/metrics').mkdir(parents=True,exist_ok=True)
    logs=pd.read_csv('run_log.csv')
    states=[];paired=[];matched=[];ens=[];res=[];refs=pd.read_csv(raw/'modern_cohort.csv')
    for r in meta.itertuples():
        mid=r.id;target=r.target;ref=raw/'references'/(target+'.pdb')
        verify=json.loads((ROOT/'work/validation/references'/(target+'.json')).read_text())
        assert verify['sha256']==sha(ref)==r.reference_sha256
        frame=refs[refs.target.eq(target)].iloc[:1].copy();frame['id']=mid
        frame['ensemble_path']=frame.ensemble_path.map(lambda p:str(ROOT/p))
        v={};a={};src={}
        for stage in ['before','qrnas','openmm']:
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
            archived=raw/'models'/(target+('_boltz' if r.method=='Boltz-2' else '_chai')+'.pdb')
            if archived.exists():
                s,l,co=coords.coords(src['before']);z,j2,b=coords.coords(archived)
                assert s==z and l==j2
                d['rmsd_to_archive_A']=measure.rmsd(co,b)
            paired.append(d)
    pd.DataFrame(states).to_csv('states.csv',index=False)
    pd.DataFrame(ens).to_csv('conformers.csv',index=False)
    pd.DataFrame(matched).to_csv('matched.csv',index=False)
    pd.concat(res).to_csv('residues.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    p=pd.DataFrame(paired);p.to_csv('paired.csv',index=False)
    print(p[p.protocol=='qrnas'][['id','b_angle','a_angle','d_clashscore','d_lddt','d_rmsd','d_inf','angle_mae_change']].round(5).to_string(index=False))
    os.chdir(ROOT)
if __name__=='__main__':
    par=argparse.ArgumentParser();par.add_argument('--tables',action='store_true');opt=par.parse_args()
    meta=prepare()
    if not opt.tables:optimize(meta)
    score(meta)

