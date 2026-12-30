#!/usr/bin/env python3
"""Independent, sequence-only Boltz replication. Keep all outputs outside the frozen cohort."""
from pathlib import Path
import argparse, csv, hashlib, json, os, shutil, subprocess, sys
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'data/local_boltz'
WORK=ROOT/'work/local_boltz'
for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[k]='1'

def validate(folder,ids):
    import validation as v
    v.init()
    for stage in ('before','qrnas'):
        cache=folder/'validation'/stage
        cache.mkdir(parents=True,exist_ok=True)
        for mid in ids:
            src=folder/('data/models' if stage=='before' else 'results/qrnas')/(mid+'.pdb')
            result=v.single((src,mid,cache/(mid+'.json'),False))
            if result[1] not in ('ok','cached'):raise RuntimeError(result)

def score(smoke):
    import cohort, measure, coords, qrnas_batch as q, pandas as pd
    from local_boltz_run import candidates, digest, validated_sequence, check_output
    folder=WORK/('smoke' if smoke else 'study')
    out=folder/'export' if smoke else OUT/'processed'
    before=folder/'data/models'
    refs=folder/'data/references'
    after=folder/'results/qrnas'
    run=folder/'work/qrnas'
    for d in (before,refs,after,run,out):
        d.mkdir(exist_ok=True,parents=True)
    os.chdir(folder)
    cfg=run/'protocol.cfg'
    q.atomic(cfg,q.configuration(50,0,0.02,0.00001))
    args=SimpleNamespace(inputs=before,steps=50,force=False,timeout=300)
    provenance=dict(binary_sha256=q.digest(q.BIN),config_sha256=q.digest(cfg),runner_sha256=q.digest(Path(q.__file__)))
    ids=[];pairs=[];maps=[];runs=[];screens=[]
    for code in (['8JHP'] if smoke else candidates):
        if smoke:
            pdb=ROOT/'data/modern/pred'/f'M_{code}_boltz.pdb'
            mid='archived_smoke_'+code
        else:
            pdb=OUT/'predictions'/f'{code}.pdb'
            meta=pdb.with_suffix('.json')
            if not meta.exists():continue
            rec=json.loads(meta.read_text())
            if rec['output_sha256']!=digest(pdb) or rec['input_sha256']!=digest(validated_sequence(code)[0]):
                raise ValueError(f'Provenance failure for {code}')
            check_output(pdb,rec['sequence'])
            mid='LOCAL_B2_'+code
        row=SimpleNamespace(model_id=mid,model_path=pdb,reference_path=ROOT/'data/modern/ref'/f'{code}.pdb',reference_chain='*')
        screening=dict(id=mid,reference_id=code,input_sha256=digest(pdb),exclusion='')
        screens.append(screening)
        try:
            seq,a,b,mapping,*_=cohort.prepare(row)
        except ValueError as exc:
            screening['exclusion']=str(exc)
            continue
        target='M_'+code
        coords.write(before/(mid+'.pdb'),seq,a)
        coords.write(refs/(target+'.pdb'),seq,b)
        assert (refs/(target+'.pdb')).read_bytes()==(ROOT/'data/references'/(target+'.pdb')).read_bytes()
        maps.extend(mapping)
        res=q.run_one(mid,args,run,after,cfg,provenance)
        if res['status']!='ok':raise RuntimeError(res)
        ids.append(mid);runs.append(res)
        for stage in ['before','qrnas']:
            row=measure.one((mid,target,stage))
            row['code']=code
            pairs.append(row)
        print(mid,'scored',flush=True)
    if not screens:raise SystemExit('No validated local predictions found')
    pd.DataFrame(screens).to_csv(out/'screening.csv',index=False)
    if not ids:raise SystemExit('All models failed the frozen eligibility screen')
    pd.DataFrame(maps).to_csv(out/'residue_map.csv',index=False)
    pd.DataFrame(runs).to_csv(out/'qrnas_runs.csv',index=False)
    subprocess.run([ROOT/'tools/validation/venv/bin/python','-B',Path(__file__).resolve(),'--validate',folder,*ids],check=True)
    for p in pairs:
        stage,mid=p['stage'],p['id']
        v=json.loads((folder/'validation'/stage/(mid+'.json')).read_text())
        assert v['sha256']==p['sha256'] and v['model']['n_heavy']==p['n_heavy']
        p.update(v['model'])
        d=out/stage;d.mkdir(exist_ok=True)
        shutil.copyfile((before if stage=='before' else after)/(mid+'.pdb'),d/(mid+'.pdb'))
    df=pd.DataFrame(pairs);df.to_csv(out/'states.csv',index=False)
    measures=['lddt','lddt_far','rmsd','inf','clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']
    from validation_pairs import compare
    diffs=[];matches=[]
    for mid in ids:
        a,b=[df[(df.id==mid)&(df.stage==s)].iloc[0] for s in ('before','qrnas')]
        d=dict(id=mid,reference_id=a.code,length=a.n_residues)
        matched=compare(*[json.loads((folder/'validation'/stage/(mid+'.json')).read_text()) for stage in ['before','qrnas']])
        matches.append(matched)
        a=a.copy();b=b.copy()
        for k in ('bond','angle','suite','pucker'):
            a[k+'_pct']=matched[k+'_pct_before']; b[k+'_pct']=matched[k+'_pct_after']
        for key in measures:
            d['before_'+key]=a[key];d['after_'+key]=b[key];d['delta_'+key]=b[key]-a[key]
        archive=ROOT/'data/models'/f'M_{a.code}_boltz.pdb'
        if archive.exists():
            s,k,x=coords.coords(before/(mid+'.pdb'));u,j,z=coords.coords(archive)
            assert s==u and k==j
            d['rmsd_to_archived_boltz']=measure.rmsd(x,z)
            d['identical_to_archived_boltz']=digest(before/(mid+'.pdb'))==digest(archive)
        diffs.append(d)
    pd.DataFrame(matches).to_csv(out/'matched.csv',index=False)
    diffs=pd.DataFrame(diffs)
    diffs.to_csv(out/'paired.csv',index=False)
    print(diffs[['id','before_clashscore','after_clashscore','delta_lddt','delta_rmsd','delta_inf']].to_string(index=False),flush=True)

if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='--validate':
        validate(Path(sys.argv[2]),sys.argv[3:])
    else:
        ap=argparse.ArgumentParser(description=__doc__)
        ap.add_argument('--smoke',action='store_true',help='Test on a separately labelled archive example in temporary work only')
        score(ap.parse_args().smoke)
