"""Score all diagnostic finite outputs and tabulate numerical success without replacing originals."""
import numpy as np,pandas as pd,sys,json,hashlib
from pathlib import Path
from functools import lru_cache
from expansion_hydrogens import inputs
from expansion_rescue import trials,sha
from validation_pairs import compare
from fresh_study import anglecomp
import measure as m
from coordinate_replication import pdb,contacts,count,square,horn
root=Path('results')
def read(p):return json.loads(Path(p).read_text())
@lru_cache(maxsize=3)
def reference(path):
    ref=m.Reference(path)
    _,labs,xc=pdb(path);i,j,a,_,_=contacts(labs,xc)
    return ref,labs,xc,i,j,a
def score(path,refpath):
    ref,labs,xc,i,j,a=reference(refpath)
    seq,keys,x=m.coords(path)
    assert seq==ref.seq and keys==ref.keys
    ld=ref.score(x,False)
    rd=m.rmsd(x,ref.xyz)
    inter=m.fidelity(m.interactions(m.md.load(str(path)))['inf'],ref.ints['inf'])
    _,lab,xx=pdb(path)
    assert labs==lab and len(i)==len(ref.d)
    passed=int(count(a,square(xx[i]-xx[j])).sum())
    assert abs(passed/(4*len(i))-ld)<1e-14 and abs(horn(xc,xx)-rd)<1e-9
    return dict(lddt=ld,rmsd=rd,inf=inter,passed=passed,tests=4*len(i))
def main():
    meta=pd.read_csv(root/'seed2/model_metadata.csv',keep_default_na=False).set_index('id')
    if '--partial' in sys.argv:
        for folder in ('expanded','seed2'):
            for r in pd.read_csv(root/folder/'screening.csv').query("status=='eligible'").itertuples():
                meta.loc[r.id,['target','input_file','reference_file','panel']]=[r.target,str(root/folder/'data/models'/(r.id+'.pdb')),str(root/folder/'data/references'/(r.target+'.pdb')),False]
    index={r['id']:r for r,f,g in inputs()}
    if '--partial' not in sys.argv:assert set(index)==set(meta.index)
    results=[];attempts=[]
    for base in [root/'rescue',root/'prep_control']:
        files=sorted((base/'records').glob('*.json'))
        for p in files:
            r=read(p);mid=r['id'];stage=r['stage'];setting=r['setting']
            if mid not in meta.index and '--partial' in sys.argv:continue
            t=meta.loc[mid];folder=r['pool']
            src=Path(r['input_file']);ref=Path(t.reference_file)
            assert src==Path(t.input_file) and sha(src)==r['input_sha256']==index[mid]['input_sha256']
            assert r['source']==sha(Path('src',('expansion_prep' if setting=='geometry_H' else 'expansion_rescue')+'.py'))
            panel=str(t.panel)=='True'
            attempts.append(dict(id=mid,trial=r['trial'],pool=folder,panel=panel,status=r['status'],setting=setting,stage=stage))
            if r['status']=='failed':continue
            fn=base/'models'/(r['trial']+'.pdb')
            v=base/'validation'/(r['trial']+'.json')
            if not v.is_file() and '--partial' in sys.argv:continue
            after=read(v)
            assert sha(fn)==after['sha256']==r['output_sha256']
            assert float(r['energy_final'])<=float(r['energy_initial'])+1e-4
            if folder in ('expanded','seed2'):
                paths=root/folder/'validation'
                bef=paths/'before'/(mid+'.json');rf=paths/'references'/(t.target+'.json')
            else:
                paths=Path('work/validation')
                bef=((root/'fresh/validation/before') if folder=='discovery' else paths/('modern_before' if folder=='archive' else 'before'))/(mid+'.json')
                rf=paths/'references'/(t.target+'.json')
            before=read(bef);exp=read(rf)
            assert before['sha256']==sha(src) and exp['sha256']==sha(ref)
            a=score(src,ref);b=score(fn,ref)
            both=compare(before,after)
            row={**attempts[-1],**dict(target=t.target,block=t.block,rms_shift_A=r['shift_A'],input_sha256=r['input_sha256'],output_sha256=r['output_sha256'],seconds=r['seconds'],min_atom_A=r['min_atom_A'])}
            for k in ('clashscore','clashscore_05'):
                a[k]=before['model'][k];b[k]=after['model'][k]
            for k in ('angle','bond','suite','pucker'):
                a[k]=both[k+'_pct_before'];b[k]=both[k+'_pct_after']
            for k in a:
                row['b_'+k]=a[k];row['a_'+k]=b[k]
                row['d_'+k]=b[k]-a[k] if a[k] is not None and b[k] is not None else None
            row.update(anglecomp(before,after,exp,[src,fn,ref]))
            if r['stage']=='openmm' and r['setting']=='repeat' and index[mid]['status']=='ok':
                # Equal seeds do not guarantee identical coordinates. Preserve both hashes.
                row['original_output_sha256']=index[mid]['output_sha256']
                row['matches_original']=index[mid]['output_sha256']==r['output_sha256']
            results.append(row)
    df=pd.DataFrame(results);log=pd.DataFrame(attempts)
    if '--partial' in sys.argv:
        print(len(log),'trial files',len(df),'evaluated outputs')
        return
    assert len(log)==len(df)+(log.status=='failed').sum() and log.trial.is_unique
    assert set(log[(log.setting=='geometry_H') & (log.stage=='openmm')].id)==set(index)
    expected={(i,k) for i,_,k,_,_ in trials()}
    for key in ['repeat','alternate_H_seed','double']:
        obs=log[log.setting==key]
        assert set(zip(obs.id,obs.stage))==expected
    vac=df[(df.stage=='openmm')&(df.setting=='geometry_H')]
    audit=pd.read_csv(root/'rescue/hydrogen_audit.csv')
    orig=audit[audit.seed==120126]
    assert set(orig.id)==set(index) and not audit.duplicated(['id','seed']).any()
    assert len(audit)==2*len(index)
    for r in audit.itertuples():
        assert r.input_sha256==index[r.id]['input_sha256'] and r.script_sha256==sha(Path('src/expansion_hydrogens.py'))
        assert r.original_vacuum==('failed' if index[r.id]['status']=='failed' else 'stationary' if float(index[r.id]['rms_shift_A'])<.001 else 'moved')
    df.to_csv(root/'rescue/scored.csv',index=False)
    log.to_csv(root/'rescue/attempts.csv',index=False)
    # All-attempt bounds treat each unsuccessful output as an unknown response.
    records=[]
    for group,g in [('all',log),('primary150',log[log.panel]),*log.groupby('pool')]:
        for (pr,st),tab in g.groupby(['setting','stage']):
            z=df[df.trial.isin(tab.trial)];n=len(tab)
            records.append(dict(population=group,setting=pr,protocol=st,attempts=n,failures=n-len(z),finite=len(z),
                moved=sum(z.status=='moved'),stationary=sum(z.status=='stationary'),lddt_gains=sum(z.d_lddt>0),lddt_losses=sum(z.d_lddt<0),lddt_ties=sum(z.d_lddt==0),
                lddt_lower=sum(z.d_lddt>0)/n,lddt_upper=(sum(z.d_lddt>0)+n-len(z))/n,clash_gains=sum(z.d_clashscore<0),angle_errors_up=sum(z.angle_mae_change>0),
                rmsd_gains=sum(z.d_rmsd<0),inf_gains=sum(z.d_inf>0),median_lddt=z.d_lddt.median(),median_clash=z.d_clashscore.median(),median_shift=z.rms_shift_A.median()))
    summary=pd.DataFrame(records)
    summary.to_csv(root/'rescue/summary.csv',index=False)
    print(summary.query("population=='all' or (population=='primary150' and setting=='geometry_H')").round(6).to_string(index=False))
    near=orig.assign(closest_below_01=orig.distance_A<.1,closest_below_05=orig.distance_A<.5)
    check=near.merge(vac[['id','status','min_atom_A','d_lddt','d_clashscore']],on='id',how='left',validate='one_to_one')
    check.to_csv(root/'rescue/placement_links.csv',index=False)
    print(check.groupby('original_vacuum').agg({'distance_A':['size','min','max'],'closest_below_01':'sum','closest_below_05':'sum','min_atom_A':'min'}))
if __name__=='__main__':main()

