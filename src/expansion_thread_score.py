"""Score all single-thread local outputs and compare paired signs with the original workflow."""
from pathlib import Path
import pandas as pd,numpy as np,sys
from expansion_prep_score import read,score,compare,anglecomp,sha
from expansion_thread import schedule
from expansion_hydrogens import inputs
root=Path('results')
rr=root/'rescue/replay';tbase=root/'rescue/threads'
def main(partial=False):
    meta=pd.read_csv(root/'seed2/model_metadata.csv',keep_default_na=False).set_index('id')
    goals={(r['id'],r['stage']):(p,f,r) for p,f,r in schedule()}
    for key in ('fresh','expanded','seed2'):
        b=root/key
        if key=='fresh':
            for t,f,p in inputs():
                if p=='discovery':goals[t['id'],'openmm']=(key,f,t)
    pairs=[]
    for k in ['fresh','expanded','seed2']:
        pairs.extend([pd.read_csv(root/k/(prefix+'paired.csv')) for prefix in ([''] if k=='fresh' else ['','controls_'])])
    orig=pd.concat(pairs,ignore_index=True).set_index(['id','protocol'])
    assert orig.index.is_unique
    rows=[]
    for (mid,stage),(pool,src,t) in sorted(goals.items()):
        isvac=stage=='openmm';sub=rr if isvac else tbase
        trial=mid+'__'+stage+'__explicit_1'
        other=tbase/'records'/(trial+'.json')
        if not other.is_file() and pool!='fresh' and not partial:raise FileNotFoundError(other)
        if partial and not other.exists() and not isvac:continue
        if isvac:
            if partial and not (sub/'records'/(mid+'.json')).exists():continue
            r=read(sub/'records'/(mid+'.json'));name=mid
        else:r=read(other);name=trial
        if pool!='fresh' and other.is_file():
            obs=read(other)
            assert obs['threads']==1 and obs['monitor_sha256']==sha(Path('src/expansion_thread.py'))
            assert obs['input_sha256']==r['input_sha256'] and obs['script_sha256']==r['script_sha256']
            assert obs['status']==r['status'] and obs.get('output_sha256')==r.get('output_sha256')
            if obs['status']=='ok':assert sha(tbase/'models'/(trial+'.pdb'))==obs['output_sha256']
            if not isvac:
                twin=tbase/'records'/(mid+'__openmm__explicit_1.json')
                if not partial or twin.is_file():assert obs['prepared_sha256']==read(twin)['prepared_sha256']
        assert r['input_sha256']==sha(src)==t['input_sha256'] and r['id']==mid and r['seed']==120126
        assert r['script_sha256']==sha(Path('src',('amber' if isvac else 'solvent')+'_minimize.py'))
        assert ((mid,stage) in orig.index)==(t['status']=='ok')
        m=meta.loc[mid]
        assert Path(m.input_file)==src
        ref=Path(m.reference_file)
        cond=m.replication_group.partition('-')[-1] if pool!='fresh' else 'discovery'
        row=dict(id=mid,protocol=stage,pool=pool,group=cond,original=t['status'],single=r['status'],
            input_sha256=r['input_sha256'],original_sha256=t.get('output_sha256',''),single_sha256=r.get('output_sha256',''),
            seconds=r['seconds'],stationary=r['status']=='ok' and float(r['rms_shift_A'])<.001)
        if t['status']=='ok':
            old=orig.loc[mid,stage]
            for k in ['lddt','inf','rmsd','clashscore','angle','bond','pucker','suite']:row['original_'+k]=old['d_'+k]
            row['original_angle_mae']=old['angle_mae_change']
        if r['status']=='ok':
            vf=sub/'validation'/(name+'.json')
            if not vf.is_file() and partial:continue
            fn=sub/'models'/(name+'.pdb')
            after=read(vf);before=read(root/pool/'validation/before'/(mid+'.json'))
            exp=read((Path('work/validation/references') if pool=='fresh' else root/pool/'validation/references')/(m.target+'.json'))
            assert sha(fn)==after['sha256']==r['output_sha256'] and sha(src)==before['sha256'] and sha(ref)==exp['sha256']
            both=compare(before,after)
            a=score(src,ref);b=score(fn,ref)
            for k in ['lddt','rmsd','inf']:row['single_'+k]=b[k]-a[k]
            row['single_clashscore']=after['model']['clashscore']-before['model']['clashscore']
            for k in ['angle','bond','suite','pucker']:
                left=both[k+'_pct_before'];right=both[k+'_pct_after']
                row['single_'+k]=right-left if left is not None and right is not None else None
            row['single_angle_mae']=anglecomp(before,after,exp,[src,fn,ref])['angle_mae_change']
        rows.append(row)
    df=pd.DataFrame(rows)
    if not partial:
        assert len(df)==len(goals)==120 and not df.duplicated(['id','protocol']).any()
        assert {f.stem for f in (tbase/'records').glob('*.json')}=={i+'__'+s+'__explicit_1' for (i,s),(p,f,t) in goals.items() if p!='fresh'}
    out=[]
    for (p,g,s),z in df.groupby(['pool','group','protocol']):
        for k,sign in zip(['lddt','rmsd','inf','clashscore','angle','bond','pucker','suite','angle_mae'],[1,-1,1,-1,-1,-1,-1,-1,-1]):
            u=z['original_'+k];v=z['single_'+k];sel=u.notna()&v.notna();gap=v[sel]-u[sel]
            out.append(dict(pool=p,group=g,protocol=s,metric=k,attempts=len(z),original_n=u.count(),single_n=v.count(),
                original_gain=(u*sign>0).sum(),single_gain=(v*sign>0).sum(),both=sel.sum(),
                strict_flips=(u*v<0).sum(),any_sign_change=(np.sign(u[sel])!=np.sign(v[sel])).sum(),
                mean_change=gap.mean(),median_abs_change=gap.abs().median(),max_abs_change=gap.abs().max()))
    sm=pd.DataFrame(out)
    print(sm[sm.metric=='lddt'].round(6).to_string(index=False))
    if not partial:
        df.to_csv(tbase/'paired.csv',index=False)
        sm.to_csv(tbase/'summary.csv',index=False)
if __name__=='__main__':main('--partial' in sys.argv)
