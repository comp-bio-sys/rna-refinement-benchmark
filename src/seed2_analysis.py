"""Two-seed checks. Analyze subjects once per protocol and predictor."""
import sys
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import binomtest
o=Path('results/seed2'); f=Path('results/expanded')
def read(root,name):return pd.read_csv(root/(name+'.csv'))
def write(df,name):df.to_csv(o/(name+'.csv'),index=False)
def main(partial=False):
    a=read(f,'screening');b=read(o,'screening')
    first=pd.read_csv(f/'model_metadata.csv',dtype=str,keep_default_na=False)
    accepted=b[b.status=='eligible'].copy()
    new=[]
    for r in accepted.itertuples():
        match=first[(first.target==r.target)&(first.group==r.method)&(first.replication_group=='replication-'+r.group)]
        if not len(match) and partial:continue
        if not len(match):
            t=pd.read_csv('data/expansion/targets.csv').set_index('code').loc[r.reference_id]
            d=dict(pool='Local '+r.method,panel=False,target=r.target,block=r.target,group=r.method,method_family='deep learning',submission_mode='local prediction',prior_refinement='no external postprocessing',length=r.length,reference_nt=t.length,reference_id=r.reference_id,experiment=r.experiment,resolution=r.resolution,resolution_source=t.source if pd.notna(t.resolution) else 'Not applicable for solution NMR',release=r.release,source_url='https://pypi.org/project/'+('boltz/2.2.1/' if r.method=='Boltz-2' else 'chai-lab/0.6.1/'),deposition_matched=True,precision=r.precision)
        else:
            assert len(match)==1
            d=match.iloc[0].to_dict()
        d.update(id=r.id,input_file=str(o/'data/models'/(r.id+'.pdb')),reference_file=str(o/'data/references'/(r.target+'.pdb')),seed=2,replication_group='seed2-'+r.group)
        assert set(d)==set(first.columns)
        new.append(d)
    m=pd.concat([first,pd.DataFrame(new)],ignore_index=True)
    assert m.id.is_unique and all(Path(z).exists() for k in ('reference_file','input_file') for z in m[k])
    write(m,'model_metadata')
    per=[]
    for base,s in ((f,1),(o,2)):
        df=pd.concat([read(base,k+'paired') for k in ('','controls_')],ignore_index=True)
        assert df.seed.eq(s).all()
        df=df[df.group!='mixed'].copy()
        if not partial:
            scr=read(base,'screening')
            assert set(scr.status)<={'excluded','eligible'} and len(scr)==(30 if s==1 else 20)
            elig=scr[(scr.group!='mixed')&(scr.status=='eligible')]
            logs=pd.concat([read(base,k+'run_log') for k in ('','controls_')],ignore_index=True)
            logs=logs[logs.id.isin(elig.id)]
            assert set(elig.id)==set(df.id) and logs.groupby('id').size().eq(4).all()
            ok=logs[logs.status=='ok']
            assert set(zip(df.id,df.protocol))==set(zip(ok.id,ok.stage))
        per.append(df)
    z=pd.concat(per,ignore_index=True)
    assert not z.duplicated(['reference_id','group','seed','protocol']).any()
    h=pd.read_csv('data/expansion/history/neighbours.csv')
    h=h[h['set']=='replication'].groupby('code')[['max_global_similarity','longest_fraction']].max()
    close=h.index[h.max(axis=1)>=.8]
    keys=['group','protocol','reference_id']
    x=per[0].merge(per[1],on=keys,validate='one_to_one',suffixes=('_1','_2'))
    rows=[]
    for i,r in x.iterrows():
        for metric,sign in {'d_lddt':1,'d_clashscore':-1,'d_angle':-1,'angle_mae_change':-1,'d_rmsd':-1,'d_inf':1,'d_bond':-1,'d_suite':-1,'d_pucker':-1,'ens_mean':1,'d_clashscore_05':-1,'d_lddt_noOP':1,'d_lddt_far':1}.items():
            v,w=r[metric+'_1'],r[metric+'_2']
            if pd.isna(v) or pd.isna(w):continue
            u=(v+w)/2
            rows.append(dict(**{k:r[k] for k in keys},metric=metric,close=r.reference_id in close,nmr=r.conformers_1>1,
                seed1=v,seed2=w,mean=u,gain1=sign*v>0,gain2=sign*w>0,mean_gain=sign*u>0,mean_tie=u==0,both_gain=sign*v>0 and sign*w>0,both_loss=sign*v<0 and sign*w<0,same_sign=np.sign(v)==np.sign(w),opposite=v*w<0))
    df=pd.DataFrame(rows)
    write(df,'target_pairs')
    summary=[]
    for name,p in [('all',df),('no_close_history',df[~df.close]),('diffraction',df[~df.nmr])]:
        for (g,k,metric),v in p.groupby(['group','protocol','metric']):
            assert v.reference_id.is_unique
            ci=binomtest(v.mean_gain.sum(),len(v)).proportion_ci(method='exact')
            summary.append(dict(sample=name,group=g,protocol=k,metric=metric,n=len(v),
             **{a:v[a].sum() for a in ('gain1','gain2','both_gain','both_loss','mean_gain','mean_tie','same_sign','opposite')},
             low=ci.low,high=ci.high,median_target_mean=v['mean'].median(),mean_target_mean=v['mean'].mean(),
             median_abs_seed_difference=(v.seed1-v.seed2).abs().median(),min_mean=v['mean'].min(),max_mean=v['mean'].max()))
    s=pd.DataFrame(summary)
    write(s,'seed_summary')
    print(s.query("sample=='all' and protocol=='qrnas' and metric in ['d_clashscore','d_lddt','d_angle','angle_mae_change']").round(5).to_string(index=False))
    # Baseline distributions are shown by length and by seed, without adding seeds as units.
    base=pd.concat([read(d,'states').query("stage=='before'").merge(read(d,'screening')[['group','reference_id','id','length','seed','inference_s']],on='id',validate='one_to_one') for d in (f,o)])
    base['bin']=np.where(base.length<=50,'25-50','51-100')
    measures=['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct','lddt','rmsd','inf','inference_s']
    write(base,'starting_states')
    res=[]
    for (g,i),tab in base.groupby(['group','seed']):
        for band,sub in [('all',tab),*tab.groupby('bin')]:
            res.append(dict(group=g,seed=i,band=band,n=len(sub),**{c:sub[c].median() for c in measures}))
    write(pd.DataFrame(res),'starting_summary')
    for d in [f,o]:
        assert read(d,'coordinate_replication').shape[0]==len(read(d,'paired'))+len(read(d,'controls_paired'))+(read(d,'screening').status=='eligible').sum()
    print(len(m),'prediction records,',len(df),'target-by-protocol endpoint pairs')
if __name__=='__main__':main('--partial' in sys.argv)

