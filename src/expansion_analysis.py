"""Target-level replication of paired endpoints. No pooling of repeated outputs."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy.stats import binomtest
root=Path('results/expanded')
data=Path('data/expansion')
def read(name):return pd.read_csv(root/(name+'.csv'))
def write(frame,name):frame.to_csv(root/(name+'.csv'),index=False)
def prop(n,N):
    ci=binomtest(int(n),int(N)).proportion_ci(method='exact')
    return dict(n=int(N),events=int(n),fraction=float(n/N),lo95=ci.low,hi95=ci.high)
def main(partial=False):
    meta=pd.read_csv(data/'targets.csv',keep_default_na=False).set_index('code')
    hist=pd.read_csv(data/'history/neighbours.csv')
    h=hist[hist['set']=='replication'].copy()
    assert len(h)==20 and set(h.code)==set(meta.index)
    m=h.groupby('code')[['max_global_similarity','longest_fraction']].max()
    close=m.index[m.max(axis=1)>=.8]
    assert set(close)=={'9JA7','9MFH'}
    p=pd.concat([read('paired'),read('controls_paired')],ignore_index=True)
    scr=read('screening')
    eligible=scr[scr.status=='eligible']
    assert not p.duplicated(['reference_id','group','protocol']).any()
    assert not p.duplicated(['id','protocol']).any()
    logs=pd.concat([read('run_log'),read('controls_run_log')],ignore_index=True)
    assert not logs.duplicated(['id','stage']).any() and set(logs.status)<={'ok','failed'}
    assert set(zip(p.id,p.protocol))==set(zip(logs[logs.status=='ok'].id,logs[logs.status=='ok'].stage))
    if not partial:
        assert len(scr)==30 and set(scr.status)<={'eligible','excluded'}
        assert set(p.id)==set(eligible.id)
        assert all(set(logs[logs.id==r.id].stage)==({'qrnas','openmm','qrnas_std','obc2'} if r.group!='mixed' else {'qrnas','openmm','qrnas_std'}) for r in eligible.itertuples())
    q=p[p.protocol=='qrnas'].copy()
    q['prior_match']=q.reference_id.isin(close)
    q['max_global']=q.reference_id.map(m.max_global_similarity)
    q['max_local_fraction']=q.reference_id.map(m.longest_fraction)
    write(q,'qrnas_by_target')
    # Denominators for starting geometry use all screened and eligible predictions.
    cols=['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct','lddt','rmsd','inf']
    states=read('states')
    b=states[states.stage=='before'][['id']+cols].merge(eligible[['id','group','reference_id','length','inference_s']],on='id',validate='one_to_one')
    b['length_band']=np.where(b.length<=50,'25-50','51-100')
    write(b,'baseline')
    by=[]
    for group,g in b.groupby('group'):
        for band,v in [('all',g),*g.groupby('length_band')]:
            by.append(dict(group=group,length_band=band,n=len(v),**{c:v[c].median() for c in cols+['length','inference_s']}))
    write(pd.DataFrame(by),'baseline_summary')
    outcomes=[];effects=[];revs=[];directions=[]
    for subset,subset_p in [('all',p),('no_close_history',p[~p.reference_id.isin(close)]),('diffraction',p[p.conformers==1])]:
        for (pr,g),x in subset_p.groupby(['protocol','group']):
            attempted=subset_p[(subset_p.group==g)&(subset_p.protocol=='qrnas')].id.nunique()
            key=dict(subset=subset,protocol=pr,group=g,attempted=attempted,failed=attempted-len(x))
            assert x.reference_id.is_unique
            for metric,sign in [('clashscore',-1),('lddt',1),('rmsd',-1),('inf',1),('bond',-1),('angle',-1),('pucker',-1),('suite',-1),('angle_mae_change',-1),('lddt_noOP',1),('lddt_far',1),('clashscore_05',-1),('ens_mean',1)]:
                d=x[metric if metric in ('ens_mean','angle_mae_change') else 'd_'+metric].dropna()
                if d.empty:continue
                outcomes.append(dict(**key,metric=metric,**prop((d*sign>0).sum(),len(d)),ties=(d==0).sum(),losses=(d*sign<0).sum(),median_change=d.median(),mean_change=d.mean(),minimum=d.min(),maximum=d.max()))
            effects.append(dict(**key,n=len(x),clash=(x.d_clashscore<0).sum(),lddt=(x.d_lddt>0).sum(),both=((x.d_clashscore<0)&(x.d_lddt>0)).sum(),plus005=(x.d_lddt>.005).sum(),minus005=(x.d_lddt<-.005).sum(),lddt_med=x.d_lddt.median(),median_clash=x.d_clashscore.median(),angle_up=(x.d_angle>0).sum(),angle_down=(x.d_angle<0).sum(),angle_med=x.d_angle.median(),mae_up=(x.angle_mae_change>0).sum(),mae_med=x.angle_mae_change.median(),nmr=(x.conformers>1).sum(),flips=((x.ens_min<0)&(x.ens_max>0)).sum(),motion=x.rms_shift_A.median(),seconds=x.refine_s.median()))
        for pr,z in subset_p.groupby('protocol'):
            if pr=='obc2':continue
            u=z[z.group=='full'].merge(z[z.group=='mixed'],on='reference_id',suffixes=('_full','_mixed'),validate='one_to_one')
            if u.empty:continue
            for c in ['d_angle','angle_mae_change','d_lddt','d_clashscore']:
                a=u[c+'_full'];v=u[c+'_mixed']
                # Reversal fixed in the decision record for d_angle only.
                flag=(a>0)&(v<0) if c!='d_lddt' else (a<0)&(v>0)
                revs.append(dict(subset=subset,protocol=pr,metric=c,**prop(flag.sum(),len(u)),mixed_minus_full_median=(v-a).median(),mixed_minus_full_min=(v-a).min(),mixed_minus_full_max=(v-a).max()))
                if subset=='all':
                    for r,fa,mi,f in zip(u.reference_id,a,v,flag):directions.append(dict(code=r,protocol=pr,metric=c,full=fa,mixed=mi,opposite=f,close=r in close))
    for lst,name in [(effects,'effects'),(outcomes,'outcomes'),(revs,'reversal'),(directions,'paired_precision')]:write(pd.DataFrame(lst),name)
    previous=pd.read_csv('results/revision/model_metadata.csv',dtype=str,keep_default_na=False)
    extra=[]
    for r in eligible.itertuples():
        t=meta.loc[r.reference_id]
        extra.append(dict(id=r.id,pool='Local '+r.method,panel=False,target=r.target,block=r.target,group=r.method,method_family='deep learning',submission_mode='local prediction',prior_refinement='no external postprocessing',length=r.length,reference_nt=t.length,reference_id=r.reference_id,experiment=r.experiment,resolution=r.resolution,resolution_source=t.source if t.resolution!='' else 'Not applicable for solution NMR',release=r.release,source_url='https://pypi.org/project/'+('boltz/2.2.1/' if r.method=='Boltz-2' else 'chai-lab/0.6.1/'),input_file=str(root/'data/models'/(r.id+'.pdb')),reference_file=str(root/'data/references'/(r.target+'.pdb')),deposition_matched=True,replication_group='replication-'+r.group,seed=r.seed,precision=r.precision))
    assert set(extra[0])==set(previous.columns)
    merged=pd.concat([previous,pd.DataFrame(extra)],ignore_index=True)
    assert len(previous)==267 and merged.id.is_unique
    for c in ('input_file','reference_file'):assert all(Path(f).is_file() for f in merged[c])
    write(merged,'model_metadata')
    print(len(merged),'records including diagnostics,',len(q),'new predictions,',len(p),'refinements')
    print(pd.DataFrame(effects).query("subset=='all' and protocol=='qrnas'").round(5).to_string(index=False))
if __name__=='__main__':main('--partial' in sys.argv)
