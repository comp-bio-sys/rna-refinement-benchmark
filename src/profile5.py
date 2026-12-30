"""Descriptive measures with the observational unit and per-axis denominator."""
from study5 import ROOT,PRIOR
import pandas as pd,numpy as np,sys
from scipy.stats import spearmanr
R=ROOT/'results';O=R/'review5'
def load(s):return pd.read_csv(R/(s+'.csv'))
def write(s,d):pd.DataFrame(d).to_csv(O/(s+'.csv'),index=False,float_format='%.13g')
def core():
    base=load('expanded/four_settings')
    raw=load('localclash4/paired_definitions').query('panel=="challenge"')
    for f in [base,raw]:f.protocol=f.protocol.replace({'standard':'qrnas_std','vacuum':'openmm'})
    base=base.merge(raw[['id','protocol','d_n_clashes','modern','historical','group']],on=['id','protocol'],validate='one_to_one')
    assert len(base)==600 and np.allclose(base.modern,base.d_clashscore)
    return base.rename(columns={'seconds':'refine_s','shift':'rms_shift_A','historical':'d_historical','d_mae':'angle_mae_change'})
def analyze(f,cohort,predictor,unit):
    out=[]
    for p,u in f.groupby('protocol'):
        for k in ['d_clashscore','d_n_clashes','d_historical','d_bond','d_angle','angle_mae_change','d_suite','d_pucker',
                  'd_lddt','d_lddt_far','d_lddt_noOP','d_rmsd','d_inf','refine_s','rms_shift_A','delta_mc_inf_all','delta_rnadvisor_lddt']:
            if k not in u:continue
            v=u[k].dropna()
            if not len(v):continue
            out.append(dict(cohort=cohort,predictor=predictor,protocol=p,unit=unit,measure=k,n=len(v),unmeasured=len(u)-len(v),
                negative=int((v<-1e-12).sum()),tie=int((v.abs()<=1e-12).sum()),positive=int((v>1e-12).sum()),
                mean=v.mean(),median=v.median(),q1=v.quantile(.25),q3=v.quantile(.75),min=v.min(),max=v.max()))
    return out
def main():
    O.mkdir(parents=True,exist_ok=True)
    f=core()
    data=analyze(f,'challenge','all','prediction')
    for g,v in f.groupby('group'):data+=analyze(v,'challenge',g,'prediction')
    write('challenge_measures',data)
    if '--challenge' in sys.argv:return
    regs=[]
    for d in ['expanded','seed2','run5precision','run5s1','run5s2']:
        screen=load(d+'/screening').query('status=="eligible"')
        before=load(d+'/states').query('stage=="before"')
        reg=screen[['id','reference_id','group','seed','length','resolution','inference_s','release','experiment']].merge(before,on='id',validate='one_to_one')
        assert len(reg)==len(screen)==len(before)
        regs.append(reg)
    allrows=pd.concat(regs,ignore_index=True).rename(columns={'reference_id':'code'})
    x=load('review5/by_target')
    v=load('review5/by_seed')
    meta=load('../data/extension5/strata');new=set(meta[meta.primary==1].code);prior=set(PRIOR)
    sets=dict(new4=new,new5=set(meta.code),pooled9=prior|new,prior5=prior,all15=set(meta.code)|set(load('../data/expansion/targets').code))
    baseline=[];corr=[]
    metrics=['clashscore','n_clashes','bond_pct','angle_pct','suite_pct','pucker_pct','lddt','rmsd','inf','inference_s']
    write('model_baseline',allrows[['id','code','group','seed','length','resolution','release','experiment']+metrics].sort_values('id'))
    for label,cs in sets.items():
        for g in ['full','portable','mixed']:
            sub=allrows[allrows.code.isin(cs)&allrows.group.eq(g)]
            if sub.empty:continue
            t=sub.groupby('code')[['length']+metrics].mean().reset_index()
            t=t[t.code.isin(sub.groupby('code').size().loc[lambda z:z==2].index)]
            if t.empty:continue
            data+=analyze(x[x.group.eq(g)&x.code.isin(t.code)],label,g,'seed_mean')
            data+=analyze(v[v.group.eq(g)&v.code.isin(t.code)],label,g,'prediction')
            for stratum,select in [('all',t.length>0),('25–49',t.length<50),('50–69',(t.length>=50)&(t.length<70)),('70–120',t.length>=70)]:
                w=t[select]
                if w.empty:continue
                a=sub[sub.code.isin(w.code)]
                d=dict(cohort=label,group=g,length=stratum,targets=len(w),models=len(a))
                assert len(a)==2*len(w)
                for k in metrics:
                    d[k]=w[k].median();d[k+'_any']=int((a[k]>0).sum());d[k+'_n']=int(a[k].notna().sum())
                baseline.append(d)
            for k in metrics[:6]:
                for acc in ['lddt','rmsd','inf']:
                    q=t[[k,acc]].dropna()
                    rho=spearmanr(q[k],q[acc]).statistic if len(q)>=3 and min(q.nunique())>1 else np.nan
                    corr.append(dict(cohort=label,group=g,unit='two-seed target mean',geometry=k,accuracy=acc,n=len(q),rho=rho))
    write('baseline',baseline);write('correlations',corr);write('measures',data)
if __name__=='__main__':main()
