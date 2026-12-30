"""Matched 2-by-2 solvent and preparation analysis for the original challenge panel."""
from pathlib import Path
import numpy as np,pandas as pd
import json
from expansion_rescue import sha
o=Path('results/rescue')
def main():
    main=pd.read_csv('results/expanded/four_settings.csv')
    g=pd.read_csv(o/'scored.csv')
    a=main[main.protocol=='vacuum'].set_index('id').sort_index()
    b=main[main.protocol=='obc2'].set_index('id').sort_index()
    assert a.index.equals(b.index) and a.index.is_unique and len(a)==150
    ctrl=g[g.panel&(g.setting=='geometry_H')]
    attempts=pd.read_csv(o/'attempts.csv')
    attempts=attempts[attempts.panel&(attempts.setting=='geometry_H')]
    c=ctrl[ctrl.stage=='openmm'].set_index('id').sort_index()
    d=ctrl[ctrl.stage=='obc2'].set_index('id').sort_index()
    for stage in ['openmm','obc2']:
        r=attempts[attempts.stage==stage]
        assert len(r)==150 and set(r.id)==set(a.index)
    common=a.index.intersection(c.index).intersection(d.index)
    v=c.loc[common];w=d.loc[common]
    assert np.max(np.abs(v.min_atom_A-w.min_atom_A))<1e-10
    for z in [a,b,c,d]:assert z.index.is_unique
    for k in ['lddt','rmsd','inf','clashscore']:
        assert np.allclose(v['b_'+k],w['b_'+k],rtol=0,atol=1e-12)
    logs=pd.read_csv('results/prep_control/factorial_obc2.csv')
    assert set(logs.id)==set(a.index) and logs.id.is_unique
    for r in logs.itertuples():
        rec=json.loads(Path('results/prep_control/records',r.trial+'.json').read_text())
        assert rec['id']==r.id and rec['status']==r.status
        if r.status!='failed':assert rec['output_sha256']==r.output_sha256==d.loc[r.id,'output_sha256']
    labels=['ol3_vacuum','ol3_obc2','geometry_vacuum','geometry_obc2']
    complete=pd.DataFrame(index=a.index)
    complete['block']=a.block
    stats=[];contrast=[]
    for metric,sign in [('d_lddt',1),('d_clashscore',-1),('d_rmsd',-1),('d_inf',1)]:
        for label,s in zip(labels,[a,b,c,d]):
            complete[label+'_'+metric]=s[metric]
            x=s[metric].dropna()
            stats.append(dict(condition=label,metric=metric,attempts=150,n=len(x),gains=sum(x*sign>0),ties=sum(x==0),
                losses=sum(x*sign<0),mean=x.mean(),median=x.median(),missing=150-len(x)))
        sub=complete[['block']+[k+'_'+metric for k in labels]].dropna()
        vv,oo,cv,co=[sub[k+'_'+metric] for k in labels]
        for key,z in [('solvent_original',oo-vv),('solvent_control',co-cv),('prep_vacuum',cv-vv),('prep_obc2',co-oo),
                      ('solvent_interaction',(co-cv)-(oo-vv))]:
            delta=z.groupby(sub.block).agg(['size','sum','mean'])
            draws=np.random.default_rng(59130).multinomial(len(delta),np.full(len(delta),1/len(delta)),size=10000)
            boot=(draws@delta['sum'].to_numpy())/(draws@delta['size'].to_numpy())
            lo,hi=np.quantile(boot,[.025,.975])
            loo=(z.sum()-delta['sum'])/(len(z)-delta['size'])
            contrast.append(dict(metric=metric,contrast=key,n=len(z),blocks=len(delta),mean=z.mean(),median=z.median(),
                block_mean=delta['mean'].mean(),lower=lo,upper=hi,loo_min=loo.min(),loo_max=loo.max()))
    complete.to_csv(o/'crossed_models.csv')
    pd.DataFrame(stats).to_csv(o/'crossed_summary.csv',index=False)
    effects=pd.DataFrame(contrast);effects.to_csv(o/'crossed_contrasts.csv',index=False)
    print(effects.query("metric=='d_lddt'").round(6).to_string(index=False))
    print(pd.DataFrame(stats).query("metric=='d_lddt'").round(6).to_string(index=False))
if __name__=='__main__':main()
