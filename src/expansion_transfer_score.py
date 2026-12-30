"""Target-summarized transfer of the controlled solvent comparison to the two predictors."""
import pandas as pd,numpy as np
from pathlib import Path
src=Path('results/rescue')
def main():
    s=pd.read_csv(src/'threads/paired.csv')
    s=s[(s.pool!='fresh')&(s.group!='mixed')].copy()
    a=pd.read_csv(src/'scored.csv')
    a=a[(a.setting=='geometry_H')&a.id.isin(s.id)].rename(columns={'stage':'protocol'})
    b=pd.read_csv('results/expanded/attempts.csv')
    b=b[b.id.isin(s.id)&b.protocol.isin(['openmm','obc2'])].copy()
    assert len(b)==len(s)==80 and b.reference_id.nunique()==10
    k=['id','protocol']
    metrics=['lddt','rmsd','inf','clashscore']
    d=s.merge(b[k+['reference_id','group','seed']],on=k+['group'],validate='one_to_one')
    assert len(d)==80
    d=d.merge(a[k+['min_atom_A']+['d_'+m for m in metrics]].rename(columns={'d_'+m:'geometry_'+m for m in metrics}),on=k,how='left',validate='one_to_one')
    assert len(d)==80 and d.id.nunique()==40
    mins=d.pivot(index='id',columns='protocol',values='min_atom_A').dropna()
    assert np.max(np.abs(mins.openmm-mins.obc2))<1e-10
    d=d[['id','seed','group','protocol','reference_id','original','single','min_atom_A']+[c+'_'+m for c in ('original','single','geometry') for m in metrics]]
    d.to_csv(src/'transfer_runs.csv',index=False)
    rows=[];effects=[];by=[]
    for group,g in d.groupby('group'):
        assert len(g)==40 and g.reference_id.nunique()==10
        for metric,sign in zip(metrics,[1,-1,1,-1]):
            for cond in ['original','single','geometry']:
                for method,v in g.groupby('protocol'):
                    x=v[cond+'_'+metric].dropna()
                    n=len(v);assert n==20
                    means=v.pivot(index='reference_id',columns='seed',values=cond+'_'+metric).dropna().mean(axis=1)
                    rows.append(dict(group=group,metric=metric,preparation=cond,protocol=method,attempts=n,finite=len(x),gains=sum(x*sign>0),ties=sum(x==0),
                        losses=sum(x*sign<0),lower=sum(x*sign>0)/n,upper=(sum(x*sign>0)+n-len(x))/n,complete_targets=len(means),mean_gains=sum(means*sign>0),
                        median_of_means=means.median()))
            cols=['single_'+metric,'geometry_'+metric]
            z=g.pivot(index=['reference_id','seed'],columns='protocol',values=cols).dropna()
            u=z[('single_'+metric,'obc2')]-z[('single_'+metric,'openmm')]
            v=z[('geometry_'+metric,'obc2')]-z[('geometry_'+metric,'openmm')]
            for label,x in [('OL3',u),('geometric',v),('interaction',v-u)]:
                w=x.unstack('seed').dropna()
                y=w.mean(axis=1);n=len(y)
                assert n>1
                for c,k in y.items():by.append(dict(group=group,metric=metric,preparation=label,reference_id=c,seed1=w.loc[c,1],seed2=w.loc[c,2],mean=k))
                draws=np.random.default_rng(59130).choice(y.to_numpy(),size=(10000,n),replace=True).mean(axis=1)
                lo,hi=np.quantile(draws,[.025,.975])
                effects.append(dict(group=group,metric=metric,preparation=label,n=n,mean=y.mean(),median=y.median(),lower=lo,upper=hi,positive=sum(y>0),negative=sum(y<0),tie=sum(y==0)))
    pd.DataFrame(by).to_csv(src/'transfer_by_target.csv',index=False)
    pd.DataFrame(rows).to_csv(src/'transfer_counts.csv',index=False)
    pd.DataFrame(effects).to_csv(src/'transfer_effects.csv',index=False)
    print(pd.DataFrame(rows).query("metric=='lddt'").round(5).to_string(index=False))
    print(pd.DataFrame(effects).query("metric=='lddt'").round(5).to_string(index=False))
if __name__=='__main__':main()
