"""Post hoc two-seed sensitivity to reference choice. Each RNA always carries one vote."""
from pathlib import Path
import numpy as np,pandas as pd
OUT=Path('results/review4')
def analyse():
    data=[]
    for seed,root in enumerate(['expanded','seed2'],1):
        for prefix in ['','controls_']:
            folder=Path('results')/root
            pairs=pd.read_csv(folder/(prefix+'paired.csv'))
            conf=pd.read_csv(folder/(prefix+'conformers.csv'))
            x=conf.merge(pairs[['id','target','protocol','group','reference_id','d_lddt','d_clashscore','d_angle','seed']],
                         on=['id','target','protocol'],validate='m:1')
            assert len(x)==len(conf) and (x.seed==seed).all()
            assert np.allclose(x.after-x.before,x.delta,atol=1.e-12,rtol=0.)
            f=x[x.conformer==1]
            assert len(f)==len(pairs) and np.allclose(f.d_lddt,f.delta,atol=1.e-12,rtol=0.)
            data.append(x[x.group!='mixed'])
    p=pd.concat(data)
    flags=pd.read_csv('results/exposure4/exclusions.csv')
    targets=pd.read_csv('data/expansion/targets.csv').set_index('code')
    records=[]
    for (group,protocol,code),d in p.groupby(['group','protocol','reference_id']):
        n=int(targets.at[code,'conformers'])
        v=d.pivot(index='conformer',columns='seed',values='delta').reindex(columns=[1,2])
        assert v.index.tolist()==list(range(1,n+1))
        m=v.mean(axis=1,skipna=False)
        complete=v.notna().all().all()
        def yes(b):return int(b) if complete else None
        records.append(dict(group=group,protocol=protocol,code=code,conformers=n,complete=complete,
              mean_first=m.iloc[0],mean_min=m.min(),mean_max=m.max(),ensemble_mean=m.mean(),
              first_gain=yes(m.iloc[0]>0),ensemble_gain=yes(m.mean()>0),
              min_gains=yes(m.min()>0),max_gains=yes(m.max()>0),gaining_conformers=yes((m>0).sum()),
              first_both_seeds_gain=yes((v.iloc[0]>0).all()),both_seeds_all_gain=yes((v>0).all().all()),
              both_seeds_all_loss=yes((v<0).all().all()),any_comparison_above005=yes((v>.005).any().any()),
              both_seeds_clash_down=yes((d.d_clashscore<0).all()),both_seeds_angles_up=yes((d.d_angle>0).all())))
    a=pd.DataFrame(records)
    assert len(a)==80 and a.complete.sum()==78
    a.to_csv(OUT/'conformer_targets.csv',index=False)
    rows=[]
    for subset,g in flags[flags.retained].groupby('subset'):
        for (group,protocol),t in a[a.code.isin(g.code)].groupby(['group','protocol']):
            q=t[t.complete]
            assert len(t)==len(g)
            rows.append(dict(subset=subset,group=group,protocol=protocol,eligible=len(t),complete=len(q),
                        **{k:int(q[k].sum()) for k in a.columns[9:] if k!='gaining_conformers'}))
    r=pd.DataFrame(rows)
    r.to_csv(OUT/'conformer_bounds.csv',index=False)
    print(r.query('protocol=="qrnas" and subset in ["family","all"]').to_string(index=False))
    print(a.query('protocol=="qrnas" and conformers>1')[['group','code','mean_first','mean_min','mean_max','ensemble_mean','gaining_conformers']].to_string(index=False))
if __name__=='__main__':analyse()

