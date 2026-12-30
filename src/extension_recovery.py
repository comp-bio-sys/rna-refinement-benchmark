"""Record failed attempts explicitly. Rescore later attempts under a separate label."""
import sys, csv, os, hashlib
from pathlib import Path
import pandas as pd
import amber_minimize as am
from cohort import order
def run():
    d=pd.read_csv('data/cohort.csv')
    selected=[]
    for _,g in d.groupby('pool'):
        x=g.assign(o=g.id.map(order)).sort_values('o')
        x['round']=x.groupby('target').cumcount()
        ranks=x.sort_values(['round','o'])
        assert set(ranks.head(75).id)==set(g[g.panel].id)
        selected.extend(ranks.drop_duplicates('coord_hash').head(75).id)
    assert len(selected)==150 and d[d.id.isin(selected)].coord_hash.nunique()==150
    Path('data/unique150.txt').write_text('\n'.join(selected)+'\n')
    p=pd.read_csv('results/openmm_extension_runs.csv')
    assert set(p.id)==set(d[~d.panel].id)
    failed=p[p.status!='ok']
    Path('data/extension_success.txt').write_text(''.join(i+'\n' for i in p[p.status=='ok'].id))
    fresh=[]
    for mode in ('openmm_retry','openmm_repeat'):
        for dr in ('work','results'):Path(dr,mode).mkdir(parents=True,exist_ok=True)
        seed=4817 if mode=='openmm_retry' else 120126
        ids=failed.id if mode=='openmm_retry' else list(failed.id)+list(d[d.sensitivity].id)
        for mid in ids:
            row=am.one((mid,mode,seed));row['protocol']=mode;fresh.append(row)
            print(mid,seed,row['status'],flush=True)
        r=pd.DataFrame(fresh).query('protocol==@mode')
        r.to_csv('results/'+mode+'_runs.csv',index=False)
        Path('data/'+mode+'_success.txt').write_text(''.join(i+'\n' for i in r[r.status=='ok'].id))
if __name__=='__main__':run()
