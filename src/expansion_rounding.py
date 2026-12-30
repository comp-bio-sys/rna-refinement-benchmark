"""Coordinate serialization sensitivity for the new panel, including all controls."""
from qrstd3_rounding import jitter
from pathlib import Path
import os
second=os.environ.get('RNA_STUDY_SEED')=='2'
import numpy as np,pandas as pd
import measure
base=Path('results/seed2' if second else 'results/expanded')
def run():
    data=pd.concat([pd.read_csv(base/(prefix+'paired.csv')) for prefix in ('','controls_')])
    seed=913773
    rng=np.random.default_rng(seed)
    rows=[]
    for target,g in data.groupby('target'):
        ref=measure.Reference(base/'data/references'/(target+'.pdb'),False)
        for mid,p in g.groupby('id'):
            b,nb=jitter(ref,base/'data/models'/(mid+'.pdb'),rng)
            for rec in p.sort_values('protocol').itertuples():
                a,na=jitter(ref,base/'results'/rec.protocol/(mid+'.pdb'),rng)
                dif=a-b;d=dif[1:]
                assert abs(dif[0]-rec.d_lddt)<1e-12
                rows.append(dict(group=rec.group,id=mid,target=target,protocol=rec.protocol,seed=seed,draws=len(d),nominal=dif[0],
                   near_before=nb,near_after=na,min_delta=d.min(),max_delta=d.max(),
                   positive=(d>0).sum(),negative=(d<0).sum(),tied=(d==0).sum(),any_sign_change=bool((np.sign(d)!=np.sign(dif[0])).any()),
                   any_reversal=bool((d*dif[0]<0).any()),max_abs_shift=np.abs(d-dif[0]).max()))
    df=pd.DataFrame(rows)
    df.to_csv(base/'rounding.csv',index=False)
    print(df.groupby(['protocol','group'])[['any_sign_change','any_reversal']].sum().to_string())
if __name__=='__main__':run()
