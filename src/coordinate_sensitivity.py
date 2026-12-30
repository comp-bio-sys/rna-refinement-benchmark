"""Stress-test the *sign* of delta lDDT within the PDB 0.001-Angstrom output quantum.
The reference coordinates and contact set stay fixed. For independent uniform perturbations
inside each model atom's rounding cube only distances within sqrt(3)*0.001 A of a scoring
threshold can cross it. This is a numerical diagnostic, not a physical uncertainty interval.
"""
from pathlib import Path
import numpy as np,pandas as pd
from measure import Reference,norm
from coords import coords
dest=Path('results/revision');dest.mkdir(exist_ok=True,parents=True)
seed=928317
draws=64
def stress(ref,path,rng):
    seq,keys,x=coords(path)
    assert seq==ref.seq and keys==ref.keys
    gap=np.abs(norm(x[ref.i]-x[ref.j])-ref.d)
    threshold=np.array([.5,1.,2.,4.])
    score=sum(np.count_nonzero(gap<c) for c in threshold)
    ii=np.flatnonzero(np.logical_or.reduce([np.abs(gap-c)<=.001*np.sqrt(3)+1e-10 for c in threshold]))
    dist=ref.d[ii]
    i,j=ref.i[ii],ref.j[ii]
    ix,inv=np.unique(np.r_[i,j],return_inverse=True)
    cloud=x[ix]+rng.uniform(-.0005,.0005,(draws,len(ix),3))
    u,v=np.split(inv,2)
    pert=np.abs(np.linalg.norm(cloud[:,u,:]-cloud[:,v,:],axis=-1)-dist)
    steps=sum((pert<c).sum(1)-(gap[ii]<c).sum() for c in threshold)
    if len(ix):
        full=x.copy();full[ix]=cloud[0]
        assert round(ref.score(full,False)*4*len(gap))==score+steps[0]
    return np.r_[score,score+steps]/(4*len(gap)),len(ii)
def run():
    rng=np.random.default_rng(seed)
    q=pd.read_csv('results/tables/paired_qrnas.csv').query('panel == True')
    op=pd.read_csv('results/tables/paired_openmm.csv').set_index('id')
    rows=[]
    for target,g in q.groupby('target'):
        ref=Reference('data/references/'+target+'.pdb',False)
        for t in g.sort_values('id').itertuples():
            mid=t.id
            b,nb=stress(ref,'data/models/'+mid+'.pdb',rng)
            for proto,var in [('qrnas',t.d_lddt),('openmm',op.at[mid,'d_lddt'])]:
                a,na=stress(ref,'results/'+proto+'/'+mid+'.pdb',rng)
                dif=a-b;d=dif[1:]
                assert abs(dif[0]-var)<1e-12
                rows.append(dict(protocol=proto,id=mid,target=target,seed=seed,draws=draws,nominal=dif[0],
                    near_threshold_before=nb,near_threshold_after=na,min_delta=d.min(),max_delta=d.max(),
                    positive=(d>0).sum(),negative=(d<0).sum(),tied=(d==0).sum(),different_sign=(np.sign(d)!=np.sign(dif[0])).sum(),
                    opposite_sign=(d*dif[0]<0).sum(),max_abs_shift=np.abs(d-dif[0]).max()))
    df=pd.DataFrame(rows)
    df.to_csv(dest/'coordinate_sensitivity.csv',index=False)
    for k,g in df.groupby('protocol'):
        print(k,'any sign difference',sum(g.different_sign>0),'any reversal',sum(g.opposite_sign>0),
            'strictly robust gains',sum(g.positive==draws),'robust losses',sum(g.negative==draws),'maximum shift',g.max_abs_shift.max())
if __name__=='__main__':run()
