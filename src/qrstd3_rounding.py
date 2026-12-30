"""64-draw serialization diagnostic, with the same input atom and distance masks as v2."""
from qrstd3_score import ROOT,WORK,FOLDER,np,pd,m,save
from pathlib import Path
import os
def jitter(ref,path,rng,draws=64):
    seq,keys,x=m.coords(path)
    assert seq==ref.seq and keys==ref.keys
    gap=np.abs(m.norm(x[ref.i]-x[ref.j])-ref.d)
    threshold=(.5,1.,2.,4.)
    total=sum(np.count_nonzero(gap<c) for c in threshold)
    ii=np.flatnonzero(np.logical_or.reduce([np.abs(gap-c)<=.001*np.sqrt(3)+1e-10 for c in threshold]))
    ix,inv=np.unique(np.r_[ref.i[ii],ref.j[ii]],return_inverse=True)
    cloud=x[ix]+rng.uniform(-.0005,.0005,(draws,len(ix),3))
    u,v=np.split(inv,2)
    gap2=np.abs(np.linalg.norm(cloud[:,u,:]-cloud[:,v,:],axis=-1)-ref.d[ii])
    steps=sum((gap2<c).sum(1)-(gap[ii]<c).sum() for c in threshold)
    x[ix]=cloud[0]
    assert round(ref.score(x,False)*4*len(gap))==total+steps[0]
    return np.r_[total,total+steps]/(4*len(gap)),len(ii)
def run():
    os.chdir(ROOT)
    seed=928317
    rng=np.random.default_rng(seed)
    q=pd.read_csv(FOLDER/'paired.csv')
    paths=pd.read_csv(FOLDER/'runs.csv').set_index('model_id').source_pdb.to_dict()
    rows=[]
    for target,g in q.groupby('target'):
        ref=m.Reference(ROOT/'data/references'/(target+'.pdb'),False)
        for t in g.sort_values('id').itertuples():
            mid=t.id
            b,nb=jitter(ref,'data/models/'+mid+'.pdb',rng)
            a,na=jitter(ref,paths[mid],rng)
            dif=a-b;d=dif[1:]
            assert abs(dif[0]-t.d_lddt)<1e-12
            rows.append(dict(protocol='standard',id=mid,target=target,subset=t.subset,seed=seed,draws=len(d),nominal=dif[0],
                   near_threshold_before=nb,near_threshold_after=na,min_delta=d.min(),max_delta=d.max(),
                   positive=(d>0).sum(),negative=(d<0).sum(),tied=(d==0).sum(),different_sign=(np.sign(d)!=np.sign(dif[0])).sum(),
                   opposite_sign=(d*dif[0]<0).sum(),max_abs_shift=np.abs(d-dif[0]).max()))
    df=pd.DataFrame(rows)
    save(df,'coordinate_sensitivity')
    print('Any sign difference',sum(df.different_sign>0),'any reversal',sum(df.opposite_sign>0),
          'strictly robust gains',sum(df.positive==64),'robust losses',sum(df.negative==64),'maximum shift',df.max_abs_shift.max())
if __name__=='__main__':run()
