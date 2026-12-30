"""Mask the ends and the unusual annotated sites. These checks do not change the optimized coordinates."""
from coordinate_replication import contacts,pdb,square,count
from study5 import ROOT,read,sha
from pathlib import Path
import numpy as np,pandas as pd
O=ROOT/'results/review5'
def run():
    output=[]
    refs=read(ROOT/'results/select5/copies/instances.csv')
    allsets={}
    for s in ('s1','s2'):
        base=ROOT/'results'/('run5'+s)
        for prefix in ('','controls_'):
            for r in read(base/(prefix+'paired.csv')):
                allsets.setdefault(r['reference_id'],[]).append((base,r))
    assert set(allsets)==set(x['code'] for x in refs)
    for ref in refs:
        c=ref['code']
        h,sites,xyz=pdb(ROOT/ref['reference_path']);assert h==ref['sha256']
        i,j,a,sep,no=contacts(sites,xyz)
        pos=np.asarray([int(x[10:14]) for x in sites])
        n=int(pos.max());assert pos.min()==1 and int(ref['length'])==n
        special={'8HZE':{1},'9HRF':{44},'9EBV':{1,80}}.get(c,set())
        for base,r in allsets[c]:
            k=r['id'];p=r['protocol']
            b0,l0,x=pdb(base/'data/models'/(k+'.pdb'))
            b1,l1,y=pdb(base/'results'/p/(k+'.pdb'))
            assert l0==l1==sites
            bef=count(a,square(x[i]-x[j]));aft=count(a,square(y[i]-y[j]))
            for label,remove in [('unchanged',set()),('flagged_sites',special),('two_each_end',{1,2,n-1,n}),('joint',{1,2,n-1,n}|special)]:
                keep=~np.isin(pos,list(remove));valid=keep[i]&keep[j]
                assert valid.any()
                before=int(bef[valid].sum())/(4*valid.sum());after=int(aft[valid].sum())/(4*valid.sum())
                if label=='unchanged' and ref['role']=='locked':
                    assert abs(before-float(r['b_lddt']))<1e-12 and abs(after-float(r['a_lddt']))<1e-12
                output.append(dict(code=c,copy=ref['copy_id'],role=ref['role'],mask=label,omitted=' '.join(map(str,sorted(remove))),
                    predictor=r['group'],seed=int(r['seed']),protocol=p,id=k,contacts=valid.sum(),retained=valid.mean(),
                    before=before,after=after,delta=after-before))
    df=pd.DataFrame(output)
    columns=['code','copy','role','mask','predictor','protocol']
    assert not df.duplicated(columns+['seed']).any()
    avg=df.groupby(columns).agg(seeds=('seed','size'),mean_change=('delta','mean'),retained=('retained','mean')).reset_index()
    avg=avg[avg.seeds==2].copy()
    assert set(avg.seeds)=={2}
    spans=avg.groupby(['code','predictor','protocol']).mean_change.agg(['min','max','size']).reset_index()
    spans['flip']=(spans['min']<-1e-12)&(spans['max']>1e-12)
    for suffix,data in [('pairs',df),('targets',avg),('spans',spans)]:
        data.to_csv(O/f'mask_{suffix}.csv',index=False,float_format='%.13g')
    print(spans[spans.protocol=='qrnas'].to_string(index=False))
if __name__=='__main__':run()
