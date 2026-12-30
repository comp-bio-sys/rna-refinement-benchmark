"""Burden of new and resolved site-level defects. Never count them as independent observations."""
from study5 import ROOT,PRIOR
import pandas as pd,numpy as np,sys
R=ROOT/'results';O=R/'review5'
def read(p):return pd.read_csv(R/(p+'.csv'))
def tall(d,panel,protocol,group):
    for m in ['bond','angle','suite','pucker']:
        n=d[m+'_n'].astype(int)
        old=np.rint(d['b_'+m]*n/100).astype(int);new=np.rint(d['a_'+m]*n/100).astype(int)
        fixed=d[m+'_fixed'].astype(int);added=d[m+'_introduced'].astype(int)
        assert ((n>0)&(old>=fixed)&(new>=added)&(old+added<=n)).all()
        assert (new-old==added-fixed).all()
        yield dict(panel=panel,protocol=protocol,group=group,measure=m,models=len(d),sites=n.sum(),initial=old.sum(),final=new.sum(),
                   resolved=fixed.sum(),new=added.sum(),persistent=(old-fixed).sum(),clear=(n-old-added).sum(),
                   only_resolved=((fixed>0)&(added==0)).sum(),only_new=((added>0)&(fixed==0)).sum(),
                   both=((added>0)&(fixed>0)).sum(),net_better=(fixed>added).sum(),net_worse=(added>fixed).sum())
def main():
    rows=[];ids=set(read('expanded/four_settings').id)
    assert len(ids)==150
    for p in ['qrnas','openmm']:
        t=read('tables/paired_'+p);d=t[t.id.isin(ids)]
        assert set(d.id)==ids and len(d)==150
        rows.extend(tall(d,'challenge',p,'all'))
    if '--challenge' in sys.argv:
        print(pd.DataFrame(rows).to_string(index=False));return
    s=read('../data/extension5/strata');new=set(s[s.primary==1].code);pool=set(PRIOR)|new
    by=read('review5/by_seed')
    tags=[]
    for b in ['expanded','seed2','run5precision','run5s1','run5s2']:
        for prefix in ['','controls_']:tags.append(read(b+'/'+prefix+'matched'))
    v=by.merge(pd.concat(tags),on=['id','protocol'],validate='one_to_one')
    assert len(v)==len(by)
    for (p,g),u in v.groupby(['protocol','group']):
        panels=[('precision5',set(PRIOR))] if g=='mixed' else [('new4',new),('pooled9',pool),('all15',set(v.code))]
        for label,cs in panels:
            x=u[u.code.isin(cs)]
            x=x[x.code.isin(x.groupby('code').size().loc[lambda z:z==2].index)]
            if len(x):rows.extend(tall(x,label,p,g))
    pd.DataFrame(rows).to_csv(O/'site_changes.csv',index=False)
if __name__=='__main__':main()
