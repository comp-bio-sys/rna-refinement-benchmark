"""Audit which threshold belongs to which quantity, and retain every first traceback meeting either orientation."""
import pandas as pd
from study5 import ROOT,PRIOR
from select5_screen import cache
O=ROOT/'results/review5'
def screen():
    paths=ROOT/'data'
    meta=pd.concat([pd.read_csv(paths/n/'targets.csv') for n in ('expansion','extension5')],ignore_index=True)
    master=pd.read_csv(ROOT/'results/exposure4/rfam_tracebacks.csv.gz')
    assert len(master)==806610
    res=[];sensitivity=[]
    for r in meta.itertuples():
        c=r.code;n=len(r.sequence)
        f=master[master['query']==c].copy() if (master['query']==c).any() else pd.read_csv(ROOT/cache('rfam',r.sequence))
        f=f[f.ref_index>=0].copy()
        f=f[(5*f.paired>=4*n)&(5*f.matches>=4*f['columns'])].copy()
        f['locked']=10*f.matches>=9*f['columns']
        f['transposed']=10*f.paired>=9*n
        f['code']=c;f['length']=n
        res.append(f[['code','ref_index','length','matches','columns','paired','locked','transposed']])
        sensitivity.append(dict(code=c,original_prescreen_pass=c in PRIOR or c not in set(master['query']),
            locked=int(f.locked.sum()),transposed=int(f.transposed.sum()),relaxed=len(f)))
    t=pd.DataFrame(sensitivity);r=pd.concat(res,ignore_index=True)
    keep=t[t.original_prescreen_pass]
    assert len(keep)==10 and keep.locked.sum()==0
    assert set(keep[keep.transposed>0].code)=={'9EBV'}
    assert set(keep[keep.relaxed>0].code)=={'9EBV','8HZE','23JZ'}
    return t,r
if __name__=='__main__':
    O.mkdir(parents=True,exist_ok=True)
    t,r=screen()
    t.to_csv(O/'thresholds.csv',index=False)
    r.to_csv(O/'threshold_hits.csv',index=False)
    print(t.to_string(index=False))

