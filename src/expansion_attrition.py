"""Record all failures, available pairs and worst-case bounds without filling missing values."""
import pandas as pd,numpy as np
from pathlib import Path
out=Path('results/expanded')
def read(d,f):return pd.read_csv(d/(f+'.csv'))
def main():
    alltab=[]
    for base in (out,Path('results/seed2')):
        log=pd.concat([read(base,k+'run_log') for k in ('','controls_')],ignore_index=True)
        p=pd.concat([read(base,k+'paired') for k in ('','controls_')],ignore_index=True)
        e=read(base,'screening').query("status=='eligible'")
        attempts=log.rename(columns={'stage':'protocol','seed':'hydrogen_seed'}).merge(e[['id','seed','group','reference_id']],on='id',validate='many_to_one')
        keep=['d_clashscore','d_lddt','d_rmsd','d_inf','d_angle','angle_mae_change']
        attempts=attempts.merge(p[['id','protocol']+keep],on=['id','protocol'],how='left',validate='one_to_one',indicator=True)
        assert (attempts._merge.eq('both')==attempts.status.eq('ok')).all()
        assert len(attempts)==len(e)*4-(e.group=='mixed').sum()
        if 'error' not in attempts:attempts['error']=''
        alltab.append(attempts[['id','reference_id','group','seed','protocol','hydrogen_seed','seconds','status','error','rms_shift_A']+keep])
    attempts=pd.concat(alltab,ignore_index=True)
    attempts.to_csv(out/'attempts.csv',index=False)
    assert attempts.loc[attempts.status!='ok','error'].notna().all()
    stats=[]
    for (i,g,k),z in attempts.groupby(['seed','group','protocol']):
        for m,s in zip(keep,[-1,1,-1,1,-1,-1]):
            v=z[m].dropna();hits=(v*s>0).sum()
            stats.append(dict(seed=i,group=g,protocol=k,metric=m,attempted=len(z),missing=len(z)-len(v),evaluable=len(v),gain=hits,
                 loss=(v*s<0).sum(),tie=(v==0).sum(),lo_all_attempts=hits/len(z),hi_all_attempts=(hits+len(z)-len(v))/len(z)))
    pd.DataFrame(stats).to_csv(out/'bounds.csv',index=False)
    print(attempts.groupby(['seed','protocol','status']).size())
if __name__=='__main__':main()
