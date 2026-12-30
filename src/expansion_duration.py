"""Length-of-run diagnostic. All times and energies are reported, not convergence criteria."""
import json,re,gzip
from pathlib import Path
import numpy as np,pandas as pd
from validation_pairs import flags
from validation_local_geometry import xyz,geometry
root=Path('results/qrstd3')
def source(steps):
    d=root/str(steps)
    with gzip.open(d/'source_masks.jsonl.gz','rt') as h:m={(v['id'],v['stage']):v for v in map(json.loads,h)}
    with gzip.open(d/'run_traces.jsonl.gz','rt') as h:t={v['id']:v['energies'] for v in map(json.loads,h)}
    return pd.read_csv(d/'paired.csv').set_index('id'),m,t
def main():
    a,u,b=source(50);c,v,d=source(500)
    assert set(a.index)==set(c.index)==set(b)==set(d)
    long=pd.read_csv('results/tables/paired_qrnas_long.csv').set_index('id')
    rows=[]
    for mid in sorted(b):
        target=a.loc[mid,'target'];assert target==c.loc[mid,'target']
        assert u[mid,'before']['sha256']==v[mid,'before']['sha256']
        assert b[mid]==d[mid][:50],mid
        y=d[mid]
        row=dict(id=mid,target=target,block=a.loc[mid,'block'],subset=a.loc[mid,'subset'],e1=y[0],e50=y[49],e500=y[-1],
                 drop_last50=y[449]-y[-1],prefix_50=True)
        if mid in long.index:
            text=Path('work/qrnas/qrnas_long',mid+'.log').read_text(errors='replace')
            t=[float(z) for z in re.findall(r'Performing minimization step: \d+\. Total energy = (\S+) kcal/mol',text)]
            assert len(t)==5000 and t[:500]==y
            row.update(e5000=t[-1],drop_last500=t[4499]-t[-1],prefix_500=True)
        sel=[u[mid,'before'],u[mid,'standard'],v[mid,'standard'],u[target,'references']]
        assert len({g['common']['atom_map_sha256'] for g in sel})==1
        sites=[flags(g,'angle') for g in sel]
        same=sorted(set.intersection(*(set(g) for g in sites)))
        codes=np.asarray(same,np.int64);ix=np.column_stack([(codes>>j)&65535 for j in (32,16,0)])-1
        vals=[geometry(xyz(Path(g['source_pdb']))[1],ix) for g in sel]
        errs=[np.abs(z-vals[-1]).mean() for z in vals[:3]]
        rates=[100*sum(q[j] for j in same)/len(same) for q in sites[:3]]
        row.update(common_angles=len(same),mae50=errs[1]-errs[0],mae500=errs[2]-errs[0],mae_late=errs[2]-errs[1],
                   angle50=rates[1]-rates[0],angle500=rates[2]-rates[0],angle_late=rates[2]-rates[1])
        for k in ('lddt','lddt_far','clashscore','rmsd','inf'):
            r=a.loc[mid,'d_'+k];s=c.loc[mid,'d_'+k]
            assert abs(a.loc[mid,'b_'+k]-c.loc[mid,'b_'+k])<1e-10
            row.update({k+'50':r,k+'500':s,k+'_late':s-r})
        for k in ['rms_shift_A','seconds']:
            row[k+'50']=a.loc[mid,k];row[k+'500']=c.loc[mid,k]
        rows.append(row)
    p=pd.DataFrame(rows)
    assert p.prefix_500.count()==6 and len(p)==150
    p.to_csv(root/'duration.csv',index=False)
    stats=[]
    for group,z in [('all',p),*p.groupby('subset')]:
        blocks=sorted(z.block.unique())
        n=len(blocks)
        w=np.random.default_rng(59130).multinomial(n,[1/n]*n,10000)
        for k in ['angle_late','mae_late','clashscore_late','lddt_late','rmsd_late','inf_late','drop_last50']:
            a=z.groupby('block')[k].agg(['sum','count']).loc[blocks]
            v=(w@a['sum'].values)/(w@a['count'].values)
            lo,hi=np.quantile(v,[.025,.975])
            stats.append(dict(sample=group,metric=k,n=len(z),positive=(z[k]>0).sum(),negative=(z[k]<0).sum(),zero=(z[k]==0).sum(),
                              mean=z[k].mean(),median=z[k].median(),ci_low=lo,ci_high=hi,blocks=n,bootstrap=10000,seed=59130))
    s=pd.DataFrame(stats);s.to_csv(root/'duration_summary.csv',index=False)
    print(s[s['sample']=='all'].round(6).to_string(index=False))
if __name__=='__main__':main()
