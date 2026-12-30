"""Matched post-hoc comparison of all four settings on the 150-model challenge panel."""
from pathlib import Path
import numpy as np,pandas as pd
import json,gzip,hashlib
from validation_local_geometry import xyz,geometry
from validation_pairs import flags
root=Path('results')
out=root/'expanded'
def read(p):return pd.read_csv(root/(p+'.csv')).set_index('id')
def loadmask(mid,stage):
    rec=json.loads(Path('work/validation',stage,mid+'.json').read_text())
    rec['source_pdb']=str(root/stage/(mid+'.pdb'))
    return rec
def main():
    out.mkdir(exist_ok=True)
    tables={'qrnas':read('tables/paired_qrnas').query('panel==True'),'standard':read('qrstd3/50/paired'),
        'vacuum':read('tables/paired_openmm'),'obc2':pd.concat([read('revision/paired_openmm_obc'),read('revision/paired_openmm_obc_check')])}
    ids=sorted(tables['qrnas'].index)
    assert len(set(ids))==150 and all(sorted(t.index)==ids for t in tables.values())
    with gzip.open(root/'qrstd3/50/source_masks.jsonl.gz','rt') as f:raw={(r['stage'],r['id']):r for r in map(json.loads,f)}
    rows=[]
    for mid in ids:
        t=tables['qrnas'].loc[mid]
        recs={k:raw[k,mid] for k in ('before','qrnas','standard')}
        recs.update(vacuum=loadmask(mid,'openmm'),obc2=loadmask(mid,'openmm_obc' if Path('work/validation/openmm_obc',mid+'.json').is_file() else 'openmm_obc_check'),reference=raw['references',t.target])
        assert len({r['common']['atom_map_sha256'] for r in recs.values()})==1
        sites={k:flags(v,'angle') for k,v in recs.items()}
        grid=sorted(set.intersection(*(set(v) for v in sites.values())))
        codes=np.asarray(grid,np.int64)
        ix=np.column_stack([(codes>>j)&65535 for j in (32,16,0)])-1
        values={}
        for k,r in recs.items():
            f=Path(r['source_pdb']);assert hashlib.sha256(f.read_bytes()).hexdigest()==r['sha256']
            keys,x=xyz(f)
            assert hashlib.sha256(json.dumps(keys).encode()).hexdigest()==r['common']['atom_map_sha256']
            assert ix.min()>=0 and ix.max()<len(keys)
            values[k]=geometry(x,ix)
        err={k:np.abs(v-values['reference']).mean() for k,v in values.items()}
        rate={k:100.*sum(v[i] for i in grid)/len(grid) for k,v in sites.items()}
        for k,df in tables.items():
            r=df.loc[mid]
            assert t.target==r.target and r.b_sha256==recs['before']['sha256'] and r.a_sha256==recs[k]['sha256']
            assert all(abs(r['b_'+key]-t['b_'+key])<1e-10 for key in ['lddt','rmsd','clashscore','inf'])
            rr=dict(id=mid,block=t.block,target=t.target,protocol=k,common_angles=len(grid),angles_excluded=len(sites['before'])-len(grid),
                b_angle=rate['before'],a_angle=rate[k],d_angle=rate[k]-rate['before'],b_mae=err['before'],a_mae=err[k],d_mae=err[k]-err['before'],
                seconds=r.seconds,shift=r.rms_shift_A,**{v:r[v] for v in ['d_clashscore','d_lddt','d_rmsd','d_inf','d_lddt_far','d_bond','d_pucker','d_suite']})
            rows.append(rr)
    p=pd.DataFrame(rows)
    p.to_csv(out/'four_settings.csv',index=False)
    summ=[]
    for (pr,g) in p.groupby('protocol'):
        for name,sub in [('full',g),('exclude_stationary',g[g['shift']>=.001])]:
            gain=(sub.d_clashscore<0)&(sub.d_lddt>0)
            summ.append(dict(protocol=pr,sample=name,n=len(sub),blocks=sub.block.nunique(),clash_down=sum(sub.d_clashscore<0),lddt_up=sum(sub.d_lddt>0),
                both=sum(gain),rmsd_down=sum(sub.d_rmsd<0),inf_up=sum(sub.d_inf>0),inf_missing=sub.d_inf.isna().sum(),
                higher_angles=sum(sub.d_angle>0),mae_up=sum(sub.d_mae>0),mae_median=sub.d_mae.median(),mae_mean=sub.d_mae.mean(),
                shift_median=sub['shift'].median(),delta_median=sub.d_lddt.median(),time_median=sub.seconds.median(),
                plus005=sum(sub.d_lddt>.005),minus005=sum(sub.d_lddt<-.005),all_accuracy=sum((sub.d_lddt>0)&(sub.d_rmsd<0)&(sub.d_inf>0)),
                improved_more005_no_other_loss=sum((sub.d_lddt>.005)&(sub.d_rmsd<=0)&(sub.d_inf>=0)),all_four=sum(gain&(sub.d_rmsd<0)&(sub.d_inf>0))))
    s=pd.DataFrame(summ)
    s.to_csv(out/'four_summary.csv',index=False)
    print(s.query("sample=='full'").round(6).to_string(index=False))
    print('Mask loss at input',p.angles_excluded.max())
    intervals=[]
    rng=np.random.default_rng(59130)
    units=sorted(p.block.unique())
    assert len(units)==16
    w=rng.multinomial(len(units),np.ones(len(units))/len(units),10000)
    for first,second in [('qrnas','standard'),('obc2','vacuum')]:
        v=p[p.protocol==first].set_index('id').sort_index()
        u=p[p.protocol==second].set_index('id').sort_index()
        assert v.index.equals(u.index) and (v.block==u.block).all()
        def withderived(x):
            return x.assign(lddt_up=(x.d_lddt>0).astype(float),clash_down=(x.d_clashscore<0).astype(float))
        v,u=withderived(v),withderived(u)
        for k in ['d_clashscore','d_lddt','d_rmsd','d_inf','d_mae','d_angle','clash_down','lddt_up']:
            x=v[k]-u[k]
            d=x.groupby(v.block).agg(['sum','count']).loc[units]
            means=(w@d['sum'].values)/(w@d['count'].values)
            assert np.isfinite(means).all()
            lo,hi=np.quantile(means,[.025,.975])
            intervals.append(dict(first=first,second=second,metric=k,n=x.count(),mean=x.mean(),lo=lo,hi=hi,seed=59130,draws=len(means)))
    pd.DataFrame(intervals).to_csv(out/'four_contrasts.csv',index=False)
if __name__=='__main__':main()
