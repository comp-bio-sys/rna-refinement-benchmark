"""Report each fresh run with its matched reference, archive counterpart and study role."""
import pandas as pd,numpy as np
from pathlib import Path
import analyze as an
from measure import rmsd
from coords import coords
dest=Path('results/revision')
def save(d,k):d.to_csv(dest/(k+'.csv'),index=False)
def association():
    q=an.load('qrnas');x=q[q.panel]
    rows=[]
    for label,d in [('QRNAS',x),('OpenMM',an.load('openmm')),('Modern',an.load('qrnas_modern'))]:
        for g in ['clash_gain','raw_gain']:
            gain=d.clash_gain if g=='clash_gain' else (d.d_n_clashes<0).astype(int)
            z=pd.DataFrame(dict(block=d.block,yes=gain*d.lddt_gain,yes_n=gain,no=(1-gain)*d.lddt_gain,no_n=1-gain))
            u=z.groupby('block').sum().values
            rng=np.random.default_rng(2206)
            a,b,c,e=(rng.multinomial(len(u),np.ones(len(u))/len(u),size=10000)@u).T
            ok=(b>0)&(e>0)
            diff=a[ok]/b[ok]-c[ok]/e[ok]
            lo,hi=np.percentile(diff,[2.5,97.5])
            rows.append(dict(protocol=label,exposure=g,n=len(d),blocks=len(u),yes=z.yes.sum(),yes_n=z.yes_n.sum(),no=z.no.sum(),no_n=z.no_n.sum(),diff=z.yes.sum()/z.yes_n.sum()-z.no.sum()/z.no_n.sum(),lo=lo,hi=hi,valid=ok.sum()))
    save(pd.DataFrame(rows),'conditional_gains')
    m=an.load('qrnas_modern')
    ld=m.pivot(index='target',columns='group',values='b_lddt')
    clash=m.pivot(index='target',columns='group',values='b_clashscore')
    s=pd.DataFrame(dict(boltz_lddt=ld['Boltz-2'],chai_lddt=ld['Chai-1'],boltz_clash=clash['Boltz-2'],chai_clash=clash['Chai-1'])).dropna()
    s['boltz_win']=.5+.5*np.sign(s.boltz_lddt-s.chai_lddt)
    s['clash_win']=.5-.5*np.sign((s.boltz_lddt-s.chai_lddt)*(s.boltz_clash-s.chai_clash))
    assert len(s)==27 and s.boltz_win.sum()==22 and s.clash_win.sum()==21
    save(s.reset_index(),'ranking_policy')
    print(pd.DataFrame(rows).round(5).to_string(index=False))
def local():
    f=Path('results/fresh')
    d=pd.read_csv(f/'paired.csv')
    a=pd.read_csv('results/tables/paired_qrnas_modern.csv').rename(columns={'group':'method'})
    assert not d.duplicated(['id','protocol']).any()
    geom=['bond','angle','suite','pucker','clashscore','n_clashes']
    acc=['lddt','lddt_far','rmsd','inf']
    outcomes=['d_'+m for m in geom+acc]+['angle_mae_change','ens_mean']
    meta=pd.read_csv(f/'screening.csv').query("status=='eligible'")
    s=pd.read_csv(f/'states.csv').query("stage=='before'").set_index('id')
    base=meta[['id','target','reference_id','group','method','seed','precision','length']].join(s[['bond_pct','angle_pct','suite_pct','pucker_pct','clashscore','lddt','rmsd','inf']],on='id',validate='one_to_one')
    base['bin']=pd.cut(base.length,bins=[0,49,69,120],labels=['25–49','50–69','70–120'])
    save(base,'fresh_baseline')
    by=['group','method','protocol']
    simple=[]
    for key,g in d.groupby(by):
        for k in outcomes:
            z=g[k].dropna()
            signs=-z if k in ['d_'+j for j in geom]+['angle_mae_change','d_rmsd'] else z
            simple.append(dict(**dict(zip(by,key)),metric=k,runs=len(g),targets=g.target.nunique(),n=len(z),
                better=(signs>0).sum(),worse=(signs<0).sum(),tied=(signs==0).sum(),median=z.median(),low=z.min(),high=z.max()))
    save(pd.DataFrame(simple),'fresh_outcomes')
    labels=['b_'+m for m in geom+acc]+['d_'+m for m in geom+acc]
    q=d[d.protocol=='qrnas'].copy()
    match=q.merge(a[['reference_id','method']+labels],on=['reference_id','method'],how='left',suffixes=['','_archive'],validate='many_to_one')
    save(match,'fresh_and_archived')
    pred=q[(q.method=='Boltz-2')&(q.group!='older')]
    joined=[]
    for (code,seed),g in pred.groupby(['reference_id','seed']):
        byp=g.set_index('precision')
        if 'bf16-mixed' not in byp.index:continue
        mixed=byp.loc['bf16-mixed']
        for k in ('32-true','sampling-fp32'):
            if k not in byp.index:continue
            y=byp.loc[k]
            seq,keys,x=coords(f/'data/models'/(mixed.id+'.pdb'))
            seq2,keys2,b=coords(f/'data/models'/(y.id+'.pdb'));assert seq==seq2 and keys==keys2
            row=dict(reference_id=code,seed=seed,control=k,mixed_id=mixed.id,control_id=y.id,rmsd_inputs=rmsd(x,b))
            for col in labels+['angle_mae_change','ens_min','ens_max','ens_mean','rmsd_to_archive_A']:
                row['mixed_'+col]=mixed[col];row['control_'+col]=y[col];row['diff_'+col]=y[col]-mixed[col]
            joined.append(row)
    z=pd.DataFrame(joined)
    save(z,'precision_pairs')
    if len(z):
        means=z.groupby(['reference_id','control'])[[k for k in z.columns if k.startswith('diff_')]].mean().reset_index()
        save(means,'precision_by_target')
        print(z[['reference_id','seed','control','mixed_b_bond','control_b_bond','mixed_d_angle','control_d_angle','mixed_d_lddt','control_d_lddt','rmsd_inputs']].round(5).to_string(index=False))
    rot=pd.read_csv(dest/'rigid_control.csv')
    r=rot.groupby(['reference_id','mode']).agg(trials=('trial','size'),bonds=('n_bonds','first'),mean_abs_median=('mae_A','median'),mean_abs_mean=('mae_A','mean'),single_largest=('max_A','max'),median_frac_over_005=('beyond_005','median')).reset_index()
    save(r,'rigid_summary')
    assert len(rot)==768 and len(r)==12
    a=rot.pivot(index=['reference_id','trial'],columns='mode',values='mae_A')
    assert (a.bf16_cpu_guard==a.fp32).all() and (a.bf16_cuda_guard>a.fp32).all()
if __name__=='__main__':association();local()
