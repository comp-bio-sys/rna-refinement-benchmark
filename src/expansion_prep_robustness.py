"""Retain every diagnostic. Test whether near-coincident atoms explain solvent effects."""
from pathlib import Path
import numpy as np,pandas as pd
from revision_figures import plt,Line2D,ink,mid,teal,blue,orange,grid,save
from matplotlib.ticker import FixedLocator
base=Path('results/rescue')
def main():
    q=pd.read_csv(base/'hydrogen_audit.csv')
    v=q[q.seed==120126].set_index('id')
    other=q[q.seed==4817].set_index('id')
    s=pd.read_csv(base/'scored.csv')
    w=s[(s.setting=='geometry_H') & (s.stage=='openmm')].set_index('id')
    assert set(v.index)==set(other.index)
    panels=pd.read_csv('results/expanded/four_settings.csv')
    original=panels[panels.protocol=='vacuum'].set_index('id')
    obc=panels[panels.protocol=='obc2'].set_index('id')
    assert set(original.index)==set(obc.index)
    rows=[]
    for f,idx in [('all',original.index),('no_overlap01',original.index[v.loc[original.index].distance_A>=.1]),
                  ('no_overlap05',original.index[v.loc[original.index].distance_A>=.5]),
                  ('with_overlap01',original.index[v.loc[original.index].distance_A<.1])]:
        z=original.loc[idx];o=obc.loc[idx];a=w.reindex(idx);b=z.block
        for label,g in [('vacuum',z),('obc2',o),('geometry_H_vacuum',a)]:
            use=g.d_lddt.notna()
            rows.append(dict(subset=f,condition=label,attempts=len(idx),n=use.sum(),blocks=b[use].nunique(),lddt_gain=sum(g.d_lddt>0),lddt_loss=sum(g.d_lddt<0),lddt_tie=sum(g.d_lddt==0),
                clash_gain=sum(g.d_clashscore<0),rmsd_gain=sum(g.d_rmsd<0),inf_gain=sum(g.d_inf>0),lddt_median=g.d_lddt.median(),lddt_mean=g.d_lddt.mean()))
        for label,x in [('obc2_minus_vacuum',o.d_lddt-z.d_lddt),('geometry_H_minus_original_vacuum',a.d_lddt-z.d_lddt)]:
            p=x.dropna().groupby(b).agg(['sum','size'])
            weights=np.random.default_rng(59130).multinomial(len(p),np.ones(len(p))/len(p),10000)
            avg=(weights@p['sum'])/(weights@p['size'])
            lo,hi=np.quantile(avg,[.025,.975])
            rows.append(dict(subset=f,condition=label,attempts=len(x),n=x.count(),blocks=len(p),lddt_median=x.median(),lddt_mean=x.mean(),lddt_lo=lo,lddt_hi=hi))
    stats=pd.DataFrame(rows)
    stats.to_csv(base/'sensitivity.csv',index=False)
    print(stats.query("subset in ('all','no_overlap01')").round(6).to_string(index=False))
    vv=v.assign(below01=v.distance_A<.1,below05=v.distance_A<.5,ho2=v.closest_a.str.endswith("/HO2'")|v.closest_b.str.endswith("/HO2'"))
    records=[]
    for name,p in [('all',vv),*vv.groupby('pool')]:
        for label,t in [('all',p),*p.groupby('original_vacuum')]:
            z=w.reindex(t.index)
            records.append(dict(population=name,outcome=label,n=len(t),below01=t.below01.sum(),below05=t.below05.sum(),HO2_below01=sum(t.below01&t.ho2),min_A=t.distance_A.min(),
                alternative_seed_below01=sum(other.loc[t.index].distance_A<.1),control_observed=z.d_lddt.count(),control_min=z.min_atom_A.min(),control_below01=sum(z.min_atom_A<.1),control_moved=sum(z.status=='moved')))
    proc=pd.DataFrame(records);proc.to_csv(base/'hydrogen_summary.csv',index=False)
    print(proc.query("population=='all'").round(6).to_string(index=False))
    fig,(a,c)=plt.subplots(1,2,figsize=(7.10,2.60),gridspec_kw={'wspace':.31,'width_ratios':[1.27,1]})
    for j,(name,marker,col) in enumerate([('moved','o',blue),('stationary','D','#886291'),('failed','X',orange)]):
        z=v[v.original_vacuum==name].sort_index()
        yl=j+np.random.default_rng(42).uniform(-.18,.18,len(z))
        a.scatter(z.distance_A,yl,s=13 if not j else 26,color=col,linewidth=.35,marker=marker,edgecolor='white',alpha=.68 if not j else 1)
    z=w.reindex(v.index).dropna(subset=['min_atom_A']).sort_index()
    a.scatter(z.min_atom_A,3+np.random.default_rng(43).uniform(-.18,.18,len(z)),s=13,color=teal,linewidth=.3,edgecolor='white',alpha=.65)
    a.set_xscale('log')
    a.set_xlim(1e-6,2)
    a.xaxis.set_major_locator(FixedLocator([1e-6,1e-4,1e-2,1]))
    a.set_ylim(3.47,-.5)
    a.set_yticks(range(4),['Moved','Stationary','Failed','Control'])
    a.axvline(.1,ls='--',lw=.8,color=mid);a.axhline(2.5,lw=.6,c=grid)
    a.set_title('A   Closest atoms after H placement',fontweight='bold',loc='left',pad=10,fontsize=9)
    a.set_xlabel('Minimum separation (Å)',labelpad=5)
    c.set_title('B   Sensitivity of vacuum ΔlDDT',fontweight='bold',loc='left',pad=10,fontsize=9)
    un=original.index.intersection(w.index)
    x=original.loc[un].d_lddt;y=w.loc[un].d_lddt
    lo=min(x.min(),y.min())-.002;hi=max(x.max(),y.max())+.002
    c.plot([lo,hi],[lo,hi],lw=1,c=mid,ls='--')
    for ax in [c.axvline,c.axhline]:ax(0,color=grid,lw=.8,zorder=-2)
    flag=v.loc[un].distance_A<.1
    for cond,color,m,size in [(~flag,blue,'o',12),(flag,orange,'^',24)]:
        c.scatter(x[cond],y[cond],s=size,marker=m,color=color,alpha=.8,edgecolor='white',linewidth=.3)
    c.set_xlabel('Original preparation');c.set_ylabel('Control preparation')
    c.set_xlim(lo,hi);c.set_ylim(lo,hi)
    c.set_xticks([-.04,-.02,0]);c.set_yticks([-.04,-.02,0])
    c.set_aspect('equal',adjustable='box')
    save(fig,'FigS3_hydrogen')
if __name__=='__main__':main()
