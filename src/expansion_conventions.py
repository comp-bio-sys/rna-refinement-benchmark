"""Separate changes from atom symmetry, rounding and stereochemical screening on the new RNAs."""
from revision_figures import np,pd,plt,Line2D,ink,mid,teal,blue,orange,grid,save
from pathlib import Path
import sys
out=Path('results/expanded')
def main(partial=False):
    key=['protocol','group','target','seed']
    ordered=['primary_lddt','ost_fixed','ost_symmetry','ost_symmetry_rounded','rnadvisor_lddt']
    p=pd.concat([pd.read_csv(Path('results',folder,'paired.csv')) for folder in ('rnexpand','rnseed2')],ignore_index=True)
    p=p[p.group.isin(['full','portable'])].sort_values(key)
    assert not p.duplicated(key).any()
    # Implementations can differ near distance thresholds. Count every reclassification.
    assert p[['delta_'+k for k in ordered]].notna().all().all()
    print('Maximum fixed-label implementation discrepancy',np.max(np.abs(p.delta_primary_lddt-p.delta_ost_fixed)))
    print('Fixed-label direction changes',sum(np.sign(p.delta_primary_lddt)!=np.sign(p.delta_ost_fixed)))
    keep=p[['id']+key+['delta_'+k for k in ordered]].copy()
    keep['screening_increment']=keep.delta_rnadvisor_lddt-keep.delta_ost_symmetry_rounded
    keep['rounding_increment']=keep.delta_ost_symmetry_rounded-keep.delta_ost_symmetry
    keep['symmetry_increment']=keep.delta_ost_symmetry-keep.delta_ost_fixed
    assert np.allclose(keep.delta_rnadvisor_lddt-keep.delta_ost_fixed,keep.screening_increment+keep.rounding_increment+keep.symmetry_increment)
    transitions=[]
    for (pr,seed),g in keep.groupby(['protocol','seed']):
        for group,x in [('both',g),*g.groupby('group')]:
            for old,new in zip(ordered,ordered[1:]):
                left=x['delta_'+old];right=x['delta_'+new]
                d=dict(protocol=pr,seed=seed,group=group,initial=old,final=new,n=len(x),
                     targets=x.target.nunique(),initial_gains=sum(left>0),final_gains=sum(right>0),median_increment=(right-left).median())
                for label,a in zip(['loss','tie','gain'],[-1,0,1]):
                    for label2,b in zip(['loss','tie','gain'],[-1,0,1]):
                        d[label+'_to_'+label2]=int(((np.sign(left)==a)&(np.sign(right)==b)).sum())
                transitions.append(d)
    events=pd.DataFrame(transitions)
    print(events.query("group=='both' and protocol=='qrnas' and final=='rnadvisor_lddt'").to_string(index=False))
    q=keep[keep.protocol=='qrnas']
    ready=q.groupby('target').size()
    if not partial:assert len(q)==40 and len(ready)==10 and ready.eq(4).all()
    pairs=q.groupby(['group','target']).filter(lambda d:len(d)==2)
    if pairs.empty:return
    stats=[]
    for g,d in pairs.groupby('group'):
        for label in ['delta_primary_lddt','delta_ost_symmetry_rounded','delta_rnadvisor_lddt','screening_increment']:
            v=d.groupby('target')[label].mean().sort_index()
            x=v.to_numpy();lo,hi=np.quantile(np.random.default_rng(59130).choice(x,size=(10000,len(v))).mean(axis=1),[.025,.975])
            stats.append(dict(group=g,metric=label,targets=len(v),gain=sum(x>0),tie=sum(x==0),loss=sum(x<0),mean=v.mean(),median=v.median(),
                lower=lo,upper=hi,minimum=x.min(),maximum=x.max()))
    if not partial:
        keep.to_csv(out/'convention_by_run.csv',index=False)
        events.to_csv(out/'convention_transitions.csv',index=False)
        pd.DataFrame(stats).to_csv(out/'convention_by_target.csv',index=False)
    t=pd.read_csv('data/expansion/targets.csv').code.to_list()
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.8))
    fig.subplots_adjust(left=.12,right=.99,top=.88,bottom=.22,wspace=.2)
    for ax,label,title in zip(axes,['delta_primary_lddt','delta_rnadvisor_lddt'],['A   Fixed labels, no screening','B   Default RNAdvisor score']):
        ax.axvline(0,color=ink,lw=.8,zorder=-2)
        for i,k in enumerate(t):
            if i%2==0:ax.axhspan(i-.5,i+.5,color='#eff3f5',lw=0,zorder=-4)
            for g,col,off in [('full',blue,-.17),('portable',orange,.17)]:
                y=i+off
                v=q.loc[(q.group==g)&(q.target=='X_'+k)].sort_values('seed')[label].to_numpy()*1000
                if not partial:assert len(v)==2
                if not len(v):continue
                ax.plot(v,[y]*len(v),color=col,lw=1.05,alpha=.83,solid_capstyle='round')
                for j,u in enumerate(v):
                    ax.scatter(u,y,color=col,s=17,edgecolors='white',linewidths=.35,marker=('o','^')[j],zorder=3)
        ax.set_yticks(range(10),labels=t if ax is axes[0] else ['']*10)
        ax.set_ylim(9.6,-.6)
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
        ax.set_title(title,loc='left',fontweight='bold',pad=8,fontsize=9.4)
        ax.set_xlabel('Change in score (×10⁻³)',labelpad=4)
        ax.margins(x=.08)
        ax.xaxis.set_major_locator(plt.MaxNLocator(6))
    handles=[Line2D([],[],color=c,lw=2,label=l) for c,l in [(blue,'Boltz-2 float32'),(orange,'Chai-1 CPU')]]
    handles.extend(Line2D([],[],color=mid,marker=m,linestyle='None',markersize=4.2,label=l) for m,l in [('o','Seed 1'),('^','Seed 2')])
    fig.legend(handles=handles,ncol=4,loc='lower center',frameon=False,bbox_to_anchor=(.52,-.003),fontsize=8.1)
    if not partial:save(fig,'Fig9_scoring')
    else:fig.savefig('work/expand/scorer_preview.png',dpi=123,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main('--partial' in sys.argv)
