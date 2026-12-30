"""Figures for the four-setting comparison and new replication targets."""
from revision_figures import np,pd,plt,Line2D,MaxNLocator,ink,mid,teal,blue,orange,grid,save
from pathlib import Path
from matplotlib.ticker import FuncFormatter
out=Path('results/expanded')
plum='#754a83'
def clean(a,head,ymax,ylabel=None):
    a.set_title(head,loc='left',pad=10,fontsize=9.6,fontweight='bold',color=ink)
    a.set_ylim(ymax-.42,-.58)
    a.spines['left'].set_visible(False)
    a.spines['bottom'].set_color('#a0b0b9')
    a.tick_params(axis='y',length=0,pad=4,labelsize=8.5,labelcolor=ink)
    if ylabel:a.set_yticks(range(ymax),ylabel)
    else:a.set_yticks(range(ymax),['']*ymax)
    a.xaxis.set_major_locator(MaxNLocator(4,steps=[1,2,2.5,5,10]))
    a.set_axisbelow(True)
    for i in range(ymax):
        if i%2==0:a.axhspan(i-.48,i+.48,color='#eff4f6',lw=0,zorder=-2)
    a.axvline(0,color='#899ca9',lw=.8,ls='--',zorder=-1)
def four():
    dataset=pd.read_csv(out/'four_settings.csv')
    names=['standard','qrnas','vacuum','obc2']
    labels=['Standard','Accelerated','Vacuum','OBC2']
    colors=[blue,orange,plum,teal]
    fig,ax=plt.subplots(1,3,figsize=(7.28,2.2),gridspec_kw={'wspace':.23})
    for j,(a,k,lab) in enumerate(zip(ax,['shift','d_mae','d_lddt'],['A   Shift (Å)','B   Δangle MAE (°)','C   ΔlDDT'])):
        clean(a,lab,4,labels if j==0 else None)
        for i,pr in enumerate(names):
            g=dataset[dataset.protocol==pr]
            x=g.groupby('block')[k].median().sort_index()
            assert len(x)==16
            off=np.random.default_rng(3900+i).permutation(np.linspace(-.24,.24,16))
            a.scatter(x,i+off,s=11,facecolor=colors[i],edgecolor='white',linewidth=.25,alpha=.72)
            a.scatter(g[k].median(),i,marker='D',s=27,color=ink,edgecolor='white',linewidth=.55,zorder=3)
        a.margins(x=.085)
        if j==0:a.set_xlim(-.025,None)
    leg=[Line2D([],[],marker=m,ls='',color=c,markersize=z,label=l) for m,c,z,l in [('o',mid,4,'Median within a related-target block'),('D',ink,5,'Median across the 150 predictions')]]
    fig.legend(handles=leg,ncol=2,loc='lower center',bbox_to_anchor=(.5,-.17),frameon=False,fontsize=8.4)
    save(fig,'Fig7_settings')
def targets():
    d=pd.read_csv(out/'qrnas_by_target.csv')
    t=pd.read_csv('data/expansion/targets.csv')
    codes=t.code.tolist(); y=[code+(' *' if code in ['9JA7','9MFH'] else '') for code in codes]
    fig,axes=plt.subplots(1,3,figsize=(7.32,3.38),gridspec_kw={'wspace':.21})
    legend=[]
    for j,(a,k,lab) in enumerate(zip(axes,['b_bond','d_angle','d_lddt'],['A   Initial bond (%)','B   Δangle (pp)','C   ΔlDDT'])):
        clean(a,lab,len(codes),y if not j else None)
        for i,c in enumerate(codes):
            r=d[d.reference_id==c].set_index('group')
            if {'full','mixed'}<=set(r.index):a.plot([r.loc['full',k],r.loc['mixed',k]],[i-.11,i-.11],lw=.95,color='#8da6b6',zorder=.75)
        for g,label,marker,color,delta in [('full','Boltz-2 float32','o',blue,-.11),('mixed','Boltz-2 mixed','s',orange,-.11),('portable','Chai-1 CPU','^',teal,.18)]:
            v=d[d.group==g].set_index('reference_id').reindex(codes)
            a.scatter(v[k],np.arange(len(v))+delta,s=23,marker=marker,color=color,edgecolor='white',lw=.48,zorder=3)
            if not j:legend.append(Line2D([],[],marker=marker,ls='',color=color,markersize=5,label=label))
        a.margins(x=.08)
        if j==2:
            a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:'0' if abs(x)<1e-8 else f'{x:.2f}'.replace('-','−')))
    fig.legend(handles=legend,ncol=3,loc='lower center',bbox_to_anchor=(.5,-.10),frameon=False,fontsize=8.8)
    save(fig,'Fig8_replication')
if __name__=='__main__':four();targets()
