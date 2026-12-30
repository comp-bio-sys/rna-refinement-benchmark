"""Figures for the post hoc sensitivity analyses. Run after revision_analysis and fresh_study."""
from pathlib import Path
import os
os.environ['MPLCONFIGDIR']=str(Path('work/mpl').absolute())
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
out=Path('figures');out.mkdir(exist_ok=True)
ink='#152f43';mid='#466276';blue='#196e99';teal='#007c70';orange='#c04e22';gray='#ced8dd';grid='#dce4e8';gold='#bd7d19'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':mid,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.color':mid,'ytick.color':mid,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'xtick.major.size':2.8,'ytick.major.size':2.8,'pdf.fonttype':42,'svg.fonttype':'none'})
def title(a,letter,t):
    a.set_title(letter+'   '+t,loc='left',pad=10,fontsize=9.6,fontweight='bold',color=ink)
def save(fig,n):
    for t in ['png','pdf','svg']:fig.savefig(out/(n+'.'+t),dpi=365,bbox_inches='tight',pad_inches=.05,facecolor='white')
    plt.close(fig)
def sensitivity():
    f=pd.read_csv('results/curation/family_sensitivity.csv').set_index('sample')
    r=pd.read_csv('results/curation/reference_sensitivity.csv')
    cs=pd.read_csv('results/curation/crossed_clusters.csv').set_index('clustering').loc['source_cluster']
    pri=pd.read_csv('results/tables/uncertainty.csv').query("sample=='QRNAS'").set_index('metric')
    unique=pd.read_csv('results/revision/uncertainty.csv').query("sample=='unique QRNAS'").set_index('metric')
    def fmt(x,y):return (x['mean'],x.ci_low,x.ci_high,y['mean'],y.ci_low,y.ci_high)
    rows=[('Primary, 150',fmt(pri.loc['gap'],pri.loc['d_lddt'])),('Crossed clusters, 150',[cs.gap_pp/100,cs.gap_pp_l95/100,cs.gap_pp_u95/100,cs.delta_lddt,cs.delta_lddt_l95,cs.delta_lddt_u95]),('Unique inputs, 150',fmt(unique.loc['gap'],unique.loc['d_lddt']))]
    for label,analysis,metric in [('Deposited, 134','deposited','lddt'),('No OP1 or OP2, 134','deposited','lddt_noOP'),('Exact references, 46','exact_complete','lddt')]:
        x=r[(r.analysis==analysis)&(r.method=='qrnas')&(r.metric==metric)].iloc[0]
        rows.append((label,[x.gap_pp/100,x.gap_l95_pp/100,x.gap_u95_pp/100,x.mean_delta,x.mean_l95,x.mean_u95]))
    for label,key in [('Direct neural, 33','stratum: direct neural'),('SimRNA, 24','stratum: SimRNA'),('Other than SimRNA, 126','non-SimRNA')]:
        x=f.loc[key];rows.append((label,[x.gap_pp/100,x.gap_l95_pp/100,x.gap_u95_pp/100,x.mean_delta,x.mean_l95,x.mean_u95]))
    fig,(a,b)=plt.subplots(1,2,figsize=(7.22,3.55))
    fig.subplots_adjust(left=.245,right=.98,bottom=.18,top=.88,wspace=.25)
    title(a,'A','Difference in gain rates');title(b,'B','Mean change in lDDT')
    yi=np.array([0,1,2,3.5,4.5,5.5,7,8,9])
    for ax,k,mul in [(a,0,100),(b,3,1000)]:
        ax.axvline(0,color=mid,lw=.85,ls='--')
        ax.set_ylim(9.62,-.65)
        for (label,values),y in zip(rows,yi):
            color=blue if y<3 else teal if y<6 else orange
            u,l,h=np.array(values[k:k+3])*mul
            ax.plot([l,h],[y,y],color=color,lw=1.45,solid_capstyle='round')
            ax.plot(u,y,marker='o',ms=5.1,color=color,mec='white',mew=.45)
        for yy in (2.75,6.25):ax.axhline(yy,color=gray,lw=.75)
        ax.set_yticks(yi,[r[0] for r in rows] if ax is a else [])
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
    a.set_xlabel('Clashscore gain rate − lDDT gain rate (pp)',fontsize=7.65)
    a.set_xlim(-4,80);a.set_xticks([0,20,40,60,80])
    b.set_xlabel('Mean ΔlDDT (×10⁻³)');b.set_xticks([-1,0,1,2,3,4,5]);b.set_xlim(-1.2,5.05)
    save(fig,'Fig4_sensitivity')
def local():
    d=pd.read_csv('results/fresh/paired.csv').query("protocol=='qrnas' and group=='post-cutoff'").copy()
    a=pd.read_csv('results/tables/paired_qrnas_modern.csv').rename(columns={'group':'method'})
    order=['8JHP','8SCF','8UPT','9OBM']
    labels=[(k,c) for k in ['Boltz-2','Chai-1'] for c in order]
    fig,axes=plt.subplots(1,3,figsize=(7.22,3.8))
    fig.subplots_adjust(left=.18,right=.99,bottom=.245,top=.88,wspace=.31)
    pos=np.r_[np.arange(4),np.arange(4)+4.65]
    for ax,letter,name,unit,metric,scale in zip(axes,'ABC',['Starting defects','Angle outliers','Local accuracy'],['Bond outliers (%)','Change (pp)','ΔlDDT (×10⁻³)'],['b_bond','d_angle','d_lddt'],[1,1,1000]):
        title(ax,letter,name)
        ax.set_ylim(pos[-1]+.58,-.58);ax.axhline(3.82,color=gray,lw=.75)
        ax.axvline(0,color=mid,lw=.75,ls='--',zorder=0)
        ax.set_yticks(pos,[k+'   '+c for k,c in labels] if ax is axes[0] else [])
        ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
        for (k,c),y in zip(labels,pos):
            pairs=[]
            for frame,color,mk in [(a,mid,'o'),(d,orange,'D')]:
                x=frame.loc[(frame.reference_id==c)&(frame.method==k),metric]
                if len(x)==0: continue
                assert len(x)==1
                val=x.iloc[0]*scale;pairs.append(val)
                ax.scatter(val,y,c=color,s=24,marker=mk,edgecolor='white',linewidth=.45,zorder=3)
            if len(pairs)==2:ax.plot(pairs,[y,y],color=gray,lw=1.5,zorder=1)
        ax.set_xlabel(unit);ax.xaxis.set_major_locator(MaxNLocator(nbins=4));ax.margins(x=.09)
    leg=[Line2D([],[],marker=k,color=c,ms=5,lw=0,label=t) for k,c,t in [('o',mid,'RNA3D-Decoy archive'),('D',orange,'Local sequence-only run')]]
    fig.legend(handles=leg,frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.52,.005),fontsize=8,columnspacing=2,handletextpad=.4)
    save(fig,'Fig5_local')
def precision():
    fr=pd.read_csv('results/fresh/paired.csv').query("method=='Boltz-2' and protocol=='qrnas' and group!='older'")
    targ=['8JHP','8SCF','8UPT','9OBM']
    labels=[(c,seed) for c in targ for seed in (1,2)]
    fig,axes=plt.subplots(1,3,figsize=(7.22,3.54))
    fig.subplots_adjust(left=.133,right=.992,bottom=.255,top=.88,wspace=.27)
    pos=np.arange(8)+np.repeat([0,.30,.60,.90],2)
    for ax,letter,name,unit,metric,scale in zip(axes,'ABC',['Starting geometry','Angle response','Accuracy response'],['Outlying angles (%)','Change (pp)','ΔlDDT (×10⁻³)'],['b_angle','d_angle','d_lddt'],[1,1,1000]):
        title(ax,letter,name)
        ax.set_ylim(pos[-1]+.63,-.63)
        for y in [1.65,3.95,6.25]:ax.axhline(y,color=grid,lw=.6)
        ax.axvline(0,color=mid,lw=.65,ls='--',zorder=0)
        ax.set_yticks(pos,[k+'   '+str(c) for k,c in labels] if ax is axes[0] else [])
        ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
        for (c,seed),y in zip(labels,pos):
            g=fr[(fr.reference_id==c)&(fr.seed==seed)].set_index('precision')
            if {'bf16-mixed','32-true'}<=set(g.index):
                ax.plot(g.loc[['bf16-mixed','32-true'],metric].to_numpy()*scale,[y,y],color=gray,lw=1.2,zorder=1)
            for k,color,mk,dy in [('bf16-mixed',orange,'o',0),('32-true',blue,'D',0),('sampling-fp32',teal,'^',.27)]:
                if k not in g.index:continue
                ax.scatter(g.at[k,metric]*scale,y+dy,c=color,s=22,marker=mk,edgecolor='white',linewidth=.4,zorder=3)
        ax.set_xlabel(unit);ax.xaxis.set_major_locator(MaxNLocator(nbins=4));ax.margins(x=.09)
    leg=[Line2D([],[],marker=k,color=c,ms=5,lw=0,label=t) for k,c,t in [('o',orange,'Mixed bfloat16'),('D',blue,'Full float32'),('^',teal,'Float32 during sampling only')]]
    fig.legend(handles=leg,frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.51,.005),fontsize=8,columnspacing=1.4,handletextpad=.4)
    save(fig,'Fig6_precision')
def solvent():
    r=Path('results/revision')
    more=r/'paired_openmm_obc_check.csv'
    paths=[r/'paired_openmm_obc.csv']+([more] if more.is_file() else [])
    g=pd.concat([pd.read_csv(x) for x in paths])
    q=pd.read_csv('results/tables/paired_openmm.csv')
    g=g.merge(q,on='id',suffixes=['_s','_v'],validate='one_to_one')
    assert (g.b_sha256_s==g.b_sha256_v).all()
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.54))
    fig.subplots_adjust(left=.10,right=.984,bottom=.255,top=.88,wspace=.31)
    for ax,letter,name,metric,xlabel in zip(axes,'AB',['Local accuracy','Outlying angles'],['d_lddt','d_angle'],['ΔlDDT','Δ outlier rate (pp)']):
        title(ax,letter,name)
        xx=g[metric+'_v'];yy=g[metric+'_s']
        low=min(xx.min(),yy.min(),0);up=max(xx.max(),yy.max(),0);pad=.065*(up-low)
        lo=low-pad;hi=up+pad
        ax.set_xlim(lo,hi);ax.set_ylim(lo,hi)
        ax.plot([lo,hi],[lo,hi],color=mid,ls='--',lw=.8,zorder=1)
        ax.axhline(0,color=gray,lw=.8);ax.axvline(0,color=gray,lw=.8)
        for k,mk,c in [('openmm_obc_check','o',blue),('openmm_obc','^',orange)]:
            use=g.protocol_s.eq(k)
            ax.scatter(xx[use],yy[use],s=18,marker=mk,c=c,edgecolor='white',linewidth=.35,alpha=.82)
        ax.set_ylabel('OBC2   '+xlabel);ax.set_xlabel('Vacuum   '+xlabel);ax.xaxis.set_major_locator(MaxNLocator(nbins=5));ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    leg=[Line2D([],[],marker=k,color=c,ms=5,lw=0,label=t) for k,c,t in [('^',orange,'Initial solvent check (30)'),('o',blue,'Additional comparisons ('+str(len(g)-30)+')')]]
    fig.legend(handles=leg,frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.52,.005),fontsize=8,columnspacing=2,handletextpad=.4)
    save(fig,'FigS2_solvent')
if __name__=='__main__':
    import sys
    for fn in (sensitivity,local,precision,solvent):
        if not sys.argv[1:] or fn.__name__ in sys.argv:fn()

