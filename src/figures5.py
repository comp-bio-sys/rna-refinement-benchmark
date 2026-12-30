"""Publication figures. All plotted observations come from study tables."""
import os,sys
from pathlib import Path
from study5 import ROOT,PRIOR
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'work/mpl'))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np,pandas as pd
from profile5 import core
F=ROOT/'figures';F.mkdir(exist_ok=True)
R=ROOT/'results'
O=R/'review5'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.6,'axes.labelsize':8.7,'axes.titlesize':9.2,
 'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.6,'axes.edgecolor':'#A3ADB2',
 'axes.titleweight':'bold','axes.titlepad':11,'axes.labelpad':6,'axes.labelcolor':'black','text.color':'black',
 'xtick.color':'black','ytick.color':'black','xtick.labelsize':8,'ytick.labelsize':8,
 'xtick.major.size':2.7,'ytick.major.size':0,'legend.frameon':False,'legend.fontsize':8.3,'lines.linewidth':1.2,
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'study5'})
blue='#12688C';copper='#AD472B';ink='#14394E';gray='#627580';pale='#D6E0E2';green='#147761'
def finish(fig,name):
    for text in fig.findobj(mpl.text.Text):
        text.set_color('black')
    f=F/('Study5_'+name)
    fig.savefig(f.with_suffix('.png'),dpi=380,facecolor='white',metadata={'Software':'Matplotlib'})
    fig.savefig(f.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def horiz(ax):
    ax.spines.left.set_visible(False);ax.grid(axis='x',lw=.45,color=pale,zorder=0)
    ax.set_axisbelow(True);ax.tick_params(axis='y',pad=5)
def challenge():
    d=core();pp=['qrnas','qrnas_std','openmm','obc2']
    names=['QRNAS, fast','QRNAS, standard','OpenMM, vacuum','OpenMM, OBC2']
    y=np.arange(4)[::-1]
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.3),gridspec_kw={'width_ratios':[1,1.08]})
    fig.subplots_adjust(left=.195,bottom=.161,right=.98,top=.771,wspace=.22)
    a.set_title('A   Improvement frequency',loc='left')
    b.set_title('B   Individual lDDT changes',loc='left')
    for ax in (a,b):
        horiz(ax);ax.set_ylim(-.48,3.48)
        for t in y:ax.axhline(t,color='#EBEFF0',lw=.7,zorder=0)
    a.set_yticks(y,names);b.set_yticks([])
    b.axvline(0,color=gray,lw=.8);b.set_xlim(-.059,.028)
    b.set_xticks([-.05,-.025,0,.025],['−0.050','−0.025','0','0.025'])
    a.set_xlim(0,150);a.set_xticks([0,30,60,90,120,150])
    a.set_xlabel('Predictions improved (of 150)');b.set_xlabel('Final minus initial lDDT')
    rng=np.random.default_rng(12878)
    for t,p in zip(y,pp):
        w=d[d.protocol==p]
        assert len(w)==150
        h=w.d_clashscore<0;k=w.d_lddt>0
        for offset,sel,c,m in [(.145,h,blue,'o'),(-.145,k,copper,'D')]:
            v=sel.sum()
            a.plot([0,v],[t+offset]*2,color=c,alpha=.72,lw=1.6)
            a.scatter(v,t+offset,s=23,marker=m,color=c,zorder=5,clip_on=False)
            a.text(v+4.4,t+offset,str(int(sel.sum())),va='center',color='black',fontsize=8)
        offset=rng.uniform(-.255,.255,len(w))
        b.scatter(w.d_lddt,t+offset,s=7,alpha=.47,lw=0,c=np.where(h,blue,'#ADB7BA'),zorder=2)
        b.plot([w.d_lddt.median()]*2,[t-.32,t+.32],color=ink,lw=1.75,zorder=3)
    fig.legend(handles=[Line2D([],[],marker=m,linestyle='',color=c,label=l,markersize=5) for c,m,l in
         [(blue,'o','Lower clashscore'),(copper,'D','Higher lDDT'),('#ADB7BA','o','No clashscore decrease')]],
         ncol=3,loc='upper center',bbox_to_anchor=(.56,1.01),handletextpad=.3,columnspacing=1.35)
    finish(fig,'challenge')
def decision():
    paper=pd.read_csv(R/'policy5/paper_table.csv')
    alt=pd.read_csv(R/'policy5/uncertainty_sensitivity.csv')
    alt=alt.query('scope=="challenge" and scorer=="modern" and utility=="lddt" and protocol=="qrnas"')
    fig,ax=plt.subplots(figsize=(7.1,3.42))
    fig.subplots_adjust(left=.21,right=.971,top=.837,bottom=.16)
    horiz(ax);ax.axvline(0,c=ink,lw=.95)
    labels=['Retain input','Always refine','Random choice'];ax.set_yticks([2,1,0],labels)
    for i,k in enumerate(['vs_keep','vs_refine','vs_random']):
        for j,(offset,clr,marker,lab) in enumerate([(.255,ink,'o','Target and source'),(.085,blue,'s','Target only'),(-.085,green,'^','Positive weights'),(-.255,copper,'D','Mapped reference')]):
            if j in [0,3]:
                x=paper[(paper.scope==('challenge' if j==0 else 'challenge_deposited'))&(paper.protocol=='qrnas')].iloc[0]
                est,lo,hi=x[k],x[k+'_lo'],x[k+'_hi']
            else:
                x=alt[(alt.contrast==k)&(alt.scheme==('block_only' if j==1 else 'crossed_exponential'))].iloc[0]
                est,lo,hi=x.estimate,x.lo,x.hi
            t=2-i+offset
            ax.plot([lo*1000,hi*1000],[t,t],color=clr,lw=1.2)
            ax.scatter(est*1000,t,s=22,color=clr,marker=marker,label=lab if i==0 else None,zorder=4)
    for h in (.5,1.5):ax.axhline(h,lw=.6,c=pale)
    ax.set_xlim(-.57,2.29);ax.set_xticks(np.arange(-.5,2.1,.5))
    ax.set_ylim(-.46,2.46)
    ax.set_xlabel('Clashscore rule minus comparison strategy (10⁻³ lDDT)')
    fig.legend(loc='upper center',ncol=2,bbox_to_anchor=(.565,1.02),handletextpad=.3,columnspacing=1.8)
    finish(fig,'decision')
def precision():
    t=pd.read_csv(O/'precision_pairs.csv').query('protocol=="qrnas"')
    assert len(t)==10 and t.paired.all()
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.37))
    fig.subplots_adjust(left=.1,bottom=.18,right=.965,top=.817,wspace=.31)
    for a,(m,title) in zip(axes,[('full','A   Float32'),('mixed','B   Mixed bfloat16')]):
        a.set_title(title,loc='left')
        a.spines.bottom.set_visible(False);a.grid(axis='y',color=pale,lw=.5);a.set_axisbelow(True)
        a.tick_params(axis='x',length=0)
        a.set_xticks(np.arange(5),PRIOR)
        a.set_ylim(-.6,1.08*max(t[m+'_b_angle'].max(),t[m+'_a_angle'].max()))
        a.set_xlim(-.48,4.48)
        for i,c in enumerate(PRIOR):
            for seed,marker in [(1,'o'),(2,'^')]:
                x=t[(t.code==c)&(t.seed==seed)].iloc[0];b=x[m+'_b_angle'];p=x[m+'_a_angle']
                xx=i+(.115 if seed==2 else -.115)
                a.plot([xx,xx],[b,p],lw=1.4,color=gray)
                for v,col in [(b,blue),(p,copper)]:a.scatter(xx,v,color=col,s=25,marker=marker,zorder=3)
    axes[0].set_ylabel('Angle outliers (%)');axes[1].set_ylabel('Angle outliers (%)')
    fig.legend(handles=[Line2D([],[],marker=m,linestyle='',color=c,label=l,markersize=5) for c,m,l in
         [(blue,'o','Initial, seed 1'),(copper,'o','Refined, seed 1'),(blue,'^','Initial, seed 2'),(copper,'^','Refined, seed 2')]],
         ncol=4,loc='upper center',bbox_to_anchor=(.505,1.028),handletextpad=.22,columnspacing=1.2)
    finish(fig,'precision')
def validation():
    w=pd.read_csv(O/'by_target.csv').query('group!="mixed" and protocol=="qrnas"')
    codes=['8HZE','9HRF','9EBV','12CI','9M6B']+PRIOR
    labels=['8HZE','9HRF','9EBV','12CI','9M6B*']+PRIOR
    ys=[10,9,8,7,5.75,4.5,3.5,2.5,1.5,.5]
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,4.82))
    fig.subplots_adjust(left=.132,right=.978,bottom=.129,top=.84,wspace=.16)
    for ax,metric,title,xlabel in [(a,'d_clashscore','A   Steric change','Δclashscore per 1,000 atoms'),(b,'d_lddt','B   Reference agreement','ΔlDDT (10⁻³)')]:
        fac=1 if ax is a else 1000
        ax.set_title(title,loc='left')
        ax.set_xlabel(xlabel)
        horiz(ax);ax.axvline(0,color=gray,lw=.86)
        ax.axhline(6.39,c='#BBC7C9',lw=.8);ax.axhline(5.1,c='#BBC7C9',lw=.8)
        ax.set_ylim(-.05,10.58);ax.set_yticks(ys,labels if ax is a else ['']*10)
        for i,c in enumerate(codes):
            for name,col,offset in [('full',blue,.17),('portable',copper,-.17)]:
                z=w[(w.group==name)&(w.code==c)]
                if not len(z):ax.text(0,ys[i]+offset,'  missing',fontsize=7,color='black',va='center');continue
                r=z.iloc[0];x,y=r[metric+'_s1']*fac,r[metric+'_s2']*fac
                h=ys[i]+offset
                ax.plot([x,y],[h,h],lw=1.25,color=col,alpha=.72)
                ax.scatter(x,h,marker='o',color='white',s=20,linewidth=.9,edgecolor=col,zorder=4)
                ax.scatter(y,h,marker='^',color=col,s=16,zorder=5)
                ax.plot([(x+y)/2]*2,[h-.12,h+.12],color=ink,zorder=6,lw=1)
        ax.margins(x=.08)
    fig.legend(handles=[Line2D([],[],marker=m,linestyle='',color=c,markerfacecolor=('white' if m=='o' else c),label=l,markersize=5)
        for c,m,l in [(blue,'o','Boltz-2 seed 1'),(blue,'^','Boltz-2 seed 2'),(copper,'o','Chai-1 seed 1'),(copper,'^','Chai-1 seed 2')]],
        ncol=4,loc='upper center',bbox_to_anchor=(.517,.991),handletextpad=.18,columnspacing=1.15)
    finish(fig,'targets')
if __name__=='__main__':
    challenge();decision();precision()
    validation()
