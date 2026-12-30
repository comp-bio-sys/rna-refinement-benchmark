"""Recreate manuscript figures from analysis tables. No web resources are used."""
from pathlib import Path
import os
os.environ['MPLCONFIGDIR']=str(Path('work/mpl').absolute())
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator
out=Path('figures');out.mkdir(exist_ok=True)
def tab(n):return pd.read_csv('results/tables/'+n+'.csv')
p=tab('paired_qrnas').query('panel');m=tab('paired_qrnas_modern');o=tab('paired_openmm')
ink='#152f43';mid='#466276';blue='#196e99';teal='#007c70';orange='#c04e22';gray='#ced8dd';grid='#dce4e8';gold='#bd7d19'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':mid,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.color':mid,'ytick.color':mid,'xtick.labelsize':7.5,'ytick.labelsize':7.5,'xtick.major.size':2.8,'ytick.major.size':2.8,'pdf.fonttype':42,'svg.fonttype':'none'})
def title(a,letter,t):
 a.set_title(letter+'   '+t,loc='left',pad=10,fontsize=9.6,fontweight='bold',color=ink)
def save(fig,n):
 for t in ['png','pdf','svg']:fig.savefig(out/(n+'.'+t),dpi=365,bbox_inches='tight',pad_inches=.05,facecolor='white')
 plt.close(fig)
def key(fig,items):
 fig.legend(handles=items,frameon=False,ncol=len(items),loc='lower center',bbox_to_anchor=(.5,-.05),fontsize=8,columnspacing=1.6,handletextpad=.45)
def dot(c,t):return Line2D([],[],marker='o',ms=5.5,label=t,color=c,lw=0)
fig,(a,b)=plt.subplots(1,2,figsize=(7.22,3.35),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.095,right=.986,bottom=.22,top=.87,wspace=.50)
title(a,'A','Clashes and local accuracy')
a.axhline(0,color=mid,lw=.75);a.axvline(0,color=mid,lw=.75)
for pool,c,mk in [('CASP16',blue,'o'),('RNA-Puzzles',orange,'^')]:
 g=p[p.pool==pool]
 a.scatter(np.arcsinh(-g.d_clashscore),g.d_lddt*1000,s=16,alpha=.72,color=c,edgecolor='white',linewidth=.28,marker=mk)
a.set_xticks(np.arcsinh([-5,0,5,50,400]),['−5','0','5','50','400']);a.set_xlim(-2.95,7.2)
a.set_ylim(-4.75,9.5);a.set_yticks([-4,-2,0,2,4,6,8])
a.set_ylabel('Change in lDDT (×10⁻³)');a.set_xlabel('Clashscore reduction (asinh scale)')
a.legend(handles=[dot(blue,'CASP16'),Line2D([],[],marker='^',ms=5.5,color=orange,lw=0,label='RNA-Puzzles')],loc='upper left',borderaxespad=.12,fontsize=7.2,frameon=True,facecolor='white',framealpha=1,edgecolor='none',handletextpad=.2)
title(b,'B','Direction of change')
L=['Clashes','Bonds','Angles','Suites','Puckers','lDDT','RMSD','INF']
r=tab('outcomes').query("sample=='QRNAS'").set_index('metric').loc['clashscore bond angle suite pucker lddt rmsd inf'.split()]
y=np.arange(8,dtype=float);y[5:]+=.48
left=np.zeros(len(y))
for col,c,lab in [('improved',teal,'Improved'),('ties',gray,'Tied'),('worse',orange,'Worsened')]:
 v=r[col].values;b.barh(y,v,left=left,color=c,height=.7)
 for x,w,yy in zip(left,v,y):
  if w>=14:b.text(x+w/2,yy,str(w),va='center',ha='center',color='white' if c!=gray else ink,fontsize=7.15,fontweight='bold')
 left+=v
b.set_yticks(y,L);b.invert_yaxis();b.set_xticks([0,50,100,150]);b.set_xlim(0,150);b.set_xlabel('Models (n = 150)');b.tick_params(axis='y',length=0);b.spines['left'].set_visible(False)
key(fig,[Patch(color=c,label=t) for c,t in [(teal,'Improved'),(gray,'Tied'),(orange,'Worsened')]])
save(fig,'Fig1_paired_changes')
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,3.15),gridspec_kw={'width_ratios':[1.1,1]})
fig.subplots_adjust(left=.15,right=.98,top=.85,bottom=.25,wspace=.49)
ag=tab('angle_types');names=ag[ag.protocol=='qrnas'].head(6).angle.to_list()
title(a,'A','Net angle outliers')
for j,(stage,c) in enumerate([('qrnas',blue),('modern_qrnas',orange)]):
 g=ag[ag.protocol==stage].set_index('angle').loc[names]
 a.barh(np.arange(6)+(j-.5)*.37,g.net_pp,height=.32,color=c)
a.set_yticks(np.arange(6),[u.replace("'","′").replace('-','–') for u in names]);a.invert_yaxis()
a.set_xlim(-5,94);a.set_xticks([0,20,40,60,80]);a.axvline(0,c=mid,lw=.6)
a.set_xlabel('New minus corrected per 100 angles');a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0)
title(b,'B','Error against the reference')
f=pd.read_csv('results/validation/continuous_geometry.csv')
for g,h,c,mk in [(p,'qrnas',blue,'o'),(m,'modern_qrnas',orange,'s')]:
 z=f[(f.protocol==h)&(f.id.isin(g.id))]
 b.scatter(z.angle_mae_before,z.angle_mae_after,color=c,alpha=.72,s=15,marker=mk,edgecolors='white',linewidth=.25)
lim=max(f[f.protocol.isin(['qrnas','modern_qrnas'])][['angle_mae_before','angle_mae_after']].max())+.4
b.plot([0,lim],[0,lim],ls='--',c=mid,lw=.75);b.set_xlim(0,lim);b.set_ylim(0,lim)
b.set_xlabel('Mean absolute error before (°)');b.set_ylabel('Mean absolute error after (°)')
key(fig,[Patch(color=blue,label='Challenge panel (150)'),Patch(color=orange,label='Boltz-2 and Chai-1 archive (57)')])
save(fig,'Fig2_angle_error')
fig,(a,b)=plt.subplots(1,2,figsize=(7.22,3.15),gridspec_kw={'width_ratios':[1.30,1]})
fig.subplots_adjust(left=.1,right=.99,top=.85,bottom=.22,wspace=.50)
title(a,'A','Sensitivity to reference conformer')
x=pd.read_csv('results/accuracy/ensemble_summary.csv').query('n>1').sort_values('mean_delta').reset_index(drop=True)
for i,r in x.iterrows():
 c=orange if r.sign_switch else blue
 a.vlines(i,r.minimum*1000,r.maximum*1000,color=c,lw=1.25,alpha=.86)
 a.scatter(i,r['first']*1000,s=9,color=c,zorder=3)
a.axhline(0,c=ink,lw=.6,ls='--');a.set_xlabel('Models ordered by mean change');a.set_ylabel('Change in lDDT (×10⁻³)')
a.set_xticks([0,9,19,29,39,48],[1,10,20,30,40,49]);a.set_xlim(-1.5,len(x)+.5)
title(b,'B','Paired accuracy changes')
for i,(c,t) in enumerate([(teal,'Boltz-2'),(blue,'Chai-1')]):
 g=m[m.target.duplicated(keep=False)&(m.group==t)].sort_values('target')
 if i==0:prev=g.d_lddt.values*1000
 else:
  for v,w in zip(prev,g.d_lddt.values*1000):b.plot([0,1],[v,w],c=gray,lw=.65,zorder=1)
 b.scatter([i]*len(g),g.d_lddt*1000,s=15,color=c,alpha=.72,edgecolor='white',linewidth=.25,zorder=3)
b.set_xticks([0,1],['Boltz-2','Chai-1']);b.set_ylabel('Change in lDDT (×10⁻³)');b.set_xlabel('27 matched RNA targets')
b.set_xlim(-.35,1.35);b.axhline(0,c=ink,lw=.6,ls='--')
a.legend(handles=[dot(orange,'Both signs'),dot(blue,'One sign')],frameon=False,loc='upper left',fontsize=7.1,handletextpad=.2)
save(fig,'Fig3_conformers')
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,4.0),gridspec_kw={'width_ratios':[1.05,1]})
fig.subplots_adjust(left=.135,right=.99,top=.85,bottom=.20,wspace=.47)
for ax,k,lab,t in [(a,'d_angle','Change in angle outliers (pp)','A'),(b,'d_lddt','Change in lDDT (×10⁻³)','B')]:
 title(ax,t,'Angle outliers by target' if t=='A' else 'Local accuracy by target')
 order=p.groupby('target').d_angle.median().sort_values().index
 ax.axvline(0,c=mid,lw=.75,ls='--')
 for j,target in enumerate(order):
  g=p[p.target==target];y=g[k]*(1 if t=='A' else 1000)
  c=blue if target.startswith('R') else orange
  ax.hlines(j,y.quantile(.25),y.quantile(.75),color=c,lw=1.2)
  ax.scatter(y.median(),j,s=13,zorder=2,color=c)
 ax.set_yticks(range(len(order)),order,fontsize=6.9);ax.set_xlabel(lab);ax.set_ylim(-.8,len(order)-.2);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
key(fig,[dot(blue,'CASP16'),dot(orange,'RNA-Puzzles')])
save(fig,'FigS1_target_heterogeneity')
