"""Model-level estimates and resampling at the related-target level."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
out=Path('results/tables');out.mkdir(exist_ok=True)
def save(x,n):x.to_csv(out/(n+'.csv'),index=False)
def ids(x):return Path('data/'+x+'.txt').read_text().split()
def read(a,b):return pd.read_csv(f'results/{a}/{b}.csv').set_index('id')
def load(stage):
 modern=stage=='qrnas_modern'
 val='modern_qrnas' if modern else stage
 init='modern_before' if modern else 'before'
 d=pd.read_csv('data/'+('modern_' if modern else '')+'cohort.csv').set_index('id')
 if modern:
  d=d.drop(columns='block').join(pd.read_csv('data/modern/study_blocks.csv').set_index('target').study_block,on='target').rename(columns={'study_block':'block'})
  d=d.join(read('accuracy','ensemble_summary')[['first','mean_delta','sign_switch','n']])
 post=read('accuracy',stage);idx=post.index;d=d.loc[idx].copy()
 for label,ac,vg in [('b',init,init),('a',stage,val)]:
  x=read('accuracy',ac).loc[idx];v=read('validation',vg).loc[idx]
  assert x.index.is_unique and (x.sha256==v.sha256).all() and (x.n_heavy==v.n_heavy).all() and (x.target==d.target).all()
  assert (d.n_atoms==x.n_heavy).all()
  for k in acc:d[label+'_'+k]=x[k]
  for k in ['clashscore','clashscore_05','n_clashes']:d[label+'_'+k]=v[k]
  d[label+'_sha256']=x.sha256
 matched=read('validation',val+'_matched').loc[idx]
 for k in geom:
  d['b_'+k]=matched[k+'_pct_before'];d['a_'+k]=matched[k+'_pct_after']
  for c in ('fixed','introduced','n'):d[k+'_'+c]=matched[k+'_'+c]
 for k in metrics:d['d_'+k]=d['a_'+k]-d['b_'+k]
 runs=pd.read_csv('results/'+stage+'_runs.csv').rename(columns={'model_id':'id'}).set_index('id').loc[idx]
 assert (runs.status=='ok').all() and (runs.input_sha256==d.b_sha256).all() and (runs.output_sha256==d.a_sha256).all()
 d=d.join(runs[['seconds','rms_shift_A','max_shift_A']])
 d['clash_gain']=(d.d_clashscore<0).astype(int);d['lddt_gain']=(d.d_lddt>0).astype(int)
 d['gap']=d.clash_gain-d.lddt_gain
 d['discordant']=((d.d_clashscore<0)&(d.d_lddt<0)).astype(int)
 d['angle_trade']=((d.d_clashscore<0)&(d.d_angle>0)).astype(int)
 d['protocol']=stage
 return d.reset_index()
acc='lddt lddt_adj lddt_mid lddt_far lddt_noOP rmsd inf inf_pair inf_stack inf_wc inf_other'.split()
geom='bond angle suite pucker'.split();metrics=['clashscore','clashscore_05','n_clashes']+geom+acc
def boot(d,cols,B=10000,seed=2206):
 g=d.groupby('block');u=g[cols].sum().values;n=g[cols].count().values
 w=np.random.default_rng(seed).multinomial(len(u),np.ones(len(u))/len(u),size=B)
 lo,hi=np.nanpercentile((w@u)/(w@n),[2.5,97.5],axis=0)
 omit=(u.sum(0)-u)/(n.sum(0)-n)
 return pd.DataFrame(dict(metric=cols,mean=d[cols].mean().values,ci_low=lo,ci_high=hi,equal_block=g[cols].mean().values.mean(0),omit_min=omit.min(0),omit_max=omit.max(0)))
def summary(d,name):
 rows=[]
 for k in metrics:
  y=d['d_'+k];z=y*(-1 if k in geom+['rmsd','clashscore','clashscore_05','n_clashes'] else 1)
  rows.append(dict(sample=name,metric=k,n=len(y.dropna()),before=d['b_'+k].median(),after=d['a_'+k].median(),median_d=y.median(),mean_d=y.mean(),q25=y.quantile(.25),q75=y.quantile(.75),improved=(z>0).sum(),worse=(z<0).sum(),ties=(z==0).sum()))
 return pd.DataFrame(rows)
def group_stats(d,name):
 z=d.d_lddt
 return dict(sample=name,n=len(d),targets=d.target.nunique(),blocks=d.block.nunique(),clash_gain=d.clash_gain.sum(),lddt_gain=d.lddt_gain.sum(),both=((z>0)&(d.clash_gain==1)).sum(),discordant=d.discordant.sum(),angle_trade=d.angle_trade.sum(),delta_clash=d.d_clashscore.median(),delta_angle=d.d_angle.median(),mean_lddt=z.mean(),median_lddt=z.median(),mean_far=d.d_lddt_far.mean(),median_far=d.d_lddt_far.median(),up005=(z>.005).sum(),down005=(z<-.005).sum(),up01=(z>.01).sum(),down01=(z<-.01).sum(),seconds=d.seconds.median())
def corr(a,b):return spearmanr(a,b,nan_policy='omit').statistic if min(a.nunique(),b.nunique())>1 else np.nan
def main():
 ds={s:load(s) for s in ('qrnas','openmm','qrnas100','openmm_seed','qrnas_modern','qrnas_default','qrnas_elec','qrnas_long') if s=='qrnas_modern' or Path('results/validation/'+s+'_matched.csv').exists()}
 for k,d in ds.items():save(d,'paired_'+k)
 q=ds['qrnas'];p=q[q.panel];o=ds['openmm'];m=ds['qrnas_modern']
 assert set(p.id)==set(o.id)==set(ids('panel')) and len(p)==len(o)==150 and len(q)==180
 qc=pd.read_csv('results/qrnas_input_qc.csv');bad=qc.query('bonds_over_4A>0').id
 matched=m[m.target.duplicated(keep=False)]
 both=m[m.post_boltz_cutoff==1]
 groups={'QRNAS':p,'OpenMM':o,'Full frame':q,'Pilot':q[q.id.isin(ids('pilot'))],'Remaining 100':p[~p.id.isin(ids('pilot'))],'Alternate draw':q[q.alternate],'Excluded long bonds':p[~p.id.isin(bad)],'OpenMM screened':o[~o.id.isin(bad)],'Exact untrimmed':p[(p.length==p.model_nt)&(p.length==p.reference_nt)],'Deep learning':p[p.method_family=='deep learning'],'Baseline nonzero clashes':p[p.b_clashscore>0],'QRNAS subset':p[p.sensitivity],'OpenMM subset':o[o.sensitivity],'Modern':m,'Modern matched':matched,'Modern post-cutoff':both,'Modern matched post-cutoff':matched[matched.post_boltz_cutoff==1]}
 for col in ['pool','method_family','target']:
  for label,f in p.groupby(col):groups['QRNAS '+label]=f
 for label,f in matched.groupby('group'):groups['Matched '+label]=f
 for k in ['qrnas100','openmm_seed','qrnas_default','qrnas_elec','qrnas_long']:
  if k in ds:groups[k]=ds[k]
 save(pd.DataFrame([group_stats(g,k) for k,g in groups.items()]),'sensitivity')
 save(pd.concat([summary(d,n) for n,d in groups.items()]),'outcomes')
 cols=['clash_gain','lddt_gain','gap','discordant','angle_trade']+['d_'+k for k in metrics]
 ci=[]
 for n in ('QRNAS','OpenMM','Full frame','Modern','Modern matched','Deep learning','QRNAS CASP16','QRNAS RNA-Puzzles','Excluded long bonds'):
  f=boot(groups[n],cols);f.insert(0,'sample',n);ci.append(f)
 dif=p.set_index('id')[cols]-o.set_index('id')[cols];dif['block']=p.set_index('id').block
 f=boot(dif,cols);f.insert(0,'sample','QRNAS minus OpenMM');ci.append(f)
 save(pd.concat(ci),'uncertainty')
 audit=[];cr=[]
 for v in [q,m]:
  base=v[['id','target','pool','method_family','length','block','group','b_lddt','b_rmsd','b_inf']].copy()
  base['length_bin']=pd.cut(base.length,bins=[0,49,69,120],labels=['25–49','50–69','70–120'])
  base=base.join(read('validation','before' if v is q else 'modern_before'),on='id')
  name='archived' if v is q else 'modern'
  save(base,'baseline_'+name)
  for col in ['pool','method_family','length_bin','group','target','all']:
   for lbl,g in (base.groupby(col,observed=True) if col!='all' else [(name,base)]):
    z=dict(source=name,stratum=col,level=lbl,n=len(g),targets=g.target.nunique())
    for k in ['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct','b_lddt','b_inf','b_rmsd']:
     z[k]=g[k].median();z[k+'_any']=(g[k]>0).sum();z[k+'_n']=g[k].count()
    audit.append(z)
    if col not in ('all','target','pool'):continue
    for k in ['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']:
     for met in ['b_lddt','b_rmsd','b_inf']:
      cr.append(dict(source=name,stratum=col,level=lbl,n=len(g),metric=k,accuracy=met,rho=corr(g[k],g[met])))
 save(pd.DataFrame(audit),'baseline_summary');save(pd.DataFrame(cr),'correlations')
 cases=[]
 for name,gg in [('QRNAS',p),('OpenMM',o)]:
  for what,ix in [('largest starting clashscore',gg.b_clashscore.idxmax()),('largest lDDT gain',gg.d_lddt.idxmax()),('largest lDDT loss with fewer clashes',gg[gg.clash_gain==1].d_lddt.idxmin()),('largest displacement',gg.max_shift_A.idxmax())]:
   cases.append(dict(reason=what,**gg.loc[ix].to_dict()))
 save(pd.DataFrame(cases),'cases')
 tasks=[]
 for name,gg in [('QRNAS',p),('OpenMM',o),('Modern',m)]:
  for k in geom:
   tasks.append(dict(protocol=name,metric=k,mapped=gg[k+'_n'].sum(),fixed=gg[k+'_fixed'].sum(),introduced=gg[k+'_introduced'].sum()))
 save(pd.DataFrame(tasks),'events')
if __name__=='__main__':main()
