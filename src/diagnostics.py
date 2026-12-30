"""Exploratory breakdown by restraint identity, input geometry and RNA family."""
import gzip,json
from analyze import *
from validation_pairs import flags,read as valread,get as valget
from validation_local_geometry import xyz,geometry
from collections import Counter
import itertools
def angletypes():
 rows=[];methods=['qrnas','openmm','modern_qrnas']
 for method in methods:
  first='modern_before' if method.startswith('modern') else 'before'
  pre=valread(first);post=valread(method);vs=valread('references')
  dd=pd.read_csv(out/('paired_'+('qrnas_modern' if first=='modern_before' else method)+'.csv'))
  for r in dd.itertuples():
   if method=='qrnas' and not r.panel:continue
   mid=r.id;target=r.target
   a,b,c=[flags(valget(k,x[y]),'angle') for k,x,y in [(first,pre,mid),(method,post,mid),('references',vs,target)]]
   common=np.array(sorted(a.keys()&b.keys()&c.keys()),np.int64)
   idx=np.column_stack([(common>>s)&65535 for s in (32,16,0)])-1
   keys,co=xyz(Path('data/models',mid+'.pdb'))
   kb,y=xyz(Path('results',r.protocol,mid+'.pdb'));kc,z=xyz(Path('data/references',target+'.pdb'));assert keys==kb==kc
   q=[geometry(x,idx) for x in [co,y,z]]
   names=[]
   for ix in idx:
    u,v,w=[keys[i][-1] for i in ix];names.append('-'.join([min(u,w),v,max(u,w)]))
   before=np.array([a[i] for i in common]);after=np.array([b[i] for i in common])
   x=pd.DataFrame(dict(angle=names,pre=q[0],post=q[1],ref=q[2],before=before,after=after,fixed=(before>after)*1,new=(before<after)*1,shift=q[1]-q[0],err_b=abs(q[0]-q[2]),err_a=abs(q[1]-q[2])))
   h=x.groupby('angle').agg(n=('pre','size'),before=('before','sum'),after=('after','sum'),fixed=('fixed','sum'),new=('new','sum'),shift=('shift','mean'),mae_b=('err_b','mean'),mae_a=('err_a','mean')).reset_index()
   h['id']=mid;h['protocol']=method;h['target']=target;h['block']=r.block
   rows.append(h)
 s=pd.concat(rows);s['change']=s.mae_a-s.mae_b
 save(s,'angle_by_model')
 summ=s.groupby(['protocol','angle']).agg(n=('n','sum'),models=('id','size'),new=('new','sum'),fixed=('fixed','sum'),mean_shift=('shift','mean'),median_mae_change=('change','median'),worse=('change',lambda x:(x>0).sum())).reset_index()
 summ['net']=summ.new-summ.fixed;summ['net_pp']=summ.net/summ.n*100
 save(summ.sort_values(['protocol','net'],ascending=[True,False]),'angle_types')
def additional():
 d=pd.read_csv(out/'paired_qrnas.csv');p=d[d.panel].copy()
 x=pd.read_csv(out/'paired_qrnas_modern.csv')
 y=pd.read_csv('results/validation/continuous_geometry.csv')
 a=[]
 for k,g in y.groupby('protocol'):
  if k=='qrnas':g=g[g.id.isin(p.id)]
  a.append(dict(protocol=k,n=len(g),worse_mae=(g.angle_mae_change>0).sum(),median_mae_delta=g.angle_mae_change.median(),out6_before=g.angle_6sd_out_before.sum(),out6_after=g.angle_6sd_out_after.sum(),n_angles=g.angle_n.sum()))
 save(pd.DataFrame(a),'continuous_summary')
 base=pd.read_csv(out/'baseline_archived.csv')
 arr=[]
 for col in ['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']:
  for accuracy in ['b_lddt','b_rmsd','b_inf']:
   r=[corr(g[col],g[accuracy]) for _,g in base.groupby('target') if len(g)>=4]
   arr.append(dict(metric=col,accuracy=accuracy,pooled=corr(base[col],base[accuracy]),targets=sum(np.isfinite(r)),median_within_target=np.nanmedian(r),q25=np.nanpercentile(r,25),q75=np.nanpercentile(r,75)))
 save(pd.DataFrame(arr),'within_target')
 u=[]
 for label,g in [('primary',p),('modern',x)]:
  for a,h in g.groupby('method_family'):
   u.append(dict(pool=label,family=a,models=len(h),n_gt005=(h.d_lddt>.005).sum(),n_lt005=(h.d_lddt<-.005).sum(),median_delta=h.d_lddt.median(),mean_delta=h.d_lddt.mean(),clash_vs_gain=corr(h.b_clashscore,h.d_lddt)))
 save(pd.DataFrame(u),'effect_by_method')
 # Sensitivity to clustering by modeling group and related target simultaneously.
 for a,f in [('primary',p),('modern',x)]:
  cols=['gap','discordant','angle_trade','d_lddt','d_angle']
  g=pd.factorize(f['lab'])[0];t=pd.factorize(f.block)[0];r=np.random.default_rng(413)
  def weights(v):
   n=v.max()+1
   return r.multinomial(n,np.ones(n)/n,size=10000)[:,v]
  w=weights(g)*weights(t);w=w[w.sum(1)>0];e=w@f[cols].values/w.sum(1)[:,None]
  save(pd.DataFrame(dict(metric=cols,low=np.quantile(e,.025,axis=0),high=np.quantile(e,.975,axis=0),draws=len(w))),'crossed_'+a)
if __name__=='__main__':additional();angletypes()
