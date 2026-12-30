"""Alternative crystal copies and a flagged minor site. Use only after both runs are scored."""
from pathlib import Path
import math,sys,os,csv,itertools
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
from functools import lru_cache
import numpy as np
from coordinate_replication import pdb,contacts,count,square,horn
from select5_copies import C,csvbytes,produce,manifest,read,D
from select5_freeze import NAMES
import measure
CHECK='--verify' in sys.argv
METRICS=('lddt','lddt_far','lddt_noOP','rmsd','inf')
@lru_cache(maxsize=24)
def model(path):
 h,lab,x=pdb(path)
 tr=measure.md.load(str(path))
 return h,lab,x,measure.interactions(tr)['inf']
@lru_cache(maxsize=10)
def reference(path):
 h,lab,x,ints=model(path)
 i,j,z,s,no=contacts(lab,x)
 res=np.array([int(a[10:14]) for a in lab])
 return h,lab,x,ints,i,j,z,s,no,res
def compare(path,ref,omit_pair=False):
 dh,labels,x,ix,i,j,z,sep,no,res=reference(ref)
 h,ids,y,iy=model(path);assert labels==ids
 passed=count(z,square(y[i]-y[j]))
 out=dict(lddt=passed.sum()/(4*len(i)),lddt_far=passed[sep>=6].mean()/4,lddt_noOP=passed[no].mean()/4,
          rmsd=horn(x,y),inf=measure.fidelity(ix,iy))
 if omit_pair:
  mask=~np.isin(res,[1,80]);pairs=mask[i]&mask[j]
  out['lddt_excl_1_80']=passed[pairs].mean()/4
  out['rmsd_excl_1_80']=horn(x[mask],y[mask])
 return out
def test():
 manifest(True)
 done=0
 for t in read(C/'instances.csv'):
  f=Path(t['reference_path']);s=compare(f,f)
  assert s['lddt']==1 and s['rmsd']<1e-5 and s['inf']==1
  a=compare(f,D/'references'/('X_'+t['code']+'.pdb'))
  assert abs(a['lddt']-float(t['lddt_to_locked']))<=1e-11
  done+=1
 count_old=0
 for sub in ('expanded','seed2'):
  top=Path('results')/sub
  for pref in ('','controls_'):
   for x in read(top/(pref+'paired.csv')):
    if x['reference_id']!='8ZNQ' or x['group'] not in ('full','portable'):continue
    for stage,tag in [('before','b_'),(x['protocol'],'a_')]:
     p=top/('data/models' if stage=='before' else 'results/'+stage)/(x['id']+'.pdb')
     r=Path('data/expansion/references')/(x['target']+'.pdb')
     out=compare(p,r)
     for name,v in out.items():assert abs(float(x[tag+name])-v)<1e-9,(name,v,x[tag+name])
    count_old+=1
 print('Checked',done,'copy scores and',count_old,'previous paired records across two seeds and four protocols.')
def check_current():
 copies=read(C/'instances.csv')
 n=0;alt=0
 for seed in [1,2]:
  top=Path('results/run5s'+str(seed))
  for prefix in ('','controls_'):
   f=top/(prefix+'paired.csv')
   if not f.exists():continue
   for x in read(f):
    code=x['reference_id'];uid=x['id']
    src=top/'data/models'/(uid+'.pdb');end=top/'results'/x['protocol']/(uid+'.pdb')
    for t in (t for t in copies if t['code']==code):
     ref=Path(t['reference_path']);a=compare(src,ref,code=='9EBV');b=compare(end,ref,code=='9EBV')
     if t['role']=='locked':
      for k in METRICS:assert abs((b[k]-a[k])-float(x['d_'+k]))<1e-9,(uid,k)
      n+=1
     else:alt+=1
 print('Checked',n,'available new locked pairs and',alt,'alternate scores against existing files.')
def score():
 manifest(True)
 copies=read(C/'instances.csv')
 groups={c:[x for x in copies if x['code']==c] for c in NAMES}
 stages=('qrnas','qrnas_std','openmm','obc2')
 rows=[];missing=[];index={}
 for seed in [1,2]:
  top=Path('results/run5s'+str(seed))
  screens=read(top/'screening.csv');assert len(screens)==2*len(NAMES)
  assert {(x['reference_id'],x['group']) for x in screens}==set(itertools.product(NAMES,('portable','full')))
  paired={(x['id'],x['protocol']):x for pref in ('','controls_') for x in read(top/(pref+'paired.csv'))}
  logs={(x['id'],x['stage']):x for pref in ('','controls_') for x in read(top/(pref+'run_log.csv'))}
  assert set(paired)=={k for k,x in logs.items() if x['status']=='ok'}
  for t in screens:
   uid=t['id'];c=t['reference_id'];g=t['group']
   assert int(t['seed'])==seed and t['status'] in {'eligible','excluded'}
   if t['status']=='eligible':
    before=top/'data/models'/(uid+'.pdb')
    assert model(before)[0]==t['normalized_sha256']
   for stage in stages:
    key=dict(code=c,group=g,protocol=stage,seed=seed,id=uid)
    if t['status']!='eligible' or logs[uid,stage]['status']!='ok':
     missing.append(dict(**key,status='excluded' if t['status']!='eligible' else 'failed'));continue
    x=paired[uid,stage];after=top/'results'/stage/(uid+'.pdb')
    assert model(after)[0]==logs[uid,stage]['output_sha256']
    assert model(before)[0]==logs[uid,stage]['input_sha256']
    for v in groups[c]:
     ref=Path(v['reference_path']);assert reference(ref)[0]==v['sha256']
     a=compare(before,ref,c=='9EBV');b=compare(after,ref,c=='9EBV')
     record=dict(**key,copy_id=v['copy_id'],role=v['role'],reference_sha256=v['sha256'],
              input_sha256=model(before)[0],output_sha256=model(after)[0],d_clashscore=float(x['d_clashscore']))
     for col in METRICS+('lddt_excl_1_80','rmsd_excl_1_80'):
      if col in a:
       record['b_'+col]=a[col];record['a_'+col]=b[col];record['d_'+col]=b[col]-a[col]
       if v['role']=='locked' and col in METRICS:
        for tag in ('b_','a_','d_'):
         k=tag+col
         assert math.isclose(record[k],float(x[k]),rel_tol=0,abs_tol=1e-9),(uid,stage,k,record[k],x[k])
      else:
       for tag in ('b_','a_','d_'):record[tag+col]=''
     rows.append(record);index[c,g,stage,v['copy_id'],seed]=record
 means=[];ranges=[];attempts=[]
 for c,g,stage in itertools.product(NAMES,('full','portable'),stages):
  key=dict(code=c,group=g,protocol=stage)
  fail=[z for z in missing if all(z[k]==v for k,v in key.items())]
  attempts.append(dict(**key,eligible_seeds=2,complete_seeds=2-len(fail),missing_seeds='|'.join(str(z['seed']) for z in fail)))
  if fail:continue
  block={}
  for v in groups[c]:
   a,b=[index[c,g,stage,v['copy_id'],s] for s in (1,2)]
   row=dict(**key,copy_id=v['copy_id'],role=v['role'],clashscore_mean=(a['d_clashscore']+b['d_clashscore'])/2)
   for col in METRICS+('lddt_excl_1_80','rmsd_excl_1_80'):
    z='d_'+col
    row[z]=(a[z]+b[z])/2 if a[z]!='' else ''
   block[v['role']]=row;means.append(row)
  for col in METRICS+(('lddt_excl_1_80','rmsd_excl_1_80') if c=='9EBV' else ()):
   z='d_'+col;sign=-1 if col.startswith('rmsd') else 1
   values=[float(t[z]) for t in block.values()];locked=block['locked'][z]
   counts=[sign*v>0 for v in values]
   ranges.append(dict(**key,metric=col,n_references=len(values),comparison='|'.join(block.keys()),
          locked_change=locked,alternative_change=values[1] if len(values)>1 else '',
          minimum_change=min(values),maximum_change=max(values),minimum_gain=min(sign*x for x in values),
          maximum_gain=max(sign*x for x in values),all_improve=int(all(counts)),any_improve=int(any(counts)),
          gain_indicator_changes=int(any(counts)!=all(counts)),crosses_zero=int(min(values)<0<max(values))))
 total=[]
 for g,stage in itertools.product(('full','portable'),stages):
  for tier in ('primary','with_conditional'):
   ids=[c for c in NAMES if c!='9M6B' or tier!='primary']
   for policy in ('copies','copies_and_minor_site'):
    pool={c:[t for t in means if t['code']==c and t['group']==g and t['protocol']==stage and (policy!='copies' or t['role']!='minor_site')] for c in ids}
    ok=[c for c in ids if pool[c]];assert ok
    comb=list(itertools.product(*(pool[c] for c in ok)))
    for threshold in (0.,0.001,0.005):
     fn=lambda subset:sum(v['d_lddt']>threshold for v in subset)
     joint=lambda subset:sum(v['d_lddt']>threshold and v['clashscore_mean']<0 for v in subset)
     fixed=next(ss for ss in comb if all(t['role']=='locked' for t in ss))
     counts=[fn(ss) for ss in comb];both=[joint(ss) for ss in comb]
     med=[float(np.median([v['d_lddt'] for v in ss])) for ss in comb]
     total.append(dict(tier=tier,group=g,protocol=stage,policy=policy,lddt_threshold=threshold,n_candidates=len(ids),
        complete=len(ok),missing=len(ids)-len(ok),n_combinations=len(comb),locked_gains=fn(fixed),min_gains=min(counts),
        max_gains=max(counts),locked_joint=joint(fixed),min_joint=min(both),max_joint=max(both),
        locked_median=float(np.median([v['d_lddt'] for v in fixed])),min_median=min(med),max_median=max(med)))
 for name,records in [('attempts',attempts),('per_seed',rows),('seed_means',means),('ranges',ranges),('panel_bounds',total)]:
  produce(C/(name+'.csv'),csvbytes(records),CHECK)
 print('Verified' if CHECK else 'Scored',len(rows),'paired observations including reference alternatives.',len(missing),'missing target-seed-method-protocol pairs.')
 for t in total:
  if t['tier']=='primary' and t['protocol']=='qrnas' and t['lddt_threshold']==0:print(t)
if __name__=='__main__':
 if not __debug__:raise SystemExit('Enable assertions.')
 if '--selftest' in sys.argv:test();check_current()
 else:score()
