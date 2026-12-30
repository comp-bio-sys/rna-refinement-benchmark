"""Integration test on two completed earlier seeds. No new or surrogate inference outputs."""
from pathlib import Path
import tempfile,contextlib,io
import select5_rescore as s
from select5_coords import R,sha,read,save
from unittest.mock import patch
codes=['8ZNQ','23JZ','9HRO','8ITS','9XAL']
roots={'results/run5s1':Path('results/expanded'),'results/run5s2':Path('results/seed2')}
def path(key):
 return roots.get(str(key),Path(key))
def data(f):
 rows=read(f)
 if f.name=='screening.csv':return [r for r in rows if r['reference_id'] in codes and r['group']!='mixed']
 return rows
def check():
 with tempfile.TemporaryDirectory(dir=R) as temp:
  target=Path(temp);records=[]
  for c in codes:
   ref=Path('data/expansion/references')/('X_'+c+'.pdb')
   records.append(dict(code=c,copy_id=c+'_original',role='locked',reference_path=str(ref),sha256=sha(ref)))
  save(target/'instances.csv',records)
  with patch.multiple(s,C=target,NAMES=codes,read=data,Path=path,CHECK=False),contextlib.redirect_stdout(io.StringIO()):
   s.score()
  stats=read(target/'panel_bounds.csv');old=read(Path('results/exposure4/effects.csv'))
  checked=0
  for x in stats:
   if x['policy']!='copies' or x['tier']!='primary' or float(x['lddt_threshold'])!=0:continue
   z,=[t for t in old if t['subset']=='family' and t['group']==x['group'] and t['protocol']==x['protocol'] and t['seed']=='mean_of_1_2']
   assert int(x['n_combinations'])==1 and int(x['complete'])==int(z['complete'])==5
   assert int(x['locked_gains'])==int(z['lddt_up']) and int(x['locked_joint'])==int(z['both'])
   assert abs(float(x['locked_median'])-float(z['median_lddt']))<1e-10
   checked+=1
  assert checked==8
  print('Reproduced all eight earlier two-seed, five-reference aggregate rows across two predictors and four protocols.')
if __name__=='__main__':check()
