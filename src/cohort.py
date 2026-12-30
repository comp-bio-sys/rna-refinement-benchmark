"""Freeze a reproducible cohort before scoring any paired outcomes."""
import hashlib,sys
import pandas as pd
from coords import *
def digest(x):return hashlib.sha256(x).hexdigest()
def order(x,seed=120126):return digest(f'{seed}:{x}'.encode())
def writeids(name,ls):Path('data/'+name+'.txt').write_text('\n'.join(ls)+'\n')
def prepare(row):
 akeys,s,aa=read(row.model_path); bkeys,r,bb=read(row.reference_path,str(row.reference_chain))
 if len(set(q[0] for q in akeys))!=1: raise ValueError('multiple model chains')
 if s==r:i=j=0
 elif r in s and s.count(r)==1:i=s.index(r);j=0
 elif s in r and r.count(s)==1:i=0;j=r.index(s)
 else:raise ValueError('not an exact contiguous match')
 n=min(len(s),len(r)); seq=s[i:i+n]
 if n/max(len(s),len(r))<.90:raise ValueError('under 90% coverage')
 if not 25<=n<=120:raise ValueError('outside length range')
 a,b=aa[i:i+n],bb[j:j+n]
 assert seq==r[j:j+n]
 for entries,kind in [(b,'reference'),(a,'prediction')]:
  for atom in ['P','OP1','OP2']:entries[0].pop(atom,None)
  if any(set(rec)!=set(bases[base][3 if h==0 else 0:]) for h,(base,rec) in enumerate(zip(seq,entries))):raise ValueError('incomplete '+kind)
  if not np.isfinite(np.array([x for rec in entries for x in rec.values()])).all(): raise ValueError('nonfinite')
  if any(np.linalg.norm(np.subtract(entries[h-1]["O3'"],rec['P']))>4 for h,rec in enumerate(entries) if h):raise ValueError('chain discontinuity >4 A in '+kind)
 def fmt(k):return f'{k[0]}:{k[1]}{k[2].strip()}'
 maps=[dict(id=row.model_id,position=h+1,base=seq[h],source_model=fmt(akeys[i+h]),source_reference=fmt(bkeys[j+h])) for h in range(n)]
 return seq,a,b,maps,i,j,len(s),len(r)
def run(modern=False):
 path='modern_' if modern else ''
 for d in ['data/models','data/references']:Path(d).mkdir(exist_ok=True)
 if modern:
  df=pd.read_csv('data/modern/manifest.csv',keep_default_na=False)
  df['reference_chain']='*';df['pool']='RNA3D-Decoy';df['method_family']='deep learning'
 else:
  df=pd.concat([pd.read_csv('data/'+f+'/manifest.csv',keep_default_na=False) for f in ('puzzles','casp')],ignore_index=True)
  df=df[df['rank']==1]
 registry=[]; seen={}; mapping=[];references={}
 for row in df.sort_values('model_id').itertuples(index=False):
  out=row._asdict();mid=row.model_id;out['id']=mid
  registry.append(out)
  try:seq,a,b,maps,i,j,n1,n2=prepare(row)
  except ValueError as ex:out['exclusion']=str(ex);continue
  phash=digest(np.array(sorted(tuple(v) for x in a for v in x.values()),dtype='<f8').tobytes())
  out.update(length=len(seq),sequence=seq,n_atoms=sum(map(len,a)),coord_hash=phash,model_offset=i,reference_offset=j,model_nt=n1,reference_nt=n2)
  key=(row.target,phash)
  if key in seen:out['exclusion']='duplicate coordinates';out['duplicate_of']=seen[key];continue
  seen[key]=mid
  out['exclusion']=''
  rfile=Path('data/references')/(row.target+'.pdb')
  if row.target in references:assert references[row.target]==(seq,b)
  else:write(rfile,seq,b);references[row.target]=(seq,b)
  write('data/models/'+mid+'.pdb',seq,a);mapping.extend(maps)
  out['block']={'PZ16a':'PZ16','PZ16b':'PZ16','R1263':'ZTP','R1264':'ZTP','R1209':'RRE','R1296':'RRE'}.get(row.target,row.target)
 allrows=pd.DataFrame(registry)
 print(pd.crosstab(allrows.exclusion,allrows.pool))
 d=allrows[allrows.exclusion==''].copy()
 print(pd.crosstab(d.target,d.method_family).to_string(),len(d))
 allrows.to_csv('data/'+path+'screening.csv',index=False)
 pd.DataFrame(mapping).to_csv('data/'+path+'mapping.csv',index=False)
 if modern:
  writeids('modern',list(d.id));d.to_csv('data/modern_cohort.csv',index=False);return
 def sample(dd,n,seed):
  ss=dd.assign(o=dd.id.map(lambda x:order(x,seed))).sort_values('o')
  ss['round']=ss.groupby('target').cumcount()
  return ss.sort_values(['round','o']).id.tolist()[:n]
 assert len(d)>=150
 panels=[sample(g,75,120126) for _,g in d.groupby('pool')]
 assert min(map(len,panels))==75
 panel=[x for pair in zip(*panels) for x in pair]
 d['panel']=d.id.isin(panel)
 d['sensitivity']=d.id.isin(sample(d[d.panel],30,772))
 d['alternate']=d.id.isin(sum([sample(g,75,4817) for _,g in d.groupby('pool')],[]))
 d.to_csv('data/cohort.csv',index=False)
 writeids('panel',panel);writeids('pilot',panel[:50]);writeids('smoke',panel[:3]);writeids('sensitivity',list(d[d.sensitivity].id))
 writeids('audit',panel+sorted(set(d.id)-set(panel)))
 writeids('extension',sorted(set(d.id)-set(panel)))
if __name__=='__main__':run('--modern' in sys.argv)
