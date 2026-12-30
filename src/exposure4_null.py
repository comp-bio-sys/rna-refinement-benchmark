"""Composition-only negative controls for exact Rfam seed traceback screens."""
import collections,sys,time
from concurrent.futures import ProcessPoolExecutor
from exposure4_local import align,A,flags,seed_records,queries,save,R,read,W
def run(part):
 refs=sorted({s for _,_,_,s in seed_records() if s})
 records=[]
 for pos,(k,(role,q)) in enumerate(queries().items()):
  if role!='mononucleotide_shuffle' or pos%3!=part:continue
  t=time.monotonic();n=len(q);cnt=[0,0]
  # At >=80% identity over all columns and paired coverage >=80%, the score
  # must be >=0.6*columns >=0.48*n, even if every nonmatch is a gap open.
  for s in refs:
   if len(s)*5<4*n:continue
   if A.score(q,s)*100<48*n:continue
   v=flags(align(q,s),n)
   cnt[0]+=v[0];cnt[1]+=v[2]
  records.append(dict(query=k,n=n,n_refs=len(refs),hits_80_80=cnt[0],hits_80_90=cnt[1]))
  print(k,cnt,round(time.monotonic()-t,2),flush=True)
  save(W/f'rfam_null_{part}.csv',records)
 return records
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=3) as pool:
  final=sorted([row for part in pool.map(run,range(3)) for row in part],key=lambda v:v['query'])
 assert len(final)==100
 save(R/'rfam_shuffle_controls.csv',final)
