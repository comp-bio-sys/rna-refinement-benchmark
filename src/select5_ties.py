"""Check whether another optimal traceback changes exposure on the five selected RNAs."""
from select5_screen import load_pdb,seed_records,D,R,read,sha,cache,A,traceback,flags,save
from pathlib import Path
import pandas as pd
import sys
def rerun():
 pdb=load_pdb();rf=list(dict.fromkeys(s for _,_,_,s in seed_records() if s))
 rows=[]
 for t in read(D/'targets.csv'):
  c=t['code'];q=t['sequence'];n=len(q)
  for tag in ('pdb','rfam'):
   z=pd.read_csv(cache(tag,q))
   # The identity-80 rule can score no lower than 0.6 per column.
   # The identity-90 rule can score no lower than 1.3 per column.
   minimum=(48 if tag=='pdb' else 104)*n
   z=z[(z.sw*100>=minimum)&(z.ref_index>=0)]
   checked=0;ties=0;paths=0;positive=0;other=0
   for x in z.itertuples():
    s=rf[x.ref_index] if tag=='rfam' else pdb[x.ref_index][0]
    if len(s)*5<4*n:continue
    opt=A.align(q,s);assert opt.score==x.sw
    hits=[]
    for y in opt:
     v=traceback(q,s,y)
     if not hits:assert v==(x.sw,x.matches,x.paired,x.columns,x.gap_opens,x.q_start,x.q_end,x.r_start,x.r_end)
     hits.append(flags(v,n)[2 if tag=='rfam' else 0])
    checked+=1;ties+=int(len(hits)>1);paths+=len(hits);positive+=hits[0];other+=any(hits)
   rows.append(dict(code=c,library=tag,n_distinct_subjects=len(rf if tag=='rfam' else pdb),enumerated_subjects=checked,
                tied_subjects=ties,paths=paths,positive_on_first=positive,positive_on_any=other))
 save(R/'selected_ties.csv',rows)
if __name__=='__main__':
 if '--verify' not in sys.argv:rerun()
 rows=read(R/'selected_ties.csv');assert len(rows)==10
 for r in rows:
  assert int(r['paths'])>=int(r['enumerated_subjects'])>=int(r['tied_subjects']) and not int(r['positive_on_first'])
  if int(r['positive_on_any']):print('Alternate-optimum flag',r)
 print('Checked tied-optimum summary for',len(rows),'target/library pairs')
