"""Cross-panel similarities use reference metadata and sequences only."""
from select5_allowed import D,M,R,MOTIF,location,save,read
from modern_select import previous,aligner
from exposure4_local import align,flags
import difflib
from pathlib import Path
import collections
def inputs():
 old,seq=previous()
 for r in read(Path('data/modern/screening.csv')):
  if r['selection']=='included':seq['modern:'+r['code']]=r['sequence']
 for r in read(Path('data/cohort.csv')):seq['panel:'+r['target']]=r['sequence']
 for r in read(Path('data/expansion/targets.csv')):seq['v3:'+r['code']]=r['sequence']
 return {k:v for k,v in seq.items() if v}
def calc():
 seq=inputs();new={r['code']:r['sequence'] for r in read(R/'coordinate_qc.csv') if r['chain']}
 rows=[]
 for c,s in new.items():
  for k,b in {**seq,**new}.items():
   if k==c:continue
   exact=difflib.SequenceMatcher(None,s,b,autojunk=False).find_longest_match().size
   sim=1+aligner.score(s,b)/max(len(s),len(b))
   v=align(s,b);is_local=flags(v,len(s))[0]
   rows.append(dict(code=c,other=k,other_set='candidate' if k in new else 'prior',other_length=len(b),similarity=sim,longest_exact=exact,
      query_exact_fraction=exact/len(s),contains=int(exact==min(len(s),len(b))),local_identity=v[1]/max(v[3],1),local_paired_coverage=v[2]/len(s),
      reject=int(sim>=.8 or exact/len(s)>=.8 or is_local)))
 return rows
if __name__=='__main__':
 rows=calc()
 save(D/'similarity.csv',rows)
 print([(x['code'],x['other']) for x in rows if x['other_set']=='prior' and x['reject']])
