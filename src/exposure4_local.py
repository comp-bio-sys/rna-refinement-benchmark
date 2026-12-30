"""Smith-Waterman screens on forward RNA strings, with explicit gap/coverage accounting."""
from pathlib import Path
import csv,collections,io,gzip,hashlib,json,math,sys,os,time
from Bio.Align import PairwiseAligner
from exposure4_rfam import R,W,D,queries,seed_records,save,read,sha
H=D/'history'
S=Path(__file__).resolve().parents[1]/'work/expand/pdb_seqres.txt.gz'
if not S.exists():S=W/'pdb_seqres.txt.gz'
A=PairwiseAligner(mode='local',match_score=2,mismatch_score=-2,open_gap_score=-5,extend_gap_score=-1)
def align(q,s):
 # The first optimal traceback in the pinned implementation is deterministic.
 sol=A.align(q,s)
 if not sol.score:return (0,0,0,0,0,0,0,0,0)
 return traceback(q,s,sol[0])
def traceback(q,s,v):
 a,b=v.coordinates.tolist()
 m=w=g=op=0
 for i in range(1,len(a)):
  x=a[i]-a[i-1];y=b[i]-b[i-1]
  w+=max(x,y)
  if min(x,y):
   assert x==y
   m+=sum(c==d for c,d in zip(q[a[i-1]:a[i]],s[b[i-1]:b[i]]))
  else:g+=x+y;op+=1
 paired=w-g
 assert v.score==2*m-2*(paired-m)-g-4*op
 return (int(v.score),m,paired,w,op,a[0]+1,a[-1],b[0]+1,b[-1])
def flags(z,n):
 score,m,p,w,*_=z
 return (p*5>=n*4 and m*5>=4*w,p*5>=n*3 and m*5>=4*w,p*5>=n*4 and m*10>=9*w)
def report(k,q,ix,z):
 score,m,p,w,op,a,b,c,d=z
 return dict(query=k,ref_index=ix,sw=score,matches=m,paired=p,columns=w,gap_opens=op,q_start=a,q_end=b,r_start=c,r_end=d)
def load_pdb():
 refs=list(map(json.loads,gzip.open(H/'chains.jsonl.gz','rt')))
 acc=[set((H/f'{a}_accessions.txt').read_text().split()) for a in ('chai','boltz')]
 assert acc[0]<=acc[1]
 a=read(H/'coverage.csv')
 assert hashlib.file_digest(S.open('rb'),'sha256').hexdigest()==a[0]['pdb_seqres_sha256']
 seq=collections.defaultdict(list)
 with gzip.open(S,'rt') as f:
  for line in f:
   s=next(f).strip()
   if ' mol:na ' not in line or 'T' in s or not s:continue
   ix=line[1:].split()[0]
   if ix.split('_')[0].upper() in acc[1]:seq[s].append(ix)
 dig={sha(s):s for s in seq}
 assert len(dig)==len(refs)
 out=[]
 for r in refs:
  s=dig[r['digest']]
  assert len(s)==r['length'] and sorted(seq[s])==r['chains']
  out.append((s,any(x.split('_')[0].upper() in acc[0] for x in seq[s])))
 return out
def gzsave(name,rows):
 h=io.StringIO()
 w=csv.DictWriter(h,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 (R/name).write_bytes(gzip.compress(h.getvalue().encode(),mtime=0))
def pdb():
 refs=load_pdb()
 controls=[];rows=[]
 for k,(role,q) in queries().items():
  if role=='seed_positive':continue
  start=time.monotonic()
  vals=[align(q,s) for s,_ in refs]
  if role=='target':
   rows.extend(report(k,q,i,v) for i,v in enumerate(vals))
   if len(rows)==len(refs)*10:gzsave('pdb_tracebacks.csv.gz',rows)
  else:
   for label in ('chai','boltz'):
    pool=[v for (_,c),v in zip(refs,vals) if c or label=='boltz']
    cnt=[sum(x) for x in zip(*(flags(v,len(q)) for v in pool))]
    controls.append(dict(query=k,cutoff=label,n=len(q),n_refs=len(pool),best_score=max(v[0] for v in pool),hits_80_80=cnt[0],hits_60_80=cnt[1],hits_80_90=cnt[2]))
  print(k,len(vals),max(vals),round(time.monotonic()-start,2),flush=True)
 save(R/'shuffle_controls.csv',controls)
def rfam():
 lib=collections.defaultdict(list)
 for fam,name,label,s in seed_records():
  if s:lib[s].append((fam,name,label))
 refs=list(lib)
 gzsave('rfam_seed_index.csv.gz',[dict(ref_index=i,family=ac,name=name,label=label,length=len(s),digest=sha(s)) for i,s in enumerate(refs) for ac,name,label in lib[s]])
 print('Distinct Rfam seeds',len(refs),sum(map(len,refs)),flush=True)
 # Store all pairwise integer summaries. This also supports arbitrary downstream thresholds offline.
 with gzip.GzipFile(R/'rfam_tracebacks.csv.gz','wb',mtime=0) as f:
  with io.TextIOWrapper(f) as stream:
   w=csv.DictWriter(stream,fieldnames=report('', '',0,(0,)*9),lineterminator='\n');w.writeheader()
   for k,(role,q) in queries().items():
    if role!='target':continue
    start=time.monotonic();z=[align(q,s) for s in refs]
    w.writerows(report(k,q,i,v) for i,v in enumerate(z))
    print(k,len(z),max(z),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
 assert align('ACGU','ACGU')==(8,4,4,4,0,1,4,1,4)
 assert align('ACGU','GGGACGUCC')==(8,4,4,4,0,1,4,4,7)
 assert align('AAAA','CCCC')==(0,)*9
 if sys.argv[1:] not in (['pdb'],['rfam']):raise SystemExit('Specify pdb or rfam')
 (pdb if sys.argv[1]=='pdb' else rfam)()
