"""Recompute v4 proximity scores on metadata-admitted, complete reference chains."""
from pathlib import Path
import collections,csv,gzip,hashlib,io,json,sys,subprocess,time
from select5_allowed import D,M,R,MOTIF,location,save,read
from exposure4_local import load_pdb,seed_records,A,align,traceback,flags,report,sha
from expansion_history import nearest
W=Path('work/exposure4')
H=Path('data/expansion/history')
def candidates():
 return [x for x in read(R/'coordinate_qc.csv') if x['chain']]
def unique():
 ids=collections.defaultdict(list)
 for r in candidates():ids[r['sequence']].append(r['code'])
 return [(s,k) for s,k in sorted(ids.items(),key=lambda x:(len(x[0]),x[1][0])) if len(sys.argv)<3 or set(k)&set(sys.argv[2:])]
def portable_cwd(path):
 data=path.read_bytes().splitlines(keepends=True)
 ix,=[i for i,line in enumerate(data) if line.startswith(b'# Current dir:')]
 data[ix]=b'# Current dir:     PROJECT\n'
 path.write_bytes(b''.join(data))
def scan():
 out=D/'cm';out.mkdir(parents=True,exist_ok=True)
 d={r['code']:r['sequence'] for r in candidates()}
 (out/'queries.fa').write_text(''.join(f'>{k}\n{s}\n' for k,s in d.items()))
 subprocess.run([W/'bin/cmscan','--cut_ga','--toponly','--noali','--cpu','2','--tblout',out/'matches.tbl','-o',out/'scan.log',W/'Rfam.cm',out/'queries.fa'],check=True)
 portable_cwd(out/'matches.tbl')
 assert sum(line.startswith('Query:') for line in (out/'scan.log').read_text().splitlines())==len(d)
 admitted={k:set((H/f'{k}_accessions.txt').read_text().split()) for k in ('chai','boltz')}
 links=collections.defaultdict(set)
 with gzip.open(W/'Rfam.pdb.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):links[r['rfam_acc']].add(r['pdb_id'].upper())
 hits=[]
 for line in (out/'matches.tbl').read_text().splitlines():
  if not line.strip() or line.startswith('#'):continue
  name,fam,q,_,kind,ma,mb,qa,qb,strand,trunc,passno,gc,bias,score,evalue,inc,desc=line.split(maxsplit=17)
  assert q in d and strand=='+' and inc=='!'
  hits.append(dict(code=q,family=fam,name=name,query_start=qa,query_end=qb,span_fraction=(int(qb)-int(qa)+1)/len(d[q]),bits=score,evalue=evalue,
   chai_older='|'.join(sorted(links[fam]&admitted['chai'])),boltz_older='|'.join(sorted(links[fam]&admitted['boltz']))))
 if hits:save(R/'cm_hits.csv',hits)
 else:(R/'cm_hits.csv').write_text('code,family,name,query_start,query_end,span_fraction,bits,evalue,chai_older,boltz_older\n')
 print([(x['code'],x['family'],bool(x['boltz_older'])) for x in hits],flush=True)
def cache(key,q):
 return D/'alignment_cache'/f'{key}_{sha(q)}.csv.gz'
def store(key,q,rows):
 f=cache(key,q);f.parent.mkdir(exist_ok=True,parents=True)
 s=io.StringIO();w=csv.DictWriter(s,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 f.write_bytes(gzip.compress(s.getvalue().encode(),mtime=0))
def pdb():
 refs=load_pdb();lib=list(map(json.loads,gzip.open(H/'chains.jsonl.gz','rt')))
 acc={k:set((H/f'{k}_accessions.txt').read_text().split()) for k in ('chai','boltz')}
 maps={k:{i:[n for n in r['chains'] if n.split('_')[0].upper() in acs] for i,r in enumerate(lib)} for k,acs in acc.items()}
 for q,ids in unique():
  if cache('pdb',q).exists():continue
  start=time.monotonic();vals=[align(q,s) for s,_ in refs]
  rows=[report(ids[0],q,i,v) for i,v in enumerate(vals)]
  metrics=[]
  for k,subset in maps.items():
   allseq={s:sorted(subset[i]) for i,(s,_) in enumerate(refs) if subset[i]}
   z=nearest(q,allseq)
   matches=sum(bool(subset[i]) and flags(v,len(q))[0] for i,v in enumerate(vals))
   metrics.append(dict(digest=sha(q),window=k,**z))
   print(ids,k,len(q),z['max_global_similarity'],z['longest_fraction'],matches,round(time.monotonic()-start,1),flush=True)
  cache('pdb',q).parent.mkdir(exist_ok=True,parents=True)
  save(cache('global',q).with_suffix(''),metrics);store('pdb',q,rows)
def rfam():
 refs=list(dict.fromkeys(s for _,_,_,s in seed_records() if s))
 assert len(refs)==80661
 for q,ids in unique():
  if cache('rfam',q).exists():continue
  start=time.monotonic();rows=[];n=len(q);strict_n=0
  # All possible 80/80 hits score >= .48*n, even with one gap per nonmatch.
  for i,s in enumerate(refs):
   if 5*len(s)<4*n or 100*A.score(q,s)<48*n:continue
   v=align(q,s);hits=flags(v,n);strict_n+=hits[2]
   rows.append(report(ids[0],q,i,v))
  print(ids,len(q),len(rows),'80/90',strict_n,round(time.monotonic()-start,1),flush=True)
  if not rows:rows=[report(ids[0],q,-1,(0,)*9)]
  store('rfam',q,rows)
if __name__=='__main__':{'pdb':pdb,'rfam':rfam,'cm':scan}[sys.argv[1]]()
