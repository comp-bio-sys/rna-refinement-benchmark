"""Run Infernal against a fixed Rfam 14.9 catalogue entirely locally."""
import csv,gzip,hashlib,io,json,os,random,shutil,subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]
W=root/'work/exposure4'
R=root/'results/exposure4'
D=root/'data/expansion'
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def save(p,rows):
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
def sha(x):return hashlib.sha256(x.encode()).hexdigest()
def seed_records():
 fam=None
 with gzip.open(W/'Rfam.seed.gz','rt',encoding='latin1') as f:
  for line in f:
   if line.startswith('#=GF AC'):fam=line.split()[2]
   if line.startswith('#=GF ID'):name=line.split()[2]
   if not line.startswith(('#','//')) and line.strip():
    label,s=line.strip().split()
    yield fam,name,label,s.replace('.','').replace('-','').upper().replace('T','U')
def queries():
 q={r['code']:r['sequence'] for r in read(D/'targets.csv')}
 checks={}
 for fam,name,label,s in seed_records():
  if fam in {'RF00167','RF00174','RF01786'} and fam not in checks and set(s)<=set('ACGU'):
   checks[fam]=s
 assert len(checks)==3
 d={k:('target',s) for k,s in q.items()}
 for fam,s in sorted(checks.items()):d['positive_'+fam]=('seed_positive',s)
 for k,s in q.items():
  for i in range(10):
   rng=random.Random('exposure4:%s:%s'%(k,i))
   x=list(s);rng.shuffle(x)
   assert sorted(x)==sorted(s) and ''.join(x)!=s
   d[f'shuffle_{k}_{i:02}']=('mononucleotide_shuffle',''.join(x))
 return d
def main():
 d=queries()
 (W/'scan.fa').write_text(''.join(f'>{k}\n{s}\n' for k,(_,s) in d.items()))
 save(R/'family_queries.csv',[dict(query=k,role=role,length=len(s),digest=sha(s)) for k,(role,s) in d.items()])
 if not (W/'Rfam.cm.i1m').exists():
  with gzip.open(W/'Rfam.cm.gz','rb') as f,(W/'Rfam.cm').open('wb') as g:shutil.copyfileobj(f,g)
  subprocess.run(['bin/cmpress','-F','Rfam.cm'],cwd=W,check=True)
 cmd=['bin/cmscan','--cut_ga','--toponly','--noali','--cpu','2','--tblout','scan.tbl','-o','scan.log','Rfam.cm','scan.fa']
 print('Scanning',len(d),'sequences',flush=True)
 subprocess.run(cmd,cwd=W,check=True)
 assert sum(line.startswith('Query:') for line in (W/'scan.log').read_text().splitlines())==len(d)
 print((W/'scan.tbl').read_text()[:2500])
 hits=[]
 for line in (W/'scan.tbl').read_text().splitlines():
  if not line.strip() or line.startswith('#'):continue
  name,fam,q,_,kind,ma,mb,qa,qb,strand,trunc,passno,gc,bias,score,evalue,inc,desc=line.split(maxsplit=17)
  assert q in d and strand=='+'
  hits.append(dict(query=q,role=d[q][0],family=fam,name=name,kind=kind,model_start=ma,model_end=mb,query_start=qa,query_end=qb,
           span_fraction=(int(qb)-int(qa)+1)/len(d[q][1]),truncating=trunc,bits=score,evalue=evalue,inc=inc))
 save(R/'family_hits.csv',hits)
 print('Positive controls:',sum(r['query']=='positive_'+r['family'] for r in hits))
if __name__=='__main__':main()
