"""Preserve non-sequence evidence and dated public PDB exemplars for retrospective exposure checks."""
import collections,csv,gzip,hashlib,io,json,sys,subprocess
from pathlib import Path
from exposure4_rfam import R,W,D,save,read
H=D/'history'
def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decode(p):
 with gzip.open(p,'rt') as f:return list(csv.DictReader(f,delimiter='\t' if p.name=='Rfam.pdb.gz' else ','))
def strict():
 summary=[]
 for k in ('chai','boltz'):
  raw=json.loads((W/(k+'_strict_ids.json')).read_text())
  old=set((H/f'{k}_accessions.txt').read_text().split())
  new={r['identifier'] for r in raw['result_set']}
  assert len(new)==raw['total_count'] and new==old
  q=json.loads((W/f'{k}_strict_query.json').read_text())
  summary.append(dict(window=k,cutoff=q['query']['nodes'][0]['parameters']['value'],inclusive_n=len(old),strict_n=len(new),
     set_symmetric_difference=len(old^new),sorted_accessions_sha256=hashlib.sha256(''.join(i+'\n' for i in sorted(new)).encode()).hexdigest(),
     strict_query=json.dumps(q,separators=(',',':'))))
 save(R/'boundaries.csv',summary)
def catalogue():
 records=[]
 for key in ('boltz','chai'):
  for part in ('main','release'):
   x=json.loads((W/(key+'_'+part+'.json')).read_text())
   assert not x['truncated']
   for row in x['tree']:
    if row['type']=='blob':records.append(dict(model=key,version=part,commit=x['sha'],path=row['path'],blob=row['sha'],bytes=row.get('size','')))
 save(R/'source_tree.csv',records)
 assets=[]
 for key in ('boltz','chai'):
  for rel in json.loads((W/(key+'_releases.json')).read_text()):
   assets.append(dict(model=key,tag=rel['tag_name'],date=rel['published_at'],assets=len(rel['assets']),url=rel['html_url']))
 save(R/'release_assets.csv',assets)
 hf=json.loads((W/'boltz_hf.json').read_text())
 save(R/'weight_assets.csv',[dict(model='boltz',version=hf['sha'],path=x['rfilename'],url='https://huggingface.co/'+hf['id']+'/tree/'+hf['sha']) for x in hf['siblings']]+
      [dict(model='chai',version='0.6.1',path=x['name'],url=x['url']) for x in json.loads((D.parent/'local_chai/assets.json').read_text())])
 ids=[]
 for name in ('test_ids.txt','validation_ids.txt','casp15_ids.txt'):
  x=W/name
  values=x.read_text().split()
  blob=hashlib.sha1(b'blob '+str(x.stat().st_size).encode()+b'\0'+x.read_bytes()).hexdigest()
  assert len([r for r in records if r['model']=='boltz' and r['path']=='scripts/train/assets/'+name and r['blob']==blob])==2
  ids.extend(dict(filename=name,id=v) for v in values)
 save(R/'public_split_ids.csv',ids)
def collect():
 lib=list(map(json.loads,gzip.open(H/'chains.jsonl.gz','rt')))
 seq=decode(R/'pdb_tracebacks.csv.gz')
 fam={r['family'] for r in read(R/'family_hits.csv') if r['role']=='target'}
 famlinks=[r for r in decode(W/'Rfam.pdb.gz') if r['rfam_acc'] in fam]
 save(R/'family_pdb.csv',[{k:x[k] for k in ('rfam_acc','pdb_id','chain','pdb_start','pdb_end','bit_score','evalue_score')} for x in famlinks])
 needed=set(t['pdb_id'].upper() for t in famlinks)
 for window in ('boltz','chai'):
  allow=set((H/f'{window}_accessions.txt').read_text().split())
  ids={i:sorted(n for n in r['chains'] if n.split('_')[0].upper() in allow) for i,r in enumerate(lib)}
  for t in read(D/'targets.csv'):
   n=int(t['length']);code=t['code']
   rr=[x for x in seq if x['query']==code and ids[int(x['ref_index'])]]
   top=max(int(x['sw']) for x in rr)
   # Date the best-score representative plus all 80/80 matches.
   best=min((x for x in rr if int(x['sw'])==top),key=lambda x:int(x['ref_index']))
   needed.add(ids[int(best['ref_index'])][0].split('_')[0].upper())
   for x in rr:
    if int(x['paired'])*5>=4*n and int(x['matches'])*5>=4*int(x['columns']):
     needed.update(c.split('_')[0].upper() for c in ids[int(x['ref_index'])])
   # Date one representative for the broadest qualifying local comparison.
   medium=[x for x in rr if int(x['paired'])*5>=3*n and int(x['matches'])*5>=4*int(x['columns'])]
   if medium:
    x=max(medium,key=lambda v:int(v['sw']))
    needed.add(ids[int(x['ref_index'])][0].split('_')[0].upper())
 for r in read(H/'neighbours.csv'):
  if r['set']=='replication':
   for k in ('nearest','longest_example'):needed.add(r[k].split('_')[0].upper())
 return sorted(needed)
def dates(refresh):
 entries=collect()
 print('Dating',len(entries),'PDB accessions.',flush=True)
 def date(s):
  return '-'.join([s[:4],s[4:6],s[6:]])
 out=[]
 for i in range(0,len(entries),15):
  ids=entries[i:i+15]
  url='https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'+','.join(ids).lower()
  cache=W/(f'pdbe_{i:03}.json')
  if refresh:subprocess.run(['curl','-fsSL','--retry','3','--max-time','60',url,'-o',cache],check=True)
  d=json.loads(cache.read_text())
  assert set(k.upper() for k in d)==set(ids)
  for key in ids:
   item,=d[key.lower()]
   out.append(dict(code=key,release=date(item['release_date']),deposited=date(item['deposition_date']),revision=date(item['revision_date']),
                 method=' / '.join(item['experimental_method']),source='https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'+key.lower()))
 save(R/'dated_exemplars.csv',out)
def seed_check():
 names={r['name']:r['family'] for r in read(R/'family_hits.csv')}
 assert len(names)>=3
 with gzip.open(W/'Rfam.cm.gz','rt',encoding='latin1') as f:
  cms=[line.split()[1] for line in f if line.startswith('ACC ') and line.split()[1].startswith('RF')]
 assert len(set(cms))==4108 and set(names.values())<=set(cms)
 print('Distinct Rfam models',len(set(cms)))
def target_dates():
 import gemmi
 out=[]
 for t in read(D/'targets.csv'):
  f=D/'depositions'/(t['code']+'.cif.gz')
  assert digest(f)==t['sha256']
  block=gemmi.cif.read_file(str(f)).sole_block()
  release=min(block.find_values('_pdbx_audit_revision_history.revision_date'))
  assert release==t['release']
  out.append(dict(code=t['code'],release=release,deposited=block.find_value('_pdbx_database_status.recvd_initial_deposition_date'),source=t['source'],sha256=t['sha256']))
 save(R/'target_dates.csv',out)
if __name__=='__main__':
 strict();catalogue();dates('--refresh-dates' in sys.argv);seed_check();target_dates()
