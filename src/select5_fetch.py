"""Public ID and bibliographic metadata search before coordinates are admitted."""
from pathlib import Path
import csv,hashlib,io,json,re,subprocess,urllib.parse,sys
D=Path('data/extension5');M=D/'metadata';R=Path('results/select5')
def save(p,rows):
 with p.open('w',newline='') as h:
  w=csv.DictWriter(h,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
def read(p):
 with p.open() as f:return list(csv.DictReader(f))
def fetch(url,p):
 assert url.startswith(('https://search.rcsb.org/','https://data.rcsb.org/','https://files.rcsb.org/','https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'))
 if not p.exists():
  dest=p.with_suffix(p.suffix+'.tmp')
  subprocess.run(['curl','-fsSL','--max-time','60','--retry','2',url,'-o',dest],check=True)
  dest.replace(p)
def search():
 q=json.loads(Path('data/expansion/query.json').read_text())
 nodes=q['query']['nodes']
 nodes[2]['parameters']['attribute']='rcsb_entry_info.polymer_entity_count'
 nodes[3]['parameters']['value'].update({'from':20,'to':120})
 s=json.dumps(q,separators=(',',':'))
 (M/'query.json').write_text(s)
 fetch('https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(s),M/'rcsb.json')
 ids=[x['identifier'] for x in json.loads((M/'rcsb.json').read_text())['result_set']]
 old=[x['identifier'] for x in json.loads(Path('data/expansion/rcsb.json').read_text())['result_set']]
 print('Total, new, old outside',len(ids),len(set(ids)-set(old)),len(set(old)-set(ids)),flush=True)
 return sorted(set(ids)-set(old))
def meta(ids):
 for j in range(0,len(ids),30):
  group=ids[j:j+30]
  query='''{entries(entry_ids:%s){rcsb_id struct{title} rcsb_accession_info{initial_release_date deposit_date} exptl{method} rcsb_entry_info{resolution_combined deposited_polymer_entity_instance_count} rcsb_primary_citation{pdbx_database_id_DOI title} polymer_entities{entity_poly{rcsb_sample_sequence_length} rcsb_entity_source_organism{ncbi_scientific_name} rcsb_polymer_entity{pdbx_description}}}}''' %json.dumps(group,separators=(',',':'))
  f=M/f'graph_{j:03}.json'
  fetch('https://data.rcsb.org/graphql?query='+urllib.parse.quote(query),f)
  d=json.loads(f.read_text())
  assert 'errors' not in d,str(d)[:400]
  assert set(r['rcsb_id'] for r in d['data']['entries'])==set(group)
  print('metadata:',j,len(group),flush=True)
if __name__=='__main__':
 M.mkdir(exist_ok=True,parents=True);R.mkdir(exist_ok=True,parents=True)
 ids=search();meta(ids)
