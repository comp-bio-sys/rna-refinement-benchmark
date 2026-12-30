"""Public bibliographic labels only for the existing reference panels."""
from select5_fetch import D,M,R,read,save,fetch,json,Path,urllib
def getids():
 ids=set()
 for name,key in [('puzzles/manifest.csv','reference_id'),('casp/manifest.csv','reference_id'),('modern/study_blocks.csv','reference_id'),('expansion/targets.csv','code')]:
  ids.update(r[key].upper() for r in read(Path('data')/name) if len(r[key])==4)
 return sorted(ids)
def main():
 ids=getids();rows=[]
 for i in range(0,len(ids),30):
  group=ids[i:i+30]
  q='{entries(entry_ids:%s){rcsb_id struct{title} rcsb_primary_citation{pdbx_database_id_DOI title}}}'%json.dumps(group,separators=(',',':'))
  f=M/f'prior_{i:03}.json'
  fetch('https://data.rcsb.org/graphql?query='+urllib.parse.quote(q),f)
  d=json.loads(f.read_text())['data']['entries']
  assert {x['rcsb_id'] for x in d}==set(group)
  for t in d:
   pub=t['rcsb_primary_citation'] or {}
   rows.append(dict(code=t['rcsb_id'],title=t['struct']['title'],doi=(pub.get('pdbx_database_id_DOI') or '').lower(),citation=pub.get('title','')))
 save(M/'prior_publications.csv',rows)
if __name__=='__main__':main()
