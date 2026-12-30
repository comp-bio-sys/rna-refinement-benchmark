"""Build the inspected public US-align revision in an isolated working directory."""
from pathlib import Path
import subprocess,tarfile,sys,json,hashlib,shutil,re,urllib.parse
from select5_fetch import D,M,R,fetch
from select5_coords import sha
S=D/'scaffold';T=R/'scaffold'
COMMIT='23f14ffcf8647f2dc1c0e01043db3a7f3a661c28'
ARCHIVE='2d485ac1e10ce04ce78372d4c7ea9b59567cffe3fa0463882b17bd71e9f79765'
URL='https://codeload.github.com/pylelab/USalign/tar.gz/'+COMMIT
def compile_at(dest):
 archive=S/'USalign.tar.gz'
 assert sha(archive)==ARCHIVE
 dest.mkdir(parents=True,exist_ok=True)
 with tarfile.open(archive) as tf:
  for t in tf:
   name=t.name.split('/')[-1]
   if t.isfile() and re.fullmatch(r'\w+\.h|USalign\.cpp|LICENSE',name):
    with tf.extractfile(t) as a,(dest/name).open('wb') as b:shutil.copyfileobj(a,b)
 cmd=['c++','-O2','-std=c++14','USalign.cpp','-o','USalign']
 subprocess.run(cmd,cwd=dest,check=True)
 print('Built',COMMIT,sha(dest/'USalign'))
if __name__=='__main__':
 if '--metadata' in sys.argv:
  q='{entries(entry_ids:["4FE5","5KPY","1F1T","1Q8N","2KTZ","3FO4"]){rcsb_id struct{title} rcsb_accession_info{initial_release_date} rcsb_primary_citation{pdbx_database_id_DOI title} polymer_entities{entity_poly{type rcsb_sample_sequence_length} rcsb_entity_source_organism{ncbi_scientific_name}}}}'
  fetch('https://data.rcsb.org/graphql?query='+urllib.parse.quote(q),S/'public_controls.json')
  for x in json.loads((S/'public_controls.json').read_text())['data']['entries']:print(x['rcsb_id'],x['struct']['title'][:110],x['polymer_entities'])
 else:compile_at(S/'build')
