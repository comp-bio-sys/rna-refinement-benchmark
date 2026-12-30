"""Public CASP16 predictions, experimental structures and method descriptions."""
from pathlib import Path
import subprocess as sp, concurrent.futures as cf, hashlib, csv
root='https://predictioncenter.org/'
targets='R1205 R1209 R1211 R1261 R1262 R1263 R1264 R1288 R1293 R1296 R1271 R1255 R1256'.split()
files={f'data/casp/{t}.tar.gz':root+f'download_area/CASP16/predictions/RNA/{t}.tar.gz' for t in targets}
files['data/casp/references.tgz']=root+'download_area/CASP16/targets/casp16.targets_RNA.tgz'
files['work/casp/summary.html']=root+'casp16/targetlist.cgi'
files['work/casp/groups.html']=root+'casp16/docs.cgi?view=groupsbyname'
files['work/casp/abstracts.pdf']=root+'casp16/doc/CASP16_Abstracts.pdf'
files['work/casp/rna.html']=root+'casp16/rna_results.cgi'
for code in '9CFN 9C2K 9DCF 9BZC 9BZ1 8VQV 8VVJ 9C75'.split():
 files[f'work/casp/{code}.json']='https://data.rcsb.org/rest/v1/core/entry/'+code
def get(item):
 f,url=item
 p=Path(f)
 p.parent.mkdir(parents=True,exist_ok=True)
 if not p.exists():
  cp=sp.run(['curl','-fLsS','--connect-timeout','20','--max-time','260','--retry','2',url,'-o',f+'.part'])
  if cp.returncode: return f,url,'FAILED'
  Path(f+'.part').replace(p)
 print(f,p.stat().st_size,flush=True)
 return f,url,hashlib.sha256(p.read_bytes()).hexdigest()
if __name__=='__main__':
 Path('data/casp').mkdir(parents=True,exist_ok=True)
 with cf.ThreadPoolExecutor(5) as pool, open('data/casp/origins.csv','w') as fout:
  wr=csv.writer(fout);wr.writerow(['path','url','sha256']);wr.writerows(pool.map(get,files.items()))
