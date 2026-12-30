"""Enumerate CASP16 Server/Server-E models and associate competition targets."""
import csv,tarfile,re,json
from pathlib import Path
from casp_download import targets,files
base=Path('data/casp')
pdb=dict(zip('R1205 R1209 R1211 R1261 R1262 R1263 R1264 R1296'.split(),'9CFN 9C2K 9DCF 9BZC 9BZ1 8VQV 8VVJ 9C75'.split()))
groups={}
for r in Path('work/casp/groups.html').read_text(encoding='latin1').split('</tr>'):
 g=re.findall('<td title="Group (?:Name|Code|Type)".*?>(?:<b>)?([^<]+)',r)
 if len(g)==3 and g[2].strip().startswith('Server'): groups[g[1]]=g[0]
methods={'028':('deep learning',181),'052':('deep learning',247),'094':('physics',93),'110':('deep learning',153),'267':('deep learning',129),'304':('deep learning',14),'306':('physics',93),'450':('deep learning',184),'456':('deep learning',247)}
def writefile(t,m,out):
 out.parent.mkdir(parents=True,exist_ok=True)
 out.write_bytes(t.extractfile(m).read())
refs={}
with tarfile.open(base/'references.tgz') as t:
 for f in t:
  name=Path(f.name).stem.split('_')[0]
  if name not in targets or ('_' in Path(f.name).name and not f.name.endswith(('_1.pdb','updated.pdb'))):continue
  refs[name]=base/'ref'/Path(f.name).name;writefile(t,f,refs[name])
rows=[]
for target in targets:
 arch=base/(target+'.tar.gz')
 if not arch.exists(): continue
 refid=pdb.get(target,''); res=json.load(open('work/casp/'+refid+'.json'))['rcsb_entry_info']['resolution_combined'][0] if refid else ''
 with tarfile.open(arch) as t:
  for f in t:
   m=re.fullmatch(r'(R\d+)TS(\d{3})_(\d+)',Path(f.name).name)
   if not m:continue
   _,code,rank=m.groups()
   if code not in groups:continue
   mid=Path(f.name).name
   mf,page=methods.get(code,('unclassified',''))
   model=base/'pred'/f'{mid}.pdb'
   if rank=='1':writefile(t,f,model)
   rows.append(dict(model_id=mid,pool='CASP16',target=target,group=groups[code],rank=int(rank),method_family=mf,reference_id=refid or target,resolution=res,reference_path=refs[target],model_path=model,source_url=files[str(arch)],submission_mode='server',lab=groups[code],reference_chain='*',prior_refinement=('reported for pipeline' if code in ('052','456') else 'unknown'),abstract_page=page))
with open(base/'manifest.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(sorted(rows,key=lambda a:a['model_id']))
