"""Descriptive post-lock US-align screen of RNA-only reference structures. No predictions."""
from pathlib import Path
import tempfile,itertools,subprocess,csv,io,sys,json,math,gemmi
from select5_usalign import S,T,compile_at,COMMIT,ARCHIVE
from select5_copies import C,csvbytes,produce
from select5_coords import D,R,read,sha
from select5_freeze import NAMES
OLD='8ZNQ 23JZ 9HRO 8ITS 9XAL'.split()
CTRL='4FE5 5KPY 1F1T 1Q8N 3FO4'.split()
K=Path('data/expansion')
def control(c,meta,verify):
 f=S/(c+'.cif.gz');block=gemmi.cif.read_file(str(f)).sole_block();st=gemmi.make_structure_from_block(block)
 assert block.name.upper()==c and meta['rcsb_id']==c
 entries=[]
 for ch in st[0]:
  sites=[]
  for r in ch:
   if r.entity_type!=gemmi.EntityType.Polymer:continue
   at=sorted((a for a in r if a.name=="C3'" and a.occ>0),key=lambda a:(-a.occ,a.altloc))
   if not at:continue
   assert r.name in ('A','G','U','C') or (c=='1F1T' and r.name=='5BU'),(c,r.name)
   sites.append(('U' if r.name=='5BU' else r.name,at[0].pos))
  if sites:entries.append((ch.name,sites))
 assert len(entries)==1
 name,sites=entries[0];lines=[]
 for i,(base,pos) in enumerate(sites,1):
  lines.append(f"ATOM  {i:5d}  C3' {base:>3} A{i:4d}    {pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00           C")
 out=T/(c+'.pdb');produce(out,('\n'.join(lines)+'\nTER\nEND\n').encode(),verify)
 released=min(block.find_values('_pdbx_audit_revision_history.revision_date'))
 assert released==meta['rcsb_accession_info']['initial_release_date'][:10] and released<'2021-01-12'
 return dict(code=c,source='https://files.rcsb.org/download/'+f.name,file_sha256=sha(f),release=released,doi=meta['rcsb_primary_citation']['pdbx_database_id_DOI'].lower(),
    author_chain=name,model=1,models_available=len(st),declared=meta['polymer_entities'][0]['entity_poly']['rcsb_sample_sequence_length'],observed_C3=len(sites),annotation='Five 5BU residues labelled U for C3-prime coordinates' if c=='1F1T' else '',path=str(out),sha256=sha(out))
def compare(binary,x,y):
 z=subprocess.run([binary,x,y,'-mol','RNA','-atom'," C3'",'-outfmt','2'],capture_output=True,check=True,text=True)
 assert not z.stderr.strip(),z.stderr
 lines=z.stdout.strip().splitlines();assert len(lines)==2,z.stdout
 names=lines[0].lstrip('#').split('\t');values=lines[1].split('\t')
 r=dict(zip(names,values));assert r['PDBchain1'].split(':')[0]==str(x)
 return {k:int(r[k]) if k in ('L1','L2','Lali') else float(r[k]) for k in ('TM1','TM2','RMSD','IDali','L1','L2','Lali')}
def run(binary,check):
 assert sha(S/'USalign.tar.gz')==ARCHIVE
 data={x['rcsb_id']:x for x in json.loads((S/'public_controls.json').read_text())['data']['entries']}
 ctrl=[control(c,data[c],check) for c in CTRL]
 produce(T/'controls.csv',csvbytes(ctrl),check)
 codes=[r['code'] for r in read(K/'targets.csv')]
 paths={c:D/'references'/('X_'+c+'.pdb') for c in NAMES}
 paths.update({c:K/'references'/('X_'+c+'.pdb') for c in codes})
 paths.update({r['code']:Path(r['path']) for r in ctrl})
 others=[r for r in read(C/'instances.csv') if r['role']=='other_copy']
 paths.update({r['copy_id']:Path(r['reference_path']) for r in others})
 pairs=[(x,y,'new_to_new') for x,y in itertools.combinations(NAMES,2)]
 pairs += [(x,y,'earlier_five' if y in OLD else 'earlier_excluded') for x in NAMES for y in codes]
 pairs += [(x,y,'historical_control') for x in NAMES for y in CTRL]
 pairs += [(r['code'],r['copy_id'],'same_target_copy') for r in others]
 pairs += [('1F1T','1Q8N','same_MG_aptamer'),('4FE5','3FO4','same_purine_family'),('5KPY','4FE5','scaffold_control')]
 pairs += [(x,x,'self') for x in NAMES]
 raw=[];combined=[]
 for x,y,group in pairs:
  a,b=[compare(binary,paths[u],paths[v]) for u,v in [(x,y),(y,x)]] if x!=y else [compare(binary,paths[x],paths[y])]*2
  assert (a['L1'],a['L2'])==(b['L2'],b['L1'])
  if group=='self':assert a['TM1']==a['TM2']==1
  for u,v,row in [(x,y,a),(y,x,b)]:
   raw.append(dict(first=u,second=v,comparison=group,sha256_first=sha(paths[u]),sha256_second=sha(paths[v]),**row))
   if u==v:break
  vals=[a['TM1'],a['TM2'],b['TM1'],b['TM2']]
  combined.append(dict(query=x,other=y,comparison=group,query_length=a['L1'],other_length=a['L2'],
        forward_query_TM=a['TM1'],forward_other_TM=a['TM2'],reverse_query_TM=b['TM2'],reverse_other_TM=b['TM1'],
        min_TM=min(vals),max_TM=max(vals),mean_TM=round(sum(vals)/4,6),forward_aligned=a['Lali'],reverse_aligned=b['Lali'],
        forward_rmsd_A=a['RMSD'],reverse_rmsd_A=b['RMSD']))
 produce(T/'directions.csv',csvbytes(raw),check);produce(T/'comparison.csv',csvbytes(combined),check)
 print('US-align',COMMIT,len(combined),'comparisons including 5 self controls,',len(raw),'directional records')
 for label in ('new_to_new','earlier_five','earlier_excluded','historical_control','same_target_copy','same_MG_aptamer','same_purine_family','scaffold_control'):
  v=[r for r in combined if r['comparison']==label]
  print(label,len(v),[(r['query'],r['other'],r['min_TM'],r['max_TM']) for r in sorted(v,key=lambda x:-x['min_TM'])[:4]])
def verify():
 files=[S/'USalign.tar.gz',S/'public_controls.json',T/'controls.csv',T/'directions.csv',T/'comparison.csv']+[S/(c+'.cif.gz') for c in CTRL]+[T/(c+'.pdb') for c in CTRL]
 digest=''.join(f'{sha(p)}  {p}\n' for p in files)
 produce(T/'evidence.sha256',digest.encode(),'--verify' in sys.argv or '--rebuild-check' in sys.argv)
 rows=read(T/'directions.csv');pairs=read(T/'comparison.csv')
 assert len(rows)==187 and len(pairs)==96,(len(rows),len(pairs))
 for t in pairs:
  x=t['query'];y=t['other']
  a=next(i for i in rows if i['first']==x and i['second']==y)
  b=next(i for i in rows if i['first']==y and i['second']==x)
  v=[float(k[c]) for k in (a,b) for c in ('TM1','TM2')]
  assert min(v)==float(t['min_TM']) and max(v)==float(t['max_TM'])
  assert math.isclose(sum(v)/4,float(t['mean_TM']),abs_tol=1e-6) and 0<=min(v)<=max(v)<=1
  if x==y:assert min(v)==1
 print('Verified both normalizations and both input orders for all reference pairs.')
if __name__=='__main__':
 if '--rebuild-check' in sys.argv:
  with tempfile.TemporaryDirectory(dir=T) as tmp:
   compile_at(Path(tmp));run(Path(tmp)/'USalign',True)
 elif '--verify' not in sys.argv:run(S/'build/USalign',False)
 verify()
