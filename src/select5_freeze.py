"""Write the selected inputs once, or verify original bytes offline without touching them."""
from pathlib import Path
from select5_coords import *
import io,csv,gzip,tempfile,sys,json
from coords import write
NAMES='8HZE 9M6B 9HRF 9EBV 12CI'.split()
def render(out):
 for k in ('ref','references','ensembles','boltz/inputs'): (out/k).mkdir(exist_ok=True,parents=True)
 rows=[];mapped=[];strata=[]
 for c in NAMES:
  t,j,refs=get(c);assert refs
  seq=t['sequence'];base=refs[0]
  for i,r in enumerate(base,1):mapped.append(dict(code=c,position=i,base=r[0],source_chain=r[1],author_position=r[2]))
  (out/'ref'/(c+'.pdb')).write_text(pdb(base)+'END\n')
  path=out/'references'/('X_'+c+'.pdb')
  write(path,seq,norm(base))
  models=''.join(f'MODEL     {i:4d}\n'+pdb(s)+'ENDMDL\n' for i,s in enumerate(refs,1))+'END\n'
  (out/'ensembles'/(c+'.pdb.gz')).write_bytes(gzip.compress(models.encode(),mtime=0))
  (out/'boltz/inputs'/(c+'.yaml')).write_text(f'version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {seq}\n')
  t['selection']='chosen';t['reference_sha256']=sha(path)
  rows.append(t)
  dim='dimeric' in j['assemblies']
  strata.append(dict(code=c,primary=int(c!='9M6B'),conditional=int(c=='9M6B'),strict_eligible=int(not (dim or j['altlocs'] or j['removed_5prime'] or j['copies']>1)),
     source_chain=j['chain'],copies=j['copies'],pdb_dimer=int(dim),evidence_for_monomer='publication' if c=='8HZE' else ('unconfirmed' if c=='9M6B' else 'PDB assembly'),
     alternate=int(bool(j['altlocs'])),alternate_sites=j['altlocs'],terminal_adjustment=int(bool(j['removed_5prime'])),terminal_source=j['removed_5prime'],
     early_deposition=int(j['deposition']<'2023-06-01'),short_extension=int(len(seq)<25)))
 assert list(rows[0])==list(read(Path('data/expansion/targets.csv'))[0])
 save(out/'targets.csv',rows);save(out/'mapping.csv',mapped);save(out/'strata.csv',strata)
def main():
 lock=D/'reference_lock.sha256'
 if sys.argv[1:]==['--create']:
  assert not lock.exists() and not (D/'targets.csv').exists()
  render(D)
  files=[D/n for n in ('SELECTION.md','targets.csv','mapping.csv','strata.csv','similarity.csv')]
  for k in ('ref','references','ensembles','boltz/inputs'):files+=sorted((D/k).glob('*'))
  files+=[location(c) for c in NAMES]
  lock.write_text(''.join(f'{sha(p)}  {p}\n' for p in files))
 for line in lock.read_text().splitlines():
  h,p=line.split('  ');assert sha(Path(p))==h,p
 with tempfile.TemporaryDirectory(dir=R) as tmp:
  z=Path(tmp);render(z)
  for p in z.rglob('*'):
   if p.is_file():assert p.read_bytes()==(D/p.relative_to(z)).read_bytes(),p
 print('Verified',len(NAMES),'selected structures and inputs. Lock',sha(lock))
if __name__=='__main__':main()
