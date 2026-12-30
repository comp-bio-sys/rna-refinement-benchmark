"""Build independent copies for a sensitivity analysis, without editing the locked inputs."""
from pathlib import Path
import math,sys,gemmi,csv,io,tempfile,hashlib
import numpy as np
from scipy.spatial import cKDTree
from modern_select import interpret,sequence
from select5_coords import D,R,read,sha,norm,location
from coords import write
from coordinate_replication import pdb,contacts,count,square,horn
C=R/'copies'
def csvbytes(rows):
 s=io.StringIO();w=csv.DictWriter(s,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 return s.getvalue().encode()
def produce(f,raw,check=False):
 if check:assert f.read_bytes()==raw,f
 else:f.parent.mkdir(exist_ok=True,parents=True);f.write_bytes(raw)
def chain_refs(t,q,alt):
 block=gemmi.cif.read_file(str(location(t['code']))).sole_block()
 st=gemmi.make_structure_from_block(block);assert len(st)==1
 c=st[0][q].clone()
 for i in reversed(range(len(c))):
  if c[i].entity_type!=gemmi.EntityType.Polymer:del c[i]
 if c[0].name=='GDP':
  assert t['code']=='9EBV'
  for i in reversed(range(len(c[0]))):
   if c[0][i].name in {'PA','O1A','O2A','O3A','PB','O1B','O2B','O3B'}:del c[0][i]
  c[0].name='G'
 for r in c:
  if any(a.altloc!='\0' for a in r):
   assert t['code']=='9HRF' and r.seqid.num==44 and alt in {'A','B'}
   for i in reversed(range(len(r))):
    if r[i].altloc not in ('\0',alt):del r[i]
 ref=interpret([c])
 assert sequence(ref)==t['sequence']
 a=norm(ref);assert max(math.dist(x["O3'"],y['P']) for x,y in zip(a,a[1:]))<=4
 return a
def manifest(check):
 qc={x['code']:x for x in read(R/'coordinate_qc.csv')}
 instances=[];odd=[]
 for t in read(D/'targets.csv'):
  c=t['code'];d=qc[c]
  assert t['sha256']==sha(location(c))
  chosen=d['chain']
  complete=[x.split('=')[0] for x in d['chain_qc'].split('|') if x.endswith('=complete')]
  assert chosen==min(complete)
  options=[(a,'A' if c=='9HRF' else '','locked' if a==chosen else 'other_copy') for a in complete]
  if c=='9HRF':options.append((chosen,'B','minor_site'))
  ref=D/'references'/('X_'+c+'.pdb');h0,lab0,x0=pdb(ref)
  i,j,z,*_=contacts(lab0,x0)
  for author,alt,role in options:
   atoms=chain_refs(t,author,alt)
   copy=c+'_'+author+('_U44'+alt if alt else '')
   target=C/'references'/(copy+'.pdb')
   with tempfile.TemporaryDirectory(dir=R) as tmp:
    fn=Path(tmp)/'copy.pdb';write(fn,t['sequence'],atoms)
    if role=='locked':assert fn.read_bytes()==ref.read_bytes()
    produce(target,fn.read_bytes(),check)
   h,lab,x=pdb(target);assert lab==lab0
   s=count(z,square(x[i]-x[j])).sum()/(4*len(i));rmsd=horn(x0,x)
   positions=np.array([int(a[10:14]) for a in lab])
   a,b=cKDTree(x).query_pairs(2500,output_type='ndarray').T
   a,b=(a[abs(positions[a]-positions[b])>1],b[abs(positions[a]-positions[b])>1])
   sq=square(x[a]-x[b])
   for k in np.flatnonzero(sq<2000**2):
    one=a[k];two=b[k]
    odd.append(dict(code=c,copy_id=copy,role=role,position_1=positions[one],atom_1=lab[one][:4].decode().strip(),
           position_2=positions[two],atom_2=lab[two][:4].decode().strip(),distance_A=round(math.sqrt(sq[k])/1000,7)))
   if role=='locked':assert s==1 and rmsd<1e-5
   pair=math.dist(atoms[0]['O6'],atoms[79]['N4']) if c=='9EBV' else ''
   instances.append(dict(code=c,copy_id=copy,role=role,chain=author,alternate_U44=alt,length=t['length'],
         reference_path=target.as_posix(),sha256=h,n_atoms=len(x),lddt_to_locked=round(s,12),rmsd_to_locked_A=round(rmsd if role!='locked' else 0,7),
         close_nonadjacent_pairs_lt2A=sum(sq<2000**2),min_nonadjacent_A=round(math.sqrt(sq.min())/1000,7) if len(sq) else '>=2.5',
         GDP1_O6_C80_N4_A=round(pair,7) if pair else ''))
 assert len(instances)==9 and sum(t['role']=='other_copy' for t in instances)==3
 produce(C/'instances.csv',csvbytes(instances),check)
 produce(C/'short_contacts.csv',csvbytes(odd),check)
 print('Checked 5 locked references, 3 complete copies and the alternate U44 site. Found',len(odd),'nonadjacent atom pairs <2 A.')
if __name__=='__main__':manifest('--verify' in sys.argv)
