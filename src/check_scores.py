"""Independent software and invariance checks for the study's fixed-mask scores."""
from measure import *
import biotite.structure as st
from Bio.SVDSuperimposer import SVDSuperimposer
sys.path[:0]=['tools/rnahelpers','tools/rnadvisor']
from rnadvisor.metric.barnaba.barnaba_helper import BarnabaHelper
from rnadvisor.metric.open_structures.lddt_helper import LDDTHelper
def main():
 smoke=Path('data/smoke.txt').read_text().split()
 ids=smoke+list(pd.read_csv('data/cohort.csv').groupby('target').first().id)
 table=pd.read_csv('data/cohort.csv').set_index('id')
 rows=[]
 for mid in dict.fromkeys(ids):
  t=table.loc[mid,'target'];ref=reference(t)
  r=st.AtomArray(len(ref.keys));r.coord=ref.xyz.astype('float32');r.res_id=ref.z+1;r.chain_id[:]='A'
  identity=ref.score(ref.xyz,False)
  rotated=ref.xyz[:,[1,2,0]]+[3,-2,7]
  assert identity==ref.score(rotated,False)==1. and rmsd(rotated,ref.xyz)<1e-8
  assert abs(fidelity(ref.ints['inf'],ref.ints['inf'])-1)<1e-9
  for stage in ['before','qrnas','openmm']:
   src=Path('data/models' if stage=='before' else 'results/'+stage,mid+'.pdb')
   if not src.exists():continue
   s,keys,x=coords(src);assert keys==ref.keys
   score=ref.score(x,False);other=st.lddt(r,x.astype('float32'))
   sup=SVDSuperimposer();sup.set(ref.xyz,x);sup.run()
   row=dict(id=mid,stage=stage,identity=identity,lddt=score,biotite=other,abs_diff=abs(score-other),rmsd=rmsd(x,ref.xyz),bio_rmsd=sup.get_rms())
   if mid in smoke and stage=='before':
    row['rnadvisor_ermsd']=BarnabaHelper.compute_ermsd(str(src),ref.path)
    row['barnaba_ermsd']=bb.ermsd(ref.path,str(src))[0]
    row['barnaba_rna_nt']=len(bb.pucker_angles(str(src))[1])
    try:row['rnadvisor_ost']=str(LDDTHelper.compute_lddt(str(src),ref.path))
    except FileNotFoundError:row['rnadvisor_ost']='OpenStructure CLI unavailable'
   rows.append(row)
 d=pd.DataFrame(rows);d.to_csv('results/accuracy/replication.csv',index=False)
 print(d.head(3).to_string(index=False),len(d),d.abs_diff.max(),abs(d.bio_rmsd-d.rmsd).max())
 assert d.abs_diff.max()<0.0001 and abs(d.bio_rmsd-d.rmsd).max()<1e-7
 assert len(d.rnadvisor_ermsd.dropna())==3 and abs(d.rnadvisor_ermsd-d.barnaba_ermsd).max()<=.00051
if __name__=='__main__':main()
