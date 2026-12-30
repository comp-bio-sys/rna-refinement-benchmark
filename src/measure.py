"""Independent paired scoring. Every state shares one reference-defined atom and pair mask."""
from coords import *
import mdtraj as md,barnaba as bb,pandas as pd,os,sys,hashlib,warnings
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
os.environ.setdefault('MPLCONFIGDIR',str(Path('work/mpl').absolute()))
if not hasattr(np,'chararray'):
 with warnings.catch_warnings():
  warnings.simplefilter('ignore'); np.chararray=np.char.chararray
def norm(a):return np.sqrt(np.einsum('ij,ij->i',a,a))
def rmsd(x,y):
 x=x-x.mean(0);y=y-y.mean(0)
 u,s,v=np.linalg.svd(x.T@y);u[:,-1]*=np.sign(np.linalg.det(u@v))
 return float(np.sqrt(np.sum((x@u@v-y)**2)/len(x)))
def interactions(tr):
 st,bp,b=bb.annotate_traj(tr)
 def convert(L):
  return {(int(i),int(j),str(k)) for (i,j),k in zip(*L[0]) if 'X' not in k and 'x' not in k}
 p=convert(bp);s=convert(st);w={q for q in p if q[2] in ('WCc','GUc')}
 return dict(inf=p|s,inf_pair=p,inf_wc=w,inf_other=p-w,inf_stack=s)
def fidelity(x,y):return len(x&y)/np.sqrt(len(x)*len(y)) if x and y else (0. if x or y else np.nan)
class Reference:
 def __init__(self,path,annotate=True):
  self.seq,self.keys,self.xyz=coords(path);self.path=str(path)
  if annotate:self.ints=interactions(md.load(self.path))
  z=np.array([i for i,a in self.keys])
  self.z=z
  i,j=cKDTree(self.xyz).query_pairs(15.,output_type='ndarray').T
  w=z[i]!=z[j];self.i=i[w];self.j=j[w]
  self.d=norm(self.xyz[self.i]-self.xyz[self.j])
  sep=abs(z[self.i]-z[self.j])
  no=np.array([a not in ('OP1','OP2') for i,a in self.keys])
  self.masks=dict(lddt_far=sep>=6,lddt_adj=sep==1,lddt_mid=(sep>=2)&(sep<6),lddt_noOP=no[self.i]&no[self.j])
  self.index=np.concatenate((self.z[self.i],self.z[self.j]))
  self.den=np.bincount(self.index,minlength=len(self.seq))
 def score(self,xyz,local=True):
  gap=np.abs(norm(xyz[self.i]-xyz[self.j])-self.d)
  counts=sum((gap<c).astype(np.int8) for c in (0.5,1.,2.,4.))
  score=counts.mean()/4
  if not local:return score
  out={'lddt':score,'n_contacts':len(gap),'n_far':int(self.masks['lddt_far'].sum()),'rmsd':rmsd(xyz,self.xyz)}
  for k,m in self.masks.items():out[k]=counts[m].mean()/4 if m.any() else np.nan
  local_score=np.bincount(self.index,weights=np.tile(counts,2),minlength=len(self.seq))/(4*self.den)
  return out,local_score
@lru_cache(maxsize=3)
def reference(target):return Reference('data/references/'+target+'.pdb')
def one(args):
 mid,target,stage=args
 outdir=Path('work/metrics',stage);outdir.mkdir(parents=True,exist_ok=True)
 src=Path('data/models' if stage=='before' else 'results/'+stage,mid+'.pdb')
 ref=reference(target)
 seq,keys,x=coords(src)
 assert seq==ref.seq and keys==ref.keys and np.isfinite(x).all(),(mid,stage)
 d,local=ref.score(x)
 tr=md.load(str(src));assert tr.n_residues==len(seq) and tr.n_atoms==len(keys)
 ii=interactions(tr)
 for k,q in ii.items():
  rr=ref.ints[k];d[k]=fidelity(q,rr)
  d[k+'_tp']=len(q&rr);d[k+'_pred']=len(q);d[k+'_ref']=len(rr)
 ang,lab=bb.backbone_angles_traj(tr);puck,plab=bb.pucker_rao_traj(tr)
 assert len(lab)==len(plab)==len(seq)
 res=pd.DataFrame(dict(id=mid,stage=stage,position=np.arange(len(seq))+1,base=list(seq),lddt=local,contacts=ref.den))
 for k,v in zip('alpha beta gamma delta epsilon zeta chi phase amplitude'.split(),np.rad2deg(np.c_[ang[0],puck[0]]).T):res[k]=v
 res.to_csv(outdir/(mid+'.csv'),index=False,float_format='%.8f')
 d.update(id=mid,target=target,stage=stage,n_residues=len(seq),n_heavy=len(keys),sha256=hashlib.sha256(src.read_bytes()).hexdigest())
 return d
def run(stage,ls,cores):
 df=pd.concat([pd.read_csv('data/cohort.csv'),pd.read_csv('data/modern_cohort.csv')]).set_index('id')
 ids=Path('data/'+ls+'.txt').read_text().split()
 rows=[(mid,df.at[mid,'target'],stage) for mid in sorted(ids)]
 with ProcessPoolExecutor(cores) as pool:
  scores=list(pool.map(one,rows,chunksize=5))
 df=pd.DataFrame(scores);p=Path('results/accuracy');p.mkdir(exist_ok=True)
 tag=stage if ls!='modern' or stage!='before' else 'modern_before'
 if ls=='smoke':tag='smoke'
 df.to_csv(p/(tag+'.csv'),index=False)
 allr=pd.concat([pd.read_csv(Path('work/metrics',stage,mid+'.csv')) for mid in ids])
 allr.to_csv(p/(tag+'_residues.csv.gz'),index=False)
 print(stage,len(df),df[['lddt','rmsd','inf','lddt_far']].median().to_dict(),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
