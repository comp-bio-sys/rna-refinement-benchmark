"""Independent check of normalized structures using integer lDDT and a quaternion fit.

No calculation routines or coordinate readers are imported from the study pipeline.
First reference conformers only. Records are measurements, not independent samples.
"""
from pathlib import Path
import csv,hashlib,math,sys,itertools
import numpy as np
if not __debug__:raise SystemExit('Enable assertions.')
dest=Path('results/revision/coordinate_replication.csv')
def read_csv(path):
    with open(path,newline='') as f:yield from csv.DictReader(f)
def pdb(f):
    b=f.read_bytes()
    lines=[x for x in b.splitlines() if x[:6]==b'ATOM  ']
    labels=[x[12:27] for x in lines]
    assert len(labels)==len(set(labels))>0
    assert all(x[q+4:q+5]==b'.' for x in lines for q in (30,38,46))
    # A PDB coordinate field has exactly three decimal places.
    coord=np.array([[int(x[q:q+8].replace(b'.',b'')) for q in (30,38,46)] for x in lines],np.int64)
    assert np.abs(coord).max()<10**7
    return hashlib.sha256(b).hexdigest(),labels,coord
def square(d):
    return sum(v*v for v in d.T)
def contacts(labels,x):
    res=np.array([int(a[10:14]) for a in labels])
    isop=np.array([a[:4].strip() in (b'OP1',b'OP2') for a in labels])
    order=np.arange(len(x))
    ii=[];jj=[]
    for start in range(0,len(x),96):
        s=order[start:start+96,None]
        sq=sum((v[s]-v)**2 for v in x.T)
        i,j=np.where((s<order)&(res[s]!=res)&(sq<=15000**2))
        ii.append(i+start);jj.append(j)
    i,j=map(np.concatenate,(ii,jj))
    return i,j,square(x[i]-x[j]),abs(res[i]-res[j]),~(isop[i]|isop[j])
def count(a,b):
    # For U >= V >= 0, sqrt(U)-sqrt(V) < t iff U-V-t² < 2t sqrt(V).
    # If the left side is nonnegative, the comparison can be squared.
    # Since V <= 15000², residuals above 30000t cannot pass. Clipping
    # at this bound prevents int64 overflow without changing strict ties.
    diff=abs(a-b)
    v=np.minimum(a,b)
    assert v.max()<=15000**2
    hits=np.zeros(len(v),np.uint8)
    for t in (500,1000,2000,4000):
        left=diff-t*t
        bounded=left.clip(0,30000*t)
        hits+=(left<0)|(bounded*bounded<4*t*t*v)
    return hits
def horn(x,y):
    # Maximal eigenvalue gives the optimal proper-rotation trace.
    x=(x-x.mean(0))/1000;y=(y-y.mean(0))/1000
    m=x.T@y
    t=np.trace(m)
    v=np.array([m[1,2]-m[2,1],m[2,0]-m[0,2],m[0,1]-m[1,0]])
    a=np.empty((4,4));a[0,0]=t;a[0,1:]=v;a[1:,0]=v;a[1:,1:]=m+m.T-np.eye(3)*t
    ss=(x*x+y*y).sum()-2*np.linalg.eigvalsh(a)[-1]
    return math.sqrt(max(0.,ss/len(x)))
def entries():
    blocks='before qrnas openmm qrnas100 qrnas_default qrnas_elec qrnas_long openmm_seed modern_before qrnas_modern openmm_extension openmm_repeat openmm_retry qrnas_standard_off qrnas_std500 openmm_obc openmm_obc_check'.split()
    for block in blocks+['fresh']:
        fresh=block=='fresh'
        path=Path('results/fresh/states.csv' if fresh else 'results/accuracy/'+block+'.csv')
        if not path.exists() and '--partial' in sys.argv:continue
        for row in read_csv(path):
            stage=row['stage']
            f=Path('data/models' if stage=='before' else 'results/'+stage,row['id']+'.pdb')
            if fresh:f=Path('results/fresh')/f
            yield row['target'],block,row['id'],stage,f,row
def main():
    # Strict equality tests, including a zero-length model distance.
    assert list(count(np.array([0,500,500,500,15000],dtype='i8')**2,
                      np.array([500,0,1000,999,19000],dtype='i8')**2))==[3,3,3,4,0]
    out=[]
    for target,group in itertools.groupby(sorted(entries()),key=lambda z:z[0]):
        dh,labels,x=pdb(Path('data/references',target+'.pdb'))
        i,j,a,sep,no=contacts(labels,x)
        for _,block,mid,stage,path,r in group:
            sh,ids,y=pdb(path)
            assert ids==labels and sh==r['sha256'] and len(i)==int(r['n_contacts']),path
            good=count(a,square(y[i]-y[j]))
            row=dict(dataset=block,id=mid,target=target,stage=stage,input_sha256=sh,ref_sha256=dh,contacts=len(i),
                    at_15A=int(np.sum(a==15000**2)),passed=int(good.sum()),tests=len(good)*4)
            assert (sep>=6).sum()==int(r['n_far'])
            for k,sub in [('lddt',good),('lddt_adj',good[sep==1]),('lddt_mid',good[(sep>1)&(sep<6)]),('lddt_far',good[sep>=6]),('lddt_noOP',good[no])]:
                if not len(sub):assert r[k] in ('','nan');continue
                exact=int(sub.sum())/(4*len(sub))
                row[k]=exact
                assert math.isclose(exact,float(r[k]),rel_tol=0,abs_tol=1e-14),(path,k,exact,r[k])
            row['rmsd_horn_A']=horn(x,y)
            row['rmsd_difference_A']=abs(row['rmsd_horn_A']-float(r['rmsd']))
            assert row['rmsd_difference_A']<1e-9,(path,row['rmsd_difference_A'])
            out.append(row)
    fn=Path('work/revision/partial_check.csv') if '--partial' in sys.argv else dest
    with fn.open('w') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    print(len(out),'coordinate states,',len(set(r['target'] for r in out)),'references,',
          sum(r['tests'] for r in out),'integer distance-threshold tests. Largest RMSD error (A)',
          max(r['rmsd_difference_A'] for r in out))
if __name__=='__main__':main()
