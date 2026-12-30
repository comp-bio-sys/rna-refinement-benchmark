"""Independent fixed-label coordinate audit for primary and secondary expansion states."""
from coordinate_replication import read_csv, contacts, count, square, horn, pdb
from pathlib import Path
import os
second=os.environ.get('RNA_STUDY_SEED')=='2'
import numpy as np
import csv, sys, itertools, math
root=Path("results/seed2" if second else "results/expanded")
if not __debug__:raise SystemExit('Enable assertions.')
def entries():
    for block in ("","controls_"):
        for r in read_csv(root/(block+"states.csv")):
            stage=r['stage']
            if block and stage=='before':continue
            f=root/("data/models" if stage=="before" else "results/"+stage)/(r["id"]+".pdb")
            yield r['target'],block.strip("_") or "primary",r["id"],stage,f,r
def main():
    # Strict equality tests, including a zero-length model distance.
    assert list(count(np.array([0,500,500,500,15000],dtype='i8')**2,
                      np.array([500,0,1000,999,19000],dtype='i8')**2))==[3,3,3,4,0]
    out=[]
    for target,group in itertools.groupby(sorted(entries()),key=lambda z:z[0]):
        dh,labels,x=pdb(root/'data/references'/(target+'.pdb'))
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
    fn=root/'coordinate_replication.csv'
    assert len(out)==len({(r['id'],r['stage']) for r in out})
    if '--partial' not in sys.argv:
        screened=list(read_csv(root/'screening.csv'))
        assert len(screened)==(20 if second else 30) and all(r['status'] in {'eligible','excluded'} for r in screened)
        runs=[r for p in ('','controls_') for r in read_csv(root/(p+'run_log.csv'))]
        assert len(runs)==sum(3+(r['group']!='mixed') for r in screened if r['status']=='eligible')
        assert len(out)==sum(r['status']=='eligible' for r in screened)+sum(r['status']=='ok' for r in runs)
    with fn.open('w') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    print(len(out),'coordinate states,',len(set(r['target'] for r in out)),'references,',
          sum(r['tests'] for r in out),'integer distance-threshold tests. Largest RMSD error (A)',
          max(r['rmsd_difference_A'] for r in out))
if __name__=='__main__':main()


