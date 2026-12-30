"""Cross-check paired backbone RMSD and eRMSD via native RNAdvisor 2.1.8 Barnaba helper."""
import os
os.environ['OMP_NUM_THREADS']='1'
from check_scores import BarnabaHelper,coords,rmsd,pd,np,Path
from lib.barnaba.barnaba.definitions import bb_atoms
from concurrent.futures import ProcessPoolExecutor
def check(t):
    mid,refid,stage,src=t
    ref='data/references/'+refid+'.pdb'
    seq,k,a=coords(src);s,l,b=coords(ref);assert k==l and s==seq
    mask=[i for i,(j,atom) in enumerate(k) if atom in bb_atoms]
    rn=BarnabaHelper.compute_rmsd(src,ref)
    score=BarnabaHelper.compute_ermsd(src,ref)
    return dict(id=mid,stage=stage,target=refid,n_bb=len(mask),rnadvisor_bb_rmsd_nm=rn,
                backbone_fit_A=rmsd(a[mask],b[mask]),rnadvisor_ermsd=score)
def main():
    df=pd.read_csv('results/tables/model_metadata.csv')
    jobs=[]
    for r in df.itertuples():
        local=r.pool=='Local Boltz-2'
        pairs=[('before',r.input_file)]
        if local:pairs.append(('qrnas','data/local_boltz/processed/qrnas/'+r.id+'.pdb'))
        elif r.pool=='RNA3D-Decoy':pairs.append(('qrnas','results/qrnas_modern/'+r.id+'.pdb'))
        else:
            pairs.append(('qrnas','results/qrnas/'+r.id+'.pdb'))
            if r.panel:pairs.append(('openmm','results/openmm/'+r.id+'.pdb'))
        jobs.extend((r.id,r.target,stage,src) for stage,src in pairs)
    with ProcessPoolExecutor(3) as pool:
        a=pd.DataFrame(pool.map(check,jobs,chunksize=8))
    a['abs_diff_A']=abs(10*a.rnadvisor_bb_rmsd_nm-a.backbone_fit_A)
    assert a.notna().all().all() and len(a)==630
    print(bb_atoms,len(a),a.abs_diff_A.max())
    a.to_csv('results/accuracy/rnadvisor_checks.csv',index=False)
    assert a.abs_diff_A.max()<.0051
    x=a.pivot(index='id',columns='stage',values='rnadvisor_ermsd').loc[df[df.panel].id]
    for stage in ['qrnas','openmm']:
        y=x[stage]-x.before
        print(stage,(y<0).sum(),(y==0).sum(),(y>0).sum(),y.median())
if __name__=='__main__':main()

