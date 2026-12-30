"""Complete the preparation-by-solvent comparison on the original 150 inputs."""
from pathlib import Path
import csv,shutil,time,sys,json
from concurrent.futures import ProcessPoolExecutor,as_completed
import expansion_prep as prep
from expansion_rescue import load,sha,trials
staging=Path('work/rescue/cross')
dest=Path('results/prep_control')
def run(mid):
    prep.out=staging
    return prep.test(mid,Path('data/models',mid+'.pdb'),'obc2','ok','challenge','geometry_H')
def main():
    original={r['id']:r for n in ('openmm_obc','openmm_obc_check') for r in load(Path('results',n+'_runs.csv'))}
    assert len(original)==150 and set(original)=={r['id'] for r in load(Path('results/openmm_runs.csv'))}
    assert all(r['status']=='ok' and sha(Path('data/models',i+'.pdb'))==r['input_sha256'] for i,r in original.items())
    used={i for i,f,k,s,p in trials() if k=='obc2' and p=='challenge'}
    assert used<=set(original)
    for k in ('models','records'):(staging/k).mkdir(exist_ok=True,parents=True)
    order=sorted(set(original)-used,key=lambda i:-float(original[i]['seconds']))
    print(len(order),'new jobs,',len(used),'earlier controls',flush=True)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 3) as pool:
        jobs={pool.submit(run,mid):mid for mid in order}
        for n,job in enumerate(as_completed(jobs),1):
            row=job.result()
            assert row['id']==jobs[job] and row['input_sha256']==original[row['id']]['input_sha256']
            print(n,row['id'],row['status'],round(row['seconds'],2),round(time.monotonic()-start,2),flush=True)
    rows=[]
    for mid in sorted(original):
        name=mid+'__obc2__geometry_H'
        folder=dest if mid in used else staging
        log=folder/'records'/(name+'.json');r=json.loads(log.read_text())
        assert r['input_sha256']==original[mid]['input_sha256'] and r['id']==mid and r['source']==sha(Path(prep.__file__))
        files=[log]
        if r['status']!='failed':
            files.insert(0,folder/'models'/(name+'.pdb'));assert sha(files[0])==r['output_sha256']
        for f in files:
            dst=dest/f.relative_to(folder)
            if dst.is_file():assert sha(dst)==sha(f)
            else:shutil.copyfile(f,dst)
        rows.append(r)
    with open(dest/'factorial_obc2.csv','w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for row in rows for k in row)));w.writeheader();w.writerows(rows)
    print('Completed',len(rows),'OBC2 control attempts')
if __name__=='__main__':main()
