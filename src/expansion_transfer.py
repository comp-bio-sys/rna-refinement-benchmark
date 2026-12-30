"""Repeat geometric H placement for all new principal OBC2 attempts. No selection by outcome."""
from pathlib import Path
import csv,shutil,time,sys,json
from concurrent.futures import ProcessPoolExecutor,as_completed
import expansion_prep as prep
from expansion_rescue import load,sha
staging=Path('work/rescue/transfer')
dest=Path('results/prep_control')
def run(job):
    pool,mid,status=job
    prep.out=staging
    return prep.test(mid,Path('results',pool,'data/models',mid+'.pdb'),'obc2',status,pool,'geometry_H')
def main():
    original={r['id']:(pool,r) for pool in ('expanded','seed2') for r in load(Path('results',pool,'controls_run_log.csv')) if r['stage']=='obc2'}
    assert all(sha(Path('results',p,'data/models',i+'.pdb'))==r['input_sha256'] for i,(p,r) in original.items())
    used={i for i,(p,r) in original.items() if r['status']=='failed' or float(r['rms_shift_A'])<.001}
    for k in ('models','records'):(staging/k).mkdir(exist_ok=True,parents=True)
    order=sorted(set(original)-used,key=lambda i:-float(original[i][1]['seconds']))
    print(len(order),'jobs,',len(used),'earlier controls',flush=True)
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs={pool.submit(run,(original[mid][0],mid,original[mid][1]['status'])):mid for mid in order}
        for n,job in enumerate(as_completed(jobs),1):
            row=job.result()
            assert row['id']==jobs[job] and row['input_sha256']==original[row['id']][1]['input_sha256']
            print(n,row['id'],row['status'],round(row['seconds'],2),round(time.monotonic()-start,2),flush=True)
    if '--stage' in sys.argv:return
    assert len(original)==40
    rows=[]
    for mid in sorted(original):
        name=mid+'__obc2__geometry_H'
        folder=dest if mid in used else staging
        log=folder/'records'/(name+'.json');r=json.loads(log.read_text())
        assert r['input_sha256']==original[mid][1]['input_sha256'] and r['id']==mid and r['source']==sha(Path(prep.__file__))
        files=[log]
        if r['status']!='failed':
            files.insert(0,folder/'models'/(name+'.pdb'));assert sha(files[0])==r['output_sha256']
        for f in files:
            dst=dest/f.relative_to(folder)
            if dst.is_file():assert sha(dst)==sha(f)
            else:shutil.copyfile(f,dst)
        rows.append(r)
    with open(dest/'transfer_obc2.csv','w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for row in rows for k in row)));w.writeheader();w.writerows(rows)
    print('Completed',len(rows),'OBC2 control attempts')
if __name__=='__main__':main()
