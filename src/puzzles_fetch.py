"""Re-download the matched Round V RNA-Puzzles coordinate archive; standard library + curl."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import subprocess,json,csv,hashlib,time,sys,collections
root=Path(__file__).resolve().parents[1]
output=root/'data/puzzles'
cache=root/'work/puzzles'
for d in [output,cache]: d.mkdir(parents=True,exist_ok=True)
website='rnapuzzles/rnapuzzles.github.io'
sha='60e5f1cdc21cee6bfaf12f012d0a28c25735d45c'
site=f'https://raw.githubusercontent.com/{website}/{sha}/'
score_url='https://raw.githubusercontent.com/RNA-Puzzles/RoundV_reproducibility/aad75461fe649a1d9c5057a015b557d4b760bd6f/scores/Figure6/metrix_all_submitted_predicted_models.csv'
targets=['PZ23','PZ29','PZ32','PZ31','PZ25','PZ38','PZ37','PZ34','PZ30','PZ18','PZ33','PZ22','PZ24','PZ11','PZ35','PZ36','PZ39','PZ16a','PZ16b']
def download(url,p,expected=None):
    def validate(f):
        if not f.exists() or f.stat().st_size==0:return False
        if not expected:return True
        data=f.read_bytes()
        return hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==expected
    if validate(p):return
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    for attempt in range(4):
        result=subprocess.run(['curl','-fsSL','--connect-timeout','12','--max-time','60',url,'-o',str(tmp)],capture_output=True)
        if result.returncode==0 and validate(tmp):
            tmp.replace(p); return
        time.sleep(2**attempt)
    raise RuntimeError(f'{url} {result.stderr!r}')
def rows():
    download(score_url,output/'roundV.csv')
    download(f'https://api.github.com/repos/{website}/git/trees/{sha}?recursive=1',cache/'web.json')
    tree=json.loads((cache/'web.json').read_text())
    assert tree['sha']==sha and not tree['truncated']
    inventory={t['path'].lower():t for t in tree['tree'] if '/pdb/' in t['path'] and t['path'].endswith('.pdb')}
    table=list(csv.DictReader((output/'roundV.csv').open()))
    for t in targets:
        names=[t+'_solution_0']+sorted(r['PZ']+'_'+r['Groups']+'_'+r['model'] for r in table if r['PZ']==t)
        for name in names:
            r=inventory[f'data/{t}/pdb/{name}.pdb'.lower()]
            yield (t,name,site+r['path'],output/t/(name+'.pdb'),r['sha'])
if __name__=='__main__':
    entries=list(rows())
    print(len(entries),'coordinate files',flush=True)
    with (output/'coordinate_sources.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['target','id','url','file','git_blob_sha1'])
        for t,name,url,path,digest in entries: writer.writerow([t,name,url,path.relative_to(root),digest])
    failed=[]
    total=collections.Counter(t for t,*_ in entries)
    with ThreadPoolExecutor(8) as pool:
        futures={pool.submit(download,url,path,digest):(t,name) for t,name,url,path,digest in entries}
        for fut in as_completed(futures):
            t,name=futures[fut]
            if fut.exception():failed.append(name);print(fut.exception(),flush=True)
            total[t]-=1
            if total[t]==0:print(t,'processed',len(failed),'cumulative failures',flush=True)
    if failed:sys.exit(f'Failed: {failed}')
