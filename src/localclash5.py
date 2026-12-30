"""Apply the frozen offline client and local engine to both remaining settings and new RNAs."""
from pathlib import Path
import csv,os,sys,shutil,json,re,concurrent.futures as cf
import localclash4 as client
from localclash4 import ROOT,sha,digest
OUT=ROOT/'results/review5'
W=ROOT/'work/localclash5'
FILE=OUT/'historical.json'
def read(p):
    with (ROOT/p).open() as f:return list(csv.DictReader(f))
def extra():
    for name in ['run5precision','run5s1','run5s2']:
        base=ROOT/'results'/name
        for file in ['states','controls_states']:
            for r in read(base/(file+'.csv')):
                k=r['stage']
                if k=='before' and file=='controls_states':continue
                p=(base/'data/models' if k=='before' else base/'results'/k)/(r['id']+'.pdb')
                assert digest(p)==r['sha256']
                yield name+'_'+k+'__'+p.name,p
def checkjobs():
    jobs=list(extra())
    assert len(jobs)==len({n for n,_ in jobs})>0
    return jobs
def signature():
    return dict(image=client.IMAGE,engine=digest(ROOT/'src/rnaqua4.py'),controller=digest(Path(client.__file__)),
        extension=digest(Path(__file__)),service=digest(client.SVC))
def run():
    jobs=checkjobs()
    client.WORK=W;client.FOLDER=W/'inputs'
    client.FOLDER.mkdir(parents=True,exist_ok=True)
    identity=dict(**signature(),**client.executables())
    cache=W/sha(json.dumps(identity,sort_keys=True).encode())
    cache.mkdir(exist_ok=True)
    pending=[]
    for name,p in jobs:
        assert re.fullmatch(r'[A-Za-z0-9._-]+\.pdb',name) and '..' not in name
        shutil.copyfile(p,client.FOLDER/name)
        result=cache/(name+'.json')
        if result.exists():client.check(json.loads(result.read_text()),p)
        else:pending.append((name,p))
    n=min(len(pending),int(os.environ.get('LOCAL_CLASH_WORKERS','4')))
    print('remaining',len(pending),'workers',n,cache.name,flush=True)
    if n:
        with cf.ThreadPoolExecutor(n) as pool:
            list(pool.map(lambda j:client.worker(j,pending[j::n],cache),range(n)))
    rows=[json.loads((cache/(name+'.json')).read_text()) for name,_ in jobs]
    assert identity==dict(**signature(),**client.executables())
    OUT.mkdir(exist_ok=True,parents=True)
    FILE.write_text(json.dumps(dict(**identity,records=rows),sort_keys=True,indent=1)+'\n')
def verify():
    data=json.loads(FILE.read_text());rows=data.pop('records')
    assert all(re.fullmatch('[a-f0-9]{64}',data[k]) for k in ('reduce_sha256','probe_sha256'))
    assert signature().items()<=data.items()
    assert len({r['xml_sha256'] for r in rows})==len(rows)
    for (name,p),r in zip(checkjobs(),rows,strict=True):
        assert r['name']==name and r['fragments'] is None
        client.check(r,p)
    print('Verified RNAQUA reconstruction for',len(rows),'states')
if __name__=='__main__':
    if sys.argv[1]=='run':run()
    if sys.argv[1]=='list':print(len(checkjobs()))
    else:verify()


