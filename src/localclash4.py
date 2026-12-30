"""Run the pinned client and native RNAdvisor helper offline with a distinct local backend."""
from pathlib import Path
import base64,csv,hashlib,json,math,os,re,select,shutil,subprocess,sys
import concurrent.futures as cf
import xml.etree.ElementTree as ET
from rnaqua3 import ROOT,IMAGE,JAR,HELPER,sha,digest
WORK=ROOT/'work/localclash4'
OUT=ROOT/'results/localclash4'
SVC=ROOT/'src/localclash4_service.py'
FOLDER=WORK/'inputs'
HELPER_HASH='a51cf695f49a9d7285226e53d1cba14deee1005eed7c178a4bb470f63c0e019e'
def executables():
    import rnaqua4 as engine
    return dict(reduce_sha256=digest(engine.REDUCE),probe_sha256=digest(engine.PROBE))
def panel():
    rows=list(csv.DictReader((ROOT/'results/rnmore/panel_ost.csv').open()))
    assert len(rows)==len(set(r['pdb'] for r in rows))==450
    for r in rows:
        path=ROOT/r['source']
        assert r['sha256']==digest(path)
        yield r['pdb'],path
def worker(j,jobs,cache):
    import rnaqua4 as engine
    cmd=['docker','run','--rm','-i','--pull=never','--platform','linux/amd64','--network','none','--read-only',
        '--cap-drop','ALL','--security-opt','no-new-privileges','--cpus=1','--memory=768m','-e','PYTHONDONTWRITEBYTECODE=1',
        '--tmpfs','/tmp:rw,size=64m','--tmpfs','/app/tmp:rw,size=64m',
        '-v',f'{ROOT}/tools/rnadvisor/rnadvisor:/host/rnadvisor:ro','-v',f'{SVC}:/service.py:ro',
        '-v',f'{FOLDER}:/inputs:ro','--entrypoint','python3',IMAGE,'-u','-B','/service.py']
    log=WORK/f'docker_{j}.log'
    with log.open('w') as err:
        proc=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err,text=True)
        def send(**v):
            proc.stdin.write(json.dumps(v,allow_nan=False)+'\n');proc.stdin.flush()
        def get(event):
            assert select.select([proc.stdout],[],[],110)[0],log
            line=proc.stdout.readline()
            if not line.startswith('{'):raise RuntimeError([log,line[:250],log.read_text()[-1400:]])
            x=json.loads(line)
            assert x.pop('event')==event
            return x
        try:
            auth=get('ready');assert auth=={'jar':JAR,'helper':HELPER_HASH}
            for name,path in jobs:
                target=cache/(name+'.json')
                requested=engine.ALIGN if name==engine.FIXTURES[1].name else None
                send(name=name,fragments=requested)
                x=get('score');data=base64.b64decode(x.pop('payload'),validate=True)
                assert data==atoms(path) and sha(data)==x['atoms_sha256'] and x['name']==name
                tmp=WORK/f'payload_{j}.pdb';tmp.write_bytes(data)
                assert x['fragments']==requested
                scores=engine.score(tmp,fragments=x['fragments'])
                send(score=scores['score'],atoms_sha256=sha(data))
                y=get('reported')
                assert y['reported']==scores['score'] and y['name']==name
                r=dict(x,**auth,input_sha256=digest(path),**{k:scores[k] for k in ('n_atoms','n_clashes','n_occupancy_reset','normalized_sha256')})
                r.update(y)
                check(r,path)
                target.with_suffix('.tmp').write_text(json.dumps(r,sort_keys=True))
                target.with_suffix('.tmp').replace(target)
            send(done=True);proc.stdin.close()
            assert proc.wait(timeout=30)==0
        finally:
            if proc.poll() is None:
                proc.stdin.close()
                try:proc.wait(timeout=10)
                except subprocess.TimeoutExpired:proc.terminate();proc.wait(timeout=15)
def atoms(path):
    return b''.join(l+b'\n' for l in path.read_bytes().splitlines() if l.startswith((b'ATOM',b'HETATM')))
def check(r,path=None):
    assert r['jar']==JAR and r['helper']==HELPER_HASH
    assert r['calls']==['templates','create','clashscore','delete']
    assert r['reported']==round(1000*r['n_clashes']/r['n_atoms'],2)
    assert re.fullmatch('[a-f0-9]{64}',r['xml_sha256'])
    if path:
        raw=atoms(path)
        assert r['natoms']==len(raw.splitlines()) and r['atoms_sha256']==sha(raw) and r['input_sha256']==digest(path)
    root=ET.Element('measureScores')
    st=ET.SubElement(root,'structure')
    desc=ET.SubElement(st,'description')
    ET.SubElement(desc,'filename').text=r['name'];ET.SubElement(desc,'errors')
    ET.SubElement(st,'score').text=str(r['reported'])
    assert r['response_sha256']==sha(ET.tostring(root,encoding='utf-8',xml_declaration=True))
def run(smoke=False):
    import rnaqua4 as engine
    assert digest(HELPER)==HELPER_HASH
    jobs=list(panel())
    if smoke:jobs=jobs[:1]+[(p.name,p) for p in engine.FIXTURES]
    else:jobs+=[(p.name,p) for p in engine.FIXTURES]
    FOLDER.mkdir(parents=True,exist_ok=True)
    identity=dict(**executables(),image=IMAGE,service=digest(SVC),engine=digest(Path(engine.__file__)),controller=digest(Path(__file__)))
    cache=WORK/sha(json.dumps(identity,sort_keys=True).encode())
    cache.mkdir(exist_ok=True)
    pending=[]
    for name,p in jobs:
        assert re.fullmatch(r'[A-Za-z0-9._-]+\.pdb',name) and '..' not in name
        shutil.copyfile(p,FOLDER/name)
        result=cache/(name+'.json')
        if result.exists():check(json.loads(result.read_text()),p)
        else:pending.append((name,p))
    n=min(len(pending),int(os.environ.get('LOCAL_CLASH_WORKERS','4')))
    print('remaining',len(pending),'workers',n,cache.name,flush=True)
    if n:
        with cf.ThreadPoolExecutor(n) as pool:
            list(pool.map(lambda j:worker(j,pending[j::n],cache),range(n)))
    rows=[json.loads((cache/(name+'.json')).read_text()) for name,_ in jobs]
    assert executables().items()<=identity.items()
    if smoke:print([(x['name'],x['reported']) for x in rows]);return
    OUT.mkdir(exist_ok=True,parents=True)
    (OUT/'records.json').write_text(json.dumps(dict(**identity,records=rows),sort_keys=True,indent=1)+'\n')
    verify()
def verify():
    doc=json.loads((OUT/'records.json').read_text())
    assert doc['image']==IMAGE and doc['service']==digest(SVC) and doc['engine']==digest(ROOT/'src/rnaqua4.py')
    assert doc['controller']==digest(Path(__file__))
    assert all(re.fullmatch('[a-f0-9]{64}',doc[k]) for k in ('reduce_sha256','probe_sha256'))
    rows=doc['records'];assert len(rows)==len(set(r['name'] for r in rows))==453
    assert len(set(r['xml_sha256'] for r in rows))==453
    for (name,p),r in zip(panel(),rows[:450],strict=True):
        assert r['name']==name
        check(r,p)
    for r,expected in zip(rows[450:],(26.30,2.06,10.57),strict=True):
        check(r);assert r['reported']==expected
    assert [r['name'] for r in rows if r['fragments']]==['14_ChenPostExp_1_rpr.pdb']
    print('Verified 450 panel and 3 fixture transactions')
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='verify':verify()
    else:
        assert mode in ('smoke','run')
        run(mode=='smoke')

