"""Offline launch for pinned RNAdvisor and OpenStructure."""
from pathlib import Path
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
W=ROOT/'work/rnmore'
IMAGE='sayby77/rnadvisor-lddt-slim@sha256:c92916baae3b39563eb18f2e5a842a70b3863e3b44fc08bcb738b6ee21374fb4'
def one(shard):
    file='rnmore_ost_controls.py' if job=='controls' else 'rnmore_ost_worker.py'
    cmd=['docker','run','--rm','--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges',
         '--tmpfs','/tmp:rw,size=128m','--tmpfs','/app/tmp:rw,size=48m','--platform','linux/amd64','--cpus','1',
         '-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','PYTHONDONTWRITEBYTECODE=1',
         '-v',f'{W}/input:/in:ro','-v',f'{W}/ost:/out:rw','-v',f'{ROOT}/tools/rnadvisor/rnadvisor:/host/rnadvisor:ro',
         '-v',f'{ROOT}/src/{file}:/worker.py:ro','-v',f'{W}/{which}.tsv:/jobs:ro',
         '--entrypoint','python3' if job=='helper' else '/usr/local/bin/ost',IMAGE,'/worker.py',job,str(shard),str(n)]
    if job=='controls':cmd.remove('controls')
    subprocess.run(cmd,check=True)
if __name__=='__main__':
    job,which,n=sys.argv[1:]
    n=int(n)
    assert job in ['helper','direct','controls'] and which in ['smoke','panel','all'] and 1<=n<=3
    with ThreadPoolExecutor(n) as pool:list(pool.map(one,range(n)))
