"""Download the frozen public RCSB PDB entries. No research files are sent."""
import subprocess,json,re,gzip
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path('data/expansion')
cache=root/'depositions'
cache.mkdir(parents=True,exist_ok=True)
codes=[i['identifier'] for i in json.loads((root/'rcsb.json').read_text())['result_set']]
def fetch(c):
    assert re.fullmatch(r'[A-Z0-9]{4}',c)
    path=cache/(c+'.cif.gz')
    if not path.exists():
        r=subprocess.run(['curl','-fsSL','--retry','2','--max-time','35','-o',str(path)+'.part','https://files.rcsb.org/download/'+c+'.cif.gz'])
        if r.returncode:return 'failed '+c
        Path(str(path)+'.part').replace(path)
    assert gzip.decompress(path.read_bytes()).lstrip().lower().startswith(b'data_'+c.lower().encode())
    return c
if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool:
        for i,k in enumerate(pool.map(fetch,codes),1):print(i,k,flush=True)
