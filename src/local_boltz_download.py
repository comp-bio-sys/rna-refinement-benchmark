#!/usr/bin/env python3
"""Resume official Boltz-2 assets and verify the published SHA-256 digests."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import hashlib
import shutil
import subprocess
import time

root=Path(__file__).resolve().parents[1]
cache=root/'tools/local_boltz/cache'
parts=root/'work/local_boltz/parts'
files={'boltz2_conf.ckpt':(2286561469,'090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1'),
       'mols.tar':(1855662080,'39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7'),
       'boltz2_aff.ckpt':(2062139170,'dcc5cd3722b1c9eaa34267e4ae32f55cbbf1963f4c19319381ccfa30fdd2ca9e')}

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def fetch(piece):
    name,a,b=piece
    p=parts/f'{name}.{a}'
    url='https://huggingface.co/boltz-community/boltz-2/resolve/main/'+name
    for attempt in range(4):
        size=p.stat().st_size if p.exists() else 0
        if size==b-a:return p
        if size>b-a:raise ValueError(f'Unexpected chunk size for {p}')
        # A partial response is kept even after a timeout so it can be resumed.
        with p.open('ab') as out:
            c=subprocess.run(['curl','-fsSL','--range',f'{a+size}-{b-1}',
                '--connect-timeout','20','--max-time','240','--max-filesize',
                str(b-a-size),url],stdout=out,stderr=subprocess.PIPE)
        if c.returncode==0 and p.stat().st_size==b-a:
            print(time.strftime('%H%M%S'),p.name,'done',flush=True)
            return p
        time.sleep(2**attempt)
    raise RuntimeError(f'Could not finish {p}, restart to resume')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,choices=range(1,11),default=4)
    parser.add_argument('--include-affinity',action='store_true',help='Only needed by the complete upstream CLI')
    args=parser.parse_args()
    parts.mkdir(exist_ok=True,parents=True)
    cache.mkdir(exist_ok=True,parents=True)
    chunk=48*1024**2
    for name,(size,sha) in files.items():
        if name=='boltz2_aff.ckpt' and not args.include_affinity:continue
        dest=cache/name
        if dest.exists():
            if dest.stat().st_size!=size or digest(dest)!=sha:raise ValueError('Bad asset '+name)
            continue
        p=cache/(name+'.part')
        p.touch(exist_ok=True)
        if p.stat().st_size>size:raise ValueError(f'Bad prefix {name}')
        tasks=[(name,a,min(a+chunk,size)) for a in range(p.stat().st_size,size,chunk)]
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            chunks=list(ex.map(fetch,tasks))
        assembled=cache/(name+'.assembling')
        with assembled.open('wb') as out:
            for part in [p]+chunks:
                with part.open('rb') as f:shutil.copyfileobj(f,out,4*1024**2)
        if assembled.stat().st_size!=size or digest(assembled)!=sha:
            raise ValueError('Checksum mismatch '+name)
        assembled.replace(dest)
        # Discard only the download fragments represented in the verified complete file.
        for fragment in [p]+chunks:
            fragment.unlink()
        print(name,sha,flush=True)
if __name__=='__main__':main()
