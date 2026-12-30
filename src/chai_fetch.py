#!/usr/bin/env python3
"""Retrieve the seven stock Chai-1 files. No sequences or user data are sent."""
import hashlib, json, os, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from time import sleep
root=Path(__file__).resolve().parents[1]
tools=root/'tools/chai'
cache=tools/'cache'
data=root/'data/local_chai'
prefix='https://chaiassets.com/chai1-inference-depencencies/'
assets={'feature_embedding.pt':(4587962,'765a9407c7aadead90de445e6269b418'),
        'bond_loss_input_proj.pt':(5502,'d19af4bba7e474d2d47f4df367be1abf'),
        'token_embedder.pt':(6286772,'d9f0bca6372220416eb3f199925bf220'),
        'confidence_head.pt':(55259496,'da056064b335ee351d65de6fe5e77561'),
        'conformers_v1.apkl':(124726115,'2d903d1952f1e6ebb409ad4ce0d2e8cd-15'),
        'trunk.pt':(633042135,'418c5a454b47e6821f57b7ffcb60720d'),
        'diffusion_module.pt':(476546304,'f3e2ff34596540e94b0415767b6c55e8')}
def digest(path,method='sha256'):
    with path.open('rb') as f:return hashlib.file_digest(f,method).hexdigest()
def etag(path,expected):
    if '-' not in expected:return digest(path,'md5')
    parts=[]
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024**2),b''):parts.append(hashlib.md5(chunk).digest())
    return hashlib.md5(b''.join(parts)).hexdigest()+'-'+str(len(parts))

def fetch(name):
    n,tag=assets[name]
    suffix=('' if name.endswith('.apkl') else 'models_v2/')+name
    url=prefix+suffix
    dest=cache/suffix
    dest.parent.mkdir(parents=True,exist_ok=True)
    part=dest.with_name(name+'.part')
    if not dest.exists():
        for i in range(4):
            proc=subprocess.run(['curl','-fsSL','--connect-timeout','20','--max-time','350','--continue-at','-','--output',part,url])
            if proc.returncode==0 and part.stat().st_size==n:break
            sleep(1<<i)
        if part.stat().st_size!=n or etag(part,tag)!=tag:raise ValueError('Asset integrity mismatch '+name)
        part.rename(dest)
    if dest.stat().st_size!=n or etag(dest,tag)!=tag:raise ValueError('Asset integrity mismatch '+name)
    rec=dict(name=name,url=url,bytes=n,etag=tag,sha256=digest(dest))
    print(name,n,rec['sha256'],flush=True)
    return rec
if __name__=='__main__':
    data.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(7) as ex:rows=list(ex.map(fetch,assets))
    (data/'assets.json').write_text(json.dumps(rows,indent=2)+'\n')
