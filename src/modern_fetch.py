#!/usr/bin/env python3
"""Retrieve the RNA3D-Decoy Level 1 release and isolate the preselected CIFs only.
A previously downloaded archive in work/qrnas/modern is reused after checksum validation.
No performance labels or confidence scores are used.
"""
from pathlib import Path
import argparse, csv, gzip, hashlib, re, subprocess, tarfile, time

ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'work/qrnas/modern'
OUT=ROOT/'data/modern'
DOI='10.5281/zenodo.23086377'
BASE='https://zenodo.org/api/records/23086377/files/'
FILES={'level1.tar.gz':('57adaa1116347d3df923b2a140947d65',2327797481),
       'README.md':('880d7d07f401536bea32db813a715d70',7228)}
ARCHIVE=CACHE/'level1.tar.gz'

def obtain(k):
    f=CACHE/k
    if not f.exists() or f.stat().st_size!=FILES[k][1]:
        subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','-C','-',
                        '-o',str(f),BASE+k+'/content'],check=True)
    verify(k)

def verify(k):
    digest=hashlib.md5()
    with (CACHE/k).open('rb') as src:
        for chunk in iter(lambda:src.read(4<<20),b''):
            digest.update(chunk)
    if digest.hexdigest()!=FILES[k][0]:
        raise ValueError(f'Zenodo checksum mismatch: {k}')

class GrowingFile:
    """Optional initial-download reader, blocking at a temporary end of file."""
    def __init__(self,f):
        self.f=f
    def read(self,n):
        end=time.monotonic()+240
        while self.f.tell()<FILES['level1.tar.gz'][1]:
            x=self.f.read(n)
            if x:
                return x
            if time.monotonic()>end:
                raise TimeoutError('No new compressed archive data for four minutes')
            time.sleep(.5)
        return b''

def isolate(stream=False):
    for sub in ('native','boltz','chai'):
        (CACHE/sub).mkdir(parents=True,exist_ok=True)
    seen=set()
    rows=[]
    with ARCHIVE.open('rb') as f, gzip.GzipFile(fileobj=GrowingFile(f) if stream else f,mode='rb') as ungz, \
         tarfile.open(fileobj=ungz,mode='r|',bufsize=1024*1024) as tar:
        for m in tar:
            if not m.isfile():
                continue
            path=m.name.removeprefix('RNA3D_decoys/level1/')
            folder=path.split('/')[0]
            if folder not in seen:
                print(folder, f.tell(), len(rows),'selected CIF files',flush=True)
                seen.add(folder)
            match=re.fullmatch(r'native/([a-zA-Z0-9]{4})\.cif',path)
            pred=re.fullmatch(r'(boltz|chai)/([a-zA-Z0-9]{4})/\2_\1_3_200_1_0\.cif',path)
            if not (match or pred):
                continue
            code=(match[1] if match else pred[2]).upper()
            p=CACHE/folder/(code+'.cif')
            if m.size>100*1024**2: raise ValueError('Unexpected coordinate size')
            payload=tar.extractfile(m).read()
            p.write_bytes(payload)
            rows.append(dict(code=code,kind=folder,member=m.name,size=m.size,
                             sha256=hashlib.sha256(payload).hexdigest()))
    if stream:
        verify('level1.tar.gz')
    if not rows or len(set((x['code'],x['kind']) for x in rows))!=len(rows):
        raise ValueError('Missing or duplicate archived member')
    with (OUT/'archive_members.csv').open('w',newline='') as fh:
        writer=csv.DictWriter(fh,fieldnames=list(rows[0]));writer.writeheader()
        writer.writerows(sorted(rows,key=lambda x:(x['code'],x['kind'])))
    print('Verified archive and extracted',len(rows),'CIF files',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--watch-download',action='store_true',help='Only when curl is actively writing the archive')
    opt=parser.parse_args()
    CACHE.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    obtain('README.md')
    if not opt.watch_download: obtain('level1.tar.gz')
    isolate(opt.watch_download)
