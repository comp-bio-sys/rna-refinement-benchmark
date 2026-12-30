"""Frozen paths and run identities for the independent review extension."""
from pathlib import Path
import csv,os,hashlib
ROOT=Path(__file__).resolve().parents[1]
def sha(f):
    with Path(f).open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def read(f):
    with Path(f).open(newline='') as h:return list(csv.DictReader(h))
PRIOR=['8ZNQ','23JZ','9HRO','8ITS','9XAL']
def layout(branch):
    if branch not in ('precision','s1','s2'):raise ValueError(branch)
    base=ROOT/'data'/('expansion' if branch=='precision' else 'extension5')
    runs=ROOT/'data'/('run5'+branch)
    out=ROOT/'results'/('run5'+branch)
    seed=1 if branch=='s1' else 2
    entries=[r for r in read(base/'targets.csv') if branch!='precision' or r['code'] in PRIOR]
    if branch=='precision':assert [r['code'] for r in entries]==PRIOR
    else:
        assert len(entries)==len({r['code'] for r in entries}) and not {r['code'] for r in entries}.intersection(PRIOR)
        for line in (ROOT/'data/run5s1/locked.sha256').read_text().splitlines():
            h,f=line.split('  ')
            assert sha(ROOT/f)==h,f
    return base,runs,out,seed,entries
def records(branch):
    base,runs,out,seed,rows=layout(branch)
    for r in rows:
        c=r['code']
        if branch=='precision':
            yield runs/f'boltz/predictions/XB_{c}_s2_bf16.pdb',c,'Boltz-2',2,'bf16-mixed','precision'
        else:
            yield runs/f'boltz/predictions/XB_{c}_s{seed}_fp32.pdb',c,'Boltz-2',seed,'32-true','new'
            yield runs/f'chai/predictions/{c}.cif',c,'Chai-1',seed,'portable CPU','new'
def branch():return os.environ['STUDY5_BRANCH']

