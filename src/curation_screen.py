#!/usr/bin/env python3
"""Independent reconstruction of all 317 mapping decisions, excluding the prior Round V track screen."""
from pathlib import Path
from collections import defaultdict
import hashlib, csv, re, math
from functools import lru_cache
import numpy as np
from curation_references import D,atoms
# Include phosphate except at the standardized 5-prime hydroxyl.
BASE={a:set(("P OP1 OP2 O5' C5' C4' O4' C3' O3' C2' O2' C1' "+b).split()) for a,b in {
    'A':'N1 C2 N3 C4 C5 C6 N6 N7 C8 N9','G':'N1 C2 N2 N3 C4 C5 C6 O6 N7 C8 N9','U':'N1 C2 O2 N3 C4 O4 C5 C6','C':'N1 C2 O2 N3 C4 N4 C5 C6'}.items()}
def load(path,chain='*'):
    residues={};atoms={}
    for l in Path(path).read_text(errors='replace').splitlines():
        if l.startswith('ENDMDL'):break
        if l[:6] not in ['ATOM  ','HETATM'] or l[16] not in [' ','A','1']:continue
        if chain!='*' and chain!=l[21]:continue
        b=l[17:20].strip().upper()
        if b in ('RA','RC','RG','RU'):b=b[-1]
        a=l[12:16].strip().replace('*',"'")
        if a in ['O1P','O2P']:a='OP'+a[1]
        if a not in BASE.get(b,set()):continue
        k=(l[21],int(l[22:26]),l[26]);residues.setdefault(k,b)
        assert residues[k]==b and (k,a) not in atoms
        atoms[k,a]=[float(l[i:i+8]) for i in [30,38,46]]
    return list(residues),''.join(residues.values()),atoms
def check(row,seen):
    mk,m,x=load(row['model_path']);rk,r,y=load(row['reference_path'],row['reference_chain'])
    short,longer=sorted([m,r],key=len)
    # Detect overlapping substring matches too, whereas str.count alone skips overlaps.
    offset=[i for i in range(len(longer)-len(short)+1) if longer[i:i+len(short)]==short]
    assert len(set(k[0] for k in mk))==1
    if len(offset)!=1:return 'not an exact contiguous match'
    if len(short)/len(longer)<.9:return 'under 90% coverage'
    if not 25<=len(short)<=120:return 'outside length range'
    for k,s,loc,tag in [(rk,r,y,'reference'),(mk,m,x,'prediction')]:
        start=0 if s==short else offset[0]
        order=k[start:start+len(short)];arr={}
        for i,b in enumerate(short):
            for a in BASE[b]-(set() if i else {'P','OP1','OP2'}):
                if (order[i],a) not in loc:return 'incomplete '+tag
                arr[i+1,b,a]=loc[order[i],a]
        if len(set(v[0] for v in order))>1:
            # At the chemically modified site 52 only, CASP's author chain ID is A instead of 0.
            assert tag=='reference' and row['target']=='R1288'
            assert [v[0] for v in order]==['0']*51+['A']+['0']*6
            assert order[51][1]==52 and short[51]=='A'
            for j in (51,52):
                assert 1.5<math.dist(arr[j,short[j-1],"O3'"],arr[j+1,short[j],"P"])<1.7
        for i in range(1,len(short)):
            if math.dist(arr[i,short[i-1],"O3'"],arr[i+1,short[i],"P"])>4:return 'chain discontinuity >4 A in '+tag
        if not row['exclusion']:
            dest='data/references/'+row['target'] if tag=='reference' else 'data/models/'+row['id']
            keys,xyz=atoms(dest+'.pdb')
            assert sorted(arr)==keys and np.array_equal(np.array([arr[k] for k in keys]),xyz),row['id']
    digest=hashlib.sha256(np.array(sorted(arr.values()),dtype='<f8').tobytes()).hexdigest()
    assert digest==row['coord_hash']
    h=(row['target'],digest)
    if h in seen:
        assert row['duplicate_of']==seen[h];return 'duplicate coordinates'
    seen[h]=row['id'];return ''
if __name__=='__main__':
    rows=list(csv.DictReader(open('data/screening.csv')))
    out=[];seen={}
    for r in sorted(rows,key=lambda a:a['id']):
        outcome=check(r,seen)
        out.append(dict(id=r['id'],pool=r['pool'],target=r['target'],recorded=r['exclusion'] or 'included',independent=outcome or 'included',agreement=outcome==r['exclusion']))
    with (D/'screen_recheck.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
    print(sum(a['agreement'] for a in out),'of',len(out),'decisions match. Retained model and reference coordinates verified.')
    assert all(r['agreement'] for r in out)
