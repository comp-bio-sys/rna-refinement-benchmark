"""Independent historical overlap check with exact integer distance and substring tests.

The compact record reports aggregate sequence distances and identifiers, not raw historical RNA.
To refresh use the same gzipped SEQRES snapshot. Without --calculate no network or cache is needed.
"""
from pathlib import Path
import collections,csv,gzip,hashlib,io,json,sys
D=Path('data/expansion')
H=D/'history'
F=Path('work/expand/pdb_seqres.txt.gz')
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def edit(x,y):
    # Unit-cost Levenshtein bit-vector recurrence, x is the short query.
    mask=(1<<len(x))-1;last=1<<(len(x)-1)
    eq=collections.defaultdict(int)
    for i,c in enumerate(x):eq[c]|=1<<i
    score=len(x);vp=mask;vn=0
    for ch in y:
        a=eq[ch]|vn
        d0=(((a&vp)+vp)^vp)|a
        hp=vn|~(d0|vp)
        hn=vp&d0
        score+=int(bool(hp&last))-int(bool(hn&last))
        hp=(hp<<1)|1
        vn=hp&d0
        vp=((hn<<1)|~(d0|hp))&mask
    return score
def longest(q,r):
    a=0;b=min(len(q),len(r))+1
    while b-a>1:
        k=(a+b)//2
        if any(q[j:j+k] in r for j in range(len(q)-k+1)):a=k
        else:b=k
    return a
def queries():
    q={r['code']:r['sequence'] for r in read(D/'targets.csv')}
    q.update({v['reference_id']:v['sequence'] for v in read(Path('data/modern_cohort.csv')) if v['reference_id'] in {'8JHP','8UPT','8SCF','9OBM'}})
    assert len(q)==14
    return q
def calculate():
    assert edit('GATTACA','GCATGCU')==4 and edit('ABC','ABC')==0 and edit('ACT','T')==2
    assert {hashlib.sha256(F.read_bytes()).hexdigest()}=={r['pdb_seqres_sha256'] for r in read(H/'coverage.csv')}
    ids=set((H/'boltz_accessions.txt').read_text().split())
    library=collections.defaultdict(list)
    with gzip.open(F,'rt') as f:
        for hdr in f:
            s=next(f).strip()
            k=hdr[1:].split()[0]
            if k.split('_')[0].upper() in ids and 'mol:na' in hdr.split() and s and 'T' not in s:library[s].append(k)
    buf=io.StringIO()
    for s,chains in sorted(library.items(),key=lambda z:min(z[1])):
        buf.write(json.dumps(dict(chains=sorted(chains),length=len(s),digest=hashlib.sha256(s.encode()).hexdigest()),separators=(',',':'))+'\n')
    (H/'chains.jsonl.gz').write_bytes(gzip.compress(buf.getvalue().encode(),mtime=0))
    buf=io.StringIO();w=csv.writer(buf,lineterminator='\n')
    w.writerow(['query','ref_index','edit','longest_exact'])
    for k,q in queries().items():
        print('Checking',k,len(library),flush=True)
        for i,s in enumerate(sorted(library,key=lambda z:min(library[z]))):
            w.writerow([k,i,edit(q,s),longest(q,s)])
    (H/'distances.csv.gz').write_bytes(gzip.compress(buf.getvalue().encode(),mtime=0))
def verify():
    target=queries()
    with gzip.open(H/'chains.jsonl.gz','rt') as f:refs=list(map(json.loads,f))
    assert len(refs)==len({r['digest'] for r in refs})==5002
    table=collections.defaultdict(dict)
    with gzip.open(H/'distances.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            i=int(r['ref_index']);l=refs[i]['length'];n=len(target[r['query']])
            assert abs(l-n)<=int(r['edit'])<=max(l,n) and 0<=int(r['longest_exact'])<=min(l,n)
            assert i not in table[r['query']]
            table[r['query']][i]=(1-int(r['edit'])/max(l,n),int(r['longest_exact']))
    for cover in read(H/'coverage.csv'):
        cutoff=cover['cutoff']
        ids=set((H/(cutoff+'_accessions.txt')).read_text().split())
        lib={i:[s for s in r['chains'] if s.split('_')[0].upper() in ids] for i,r in enumerate(refs)}
        lib={i:v for i,v in lib.items() if v}
        assert len(lib)==int(cover['unique_sequences']) and sum(map(len,lib.values()))==int(cover['chains'])
        assert len({c.split('_')[0].upper() for v in lib.values() for c in v})==int(cover['with_na_without_T'])
        for r in read(H/'neighbours.csv'):
            if r['cutoff']!=cutoff:continue
            k=r['code'];d=table[k]
            assert len(d)==len(refs)
            assert abs(max(d[i][0] for i in lib)-float(r['max_global_similarity']))<1e-14
            assert max(d[i][1] for i in lib)==int(r['longest_exact'])
            assert sum(len(lib[i]) for i in lib if d[i][0]==1)==int(r['exact_length_and_sequence'])
            assert sum(len(lib[i]) for i in lib if d[i][1]==len(target[k]))==int(r['full_query_contained'])
            assert any(r['nearest'] in lib[i] and abs(d[i][0]-float(r['max_global_similarity']))<1e-14 for i in lib)
            assert any(r['longest_example'] in lib[i] and d[i][1]==int(r['longest_exact']) for i in lib)
    print(sum(map(len,table.values())),'independent sequence comparisons verified at both cutoffs.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    if '--calculate' in sys.argv:calculate()
    verify()
