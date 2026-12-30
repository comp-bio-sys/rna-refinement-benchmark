"""Independent arithmetic checks for the reported results. Python 3.11+, no third-party imports."""
from pathlib import Path
from statistics import fmean
from collections import Counter, defaultdict
from math import comb, isclose
import csv, json, hashlib, sys

if not __debug__:
    raise RuntimeError("Run without -O so integrity and numerical assertions are enabled.")
root=Path(__file__).resolve().parents[1]
def read(name):
    folder="policy5" if name=="actions.csv" else "review5"
    with (root/"results"/folder/name).open(newline='',encoding='utf-8') as f:
        return list(csv.DictReader(f))

# The policy file contains overlapping sensitivity scopes. Use the original challenge only.
a=[r for r in read('actions.csv') if r['scope']=='challenge' and r['protocol']=='qrnas']
assert len(a)==len({r['id'] for r in a})==150
d=defaultdict(list)
joint=Counter()
for r in a:
    accept=float(r['modern'])<0
    assert accept==bool(int(r['use_refined_modern']))
    change=float(r['d_lddt'])
    joint[accept,(change>0)-(change<0)]+=1
    d[r['target']].append((accept,change))
assert len(d)==19 and (joint[1,1],joint[1,-1],joint[0,1])==(61,59,17)
keep=fmean(fmean(ok*x for ok,x in t) for t in d.values())
refine=fmean(fmean((ok-1)*x for ok,x in t) for t in d.values())
assert round(keep,6)==0.000696 and round(refine,6)==-0.000004
print('Challenge, 19 RNAs, 150 predictions. Of 120 accepted, 61 gained and 59 lost lDDT.')
print(f'Equal-RNA difference vs keeping {keep:+.6f}, vs refining {refine:+.6f}')

# Link all observed comparisons to their first-attempt status. Retain the three failures.
jobs=read('attempts.csv')
scores=read('by_seed.csv')
k=lambda r:(r['id'],r['protocol'])
assert len(jobs)==len(set(map(k,jobs)))==285
assert len(scores)==len(set(map(k,scores)))==282
assert {k(r) for r in jobs if r['status']=='ok'}==set(map(k,scores))
assert sum(r['status']=='failed' for r in jobs)==3
q=[r for r in scores if r['protocol']=='qrnas' and r['group'] in ('full','portable')]
assert len(q)==len({r['id'] for r in q})==60
raw=json.loads((root/'results/review5/stereocheck_states.json').read_text())['records']
values={r['pdb']:r['values'] for r in raw}
assert len(values)==len(raw)==120
means=defaultdict(list)
new={'8HZE','9HRF','9EBV','12CI'}
old={'8ZNQ','23JZ','9HRO','8ITS','9XAL'}
accepted=0
for r in q:
    cs=float(r['a_clashscore'])-float(r['b_clashscore'])
    gain=float(r['a_lddt'])-float(r['b_lddt'])
    assert isclose(gain,float(r['d_lddt']),abs_tol=1e-12)
    if r['code'] in new:accepted+=int(cs<0)
    b,z=[values[tag+'__'+r['id']+'.pdb'] for tag in ('before','qrnas')]
    off=z['unchecked']-b['unchecked']
    on=z['default']-b['default']
    assert isclose(off,float(r['delta_ost_symmetry']),abs_tol=1e-10)
    assert isclose(round(z['default'],3)-round(b['default'],3),float(r['delta_rnadvisor_lddt']),abs_tol=1e-10)
    means[r['code'],r['group']].append((cs,gain,off,on,r['seed']))
assert accepted==16 and len(means)==30
for key,r in means.items():
    assert len(r)==2 and {i[-1] for i in r}=={'1','2'}
    means[key]=tuple(fmean(c) for c in list(zip(*r))[:4])

def exact(a,b):
    n=a+b
    return min(1.,2*sum(comb(n,k) for k in range(min(a,b)+1))/(2**n))
p=[]
for g,label in [('full','Boltz-2'),('portable','Chai-1')]:
    def subset(which):
        return [means[t,g] for t in which]
    v=subset(new)
    x=sum(c<0 and l<=0 for c,l,_,__ in v)
    y=sum(c>=0 and l>0 for c,l,_,__ in v)
    p.append(exact(x,y))
    print(label,'primary clashscore decreases',sum(r[0]<0 for r in v),
          'lDDT gains',sum(r[1]>0 for r in v),'of 4, exact P',p[-1])
    print('  Combined primary gains',sum(r[1]>0 for r in subset(new|old)),
          'of 9, with conditional 9M6B',sum(r[1]>0 for r in subset(new|old|{'9M6B'})),'of 10')
ordered=sorted(p)
holm=[min(1,2*ordered[0]),min(1,max(2*ordered[0],ordered[1]))]
assert p==[0.125,0.25] and holm==[0.25,0.25]
print('Holm-adjusted P',holm)
for cohort,want in [(new,(1,8,7)),(new|old,(3,16,13)),({c for c,g in means},(6,27,21))]:
    v=[(u,s) for (c,g),(_,__,u,s) in means.items() if c in cohort]
    assert len(v)==2*len(cohort) and all(u*s!=0 for u,s in v)
    got=(sum(u>0 for u,s in v),sum(s>0 for u,s in v),sum(u*s<0 for u,s in v))
    assert got==want
    print(len(cohort),'RNAs,',len(v),'correlated target–predictor pairs. Unscreened gains, screened gains, reversals',got)
print('All checks passed. This calculation uses saved measurements and does not regenerate structures.')
