"""Verify the frozen release offline. Requires only Python 3.10+ and the standard library."""
from collections import Counter, defaultdict
from pathlib import Path
import csv, hashlib, json, math, sys, os, statistics
os.chdir(Path(__file__).resolve().parents[1])
if not __debug__: raise RuntimeError("Run without -O so assertions are active")
def rows(p):
    with open(p, encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def index(p):
    rr=rows(p)
    d={(r.get('id') or r['model_id']):r for r in rr}
    assert len(d)==len(rr),p
    return d
def digest(p):
    with open(p,'rb') as f: return hashlib.sha256(f.read()).hexdigest()
def hashes(file):
    entries=Path(file).read_text().splitlines()
    for entry in entries:
        sha,p=entry.split('  ',1)
        assert digest(p)==sha,p
    print(file,len(entries),'verified')
def atoms(p):
    a=tuple(x[12:27] for x in Path(p).read_text().splitlines() if x.startswith('ATOM  '))
    assert a and len(a)==len(set(a)),p
    return a
def equal(x,y):
    return math.isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-10)
def ids(tag):
    a=Path('data/'+tag+'.txt').read_text().split()
    assert len(a)==len(set(a))
    return set(a)
hashes('data/freeze.sha256')
if Path('SHA256SUMS').exists() and '--tables-only' not in sys.argv: hashes('SHA256SUMS')
cohort={**index('data/cohort.csv'),**index('data/modern_cohort.csv')}
assert len(cohort)==237 and len(rows('data/screening.csv'))==317
assert ids('panel')==set(k for k,r in cohort.items() if r.get('panel')=='True')
assert ids('pilot')<ids('panel')<ids('audit') and len(ids('pilot'))==50
assert ids('audit')-ids('panel')==ids('extension')
assert Counter(cohort[m]['pool'] for m in ids('panel'))=={'CASP16':75,'RNA-Puzzles':75}
assert len({cohort[m]['block'] for m in ids('panel')})==16
assert len({cohort[m]['target'] for m in ids('panel')})==19
assert sum(int(float(cohort[m]['n_atoms'])) for m in ids('panel'))==195678
mapped=defaultdict(list)
for tag in ('','modern_'):
    for r in rows('data/'+tag+'mapping.csv'): mapped[r['id']].append(r)
assert sum(len(mapped[m]) for m in ids('panel'))==9157
for m,r in cohort.items():
    assert ''.join(x['base'] for x in mapped[m])==r['sequence'],m
    assert [int(x['position']) for x in mapped[m]]==list(range(1,len(r['sequence'])+1))
    assert all(x['source_model'] and x['source_reference'] for x in mapped[m])
    assert atoms('data/models/'+m+'.pdb')==atoms('data/references/'+r['target']+'.pdb'),m
stages={'qrnas':('audit',180),'openmm':('panel',150),'openmm_seed':('sensitivity',30),
        'qrnas100':('sensitivity',30),'qrnas_default':('sensitivity',30),'qrnas_elec':('sensitivity',30),
        'qrnas_long':('long',6),'qrnas_modern':('modern',57)}
pairs={}
for stage,(group,size) in stages.items():
    base='modern_before' if group=='modern' else 'before'
    val='modern_qrnas' if group=='modern' else stage
    run=index('results/'+stage+'_runs.csv')
    A,B=[index('results/accuracy/'+k+'.csv') for k in (base,stage)]
    X,Y=[index('results/validation/'+k+'.csv') for k in (base,val)]
    match=index('results/validation/'+val+'_matched.csv')
    pair=pairs[stage]=index('results/tables/paired_'+stage+'.csv')
    assert set(pair)==set(match)==set(run)==set(Y)==set(B)==ids(group) and len(pair)==size,stage
    for m,r in pair.items():
        src='data/models/'+m+'.pdb'
        dst='results/'+stage+'/'+m+'.pdb'
        assert run[m]['status']=='ok' and atoms(src)==atoms(dst),m
        assert digest(src)==X[m]['sha256']==A[m]['sha256']==run[m]['input_sha256']==r['b_sha256'],m
        assert digest(dst)==Y[m]['sha256']==B[m]['sha256']==run[m]['output_sha256']==r['a_sha256'],m
        assert X[m]['n_heavy']==Y[m]['n_heavy']==A[m]['n_heavy']==B[m]['n_heavy']==run[m]['n_heavy']
        assert A[m]['n_contacts']==B[m]['n_contacts'] and A[m]['target']==B[m]['target']==cohort[m]['target']
        for k in ['clashscore','clashscore_05','lddt','rmsd','inf','bond','angle','suite','pucker']:
            if k.startswith('clash'): pre,post=X[m][k],Y[m][k]
            elif k in ('lddt','rmsd','inf'): pre,post=A[m][k],B[m][k]
            else:
                q=match[m]
                assert int(q[k+'_out_after'])-int(q[k+'_out_before'])==int(q[k+'_introduced'])-int(q[k+'_fixed'])
                pre,post=q[k+'_pct_before'],q[k+'_pct_after']
            assert equal(pre,r['b_'+k]) and equal(post,r['a_'+k]) and equal(float(post)-float(pre),r['d_'+k]),(stage,m,k)
    print(stage,size,'pairs passed coordinate, hash, contact, denominator and score checks')
p=[pairs['qrnas'][m] for m in ids('panel')]
o=list(pairs['openmm'].values())
z=list(pairs['qrnas_modern'].values())
def outcomes(a):
    return (sum(float(r['d_clashscore'])<0 for r in a),sum(float(r['d_lddt'])>0 for r in a),
            sum(float(r['d_clashscore'])<0 and float(r['d_angle'])>0 for r in a))
assert outcomes(p)==(120,78,109) and outcomes(o)==(123,2,117) and outcomes(z)==(55,30,55)
assert sum(abs(float(r['d_lddt']))<=.005 for r in p)==141
assert sum(float(r['d_lddt'])<0 for r in o)==144
assert sum(float(r['d_angle'])>0 for r in z)==57
assert len(rows('results/accuracy/all_conformers.csv'))==587
ens=rows('results/accuracy/ensemble_summary.csv')
assert sum(int(r['n'])>1 for r in ens)==49 and sum(float(r['minimum'])<0<float(r['maximum']) for r in ens)==17
rep=rows('results/accuracy/replication.csv')
assert len(rep)==63 and max(float(r['abs_diff']) for r in rep)<.000004
local=Path('data/local_boltz/processed')
fresh=index(local/'paired.csv')
for m,r in index(local/'qrnas_runs.csv').items():
    assert m in fresh
    a,b=[local/k/(m+'.pdb') for k in ('before','qrnas')]
    assert digest(a)==r['input_sha256'] and digest(b)==r['output_sha256']
    assert atoms(a)==atoms(b)==atoms('data/references/M_'+fresh[m]['reference_id']+'.pdb')
    for k in ('clashscore','lddt','rmsd','inf','angle_pct','bond_pct','suite_pct','pucker_pct'):
        t=fresh[m]
        assert equal(float(t['after_'+k])-float(t['before_'+k]),t['delta_'+k])
print('Verified',sum(len(t) for t in pairs.values()),'paired runs plus',len(fresh),'local Boltz-2 comparisons.')
print('Primary QRNAS median delta lDDT', statistics.median(float(r['d_lddt']) for r in p))
print('All checks passed.')

