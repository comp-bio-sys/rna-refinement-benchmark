"""Follow-up to the RNAdvisor discrepancy. Hold the OpenStructure scorer fixed."""
from study5 import ROOT,PRIOR,sha,read
import csv,sys,json,shutil,io,math,statistics
from concurrent.futures import ThreadPoolExecutor
import rnmore_ost as native
R=ROOT/'results'
D=R/'review5'
W=ROOT/'work'/'screen5'
A=D/'stereocheck_states.json'
NEW=['8HZE','9HRF','9EBV','12CI']
SCRIPT=ROOT/'src/rnmore_ost_worker.py'
def inputs():
    rows={}
    for folder in ('rnexpand','rnseed2','rn5s1','rn5s2'):
        for r in read(R/folder/'states.csv'):
            if r['group'] not in ['full','portable'] or r['stage'] not in ['before','qrnas']:continue
            assert sha(ROOT/r['source'])==r['sha256'] and sha(ROOT/r['reference'])==r['ref_sha256']
            assert r['pdb'] not in rows
            rows[r['pdb']]=r
    assert len(rows)==120
    return rows
def calculate(rows):
    for sub in ('input','ost'):(W/sub).mkdir(exist_ok=True,parents=True)
    jobs=[]
    for p,r in sorted(rows.items()):
        for file,field in [(p,'source'),(r['refpdb'],'reference')]:
            dst=W/'input'/file;src=ROOT/r[field]
            if dst.exists():assert sha(src)==sha(dst)
            else:shutil.copyfile(src,dst)
        jobs.append(p+' '+r['refpdb']+'\n')
    (W/'panel.tsv').write_text(''.join(jobs))
    native.W=W;native.n=2;native.job='direct';native.which='panel'
    with ThreadPoolExecutor(2) as pool:list(pool.map(native.one,range(native.n)))
    records=[json.loads((W/'ost'/(p+'.direct.json')).read_text()) for p in sorted(rows)]
    A.write_text(json.dumps(dict(image=native.IMAGE,worker_sha256=sha(SCRIPT),records=records),indent=2)+'\n')
if __name__=='__main__' and sys.argv[1]=='run':
    calculate(inputs())

def process(rows,write):
    raw=json.loads(A.read_text())
    assert raw['image']==native.IMAGE and raw['worker_sha256']==sha(SCRIPT)
    records={r['pdb']:r for r in raw['records']}
    assert len(records)==len(raw['records'])==120 and set(rows)==set(records)
    pairs={}
    for p,r in sorted(rows.items()):
        z=records[p];v=z['values']
        for field in ('sha256','ref_sha256','refpdb'):assert r[field]==z[field]
        assert round(v['default'],3)==float(r['rnadvisor_lddt'])
        assert abs(v['unchecked']-float(r['ost_symmetry']))<1e-10
        assert all(0<=v[k]<=1 for k in ('default','unchecked'))
        assert r['seed'] in ('1','2')
        key=(r['target'][2:],r['group'])
        a=pairs.setdefault(key,{})
        idx=(int(r['seed']),r['stage'])
        assert idx not in a
        a[idx]=dict(screened=v['default'],unscreened=v['unchecked'],fixed=float(r['primary_lddt']),
            reported=float(r['rnadvisor_lddt']),rounded_control=float(r['ost_symmetry_rounded']),
            clashes=v['model_clashes'],angles=v['model_bad_angles'],bonds=v['model_bad_bonds'])
    assert len(pairs)==30
    f=io.StringIO()
    allrows=[]
    for (code,group),a in sorted(pairs.items()):
        assert len(a)==4
        d=dict(code=code,group=group,primary=int(code in NEW),combined=int(code in NEW+PRIOR))
        for key in a[1,'before']:
            for stage in ['before','qrnas']:
                d[key+'_'+stage]=statistics.fmean(a[s,stage][key] for s in [1,2])
            for s in [1,2]:d[key+'_s'+str(s)]=a[s,'qrnas'][key]-a[s,'before'][key]
            d[key+'_delta']=statistics.fmean(d[key+'_s'+str(s)] for s in [1,2])
        d['screening_contribution']=d['screened_delta']-d['unscreened_delta']
        d['reversal']=int(d['screened_delta']*d['unscreened_delta']<0)
        allrows.append(d)
    w=csv.DictWriter(f,fieldnames=list(allrows[0]),lineterminator='\n');w.writeheader();w.writerows(allrows)
    p=D/'stereocheck_targets.csv'
    if write:p.write_text(f.getvalue())
    else:assert f.getvalue()==p.read_text()
    for flag in ['primary','combined','all']:
        for g in ['full','portable']:
            data=[r for r in allrows if r['group']==g and (flag=='all' or r[flag])]
            print(flag,g,len(data),'gains fixed, unscreened, screened, reported, reversals',
                *(sum(r[k+'_delta']>1e-12 for r in data) for k in ['fixed','unscreened','screened','reported']),
                sum(r['reversal'] for r in data))
    print('All 120 states match the original RNAdvisor and unscreened OpenStructure values at their respective precision.')
if __name__=='__main__' and sys.argv[1] in ('tables','verify'):
    process(inputs(),sys.argv[1]=='tables')

