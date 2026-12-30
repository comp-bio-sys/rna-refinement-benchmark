"""Count qualifying equally optimal alternatives in all potentially positive alignments."""
import csv, gzip, hashlib, itertools
from exposure4_local import A,load_pdb,seed_records,read,save,R,D,flags,traceback
def run():
    lib=load_pdb()
    seeds=list(dict.fromkeys(s for _,_,_,s in seed_records() if s))
    res=[]
    with gzip.open(R/'rfam_seed_index.csv.gz','rt') as f:
        for t in csv.DictReader(f):
            assert hashlib.sha256(seeds[int(t['ref_index'])].encode()).hexdigest()==t['digest']
    targets={t['code']:t['sequence'] for t in read(D/'targets.csv')}
    for key,refs in [('pdb',lib),('rfam',[(s,False) for s in seeds])]:
        srcs=['chai','boltz'] if key=='pdb' else ['rfam']
        with gzip.open(R/(key+'_tracebacks.csv.gz'),'rt') as f:
            for code,group in itertools.groupby(csv.DictReader(f),key=lambda d:d['query']):
                q=targets[code];n=len(q)
                criteria=[('80_80',0),('80_90',2)]+([('60_80',1)] if key=='pdb' else [])
                counts={(k,c):dict(query=code,library=k,criterion=c,screened=0,enumerated=0,multiple_optima=0,max_optima=0,
                                  first_qualifies=0,any_qualifies=0,all_qualify=0,variable=0) for k in srcs for c,_ in criteria}
                for t in group:
                    s,early=refs[int(t['ref_index'])]
                    active=[r for (k,c),r in counts.items() if k!='chai' or early]
                    for r in active:r['screened']+=1
                    # At 80% identity every alignment scores >=0.6 per column. Hence
                    # for >=60% (>=80%) coverage, score >=0.36 (>=0.48) times n.
                    if int(t['sw'])*100<(36 if key=='pdb' else 48)*n or len(s)*5<(3 if key=='pdb' else 4)*n:continue
                    a=A.align(q,s)
                    assert int(a.score)==int(t['sw'])
                    outcomes=[flags(traceback(q,s,v),n) for v in a]
                    assert len(outcomes)==len(a)>0
                    for k in srcs:
                        if k=='chai' and not early:continue
                        for c,ix in criteria:
                            r=counts[k,c]
                            x=[z[ix] for z in outcomes];r['enumerated']+=1
                            r['multiple_optima']+=len(x)>1;r['max_optima']=max(r['max_optima'],len(x))
                            r['first_qualifies']+=x[0];r['any_qualifies']+=any(x);r['all_qualify']+=all(x)
                            r['variable']+=any(x)!=all(x)
                for r in counts.values():
                    if r['variable']:print(r,flush=True)
                res.extend(counts.values())
                print(key,code,flush=True)
    save(R/'optimal_ties.csv',res)
if __name__=='__main__':run()
