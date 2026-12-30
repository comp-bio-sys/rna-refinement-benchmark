"""Portable verification of the released RNA3D-Decoy vacuum series. No external tools."""
from archivevac import ROOT,OUT,cohort,sha,rows
from rnfresh_verify import coordinates,xyz
from validation_pairs import compare,flags
import csv,gzip,math,statistics,json,collections
def close(x,y,tol=1e-10):
    return math.isclose(float(x),float(y),abs_tol=tol,rel_tol=0)
def index(a,*keys):
    m={tuple(r[k] for k in keys):r for r in a};assert len(a)==len(m)
    return m
def metrics(q):
    for k in ('inf','inf_pair','inf_stack','inf_wc','inf_other'):
        a,b,c=(int(q[k+'_'+s]) for s in ('pred','ref','tp'))
        assert 0<=c<=min(a,b)
        assert close(q[k],c/math.sqrt(a*b) if a*b else 0)
    assert close(q['clashscore'],1000*int(q['n_clashes'])/int(q['n_atoms']))
    assert close(q['clashscore_05'],1000*int(q['n_clashes_05'])/int(q['n_atoms']))
    assert int(q['n_atoms'])==int(q['n_hydrogen'])+int(q['n_heavy'])

def geometry(paths,records,row):
    """Enumerate shared encoded restraint keys and evaluate by the law of cosines."""
    a,b,c=map(xyz,paths)
    assert set(a)==set(b)==set(c)
    keys=sorted(a)
    points=[[u[k] for k in keys] for u in (a,b,c)]
    def val(pts,ids):
        p,q=pts[ids[0]],pts[ids[1]]
        if len(ids)==2:return math.dist(p,q)
        t=pts[ids[2]]
        x,y,z=math.dist(p,q),math.dist(q,t),math.dist(p,t)
        return math.degrees(math.acos(max(-1,min(1,(x*x+y*y-z*z)/(2*x*y)))))
    for metric,width in [('bond',2),('angle',3)]:
        shared=set.intersection(*(set(flags(r,metric)) for r in records))
        assert len(shared)==int(row[metric+'_n3'])
        deltas=[[],[]];pyr=[];gain=[]
        for code in sorted(shared):
            idx=[((code>>(16*i))&65535)-1 for i in reversed(range(width))]
            assert min(idx)>=0 and max(idx)<len(a)
            u,v,w=[val(q,idx) for q in points]
            deltas[0].append(abs(u-w));deltas[1].append(abs(v-w))
            if width==3 and [keys[i][2] for i in idx]==['N1',"C1'","O4'"]:
                pyr.append(v-u);gain.append(abs(v-w)-abs(u-w))
        x,y=map(statistics.mean,deltas)
        for label,v in [('before',x),('after',y),('change',y-x)]:
            assert close(row[metric+'_mae_'+label],v)
        if width==3:
            assert len(pyr)==int(row['pyr_angle_n'])
            assert close(row['pyr_angle_shift'],statistics.mean(pyr)) and close(row['pyr_mae_change'],statistics.mean(gain))
    distances=[math.dist(a[k],b[k]) for k in keys]
    assert close(math.sqrt(statistics.mean(d*d for d in distances)),row['rms_shift_A'],.00087)
    assert close(max(distances),row['max_shift_A'],.00087)

def summary(paired):
    common={k for k,n in collections.Counter(z['target'] for z in paired).items() if n==2}
    assert len(common)==27
    rt=index(rows(OUT/'runtime.csv'),'subset','group')
    tab=index(rows(OUT/'summary.csv'),'subset','group','metric')
    assert len(rt)==6 and len(tab)==120
    for (subset,group),t in rt.items():
        assert subset in ('all','joint_targets','shift_gt_0.001_A')
        p=[x for x in paired if (subset=='all' or (subset=='joint_targets' and x['target'] in common)
                               or (subset=='shift_gt_0.001_A' and float(x['rms_shift_A'])>.001))
                               and (group=='pooled' or x['group']==group)]
        for label,n in [('models',len(p)),('targets',len({x['target'] for x in p})),('blocks',len({x['block'] for x in p}))]:
            assert int(t[label])==n
        elapsed=[float(x['seconds']) for x in p]
        for k,g in [('total',sum),('median',statistics.median),('mean',statistics.mean),('min',min),('max',max)]:
            assert close(t[k+'_seconds'],g(elapsed))
        for k in ('rms_shift_A','max_shift_A'):assert close(t['median_'+k],statistics.median(float(x[k]) for x in p))
        assert sum(int(x['ens_both_signs']) for x in p)==int(t['sign_sensitive_conformers'])
        mean=[float(x['ens_mean']) for x in p]
        assert [sum(x>0 for x in mean),sum(x==0 for x in mean),sum(x<0 for x in mean)]==[int(t['ensemble_mean_lddt_'+s]) for s in ('gain','tie','loss')]
        for (f,l,k),r in tab.items():
            if (f,l)!=(subset,group):continue
            assert all(t[x]==r[x] for x in ['models','targets','blocks']) and int(r['evaluable'])==len(p)
            a,b,d=[[float(q[x]) for q in p] for x in ([k+'_'+v for v in ['before','after','change']] if k.endswith('_mae') else [v+'_'+k for v in ['b','a','d']])]
            assert all(close(y-x,z) for x,y,z in zip(a,b,d))
            assert all(close(r['median_'+v],statistics.median(u)) for v,u in zip(('before','after','change'),(a,b,d)))
            assert close(r['mean_change'],statistics.mean(d))
            if k=='lddt':
                assert int(r['gain_gt_005'])==sum(x>.005 for x in d) and int(r['loss_gt_005'])==sum(x<-.005 for x in d)
            direction=1 if k.startswith(('lddt','inf')) else -1
            assert int(r['higher_better'])==(direction==1)
            assert [sum(x*direction>0 for x in d),sum(x==0 for x in d),sum(x*direction<0 for x in d)]==[int(r[v]) for v in ('improved','tied','worse')]

def check():
    panel=cohort()
    old=index(panel,'id')
    logs=index(rows(OUT/'run_log.csv'),'id')
    protocol={(r['script_sha256'],r['seed'],r['openmm']) for r in rows(ROOT/'results/openmm_runs.csv')}
    assert len(protocol)==1
    paired=index(rows(OUT/'paired.csv'),'id')
    masks=index(rows(OUT/'matched.csv'),'id')
    states=index(rows(OUT/'states.csv'),'id','stage')
    con=index(rows(OUT/'conformers.csv'),'id','conformer')
    baseline=index(rows(ROOT/'results/accuracy/all_conformers.csv'),'id','conformer')
    maps=index(rows(ROOT/'data/modern_mapping.csv'),'id','position')
    with gzip.open(OUT/'residues.csv.gz','rt') as f:sites=index(list(csv.DictReader(f)),'id','stage','position')
    with gzip.open(OUT/'validation.jsonl.gz','rt') as f:records=index([json.loads(z) for z in f],'id','stage')
    assert set(old)==set(logs)==set(paired)==set(masks)
    assert len(con)==587 and set(con)==set(baseline)
    assert len(records)==144 and len(maps)==2753 and len(sites)==5506 and len(states)==114
    for (mid,),x in paired.items():
        r=old[mid,];run=logs[mid,];m=masks[mid,];t=r['target']
        assert all(x[k]==r[k] for k in ('group','block','length','reference_id','target','conformers'))
        assert run['status']=='ok' and (run['script_sha256'],run['seed'],run['openmm']) in protocol
        assert run['script_sha256']==sha(ROOT/'src/amber_minimize.py') and int(run['seed'])==120126
        assert float(run['energy_start_kJmol'])>=float(run['energy_end_kJmol'])
        assert all(close(x[k],run[k]) for k in ('seconds','rms_shift_A','max_shift_A','n_heavy'))
        paths=[ROOT/'data/models'/(mid+'.pdb'),OUT/'openmm'/(mid+'.pdb'),ROOT/'data/references'/(t+'.pdb')]
        digests=list(map(sha,paths))
        assert digests[0]==x['b_sha256']==r['b_sha256']==run['input_sha256']
        assert digests[1]==x['a_sha256']==run['output_sha256'] and digests[2]==x['reference_sha256']
        v=[records[key]['record'] for key in [(mid,'modern_before'),(mid,'openmm'),(t,'references')]]
        assert digests==[q['sha256'] for q in v]
        matched=compare(v[0],v[1])
        for k,u in matched.items():
            if k!='id':assert close(u,m[k])
        for tag,stage,q,path in zip(['b','a'],['before','openmm'],v,paths):
            state=states[mid,stage]
            assert state['sha256']==q['sha256'] and state['target']==t
            for k,value in q['model'].items():
                if k!='id':assert close(value,state[k])
            metrics(state)
            coordinates(path,paths[2],{'n_heavy':state['n_heavy'],'primary_lddt':state['lddt'],'primary_rmsd_A':state['rmsd']},state)
            for k in [v[2:] for v in x.keys() if v.startswith('d_')]:
                if k in ('bond','angle','suite','pucker'):
                    assert close(x[tag+'_'+k],m[k+'_pct_'+('before' if tag=='b' else 'after')])
                    for j in ('n','fixed','introduced'):assert x[k+'_'+j]==m[k+'_'+j]
                else:
                    assert close(state[k],x[tag+'_'+k])
                    if tag=='b':assert close(state[k],r['b_'+k])
            for i,res in enumerate(q['residues'],1):
                site=sites[mid,stage,str(i)];source=maps[mid,str(i)]
                assert all(site[k]==source[k] for k in source)
                assert site['base']==res['base']==r['sequence'][i-1] and res['resseq']==i
                for k in ('clash_n','clash_05_n','bond_n','bond_out','angle_n','angle_out','pucker_out','suite_out'):
                    if res[k] is None:assert not site[k]
                    else:assert close(site[k],res[k])
        geometry(paths,v,x)
        delta=[]
        for i in range(1,1+int(x['conformers'])):
            z=con[mid,str(i)]
            assert z['target']==t and close(z['before'],baseline[mid,str(i)]['before'])
            assert close(float(z['openmm'])-float(z['before']),z['delta'])
            if i==1:assert close(z['before'],x['b_lddt']) and close(z['openmm'],x['a_lddt'])
            delta.append(float(z['delta']))
        assert close(x['ens_min'],min(delta)) and close(x['ens_max'],max(delta)) and close(x['ens_mean'],statistics.mean(delta))
        assert int(x['ens_both_signs'])==(min(delta)<0<max(delta))
    summary(list(paired.values()))
    print('Verified 57 restrained vacuum runs, 114 model states, 30 references, 587 conformer pairs, 5,506 mapped positions and 120 summary rows.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    check()
