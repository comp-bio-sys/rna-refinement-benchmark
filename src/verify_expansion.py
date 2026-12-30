"""Independent arithmetic, provenance and attrition audit. Standard library only."""
import csv,hashlib,json,math,sys,gzip,statistics
from pathlib import Path
from collections import defaultdict, Counter
if not __debug__:raise SystemExit('Run with assertions enabled')
base=Path('data/expansion')
def rows(f):
    with open(f,newline='') as h:return list(csv.DictReader(h))
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def load(path):return json.loads(Path(path).read_text())
def near(x,y):
    if x in ('',None):assert y in ('',None);return
    assert math.isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-10),(x,y)
def must(d):
    assert len(d)==1
    return d[0]
def check_design():
    for line in (base/'freeze.sha256').read_text().splitlines():
        h,f=line.split('  ');assert sha(f)==h
    candidates=rows(base/'candidates.csv')
    targets=rows(base/'targets.csv')
    refs={r['code']:r for r in targets}
    assert len(refs)==len(targets)==10 and len(candidates)==92
    assert {r['code'] for r in candidates if r['selection']=='chosen'}==set(refs)
    for r in candidates:assert sha(base/'depositions'/(r['code']+'.cif.gz'))==r['sha256']
    assert len({r['doi'] for r in targets if r['doi']})==8
    for c,r in refs.items():
        assert len(r['sequence'])==int(r['length']) and set(r['sequence'])<=set('ACGU')
        assert r['release']>'2023-06-01' and 25<=int(r['length'])<=100
        assert r['method']=='SOLUTION NMR' or float(r['resolution'])<=3
        assert sha(base/'references'/('X_'+c+'.pdb'))==r['reference_sha256']
        assert gzip.decompress((base/'ensembles'/(c+'.pdb.gz')).read_bytes()).count(b'MODEL ') == int(r['conformers'])
    def lev(a,b):
        v=list(range(len(b)+1))
        for i,x in enumerate(a,1):
            w=[i]
            for j,y in enumerate(b,1):w.append(min(v[j]+1,w[-1]+1,v[j-1]+int(x!=y)))
            v=w
        return v[-1]
    matches=rows(base/'similarity.csv')
    assert all(float(r['similarity'])<.8 for r in matches)
    pair=[r for r in matches if r['other_set']=='new']
    assert len(pair)==90
    for r in pair:
        x=refs[r['code']]['sequence'];y=refs[r['other']]['sequence']
        near(r['similarity'],1-lev(x,y)/max(len(x),len(y)))
    history=rows(base/'history/neighbours.csv')
    for source in ['chai','boltz']:
        r=[v for v in history if v['set']=='replication' and v['cutoff']==source]
        assert len(r)==10
        assert {v['code'] for v in r if max(float(v[k]) for k in ('longest_fraction','max_global_similarity'))>=.8}=={'9JA7','9MFH'}
        assert int(must([v for v in r if v['code']=='9JA7'])['exact_length_and_sequence'])==(12 if source=='boltz' else 0)
    return refs
def labels(path):
    return [l[12:27] for l in path.read_bytes().splitlines() if l.startswith(b'ATOM  ')]
def one(seed,refs,partial):
    out=Path('results/expanded' if seed==1 else 'results/seed2')
    scr=rows(out/'screening.csv')
    assert len(scr)==(30 if seed==1 else 20)
    assert len({(r['group'],r['reference_id']) for r in scr})==len(scr)
    done={r['id']:r for r in scr if r['status']=='eligible'}
    if not partial:assert set(r['status'] for r in scr)<={'eligible','excluded'}
    maps=defaultdict(list)
    for r in rows(out/'residue_map.csv'):maps[r['id']].append(r)
    for r in scr:
        if partial and r['status']=='not generated':continue
        src=Path(r['source']);j=load(src.with_suffix('.json'))
        target=r['reference_id'];ref=refs[target]
        assert int(r['seed'])==seed==j['seed'] and target==j['reference_id']
        assert sha(src)==j['output_sha256']==r['sha256']
        directory=src.parents[1]
        if r['method']=='Boltz-2':
            assert not j['steering'] and not j['msa_server'] and j['sequence']==ref['sequence']
            assert j['structure_api_sha256']==sha('src/replicate_boltz_infer.py')
            assert j['precision']==r['precision'] and j['recycling_steps']==3 and j['sampling_steps']==200 and j['diffusion_samples']==1
            assert sha(directory/'inputs'/(target+'.yaml'))==j['input_sha256']
        else:
            assert not j['options']['use_msa_server'] and not j['options']['use_templates_server']
            assert j['options']['num_diffn_samples']==1 and j['options']['num_diffn_timesteps']==200
            assert sha(directory/'inputs'/(target+'.fasta'))==j['input_sha256']
            assert sha(directory/'provenance'/(target+'.scores.npz'))==j['scores_sha256']
        if r['status']=='excluded':
            assert r['reason'];continue
        mid=r['id'];chain=maps[mid]
        assert [int(t['position']) for t in chain]==list(range(1,1+int(r['length'])))
        assert ''.join(t['base'] for t in chain)==ref['sequence']
        model=out/'data/models'/(mid+'.pdb');exp=out/'data/references'/(r['target']+'.pdb')
        assert labels(model)==labels(exp) and sha(model)==r['normalized_sha256']
        assert sha(exp)==ref['reference_sha256']==r['reference_sha256']
        assert float(r['max_link_A'])<=4 and float(r['broken_links'])==0
    pairs={};attempts=set();failures=set()
    for prefix in ('','controls_'):
        states={(r['id'],r['stage']):r for r in rows(out/(prefix+'states.csv'))}
        runs={(r['id'],r['stage']):r for r in rows(out/(prefix+'run_log.csv'))}
        for key,z in runs.items():
            assert key not in attempts and z['status'] in {'ok','failed'} and z['input_sha256']==done[key[0]]['normalized_sha256']
            attempts.add(key)
            if z['status']=='failed':
                assert z['error'] and key not in states
                failures.add(key)
        conformers=defaultdict(list)
        for r in rows(out/(prefix+'conformers.csv')):
            conformers[r['id'],r['protocol']].append(r)
        for r in rows(out/(prefix+'paired.csv')):
            i,k=r['id'],r['protocol']
            assert (i,k) not in pairs and i in done
            pairs[i,k]=r
            u,v=states[i,'before'],states[i,k];run=runs[i,k]
            assert u['sha256']==done[i]['normalized_sha256']==run['input_sha256']
            file=out/'results'/k/(i+'.pdb')
            assert labels(file)==labels(out/'data/models'/(i+'.pdb'))
            assert v['sha256']==sha(file)==run['output_sha256'] and run['status']=='ok'
            assert float(r['refine_s'])>0 and float(r['inference_s'])>0
            near(r['refine_s'],run['seconds'])
            for col in ['lddt','lddt_far','lddt_noOP','rmsd','inf','clashscore','clashscore_05','bond','angle','suite','pucker']:
                if not r['b_'+col] or not r['a_'+col]:assert not r['d_'+col];continue
                near(float(r['a_'+col])-float(r['b_'+col]),r['d_'+col])
                if col not in ('bond','angle','suite','pucker'):
                    near(r['a_'+col],v[col]);near(r['b_'+col],u[col])
            near(float(r['angle_mae_after'])-float(r['angle_mae_before']),r['angle_mae_change'])
            ens=conformers[i,k]
            assert sorted(int(g['conformer']) for g in ens)==list(range(1,1+int(r['conformers'])))
            for g in ens:near(float(g['after'])-float(g['before']),g['delta'])
            near(ens[0]['delta'],r['d_lddt'])
            ds=[float(g['delta']) for g in ens]
            near(r['ens_min'],min(ds));near(r['ens_mean'],statistics.mean(ds));near(r['ens_max'],max(ds))
    assert set(pairs)==attempts-failures
    assert len(attempts)==sum(3 if r['group']=='mixed' else 4 for r in done.values())
    if not partial:
        exact=rows(out/'coordinate_replication.csv')
        assert len(exact)==len(pairs)+len(done)
        for r in exact:
            if r['stage']=='before':assert done[r['id']]['normalized_sha256']==r['input_sha256']
            else:near(r['lddt'],pairs[r['id'],r['stage']]['a_lddt'])
            near(int(r['passed'])/int(r['tests']),r['lddt'])
            assert float(r['rmsd_difference_A'])<1e-9
        jit=rows(out/'rounding.csv')
        assert len(jit)==len(pairs)
        for r in jit:
            near(pairs[r['id'],r['protocol']]['d_lddt'],r['nominal'])
            assert int(r['positive'])+int(r['negative'])+int(r['tied'])==64
    print(seed,len(done),'eligible outputs',len(pairs),'paired changes')
    return done,pairs
def main():
    ref=check_design()
    partial='--partial' in sys.argv
    d,p=one(1,ref,partial)
    if partial:return
    e,q=one(2,ref,partial)
    base1=Path('results/expanded');base2=Path('results/seed2')
    m=rows(base2/'model_metadata.csv')
    assert len({r['id'] for r in m})==len(m)==267+len(d)+len(e)
    for r in m:assert Path(r['input_file']).is_file() and Path(r['reference_file']).is_file()
    for r in rows(base1/'effects.csv'):
        sub=[v for v in p.values() if v['group']==r['group'] and v['protocol']==r['protocol']]
        if r['subset']=='diffraction':sub=[v for v in sub if int(v['conformers'])==1]
        if r['subset']=='no_close_history':sub=[v for v in sub if v['reference_id'] not in {'9JA7','9MFH'}]
        assert len(sub)==int(r['n'])
        for col,k,sign in [('clash','d_clashscore',-1),('lddt','d_lddt',1),('angle_up','d_angle',1),('mae_up','angle_mae_change',1)]:
            assert sum(float(v[k])*sign>0 for v in sub)==int(r[col])
    for r in rows(base1/'reversal.csv'):
        if r['metric']!='d_angle':continue
        vs=[v for v in p.values() if v['protocol']==r['protocol']]
        u={v['reference_id']:v for v in vs if v['group']=='full'}
        w={v['reference_id']:v for v in vs if v['group']=='mixed'}
        use=set(u)&set(w)
        if r['subset']=='no_close_history':use-={'9JA7','9MFH'}
        if r['subset']=='diffraction':use={k for k in use if int(u[k]['conformers'])==1}
        assert len(use)==int(r['n'])
        assert sum(float(w[k]['d_angle'])<0<float(u[k]['d_angle']) for k in use)==int(r['events'])
    comp=rows(base2/'target_pairs.csv')
    for r in comp:
        for i,pairs in enumerate([p,q],1):
            v=must([k for k in pairs.values() if all(k[c]==r[c] for c in ('reference_id','group','protocol'))])
            near(v[r['metric']],r['seed'+str(i)])
        near(r['mean'],(float(r['seed1'])+float(r['seed2']))/2)
        assert (r['opposite']=='True')==(float(r['seed1'])*float(r['seed2'])<0)
    print(len(m),'prediction records,',len(comp),'matched seed outcomes')
if __name__=='__main__':main()
