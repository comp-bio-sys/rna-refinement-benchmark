"""Portable, standard-library-only verification of the released expanded RNAdvisor checks."""
from pathlib import Path
import collections,csv,gzip,hashlib,itertools,json,math,re,statistics,sys
from rnexpand_config import ROOT,F,O,W,SEED,GROUPS,check_screen
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def index(rows,*names):
    d={tuple(r[k] for k in names):r for r in rows}
    assert len(d)==len(rows)
    return d
def records(p):
    with gzip.open(O/p,'rt') as f:return index([json.loads(l) for l in f],'pdb')
def equal(a,b,tol=1e-12):
    return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)
# Reuse only the portable coordinate and interaction calculations.
from rnfresh_verify import coordinates,interactions

def run(partial=False):
    screen={r['id']:r for r in read(F/'screening.csv') if r['status']=='eligible'}
    targets={'X_'+r['code']:r for r in read(ROOT/'data/expansion/targets.csv')}
    assert len(targets)==10
    files=(ROOT/'data/expansion/freeze.sha256').read_text().splitlines()
    assert sha(ROOT/'data/expansion/targets.csv')==next(x.split()[0] for x in files if x.endswith('data/expansion/targets.csv'))
    state=index(read(F/'states.csv'),'id','stage')
    matched=index(read(F/'matched.csv'),'id','protocol')
    actual=index(read(O/'states.csv'),'id','stage')
    paired=index(read(O/'paired.csv'),'id','protocol')
    supplied=index(read(F/'paired.csv'),'id','protocol')
    runs=index(read(F/'run_log.csv'),'id','stage')
    assert set(actual)<=set(state) and set(paired)<=set(supplied)
    before={i for i,t in actual if t=='before'}
    attempted=index(read(O/'attempts.csv'),'id','protocol')
    expected_attempts=set(itertools.product(before,('qrnas','openmm')))
    assert set(attempted)==expected_attempts=={k for k in runs if k[0] in before}
    complete={k for k in expected_attempts if runs[k]['status']=='ok'}
    unobtained=expected_attempts-complete
    assert {(i,'before') for i in before}|complete==set(actual)
    assert {k for k in state if k[0] in before}==set(actual)
    assert complete==set(paired)=={k for k in supplied if k[0] in before}=={k for k in matched if k[0] in before}
    assert len(actual)==3*len(before)-len(unobtained)
    assert len(paired)==2*len(before)-len(unobtained)
    for (mid,stage),a in attempted.items():
        src=runs[mid,stage]
        assert all(a[k]==actual[mid,'before'][k] for k in ('id','target','condition','group','precision','seed','method'))
        assert all(a[k]==src.get(k,'') for k in ('status','seconds','error','input_sha256','output_sha256'))
        assert a['input_sha256']==actual[mid,'before']['sha256']
        assert int(a['observed_pair'])==int(src['status']=='ok')
        if (mid,stage) in unobtained:
            assert src['status']=='failed' and not a['output_sha256']
        else:assert a['output_sha256']==actual[mid,stage]['sha256']
    avail=index(read(O/'availability.csv'),'condition')
    labels_present={actual[mid,'before']['condition'] for mid in before}
    assert set(avail)=={(k,) for k in labels_present|{'all'}}
    for (label,),a in avail.items():
        ids={mid for mid in before if label=='all' or actual[mid,'before']['condition']==label}
        assert int(a['seed'])==SEED and len(ids)==int(a['before'])
        for stage in ('qrnas','openmm'):
            obs=sum((mid,stage) in actual for mid in ids)
            assert [int(a[stage+'_'+k]) for k in ('attempted','observed','missing')]==[len(ids),obs,len(ids)-obs]
    if not partial:
        assert set(actual)==set(state) and set(paired)==set(supplied)==set(matched)
        assert before==set(screen)
        n=len(targets)*len(GROUPS)
        assert len(before)==n and len(runs)==2*n
        assert {r['target'] for r in screen.values()}==set(targets)
        assert {(r['target'],r['group']) for r in screen.values()}==set(itertools.product(targets,GROUPS))
    assert {(i,k) for i,k in actual if k!='before'}==set(paired)
    assert {k for k,r in runs.items() if r['status']=='ok' and k[0] in before}==set(paired)
    mc=records('mc_records.jsonl.gz');ost=records('ost_records.jsonl.gz')
    assert len(ost)==len(actual)
    assert len(mc)==len(actual)+len({s['target'] for s in actual.values()})
    parsed={k:interactions(v['stdout']) for k,v in mc.items()}
    for (mid,stage),s in actual.items():
        p=ROOT/s['source'];ref=ROOT/s['reference'];origin=screen[mid]
        check_screen(origin)
        assert s['method']==origin['method'] and s['precision']==origin['precision'] and s['group']==origin['group']
        assert s['target']==origin['target'] and int(s['seed'])==int(origin['seed'])
        labels={('Boltz-2','bf16-mixed'):('mixed','boltz_mixed_bf16'),
                ('Boltz-2','32-true'):('full','boltz_full_fp32'),
                ('Chai-1','portable CPU'):('portable','chai_portable')}
        assert (s['group'],s['condition'])==labels[s['method'],s['precision']]
        target=targets[s['target']]
        assert target['reference_sha256']==s['ref_sha256'] and target['code']==origin['reference_id']
        assert len(target['sequence'])==int(s['n_residues'])==int(target['length'])
        obs=json.loads((ROOT/origin['source']).with_suffix('.json').read_bytes())
        assert obs['output_sha256']==origin['sha256'] and obs['seed']==int(s['seed'])==SEED
        assert obs['reference_id']==target['code']
        vr=json.loads((F/'validation/references'/(s['target']+'.json')).read_bytes())
        assert vr['sha256']==s['ref_sha256'] and int(vr['model']['n_heavy'])==int(s['n_heavy'])
        assert sha(p)==s['sha256']==state[mid,stage]['sha256']
        assert sha(ref)==s['ref_sha256']==origin['reference_sha256']==sha(ROOT/'data/expansion/references'/ref.name)
        assert sha(ROOT/origin['source'])==origin['sha256']
        if stage=='before':assert s['sha256']==origin['normalized_sha256']
        else:
            assert runs[mid,stage]['output_sha256']==s['sha256']
            assert runs[mid,stage]['input_sha256']==origin['normalized_sha256']
        v=json.loads((F/'validation'/stage/(mid+'.json')).read_bytes())
        assert v['sha256']==s['sha256']
        for k,r in [('clashscore','cctbx_clashscore'),('n_atoms','probe_atoms'),('n_clashes','raw_clashes'),('n_residues','n_residues'),('n_heavy','n_heavy')]:
            assert equal(s[r],v['model'][k]) and equal(s[r],state[mid,stage][k])
        assert equal(s['cctbx_clashscore'],int(s['raw_clashes'])*1000/int(s['probe_atoms']))
        for k,r in [('lddt','primary_lddt'),('rmsd','primary_rmsd_A'),('inf','barnaba_inf')]:
            assert equal(s[r],state[mid,stage][k])
        coordinates(p,ref,s,state[mid,stage])
        assert equal(s['rnadvisor_rmsd_A'],s['primary_rmsd_A'],1e-4)
        assert equal(abs(float(s['rnadvisor_rmsd_A'])-float(s['primary_rmsd_A'])),s['abs_rmsd_difference_A'])
        model,reference=(s['pdb'],),(s['refpdb'],)
        for key,digest in [(model,'mcout_sha256'),(reference,'ref_mcout_sha256')]:
            assert hashlib.sha256(mc[key]['stdout'].encode()).hexdigest()==s[digest]
        a,na=parsed[model];b,nb=parsed[reference]
        assert na==nb and len(na)==int(s['n_residues'])
        assert ''.join(b for i,b in na)==target['sequence']
        for kind in ['all','wc','nwc','stack']:
            x,y=[{u for u in vals if kind=='all' or u[0]==kind} for vals in (a,b)]
            n,m,c=len(x),len(y),len(x&y)
            assert [int(s['mc_'+kind+'_'+q]) for q in ['n_model','n_ref','tp']]==[n,m,c],(mid,stage,kind)
            if n*m:assert equal(s['mc_inf_'+kind],c/math.sqrt(n*m))
            else:assert kind!='all' and not s['mc_inf_'+kind]
        origin=ost[model];helper=origin['helper'];controls=origin['controls']
        assert all(origin[k]==s[k] for k in ('sha256','ref_sha256','pdb','refpdb'))
        assert helper['status']=='SUCCESS' and helper['ost_version']=='2.9.2' and helper['chain_mapping']=={'A':'A'}
        assert not helper['lddt_no_stereochecks'] and not helper['inconsistent_residues'] and helper['lddt_inclusion_radius']==15
        assert helper['model']=='/in/'+s['pdb'] and helper['reference']=='/in/'+s['refpdb']
        assert helper['aln'][0].splitlines()[1]==helper['aln'][0].splitlines()[3]
        assert equal(helper['lddt'],s['rnadvisor_lddt']) and equal(helper['bb_lddt'],s['rnadvisor_bb'])
        for k in ['fixed','symmetry','bb']:assert equal(controls[k],s['ost_'+k])
        assert round(controls['bb'],3)==helper['bb_lddt']
        assert equal(round(controls['symmetry'],3),s['ost_symmetry_rounded'])
        assert equal(controls['fixed'],s['primary_lddt'],1e-4)
        assert equal(abs(controls['fixed']-float(s['primary_lddt'])),s['abs_ost_fixed_difference'])
        for role in ['model','reference']:
            for key in ['clashes','bad_bonds','bad_angles']:
                assert len(helper[role+'_'+key])==int(s['ost_'+role+'_'+key])
    with (O/'paired.csv').open(newline='') as f:
        metrics=[k[6:] for k in next(csv.reader(f)) if k.startswith('delta_')]
    assert len(metrics)==15
    groups=collections.defaultdict(list)
    for (mid,stage),r in paired.items():
        q=supplied[mid,stage];s=matched[mid,stage]
        for field in ('id','target','method','group','precision','seed','condition'):
            assert r[field]==actual[mid,'before'][field]==actual[mid,stage][field]
        groups[r['condition'],stage].append(r)
        for k in metrics:
            x,y,d=[float(r[tag+'_'+k]) for tag in ('before','after','delta')]
            if k=='angle_pct':
                assert equal(x,s['angle_pct_before']) and equal(y,s['angle_pct_after'])
            elif k=='angle_mae':
                assert equal(x,q['angle_mae_before']) and equal(y,q['angle_mae_after'])
            else:
                assert equal(x,actual[mid,'before'][k]) and equal(y,actual[mid,stage][k])
            assert equal(y-x,d)
    summary=index(read(O/'summary.csv'),'condition','protocol','metric')
    assert set(summary)==set(itertools.product(labels_present,('qrnas','openmm'),metrics))
    for (g,stage,k),r in summary.items():
        group=groups[g,stage]
        assert len(group)==int(r['runs']) and len(set(x['target'] for x in group))==int(r['targets'])
        assert r['attempted']==avail[g,][stage+'_attempted']
        assert r['missing']==avail[g,][stage+'_missing'] and int(r['runs'])+int(r['missing'])==int(r['attempted'])
        assert sum(int(r[k]) for k in ('improved','tied','worse'))==len(group)
        if not group:
            assert not any(r[k] for k in ['median_before','median_after','median_change'])
            continue
        for tag in ['before','after','delta']:
            vals=[float(x[tag+'_'+k]) for x in group]
            assert equal(statistics.median(vals),r['median_'+('change' if tag=='delta' else tag)])
        if k in ['primary_rmsd_A','rnadvisor_rmsd_A','cctbx_clashscore','raw_clashes','angle_pct','angle_mae']:vals=[-x for x in vals]
        assert [sum(x>0 for x in vals),sum(x==0 for x in vals),sum(x<0 for x in vals)]==[int(r[k]) for k in ['improved','tied','worse']]
    contrasts=index(read(O/'precision_pairs.csv'),'target','seed','protocol') if (O/'precision_pairs.csv').exists() else {}
    expected={k:{(r['target'],r['seed'],r['protocol']) for r in paired.values() if r['group']==k} for k in ['mixed','full']}
    assert set(contrasts)==expected['mixed']&expected['full']
    for (target,seed,stage),r in contrasts.items():
        a,b=[paired[r[k+'_id'],stage] for k in ['mixed','full']]
        assert a['seed']==b['seed']==seed and a['target']==b['target']==target
        assert (a['condition'],b['condition'])==('boltz_mixed_bf16','boltz_full_fp32')
        for k in metrics:
            x=float(a['delta_'+k]);y=float(b['delta_'+k])
            assert equal(x,r['mixed_delta_'+k]) and equal(y,r['full_delta_'+k])
            assert equal(x-y,r['mixed_minus_full_delta_'+k])
    if SEED==2:
        assert not contrasts
    elif not partial:
        missing_contrasts={(screen[i]['target'],'1',stage) for i,stage in unobtained if screen[i]['group'] in ('mixed','full')}
        assert set(contrasts)==set(itertools.product(targets,('1',),('qrnas','openmm')))-missing_contrasts
    print('Verified',len(before),'runs,',len(actual),'states,',len(mc),'MC-Annotate records,',len(paired),'refinement pairs and',len(contrasts),'precision contrasts.')
    print('Missing primary outputs',len(unobtained),sorted(unobtained))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    run('--partial' in sys.argv)
