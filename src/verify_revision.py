#!/usr/bin/env python3
"""Verify the revision and the original frozen study offline, using the Python standard library."""
from verify_release import *
from collections import defaultdict
def lookup(fn,cols):
    rr=rows(fn);d={tuple(r[c] for c in cols):r for r in rr}
    assert len(d)==len(rr),fn
    return d
def validate(c,r,pre,post):
    for k in ('clashscore','clashscore_05','n_clashes','bond','angle','suite','pucker','lddt','lddt_far','rmsd','inf'):
        if k in ('bond','angle','suite','pucker'):
            n=int(c[k+'_n']); assert n>0
            x,y=[int(c[k+'_out_'+s]) for s in ('before','after')]
            assert y-x==int(c[k+'_introduced'])-int(c[k+'_fixed'])
            assert 0<=x<=n and 0<=y<=n
            x=100*x/n;y=100*y/n
        else:x,y=float(pre[k]),float(post[k])
        assert equal(x,r['b_'+k]) and equal(y,r['a_'+k]) and equal(y-x,r['d_'+k]),(r['id'],k,x,y)
def checks():
    for k in ('design','precision','sampling','solvent'):hashes('data/replication/'+k+'.sha256')
    d=index('results/curation/screen_recheck.csv')
    assert len(d)==317 and all(r['agreement']=='True' for r in d.values())
    assert len({cohort[m]['coord_hash'] for m in ids('audit')})==177
    assert len({cohort[m]['coord_hash'] for m in ids('panel')})==147
    assert len({cohort[m]['coord_hash'] for m in ids('unique150')})==150
    assert len(ids('unique150')&ids('panel'))==147
    assert ids('obc_check')|ids('sensitivity')==ids('panel') and not ids('obc_check')&ids('sensitivity')
    assert Counter(cohort[m]['pool'] for m in ids('unique150'))=={'CASP16':75,'RNA-Puzzles':75}
    assert len(rows('results/rnmore/panel_ost.csv'))==450 and len(rows('results/rnmore/all_mc.csv'))==756
    assert max(float(t['abs_ost_fixed_difference']) for t in rows('results/rnmore/panel_ost.csv'))<.0000047
    ss=lookup('results/rnmore/summary.csv',['protocol','metric'])
    assert [int(ss[(k,'rnadvisor_lddt')]['improved']) for k in ['qrnas','openmm']]==[59,40]
    t=lookup('results/curation/reference_sensitivity.csv',['analysis','method','metric'])['deposited','qrnas','lddt']
    assert [int(t[c]) for c in ('n','targets','clash_gain','gain','sign_changes_from_frozen')]==[134,17,106,71,4]
    for r in rows('results/curation/reference_mapping.csv'):
        if r['pdb']:assert digest('results/curation/cache/'+r['pdb']+'.cif')==r['sha256']
    trials={'openmm_extension':30,'openmm_retry':2,'openmm_repeat':32,'openmm_obc':30,'openmm_obc_check':120,'qrnas_std500':30,'qrnas_standard_off':30}
    completed=0
    preA=index('results/accuracy/before.csv');preV=index('results/validation/before.csv')
    for protocol,n in trials.items():
        log=index('results/'+protocol+'_runs.csv')
        assert len(log)==n
        a=index('results/accuracy/'+protocol+'.csv');v=index('results/validation/'+protocol+'.csv')
        c=index('results/validation/'+protocol+'_matched.csv')
        tab=index('results/revision/paired_'+protocol+'.csv')
        assert set(a)==set(v)==set(c)==set(tab)==set(m for m,r in log.items() if r['status']=='ok')
        if protocol=='openmm_extension':assert len(a)==28
        if protocol=='openmm_retry':assert len(a)==1
        if protocol=='openmm_repeat':assert set(a)==ids('sensitivity')
        if protocol=='openmm_obc_check':
            assert set(log)==ids('obc_check')
            e=lookup('results/revision/contrasts.csv',['effect','metric'])['OBC2_minus_vacuum_check','d_lddt']
            assert int(e['n'])==len(a)
            diff=statistics.mean(float(a[m]['lddt'])-float(pairs['openmm'][m]['a_lddt']) for m in a)
            assert equal(e['mean'],diff)
            flags=index('results/revision/solvent_membership.csv')
            assert set(flags)==set(a)|ids('sensitivity')
            multiplicity=Counter(cohort[m]['coord_hash'] for m in ids('panel'))
            first={cohort[m]['coord_hash'] for m in ids('sensitivity')}
            check={cohort[m]['coord_hash'] for m in a}
            assert len(first&check)==2
            all_obc={**pairs['openmm_obc'],**tab}
            for m,r0 in flags.items():
                k=cohort[m]['coord_hash']
                assert k==r0['coord_hash']
                assert (k in first&check)==(r0['same_coordinates_in_other_split']=='True')
                assert (m in a and multiplicity[k]==1)==(r0['unique_check']=='True')
                assert (min(float(all_obc[m]['rms_shift_A']),float(pairs['openmm'][m]['rms_shift_A']))>=.001)==(r0['both_moved']=='True')
            for tag in ('unique_check','both_moved'):
                gg=[m for m,x in flags.items() if x[tag]=='True']
                e=lookup('results/revision/contrasts.csv',['effect','metric'])['OBC2_minus_vacuum_'+tag,'d_lddt']
                assert int(e['n'])==len(gg)
                assert equal(e['mean'],statistics.mean(float(all_obc[m]['a_lddt'])-float(pairs['openmm'][m]['a_lddt']) for m in gg))
        if protocol in ['openmm_obc','qrnas_std500','qrnas_standard_off']:assert set(a)==ids('sensitivity')
        for mid,r in tab.items():
            src='data/models/'+mid+'.pdb';dst='results/'+protocol+'/'+mid+'.pdb'
            assert atoms(src)==atoms(dst)
            assert digest(src)==log[mid]['input_sha256']==preA[mid]['sha256']==preV[mid]['sha256']==r['b_sha256']
            assert digest(dst)==log[mid]['output_sha256']==a[mid]['sha256']==v[mid]['sha256']==r['a_sha256']
            assert preA[mid]['n_contacts']==a[mid]['n_contacts']
            if protocol=='openmm_repeat':assert digest(dst)==pairs['openmm'][mid]['a_sha256']
            validate(c[mid],r,{**preA[mid],**preV[mid]},{**a[mid],**v[mid]})
        pairs[protocol]=tab;completed+=len(tab)
        print(protocol,len(tab),'verified outputs,',n-len(tab),'non-successes retained')
    for tag,group,exp in [('QRNAS',pairs['qrnas'],(120,75,109)),('OpenMM',{**pairs['openmm'],**pairs['openmm_extension']},(124,2,118))]:
        assert outcomes([group[m] for m in ids('unique150')])==exp
    n=rows('results/revision/coordinate_sensitivity.csv')
    assert len(n)==300 and sum(int(r['opposite_sign'])>0 and r['protocol']=='qrnas' for r in n)==3
    assert len(rows('results/revision/rigid_control.csv'))==768
    print(completed,'additional control states passed')
def predictions():
    root=Path('results/fresh')
    d=index(root/'screening.csv');s=lookup(root/'states.csv',['id','stage'])
    pairs=lookup(root/'paired.csv',['id','protocol']);match=lookup(root/'matched.csv',['id','protocol'])
    assert set(pairs)==set(match)
    assert sum(r['method']=='Boltz-2' for r in d.values())==26
    assert {r['reference_id'] for r in d.values() if r['method']=='Chai-1'}=={'8JHP','8SCF','8UPT','9OBM'}
    contrast=rows('results/revision/precision_pairs.csv')
    assert len(contrast)==12 and len([t for t in contrast if t['control']=='32-true'])==8
    for t in contrast:
        x=pairs[t['mixed_id'],'qrnas'];y=pairs[t['control_id'],'qrnas']
        assert x['reference_id']==y['reference_id']==t['reference_id'] and x['seed']==y['seed']==t['seed']
        assert float(x['d_angle'])<0<float(y['d_angle'])
        assert float(x['angle_mae_change'])<0<float(y['angle_mae_change'])
        assert equal(t['mixed_d_lddt'],x['d_lddt']) and equal(t['control_d_lddt'],y['d_lddt'])
    logs=lookup(root/'run_log.csv',['id','stage'])
    assert set(pairs)=={k for k,l in logs.items() if l['status']=='ok'}
    eligible={m for m,r in d.items() if r['status']=='eligible'}
    assert set(logs)=={(m,k) for m in eligible for k in ('qrnas','openmm')}
    assert set(s)==set(pairs)|{(m,'before') for m in eligible}
    assert set(index('results/revision/model_metadata.csv'))==set(cohort)|eligible
    assert len({r['sha256'] for r in d.values() if r.get('sha256')})==sum(bool(r.get('sha256')) for r in d.values())
    maps=defaultdict(list)
    for r in rows(root/'residue_map.csv'):maps[r['id']].append(r)
    conf=defaultdict(list)
    for r in rows(root/'conformers.csv'):conf[r['id'],r['protocol']].append(float(r['delta']))
    for m,r in d.items():
        raw=Path(r['source']);code=r['reference_id']
        assert r['status'] in {'eligible','excluded'},(m,r['status'])
        meta=json.loads(raw.with_suffix('.json').read_text())
        assert digest(raw)==meta['output_sha256']==r['sha256']
        assert meta['reference_id']==code and int(meta['seed'])==int(r['seed'])
        if r['method']=='Boltz-2':
            assert digest('data/replication/inputs/'+code+'.yaml')==meta['input_sha256']
            assert meta['precision']==r['precision'] and not meta['steering'] and not meta['msa_server']
            assert (meta['recycling_steps'],meta['sampling_steps'],meta['diffusion_samples'])==(3,200,1)
            if r['group']=='sampling':
                assert meta['structure_api_sha256']==digest('src/sampling_infer.py')
                assert 'Autocast at sampler [{"entering": true, "during": false}]' in raw.with_suffix('.log').read_text()
            elif r['origin']=='extension':assert meta['structure_api_sha256']==digest('src/replicate_boltz_infer.py')
        else:
            assert digest('data/local_chai/inputs/'+code+'.fasta')==meta['input_sha256']
            assert digest('data/local_chai/provenance/'+code+'.scores.npz')==meta['scores_sha256']
            opt=meta['options']
            assert opt['num_trunk_recycles']==3 and opt['num_diffn_timesteps']==200 and opt['num_diffn_samples']==1
            assert not any(opt[k] for k in ['use_templates_server','use_msa_server','use_esm_embeddings'])
        if m not in eligible:assert r['reason'];continue
        src=root/'data/models'/(m+'.pdb');ref=Path('data/references')/(r['target']+'.pdb')
        assert digest(src)==s[m,'before']['sha256']==r['normalized_sha256']
        assert digest(ref)==r['reference_sha256'] and atoms(src)==atoms(ref)
        assert [int(z['position']) for z in maps[m]]==list(range(1,int(r['length'])+1))
        assert ''.join(z['base'] for z in maps[m])==cohort['M_'+code+'_boltz']['sequence']
        for k in ['qrnas','openmm']:
            key=m,k
            if key not in pairs:continue
            log=logs[key];rr=pairs[key]
            dst=root/'results'/k/(m+'.pdb')
            assert atoms(src)==atoms(dst) and digest(src)==log['input_sha256'] and digest(dst)==s[key]['sha256']==log['output_sha256']
            assert s[m,'before']['n_contacts']==s[key]['n_contacts']
            validate(match[key],rr,s[m,'before'],s[key])
            assert len(conf[key])==int(float(r['conformers'])) and equal(conf[key][0],rr['d_lddt'])
            assert equal(statistics.mean(conf[key]),rr['ens_mean'])
    print(len(d),'attempted local predictions,',len(eligible),'eligible,',len(pairs),'paired results verified')
    print(Counter((r['method'],r['group'],r['status']) for r in d.values()))
def replication():
    x=lookup('results/revision/coordinate_replication.csv',['dataset','id','stage'])
    stages='before qrnas openmm qrnas100 qrnas_default qrnas_elec qrnas_long openmm_seed modern_before qrnas_modern openmm_extension openmm_repeat openmm_retry qrnas_standard_off qrnas_std500 openmm_obc openmm_obc_check fresh'.split()
    count=0
    for ds in stages:
        f='results/fresh/states.csv' if ds=='fresh' else 'results/accuracy/'+ds+'.csv'
        for r in rows(f):
            v=x[ds,r['id'],r['stage']]
            assert r['sha256']==v['input_sha256'] and v['target']==r['target']
            assert digest('data/references/'+r['target']+'.pdb')==v['ref_sha256']
            assert int(v['tests'])==4*int(v['contacts'])==4*int(r['n_contacts'])
            assert abs(int(v['passed'])/int(v['tests'])-float(r['lddt']))<1e-14
            for k in ('lddt','lddt_far','lddt_mid','lddt_adj','lddt_noOP'):
                assert not r[k] and not v[k] or abs(float(r[k])-float(v[k]))<1e-14
            assert abs(float(v['rmsd_horn_A'])-float(r['rmsd']))<1e-9
            count+=1
    assert len(x)==count
    print(count,'independent lDDT and quaternion-fit RMSD records checked')
if __name__=='__main__':
    checks();predictions();replication();print('Revision verified.')

