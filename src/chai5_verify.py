#!/usr/bin/env python3
"""Read-only by default. Check all Chai5 inputs, outputs, CPU controls and both seed settings offline."""
import argparse
import csv
import hashlib
import io
import json
import math
import statistics
import re
import gemmi
import numpy as np
from chai5 import root,pilot,audit,targets,data,seeds,read_targets,digest,encoded,write

BACKBONE=set("P OP1 OP2 O5' C5' C4' O4' C3' O3' C2' O2' C1'".split())
BASES={k:set(v.split()) for k,v in {
   'A':'N9 C8 N7 C5 C6 N6 N1 C2 N3 C4','G':'N9 C8 N7 C5 C6 O6 N1 C2 N2 N3 C4',
   'C':'N1 C2 O2 N3 C4 N4 C5 C6','U':'N1 C2 O2 N3 C4 O4 C5 C6'}.items()}


def load(p):
    def invalid(s):
        raise ValueError(f'Invalid number {s} in {p}')
    return json.loads(p.read_bytes(),parse_constant=invalid)


def csv_text(rows):
    s=io.StringIO(newline='')
    wr=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
    wr.writeheader()
    wr.writerows(rows)
    return s.getvalue()


def write_or_check(path,text,save):
    if save:
        write(path,text,True)
    else:
        assert path.read_text()==text,path


def expected_atoms(seq):
    return sum(len(BACKBONE|BASES[base]) for base in seq)


def parse_cif(path,seq):
    structure=gemmi.make_structure_from_block(gemmi.cif.read_file(str(path)).sole_block())
    assert len(structure)==len(structure[0])==1
    chain=structure[0][0]
    assert chain.name=='A' and len(chain)==len(seq)
    sites=[]
    for i,(base,residue) in enumerate(zip(seq,chain,strict=True),1):
        assert residue.name==base and residue.seqid.num==i
        required=BACKBONE|BASES[base]
        assert len(residue)==len(required) and {a.name for a in residue}==required
        for atom in sorted(residue,key=lambda a:a.name):
            xyz=tuple(atom.pos)
            assert all(math.isfinite(z) for z in xyz)
            assert atom.occ==1 and 0<=atom.b_iso<=100 and atom.element.name==atom.name[0]
            sites.append((i,base,atom.name,*xyz))
    assert len(sites)==expected_atoms(seq)
    return hashlib.sha256(json.dumps(sites,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def check_mask(m,row):
    n=row['length']
    size=32*((n+31)//32)
    count=expected_atoms(row['sequence'])
    expected={'token_single_mask':n,'token_pair_mask':n*n,'msa_mask':0,
              'template_input_masks':0,'atom_single_mask':count}
    for key,v in expected.items():
        assert m['valid_counts'][key]==[v,v],key
    x,y=m['valid_counts']['atom_block_pair_mask']
    assert x==y and 0<x<=count*128
    assert m['retained_atom_neighbour_pairs_identical'] and m['ordered_split_rejoins_exactly']
    assert m['padded_tokens_before_after']==[256,size]
    assert m['padded_atoms_before_after']==[5888,5888 if m['diffusion_guard_requires_full_width'] else size*23]
    assert m['diffusion_guard_requires_full_width']==(count>size*23-64)


def check_controls(row,j,m):
    cpu=j['cpu_portability']
    n=row['length']
    count=expected_atoms(row['sequence'])
    assert cpu['empty_msa_rows']==1 and cpu['token_crop']==256
    assert [cpu[k] for k in ('gemm_input','gemm_compute','gemm_return')]==['bfloat16','float32','bfloat16']
    assert cpu['calls']['valid_token_attention']>0
    checks=list(cpu['attention_checks'].values())
    assert sorted(x['valid_elements'] for x in checks)==sorted([4*n*n*64,16*n*24])
    assert all(0<=x['relative_l2']<1e-4 and 0<=x['exact_fraction']<=1 and x['max_absolute']>=0 for x in checks)
    b=cpu['blocks']
    assert b['threshold_relative_l2']==5e-3 and b['tokens']==32*((n+31)//32) and b['atoms']==23*b['tokens']
    assert set(b['disabled'])==set(b['reasons'])
    assert not m['diffusion_guard_requires_full_width'] or 'diffusion' in b['disabled']
    for role,expected in [('trunk',[384*n,256*n*n]),('diffusion',[3*count])]:
        if role in b['disabled']:
            continue
        assert b['used_calls'][role]=={'trunk':2,'diffusion':397}[role]
        assert [x['n_elements'] for x in b['checks'][role]]==expected
        assert all(0<=x['relative_l2']<=b['threshold_relative_l2'] for x in b['checks'][role])
    modules=[x for tests in b['checks'].values() for x in tests]
    for x in modules:
        assert 0<=x['exact_fraction']<=1 and x['relative_l2']>=0 and x['max_abs']>=0
    return dict(reference_id=row['reference_id'],input_length=n,valid_atoms=count,
         valid_atom_neighbour_pairs=m['valid_counts']['atom_block_pair_mask'][0],
         valid_attention_elements_checked=sum(x['valid_elements'] for x in checks),
         matching_attention_elements=sum(round(x['valid_elements']*x['exact_fraction']) for x in checks),
         max_attention_abs=max(x['max_absolute'] for x in checks),
         checked_module_elements=sum(x['n_elements'] for x in modules),
         matching_module_elements=sum(round(x['n_elements']*x['exact_fraction']) for x in modules),
         wall_seconds=j['wall_seconds'],cif_sha256=j['output_sha256'],
         actual_shortened_calls=b['used_calls'],disabled=b['disabled'],paired_forwards=b['checks'])


def inspect(row,m,plan,baseline):
    code,seed,seq=row['reference_id'],row['seed'],row['sequence']
    folder=data(seed)
    pred,logs=folder/'predictions',folder/'provenance'
    cif=pred/(code+'.cif')
    j=load(cif.with_suffix('.json'))
    assert j['output_sha256']==j['cif_sha256']==digest(cif)
    assert all(j[k]==row[k] for k in ('seed','model_id','reference_id','order','input_sha256','targets_sha256'))
    assert j['input_sequence']==seq and j['input_length']==len(seq)
    assert j['asset_sha256']==plan['asset_sha256'] and j['source_sha256']==baseline['source_sha256']
    assert j['chai_lab']=='0.6.1' and j['torch']==baseline['torch'] and j['cpu_threads']==4
    assert j['wall_seconds']>=j['inference_seconds']>0
    assert 0<=j['mean_predicted_lddt']<=1 and math.isfinite(j['aggregate_score'])
    assert j['options']==dict(baseline['options'],seed=seed)
    assert j['cpu_portability']['code_sha256']==baseline['cpu_portability']['code_sha256']
    assert j['runner_sha256']==digest(root/'src/chai_compact_infer.py')
    args=j['command']
    assert args[:5]==['PROJECT/tools/chai/venv/bin/python','-B','-u','PROJECT/src/chai_compact_infer.py','PROJECT/'+row['input_path']]
    assert re.fullmatch('PROJECT/work/chai5/'+row['model_id']+r'_[0-9]+',args[5]) and args[6:]==['cpu',str(seed)]
    log=logs/(code+'.log')
    scores=logs/(code+'.scores.npz')
    assert digest(log)==j['log_sha256'] and digest(scores)==j['scores_sha256']
    text=log.read_text()
    assert '3/3' in text and '199/199' in text and 'Finished '+code in text
    assert not (logs/(code+'.failure.log')).exists()
    info,=[json.loads(line) for line in text.splitlines() if line.startswith('{"platform"')]
    assert all(j[k]==v for k,v in info.items())
    with np.load(scores,allow_pickle=False) as ds:
        assert all(np.isfinite(ds[k]).all() for k in ds.files)
        assert ds['aggregate_score'].size==1 and ds['aggregate_score'].item()==j['aggregate_score']
        assert ds['iptm'].item()==0 and not ds['has_inter_chain_clashes'].item()
    xyz=parse_cif(cif,seq)
    controls=check_controls(row,j,m)
    record=dict(model_id=row['model_id'],group='Chai-1',reference_id=code,target=code,rank=1,
         length=len(seq),n_heavy=expected_atoms(seq),model_path=cif.relative_to(root).as_posix(),
         reference_path=f'data/extension5/ref/{code}.pdb',cif_sha256=digest(cif),
         execution='CPU with checked blocks' if controls['actual_shortened_calls'] else 'CPU with checked attention',
         source='local RNA-only Chai-1',seed=seed,trunk_recycles=3,diffusion_steps=200,samples=1,
         wall_seconds=j['wall_seconds'],aggregate_score=j['aggregate_score'],mean_predicted_lddt=j['mean_predicted_lddt'])
    return j,xyz,controls,record


def verify(save=False,partial=False):
    plan=load(audit/'plan.json')
    protocol={line.split(maxsplit=1)[1]:line.split(maxsplit=1)[0] for line in (data(1).parent/'locked.sha256').read_text().splitlines()}
    for key in ('data/extension5/targets.csv','data/extension5/reference_lock.sha256','data/run5s1/selection.json','src/chai5.py','src/chai_compact_infer.py'):
        assert digest(root/key)==protocol[key],key
    selection=load(data(1).parent/'selection.json')
    assert selection['target_digest']==plan['targets_sha256']
    locked={line.split(maxsplit=1)[1]:line.split(maxsplit=1)[0] for line in (targets.parent/'reference_lock.sha256').read_text().splitlines()}
    assert locked['data/extension5/targets.csv']==plan['targets_sha256']=='34f97c96c743deca539d5a32df724fcc5995edf72b6451b230f776221929ca82'
    assert digest(targets)==plan['targets_sha256'] and digest(pilot/'source_integrity.json')==plan['pilot_source_integrity_sha256']
    assert plan['workers']==1 and plan['threads']==4 and plan['seeds']==list(seeds)
    assert {q['name']:q['sha256'] for q in load(pilot/'assets.json')}==plan['asset_sha256']
    baseline=load(pilot/'predictions/8SCF.json')
    assert baseline['source_sha256']==load(pilot/'source_integrity.json')['source_sha256']['chai_lab/chai1.py']
    assert baseline['asset_sha256']==plan['asset_sha256']
    assert baseline['options']==dict(use_esm_embeddings=False,use_msa_server=False,msa_directory=None,constraint_path=None,
        use_templates_server=False,template_hits_path=None,recycle_msa_subsample=0,num_trunk_recycles=3,
        num_diffn_timesteps=200,num_diffn_samples=1,num_trunk_samples=1,seed=1,device='cpu',low_memory=True)
    for name,value in {**plan['code_sha256'],**baseline['cpu_portability']['code_sha256']}.items():
        assert digest(root/'src'/name)==value,name
    assert digest(data(1)/'compact_mask_checks.json')==digest(data(2)/'compact_mask_checks.json')
    scheduled,pairs,summary,records=[],{},[],[]
    for seed in seeds:
        folder=data(seed)
        assert digest(folder/'environment.txt')==plan['environment_sha256']
        inputs=read_targets(seed,plan['targets_sha256'])
        assert inputs==load(folder/'inputs.json') and len(inputs)==plan['n_targets']
        assert [x['reference_id'] for x in inputs]==selection['cohort']
        masks=load(folder/'compact_mask_checks.json')
        assert [m['reference_id'] for m in masks]==[r['reference_id'] for r in inputs]
        paired,manifest,checks=[],[],[]
        for row,m in zip(inputs,masks,strict=True):
            code,seq=row['reference_id'],row['sequence']
            scheduled.append(row['model_id'])
            fasta=root/row['input_path']
            assert fasta.read_bytes()==f'>rna|name=A\n{seq}\n'.encode() and digest(fasta)==row['input_sha256']
            check_mask(m,row)
            if partial and not (folder/'predictions'/(code+'.json')).exists():
                continue
            j,xyz,report,record=inspect(row,m,plan,baseline)
            manifest.append(record)
            checks.append(report)
            if not partial:
                y=folder.parent/'boltz/inputs'/(code+'.yaml')
                assert y.read_text()==f'version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {seq}\n'
                assert locked[f'data/extension5/boltz/inputs/{code}.yaml']==digest(y)
                assert locked[record['reference_path']]==digest(root/record['reference_path'])
                paired.append(dict(code=code,nt=len(seq),expected_full_atom_count=expected_atoms(seq),
                    sequence_concordant=True,boltz_input_sha256=digest(y),chai_input_sha256=digest(fasta)))
            if seed==1:
                pairs[code]=(j,xyz)
            else:
                x,xsha=pairs[code]
                for k in ('cpu_threads','source_sha256','asset_sha256','input_sha256','targets_sha256','runner_sha256','chai_lab','torch','python'):
                    assert x[k]==j[k],k
                assert dict(x['options'],seed=2)==j['options']
                records.append(dict(code=code,length=len(seq),canonical_heavy_atoms=expected_atoms(seq),
                    same_inputs_and_settings_except_seed=True,raw_coordinate_arrays_differ=xsha!=xyz,
                    seed1_wall_seconds=x['wall_seconds'],seed2_wall_seconds=j['wall_seconds'],
                    seed1_sha256=x['output_sha256'],seed2_sha256=j['output_sha256']))
        print('Seed',seed,'verified',len(checks),'of',len(inputs),flush=True)
        if partial:
            continue
        assert len(manifest)==len(inputs)
        raw_expected={r['reference_id']+ext for r in inputs for ext in ('.json','.cif')}
        assert {p.name for p in (folder/'predictions').glob('*') if not p.name.startswith('.')}==raw_expected
        assert not list((folder/'provenance').glob('*.failure.log'))
        total=lambda k:sum(r[k] for r in checks)
        res=dict(completed=len(checks),planned=len(inputs),
            full_width_vs_active_query_elements_checked=total('valid_attention_elements_checked'),
            matching_attention_elements=total('matching_attention_elements'),
            full_width_vs_shortened_module_elements_checked=total('checked_module_elements'),
            matching_module_elements=total('matching_module_elements'),
            scope='First live call per attention shape and first module call where tested. No complete equivalence test or CUDA comparison.',
            outputs=checks)
        times=[r['wall_seconds'] for r in checks]
        summary.append(dict(seed=seed,n=len(checks),wall_seconds_sum=sum(times),wall_seconds_median=statistics.median(times),
              wall_seconds_min=min(times),wall_seconds_max=max(times),attention_checked=res['full_width_vs_active_query_elements_checked'],
              attention_matching=res['matching_attention_elements'],paired_modules_checked=res['full_width_vs_shortened_module_elements_checked'],
              paired_modules_matching=res['matching_module_elements'],any_fallback=any(r['disabled'] for r in checks)))
        write_or_check(folder/'verified_manifest.csv',csv_text(manifest),save)
        write_or_check(folder/'paired_inputs.json',encoded(paired),save)
        write_or_check(folder/'live_controls.json',encoded(res),save)
    assert scheduled==plan['planned']
    if partial:
        return
    series=dict(targets=len(records),model_count=len(scheduled),settings_match_except_seed=True,
          note='Within-target repeats. Coordinate comparison is a file-integrity check. Wall time includes startup and numerical controls.',
          summary=summary,per_target=records)
    write_or_check(data(2)/'series_audit.json',encoded(series),save)
    write_or_check(audit/'series.csv',csv_text(records),save)
    integrity={p.relative_to(root).as_posix():digest(p) for seed in seeds for p in sorted(data(seed).rglob('*')) if p.is_file() and not p.name.startswith('.')}
    write_or_check(audit/'output_sha256.json',encoded(integrity),save)
    print(encoded(summary))
    print('Compared',len(records),'seed pairs, distinct coordinate arrays',sum(r['raw_coordinate_arrays_differ'] for r in records))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O')
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group()
    group.add_argument('--write',action='store_true',help='Generate immutable audit manifests after both series finish')
    group.add_argument('--partial',action='store_true',help='Check available predictions without requiring complete series')
    args=ap.parse_args()
    verify(args.write,args.partial)
