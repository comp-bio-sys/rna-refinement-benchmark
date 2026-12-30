#!/usr/bin/env python3
"""Check model provenance and original CIF coordinates with the same parser as the archive."""
import argparse, csv, json, math
import numpy as np
from seed2_chai import first, root,data,pilot,digest,read_targets,write,encoded
from modern_select import gemmi,interpret,sequence

def summarize():
    rows=json.loads((data/'inputs.json').read_text())
    masks={x['reference_id']:x for x in json.loads((data/'compact_mask_checks.json').read_text())}
    studies=[]
    n_dense,n_equal,n_module,n_module_equal=0,0,0,0
    for row in rows:
        code=row['reference_id']
        path=data/'predictions'/f'{code}.json'
        if not path.exists():continue
        j=json.loads(path.read_text())
        assert digest(path.with_suffix('.cif'))==j['output_sha256']
        assert j['input_sha256']==row['input_sha256'] and j['seed']==row['seed']
        m=masks[code]
        assert m['retained_atom_neighbour_pairs_identical'] and m['ordered_split_rejoins_exactly']
        assert all(x==y for x,y in m['valid_counts'].values())
        cpu=j['cpu_portability']
        checks=cpu['attention_checks']
        n=row['length']
        expected=4*n*n*64+16*n*24
        assert len(checks)==2 and sum(x['valid_elements'] for x in checks.values())==expected
        n_dense+=expected
        n_equal+=sum(round(x['valid_elements']*x['exact_fraction']) for x in checks.values())
        report=dict(reference_id=code,input_length=n,valid_atoms=m['valid_counts']['atom_single_mask'][0],
                valid_atom_neighbour_pairs=m['valid_counts']['atom_block_pair_mask'][0],
                valid_attention_elements_checked=expected,
                max_attention_abs=max(x['max_absolute'] for x in checks.values()),
                wall_seconds=j['wall_seconds'],cif_sha256=j['output_sha256'])
        if 'blocks' in cpu:
            b=cpu['blocks']
            stats=b['checks']
            for forwards in stats.values():
                for comp in forwards:
                    n_module+=comp['n_elements']
                    n_module_equal+=round(comp['n_elements']*comp['exact_fraction'])
            report['actual_shortened_calls']=b['used_calls']
            report['disabled']=b['disabled']
            report['paired_forwards']=stats
            for role,calls in b['used_calls'].items():
                assert calls>0
                assert all(x['relative_l2']<=b['threshold_relative_l2'] for x in stats[role])
                if role=='trunk':
                    assert [x['n_elements'] for x in stats[role]]==[n*384,n*n*256]
                elif role=='diffusion':
                    assert stats[role][0]['n_elements']==3*report['valid_atoms']
        studies.append(report)
    msg=dict(completed=len(studies),planned=len(rows),full_width_vs_active_query_elements_checked=n_dense,
             matching_attention_elements=n_equal,full_width_vs_shortened_module_elements_checked=n_module,
             matching_module_elements=n_module_equal,
             scope='First live call per attention shape and first module call where tested. No experimental data, CUDA comparison or complete equivalence test.',
             outputs=studies)
    write(data/'live_controls.json',encoded(msg))
    print('Attention elements checked',n_dense,'matched',n_equal)
    print('Trunk and diffusion elements checked',n_module,'matched',n_module_equal)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paired-inputs',action='store_true',help='Also check that the corresponding Boltz-2 YAML inputs contain the same sequences')
    parser.add_argument('--require-all',action='store_true',help='Fail unless every planned inference completed')
    args=parser.parse_args()
    entries=json.loads((data/'inputs.json').read_text())
    assert entries==read_targets()
    expected_file=dict(
        reversed(line.split(maxsplit=1)) for line in (first.parent/'freeze.sha256').read_text().splitlines())
    assert entries[0]['targets_sha256']==expected_file['data/expansion/targets.csv']
    expected_source=json.loads((pilot/'source_integrity.json').read_text())['source_sha256']['chai_lab/chai1.py']
    expected_weights={x['name']:x['sha256'] for x in json.loads((pilot/'assets.json').read_text())}
    out=data
    rows=[]
    masks={m['reference_id']:m for m in json.loads((data/'compact_mask_checks.json').read_text())}
    paired=[]
    for inp in entries:
        code=inp['reference_id']
        n=inp['length']
        count=sum({'A':22,'U':20,'C':20,'G':23}[base] for base in inp['sequence'])
        m=masks[code]
        assert m['valid_counts']['atom_single_mask']==[count,count]
        assert m['valid_counts']['token_pair_mask']==[n*n,n*n]
        assert m['valid_counts']['token_single_mask']==[n,n]
        if args.paired_inputs:
            p=data.parent/'boltz/inputs'/(code+'.yaml')
            seq=p.read_text().split('sequence: ')[-1].splitlines()[0].strip()
            assert seq==inp['sequence']==(root/inp['input_path']).read_text().splitlines()[1]
            paired.append(dict(code=code,nt=n,expected_full_atom_count=count,sequence_concordant=True,
                               boltz_input_sha256=digest(p),chai_input_sha256=inp['input_sha256']))
    if args.paired_inputs:write(data/'paired_inputs.json',encoded(paired))
    for inp in entries:
        code=inp['reference_id']
        c=out/'predictions'/f'{code}.cif'
        j=c.with_suffix('.json')
        if not j.exists():continue
        record=json.loads(j.read_text())
        assert digest(c)==record['cif_sha256']==record['output_sha256']
        assert record['input_sha256']==inp['input_sha256']==digest(root/inp['input_path'])
        assert record['input_sequence']==inp['sequence'] and record['reference_id']==code
        assert expected_source==record['source_sha256'] and expected_weights==record['asset_sha256']
        assert record['chai_lab']=='0.6.1' and record['wall_seconds']>=record['inference_seconds']>0
        log=(out/'provenance'/f'{code}.log').read_text()
        assert '3/3' in log and '199/199' in log and 'Finished '+code in log
        cpu=record.get('cpu_portability')
        assert cpu and 'blocks' in cpu and record['order']==inp['order'] and inp['targets_sha256']==record['targets_sha256']
        assert record['model_id']==inp['model_id']
        initial=json.loads((first/'predictions'/f'{code}.json').read_text())
        assert initial['seed']==1 and record['options']==dict(initial['options'],seed=2)
        for key in ('asset_sha256','source_sha256','input_sha256','targets_sha256','runner_sha256','torch','python','chai_lab','cpu_threads'):
            assert initial[key]==record[key],key
        assert initial['cpu_portability']['code_sha256']==record['cpu_portability']['code_sha256']
        assert record['options']==dict(json.loads((pilot/'predictions/8SCF.json').read_text())['options'],seed=2)
        assert record['log_sha256']==digest(out/'provenance'/f'{code}.log')
        assert record['runner_sha256']==digest(root/'src/chai_compact_infer.py')
        if cpu:
            assert cpu['empty_msa_rows']==1 and cpu['token_crop']==256
            assert sum(cpu['calls'].values())>0
            assert len(cpu['attention_checks'])>=1 and all(x['relative_l2']<1e-4 for x in cpu['attention_checks'].values())
            if 'blocks' in cpu:
                b=cpu['blocks']
                assert b['threshold_relative_l2']==5e-3 and b['tokens']==32*((inp['length']+31)//32)
                assert b['atoms']==23*b['tokens']
                for role in ('trunk','diffusion'):
                    if b['used_calls'].get(role,0):
                        assert all(x['relative_l2']<=b['threshold_relative_l2'] for x in b['checks'][role])
                    else:assert role in b['disabled']
            for file,expected in cpu['code_sha256'].items():assert digest(root/'src'/file)==expected
        assert record['options']['num_diffn_samples']==1 and record['options']['num_trunk_samples']==1
        assert record['options']['num_trunk_recycles']==3 and record['options']['num_diffn_timesteps']==200
        assert record['options']['seed']==2==record['seed']
        assert all(not record['options'][k] for k in ('use_msa_server','use_templates_server','constraint_path','template_hits_path','msa_directory','use_esm_embeddings'))
        assert digest(out/'provenance'/f'{code}.scores.npz')==record['scores_sha256']
        with np.load(out/'provenance'/f'{code}.scores.npz',allow_pickle=False) as scores:
            assert all(np.isfinite(scores[k]).all() for k in scores.files)
            assert scores['aggregate_score'].size==1 and scores['aggregate_score'].item()==record['aggregate_score']
            assert scores['iptm'].item()==0
        block=gemmi.cif.read_file(str(c)).sole_block()
        st=gemmi.make_structure_from_block(block)
        if len(st)!=1:raise ValueError('Expected single Chai model')
        atoms=interpret(st[0])
        if sequence(atoms)!=inp['sequence']:raise ValueError('Sequence mismatch')
        assert len(st[0])==1 and len(st[0][0])==len(inp['sequence'])
        assert all(math.isfinite(a.b_iso) and 0<=a.b_iso<=100 for res in st[0][0] for a in res)
        if cpu:
            assert sum(len(res) for res in st[0][0])==masks[code]['valid_counts']['atom_single_mask'][0]
            if masks[code]['diffusion_guard_requires_full_width']:assert 'diffusion' in cpu['blocks']['disabled']
        rows.append(dict(model_id=record['model_id'],group='Chai-1',reference_id=code,target=code,rank=1,
            length=len(atoms),n_heavy=sum(len(x[-1]) for x in atoms),model_path=str(c.relative_to(root)),
            reference_path=f'data/expansion/ref/{code}.pdb',cif_sha256=digest(c),
            execution=('CPU with checked blocks' if cpu and 'blocks' in cpu and cpu['blocks']['used_calls']
                       else 'CPU with checked attention' if cpu else 'stock'),
            source='local RNA-only Chai-1',seed=2,trunk_recycles=3,diffusion_steps=200,samples=1,
            wall_seconds=record['wall_seconds'],aggregate_score=record['aggregate_score'],mean_predicted_lddt=record['mean_predicted_lddt']))
        print(code,len(atoms),digest(c))
    if not rows:raise SystemExit('No validated fresh predictions')
    if args.require_all and len(rows)!=len(entries):raise SystemExit('Incomplete fresh series')
    with (out/'verified_manifest.csv.tmp').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    (out/'verified_manifest.csv.tmp').replace(out/'verified_manifest.csv')
    summarize()
if __name__=='__main__':main()
