#!/usr/bin/env python3
"""Check model provenance and original CIF coordinates with the same parser as the archive."""
import argparse, csv, json, math
import numpy as np
from chai_fetch import root, data, digest
from modern_select import gemmi,interpret,sequence,pdb as as_pdb,cif as archived_cif

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-archive',action='store_true',help='Read-only check against already archived controls')
    parser.add_argument('--portable-cpu',action='store_true')
    parser.add_argument('--require-all',action='store_true',help='Fail unless every planned inference completed')
    parser.add_argument('--seed',type=int,choices=[1,2],default=1)
    args=parser.parse_args()
    entries=json.loads((data/'inputs.json').read_text())
    expected_source=json.loads((data/'source_integrity.json').read_text())['source_sha256']['chai_lab/chai1.py']
    expected_weights={x['name']:x['sha256'] for x in json.loads((data/'assets.json').read_text())}
    out=data if args.seed==1 else data/'seed2'
    if not args.portable_cpu:out=out/'stock'
    rows=[]
    for inp in entries:
        code=inp['reference_id']
        if args.check_archive:
            block=archived_cif(code,'chai')
        else:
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
            assert bool(cpu)==args.portable_cpu
            assert record['runner_sha256']==digest(root/'src'/('chai_compact_infer.py' if cpu and 'blocks' in cpu else 'chai_native_infer.py' if cpu else 'chai_infer.py'))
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
            assert record['options']['seed']==args.seed==record['seed']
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
        if args.check_archive:
            assert as_pdb(atoms)+'END\n'==(root/'data/modern/pred'/f'M_{code}_chai.pdb').read_text()
            print(code,'archived control matches byte for byte')
            continue
        assert len(st[0])==1 and len(st[0][0])==len(inp['sequence'])
        assert all(math.isfinite(a.b_iso) and 0<=a.b_iso<=100 for res in st[0][0] for a in res)
        if cpu:
            masks={m['reference_id']:m for m in json.loads((data/'compact_mask_checks.json').read_text())}
            assert sum(len(res) for res in st[0][0])==masks[code]['valid_counts']['atom_single_mask'][0]
        rows.append(dict(model_id=record['model_id'],group='Chai-1',reference_id=code,target='M_'+code,rank=1,
            length=len(atoms),n_heavy=sum(len(x[-1]) for x in atoms),model_path=str(c.relative_to(root)),
            reference_path=f'data/modern/ref/{code}.pdb',cif_sha256=digest(c),
            execution=('CPU with checked blocks' if cpu and 'blocks' in cpu and cpu['blocks']['used_calls']
                       else 'CPU with checked attention' if cpu else 'stock'),
            source='local RNA-only Chai-1',seed=args.seed,trunk_recycles=3,diffusion_steps=200,samples=1,
            wall_seconds=record['wall_seconds'],aggregate_score=record['aggregate_score'],mean_predicted_lddt=record['mean_predicted_lddt']))
        print(code,len(atoms),digest(c))
    if not args.check_archive:
        if not rows:raise SystemExit('No validated fresh predictions')
        if args.require_all and len(rows)!=len(entries):raise SystemExit('Incomplete fresh series')
        with (out/'verified_manifest.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
if __name__=='__main__':main()
