#!/usr/bin/env python3
"""Aggregate actual CPU numerical checks without loading any experimental coordinates."""
import json
from pathlib import Path
from chai_fetch import data,digest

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
    print(json.dumps(msg,indent=2))
    if len(studies)==len(rows):
        (data/'live_controls.json').write_text(json.dumps(msg,indent=2)+'\n')
if __name__=='__main__':summarize()
