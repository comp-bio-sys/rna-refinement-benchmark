#!/usr/bin/env python3
"""Read-only comparison of both Chai runs. Save the audit only alongside seed 2."""
import json, statistics
from seed2_chai import first,data,digest,write,encoded,read_targets
from modern_select import gemmi,interpret

def summarize():
    rows=read_targets()
    records=[]
    for r in rows:
        code=r['reference_id']
        pair=[]
        layouts=[]
        for seed,where in enumerate([first,data],1):
            p=where/'predictions'/f'{code}.cif'
            j=json.loads(p.with_suffix('.json').read_text())
            assert digest(p)==j['output_sha256']==j['cif_sha256']
            assert j['seed']==j['options']['seed']==seed
            assert j['input_sha256']==r['input_sha256']
            assert j['input_sha256']==digest(where/'inputs'/f'{code}.fasta')
            assert j['scores_sha256']==digest(where/'provenance'/f'{code}.scores.npz')
            assert j['log_sha256']==digest(where/'provenance'/f'{code}.log')
            m=gemmi.read_structure(str(p))
            assert len(m)==1
            layouts.append([(b,n,xyz) for b,chain,i,atoms in interpret(m[0]) for n,xyz in atoms])
            pair.append(j)
        x,y=pair
        assert [(a,b) for a,b,_ in layouts[0]]==[(a,b) for a,b,_ in layouts[1]]
        different=any(a[-1]!=b[-1] for a,b in zip(*layouts,strict=True))
        assert dict(x['options'],seed=2)==y['options']
        for k in ('cpu_threads','source_sha256','asset_sha256','input_sha256','targets_sha256','runner_sha256','chai_lab','torch','python'):
            assert x[k]==y[k]
        assert x['cpu_portability']['code_sha256']==y['cpu_portability']['code_sha256']
        records.append(dict(code=code,length=r['length'],canonical_heavy_atoms=len(layouts[0]),
                     same_inputs_and_settings_except_seed=True,raw_coordinate_arrays_differ=different,
                     seed1_wall_seconds=x['wall_seconds'],seed2_wall_seconds=y['wall_seconds'],
                     seed1_sha256=x['output_sha256'],seed2_sha256=y['output_sha256']))
    summary=[]
    for seed,where in enumerate([first,data],1):
        times=[r[f'seed{seed}_wall_seconds'] for r in records]
        z=json.loads((where/'live_controls.json').read_text())
        assert len(rows)==z['completed']==z['planned']
        summary.append(dict(seed=seed,n=len(times),wall_seconds_sum=sum(times),wall_seconds_median=statistics.median(times),
              wall_seconds_min=min(times),wall_seconds_max=max(times),attention_checked=z['full_width_vs_active_query_elements_checked'],
              attention_matching=z['matching_attention_elements'],paired_modules_checked=z['full_width_vs_shortened_module_elements_checked'],
              paired_modules_matching=z['matching_module_elements'],any_fallback=any(r['disabled'] for r in z['outputs'])))
    msg=dict(targets=len(rows),model_count=2*len(rows),settings_match_except_seed=True,
             note='Within-target repeats. Coordinate comparison is a file-integrity check only. Wall time includes startup and numerical controls.',
             summary=summary,per_target=records)
    write(data/'series_audit.json',encoded(msg))
    print(encoded(summary))
    print('Coordinate arrays differ for',sum(r['raw_coordinate_arrays_differ'] for r in records),'pairs.')
if __name__=='__main__':summarize()
