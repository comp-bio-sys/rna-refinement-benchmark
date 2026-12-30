#!/usr/bin/env python3
"""Verify the independently generated models and export a small replication appendix."""
from pathlib import Path
import csv, hashlib, json, shutil
import numpy as np
import pandas as pd
from local_boltz_run import candidates,data,work,root,validated_sequence,digest,files,check_output

def main():
    processed=data/'processed'
    screening=pd.read_csv(processed/'screening.csv',keep_default_na=False).set_index('reference_id')
    runs=pd.read_csv(processed/'qrnas_runs.csv').set_index('model_id')
    paired=pd.read_csv(processed/'paired.csv').set_index('reference_id')
    states=pd.read_csv(processed/'states.csv').set_index(['id','stage'])
    matches=pd.read_csv(processed/'matched.csv').set_index('id')
    extras=data/'provenance';extras.mkdir(exist_ok=True)
    rep=[]
    for code in candidates:
        y,seq=validated_sequence(code)
        if code not in screening.index:continue
        p=data/'predictions'/f'{code}.pdb'
        rec=json.loads(p.with_suffix('.json').read_text())
        assert rec['sequence']==seq and rec['input_sha256']==digest(y)
        assert rec['output_sha256']==digest(p)==screening.at[code,'input_sha256']
        assert rec['atoms']==check_output(p,seq)
        assert rec['structure_api_sha256']==digest(root/'src/local_boltz_infer.py')
        assert rec['asset_sha256']=={k:v[1] for k,v in files.items() if k!='boltz2_aff.ckpt'}
        assert rec['device']=='cpu' and not rec['msa_server'] and not rec['steering']
        assert (rec['seed'],rec['recycling_steps'],rec['sampling_steps'],rec['diffusion_samples'])==(1,3,200,1)
        if (work/'predictions'/f'boltz_results_{code}').is_dir():
            d=work/'predictions'/f'boltz_results_{code}'
            assert digest(d/'predictions'/code/f'{code}_model_0.pdb')==digest(p)
            shutil.copyfile(d/'processed'/'records'/(code+'.json'),extras/f'{code}_input.json')
            shutil.copyfile(d/'predictions'/code/f'confidence_{code}_model_0.json',extras/f'{code}_confidence.json')
            log=(work/(code+'.log')).read_text().replace(str(root),'PROJECT')
            (extras/f'{code}.log').write_text(log)
        inp=json.loads((extras/f'{code}_input.json').read_text())
        assert not inp['templates'] and not inp['affinity'] and len(inp['chains'])==1
        assert inp['chains'][0]['msa_id']==-1 and inp['chains'][0]['num_residues']==len(seq)
        assert all(not x for x in inp['inference_options'].values())
        conf=json.loads((extras/f'{code}_confidence.json').read_text())
        log=(extras/f'{code}.log').read_text()
        assert 'Prediction finished' in log and 'GPU available: False, used: False' in log
        mid=screening.at[code,'id']
        r=dict(id=mid,reference_id=code,length=len(seq),prediction_seconds=rec['wall_seconds'],confidence=conf['confidence_score'],
               ptm=conf['ptm'],plddt=conf['complex_plddt'],exclusion=screening.at[code,'exclusion'])
        rep.append(r)
        if r['exclusion']:continue
        run=runs.loc[mid]
        assert run.status=='ok' and run.steps==50 and run.n_rebuilt_heavy==0
        assert run.n_model_warnings==0 and run.n_heavy==rec['atoms']-3
        a,b=[states.loc[(mid,s)] for s in ['before','qrnas']]
        assert a.sha256==run.input_sha256==digest(processed/'before'/(mid+'.pdb'))
        assert b.sha256==run.output_sha256==digest(processed/'qrnas'/(mid+'.pdb'))
        assert a.n_heavy==b.n_heavy==run.n_heavy and a.n_residues==b.n_residues==len(seq)
        for k in ('clashscore','bond_pct','angle_pct','suite_pct','pucker_pct','lddt','lddt_far','rmsd','inf'):
            delta=matches.at[mid,k[:-4]+'_delta_pp'] if k.endswith('_pct') else b[k]-a[k]
            assert np.isclose(delta,paired.at[code,'delta_'+k],atol=1e-10,equal_nan=True)
        r.update(qrnas_seconds=run.seconds,n_heavy=run.n_heavy,av_rmsd=paired.at[code,'rmsd_to_archived_boltz'])
    df=pd.DataFrame(rep)
    assert len(df)==len(screening)
    df.rename(columns={'av_rmsd':'rmsd_to_archived_boltz'}).to_csv(processed/'inference.csv',index=False)
    cols=['before_clashscore','after_clashscore','delta_lddt','delta_rmsd','delta_inf','rmsd_to_archived_boltz']
    print(paired[cols].round(5).to_string())
    print('Median paired changes',paired.filter(like='delta_').median().round(6).to_dict())
    # Target-level summaries preserve pairing and avoid inferential claims about this small rerun.
    lines=['# Sequence-only Boltz-2 pilot','',
        f'The local CPU run produced {len(screening)} models. Of these, {len(paired)} passed the frozen eligibility screen and received 50 QRNAS steps. The targets overlap the archive analysis and do not increase its independent sample size.','',
        '| PDB | nt | CPU run (s) | Clashscore before → after | ΔlDDT | ΔRMSD (Å) | ΔINF | Local vs archived RMSD (Å) |',
        '|---|---:|---:|---:|---:|---:|---:|---:|']
    times=df.set_index('reference_id').prediction_seconds
    for code,r in paired.iterrows():
        lines.append(f'| {code} | {int(r.length)} | {times[code]:.1f} | {r.before_clashscore:.2f} → {r.after_clashscore:.2f} | {r.delta_lddt:+.5f} | {r.delta_rmsd:+.4f} | {r.delta_inf:+.5f} | {r.rmsd_to_archived_boltz:.3f} |')
    lines+=['','Changes are after minus before. Higher lDDT and interaction network fidelity (INF) and lower RMSD and clashscore indicate better agreement or geometry. All reference RMSDs use matched heavy atoms and optimal rigid superposition. The final column compares the two starting models for each target, independent of the experimental structure.','',
        'The pilot uses one stochastic draw per input. Matching the published seed and sampling schedule does not ensure the same starting coordinates. Hardware, numerical precision and version differences cannot be separated here. These observations are descriptive.','',
        '## Local stereochemical outliers','',
        '| PDB | Bond % | Angle % | Suite % | Pucker % |',
        '|---|---:|---:|---:|---:|']
    for code,r in paired.iterrows():
        lines.append('| '+code+' | '+' | '.join(f'{r["before_"+k]:.2f} → {r["after_"+k]:.2f}' for k in ['bond_pct','angle_pct','suite_pct','pucker_pct'])+' |')
    lines+=['','The raw predictor files, normalized pairs, reference mappings, per-state counts and per-run provenance are included alongside this summary.']
    metrics=['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct','lddt','lddt_far','rmsd','inf']
    comparison=[]
    for phase in ('before','qrnas'):
        accuracy='modern_before' if phase=='before' else 'qrnas_modern'
        acc=pd.read_csv(root/'results/accuracy'/f'{accuracy}.csv').set_index('id')
        val=pd.read_csv(root/'results/validation'/f'modern_{phase}.csv').set_index('id')
        for code,r in paired.iterrows():
            aid='M_'+code+'_boltz'
            if aid not in acc.index:continue
            local=states.loc[(r.id,phase)]
            assert acc.at[aid,'sha256']==val.at[aid,'sha256']
            assert acc.at[aid,'n_heavy']==local.n_heavy
            item=dict(reference_id=code,stage=phase,local_id=r.id,archive_id=aid,local_sha256=local.sha256,archive_sha256=acc.at[aid,'sha256'])
            for k in metrics:
                item['local_'+k]=local[k]
                item['archive_'+k]=val.at[aid,k] if k in val else acc.at[aid,k]
            comparison.append(item)
    comp=pd.DataFrame(comparison)
    comp.to_csv(processed/'archive_comparison.csv',index=False)
    lines+=['','## Starting models compared with the archive','',
        'Each cell shows the local result first and the archived Boltz-2 result second, both evaluated on normalized inputs with the same code. The archive could differ in inference settings, numerical precision or postprocessing. Its preprocessing history is insufficient to identify a cause.','',
        '| PDB | Clashscore | Bond outliers (%) | Angle outliers (%) | lDDT | RMSD (Å) |',
        '|---|---:|---:|---:|---:|---:|']
    for _,r in comp[comp.stage=='before'].iterrows():
        lines.append('| '+r.reference_id+' | '+' | '.join(f'{r["local_"+k]:.4f} / {r["archive_"+k]:.4f}' for k in ('clashscore','bond_pct','angle_pct','lddt','rmsd'))+' |')
    (data/'SUMMARY.md').write_text('\n'.join(lines)+'\n')
    print('Run times',df.prediction_seconds.round(2).tolist())
    print('Audited',len(screening),'predictions and',len(paired),'paired comparisons')
if __name__=='__main__':main()
