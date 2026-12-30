"""Retain both outputs for each CPU replay. Compare distinct outputs on fixed mappings."""
from pathlib import Path
import pandas as pd,numpy as np
from expansion_hydrogens import inputs
from expansion_prep_score import read,score,sha
from coords import coords
root=Path('results')
out=root/'rescue/replay'
def old_path(mid,pool,panel):
    pre={'challenge':root/('openmm' if panel else 'openmm_extension'),'archive':root/'archivevac/openmm',
         'discovery':root/'fresh/results/openmm','expanded':root/'expanded/results/openmm','seed2':root/'seed2/results/openmm'}
    return pre[pool]/(mid+'.pdb')
def classify(r):
    if r['status']=='failed':return 'failed'
    return 'stationary' if float(r['rms_shift_A'])<.001 else 'moved'
def main():
    meta=pd.read_csv(root/'seed2/model_metadata.csv',keep_default_na=False).set_index('id')
    audit=pd.read_csv(root/'rescue/hydrogen_audit.csv').query('seed==120126').set_index('id')
    logs={r['id']:(r,f,k) for r,f,k in inputs()}
    assert set(meta.index)==set(audit.index)==set(logs)=={p.stem for p in (out/'records').glob('*.json')}
    rows=[]
    for mid in sorted(logs):
        first,f,k=logs[mid]
        row=read(out/'records'/(mid+'.json'));a=audit.loc[mid];m=meta.loc[mid]
        assert row['id']==mid and row['input_sha256']==first['input_sha256']==sha(f)==a.input_sha256
        assert row['script_sha256']==first['script_sha256']==sha(Path('src/amber_minimize.py'))
        assert row['monitor_sha256']==sha(Path('src/expansion_replay.py'))
        assert row['seed']==120126 and row['max_heavy_change_A']<1e-10
        assert row['pool']==k and row['openmm']==first['openmm']
        panel=str(m.panel)=='True'
        b=old_path(mid,k,panel);c=out/'models'/(mid+'.pdb')
        if first['status']=='ok':assert first['output_sha256']==sha(b)
        if row['status']=='ok':assert row['output_sha256']==sha(c)
        both=first['status']==row['status']=='ok'
        z=dict(id=mid,pool=k,panel=panel,original=classify(first),replay=classify(row),
            original_sha256=first.get('output_sha256',''),replay_sha256=row.get('output_sha256',''),
            distance_audit=a.distance_A,distance_replay=row['distance_A'],flag_changed=(a.distance_A<.1)!=(row['distance_A']<.1),
            movement_class_changed=classify(row)!=classify(first),paired=both,identical=both and first['output_sha256']==row['output_sha256'])
        if both:
            z.update(start_energy_change=row['energy_start_kJmol']-float(first['energy_start_kJmol']),max_A=0.,rms_A=0.,changed_atoms=0,lddt_diff=0.,rmsd_diff=0.,inf_diff=0.,lddt_sign_changed=False)
            if not z['identical']:
                s,p,x=coords(b);t,q,y=coords(c)
                assert p==q and s==t
                delta=np.linalg.norm(x-y,axis=1)
                before=score(f,Path(m.reference_file))
                v=score(b,Path(m.reference_file));w=score(c,Path(m.reference_file))
                z.update(max_A=delta.max(),rms_A=np.sqrt(np.mean(delta**2)),changed_atoms=(delta>0).sum(),
                    lddt_diff=w['lddt']-v['lddt'],rmsd_diff=w['rmsd']-v['rmsd'],inf_diff=w['inf']-v['inf'],
                    original_d_lddt=v['lddt']-before['lddt'],replay_d_lddt=w['lddt']-before['lddt'],
                    lddt_sign_changed=np.sign(v['lddt']-before['lddt'])!=np.sign(w['lddt']-before['lddt']))
        rows.append(z)
    tab=pd.DataFrame(rows)
    tab.to_csv(out/'comparison.csv',index=False)
    summary=[]
    for group,d in [('all',tab),('primary150',tab[tab.panel]),*tab.groupby('pool')]:
        v=d[d.paired]
        summary.append(dict(population=group,n=len(d),paired=len(v),identical=v.identical.sum(),both_failed=((d.original=='failed')&(d.replay=='failed')).sum(),
            shift_category_changed=d.movement_class_changed.sum(),overlap_flag_changed=d.flag_changed.sum(),max_atom_A=v.max_A.max(),
            n_start_energy_different=(v.start_energy_change.abs()>1e-6).sum(),max_abs_lddt=v.lddt_diff.abs().max(),max_abs_inf=v.inf_diff.abs().max(),
            max_abs_rmsd_A=v.rmsd_diff.abs().max(),sign_changes=int(v.lddt_sign_changed.astype(bool).sum())))
    sm=pd.DataFrame(summary)
    sm.to_csv(out/'summary.csv',index=False)
    print(sm.to_string(index=False))
if __name__=='__main__':main()
