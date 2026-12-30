"""Record the fixed new RNA inputs before inference. Verify existing decisions by default."""
import sys,json,datetime
import study5 as st
from study5 import ROOT,read,sha
D=ROOT/'data/extension5'
P=ROOT/'data/run5s1'
manifest=P/'locked.sha256'
record=P/'selection.json'
def inspect():
    entries=read(D/'targets.csv')
    old={x['code'] for x in read(ROOT/'data/expansion/targets.csv')}
    ids=[x['code'] for x in entries]
    assert len(set(ids))==len(ids)>0 and not old.intersection(ids)
    assert len({x['sequence'] for x in entries})==len(entries)
    for x in entries:
        c=x['code']
        assert x['selection']=='chosen' and set(x['sequence'])<=set('ACGU')
        assert len(x['sequence'])==int(x['length'])
        assert sha(D/f'references/X_{c}.pdb')==x['reference_sha256']
        assert (D/f'boltz/inputs/{c}.yaml').read_text().endswith('sequence: '+x['sequence']+'\n')
        assert (D/f'ref/{c}.pdb').is_file() and (D/f'ensembles/{c}.pdb.gz').is_file()
    return ids
if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions.')
    ids=inspect()
    if '--create' in sys.argv:
        assert not record.exists() and not manifest.exists()
        assert not any((ROOT/'data').glob('run5s[12]/*/predictions/*'))
        group={'cohort':ids,'target_digest':sha(D/'targets.csv'),'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
               'decision':'Include all listed targets for both principal predictors and both seeds. No replacements after inference.'}
        record.write_text(json.dumps(group,indent=2)+'\n')
        paths={record,D/'SELECTION.md',D/'strata.csv',D/'similarity.csv',D/'reference_lock.sha256',P/'PROTOCOL.md',ROOT/'data/run5precision/DESIGN.md'}
        for f in ('boltz5','replicate_boltz_infer','chai5','chai_compact_infer','study5','lock5'):
            paths.add(ROOT/f'src/{f}.py')
        for pattern in ('targets.csv','mapping.csv','references/*.pdb','ref/*.pdb','ensembles/*.pdb.gz','boltz/inputs/*.yaml'):
            paths.update(D.glob(pattern))
        manifest.write_text(''.join(f'{sha(f)}  {f.relative_to(ROOT)}\n' for f in sorted(paths)))
    info=json.loads(record.read_text())
    assert info['cohort']==ids and info['target_digest']==sha(D/'targets.csv')
    st.layout('s1')
    print(info)
