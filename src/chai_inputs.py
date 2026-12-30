#!/usr/bin/env python3
"""Freeze four candidate sequences without reading any experimental coordinates."""
import csv, json, hashlib
from pathlib import Path
from chai_fetch import root, data, digest
order=('8JHP','8SCF','8UPT','9OBM')
def prepare():
    (data/'inputs').mkdir(parents=True,exist_ok=True)
    with (root/'data/modern/screening.csv').open() as f:
        rows={r['code']:r for r in csv.DictReader(f) if r['code'] in order}
    inputs=[]
    for rank,code in enumerate(order,1):
        row=rows[code]
        seq=row['sequence']
        assert row['selection']=='included' and row['post_chai_cutoff']==row['post_boltz_cutoff']=='1'
        assert set(seq)<=set('ACGU') and len(seq)==int(row['length'])
        b=(root/'data/local_boltz/inputs'/(code+'.yaml')).read_text().split('sequence: ')[-1].strip()
        assert seq==b
        p=data/'inputs'/(code+'.fasta')
        p.write_text(f'>rna|name=A\n{seq}\n')
        inputs.append(dict(order=rank,reference_id=code,model_id='LOCAL_C1_'+code,
                        release=row['release'],length=len(seq),sequence=seq,input_path=str(p.relative_to(root)),
                        input_sha256=digest(p),seed=1,trunk_recycles=3,diffusion_timesteps=200,diffusion_samples=1))
    (data/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    print([(r['reference_id'],r['length']) for r in inputs])
def check_frozen():
    rows=json.loads((data/'inputs.json').read_text())
    assert tuple(row['reference_id'] for row in rows)==order
    for i,row in enumerate(rows,1):
        p=root/row['input_path']
        assert row['order']==i and p==data/'inputs'/f"{row['reference_id']}.fasta"
        seq=row['sequence']
        assert len(seq)==row['length'] and set(seq)<=set('ACGU')
        assert p.read_text()==f'>rna|name=A\n{seq}\n' and digest(p)==row['input_sha256']
        assert (row['seed'],row['trunk_recycles'],row['diffusion_timesteps'],row['diffusion_samples'])==(1,3,200,1)
    print('All four frozen RNA inputs match their recorded checksums and settings.')
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-frozen',action='store_true')
    if parser.parse_args().check_frozen:check_frozen()
    else:prepare()
