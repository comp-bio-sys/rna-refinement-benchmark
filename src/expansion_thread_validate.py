"""CCTBX validation of each finite local vacuum replay or OBC2 single-thread control."""
from pathlib import Path
import validation as v
import json
v.init()
for base in map(Path,['results/rescue/replay','results/rescue/threads']):
    folder=base/'validation'
    folder.mkdir(exist_ok=True,parents=True)
    records=sorted((base/'records').glob('*.json'))
    n=0
    for p in records:
        row=json.loads(p.read_text())
        if row['status']=='failed' or row['pool'] not in ('expanded','seed2','discovery'):continue
        if base.name=='threads' and row['stage']=='openmm':continue
        trial=row.get('trial',row['id'])
        model=base/'models'/(trial+'.pdb')
        ident,state=v.single((model,row['id'],folder/(trial+'.json'),False))
        if state not in ('ok','cached'):raise ValueError((ident,state))
        n+=1
    print(base,n,'single-thread outputs checked')
