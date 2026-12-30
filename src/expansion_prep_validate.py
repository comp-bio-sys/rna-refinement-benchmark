"""Independent post-run geometry records. Run in the CCTBX environment."""
from pathlib import Path
import validation as v
import json
v.init()
for base in map(Path,['results/prep_control','results/rescue']):
    folder=base/'validation'
    folder.mkdir(exist_ok=True,parents=True)
    records=sorted((base/'records').glob('*.json'))
    n=0
    for p in records:
        row=json.loads(p.read_text())
        if row['status']=='failed':continue
        model=base/'models'/(row['trial']+'.pdb')
        ident,state=v.single((model,row['id'],folder/(row['trial']+'.json'),False))
        if state not in ('ok','cached'):raise ValueError((ident,state))
        n+=1
    print(base,n,'geometry records from',len(records),'attempts')
