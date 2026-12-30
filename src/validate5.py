"""Isolated CCTBX validation on the canonical coordinate files for the active branch."""
import sys,os
from pathlib import Path
import validation as v
if __name__=='__main__':
    branch=os.environ['STUDY5_BRANCH']
    assert branch in ('s1','s2','precision')
    root=Path(__file__).resolve().parents[1]/'results'/('run5'+branch)
    stage=sys.argv[1]
    sub=root/('data/references' if stage=='references' else 'data/models' if stage=='before' else 'results/'+stage)
    folder=root/'validation'/stage
    folder.mkdir(exist_ok=True,parents=True)
    v.init()
    for mid in sys.argv[2:]:
        ident,detail=v.single((sub/(mid+'.pdb'),mid,folder/(mid+'.json'),False))
        if detail not in ('ok','cached'):raise ValueError((ident,detail))

