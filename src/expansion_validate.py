"""CCTBX subprocess for fresh predictions. Kept apart from the analysis interpreter."""
from pathlib import Path
import sys,os
import validation as v
if __name__=='__main__':
    root=Path(__file__).resolve().parents[1]/('results/seed2' if os.environ.get('RNA_STUDY_SEED')=='2' else 'results/expanded')
    stage=sys.argv[1]
    sub=(root.parents[1]/'data/expansion/references' if stage=='references' else root/('data/models' if stage=='before' else 'results/'+stage))
    folder=root/'validation'/stage
    folder.mkdir(parents=True,exist_ok=True)
    v.init()
    for mid in sys.argv[2:]:
        ident,detail=v.single((sub/(mid+'.pdb'),mid,folder/(mid+'.json'),False))
        if detail not in ('ok','cached'):raise ValueError((ident,detail))


