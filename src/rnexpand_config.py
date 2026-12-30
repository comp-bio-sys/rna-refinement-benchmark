"""One study seed per invocation, with distinct source, result and cache directories."""
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]
SEED=int(os.environ.get('RNA_STUDY_SEED','1'))
if SEED not in (1,2):raise ValueError('RNA_STUDY_SEED must be 1 or 2')
F=ROOT/('results/expanded' if SEED==1 else 'results/seed2')
O=ROOT/('results/rnexpand' if SEED==1 else 'results/rnseed2')
RAW=ROOT/('data/expansion' if SEED==1 else 'data/seed2')
W=O/'cache'
GROUPS=['full','mixed','portable'] if SEED==1 else ['full','portable']
def check_screen(r):
    code=r['reference_id']
    assert int(r['seed'])==SEED and r['group'] in GROUPS and r['target']=='X_'+code
    if r['group']=='portable':
        mid=f'XC_{code}_s{SEED}'
        source=RAW/'chai/predictions'/(code+'.cif')
    else:
        suffix='fp32' if r['group']=='full' else 'bf16'
        mid=f'XB_{code}_s{SEED}_{suffix}'
        source=RAW/'boltz/predictions'/(mid+'.pdb')
    assert r['id']==mid and ROOT/r['source']==source
