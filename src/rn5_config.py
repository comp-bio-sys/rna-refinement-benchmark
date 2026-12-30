"""Use branch-specific input manifests, scoring outputs and native caches."""
import study5 as st
ROOT=st.ROOT
BRANCH=st.branch()
BASE,RAW,F,SEED,ENTRIES=st.layout(BRANCH)
O=ROOT/'results'/('rn5'+BRANCH)
W=O/'cache'
GROUPS=['mixed'] if BRANCH=='precision' else ['full','portable']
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

