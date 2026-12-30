#!/usr/bin/env python3
"""Check all retained atom, template, MSA and token masks before any shortened forward pass."""
from pathlib import Path
import json,os
import sys
from chai5 import data as folder,root,tools,work,write,encoded,read_targets
seed=int(sys.argv[1])
data=folder(seed)
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
os.environ.update(CHAI_DOWNLOADS_DIR=str(tools/'cache'),MPLCONFIGDIR=str(work/'mpl'),XDG_CACHE_HOME=str(work/'xdg'))
import torch
from chai_lab import chai1
from chai_cpu import trim_empty_msa
from chai_compact import CompactModules
torch.set_num_threads(1)
torch.set_num_interop_threads(1)
torch.manual_seed(seed)
trim_empty_msa()
class NoFeatures:
    def generate(self,batch):return {}
def check(row):
    coord=chai1.make_all_atom_feature_context(root/row['input_path'],output_dir=work,use_esm_embeddings=False)
    col=chai1.Collate(feature_factory=NoFeatures(),num_query_atoms=32,num_key_atoms=128)
    inp=col([coord])['inputs']
    n=row['length']
    mode=CompactModules(n)
    t,a=mode.t,mode.a
    x=inp['token_exists_mask']
    trunk=dict(token_single_mask=x,token_pair_mask=x[:,None,:]&x[:,:,None],msa_mask=inp['msa_mask'],
               template_input_masks=inp['template_mask'][:,:,None,:]&inp['template_mask'][:,:,:,None])
    diff=dict(token_single_mask=x,atom_single_mask=inp['atom_exists_mask'],atom_block_pair_mask=inp['block_atom_pair_mask'],
              atom_token_indices=inp['atom_token_index'].long(),block_indices_h=inp['block_atom_pair_q_idces'],block_indices_w=inp['block_atom_pair_kv_idces'])
    tr=mode.pack('trunk',trunk)
    # The unmodified compact wrapper falls back to full-width diffusion if the
    # last 64 atom slots overlap a real site. Verify that same layout here.
    guard=bool(diff['atom_single_mask'][:,a-64:].any())
    df=diff if guard else mode.pack('diffusion',diff)
    counts={}
    for full,compact in ((trunk,tr),(diff,df)):
        for k,f in full.items():
            if k.endswith('mask') or k.endswith('masks'):
                counts[k]=[int(f.sum()),int(compact[k].sum())]
                assert counts[k][0]==counts[k][1]
    normal,packed=[],[]
    for batch,p in ((diff,normal),(df,packed)):
        _,block,i,j=batch['atom_block_pair_mask'].nonzero(as_tuple=True)
        p.extend([batch['block_indices_h'][block,i],batch['block_indices_w'][block,j]])
    assert all(torch.equal(x,y) for x,y in zip(normal,packed))
    split=torch.randn(1,1,t,64).bfloat16()
    with mode:parts=torch.chunk(split,1,dim=-2)
    assert len(parts)==2 and torch.equal(torch.cat(parts,dim=-2),split)
    return dict(reference_id=row['reference_id'],padded_tokens_before_after=[x.shape[1],t],
                padded_atoms_before_after=[inp['atom_exists_mask'].shape[1],df['atom_single_mask'].shape[1]],valid_counts=counts,
                diffusion_guard_requires_full_width=guard,
                retained_atom_neighbour_pairs_identical=True,ordered_split_rejoins_exactly=True)
if __name__=='__main__':
    rows=read_targets(seed,sys.argv[2])
    assert rows==json.loads((data/'inputs.json').read_text())
    report=[]
    for row in rows:
        rec=check(row)
        report.append(rec)
        print('Masks confirmed',rec['reference_id'],rec['valid_counts']['atom_single_mask'],rec['valid_counts']['atom_block_pair_mask'],
              'full diffusion required' if rec['diffusion_guard_requires_full_width'] else 'compact eligible',flush=True)
    write(data/'compact_mask_checks.json',encoded(report),True)
