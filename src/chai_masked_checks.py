#!/usr/bin/env python3
"""Compare all active query rows after masking with the original native attention."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='1'
import json,time,torch
from chai_masked import MaskedAttention
from chai_fetch import data
torch.set_num_threads(1);torch.set_num_interop_threads(1)
torch.manual_seed(1)
class Attn(torch.nn.Module):
    def forward(self,x,y,z,m):
        return torch.nn.functional.scaled_dot_product_attention(x,y,z,attn_mask=m)
results=[]
for n in (27,30,71,73):
    for shape,mshape in [((4,256,256,64),(4,1,256,256)),((1,16,256,24),(1,16,256,256))]:
        q,k,v=[torch.randn(*shape,dtype=torch.bfloat16) for _ in range(3)]
        mask=torch.randn(*mshape).bfloat16();mask[...,n:,:]=-10000.;mask[...,:,n:]=-10000.
        native=Attn()
        with MaskedAttention(n) as mode:
            b=native(q,k,v,mask)
            changed=v.clone();changed[:,:,n:,:]=999
            changed_k=k.clone();changed_k[:,:,n:,:]=0
            c=native(q,changed_k,changed,mask)
        assert q.shape==b.shape and q.dtype==b.dtype and torch.isfinite(b).all() and mode.calls.get('valid_token_attention')==2
        assert torch.equal(b,c),'Attention depends on masked values'
        stats=next(iter(mode.controls.values()))
        row=dict(n=n,shape=list(q.shape),dtype=str(b.dtype),masked_values_invariant=True,**stats)
        results.append(row)
        print(row,flush=True)
        del q,k,v,b,c,changed_k,changed
(data/'masked_attention_checks.json').write_text(json.dumps(results,indent=2)+'\n')
