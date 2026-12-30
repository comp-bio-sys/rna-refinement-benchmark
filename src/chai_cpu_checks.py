#!/usr/bin/env python3
"""Numerical controls for CPU BLAS dispatch and case-specific removal of empty MSA rows."""
import json,sys,os,time
from pathlib import Path
from chai_fetch import data,tools
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
os.environ.update(CHAI_DOWNLOADS_DIR=str(tools/'cache'),MPLCONFIGDIR=str(tools/'mpl'),XDG_CACHE_HOME=str(tools/'xdg'))
import torch
from chai_cpu import NativeMatmul
from chai_lab.data.dataset.msas.msa_context import MSAContext
from chai_lab.data.features.generators import msa
torch.set_num_threads(1)
torch.set_num_interop_threads(1)
torch.manual_seed(1)

def compare_features(length):
    def generate(depth):
        m=MSAContext.create_empty(length,depth)
        assert not bool(m.mask.any())
        token={'main_msa_tokens':m.tokens[None],'main_msa_mask':m.mask[None],'main_msa_deletion_matrix':m.deletion_matrix[None],
            'msa_tokens':m.tokens[None],'msa_deletion_matrix':m.deletion_matrix[None],'msa_pairkey':m.pairing_key_hash[None],
            'msa_mask':m.mask[None],'msa_sequence_source':m.sequence_source[None]}
        out={}
        for g in [msa.MSAProfileGenerator(),msa.MSADeletionMeanGenerator(),msa.MSAFeatureGenerator(),
                  msa.MSAHasDeletionGenerator(),msa.MSADeletionValueGenerator(),msa.IsPairedMSAGenerator(),msa.MSADataSourceGenerator()]:
            x=g.generate({'inputs':token})
            if x.ndim==4:
                assert torch.equal(x,x[:,:1].expand_as(x))
                x=x[:,:1].clone()
            out[type(g).__name__]=x
        return out
    standard=generate(16384)
    small=generate(1)
    for k in standard:assert torch.equal(standard[k],small[k]),k
    return dict(length=length,valid_msa_entries=[0,0],profile_identical=True,deletion_mean_identical=True,
                remaining_row_features_identical=True,features=list(small))

def test_kernels():
    class Mat(torch.nn.Module):
        def forward(self,x,y,b):
            return torch.bmm(x,y),x[0]@y[0],torch.addmm(b,x[0],y[0])
    x=torch.randn(4,160,192).bfloat16()
    y=torch.randn(4,192,160).bfloat16()
    bias=torch.randn(160).bfloat16()
    jit=torch.jit.trace(Mat(),(x,y,bias),check_trace=False)
    direct=jit(x,y,bias)
    with NativeMatmul() as mode:portable=jit(x,y,bias)
    assert sum(mode.calls.values())>=3,mode.calls
    with NativeMatmul() as eager_mode: Mat()(x,y,bias)
    assert len(eager_mode.calls)==3,eager_mode.calls
    out=[]
    for op,a,b in zip(['bmm','mm','addmm'],direct,portable):
        if a.dtype!=b.dtype or a.shape!=b.shape:raise RuntimeError('Kernel contract violated')
        err=(a-b).float().abs()
        rel_l2=float(torch.linalg.vector_norm(err)/torch.linalg.vector_norm(a.float()))
        out.append(dict(op=op,element_count=a.numel(),exact_match_fraction=(err==0).float().mean().item(),
                        mean_absolute_difference=err.mean().item(),maximum_difference=err.max().item(),relative_l2=rel_l2))
    return out

def split_check():
    x=torch.randn(1,1,256,64).bfloat16()
    with NativeMatmul() as mode:
        pieces=torch.chunk(x,1,dim=-2)
    assert len(pieces)==2 and mode.calls['msa_transition_128_token_chunks']==1
    assert all(torch.equal(a,b) for a,b in zip(pieces,torch.chunk(x,2,dim=-2)))
    assert torch.equal(torch.cat(pieces,-2),x)
    return dict(shape=list(x.shape),chunk_lengths=[p.shape[2] for p in pieces],reassembly_bitwise_identical=True)

def masked_attention():
    # Synthetic branch control. The model's crop, atom rows, token masks and random draws are unchanged.
    n=3
    weights=torch.softmax(torch.randn(1,2,n,n),-1).bfloat16()
    w1,w2=torch.randn(2,2,2,4).bfloat16()
    outputs=[]
    for rows in [16384,1]:
        mask=torch.zeros(1,rows,n,dtype=torch.bool)
        x=torch.randn(1,rows,n,4)
        pools=[]
        for i in range(0,16384,4096):
            sub=x[:,i:i+4096].masked_fill(~mask[:,i:i+4096,:,None],0).bfloat16()
            q=torch.einsum('abc,defc->abdef',w1,sub)
            k=torch.einsum('abc,defc->abdef',w2,sub)
            pools.append(torch.einsum('abcde,afcdg->cegabf',q,k))
        pool=sum(pools)
        assert pool.count_nonzero()==0
        values=torch.randn(1,rows,n,2,2).bfloat16()
        attended=[]
        for i in (0,8192):
            v=values[:,i:i+8192].masked_fill(~mask[:,i:i+8192,:,None,None],0)
            attended.append(torch.einsum('abcd,aedbf->aecbf',weights,v))
        attn=torch.cat(attended,dim=1)
        assert attn.count_nonzero()==0
        outputs.append((pool,attn[:,:1]))
    assert all(torch.equal(a,b) for a,b in zip(*outputs))
    return dict(outer_product_nonzero_count=0,masked_value_attention_nonzero_count=0,rows_tested=[16384,1],
                scope='Synthetic inputs to the two padding-dependent masked reductions, not an end-to-end equivalence test.')
if __name__=='__main__':
    report=dict(kernel_checks=test_kernels(),split_check=split_check(),masked_reductions=masked_attention(),msa_features=[compare_features(n) for n in (27,30,71,73)])
    (data/'cpu_checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['kernel_checks']);print('Masked reductions and empty-MSA features agree on all four lengths.')
