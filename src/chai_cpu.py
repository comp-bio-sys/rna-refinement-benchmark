"""Optional Apple CPU execution settings. No model parameters or graphs are replaced."""
from collections import Counter
import torch
from torch.utils._python_dispatch import TorchDispatchMode

class NativeMatmul(TorchDispatchMode):
    """Use CPU float32 BLAS for bfloat16 products and return the original dtype."""
    def __init__(self):
        super().__init__()
        self.calls=Counter()
    def __torch_dispatch__(self, func, types, args=(), kwargs=None):
        opts=kwargs or {}
        # The serialized 256-token MSA transition unpacks exactly two token chunks.
        # Its memory heuristic would choose one for the compact, fully masked MSA.
        # Keep the original boundaries and order for these two 128-token views.
        if (func==torch.ops.aten.split.Tensor and len(args)==3 and tuple(args[0].shape)==(1,1,256,64)
                and args[1]==256 and args[2]==-2):
            self.calls['msa_transition_128_token_chunks']+=1
            return func(args[0],128,-2,**opts)
        ops=(torch.ops.aten.mm.default,torch.ops.aten.bmm.default,torch.ops.aten.addmm.default)
        count=3 if func==torch.ops.aten.addmm.default else 2
        if func in ops and len(args)>=count and all(isinstance(t,torch.Tensor) and t.device.type=='cpu' and t.dtype==torch.bfloat16 for t in args[:count]):
            self.calls[str(func)]+=1
            return func(*(x.float() for x in args[:count]),*args[count:],**opts).bfloat16()
        return func(*args,**opts)

def trim_empty_msa():
    """Only for the no-MSA branch. Retain one fully masked row with zero valid entries."""
    import chai_lab.chai1 as chai1
    import chai_lab.data.dataset.all_atom_feature_context as ctx
    if chai1.MAX_MSA_DEPTH!=16384 or ctx.MAX_MSA_DEPTH!=16384:
        raise ValueError('Unexpected upstream MSA contract')
    original=chai1.make_all_atom_feature_context
    def empty_context(*args,**kwargs):
        if kwargs.get('use_msa_server') or kwargs.get('msa_directory') is not None:
            raise ValueError('The CPU path only handles an empty MSA')
        obj=original(*args,**kwargs)
        for x in (obj.msa_context,obj.profile_msa_context):
            if x.depth!=1 or x.mask.any():raise ValueError('Found a real MSA row')
        return obj
    ctx.MAX_MSA_DEPTH=1
    chai1.MAX_MSA_DEPTH=1
    chai1.make_all_atom_feature_context=empty_context

if __name__=='__main__':
    import json,time,sys
    from chai_fetch import tools
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.manual_seed(1)
    class Mat(torch.nn.Module):
        def forward(self,x,y):
            return torch.bmm(x,y)
    x=torch.randn(4,160,192).bfloat16()
    y=torch.randn(4,192,160).bfloat16()
    jit=torch.jit.trace(Mat(),(x,y),check_trace=False)
    t=time.monotonic();a=jit(x,y);t1=time.monotonic()-t
    with NativeMatmul() as mode:
        t=time.monotonic();b=jit(x,y);t2=time.monotonic()-t
    diff=(a-b).float().abs()
    print('JIT GEMM',dict(native=t1,blas=t2,max_delta=diff.max().item(),mean_delta=diff.mean().item(),
                         identical=(diff==0).float().mean().item(),calls=dict(mode.calls)))
    assert mode.calls['aten.bmm.default']==1
