"""Run native CPU attention on valid Chai token blocks and scatter into the original shape."""
from chai_cpu import NativeMatmul
import torch

class MaskedAttention(NativeMatmul):
    def __init__(self,length):
        super().__init__()
        self.n=length
        self.examples={}
        self.controls={}
    def __torch_dispatch__(self, func, types, args=(), kwargs=None):
        opts=kwargs or {}
        if func==torch.ops.aten._scaled_dot_product_flash_attention_for_cpu.default:
            q,k,v=args[:3]
            mask=opts.get('attn_mask')
            n=self.n
            shape=(tuple(q.shape),tuple(k.shape),tuple(mask.shape) if mask is not None else None)
            if str(shape) not in self.examples:
                self.examples[str(shape)]='dense'
                print('Attention dimensions',shape,flush=True)
            if (mask is not None and mask.ndim==4 and q.ndim==4 and q.shape==k.shape==v.shape and
                q.shape[2]==256 and mask.shape[-2:]==(256,256) and 1<=n<256 and q.device.type=='cpu'
                and (len(args)<4 or args[3]==0) and (len(args)<5 or not args[4])):
                # The serialized Chai graph uses additive pair masks. Only accept the
                # complete leading square of n real RNA tokens and the exact masked suffix.
                if (bool((mask[...,:n,:n]>-9000).all()) and bool((mask[...,n:,:]<-9000).all())
                    and bool((mask[...,:n,n:]<-9000).all())):
                    # Triangle attention folds the outer residue into a batch/head axis.
                    # Ordinary token attention has no such dimension.
                    selected=[slice(None),slice(None),slice(0,n),slice(None)]
                    for axis in (0,1):
                        if q.shape[axis]==256 and mask.shape[axis]==1:selected[axis]=slice(0,n)
                    select=tuple(selected)
                    # Preserve the exact full key/value length and original bias reduction order.
                    kv=select[:2]+(slice(None),slice(None))
                    out,stats=func(q[select],k[kv],v[kv],*args[3:],**dict(opts,attn_mask=mask[...,:n,:]))
                    padded=torch.zeros_like(q)
                    padded[select]=out
                    lse=stats.new_zeros(q.shape[:3])
                    lse[select[:3]]=stats
                    if str(shape) not in self.controls:
                        dense,_=func(*args,**opts)
                        diff=(dense[select]-out).float().abs()
                        rel=float(torch.linalg.vector_norm(diff)/torch.linalg.vector_norm(dense[select].float()).clamp_min(1e-10))
                        self.controls[str(shape)]=dict(valid_elements=out.numel(),max_absolute=diff.max().item(),
                            exact_fraction=(diff==0).float().mean().item(),relative_l2=rel)
                        print('Active-query validation',self.controls[str(shape)],flush=True)
                        if not rel<1e-4:raise RuntimeError('Active attention discrepancy')
                    self.examples[str(shape)]='token square'
                    self.calls['valid_token_attention']+=1
                    return padded,lse
            self.calls['original_attention']+=1
        return super().__torch_dispatch__(func,types,args,opts)
