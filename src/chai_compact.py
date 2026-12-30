"""Experimental native execution on leading mask-validated blocks. Only used after live checks."""
from collections import Counter
import torch
from chai_masked import MaskedAttention
from chai_lab.chai1 import ModuleWrapper
class CompactModules(MaskedAttention):
    def __init__(self,length):
        super().__init__(length)
        self.t=32*((length+31)//32)
        self.a=self.t*23
        self.module_controls={}
        self.disabled=set()
        self.failures={}
        self.module_calls=Counter()
        self.tolerance=5e-3
    def __torch_dispatch__(self, func, types, args=(), kwargs=None):
        if (func==torch.ops.aten.split.Tensor and len(args)==3 and tuple(args[0].shape)==(1,1,self.t,64)
                and args[1]==self.t and args[2]==-2):
            self.calls['compact_msa_transition_two_chunks']+=1
            return func(args[0],self.t//2,-2,**(kwargs or {}))
        return super().__torch_dispatch__(func,types,args,kwargs)
    def install(self):
        original=ModuleWrapper.forward
        policy=self
        def forward(module,crop_size,*,return_on_cpu=False,move_to_device=None,**kw):
            def actual(args):
                return original(module,crop_size,return_on_cpu=return_on_cpu,move_to_device=move_to_device,**args)
            if 'atom_noised_coords' in kw:role='diffusion'
            elif 'msa_input_feats' in kw and 'token_pair_trunk_initial_repr' in kw:role='trunk'
            else:return actual(kw)
            if role in policy.disabled:return actual(kw)
            try:
                payload=policy.pack(role,kw)
                # The two forward checks must not consume any random draws.
                state=torch.random.get_rng_state()
                try:
                    reduced=actual(payload)
                except Exception:
                    torch.random.set_rng_state(state)
                    raise
                if not torch.equal(state,torch.random.get_rng_state()):
                    torch.random.set_rng_state(state)
                    raise RuntimeError('Model consumed random draws during the compact forward pass')
                padded=policy.restore(role,reduced,kw)
                if role not in policy.module_controls:
                    dense=actual(kw)
                    control=policy.check(role,dense,padded,kw)
                    policy.module_controls[role]=control
                    print('Module validation',role,control,flush=True)
                    if any(v['relative_l2']>policy.tolerance for v in control):
                        policy.failures[role]='Outside relative error tolerance'
                        policy.disabled.add(role)
                        return dense
                    return dense
                policy.module_calls[role]+=1
                return padded
            except Exception as exc:
                policy.failures[role]=type(exc).__name__+': '+str(exc)[:650]
                print('Keeping full shape for',role,type(exc).__name__,str(exc)[:650],flush=True)
                policy.disabled.add(role)
                return actual(kw)
        ModuleWrapper.forward=forward
    def pack(self,role,kw):
        n,t,a=self.n,self.t,self.a
        assert t<256 and int(kw['token_single_mask'].sum())==n
        assert kw['token_single_mask'][0,:n].all() and not kw['token_single_mask'][0,n:].any()
        out={}
        if role=='trunk':
            assert not kw['msa_mask'].any() and not kw['template_input_masks'].any()
            assert not kw['token_pair_mask'][:,t:,:].any() and not kw['token_pair_mask'][:,:,t:].any()
        if role=='diffusion':
            assert not kw['atom_single_mask'][:,a-64:].any()
            assert not kw['atom_block_pair_mask'][:,a//32:].any()
            assert int(kw['atom_token_indices'][:,:a].max())<t
            assert int(kw['block_indices_h'][:a//32].max())<a
            assert int(kw['block_indices_w'].min())>=0
            bad=kw['block_indices_w'][:a//32]>=a
            assert not (kw['atom_block_pair_mask'][:,:a//32] & bad[None,:,None,:]).any()
        for k,x in kw.items():
            if k.startswith('token_single') or k=='token_single_mask':z=x[:,:t]
            elif k.startswith('token_pair'):z=x[:,:t,:t]
            elif k.startswith('template_input'):z=x[:,:,:t,:t]
            elif k.startswith('msa_'):z=x[:,:,:t]
            elif k.startswith('atom_single') or k=='atom_token_indices':z=x[:,:a]
            elif k.startswith('atom_block_pair'):z=x[:,:a//32]
            elif k=='atom_noised_coords':z=x[...,:a,:]
            elif k=='block_indices_h':z=x[:a//32]
            elif k=='block_indices_w':z=x[:a//32].clamp(max=a-1)
            elif k=='noise_sigma':z=x
            else:raise ValueError(k)
            out[k]=z.contiguous()
        return out
    def restore(self,role,result,kw):
        if role=='trunk':
            x,y=result
            a=x.new_zeros(kw['token_single_trunk_repr'].shape)
            b=y.new_zeros(kw['token_pair_trunk_repr'].shape)
            a[:,:self.t]=x;b[:,:self.t,:self.t]=y
            return a,b
        out=result.new_zeros((result.shape[0],kw['atom_single_mask'].shape[-1],3))
        out[:,:self.a]=result
        return out
    def check(self,role,dense,padded,kw):
        def comp(x,y):
            err=(x.float()-y.float()).abs()
            assert torch.isfinite(err).all()
            return dict(n_elements=err.numel(),exact_fraction=(err==0).float().mean().item(),
                        relative_l2=float(torch.linalg.vector_norm(err)/torch.linalg.vector_norm(x.float()).clamp_min(1e-10)),
                        mean_abs=err.mean().item(),max_abs=err.max().item())
        if role=='trunk':
            n=self.n
            return [comp(dense[0][:,:n],padded[0][:,:n]),comp(dense[1][:,:n,:n],padded[1][:,:n,:n])]
        mask=kw['atom_single_mask']
        return [comp(dense[mask],padded[mask])]
