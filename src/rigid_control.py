"""Control using Boltz's rigid augmentation, without prediction or optimization.
Run in the pinned Boltz environment. One transform per trial on a fixed normalized PDB reference.
"""
import csv,hashlib,json
from pathlib import Path
import numpy as np,torch
from boltz.model.modules import diffusionv2 as d
from boltz.model.modules.utils import compute_random_augmentation
from boltz.model.models import boltz2
from validation_local_geometry import xyz,geometry
from replicate_boltz import core
output=Path('results/revision')
def main():
    torch.set_num_threads(1);torch.manual_seed(11207)
    output.mkdir(exist_ok=True,parents=True)
    records=[];design={}
    for code in core:
        name='M_'+code
        path=Path('data/references',name+'.pdb')
        obj=json.loads(Path('work/validation/references',name+'.json').read_text())
        assert obj['sha256']==hashlib.sha256(path.read_bytes()).hexdigest()
        keys,coords=xyz(path)
        X=torch.tensor(coords,dtype=torch.float32)[None]
        raw=np.array(sorted(abs(i) for i in obj['common']['bond']))
        idx=np.column_stack([raw>>16,raw & 65535])-1
        base=geometry(coords,idx)
        assert base.min()>.7 and base.max()<3
        for j in range(64):
            R,t=compute_random_augmentation(1,device=X.device,dtype=X.dtype)
            for mode in ('fp32','bf16_cuda_guard','bf16_cpu_guard'):
                with torch.autocast('cpu',dtype=torch.bfloat16,enabled=mode!='fp32'):
                    with torch.autocast('cpu' if mode=='bf16_cpu_guard' else 'cuda',enabled=False):
                        centered=X-X.mean(dim=-2,keepdims=True)
                        pure=torch.einsum('bmd,bds->bms',centered,R)
                        Y=pure+t
                        cpu_cast=torch.is_autocast_enabled('cpu')
                y=Y[0].numpy().astype(float)
                diff=np.abs(geometry(y,idx)-base)
                records.append(dict(reference_id=code,trial=j,mode=mode,cpu_cast=cpu_cast,
                   product_type=str(pure.dtype),n_bonds=len(base),mae_A=diff.mean(),p95_A=np.quantile(diff,.95),max_A=diff.max(),
                   beyond_005=(diff>.05).mean()))
    with (output/'rigid_control.csv').open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=records[0]);w.writeheader();w.writerows(records)
    for m in ['fp32','bf16_cuda_guard','bf16_cpu_guard']:
        f=[r for r in records if r['mode']==m]
        print(m,len(f),np.median([r['mae_A'] for r in f]),max(r['max_A'] for r in f))
    for module in (d,boltz2):
        p=Path(module.__file__)
        design[p.name]={'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'lines':{i+1:s.strip() for i,s in enumerate(p.read_text().splitlines()) if 'torch.autocast(' in s or 'self.structure_module.sample(' in s or 'bmd,bds->bms' in s}}
    design['torch']=torch.__version__
    (output/'rigid_source.json').write_text(json.dumps(design,indent=2)+'\n')
if __name__=='__main__':main()
