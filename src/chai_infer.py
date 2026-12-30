#!/usr/bin/env python3
"""Call Chai-1 directly with a single canonical RNA FASTA and no external features."""
import json,logging,os,sys,time,platform
from pathlib import Path
from importlib.metadata import version
from chai_fetch import root,tools,cache,digest

def run(fasta,target,device,seed):
    import torch
    import chai_lab.chai1 as chai1
    torch.set_num_threads(int(os.environ.get('OMP_NUM_THREADS','2')))
    torch.set_num_interop_threads(1)
    if device=='cuda:0' and (not torch.cuda.is_available() or not torch.cuda.is_bf16_supported()):
        raise RuntimeError('This PyTorch installation does not provide CUDA with bfloat16 support.')
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(levelname)s %(message)s')
    if version('chai-lab')!='0.6.1':raise RuntimeError('Expected chai-lab==0.6.1')
    lines=fasta.read_text().splitlines()
    if len(lines)!=2 or lines[0]!='>rna|name=A' or set(lines[1])-set('ACGU'):raise ValueError('Expected one RNA-only FASTA')
    options=dict(use_esm_embeddings=False,use_msa_server=False,msa_directory=None,constraint_path=None,
        use_templates_server=False,template_hits_path=None,recycle_msa_subsample=0,num_trunk_recycles=3,
        num_diffn_timesteps=200,num_diffn_samples=1,num_trunk_samples=1,seed=seed,device=device,low_memory=True)
    env=dict(platform=platform.platform(),python=platform.python_version(),torch=torch.__version__,
             chai_lab=version('chai-lab'),source_sha256=digest(Path(chai1.__file__)),cuda_available=torch.cuda.is_available(),
             cpu_threads=torch.get_num_threads(),input_sha256=digest(fasta),input_length=len(lines[1]),options=options)
    print(json.dumps(env),flush=True)
    start=time.monotonic()
    candidates=chai1.run_inference(fasta_file=fasta,output_dir=target,**options)
    if len(candidates.cif_paths)!=1:raise RuntimeError('Expected exactly one model from a single draw')
    cif=candidates.cif_paths[0]
    assert cif.name=='pred.model_idx_0.cif' and cif.is_file()
    assert candidates.plddt.shape==(1,len(lines[1])) and torch.isfinite(candidates.plddt).all()
    env.update(inference_seconds=time.monotonic()-start,cif_sha256=digest(cif),
               aggregate_score=candidates.ranking_data[0].aggregate_score.item(),
               mean_predicted_lddt=candidates.plddt.mean().item())
    (target/'inference.json').write_text(json.dumps(env,indent=2,allow_nan=False)+'\n')
    print('Finished',fasta.stem,env['inference_seconds'],flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
