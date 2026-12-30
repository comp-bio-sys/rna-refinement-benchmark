#!/usr/bin/env python3
"""Localization diagnostic. Only the CPU autocast scope of structure_module.sample changes."""
from dataclasses import asdict
from pathlib import Path
import os,sys,tarfile,time,json
import boltz.main as b
from local_boltz_download import root,cache

def molecules():
    """Extract the original canonical dictionary entries needed for canonical-only inputs."""
    out=root/'tools/local_boltz/canonical'
    out.mkdir(exist_ok=True)
    names={f'mols/{x}.pkl' for x in set(b.const.canonical_tokens)|set('ACGU')}
    names={n for n in names if not (out/n).exists()}
    if names:
        with tarfile.open(cache/'mols.tar','r:') as archive:
            for ent in archive:
                if ent.name in names:
                    if not ent.isfile():raise ValueError('Expected a regular molecule file')
                    archive.extract(ent,out,filter='data')
                    names.remove(ent.name)
                    if not names:break
        if names:raise ValueError('Missing canonical components '+str(names))
    return out/'mols'

def run(y):
    start=time.monotonic()
    out=root/'work/revision/boltz'/os.environ['STUDY_JOB']/('boltz_results_'+y.stem)
    out.mkdir(parents=True,exist_ok=True)
    torch=b.torch
    torch.set_num_threads(2)
    torch.set_num_interop_threads(1)
    torch.set_grad_enabled(False)
    torch.set_float32_matmul_precision('highest')
    b.Chem.SetDefaultPickleProperties(b.Chem.PropertyPickleOptions.AllProps)
    b.seed_everything(int(os.environ['STUDY_SEED']))
    for k in ['CUEQ_DEFAULT_CONFIG','CUEQ_DISABLE_AOT_TUNING']:os.environ.setdefault(k,'1')
    mols=molecules()
    defaults={p.name:p.default for p in b.predict.params}
    b.process_inputs(data=b.check_inputs(y),out_dir=out,ccd_path=cache/'ccd.pkl',mol_dir=mols,
                     msa_server_url='',msa_pairing_strategy='greedy',use_msa_server=False,
                     boltz2=True,preprocessing_threads=1,max_msa_seqs=8192)
    proc=out/'processed'
    manifest=b.Manifest.load(proc/'manifest.json')
    if len(manifest.records)!=1 or any(r.affinity for r in manifest.records):raise ValueError('Unexpected manifest')
    def optional(d):
        return proc/d if (proc/d).is_dir() else None
    diff=b.Boltz2DiffusionParams()
    diff.step_scale=1.5
    msa=b.MSAModuleArgs(subsample_msa=defaults['subsample_msa'],num_subsampled_msa=1024,use_paired_feature=True)
    steer=b.BoltzSteeringParams()
    steer.fk_steering=False
    steer.physical_guidance_update=False
    writer=b.BoltzWriter(data_dir=proc/'structures',output_dir=out/'predictions',output_format='pdb',boltz2=True,write_embeddings=False)
    trainer=b.Trainer(default_root_dir=out,strategy='auto',callbacks=[writer],accelerator='cpu',devices=1,precision=os.environ['STUDY_PRECISION'])
    data=b.Boltz2InferenceDataModule(manifest=manifest,target_dir=proc/'structures',msa_dir=proc/'msa',mol_dir=mols,
          num_workers=0,constraints_dir=optional('constraints'),template_dir=optional('templates'),extra_mols_dir=optional('mols'),override_method=None)
    params=dict(recycling_steps=3,sampling_steps=200,diffusion_samples=1,max_parallel_samples=defaults['max_parallel_samples'],
                write_confidence_summary=True,write_full_pae=False,write_full_pde=False)
    print('Boltz-2 sampling precision intervention',json.dumps(params),flush=True)
    model=b.Boltz2.load_from_checkpoint(cache/'boltz2_conf.ckpt',strict=True,predict_args=params,map_location='cpu',
        diffusion_process_args=asdict(diff),ema=False,use_kernels=False,pairformer_args=asdict(b.PairformerArgsV2()),
        msa_args=asdict(msa),steering_args=asdict(steer))
    model.eval()
    print('Checkpoint loaded',round(time.monotonic()-start,2),flush=True)
    native=model.structure_module.sample
    track=[]
    def scoped(*args,**kwargs):
        before=torch.is_autocast_enabled('cpu')
        with torch.autocast('cpu',enabled=False):
            track.append(dict(entering=before,during=torch.is_autocast_enabled('cpu')))
            return native(*args,**kwargs)
    assert os.environ['STUDY_PRECISION']=='bf16-mixed'
    model.structure_module.sample=scoped
    trainer.predict(model,datamodule=data,return_predictions=False)
    assert track==[dict(entering=True,during=False)],track
    print('Autocast at sampler',json.dumps(track),flush=True)
    print('Prediction finished',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
