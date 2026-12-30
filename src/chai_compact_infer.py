#!/usr/bin/env python3
"""Apple CPU variant using unmodified Chai-1 graphs with native float32 matrix products."""
import json,sys,os
from pathlib import Path
from chai_fetch import digest
from chai_infer import run
from chai_cpu import trim_empty_msa
from chai_compact import CompactModules
if __name__=='__main__':
    fasta,target,device,seed=Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4])
    if device!='cpu':raise ValueError('CPU-only path')
    trim_empty_msa()
    print('PORTABILITY: one empty MSA row, two ordered MSA transition chunks, mask-validated blocks with a full-width paired forward check, bfloat16 operands multiplied with native CPU float32 BLAS, bfloat16 outputs.',flush=True)
    with CompactModules(len(fasta.read_text().splitlines()[1])) as mode:
        mode.install()
        run(fasta,target,device,seed)
    assert sum(mode.calls.values())>0
    rec=target/'inference.json'
    obj=json.loads(rec.read_text())
    obj['cpu_portability']=dict(empty_msa_rows=1,token_crop=256,gemm_input='bfloat16',gemm_compute='float32',
          gemm_return='bfloat16',calls=dict(mode.calls),attention_shapes=mode.examples,attention_checks=mode.controls,code_sha256={k:digest(Path(__file__).with_name(k))
          for k in ['chai_infer.py','chai_compact_infer.py','chai_compact.py','chai_cpu.py','chai_masked.py']},
          blocks=dict(tokens=mode.t,atoms=mode.a,checks=mode.module_controls,disabled=sorted(mode.disabled),
                      reasons=mode.failures,used_calls=dict(mode.module_calls),threshold_relative_l2=mode.tolerance))
    rec.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
