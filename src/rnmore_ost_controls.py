"""Companion unrounded OpenStructure lDDT controls using single-chain numbering.

All residues have exactly corresponding 1-based indices. No stereochemical
screening or chain remapping in this diagnostic. The standard controls use
the library's default symmetries and a separate empty symmetry setting.
"""
import json,sys,time,hashlib
from pathlib import Path
from ost import io
from ost.mol.alg.lddt import lDDTScorer,SymmetrySettings
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def load(p):
    x=io.LoadPDB(str(p))
    assert len(x.chains)==1 and x.chains[0].name=='A'
    assert all(r.GetNumber().GetNum()==i for i,r in enumerate(x.residues,1))
    return x
def main():
    ix,n=map(int,sys.argv[1:])
    jobs=sorted([x.split() for x in Path('/jobs').read_text().splitlines()],key=lambda x:x[1])[ix::n]
    start=time.monotonic();last=None
    for i,(ident,r) in enumerate(jobs):
        out=Path('/out',ident+'.controls.json')
        pdb=Path('/in',ident);ref=Path('/in',r)
        if out.exists():
            row=json.loads(out.read_bytes())
            assert row['sha256']==sha(pdb) and row['ref_sha256']==sha(ref)
            continue
        t=time.monotonic()
        if r!=last:
            native=load(ref)
            scorers={'symmetry':lDDTScorer(native),'fixed':lDDTScorer(native,symmetry_settings=SymmetrySettings()),'bb':lDDTScorer(native,bb_only=True)}
            last=r
        model=load(pdb)
        assert [x.name for x in native.residues]==[x.name for x in model.residues]
        scores={k:s.lDDT(model)[0] for k,s in scorers.items()}
        assert all(0<=x<=1 for x in scores.values())
        row=dict(pdb=ident,refpdb=r,sha256=sha(pdb),ref_sha256=sha(ref),values=scores,seconds=time.monotonic()-t)
        tmp=out.with_suffix('.writing');tmp.write_text(json.dumps(row,indent=2));tmp.replace(out)
        if i<4 or i%50==49:print('controls',ix,i+1,ident,round(row['seconds'],3),round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':main()
