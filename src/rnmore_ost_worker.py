"""Runs inside the immutable OpenStructure image with no network access."""
from pathlib import Path
import hashlib, json, os, sys, runpy, time, traceback
sys.path.insert(0,"/host")
from rnadvisor.metric.open_structures.lddt_helper import LDDTHelper
from rnadvisor.metric.open_structures import lddt_helper
assert hashlib.sha256(Path(lddt_helper.__file__).read_bytes()).hexdigest()=="4adf1d0e36438f61455afbd330c781690fda31182456a66d7b312909adf7237b"
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def load_json(p,model,native):
    x=json.loads(p.read_bytes())
    assert x["status"]=="SUCCESS" and x["ost_version"]=="2.9.2",x
    assert x["model"]==str(model) and x["reference"]==str(native)
    assert x["lddt_no_stereochecks"]==False and x["lddt_inclusion_radius"]==15.0
    assert x["chain_mapping"]=={"A":"A"} and not x["inconsistent_residues"]
    assert x["aln"][0].splitlines()[1]==x["aln"][0].splitlines()[3]
    assert all(0<=x[k]<=1 for k in ("lddt","bb_lddt")),x
    return x
def helper(model,native):
    out=Path('tmp/out.json')
    out.unlink(missing_ok=True)
    vals=LDDTHelper.compute_lddt(str(model),str(native))
    x=load_json(out,model,native)
    assert vals==[x['lddt'],x['bb_lddt']]
    return x
def direct(model,native):
    """Use exactly the CLI's parser, PDB loader and Scorer defaults, preserving unrounded scores."""
    cli='/usr/local/libexec/openstructure/ost-compare-structures'
    sys.argv=[cli,'-r',str(native),'-m',str(model),'-o','tmp/out.json','--lddt','--bb-lddt']
    ns={"__name__":"ost_compare_structures","__file__":cli}
    exec(compile(Path(cli).read_bytes(),cli,"exec"),ns)
    args=ns['_ParseArgs']()
    ns['_CheckCompoundLib']()
    def load(p):
        return ns['_LoadStructure'](p,sformat=ns['_GetStructureFormat'](p,sformat=None),bu_id=None,fault_tolerant=False)
    m=load(str(model));r=load(str(native))
    scores={}
    for disable,tag in [(False,'default'),(True,'unchecked')]:
        scorer=ns['scoring'].Scorer(m,r,resnum_alignments=args.residue_number_alignment,
           cad_score_exec=args.cad_exec,custom_mapping=None,usalign_exec=args.usalign_exec,
           lddt_no_stereochecks=disable,n_max_naive=args.n_max_naive,oum=args.oum,
           min_pep_length=args.min_pep_length,min_nuc_length=args.min_nuc_length,
           lddt_add_mdl_contacts=args.lddt_add_mdl_contacts,dockq_capri_peptide=args.dockq_capri_peptide,
           lddt_inclusion_radius=args.lddt_inclusion_radius)
        assert scorer.mapping.GetFlatMapping()=={'A':'A'} and not ns['_GetInconsistentResidues'](scorer.aln)
        scores[tag]=scorer.lddt
        if not disable:
            scores['bb']=scorer.bb_lddt
            for key in ['model_clashes','model_bad_bonds','model_bad_angles','target_clashes','target_bad_bonds','target_bad_angles']:
                scores[key]=len(getattr(scorer,key))
        assert scores[tag] is not None and 0<=scores[tag]<=1
    return scores
def main():
    job,shard,total=sys.argv[1:4]
    base=Path('/tmp')/shard
    base.mkdir(exist_ok=True)
    os.chdir(base)
    Path('tmp').mkdir(exist_ok=True)
    tasks=Path('/jobs').read_text().splitlines()[int(shard)::int(total)]
    t0=time.monotonic()
    for i,line in enumerate(tasks):
        a,b=line.split()
        model=Path('/in',a);native=Path('/in',b)
        outf=Path('/out',a+'.'+job+'.json')
        if outf.exists():
            data=json.loads(outf.read_text())
            assert data['sha256']==sha(model) and data['ref_sha256']==sha(native)
            continue
        t=time.monotonic()
        try:
            if job=='helper':values=helper(model,native)
            elif job=='direct':values=direct(model,native)
            else:raise ValueError(job)
            out=dict(pdb=a,refpdb=b,sha256=sha(model),ref_sha256=sha(native),seconds=time.monotonic()-t,values=values)
            tmp=outf.with_suffix('.writing')
            tmp.write_text(json.dumps(out,indent=2))
            tmp.replace(outf)
            if i<3 or i%25==24:print(job,shard,i+1,a,round(out['seconds'],3),round(time.monotonic()-t0,3),flush=True)
        except Exception:
            traceback.print_exc()
            print('Failed',a,flush=True)
            raise
if __name__=='__main__':main()
