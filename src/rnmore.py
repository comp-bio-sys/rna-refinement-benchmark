"""Reproduce the RNAdvisor 2.1.8 host-side scoring checks on frozen PDB files."""
from pathlib import Path
import csv,hashlib,sys,os,re,functools,math,argparse,subprocess
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/rnmore'
W=ROOT/'work/rnmore'
T=ROOT/'tools/rnmore'
sys.path[:0]=[str(T), str(ROOT/'tools/rnadvisor')]
IMAGE='arm64v8/debian:bookworm-slim@sha256:a8571a54126c548ef0f64da091826be2d8df66042fd1f866a85e62a2858b29e5'
MC_SHA="285b89a65916133ae49c56db440dfbe38227fc648805cc759d8e37be418b0139"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
@functools.lru_cache(maxsize=4)
def listed(f):return set((ROOT/'data'/(f+'.txt')).read_text().split())
def matrix(which):
    all_rows=[]
    for f in ('before','qrnas','openmm','modern_before','qrnas_modern','qrnas100','qrnas_elec','qrnas_default','qrnas_long','openmm_seed','local'):
        local=f=='local'
        path=ROOT/('data/local_boltz/processed/states.csv' if local else 'results/accuracy/'+f+'.csv')
        with path.open() as inp:
            for x in csv.DictReader(inp):
                mid,stage,target=x['id'],x['stage'],x['target']
                if which=='smoke' and (mid not in listed('smoke') or stage!='before'):continue
                if which=='panel' and (mid not in listed('panel') or stage not in ['before','qrnas','openmm']):continue
                src=(path.parent/stage if local else ROOT/('data/models' if stage=='before' else 'results/'+stage))/(mid+'.pdb')
                ref=ROOT/'data/references'/(target+'.pdb')
                assert sha(src)==x['sha256'], (mid,stage)
                ident=stage+'__'+mid+'.pdb'
                rname='ref__'+target+'.pdb'
                assert re.fullmatch(r'[A-Za-z0-9._-]+',ident) and re.fullmatch(r'[A-Za-z0-9._-]+',rname)
                group='local' if local else ('modern' if target.startswith('M_') else 'public')
                all_rows.append(dict(id=mid,stage=stage,target=target,group=group,panel=mid in listed('panel'),
                    n_heavy=int(x['n_heavy']),n_residues=int(x['n_residues']),sha256=x['sha256'],ref_sha256=sha(ref),
                    source=str(src.relative_to(ROOT)),reference=str(ref.relative_to(ROOT)),pdb=ident,refpdb=rname,
                    primary_rmsd_A=float(x['rmsd']),primary_lddt=float(x['lddt']),barnaba_inf=float(x['inf'])))
    df=pd.DataFrame(all_rows)
    assert not df.pdb.duplicated().any()
    assert which=='all' or len(df)==dict(smoke=3,panel=450)[which]
    return df
def prep(df,which):
    for name in ['input','tmp','logs','ost']:
        (W/name).mkdir(exist_ok=True,parents=True)
    OUT.mkdir(exist_ok=True,parents=True)
    sources={**dict(zip(df.pdb,df.source)),**dict(zip(df.refpdb,df.reference))}
    for name,src in sources.items():
        dest=W/'input'/name
        if dest.exists():
            assert sha(dest)==sha(ROOT/src), 'Staged copy changed. Use a fresh work/rnmore directory.'
        else:
            assert not (W/'tmp'/(name+'.mcout')).exists(), 'Unknown annotation cache'
            dest.write_bytes((ROOT/src).read_bytes())
    (W/(which+'.txt')).write_text(''.join(x+'\n' for x in sorted(sources)))
    (W/(which+'.tsv')).write_text(''.join(f'{r.pdb}\t{r.refpdb}\n' for r in df.itertuples()))
    df.to_csv(W/(which+'.csv'),index=False)
    print('Prepared',len(df),'predictions and',len(sources)-len(df),'references')
def annotate(which):
    binary=T/'lib/rna_assessment/MC-Annotate'
    assert sha(binary)==MC_SHA
    files=(W/(which+'.txt')).read_text().split()
    pending=[x for x in files if not (W/'tmp'/(x+'.mcout')).is_file()]
    if not pending:return
    print('Annotating',len(pending),'structures',flush=True)
    proc=['docker','run','--rm','-i','--network','none','--read-only','--cap-drop','ALL','--security-opt','no-new-privileges','--cpus','2',
        '-v',f'{binary}:/usr/local/bin/MC-Annotate:ro','-v',f'{W}/input:/in:ro','-v',f'{W}/tmp:/out:rw','-v',f'{W}/logs:/logs:rw',
        IMAGE,'xargs','-P','2','-n','1','sh','-c',
        'set -eu; f="$1"; MC-Annotate "/in/$f" > "/out/$f.tmp" 2> "/logs/$f.log"; grep -q "^Base-pairs " "/out/$f.tmp"; mv "/out/$f.tmp" "/out/$f.mcout"', 'mc']
    subprocess.run(proc,input=''.join(x+'\n' for x in pending),text=True,check=True)
    print('Finished MC-Annotate')
def score(df,which):
    helper_dir=ROOT/'tools/rnadvisor/rnadvisor/metric/rna_assessment'
    assert sha(helper_dir/'rmsd_helper.py')=='2df3f4895f43a57d55c914aa62c50d2747726128309f361ecf98b56d012869d4'
    assert sha(helper_dir/'inf_helper.py')=='59477d419190ed15acaa9dd0e2476a4365852866b323ed7549d91b3085e486c6'
    assert sha(T/'lib/rna_assessment/RNA_normalizer/mcannotate.py')=='5b22af8a36d608acf74927bed46af6cb7494e6c6e1419b6462456efc3036d4d6'
    from rnadvisor.metric.rna_assessment.rmsd_helper import RMSDHelper
    from rnadvisor.metric.rna_assessment.inf_helper import INFHelper
    from lib.rna_assessment.RNA_normalizer.structures.pdb_struct import PDBStruct
    from lib.rna_assessment.RNA_normalizer.structures.pdb_comparer import PDBComparer
    os.chdir(W)
    @functools.lru_cache(maxsize=60)
    def load(name,digest):
        pdb=Path('input',name)
        assert sha(pdb)==digest
        c=Path('tmp',name+'.mcout')
        raw=c.read_text()
        assert raw.startswith('Residue conformations') and raw.count('Base-pairs ---')==1, name
        indexed=[(int(l[22:26]),l[17:20].strip()) for l in pdb.read_text().splitlines() if l.startswith('ATOM') and l[12:16].strip()=="C1'"]
        annotated=[(int(i),nt) for i,nt in re.findall(r'^A(\d+) : ([ACGU]) ',raw,re.MULTILINE)]
        assert indexed==annotated,(name,len(annotated),len(indexed),set(indexed)-set(annotated))
        out=PDBStruct(None)
        out.load(str(pdb))  # This fork returns None after populating its annotations.
        assert len(out.res_sequence())==len(indexed)
        assert out.get_interactions('ALL'),name
        return out
    def one(r):
        ref=load(r.refpdb,r.ref_sha256);pred=load(r.pdb,r.sha256)
        assert ref.raw_sequence()==pred.raw_sequence() and len(ref.raw_sequence())==r.n_residues
        aa,bb=PDBComparer()._get_atoms_struct(PDBComparer.ALL_ATOMS,pred.res_sequence(),ref.res_sequence())
        assert len(aa)==len(bb)==r.n_heavy
        rmsd=RMSDHelper.compute_rmsd_from_structures(ref,pred)
        results=dict(rnadvisor_rmsd_A=rmsd,abs_rmsd_difference_A=abs(rmsd-r.primary_rmsd_A),
                     mcout_sha256=sha(Path('tmp',r.pdb+'.mcout')),ref_mcout_sha256=sha(Path('tmp',r.refpdb+'.mcout')))
        assert results['abs_rmsd_difference_A']<0.0001, (r.id,results)
        for tag,kind in [('all','ALL'),('wc','PAIR_2D'),('nwc','PAIR_3D'),('stack','STACK')]:
            score=getattr(INFHelper,'compute_inf_'+tag+'_from_structures')(ref,pred)
            pre=pred.get_interactions(kind);nat=ref.get_interactions(kind)
            assert len(pre)==len(set(pre)) and len(nat)==len(set(nat)),(r.id,tag,'duplicate interactions')
            tp=len(set(pre)&set(nat))
            if len(pre)*len(nat):
                assert math.isclose(score,tp/math.sqrt(len(pre)*len(nat)),abs_tol=1e-14)
            else:assert math.isnan(score)
            results['mc_inf_'+tag]=score
            for key,v in [('n_model',len(pre)),('n_ref',len(nat)),('tp',tp)]:results['mc_'+tag+'_'+key]=v
        assert np.isfinite(results['mc_inf_all'])
        if which=='smoke':
            native='input/'+r.refpdb;model='input/'+r.pdb
            assert np.isclose(RMSDHelper.compute_rmsd(model,native),rmsd)
            assert np.isclose(INFHelper.compute_inf_all(model,native),results['mc_inf_all'])
            assert RMSDHelper.compute_rmsd(native,native)<1e-10
            assert INFHelper.compute_inf_all(native,native)==1
        return results
    results=[]
    for i,r in enumerate(df.itertuples()):
        results.append(one(r))
        if i%50==49:print('Computed',i+1,flush=True)
    out=pd.concat([df,pd.DataFrame(results)],axis=1)
    out.to_csv(OUT/(which+'_mc.csv'),index=False)
    print(out[['primary_rmsd_A','rnadvisor_rmsd_A','abs_rmsd_difference_A','barnaba_inf','mc_inf_all']].head().to_string(index=False))
    print('n =',len(out),'max rmsd diff',out.abs_rmsd_difference_A.max())
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','annotate','score'])
    p.add_argument('which',choices=['smoke','panel','all'])
    args=p.parse_args()
    if args.action=='annotate':annotate(args.which)
    elif args.action=='prepare':prep(matrix(args.which),args.which)
    elif args.action=='score':score(matrix(args.which),args.which)
