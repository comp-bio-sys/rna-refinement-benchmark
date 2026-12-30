#!/usr/bin/env python3
"""MolProbity validation of normalized single-conformer RNA with CCTBX + Reduce/Probe."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, os, re, subprocess, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

ROOT=Path(__file__).resolve().parents[1]
TOOLS=ROOT/'tools/validation'
RESULTS=ROOT/'results/validation'
WORK=ROOT/'work/validation'
VERSION='molprobity_rna_v2'
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var]='1'
os.environ.update(MMTBX_CCP4_MONOMER_LIB=str(TOOLS/'monomers'),CCP4=str(TOOLS),
                  REDUCE_HET_DICT=os.devnull,PATH=str(TOOLS/'bin')+os.pathsep+os.environ['PATH'])
from mmtbx.validation import clashscore, rna_validate
from mmtbx.monomer_library import server, pdb_interpretation
import iotbx.pdb, libtbx.load_env
# The PyPI wheel does not bundle the two Duke binaries. Register local builds.
for mod in ('reduce','probe'):
    libtbx.env.module_dist_paths[mod]=str(TOOLS/mod)
srv=ener=None
def init():
    global srv,ener
    srv=server.server()
    ener=server.ener_lib()

def run_reduce(h,full_dict=False):
    # No trim step needed. Input is checked for H, D and HETATM.
    cmd=[str(TOOLS/'bin/molprobity.reduce'),'-oh','-his','-flip','-keep','-allalt','-limit120','-pen9999','-']
    env=os.environ.copy()
    # Canonical RNA ATOM records use built-in templates. Skip the unused HET dictionary.
    if full_dict: env['REDUCE_HET_DICT']=str(TOOLS/'reduce/reduce_wwPDB_het_dict.txt')
    result=subprocess.run(cmd,input=h.as_pdb_string(),text=True,capture_output=True,check=True,timeout=200,env=env)
    if 'USER  MOD reduce' not in result.stdout: raise ValueError('Reduce did not generate hydrogenation metadata')
    return result

def key(x): return (x.chain_id.strip(),int(x.resseq))
def atomkey(x): return (*key(x),x.name.strip())
def pct(k,n): return k*100/n if n else None

def measure(pdb,mid,verify=False):
    t=time.perf_counter()
    h=iotbx.pdb.input(source_info=mid,lines=pdb.read_text()).construct_hierarchy()
    if len(h.models())!=1: raise ValueError('expected one model')
    n_hvy=h.atoms().size()
    if not n_hvy: raise ValueError('empty model')
    if any(a.hetero or a.element.strip() in ('H','D') or a.occ < .02 for a in h.atoms()):
        raise ValueError('expected non-HET, non-hydrogen atoms at occupancy >=0.02')
    rd={}
    for chain in h.chains():
        for rg in chain.residue_groups():
            if len(rg.atom_groups())!=1 or rg.icode.strip(): raise ValueError('normalize alternate locations and insertion codes')
            ag=rg.atom_groups()[0]
            base=ag.resname.strip()
            if base not in ('A','C','G','U'): raise ValueError('nonstandard '+base)
            k=(chain.id.strip(),int(rg.resseq))
            if k in rd: raise ValueError('duplicate residue')
            rd[k]=dict(id=mid,chain=k[0],resseq=k[1],base=base,clash_n=0,clash_05_n=0,
                       bond_n=0,bond_out=0,angle_n=0,angle_out=0,pucker_out=None,suite_out=None,
                       suite_class=None,delta=None,epsilon=None,p_perp=None,suiteness=None)
    # Sorted heavy-atom identities give identical numeric keys across matched models,
    # even if the PDB serializer changes atom order. Codes are 1-based.
    ids=sorted((a.parent().parent().parent().id.strip(),int(a.parent().parent().resseq),
                a.parent().resname.strip(),a.name.strip()) for a in h.atoms())
    atom_index={(c,i,a):idx for idx,(c,i,base,a) in enumerate(ids,1)}
    if len(atom_index)!=n_hvy or n_hvy>=65536: raise ValueError('invalid atom identity map')
    common={'atom_map_sha256':hashlib.sha256(json.dumps(ids).encode()).hexdigest()}
    raw=run_reduce(h)
    hp=iotbx.pdb.input(source_info=mid+' + H',lines=raw.stdout).construct_hierarchy()
    if hp.atoms().size()<=n_hvy: raise ValueError('no hydrogens added')
    if verify and raw.stdout != run_reduce(h,full_dict=True).stdout:
        raise ValueError('heterogen dictionary changed a canonical RNA')
    cs=clashscore.clashscore(pdb_hierarchy=hp,keep_hydrogens=True,fast=False,condensed_probe=True,
                             nuclear=False,do_flips=False)
    m=cs.probe_clashscore_manager
    if not (len(cs.results)==m.n_clashes and m.n_atoms==hp.atoms().size()):
        raise ValueError(f'Probe atom or clash discrepancy: {len(cs.results)}, {m.n_clashes}, {m.n_atoms}, {hp.atoms().size()}')
    if verify:
        uncondensed=clashscore.clashscore(pdb_hierarchy=hp,keep_hydrogens=True)
        if uncondensed.clashscore!=cs.clashscore: raise ValueError('condensed Probe differs from non-condensed')
    events=[]
    n05=0
    for clash in cs.results:
        strong=int(clash.overlap<=-.5)
        n05+=strong
        for k in {key(x) for x in clash.atoms_info}:
            rd[k]['clash_n']+=1
            rd[k]['clash_05_n']+=strong
        events.append(['clash',[-clash.overlap],list(map(atomkey,clash.atoms_info))])
    row=dict(id=mid,clashscore=cs.clashscore,clashscore_05=n05*1000/m.n_atoms,n_clashes=m.n_clashes,
             n_clashes_05=n05,n_atoms=m.n_atoms,n_heavy=n_hvy,n_residues=len(rd),n_hydrogen=m.n_atoms-n_hvy,
             n_skipped_h=raw.stderr.count('SKIPPED H('))
    processed=pdb_interpretation.process(mon_lib_srv=srv,ener_lib=ener,pdb_hierarchy=h,
                                         substitute_non_crystallographic_unit_cell_if_necessary=True)
    grm=processed.geometry_restraints_manager(show_energies=False)
    v=rna_validate.rna_validation(pdb_hierarchy=processed.all_chain_proxies.pdb_hierarchy,
                                  geometry_restraints_manager=grm,outliers_only=False)
    for name,obj,anchor in [('bond',v.bonds,0),('angle',v.angles,1)]:
        row[name+'_n']=obj.n_total
        row[name+'_out']=obj.n_outliers
        if not obj.n_total: raise ValueError('zero restraints for '+name)
        codes=[]
        for x in obj.results:
            # Positive code = within tolerance, negative code = outlier.
            ind=[atom_index[atomkey(a)] for a in x.atoms_info]
            if ind[0]>ind[-1]: ind.reverse()
            code=(ind[0]<<16)+ind[1]
            if len(ind)==3: code=(code<<16)+ind[2]
            codes.append(-code if x.outlier else code)
            r=rd[key(x.atoms_info[anchor])]
            r[name+'_n']+=1
            r[name+'_out']+=int(x.outlier)
            if x.outlier: events.append([name,[x.score,x.sigma],list(map(atomkey,x.atoms_info))])
        if len(set(map(abs,codes)))!=obj.n_total: raise ValueError('duplicate geometry proxy')
        common[name]=codes
    for x in v.puckers.results:
        r=rd[key(x)]
        if x.is_delta_outlier is not None or x.is_epsilon_outlier is not None:
            r['pucker_out']=int(bool(x.outlier))
        r['delta']=x.delta_angle
        r['epsilon']=x.epsilon_angle
        r['p_perp']=x.Pperp_distance
    for x in v.suites.results:
        r=rd[key(x)]
        r['suite_class']=x.suite
        if x.suite!='__':
            r['suite_out']=int(x.suite=='!!')
            r['suiteness']=x.suiteness
    for name,obj in [('suite',v.suites),('pucker',v.puckers)]:
        row[name+'_n']=sum(x[name+'_out'] is not None for x in rd.values())
        row[name+'_out']=obj.n_outliers
        row[name+'_missing']=len(rd)-row[name+'_n']
    for name in ['bond','angle','suite','pucker']:
        assert row[name+'_out']==sum(x[name+'_out'] or 0 for x in rd.values())
        row[name+'_pct']=pct(row[name+'_out'],row[name+'_n'])
    row['validation_s']=round(time.perf_counter()-t,5)
    return dict(model=row,residues=list(rd.values()),events=events,common=common)

def single(job):
    pdb,mid,path,verify=job
    try:
        sha=hashlib.sha256(pdb.read_bytes()).hexdigest()
        if path.exists() and not verify:
            prev=json.loads(path.read_text())
            if prev.get('sha256')==sha and prev.get('version')==VERSION: return mid,'cached'
        bundle=measure(pdb,mid,verify)
        bundle.update(sha256=sha,version=VERSION)
        tmp=path.with_suffix('.tmp')
        tmp.write_text(json.dumps(bundle,separators=(',',':'),allow_nan=False))
        tmp.replace(path)
        return mid,'ok'
    except Exception:
        return mid,traceback.format_exc()

def export(jobs,label,errors):
    out=RESULTS/f'{label}.csv'
    residues=RESULTS/f'{label}_residues.csv.gz'
    events=RESULTS/f'{label}_events.jsonl.gz'
    with out.with_suffix('.csv.tmp').open('w',newline='') as fh, gzip.open(str(residues)+'.tmp','wt',newline='') as rh, gzip.open(str(events)+'.tmp','wt') as eh:
        w=rw=None
        for pdb,mid,path,verify in jobs:
            if mid in errors or not path.exists(): continue
            bundle=json.loads(path.read_text())
            row=bundle['model']
            row['sha256']=bundle['sha256']
            if w is None:
                w=csv.DictWriter(fh,fieldnames=row.keys()); w.writeheader()
                rw=csv.DictWriter(rh,fieldnames=bundle['residues'][0].keys()); rw.writeheader()
            w.writerow(row)
            rw.writerows(bundle['residues'])
            eh.write(json.dumps({'id':mid,'events':bundle['events']},separators=(',',':'))+'\n')
    for f in [out,residues,events]: Path(str(f)+'.tmp').replace(f)
    (RESULTS/f'{label}_errors.json').write_text(json.dumps(errors,indent=2))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('label')
    parser.add_argument('--inputs',type=Path,help='directory of <id>.pdb models')
    parser.add_argument('--ids',type=Path,help='text file containing one id per line')
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--verify',action='store_true',help='check HET dictionary and condensed Probe equivalence')
    parser.add_argument('--available',action='store_true',help='only score models present at startup')
    parser.add_argument('--refresh',action='store_true',help='rebuild CSV from prior successful JSON cache only')
    args=parser.parse_args()
    label=args.label
    if not re.fullmatch('[a-zA-Z0-9_-]+',label): parser.error('bad label')
    inputs=args.inputs or ROOT/'data'/('models' if label=='before' else 'clean_'+label)
    ids=args.ids or ROOT/'data'/('audit.txt' if label=='before' else 'panel.txt')
    idlist=[i.strip() for i in ids.read_text().splitlines() if i.strip()]
    if len(set(idlist))!=len(idlist) or not all(re.fullmatch(r'[A-Za-z0-9_.-]+',m) for m in idlist): parser.error('invalid model identifiers')
    cache=WORK/label
    cache.mkdir(parents=True,exist_ok=True)
    RESULTS.mkdir(parents=True,exist_ok=True)
    jobs=[(inputs/(mid+'.pdb'),mid,cache/(mid+'.json'),args.verify) for mid in idlist]
    if args.available: jobs=[j for j in jobs if j[0].is_file()]
    if not jobs: parser.error('no available models')
    errors={}
    if not args.refresh:
        t=time.perf_counter()
        with ProcessPoolExecutor(max_workers=args.workers,initializer=init) as p:
            jobs_by_future={p.submit(single,j):j for j in jobs}
            for i,future in enumerate(as_completed(jobs_by_future),1):
                mid,status=future.result()
                if status not in ('ok','cached'):
                    errors[mid]=status
                    print('ERROR',mid,status[-400:],flush=True)
                if i%50==0 or i==len(jobs):
                    print(label,i,len(jobs),'failed',len(errors),'sec',round(time.perf_counter()-t,2),flush=True)
    export(jobs,label,errors)
    if errors: raise SystemExit(1)
if __name__=='__main__': main()
