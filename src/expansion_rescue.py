"""Separate diagnostic runs for nonfinite and stationary OpenMM outcomes. Never replace originals."""
import os
os.environ.update(OPENMM_CPU_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import hashlib,sys,csv,json,random,time,math,traceback
from pathlib import Path
from coords import coords,write
import numpy as np
import openmm as mm
from openmm import app,unit as u
from scipy.spatial import cKDTree
out=Path('results/rescue')
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def load(path):
    with open(path) as f:return list(csv.DictReader(f))
def trials():
    for label in ('expanded','seed2'):
        base=Path('results',label)
        for prefix in ('','controls_'):
            p=base/(prefix+'run_log.csv')
            if not p.exists():continue
            for t in load(p):
                if t['stage'] in {'openmm','obc2'} and (t['status']=='failed' or float(t['rms_shift_A'])<.001):
                    yield t['id'],base/'data/models'/(t['id']+'.pdb'),t['stage'],t['status'],label
    for stage in ['openmm','openmm_obc','openmm_obc_check','openmm_extension']:
        for t in load(Path('results',stage+'_runs.csv')):
            if t['status']=='failed' or float(t['rms_shift_A'])<.001:
                mid=t.get('id') or t['model_id']
                yield mid,Path('data/models',mid+'.pdb'),'obc2' if 'obc' in stage else 'openmm',t['status'],'challenge'
    for t in load(Path('results/archivevac/paired.csv')):
        if float(t['rms_shift_A'])<.001:yield t['id'],Path('data/models',t['id']+'.pdb'),'openmm','ok','archive'
def test(mid,src,stage,status,pool,setting):
    ident=mid+'__'+stage+'__'+setting
    log=out/'records'/(ident+'.json');dest=out/'models'/(ident+'.pdb')
    if log.exists():
        r=json.loads(log.read_text())
        assert r['input_sha256']==sha(src) and r['source']==sha(Path(__file__))
        return r
    start=time.monotonic()
    seed=4817 if setting=='alternate_H_seed' else 120126
    fp='Reference' if setting=='double' else 'CPU'
    row=dict(id=mid,trial=ident,input_file=str(src),pool=pool,stage=stage,original=status,setting=setting,seed=seed,
             platform=fp,openmm=mm.version.version,source=sha(Path(__file__)),input_sha256=sha(src),status='failed')
    try:
        part='read'
        random.seed(seed);np.random.seed(seed)
        p=app.PDBFile(str(src));m=app.Modeller(p.topology,p.positions)
        ff=app.ForceField('amber14/RNA.OL3.xml')
        platform=mm.Platform.getPlatformByName(fp)
        seq,keys,xyz=coords(src)
        row['min_heavy_A']=float(cKDTree(xyz).query(xyz,k=2)[0][:,1].min())
        part='hydrogen_placement'
        m.addHydrogens(ff,platform=platform)
        arr=m.positions.value_in_unit(u.angstrom)
        loc=np.array([[a.x,a.y,a.z] for a in arr])
        row['finite_after_hydrogens']=bool(np.isfinite(loc).all())
        if not row['finite_after_hydrogens']:raise ValueError('Nonfinite after adding hydrogens')
        row['min_atom_A']=float(cKDTree(loc).query(loc,k=2)[0][:,1].min())
        part='build'
        extra={}
        if stage=='obc2':
            ff=app.ForceField('amber14/RNA.OL3.xml','implicit/obc2.xml')
            extra=dict(soluteDielectric=1.0,solventDielectric=78.5)
        system=ff.createSystem(m.topology,nonbondedMethod=app.NoCutoff,constraints=None,removeCMMotion=False,**extra)
        restr=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
        restr.addGlobalParameter('k',1000.)
        for a in ('x0','y0','z0'):restr.addPerParticleParameter(a)
        idx={(a.residue.index,a.name):a.index for a in m.topology.atoms() if a.element!=app.element.hydrogen}
        assert set(idx)==set(keys)
        ix=[idx[k] for k in keys]
        for i,q in zip(ix,xyz):restr.addParticle(i,q/10.)
        system.addForce(restr)
        integrator=mm.VerletIntegrator(.001)
        ctx=mm.Context(system,integrator,platform,{'Threads':'1','DeterministicForces':'true'} if fp=='CPU' else {})
        ctx.setPositions(m.positions)
        def monitor(side):
            state=ctx.getState(getForces=True,getEnergy=True)
            energy=state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
            force=state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer)
            rms=float(np.sqrt((force**2).mean()))
            row['energy_'+side]=energy if math.isfinite(energy) else str(energy)
            row['force_rms_'+side]=rms if math.isfinite(rms) else str(rms)
            if not np.isfinite(energy) or not np.isfinite(rms):raise ValueError('Nonfinite energy or force')
            return energy
        part='initial_state';e0=monitor('initial')
        part='minimization';mm.LocalEnergyMinimizer.minimize(ctx,10.,100)
        part='final_state';e1=monitor('final')
        end=ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.angstrom)[ix]
        if not np.isfinite(end).all() or e1>e0+1e-4:raise ValueError('Nonfinite positions or energy increase')
        shift=np.linalg.norm(end-xyz,axis=1)
        atoms=[{} for _ in seq]
        for (i,a),point in zip(keys,end):atoms[i][a]=point
        write(dest,seq,atoms)
        rms=float(np.sqrt((shift**2).mean()))
        row.update(shift_A=rms,max_A=float(shift.max()),output_sha256=sha(dest),status='stationary' if rms<.001 else 'moved')
    except Exception as e:
        row.update(failure_at=part,exception=repr(e))
        if not isinstance(e,(mm.OpenMMException,ValueError)):raise
    row['seconds']=time.monotonic()-start
    log.write_text(json.dumps(row,indent=2,allow_nan=False)+'\n')
    return row
def main():
    for k in ('models','records'):(out/k).mkdir(exist_ok=True,parents=True)
    records=[]
    for args in trials():
        for setting in ('repeat','alternate_H_seed','double'):
            r=test(*args,setting)
            print(r['trial'],r['status'],r.get('failure_at',''),r.get('shift_A',''),flush=True)
            records.append(r)
    assert len(records)==len({r['trial'] for r in records})
    with open(out/'diagnostics.csv','w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        w.writeheader();w.writerows(records)
if __name__=='__main__':main()
