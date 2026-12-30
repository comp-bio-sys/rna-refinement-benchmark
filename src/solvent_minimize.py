"""Exploratory OBC2 sensitivity. Keep vacuum hydrogen assignment and change only minimization solvation."""
import os
os.environ.update(OPENMM_CPU_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import csv,sys,hashlib,time,random,json
from concurrent.futures import ProcessPoolExecutor
from coords import *
import openmm as mm
from openmm import app,unit as u
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def one(args):
 mid,mode,seed=args
 src=Path('data/models',mid+'.pdb');dest=Path('results',mode,mid+'.pdb')
 log=Path('work',mode,mid+'.json');start=time.perf_counter()
 if log.exists() and dest.exists():
  row=json.loads(log.read_text())
  if row['input_sha256']==sha(src) and row['output_sha256']==sha(dest) and row['script_sha256']==sha(Path(__file__)):return row
 row=dict(id=mid,status='ok',seed=seed,input_sha256=sha(src),script_sha256=sha(Path(__file__)),openmm=mm.version.version)
 try:
  random.seed(seed);np.random.seed(seed)
  p=app.PDBFile(str(src));m=app.Modeller(p.topology,p.positions)
  ff=app.ForceField('amber14/RNA.OL3.xml')
  cpu=mm.Platform.getPlatformByName('CPU')
  m.addHydrogens(ff,platform=cpu)
  ff=app.ForceField('amber14/RNA.OL3.xml','implicit/obc2.xml')
  system=ff.createSystem(m.topology,nonbondedMethod=app.NoCutoff,constraints=None,removeCMMotion=False,soluteDielectric=1.0,solventDielectric=78.5)
  restr=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
  restr.addGlobalParameter('k',1000.)
  for a in ('x0','y0','z0'):restr.addPerParticleParameter(a)
  seq,keys,xyz=coords(src)
  indices={(a.residue.index,a.name):a.index for a in m.topology.atoms() if a.element!=app.element.hydrogen}
  assert set(indices)==set(keys)
  ix=[indices[k] for k in keys]
  for i,q in zip(ix,xyz):restr.addParticle(i,q/10.)
  system.addForce(restr)
  integrator=mm.VerletIntegrator(.001)
  ctx=mm.Context(system,integrator,cpu,{'Threads':'1','DeterministicForces':'true'})
  ctx.setPositions(m.positions)
  energy=lambda:ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
  e0=energy()
  mm.LocalEnergyMinimizer.minimize(ctx,10.,100)
  e1=energy()
  end=ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.angstrom)[ix]
  if not np.isfinite(end).all() or not np.isfinite([e0,e1]).all() or e1>e0+1e-4:raise ValueError((e0,e1))
  delta=np.linalg.norm(end-xyz,axis=1)
  atoms=[{} for _ in seq]
  for (i,a),point in zip(keys,end):atoms[i][a]=point
  tmp=dest.with_suffix('.tmp');write(tmp,seq,atoms);tmp.replace(dest)
  row.update(energy_start_kJmol=e0,energy_end_kJmol=e1,rms_shift_A=float(np.sqrt((delta**2).mean())),max_shift_A=float(delta.max()),n_heavy=len(ix),output_sha256=sha(dest))
 except Exception as e:row.update(status='failed',error=repr(e))
 row['seconds']=round(time.perf_counter()-start,5);log.write_text(json.dumps(row));return row
if __name__=='__main__':
 mode=sys.argv[1];names=Path('data/'+sys.argv[2]+'.txt').read_text().split();seed=4817 if mode=='openmm_seed' else 120126
 for dr in ('results','work'):Path(dr,mode).mkdir(parents=True,exist_ok=True)
 with ProcessPoolExecutor(max_workers=int(sys.argv[3])) as pool:
  rows=[]
  for r in pool.map(one,[(x,mode,seed) for x in names]):
   rows.append(r);print(len(rows),r['id'],r['status'],r['seconds'],r.get('error',''),flush=True)
 with open('results/'+mode+'_runs.csv','w') as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)));w.writeheader();w.writerows(rows)
 if any(r['status']!='ok' for r in rows):sys.exit(1)
