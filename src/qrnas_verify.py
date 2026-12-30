#!/usr/bin/env python3
"""Check both panels independently for exact atom identity, step count and repeatability.
Run 'python3 src/qrnas_verify.py' after the primary and sensitivity runs are done.
"""
from pathlib import Path
import math, json, statistics, csv, hashlib, re
from collections import Counter

ROOT=Path(__file__).resolve().parents[1]

def check(condition, message):
    if not condition:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def coords(path):
    atoms=[]
    xyz=[]
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            if line[12:16].strip().lstrip('0123456789').startswith(('H','D')):
                continue
            atoms.append(line[12:27])
            xyz.append(tuple(float(line[c:c+8]) for c in [30,38,46]))
    check(len(atoms)>0 and len(atoms)==len(set(atoms)), f'Empty or duplicate sites: {path}')
    check(all(math.isfinite(x) for v in xyz for x in v),f'Nonfinite coordinates: {path}')
    return atoms,xyz

def energies(path):
    return [float(s) for s in re.findall(r'Total energy = (\S+) kcal/mol',path.read_text())]

def median_range(xs):
    return {'min':min(xs),'median':statistics.median(xs),'max':max(xs)}

def verify(label,panel,nsteps):
    meta=ROOT/'results'/(label+'_runs.csv')
    with meta.open() as f:
        rows=list(csv.DictReader(f))
    ids=[s.strip() for s in (ROOT/'data'/panel).read_text().splitlines() if s.strip() and not s.startswith('#')]
    if label=='qrnas' and panel!='audit.txt':
        rows=[r for r in rows if r['model_id'] in set(ids)]
    check([r['model_id'] for r in rows]==ids,f'ID mismatch {meta}')
    check(len(ids)==len(set(ids)) and ids,f' Empty or duplicate IDs in {panel}')
    energies_increased, no_motion, warnings, caps=[],[],[],[]
    reconstructed=Counter()
    for r in rows:
        k=r['model_id']
        check(r['status']=='ok' and int(r['steps'])==nsteps,f'Failed or wrong step count for {k}')
        before=ROOT/'data/models'/(k+'.pdb')
        after=ROOT/'results'/label/(k+'.pdb')
        check(sha(before)==r['input_sha256'] and sha(after)==r['output_sha256'],f'File hash mismatch for {k}')
        a,x=coords(before)
        b,y=coords(after)
        check(a==b and len(a)==int(r['n_heavy']),f'Non-identical heavy atom sets for {k}')
        check(len({s[5:] for s in a})==int(r['n_residues']),f'Residue identity or count mismatch for {k}')
        rms=math.sqrt(sum(math.dist(u,v)**2 for u,v in zip(x,y))/len(x))
        check(abs(rms-float(r['rms_shift_A']))<1e-6,f'Inconsistent displacement for {k}')
        e=energies(ROOT/'work/qrnas'/label/(k+'.log'))
        check(len(e)==nsteps and all(math.isfinite(v) for v in e),f'Invalid trajectory for {k}')
        check(e[0]==float(r['energy_step1']) and e[-1]==float(r['energy_last']),f'Wrong energy series for {k}')
        if nsteps==100:
            first=energies(ROOT/'work/qrnas/qrnas'/(k+'.log'))
            check(first==e[:50],f'Sensitivity run diverged before 50 steps for {k}')
        if e[-1]>e[0]: energies_increased.append(k)
        if rms==0: no_motion.append(k)
        if int(r['n_model_warnings']): warnings.append(k)
        if int(r['added_op3']): caps.append(k)
        if r['added_heavy_names']: reconstructed.update([r['added_heavy_names']])
    secs=[float(r['seconds']) for r in rows]
    return dict(models=len(rows),total_residues=sum(int(r['n_residues']) for r in rows),
                total_heavy_atoms=sum(int(r['n_heavy']) for r in rows),
                exact_match_count=len(rows),seconds=median_range(secs),summed_single_model_seconds=round(sum(secs),5),
                rms_shift_A=median_range([float(r['rms_shift_A']) for r in rows]),
                max_atom_shift_A=median_range([float(r['max_shift_A']) for r in rows]),
                inputs_with_5p=sum(int(r['input_5p']) for r in rows),
                newly_added_5p=sum(int(r['added_5p']) for r in rows),added_op3=len(caps),
                temporarily_added_heavy_atoms_by_model=dict(reconstructed),
                warnings_model_ids=warnings,no_movement_ids=no_motion,energy_increased_ids=energies_increased)

if __name__=='__main__':
    data={'primary':verify('qrnas','panel.txt',50),'sensitivity':verify('qrnas100','sensitivity.txt',100)}
    if (ROOT/'results/qrnas_modern_runs.csv').exists():
        data.update(extension=verify('qrnas','extension.txt',50),
                    full_public=verify('qrnas','audit.txt',50),
                    modern=verify('qrnas_modern','modern.txt',50))
    out=json.dumps(data,indent=2)+'\n'
    (ROOT/'results/qrnas_verification.json').write_text(out)
    print(out)
