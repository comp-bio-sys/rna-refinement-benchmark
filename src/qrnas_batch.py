#!/usr/bin/env python3
"""Paired QRNAS refinement with fixed atom sets. Python 3.9+, standard library.

From the project directory, after running src/qrnas_build.sh:
    python3 src/qrnas_batch.py --limit 3
    python3 src/qrnas_batch.py --limit 50
    python3 src/qrnas_batch.py
    python3 src/qrnas_batch.py --steps 100 --panel data/sensitivity.txt
Each run reuses only completed models matching its input, configuration, executable
and mapping code. Per-model outputs are written atomically. No reference coordinates
are read by the refinement code. Raw QRNAS output is retained, including H atoms.
"""
import argparse, csv, hashlib, io, json, math, os, re, subprocess, time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / 'tools/qrnas/QRNA-native'
FORCEFIELD = ROOT / 'tools/qrnas/forcefield'
FIELDS = ('model_id status seconds steps n_residues n_heavy n_rebuilt_heavy '
          'added_heavy_names input_5p added_5p added_op3 n_built_bp n_hbonds '
          'n_model_warnings energy_step1 energy_last rms_shift_A max_shift_A '
          'input_sha256 output_sha256 config_sha256 binary_sha256 runner_sha256 error').split()

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def atomic(path, content):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(content, encoding='utf-8')
    tmp.replace(path)

def configuration(steps, electr, maxstep, minstep):
    return (f'NSTEPS {steps}\nWRITEFREQ {steps}\nVERBOSE 1\nTRAJECTORY 0\n'
            f'NUMTHREADS 1\nMAXSTEP {maxstep:.9g}\nMINSTEP {minstep:.9g}\n'
            f'ELECTR {electr}\nUSEBORN 0\nCUTOFF 12\nVDW 1\nHBONDS 1\n'
            'SSDETECT 1\nSSCONSTR 1\nBLOWGUARD 1\nPOSRESTRAINTS 0\n')

def heavy_atoms(path):
    """Preserve PDB encounter order, with explicitly canonicalized phosphate aliases."""
    atoms = {}
    for line in path.read_text().splitlines():
        if line[:6] not in ('ATOM  ', 'HETATM'):
            continue
        atom = line[12:16].strip().replace('*', "'")
        if atom.lstrip('0123456789').startswith(('H','D')):
            continue
        atom = {'O1P':'OP1','O2P':'OP2','O3P':'OP3'}.get(atom,atom)
        if line[16] != ' ':
            raise ValueError(f'Unresolved alternate site {line[12:27]}')
        res = (line[21], int(line[22:26]), line[26], line[17:20].strip())
        key = (res, atom)
        if key in atoms:
            raise ValueError(f'Duplicate heavy atom {key}')
        xyz = tuple(float(line[i:i+8]) for i in (30,38,46))
        if not all(map(math.isfinite, xyz)):
            raise ValueError(f'Non-finite coordinate {key}')
        atoms[key] = (line,xyz)
    if not atoms:
        raise ValueError('Empty coordinate set')
    return atoms

def match_atoms(before, raw, row):
    """Export one-to-one mapped input heavy atoms only, with unchanged PDB identifiers."""
    residues = list(dict.fromkeys(r for r,a in before))
    out_res = list(dict.fromkeys(r for r,a in raw))
    if residues != out_res:
        raise ValueError(f'QRNAS altered residue identity/order: {len(residues)} vs {len(out_res)}')
    missing = before.keys()-raw.keys()
    if missing:
        raise ValueError(f'{len(missing)} heavy atom(s) lost, including {sorted(missing)[:3]}')
    extra = raw.keys()-before.keys()
    first = residues[0]
    shifts, lines = [], []
    for key, (line,xyz) in before.items():
        new, xyz_new = raw[key]
        shifts.append(math.dist(xyz,xyz_new))
        lines.append(line[:30] + new[30:54] + line[54:])
    row.update(n_residues=len(residues),n_heavy=len(before),n_rebuilt_heavy=len(extra),
               added_heavy_names=' '.join(f'{k}={v}' for k,v in sorted(Counter(a for r,a in extra).items())),
               input_5p=int((first,'P') in before), added_5p=int((first,'P') in extra),
               added_op3=int((first,'OP3') in extra),
               rms_shift_A=round(math.sqrt(sum(x*x for x in shifts)/len(shifts)),6),
               max_shift_A=round(max(shifts),6))
    return '\n'.join(lines+['TER','END',''])

def check_log(log, steps, row):
    """QRNAS can exit successfully after an error, so check the output and log."""
    text = log.read_text(errors='replace')
    errors = [x for x in text.splitlines() if re.search(r'\b(?:error:|failed!|NaNs encountered)',x,re.I)]
    if errors:
        raise ValueError('QRNAS log: ' + errors[0])
    pairs = re.findall(r'Performing minimization step: (\d+)\. Total energy = (\S+) kcal/mol', text)
    if [int(a) for a,b in pairs] != list(range(1,steps+1)) or '...Done.' not in text:
        raise ValueError('Output write or minimization step sequence incomplete')
    if not all(math.isfinite(float(b)) for _,b in pairs):
        raise ValueError('Non-finite QRNAS energy')
    def count(label):
        return int(re.search(re.escape(label)+r'\s*(\d+)',text)[1])
    if count('Number of molecules (chains) read:') != 1:
        raise ValueError('Expected a single RNA chain in QRNAS')
    # The release prints force-field dictionary warnings even on its own example.
    warnings = [x for x in text.splitlines() if 'warning:' in x.lower() and not x.startswith('Internal Warning: unknown atom')]
    row.update(energy_step1=float(pairs[0][1]),energy_last=float(pairs[-1][1]),
               n_built_bp=count('Number of base pairs built:'),n_hbonds=count('Number of H-bonds built:'),
               n_model_warnings=len(warnings))

def run_one(model, args, folder, export, cfg, provenance):
    infile = args.inputs/(model+'.pdb')
    out = export/(model+'.pdb')
    meta = folder/(model+'.json')
    log = folder/(model+'.log')
    raw = folder/(model+'.raw.pdb')
    row = dict(model_id=model,steps=args.steps,status='failure',**provenance)
    try:
        row['input_sha256'] = digest(infile)
        if meta.exists() and out.exists() and log.exists() and raw.exists() and not args.force:
            old = json.loads(meta.read_text())
            if old['status']=='ok' and old['output_sha256']==digest(out) and all(
                    old.get(k)==v for k,v in row.items() if k!='status'):
                return old
        before = heavy_atoms(infile)
        if len(set(r[0] for r,a in before)) != 1:
            raise ValueError('Multiple chain IDs in the input')
        env = dict(os.environ, QRNAS_FF_DIR=str(FORCEFIELD), OMP_NUM_THREADS='1', LC_ALL='C')
        with log.open('wb') as f:
            start = time.perf_counter()
            try:
                subprocess.run([BIN,'-c',cfg,'-i',infile,'-o',raw],stdout=f,stderr=subprocess.STDOUT,
                               env=env,cwd=folder,check=True,timeout=args.timeout)
            finally:
                row['seconds'] = round(time.perf_counter()-start,5)
        check_log(log,args.steps,row)
        content = match_atoms(before,heavy_atoms(raw),row)
        atomic(out,content)
        row.update(status='ok',output_sha256=digest(out))
    except Exception as exc:
        row['error'] = str(exc)
    atomic(meta,json.dumps(row,indent=2,sort_keys=True)+'\n')
    return row

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,default=ROOT/'data/models')
    parser.add_argument('--panel',type=Path,default=ROOT/'data/panel.txt')
    parser.add_argument('--steps',type=int,default=50)
    parser.add_argument('--name',help='Alternative output label beginning with qrnas')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--limit',type=int)
    parser.add_argument('--electr',type=int,choices=(0,1),default=0)
    parser.add_argument('--maxstep',type=float,default=0.02)
    parser.add_argument('--minstep',type=float,default=0.00001)
    parser.add_argument('--timeout',type=int,default=300)
    parser.add_argument('--force',action='store_true')
    args=parser.parse_args()
    args.inputs=args.inputs.resolve()
    if not BIN.is_file():
        parser.error('Build the native executable first with src/qrnas_build.sh')
    if not (0 < args.minstep < args.maxstep and args.steps > 0 and args.workers > 0):
        parser.error('Invalid minimization settings')
    label = args.name or ('qrnas' if args.steps==50 else f'qrnas{args.steps}')
    if not re.fullmatch(r'qrnas[\w.-]*',label):
        parser.error('Invalid label')
    if not args.name and (args.electr,args.maxstep,args.minstep)!=(0,0.02,0.00001):
        parser.error('Please specify a separate --name for changed line-search or electrostatic settings')
    ids = [s.strip() for s in args.panel.read_text().splitlines() if s.strip() and not s.startswith('#')][:args.limit]
    if not ids or len(ids)!=len(set(ids)) or not all(re.fullmatch(r'[\w.\-+]+',s) for s in ids):
        parser.error('Panel must contain unique valid model IDs')
    folder = ROOT/'work/qrnas'/label
    export = ROOT/'results'/label
    for d in (folder,export):
        d.mkdir(exist_ok=True,parents=True)
    cfg = folder/'protocol.cfg'
    atomic(cfg,configuration(args.steps,args.electr,args.maxstep,args.minstep))
    provenance = dict(binary_sha256=digest(BIN),config_sha256=digest(cfg),runner_sha256=digest(Path(__file__)))
    rows = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(run_one,m,args,folder,export,cfg,provenance) for m in ids]
        for j in as_completed(jobs):
            row=j.result()
            rows[row['model_id']]=row
            print(f"{label} {len(rows)}/{len(ids)} {row['model_id']} {row['status']} {row.get('seconds','')} s {row.get('error','')}",flush=True)
    buf=io.StringIO()
    writer=csv.DictWriter(buf,fieldnames=FIELDS,lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows[m] for m in ids)
    atomic(ROOT/'results'/(label+'_runs.csv'),buf.getvalue())
    failed = sum(r['status']!='ok' for r in rows.values())
    print(f'{len(ids)-failed} completed, {failed} failed.')
    return int(bool(failed))

if __name__=='__main__':
    raise SystemExit(main())
