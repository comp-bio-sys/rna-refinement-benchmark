#!/usr/bin/env python3
"""Read-only, offline checks for the fifth RNA release. Python 3.11+.

The only project import supplies paths and verifies the input lock. No analysis,
inference, external binaries, or third-party packages are loaded. Default mode
requires complete evidence. --partial is a preflight during ongoing generation.
--sums is an independent mode checking only the root SHA256SUMS manifest.
"""
import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path
from statistics import fmean, median

from study5 import ROOT, PRIOR, layout

R = ROOT / 'results'
O = R / 'review5'
EPS = 1e-12
PRIMARY = {'8HZE', '9HRF', '9EBV', '12CI'}
NEW = PRIMARY | {'9M6B'}
SEEDS = ('1', '2')
PREDICTORS = ('full', 'portable')
PROTOCOLS = ('qrnas', 'openmm', 'qrnas_std', 'obc2')
GEOMETRY = ('bond', 'angle', 'suite', 'pucker')
CORE = ('lddt', 'lddt_far', 'lddt_noOP', 'rmsd', 'inf', 'clashscore', 'clashscore_05', 'n_clashes')
DIRECTIONS = ('d_lddt', 'd_clashscore', 'd_n_clashes', 'd_angle')
NATIVE = ('ost_fixed', 'ost_symmetry', 'rnadvisor_lddt', 'rnadvisor_bb',
          'mc_inf_all', 'primary_lddt', 'rnadvisor_rmsd_A', 'primary_rmsd_A')
ASSETS = {'boltz2_conf.ckpt': '090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1',
          'mols.tar': '39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7'}
CONFIG = {'qrnas': '6b943cb891613b69ac1bce267db78404596a8d075b0cb43c6a341fe636848d5d',
          'qrnas_std': '7ec1b7e2b7058a06d7f7e2b5f69b3574d3bbf6a4dcd7780d5ac2d03241e22cc2'}


def require(ok, *detail):
    if not ok:
        raise ValueError(' '.join(map(str, detail)))


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def sums():
    seen = set()
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        m = re.fullmatch(r'([a-fA-F0-9]{64}) [ *](.+)', line)
        require(m, 'Malformed checksum record', line)
        filename = Path(m[2])
        f = (ROOT / filename).resolve()
        require(not filename.is_absolute() and '..' not in filename.parts and f.is_relative_to(ROOT)
                and f not in seen and f.is_file(), 'Invalid or duplicate checksum path', filename)
        require(digest(f) == m[1].lower(), 'Checksum mismatch', filename)
        seen.add(f)
    require(seen, 'Empty SHA256SUMS')
    print('SHA256SUMS verified for', len(seen), 'files')


def read(path):
    with path.open(newline='') as f:
        t = csv.DictReader(f)
        require(t.fieldnames and len(set(t.fieldnames)) == len(t.fieldnames), 'Invalid header', path)
        for row in t:
            require(None not in row and None not in row.values(), 'Malformed row', path, t.line_num)
            yield row


def index(path, *keys):
    out = {}
    for row in read(path):
        k = tuple(row[i] for i in keys)
        require(k not in out and all(k), 'Duplicate or empty key', path, k)
        out[k] = row
    return out


def coverage(actual, expected, label, partial=False):
    a, e = set(actual), set(expected)
    require(a <= e and (partial or a == e), label, 'unexpected', sorted(a-e)[:5], 'missing', sorted(e-a)[:5])


def num(v):
    if v in ('', None):
        return math.nan
    x = float(v)
    require(math.isfinite(x), 'Nonfinite reported value', v)
    return x


def check(row, **expected):
    for k, v in expected.items():
        w = row[k]
        if isinstance(v, bool):
            good = str(w) == str(v)
        elif isinstance(v, str):
            good = w == v
        elif v is None or math.isnan(v):
            good = w in (None, '')
        elif isinstance(v, int):
            good = num(w) == v
        else:
            good = math.isclose(num(w), v, abs_tol=2e-12, rel_tol=2e-12)
        require(good, {i: row[i] for i in ('series','id','cohort','code','group','seed','protocol','stage') if i in row},
                k, 'expected', v, 'found', repr(w))


def coordinates(path, sequence):
    """The deposited Chai ModelCIF uses a single whitespace-delimited atom loop."""
    out, tags = {}, []
    for line in path.read_text().splitlines():
        if line.startswith('_atom_site.'):
            tags.append(line.split('.')[1].strip())
        if not line.startswith(('ATOM ', 'HETATM')):
            continue
        if path.suffix == '.cif':
            row = dict(zip(tags, line.split(), strict=True))
            check(row, label_asym_id='A', pdbx_PDB_model_num='1')
            i, b, atom = int(row['label_seq_id']), row['label_comp_id'], row['label_atom_id'].strip('"')
            xyz = tuple(float(row['Cartn_'+a]) for a in 'xyz')
        else:
            require(line[21] == 'A' and line[16] == line[26] == ' ', 'Unexpected chain or alternate site', path)
            i, b, atom = int(line[22:26]), line[17:20].strip(), line[12:16].strip()
            xyz = tuple(float(line[j:j+8]) for j in (30, 38, 46))
        require(1 <= i <= len(sequence) and sequence[i-1] == b and (i, atom) not in out
                and all(map(math.isfinite, xyz)), 'Bad residue, coordinates or duplicate atom', path, i, atom)
        out[i, atom] = xyz
    require(all((i, "C1'") in out for i in range(1, len(sequence)+1)), 'Missing residue', path)
    return out


def identity(c, group, seed):
    if group == 'portable':
        return f'XC_{c}_s{seed}'
    return f'XB_{c}_s{seed}_' + ('bf16' if group == 'mixed' else 'fp32')


def manifests(branch, partial):
    base, runs, out, seed, rows = layout(branch)
    mixed = branch == 'precision'
    codes = {r['code'] for r in rows}
    require(len(rows) == 5 and codes == (set(PRIOR) if mixed else NEW), 'Unexpected targets', branch)
    groups = ('mixed',) if mixed else PREDICTORS
    available = {}
    screen = index(out/'screening.csv', 'id') if (out/'screening.csv').exists() or not partial else {}
    coverage(screen, {(identity(c,g,seed),) for c,g in product(codes, groups)}, branch, partial)
    folder = runs/'boltz/predictions'
    for suffix in ('.pdb', '.json'):
        coverage({p.stem for p in folder.glob('*'+suffix)}, {identity(c,groups[0],seed) for c in codes},
                 (branch, suffix), partial)
    for r, group in product(rows, groups):
        c, seq = r['code'], r['sequence']
        mid = identity(c, group, seed)
        boltz = group != 'portable'
        prec = {'mixed':'bf16-mixed', 'full':'32-true', 'portable':'portable CPU'}[group]
        src = folder/(mid+'.pdb') if boltz else runs/f'chai/predictions/{c}.cif'
        sidecar = src.with_suffix('.json')
        row = screen.get((mid,))
        if partial and not sidecar.is_file():
            require(not row or row['status']=='not generated', 'Missing manifest', mid)
            continue
        require(r['selection']=='chosen' and len(seq)==int(r['length']) and set(seq)<=set('ACGU'), mid)
        info = json.loads(sidecar.read_text())
        raw = coordinates(src, seq)
        check(info, seed=seed, reference_id=c, output_sha256=digest(src))
        require(num(info['wall_seconds']) > 0, 'Invalid run time', mid)
        if boltz:
            y = runs/f'boltz/inputs/{c}.yaml'
            require(y.read_bytes() == (base/f'boltz/inputs/{c}.yaml').read_bytes() ==
                    f'version: 1\nsequences:\n  - rna:\n      id: A\n      sequence: {seq}\n'.encode(), 'Input', mid)
            check(info, id=mid, branch=branch, precision=prec, sequence=seq, model='Boltz-2', boltz='2.2.1',
                  device='cpu', threads=2, seed=seed, input_sha256=digest(y), atoms=len(raw), recycling_steps=3,
                  sampling_steps=200, diffusion_samples=1, step_scale=1.5, steering=False, msa_server=False,
                  entry_point_sha256=digest(ROOT/'src/boltz5.py'),
                  structure_api_sha256=digest(ROOT/'src/replicate_boltz_infer.py'))
            rec = info['input_record']
            require(info['asset_sha256']==ASSETS and info['cli']==['PROJECT/tools/local_boltz/venv/bin/python',
                    '-B','-u','PROJECT/src/replicate_boltz_infer.py','PROJECT/'+y.relative_to(ROOT).as_posix()]
                    and rec['id']==c and not rec['templates'] and len(rec['chains'])==1 and not rec['interfaces']
                    and not any(rec['inference_options'].values()) and rec['structure']['num_chains']==1,
                    'Unexpected assets, command or input record', mid)
            check(rec['chains'][0], chain_name='A', mol_type=2, msa_id=-1, num_residues=len(seq), valid=True)
            require('boltz==2.2.1' in (runs/'boltz/environment_full.txt').read_text().splitlines()
                    and 0 <= num(info['confidence']['confidence_score']) <= 1, 'Environment/confidence', mid)
        else:
            check(info, input_sequence=seq, cif_sha256=digest(src), chai_lab='0.6.1')
            check(info['options'], seed=seed, num_trunk_recycles=3, num_diffn_timesteps=200,
                  num_diffn_samples=1, use_templates_server=False, use_msa_server=False)
        available[mid] = group
        if partial and (not row or row['status']=='not generated'):
            continue
        check(row, reference_id=c, group=group, target='X_'+c, seed=seed, precision=prec, length=len(seq),
              method='Boltz-2' if boltz else 'Chai-1', origin='precision' if mixed else 'new',
              source=src.relative_to(ROOT).as_posix(), sha256=digest(src), inference_s=info['wall_seconds'])
        if row['status']=='excluded':
            require(row['reason'] and not row['normalized_sha256'], 'Undocumented exclusion', mid)
            continue
        model, ref = out/f'data/models/{mid}.pdb', out/f'data/references/X_{c}.pdb'
        check(row, status='eligible', reason='', normalized_sha256=digest(model),
              reference_sha256=digest(ref), broken_links=0)
        require(digest(ref)==r['reference_sha256']==digest(base/f'references/X_{c}.pdb'), 'Reference', mid)
        validation = out/f'validation/references/X_{c}.json'
        if validation.is_file() or not partial:
            check(json.loads(validation.read_text()),sha256=r['reference_sha256'])
        for a in ('P', 'OP1', 'OP2'):
            raw.pop((1,a), None)
        # CIF retains extra decimals for some near-zero values. Reproduce the PDB 8.3 conversion.
        raw = {k:tuple(round(v,3) for v in xyz) for k,xyz in raw.items()}
        require(raw == coordinates(model, seq) and raw.keys()==coordinates(ref, seq).keys(), 'Atom map', mid)
        links = [math.dist(raw[i,"O3'"],raw[i+1,'P']) for i in range(1,len(seq))]
        check(row, max_link_A=max(links))
        require(max(links)<=4, 'Unexpected broken link', mid)
    print(branch, 'verified prediction manifests', dict(Counter(available.values())))
    return available


def verify_state(out, row, state):
    mid, stage = row['id'], state['stage']
    f = out/('data/models' if stage=='before' else 'results/'+stage)/(mid+'.pdb')
    j = json.loads((out/'validation'/stage/(mid+'.json')).read_text())
    require(j['sha256']==digest(f)==state['sha256'], 'State hash mismatch', mid, stage)
    check(state, **j['model'])
    check(state, n_atoms=int(state['n_hydrogen'])+int(state['n_heavy']),
          clashscore=1000*int(state['n_clashes'])/int(state['n_atoms']))
    return j


def verify_geometry(pre, post, match):
    require(pre['common']['atom_map_sha256']==post['common']['atom_map_sha256'], 'Unequal restraint maps')
    for name in GEOMETRY:
        def flags(j):
            if name in ('bond','angle'):
                return {abs(v):v<0 for v in j['common'][name]}
            return {(r['chain'],r['resseq']):r[name+'_out'] for r in j['residues'] if r[name+'_out'] is not None}
        a, b = flags(pre), flags(post)
        common = set(a) & set(b)
        x, y = sum(a[i] for i in common), sum(b[i] for i in common)
        n = len(common)
        counts = dict(n=n, before_only=len(a)-n, after_only=len(b)-n, out_before=x, out_after=y,
                      pct_before=100*x/n if n else None, pct_after=100*y/n if n else None,
                      fixed=sum(a[i]>b[i] for i in common), introduced=sum(a[i]<b[i] for i in common))
        check(match, **{name+'_'+k:v for k,v in counts.items()})


def series(name, native, partial=False):
    """Construct independent attempt and paired records from the branch-level ledgers."""
    out = R/name
    new = name.startswith('run5')
    if partial and not (out/'screening.csv').is_file():
        return {}, {}
    screen = {k[0]:r for k,r in index(out/'screening.csv','id').items() if r['status']!='not generated'}
    attempts, pairs, states, validations = {}, {}, {}, {}
    for prefix, stages in (('', PROTOCOLS[:2]), ('controls_', PROTOCOLS[2:])):
        paths = [out/(prefix+x+'.csv') for x in ('run_log','states','paired','matched','conformers')]
        if partial and not all(f.is_file() for f in paths):
            continue
        log, table, paired, matched, conformers = [index(f,'id',*fields) for f,fields in zip(paths,
            [('stage',),('stage',),('protocol',),('protocol',),('protocol','conformer')])]
        plan = {(m,p) for m,r in screen.items() for p in stages if not (p=='obc2' and r['group']=='mixed')}
        eligible = {k for k in plan if screen[k[0]]['status']=='eligible'}
        coverage(log, eligible, (name,prefix,'runs'), partial)
        successful = {k for k,l in log.items() if l['status']=='ok'}
        coverage(paired, successful, (name,prefix,'paired'), partial)
        coverage(matched, paired, (name,prefix,'geometry'))
        coverage(table, successful | {(m,'before') for m,p in eligible}, (name,prefix,'states'), partial)
        coverage(conformers, {(m,p,str(i+1)) for m,p in paired for i in range(int(screen[m]['conformers']))},
                 (name,prefix,'conformers'))
        for k, state in table.items():
            m,p = k
            r = screen[m]
            check(state, target=r['target'], sha256=r['normalized_sha256'] if p=='before' else log[k]['output_sha256'])
            if k in states:
                require(state==states[k], 'Inconsistent baseline states', k)
            elif new:
                validations[k] = verify_state(out,r,state)
            states[k] = state
        for k in plan:
            m,p = k
            r = screen[m]
            a = dict(series=name,id=m,code=r['reference_id'],group=r['group'],seed=r['seed'],protocol=p,
                     prediction_sha256=r['sha256'],screen=r['status'],reason=r['reason'],reference=r['reference_sha256'],
                     inference_seconds=num(r['inference_s']), status='excluded',input_sha256='',output_sha256='',seconds=None,error='')
            attempts[k] = a
            if k not in eligible:
                require(r['status']=='excluded' and r['reason'], 'Missing exclusion', k)
                continue
            if partial and k not in log:
                continue
            l = log[k]
            check(l, input_sha256=r['normalized_sha256'])
            a.update(status=l['status'],input_sha256=l['input_sha256'],seconds=num(l['seconds']),
                     output_sha256=l['output_sha256'],error=l.get('error',''))
            if k not in successful:
                require(l['status']=='failed' and l['error'] and not l['output_sha256'], 'Invalid failure', k)
                continue
            if p in CONFIG:
                check(l, steps=50, config_sha256=CONFIG[p])
            else:
                check(l, seed=120126)
                require(num(l['energy_end_kJmol'])<=num(l['energy_start_kJmol'])+1e-4, 'Energy regression', k)
            if partial and k not in paired:
                continue
            pre, post, match = table[m,'before'], table[k], matched[k]
            if new:
                verify_geometry(validations[m,'before'],validations[k],match)
            pair = paired[k]
            check(pair, **{i:r[i] for i in ('reference_id','target','method','group','precision','seed','length','conformers')},
                  inference_s=num(r['inference_s']), refine_s=num(l['seconds']), rms_shift_A=num(l['rms_shift_A']))
            for key in CORE+GEOMETRY:
                if key in GEOMETRY:
                    v,w = (num(match[key+'_pct_'+s]) for s in ('before','after'))
                else:
                    v,w = num(pre[key]),num(post[key])
                check(pair, **{'b_'+key:v, 'a_'+key:w, 'd_'+key:w-v})
            fields = ('id','reference_id','target','method','group','precision','seed','protocol')
            d = {i:x if i in fields else num(x) for i,x in pair.items()}
            d.update(series=name,code=r['reference_id'],delta_H=int(post['n_hydrogen'])-int(pre['n_hydrogen']))
            cf = [conformers[m,p,str(i+1)] for i in range(int(r['conformers']))]
            for f in cf:
                check(f,delta=num(f['after'])-num(f['before']))
            deltas = [num(f['delta']) for f in cf]
            check(pair,d_lddt=deltas[0],ens_min=min(deltas),ens_max=max(deltas),ens_mean=fmean(deltas))
            d['_ensemble'] = deltas
            pairs[k] = d
    for filename, expected, keys in [('coordinate_replication',states,('id','stage')), ('rounding',pairs,('id','protocol'))]:
        path = out/(filename+'.csv')
        if partial and not path.is_file():
            continue
        rows = index(path,*keys)
        coverage(rows, expected, (name,filename), partial)
        for k,row in rows.items():
            s = expected[k]
            if filename=='coordinate_replication':
                check(row,input_sha256=s['sha256'],ref_sha256=screen[k[0]]['reference_sha256'],
                      contacts=int(s['n_contacts']), tests=4*int(s['n_contacts']), lddt=int(row['passed'])/int(row['tests']))
                check(s,**{v:num(row[v]) for v in ('lddt','lddt_far','lddt_adj','lddt_mid','lddt_noOP')})
                require(abs(num(row['rmsd_horn_A'])-num(s['rmsd']))<1e-6, 'Independent RMSD mismatch', k)
            else:
                check(row,draws=64,nominal=s['d_lddt'])
                require(sum(int(row[t]) for t in ('positive','negative','tied'))==64, 'Jitter counts', k)
                s.update({v:num(row[v]) for v in ('min_delta','max_delta','nominal')})
                for v in ('any_sign_change','any_reversal'):
                    require(row[v] in ('True','False'), 'Invalid rounding flag', k)
                    s[v] = row[v]=='True'
    path = R/native/'paired.csv'
    if path.is_file() or not partial:
        rn = index(path,'id','protocol')
        coverage(rn, {k for k in pairs if k[1] in PROTOCOLS[:2]}, native, partial)
        for k,d in pairs.items():
            for field in NATIVE:
                d['delta_'+field] = math.nan
            if k not in rn:
                continue
            z = rn[k]
            check(z,target=d['target'],group=d['group'],seed=d['seed'],delta_primary_lddt=d['d_lddt'],
                  delta_primary_rmsd_A=d['d_rmsd'])
            for field in NATIVE:
                diff = num(z['after_'+field])-num(z['before_'+field])
                check(z,**{'delta_'+field:diff})
                d['delta_'+field] = num(z['delta_'+field])
    print(name, 'checked', len(states), 'states and', len(pairs), 'successful pairs')
    return attempts, pairs


def levels(old):
    prev = set(PRIOR)
    strata = index(ROOT/'data/extension5/strata.csv','code')
    coverage(strata,{(c,) for c in NEW},'strata')
    for (c,), row in strata.items():
        check(row, primary=int(c in PRIMARY), conditional=int(c not in PRIMARY), strict_eligible=0)
    require(len(old)==10 and prev < old and old.isdisjoint(NEW), 'Wrong study populations')
    pooled = prev | PRIMARY
    sets = dict(prior5=prev, prior10=old, prior_flagged=old-prev, new4=PRIMARY, new5=NEW,
                conditional=NEW-PRIMARY, pooled9=pooled, pooled10=prev|NEW, all15=old|NEW,
                monomer_only=PRIMARY-{'8HZE'}, no_gdp=PRIMARY-{'9EBV'}, no_alt=PRIMARY-{'9HRF'},
                strict=set(), pooled_monomer=pooled-{'8HZE'}, no_scaffold12CI=PRIMARY-{'12CI'},
                no_scaffold12CI_or_dimer=PRIMARY-{'12CI','8HZE'}, no_dimer_or_GDP=PRIMARY-{'8HZE','9EBV'},
                no_scaffold_dimer_or_GDP=PRIMARY-{'8HZE','9EBV','12CI'})
    sets.update(pooled_transposed=pooled-{'9EBV'}, pooled_relaxed=pooled-{'23JZ','8HZE','9EBV'},
                no_documented_scaffolds=pooled-{'23JZ','12CI'}, no_predeposition=pooled-{'8ITS','8HZE'},
                combined_exclusions=pooled-{'8ITS','8HZE','9EBV','12CI','23JZ'})
    sets.update({'pooled9_minus_'+c:pooled-{c} for c in pooled})
    return sets


@lru_cache(None)
def interval(k,n):
    """Invert the binomial upper tail and use symmetry for the upper endpoint."""
    if not n:
        return None,None
    def low(y):
        if not y:
            return 0.
        a,b = 0.,1.
        for _ in range(60):
            p = (a+b)/2
            tail = sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(y,n+1))
            if tail<.025:
                a = p
            else:
                b = p
        return (a+b)/2
    return low(k),1-low(n-k)


def discordant(a,b):
    # Under the conditional null each of 2**(a+b) assignments has equal weight.
    return min(Fraction(1), Fraction(2*sum(math.comb(a+b,i) for i in range(min(a,b)+1)), 2**(a+b)))


def sign(x):
    return int(x>EPS)-int(x < -EPS)


def seed_counts(data, plan):
    def n(key, direction):
        return sum(sign(r[key])==direction for r in data)
    x = [r['d_lddt'] for r in data]
    return dict(planned=plan, observed=len(x), clash_down=n('d_clashscore',-1), raw_down=n('d_n_clashes',-1),
                angle_up=n('d_angle',1), lddt_gain=n('d_lddt',1), lddt_loss=n('d_lddt',-1),
                mean_change=fmean(x) if x else None, median_change=median(x) if x else None,
                rmsd_down=n('d_rmsd',-1))


def count_targets(data, plan):
    n = len(data)
    # Index the four cells first, then recover the two margins and their difference.
    table = Counter((r['d_clashscore'] < -EPS,r['d_lddt'] > EPS) for r in data)
    j,a,b,z = (table[i] for i in [(True,True),(True,False),(False,True),(False,False)])
    m = plan-n
    low,high = interval(a+j,n)
    lo,hi = interval(b+j,n)
    summary = dict(planned=plan,n=n,missing=m,clash_down=a+j,lddt_up=b+j,joint=j,clash_only=a,lddt_only=b,
                   neither=z,clash_low=low,clash_high=high,lddt_low=lo,lddt_high=hi,
                   gap_pp=100*(a-b)/n if n else None, gap_min_pp=100*(a-b-m)/plan if plan else None,
                   gap_max_pp=100*(a-b+m)/plan if plan else None,
                   conditional_pp=100*(j/(a+j)-b/(b+z)) if (a+j)*(b+z) else None)
    for k in DIRECTIONS:
        t = Counter((sign(r[k+'_s1']),sign(r[k+'_s2'])) for r in data)
        summary.update({k+'_both_up':t[1,1], k+'_both_down':t[-1,-1], k+'_reversal':t[1,-1]+t[-1,1],
                        k+'_with_tie':sum(v for pair,v in t.items() if 0 in pair)})
    for k in ('d_lddt','d_lddt_far','d_lddt_noOP','d_clashscore','d_n_clashes','d_angle','angle_mae_change',
              'd_bond','d_pucker','d_suite','d_inf','d_rmsd','rms_shift_A','d_historical','delta_mc_inf_all',
              'delta_ost_fixed','delta_ost_symmetry','delta_rnadvisor_lddt','delta_rnadvisor_bb','delta_rnadvisor_rmsd_A'):
        vals = [r[k] for r in data if k in r and math.isfinite(r[k])]
        t = Counter(map(sign,vals))
        stats = dict(n=len(vals),neg=t[-1],pos=t[1],ties=t[0],mean=fmean(vals) if vals else None,
                     median=median(vals) if vals else None)
        summary.update({k+'_'+key:v for key,v in stats.items()})
    for thr,tag in ((.001,'001'),(.005,'005')):
        summary['gain_'+tag] = sum(r['d_lddt'] > thr+EPS for r in data)
        summary['loss_'+tag] = sum(r['d_lddt'] < -thr-EPS for r in data)
    for suffix,label in [('min','min_gains_conformers'),('max','max_gains_conformers'),('mean','mean_conformer_gains')]:
        summary[label] = sum(r['ensemble_'+suffix]>EPS for r in data)
    for label in ('sign_changes','reversals'):
        summary['seed_jitter_'+label] = sum(r['any_jitter_'+label] for r in data)
    summary['normalization_only'] = sum(r['d_clashscore'] < -EPS and r['d_n_clashes'] >= -EPS for r in data)
    summary['historical_switch'] = sum((r['d_clashscore'] < -EPS)!=(r.get('d_historical',0) < -EPS) for r in data)
    return summary


def two_seed(d):
    rows = {}
    for c,g,p in {k[:3] for k in d}:
        if not all((c,g,p,s) in d for s in SEEDS):
            continue
        a,b = (d[c,g,p,s] for s in SEEDS)
        require(a['length']==b['length'] and a['conformers']==b['conformers'], 'Unequal seed references', c,g,p)
        means = {k:(a[k]+b[k])/2 for k in a if k.startswith(('b_','a_','d_','delta_')) or
                 k in ('angle_mae_before','angle_mae_after','angle_mae_change','rms_shift_A')}
        for k in DIRECTIONS:
            means[k+'_s1'],means[k+'_s2'] = a[k],b[k]
        ens = [(u+v)/2 for u,v in zip(a['_ensemble'],b['_ensemble'],strict=True)]
        means.update(length=a['length'],nseeds=2,conformers=len(ens),ensemble_min=min(ens),ensemble_max=max(ens),
                     ensemble_mean=fmean(ens),jitter_floor=(a['min_delta']+b['min_delta'])/2,
                     jitter_ceiling=(a['max_delta']+b['max_delta'])/2,
                     any_jitter_sign_changes=a['any_sign_change']+b['any_sign_change'],
                     any_jitter_reversals=a['any_reversal']+b['any_reversal'])
        rows[c,g,p] = means
    return rows


def verify_tests(folder, results):
    rows = index(folder/'primary_tests.csv','group')
    coverage(rows,[(g,) for g in PREDICTORS],'primary tests')
    adjusted = Fraction(0)
    for i,(p,g) in enumerate(sorted((discordant(z['clash_only'],z['lddt_only']),g) for g,z in results.items())):
        adjusted = max(adjusted,min(Fraction(1),(len(results)-i)*p))
        z = results[g]
        a,b = z['clash_only'],z['lddt_only']
        check(rows[g,],complete=z['n'],planned=4,clash_only=a,accuracy_only=b,discordant=a+b,gap_pp=z['gap_pp'],
              raw_p=float(p),holm_p=float(adjusted))
        require(Fraction(rows[g,]['raw_p'])==p and Fraction(rows[g,]['holm_p'])==adjusted,
                'Primary test does not match exact enumeration',g)
        print(g, 'new4 QRNAS discordance', (a,b), 'exact P', p, 'Holm P', adjusted)


def precision(folder,d):
    rows = index(folder/'precision_pairs.csv','protocol','code','seed')
    summaries = index(folder/'precision.csv','protocol','seed')
    coverage(rows, product(PROTOCOLS[:3],PRIOR,SEEDS),'precision pairs')
    coverage(summaries,product(PROTOCOLS[:3],(*SEEDS,'both')),'precision summaries')
    metrics = ('b_angle','a_angle','d_angle','angle_mae_before','angle_mae_after','angle_mae_change',
               'b_clashscore','a_clashscore','d_clashscore','b_lddt','a_lddt','d_lddt')
    for p in PROTOCOLS[:3]:
        contrasts,events = {},set()
        for c,s in product(PRIOR,SEEDS):
            m,f = (d.get((c,g,p,s)) for g in ('mixed','full'))
            ok = bool(m and f)
            event = ok and m['d_angle'] < -EPS and f['d_angle'] > EPS
            z = {}
            for k in metrics:
                z['full_'+k] = f[k] if ok else None
                z['mixed_'+k] = m[k] if ok else None
                z['difference_'+k] = m[k]-f[k] if ok else None
            check(rows[p,c,s],paired=ok,joint_direction=event,**z)
            if ok:
                contrasts[c,s] = z
            if event:
                events.add((c,s))
        for label in (*SEEDS,'both'):
            seeds = SEEDS if label=='both' else [label]
            have = [c for c in PRIOR if all((c,s) in contrasts for s in seeds)]
            hits = sum(all((c,s) in events for s in seeds) for c in have)
            lo,hi = interval(hits,len(have))
            meds = {k:median(fmean(contrasts[c,s][k] for s in seeds) for c in have) if have else None for k in z}
            check(summaries[p,label],planned=5,paired=len(have),events=hits,low=lo,high=hi,**meds)


def review(folder,attempts,pairs,sets):
    calls = index(folder/'attempts.csv','id','protocol')
    scores = index(folder/'by_seed.csv','id','protocol')
    coverage(calls,attempts,'attempts')
    coverage(scores,pairs,'by_seed')
    coverage(scores,{k for k,a in calls.items() if a['status']=='ok'},'successful attempts')
    d = {}
    for k,a in attempts.items():
        check(calls[k],**a)
        if k not in pairs:
            continue
        z = pairs[k].copy()
        # The historical evaluator and prior-run hashes have their own verifiers.
        # Here independently check their propagation through the target summaries.
        z['d_historical'] = num(scores[k]['d_historical'])
        check(scores[k],**{t:v for t,v in z.items() if not t.startswith('_')})
        idx = (a['code'],a['group'],a['protocol'],a['seed'])
        require(idx not in d and z['series']==a['series'] and z['code']==a['code'] and
                z['group']==a['group'] and z['seed']==a['seed'], 'Duplicate or mislinked pair', k)
        d[idx] = z
    averages = two_seed(d)
    targets = index(folder/'by_target.csv','code','group','protocol')
    coverage(targets,averages,'target means')
    for k,z in averages.items():
        check(targets[k],**z)
    cohorts = index(folder/'cohorts.csv','cohort','group','protocol')
    per_seed = index(folder/'seed_summaries.csv','cohort','group','protocol','seed')
    coverage(cohorts,product(sets,PREDICTORS,PROTOCOLS),'cohorts')
    coverage(per_seed,product(sets,PREDICTORS,PROTOCOLS,SEEDS),'seed summaries')
    tests = {}
    for (label,g,p),row in cohorts.items():
        codes = sets[label]
        x = [averages[c,g,p] for c in codes if (c,g,p) in averages]
        expected = count_targets(x,len(codes))
        check(row,**expected)
        if label=='new4' and p=='qrnas':
            tests[g] = expected
        for s in SEEDS:
            u = [d[c,g,p,s] for c in codes if (c,g,p,s) in d]
            check(per_seed[label,g,p,s],**seed_counts(u,len(codes)))
    verify_tests(folder,tests)
    precision(folder,d)
    print(len(calls),'attempts,',len(d),'successful pairs,',len(averages),'two-seed means,',len(cohorts),'cohort rows')
    return d


def mask_reference(ref, seq, baseline):
    """Count eligible reference contacts and independently score one baseline per copy.

    All reference coordinates lie on the integer milliangstrom grid. A strict
    threshold equality can arise only at integer distances on this grid.
    """
    filename = ROOT/ref['reference_path']
    require(digest(filename)==ref['sha256'], 'Reference copy mismatch', filename)
    xyz = coordinates(filename,seq)
    model = coordinates(baseline,seq)
    require(xyz.keys()==model.keys(), 'Reference copy sites', filename)
    n = len(seq)
    ends = {1,2,n-1,n}
    sites = {'8HZE':{1},'9HRF':{44},'9EBV':{1,80}}.get(ref['code'],set())
    omitted = dict(unchanged=set(),flagged_sites=sites,two_each_end=ends,joint=sites|ends)
    bits = {i:int(i in ends)+2*int(i in sites) for i in range(1,n+1)}
    counts,hits = [0]*4,[0]*4
    def grid(pt):
        return tuple(round(x*1000) for x in pt)
    points = [(k[0],grid(xyz[k]),grid(model[k])) for k in xyz]
    for j,(r,(x,y,z),u) in enumerate(points):
        for s,(a,b,c),v in points[:j]:
            if r==s or abs(x-a)>15000:
                continue
            dsq = (x-a)**2+(y-b)**2+(z-c)**2
            if dsq > 225000000:
                continue
            t = bits[r] | bits[s]
            counts[t] += 1
            error = abs(math.sqrt(dsq)-math.dist(u,v))
            hits[t] += (error<500)+(error<1000)+(error<2000)+(error<4000)
    out = {}
    for label,skip in omitted.items():
        valid = [i for i in range(4) if not i & {'unchanged':0,'flagged_sites':2,'two_each_end':1,'joint':3}[label]]
        n = sum(counts[i] for i in valid)
        out[label] = (' '.join(map(str,sorted(skip))),n,n/sum(counts),sum(hits[i] for i in valid)/(4*n))
    return out


def masks(folder,d):
    seqs = {r['code']:r['sequence'] for r in read(ROOT/'data/extension5/targets.csv')}
    copies = index(R/'select5/copies/instances.csv','code','copy_id')
    require(Counter(c for c,i in copies)==Counter({'8HZE':2,'9HRF':2,'9M6B':1,'9EBV':2,'12CI':2}), 'Copy counts')
    keys = ('code','copy','role','mask','predictor','protocol')
    pairs = index(folder/'mask_pairs.csv',*keys,'seed')
    targets = index(folder/'mask_targets.csv',*keys)
    spans = index(folder/'mask_spans.csv','code','predictor','protocol')
    grouped, summary, before = defaultdict(list),defaultdict(list),{}
    planned = set()
    for (c,i),ref in copies.items():
        data = [(k,v) for k,v in sorted(d.items()) if k[0]==c]
        if not data:
            continue
        first = data[0][1]
        baseline = R/first['series']/'data/models'/(first['id']+'.pdb')
        options = mask_reference(ref,seqs[c],baseline)
        for label,(omit,n,frac,score) in options.items():
            for (_,g,p,s),z in data:
                k = c,i,ref['role'],label,g,p
                planned.add(k+(s,))
                row = pairs[k+(s,)]
                b,a = num(row['before']),num(row['after'])
                require(0<=a<=1 and 0<=b<=1, 'Invalid masked lDDT',k,s)
                # Reconstruct integer threshold hits to avoid rounding-dependent signs.
                x,y = round(4*n*b),round(4*n*a)
                change = (y-x)/(4*n)
                check(row,id=z['id'],omitted=omit,contacts=n,retained=frac,before=x/(4*n),after=y/(4*n),delta=change)
                check(row,before=before.setdefault((i,label,z['id']),b))
                if first['id']==z['id']:
                    check(row,before=score)
                if label=='unchanged' and ref['role']=='locked':
                    check(row,before=z['b_lddt'],after=z['a_lddt'])
                grouped[k].append((change,frac))
    coverage(pairs,planned,'mask pairs')
    coverage(targets,{k for k,x in grouped.items() if len(x)==2},'mask means')
    for k,row in targets.items():
        c,i,role,label,g,p = k
        x,y = grouped[k]
        avg = (x[0]+y[0])/2
        check(row,seeds=2,mean_change=avg,retained=x[1])
        summary[c,g,p].append(avg)
    coverage(spans,summary,'mask ranges')
    for k,x in summary.items():
        check(spans[k],min=min(x),max=max(x),size=len(x),flip=min(x)<-EPS and max(x)>EPS)
    print(len(pairs),'masked pairs,',len(targets),'two-seed mask means and',len(spans),'ranges verified')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--sums',action='store_true',help='Only check root SHA256SUMS')
    mode.add_argument('--partial',action='store_true',help='Allow missing outputs during a preflight')
    args = parser.parse_args()
    if args.sums:
        return sums()
    require(__debug__, 'Enable assertions to verify the generation lock')
    old = {r['code'] for r in read(ROOT/'data/expansion/targets.csv')}
    sets = levels(old)
    for branch in ('precision','s1','s2'):
        manifests(branch,args.partial)
    # Derive the entire schedule without reading the aggregate attempt ledger.
    schedule = [('expanded','rnexpand',old,(*PREDICTORS,'mixed'),'1'),
                ('seed2','rnseed2',old,PREDICTORS,'2'),
                ('run5precision','rn5precision',set(PRIOR),('mixed',),'2'),
                ('run5s1','rn5s1',NEW,PREDICTORS,'1'), ('run5s2','rn5s2',NEW,PREDICTORS,'2')]
    attempts,pairs,expected = {},{},{}
    for name,native,codes,groups,s in schedule:
        partial = args.partial and name.startswith('run5')
        ledger,metrics = series(name,native,partial)
        plan = {(identity(c,g,s),p):(c,g,s) for c,g,p in product(codes,groups,PROTOCOLS)
                if g!='mixed' or p!='obc2'}
        coverage(ledger,plan,name+' schedule',partial)
        require(not set(expected).intersection(plan), 'Overlapping attempt identifiers',name)
        for k,r in ledger.items():
            require((r['code'],r['group'],r['seed'])==plan[k], 'Wrong schedule assignment',k)
        attempts.update(ledger)
        pairs.update(metrics)
        expected.update(plan)
    require(len(expected)==285 and len({m for m,p in expected})==75, 'Wrong attempt count')
    if args.partial and (len(attempts)!=len(expected) or not all((O/f).is_file()
            for f in ('attempts.csv','by_seed.csv','by_target.csv','cohorts.csv','primary_tests.csv',
                      'seed_summaries.csv','precision.csv','precision_pairs.csv'))):
        print('PREFLIGHT ONLY. Missing or pending runs or aggregate tables. Full verification remains required.')
        return
    d = review(O,attempts,pairs,sets)
    if not args.partial or all((O/f'mask_{kind}.csv').is_file() for kind in ('pairs','targets','spans')):
        masks(O,d)
    print('PREFLIGHT ONLY' if args.partial else 'Revision 5 offline verification passed.')


if __name__ == '__main__':
    main()
