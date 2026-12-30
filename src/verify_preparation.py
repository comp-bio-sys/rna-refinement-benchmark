#!/usr/bin/env python3
"""Read-only validation of hydrogen diagnostics, geometry, recovery and replay.

Run python3 -B src/verify_preparation.py from any directory (Python 3.10+).
Use --partial only for a growing study. It permits incomplete coverage and missing
aggregate files. The strict check needs the original before, modern_before and
references JSONs under work/validation plus the released result directories.
Optional --bootstrap uses NumPy to replay the seeded percentile intervals.
No OpenMM, CCTBX or study code is imported. This verifies stored observations,
not unarchived hydrogen coordinates, energies, forces or the underlying force law.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import statistics
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / 'results'
Z, G = R / 'rescue', R / 'prep_control'
WORK = ROOT / 'work/validation'
SEEDS = (120126, 4817)
METRICS = ('angle', 'bond', 'suite', 'pucker')
if not __debug__:
    raise RuntimeError('Assertions must be enabled. Do not pass -O.')


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def unique(rows, *keys):
    rows = list(rows)
    d = {tuple(r[k] for k in keys): r for r in rows}
    assert len(d) == len(rows), ('duplicate', keys)
    return {k[0]: v for k, v in d.items()} if len(keys) == 1 else d


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def near(x, y, tol=1e-10):
    return math.isclose(float(x), float(y), abs_tol=tol, rel_tol=0)


def verify(row, **expected):
    location = row.get('trial') or row.get('id') or tuple(row.values())[:3]
    for k, v in expected.items():
        x = row[k]
        if v is None or v == '':
            ok = x is None or x == ''
        elif type(v) in (float, int):
            ok = x not in ('', None) and near(x, v)
        else:
            ok = str(x) == str(v)
        assert ok, (location, k, x, v)


def coverage(observed, expected, label):
    a, b = set(observed), set(expected)
    assert a <= b, (label, 'unexpected', sorted(a - b)[:5])
    if a != b:
        assert partial, (label, 'missing', sorted(b - a)[:5], len(b - a))
        print('PARTIAL', label, len(a), 'of', len(b))


def status(r):
    assert r['status'] in {'failed', 'ok'}, r
    return ('failed' if r['status'] == 'failed' else
            'stationary' if float(r['rms_shift_A']) < .001 else 'moved')


def source_rows():
    sources = {}
    folders = [('challenge', 'openmm_runs'), ('challenge', 'openmm_extension_runs'),
               ('challenge', 'openmm_obc_runs'), ('challenge', 'openmm_obc_check_runs'),
               ('archive', 'archivevac/run_log'), ('discovery', 'fresh/run_log'),
               ('expanded', 'expanded/run_log'), ('expanded', 'expanded/controls_run_log'),
               ('seed2', 'seed2/run_log'), ('seed2', 'seed2/controls_run_log')]
    for pool, label in folders:
        path = R / (label + '.csv')
        if not path.exists() and partial:
            continue
        for r in read(path):
            stage = r.get('stage', 'obc2' if 'obc' in label else 'openmm')
            if stage not in {'openmm', 'obc2'}:
                continue
            mid = r['id']
            base = ROOT if pool in {'archive', 'challenge'} else R / label.split('/')[0]
            src = base / 'data/models' / (mid + '.pdb')
            assert (mid, stage) not in sources and r['input_sha256'] == sha(src), (mid, stage)
            assert int(float(r['seed'])) == 120126, mid
            assert status(r) != 'failed' or (r.get('error') and not r.get('output_sha256')), mid
            sources[mid, stage] = dict(r, pool=pool, input_file=src.relative_to(ROOT).as_posix())
    return sources


@lru_cache(maxsize=6)
def pdb(path):
    atoms = {}
    for line in path.read_text().splitlines():
        assert not line.startswith('HETATM'), path
        if not line.startswith('ATOM  '):
            continue
        key = (line[21].strip(), int(line[22:26]), line[17:20].strip(), line[12:16].strip())
        pt = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        assert key not in atoms and not key[-1].startswith('H') and all(map(math.isfinite, pt)), path
        atoms[key] = pt
    assert atoms, path
    keys = sorted(atoms)
    return keys, [atoms[k] for k in keys]


@lru_cache(maxsize=None)
def input_geometry(src):
    # Every mapped ribose contains bonds below 2 A. A 2 A cell and its
    # neighbours therefore contain the global closest pair.
    keys, xyz = pdb(src)
    buckets = defaultdict(list)
    minimum = 2.
    for pt in xyz:
        x, y, z = (math.floor(q / 2) for q in pt)
        for i, j, k in itertools.product((-1, 0, 1), repeat=3):
            for other in buckets.get((x+i, y+j, z+k), ()):
                minimum = min(minimum, math.dist(pt, other))
        buckets[x, y, z].append(pt)
    assert minimum < 2., src
    bases = [b for _, _, b in sorted({k[:3] for k in keys})]
    return len(keys), minimum, bases


def displacements(src, dst):
    a, x = pdb(src)
    b, y = pdb(dst)
    assert a == b, (src, dst)
    d = [math.dist(p, q) for p, q in zip(x, y)]
    return math.sqrt(math.fsum(v*v for v in d) / len(d)), max(d), sum(v > 0 for v in d)


def check_motion(src, dst, r, rms='shift_A', maximum='max_A'):
    assert r['output_sha256'] == sha(dst), dst
    a, b, _ = displacements(src, dst)
    # Only the output is re-rounded to three decimal places by the writer.
    tol = math.sqrt(3) * .0005 + 1e-10
    assert near(a, r[rms], tol) and near(b, r[maximum], tol), (dst, a, b, r[rms], r[maximum])


def check_hydrogens(vac):
    rows = read(Z / 'hydrogen_audit.csv')
    audit = unique(rows, 'id', 'seed')
    coverage(audit, itertools.product(vac, map(str, SEEDS)), 'hydrogen audit')
    digest = sha(ROOT / 'src/expansion_hydrogens.py')
    for (mid, seed), h in audit.items():
        source = vac[mid]
        n, minimum, bases = input_geometry(ROOT / source['input_file'])
        verify(h, pool=source['pool'], input_file=source['input_file'], input_sha256=source['input_sha256'],
               script_sha256=digest, openmm=source['openmm'], original_vacuum=status(source),
               prep='OL3', n_heavy=n, min_heavy_A=minimum)
        d = float(h['distance_A'])
        names = [h['closest_a'], h['closest_b']]
        assert names[0] != names[1] and 0 <= d <= minimum + 1e-10, h
        for name in names:
            pos, atom = name.split('/')
            assert 1 <= int(pos[1:]) <= len(bases) and bases[int(pos[1:])-1] == pos[0] and atom, h
        involving = any(n.split('/')[1].startswith('H') for n in names)
        verify(h, involves_H=involving)
        assert involving or near(d, minimum), h
        a, b = int(h['n_below_01']), int(h['n_below_05'])
        assert 0 <= a <= b and bool(a) == (d <= .1) and bool(b) == (d <= .5), h
        cache = ROOT / 'work/rescue/hydrogen' / f'{mid}_{seed}.json'
        if cache.exists():
            verify(h, **json.loads(cache.read_bytes()))
    print('Hydrogen preparations', len(audit), 'with verified heavy-atom minima')
    return audit


def check_xml(audit):
    # Optional local source audit. The release does not need OpenMM installed.
    for xml in ROOT.glob('.venv/lib/python*/site-packages/openmm/app/data/amber14/RNA.OL3.xml'):
        root = ET.parse(xml).getroot()
        hydroxyls = [x for x in root.findall('Residues/Residue/Atom') if x.get('name') == "HO2'"]
        assert len(hydroxyls) == 16 and all(
            x.get('type') == 'RNA-HO' and near(x.get('charge'), .4186) for x in hydroxyls)
        atoms = [a for a in root.findall('NonbondedForce/Atom') if a.get('type') == 'RNA-HO']
        assert len(atoms) == 1 and near(atoms[0].get('epsilon'), 0) and near(atoms[0].get('sigma'), 1)
        print("Local OL3 XML", sha(xml), "16 HO2' sites, +0.4186 e, epsilon = 0")
        # The sequence indices in the hydrogen audit are one-based. Use
        # internal, 5' and 3' templates as appropriate for the single chain.
        charges = {r.get('name'): {a.get('name'): float(a.get('charge')) for a in r.findall('Atom')}
                   for r in root.findall('Residues/Residue')}
        pairs = []
        for (_, seed), row in audit.items():
            if seed != '120126' or float(row['distance_A']) >= .1:
                continue
            a, b = [row[k].split('/') for k in ('closest_a', 'closest_b')]
            if b[1] == "HO2'":
                a, b = b, a
            if a[1] != "HO2'":
                continue
            nt, atom = b
            n = len(input_geometry(ROOT / row['input_file'])[2])
            i = int(nt[1:])
            template = nt[0] + ('5' if i == 1 else '3' if i == n else '')
            pairs.append((a[0] != nt, charges[template][atom]))
        if pairs:
            print("Original-seed sub-0.1 A closest pairs involving HO2'", len(pairs),
                  "inter-residue with negative partner", sum(other and q < 0 for other, q in pairs),
                  "partner charge range (e)", min(q for _, q in pairs), max(q for _, q in pairs))


def check_trials(sources, panel, audit):
    affected = {(m, s) for (m, s), r in sources.items() if status(r) != 'moved'}
    assert all(sources[m, s]['pool'] != 'discovery' for m, s in affected)
    selected = {f'{m}__{s}__{t}' for m, s in affected
                for t in ('repeat', 'alternate_H_seed', 'double')}
    controls = {f'{m}__{s}__geometry_H' for m, s in sources if s == 'openmm' or (m, s) in affected}
    crossed = {f'{m}__obc2__geometry_H' for m in panel}
    factorial = G / 'factorial_obc2.csv'
    in_progress = {p.stem for p in (G / 'records').glob('*__obc2__geometry_H.json')} if partial else set()
    all_controls = controls | (crossed if factorial.exists() else crossed & in_progress)
    transfer = G / 'transfer_obc2.csv'
    new = {f'{m}__obc2__geometry_H' for (m, kind), r in sources.items() if kind == 'obc2' and r['pool'] in {'expanded', 'seed2'}}
    if not partial:
        assert factorial.exists() and transfer.exists() and len(new)==40
    all_controls |= new if transfer.exists() else new & in_progress
    records = {}
    mismatches = []
    for base, expected, diag, script in ((Z, selected, selected, 'expansion_rescue'),
                                         (G, all_controls, controls, 'expansion_prep')):
        digest = sha(ROOT / 'src' / (script + '.py'))
        logs = {p.stem: json.loads(p.read_bytes()) for p in (base / 'records').glob('*.json')}
        coverage(logs, expected, base.name + ' raw records')
        assert not records.keys() & logs.keys()
        records.update(logs)
        for t, r in logs.items():
            m, s, setting = t.split('__')
            src = sources[m, s]
            seed = 4817 if setting == 'alternate_H_seed' else 120126
            verify(r, id=m, trial=t, stage=s, setting=setting, pool=src['pool'], original=src['status'],
                   input_file=src['input_file'], input_sha256=src['input_sha256'], source=digest,
                   openmm=src['openmm'], seed=seed, platform='Reference' if setting == 'double' else 'CPU')
            path = ROOT / src['input_file']
            _, minimum, _ = input_geometry(path)
            verify(r, min_heavy_A=minimum, finite_after_hydrogens=True)
            assert 0 <= r['min_atom_A'] <= minimum + 1e-10 and r['seconds'] > 0, t
            h = audit.get((m, str(seed)))
            if h and setting in {'repeat', 'alternate_H_seed'} and not near(h['distance_A'], r['min_atom_A']):
                # Distinct CPU runs need not be bitwise deterministic.
                mismatches.append(t)
            dest = base / 'models' / (t + '.pdb')
            if r['status'] == 'failed':
                assert r['failure_at'] and r['exception'] and not r.get('output_sha256') and not dest.exists(), t
                if r['failure_at'] == 'initial_state':
                    assert not all(math.isfinite(float(r[k])) for k in ('energy_initial', 'force_rms_initial')), t
            else:
                assert r['status'] == ('stationary' if r['shift_A'] < .001 else 'moved'), t
                assert all(math.isfinite(r[k]) for k in ('energy_initial', 'force_rms_initial',
                                                        'energy_final', 'force_rms_final')), t
                assert 0 <= r['shift_A'] <= r['max_A'] and r['energy_final'] <= r['energy_initial'] + 1e-4, t
                check_motion(path, dest, r)
        good = {t for t, r in logs.items() if r['status'] != 'failed'}
        for folder, ext in (('models', '*.pdb'), ('validation', '*.json')):
            found = {p.stem for p in (base / folder).glob(ext)}
            if not partial:
                assert found == good, (base, folder, sorted(found ^ good)[:4])
        lists = [(base / 'diagnostics.csv', diag)]
        if base == G and factorial.exists():
            lists.append((factorial, crossed))
        if base == G and transfer.exists():
            lists.append((transfer, new))
        for path, want in lists:
            if partial and not path.exists():
                continue
            table = unique(read(path), 'trial')
            coverage(table, want, str(path.relative_to(ROOT)))
            for t, r in table.items():
                assert {k: v for k, v in r.items() if v != ''} == {k: str(v) for k, v in logs[t].items()}, t
    print('Trial outcomes', dict(Counter(r['status'] for r in records.values())),
          'CPU preparation minima differing from separate audit by >1e-10 A', len(mismatches))
    return records


def flags(rec, k):
    if k in ('angle', 'bond'):
        proxies = rec['common'][k]
        y = {abs(v): int(v < 0) for v in proxies}
        assert len(y) == len(proxies)
    else:
        y = {(a['chain'], a['resseq']): a[k+'_out'] for a in rec['residues'] if a[k+'_out'] is not None}
    m = rec['model']
    assert len(y) == m[k+'_n'] and sum(y.values()) == m[k+'_out'], (m['id'], k)
    return y


def check_validation(rec, path, mid):
    keys, _ = pdb(path)
    m = rec['model']
    assert rec['sha256'] == sha(path) and m['id'] == mid, path
    assert rec['common']['atom_map_sha256'] == hashlib.sha256(json.dumps(keys).encode()).hexdigest(), path
    assert m['n_atoms'] == m['n_heavy'] + m['n_hydrogen'] and m['n_heavy'] == len(keys), path
    assert len(rec['residues']) == m['n_residues'] == len({k[:3] for k in keys}), path
    clashes = [e[1][0] for e in rec['events'] if e[0] == 'clash']
    verify(m, n_clashes=len(clashes), n_clashes_05=sum(v >= .5 for v in clashes))
    for k in ('', '_05'):
        assert near(m['clashscore'+k], 1000*m['n_clashes'+k]/m['n_atoms']), path
    for k in METRICS:
        if k in ('angle', 'bond'):
            assert sum(e[0] == k for e in rec['events']) == m[k+'_out'], (path, k)
        else:
            assert m[k+'_missing'] + m[k+'_n'] == m['n_residues'], (path, k)
        if m[k+'_n']:
            assert near(m[k+'_pct'], 100*m[k+'_out']/m[k+'_n']), (path, k)
    return {k: flags(rec, k) for k in METRICS}


def check_angles(row, codes, paths):
    # Re-evaluate the exact common triplets from the three emitted PDBs.
    a, b, c = map(pdb, paths)
    assert a[0] == b[0] == c[0], row['trial']
    keys = a[0]
    def degrees(pts, idx):
        x, y, z = (pts[i] for i in idx)
        p, q, r = math.dist(x, y), math.dist(y, z), math.dist(x, z)
        return math.degrees(math.acos(max(-1., min(1., (p*p+q*q-r*r)/(2*p*q)))))
    before, after, pyr, change = [], [], [], []
    for code in codes:
        idx = [((code >> shift) & 65535) - 1 for shift in (32, 16, 0)]
        assert 0 <= min(idx) and max(idx) < len(keys)
        x, y, z = [degrees(q[1], idx) for q in (a, b, c)]
        before.append(abs(x-z))
        after.append(abs(y-z))
        if [keys[i][-1] for i in idx] == ['N1', "C1'", "O4'"]:
            pyr.append(y-x)
            change.append(abs(y-z) - abs(x-z))
    assert len(pyr) == sum(k[-2] in ('C', 'U') and k[-1] == 'N1' for k in keys), row['trial']
    u, v = map(statistics.fmean, (before, after))
    verify(row, angle_n3=len(codes), angle_mae_before=u, angle_mae_after=v, angle_mae_change=v-u,
           pyr_angle_n=len(pyr), pyr_angle_shift=statistics.fmean(pyr) if pyr else None,
           pyr_mae_change=statistics.fmean(change) if change else None)


def check_geometry(records, meta, scored):
    count = 0
    for t, r in records.items():
        if r['status'] == 'failed':
            continue
        mid, pool = r['id'], r['pool']
        base = G if r['setting'] == 'geometry_H' else Z
        path = base / 'validation' / (t + '.json')
        if partial and not path.exists() and t not in scored:
            continue
        out = base / 'models' / (t + '.pdb')
        post = json.loads(path.read_bytes())
        q = check_validation(post, out, mid)
        count += 1
        if t not in scored:
            continue
        row, m = scored[t], meta[mid]
        before, ref = ROOT / m['input_file'], ROOT / m['reference_file']
        assert m['input_file'] == r['input_file'] and sha(before) == r['input_sha256']
        folder = R / pool / 'validation' if pool in {'expanded', 'seed2'} else WORK
        first = (R / 'fresh/validation' if pool == 'discovery' else folder)
        first = first / ('modern_before' if pool == 'archive' else 'before') / (mid + '.json')
        target = folder / 'references' / (m['target'] + '.json')
        pre, exp = [json.loads(p.read_bytes()) for p in (first, target)]
        p = check_validation(pre, before, mid)
        s = check_validation(exp, ref, m['target'])
        for k in ('clashscore', 'clashscore_05'):
            verify(row, **{'b_'+k: pre['model'][k], 'a_'+k: post['model'][k]})
        for k in METRICS:
            mask = p[k].keys() & q[k].keys()
            for prefix, vals in (('b_', p[k]), ('a_', q[k])):
                rate = 100*sum(vals[i] for i in mask) / len(mask) if mask else None
                verify(row, **{prefix+k: rate})
        shared = p['angle'].keys() & q['angle'].keys() & s['angle'].keys()
        check_angles(row, shared, (before, out, ref))
    print('Validated geometry records', count, 'scored three-state angle comparisons', len(scored))


def values(rows, key):
    return [float(r[key]) for r in rows if r.get(key) not in ('', None)]


def median(rows, key):
    x = values(rows, key)
    return statistics.median(x) if x else None


def signs(rows, key='d_lddt'):
    v = values(rows, key)
    return sum(x > 0 for x in v), sum(x < 0 for x in v), v.count(0.)


def groups(rows):
    for r in rows:
        yield 'all', r
        yield r['pool'], r
        if r['panel'] == 'True':
            yield 'primary150', r


def check_scores(records, meta, panel, vac):
    attempts = unique(read(Z / 'attempts.csv'), 'trial')
    scored = unique(read(Z / 'scored.csv'), 'trial')
    coverage(attempts, records, 'attempts')
    coverage(scored, {t for t, r in attempts.items() if r['status'] != 'failed'}, 'scored')
    for t, a in attempts.items():
        r = records[t]
        mid = r['id']
        verify(a, **{k: r[k] for k in ('id', 'trial', 'pool', 'status', 'setting', 'stage')}, panel=mid in panel)
        if t not in scored:
            continue
        row = scored[t]
        m = meta[mid]
        verify(row, **a, target=m['target'], block=m['block'], rms_shift_A=r['shift_A'],
               input_sha256=r['input_sha256'], output_sha256=r['output_sha256'],
               seconds=r['seconds'], min_atom_A=r['min_atom_A'])
        original = vac[mid]
        if a['setting'] == 'repeat' and a['stage'] == 'openmm' and original['status'] == 'ok':
            digest = original['output_sha256']
            verify(row, original_output_sha256=digest, matches_original=digest == r['output_sha256'])
        else:
            verify(row, original_output_sha256=None, matches_original=None)
        for k in ('lddt', 'rmsd', 'inf', 'passed', 'tests', 'clashscore', 'clashscore_05', *METRICS):
            b, e = row['b_'+k], row['a_'+k]
            assert bool(b) == bool(e), (t, k)
            verify(row, **{'d_'+k: float(e)-float(b) if b else None})
        tests = int(row['b_tests'])
        assert tests == int(row['a_tests']) and tests > 0 and not tests % 4
        for side in ('b_', 'a_'):
            passed = int(row[side+'passed'])
            assert 0 <= passed <= tests and near(row[side+'lddt'], passed / tests), t
            assert 0 <= float(row[side+'inf']) <= 1 and 0 <= float(row[side+'rmsd']) < math.inf, t
        if r['input_sha256'] == r['output_sha256']:
            assert all(near(row['d_'+k], 0) for k in ('lddt', 'rmsd', 'inf')), t
    summary = unique(read(Z / 'summary.csv'), 'population', 'setting', 'protocol')
    buckets = defaultdict(list)
    for group, r in groups(attempts.values()):
        buckets[group, r['setting'], r['stage']].append(r['trial'])
    assert summary.keys() == buckets.keys()
    for key, ids in buckets.items():
        z = [scored[t] for t in ids if t in scored]
        n, nf = len(ids), len(ids) - len(z)
        gains, losses, ties = signs(z)
        assert gains + losses + ties == len(z)
        verify(summary[key], attempts=n, failures=nf, finite=len(z),
               moved=sum(x['status'] == 'moved' for x in z), stationary=sum(x['status'] == 'stationary' for x in z),
               lddt_gains=gains, lddt_losses=losses, lddt_ties=ties,
               lddt_lower=gains/n, lddt_upper=(gains+nf)/n, clash_gains=signs(z, 'd_clashscore')[1],
               angle_errors_up=signs(z, 'angle_mae_change')[0], rmsd_gains=signs(z, 'd_rmsd')[1],
               inf_gains=signs(z, 'd_inf')[0], median_lddt=median(z, 'd_lddt'),
               median_clash=median(z, 'd_clashscore'), median_shift=median(z, 'rms_shift_A'))
    print('Attempt/finite summaries', len(summary), 'across', len(attempts), 'attempts')
    return scored


def check_links(audit, w):
    links = unique(read(Z / 'placement_links.csv'), 'id')
    coverage(links, {m for (m, s) in audit if s == '120126'}, 'placement links')
    groups = defaultdict(list)
    for mid, row in links.items():
        h = audit[mid, '120126']
        d = float(h['distance_A'])
        for k, v in h.items():
            if k in ('distance_A', 'min_heavy_A'):
                v = float(v)
            verify(row, **{k: v})
        verify(row, closest_below_01=d < .1, closest_below_05=d < .5)
        for k in ('status', 'min_atom_A', 'd_lddt', 'd_clashscore'):
            value = w.get(mid, {}).get(k)
            verify(row, **{k: float(value) if value is not None and k != 'status' else value})
        for key in itertools.product(('all', h['pool']), ('all', h['original_vacuum'])):
            groups[key].append(h)
    summary = unique(read(Z / 'hydrogen_summary.csv'), 'population', 'outcome')
    assert summary.keys() == groups.keys()
    for key, h in groups.items():
        close = [r for r in h if float(r['distance_A']) < .1]
        z = [w[r['id']] for r in h if r['id'] in w]
        verify(summary[key], n=len(h), below01=len(close), below05=sum(float(r['distance_A']) < .5 for r in h),
               HO2_below01=sum(any(r[k].endswith("/HO2'") for k in ('closest_a', 'closest_b')) for r in close),
               min_A=min(values(h, 'distance_A')),
               alternative_seed_below01=sum(float(audit[r['id'], '4817']['distance_A']) < .1 for r in h),
               control_observed=len(z), control_min=min(values(z, 'min_atom_A'), default=None),
               control_below01=sum(d < .1 for d in values(z, 'min_atom_A')),
               control_moved=sum(r['status'] == 'moved' for r in z))
    print('Hydrogen summary rows', len(summary), 'vacuum models linked', len(links))


def check_interval(row, data):
    lo, hi = float(row['lddt_lo']), float(row['lddt_hi'])
    means = [statistics.fmean(d) for d in data.values()]
    assert min(means)-1e-10 <= lo <= hi <= max(means)+1e-10, row
    if bootstrap:
        import numpy as np
        n = len(data)
        weights = np.random.default_rng(59130).multinomial(n, np.full(n, 1/n), size=10000)
        sums = np.array([math.fsum(data[k]) for k in sorted(data)])
        counts = np.array([len(data[k]) for k in sorted(data)])
        ci = np.quantile((weights @ sums) / (weights @ counts), (.025, .975))
        verify(row, lddt_lo=float(ci[0]), lddt_hi=float(ci[1]))


def check_sensitivity(audit, w, panel):
    entries = read(R / 'expanded/four_settings.csv')
    v, o = [unique((r for r in entries if r['protocol'] == stage), 'id') for stage in ('vacuum', 'obc2')]
    assert v.keys() == o.keys() == panel
    distances = {m: float(audit[m, '120126']['distance_A']) for m in panel}
    subsets = {'all': panel, 'no_overlap01': {m for m in panel if distances[m] >= .1},
               'no_overlap05': {m for m in panel if distances[m] >= .5},
               'with_overlap01': {m for m in panel if distances[m] < .1}}
    stats = unique(read(Z / 'sensitivity.csv'), 'subset', 'condition')
    used = set()
    for subset, ids in subsets.items():
        for label, src, delta in [('vacuum', v, False), ('obc2', o, False), ('geometry_H_vacuum', w, False),
                                  ('obc2_minus_vacuum', o, True), ('geometry_H_minus_original_vacuum', w, True)]:
            row = stats[subset, label]
            used.add((subset, label))
            blocks = defaultdict(list)
            for m in ids:
                if m not in src or not src[m]['d_lddt'] or (delta and not v[m]['d_lddt']):
                    continue
                assert v[m]['block'] == src[m]['block'], m
                x = float(src[m]['d_lddt']) - (float(v[m]['d_lddt']) if delta else 0)
                blocks[v[m]['block']].append(x)
            values_all = [x for g in blocks.values() for x in g]
            verify(row, attempts=len(ids), n=len(values_all), blocks=len(blocks),
                   lddt_median=statistics.median(values_all), lddt_mean=statistics.fmean(values_all))
            if delta:
                check_interval(row, blocks)
            else:
                z = [src[m] for m in ids if m in src]
                a, b, c = signs(z)
                verify(row, lddt_gain=a, lddt_loss=b, lddt_tie=c, clash_gain=signs(z, 'd_clashscore')[1],
                       rmsd_gain=signs(z, 'd_rmsd')[1], inf_gain=signs(z, 'd_inf')[0])
    assert used == stats.keys(), stats.keys() - used
    print('Sensitivity rows', len(used), 'bootstrap intervals', 'replayed' if bootstrap else 'range-checked only')


def check_factorial(scored, panel):
    """Rebuild the four cells and the paired contrasts on their common mask."""
    if not (G / 'factorial_obc2.csv').exists():
        return
    files = [Z / ('crossed_'+k+'.csv') for k in ('models', 'summary', 'contrasts')]
    if partial and not all(p.is_file() for p in files):
        print('PARTIAL merged factorial logs present, contrasts pending')
        return
    models = unique(read(files[0]), 'id')
    stats = unique(read(files[1]), 'condition', 'metric')
    contrasts = unique(read(files[2]), 'metric', 'contrast')
    assert models.keys() == panel and len(stats) == 16 and len(contrasts) == 20
    settings = read(R / 'expanded/four_settings.csv')
    a, b = [unique((r for r in settings if r['protocol'] == k), 'id') for k in ('vacuum', 'obc2')]
    c, d = [unique((r for r in scored.values() if r['setting'] == 'geometry_H'
                   and r['stage'] == s and r['id'] in panel), 'id') for s in ('openmm', 'obc2')]
    labels = ('ol3_vacuum', 'ol3_obc2', 'geometry_vacuum', 'geometry_obc2')
    assert a.keys() == b.keys() == panel
    for m in panel:
        verify(models[m], block=a[m]['block'])
        if m in c and m in d:
            for k in ('min_atom_A', 'b_lddt', 'b_rmsd', 'b_inf', 'b_clashscore'):
                assert near(c[m][k], d[m][k]), (m, k)
    for key, sign in [('d_lddt', 1), ('d_clashscore', -1), ('d_rmsd', -1), ('d_inf', 1)]:
        for label, src in zip(labels, (a, b, c, d)):
            for m in panel:
                v = src.get(m, {}).get(key)
                verify(models[m], **{label+'_'+key: float(v) if v else None})
            v = values(src.values(), key)
            verify(stats[label, key], attempts=len(panel), n=len(v), missing=len(panel)-len(v),
                   gains=sum(sign*x > 0 for x in v), losses=sum(sign*x < 0 for x in v), ties=v.count(0.),
                   mean=statistics.fmean(v), median=statistics.median(v))
        groups = defaultdict(lambda: defaultdict(list))
        for m in panel & c.keys() & d.keys():
            row = [s[m][key] for s in (a, b, c, d)]
            if not all(row):
                continue
            x, y, z, t = map(float, row)
            for k, effect in [('solvent_original', y-x), ('solvent_control', t-z), ('prep_vacuum', z-x),
                              ('prep_obc2', t-y), ('solvent_interaction', (t-z)-(y-x))]:
                groups[k][a[m]['block']].append(effect)
        assert len(groups) == 5
        for k, blocks in groups.items():
            row = contrasts[key, k]
            v = [x for g in blocks.values() for x in g]
            leave = [(math.fsum(v)-math.fsum(g))/(len(v)-len(g)) for g in blocks.values()]
            verify(row, n=len(v), blocks=len(blocks), mean=statistics.fmean(v), median=statistics.median(v),
                   block_mean=statistics.fmean(map(statistics.fmean, blocks.values())),
                   loo_min=min(leave), loo_max=max(leave))
            check_interval({'lddt_lo': row['lower'], 'lddt_hi': row['upper']}, blocks)
    print('Factorial cells', len(stats), 'paired contrasts', len(contrasts))


def check_replay(vac, panel, audit):
    folder = Z / 'replay'
    records = {p.stem: json.loads(p.read_bytes()) for p in (folder / 'records').glob('*.json')}
    coverage(records, vac, 'CPU replay records')
    comparison = folder / 'comparison.csv'
    rows = unique(read(comparison), 'id') if comparison.exists() else {}
    coverage(rows, records, 'CPU replay comparisons')
    digest = sha(ROOT / 'src/amber_minimize.py')
    monitor = sha(ROOT / 'src/expansion_replay.py')
    for mid, r in records.items():
        first = vac[mid]
        pool = first['pool']
        verify(r, id=mid, pool=pool, seed=120126, script_sha256=digest, monitor_sha256=monitor,
               input_sha256=first['input_sha256'], openmm=first['openmm'])
        assert first['script_sha256'] == digest and 0 <= r['max_heavy_change_A'] < 1e-10, mid
        assert math.isfinite(r['distance_A']) and r['distance_A'] >= 0
        src = ROOT / first['input_file']
        if pool == 'challenge':
            base = R / ('openmm' if mid in panel else 'openmm_extension')
        elif pool == 'archive':
            base = R / 'archivevac/openmm'
        else:
            base = R / ('fresh' if pool == 'discovery' else pool) / 'results/openmm'
        a, b = [p / (mid + '.pdb') for p in (base, folder / 'models')]
        if first['status'] == 'ok':
            assert sha(a) == first['output_sha256'], mid
        if r['status'] == 'ok':
            check_motion(src, b, r, 'rms_shift_A', 'max_shift_A')
        else:
            assert r['status'] == 'failed' and r.get('error') and not b.exists(), mid
        if mid not in rows:
            continue
        row = rows[mid]
        da = float(audit[mid, '120126']['distance_A'])
        paired = first['status'] == r['status'] == 'ok'
        same = paired and first['output_sha256'] == r['output_sha256']
        verify(row, pool=pool, panel=mid in panel, original=status(first), replay=status(r),
               original_sha256=first.get('output_sha256', ''), replay_sha256=r.get('output_sha256', ''),
               distance_audit=da, distance_replay=r['distance_A'], flag_changed=(da < .1) != (r['distance_A'] < .1),
               movement_class_changed=status(first) != status(r), paired=paired, identical=same)
        if paired:
            rms, maximum, n = displacements(a, b) if not same else (0., 0., 0)
            verify(row, start_energy_change=r['energy_start_kJmol']-float(first['energy_start_kJmol']),
                   max_A=maximum, rms_A=rms, changed_atoms=n)
            if same:
                verify(row, lddt_diff=0, inf_diff=0, rmsd_diff=0, lddt_sign_changed=False)
            else:
                x, y = float(row['original_d_lddt']), float(row['replay_d_lddt'])
                verify(row, lddt_diff=y-x, lddt_sign_changed=((x > 0) - (x < 0)) != ((y > 0) - (y < 0)))
        else:
            verify(row, rms_A=None, max_A=None, lddt_diff=None, inf_diff=None, rmsd_diff=None)
    if not rows and partial:
        return
    summary = unique(read(folder / 'summary.csv'), 'population')
    grouped = defaultdict(list)
    for k, r in groups(rows.values()):
        grouped[k].append(r)
    assert grouped.keys() == summary.keys()
    for k, g in grouped.items():
        p = [r for r in g if r['paired'] == 'True']
        def peak(q):
            return max(map(abs, values(p, q)), default=None)
        if partial and summary[k]['sign_changes'] == 'False':
            print('PARTIAL older boolean sign_changes for', k, 'will require integer on release')
            summary[k]['sign_changes'] = '0'
        verify(summary[k], n=len(g), paired=len(p), identical=sum(r['identical'] == 'True' for r in p),
               both_failed=sum(r['original'] == r['replay'] == 'failed' for r in g),
               shift_category_changed=sum(r['movement_class_changed'] == 'True' for r in g),
               overlap_flag_changed=sum(r['flag_changed'] == 'True' for r in g), max_atom_A=peak('max_A'),
               n_start_energy_different=sum(abs(q) > 1e-6 for q in values(p, 'start_energy_change')),
               max_abs_lddt=peak('lddt_diff'), max_abs_inf=peak('inf_diff'), max_abs_rmsd_A=peak('rmsd_diff'),
               sign_changes=sum(r['lddt_sign_changed'] == 'True' for r in p))
    print('Checked CPU replay classification, hashes and coordinate differences', len(rows))


def check_threads(sources):
    """Cross-check the optional explicit CPU-thread controls and paired summaries."""
    out = Z / 'threads'
    if not (out / 'records').is_dir():
        return
    expected = {(m, s): r for (m, s), r in sources.items() if r['pool'] in {'expanded', 'seed2'}}
    entries = {}
    monitor = sha(ROOT / 'src/expansion_thread.py')
    for path in (out / 'records').glob('*.json'):
        r = json.loads(path.read_bytes())
        m, stage = r['id'], r['stage']
        original = expected[m, stage]
        t = f'{m}__{stage}__explicit_1'
        assert path.stem == t and (m, stage) not in entries
        verify(r, trial=t, pool=original['pool'], monitor_sha256=monitor, threads=1, seed=120126,
               input_sha256=original['input_sha256'], script_sha256=original['script_sha256'], openmm=original['openmm'])
        assert len(bytes.fromhex(r['prepared_sha256'])) == 32 and 0 <= r['max_heavy_change_A'] < 1e-10
        src = ROOT / original['input_file']
        assert 0 <= r['min_atom_A'] <= input_geometry(src)[1] + 1e-10
        dst = out / 'models' / (t + '.pdb')
        if r['status'] == 'ok':
            check_motion(src, dst, r, 'rms_shift_A', 'max_shift_A')
        else:
            assert r['status'] == 'failed' and r.get('error') and not dst.exists(), t
        if stage == 'openmm':
            p = Z / 'replay/records' / (m + '.json')
            if p.exists() or not partial:
                replay = json.loads(p.read_bytes())
                assert r['status'] == replay['status'] and r.get('output_sha256') == replay.get('output_sha256'), t
        entries[m, stage] = r
    coverage(entries, expected, 'single-thread controls')
    common = {m for m, s in entries if s == 'obc2' and (m, 'openmm') in entries}
    for m in common:
        assert entries[m, 'obc2']['prepared_sha256'] == entries[m, 'openmm']['prepared_sha256'], m
    print('Single-thread records', len(entries), 'vacuum/OBC2 matching preparation hashes', len(common))
    if not (out / 'paired.csv').exists() and partial:
        return
    goals = {k: v for k, v in sources.items() if v['pool'] in {'discovery', 'expanded', 'seed2'}}
    table = unique(read(out / 'paired.csv'), 'id', 'protocol')
    coverage(table, goals, 'thread comparison')
    by_group = defaultdict(list)
    for (m, stage), row in table.items():
        orig = goals[m, stage]
        if stage == 'openmm':
            r = json.loads((Z / 'replay/records' / (m + '.json')).read_bytes())
            base, name = Z / 'replay', m
        else:
            r = entries[m, stage]
            base, name = out, r['trial']
        verify(row, original=orig['status'], single=r['status'], original_sha256=orig.get('output_sha256', ''),
               single_sha256=r.get('output_sha256', ''), input_sha256=orig['input_sha256'], seconds=r['seconds'],
               stationary=status(r) == 'stationary', pool='fresh' if orig['pool'] == 'discovery' else orig['pool'])
        if r['status'] == 'ok':
            rec = json.loads((base / 'validation' / (name + '.json')).read_bytes())
            check_validation(rec, base / 'models' / (name + '.pdb'), m)
            pre = json.loads((R / row['pool'] / 'validation/before' / (m + '.json')).read_bytes())
            verify(row, single_clashscore=rec['model']['clashscore']-pre['model']['clashscore'])
            for k in METRICS:
                a, b = flags(pre, k), flags(rec, k)
                keys = a.keys() & b.keys()
                verify(row, **{'single_'+k: 100*sum(b[j]-a[j] for j in keys)/len(keys) if keys else None})
        by_group[row['pool'], row['group'], stage].append(row)
    stats = unique(read(out / 'summary.csv'), 'pool', 'group', 'protocol', 'metric')
    metrics = ('lddt', 'rmsd', 'inf', 'clashscore', *METRICS, 'angle_mae')
    assert set(stats) == {(*k, metric) for k in by_group for metric in metrics}
    for (*group, metric), row in stats.items():
        g = by_group[tuple(group)]
        left, right = 'original_'+metric, 'single_'+metric
        paired = [(float(r[left]), float(r[right])) for r in g if r[left] and r[right]]
        delta = [y-x for x, y in paired]
        sign = 1 if metric in ('lddt', 'inf') else -1
        verify(row, attempts=len(g), original_n=len(values(g, left)), single_n=len(values(g, right)),
               original_gain=sum(x*sign > 0 for x in values(g, left)), single_gain=sum(x*sign > 0 for x in values(g, right)),
               both=len(delta), strict_flips=sum(x*y < 0 for x, y in paired),
               any_sign_change=sum(x*y < 0 or (x == 0) != (y == 0) for x, y in paired),
               mean_change=statistics.fmean(delta) if delta else None,
               median_abs_change=statistics.median(map(abs, delta)) if delta else None,
               max_abs_change=max(map(abs, delta), default=None))
    print('Thread comparison rows', len(table), 'summaries', len(stats))


def main():
    global partial, bootstrap
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial', action='store_true', help='allow missing trials while a panel grows')
    parser.add_argument('--bootstrap', action='store_true', help='verify exact seeded intervals with NumPy')
    args = parser.parse_args()
    partial, bootstrap = args.partial, args.bootstrap
    if bootstrap:
        os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    panel = set((ROOT / 'data/panel.txt').read_text().split())
    assert len(panel) == 150
    sources = source_rows()
    vac = {m: r for (m, s), r in sources.items() if s == 'openmm'}
    meta = unique(read(R / 'seed2/model_metadata.csv'), 'id')
    if not partial:
        assert vac.keys() == meta.keys()
        assert {k for k, r in meta.items() if r['panel'] == 'True'} == panel
        assert Counter(r['pool'] for r in vac.values()) == {
            'challenge': 180, 'archive': 57, 'discovery': 30, 'expanded': 30, 'seed2': 20}
    print('Original vacuum classification', dict(Counter(status(r) for r in vac.values())))
    audit = check_hydrogens(vac)
    check_xml(audit)
    records = check_trials(sources, panel, audit)
    aggregates = ('attempts', 'scored', 'summary', 'placement_links', 'hydrogen_summary', 'sensitivity')
    if not partial or all((Z / (s+'.csv')).exists() for s in aggregates):
        scored = check_scores(records, meta, panel, vac)
        w = {r['id']: r for r in scored.values() if r['stage'] == 'openmm' and r['setting'] == 'geometry_H'}
        check_links(audit, w)
        check_sensitivity(audit, w, panel)
        check_factorial(scored, panel)
    else:
        scored = {}
        print('PARTIAL score aggregates not yet available')
    check_geometry(records, meta, scored)
    check_replay(vac, panel, audit)
    check_threads(sources)
    print('PASS' if not partial else 'PARTIAL CHECKS PASSED. Coverage is not certified.')


if __name__ == '__main__':
    main()

