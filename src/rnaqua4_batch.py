#!/usr/bin/env python3
"""Frozen 2012 local clash pipeline. Local PDB files only. No job submission."""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import json
from pathlib import Path
import time

import rnaqua4 as h

ROOT, OUT = h.ROOT, h.OUT
CACHE = ROOT / 'work/rnaqua4/records'
PUZZLES = ROOT / 'data/puzzles'
FROZEN = '3a76a4b806e1b38fdeeb4d147c47fcd55958711ba7e34209b2a1dd7aec0be0b7'
EXPECTED = {'probe': '59953e2f12c097fb915580dbc6ba65b884480559',
            'reduce': 'f32c0d0c4906bf9ea8f87df08ee5cb075d8d03db',
            'MolProbity': 'b7ae6926d0759f1566d873092dd0c4e5f84691ad'}
SCORE_TABLE = PUZZLES / 'roundV.csv'
SOURCES = PUZZLES / 'coordinate_sources.csv'


def rows(path):
    with path.open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def digest(path):
    return h.sha(Path(path).read_bytes())


def index(path, key='id'):
    table = rows(path)
    lookup = {r[key]: r for r in table}
    assert len(table) == len(lookup), path
    return lookup


def panel():
    ids = (ROOT / 'data/panel.txt').read_text().split()
    meta = index(ROOT / 'data/cohort.csv')
    assert len(set(ids)) == len(ids) == 150
    for stage in ('before', 'qrnas', 'openmm'):
        val = index(ROOT / 'results/validation' / (stage + '.csv'))
        for m in ids:
            row = meta[m]
            f = ROOT / ('data/models' if stage == 'before' else 'results/' + stage) / (m + '.pdb')
            assert digest(f) == val[m]['sha256'], f
            yield dict(id=m, stage=stage, target=row['target'], block=row['block'], pool=row['pool'],
                       file=f.relative_to(ROOT).as_posix(), input_sha256=val[m]['sha256'])


def coordinate_hash(raw):
    """Match duplicate exact geometries across submission IDs, ignoring atom order, numbering and chain."""
    atoms = sorted((s[12:16].strip(), s[17:20].strip(), *(float(s[i:i+8]) for i in (30, 38, 46)))
                   for s in raw.decode('ascii').splitlines() if s.startswith('ATOM  '))
    assert atoms
    return h.sha(json.dumps(atoms, separators=(',', ':')).encode())


def external():
    # Nominate records without inspecting numeric labels. Keep all 19 locally
    # collected Round V targets. Mark overlap with the original 180 by geometry.
    deposited = index(SOURCES)
    audit = set((ROOT / 'data/audit.txt').read_text().split())
    targets = {deposited[m]['target'] for m in audit if m in deposited}
    assert len(targets) == 10
    labels = {(r['PZ']+'_'+r['Groups']+'_'+r['model']) for r in rows(SCORE_TABLE)}
    assert len(labels) == len(rows(SCORE_TABLE))
    plan, seen = [], {}
    for mid in sorted(labels & deposited.keys()):
        entry = deposited[mid]
        path = ROOT / entry['file']
        raw = path.read_bytes()
        git_blob = hashlib.sha1(f'blob {len(raw)}\0'.encode() + raw).hexdigest()
        assert git_blob == entry['git_blob_sha1'], mid
        ch = coordinate_hash(raw)
        representative = seen.setdefault(ch, mid)
        plan.append(dict(id=mid, stage='deposited', target=entry['target'], file=entry['file'],
                         source_url=entry['url'], input_sha256=h.sha(raw), git_blob_sha1=git_blob,
                         coordinates_sha256=ch, representative=representative,
                         target_disjoint=entry['target'] not in targets, audit_id=mid in audit))
    assert len(plan) == 1304 and {r['id'] for r in plan if r['audit_id']} == audit & deposited.keys()
    used = {r['coordinates_sha256'] for r in plan if r['audit_id']}
    for r in sorted(plan, key=lambda a: (not a['target_disjoint'], a['id'])):
        r['audit_geometry'] = r['coordinates_sha256'] in used
        yield r


def run_job(args):
    record, group, versions, retry = args
    f = ROOT / record['file']
    key = record['stage'] + '__' + record['id']
    path = CACHE / group / (key + '.json')
    if path.exists():
        r = json.loads(path.read_bytes())
        assert all(r[k] == v for k,v in {**versions, **record}.items()), key
        if r['status'] == 'ok' or not retry:
            return r
    start = time.monotonic()
    try:
        q = h.score(f)
        assert q['input_sha256'] == record['input_sha256']
        r = dict(**versions, **record, status='ok')
        r.update(q)
    except Exception as e:
        r = dict(**versions, **record, status='failed', error=repr(e)[:500])
    r['seconds'] = round(time.monotonic()-start, 6)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(r, separators=(',', ':'), sort_keys=True, allow_nan=False)+'\n')
    temp.replace(path)
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('group', choices=['primary', 'external'])
    parser.add_argument('--workers', type=int, default=1, choices=[1, 2, 3])
    parser.add_argument('--retry', action='store_true')
    arg = parser.parse_args()
    assert digest(h.__file__) == FROZEN
    versions = dict(scorer_sha256=FROZEN, reduce_sha256=digest(h.REDUCE), probe_sha256=digest(h.PROBE))
    group = arg.group
    (CACHE/group).mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    plan = list(panel() if group == 'primary' else external())
    print(group, len(plan), versions, flush=True)
    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=arg.workers) as executor:
        jobs = [(r, group, versions, arg.retry) for r in plan]
        target = OUT / (group+'.jsonl.gz')
        tmp = target.with_suffix('.tmp')
        status = collections.Counter()
        with tmp.open('wb') as stream, gzip.GzipFile(filename='', fileobj=stream, mode='wb', mtime=0) as z:
            for n, result in enumerate(executor.map(run_job, jobs), 1):
                status.update([result['status']])
                z.write(json.dumps(result, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()+b'\n')
                if n % 50 == 0 or result['status'] != 'ok' or n == len(plan):
                    print(n, round(time.monotonic()-start, 2), status, result.get('error', ''), flush=True)
        tmp.replace(target)


if __name__ == '__main__':
    main()
