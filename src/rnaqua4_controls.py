#!/usr/bin/env python3
"""Offline source cross-checks. Obtain the upstream files specified in the README first.

No copies of the original scripts, fixture structures or binaries are placed in
the release. The awk programs are read from a hash-checked local source tree.
"""
import argparse
import gzip
import json
import os
import re
import subprocess
import xml.etree.ElementTree as ET
import rnaqua4 as h
import rnaqua4_batch as b

DUKE = h.TOOLS / 'mp2012/molprobity3/bin/clashlist'
DUKE_SHA = 'b23f32339be08bb2eca204a7d86bfcd9d2a5a9c8740005b6b7b8bbdda9af9c5e'
UPSTREAM = 'https://github.com/mantczak/rnaqua/blob/e75051d9751bd0977d4ca385efb443487e6c0094/src/test/resources/edu/put/ma/'
WORK = h.ROOT / 'work/rnaqua4'
RED17 = h.TOOLS / 'reduce/reduce_src/reduce'
PRO17 = h.TOOLS / 'probe/probe'


def duke_check(path, record):
    """Run the original awk stages for the reported overall score. Omit residue clustering."""
    assert b.digest(DUKE) == DUKE_SHA and b.digest(path) == record['input_sha256']
    body = DUKE.read_text()
    programs = [s.split("}' name=$2", 1)[0]+'}' for s in body.split("awk -F: '")[1:3]]
    data, _, _ = h.normalize(path.read_bytes(), record['fragments'])
    built, _ = h.run(h.REDUCE, h.BUILD, data)
    assert h.sha(built) == record['built_sha256'], path
    stats, _ = h.run(h.PROBE, h.COUNT, built)
    dots, _ = h.run(h.PROBE, h.ONES, built)
    assert h.sha(dots) == record['dots_sha256'], path
    bcount, _ = h.run(h.PROBE, ('-q','-mc','-het','-dumpatominfo','alta blt40 ogt33 not water','-'), built)
    nlow = int(bcount.split(b':')[1])
    def awk(text, raw):
        command = ['awk', '-F:', text, 'name=model', 'bcut=40', 'nabcut='+str(nlow), '-']
        return subprocess.run(command, input=raw, check=True, capture_output=True,
                              env={**os.environ,'LC_ALL':'C'}, timeout=90).stdout
    summary = awk(programs[0], stats)
    lines = awk(programs[1], summary+dots).decode('ascii').splitlines()
    info = lines[-2].split(':')
    assert info[0] == '#summary' and lines[-1].startswith('#sum2 ')
    count = int(info[2].split()[0])
    clashes = int(info[6].split()[0])
    score = float(lines[-1].split(':')[2].split()[0])
    assert (count, clashes, score) == tuple(record[k] for k in ('n_atoms','n_clashes','score')), path
    contacts = []
    for line in lines[:-2]:
        _, _, left, right, gap, _ = line.split(':')
        contacts.append([*sorted((left, right)), float(gap)])
    assert sorted(contacts) == record['contacts'], path
    return dict(awk_n_atoms=count, awk_n_clashes=clashes, awk_score=score,
                awk_pair_digest=h.sha(json.dumps(sorted(contacts),separators=(',',':')).encode()))


def electron_cloud(path, fragments=None):
    """2017 sources and their documented electron-cloud settings. Different software era."""
    data, heavy, _ = h.normalize(path.read_bytes(), fragments)
    trimmed, _ = h.run(RED17, ('-quiet', '-trim', '-'), data)
    built, _ = h.run(RED17, ('-oh','-his','-flip','-keep','-allalt','-limit120','-pen9999','-'), trimmed)
    cnt, _ = h.run(PRO17, ('-q','-mc','-het','-dumpatominfo','ogt10 not water','-'), built)
    dots, _ = h.run(PRO17, ('-u','-q','-mc','-het','-once','-NOVDWOUT','ogt10 not water','ogt10','-'), built)
    n_atoms = int(cnt.split(b':')[1])
    assert n_atoms == sum(x.startswith(b'ATOM  ') for x in built.splitlines()) > heavy
    contacts, _ = h.parse_contacts(dots)
    return dict(n_atoms=n_atoms, n_clashes=len(contacts), score=round(1000*len(contacts)/n_atoms,2),
                contacts=contacts, built_sha256=h.sha(built), dots_sha256=h.sha(dots))


def fixtures():
    out = []
    for path in h.FIXTURES:
        alignment = h.ALIGN if path == h.FIXTURES[1] else None
        if path in h.FIXTURES[:2]:
            source = h.SINGLE / 'expected' / path.parent.name / (path.stem+'.xml')
        else:
            source = h.CONTEXT / 'expected/continuous-models' / (path.stem+'.xml')
        tag = 'score' if path in h.FIXTURES[:2] else 'clashscore'
        xml = ET.fromstring(source.read_bytes())
        assert xml.findtext('.//filename') == path.name
        reference = float(xml.findtext('.//'+tag))
        state = h.score(path, alignment)
        row = dict(id=path.stem, reference=reference, xml_sha256=b.digest(source),
                   xml_url=UPSTREAM+source.relative_to(h.BASE).as_posix(),
                   pdb_url=UPSTREAM+path.relative_to(h.BASE).as_posix(),
                   result=state, source_awk=duke_check(path,state),
                   electron_cloud_2017=electron_cloud(path,alignment))
        if alignment:
            row['unmasked'] = h.score(path)
            row['unmasked_2017'] = electron_cloud(path)
        out.append(row)
        print(path.name, reference, state['score'], row['electron_cloud_2017']['score'], flush=True)
    (h.OUT/'fixtures.json').write_text(json.dumps(out, indent=2, sort_keys=True)+'\n')


def primary():
    cache = WORK / 'awk'
    cache.mkdir(parents=True,exist_ok=True)
    rows = []
    with gzip.open(h.OUT/'primary.jsonl.gz','rt') as f:
        for i, r in enumerate(map(json.loads,f), 1):
            if r['status'] != 'ok':
                continue
            p = cache / (r['stage']+'__'+r['id']+'.json')
            if p.is_file():
                a = json.loads(p.read_bytes())
                assert a['scorer_sha256'] == r['scorer_sha256'] and a['input_sha256'] == r['input_sha256']
            else:
                a = {k:r[k] for k in ('id','stage','input_sha256','scorer_sha256')}
                a.update(duke_check(h.ROOT / r['file'],r))
                p.write_text(json.dumps(a,sort_keys=True)+'\n')
            rows.append(a)
            if i % 50 == 0:
                print(i, 'original awk checks completed', flush=True)
    (h.OUT/'awk_check.jsonl').write_text(''.join(json.dumps(a,sort_keys=True)+'\n' for a in rows))


def external():
    """Exploratory alternative on the same unique target-disjoint subset. Record every error."""
    cache = WORK / 'cloud'
    cache.mkdir(parents=True,exist_ok=True)
    rows = []
    for r in b.external():
        if not (r['target_disjoint'] and not r['audit_geometry'] and r['id'] == r['representative']):
            continue
        p = cache / (r['id']+'.json')
        if p.is_file():
            a = json.loads(p.read_bytes())
            assert a['input_sha256'] == r['input_sha256'] and a['driver_sha256'] == b.digest(__file__)
        else:
            a = {k:r[k] for k in ('id','target','input_sha256')}
            a.update(driver_sha256=b.digest(__file__),reduce_sha256=b.digest(RED17),probe_sha256=b.digest(PRO17))
            try:
                a.update(electron_cloud(h.ROOT / r['file']))
                a.update(status='ok')
            except Exception as e:
                a.update(status='failed',error=repr(e)[:500])
            p.write_text(json.dumps(a,sort_keys=True)+'\n')
        rows.append(a)
        if len(rows) % 50 == 0:
            print(len(rows), 'historical comparison checks', flush=True)
    with gzip.GzipFile(filename=str(h.OUT/'external_2017.jsonl.gz'), mode='wb',mtime=0) as f:
        for a in rows:
            f.write((json.dumps(a,sort_keys=True,separators=(',',':'))+'\n').encode())
    print('2017 post hoc comparison',len(rows),'observations',sum(r['status']=='ok' for r in rows),'finite')


if __name__ == '__main__':
    assert b.digest(h.__file__) == b.FROZEN
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['fixtures','primary','external'])
    arg = parser.parse_args()
    {'fixtures':fixtures,'primary':primary,'external':external}[arg.action]()
