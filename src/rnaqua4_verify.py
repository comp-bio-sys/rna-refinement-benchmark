#!/usr/bin/env python3
"""Verify frozen inputs, contacts, aggregates and Duke AWK parity offline using the Python standard library."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import rnaqua4 as h
import rnaqua4_batch as b
import rnaqua4_analyze as a
import rnaqua4_controls as c
import rnaqua4_round1 as one

ROOT,OUT = b.ROOT,b.OUT


def hexdigest(s):
    assert re.fullmatch('[a-f0-9]{64}',s)


def validate(r,era=2012):
    if 'status' in r:
        assert r['status']=='ok',r.get('id')
    if 'scorer_sha256' in r:
        assert r['scorer_sha256']==b.FROZEN
    for k in ('built_sha256','dots_sha256'):
        hexdigest(r[k])
    pairs = r['contacts']
    assert pairs==sorted(pairs) and len({(x,y) for x,y,g in pairs})==len(pairs)==r['n_clashes']
    assert all(x<y and math.isfinite(g) and g<=-0.4 for x,y,g in pairs)
    score = 1000*len(pairs)/r['n_atoms']
    assert r['score']==round(score,2)
    if era==2012:
        assert r['unrounded']==score and r['n_atoms']>r['n_heavy']>0
        assert r['n_occupancy_reset']>=0 and r['n_skipped_h']>=0
        hexdigest(r['normalized_sha256'])
        hexdigest(r['input_sha256'])


def check_awk(r,orig):
    for k in ('score','n_atoms','n_clashes'):
        assert orig['awk_'+k]==r[k]
    assert orig['awk_pair_digest']==h.sha(json.dumps(r['contacts'],separators=(',',':')).encode())


def check_primary():
    actual = a.records(OUT/'primary.jsonl.gz')
    sources = {(r['id'],r['stage']):r for r in b.panel()}
    awks = [json.loads(line) for line in (OUT/'awk_check.jsonl').read_text().splitlines()]
    assert len(awks)==len(actual)==len(sources)==450
    for r, orig in zip(actual,awks):
        validate(r)
        s = sources.pop((r['id'],r['stage']))
        assert all(r[k]==v for k,v in s.items()) and not r['fragments']
        assert all(orig[k]==r[k] for k in ('id','stage','input_sha256','scorer_sha256'))
        check_awk(r,orig)
        normalized,_,_ = h.normalize((ROOT/r['file']).read_bytes())
        assert h.sha(normalized)==r['normalized_sha256']
    assert not sources


def check_fixtures(raw):
    fixture = json.loads((OUT/'fixtures.json').read_bytes())
    assert len(fixture)==len(h.FIXTURES)==3
    for i, (f,p,expected) in enumerate(zip(fixture,h.FIXTURES,(26.30,2.06,10.57))):
        x=f['result']
        assert f['id']==p.stem and x['score']==f['reference']==expected
        assert x['fragments']==(h.ALIGN if i==1 else None)
        validate(x)
        check_awk(x,f['source_awk'])
        validate(f['electron_cloud_2017'],2017)
        if i==1:
            validate(f['unmasked'])
            validate(f['unmasked_2017'],2017)
            assert f['unmasked']['score']==2.03
        if raw:
            assert b.digest(p)==x['input_sha256']
            xml = h.BASE/f['xml_url'].removeprefix(c.UPSTREAM)
            assert b.digest(xml)==f['xml_sha256']
            tag='clashscore' if i==2 else 'score'
            assert float(c.ET.parse(xml).findtext('.//'+tag))==expected


def check_round1(raw):
    manifest = json.loads(one.MANIFEST.read_bytes())
    inputs = {r['id']:r for r in manifest}
    labels = b.rows(OUT/'round1_labels.csv')
    actual = a.records(OUT/'round1.jsonl.gz')
    assert len(labels)==len(manifest)==len(inputs)==len(actual)==39
    for row in labels:
        n = row['published_id']
        assert int(row['table'])==int(n[2]) and int(row['pdf_page'])==[5,8,9][int(n[2])-1]
        assert row['deposited_id']==(n if n in inputs else '')
        assert (n in inputs)==(row['match_status']=='exact_id')
    published = {r['published_id'] for r in labels}
    assert published-inputs.keys()=={'PZ2_Flores_1'} and inputs.keys()-published=={'PZ2_Wildauer_1'}
    for r in actual:
        s=inputs.pop(r['id'])
        validate(r)
        check_awk(r,r)
        assert s['url']==r['source_url']
        if raw:
            buf=(one.DEST/(r['id']+'.pdb')).read_bytes()
            one.check(buf,s)
            assert h.sha(buf)==r['input_sha256']
    assert not inputs


def check_external(raw):
    audit=set((ROOT/'data/audit.txt').read_text().split())
    sources=b.index(b.SOURCES)
    labels={r['PZ']+'_'+r['Groups']+'_'+r['model'] for r in b.rows(b.SCORE_TABLE)}
    overlap={sources[m]['target'] for m in audit&sources.keys()}
    actual=a.records(OUT/'external.jsonl.gz')
    posthoc=a.records(OUT/'external_2017.jsonl.gz')
    controls={r['id']:r for r in posthoc}
    assert len(overlap)==10 and len(posthoc)==len(controls)==581
    assert len(actual)==len(labels&sources.keys())==1304
    assert {r['id'] for r in actual}==labels&sources.keys()
    assert len({r['target'] for r in actual})==19 and len({r['target'] for r in posthoc})==9
    geom={r['coordinates_sha256'] for r in actual if r['id'] in audit}
    first={}
    for r in sorted(actual,key=lambda r:r['id']):
        mid=r['id']
        s=sources[mid]
        validate(r)
        assert r['target']==s['target'] and r['source_url']==s['url'] and r['git_blob_sha1']==s['git_blob_sha1']
        assert r['file']==s['file'] and r['audit_id']==(mid in audit)
        sha=r['coordinates_sha256']
        hexdigest(sha)
        assert r['target_disjoint']==(s['target'] not in overlap) and r['audit_geometry']==(sha in geom)
        assert r['representative']==first.setdefault(sha,mid)
        if a.holdout(r):
            ctrl=controls.pop(mid)
            validate(ctrl,2017)
            assert ctrl['driver_sha256']==b.digest(c.__file__)
            assert ctrl['input_sha256']==r['input_sha256'] and ctrl['target']==r['target']
        if raw:
            buf=(ROOT/s['file']).read_bytes()
            assert h.sha(buf)==r['input_sha256'] and b.coordinate_hash(buf)==sha
            assert hashlib.sha1(f'blob {len(buf)}\0'.encode()+buf).hexdigest()==r['git_blob_sha1']
    assert not controls


def verify_tables():
    for name,rows in a.tables().items():
        saved=b.rows(OUT/name)
        assert len(rows)==len(saved),name
        for row,observed in zip(rows,saved):
            assert row.keys()==observed.keys()
            for k,val in row.items():
                if isinstance(val,float):
                    assert math.isclose(val,float(observed[k]),abs_tol=1e-12,rel_tol=1e-12),(name,k)
                else:
                    assert str(val)==observed[k],(name,k)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw',action='store_true',help='also verify the optional public external PDB/XML files')
    parser.add_argument('--recomputed',action='store_true',help='accept new binaries / runtime metadata in regenerated records')
    args=parser.parse_args()
    assert b.digest(h.__file__)==b.FROZEN
    for path,sha in json.loads((OUT/'frozen_inputs.json').read_bytes()).items():
        if args.recomputed and (path.endswith(('.jsonl','.jsonl.gz','/fixtures.json'))):
            continue
        assert b.digest(ROOT/path)==sha,path
    check_fixtures(args.raw)
    check_primary()
    check_round1(args.raw)
    check_external(args.raw)
    verify_tables()
    print('PASS. Three development fixtures, 450 paired-panel states, 39 Round I files (38 matching IDs),')
    print('1,304 Round V files (581 target-disjoint representatives), seven derived tables.')
    print('Optional source files verified.' if args.raw else 'External coordinates and binaries not required for this check.')
