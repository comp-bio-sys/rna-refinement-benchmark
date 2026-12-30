#!/usr/bin/env python3
"""Retrieve the public 2012 puzzle inputs and score the frozen historical test set offline."""
from pathlib import Path
import concurrent.futures
import csv
import gzip
import hashlib
import json
import re
import sys
import urllib.request
import rnaqua4 as h
import rnaqua4_batch as b
from rnaqua4_controls import duke_check

COMMIT = '60e5f1cdc21cee6bfaf12f012d0a28c25735d45c'
REPO = 'rnapuzzles/rnapuzzles.github.io'
BASE = 'https://raw.githubusercontent.com/'+REPO+'/'+COMMIT+'/'
DEST = h.ROOT / 'work/rnaqua4/round1'
MANIFEST = h.OUT / 'round1_sources.json'


def check(data, row):
    assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest() == row['git_blob_sha1']
    assert len(data) == row['size']


def download(row):
    name = row['id']
    target = DEST / (name+'.pdb')
    expected = BASE+'data/'+name.split('_')[0]+'/pdb/'+name+'.pdb'
    assert re.fullmatch(r'PZ[123]_[a-zA-Z0-9]+_[0-9]+', name) and row['url'] == expected
    if not target.is_file():
        with urllib.request.urlopen(expected,timeout=40) as f:
            assert f.url == expected
            data = f.read(5000000)
        check(data,row)
        target.write_bytes(data)
    check(target.read_bytes(),row)
    return name


def fetch():
    DEST.mkdir(parents=True,exist_ok=True)
    if not MANIFEST.exists():
        tree = json.loads((h.ROOT/'work/puzzles/web.json').read_bytes())
        assert tree['sha'] == COMMIT and not tree['truncated']
        table = []
        for obj in tree['tree']:
            if re.fullmatch(r'data/PZ[123]/pdb/PZ[123]_[a-zA-Z0-9]+_[0-9]+\.pdb', obj['path']) and '_solution_' not in obj['path']:
                table.append(dict(id=Path(obj['path']).stem, url=BASE+obj['path'], git_blob_sha1=obj['sha'],size=obj['size']))
        assert len(table) == 39
        MANIFEST.write_text(json.dumps(table,indent=2,sort_keys=True)+'\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as executor:
        print(len(list(executor.map(download,json.loads(MANIFEST.read_bytes())))),'verified Round I source files')


def score():
    assert b.digest(h.__file__) == b.FROZEN
    rows = []
    for r in json.loads(MANIFEST.read_bytes()):
        path = DEST / (r['id']+'.pdb')
        check(path.read_bytes(),r)
        row = dict(id=r['id'],source_url=r['url'],input_sha256=b.digest(path),scorer_sha256=b.FROZEN)
        try:
            q = h.score(path)
            row.update(q)
            row.update(duke_check(path,q))
            row.update(status='ok')
        except Exception as e:
            row.update(status='failed',error=repr(e))
        rows.append(row)
    with gzip.GzipFile(filename=str(h.OUT/'round1.jsonl.gz'),mode='wb',mtime=0) as f:
        for record in rows:
            f.write((json.dumps(record,sort_keys=True,separators=(',',':'))+'\n').encode())
    print(len(rows), 'historical source files, finite and awk-checked', sum(r['status']=='ok' for r in rows))


if __name__ == '__main__':
    {'fetch':fetch,'score':score}[sys.argv[1]]()
