#!/usr/bin/env python3
"""Optional GET-only retrieval of the deposited Round V files omitted from the release."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import re
import time
import urllib.error
import urllib.request
import rnaqua4_batch as b
from rnaqua4_round1 import BASE


def obtain(row):
    name, target = row['id'],row['target']
    assert re.fullmatch(r'PZ[0-9]+[ab]?',target)
    assert re.fullmatch(re.escape(target)+r'_[A-Za-z0-9_.+-]+_[0-9]+',name), name
    path = b.PUZZLES / target / (name+'.pdb')
    url = row['url']
    assert path==b.ROOT/row['file'] and re.fullmatch(re.escape(BASE+'data/'+target+'/pdb/')+r'[A-Za-z0-9._+-]+\.pdb',url), name
    def validate(blob):
        assert hashlib.sha1(f'blob {len(blob)}\0'.encode()+blob).hexdigest()==row['git_blob_sha1'], name
    if path.exists():
        validate(path.read_bytes())
        return 0
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url,timeout=60) as response:
                assert response.url==url
                buf = response.read(5000000)
            validate(buf)
            path.parent.mkdir(parents=True,exist_ok=True)
            with path.open('xb') as f:
                f.write(buf)
            return 1
        except (urllib.error.URLError,TimeoutError):
            if attempt==2:
                raise
            time.sleep(2**attempt)


def plan():
    assert b.digest(b.SOURCES)=='6aa6d258a73bbb12708f932f091e75785f85e0187dad2ca46ab7f5414bbd36a4'
    labels={r['PZ']+'_'+r['Groups']+'_'+r['model'] for r in b.rows(b.SCORE_TABLE)}
    files=b.index(b.SOURCES)
    selected=[files[n] for n in sorted(files.keys()&labels)]
    assert len(selected)==1304
    return selected


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    with ThreadPoolExecutor(max_workers=2) as ex:
        print(sum(ex.map(obtain,plan())),'new raw inputs, 1304 source hashes verified')
