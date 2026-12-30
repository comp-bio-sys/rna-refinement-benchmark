#!/usr/bin/env python3
"""Verify the installed Python sources against the published Chai Lab wheel."""
from pathlib import Path
import hashlib, json, zipfile, subprocess, sys
from chai_fetch import root, data, tools, digest
def main():
    wheel=tools/'chai_lab-0.6.1-py3-none-any.whl'
    expected='b49dfffec7d6962bb1bccd24d030b01d9f097122b7e9c4007b383f56bb8e60ee'
    assert digest(wheel)==expected
    site=Path(subprocess.check_output([tools/'venv/bin/python','-B','-c','import sysconfig;print(sysconfig.get_path("purelib"))'],text=True).strip())
    with zipfile.ZipFile(wheel) as z:
        originals={n:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('chai_lab/') and n.endswith('.py')}
    installed={str(p.relative_to(site)):digest(p) for p in (site/'chai_lab').rglob('*.py')}
    if originals!=installed:raise ValueError('Package source mismatch')
    info=dict(release='chai_lab==0.6.1',wheel=wheel.name,wheel_sha256=expected,
              wheel_url='https://files.pythonhosted.org/packages/29/d1/6f0e38e2cf094da160640ae985baf9a330af53a98a1360bca534bae52f58/chai_lab-0.6.1-py3-none-any.whl',
              source_file_count=len(installed),source_sha256=installed,source_matches_wheel=True)
    (data/'source_integrity.json').write_text(json.dumps(info,indent=2,sort_keys=True)+'\n')
    print(len(installed),'Python sources match the official wheel')
if __name__=='__main__':main()
