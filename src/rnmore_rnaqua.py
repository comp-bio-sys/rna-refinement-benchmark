"""Reproduce the RNAQUA offline-availability test using only its public test fixture."""
from pathlib import Path
import hashlib, json,subprocess
ROOT=Path(__file__).resolve().parents[1]
PDB=ROOT/'tools/rnmore/lib/rnaqua/src/test/resources/edu/put/ma/SINGLE-STRUCTURE-ANALYSIS/SCORES/CLASH-SCORE/continuous-models/4_adamiak_1_rpr.pdb'
IMG='sayby77/rnadvisor-clash-slim@sha256:010ae863c052cc8be2f4f434f3edfa2d778a36c6462b436f8236dccdebfc9a97'
SHA='4545345ee2bbe87d9a0dc2915945932cefb5b5b8d2c2a0e0240c4197db5579de'
CODE="""
import sys, hashlib, subprocess, json, os, math
sys.path.insert(0,"/host")
from rnadvisor.scoring_function.clash.clash_helper import ClashHelper
exe="lib/rnaqua/rnaqua-binary/bin/rnaqua.sh"
r=subprocess.run([exe,"--command","CLASH-SCORE","--single-model-file-path","/fixture.pdb","--output-file-path","/tmp/raw.xml"],capture_output=True,timeout=60)
log=(r.stdout+r.stderr).decode(errors="replace")
reason=[line.strip() for line in log.splitlines() if 'UnknownHostException' in line]
assert r.returncode!=0 and not os.path.exists('/tmp/raw.xml') and reason and 'domgen.cs.put.poznan.pl' in log
assert 'Assessment.getTemplates' in log
result=ClashHelper.compute_clash('/fixture.pdb','/tmp/helper.xml')
assert math.isnan(result)
print(json.dumps(dict(raw_exit=r.returncode,raw_xml_produced=os.path.exists('/tmp/raw.xml'),
                      helper_result='NaN',error=reason[-1],origin='edu.put.ma.Assessment.getTemplates',
                      jar_sha256=hashlib.sha256(open('lib/rnaqua/rnaqua-binary/lib/rnaqua.jar','rb').read()).hexdigest())))
"""
def main():
    if not __debug__:raise SystemExit('Run without -O')
    assert hashlib.sha256(PDB.read_bytes()).hexdigest()==SHA and not PDB.is_symlink()
    cmd=['docker','run','--rm','--platform','linux/amd64','--network','none','--read-only','--cap-drop','ALL',
         '--security-opt','no-new-privileges','--cpus=1','--memory=768m','-e','PYTHONDONTWRITEBYTECODE=1',
         '--tmpfs','/tmp:rw,size=64m','--tmpfs','/app/tmp:rw,size=64m','-v',f'{PDB}:/fixture.pdb:ro',
         '-v',f'{ROOT}/tools/rnadvisor/rnadvisor:/host/rnadvisor:ro','--entrypoint','python3',IMG,'-c',CODE]
    result=subprocess.run(cmd,text=True,capture_output=True,timeout=150)
    if result.returncode:
        raise RuntimeError(result.stdout[-1000:]+result.stderr[-1000:])
    row=json.loads(result.stdout.strip().splitlines()[-1])
    row.update(network='none',image=IMG,fixture=PDB.name,fixture_sha256=SHA,study_files_mounted=0,
               rnaqua_source_commit='e75051d9751bd0977d4ca385efb443487e6c0094')
    p=ROOT/'results/rnmore/rnaqua_offline.json'
    p.write_text(json.dumps(row,indent=2,sort_keys=True)+'\n')
    print(p.read_text())
if __name__=='__main__':main()
