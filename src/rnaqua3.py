"""Public metadata and template checks. Offline tests mount upstream fixtures only."""
from pathlib import Path
import collections,datetime,hashlib,io,json,math,re,subprocess,sys
import urllib.request,urllib.parse,zipfile,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/rnaqua3'
SOURCE=ROOT/'tools/rnmore/lib/rnaqua'
HELPER=ROOT/'tools/rnadvisor/rnadvisor/scoring_function/clash/clash_helper.py'
PIN='e75051d9751bd0977d4ca385efb443487e6c0094'
BIN='7bdede797e7da1d9dbaece82be3083951a0f25d9'
IMAGE='sayby77/rnadvisor-clash-slim@sha256:010ae863c052cc8be2f4f434f3edfa2d778a36c6462b436f8236dccdebfc9a97'
JAR='810f5d29fbb3698d5525c724f6c89f10bce11976907982d1b4c5df4c910df524'
TEMPLATES='https://domgen.cs.put.poznan.pl/PUTWSs/services/rnalyzer/templates'
SCORES=SOURCE/'src/test/resources/edu/put/ma/SINGLE-STRUCTURE-ANALYSIS/SCORES'
SAMPLES={'continuous-models':('4_adamiak_1_rpr','4545345ee2bbe87d9a0dc2915945932cefb5b5b8d2c2a0e0240c4197db5579de',
         'd072f63bf83c9e59318598ac2edfff101269da0d20a4ff5536f78a0e84679d56',26.3),
         'incontinuous-models':('14_ChenPostExp_1_rpr','c4074904cc0f32753c00a9f57ad071b48db9369f383f3bbde00edb4d2245cc2a',
         '05e31180994b0e7b891ab3e7013c02c16a890c05252beffea39ee40d63e0125d',2.06)}
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(f):return sha(f.read_bytes())
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def save(file,x):
    OUT.mkdir(exist_ok=True,parents=True)
    t=OUT/(file+'.tmp')
    t.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n')
    t.replace(OUT/(file+'.json'))
def load(file):return json.loads((OUT/(file+'.json')).read_bytes())
def check_inputs():
    assert not SOURCE.is_symlink() and (SOURCE/'src').is_dir()
    assert subprocess.check_output(['git','-C',str(SOURCE),'rev-parse','HEAD'],text=True).strip()==PIN
    assert digest(HELPER)=='a51cf695f49a9d7285226e53d1cba14deee1005eed7c178a4bb470f63c0e019e'
    for k,(stem,d1,d2,value) in SAMPLES.items():
        pdb=SCORES/'CLASH-SCORE'/k/(stem+'.pdb')
        xml=SCORES/'CLASH-SCORE/expected'/k/(stem+'.xml')
        assert not pdb.is_symlink() and not xml.is_symlink()
        assert digest(pdb)==d1 and digest(xml)==d2
        e=ET.fromstring(xml.read_bytes())
        assert e.findtext('.//filename')==pdb.name and float(e.findtext('.//score'))==value
        yield k,pdb,xml,value

def endpoint():
    """Only GET the source-derived URI with standard certificate and host checks."""
    a=(SOURCE/'src/main/java/edu/put/ma/Assessment.java').read_text()
    b=(SOURCE/'src/main/java/edu/put/ma/utils/ServicesProvider.java').read_text()
    c=(SOURCE/'src/main/resources/edu/put/ma/app.properties').read_text()
    host=c.split('servicesProvider=')[1].strip()
    prefix=re.search(r'String PUTWSS = "([^"]+)"',b)[1]
    path=re.findall(r'path\("([^"]+)"\)',a.split('private String getTemplates()')[1].split('}')[0])
    assert '/'.join([host,prefix,*path])==TEMPLATES and 'getDefaultTrustManager()' in b
    data={'url':TEMPLATES,'utc':now(),'method':'GET','accept':'text/plain','request_body_bytes':0,
          'follow_redirects':False,'certificate_validation':True,'coordinates_sent':0}
    cmd=['curl','-q','--silent','--show-error','--proto','=https','--max-time','25','--max-filesize','5242880',
         '-H','Accept: text/plain','--request','GET','-w','\n%{response_code}|%{size_download}|%{content_type}',TEMPLATES]
    z=subprocess.run(cmd,capture_output=True,timeout=35)
    body,sep,out=z.stdout.rpartition(b'\n')
    assert sep
    status,size,mime=out.decode().split('|',2)
    assert int(size)==len(body)
    data.update(curl_exit=z.returncode,http_status=int(status) or None,content_type=mime or None,
                body_bytes=len(body),body_sha256=sha(body) if body else None)
    if z.returncode:
        data['curl_error']=next((s for s in z.stderr.decode(errors='replace').splitlines() if s.startswith('curl: (60) SSL certificate problem:')),None)
    if z.returncode==60:
        server=urllib.parse.urlparse(TEMPLATES).hostname
        proc=subprocess.run(['openssl','s_client','-connect',server+':443','-servername',server,
                             '-verify_return_error','-verify_hostname',server],input=b'',capture_output=True,timeout=30)
        err=proc.stderr.decode(errors='replace')
        data.update(openssl_exit=proc.returncode,chain_checks=[line.strip() for line in err.splitlines()
            if line.startswith(('depth=','verify error:','notAfter='))])
    if not z.returncode and int(status)==200:
        data['candidate_three_field_lines']=sum(line.count(b';')==2 for line in body.splitlines())
    save('template_get',data)
    print(json.dumps(data,indent=2))

def fetch(url):
    assert url.startswith(('https://api.github.com/','https://pypi.org/','https://raw.githubusercontent.com/',
                           'https://github.com/mantczak/rnaqua/releases/download/'))
    with urllib.request.urlopen(url,timeout=30) as f:
        assert f.status==200 and f.url.startswith('https://')
        b=f.read(20_000_001)
        assert len(b)<=20_000_000
        return b

def sources():
    """Record public metadata and compare the release ZIP with the Docker JAR."""
    list(check_inputs())
    def js(s):return json.loads(fetch('https://api.github.com/'+s))
    def raw(repo,commit,p):return fetch('https://raw.githubusercontent.com/'+repo+'/'+commit+'/'+p)
    data={'utc':now(),'sources':[],'rnaqua_releases':[]}
    data['rnadvisor_pypi']=json.loads(fetch('https://pypi.org/pypi/rnadvisor/json'))['info']['version']
    for repo,ref in [('mantczak/rnaqua','master'),('mantczak/rnaqua','develop'),('mantczak/rnaqua','v1.1'),
                     ('RNApolis/rnaqua','master'),('RNA-Puzzles/rnaqua','master'),('EvryRNA/rnadvisor','v2')]:
        tree=js('repos/'+repo+'/git/trees/'+ref+'?recursive=1')
        assert not tree['truncated']
        commit=tree['sha']
        files=sorted(x['path'] for x in tree['tree'] if x['type']=='blob')
        info={'repo':repo,'ref':ref,'commit':commit,'file_count':len(files)}
        if repo.endswith('rnaqua'):
            cfg,provider,assess=[raw(repo,commit,s) for s in ('src/main/resources/edu/put/ma/app.properties',
                'src/main/java/edu/put/ma/utils/ServicesProvider.java','src/main/java/edu/put/ma/Assessment.java')]
            info.update(provider=cfg.decode().split('servicesProvider=')[1].strip(),
                        prefix=re.search(r'String PUTWSS = "([^"]+)"',provider.decode())[1],
                        fetches_templates=b'.path("templates")' in assess,
                        sends_structures=b'.put(Entity.xml(structuresSet))' in assess,
                        java_sources=sum(f.endswith('.java') and f.startswith('src/main/') for f in files),
                        war_or_ear=[f for f in files if f.lower().endswith(('.ear','.war'))],
                        assessment_sha256=sha(assess),provider_sha256=sha(provider))
            if repo=='mantczak/rnaqua' and ref=='master':
                info['main_files']=[p for p in files if p.startswith('src/main/')]
                assert commit==PIN and digest(SOURCE/'src/main/java/edu/put/ma/Assessment.java')==sha(assess)
                assert digest(SOURCE/'src/main/java/edu/put/ma/utils/ServicesProvider.java')==sha(provider)
            if ref=='v1.1':assert commit==BIN
        else:
            d=raw(repo,commit,'dockerfiles/clash.dockerfile')
            h=raw(repo,commit,'src/rnadvisor/scoring_function/clash/clash_helper.py')
            info.update(dockerfile_sha256=sha(d),clash_helper_sha256=sha(h),matches_installed_helper=sha(h)==digest(HELPER),
                        dockerfile_url=re.search(r'https://github.com/[^ ]+rnaqua-binary.zip',d.decode())[0])
        data['sources'].append(info)
    for r in js('repos/mantczak/rnaqua/releases'):
        data['rnaqua_releases'].append(dict(tag=r['tag_name'],published=r['published_at'],
                                          assets=[x['name'] for x in r['assets']]))
    data['rnaqua_author_repos']=[q['name'] for q in js('users/mantczak/repos?per_page=100')]
    data['rnapolis_repos']=[q['name'] for q in js('orgs/RNApolis/repos?per_page=100')]
    url='https://github.com/mantczak/rnaqua/releases/download/v1.1/rnaqua-binary.zip'
    assert data['sources'][-1]['dockerfile_url']==url
    b=fetch(url)
    with zipfile.ZipFile(io.BytesIO(b)) as archive:
        p,=[x for x in archive.namelist() if x.endswith('/lib/rnaqua.jar')]
        assert archive.getinfo(p).file_size<25_000_000
        jar=archive.read(p)
    data['binary']=dict(url=url,zip_sha256=sha(b),jar_sha256=sha(jar),matches_pinned_image=sha(jar)==JAR)
    save('upstream',data)
    print('Public sources checked',data['binary'])

def local():
    """Run the study's independent MolProbity pipeline unchanged on both upstream fixtures."""
    import validation
    validation.init()
    res=[]
    for group,pdb,xml,value in check_inputs():
        atoms=[l for l in pdb.read_text().splitlines() if l.startswith('ATOM  ')]
        occ=dict(collections.Counter(l[54:60].strip() for l in atoms))
        rec=dict(name=pdb.name,group=group,sha256=digest(pdb),expected_xml_sha256=digest(xml),
                 archived_clashscore=value,occupancy_counts=occ,heavy_atoms=len(atoms),study_molprobity=None)
        if group=='continuous-models':
            same=SCORES/'MOLPROBITY-SCORES'/group/pdb.name
            gold=SCORES/'MOLPROBITY-SCORES/expected'/group/(pdb.stem+'.json')
            assert digest(same)==digest(pdb)
            rec['archived_molprobity_json_sha256']=digest(gold)
            rec['archived_molprobity_clashscore']=float(json.loads(gold.read_text())['structure']['clashscore'])
            assert rec['archived_molprobity_clashscore']==value
        try:
            q=validation.measure(pdb,pdb.stem,verify=True)['model']
        except ValueError as exc:
            assert group=='incontinuous-models' and set(occ)=={'0.00'} and 'occupancy' in str(exc)
            rec['reason']=str(exc)
        else:
            assert q['n_heavy']==len(atoms)
            rec['study_molprobity']={k:q[k] for k in ('clashscore','n_clashes','n_atoms','n_hydrogen','n_heavy','n_residues')}
        res.append(rec)
    save('fixtures',dict(pipeline_sha256=digest(ROOT/'src/validation.py'),rnaqua_source_commit=PIN,controls=res))
    print('Local MolProbity test',[(r['name'],r['study_molprobity']) for r in res])

# Execute only within a Docker container with --network=none and a read-only root.
CODE=r"""
import sys,hashlib,subprocess,json,zipfile,math,re
from pathlib import Path
sys.path.insert(0,'/host')
from rnadvisor.scoring_function.clash.clash_helper import ClashHelper
p=Path('lib/rnaqua/rnaqua-binary/lib/rnaqua.jar')
z=zipfile.ZipFile(p)
app=[n for n in z.namelist() if n.startswith('edu/put/ma/') and n.endswith('.class')]
def props(key):
    return dict(s.split('=',1) for s in z.read(key).decode().splitlines() if '=' in s)
data=dict(jar_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
      jar_version=props('META-INF/maven/edu.put.ma/rnaqua/pom.properties')['version'],
      config=props('edu/put/ma/app.properties'),application_classes=sorted(app),
      packaged_lib=sorted(x.name for x in p.parent.iterdir()),tests=[])
for i in [0,1]:
    fixture='/sample'+str(i)+'.pdb'
    expected='/gold'+str(i)+'.xml'
    output='/tmp/raw'+str(i)+'.xml'
    assert not Path(output).exists()
    score=ClashHelper.get_clash_score(expected)
    proc=subprocess.run(['lib/rnaqua/rnaqua-binary/bin/rnaqua.sh','--command','CLASH-SCORE',
          '--single-model-file-path',fixture,'--output-file-path',output],capture_output=True,timeout=60)
    msg=(proc.stdout+proc.stderr).decode(errors='replace')
    err=[line.strip() for line in msg.splitlines() if 'UnknownHostException' in line]
    assert err and 'Assessment.getTemplates' in msg and 'domgen.cs.put.poznan.pl' in msg
    result=ClashHelper.compute_clash(fixture,'/tmp/helper'+str(i)+'.xml')
    assert math.isnan(result)
    data['tests'].append(dict(archived_xml_parsed=score,raw_exit=proc.returncode,raw_xml=Path(output).exists(),
                        result='NaN',error=err[-1],origin='Assessment.getTemplates'))
print(json.dumps(data))
"""

def offline():
    cmd=['docker','run','--rm','--pull=never','--platform','linux/amd64','--network','none','--read-only',
         '--cap-drop','ALL','--security-opt','no-new-privileges','--cpus=1','--memory=768m','-e','PYTHONDONTWRITEBYTECODE=1',
         '--tmpfs','/tmp:rw,size=64m','--tmpfs','/app/tmp:rw,size=64m',
         '-v',f'{ROOT}/tools/rnadvisor/rnadvisor:/host/rnadvisor:ro']
    fixtures=list(check_inputs())
    for i,(_,pdb,xml,value) in enumerate(fixtures):
        cmd+=['-v',f'{pdb}:/sample{i}.pdb:ro','-v',f'{xml}:/gold{i}.xml:ro']
    cmd+=['--entrypoint','python3',IMAGE,'-B','-c',CODE]
    z=subprocess.run(cmd,capture_output=True,text=True,timeout=180)
    if z.returncode:raise RuntimeError(z.stderr[-700:]+z.stdout[-700:])
    data=json.loads(z.stdout.strip().splitlines()[-1])
    assert data['jar_sha256']==JAR
    data.update(network='none',image=IMAGE,study_files_mounted=0,helper_sha256=digest(HELPER))
    for sample,(_,pdb,xml,value) in zip(data['tests'],fixtures):
        assert sample['archived_xml_parsed']==value
        assert sample['raw_exit']!=0 and not sample['raw_xml']
        sample.update(fixture=pdb.name,fixture_sha256=digest(pdb),xml_sha256=digest(xml))
    save('offline',data)
    print('Offline tests',data['tests'])

def verify():
    """Check the released records offline. A newly repaired endpoint warrants a new assessment."""
    a,b,c,d=[load(k) for k in ('template_get','upstream','offline','fixtures')]
    assert a['method']=='GET' and a['url']==TEMPLATES and a['certificate_validation'] and not a['follow_redirects']
    assert a['request_body_bytes']==a['coordinates_sent']==a['body_bytes']==0
    assert a['http_status'] is None and a['curl_exit']==60 and a['openssl_exit']!=0
    assert 'verify error:num=10:certificate has expired' in a['chain_checks']
    assert 'notAfter=Sep 23 07:25:38 2026 GMT' in a['chain_checks']
    assert b['rnadvisor_pypi']=='2.1.8' and b['binary']['jar_sha256']==JAR==c['jar_sha256']
    assert b['binary']['matches_pinned_image'] and b['binary']['url']==b['sources'][-1]['dockerfile_url']
    assert b['sources'][-1]['clash_helper_sha256']==c['helper_sha256']
    assert b['sources'][-1]['matches_installed_helper'] and len(b['sources'])==6
    assert b['sources'][0]['commit']==PIN==d['rnaqua_source_commit'] and b['sources'][2]['commit']==BIN
    for s in b['sources'][:-1]:
        assert s['provider']==c['config']['servicesProvider'] and s['prefix']=='PUTWSs'
        assert TEMPLATES==s['provider']+'/'+s['prefix']+'/services/rnalyzer/templates'
        assert s['fetches_templates'] and s['sends_structures'] and not s['war_or_ear']
    assert c['network']=='none' and c['image']==IMAGE and c['study_files_mounted']==0
    assert c['packaged_lib']==['rnaqua.jar'] and len(c['application_classes'])==47
    assert d['pipeline_sha256']==digest(ROOT/'src/validation.py')
    assert len(d['controls'])==len(c['tests'])==2
    for u,v in zip(d['controls'],c['tests']):
        stem,pdb,xml,value=SAMPLES[u['group']]
        assert u['name']==v['fixture']==stem+'.pdb'
        assert u['sha256']==v['fixture_sha256']==pdb and u['expected_xml_sha256']==v['xml_sha256']==xml
        assert u['archived_clashscore']==v['archived_xml_parsed']==value
        assert v['raw_exit']==1 and not v['raw_xml'] and v['result']=='NaN'
        assert 'UnknownHostException: domgen.cs.put.poznan.pl' in v['error'] and v['origin']=='Assessment.getTemplates'
        q=u['study_molprobity']
        if q:
            assert u['group']=='continuous-models' and u['archived_molprobity_clashscore']==value
            assert q['n_atoms']==q['n_heavy']+q['n_hydrogen'] and q['n_heavy']==u['heavy_atoms']
            assert math.isclose(1000*q['n_clashes']/q['n_atoms'],q['clashscore']) and round(q['clashscore'],1)!=value
        else:assert u['group']=='incontinuous-models' and u['occupancy_counts']=={'0.00':1310}
    print('Verified two XML positive controls, two offline client failures, the endpoint evidence and independent fixture checks.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    fn={'sources':sources,'endpoint':endpoint,'local':local,'offline':offline,'verify':verify}
    if len(sys.argv)!=2 or sys.argv[1] not in fn:raise SystemExit('Use sources, endpoint, local, offline or verify')
    fn[sys.argv[1]]()
