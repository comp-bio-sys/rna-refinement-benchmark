"""One-worker CCTBX validation of archived OpenMM coordinates, with reference masks."""
from archivevac import ROOT,W,OUT,cohort,sha,rows
import validation as v
import json,gzip

def validate():
    panel=cohort()
    reference=sorted({r['target'] for r in panel})
    audit={r['id']:r for r in rows(OUT/'run_log.csv')}
    assert len(audit)==len(panel)==57
    v.init()
    path=OUT/'validation.jsonl.gz'
    tmp=path.with_suffix('.tmp')
    n=0
    with tmp.open('wb') as stream,gzip.GzipFile(fileobj=stream,mode='wb',mtime=0,filename='') as gz:
        for stage,source,ids in [('references',ROOT/'data/references',reference),
                                 ('modern_before',ROOT/'data/models',[r['id'] for r in panel]),
                                 ('openmm',OUT/'openmm',[r['id'] for r in panel])]:
            dest=W/'validation'/stage
            dest.mkdir(exist_ok=True,parents=True)
            released={} if stage=='openmm' else {r['id']:r for r in rows(ROOT/'results/validation'/(stage+'.csv'))}
            for mid in ids:
                pdb=source/(mid+'.pdb')
                ref=ROOT/'work/validation'/stage/(mid+'.json')
                if stage=='openmm' or not ref.exists():
                    ref=dest/(mid+'.json')
                    ident,reason=v.single((pdb,mid,ref,False))
                    if reason not in ('ok','cached'):raise ValueError((ident,reason))
                record=json.loads(ref.read_bytes())
                m=record['model']
                assert m['id']==mid and record['version']==v.VERSION and record['sha256']==sha(pdb)
                if released:
                    older=released[mid]
                    assert older['sha256']==record['sha256']
                    for key in ['n_heavy','n_atoms','n_clashes','n_residues','clashscore','bond_out','angle_out','suite_out','pucker_out']:
                        assert abs(float(older[key])-m[key])<1e-10
                else:
                    assert audit[mid]['status']=='ok' and audit[mid]['output_sha256']==record['sha256']
                    print(mid,m['clashscore'],flush=True)
                payload={'stage':stage,'id':mid,'record':record}
                gz.write(json.dumps(payload,allow_nan=False,separators=(',',':')).encode()+b'\n')
                n+=1
    assert n==len(reference)+2*len(panel)
    tmp.replace(path)
    print('Packed',n,'validation records')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    validate()
