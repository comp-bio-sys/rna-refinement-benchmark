"""Portable, standard-library-only verification of the released fresh RNAdvisor checks."""
from pathlib import Path
import collections,csv,gzip,hashlib,itertools,json,math,re,statistics,sys
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'results/fresh'
O=ROOT/'results/rnfresh'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def index(rows,*names):
    d={tuple(r[k] for k in names):r for r in rows}
    assert len(d)==len(rows)
    return d
def records(p):
    with gzip.open(O/p,'rt') as f:return index([json.loads(l) for l in f],'pdb')
def equal(a,b,tol=1e-12):
    return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)
def xyz(p):
    a={}
    for line in p.read_text().splitlines():
        if not line.startswith('ATOM  '):continue
        key=(int(line[22:26]),line[17:20].strip(),line[12:16].strip())
        assert key not in a and line[21]=='A' and line[76:78].strip() in ('C','N','O','P')
        a[key]=tuple(float(line[i:i+8]) for i in [30,38,46])
    return a

def fit_rmsd(a,b):
    """Quaternion fit with Jacobi rotations, independent of the two SVD fits."""
    n=len(a)
    def center(x):
        mean=[math.fsum(t)/n for t in zip(*x)]
        return [tuple(x-y for x,y in zip(p,mean)) for p in x]
    a,b=center(a),center(b)
    xx,xy,xz,yx,yy,yz,zx,zy,zz=[math.fsum(p[i]*q[j] for p,q in zip(a,b))
                                 for i in range(3) for j in range(3)]
    m=[[xx+yy+zz,yz-zy,zx-xz,xy-yx],[yz-zy,xx-yy-zz,xy+yx,xz+zx],
       [zx-xz,xy+yx,yy-xx-zz,yz+zy],[xy-yx,xz+zx,yz+zy,zz-xx-yy]]
    for iteration in range(100):
        p,q=max(itertools.combinations(range(4),2),key=lambda ij:abs(m[ij[0]][ij[1]]))
        if abs(m[p][q])<1e-12:break
        phi=.5*math.atan2(2*m[p][q],m[q][q]-m[p][p])
        c,s=math.cos(phi),math.sin(phi)
        for i in range(4):
            x,y=m[i][p],m[i][q]
            m[i][p],m[i][q]=c*x-s*y,s*x+c*y
        for j in range(4):
            x,y=m[p][j],m[q][j]
            m[p][j],m[q][j]=c*x-s*y,s*x+c*y
        m[p][q]=m[q][p]=0.
    else:raise ArithmeticError('Jacobi iteration failed')
    total=math.fsum(v*v for point in a+b for v in point)
    return math.sqrt((total-2*max(m[i][i] for i in range(4)))/n)

def coordinates(model,ref,s,primary):
    a,b=xyz(model),xyz(ref)
    assert a.keys()==b.keys() and len(a)==int(s['n_heavy'])
    x,y=[a[k] for k in b],list(b.values())
    assert equal(fit_rmsd(x,y),s['primary_rmsd_A'],1e-8)
    residue=[k[0] for k in b]
    n=0;hits=0
    for i,j in itertools.combinations(range(len(b)),2):
        if residue[i]==residue[j]:continue
        d=math.dist(y[i],y[j])
        if d<=15.:
            gap=abs(math.dist(x[i],x[j])-d)
            n+=1
            hits+=(gap<.5)+(gap<1.)+(gap<2.)+(gap<4.)
    assert n==int(primary['n_contacts']) and equal(hits/(4*n),s['primary_lddt'])

def interactions(text):
    """Independently count retained contacts for the canonical chain A inputs."""
    state=None;contacts=set();bases=[]
    for line in text.splitlines():
        if line.startswith('Residue conformations'):state='residues';continue
        if line.startswith(('Adjacent stackings','Non-Adjacent stackings')):state='stack';continue
        if line.startswith('Base-pairs'):state='pair';continue
        if state=='residues':
            m=re.match(r'^A(\d+) : ([ACGU]) ',line)
            if m:bases.append((int(m[1]),m[2]))
            continue
        m=re.match(r'^A(\d+)-A(\d+) : (.+)',line)
        if not m:continue
        i,j=sorted([int(m[1]),int(m[2])])
        if state=='stack':
            turn=re.findall(r'inward|upward|downward|outward',m[3])
            if turn:contacts.add(('stack',i,j,turn[-1]))
        elif state=='pair':
            q=re.match(r"^\w+-\w+ ([\w']+)/([\w']+).*pairing (?:parallel|antiparallel) (cis|trans)",m[3])
            if q:
                sides=q[1][0].upper()+q[2][0].upper()
                if all(c in 'WHS' for c in sides):
                    contacts.add(('wc' if sides=='WW' and q[3]=='cis' else 'nwc',i,j,sides+q[3]))
    assert contacts and bases and [n for n,_ in bases]==list(range(1,len(bases)+1))
    return contacts,bases

def run(partial=False):
    screen={r['id']:r for r in read(F/'screening.csv') if r['status']=='eligible'}
    state=index(read(F/'states.csv'),'id','stage')
    matched=index(read(F/'matched.csv'),'id','protocol')
    actual=index(read(O/'states.csv'),'id','stage')
    paired=index(read(O/'paired.csv'),'id','protocol')
    supplied=index(read(F/'paired.csv'),'id','protocol')
    runs=index(read(F/'run_log.csv'),'id','stage')
    assert set(actual)<=set(state) and set(paired)<=set(supplied)
    before={i for i,t in actual if t=='before'}
    if not partial:
        assert set(actual)==set(state) and set(paired)==set(supplied)==set(matched)
        assert before==set(screen)
        assert len(actual)==90 and len(paired)==60 and len(before)==30
        assert len({r['target'] for r in screen.values()})==10
    assert {(i,k) for i,k in actual if k!='before'}==set(paired)
    assert {k for k,r in runs.items() if r['status']=='ok' and k[0] in before}==set(paired)
    mc=records('mc_records.jsonl.gz');ost=records('ost_records.jsonl.gz')
    assert len(ost)==len(actual)
    assert len(mc)==len(actual)+len({s['target'] for s in actual.values()})
    parsed={k:interactions(v['stdout']) for k,v in mc.items()}
    for (mid,stage),s in actual.items():
        p=ROOT/s['source'];ref=ROOT/s['reference'];origin=screen[mid]
        assert s['method']==origin['method'] and s['precision']==origin['precision'] and s['group']==origin['group']
        assert s['target']==origin['target'] and int(s['seed'])==int(origin['seed'])
        labels={('Boltz-2','bf16-mixed'):'boltz_older' if s['group']=='older' else 'boltz_mixed_bf16',
                ('Boltz-2','32-true'):'boltz_full_fp32',('Boltz-2','sampling-fp32'):'boltz_sampler_fp32',
                ('Chai-1','as exported'):'chai_portable'}
        assert s['condition']==labels[s['method'],s['precision']]
        assert sha(p)==s['sha256']==state[mid,stage]['sha256']
        assert sha(ref)==s['ref_sha256']==origin['reference_sha256']==sha(ROOT/'data/references'/ref.name)
        assert sha(ROOT/origin['source'])==origin['sha256']
        if stage=='before':assert s['sha256']==origin['normalized_sha256']
        else:
            assert runs[mid,stage]['output_sha256']==s['sha256']
            assert runs[mid,stage]['input_sha256']==origin['normalized_sha256']
        v=json.loads((F/'validation'/stage/(mid+'.json')).read_bytes())
        assert v['sha256']==s['sha256']
        for k,r in [('clashscore','cctbx_clashscore'),('n_atoms','probe_atoms'),('n_clashes','raw_clashes'),('n_residues','n_residues'),('n_heavy','n_heavy')]:
            assert equal(s[r],v['model'][k]) and equal(s[r],state[mid,stage][k])
        assert equal(s['cctbx_clashscore'],int(s['raw_clashes'])*1000/int(s['probe_atoms']))
        for k,r in [('lddt','primary_lddt'),('rmsd','primary_rmsd_A'),('inf','barnaba_inf')]:
            assert equal(s[r],state[mid,stage][k])
        coordinates(p,ref,s,state[mid,stage])
        assert equal(s['rnadvisor_rmsd_A'],s['primary_rmsd_A'],1e-4)
        assert equal(abs(float(s['rnadvisor_rmsd_A'])-float(s['primary_rmsd_A'])),s['abs_rmsd_difference_A'])
        model,reference=(s['pdb'],),(s['refpdb'],)
        for key,digest in [(model,'mcout_sha256'),(reference,'ref_mcout_sha256')]:
            assert hashlib.sha256(mc[key]['stdout'].encode()).hexdigest()==s[digest]
        a,na=parsed[model];b,nb=parsed[reference]
        assert na==nb and len(na)==int(s['n_residues'])
        for kind in ['all','wc','nwc','stack']:
            x,y=[{u for u in vals if kind=='all' or u[0]==kind} for vals in (a,b)]
            n,m,c=len(x),len(y),len(x&y)
            assert [int(s['mc_'+kind+'_'+q]) for q in ['n_model','n_ref','tp']]==[n,m,c],(mid,stage,kind)
            if n*m:assert equal(s['mc_inf_'+kind],c/math.sqrt(n*m))
            else:assert kind!='all' and not s['mc_inf_'+kind]
        origin=ost[model];helper=origin['helper'];controls=origin['controls']
        assert all(origin[k]==s[k] for k in ('sha256','ref_sha256','pdb','refpdb'))
        assert helper['status']=='SUCCESS' and helper['ost_version']=='2.9.2' and helper['chain_mapping']=={'A':'A'}
        assert not helper['lddt_no_stereochecks'] and not helper['inconsistent_residues'] and helper['lddt_inclusion_radius']==15
        assert helper['model']=='/in/'+s['pdb'] and helper['reference']=='/in/'+s['refpdb']
        assert helper['aln'][0].splitlines()[1]==helper['aln'][0].splitlines()[3]
        assert equal(helper['lddt'],s['rnadvisor_lddt']) and equal(helper['bb_lddt'],s['rnadvisor_bb'])
        for k in ['fixed','symmetry','bb']:assert equal(controls[k],s['ost_'+k])
        assert round(controls['bb'],3)==helper['bb_lddt']
        assert equal(round(controls['symmetry'],3),s['ost_symmetry_rounded'])
        assert equal(controls['fixed'],s['primary_lddt'],1e-4)
        assert equal(abs(controls['fixed']-float(s['primary_lddt'])),s['abs_ost_fixed_difference'])
        for role in ['model','reference']:
            for key in ['clashes','bad_bonds','bad_angles']:
                assert len(helper[role+'_'+key])==int(s['ost_'+role+'_'+key])
    metrics=[k[6:] for k in next(iter(paired.values())) if k.startswith('delta_')]
    assert len(metrics)==15
    groups=collections.defaultdict(list)
    for (mid,stage),r in paired.items():
        q=supplied[mid,stage];s=matched[mid,stage]
        for field in ('id','target','method','group','precision','seed','condition'):
            assert r[field]==actual[mid,'before'][field]==actual[mid,stage][field]
        groups[r['condition'],stage].append(r)
        for k in metrics:
            x,y,d=[float(r[tag+'_'+k]) for tag in ('before','after','delta')]
            if k=='angle_pct':
                assert equal(x,s['angle_pct_before']) and equal(y,s['angle_pct_after'])
            elif k=='angle_mae':
                assert equal(x,q['angle_mae_before']) and equal(y,q['angle_mae_after'])
            else:
                assert equal(x,actual[mid,'before'][k]) and equal(y,actual[mid,stage][k])
            assert equal(y-x,d)
    summary=index(read(O/'summary.csv'),'condition','protocol','metric')
    assert len(summary)==len(groups)*len(metrics)
    for (g,stage,k),r in summary.items():
        group=groups[g,stage]
        assert len(group)==int(r['runs']) and len(set(x['target'] for x in group))==int(r['targets'])
        for tag in ['before','after','delta']:
            vals=[float(x[tag+'_'+k]) for x in group]
            assert equal(statistics.median(vals),r['median_'+('change' if tag=='delta' else tag)])
        if k in ['primary_rmsd_A','rnadvisor_rmsd_A','cctbx_clashscore','raw_clashes','angle_pct','angle_mae']:vals=[-x for x in vals]
        assert [sum(x>0 for x in vals),sum(x==0 for x in vals),sum(x<0 for x in vals)]==[int(r[k]) for k in ['improved','tied','worse']]
    contrasts=index(read(O/'precision_pairs.csv'),'target','seed','protocol')
    for (target,seed,stage),r in contrasts.items():
        a,b=[paired[r[k+'_id'],stage] for k in ['mixed','full']]
        assert a['seed']==b['seed']==seed and a['target']==b['target']==target
        assert (a['condition'],b['condition'])==('boltz_mixed_bf16','boltz_full_fp32')
        for k in metrics:
            x=float(a['delta_'+k]);y=float(b['delta_'+k])
            assert equal(x,r['mixed_delta_'+k]) and equal(y,r['full_delta_'+k])
            assert equal(x-y,r['mixed_minus_full_delta_'+k])
    if not partial:
        assert len(contrasts)==16 and len({t for t,seed,k in contrasts})==4
        assert set(contrasts)==set(itertools.product({t for t,seed,k in contrasts},('1','2'),('qrnas','openmm')))
    print('Verified',len(before),'runs,',len(actual),'states,',len(mc),'MC-Annotate records,',len(paired),'refinement pairs and',len(contrasts),'precision contrasts.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    run('--partial' in sys.argv)
