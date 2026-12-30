"""Public metadata only. Compare CASP RNA and complex provenance. Never rescore predictions."""
from pathlib import Path
import csv,datetime,hashlib,json,math,re,subprocess,sys,urllib.parse
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/casp3'
D=OUT/'provenance.json'
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url):
    assert url.startswith(('https://predictioncenter.org/casp16/target.cgi?target=M',
        'https://files.rcsb.org/download/','https://search.rcsb.org/rcsbsearch/v2/query?json=',
        'https://data.rcsb.org/rest/v1/core/entry/'))
    return subprocess.check_output(['curl','-q','-fsS','--retry','2','--max-time','35',url])
def casp(code):
    url='https://predictioncenter.org/casp16/target.cgi?target=M'+code+'&view=sequence'
    raw=get(url)
    seq=[''.join(line.splitlines()[1:]).strip() for line in raw.decode().strip().split('>')[1:]]
    pdb=ROOT/'data/casp/ref'/('R'+code+'.pdb')
    bases=[line[17:20].strip() for line in pdb.read_text().splitlines() if line.startswith('ATOM  ') and line[12:16].strip()=="C1'"]
    assert seq[-1]==''.join(bases)
    return seq,dict(source=url,source_sha256=sha(raw),organizer_pdb_sha256=sha(pdb.read_bytes()),
                    entity_lengths=list(map(len,seq)),entity_sha256=[sha(s.encode()) for s in seq])
def provenance1271():
    import gemmi
    from rnfresh_verify import fit_rmsd
    from coords import bases
    seq,data=casp('1271')
    orig={}
    for line in (ROOT/'data/casp/ref/R1271.pdb').read_text().splitlines():
        if not line.startswith('ATOM  '):continue
        key=(int(line[22:26]),line[17:20].strip(),line[12:16].strip())
        if key[2] not in bases[key[1]]:continue
        assert key not in orig and line[21]=='0'
        orig[key]=tuple(float(line[i:i+8]) for i in [30,38,46])
    assert len(orig)==1641
    assert len(seq)==11
    data['comparisons']=[]
    for code in ('9DEI','9Z0H'):
        source='https://files.rcsb.org/download/'+code+'.cif'
        p=ROOT/'results/curation/cache'/(code+'.cif')
        b=p.read_bytes() if p.exists() else get(source)
        cif=gemmi.cif.read_string(b.decode()).sole_block()
        polymers={chain:gemmi.cif.as_string(s).replace('\n','') for s,chain in
                  cif.find('_entity_poly.',['pdbx_seq_one_letter_code_can','pdbx_strand_id'])}
        near=[]
        for i,s in enumerate(seq[:-1],1):
            hits=[c for c,t in polymers.items() if s==t]
            if hits:
                near.append(dict(casp_subunit=i,length=len(s),author_chains=hits[0],exact=True))
            else:
                q=[(chain,t) for chain,t in polymers.items() if len(t)==len(s)]
                mismatch=[j for j,(x,y) in enumerate(zip(s,q[0][1]),1) if x!=y] if len(q)==1 else []
                near.append(dict(casp_subunit=i,length=len(s),author_chains=q[0][0] if len(q)==1 else None,
                                 exact=False,positions_differing=mismatch))
        offset=seq[-1].index(polymers['R'])
        chain=gemmi.make_structure_from_block(cif)[0]['R']
        RNA=[r for r in chain if r.name in ('A','G','C','U')]
        assert ''.join(r.name for r in RNA)==polymers['R']
        x=[];y=[]
        for i,r in enumerate(RNA,1+offset):
            assert r.seqid.num==i
            for atom in r:
                if atom.occ<=0:continue
                key=(i,r.name,atom.name)
                if key in orig:
                    x.append(orig[key]);y.append(tuple(atom.pos))
        info=dict(pdb=code,source=source,sha256=sha(b),deposited=cif.find_value('_pdbx_database_status.recvd_initial_deposition_date'),
                  protein_sequences=near,protein_exact_matches=sum(t['exact'] for t in near),rna_length=len(RNA),
                  first_casp_position=1+offset,last_casp_position=len(RNA)+offset,compared_named_atoms=len(x),
                  raw_xyz_exact=sum(a==b for a,b in zip(x,y)),superposed_rmsd_A=fit_rmsd(x,y))
        data['comparisons'].append(info)
    return data

def provenance1293():
    seq,data=casp('1293')
    assert list(map(len,seq))==[227,215,82]
    def term(k,o,v):return dict(type='terminal',service='text',parameters=dict(attribute=k,operator=o,value=v))
    def band(k,a,b):return term(k,'range',dict(include_lower=True,include_upper=True,**{'from':a,'to':b}))
    rna=term('entity_poly.rcsb_entity_polymer_type','exact_match','RNA')
    xray=term('exptl.method','exact_match','X-RAY DIFFRACTION')
    length='entity_poly.rcsb_sample_sequence_length'
    searches={'exact_length':[rna,xray,term(length,'equals',82)],
              'nearby':[rna,xray,band('rcsb_entry_info.resolution_combined',2.50,2.54),band(length,70,95),
                        term('rcsb_accession_info.initial_release_date','greater','2024-01-01')],
              'organism_phrase':[dict(type='terminal',service='full_text',parameters={'value':'"Thin paspalum asymptomatic virus"'})]}
    keys=set()
    data['searches']={}
    for name,nodes in searches.items():
        q=dict(query=dict(type='group',logical_operator='and',nodes=nodes),return_type='polymer_entity',
               request_options=dict(return_all_hits=True,results_content_type=['experimental']))
        u='https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(json.dumps(q,separators=(',',':')))
        raw=get(u)
        doc=json.loads(raw) if raw else dict(total_count=0,result_set=[])
        hits=[r['identifier'] for r in doc['result_set']]
        assert len(hits)==doc['total_count']
        data['searches'][name]=dict(url=u,entities=hits)
        keys.update(t.split('_')[0] for t in hits)
    data['entry_checks']={}
    for code in sorted(keys|{'8SH5'}):
        assert re.fullmatch('[A-Z0-9]{4}',code)
        url='https://data.rcsb.org/rest/v1/core/entry/'+code
        entry=json.loads(get(url))
        data['entry_checks'][code]=dict(url=url,resolution_A=entry['rcsb_entry_info']['resolution_combined'],
                                        title=entry['struct']['title'])
    return data

def build():
    record={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),
            'R1271':provenance1271(),'R1293':provenance1293()}
    OUT.mkdir(exist_ok=True,parents=True)
    t=D.with_suffix('.tmp');t.write_text(json.dumps(record,indent=2)+'\n');t.replace(D)

def verify():
    d=json.loads(D.read_bytes())
    for name in ['R1271','R1293']:
        assert d[name]['organizer_pdb_sha256']==sha((ROOT/'data/casp/ref'/(name+'.pdb')).read_bytes())
    with (ROOT/'results/curation/candidate_references.csv').open() as f:
        previous={q['pdb']:q for q in csv.DictReader(f) if q['target']=='R1271'}
    for r in d['R1271']['comparisons']:
        code=r['pdb'];n=9 if code=='9DEI' else 7
        assert r['sha256']==previous[code]['sha256']
        assert r['protein_exact_matches']==n==sum(t['exact'] for t in r['protein_sequences'])
        assert r['protein_sequences'][1]['positions_differing']==[208]
        assert r['raw_xyz_exact']==0 and r['last_casp_position']==77
        assert r['compared_named_atoms']==(1621 if code=='9DEI' else 1641)
        assert round(r['superposed_rmsd_A'],3)==(2.814 if code=='9DEI' else 2.792)
    m=d['R1293']['searches']
    assert set(m['exact_length']['entities'])=={'12CI_1','4CQN_2','6JQ5_1'}
    assert len(m['nearby']['entities'])==16 and not m['organism_phrase']['entities']
    assert len({k.split('_')[0] for k in m['nearby']['entities']})==11
    print('Verified both CASP reference hashes, two RECC candidate comparisons and the dated RCSB query results.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    if sys.argv[1:] == ['build']:build()
    elif sys.argv[1:] not in ([],['verify']):raise SystemExit('Use build or verify')
    verify()
