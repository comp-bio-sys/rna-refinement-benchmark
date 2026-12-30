#!/usr/bin/env python3
"""Provenance audit. No sequence search, structural fitting, or prediction.
The default check uses only the standard library. The optional build reads
already-downloaded public sources in work/refs4 and never requests a URL.
"""
import csv, json, hashlib, gzip, re, tarfile, sys, subprocess
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import xml.etree.ElementTree as ET
from refs4_fetch import ROOT, U, CACHE, COMMIT

OUT = ROOT / 'results/refs4'
TARGETS = {'R1271':('0',77,239,230,1645,1641,16037),
           'R1293':('1',82,321,320,1775,1763,0)}
VERS = ('1-0','2-2')
FILES = ['artifacts.csv','retrieval.csv','evidence.json']+['pdb_00009dei_xyz_v'+v+'.cif.gz' for v in VERS]
def sha(b):return hashlib.sha256(b).hexdigest()
def load(k):return json.loads((CACHE/k).read_bytes())
def valid(test,detail):
    if not test:raise ValueError(detail)
def write_csv(name,items):
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(items[0]),lineterminator='\n')
        out.writeheader();out.writerows(items)
def get_csv(name):
    with (OUT/name).open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f))

def read_archive(path,member):
    with tarfile.open(path,'r:gz') as f:
        info,=(m for m in f if m.name==member and m.isfile())
        raw=f.extractfile(info).read()
    return raw,datetime.fromtimestamp(info.mtime,timezone.utc).isoformat()

def rowinfo(raw,chain):
    records=[s for s in raw.splitlines() if s.startswith(b'ATOM  ') and s[21:22]==chain.encode()]
    return records,sha(b''.join(s[11:]+b'\n' for s in records))

def match(mid,raw,hb):
    chain,nt,rid,hid,n,used,step=TARGETS[mid]
    a,ha=rowinfo(raw,chain)
    b,hb_hash=rowinfo(hb,chain)
    check=(len(a)==len(b)==n and len({r[22:27] for r in a})==nt and ha==hb_hash and
           all(x[11:]==y[11:] and int(y[6:11])-int(x[6:11])==step for x,y in zip(a,b)))
    valid(check,'Organizer cross-archive mismatch for '+mid)
    return ha, sum(x==y for x,y in zip(a,b)),len({x[21:22] for x in hb.splitlines() if x.startswith(b'ATOM  ')})

def organizer():
    catalog=(CACHE/'casp_list').read_text(errors='replace')
    manifest=[]
    for mid,(chain,nt,rid,hid,n,used,step) in TARGETS.items():
        hybrid='M'+mid[1:]
        data={}
        for token,id_num,archive,folder in [(mid,rid,'rna','Targets_RNA'),(hybrid,hid,'hybrid','Targets_hybrid_processed')]:
            entry=catalog.split('target.cgi?id='+str(id_num)+'&view=all">'+token+'</a>',1)
            valid(len(entry)==2 and 'PDB code' not in entry[1].split('</tr>',1)[0],token)
            path='./'+folder+'/'+token+'.pdb'
            raw,date=read_archive(CACHE/archive,path)
            valid(raw.splitlines()[0].split()==[b'REMARK',token.encode()],token)
            data[archive]=(raw,date,path)
        a,b=data['rna'][0],data['hybrid'][0]
        fingerprint,equal_lines,chains=match(mid,a,b)
        path=ROOT/'data/casp/ref'/(mid+'.pdb')
        valid(path.read_bytes()==a,'Study member differs from CASP '+mid)
        work=ROOT/'data/references'/(mid+'.pdb')
        norm=work.read_bytes()
        def names(s):return Counter(l[12:16].decode().strip() for l in s.splitlines() if l.startswith(b'ATOM  '))
        valid(sum(names(norm).values())==used and not names(norm)-names(a),mid)
        manifest.append(dict(target=mid,organizer_id=rid,complex_id=hybrid,complex_organizer_id=hid,
            rna_member=data['rna'][2],rna_mtime_utc=data['rna'][1],rna_bytes=len(a),rna_sha256=sha(a),
            hybrid_member=data['hybrid'][2],hybrid_mtime_utc=data['hybrid'][1],hybrid_bytes=len(b),hybrid_sha256=sha(b),
            chain=chain,nt=nt,hybrid_atom_chains=chains,raw_atom_records=n,identical_lines_after_splitlines=equal_lines,
            hybrid_minus_rna_serial=step,shared_postserial_sha256=fingerprint,
            study_reference=str(work.relative_to(ROOT)),study_sha256=sha(norm),normalized_atoms=used,
            removed_atom_names=' '.join(sorted((names(a)-names(norm)).elements())),
            assigned_pdb='',assignment_status='Organizer reference verified. External accession unresolved.'))
    return manifest

def publications():
    from openpyxl import load_workbook
    from pypdf import PdfReader
    papers={}
    for key in ['providers_jats','providers_jats_rev','assessors_jats']:
        doc=ET.parse(CACHE/key)
        identifier={s.attrib['pub-id-type']:s.text for s in doc.findall('.//article-meta/article-id')}
        rows=[]
        for tab in doc.iter('table-wrap'):
            for tr in tab.iter('tr'):
                cells=[' '.join(''.join(f.itertext()).split()) for f in tr]
                if not cells or cells[0] not in ('M1271','M1293','M1293R1293','M1293 R1293'):continue
                if key=='assessors_jats':
                    rows.append(dict(target=cells[0],method=cells[2],resolution_A=float(cells[3]),pdb_field=cells[6]))
                else:
                    rows.append(dict(target=cells[0],method=cells[5],resolution_A=float(cells[6]),
                                     pdb_field=cells[2],potential_template=cells[7]))
        papers[key]=dict(doi=identifier['doi'],pmc_version=identifier['pmcid-ver'],table=1,rows=rows)
    with (CACHE/'assessor_targets').open() as f:
        sub=[dict(target=r['Target'],pdb_field=r['PDB-ID / manuscript'],nt=int(r['Length RNA (nt)']))
             for r in csv.DictReader(f) if r['Target'] in TARGETS]
    book=[]
    with (CACHE/'assessor_tables').open('rb') as f:
        wb=load_workbook(f,read_only=True,data_only=True)
        for i,row in enumerate(wb['S3 Templates'].values,1):
            if i==1:valid(row[8]=='Best Template','Assessor table header')
            if row[2] in TARGETS:book.append(dict(row=i,target=row[2],deadline=row[0].date().isoformat(),best_template=row[8]))
        wb.close()
    with (CACHE/'kaggle_supp').open('rb') as f:
        wb=load_workbook(f,read_only=True,data_only=True)
        sh=wb['Table S1']
        names={r[0]:i for i,r in enumerate(sh.iter_rows(max_col=1,values_only=True),1) if r[0] in TARGETS}
        extra=[dict(target=t,row=i,cutoff=sh.cell(i,3).value.date().isoformat(),usage=sh.cell(i,6).value) for t,i in names.items()]
        wb.close()
    # Read literal file names from the figure's compressed bytes. Never load a session.
    blob=subprocess.check_output(['lz4','-dc',str(CACHE/'assessor_figure_metadata')])
    files=sorted({v.decode() for v in re.findall(rb'[A-Za-z0-9_\-.]{3,48}\.(?:pdb|cif)',blob,re.I)})
    papers['assessor_repository']=dict(commit=COMMIT,commit_date=load('assessor_commit')['commit']['committer']['date'],
        target_csv=sub,table_S3=book,figure_file_names=files)
    papers['competition_supplement']=dict(doi='10.1038/s41592-026-03293-6',table='S1',rows=extra)
    paper=(CACHE/'structure_paper').read_text()
    text=' '.join(re.sub('<[^>]+>',' ',paper).split())
    start=text.index('Data availability Materials')
    excerpt=text[start:start+1600]
    valid(all(k in excerpt for k in ('RECC1','9DEI','46791','RECC2','9Z0H','73706')),'Structure data availability')
    pdf=[]
    for i in [1,2,3]:
        key='recc_sup_'+str(i)
        pages=[page.extract_text() or '' for page in PdfReader(CACHE/key).pages]
        pdf.append(dict(source=key,pages=len(pages),with_extractable_text=sum(bool(t.strip()) for t in pages),
                        matches={w:[i for i,t in enumerate(pages,1) if w in t.upper()] for w in ['CASP','R1271','M1271']}))
    papers['recc']=dict(doi='10.1038/s41586-026-10831-x',location='Data availability',
        maps={'9DEI':'EMD-46791','9Z0H':'EMD-73706'},supplements=pdf)
    return papers

def publications_pdb():
    records={}
    for code in ('9DEI','9Z0H','8SH5'):
        entry=load('core_'+code)
        european=load('pdbe_'+code)[code.lower()][0]
        status=load('status_'+code)[code.lower()][0]
        access=entry['rcsb_accession_info']
        valid(status['status_code']==access['status_code']=='REL' and european['deposition_date']==access['deposit_date'][:10].replace('-',''),code)
        db={r['database_id']:r['database_code'] for r in entry['database_2']}
        history=[]
        for change in entry['pdbx_audit_revision_history']:
            cats=[x['category'] for x in entry.get('pdbx_audit_revision_category',[]) if x['revision_ordinal']==change['ordinal']]
            history.append(dict(version=f"{change['major_revision']}.{change['minor_revision']}",date=change['revision_date'][:10],categories=cats))
        if db.get('EMDB'):
            em=load('em_'+db['EMDB'].split('-')[1])
            valid(code.lower() in [k['pdb_id'] for k in em['crossreferences']['pdb_list']['pdb_reference']],code+' EMDB')
        records[code]=dict(database_ids=db,accession_doi=entry['database_2'][0]['pdbx_DOI'],
            publication=entry['rcsb_primary_citation']['pdbx_database_id_DOI'],deposited=access['deposit_date'][:10],
            released=access['initial_release_date'][:10],revision_history=history,
            deposited_polymer_chains=entry['rcsb_entry_info']['deposited_polymer_entity_instance_count'],
            resolution_A=entry['rcsb_entry_info']['resolution_combined'][0])
    status=load('status_9DEJ')['9dej'][0]
    valid(status['status_code']==load('holding_9DEJ')['rcsb_repository_holdings_combined']['status_code']=='WDRN','9DEJ')
    records['9DEJ']=dict(status='WDRN',label='RECC2',deposited=json.loads(gzip.decompress((CACHE/'wwpdb_unreleased').read_bytes()))['9DEJ']['deposit_date'][:10])
    return records

def inventory():
    target=re.compile(r'\bTPAV\b|\bpaspalum\b|\b[RM]1293\b',re.I)
    broad=re.compile(r'\btranslation[ -]enhancer|cap[- ]independent translation|\bPTE\b|\bCITE\b',re.I)
    recc=re.compile(r'\bRECC[12]\b|\b[RM]1271\b',re.I)
    names=['Lewicka, A.','Piccirilli, J.A.','Srivastava, Y.']
    out={}
    for key in ('wwpdb_references','wwpdb_unreleased','wwpdb_removed'):
        if key=='wwpdb_references':
            source=(CACHE/key).read_text(errors='replace').splitlines()[2:]
            rows=[s.split('\t') for s in source if s]
            valid(len(rows)==len(set(r[0] for r in rows)) and all(len(r)==8 for r in rows),key)
            items=((r[0],r[3],r[4],r[1],r[5],r[6]) for r in rows)
        else:
            raw=json.loads(gzip.decompress((CACHE/key).read_bytes()))
            items=((i,r.get('title',''),'', '', ' '.join(r.get('deposition_authors',[])),None) for i,r in raw.items())
        data=dict(total=0,titled=0,with_authors=0,exact_term_ids=[],broader_RNA_title_ids=[],recc_ids=[],
                  author_ids={n:[] for n in names},author_ids_at_2_52_A=[] if key=='wwpdb_references' else None)
        for code,title,organism,category,authors,resolution in items:
            data['total']+=1;data['titled']+=int(bool(title));data['with_authors']+=int(bool(authors))
            if target.search(title+' '+organism):data['exact_term_ids'].append(code)
            if broad.search(title) and 'rna' in (category+' '+title).lower():data['broader_RNA_title_ids'].append(code)
            if recc.search(title):data['recc_ids'].append(code)
            for name in names:
                if name.lower() in authors.lower():
                    data['author_ids'][name].append(code)
                    if resolution and re.fullmatch('2[.]520*',resolution):data['author_ids_at_2_52_A'].append(code)
        out[key]=data
    return out

def build():
    OUT.mkdir(exist_ok=True,parents=True)
    records=[]
    for k,url in sorted(U.items()):
        r=load(k+'.json')
        valid(r['url']==url and r['http']==200 and r['curl_status']==0 and r['sha256']==sha((CACHE/k).read_bytes()),k)
        headers=r.pop('headers')
        r.update(last_modified=headers.get('last-modified',''),etag=headers.get('etag',''))
        records.append(r)
    files={}
    for v in VERS:
        k='version_'+v
        b=(CACHE/k).read_bytes()
        cif=gzip.decompress(b)
        path=OUT/('pdb_00009dei_xyz_v'+v+'.cif.gz')
        valid(cif.startswith(b'data_9DEI') and U[k] in (CACHE/'version_history').read_text(),k)
        if path.exists():valid(b==path.read_bytes(),'Refuse to replace an archived revision')
        else:path.write_bytes(b)
        files[path.name]=dict(retrieval_key=k,uncompressed_sha256=sha(cif),uncompressed_bytes=len(cif))
    evidence=dict(scope='Archival provenance, without structural comparisons or sequence searches.',
        external_assignments={k:None for k in TARGETS},publications=publications(),
        catalogue=inventory(),pdb=publications_pdb(),revisions=files)
    write_csv('retrieval.csv',records)
    write_csv('artifacts.csv',organizer())
    (OUT/'evidence.json').write_text(json.dumps(evidence,indent=2,ensure_ascii=False)+'\n')
    (OUT/'SHA256SUMS').write_text(''.join(sha((OUT/f).read_bytes())+'  '+f+'\n' for f in FILES))

def verify(archive_check=False,archives=False):
    for line in (OUT/'SHA256SUMS').read_text().splitlines():
        h,f=line.split('  ')
        valid(f in FILES and h==sha((OUT/f).read_bytes()),f)
    valid({r.split('  ')[1] for r in (OUT/'SHA256SUMS').read_text().splitlines()}==set(FILES),'Manifest incomplete')
    raw=get_csv('retrieval.csv')
    db={r['key']:r for r in raw}
    valid(len(raw)==len(db)==len(U) and set(U)==set(db),'Retrieval coverage')
    for k,r in db.items():
        valid(r['url']==U[k] and r['http']=='200' and r['curl_status']=='0' and len(r['sha256'])==64,k)
        if archive_check:valid(sha((CACHE/k).read_bytes())==r['sha256'],k)
    rows=get_csv('artifacts.csv')
    valid(len(rows)==2 and {r['target'] for r in rows}==set(TARGETS),'Target count')
    if archive_check:
        valid([{k:str(v) for k,v in x.items()} for x in organizer()]==rows,'Full archive evidence')
    compressed=ROOT/'data/casp/references.tgz'
    if compressed.exists():valid(sha(compressed.read_bytes())==db['rna']['sha256'],'RNA archive')
    for r in rows:
        k=r['target']
        chain,nt,rid,hid,n,used,delta=TARGETS[k]
        path=ROOT/'data/casp/ref'/(k+'.pdb')
        valid([int(r[z]) for z in ('nt','organizer_id','complex_organizer_id','raw_atom_records','normalized_atoms','hybrid_minus_rna_serial')]==[nt,rid,hid,n,used,delta] and not r['assigned_pdb'],k)
        if archives:
            for akey in ('rna','hybrid'):
                valid(sha((CACHE/akey).read_bytes())==db[akey]['sha256'],akey+' archive hash')
            a,_=read_archive(CACHE/'rna',r['rna_member'])
            b,_=read_archive(CACHE/'hybrid',r['hybrid_member'])
            valid(sha(a)==r['rna_sha256'] and sha(b)==r['hybrid_sha256'] and
                  match(k,a,b)[0]==r['shared_postserial_sha256'],k+' cross-archive check')
        if path.exists() or compressed.exists():
            b=path.read_bytes() if path.exists() else read_archive(compressed,r['rna_member'])[0]
            valid(sha(b)==r['rna_sha256'] and rowinfo(b,chain)[1]==r['shared_postserial_sha256'],k+' source')
        else:print(k,'original member absent. Verified its digest record only.')
        valid(sha((ROOT/r['study_reference']).read_bytes())==r['study_sha256'],k+' normalized input')
    evidence=json.loads((OUT/'evidence.json').read_text())
    valid(evidence['external_assignments']=={k:None for k in TARGETS},'External assignment')
    for f,m in evidence['revisions'].items():
        b=(OUT/f).read_bytes();c=gzip.decompress(b)
        valid(sha(b)==db[m['retrieval_key']]['sha256'] and sha(c)==m['uncompressed_sha256'] and c.startswith(b'data_9DEI'),f)
    valid(len(evidence['revisions'])==2 and 'atom_site' in evidence['pdb']['9DEI']['revision_history'][1]['categories'],'Major revision')
    valid(evidence['pdb']['9DEJ']['status']=='WDRN','Withdrawn deposition')
    paper=evidence['publications']
    valid([r['pdb_field'] for r in paper['assessors_jats']['rows']]==['',''],'Assessment cross-references')
    valid([r['potential_template'] for r in paper['providers_jats_rev']['rows']]==['8SH5'],'Provider table')
    valid({r['target']:r['best_template'] for r in paper['assessor_repository']['table_S3']}=={'R1271':'6UFG','R1293':'8T2O'},'Templates')
    valid(not any(d['exact_term_ids'] for d in evidence['catalogue'].values()),'Reassess R1293 at this catalogue date')
    print('Verified two organizer identifiers, study-reference digests, two archived 9DEI revisions and provenance records.')
    if archive_check:print('Verified all retrieved bodies and exact RNA record agreement between both organizer archives.')

if __name__=='__main__':
    args=sys.argv[1:]
    if args and args[0]=='--verify':args[0]='verify'
    if args==['build']:build()
    elif args not in ([],['verify'],['verify','--sources'],['verify','--archives']):raise SystemExit('Use build or verify [--archives | --sources]')
    verify(args in (['build'],['verify','--sources']),args==['verify','--archives'])
    if '--archives' in args:print('Verified both organizer archives and all matched RNA ATOM records.')
