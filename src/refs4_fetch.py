#!/usr/bin/env python3
"""GET published catalogue metadata, organizer artifact archives and public bibliographic records.
No model coordinates, sequences or study outputs are submitted. Offline checking is separate.
"""
from pathlib import Path
from datetime import datetime, timezone
import sys, hashlib, subprocess, json, concurrent.futures
ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/'work/refs4'
ORG='https://predictioncenter.org/'
U={'casp_index':ORG+'download_area/CASP16/targets/',
   'hybrid':ORG+'download_area/CASP16/targets/casp16.targets_hybrid.tgz',
   'rna':ORG+'download_area/CASP16/targets/casp16.targets_RNA.tgz',
   'casp_list':ORG+'casp16/targetlist.cgi?phase=1&view=all',
   'provider_crossref':'https://api.crossref.org/works/10.1002/prot.70043',
   'structure_paper':'https://www.nature.com/articles/s41586-026-10831-x'}
for c in ['1271','1293']:
    for cat in ['R','M']:U[cat+c]=ORG+'casp16/target.cgi?target='+cat+c+'&view=all'
for entry in ['9DEI','9Z0H','8SH5']:
    U['core_'+entry]='https://data.rcsb.org/rest/v1/core/entry/'+entry
    U['pdbe_'+entry]='https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/'+entry.lower()
    U['status_'+entry]='https://www.ebi.ac.uk/pdbe/api/pdb/entry/status/'+entry.lower()
for em in ['46791','73706']:
    U['em_'+em]='https://www.ebi.ac.uk/emdb/api/entry/EMD-'+em
V='https://files-versioned.rcsb.org/pdb_versioned/data/entries/de/pdb_00009dei/'
U['version_inventory']=V
U['version_history']='https://www.rcsb.org/versions/9DEI'
for v in ('1-0','2-2'):
    U['version_'+v]=V+'pdb_00009dei_xyz_v'+v+'.cif.gz'
U['wwpdb_unreleased']='https://files.wwpdb.org/pub/pdb/holdings/unreleased_entries.json.gz'
U['wwpdb_removed']='https://files.wwpdb.org/pub/pdb/holdings/all_removed_entries.json.gz'
U['wwpdb_inventory']='https://files.wwpdb.org/pub/pdb/holdings/'
U['wwpdb_references']='https://files.wwpdb.org/pub/pdb/derived_data/index/entries.idx'
for n,id in [('providers','12412911'),('assessors','13185081')]:
    U[n+'_jats']='https://pmc-oa-opendata.s3.amazonaws.com/PMC'+id+'.1/PMC'+id+'.1.xml'
    U[n+'_catalogue']='https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC'+id+'.'
for n in (1,2,3):
    U['recc_sup_'+str(n)]='https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10831-x/MediaObjects/41586_2026_10831_MOESM'+str(n)+'_ESM.pdf'
U['kaggle_paper']='https://www.nature.com/articles/s41592-026-03293-6'
U['assessment_crossref']='https://api.crossref.org/works/10.1002/prot.70072'
U['kaggle_supp']='https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03293-6/MediaObjects/41592_2026_3293_MOESM3_ESM.xlsx'
U['providers_jats_rev']='https://pmc-oa-opendata.s3.amazonaws.com/PMC12412911.2/PMC12412911.2.xml'
U['recc_crossref']='https://api.crossref.org/works/10.1038/s41586-026-10831-x'
U['assessor_repo']='https://api.github.com/repos/DasLab/CASP16_NA'
U['status_9DEJ']='https://www.ebi.ac.uk/pdbe/api/pdb/entry/status/9dej'
U['holding_9DEJ']='https://data.rcsb.org/rest/v1/holdings/status/9DEJ'
U['assessor_tree']='https://api.github.com/repos/DasLab/CASP16_NA/git/trees/main?recursive=1'
COMMIT='1170b79f817a55e852bdcea1dcaa9d9e62154460'
RAW='https://raw.githubusercontent.com/DasLab/CASP16_NA/'+COMMIT+'/NA_CASP_assessment/'
U['assessor_commit']='https://api.github.com/repos/DasLab/CASP16_NA/commits/'+COMMIT
for key,name in [('assessor_targets','raw_scores/casp16_targets.csv'),('assessor_names','raw_scores/target_names.csv'),
                 ('assessor_tables','metric_scores/Supplemental_Tables_CASP16_NA_assessment.xlsx'),
                 ('assessor_notes','README.md')]:
    U[key]=RAW+name
U['assessor_figure_metadata']=RAW+'visuals/cite.cxs'
def get(k):
    if k not in U:raise SystemExit('Unknown source key '+k)
    u=U[k]
    dest=CACHE/k
    note=CACHE/(k+'.json')
    if dest.exists() and note.exists():
        old=json.loads(note.read_text())
        if old['url']==u and old['http']==200 and old['sha256']==hashlib.sha256(dest.read_bytes()).hexdigest():return
    op=subprocess.run(['curl','-q','-sSL','--max-time','55','--connect-timeout','12','--retry','1',
                       '--proto','=https','--proto-redir','=https','-D',str(CACHE/(k+'.headers')),
                       '-w','%{http_code}\\n%{url_effective}\\n%{content_type}\\n','-o',str(dest),u],capture_output=True,text=True)
    b=dest.read_bytes() if dest.exists() else b''
    status,effective,mime=(op.stdout.splitlines()+['','',''])[:3]
    headers={}
    for line in (CACHE/(k+'.headers')).read_text(errors='replace').splitlines():
        field,_,v=line.partition(':')
        if field.lower() in ('last-modified','etag','date'): headers[field.lower()]=v.strip()
    row=dict(key=k,url=u,final_url=effective,http=int(status or 0),curl_status=op.returncode,retrieved_utc=datetime.now(timezone.utc).isoformat(timespec='seconds'),mime=mime,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),headers=headers)
    note.write_text(json.dumps(row,indent=2)+'\n')
    if op.returncode or row['http']!=200:raise RuntimeError('Retrieval failed: '+k)
    print(k,status,len(b),mime,op.stderr[:100],flush=True)
if __name__=='__main__':
    CACHE.mkdir(parents=True,exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(get,sys.argv[1:] or list(U)))
