"""Refresh release-date snapshots without sending any study sequences or coordinates."""
import json,subprocess,urllib.parse
from pathlib import Path
out=Path('data/expansion/history');out.mkdir(exist_ok=True,parents=True)
cache=Path('work/expand');cache.mkdir(exist_ok=True,parents=True)
for label,date in [('chai','2021-01-12'),('boltz','2023-06-01')]:
    def term(k,op,x):return dict(type='terminal',service='text',parameters=dict(attribute=k,operator=op,value=x))
    q=dict(query=dict(type='group',logical_operator='and',nodes=[term('rcsb_accession_info.initial_release_date','less_or_equal',date),term('rcsb_entry_info.polymer_entity_count_RNA','greater',0)]),
           return_type='entry',request_options=dict(return_all_hits=True,results_content_type=['experimental']))
    s=json.dumps(q,separators=(',',':'))
    (out/(label+'_query.json')).write_text(s)
    url='https://search.rcsb.org/rcsbsearch/v2/query?json='+urllib.parse.quote(s)
    r=subprocess.check_output(['curl','-fsSL','--retry','2','--max-time','120',url])
    x=json.loads(r)
    ids=sorted({i['identifier'] for i in x['result_set']})
    assert len(ids)==x['total_count']>1000
    print(label,date,len(ids),flush=True)
    (out/(label+'_accessions.txt')).write_text(''.join(i+'\n' for i in ids))
f=cache/'pdb_seqres.txt.gz'
if not f.exists():subprocess.run(['curl','-fLSs','--retry','2','--max-time','150','-o',str(f),'https://files.rcsb.org/pub/pdb/derived_data/pdb_seqres.txt.gz'],check=True)
