"""Reconstruct the exposure and precedence ledgers offline from the reference-only evidence."""
from pathlib import Path
import collections,csv,gzip,hashlib,io,json,re,sys
import numpy as np
import pandas as pd
import gemmi
from select5_allowed import D,M,R,MOTIF,location,save,read
from select5_coords import get,sha
from select5_screen import cache,H
from select5_previous import calc
from select5_contacts import contacts
from select5_freeze import NAMES
from exposure4_local import sha as textsha
R4=Path('results/exposure4');V3=Path('data/expansion')
VERIFY='--verify' in sys.argv
def export(f,rows):
 s=io.StringIO();w=csv.DictWriter(s,fieldnames=rows[0],lineterminator='\n');w.writeheader();w.writerows(rows)
 if VERIFY:assert f.read_bytes()==s.getvalue().encode(),f
 else:f.write_bytes(s.getvalue().encode())
def metadata():
 old=read(V3/'candidates.csv')
 original={r['code'] for r in old};raw=[];previous=read(M/'prior_publications.csv')
 assert len(original)==92
 for t in old:
  c=t['code'];f=location(c)
  assert sha(f)==t['sha256']
  b=gemmi.cif.read_file(str(f)).sole_block()
  def info(key):return ' '.join(' '.join(gemmi.cif.as_string(x) for x in b.find_values(key)).split())
  org=info('_entity_src_nat.pdbx_organism_scientific') or info('_entity_src_gen.pdbx_gene_src_scientific_name') or info('_pdbx_entity_src_syn.organism_scientific')
  raw.append(dict(code=c,source_set='original_92',release=t['release'],copies=1,length=int(t['length']),method=t['method'],resolution=t['resolution'],title=info('_struct.title'),organism=org,doi=t['doi'].lower()))
 for f in sorted(M.glob('graph_*.json')):
  for t in json.loads(f.read_text())['data']['entries']:
   x=t['polymer_entities'];assert len(x)==1
   e=x[0];info=t['rcsb_entry_info']
   org='|'.join(str(r['ncbi_scientific_name']) for r in e['rcsb_entity_source_organism'] or [])
   raw.append(dict(code=t['rcsb_id'],source_set='expanded_metadata',release=t['rcsb_accession_info']['initial_release_date'][:10],
                   copies=info['deposited_polymer_entity_instance_count'],length=e['entity_poly']['rcsb_sample_sequence_length'],
                   method=' '.join(k['method'] for k in t['exptl']),resolution=(info['resolution_combined'] or [''])[0],
                   title=t['struct']['title'],organism=org,doi=((t['rcsb_primary_citation'] or {}).get('pdbx_database_id_DOI') or '').lower()))
 search=json.loads((M/'rcsb.json').read_text())
 assert len(raw)==len({x['code'] for x in raw})==search['total_count']==189
 assert {x['code'] for x in raw}=={x['identifier'] for x in search['result_set']}
 for t in raw:
  c=t['code'];label=t['title']+' '+t['organism']
  if c in MOTIF:status='admitted_to_coordinate_review'
  elif c in {x['code'] for x in previous}:status='prior_accession'
  elif t['doi'] and t['doi'] in set(x['doi'] for x in previous):status='prior_publication'
  elif t['length']>100 or (not 'SOLUTION NMR' in t['method'] and ('X-RAY' not in t['method'] or not t['resolution'] or float(t['resolution'])>3)):status='outside_length_or_method_criteria'
  elif re.search('virus|viral|SARS|HIV|toxin|ricin|IRES',label,re.I):status='excluded_source_or_motif'
  elif re.search('r[hH]obast|broccoli|guanine-II|theophylline|cobalamin|c-di-gmp-II|6074',label,re.I):status='previous_motif'
  else:status='outside_manual_benign_shortlist'
  t.update(metadata_status=status,source='https://www.rcsb.org/structure/'+c)
 export(R/'inventory.csv',sorted(raw,key=lambda t:t['code']))
 return {x['code']:x for x in raw}
def verify_trace(z,n,ref_lengths):
 assert z.ref_index.is_unique and z.ref_index.between(0,len(ref_lengths)-1).all()
 p=z.paired;w=z['columns'];m=z.matches;g=w-p
 assert ((z.sw==2*m-2*(p-m)-g-4*z.gap_opens)&(z.gap_opens>=0)&(g>=z.gap_opens)&(m<=p)&(m>=0)&(z.sw>=0)).all()
 assert ((z.sw==0)|((z.q_start>0)&(z.r_start>0)&(z.q_end<=n)&(z.r_end<=np.array(ref_lengths)[z.ref_index])&
      (z.r_end-z.r_start+z.q_end-z.q_start+2==p+w)&(p<=z.q_end-z.q_start+1)&(p<=z.r_end-z.r_start+1))).all()
 z['hit80']=(p*5>=4*n)&(m*5>=w*4);z['hit90']=(p*5>=4*n)&(m*10>=w*9)
 z['wide60']=(p*5>=3*n)&(m*5>=4*w)
 return z
def local_evidence():
 refs=list(map(json.loads,gzip.open(H/'chains.jsonl.gz','rt')))
 lengths=[x['length'] for x in refs];assert len(lengths)==5002
 ids={};allowed={}
 for k in ('chai','boltz'):
  allowed[k]=set((H/f'{k}_accessions.txt').read_text().split())
  a={i:sorted(n for n in r['chains'] if n.split('_')[0].upper() in allowed[k]) for i,r in enumerate(refs)}
  ids[k]={i:v for i,v in a.items() if v}
 assert len(ids['chai'])==3959 and len(ids['boltz'])==5002
 f=R4/'rfam_seed_index.csv.gz';seeds=pd.read_csv(f,keep_default_na=False)
 seeds=seeds.drop_duplicates('ref_index').sort_values('ref_index').set_index('ref_index')
 assert len(seeds)==80661 and np.array_equal(seeds.index,np.arange(80661))
 menu=set(json.loads(Path('results/rsim4/menu_metadata.json').read_text())['option_values'])
 assert len(menu)==50 and menu<=allowed['boltz']
 cm=read(R/'cm_hits.csv')
 rows=[];sample=[];memory={}
 assert len((D/'cm/scan.log').read_text().split('\nQuery:'))-1==sum(bool(x['chain']) for x in read(R/'coordinate_qc.csv'))
 for t in read(R/'coordinate_qc.csv'):
  if not t['chain']:continue
  q=t['sequence'];n=len(q);c=t['code']
  if q not in memory:
   p=verify_trace(pd.read_csv(cache('pdb',q)),n,lengths)
   assert len(p)==len(refs)
   raw=pd.read_csv(cache('rfam',q))
   if -1 in set(raw.ref_index):assert len(raw)==1 and not raw.sw.any()
   r=verify_trace(raw[raw.ref_index>=0].copy(),n,seeds.length.to_list())
   assert (r.sw*100>=48*n).all()
   g={x['window']:x for x in read(cache('global',q).with_suffix(''))}
   assert all(x['digest']==textsha(q) for x in g.values())
   memory[q]=(p,r,g)
  p,r,g=memory[q]
  h=[x for x in cm if x['code']==c]
  for k in ('chai','boltz'):
   z=p[p.ref_index.isin(ids[k])];v=g[k]
   def representative(a):
    if not len(a):return ''
    x=a.sort_values(['sw','ref_index'],ascending=[False,True]).iloc[0]
    return ids[k][x.ref_index][0]
   ix=z[z.hit80]
   flags={code.split('_')[0].upper() for i in ix.ref_index for code in ids[k][i]}
   past={item for x in h for item in x[k+'_older'].split('|') if item}
   assert past<=allowed[k] and flags<=allowed[k]
   assert c not in allowed[k]
   rows.append(dict(code=c,window=k,query_length=n,sequence_sha256=textsha(q),cutoff={'chai':'2021-01-12','boltz':'2023-06-01'}[k],
     released=t['release'],deposited=t['deposition'],membership='unknown_no_checkpoint_roster',
     nearest=v['nearest'],max_global_similarity=v['max_global_similarity'],longest_exact=v['longest_exact'],longest_fraction=v['longest_fraction'],longest_example=v['longest_example'],
     global_or_exact80=int(float(v['max_global_similarity'])>=.8 or float(v['longest_fraction'])>=.8),local80_sequences=len(ix),
     local80_example=representative(ix),local60_sequences=int(z.wide60.sum()),best_sw_normalized=int(z.sw.max())/(2*n),best_sw_chain=representative(z),
     cm_families='|'.join(sorted(x['family'] for x in h)),cm_historical_n=len(past),seed80_n=int(r.hit80.sum()),seed90_n=int(r.hit90.sum()),
     seed_proxy_applies=int(k=='boltz'),rsim_direct=int(c in menu),rsim_neighbours='|'.join(sorted(menu&flags)),rsim_families='|'.join(sorted(menu&past))))
   for _,x in ix.iterrows():
    sample.append(dict(code=c,window=k,library='pdb',ref_index=x.ref_index,subject='|'.join(ids[k][x.ref_index]),
                       sw=x.sw,paired=x.paired,matches=x.matches,columns=x['columns'],identity=x.matches/x['columns'],coverage=x.paired/n))
  for _,x in r[r.hit90].iterrows():
   u=seeds.loc[x.ref_index]
   sample.append(dict(code=c,window='boltz',library='rfam',ref_index=x.ref_index,subject=u.family+' '+u.label,
                      sw=x.sw,paired=x.paired,matches=x.matches,columns=x['columns'],identity=x.matches/x['columns'],coverage=x.paired/n))
 export(R/'exposure.csv',rows);export(R/'local_hits.csv',sample)
 return rows
def selection(meta,exposure):
 sims=read(D/'similarity.csv');earlier=read(M/'prior_publications.csv')
 doi={x['doi'] for x in earlier if x['doi']}
 doi.update(x['doi'] for x in read(V3/'targets.csv') if x['doi'])
 doi.update(x['primary_doi'] for x in read(Path('data/modern/study_blocks.csv')) if x['primary_doi'])
 prev={x['code'] for x in earlier}
 folds={r['code']:r for r in read(R/'fold_contacts.csv')}
 eligible=[];out=[]
 for r in read(R/'coordinate_qc.csv'):
  c=r['code'];f=meta[c];reasons=[]
  assert len(r['sequence'])==int(r['length'])==f['length'] and int(r['copies'])==f['copies']
  assert f['release']==r['release'] and f['metadata_status']=='admitted_to_coordinate_review'
  if not r['chain']:reasons.append('no_complete_canonical_chain')
  if c in prev:reasons.append('prior_accession')
  if r['doi'] in doi:reasons.append('prior_publication')
  before=[x for x in sims if x['code']==c and x['other_set']=='prior']
  if any(int(x['reject']) for x in before):reasons.append('prior_sequence')
  if r['motif']=='Mango fluorescent aptamer':reasons.append('prior_Mango_family')
  if r['motif']=='Xanthine-I switch':reasons.append('prior_xanthine_I_family')
  if r['motif']=='Xanthine-II switch':reasons.append('prior_RF00167_family')
  z={x['window']:x for x in exposure if x['code']==c}
  if z:
   assert set(z)=={'chai','boltz'}
   if any(x['global_or_exact80'] for x in z.values()):reasons.append('historical_global_or_exact')
   if any(x['local80_sequences'] for x in z.values()):reasons.append('historical_local80')
   if any(x['cm_historical_n'] for x in z.values()):reasons.append('historical_family')
   if z['boltz']['seed90_n']:reasons.append('seed_80_90')
   if any(x['rsim_direct'] or x['rsim_neighbours'] or x['rsim_families'] for x in z.values()):reasons.append('R_SIM_proxy')
   if int(folds[c]['inter_pairs'])>=int(folds[c]['intra_pairs']) and int(folds[c]['inter_pairs'])>0:reasons.append('interchain_duplex')
  status=dict(code=c,length=r['length'],family=r['motif'],pre_exposure_eligible=int(bool(z)),prior_global_max=max((float(x['similarity']) for x in before),default=''),
              exclusion='|'.join(reasons),tier='rejected' if reasons else '',selected=0)
  if not reasons:eligible.append((r,status))
  out.append(status)
 def priority(pair):
  t=pair[0]
  return (int(t['assemblies'].split()[0]!='monomeric'),int(bool(t['removed_5prime'])),int(t['length']),float(t['resolution'] or 99),t['code'])
 seen=set();pub=set();kept=[]
 for t,s in sorted(eligible,key=priority):
  code=t['code']
  if t['motif'] in seen:s.update(exclusion='lower_priority_same_family',tier='rejected');continue
  if t['doi'] and t['doi'] in pub:s.update(exclusion='lower_priority_same_paper',tier='rejected');continue
  assert not any(int(x['reject']) for x in sims if (x['code']==code and x['other'] in kept) or (x['other']==code and x['code'] in kept))
  assert code=='9M6B' or t['doi']
  assert int(folds[code]['intra_pairs'])>0 and int(folds[code]['inter_pairs'])==0
  seen.add(t['motif']);pub.add(t['doi']);kept.append(code)
  s.update(tier='conditional_assembly' if code=='9M6B' else 'primary',selected=1)
 chosen=sorted(kept,key=lambda c:(meta[c]['length'],c))
 assert chosen==NAMES,chosen
 export(R/'decisions.csv',out)
 print('Selected',chosen,'from',len(out),'manual admissions and',len(folds),'complete entries.',flush=True)
def main():
 if not __debug__:raise SystemExit('Enable assertions.')
 if VERIFY:
  for line in (R/'evidence.sha256').read_text().splitlines():
   h,p=line.split('  ');assert sha(Path(p))==h,p
  qc=[];contact=[]
  for c in sorted(MOTIF):
   d,j,refs=get(c);qc.append({**d,**j})
   v=contacts(c)
   if v:contact.append(v)
  export(R/'coordinate_qc.csv',qc);export(R/'fold_contacts.csv',contact)
  export(D/'similarity.csv',calc())
 meta=metadata();x=local_evidence();selection(meta,x)
 if not VERIFY:
  files=[R/n for n in ('inventory.csv','decisions.csv','exposure.csv','local_hits.csv','coordinate_qc.csv','fold_contacts.csv','cm_hits.csv')]
  files+=[D/'reference_lock.sha256',V3/'candidates.csv',R4/'rfam_seed_index.csv.gz',Path('results/rsim4/menu_metadata.json')]
  files+=[H/t for t in ('chains.jsonl.gz','chai_accessions.txt','boltz_accessions.txt')]
  files+=sorted(M.glob('*'))+sorted((D/'alignment_cache').glob('*'))+sorted((D/'cm').glob('*'))
  files+=[location(c) for c in sorted(MOTIF)]
  (R/'evidence.sha256').write_text(''.join(f'{sha(p)}  {p}\n' for p in files))
 print('Verified' if VERIFY else 'Wrote','selection evidence.')
if __name__=='__main__':main()
