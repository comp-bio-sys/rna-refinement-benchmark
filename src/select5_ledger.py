"""One row per search result with staged reasons, family precedence and winner."""
from pathlib import Path
import collections,csv,hashlib,io,json,sys
from select5_allowed import D,M,R,MOTIF,location,save,read
from select5_audit import export,VERIFY
from select5_coords import get,sha
import gemmi
METADATA_ONLY={
 '8FZA':'Source listed only at species level, no confirmed benign laboratory strain.',
 '8VFS':'Outside the benign source set.',
 '9G4R':'Source omitted under the conservative benign-source review.',
 '9EC4':'Omitted chelerythrine complex from this purposive review. The same study supplied the two lumichrome structures.',
 '9J4N':'Leucine tRNA outside the purposive motif shortlist. The prior panel already covered tRNA structures.',
 '9J4O':'Leucine tRNA outside the purposive motif shortlist. The prior panel already covered tRNA structures.',
 '9J6P':'Repeated short pre-miRNA internal-loop model. Independent single-chain folding was not established during metadata review.'}
for c in ['8KEB','8KED','8KHH']:METADATA_ONLY[c]='Species unresolved. Four synthetic constructs were screened for the same dG-III motif.'
for c in '8XZE 8XZK 8XZL 8XZM 8XZN 8XZO 8XZP 8XZQ 8XZR 8XZW'.split():METADATA_ONLY[c]='Unidentified bacterial clone. Source could not be affirmatively classified in the benign set.'
from select5_freeze import NAMES
def priority(x):
 return [int(x['assemblies'].split()[0]!='monomeric'),int(bool(x['removed_5prime'])),int(x['length']),float(x['resolution'] or 99),x['code']]
def links():
 rows=[]
 for t in read(D/'strata.csv'):
  c=t['code'];a=t['source_chain']
  b=gemmi.cif.read_file(str(location(c))).sole_block(); st=gemmi.make_structure_from_block(b)
  chain=st[0][a];first=chain[0]
  start=first.seqid.num;cross=[];internal=[]
  for x in st.connections:
   if x.type!=gemmi.ConnectionType.Covale:continue
   p,q=x.partner1,x.partner2
   if p.chain_name!=a and q.chain_name!=a:continue
   if p.res_id.name not in ('A','G','U','C','GDP','GTP') or q.res_id.name not in ('A','G','U','C','GDP','GTP'):continue
   def kind(item):
    return any(r.name==item.res_id.name and r.seqid==item.res_id.seqid and r.entity_type==gemmi.EntityType.Polymer for ch in st[0] if ch.name==item.chain_name for r in ch)
   def label(item):return item.chain_name+'/'+item.res_id.name+str(item.res_id.seqid)+'/'+item.atom_name
   if kind(p)^kind(q):cross.append(label(p)+' to '+label(q))
   if kind(p) and kind(q):internal.append(label(p)+' to '+label(q))
  w=[r for r in read(D/'mapping.csv') if r['code']==c]
  assert len(w)==sum(r.entity_type==gemmi.EntityType.Polymer for r in chain)
  rows.append(dict(code=c,chain=a,first_declared_polymer_position=w[0]['author_position'],last_declared_polymer_position=w[-1]['author_position'],
    declared_length=len(w),first_deposited_residue=first.name,terminal_phosphate_adjustment=t['terminal_source'],
    external_nucleotide_covalent_links='|'.join(cross),internal_covalent_annotations='|'.join(internal),
    scope='declared polymer segment only, linked nonpolymer 5-prime GTP omitted' if cross else 'complete declared polymer'))
 export(R/'polymer_scope.csv',rows)
def ledger():
 meta=read(R/'inventory.csv');qc={x['code']:x for x in read(R/'coordinate_qc.csv')}
 expo={(x['code'],x['window']):x for x in read(R/'exposure.csv')};dec={x['code']:x for x in read(R/'decisions.csv')}
 prior=read(M/'prior_publications.csv');original=read(Path('data/expansion/targets.csv'))
 eligible=[x['code'] for x in dec.values() if not x['exclusion'] or x['exclusion'].startswith('lower_priority')]
 rank={};winners={};decision={}
 for family in {MOTIF[c] for c in eligible}:
  cols=['author monomer preference','no terminal GDP/GTP adjustment','shorter RNA','better resolution','lexical PDB code']
  pool=sorted((c for c in eligible if MOTIF[c]==family),key=lambda c:priority(qc[c]))
  k=pool[0];assert k in NAMES
  for i,c in enumerate(pool,1):
   rank[c]=i;winners[c]=k
   if i==1:decision[c]='Only surviving candidate' if len(pool)==1 else 'First under the fixed family ordering'
   else:
    j=next(idx for idx,(left,right) in enumerate(zip(priority(qc[k]),priority(qc[c]))) if left!=right)
    decision[c]=f'{k} preferred by {cols[j]}'
 out=[]
 for t in meta:
  c=t['code'];s=t['metadata_status'];d=dec.get(c,{});q=qc.get(c,{});a=expo.get((c,'chai'),{});b=expo.get((c,'boltz'),{})
  before=sorted({x['code'] for x in prior+original if x['doi'] and x['doi']==t['doi']})
  if s=='outside_manual_benign_shortlist':reason=METADATA_ONLY[c]
  elif s=='prior_publication':reason='Publication also represented by '+', '.join(before)
  elif s=='prior_accession':reason='Accession already in a previous panel'
  elif s=='excluded_source_or_motif':reason='Excluded source or motif at metadata review'
  elif s=='previous_motif':reason='Motif represented by the previous ten-target panel'
  elif s=='outside_length_or_method_criteria':reason='Outside 20–100 bases, solution NMR or diffraction at most 3 Angstrom'
  elif c in decision:reason=decision[c]
  elif s=='admitted_to_coordinate_review':reason=d['exclusion']
  else:raise ValueError((c,s))
  out.append(dict(code=c,source_set=t['source_set'],source=t['source'],length=t['length'],release=t['release'],copies=t['copies'],
   resolution=t['resolution'],doi=t['doi'],metadata_status=s,motif=MOTIF.get(c,''),chain_qc=q.get('chain_qc',''),chain=q.get('chain',''),
   assemblies=q.get('assemblies',''),terminal_adjustment=q.get('removed_5prime',''),altlocs=q.get('altlocs',''),
   prior_max_global=d.get('prior_global_max',''),chai_global_or_exact80=a.get('global_or_exact80',''),boltz_global_or_exact80=b.get('global_or_exact80',''),
   chai_pdb_80_80=a.get('local80_sequences',''),boltz_pdb_80_80=b.get('local80_sequences',''),rfam_cm=b.get('cm_families',''),
   chai_old_cm_entries=a.get('cm_historical_n',''),boltz_old_cm_entries=b.get('cm_historical_n',''),rfam_seed_80_90=b.get('seed90_n',''),
   rsim_direct=b.get('rsim_direct',''),rsim_historical_neighbours=b.get('rsim_neighbours',''),rsim_historical_family=b.get('rsim_families',''),
   within_family_rank=rank.get(c,''),winner=winners.get(c,''),decision=reason,analysis_tier=d.get('tier','metadata_only'),chosen=int(c in NAMES)))
 assert sum(x['chosen'] for x in out)==5 and len(out)==189
 export(R/'screening_flow.csv',out)
 print('Audited',len(out),'records,',len(qc),'admitted,',len(expo)//2,'complete,',len(eligible),'after screens,',len(NAMES),'selected.')
if __name__=='__main__':ledger();links()
