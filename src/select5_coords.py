"""Inspect a metadata-screened RNA accession, preserving every model of a fixed complete chain."""
import gemmi,hashlib,math,collections,statistics
from modern_select import interpret,sequence,pdb
from select5_allowed import D,M,R,MOTIF,location,save,read
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def norm(ref):
 atoms=[dict(x[-1]) for x in ref]
 for n in ('P','OP1','OP2'):atoms[0].pop(n,None)
 return atoms
def get(c):
 path=location(c)
 b=gemmi.cif.read_file(str(path)).sole_block()
 assert b.name.upper()==c and c in MOTIF
 def info(key):return ' '.join(' '.join(gemmi.cif.as_string(x) for x in b.find_values(key)).split())
 title=info('_struct.title')
 org=info('_entity_src_nat.pdbx_organism_scientific') or info('_entity_src_gen.pdbx_gene_src_scientific_name') or info('_pdbx_entity_src_syn.organism_scientific')
 assert not any(w in (title+' '+org).lower() for w in ('virus','viral','toxin','hiv','sars','pathogen'))
 dt=min(b.find_values('_pdbx_audit_revision_history.revision_date'))
 exp=info('_exptl.method')
 doi=next(iter(b.find_values('_citation.pdbx_database_id_DOI')),'')
 doi=gemmi.cif.as_string(doi).lower()
 assert len(list(b.find_values('_entity_poly.type')))==1 and info('_entity_poly.type')=='polyribonucleotide'
 seq=''.join(info('_entity_poly.pdbx_seq_one_letter_code_can').split())
 st=gemmi.make_structure_from_block(b);res=round(st.resolution,3) or ''
 assert dt>'2023-06-01' and 20<=len(seq)<=100
 assert 'SOLUTION NMR' in exp or (exp=='X-RAY DIFFRACTION' and 0<res<=3)
 names=sorted({ch.name for ch in st[0] if any(r.entity_type==gemmi.EntityType.Polymer for r in ch)})
 lig=sorted({r.name for ch in st[0] for r in ch if not r.is_water() and r.entity_type!=gemmi.EntityType.Polymer})
 d=dict(code=c,length=len(seq),release=dt,method=exp,resolution=res,doi=doi,sha256=sha(path),source='https://files.rcsb.org/download/'+path.name,
    selection='candidate',sequence=seq,conformers=len(st),title=title,organism=org,motif=MOTIF[c],removed_components=' '.join(lig),max_link_A='',reference_sha256='')
 info5=dict(copies=len(names),assemblies=info('_pdbx_struct_assembly.oligomeric_details'),assembly_counts=info('_pdbx_struct_assembly.oligomeric_count'),chain='',chain_qc='',deposition=info('_pdbx_database_status.recvd_initial_deposition_date'),citation=gemmi.cif.as_string(next(iter(b.find_values('_citation.title')),'')))
 choices={};qc=[];info5.update(removed_5prime='',altlocs='')
 for name in names:
  try:
   refs=[];links=[];removed='';alternates=[]
   for model in st:
    chain=model[name].clone()
    for j in reversed(range(len(chain))):
     if chain[j].entity_type!=gemmi.EntityType.Polymer:del chain[j]
    if chain[0].name in ('GTP','GDP'):
     res0=chain[0];removed=res0.name
     phosphates={'PA','O1A','O2A','O3A','PB','O1B','O2B','O3B','PG','O1G','O2G','O3G'}
     for j in reversed(range(len(res0))):
      if res0[j].name in phosphates:del res0[j]
     res0.name='G'
    for res0 in chain:
     labels=sorted(set(a.altloc for a in res0 if a.altloc!='\0' and not a.is_hydrogen()))
     if labels:
      def occ(lab):return statistics.mean(a.occ for a in res0 if a.altloc==lab and not a.is_hydrogen())
      selected=min(labels,key=lambda lab:(-occ(lab),lab))
      alternates.append(f'{res0.seqid}={selected}@{occ(selected):.3f}')
      for j in reversed(range(len(res0))):
       if res0[j].altloc not in ('\0',selected):del res0[j]
    ref=interpret([chain])
    if sequence(ref)!=seq:raise ValueError('incomplete or different polymer sequence')
    a=norm(ref);links += [math.dist(x["O3'"],y['P']) for x,y in zip(a,a[1:])]
    refs.append(ref)
   if max(links)>4.0:raise ValueError('broken link')
   choices[name]=(refs,max(links),removed,'|'.join(alternates));qc.append(name+'=complete')
  except ValueError as ex:qc.append(name+'='+str(ex))
 info5['chain_qc']='|'.join(qc)
 if not choices:return d,info5,[]
 name=min(choices);info5['chain']=name
 refs,d['max_link_A'],info5['removed_5prime'],info5['altlocs']=choices[name]
 return d,info5,refs
if __name__=='__main__':
 records=[]
 for code in sorted(MOTIF):
  d,j,refs=get(code);records.append({**d,**j})
  print(code,d['length'],j['chain'] or '--',j['assemblies'][:20],j['chain_qc'][:68],d['motif'])
 save(R/'coordinate_qc.csv',records)
