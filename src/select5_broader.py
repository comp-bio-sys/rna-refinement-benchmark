"""Post-lock literature labels and measured structural comparisons. No selection edits."""
import csv,json,sys
from pathlib import Path
import pandas as pd
from select5_copies import C,csvbytes,produce
from select5_screen import cache,D,R,read
from select5_scaffold import T,NAMES
# The notes distinguish family precedent from first release of a structural accession.
INFO={
'8HZE':('monomer supported in solution, packing caveat',
 'The structural paper describes isolated monomers in solution and compares base triples with the malachite green aptamer. The tertiary analogy does not establish a shared parent construct. The RNA entity starts at author G2 and nonpolymer GTP101 is covalently linked at the 5-prime end. The query contains all 35 declared polymer positions.',
 '10.1038/s41589-024-01633-1','10.1038/s41592-023-01997-7','1F1T|1Q8N','No direct parent identified among the retained five. RhoBAST is also fluorogenic.'),
'9M6B':('unconfirmed assembly and lineage, conditional case',
 'Xanthine/guanine aptamers were described in 1998. Neither the common ligand nor the PDB title establishes direct descent from that specific construct. The deposit lists an author-defined dimer and an unpublished citation. Only chain D has a complete declared polymer.',
 '10.2210/pdb9M6B/pdb','10.1093/nar/26.7.1755','','No documented direct parent among the retained five. Do not equate xanthine or guanine recognition with a shared scaffold.'),
'9HRF':('pre-cutoff family and solution-structure evidence',
 'The Class V GTP aptamer and a ligand-containing quadruplex were studied by NMR in 2016. The GTP ligand contributes to the complex and is omitted from the RNA-only query. The earlier work establishes motif precedent, without confirming this precise crystallographic variant in training.',
 '10.1093/nar/gkaf1315','10.1261/rna.058909.116','','No direct parent identified among the retained five. The required GTP is a small molecule.'),
'9EBV':('known Rfam family without historical PDB mapping in the frozen release',
 'The yjdF family was experimentally characterized before the cutoffs. The RF01764 covariance model matches and a seed reaches 67 identical columns of 82 with 76 of 81 query residues paired. Its confidence-filtered use is unknown. A distinct yjdF structural study appeared in 2024.',
 '10.1093/nar/gkaf1278','10.1261/rna.054890.115|10.1038/s41421-024-00663-2','','No direct parent identified among the retained five. One earlier ligand-responsive RNA need not share another riboswitch scaffold.'),
'12CI':('documented pre-cutoff parent scaffold missed by the fixed rules',
 'The DGR aptamer report identifies the B. subtilis xpt guanine-riboswitch scaffold, with conserved distal L2-L3 tertiary contacts. The related DGR-1B structure was solved using 4FE5 helices, and served as the replacement model for 12CI. 4FE5 is listed in the public R-SIM menu and RF00167. These facts do not establish training membership.',
 '10.1093/nar/gkag1189','10.1038/nature03037|10.1038/nchembio.2278','4FE5|3FO4|5KPY','Broader purine scaffold relationship with excluded 9LKE. No direct parent identified among the retained five.')}
def main():
 check='--verify' in sys.argv
 public=set(json.loads(Path('results/rsim4/menu_metadata.json').read_text())['option_values'])
 assert '4FE5' in public
 assert any(x['rfam_acc']=='RF00167' and x['pdb_id'].upper()=='4FE5' for x in read(Path('results/exposure4/family_pdb.csv')))
 figures=read(T/'comparison.csv')
 ex={x['code']:x for x in read(R/'exposure.csv') if x['window']=='boltz'}
 seeds=pd.read_csv('results/exposure4/rfam_seed_index.csv.gz',keep_default_na=False)
 rows=[];weaker=[]
 for t in read(D/'targets.csv'):
  c=t['code'];n=int(t['length']);e=ex[c]
  assert not any(int(e[k]) for k in ('global_or_exact80','local80_sequences','cm_historical_n','seed90_n','rsim_direct'))
  z=pd.read_csv(cache('rfam',t['sequence']));hits=z[(z.paired*5>=4*n)&(z.matches*5>=4*z['columns'])]
  assert len(hits)==int(e['seed80_n'])
  for x in hits.merge(seeds,on='ref_index').itertuples():
   weaker.append(dict(code=c,seed_id=x.label,family=x.family,name=x.name,ref_index=x.ref_index,matches=x.matches,columns=x.columns,
                    paired=x.paired,identity=x.matches/x.columns,coverage=x.paired/n))
  status,note,article,support,controls,overlap=INFO[c]
  out=dict(code=c,timing='post_lock_disclosure',v4_status='passes_frozen_screen',membership='unknown',
     broader_status=status,notes=note,source='https://doi.org/'+article,
     further_reading='|'.join('https://doi.org/'+s for s in support.split('|')),specific_controls=controls,
     compared_to_prior=overlap,rfam_cm=e['cm_families'],pdb_60_80_n=e['local60_sequences'],rfam_seed_80_80_n=e['seed80_n'])
  for k in ('new_to_new','earlier_five','earlier_excluded','historical_control'):
   v=[q for q in figures if q['comparison']==k and (q['query']==c or q['other']==c)]
   assert len(v)==(4 if k=='new_to_new' else 5)
   best=max(v,key=lambda x:float(x['max_TM']))
   out[k+'_highest_counterpart']=best['other'] if best['query']==c else best['query']
   out[k+'_highest_TM']=best['max_TM']
  rows.append(out)
 assert len(rows)==len(NAMES)
 produce(T/'postlock.csv',csvbytes(rows),check)
 produce(T/'relaxed_seeds.csv',csvbytes(weaker),check)
 print('Checked five post-lock literature labels and',len(weaker),'relaxed Rfam matches.')
if __name__=='__main__':main()
