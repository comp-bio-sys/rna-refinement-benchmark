"""Descriptive post hoc analyses and metadata. No changes to frozen eligibility."""
import pandas as pd
from pathlib import Path
from ensemble import run
tab=Path('results/tables')
loc=Path('data/local_boltz/processed')
def save(d,k):
 d.to_csv(tab/(k+'.csv'),index=False)
def metadata():
 d=pd.concat([pd.read_csv('data/cohort.csv'),pd.read_csv('data/modern_cohort.csv')],ignore_index=True)
 d['resolution_source']='https://www.rcsb.org/structure/'+d.reference_id
 for target,res,doi,method in [('R1271',3.4,'70072','ELECTRON MICROSCOPY'),('R1288',2.90,'70043','X-RAY DIFFRACTION'),('R1293',2.52,'70043','X-RAY DIFFRACTION')]:
  d.loc[d.target==target,['resolution','resolution_source','experiment']]=[res,'https://doi.org/10.1002/prot.'+doi,method]
 d.loc[d.target=='R1288','reference_id']='9FN2'
 d.loc[d.experiment.fillna('').str.contains('NMR'),'resolution_source']='Not applicable for solution NMR'
 d.loc[d.experiment.isna(),'experiment']='X-RAY DIFFRACTION'
 d.loc[d.pool=='RNA3D-Decoy','block']=d.target.map(pd.read_csv('data/modern/study_blocks.csv').set_index('target').study_block)
 d['input_file']='data/models/'+d.id+'.pdb'
 d['reference_file']='data/references/'+d.target+'.pdb'
 d['panel']=d.panel.eq(True)
 add=[]
 for r in pd.read_csv(loc/'paired.csv').itertuples():
  x=d[d.id.eq('M_'+r.reference_id+'_boltz')].iloc[0].copy()
  x['id']=r.id;x['pool']='Local Boltz-2';x['submission_mode']='local prediction'
  x['source_url']='https://pypi.org/project/boltz/2.2.1/';x['prior_refinement']='no postprocessing'
  x['input_file']=str(loc/'before'/(r.id+'.pdb'));add.append(x)
 d=pd.concat([d,pd.DataFrame(add)],ignore_index=True)
 d['length']=d.length.astype(int);d['reference_nt']=d.reference_nt.astype(int)
 assert d.id.is_unique and d.loc[~d.experiment.str.contains('NMR'),'resolution'].notna().all()
 cols='id pool panel target block group method_family submission_mode prior_refinement length reference_nt reference_id experiment resolution resolution_source release source_url input_file reference_file'.split()
 save(d[cols],'model_metadata')
def quartiles():
 d=pd.read_csv(tab/'paired_qrnas.csv').query('panel').copy()
 d['quartile']=pd.qcut(d.b_angle,4,labels=[1,2,3,4])
 a=[]
 for q,g in d.groupby('quartile',observed=True):
  a.append(dict(quartile=q,n=len(g),min_pct=g.b_angle.min(),max_pct=g.b_angle.max(),n_targets=g.target.nunique(),
      clash_better=(g.d_clashscore<0).sum(),angle_better=(g.d_angle<0).sum(),lddt_better=(g.d_lddt>0).sum(),
      median_d_lddt=g.d_lddt.median(),gain_above_005=(g.d_lddt>.005).sum(),physics=(g.method_family=='physics').sum()))
 save(pd.DataFrame(a),'starting_angles')
 y=pd.crosstab(d.d_clashscore.map(lambda x:'lower' if x<0 else 'higher' if x>0 else 'tied'),d.d_lddt.map(lambda x:'higher' if x>0 else 'lower' if x<0 else 'tied'))
 save(y.reset_index(),'joint_outcomes')
def fresh_ensembles():
 meta=pd.read_csv('data/modern_cohort.csv')
 rows=[]
 for t in pd.read_csv(loc/'paired.csv').itertuples():
  r=meta[meta.id==('M_'+t.reference_id+'_boltz')].copy()
  r['id']=t.id
  scored=run((r.iloc[0].target,r),(loc/'before',loc/'qrnas'))
  assert abs(scored[0]['delta']-t.delta_lddt)<1e-10
  rows.extend(scored)
 a=pd.DataFrame(rows);save(a,'local_conformers')
 print(a.groupby('id').delta.agg(['size','min','max','mean']))
if __name__=='__main__':metadata();quartiles();fresh_ensembles()

