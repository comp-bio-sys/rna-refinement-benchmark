"""Rescore against every NMR conformer without selecting by performance."""
from measure import *
import gzip, tempfile
def run(tg, folders=('data/models','results/qrnas_modern')):
 target,df=tg; t=df.iloc[0]
 raw=gzip.open(t.ensemble_path,'rt').read()
 states={}
 for mid in df.id:
  states[mid]=[coords(Path(f,mid+'.pdb')) for f in folders]
 rows=[]
 with tempfile.TemporaryDirectory() as td:
  name=Path(td)/'tmp.pdb'
  for k,frame in enumerate(raw.split('ENDMDL')):
   if 'ATOM  ' not in frame:continue
   name.write_text(frame);idx,seq,a=read(name)
   for at in ('P','OP1','OP2'):a[0].pop(at,None)
   write(name,seq,a);ref=Reference(name,annotate=False)
   for mid,(pre,post) in states.items():
    assert seq==pre[0]==post[0] and ref.keys==pre[1]==post[1]
    b=ref.score(pre[2],False);q=ref.score(post[2],False)
    rows.append(dict(id=mid,target=target,conformer=k+1,before=b,qrnas=q,delta=q-b))
 assert len(rows)==len(df)*int(t.conformers)
 return rows
if __name__=='__main__':
 d=pd.read_csv('data/modern_cohort.csv'); jobs=list(d.groupby('target'))
 with ProcessPoolExecutor(3) as pool:r=pd.DataFrame([row for a in pool.map(run,jobs) for row in a])
 r.to_csv('results/accuracy/all_conformers.csv',index=False)
 for stage in ['before','qrnas']:
  main=pd.read_csv('results/accuracy/'+('modern_before' if stage=='before' else 'qrnas_modern')+'.csv').set_index('id')
  assert (r.query('conformer==1').set_index('id')[stage]-main.lddt).abs().max()<1e-10
 a=r.groupby(['id','target']).agg(n=('conformer','size'),mean_delta=('delta','mean'),minimum=('delta','min'),maximum=('delta','max'),first=('delta','first'),fraction_gain=('delta',lambda x:(x>0).mean())).reset_index()
 a['sign_switch']=(a.minimum<0)&(a.maximum>0)
 a.to_csv('results/accuracy/ensemble_summary.csv',index=False)
 print('pairs, all scores, both signs, first positive, mean positive',len(a),len(r),a.sign_switch.sum(),(a['first']>0).sum(),(a.mean_delta>0).sum())
