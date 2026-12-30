"""Within-target ranking without self-pairs, repeated model draws or cross-RNA comparisons."""
import numpy as np,pandas as pd
from pathlib import Path
from itertools import combinations
from analyze import boot
dest=Path('results/revision');dest.mkdir(exist_ok=True,parents=True)
metrics=['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']
def compare(a,b,k):
    # Positive means A is cleaner and a higher reference accuracy is desirable.
    clean=np.sign(b[k]-a[k])
    delta=a.b_lddt-b.b_lddt
    award=.5 if not clean or not delta else float(clean*delta>0)
    return dict(metric=k,a=a.id,b=b.id,delta_lddt=delta,delta_metric=a[k]-b[k],cleaner_tie=int(clean==0),
          lddt_tie=int(delta==0),award=award,strict=award if clean and delta else np.nan,
          marked=award if abs(delta)>.005 and clean else np.nan)
def run():
    frames=[]
    for group in ['archived','modern']:
        df=pd.read_csv('results/tables/baseline_'+group+'.csv')
        if group=='archived':
            z=pd.read_csv('results/curation/model_attribution.csv').set_index('id')
            df=df.join(z[['source_cluster','curated_stratum']],on='id',validate='one_to_one')
        else:df['source_cluster']=df.group;df['curated_stratum']='modern'
        for target,g in df.groupby('target'):
            for a,b in combinations([row for _,row in g.iterrows()],2):
                assert a.block==b.block
                for m in metrics:
                    if not np.isfinite(a[m]+b[m]+a.b_lddt+b.b_lddt):continue
                    frames.append(dict(dataset=group,target=target,block=a.block,same_family=a.method_family==b.method_family,
                        different_source=a.source_cluster!=b.source_cluster,
                        direct_neural=a.curated_stratum==b.curated_stratum=='direct neural',**compare(a,b,m)))
    rows=pd.DataFrame(frames);rows.to_csv(dest/'within_target_pairs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    result=[]
    for (name,k),f in rows.groupby(['dataset','metric']):
        for label,g in [('all',f),('independent source labels',f[f.different_source]),('same broad family',f[f.same_family]),('direct neural',f[f.direct_neural])]:
            if not len(g):continue
            for key in ['award','strict','marked']:
                u=g.dropna(subset=[key])
                if u.block.nunique()<2:continue
                means=u.groupby(['block','target'])[key].mean().reset_index()
                x=boot(means,[key]).iloc[0]
                result.append(dict(dataset=name,variable=k,subset=label,tie_policy=key,models=len(set(u.a)|set(u.b)),pairs=len(u),targets=len(means),blocks=u.block.nunique(),
                    tied_geometry=g.cleaner_tie.sum(),tied_accuracy=g.lddt_tie.sum(),wins=(u[key]==1).sum(),losses=(u[key]==0).sum(),
                    pooled=u[key].mean(),equal_target=x['mean'],low=x.ci_low,high=x.ci_high,equal_block=x.equal_block))
    d=pd.DataFrame(result);d.to_csv(dest/'within_target_summary.csv',index=False)
    print(d[(d.subset=='all')&(d.tie_policy=='award')].round(4).to_string(index=False))
if __name__=='__main__':run()
