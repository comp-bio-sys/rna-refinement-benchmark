"""Post hoc joint outcomes by workflow, mapping transitions and matched predictor contrasts."""
import numpy as np,pandas as pd,sys
from pathlib import Path
out=Path('results/expanded')
def read(p):return pd.read_csv('results/'+p+'.csv')
def write(x,n):x.to_csv(out/(n+'.csv'),index=False)
def joint():
    attr=read('curation/model_attribution')
    q=read('expanded/four_settings')
    q=q.merge(attr[attr.panel],on=['target','block','id'],validate='many_to_one')
    assert len(q)==600 and q.groupby('id').size().eq(4).all()
    q['clash_gain']=q.d_clashscore<0;q['lddt_gain']=q.d_lddt>0
    q['joint_gain']=q.clash_gain&q.lddt_gain
    q['angle_safe']=q.joint_gain&(q.d_angle<=0)
    q['both_angle_safe']=q.angle_safe&(q.d_mae<=0)
    q['beyond005']=q.joint_gain&(q.d_lddt>.005)
    q['accuracy_all']=q.lddt_gain&(q.d_rmsd<0)&(q.d_inf>0)
    q['joint_three']=q.accuracy_all&q.clash_gain
    q['conflicting']=q.clash_gain&(q.d_lddt<0)
    q['angle_up']=q.d_angle>0;q['mae_up']=q.d_mae>0
    flags=['clash_gain','lddt_gain','joint_gain','conflicting','angle_safe','both_angle_safe','beyond005','accuracy_all','joint_three','angle_up','mae_up']
    write(q[['id','target','block','method_family','curated_stratum','protocol']+flags],'joint_indicators')
    stats=[]
    for pr,d in q.groupby('protocol'):
        for scope in ['all','method_family','curated_stratum']:
            for group,g in ([('all',d)] if scope=='all' else d.groupby(scope)):
                blocks=g.groupby('block').joint_gain.agg(['sum','size'])
                loo=(g.joint_gain.sum()-blocks['sum'])/(len(g)-blocks['size'])
                stats.append(dict(protocol=pr,scope=scope,workflow=group,n=len(g),targets=g.target.nunique(),blocks=len(blocks),sources=g.source_cluster.nunique(),
                    **{k:g[k].sum() for k in flags},joint_rate=g.joint_gain.mean(),block_mean=(blocks['sum']/blocks['size']).mean(),
                    min_leave_one_block_out=loo.min(),max_leave_one_block_out=loo.max()))
    s=pd.DataFrame(stats);write(s,'joint_workflows')
    print(s.query("protocol=='qrnas' and workflow in ('all','deep learning','direct neural','SimRNA')").round(5).to_string(index=False))
    raw=pd.read_csv('results/curation/reference_scores.csv.gz')
    slices=[raw[raw.analysis==key].set_index('id').sort_index() for key in ('organizer_full_mapped','organizer_same_mask','deposited')]
    x,y,z=slices
    assert len(x)==134 and x.index.equals(y.index) and y.index.equals(z.index) and (y.atoms==z.atoms).all()
    changes=[]
    for kind in ['qrnas','openmm']:
        k=kind+'_clash_gain'
        assert (x[k]==y[k]).all() and (y[k]==z[k]).all()
        w=pd.DataFrame(dict(protocol=kind,id=x.index,clash_gain=x[k],n_full=x.atoms,n_shared=y.atoms))
        for key,d in zip(['full','restricted','deposition'],slices):w[key]=d[kind+'_d_lddt']
        w['mask_flip']=np.sign(w.full)!=np.sign(w.restricted)
        w['reference_flip']=np.sign(w.restricted)!=np.sign(w.deposition)
        changes.append(w)
        print(kind,(w[['full','restricted','deposition']]>0).sum().tolist(),w.mask_flip.sum(),w.reference_flip.sum(),(w.mask_flip&w.reference_flip).sum())
    write(pd.concat(changes,ignore_index=True),'reference_transitions')
    p=read('expanded/paired').query("protocol=='qrnas'")
    a,b=[p[p.group==t].set_index('reference_id').sort_index() for t in ('full','mixed')]
    assert a.index.equals(b.index) and len(a)==10
    paired=pd.concat([g[[side+'_'+key for key in ('lddt','clashscore','angle','bond') for side in ('b','a','d')]].add_prefix(name+'_') for name,g in [('full',a),('mixed',b)]],axis=1)
    write(paired.reset_index(),'precision_levels')
    for col in ('a_lddt','a_angle'):print(col,a[col].median(),b[col].median(),(b[col]>a[col]).sum())
    print(p.loc[(p.group!='mixed')&((p.d_lddt>0)|(p.conformers>1)),['id','d_lddt','ens_min','ens_max']].to_string(index=False))
def matched():
    dat=read('seed2/target_pairs')
    rows=[];details=[]
    for pr in ('qrnas','qrnas_std','openmm','obc2'):
        for metric in ('d_lddt','d_clashscore','d_rmsd','d_inf','d_angle','angle_mae_change'):
            v=dat[(dat.protocol==pr)&(dat.metric==metric)]
            z=v.pivot(index='reference_id',columns='group',values='mean').dropna().sort_index()
            if pr in ('qrnas','qrnas_std'):assert len(z)==10
            z['boltz_minus_chai']=z.full-z.portable
            z['close_history']=z.index.isin(['9JA7','9MFH'])
            z['metric']=metric;z['protocol']=pr
            details.append(z.reset_index())
            for subset,t in [('all',z),('no_close_history',z[~z.close_history])]:
                d=t.boltz_minus_chai.to_numpy()
                n=len(d)
                rng=np.random.default_rng(59130)
                lo,hi=np.quantile(rng.choice(d,size=(10000,n),replace=True).mean(axis=1),[.025,.975])
                loo=(d.sum()-d)/(n-1)
                rows.append(dict(protocol=pr,metric=metric,subset=subset,n=n,mean_full=t.full.mean(),mean_portable=t.portable.mean(),
                    mean_full_minus_portable=d.mean(),median_full_minus_portable=np.median(d),lower=lo,upper=hi,loo_min=loo.min(),loo_max=loo.max(),
                    positive=sum(d>0),negative=sum(d<0),tie=sum(d==0)))
    write(pd.concat(details,ignore_index=True),'target_contrasts')
    write(pd.DataFrame(rows),'predictor_contrasts')
if __name__=='__main__':
    joint()
    if '--challenge-only' not in sys.argv:matched()
