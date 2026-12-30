"""Two-seed RNA study. Aggregate at target level before testing direction."""
from pathlib import Path
import math,sys,os,json
import pandas as pd,numpy as np
from scipy.stats import binomtest
from study5 import ROOT,PRIOR,sha,read,layout
O=ROOT/'results/review5'
R=ROOT/'results'
EPS=1e-12
def table(p):return pd.read_csv(p)
def write(name,items):
    rows=pd.DataFrame(items)
    assert len(rows)>0,name
    rows.to_csv(O/(name+'.csv'),index=False,float_format='%.17g')
def ci(k,n):
    if not n:return np.nan,np.nan
    i=binomtest(int(k),int(n)).proportion_ci(confidence_level=.95,method='exact')
    return i.low,i.high
def positive(x):return np.array(x)>EPS
def negative(x):return np.array(x)<-EPS
def signed(x):return positive(x).astype(int)-negative(x).astype(int)
def obs(x):return np.asarray(x)[np.isfinite(x)]
def joined(name,native,branches,allnative=True):
    root=R/name
    screen=table(root/'screening.csv')
    if name.startswith('run5'):
        raw,plan,out,seed,entry=layout(name[4:])
        assert len(screen)==len(entry)*(1 if name=='run5precision' else 2) and set(screen.reference_id)=={x['code'] for x in entry}
    assert screen.id.is_unique and set(screen.status)<={'eligible','excluded'}
    ok=screen[screen.status=='eligible'].copy()
    pairs=[];audit=[];confs=[]
    for prefix in ('','controls_'):
        logs=table(root/(prefix+'run_log.csv'))
        t=table(root/(prefix+'paired.csv'))
        states=table(root/(prefix+'states.csv'))
        cf=table(root/(prefix+'conformers.csv'))
        assert not logs.duplicated(['id','stage']).any() and not states.duplicated(['id','stage']).any()
        assert set(logs.status)<={'ok','failed'}
        assert set(zip(t.id,t.protocol))=={(l.id,l.stage) for l in logs.itertuples() if l.status=='ok'}
        assert not t.duplicated(['id','protocol']).any() and not cf.duplicated(['id','protocol','conformer']).any()
        state=states.set_index(['id','stage'])
        runs=logs.set_index(['id','stage'])
        for m in screen.itertuples():
            src=ROOT/m.source
            assert sha(src)==m.sha256
            info=json.loads(src.with_suffix('.json').read_text())
            assert info['reference_id']==m.reference_id and m.seed==info['seed'] and info['output_sha256']==m.sha256
            if m.status=='eligible':
                assert sha(root/'data/models'/(m.id+'.pdb'))==m.normalized_sha256==state.loc[(m.id,'before'),'sha256']
            for p in ((['qrnas_std'] if m.group=='mixed' else ['qrnas_std','obc2']) if prefix else ['qrnas','openmm']):
                k=(m.id,p)
                r=dict(series=name,id=m.id,code=m.reference_id,group=m.group,seed=m.seed,protocol=p,
                    prediction_sha256=m.sha256,screen=m.status,reason=m.reason,reference=m.reference_sha256,
                    inference_seconds=m.inference_s,status='excluded',input_sha256=None,output_sha256=None,seconds=np.nan,error=None)
                if m.status=='eligible':
                    l=runs.loc[k]
                    assert l.input_sha256==m.normalized_sha256
                    r.update(status=l.status,input_sha256=l.input_sha256,seconds=l.seconds,error=l.get('error'))
                    if l.status=='ok':
                        assert l.output_sha256==sha(root/'results'/p/(m.id+'.pdb'))==state.loc[k,'sha256']
                        r.update(output_sha256=l.output_sha256)
                        if p.startswith('qrnas'):assert l.steps==50
                        else:assert l.seed==120126 and l.energy_end_kJmol<=l.energy_start_kJmol+1e-4
                    else:assert pd.isna(l.output_sha256)
                else:assert k not in runs.index
                audit.append(r)
        assert len(logs)==sum(1 for r in audit if r['status']!='excluded' and (r['protocol'] in ['qrnas_std','obc2'])==bool(prefix))
        for p in ['clashscore','n_clashes','lddt','lddt_far','lddt_noOP','angle','rmsd','bond','pucker','suite','inf']:
            assert np.allclose(t['a_'+p]-t['b_'+p],t['d_'+p],equal_nan=True,atol=EPS)
        t['delta_H']=[state.loc[(m,p),'n_hydrogen']-state.loc[(m,'before'),'n_hydrogen'] for m,p in zip(t.id,t.protocol)]
        pairs.append(t);confs.append(cf)
    d=pd.concat(pairs,ignore_index=True)
    jitter=table(root/'rounding.csv')
    assert all(jitter.draws==64)
    d=d.merge(jitter[['id','protocol','any_sign_change','any_reversal','nominal','min_delta','max_delta']],on=['id','protocol'],validate='one_to_one',how='left')
    assert np.allclose(d.nominal,d.d_lddt,atol=EPS)
    states=table(root/'coordinate_replication.csv')
    assert len(states)==len(ok)+len(d) and states.rmsd_difference_A.abs().max()<1e-6
    d['series']=name;d['code']=d.reference_id
    if allnative:
        rn=table(R/native/'paired.csv')
        keep=['delta_'+x for x in ['ost_fixed','ost_symmetry','rnadvisor_lddt','rnadvisor_bb','mc_inf_all','primary_lddt','rnadvisor_rmsd_A','primary_rmsd_A']]
        d=d.merge(rn[['id','protocol']+keep],how='left',on=['id','protocol'],validate='one_to_one')
        mask=d.protocol.isin(['qrnas','openmm'])
        assert len(rn)==mask.sum() and np.allclose(d.d_lddt[mask],d.delta_primary_lddt[mask],atol=EPS)
        assert np.allclose(d.d_rmsd[mask],d.delta_primary_rmsd_A[mask],atol=EPS)
        d['d_historical']=[branches[(name,m,p)]-branches[(name,m,'before')] for m,p in zip(d.id,d.protocol)]
    return d,pd.DataFrame(audit),pd.concat(confs),states
def historical():
    s={}
    for path in (R/'localclash4/extension.json',O/'historical.json'):
        for r in json.loads(path.read_text())['records']:
            a,mid=r['name'][:-4].split('__',1)
            if path.parent==O:branch,stage=a.split('_',1)
            elif a.startswith('new_'):branch,stage=('expanded' if '_s1' in mid else 'seed2'),a[4:]
            else:continue
            k=branch,mid,stage
            assert k not in s and r['fragments'] is None
            s[k]=1000*r['n_clashes']/r['n_atoms']
    return s
def grouped(d,cf):
    keys=['code','group','protocol'];rows=[]
    metrics=[k for k in d if k.startswith(('b_','a_','d_','delta_'))]+['angle_mae_before','angle_mae_after','angle_mae_change','rms_shift_A']
    cidx=cf.set_index(['id','protocol']).sort_index()
    for (code,g,p),df in d.sort_values('seed').groupby(keys,sort=True):
        assert len(df)==df.seed.nunique()<=2
        if len(df)<2:continue
        row=dict(code=code,group=g,protocol=p,length=int(df.length.iloc[0]),nseeds=2)
        for k in metrics:
            x=df[k].to_numpy(dtype=float)
            row[k]=float(np.mean(x))
        for k in ['d_clashscore','d_lddt','d_n_clashes','d_angle']:
            for seed,v in enumerate(df[k],1):row[k+'_s'+str(seed)]=float(v)
        cc=[]
        for r in df.itertuples():
            cl=cidx.loc[[(r.id,p)]].sort_values('conformer')
            assert len(cl)==r.conformers and cl.conformer.tolist()==list(range(1,1+len(cl)))
            cc.append(cl.delta.to_numpy())
        q=np.mean(cc,axis=0)
        assert abs(q[0]-row['d_lddt'])<EPS
        row.update(ensemble_min=q.min(),ensemble_max=q.max(),ensemble_mean=q.mean(),conformers=len(q),
            jitter_floor=df.min_delta.mean(),jitter_ceiling=df.max_delta.mean(),
            any_jitter_sign_changes=int(df.any_sign_change.sum()),any_jitter_reversals=int(df.any_reversal.sum()))
        rows.append(row)
    return pd.DataFrame(rows)
def describe(label,g,p,cs,x):
    n=len(x);plan=len(cs);m=plan-n
    assert n==x.code.nunique() and m>=0
    clash=negative(x.d_clashscore);accuracy=positive(x.d_lddt)
    counts=clash.sum(),accuracy.sum()
    a,b=(clash&~accuracy).sum(),(~clash&accuracy).sum()
    assert a-b==clash.sum()-accuracy.sum()
    r=dict(cohort=label,group=g,protocol=p,planned=plan,n=n,missing=m,clash_down=counts[0],
        lddt_up=counts[1],joint=(clash&accuracy).sum(),clash_only=a,lddt_only=b,neither=(~clash&~accuracy).sum(),
        gap_pp=100*(a-b)/n if n else np.nan,gap_min_pp=100*(a-b-m)/plan if plan else np.nan,
        gap_max_pp=100*(a-b+m)/plan if plan else np.nan,
        conditional_pp=100*(accuracy[clash].mean()-accuracy[~clash].mean()) if clash.any() and (~clash).any() else np.nan)
    r['clash_low'],r['clash_high']=ci(counts[0],n)
    r['lddt_low'],r['lddt_high']=ci(counts[1],n)
    for k in ['d_lddt','d_clashscore','d_n_clashes','d_angle']:
        d1,d2=signed(x[k+'_s1']),signed(x[k+'_s2'])
        for suffix,val in [('both_up',((d1==1)&(d2==1)).sum()),('both_down',((d1==-1)&(d2==-1)).sum()),
             ('reversal',(d1*d2==-1).sum()),('with_tie',(d1*d2==0).sum())]:r[k+'_'+suffix]=val
    for k in ['d_lddt','d_lddt_far','d_lddt_noOP','d_clashscore','d_n_clashes','d_angle','angle_mae_change','d_bond','d_pucker','d_suite','d_inf','d_rmsd','rms_shift_A','d_historical','delta_mc_inf_all','delta_ost_fixed','delta_ost_symmetry','delta_rnadvisor_lddt','delta_rnadvisor_bb','delta_rnadvisor_rmsd_A']:
        if k not in x:continue
        v=obs(x[k])
        for suff,val in [('n',len(v)),('neg',negative(v).sum()),('pos',positive(v).sum()),('ties',(signed(v)==0).sum()),
            ('mean',v.mean() if len(v) else np.nan),('median',np.median(v) if len(v) else np.nan)]:
            r[k+'_'+suff]=val
    for cutoff,tag in [(0.001,'001'),(.005,'005')]:
        r['gain_'+tag]=(x.d_lddt>cutoff+EPS).sum();r['loss_'+tag]=(x.d_lddt<-cutoff-EPS).sum()
    r['min_gains_conformers']=positive(x.ensemble_min).sum();r['max_gains_conformers']=positive(x.ensemble_max).sum()
    r['mean_conformer_gains']=positive(x.ensemble_mean).sum()
    r['seed_jitter_sign_changes']=x.any_jitter_sign_changes.sum();r['seed_jitter_reversals']=x.any_jitter_reversals.sum()
    r['normalization_only']=(clash&~negative(x.d_n_clashes)).sum()
    if 'd_historical' in x:r['historical_switch']=(clash!=negative(x.d_historical)).sum()
    return r
def contrast(d):
    stats=[];rows=[]
    for p in ['qrnas','qrnas_std','openmm']:
        s=d[(d.protocol==p)&d.code.isin(PRIOR)&d.group.isin(['full','mixed'])]
        cols=['b_angle','a_angle','d_angle','angle_mae_before','angle_mae_after','angle_mae_change','b_clashscore','a_clashscore','d_clashscore','b_lddt','a_lddt','d_lddt']
        by=s.set_index(['group','code','seed'])
        for c in PRIOR:
            for i in [1,2]:
                r=dict(protocol=p,code=c,seed=i,paired=False,joint_direction=False)
                if ('mixed',c,i) in by.index and ('full',c,i) in by.index:
                    m,f=by.loc[('mixed',c,i)],by.loc[('full',c,i)]
                    r.update(paired=True,joint_direction=bool(m.d_angle<-EPS and f.d_angle>EPS))
                    for k in cols:
                        r['mixed_'+k]=m[k];r['full_'+k]=f[k];r['difference_'+k]=m[k]-f[k]
                rows.append(r)
        a=pd.DataFrame(rows).query('protocol==@p')
        for label,g in [('1',a[a.seed==1]),('2',a[a.seed==2]),('both',a)]:
            have=g.groupby('code').paired.all()
            event=g.groupby('code').joint_direction.all()
            n=int(have.sum());k=int(event.sum());lo,hi=ci(k,n)
            med=g[g.code.isin(have.index[have])].groupby('code').mean(numeric_only=True).median()
            stats.append(dict(protocol=p,seed=label,planned=len(PRIOR),paired=n,events=k,low=lo,high=hi,
                **{i:med[i] for i in med.index if i.startswith(('full_','mixed_','difference_'))}))
    write('precision_pairs',rows);write('precision',stats)
def run(trial=False):
    global O
    if trial:O=ROOT/'work/review5/trial'
    O.mkdir(parents=True,exist_ok=True)
    branches=[('expanded','rnexpand'),('seed2','rnseed2')]
    if not trial or (R/'run5precision/coordinate_replication.csv').exists():branches.append(('run5precision','rn5precision'))
    if not trial:branches.extend([('run5s1','rn5s1'),('run5s2','rn5s2')])
    legacy={} if trial else historical()
    ds,logs,confs,sts=zip(*(joined(n,f,legacy,not trial) for n,f in branches))
    d=pd.concat(ds,ignore_index=True);a=pd.concat(logs,ignore_index=True);cf=pd.concat(confs,ignore_index=True)
    assert not a.duplicated(['code','group','seed','protocol']).any() and len(d)==sum(a.status=='ok')
    assert set(zip(d.id,d.protocol))==set(zip(a[a.status=='ok'].id,a[a.status=='ok'].protocol))
    old=set(table(ROOT/'data/expansion/targets.csv').code);prev=set(PRIOR)
    levels=table(ROOT/'data/extension5/strata.csv')
    add=set(levels.code);primary=set(levels[levels.primary==1].code);strict=set(levels[levels.strict_eligible==1].code)
    assert len(primary)==4 and len(add)==5 and primary==add-{'9M6B'} and not old&add and prev<=old
    if not trial:
        assert len(a)==4*len(old|add)*4 + (len(old)+len(prev))*3
        assert {k:len(v) for k,v in a.drop_duplicates('id').groupby('group')}=={'full':30,'mixed':15,'portable':30}
        assert len(legacy)==sum(len(z) for z in sts)
    write('attempts',a);write('by_seed',d)
    x=grouped(d,cf);write('by_target',x)
    sets={'prior5':prev,'prior10':old,'prior_flagged':old-prev}
    if not trial:sets.update(new4=primary,new5=add,conditional=add-primary,pooled9=prev|primary,pooled10=prev|add,
        all15=old|add,monomer_only=primary-{'8HZE'},no_gdp=primary-{'9EBV'},no_alt=primary-{'9HRF'},
        strict=strict,pooled_monomer=prev|(primary-{'8HZE'}),no_scaffold12CI=primary-{'12CI'},
        no_scaffold12CI_or_dimer=primary-{'12CI','8HZE'},no_dimer_or_GDP=primary-{'8HZE','9EBV'},
        no_scaffold_dimer_or_GDP=primary-{'8HZE','9EBV','12CI'})
    if not trial:
        sets.update(pooled_transposed=(prev|primary)-{'9EBV'},
            pooled_relaxed=(prev|primary)-{'23JZ','8HZE','9EBV'},
            no_documented_scaffolds=(prev|primary)-{'23JZ','12CI'},
            no_predeposition=(prev|primary)-{'8ITS','8HZE'},
            combined_exclusions=(prev|primary)-{'8ITS','8HZE','9EBV','12CI','23JZ'})
        for c in sorted(primary|prev):sets['pooled9_minus_'+c]=(primary|prev)-{c}
    summaries=[];tests=[];byseed=[]
    for label,cs in sets.items():
        for g in ['full','portable']:
            for p in ['qrnas','qrnas_std','openmm','obc2']:
                sub=x[x.code.isin(cs)&x.group.eq(g)&x.protocol.eq(p)]
                r=describe(label,g,p,cs,sub);summaries.append(r)
                for i in [1,2]:
                    u=d[d.code.isin(cs)&d.group.eq(g)&d.protocol.eq(p)&d.seed.eq(i)]
                    byseed.append(dict(cohort=label,group=g,protocol=p,seed=i,planned=len(cs),observed=len(u),
                        clash_down=negative(u.d_clashscore).sum(),raw_down=negative(u.d_n_clashes).sum(),
                        angle_up=positive(u.d_angle).sum(),lddt_gain=positive(u.d_lddt).sum(),lddt_loss=negative(u.d_lddt).sum(),
                        mean_change=u.d_lddt.mean(),median_change=u.d_lddt.median(),rmsd_down=negative(u.d_rmsd).sum()))
                if label=='new4' and p=='qrnas':
                    k=int(r['clash_only']);m=k+int(r['lddt_only'])
                    tests.append(dict(group=g,complete=len(sub),planned=len(cs),clash_only=k,accuracy_only=m-k,
                        gap_pp=r['gap_pp'],discordant=m,raw_p=binomtest(k,m,.5).pvalue if m else 1.))
    if tests:
        tests.sort(key=lambda t:t['raw_p']);assert len(tests)==2
        tests[0]['holm_p']=min(2*tests[0]['raw_p'],1.)
        tests[1]['holm_p']=max(tests[1]['raw_p'],tests[0]['holm_p'])
        write('primary_tests',tests)
    write('cohorts',summaries);write('seed_summaries',byseed);contrast(d)
    print('Attempted/observed',len(a),len(d),'models',a.id.nunique(),'states',sum(map(len,sts)))
    print('Primary tests',tests)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    run('--trial' in sys.argv)

