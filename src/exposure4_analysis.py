"""Recompute and optionally verify all published exposure screens and outcome subsets offline."""
from __future__ import annotations
import argparse, csv, gzip, hashlib, io, json, random
import numpy as np
import pandas as pd
from exposure4_rfam import R,D,read,sha
H=D/'history'
CODES={r['code']:r for r in read(D/'targets.csv')}
L={k:int(t['length']) for k,t in CODES.items()}
assert len(CODES)==10
OUT={}
def emit(name,rows):
    df=pd.DataFrame(rows)
    assert not df.empty
    OUT[name+'.csv']=df.to_csv(index=False,lineterminator='\n',float_format='%.12g').encode()
    return df
def table(name):return pd.read_csv(R/(name+'.csv'),keep_default_na=False)
def traces(key,lengths):
    z=pd.read_csv(R/(key+'_tracebacks.csv.gz'))
    assert len(z)==len(lengths)*len(CODES) and z['query'].isin(L).all()
    assert z.ref_index.between(0,len(lengths)-1).all() and not z.duplicated(['query','ref_index']).any()
    n=z['query'].map(L); m=z.matches;p=z.paired;w=z['columns'];g=w-p
    assert (z.sw==2*m-2*(p-m)-g-4*z.gap_opens).all()
    assert (z.sw.between(0,2*n) & (m>=0) & (m<=p) & (g>=z.gap_opens) & (z.gap_opens>=0)).all()
    active=z.sw>0
    assert ((~active)|((z.q_start>=1)&(z.r_start>=1)&(z.q_end<=n)&(z.r_end<=np.array(lengths)[z.ref_index])&
             (z.q_end-z.q_start+z.r_end-z.r_start+2==p+w)&(p<=z.q_end-z.q_start+1)&(p<=z.r_end-z.r_start+1))).all()
    assert not z.loc[~active,z.columns[2:]].to_numpy().any()
    z['identity']=m/w.replace(0,1);z['query_coverage']=p/n;z['norm_sw']=z.sw/(2*n)
    z['local80']=(p*5>=4*n)&(m*5>=4*w);z['local90']=(p*5>=4*n)&(m*10>=9*w)
    z['wide60']=(p*5>=3*n)&(m*5>=4*w)
    return z
def first(z):
    return z.sort_values(['sw','ref_index'],ascending=[False,True]).iloc[0].to_dict()
def screen():
    with gzip.open(H/'chains.jsonl.gz','rt') as f:lib=list(map(json.loads,f))
    assert len({r['digest'] for r in lib})==len(lib)==5002
    pdb=traces('pdb',[t['length'] for t in lib])
    seed=pd.read_csv(R/'rfam_seed_index.csv.gz',keep_default_na=False)
    assert len(seed)==90190 and seed.family.nunique()==4108 and seed.digest.nunique()==80661
    sr=seed.drop_duplicates('ref_index').sort_values('ref_index')
    assert np.array_equal(sr.ref_index,np.arange(80661)) and seed.groupby('ref_index').digest.nunique().max()==1
    rf=traces('rfam',sr.length.tolist())
    rf_matches=rf[rf.local80].merge(seed,on='ref_index')
    emit('rfam_seed_matches',rf_matches)
    hits=table('family_hits');hits=hits[hits.role=='target'];links=table('family_pdb')
    dates=table('dated_exemplars').set_index('code').release.to_dict()
    targets=table('target_dates').set_index('code')
    assert len(targets)==10 and targets.index.is_unique
    splits=table('public_split_ids')
    v3=pd.read_csv(H/'neighbours.csv').query("set=='replication'").set_index(['cutoff','code'])
    coverage=pd.read_csv(H/'coverage.csv').set_index('cutoff')
    rows=[];matches=[]
    for b in table('boundaries').itertuples():
        k=b.window
        acc=set((H/(k+'_accessions.txt')).read_text().split())
        assert len(acc)==b.inclusive_n==b.strict_n and sha(''.join(i+'\n' for i in sorted(acc)))==b.sorted_accessions_sha256
        ids={i:sorted(n for n in r['chains'] if n.split('_')[0].upper() in acc) for i,r in enumerate(lib)}
        ids={i:v for i,v in ids.items() if v}
        assert len(ids)==coverage.loc[k,'unique_sequences'] and sum(map(len,ids.values()))==coverage.loc[k,'chains']
        pool=pdb[pdb.ref_index.isin(ids)]
        for code,t in CODES.items():
            n=L[code];target=targets.loc[code]
            assert target.release==t['release']>b.cutoff and target.sha256==t['sha256'] and code not in acc
            prev=v3.loc[k,code]
            sub=pool[pool['query']==code];best=first(sub)
            broad=sub[sub.wide60]
            strict=sub[sub.local80]
            lead=first(strict) if len(strict) else None
            mid=first(broad) if len(broad) else None
            def chain(v):return ids[v['ref_index']][0] if v else ''
            def when(v):return dates[chain(v).split('_')[0].upper()] if v else ''
            groups={best['ref_index']:'max_score'}
            if mid:groups.setdefault(mid['ref_index'],'best_wide')
            for i in strict.ref_index:groups.setdefault(i,'additional')
            for rec in sub[sub.ref_index.isin(groups)].to_dict('records'):
                i=rec['ref_index']
                for ch in ids[i] if rec['local80'] else ids[i][:1]:
                    release=dates[ch.split('_')[0].upper()]
                    assert release<b.cutoff
                    matches.append(dict(window=k,representative=groups[i],chain=ch,release=release,**rec))
            fam=set(hits[hits['query']==code].family)
            acs={v.upper() for v in links[links.rfam_acc.isin(fam)].pdb_id}&acc
            assert all(dates[v]<b.cutoff for v in acs)
            ex=min(acs,key=lambda v:(dates[v],v)) if acs else ''
            sd=rf_matches[rf_matches['query']==code]
            rows.append(dict(code=code,model=k,length=n,release=target.release,deposited=target.deposited,
               reported_cutoff=b.cutoff,accession_in_historical_set=code in acc,released_pre_cutoff=target.release<b.cutoff,
               deposited_pre_cutoff=target.deposited<b.cutoff,training_membership='unverified_no_checkpoint_roster',
               boltz_repository_split_id_matches=('|'.join(splits[splits.id.str.upper()==code].filename) or 'none') if k=='boltz' else 'not_applicable',
               historical_exact_chains=prev.exact_length_and_sequence,historical_containing_chains=prev.full_query_contained,
               global_similarity=prev.max_global_similarity,global_chain=prev.nearest,global_release=dates[prev.nearest.split('_')[0].upper()],
               longest_query_fraction=prev.longest_fraction,longest_chain=prev.longest_example,
               v3_flag=bool(max(prev.max_global_similarity,prev.longest_fraction)>=.80),
               max_sw_chain=chain(best),max_sw_release=when(best),max_sw_normalized=best['norm_sw'],
               max_sw_identity=best['identity'],max_sw_paired_coverage=best['query_coverage'],
               pdb_80_80_unique_sequences=len(strict),pdb_80_80_chains=sum(len(ids[i]) for i in strict.ref_index),
               pdb_80_80_example=chain(lead),pdb_80_80_release=when(lead),
               pdb_80_80_identity=lead['identity'] if lead else None,pdb_80_80_coverage=lead['query_coverage'] if lead else None,
               pdb_80_80_norm_sw=lead['norm_sw'] if lead else None,pdb_80_90_unique_sequences=int(sub.local90.sum()),
               pdb_60_80_unique_sequences=len(broad),pdb_60_80_example=chain(mid),pdb_60_80_release=when(mid),
               rfam_cm='|'.join(sorted(fam)),historical_family_entries=len(acs),earliest_family_entry=ex,family_release=dates.get(ex,''),
               rfam_seed_80_80_unique=sd.ref_index.nunique(),rfam_seed_80_90_unique=sd[sd.local90].ref_index.nunique(),
               rfam_seed_full_exact_unique=sd[(sd.matches==n)&(sd['columns']==n)].ref_index.nunique(),
               seed_screen_relevance='distillation_proxy' if k=='boltz' else 'later_catalogue_only'))
    emit('pdb_matches',matches)
    return emit('target_flags',rows)
def audit_controls(flags):
    q=table('family_queries').set_index('query'); hits=table('family_hits')
    assert len(q)==113 and q.index.is_unique and (hits.inc=='!').all()
    for code,t in CODES.items():
        s=t['sequence'];assert q.loc[code,'digest']==sha(s)
        for i in range(10):
            a=list(s);random.Random(f'exposure4:{code}:{i}').shuffle(a)
            assert q.loc[f'shuffle_{code}_{i:02}','digest']==sha(''.join(a))
    neg=set(q[q.role=='mononucleotide_shuffle'].index)
    pos=set(q[q.role=='seed_positive'].index)
    assert len(neg)==100 and len(pos)==3 and set(hits['query'])<=set(q.index)
    controls=[]
    def add(name,n,shuf,matched,positive=None):
        controls.append(dict(screen=name,n_library=n,n_queries=10,n_flagged_targets=int(matched),n_shuffles=100,
           n_flagged_shuffles=int(shuf),n_positive_controls=3 if positive is not None else 0,n_detected=positive))
    add('CM_GA',4108,sum(qi in set(hits['query']) for qi in neg),hits[hits.role=='target']['query'].nunique(),
        sum('positive_'+h.family==h.query for h in hits.itertuples()))
    for k in ('chai','boltz','rfam'):
        fl=flags[flags.model==('boltz' if k=='rfam' else k)]
        z=table('rfam_shuffle_controls') if k=='rfam' else table('shuffle_controls').query('cutoff==@k')
        assert len(z)==100 and set(z['query'])==neg and z.n_refs.nunique()==1
        for cond in ('80_80','80_90','60_80'):
            if 'hits_'+cond not in z:continue
            val='rfam_seed_'+cond+'_unique' if k=='rfam' else 'pdb_'+cond+'_unique_sequences'
            add(k+'_'+cond,int(z.n_refs.iloc[0]),sum(z['hits_'+cond]>0),sum(fl[val]>0))
    return emit('controls',controls)
def define_masks(flags):
    reasons=['v3_global_or_substring','pdb_80_80','historical_family_cm','boltz_seed_80_90','boltz_seed_80_80','pdb_60_80','early_deposition']
    masks={'all':[], 'v3':[0], 'local80':[0,1], 'family':[0,1,2,3], 'extra_seed80':[0,1,2,3,4],
           'wide60':[0,1,2,3,5], 'deposition':[0,1,2,3,6]}
    rows=[]
    for code in CODES:
        f=flags[flags.code==code];assert len(f)==2
        rules=[f.v3_flag,f.pdb_80_80_unique_sequences>0,f.historical_family_entries>0,
              (f.model=='boltz')&(f.rfam_seed_80_90_unique>0),(f.model=='boltz')&(f.rfam_seed_80_80_unique>0),
              f.pdb_60_80_unique_sequences>0,f.deposited_pre_cutoff]
        for name,inds in masks.items():
            why=[reasons[i]+'@'+'+'.join(f.loc[rules[i],'model']) for i in inds if rules[i].any()]
            rows.append(dict(subset=name,code=code,retained=not why,exclusion_reasons='|'.join(why)))
    e=emit('exclusions',rows)
    return {name:list(e[(e.subset==name)&e.retained].code) for name in masks}
def conditional_ci(x,n):
    if not n:return dict(proportion=None,lo95=None,hi95=None)
    from scipy.stats import binomtest
    a,b=binomtest(int(x),int(n)).proportion_ci(method='exact')
    return dict(proportion=x/n,lo95=a,hi95=b)
def effect_data():
    base=R.parent
    attempts=pd.read_csv(base/'expanded/attempts.csv')
    keys=['id','reference_id','group','seed','protocol']
    d=pd.concat([pd.read_csv(base/k/(prefix+'paired.csv')) for k in ('expanded','seed2') for prefix in ('','controls_')],ignore_index=True)
    assert len(attempts)==190 and len(d)==187 and not attempts.duplicated(keys[1:]).any()
    assert set(d.reference_id)==set(CODES)
    metrics=['d_clashscore','d_lddt','d_rmsd','d_inf','d_angle','angle_mae_change']
    j=attempts.merge(d[keys+metrics+['ens_mean']],on=keys,how='outer',suffixes=('_attempt',''),validate='1:1',indicator=True)
    assert (j.status.eq('ok')==j['_merge'].eq('both')).all() and (j.status.eq('failed')==j['_merge'].eq('left_only')).all()
    for c in metrics:np.testing.assert_allclose(j[c+'_attempt'],j[c],atol=1e-12,rtol=0,equal_nan=True)
    assert np.isfinite(j[j.status=='ok'][metrics+['ens_mean']]).all().all()
    return j[keys+['status']+metrics+['ens_mean']]
def effects(masks):
    d=effect_data()
    rows=[];revs=[];details=[];changes=[];joint=[]
    metrics={'d_clashscore':-1,'d_lddt':1,'d_rmsd':-1,'d_inf':1,'d_angle':-1,'angle_mae_change':-1,'ens_mean':1}
    def summarize(z,group,pr,seed,subset,n):
        label=dict(subset=subset,group=group,protocol=pr,seed=seed,eligible=n,complete=len(z),missing=n-len(z))
        for c,sgn in metrics.items():
            a=z[c];x=int((sgn*a>0).sum());ties=int((a==0).sum())
            rows.append(dict(**label,metric=c,improved=x,ties=ties,worsened=len(z)-x-ties,**conditional_ci(x,len(z)),
                        improve_lower=x/n,improve_upper=(x+n-len(z))/n,median=a.median(),mean=a.mean(),minimum=a.min(),maximum=a.max()))
        joint.append(dict(**label,clash_down=sum(z.d_clashscore<0),lddt_up=sum(z.d_lddt>0),both=sum((z.d_clashscore<0)&(z.d_lddt>0)),
                  angle_up=sum(z.d_angle>0),angle_down=sum(z.d_angle<0),mae_up=sum(z.angle_mae_change>0),
                  lddt_gt005=sum(z.d_lddt>.005),lddt_lt_minus005=sum(z.d_lddt<-.005),
                  median_clash=z.d_clashscore.median(),median_lddt=z.d_lddt.median(),median_angle=z.d_angle.median(),
                  median_angle_mae=z.angle_mae_change.median(),median_rmsd=z.d_rmsd.median(),median_inf=z.d_inf.median()))
    for name,panel in masks.items():
        n=len(panel);dd=d[d.reference_id.isin(panel)]
        for (group,pr),g in dd.groupby(['group','protocol']):
            for seed,z in g.groupby('seed'):
                assert len(z)==n
                summarize(z[z.status=='ok'],group,pr,str(seed),name,n)
            if group=='mixed':continue
            u=g[g.status=='ok'].groupby('reference_id')
            means=u[list(metrics)].mean().loc[u.size()==2]
            summarize(means,group,pr,'mean_of_1_2',name,n)
            for code,x in g.groupby('reference_id'):
                a=x.set_index('seed')
                if name=='all':
                    for c in metrics:
                        changes.append(dict(code=code,protocol=pr,group=group,metric=c,seed1=a.loc[1,c],seed2=a.loc[2,c],
                           both_available=code in means.index,mean=means.loc[code,c] if code in means.index else None))
        for seed in [1,2]:
            for pr in ['qrnas','qrnas_std','openmm','obc2']:
                u=dd[(dd.seed==seed)&(dd.protocol==pr)&(dd.group!='portable')]
                observed=(u.group=='mixed').any()
                a=u[u.group=='full'].set_index('reference_id').reindex(panel)
                b=u[u.group=='mixed'].set_index('reference_id').reindex(panel)
                ix=(a.status=='ok')&(b.status=='ok')
                event=(a.d_angle>0)&(b.d_angle<0)
                dif=(b.d_angle-a.d_angle)[ix];complete=int(ix.sum());k=int(event.sum()) if observed else None
                if name=='all' and observed:
                    for code in panel:
                        details.append(dict(code=code,protocol=pr,seed=seed,full_status=a.loc[code,'status'],
                          mixed_status=b.loc[code,'status'],full_d_angle=a.loc[code,'d_angle'],mixed_d_angle=b.loc[code,'d_angle'],
                          reversal=bool(event[code]) if ix[code] else None))
                revs.append(dict(subset=name,protocol=pr,seed=seed,availability='matched_branch' if observed else 'mixed_not_generated',
                      eligible=n,attempted=n if observed else 0,complete=complete,failed_pair=n-complete if observed else 0,
                      reversals=k,**conditional_ci(k,complete),fraction_lower=k/n if observed else None,
                      fraction_upper=(k+n-complete)/n if observed else None,
                      mixed_minus_full_median=dif.median() if complete else None,
                      mixed_minus_full_min=dif.min() if complete else None,mixed_minus_full_max=dif.max() if complete else None))
    emit('target_seed_changes',changes);emit('reversal_by_target',details)
    emit('outcomes',rows);z=emit('effects',joint);r=emit('reversal',revs)
    # Verify that the current panels reconstruct both previously reported reversal analyses.
    old=pd.read_csv(R.parent/'expanded/reversal.csv')
    for now,before in [('all','all'),('v3','no_close_history')]:
        for t in old[(old.subset==before)&(old.metric=='d_angle')].itertuples():
            q=r[(r.subset==now)&(r.protocol==t.protocol)&(r.seed==1)].iloc[0]
            assert q.complete==t.n and q.reversals==t.events and np.isclose(q.mixed_minus_full_median,t.mixed_minus_full_median)
    print(z[(z.protocol=='qrnas')&(z.subset=='family')].to_string(index=False))
    print(r[(r.protocol=='qrnas')&(r.seed==1)].to_string(index=False))
def audit_ties(flags):
    # A query is positive if at least one subject passes. Compare the first,
    # any and all optimal paths for each subject with the independent rerun.
    t=table('optimal_ties')
    assert len(t)==80 and not t.duplicated(['query','library','criterion']).any()
    assert ((t.all_qualify<=t.first_qualifies)&(t.first_qualifies<=t.any_qualifies)&
            (t.any_qualifies-t.all_qualify==t.variable)&(t.enumerated<=t.screened)).all()
    for r in t.itertuples():
        f=flags[(flags.code==r.query)&(flags.model==('boltz' if r.library=='rfam' else r.library))].iloc[0]
        field='rfam_seed_'+r.criterion+'_unique' if r.library=='rfam' else 'pdb_'+r.criterion+'_unique_sequences'
        assert f[field]==r.first_qualifies
        assert r.screened=={'chai':3959,'boltz':5002,'rfam':80661}[r.library]
        if (r.any_qualifies>0)!=(r.all_qualify>0):
            assert f.v3_flag and f.historical_family_entries and r.library=='rfam' and r.criterion=='80_90'
    print('Checked tied optima across 80 target, library and threshold combinations.')
def audit_inputs():
    from pathlib import Path
    root=R.parents[1]
    manifest=read(R/'frozen_inputs.csv')
    for row in manifest:
        p=root/row['path']
        with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['sha256'],row['path']
    print('Verified',len(manifest),'frozen evidence files.')
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true',help='Compare recomputed output bytes with frozen tables without writing.')
    args=parser.parse_args()
    if args.verify:audit_inputs()
    f=screen();audit_controls(f);audit_ties(f);masks=define_masks(f);effects(masks)
    for name,raw in OUT.items():
        path=R/name
        if args.verify:
            assert path.read_bytes()==raw, f'Disagreement in {name}'
        else:path.write_bytes(raw)
    print('Verified' if args.verify else 'Rebuilt',len(OUT),'tables from 856,630 pair summaries and 190 refinement attempts.')
if __name__=='__main__':main()
