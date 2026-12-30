"""Aggregate original RNAdvisor and OpenStructure records, keeping endpoints distinct."""
import csv,gzip,hashlib,io,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from rnmore import ROOT, OUT, W, matrix, listed, sha

def compressed(name,records):
    with (OUT/name).open('wb') as f, gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as g:
        for record in records:
            g.write((json.dumps(record,sort_keys=True,separators=(',',':'))+'\n').encode())
def rec(r,tag):
    fn=W/'ost'/(r.pdb+'.'+tag+'.json')
    d=json.loads(fn.read_text())
    for k in ['pdb','refpdb','sha256','ref_sha256']:assert d[k]==getattr(r,k)
    return d['values']
def summarize_ost(which):
    src=matrix(which)
    rows=[];raw=[]
    for r in src.itertuples():
        x=rec(r,'helper')
        assert x['status']=='SUCCESS' and x['ost_version']=='2.9.2' and x['chain_mapping']=={'A':'A'} and not x['inconsistent_residues']
        assert x['model']=='/in/'+r.pdb and x['reference']=='/in/'+r.refpdb and not x['lddt_no_stereochecks']
        result=dict(rnadvisor_lddt=x['lddt'],rnadvisor_bb=x['bb_lddt'])
        for key in ['model_clashes','model_bad_bonds','model_bad_angles','reference_clashes','reference_bad_bonds','reference_bad_angles']:
            result['ost_'+key]=len(x[key])
        y=rec(r,'controls')
        result.update(ost_fixed=y['fixed'],ost_symmetry=y['symmetry'],ost_bb=y['bb'],
                      abs_ost_fixed_difference=abs(y['fixed']-r.primary_lddt),
                      primary_rounded=round(r.primary_lddt,3),ost_symmetry_rounded=round(y['symmetry'],3))
        assert round(y['bb'],3)==x['bb_lddt'],(r.id,y['bb'],x['bb_lddt'])
        assert result['abs_ost_fixed_difference']<0.0001,(r.id,result)
        if which=='smoke':
            z=rec(r,'direct')
            assert round(z['default'],3)==x['lddt'] and round(z['bb'],3)==x['bb_lddt']
            assert abs(z['unchecked']-y['symmetry'])<1e-10
            result.update(ost_default_full=z['default'],ost_unchecked_full=z['unchecked'])
        rows.append(result)
        raw.append(dict(pdb=r.pdb,refpdb=r.refpdb,sha256=r.sha256,ref_sha256=r.ref_sha256,helper=x,controls=y))
    df=pd.concat([src,pd.DataFrame(rows)],axis=1)
    df.to_csv(OUT/(which+'_ost.csv'),index=False)
    print(which,'n =',len(df),'maximum |OST fixed - primary|',df.abs_ost_fixed_difference.max())
    if which=='panel':compressed('ost_records.jsonl.gz',raw)
    return df
def summarize_mc():
    df=pd.read_csv(OUT/'all_mc.csv',float_precision='round_trip')
    assert set(df.pdb)==set(matrix('all').pdb)
    d=dict(zip(df.pdb,df.mcout_sha256));d.update(dict(zip(df.refpdb,df.ref_mcout_sha256)))
    raw=[]
    for name in sorted(d):
        out=W/'tmp'/(name+'.mcout')
        assert sha(out)==d[name]
        log=(W/'logs'/(name+'.log')).read_text()
        raw.append(dict(pdb=name,stdout=out.read_text(),stderr=log))
    compressed('mc_records.jsonl.gz',raw)
    print('MC-Annotate',len(raw),'states plus references,',sum(bool(x['stderr']) for x in raw),'nonempty stderr files')
    print('Native RMSD maximum difference',df.abs_rmsd_difference_A.max())
    return df
def add_intervals(row,blocks,clash,gain,change):
    # Same 16 challenge blocks, weighting and seed as the main study.
    group=pd.DataFrame(dict(block=blocks.values,gain=gain.astype(float),gap=clash.astype(float)-gain,
                            delta=change,n=np.ones(len(gain)))).groupby('block').sum()
    assert len(group)==16
    weights=np.random.default_rng(2206).multinomial(16,np.full(16,1/16),size=10_000)
    stats=weights@group[['gain','gap','delta','n']].to_numpy()
    for i,k in enumerate(['gain_rate','clash_gain_rate_minus_gain_rate','mean_change']):
        row[k]=float(group.iloc[:,i].sum()/group.n.sum())
        row[k+'_lo'],row[k+'_hi']=np.percentile(stats[:,i]/stats[:,3],[2.5,97.5])

def screen_effects(df):
    # These are descriptive strata conditioned on both states. Flags are OST's own.
    d=df.set_index(['stage','id'])
    model_cols=['ost_model_'+x for x in ('clashes','bad_bonds','bad_angles')]
    ref_cols=['ost_reference_'+x for x in ('clashes','bad_bonds','bad_angles')]
    out=[]
    for stage in ['qrnas','openmm']:
        pre=d.loc['before'].sort_index()
        post=d.loc[stage].sort_index()
        assert pre.index.equals(post.index) and (pre[ref_cols]==post[ref_cols]).all().all()
        before=pre[model_cols].sum(axis=1)>0
        after=post[model_cols].sum(axis=1)>0
        ref=pre[ref_cols].sum(axis=1)>0
        group=pd.Series(np.array(['none','before_only','after_only','both'])[before.astype(int)+2*after.astype(int)],index=before.index)
        for label in ('none','before_only','after_only','both'):
            subset=group==label
            for metric in ('rnadvisor_lddt','ost_symmetry_rounded','primary_lddt'):
                delta=(post[metric]-pre[metric])[subset]
                if metric!='primary_lddt':delta=delta.round(3)
                out.append(dict(protocol=stage,ost_model_diagnostics=label,metric=metric,n=len(delta),
                       with_reference_diagnostics=ref[subset].sum(),increased=(delta>0).sum(),decreased=(delta<0).sum(),
                       tied=(delta==0).sum(),mean_change=delta.mean(),median_change=delta.median()))
    pd.DataFrame(out).to_csv(OUT/'screening.csv',index=False)
    clean=df[model_cols+ref_cols].sum(axis=1)==0
    print('No OST diagnostics',clean.sum(),'mismatched at 3 decimal places',(clean & (df.rnadvisor_lddt!=df.ost_symmetry_rounded)).sum())

def pairs(m,ost):
    screen_effects(ost)
    mc=m[m.panel & m.stage.isin(['before','qrnas','openmm'])]
    d=ost.merge(mc[['pdb','sha256','rnadvisor_rmsd_A','mc_inf_all','mc_inf_wc','mc_inf_nwc','mc_inf_stack']],
                on=['pdb','sha256'],how='inner',validate='one_to_one')
    assert len(d)==450
    d=d.set_index(['stage','id'])
    measures=['primary_lddt','primary_rounded','ost_fixed','ost_symmetry','ost_symmetry_rounded','rnadvisor_lddt','ost_bb',
              'rnadvisor_bb','barnaba_inf','mc_inf_all','mc_inf_wc','mc_inf_nwc','mc_inf_stack','primary_rmsd_A','rnadvisor_rmsd_A']
    items=[];summary=[]
    for stage in ['qrnas','openmm']:
        source=pd.read_csv(ROOT/f'results/tables/paired_{stage}.csv',float_precision='round_trip').set_index('id')
        src=source.loc[sorted(listed('panel')),['target','block','d_clashscore','clash_gain']].copy()
        src['protocol']=stage
        a=d.loc['before'].reindex(src.index);b=d.loc[stage].reindex(src.index)
        assert np.all(a.target==b.target) and np.all(a.target==src.target)
        for k in measures:
            pre=a[k].values;post=b[k].values
            change=post-pre
            if k in ['rnadvisor_lddt','rnadvisor_bb','primary_rounded','ost_symmetry_rounded']:
                change=np.round(change,3)
            src['before_'+k]=pre;src['after_'+k]=post;src['delta_'+k]=change
            valid=np.isfinite(change)
            gain=change<0 if k.endswith('_A') else change>0
            loss=change>0 if k.endswith('_A') else change<0
            clash=(src.clash_gain.to_numpy()==1)
            assert np.sum(valid)==np.sum(gain)+np.sum(loss)+sum(change==0)
            row=dict(protocol=stage,metric=k,n=len(src),valid=valid.sum(),improved=gain.sum(),unchanged=(change==0).sum(),worse=loss.sum(),
                     lower_clashscore_valid=(clash & valid).sum(),lower_clashscore_and_improved=(clash & gain).sum(),
                     lower_clashscore_and_worse=(clash & loss).sum(),mean_change=np.nanmean(change),median_change=np.nanmedian(change),
                     more_than_005_positive=np.sum(change>0.005),more_than_005_negative=np.sum(change<-.005))
            if k in ['primary_lddt','ost_fixed','ost_symmetry','rnadvisor_lddt','ost_bb','rnadvisor_bb']:
                row['direction_differs_from_primary']=sum(np.sign(change)!=np.sign(src.delta_primary_lddt))
                row['opposite_direction_to_primary']=sum((change*src.delta_primary_lddt)<0)
            if k=='mc_inf_all':
                row['direction_differs_from_barnaba']=sum(np.sign(change)!=np.sign(src.delta_barnaba_inf))
            if valid.all():add_intervals(row,src.block,clash,gain,change)
            summary.append(row)
        items.append(src.reset_index())
    result=pd.concat(items,ignore_index=True);result.to_csv(OUT/'paired.csv',index=False)
    df=pd.DataFrame(summary)
    df.to_csv(OUT/'summary.csv',index=False)
    print(df[['protocol','metric','valid','improved','unchanged','worse','lower_clashscore_and_worse','median_change']].to_string(index=False))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    mode=sys.argv[1]
    if mode=='smoke':summarize_ost('smoke')
    elif mode=='all':pairs(summarize_mc(),summarize_ost('panel'))
    else:raise SystemExit('Choose smoke or all')
