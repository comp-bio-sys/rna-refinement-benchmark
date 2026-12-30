"""Independent readback, direction changes and reference uncertainty under both clash definitions."""
import gzip,json,csv
from pathlib import Path
import numpy as np,pandas as pd
import localclash4 as client
import localclash4_extension as ext
OUT=client.OUT
def transactions():
    client.verify();ext.verify()
    tx=json.loads((OUT/'records.json').read_text())['records'][:450]
    with gzip.open(OUT.parent/'rnaqua4/primary.jsonl.gz','rt') as f:
        independent={r['stage']+'__'+r['id']+'.pdb':r for r in map(json.loads,f)}
    assert len(independent)==450
    for r in tx:
        a=independent[r['name']]
        assert a['score']==r['reported'] and a['status']=='ok'
        for key in ('n_atoms','n_clashes','n_occupancy_reset','normalized_sha256','input_sha256'):assert a[key]==r[key],(key,r['name'])
    tx+=json.loads((OUT/'extension.json').read_text())['records']
    scores={}
    for r in tx:
        stage,mid=r['name'][:-4].split('__',1)
        assert not r['fragments'] and not r['n_occupancy_reset']
        scores[stage,mid]=(1000*r['n_clashes']/r['n_atoms'],r['reported'],r['n_clashes'],r['n_atoms'])
    assert len(scores)==987
    return scores
def data(scores):
    bypanel=[]
    for panel in ['challenge','expanded','seed2']:
        if panel=='challenge':
            x=pd.read_csv('results/expanded/four_settings.csv')
            x=x.merge(pd.read_csv('data/cohort.csv').query('panel')[['id','method_family']],on='id',validate='m:1')
            x['group']=x['method_family'];x['seed']=0
            x['protocol']=x.protocol.replace({'vacuum':'openmm','standard':'qrnas_std'})
            x['reference_id']=x.target
            stages={'qrnas_std':'standard'}
        else:
            x=pd.concat([pd.read_csv('results/'+panel+'/'+k+'paired.csv') for k in ('','controls_')])
            stages={}
        for r in x.itertuples():
            prefix='' if panel=='challenge' else 'new_'
            b,d,bc,bn=scores[prefix+'before',r.id];a,e,ac,an=scores[prefix+stages.get(r.protocol,r.protocol),r.id]
            bypanel.append(dict(panel=panel,id=r.id,target=r.reference_id,block=r.block if panel=='challenge' else r.reference_id,
                 group=r.group,seed=r.seed,protocol=r.protocol,modern=r.d_clashscore,
                 historical=1000*(ac*bn-bc*an)/(an*bn),client_rounded=e-d,hist_count=ac-bc,hist_n_before=bn,hist_n_after=an,d_lddt=r.d_lddt,d_angle=r.d_angle))
    p=pd.DataFrame(bypanel)
    assert len(p)==787 and not p.duplicated(['id','protocol']).any()
    raw=[]
    for protocol,paths in {'qrnas':['tables/paired_qrnas'],'openmm':['tables/paired_openmm'],'qrnas_std':['qrstd3/50/paired'],
            'obc2':['revision/paired_openmm_obc','revision/paired_openmm_obc_check']}.items():
        for path in paths:
            raw.append(pd.read_csv('results/'+path+'.csv')[['id','d_n_clashes']].assign(protocol=protocol))
    for root in ('seed2','expanded'):
        for file in ('paired','controls_paired'):
            raw.append(pd.read_csv(f'results/{root}/{file}.csv')[['id','protocol','d_n_clashes']])
    p=p.merge(pd.concat(raw),on=['id','protocol'],validate='1:1',how='left')
    assert p.d_n_clashes.notna().all()
    p.to_csv(OUT/'paired_definitions.csv',index=False)
    return p
def summarize(p):
    rows=[];m=pd.read_csv('results/review4/mapped_scores.csv').query('scenario=="deposited"')
    for protocol,g in p[p.panel=='challenge'].groupby('protocol'):
        key={'openmm':'vacuum','qrnas_std':'standard'}.get(protocol,protocol)
        dep=m[m.protocol==key].set_index('id')
        g=g.set_index('id');assert len(g)==150 and len(dep)==134
        for method in ('modern','historical','client_rounded'):
            c=g[method]<0;y=g.d_lddt>0
            assert c.sum() and (~c).sum()
            # C is observed for every model. Only the deposited-reference lDDT sign is unknown.
            A=c.loc[dep.index]
            k=(~g.index.isin(dep.index));assert k.sum()==16
            u_c=int(c[k].sum());u_n=int((~c[k]).sum())
            for metric in ('lddt','lddt_noOP','lddt_far'):
                hit=dep[metric]>0;h=hit.sum()
                h_c=(A&hit).sum();h_n=(~A&hit).sum()
                lo=h_c/c.sum()-(h_n+u_n)/(~c).sum()
                hi=(h_c+u_c)/c.sum()-h_n/(~c).sum()
                worst=c.astype(float)-hit.astype(float).reindex(g.index,fill_value=1)
                raw=g.d_n_clashes if method=='modern' else g.hist_count
                rows.append(dict(protocol=protocol,clash=method,metric=metric,raw_count_down=(raw<0).sum(),raw_gain_changed=((raw<0)!=c).sum(),n=len(g),clash_down=c.sum(),
                    clash_up=(g[method]>0).sum(),clash_tie=(g[method]==0).sum(),clash_median=g[method].median(),
                    gain_status_changes=(c!=(g.modern<0)).sum(),strict_flips=(g[method]*g.modern<0).sum(),
                    changed_by_reporting=((g.historical<0)!=(g.client_rounded<0)).sum(),
                    primary_lddt_up=y.sum(),primary_both=(c&y).sum(),primary_discordant=(c&(g.d_lddt<0)).sum(),
                    primary_conditional_difference_pp=100*(y[c].mean()-y[~c].mean()),known_n=len(dep),known_clash=A.sum(),
                    mapped_gains=h,mapped_joint=h_c,gap_min_pp=100*(c.sum()-h-16)/150,gap_max_pp=100*(c.sum()-h)/150,
                    equal_block_gap_min_pp=100*worst.groupby(g.block).mean().mean(),
                    block_deleted_gap_min_pp=100*min(worst[g.block!=b].mean() for b in g.block.unique()),
                    conditional_min_pp=100*lo,conditional_max_pp=100*hi))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'challenge_sensitivity.csv',index=False)
    print(df.query('metric=="lddt" and clash!="client_rounded"')[['protocol','clash','clash_down','strict_flips','primary_both','gap_min_pp','gap_max_pp','conditional_min_pp','conditional_max_pp']].to_string(index=False))
def neural(p):
    rows=[]
    f=pd.read_csv('results/exposure4/exclusions.csv')
    for subset,v in f[f.retained].groupby('subset'):
        for (protocol,group),g in p[(p.seed>0)&p.target.isin(v.code)].groupby(['protocol','group']):
            for seed in ['1','2','mean']:
                ids=g.groupby('target').size()
                if seed=='mean':
                    q=g[g.target.isin(ids[ids==2].index)].groupby('target').mean(numeric_only=True)
                else:q=g[g.seed==int(seed)]
                if not len(q):continue
                for c in ('modern','historical','client_rounded'):
                    rows.append(dict(subset=subset,protocol=protocol,group=group,seed=seed,eligible=len(v),complete=len(q),
                        clash=c,clash_down=(q[c]<0).sum(),lddt_up=(q.d_lddt>0).sum(),
                        joint=((q[c]<0)&(q.d_lddt>0)).sum(),clash_median=q[c].median(),
                        angle_up=(q.d_angle>0).sum(),strict_flips=(q[c]*q.modern<0).sum()))
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'neural_sensitivity.csv',index=False)
    print(result.query('protocol=="qrnas" and subset=="family" and seed=="mean"').to_string(index=False))
def figure():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator
    df=pd.read_csv(OUT/'challenge_sensitivity.csv').query('metric=="lddt"').set_index(['protocol','clash'])
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(7.1,3.55),sharey=True)
    colors=['#146983','#B65025']
    labs=['Accelerated QRNAS','Standard QRNAS','OpenMM vacuum','OpenMM OBC2']
    for i,ax in enumerate(axes):
        for j,k in enumerate(['qrnas','qrnas_std','openmm','obc2']):
            for m,method in enumerate(['modern','historical']):
                r=df.loc[k,method]
                field=('gap','conditional')[i]
                a,b=(r[field+'_'+s+'_pp'] for s in ('min','max'))
                y=3-j+(.115 if m==0 else -.115)
                ax.plot([a,b],[y,y],lw=3.1,solid_capstyle='butt',color=colors[m])
                ax.plot([a,b],[y,y],'|',ms=7,mew=1.2,color=colors[m])
        ax.set_yticks(range(4),labs[::-1]);ax.set_ylim(-.5,3.5)
        ax.axvline(0,color='#455462',lw=1,ls='--',zorder=-1)
        if i==0:ax.set_xlim(-31,91);ax.xaxis.set_major_locator(FixedLocator([-20,0,20,40,60,80]))
        else:
            low=df.conditional_min_pp.min();hi=df.conditional_max_pp.max()
            step=10 if hi-low<55 else 20
            ticks=np.arange(np.floor(low/step),np.ceil(hi/step)+1)*step
            ax.set_xlim(ticks[0]-3,ticks[-1]+3);ax.set_xticks(ticks)
        ax.tick_params(length=0,pad=5,labelsize=8.5)
        for sp in ax.spines.values():sp.set_visible(False)
        ax.set_axisbelow(True);ax.grid(axis='x',color='#DDE4E7',lw=.6)
        for y in [.5,1.5,2.5]:ax.axhline(y,color='#DDE4E7',lw=.6)
        ax.set_title(['A   Difference in gain rates','B   Conditional difference'][i],loc='left',size=10,weight='bold',pad=10)
        ax.set_xlabel('Percentage points',labelpad=7)
    for x,label,c in zip([.23,.57],['Current MolProbity','Historical reconstruction'],colors):
        fig.text(x,.929,label,color=c,weight='bold',fontsize=9)
    fig.subplots_adjust(left=.208,bottom=.18,right=.986,top=.785,wspace=.16)
    for f in ['png','pdf']:
        fig.savefig('figures/Fig10_reference_bounds.'+f,dpi=360,metadata={'Creator':'RNA refinement benchmark','CreationDate':None} if f=='pdf' else {})
    plt.close(fig)
if __name__=='__main__':
    p=data(transactions());summarize(p);neural(p);figure()

