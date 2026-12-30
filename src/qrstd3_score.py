"""Recompute accuracy and geometry on the expanded, short, standard-limit QRNAS control."""
from qrstd3_run import STEPS,PRIOR,ROOT, WORK, OUT, DATA, panel, read, q
import os,json,gzip,math,hashlib
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
os.environ['MPLCONFIGDIR']=str(WORK/'mpl')
import numpy as np,pandas as pd
import measure as m
from validation_pairs import flags,compare
from validation_local_geometry import xyz,geometry
FOLDER=OUT/str(STEPS)
ACC='lddt lddt_adj lddt_mid lddt_far lddt_noOP rmsd inf inf_pair inf_stack inf_wc inf_other'.split()
GEO='bond angle suite pucker'.split()
CLASH='clashscore clashscore_05 n_clashes'.split()
BASIC=ACC+GEO+CLASH
MAIN=BASIC+['bond_mae','angle_mae','n1_mae','angle_6sd']
STATES=['before','qrnas','standard','references']
def save(obj,name):
    if not isinstance(obj,pd.DataFrame):obj=pd.DataFrame.from_records(obj)
    obj.to_csv(FOLDER/(name+'.csv'),index=False)
def indexed(path):return {r['id']:r for r in read(ROOT/path)}
def same(d,r,skip=()):
    for k,j in r.items():
        if k in skip:continue
        i=d[k]
        if (j=='' and pd.isna(i)) or str(i)==str(j):continue
        assert math.isclose(float(i),float(j),abs_tol=1e-12,rel_tol=1e-12),(d.get('id'),k,i,j)
def measure_model(mid,ref,rec,target):
    src=ROOT/rec['source_pdb']
    seq,keys,x=m.coords(src)
    assert seq==ref.seq and keys==ref.keys and np.isfinite(x).all()
    assert q.digest(src)==rec['sha256']
    d,local=ref.score(x)
    tr=m.md.load(str(src))
    assert tr.n_residues==len(seq) and tr.n_atoms==len(keys)
    for k,v in m.interactions(tr).items():
        rr=ref.ints[k];d[k]=m.fidelity(v,rr)
        d[k+'_tp']=len(v&rr);d[k+'_pred']=len(v);d[k+'_ref']=len(rr)
    d.update(id=mid,target=target,stage=rec['stage'],n_residues=len(seq),n_heavy=len(keys),sha256=rec['sha256'])
    residues=None
    if rec['stage']=='standard':
        ang,lab=m.bb.backbone_angles_traj(tr);puck,plab=m.bb.pucker_rao_traj(tr)
        assert len(lab)==len(plab)==len(seq)
        residues=pd.DataFrame(dict(id=mid,stage='standard',position=np.arange(len(seq))+1,base=list(seq),lddt=local,contacts=ref.den))
        for k,v in zip('alpha beta gamma delta epsilon zeta chi phase amplitude'.split(),np.rad2deg(np.c_[ang[0],puck[0]]).T):residues[k]=v
    return d,residues
def geometry_masks(mid,records):
    """The first mask replicates v2. The second matches all protocols before comparing them."""
    coords=[xyz(ROOT/r['source_pdb']) for r in records]
    keys=coords[0][0]
    assert all(ki==keys for ki,x in coords)
    h=hashlib.sha256(json.dumps(keys).encode()).hexdigest()
    assert all(r['common']['atom_map_sha256']==h for r in records)
    keymap={(c,n,a):j for j,(c,n,b,a) in enumerate(keys,1)}
    old=dict(id=mid);shared=dict(id=mid)
    for kind in GEO:
        maps=[flags(r,kind) for r in records]
        k3=set.intersection(*(set(f) for f in maps[:3]))
        shared[kind+'_n']=len(k3)
        for tag,f in zip(STATES,maps[:3]):
            n=sum(f[k] for k in k3)
            shared[tag+'_'+kind+'_out']=n
            shared[tag+'_'+kind+'_pct']=100*n/len(k3) if k3 else np.nan
        if kind not in ('bond','angle'):continue
        six=[]
        for r,fi in zip(records,maps):
            events=set()
            for typ,vals,atomkeys in r['events']:
                if typ!=kind or abs(vals[0])<6:continue
                idx=[keymap[tuple(k)] for k in atomkeys]
                if idx[0]>idx[-1]:idx.reverse()
                code=0
                for i in idx:code=(code<<16)+i
                assert fi[code]
                events.add(code)
            six.append(events)
        for mask,sel,out in [('pair',[0,2,3],old),('all',[0,1,2,3],shared)]:
            k=set.intersection(*(set(maps[i]) for i in sel))
            codes=np.array(sorted(k),np.int64)
            ix=np.column_stack([(codes>>j)&65535 for j in ((32,16,0) if kind=='angle' else (16,0))])-1
            assert ix.min()>=0 and ix.max()<len(keys)
            vals=[geometry(coords[i][1],ix) for i in sel]
            if kind=='angle':
                n1=np.array([keys[j][2] in ('U','C') and keys[j][-1]=="C1'" and
                             {keys[i][-1],keys[l][-1]}=={"N1","O4'"} for i,j,l in ix])
                out['n1_n']=int(n1.sum())
            out[kind+('_n' if mask=='pair' else '_ref_n')]=len(k)
            for i,z in zip(sel[:-1],vals[:-1]):
                tag=STATES[i] if mask=='all' else ('before' if i==0 else 'after')
                out[kind+'_mae_'+tag]=float(abs(z-vals[-1]).mean())
                out[kind+'_6sd_out_'+tag]=len(six[i]&k)
                if kind=='angle':
                    out['n1_mae_'+tag]=float(abs(z-vals[-1])[n1].mean()) if n1.any() else np.nan
                    out['n1_out_'+tag]=sum(maps[i][v] for v in codes[n1])
            if mask=='pair':
                for label in ([kind] if kind=='bond' else [kind,'n1']):
                    out[label+'_mae_change']=out[label+'_mae_after']-out[label+'_mae_before']
    return old,shared
def attrs(row):
    row.update(clash_gain=int(row['d_clashscore']<0),lddt_gain=int(row['d_lddt']>0),
               angle_worse=int(row['d_angle']>0),angle_better=int(row['d_angle']<0),
               angle_mae_worse=int(row['d_angle_mae']>0),n1_mae_worse=int(row['d_n1_mae']>0),
               up005=int(row['d_lddt']>.005),down005=int(row['d_lddt']<-.005),
               up01=int(row['d_lddt']>.01),down01=int(row['d_lddt']<-.01))
    row.update(gap=row['clash_gain']-row['lddt_gain'],discordant=int(row['clash_gain'] and row['d_lddt']<0),
               both=row['clash_gain']*row['lddt_gain'],angle_trade=row['clash_gain']*row['angle_worse'])
    return row
def compute():
    os.chdir(ROOT)
    ids,old,new=panel()
    with gzip.open(FOLDER/'source_masks.jsonl.gz','rt') as f:recs={(r['stage'],r['id']):r for r in map(json.loads,f)}
    assert len(recs)==469
    subset={mid:'first30' if mid in old else 'check120' for mid in ids}
    meta=indexed('data/cohort.csv');method=indexed('results/curation/model_attribution.csv')
    frozen={k:indexed('results/accuracy/'+v+'.csv') for k,v in zip(STATES,['before','qrnas',PRIOR])}
    runs={k:{r['model_id']:r for r in read(path)} for k,path in [('standard',FOLDER/'runs.csv'),('qrnas',ROOT/'results/qrnas_runs.csv')]}
    oldmatch=indexed(f'results/validation/{PRIOR}_matched.csv')
    oldcontinuous={r['id']:r for r in read(ROOT/'results'/('validation' if STEPS==50 else 'revision')/'continuous_geometry.csv') if r['protocol']==PRIOR}
    both=[];matches=[];geom=[];common=[];acc=[];res=[];refs=[];per=[];target=None
    for j,mid in enumerate(sorted(ids,key=lambda x:(meta[x]['target'],x)),1):
        a=meta[mid]
        if target!=a['target']:
            target=a['target']
            ref=m.Reference(ROOT/recs['references',target]['source_pdb'])
            # The frozen order comes from coords.py, distinct from the CCTBX restraint map.
            refs.append(dict(target=target,n_heavy=len(ref.keys),n_contacts=len(ref.d),n_far=int(ref.masks['lddt_far'].sum()),
                 key_order_sha256=hashlib.sha256(json.dumps(ref.keys).encode()).hexdigest(),
                 mask_sha256=hashlib.sha256(np.column_stack((ref.i,ref.j))[np.lexsort((ref.j,ref.i))].astype('<i4').tobytes()).hexdigest(),
                 sha256=recs['references',target]['sha256']))
        records=[recs[t,mid if t!='references' else target] for t in STATES]
        matched=compare(records[0],records[2]);matches.append(matched)
        cont,shared=geometry_masks(mid,records);common.append(shared)
        cont.update(protocol='standard',target=target);geom.append(cont)
        if mid in old:
            same(matched,oldmatch[mid]);same(cont,oldcontinuous[mid],['protocol'])
        obs={}
        for tag,r in zip(STATES,records[:3]):
            d,local=measure_model(mid,ref,r,target)
            if tag!='standard' or mid in old:same(d,frozen[tag][mid],['stage'])
            assert d['n_heavy']==r['model']['n_heavy']==int(float(a['n_atoms']))
            obs[tag]={**d,**r['model']}
            if tag=='standard':acc.append(d);res.append(local)
        base={k:a[k] for k in ('id','target','block','group','pool','method_family','length','reference_id')}
        base.update(subset=subset[mid],curated_stratum=method[mid]['curated_stratum'])
        for tag in ['standard','qrnas']:
            row=dict(base,protocol=tag)
            run=runs[tag][mid]
            assert run['status']=='ok' and run['input_sha256']==obs['before']['sha256'] and run['output_sha256']==obs[tag]['sha256']
            for k in ('seconds','rms_shift_A','max_shift_A'):row[k]=float(run[k])
            for pre,t in [('b','before'),('a',tag)]:
                for k in ACC+CLASH+['sha256']:row[pre+'_'+k]=obs[t][k]
                for k in GEO:row[pre+'_'+k]=shared[t+'_'+k+'_pct']
                for k in ['angle','bond','n1']:row[pre+'_'+k+'_mae']=shared[k+'_mae_'+t]
                row[pre+'_angle_6sd']=100*shared['angle_6sd_out_'+t]/shared['angle_ref_n']
            for k in MAIN:row['d_'+k]=row['a_'+k]-row['b_'+k]
            both.append(attrs(row))
            if tag=='standard':
                pair=row.copy()
                for pre,t in [('b','before'),('a','after')]:
                    for k in GEO:
                        pair[pre+'_'+k]=matched[k+'_pct_'+t]
                        for code in ('fixed','introduced','n'):pair[k+'_'+code]=matched[k+'_'+code]
                    for k in ['angle','bond','n1']:pair[pre+'_'+k+'_mae']=cont[k+'_mae_'+t]
                    pair[pre+'_angle_6sd']=100*cont['angle_6sd_out_'+t]/cont['angle_n']
                for k in MAIN:pair['d_'+k]=pair['a_'+k]-pair['b_'+k]
                per.append(attrs(pair))
        if j%15==0:print('Rescored',j,'of',len(ids),flush=True)
    for pairs,name in [(per,'paired'),(matches,'matched'),(geom,'continuous_geometry'),(acc,'accuracy'),(common,'common_masks'),(both,'common_pairs'),(refs,'accuracy_masks')]:save(pairs,name)
    pd.concat(res).to_csv(FOLDER/'accuracy_residues.csv.gz',index=False,float_format='%.8f',compression={'method':'gzip','mtime':0})
    return pd.DataFrame(per),pd.DataFrame(both)
def weights(blocks):
    return np.random.default_rng(2206).multinomial(blocks,np.ones(blocks)/blocks,size=10000)
def bootstrap(d,cols):
    g=d.groupby('block');u=g[cols].sum().values;n=g[cols].count().values;w=weights(len(u))
    with np.errstate(divide='ignore',invalid='ignore'):
        samples=(w@u)/(w@n)
        lo,hi=np.nanpercentile(samples,[2.5,97.5],axis=0)
        omit=(u.sum(0)-u)/(n.sum(0)-n)
    return pd.DataFrame(dict(metric=cols,n=n.sum(0),mean=d[cols].mean().values,ci_low=lo,ci_high=hi,valid_draws=np.isfinite(samples).sum(0),
                             equal_block=g[cols].mean().mean(0).values,omit_min=np.nanmin(omit,axis=0),omit_max=np.nanmax(omit,axis=0)))
def condition(d,lab):
    for eligible,df in [('all',d),('positive',d[d.b_clashscore>0]),('positive_without_SimRNA',d[(d.b_clashscore>0)&(d.curated_stratum!='SimRNA')])]:
        for end in ['lddt_gain','angle_worse']:
            g=df.groupby(['block','clash_gain'])[end].agg(['sum','count']).unstack(fill_value=0)
            w=weights(len(g));a=g['sum'].reindex(columns=[0,1],fill_value=0).values;b=g['count'].reindex(columns=[0,1],fill_value=0).values
            with np.errstate(divide='ignore',invalid='ignore'):
                x=(w@a)/(w@b);z=x[:,1]-x[:,0];means=a.sum(0)/b.sum(0)
            lo,hi=np.nanpercentile(z,[2.5,97.5]) if np.isfinite(z).any() else (np.nan,np.nan)
            yield dict(protocol=lab,eligibility=eligible,endpoint=end,n=len(df),blocks=len(g),
                       improved_success=a[:,1].sum(),improved_n=b[:,1].sum(),other_success=a[:,0].sum(),other_n=b[:,0].sum(),
                       difference=means[1]-means[0],ci_low=lo,ci_high=hi,valid_draws=np.isfinite(z).sum())
def summarize(d,p):
    summaries=[];uncertainty=[];comparisons=[];conditional=[];outcomes=[]
    cols='clash_gain lddt_gain both gap discordant angle_trade angle_worse angle_better angle_mae_worse n1_mae_worse up005 down005 up01 down01'.split()
    metrics=cols+['d_'+k for k in MAIN]+['rms_shift_A','seconds']
    for sample in ['first30','check120','all150']:
        sub=d if sample=='all150' else d[d.subset==sample]
        x=p[p.id.isin(sub.id)].set_index('id')
        std=x[x.protocol=='standard'];fast=x[x.protocol=='qrnas']
        y=std[metrics]-fast[metrics];y['block']=std.block
        y.insert(0,'subset',std.subset);y.insert(0,'target',std.target)
        if sample=='all150':save(y.reset_index(),'contrasts')
        for lab,f in [('standard_pair',sub),('standard_common',std),('accelerated_common',fast),('standard_minus_accelerated',y)]:
            u=bootstrap(f,metrics);u.insert(0,'sample',sample);u.insert(1,'protocol',lab);uncertainty.append(u)
            if lab=='standard_minus_accelerated':continue
            summary=dict(sample=sample,protocol=lab,n=len(f),targets=f.target.nunique(),blocks=f.block.nunique(),
                         **{k:int(f[k].sum()) for k in cols},
                         median_motion=f.rms_shift_A.median(),median_seconds=f.seconds.median(),
                         median_angle=f.d_angle.median(),mean_angle=f.d_angle.mean(),mean_angle_mae=f.d_angle_mae.mean(),
                         mean_lddt=f.d_lddt.mean(),median_lddt=f.d_lddt.median(),mean_far=f.d_lddt_far.mean(),
                         zero_clash=(f.b_clashscore==0).sum(),no_motion=(f.rms_shift_A==0).sum())
            summaries.append(summary)
            for k in MAIN:
                z=f['d_'+k];better=z if k in ACC and k!='rmsd' else -z
                outcomes.append(dict(sample=sample,protocol=lab,metric=k,n=z.count(),before=f['b_'+k].median(),after=f['a_'+k].median(),
                     mean_d=z.mean(),median_d=z.median(),q25=z.quantile(.25),q75=z.quantile(.75),
                     improved=(better>0).sum(),worse=(better<0).sum(),ties=(better==0).sum()))
            if lab in ['standard_pair','accelerated_common']:
                conditional.extend(dict(sample=sample,**g) for g in condition(f,lab))
    save(pd.concat(uncertainty),'uncertainty');save(conditional,'conditional');save(summaries,'summary');save(outcomes,'outcomes')
    print(pd.DataFrame(summaries).to_string(index=False),flush=True)
if __name__=='__main__':summarize(*compute())
