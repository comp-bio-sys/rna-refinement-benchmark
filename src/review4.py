"""Versioned-coordinate concordance, fixed masks and worst-case partial identification.
Run at the study root. Reads only the locally frozen coordinate files.
"""
from pathlib import Path
import numpy as np,pandas as pd,gemmi,gzip,hashlib
import curation_references as cr
from rnfresh_verify import fit_rmsd
OUT=Path('results/review4')
OUT.mkdir(exist_ok=True,parents=True)
pools={'qrnas':'qrnas','standard':'qrstd3/50/models','vacuum':'openmm','obc2':'openmm_obc'}
def versions(keys,ref,seq):
    sets={};audit=[]
    for label,path in [('9DEI_v1.0',Path('results/refs4/pdb_00009dei_xyz_v1-0.cif.gz')),
                       ('9DEI_v2.2',Path('results/refs4/pdb_00009dei_xyz_v2-2.cif.gz')),
                       ('9Z0H',Path('results/curation/cache/9Z0H.cif'))]:
        st=gemmi.read_structure(str(path));chain=st[0]['R']
        poly=[r for r in chain if r.label_seq]
        seq2=''.join(r.name for r in poly)
        assert seq.count(seq2)==1
        off=seq.index(seq2)
        named={}
        for i,r in enumerate(poly,off+1):
            assert r.seqid.num==i and seq[i-1]==r.name
            for a in r:
                k=i,r.name,a.name
                if a.occ>0 and k in keys:
                    assert k not in named
                    named[k]=list(a.pos)
        z=np.array([named.get(k,[np.nan]*3) for k in keys]);valid=np.isfinite(z).all(1)
        sets[label]=z
        same=(abs(z-ref)<.000501).all(1)
        metric=cr.rms(ref[valid],z[valid])
        alt=fit_rmsd(ref[valid].tolist(),z[valid].tolist())
        assert abs(metric-alt)<1.e-7
        audit.append(dict(candidate=label,author_chain='R',sha256=cr.filehash(path),first=1+off,last=len(seq2)+off,
            observed_nt=len(seq2),canonical_sites=len(keys),matched_atoms=sum(valid),matched_xyz=sum(same),rmsd_A=metric))
    common=np.isfinite(np.stack(list(sets.values()))).all((0,2))
    assert common.sum()==1621
    sets={'CASP':ref,**sets}
    pair=[]
    for i,(l,x) in enumerate(sets.items()):
        for j,(r,y) in enumerate(sets.items()):
            if i>=j:continue
            u,v=x[common],y[common]
            pair.append(dict(left=l,right=r,n=len(u),same_xyz=(abs(u-v)<.000501).all(1).sum(),rmsd_A=cr.rms(u,v)))
    pd.DataFrame(audit).to_csv(OUT/'candidate_versions.csv',index=False)
    pd.DataFrame(pair).to_csv(OUT/'version_pairs.csv',index=False)
    print(pd.DataFrame(pair).to_string(index=False),flush=True)
    return {k:(v,common) for k,v in sets.items()}
def rescore():
    df=pd.read_csv('data/cohort.csv').query('panel').copy()
    meta=pd.read_csv('results/curation/reference_mapping.csv').set_index('target')
    masks=cr.mask_archive(df);rows=[]
    with gzip.open('results/qrstd3/50/source_masks.jsonl.gz','rt') as f:
        import json
        standard={r['id']:r for r in map(json.loads,f) if r['stage']=='standard'}
    for name,g in df.groupby('target'):
        if name=='R1293':continue
        r=next(g.itertuples())
        keys,ref=cr.atoms('data/references/'+name+'.pdb')
        if name=='R1271':cfg=versions(keys,ref,r.sequence)
        else:
            c=meta.loc[name];assert cr.filehash(cr.C/(c.pdb+'.cif'))==c.sha256
            z,valid,_,_=cr.parse_reference(r,c.pdb,c.author_chain,keys,ref)
            cfg={'deposited':(z,valid),'same_mask':(ref,valid)}
        for m in g.itertuples():
            xyz={}
            for tag,path in {'before':'data/models',**{k:'results/'+p for k,p in pools.items()}}.items():
                f=Path(path)/(m.id+'.pdb')
                if tag=='standard':
                    f=Path(standard[m.id]['source_pdb']);assert cr.filehash(f)==standard[m.id]['sha256']
                if tag=='obc2' and not f.is_file():f=Path('results/openmm_obc_check')/f.name
                k,a=cr.atoms(f);assert keys==k;xyz[tag]=a
            x=np.array(masks['indices'][masks['lookup'][m.id]],np.int64)
            idx=np.stack([(x>>s)&65535 for s in (32,16,0)],axis=1)-1
            for scenario,(z,mask) in cfg.items():
                scores=cr.score(keys,xyz,z,mask,idx)
                for tag in pools:
                    rows.append(dict(scenario=scenario,target=name,id=m.id,block=m.block,protocol=tag,
                        n_sites=scores['atoms'],n_contacts=scores['contacts'],
                        **{q:scores[tag+'_d_'+q] for q in ['lddt','lddt_noOP','lddt_far','rmsd','rmsd_noOP']}))
    p=pd.DataFrame(rows)
    old=pd.read_csv('results/curation/reference_scores.csv.gz').query('analysis=="deposited"').set_index('id')
    for protocol,tag in [('qrnas','qrnas'),('vacuum','openmm')]:
        frame=p.query('scenario=="deposited" and protocol==@protocol').set_index('id').loc[old.index]
        for q in ['lddt','lddt_noOP','lddt_far','rmsd','rmsd_noOP']:
            assert len(frame)==134 and (frame[q]-old[tag+'_d_'+q]).abs().max()<1.e-10
    p.to_csv(OUT/'mapped_scores.csv',index=False)
    return p
def bounds(p):
    primary=pd.read_csv('results/expanded/four_settings.csv')
    meta=pd.read_csv('data/cohort.csv').query('panel')[['id','method_family','pool']]
    primary=primary.merge(meta,on='id',validate='m:1')
    missing=['R1271','R1293']
    rows=[];ref=[]
    for protocol,g in primary.groupby('protocol'):
        g=g.set_index('id')
        assert len(g)==g.index.nunique()==150
        for scope,df in [('all',g),('CASP16',g[g.pool=='CASP16']),('deep_learning',g[g.method_family=='deep learning'])]:
            known=~df.target.isin(missing)
            clash=(df.d_clashscore<0).astype(int);n=len(df);u=int((~known).sum())
            for scenario in ['deposited','same_mask']:
                m=p[(p.scenario==scenario)&(p.protocol==protocol)].set_index('id').loc[df[known].index]
                for measure in ['lddt','lddt_noOP','lddt_far']:
                    for threshold in [0,.005]:
                        y=m[measure];hit=(y>threshold).astype(int);c=int(clash.sum());h=int(hit.sum())
                        agree=int((clash[known]*hit).sum());lost=int(((clash[known]==1)&(y<0)).sum())
                        k=clash[~known].sum()
                        worst=clash-hit.reindex(df.index).fillna(1)
                        best=clash-hit.reindex(df.index).fillna(0)
                        rows.append(dict(protocol=protocol,scope=scope,scenario=scenario,metric=measure,threshold=threshold,
                            n=n,known=n-u,unknown=u,clash=c,known_clash=c-k,known_any_loss_after_clash_gain=lost,known_loss_below_negative_threshold=int(((clash[known]==1)&(y< -threshold)).sum()),
                            gains_min=h,gains_max=h+u,joint_min=agree,joint_max=agree+k,
                            gap_min_pp=100*(c-h-u)/n,gap_max_pp=100*(c-h)/n,
                            equal_block_min_pp=100*worst.groupby(df.block).mean().mean(),
                            equal_block_max_pp=100*best.groupby(df.block).mean().mean(),
                            worst_case_leave_block_min_pp=100*min(worst[df.block!=b].mean() for b in df.block.unique())))
        for scenario,w in p[p.protocol==protocol].groupby('scenario'):
            z=g.loc[w.id];assert (w.target.values==z.target.values).all()
            sign=w.lddt.to_numpy();base=z.d_lddt.to_numpy()
            ref.append(dict(scenario=scenario,protocol=protocol,n=len(z),targets=z.target.nunique(),
                    clash_gains=(z.d_clashscore<0).sum(),lddt_gains=(sign>0).sum(),lddt_losses=(sign<0).sum(),
                    lddt_gains_gt005=(sign>.005).sum(),median_lddt=np.median(sign),median_rmsd=w.rmsd.median(),
                    sign_changes_including_ties=(np.sign(sign)!=np.sign(base)).sum(),strict_reversals_vs_full_organizer=(sign*base<0).sum(),
                    clash_gain_lddt_loss=((z.d_clashscore<0).values&(sign<0)).sum()))
    result=pd.DataFrame(rows);result.to_csv(OUT/'identification_bounds.csv',index=False)
    reference=pd.DataFrame(ref);reference.to_csv(OUT/'reference_summary.csv',index=False)
    print(result.query('scope=="all" and scenario=="deposited" and threshold==0 and metric=="lddt"').to_string(index=False))
    print(reference.query('protocol=="qrnas"').to_string(index=False))
if __name__=='__main__':bounds(rescore())

