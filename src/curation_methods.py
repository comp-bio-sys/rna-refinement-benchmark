#!/usr/bin/env python3
"""Independent cohort audit and post hoc method-family sensitivities. No frozen file is changed.

Run from study root. Use --sources with the original downloaded archives and source metadata.
"""
import argparse, csv, gzip, hashlib, html, itertools, re, tarfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from curation_references import D, G, atoms, rms, filehash

BOOK='https://predictioncenter.org/casp16/doc/CASP16_Abstracts.pdf'
GROUP='https://predictioncenter.org/casp16/docs.cgi?view=groupsbyname'
PAPER='https://pmc.ncbi.nlm.nih.gov/articles/PMC11810798/'
FIGS='https://raw.githubusercontent.com/RNA-Puzzles/RoundV_reproducibility/aad75461fe649a1d9c5057a015b557d4b760bd6f/scores/'
def save(x,f):
    pd.DataFrame(x).to_csv(D/(f+'.csv'),index=False)
def read(f):return pd.read_csv(f,keep_default_na=False)
def attribution(pool,group):
    # unit, analysis stratum, method, evidence locator, refinement information
    ca={
    'AF3-server':('AF3','direct neural','AlphaFold 3 server','14–16','No per-model status'),
    'NKRNA-s':('Zheng lab','direct neural','DeepProtNA','181–183','No per-model status'),
    'MIEnsembles-Server':('Zheng lab','direct neural','DeepProtNA','153–155','No per-model status'),
    'Yang-Server':('Yang','neural plus optimization','trRosettaRNA variants','247','Energy minimization described for improved variant'),
    'Yang-Multimer':('Yang','neural plus optimization','trRosettaRNA variants','247','Joint methods abstract, variant unknown'),
    'kiharalab_server':('Kihara','mixed neural pool','NuFold and other neural models with scoring','129','Exact engine per submission unknown'),
    'OpenComplex_Server':('OpenComplex','direct neural','OpenComplex-2','184','Server group reports MD relaxation. Individual processing unverified'),
    'SimRNA-server':('SimRNA','SimRNA','SQUARNA restraints plus SimRNA','93–94','No per-model status'),
    'GeneSilicoRNA-server':('SimRNA','SimRNA','Predicted consensus restraints plus SimRNA','93–94','Mixed upstream methods. No per-model status'),
    }
    if pool=='CASP16':
        if group in ca:
            a,b,c,d,e=ca[group];return a,b,c,'CASP16 abstract pp. '+d,e,BOOK+'#page='+d.split('–')[0]
        u='Zheng lab' if group=='Zheng-Multimer' else group
        return u,'unverified','RNA engine unresolved','CASP16 group registry','No per-model status',GROUP
    if group.startswith('SimRNA'):v=('SimRNA','SimRNA','SimRNAweb','Bujnicki','No per-model status')
    elif group=='Boniecki':v=('SimRNA','SimRNA','SimRNA variants','Boniecki','No refinement reported')
    elif group in ['Dfold','Dfold2']:v=('Kollmann','neural plus optimization','Dfold family with tree search','Kollmann','Exact variant unknown')
    elif group=='Yang':v=('Yang','neural plus optimization','trRosettaRNA','Yang','PyRosetta minimization')
    elif group in ['Adamiak','Szachniuk'] or group.startswith('RNAComposer'):
        v=('RNAComposer','assembly','RNAComposer family','Szachniuk','MD reported for some human submissions only')
    elif group.startswith('3dRNA') or group=='Xiao':
        v=('3dRNA','assembly','3dRNA family','Xiao','Amber minimization described for group. Server details unverified')
    elif group.startswith('RW3D') or 'FARFAR' in group or 'ARES' in group:
        v=('Das','assembly','RNAWorks3D or FARFAR family, possibly ARES scoring','Das','Rosetta refinement. Individual variants differ')
    elif group=='DasSWMapo':v=('Das','other simulation','Rosetta stepwise Monte Carlo','Das','Explicit SWM group tag')
    elif group.startswith('Das'):v=('Das','mixed workflow','Rosetta workflows, selection by people','Das','Variant cannot be assigned uniquely')
    elif group=='Ding':v=('Ding','other simulation','Discrete molecular dynamics','Ding','All-atom DMD reported')
    elif group=='Perez':v=('Perez','other simulation','MELD from RNAComposer starting model','Perez','MD sampling')
    elif group=='iFoldRNA':v=('Dokholyan','other simulation','iFoldRNA DMD','Dokholyan','DMD refinement described for group')
    elif group=='Dokholyan':v=('Dokholyan','mixed workflow','iFoldRNA and epRNA with DMD reconstruction','Dokholyan','DMD described, rank-specific branch unknown')
    elif group=='Chen':v=('Chen','mixed workflow','Vfold templates and coarse-grained dynamics','Chen','IsRNA and RNAJP reported')
    elif group=='Nithin':v=('LCBio','mixed workflow','LCBio hybrid workflow','LCBio','QRNAS and MD reported')
    elif group=='Bujnicki':v=('SimRNA','mixed workflow','Bujnicki human workflow, multiple algorithms','Bujnicki','QRNAS possible when time permitted')
    elif group in ['Lee','LeeAS','DiMaio']:v=('Lee' if group.startswith('Lee') else 'DiMaio','unverified','RNA engine unresolved','Figure 3 mapping','No per-model status')
    else:raise KeyError(group)
    a,b,c,d,e=v
    return a,b,c,'Round V '+(d if d.startswith('Figure') else 'Methods, '+d+' group')+' and Extended Data Fig. 9',e,PAPER
def audit_sources(scr):
    records=[]
    for r in read('data/casp/origins.csv').itertuples():
        assert filehash(r.path)==r.sha256,r.path
        records.append(dict(path=r.path,url=r.url,sha256=r.sha256))
    for f,loc in [('roundV.csv','Figure6/metrix_all_submitted_predicted_models.csv'),('df_humanRMSD.csv','Figure3/df_humanRMSD.csv'),('df_serverRMSD.csv','Figure3/df_serverRMSD.csv')]:
        p='data/puzzles/'+f
        records.append(dict(path=p,url=FIGS+loc,sha256=filehash(p)))
    save(records,'source_checksums')
    groups={}
    for row in Path('work/casp/groups.html').read_text(encoding='latin1').split('</tr>'):
        fields=re.findall(r'<td title="Group (?:Name|Type|Code)"[^>]*>(.*?)</td>',row,re.S)
        if len(fields)!=3:continue
        name,code,mode=[html.unescape(re.sub('<.*?>','',s).strip()) for s in fields]
        if mode in ['Server','Server-E']:groups[code]=(name,mode)
    casp=scr[scr.pool=='CASP16'].set_index('id')
    ids=set();calls=[];all_groups=[]
    for target,g in casp.groupby('target'):
        with tarfile.open(f'data/casp/{target}.tar.gz') as z:
            seen=0
            for m in z:
                name=Path(m.name).name
                match=re.fullmatch(r'R\d+TS(\d{3})_1',name)
                if not match:continue
                seen+=1
                code=match.group(1)
                if code not in groups:continue
                ids.add(name)
                assert casp.at[name,'group']==groups[code][0]
                assert z.extractfile(m).read()==Path(casp.at[name,'model_path']).read_bytes()
                all_groups.append(dict(id=name,code=code,group=groups[code][0],mode=groups[code][1],source=GROUP))
        calls.append(dict(target=target,all_model1=seen,server_model1=len(g),eligible=(g.exclusion=='').sum(),selected=g.index.isin(panelids).sum()))
    assert ids==set(casp.index)
    with tarfile.open('data/casp/references.tgz') as z:
        byname={Path(m.name).name:m for m in z if m.isfile()}
        for p in set(casp.reference_path):
            assert z.extractfile(byname[Path(p).name]).read()==Path(p).read_bytes()
    save(calls,'casp_coverage');save(all_groups,'casp_registry')
    sources=read('data/puzzles/coordinate_sources.csv').set_index('id')
    for s in sources.itertuples():
        raw=Path(s.file).read_bytes()
        assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==s.git_blob_sha1,s.file
    entries=read('data/puzzles/manifest_all.csv')
    join=lambda r:'_'.join([r.PZ,r.Groups,str(r.model)])
    published=read('data/puzzles/roundV.csv')
    tracks=set(entries.target)
    assert set(r.model_id for r in entries.itertuples())==set(join(r) for r in published.itertuples() if r.PZ in tracks)
    aliases={}
    for mode in ['human','server']:
        for r in read(f'data/puzzles/df_{mode}RMSD.csv').itertuples():
            assert join(r) not in aliases
            aliases[join(r)]=(mode,r.Groups_new)
    for r in entries.itertuples():
        assert (r.submission_mode,r.lab)==aliases[r.model_id]
        assert sources.at[r.model_id,'url']==r.source_url
    assert set(entries.query("exclusion=='' and rank==1").model_id)==set(scr.query("pool=='RNA-Puzzles'").id)
    calls=[]
    for t,g in published.groupby('PZ'):
        q=entries[entries.target==t];s=scr[scr.target==t]
        calls.append(dict(target=t,published=len(g),in_initial_screen=len(q),passing_first_screen=(q.exclusion=='').sum(),model1=len(s),eligible=(s.exclusion=='').sum(),selected=s.id.isin(panelids).sum()))
    save(calls,'roundV_coverage')
    print('CASP registry and prediction/reference bytes verified.',len(ids),'first models.',len(sources),'Round V Git objects.',len(entries),'Round V aliases and modes.')
def selection(scr,cohort):
    for line in Path('data/freeze.sha256').read_text().splitlines():
        sha,name=line.split()
        assert filehash(name)==sha
    assert set(cohort.id)==set(scr[scr.exclusion==''].id)
    assert not cohort.duplicated(['target','coord_hash']).any()
    # Independent sampling by round robin over ordered per-target queues.
    def draw(g,n,seed):
        order=lambda x:hashlib.sha256((str(seed)+':'+x).encode()).digest()
        queues=[sorted(z.id,key=order) for _,z in g.groupby('target')]
        return [v for i in range(max(map(len,queues))) for v in sorted((q[i] for q in queues if len(q)>i),key=order)][:n]
    for seed,label in [(120126,'panel'),(4817,'alternate')]:
        both=[draw(g,75,seed) for _,g in cohort.groupby('pool')]
        assert set(both[0]+both[1])==set(cohort[cohort[label]].id)
        if label=='panel':
            ordered=[v for pair in zip(*both) for v in pair];assert ordered==Path('data/panel.txt').read_text().split()
            assert ordered[:50]==Path('data/pilot.txt').read_text().split()
    assert set(draw(cohort[cohort.panel],30,772))==set(cohort[cohort.sensitivity].id)
    print('Sampling, frozen checksums and eligibility identifiers verified.')
def profile(q):
    out=[]
    for (pool,group),g in q.groupby(['pool','group']):
        unit,cls,method,locator,earlier,url=attribution(pool,group)
        assert len(set(g.method_family))==1
        out.append(dict(pool=pool,group=group,original_family=g.method_family.iloc[0],source_cluster=unit,curated_stratum=cls,
                        approach=method,refinement_evidence=earlier,locator=locator,url=url,eligible=len(g),panel=int(g.panel.sum())))
    a=pd.DataFrame(out)
    save(a,'methods')
    b=q.merge(a[['pool','group','source_cluster','curated_stratum']],on=['pool','group'],validate='m:1')
    # This is a conservative shared-team clustering for a two-way resampling stress test.
    save(b[['id','target','pool','group','block','method_family','submission_mode','source_cluster','curated_stratum','panel']],'model_attribution')
    return b[b.panel].copy()
def overlap(q):
    points={}
    for i in q.id:
        keys,x=atoms('data/models/'+i+'.pdb')
        points[i]=(keys,x)
    pairs=[]
    for seq,g in q.groupby('sequence'):
        for a,b in itertools.combinations(g.itertuples(),2):
            k,x=points[a.id];l,y=points[b.id]
            assert k==l
            pairs.append(dict(first=a.id,second=b.id,same_target=a.target==b.target,same_block=a.block==b.block,paired_primary=bool(a.panel and b.panel),
                              identical_xyz=np.array_equal(x,y),rmsd_A=rms(x,y)))
    dd=pd.DataFrame(pairs).sort_values('rmsd_A')
    save(dd,'same_sequence_pairs')
    modern=read('data/modern_cohort.csv');seqs=pd.concat([q,modern],ignore_index=True).drop_duplicates('target')
    alg=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
    pairs=[]
    for a,b in itertools.combinations(seqs.itertuples(),2):
        sim=1+alg.score(a.sequence,b.sequence)/max(len(a.sequence),len(b.sequence))
        pairs.append(dict(first=a.target,second=b.target,first_pool=a.pool,second_pool=b.pool,similarity=sim))
    save(pd.DataFrame(pairs).sort_values('similarity',ascending=False),'sequence_similarity')
    assert all((pd.to_datetime(modern.release)>pd.Timestamp('2023-06-01')).astype(int)==modern.post_boltz_cutoff)
    assert all((pd.to_datetime(modern.release)>pd.Timestamp('2021-01-12')).astype(int)==modern.post_chai_cutoff)
    mm=read('results/tables/paired_qrnas_modern.csv')
    mm['own_cutoff_pass']=np.where(mm.group=='Chai-1',mm.post_chai_cutoff,mm.post_boltz_cutoff)
    # Non-exhaustive pre-cutoff neighbors within the distributed Level 1 metadata.
    archive=read('data/modern/screening.csv'); neighbors=[]
    for a in modern.itertuples():
        cutoff='2023-06-01' if a.group=='Boltz-2' else '2021-01-12'
        opts=[]
        for r in archive.itertuples():
            if not r.release or r.release>cutoff or not r.sequence or set(r.sequence)-set('ACGU'):continue
            val=1+alg.score(a.sequence,r.sequence)/max(len(a.sequence),len(r.sequence))
            opts.append((val,r.code))
        neighbors.append(dict(id=a.id,cutoff=cutoff,own_release=a.release,eligible_precutoff_sequences=len(opts),
                              nearest_accession=max(opts)[1],normalized_similarity=max(opts)[0]))
    save(neighbors,'archive_neighbors')
    save(mm.groupby(['group','own_cutoff_pass','post_boltz_cutoff']).agg(n=('id','count'),clash_gain=('clash_gain','sum'),lddt_gain=('lddt_gain','sum'),mean_delta=('d_lddt','mean')).reset_index(),'temporal_overlap')
def sens(p):
    rows=[]
    def add(label,g):
        t=g.d_lddt.to_numpy();score=g.clash_gain.to_numpy();yes=t>0;v=score-yes
        blocks,idx=np.unique(g.block,return_inverse=True)
        W=np.random.default_rng(20261229).multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=10000)
        den=W@np.bincount(idx)
        ci=lambda x:np.quantile((W@np.bincount(idx,weights=x))/den,[.025,.975]) if len(blocks)>1 else [np.nan,np.nan]
        l,u=ci(t);gl,gu=ci(v)
        rows.append(dict(sample=label,n=len(g),targets=g.target.nunique(),blocks=len(blocks),clash_gain=score.sum(),lddt_gain=yes.sum(),mean_delta=t.mean(),mean_l95=l,mean_u95=u,
                         gap_pp=100*v.mean(),gap_l95_pp=100*gl,gap_u95_pp=100*gu,discordant=g.discordant.sum(),angle_trade=g.angle_trade.sum(),gain_gt_005=(t>.005).sum()))
    add('primary',p)
    for fam,g in p.groupby('curated_stratum'):add('stratum: '+fam,g)
    for fam,g in p.groupby('method_family'):add('frozen: '+fam,g)
    add('non-SimRNA',p[p.curated_stratum!='SimRNA'])
    add('all except undetermined',p[p.curated_stratum!='unverified'])
    add('all except explicit or possible prior QRNAS',p[~p.group.isin(['Bujnicki','Nithin'])])
    add('all except family-linked SimRNA, Bujnicki and LCBio',p[~p.source_cluster.isin(['SimRNA','LCBio'])])
    add('no exact repeated coordinates, keep first',p.sort_values('id').drop_duplicates('coord_hash',keep='first'))
    add('no exact repeated coordinates, keep last',p.sort_values('id').drop_duplicates('coord_hash',keep='last'))
    add('exclude ZTP and cloverleaf with known related structures',p[~p.target.isin(['R1263','R1264','R1211'])])
    add('exclude ZTP, cloverleaf and RRE pair',p[~p.target.isin(['R1263','R1264','R1211','R1209','R1296'])])
    add('one entry per source cluster and target, lexical first',p.sort_values('id').drop_duplicates(['source_cluster','target']))
    add('CASP neural excluding Kihara mixture',p[(p.pool=='CASP16')&(p.method_family=='deep learning')&(p.group!='kiharalab_server')])
    add('deep learning plus all unidentified',p[p.method_family.isin(['deep learning','unclassified'])])
    add('physics plus all unidentified',p[p.method_family.isin(['physics','unclassified'])])
    add('SimRNA without multi-program GeneSilico restraint pipeline',p[(p.curated_stratum=='SimRNA')&(p.group!='GeneSilicoRNA-server')])
    for unit in sorted(set(p.source_cluster)):add('omit source cluster: '+unit,p[p.source_cluster!=unit])
    scores=pd.read_csv(D/'reference_scores.csv.gz')
    dep=scores[scores.analysis=='deposited'].set_index('id')
    for field in ['qrnas_d_lddt','qrnas_d_lddt_noOP']:
        g=p[p.id.isin(dep.index)].copy()
        g['d_lddt']=g.id.map(dep[field]);g['discordant']=(g.clash_gain==1)&(g.d_lddt<0)
        add('deposition '+field+' SimRNA',g[g.curated_stratum=='SimRNA'])
        add('deposition '+field+' other',g[g.curated_stratum!='SimRNA'])
    save(rows,'family_sensitivity')
    # Independent, crossed resampling of related target blocks and broad source clusters.
    def crossed(g,key):
        bl,b=np.unique(g.block,return_inverse=True);ul,u=np.unique(g[key],return_inverse=True)
        rng=np.random.default_rng(20261229)
        names=['gap_pp','delta_lddt','angle_trade']
        mat=np.column_stack([100*(g.clash_gain-g.lddt_gain),g.d_lddt,g.angle_trade])
        chunks=[]
        for _ in range(100):
            W=rng.multinomial(len(bl),np.ones(len(bl))/len(bl),size=1000)[:,b]*rng.multinomial(len(ul),np.ones(len(ul))/len(ul),size=1000)[:,u]
            W=W[W.sum(1)>0]
            chunks.append((W@mat)/W.sum(1)[:,None])
        vv=np.concatenate(chunks)
        out=dict(clustering=key,models=len(g),target_blocks=len(bl),clusters=len(ul),replicates=len(vv))
        for i,name in enumerate(names):
            out[name]=mat[:,i].mean();out[name+'_l95'],out[name+'_u95']=np.quantile(vv[:,i],[.025,.975])
        return out
    save([crossed(p,'group'),crossed(p,'lab'),crossed(p,'source_cluster')],'crossed_clusters')
if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--sources',action='store_true')
    opt=args.parse_args()
    sc=read('data/screening.csv');q=read('data/cohort.csv')
    panelids=set(q[q.panel].id)
    selection(sc,q)
    if opt.sources:audit_sources(sc)
    f=read(G/'paired_qrnas.csv')
    pp=profile(f)
    overlap(q);sens(pp)
