#!/usr/bin/env python3
"""Read-only, post hoc audit of published deposition coordinates vs frozen challenge references.

Run at the project root using .venv/bin/python -B src/curation_references.py.
Only results/curation/ is written. A missing mmCIF is fetched from the public PDB.
The independent scoring code uses sequence positions, never fits to choose a chain or atom.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, hashlib, subprocess, json, gzip, itertools
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import gemmi

D=Path('results/curation')
C=D/'cache'
C.mkdir(parents=True,exist_ok=True)
G=Path('results/tables')
AGG={'R1205':'9CFN:A','R1209':'9C2K:R','R1211':'9DCF:C','R1263':'8VQV:A','R1264':'8VVJ:A','R1288':'9FN2:A','R1296':'9C75:R'}
AAS={'GDP':'G','GTP':'G','A1IEA':'A'}  # sequence check only. Never score a modified nucleotide.
PATHS={'before':'data/models','qrnas':'results/qrnas','openmm':'results/openmm','references':'data/references'}
def filehash(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def atoms(f):
    sites={}
    for l in Path(f).read_text().splitlines():
        if l[:6]!='ATOM  ':continue
        k=(int(l[22:26]),l[17:20].strip(),l[12:16].strip())
        assert k not in sites and l[21]=='A'
        sites[k]=[float(l[p:p+8]) for p in (30,38,46)]
    keys=sorted(sites)
    return keys,np.array([sites[k] for k in keys])
def rms(x,y):
    # Row-coordinate Kabsch transform without reflections.
    a=x-x.mean(0);b=y-y.mean(0)
    u,_,v=np.linalg.svd(a.T@b)
    u[:,-1]*=np.sign(np.linalg.det(u@v))
    return np.sqrt(np.mean(np.sum((a@u@v-b)**2,axis=1)))
def angle(x,ix):
    p,q,r=x[ix.T]; a=p-q;b=r-q
    return np.rad2deg(np.arctan2(np.linalg.norm(np.cross(a,b),axis=1),np.sum(a*b,axis=1)))
def mask_archive(panel):
    # A compact, portable copy of exact common CCTBX restraint identities.
    archive=D/'shared_angle_indices.json.gz'
    if archive.exists():
        return json.loads(gzip.decompress(archive.read_bytes()))
    masks={};refs={}
    for r in panel.itertuples():
        v=[]
        for tag in PATHS:
            name=r.target if tag=='references' else r.id
            src=Path('work/validation')/tag/(name+'.json')
            content=json.loads(src.read_text())
            assert content['sha256']==filehash(Path(PATHS[tag])/(name+'.pdb'))
            v.append(set(map(abs,content['common']['angle'])))
        common=sorted(set.intersection(*v))
        key=hashlib.sha256(np.array(common,dtype='<i8').tobytes()).hexdigest()
        masks[key]=common
        refs[r.id]=key
    data={'indices':masks,'lookup':refs}
    archive.write_bytes(gzip.compress(json.dumps(data,sort_keys=True).encode(),mtime=0))
    return data
def parse_reference(r,code,chain,keys,x):
    file=C/(code+'.cif')
    url='https://files.rcsb.org/download/'+code+'.cif'
    if not file.exists():
        subprocess.run(['curl','-fsSL','--retry','2','--max-time','90',url,'-o',str(file)],check=True)
    st=gemmi.read_structure(str(file))
    c=st[0][chain]
    # The complete entity sequence is checked before coordinates. R1205 is a 55-nt resolved
    # prefix of a 59-nt polymer. All other selected targets match the full deposited sequence.
    polymer=[b for b in c if b.label_seq]
    entity=next(e for e in st.entities if e.name==polymer[0].entity_id)
    full=''.join(AAS.get(k,k) for k in entity.full_sequence)
    assert r.sequence==full[:len(r.sequence)] and (len(full)==len(r.sequence) or r.target=='R1205')
    assert set(full)<=set('ACGU')
    occ=defaultdict(list); raw=defaultdict(list); perpos={}
    for b in polymer:
        pos=b.label_seq
        assert AAS.get(b.name,b.name)==full[pos-1]
        if pos>len(r.sequence):continue
        perpos[pos]=(b.name,str(b.seqid))
        for a in b:
            k=(pos,full[pos-1],a.name)
            p=np.array(list(a.pos))
            raw[k].append((p,a.occ,a.altloc))
            if a.occ>0 and b.name in {'A','G','C','U'}:occ[k].append((p,a.occ,a.altloc))
    model=np.full(x.shape,np.nan)
    flags=Counter(); details=[]
    for h,k in enumerate(keys):
        pos,base,atom=k
        flags['raw_exact']+=int(any(np.all(np.abs(x[h]-p)<.000501) for p,o,al in raw[k]))
        flags['zero_occupancy_match']+=int(any(o<=0 and np.all(np.abs(x[h]-p)<.000501) for p,o,al in raw[k]))
        if pos not in perpos:why='unresolved residue'
        elif perpos[pos][0] not in {'A','C','G','U'}:why='modified residue'
        elif not occ[k]:why='no positive occupancy'
        elif len(occ[k])!=1:why='multiple positive alternates'
        else:
            model[h]=occ[k][0][0]; why='retained'
            flags['exact_used']+=int(np.all(np.abs(x[h]-model[h])<.000501))
            if occ[k][0][2]!='\x00':flags['retained_alt']+=1
        flags[why]+=1
        details.append(dict(target=r.target,pdb=code,author_chain=chain,position=pos,author_seq=perpos.get(pos,('',''))[1],resname=perpos.get(pos,('',''))[0],
                           atom=atom,decision=why,altloc=(occ[k][0][2].strip('\x00') if why=='retained' else ''),
                           occupancy=(round(occ[k][0][1],4) if why=='retained' else ''),delta_unaligned_A=(np.linalg.norm(model[h]-x[h]) if why=='retained' else '')))
    mask=np.isfinite(model).all(1);pos=np.array([k[0] for k in keys]);op=np.array([k[2] in ('OP1','OP2') for k in keys])
    all_idx={k:i for i,k in enumerate(keys)}
    # Count direct label interchanges only when both cross-mapped positions agree at PDB precision.
    swaps=[]
    for h,k in enumerate(keys):
        if k[2]!='OP1' or not mask[h]:continue
        g=all_idx[k[:2]+('OP2',)]
        if np.max(np.abs(model[[h,g]]-x[[g,h]]))<.000501:swaps.append(k[0])
    missing=sorted(set(range(1,len(r.sequence)+1))-set(perpos))
    modified=[f'{p}:{b}' for p,(b,_) in perpos.items() if b not in {'A','C','G','U'}]
    d=dict(target=r.target,pdb=code,author_chain=chain,resolution_A=round(st.resolution,3),organizer_nt=len(r.sequence),used_nt=len(set(pos[mask])),
           unresolved=' '.join(map(str,missing)),modified_excluded=' '.join(modified),organizer_atoms=len(keys),used_atoms=int(mask.sum()),
           same_named_xyz_any_occupancy=flags['raw_exact'],zero_occupancy_matches=flags['zero_occupancy_match'],retained_alternates=flags['retained_alt'],
           same_named_xyz_scored=flags['exact_used'],all_scored_xyz_match=flags['exact_used']==int(mask.sum()),complete_exact=flags['exact_used']==len(keys),
           directly_swapped_OP=len(swaps),swapped_positions=' '.join(map(str,swaps)),aligned_rmsd_A=rms(x[mask],model[mask]),
           aligned_rmsd_noOP_A=rms(x[mask&~op],model[mask&~op]),source=url,sha256=filehash(file))
    return model,mask,d,details
def score(keys,xyz,ref,mask,idx):
    # Fixed inter-residue contacts. Keep original residue numbering across unresolved gaps.
    keep=np.where(mask)[0];res=np.array([k[0] for k in keys])
    nonop=np.array([k[2] not in ('OP1','OP2') for k in keys]); use_no=mask&nonop
    pairs=cKDTree(ref[keep]).query_pairs(15,output_type='ndarray')
    i,j=keep[pairs].T; inter=res[i]!=res[j];i=i[inter];j=j[inter]
    sep=np.abs(res[i]-res[j]); no=nonop[i]&nonop[j]
    d=np.linalg.norm(ref[i]-ref[j],axis=1)
    ix=idx[mask[idx].all(1)]; no_ang=nonop[ix].all(1)
    angles=angle(ref,ix)
    out=dict(atoms=int(mask.sum()),contacts=len(i),contacts_noOP=int(no.sum()),common_angles=len(ix),common_angles_noOP=int(no_ang.sum()))
    for stage,x in xyz.items():
        err=np.abs(np.linalg.norm(x[i]-x[j],axis=1)-d)
        count=np.searchsorted([.5,1.,2.,4.],err,side='right')
        ae=np.abs(angle(x,ix)-angles)
        for k,v in dict(lddt=1.-.25*count.mean(),lddt_noOP=1.-.25*count[no].mean(),lddt_far=1.-.25*count[sep>=6].mean(),
                        rmsd=rms(x[mask],ref[mask]),rmsd_noOP=rms(x[use_no],ref[use_no]),mae_angle=ae.mean(),mae_angle_noOP=ae[no_ang].mean()).items():
            out[stage+'_'+k]=v
            if stage!='before':out[stage+'_d_'+k]=v-out['before_'+k]
    return out
def summarize(scores,primary):
    allrows=[];ci=[]
    for group,g in scores.groupby('analysis'):
        for method in ['qrnas','openmm']:
            for endpoint in ['lddt','lddt_noOP','lddt_far']:
                y=g[method+'_d_'+endpoint].to_numpy()
                z=g[method+'_clash_gain'].to_numpy()
                q=(y>0).astype(int);e=z-q
                chart='mae_angle_noOP' if endpoint=='lddt_noOP' else 'mae_angle'
                a=g[method+'_d_'+chart].to_numpy()
                u=g[method+'_d_'+('rmsd_noOP' if endpoint=='lddt_noOP' else 'rmsd')].to_numpy()
                orig=np.array([primary[method].at[k,'d_'+endpoint] for k in g.id])
                blocks,ix=np.unique(g.block,return_inverse=True)
                def blk(x):return np.bincount(ix,weights=x)
                rng=np.random.default_rng(20261229);nb=len(blocks)
                w=rng.multinomial(nb,np.ones(nb)/nb,size=10000)
                n=w@blk(np.ones(len(g)))
                gapci=np.quantile(w@blk(e)/n,[.025,.975]); meanci=np.quantile(w@blk(y)/n,[.025,.975])
                if nb<2:gapci=meanci=[np.nan,np.nan]
                allrows.append(dict(analysis=group,method=method,metric=endpoint,n=len(g),targets=g.target.nunique(),blocks=nb,clash_gain=int(z.sum()),gain=int(q.sum()),loss=int((y<0).sum()),tie=int((y==0).sum()),gap_pp=100*e.mean(),gap_l95_pp=100*gapci[0],gap_u95_pp=100*gapci[1],discordant=int(((z==1)&(y<0)).sum()),mean_delta=y.mean(),mean_l95=meanci[0],mean_u95=meanci[1],median_delta=np.median(y),above_005=int((y>.005).sum()),below_minus_005=int((y<-.005).sum()),sign_changes_from_frozen=int((np.sign(orig)!=np.sign(y)).sum()),worse_angle_mae=int((a>0).sum()),median_delta_angle_mae_deg=np.median(a),worse_rmsd=int((u>0).sum()),median_delta_rmsd_A=np.median(u)))
    pd.DataFrame(allrows).to_csv(D/'reference_sensitivity.csv',index=False)
def main():
    panel=pd.read_csv('data/cohort.csv').query('panel').copy()
    primary={m:pd.read_csv(G/('paired_'+m+'.csv')).set_index('id') for m in ['qrnas','openmm']}
    masks=mask_archive(panel);targets=[];details=[];rows=[]
    for target,g in panel.groupby('target'):
        r=next(g.itertuples())
        keys,frozen=atoms('data/references/'+target+'.pdb')
        assert len(keys)==r.n_atoms and {k[0] for k in keys}==set(range(1,len(r.sequence)+1))
        assert all(r.sequence[k[0]-1]==k[1] for k in keys)
        configurations={'frozen_all':(frozen,np.ones(len(keys),bool))}
        if target in AGG or target.startswith('PZ'):
            code,chain=AGG[target].split(':') if target in AGG else (r.reference_id,r.reference_chain)
            dep,used,d,log=parse_reference(r,code,chain,keys,frozen)
            targets.append(d);details.extend(log)
            configurations['organizer_same_mask']=(frozen,used)
            configurations['deposited']=(dep,used)
            if d['all_scored_xyz_match']:configurations['exact_retained']=(dep,used)
            if d['complete_exact']:configurations['exact_complete']=(dep,used)
            if target=='R1288':
                alt,used_b,dd,_=parse_reference(r,code,'B',keys,frozen)
                configurations['deposited_alt9FN2']=(alt,used_b)
        else:
            targets.append(dict(target=target,organizer_nt=len(r.sequence),organizer_atoms=len(keys),source='No unique accession verified. Excluded from primary deposition-based scores.'))
            if target=='R1271':
                # 9Z0H has the same 77-nt sequence. Sequence alone does not establish provenance.
                candidate,valid,report,_=parse_reference(r,'9Z0H','R',keys,frozen)
                configurations['candidate_9Z0H']=(candidate,valid)
                f=C/'9DEI.cif'
                link='https://files.rcsb.org/download/9DEI.cif'
                if not f.exists():subprocess.run(['curl','-fsSL','--retry','2',link,'-o',str(f)],check=True)
                st=gemmi.read_structure(str(f))
                related=next(e for e in st.entities if e.polymer_type==gemmi.PolymerType.Rna)
                assert ''.join(related.full_sequence)==r.sequence[1:]
                near=dict(target='R1271',pdb='9DEI',author_chain='R',resolution_A=st.resolution,organizer_nt=77,source=link,sha256=filehash(f))
                report['relationship']='Same sequence, no independently verified target accession. Exploratory alternate reference only.'
                near['relationship']='One nucleotide shorter at the 5-prime end. Unconfirmed related complex. No scores reported.'
                pd.DataFrame([report,near]).to_csv(D/'candidate_references.csv',index=False)
        for m in g.itertuples():
            xyz={}
            for tag in ['before','qrnas','openmm']:
                k,a=atoms(Path(PATHS[tag])/(m.id+'.pdb'));assert k==keys
                xyz[tag]=a
            x=np.array(masks['indices'][masks['lookup'][m.id]],np.int64)
            idx=np.stack([(x>>s)&65535 for s in (32,16,0)],axis=1)-1
            base=dict(id=m.id,target=target,block=r.block,pool=m.pool)
            for tag in primary:base[tag+'_clash_gain']=int(primary[tag].at[m.id,'clash_gain'])
            memo={}
            for analysis,(ref,mask) in configurations.items():
                k=(id(ref),id(mask))
                if k not in memo:memo[k]=score(keys,xyz,ref,mask,idx)
                out=memo[k]
                if analysis=='frozen_all':
                    for tag in primary:
                        for endpoint in ['lddt','lddt_noOP','lddt_far','rmsd']:
                            assert abs(primary[tag].at[m.id,'d_'+endpoint]-out[tag+'_d_'+endpoint])<1e-10
                rows.append(dict(analysis=analysis,**base,**out))
        print(target,len(g),flush=True)
    pd.DataFrame(targets).to_csv(D/'reference_mapping.csv',index=False)
    pd.DataFrame(details).to_csv(D/'reference_sites.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.8g')
    df=pd.DataFrame(rows)
    df=pd.concat([df,df.query("analysis=='deposited'").assign(analysis='candidate_9Z0H'),
                  df.query("analysis=='frozen_all' and target not in ['R1271','R1293']").assign(analysis='organizer_full_mapped'),
                  df.query("analysis=='deposited' and target!='R1288'").assign(analysis='deposited_alt9FN2'),
                  df.query("analysis=='frozen_all' and target!='R1211'").assign(analysis='exclude_R1211'),
                  df.query("analysis=='frozen_all' and target not in ['R1211','R1288','PZ16b']").assign(analysis='exclude_three'),
                  df.query("analysis=='deposited' and target=='R1211'").assign(analysis='9DCF_only'),
                  df.query("analysis=='deposited' and target=='PZ16b'").assign(analysis='6Y0T_only')],ignore_index=True)
    df.to_csv(D/'reference_scores.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    summarize(df,primary)
if __name__=='__main__':main()
