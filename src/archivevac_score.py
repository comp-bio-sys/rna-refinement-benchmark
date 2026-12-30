"""Original 57 archived predictions, primary vacuum protocol, matched masks."""
from archivevac import ROOT,OUT,W,ORIGINAL,sha,cohort,rows,write
from pathlib import Path
import collections,csv,gzip,json,os,tempfile,math,statistics
for k in ('OPENMM_CPU_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
W.mkdir(parents=True,exist_ok=True)
os.environ['MPLCONFIGDIR']=str(W/'mpl')
tempfile.tempdir=str(W)
import numpy as np,pandas as pd
import coords,measure,ensemble
from validation_pairs import flags,compare
from validation_local_geometry import xyz,geometry
from fresh_study import anglecomp
SCORES=['lddt','lddt_far','lddt_adj','lddt_mid','lddt_noOP','rmsd','inf','inf_pair','inf_stack',
        'inf_wc','inf_other','clashscore','clashscore_05','n_clashes']
FLAGS=['bond','angle','suite','pucker']
ERROR=['bond_mae','angle_mae']
def calculations(pdb,ref,q,mid,target,stage,mapping):
    seq,keys,x=coords.coords(pdb)
    assert seq==ref.seq and keys==ref.keys and q['sha256']==sha(pdb)
    assert len(mapping)==len(seq) and ''.join(m['base'] for m in mapping)==seq
    assert [int(r['position']) for r in mapping]==list(range(1,len(seq)+1))
    info,local=ref.score(x)
    tr=measure.md.load(str(pdb))
    assert tr.n_residues==len(seq) and tr.n_atoms==len(keys)
    for k,xs in measure.interactions(tr).items():
        ys=ref.ints[k]
        info[k]=measure.fidelity(xs,ys)
        info[k+'_pred']=len(xs);info[k+'_ref']=len(ys);info[k+'_tp']=len(xs&ys)
    info.update(q['model'])
    assert info['id']==mid and info['n_residues']==len(seq) and info['n_heavy']==len(keys)
    info.update(stage=stage,target=target,sha256=q['sha256'])
    sites=[]
    angles,_=measure.bb.backbone_angles_traj(tr)
    puck,_=measure.bb.pucker_rao_traj(tr)
    for j,(r,v) in enumerate(zip(mapping,q['residues'])):
        assert int(r['position'])==v['resseq'] and r['base']==v['base'] and v['chain']=='A'
        item=dict(r,stage=stage,target=target,lddt=local[j],contacts=ref.den[j])
        for k,z in zip('alpha beta gamma delta epsilon zeta chi phase amplitude'.split(),np.rad2deg(np.r_[angles[0,j,:],puck[0,j,:]])):item[k]=z
        for k in ('clash_n','clash_05_n','bond_n','bond_out','angle_n','angle_out','pucker_out','suite_out','suite_class'):
            item[k]=v[k]
        sites.append(item)
    assert len(sites)==len(seq)
    return info,sites

def errors(records,paths):
    a,b,c=records
    assert a['common']['atom_map_sha256']==b['common']['atom_map_sha256']==c['common']['atom_map_sha256']
    out=anglecomp(a,b,c,paths)
    (kx,x),(ky,y),(kz,z)=[xyz(p) for p in paths]
    assert kx==ky==kz
    masks=[flags(d,'bond') for d in records]
    common=np.array(sorted(masks[0].keys()&masks[1].keys()&masks[2].keys()),np.int64)
    idx=np.column_stack([(common>>s)&65535 for s in (16,0)])-1
    assert idx.min()>=0 and idx.max()<len(kx)
    start,final,exp=[geometry(atoms,idx) for atoms in (x,y,z)]
    first=float(np.abs(start-exp).mean());last=float(np.abs(final-exp).mean())
    out.update(bond_n3=len(common),bond_mae_before=first,bond_mae_after=last,bond_mae_change=last-first)
    return out

def analyze():
    os.chdir(ROOT)
    panel=cohort();df=pd.DataFrame(panel)
    with gzip.open(OUT/'validation.jsonl.gz','rt') as f:
        validation={(d['stage'],d['id']):d['record'] for d in map(json.loads,f)}
    assert len(validation)==144
    run={q['id']:q for q in rows(OUT/'run_log.csv')}
    mapping=collections.defaultdict(list)
    for x in rows(ROOT/'data/modern_mapping.csv'):mapping[x['id']].append(x)
    assert set(mapping)==set(run)=={r['id'] for r in panel}
    original={r['id']:r for r in rows(ROOT/'results/accuracy/modern_before.csv')}
    ensemble0={(q['id'],int(q['conformer'])):float(q['before']) for q in rows(ROOT/'results/accuracy/all_conformers.csv')}
    data=[];local=[];masks=[];paired=[];ens=[]
    for target,grp in df.groupby('target',sort=True):
        before=ROOT/'data/models';after=OUT/'openmm'
        native=ROOT/'data/references'/(target+'.pdb')
        ref=measure.Reference(native)
        vc=validation['references',target]
        assert sha(native)==vc['sha256']
        comparisons=ensemble.run((target,grp),(before,after))
        for t in comparisons:
            assert abs(t['before']-ensemble0[t['id'],t['conformer']])<1e-12
            t['openmm']=t.pop('qrnas')
        ens.extend(comparisons)
        for r in grp.to_dict('records'):
            mid=r['id'];log=run[mid]
            x,y=[d/(mid+'.pdb') for d in (before,after)]
            va,vb=validation['modern_before',mid],validation['openmm',mid]
            assert va['sha256']==log['input_sha256']==r['b_sha256']==original[mid]['sha256']
            assert vb['sha256']==log['output_sha256']
            pre,start=calculations(x,ref,va,mid,target,'before',mapping[mid])
            post,end=calculations(y,ref,vb,mid,target,'openmm',mapping[mid])
            data.extend([pre,post]);local.extend(start+end)
            match=compare(va,vb)
            masks.append(match)
            row={k:r[k] for k in ('id','target','block','group','reference_id','length','experiment','release',
                  'post_boltz_cutoff','post_chai_cutoff','conformers')}
            row.update(protocol='openmm',b_sha256=va['sha256'],a_sha256=vb['sha256'],reference_sha256=vc['sha256'],
                       n_heavy=match['n_heavy'],seconds=float(log['seconds']),rms_shift_A=float(log['rms_shift_A']),
                       max_shift_A=float(log['max_shift_A']))
            for k in SCORES:
                p,q=pre[k],post[k]
                assert (not r['b_'+k] and math.isnan(p)) or abs(p-float(r['b_'+k]))<1e-10,(mid,k,p,r['b_'+k])
                if k in original[mid]:
                    assert (not original[mid][k] and math.isnan(p)) or abs(p-float(original[mid][k]))<1e-10
                row['b_'+k]=p;row['a_'+k]=q;row['d_'+k]=q-p
            for k in FLAGS:
                row['b_'+k]=match[k+'_pct_before'];row['a_'+k]=match[k+'_pct_after']
                row['d_'+k]=match[k+'_delta_pp']
                for s in ['n','fixed','introduced']:row[k+'_'+s]=match[k+'_'+s]
            row.update(errors([va,vb,vc],[x,y,native]))
            comp=[e for e in comparisons if e['id']==mid]
            assert len(comp)==int(r['conformers'])
            assert comp[0]['conformer']==1 and abs(comp[0]['delta']-row['d_lddt'])<1e-10
            values=[t['delta'] for t in comp]
            row.update(ens_min=min(values),ens_max=max(values),ens_mean=statistics.mean(values),
                       ens_both_signs=int(min(values)<0<max(values)))
            paired.append(row)
        print(target,len(grp),len(comparisons),flush=True)
    assert len(paired)==57 and len(data)==114 and len(ens)==len(ensemble0)==587 and len(local)==5506
    write(OUT/'paired.csv',paired);write(OUT/'states.csv',data);write(OUT/'matched.csv',masks);write(OUT/'conformers.csv',ens)
    pd.DataFrame(local).to_csv(OUT/'residues.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.10g')
    return paired

def summarize(pairs):
    targets=collections.Counter(r['target'] for r in pairs)
    common={t for t,n in targets.items() if n==2}
    assert len(common)==27 and set(targets.values())=={1,2}
    parts=[('all','pooled',pairs),
           ('shift_gt_0.001_A','pooled',[r for r in pairs if r['rms_shift_A']>.001])]
    for label in ('Boltz-2','Chai-1'):
        group=[r for r in pairs if r['group']==label]
        parts.append(('all',label,group))
        parts.append(('joint_targets',label,[r for r in group if r['target'] in common]))
    tab=[];runtime=[]
    for subset,label,panel in parts:
        meta=dict(subset=subset,group=label,models=len(panel),targets=len(set(r['target'] for r in panel)),
                  blocks=len(set(r['block'] for r in panel)))
        t=[r['seconds'] for r in panel]
        runtime.append(dict(meta,total_seconds=sum(t),median_seconds=statistics.median(t),
                            mean_seconds=statistics.mean(t),min_seconds=min(t),max_seconds=max(t),
                            median_rms_shift_A=statistics.median(r['rms_shift_A'] for r in panel),
                            median_max_shift_A=statistics.median(r['max_shift_A'] for r in panel),
                            sign_sensitive_conformers=sum(r['ens_both_signs'] for r in panel),
                            ensemble_mean_lddt_gain=sum(r['ens_mean']>0 for r in panel),
                            ensemble_mean_lddt_tie=sum(r['ens_mean']==0 for r in panel),
                            ensemble_mean_lddt_loss=sum(r['ens_mean']<0 for r in panel)))
        for k in SCORES+FLAGS+ERROR:
            k0,k1,k2=[k+'_'+v for v in ('before','after','change')] if k in ERROR else [v+'_'+k for v in ('b','a','d')]
            keep=[r for r in panel if all(r[x] is not None and math.isfinite(float(r[x])) for x in [k0,k1,k2])]
            val=[r[k0] for r in keep];new=[r[k1] for r in keep];diff=[r[k2] for r in keep]
            direction=1 if k.startswith(('lddt','inf')) else -1
            base=dict(meta,metric=k,higher_better=int(direction==1),evaluable=len(keep))
            if diff:
                assert all(abs(q-p-d)<1e-10 for p,q,d in zip(val,new,diff))
                base.update(median_before=statistics.median(val),median_after=statistics.median(new),
                            median_change=statistics.median(diff),mean_change=statistics.mean(diff),
                            improved=sum(int(d*direction>0) for d in diff),tied=sum(int(d==0) for d in diff),
                            worse=sum(int(d*direction<0) for d in diff))
                if k=='lddt':
                    base.update(gain_gt_005=sum(int(d>.005) for d in diff),
                                loss_gt_005=sum(int(d<-.005) for d in diff))
            tab.append(base)
    write(OUT/'summary.csv',tab)
    write(OUT/'runtime.csv',runtime)
    for x in tab:
        if x['group']=='pooled' and x['metric'] in ['clashscore','lddt','inf','rmsd','angle','angle_mae']:
            print(x['subset'],x['metric'],x['improved'],x['tied'],x['worse'],round(x['median_change'],7))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    summarize(analyze())
