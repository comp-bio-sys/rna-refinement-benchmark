"""Independent post hoc checks. The original freeze is never overwritten."""
from pathlib import Path
import numpy as np,pandas as pd,gemmi
import analyze as an
from validation_local_geometry import xyz,geometry
from validation_pairs import flags,get,read
dest=Path('results/revision');dest.mkdir(exist_ok=True,parents=True)
def save(x,k):x.to_csv(dest/(k+'.csv'),index=False)
def raw(name):return pd.read_csv('results/tables/'+name+'.csv')
def channel():
    q=an.load('qrnas');p=q[q.panel];a=an.load('qrnas_modern')
    o=an.load('openmm')
    trials={k:an.load(k) for k in ('openmm_extension','openmm_repeat','openmm_retry','openmm_obc','qrnas_std500','qrnas_standard_off')}
    if Path('results/validation/openmm_obc_check_matched.csv').is_file():trials['openmm_obc_check']=an.load('openmm_obc_check')
    for k,d in trials.items():save(d,'paired_'+k)
    allmm=pd.concat([o,trials['openmm_extension']],ignore_index=True)
    rep=trials['openmm_repeat'].set_index('id')
    assert allmm.id.is_unique and len(allmm)==178 and len(rep)==30
    assert (o.set_index('id').loc[rep.index].a_sha256==rep.a_sha256).all()
    counts=an.ids('unique150')
    assert set(counts)<=set(allmm.id)
    data={'primary QRNAS':p,'unique QRNAS':q[q.id.isin(counts)],'primary OpenMM':o,'unique OpenMM':allmm[allmm.id.isin(counts)],
      'QRNAS common 178':q[q.id.isin(allmm.id)],'OpenMM common 178':allmm,'OpenMM shifts above 0.001 A':o[o.rms_shift_A>.001],
      'QRNAS 50 fast off':p[p.sensitivity],'QRNAS 50 fast on':an.load('qrnas_elec'),
      'QRNAS 50 standard off':trials['qrnas_standard_off'],'QRNAS 50 standard on':an.load('qrnas_default'),
      'QRNAS 500 standard on':trials['qrnas_std500'],'QRNAS 100 fast off':an.load('qrnas100'),'QRNAS 5000 standard on':an.load('qrnas_long'),
      'OpenMM vacuum':o[o.sensitivity],'OpenMM OBC2':trials['openmm_obc'],'OpenMM vacuum OBC-matched':o[o.id.isin(trials['openmm_obc'].id)],
      'OpenMM vacuum seed 2':an.load('openmm_seed'),'archive':a}
    if 'openmm_obc_check' in trials:
        hold=trials['openmm_obc_check']
        total=pd.concat([trials['openmm_obc'],hold],ignore_index=True)
        assert total.id.is_unique and set(total.id)<=set(o.id)
        # IDs are disjoint, but R1263/R1264 reused coordinates across targets.
        # Remove every input whose coordinate set occurs more than once in the
        # primary panel, including both sides of any repeat within the follow-up.
        repeated=set(o.loc[o.coord_hash.duplicated(keep=False),'coord_hash'])
        clean=hold[~hold.coord_hash.isin(repeated)]
        assert clean.coord_hash.is_unique and not set(clean.coord_hash)&set(trials['openmm_obc'].coord_hash)
        moved=total[(total.rms_shift_A>=.001)&total.id.isin(o.loc[o.rms_shift_A>=.001,'id'])]
        flagged=total[['id','target','coord_hash','rms_shift_A']].copy()
        flagged['initial_30']=flagged.id.isin(trials['openmm_obc'].id)
        flagged['repeated_in_panel']=flagged.coord_hash.isin(repeated)
        flagged['same_coordinates_in_other_split']=flagged.coord_hash.isin(set(hold.coord_hash)&set(trials['openmm_obc'].coord_hash))
        flagged['unique_check']=flagged.id.isin(clean.id)
        flagged['vacuum_shift_A']=flagged.id.map(o.set_index('id').rms_shift_A)
        flagged['both_moved']=flagged.id.isin(moved.id)
        save(flagged,'solvent_membership')
        for tag,z in [('check',hold),('all',total),('unique check',clean),('both moved',moved)]:
            data['OpenMM OBC2 '+tag]=z
            data['OpenMM vacuum '+tag]=o[o.id.isin(z.id)]
    for k,g in a.groupby('group'):
        data['archive '+k]=g
        data['archive '+k+' after cutoff']=g[g['post_'+('boltz' if k=='Boltz-2' else 'chai')+'_cutoff']==1]
    ge=pd.concat([pd.read_csv(x) for x in ('results/validation/continuous_geometry.csv',dest/'continuous_geometry.csv')])
    ge.protocol=ge.protocol.replace({'modern_qrnas':'qrnas_modern'})
    out=[];ci=[];met=[]
    for name,d in data.items():
        z=d.merge(ge,on=['id','protocol','target'],validate='one_to_one',how='left')
        assert z.angle_mae_change.notna().all()
        f=an.group_stats(d,name)
        f.update(n_unique=d.coord_hash.nunique(),lddt_loss=(z.d_lddt<0).sum(),raw_clash_gain=(z.d_n_clashes<0).sum(),
          med_shift=z.rms_shift_A.median(),no_motion=(z.rms_shift_A<.001).sum(),angle6_increase=(z.angle_6sd_out_after>z.angle_6sd_out_before).sum(),
          worse_angle=(z.d_angle>0).sum(),worse_angle_mae=(z.angle_mae_change>0).sum(),median_d_mae=z.angle_mae_change.median(),
          rmsd_gain=(z.d_rmsd<0).sum(),inf_gain=(z.d_inf>0).sum(),med_rmsd=z.d_rmsd.median(),med_inf=z.d_inf.median(),
          gap=z.gap.mean(),rho_shift_gain=an.corr(z.rms_shift_A,z.d_lddt),mean_abs_lddt=z.d_lddt.abs().mean())
        out.append(f);met.append(an.summary(d,name))
        if z.block.nunique()>1:
            stats=an.boot(z,['clash_gain','lddt_gain','gap','d_clashscore','d_lddt','d_rmsd','d_inf','d_angle','angle_mae_change','d_lddt_far'])
            stats.insert(0,'sample',name);ci.append(stats)
    save(pd.DataFrame(out),'summary');save(pd.concat(ci),'uncertainty');save(pd.concat(met),'outcomes')
    f={k:v.set_index('id') for k,v in data.items() if k.startswith('QRNAS 50 ') or k.startswith('OpenMM ')}
    fields=['d_clashscore','d_angle','d_bond','d_lddt','d_rmsd','d_inf','d_lddt_far','rms_shift_A']
    def diff(a,b):
        x,y=f[a][fields],f[b][fields]
        assert set(x.index)==set(y.index)
        return x-y
    changes={'electric_fast':diff('QRNAS 50 fast on','QRNAS 50 fast off'),'electric_standard':diff('QRNAS 50 standard on','QRNAS 50 standard off'),
       'limits_on':diff('QRNAS 50 fast on','QRNAS 50 standard on'),'limits_off':diff('QRNAS 50 fast off','QRNAS 50 standard off'),
       'OBC2_minus_vacuum':diff('OpenMM OBC2','OpenMM vacuum OBC-matched')}
    if 'openmm_obc_check' in trials:
        for tag in ['check','all','unique check','both moved']:
            changes['OBC2_minus_vacuum_'+tag.replace(' ','_')]=diff('OpenMM OBC2 '+tag,'OpenMM vacuum '+tag)
    changes['interaction']=changes['electric_fast']-changes['electric_standard']
    cons=[]
    for k,d in changes.items():
        d['block']=p.set_index('id').block
        stats=an.boot(d,fields);stats['effect']=k;stats['n']=len(d)
        stats['median']=stats.metric.map(d[fields].median());cons.append(stats)
    save(pd.concat(cons),'contrasts')
    print(pd.DataFrame(out)[['sample','n','clash_gain','lddt_gain','worse_angle','worse_angle_mae','median_d_mae','median_lddt','seconds']].round(6).to_string(index=False))
def reference_checks():
    ref=pd.read_csv('results/validation/references.csv').set_index('id')
    refs=read('references');rows=[];angles=[]
    for label,filename in [('qrnas','before'),('openmm','before'),('qrnas_modern','modern_before')]:
        pre=read(filename);val='modern_qrnas' if label=='qrnas_modern' else label
        post=read(val)
        df=raw('paired_'+label)
        if label=='qrnas':df=df[df.panel]
        for r in df.itertuples():
            mid,t=r.id,r.target
            a,b,c=get(filename,pre[mid]),get(val,post[mid]),get('references',refs[t])
            assert len({d['common']['atom_map_sha256'] for d in [a,b,c]})==1
            base=dict(protocol=label,id=mid,target=t,block=r.block)
            for k in an.geom:
                x,y,z=[flags(d,k) for d in [a,b,c]]
                keys=x.keys()&y.keys()&z.keys()
                if not keys:continue
                q=[100*sum(h[i] for i in keys)/len(keys) for h in (x,y,z)]
                rows.append(dict(**base,variable=k,n=len(keys),initial=q[0],final=q[1],reference=q[2]))
            rows.append(dict(**base,variable='clashscore',n=1,initial=r.b_clashscore,final=r.a_clashscore,reference=ref.at[t,'clashscore']))
            (keys,x),(kb,y),(kc,z)=[xyz(Path(k,m+'.pdb')) for k,m in [('data/models',mid),('results/'+label,mid),('data/references',t)]]
            assert keys==kb==kc
            pos={key:i for i,key in enumerate(keys)}
            for subset,bases,nitrogen in [('pyrimidine','CU','N1'),('purine','AG','N9')]:
                idx=np.array([[pos[(c,i,res,atom)] for atom in (nitrogen,"C1'","O4'")] for c,i,res,name in keys if res in bases and name==nitrogen])
                if not len(idx):continue
                u,v,w=[geometry(h,idx) for h in [x,y,z]]
                angles.append(dict(**base,subset=subset,n=len(idx),before=u.mean(),after=v.mean(),reference=w.mean(),
                    mean_shift=(v-u).mean(),mae_change=(abs(v-w)-abs(u-w)).mean(),
                    movement_to_equilibrium=(abs(v-109.378)-abs(u-109.378)).mean()))
    d=pd.DataFrame(rows);save(d,'reference_matched')
    z=d.groupby(['protocol','variable']).agg(n=('id','size'),before=('initial','median'),after=('final','median'),reference_weighted=('reference','median')).reset_index()
    v=pd.DataFrame(angles);save(v,'sugar_base_angles')
    save(z,'reference_summary')
    ref['cohort']=np.where(ref.index.str.startswith('M_'),'archive','challenge')
    save(ref.groupby('cohort')[['clashscore','bond_pct','angle_pct','suite_pct','pucker_pct']].median().reset_index(),'reference_unweighted')
    print(v.groupby(['protocol','subset'])[['before','after','reference','mean_shift','mae_change','movement_to_equilibrium']].median().round(4).to_string())
def metadata():
    m=raw('model_metadata')
    m=m[m.pool!='Local Boltz-2'].copy()
    assert len(m)==237
    mapping=pd.read_csv('results/curation/reference_mapping.csv').set_index('target')
    m['deposition_matched']=True
    for target,r in mapping.iterrows():
        sel=m.target.eq(target)
        if pd.isna(r.pdb):
            m.loc[sel,'deposition_matched']=False
            m.loc[sel,'reference_id']=None
            continue
        block=gemmi.cif.read_file('results/curation/cache/'+r.pdb+'.cif').sole_block()
        method=gemmi.cif.as_string(block.find_value('_exptl.method'))
        m.loc[sel,['experiment','resolution','reference_id','resolution_source']]=[method,r.resolution_A,r.pdb,r.source]
    add=[]
    screened=pd.read_csv('results/fresh/screening.csv').query('status=="eligible"')
    for r in screened.itertuples():
        row=m[m.target==r.target].iloc[0].copy()
        row['pool']='Local '+r.method;row['group']=r.method;row['id']=r.id
        row['source_url']='https://pypi.org/project/'+('boltz/2.2.1/' if r.method=='Boltz-2' else 'chai-lab/0.6.1/')
        row['submission_mode']='local prediction';row['prior_refinement']='no external postprocessing'
        row['input_file']='results/fresh/data/models/'+r.id+'.pdb'
        row['replication_group']=r.group;row['seed']=r.seed;row['precision']=r.precision
        add.append(row)
    u=pd.concat([m,pd.DataFrame(add)],ignore_index=True)
    assert u.id.is_unique and u.loc[~u.experiment.str.contains('NMR'),'resolution'].notna().all()
    assert all(Path(k).is_file() for k in u.input_file)
    save(u,'model_metadata')
    print(len(u),'complete metadata rows')
if __name__=='__main__':
    import sys
    if not sys.argv[1:] or 'baseline' in sys.argv:reference_checks()
    if not sys.argv[1:] or 'meta' in sys.argv:metadata()
    if not sys.argv[1:] or 'trials' in sys.argv:channel()

