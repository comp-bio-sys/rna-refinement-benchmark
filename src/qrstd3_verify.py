"""Verify standard-limit QRNAS outputs with an independent integer-coordinate scorer.

Default mode reads released data. Add --pack-logs once to check raw local job traces and save
the 150 portable energy series. Add --save-audit to write audit tables at production time.
"""
from qrstd3_run import STEPS,PRIOR,ROOT,WORK,OUT,DATA,panel,read,q
import os,json,gzip,csv,hashlib,math,re,argparse,statistics
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import numpy as np
import coordinate_replication as cr
from validation_pairs import compare,flags
FOLDER=OUT/str(STEPS)
if not __debug__:raise SystemExit('Run with assertions enabled.')
def lookup(path,id='id'):
    rows=read(path); d={r[id]:r for r in rows}
    assert len(d)==len(rows)
    return d
def near(x,y,eps=1e-12):
    if (x=='' or x is None) and (y=='' or y is None):return
    assert math.isclose(float(x),float(y),abs_tol=eps,rel_tol=0),(x,y,eps)
def matches(obs,old,skip=()):
    for k,j in old.items():
        if k not in skip and str(obs[k])!=str(j):near(obs[k],j)
def masks():
    with gzip.open(FOLDER/'source_masks.jsonl.gz','rt') as f:d={(x['stage'],x['id']):x for x in map(json.loads,f)}
    meta=read(FOLDER/'source_manifest.csv')
    assert len(d)==len(meta)==469
    for r in meta:
        rec=d[r['stage'],r['id']]
        assert rec['sha256']==r['sha256']==q.digest(ROOT/rec['source_pdb'])
        assert rec['source_pdb']==r['source_pdb'] and rec['version']==r['version']=='molprobity_rna_v2'
        mm=rec['model']; assert r['mask_sha256']==rec['common']['atom_map_sha256']
        near(1000*mm['n_clashes']/mm['n_atoms'],mm['clashscore'])
        near(1000*mm['n_clashes_05']/mm['n_atoms'],mm['clashscore_05'])
        assert sum(t=='clash' for t,v,k in rec['events'])==mm['n_clashes']
        assert sum(t=='clash' and v[0]>=.5 for t,v,k in rec['events'])==mm['n_clashes_05']
        for k in ('angle','bond','suite','pucker'):
            f=flags(rec,k);assert len(f)==mm[k+'_n'] and sum(f.values())==mm[k+'_out']
    return d
def pack(runs):
    output=[]
    for mid,r in runs.items():
        folder=WORK/str(STEPS) if r['subset']=='check120' else ROOT/'work/qrnas'/PRIOR
        lf=folder/(mid+'.log');raw=folder/(mid+'.raw.pdb')
        meta={};q.check_log(lf,STEPS,meta)
        final=q.match_atoms(q.heavy_atoms(ROOT/'data/models'/(mid+'.pdb')),q.heavy_atoms(raw),meta)
        assert (ROOT/r['source_pdb']).read_text()==final
        for k,v in meta.items():
            if str(v)!=r[k]:near(v,r[k])
        text=lf.read_text(errors='replace')
        header=text[text.index('Parameters to be used:'):text.index('Number of parallel threads:')].strip()+'\n'+re.search(r'Number of parallel threads: .*',text)[0].strip()
        trace=[float(v) for v in re.findall(r'Performing minimization step: \d+\. Total energy = (\S+) kcal/mol',text)]
        output.append(dict(id=mid,log_sha256=q.digest(lf),raw_pdb_sha256=q.digest(raw),settings=header,energies=trace))
    (FOLDER/'run_traces.jsonl.gz').write_bytes(gzip.compress(('\n'.join(json.dumps(r,separators=(',',':')) for r in output)+'\n').encode(),mtime=0))
def traces(runs):
    with gzip.open(FOLDER/'run_traces.jsonl.gz','rt') as f:d={r['id']:r for r in map(json.loads,f)}
    assert list(d)==list(runs)
    assert len({r['settings'] for r in d.values()})==1
    s=next(iter(d.values()))['settings']
    for k in [f'(NSTEPS): {STEPS}','(MAXSTEP): 0.0001','(MINSTEP): 1e-08','(ELECTR): enabled','(USEBORN): disabled',
              '(SSCONSTR): enabled','(SSDETECT): enabled','(HBONDS): enabled','(VANDERWAALS): enabled',
              '(BLOWGUARD): enabled','(POSRESTRAINTS): disabled','(CUTOFF): 12','Number of parallel threads: 1']:
        assert k in s,k
    for mid,r in d.items():
        e=r['energies'];assert len(e)==STEPS and all(map(math.isfinite,e))
        assert e[0]==float(runs[mid]['energy_step1']) and e[-1]==float(runs[mid]['energy_last'])
    return d
def exact_scores(lookup_rec,metadata,acc):
    audit=[];target=None
    for mid in sorted(metadata,key=lambda k:(metadata[k]['target'],k)):
        if target!=metadata[mid]['target']:
            target=metadata[mid]['target']
            rf=lookup_rec['references',target]
            dh,labels,x=cr.pdb(ROOT/rf['source_pdb'])
            assert dh==rf['sha256']
            i,j,a,sep,no=cr.contacts(labels,x)
            ref=acc[target]; assert dh==ref['sha256'] and len(i)==int(ref['n_contacts']) and (sep>=6).sum()==int(ref['n_far'])
            h=hashlib.sha256(np.column_stack((i,j)).astype('<i4').tobytes()).hexdigest()
            assert h==ref['mask_sha256']
            h=hashlib.sha256(json.dumps([(int(k[10:14])-1,k[:4].strip().decode()) for k in labels]).encode()).hexdigest()
            assert h==ref['key_order_sha256']
        for stage in ['before','qrnas','standard']:
            state=lookup_rec[stage,mid]
            h,label,y=cr.pdb(ROOT/state['source_pdb'])
            assert h==state['sha256'] and label==labels
            values=metadata[mid] if stage!='qrnas' else metadata[mid]['fast']
            p='b_' if stage=='before' else 'a_'
            hits=cr.count(a,cr.square(y[i]-y[j]))
            row=dict(id=mid,stage=stage,target=target,sha256=h,n_contacts=len(i),tests=len(hits)*4,hits=int(hits.sum()))
            for k,sub in [('lddt',hits),('lddt_adj',hits[sep==1]),('lddt_mid',hits[(sep>1)&(sep<6)]),('lddt_far',hits[sep>=6]),('lddt_noOP',hits[no])]:
                if not len(sub):assert values[p+k]=='';row[k]='';continue
                exact=int(sub.sum())/(4*len(sub));near(exact,values[p+k],1e-14)
                row[k]=exact
            row['rmsd_horn_A']=cr.horn(x,y)
            row['rmsd_error_A']=abs(row['rmsd_horn_A']-float(values[p+'rmsd']))
            assert row['rmsd_error_A']<1e-9
            if stage=='before':bcoord=y
            if stage=='standard':
                shifts=np.sqrt(cr.square(y-bcoord))/1000
                near(np.sqrt((shifts**2).mean()),values['rms_shift_A'],5.1e-7)
                near(shifts.max(),values['max_shift_A'],5.1e-7)
            audit.append(row)
    return audit
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--pack-logs',action='store_true');parser.add_argument('--save-audit',action='store_true');args=parser.parse_args()
    ids,old,new=panel()
    for lab,ls in [('all150',ids),('first30',old),('check120',new)]:assert (DATA/(lab+'.txt')).read_text().split()==ls
    assert {p.stem for p in (FOLDER/'models').glob('*.pdb')}==set(new)
    runs=lookup(FOLDER/'runs.csv','model_id');assert list(runs)==ids
    original=lookup(ROOT/f'results/{PRIOR}_runs.csv','model_id')
    assert set(original)==set(old)
    cfg=DATA/f'standard{STEPS}.cfg'
    assert cfg.read_text()==q.configuration(STEPS,1,1e-4,1e-8)
    for k in ('binary_sha256','config_sha256','runner_sha256'):assert len({r[k] for r in runs.values()})==1
    if args.pack_logs:pack(runs)
    tr=traces(runs)
    rec=masks()
    mat=lookup(FOLDER/'matched.csv');cont=lookup(FOLDER/'continuous_geometry.csv');common=lookup(FOLDER/'common_masks.csv')
    acc=lookup(FOLDER/'accuracy.csv');val=lookup(FOLDER/'validation.csv')
    pair=lookup(FOLDER/'paired.csv');fast=lookup(ROOT/'results/tables/paired_qrnas.csv')
    legacy={k:lookup(ROOT/path) for k,path in [('mat',f'results/validation/{PRIOR}_matched.csv'),('acc',f'results/accuracy/{PRIOR}.csv'),('val',f'results/validation/{PRIOR}.csv')]}
    oldgeom={r['id']:r for r in read(ROOT/'results'/('validation' if STEPS==50 else 'revision')/'continuous_geometry.csv') if r['protocol']==PRIOR}
    jitter=lookup(FOLDER/'coordinate_sensitivity.csv')
    for d in (pair,acc,val,common,mat,cont,jitter):assert set(d)==set(ids)
    for mid,r in runs.items():
        a=rec['before',mid];b=rec['standard',mid];f=rec['qrnas',mid];p=pair[mid]
        assert r['status']=='ok' and int(r['steps'])==STEPS and float(r['seconds'])>0
        assert r['config_sha256']==q.digest(cfg) and r['runner_sha256']==q.digest(ROOT/'src/qrnas_batch.py')
        assert r['subset']==p['subset']==('first30' if mid in old else 'check120')
        assert a['sha256']==r['input_sha256']==p['b_sha256']
        assert b['sha256']==r['output_sha256']==p['a_sha256']==val[mid]['sha256']==acc[mid]['sha256']
        assert r['source_pdb']==b['source_pdb'] and int(r['n_heavy'])==b['model']['n_heavy']
        assert int(r['n_rebuilt_heavy'])==0 and int(r['n_model_warnings'])==0
        matches(compare(a,b),mat[mid])
        if mid in old:
            matches(r,original[mid]);matches(mat[mid],legacy['mat'][mid]);matches(cont[mid],oldgeom[mid],['protocol'])
            matches(acc[mid],legacy['acc'][mid],['stage']);matches(val[mid],legacy['val'][mid],['validation_s'])
        for k in ['angle','bond','suite','pucker']:
            fs=[flags(x,k) for x in (a,b,f)];keys=set.intersection(*(set(x) for x in fs))
            assert int(common[mid][k+'_n'])==len(keys)
            for tag,g in zip(['before','standard','qrnas'],fs):
                assert int(common[mid][tag+'_'+k+'_out'])==sum(g[i] for i in keys)
            near(p['b_'+k],mat[mid][k+'_pct_before']);near(p['a_'+k],mat[mid][k+'_pct_after'])
        for k in p:
            if k.startswith('d_') and p[k]!='':near(p[k],float(p['a_'+k[2:]])-float(p['b_'+k[2:]]))
        assert int(p['lddt_gain'])==(float(p['d_lddt'])>0) and int(p['clash_gain'])==(float(p['d_clashscore'])<0)
        near(p['d_lddt'],jitter[mid]['nominal'])
        assert sum(int(jitter[mid][k]) for k in ['positive','negative','tied'])==64
        p['fast']=fast[mid]
    exact=exact_scores(rec,pair,lookup(FOLDER/'accuracy_masks.csv','target'))
    assert len(exact)==450
    summary=read(FOLDER/'summary.csv');assert len(summary)==9
    for s in summary:
        if s['protocol']!='standard_pair':continue
        dr=[r for r in pair.values() if s['sample']=='all150' or s['sample']==r['subset']]
        assert len(dr)==int(s['n'])
        for k in 'clash_gain lddt_gain both gap discordant angle_trade angle_worse angle_better angle_mae_worse n1_mae_worse up005 down005 up01 down01'.split():
            assert sum(int(r[k]) for r in dr)==int(s[k])
        near(s['median_motion'],statistics.median(float(r['rms_shift_A']) for r in dr))
        near(s['mean_lddt'],statistics.mean(float(r['d_lddt']) for r in dr))
        near(s['median_seconds'],statistics.median(float(r['seconds']) for r in dr))
    scalar=read(OUT/'50/search_unit.csv')
    assert len(scalar)==18
    cases=[r for r in scalar if abs(float(r['optimum_fraction'])-.7)<1e-10]
    assert len(cases)==2 and all(abs(float(r['returned_fraction'])-1)<1e-10 and float(r['energy_at_return'])>20*float(r['energy_best_visited']) for r in cases)
    report=dict(models=len(ids),frozen_30_checked=len(old),new_models=len(new),masks_checked=len(rec),traces=len(tr),
              targets=len({r['target'] for r in pair.values()}),blocks=len({r['block'] for r in pair.values()}),
              independent_coordinate_states=len(exact),threshold_tests=sum(d['tests'] for d in exact),max_rmsd_error_A=max(d['rmsd_error_A'] for d in exact),
              initial_final_energy_increase=sum(r['energies'][-1]>r['energies'][0] for r in tr.values()),
              nonmonotone_reported_traces=sum(any(v>u for u,v in zip(r['energies'],r['energies'][1:])) for r in tr.values()),
              no_motion=sorted([i for i,r in runs.items() if float(r['rms_shift_A'])==0]),
              summed_new_wall_seconds=sum(float(runs[i]['seconds']) for i in new),any_jitter_sign_change=sum(int(r['different_sign'])>0 for r in jitter.values()),
              any_jitter_reversal=sum(int(r['opposite_sign'])>0 for r in jitter.values()),scalar_tests=len(scalar))
    assert report['targets']==19 and report['blocks']==16
    if args.save_audit:
        with (FOLDER/'coordinate_check.csv').open('w',newline='') as h:
            w=csv.DictWriter(h,fieldnames=list(exact[0]),lineterminator='\n');w.writeheader();w.writerows(exact)
        q.atomic(FOLDER/'verification.json',json.dumps(report,indent=2)+'\n')
    else:
        stored=json.loads((FOLDER/'verification.json').read_text())
        for k in report:
            if isinstance(report[k],float):near(report[k],stored[k],1e-9)
            else:assert stored[k]==report[k]
        for a,b in zip(exact,read(FOLDER/'coordinate_check.csv'),strict=True):
            for k in a:
                if str(a[k])!=b[k]:near(a[k],b[k],1e-9)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
